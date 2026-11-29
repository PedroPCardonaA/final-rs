//! The NGS scheme (NTRU over `R_Q = Z_Q[X]/(X^N+1)`), used as the bootstrapping accumulator.
//!
//! * secret key `f = 1 + t·f′` (invertible mod `Q`);
//! * scalar ciphertext of `u`: `c = g/f + Δ·u`;
//! * vector ciphertext of `m`: `C_j = g_j/f + B^j·m` for `0 ≤ j < ℓ`, stored in the Fourier domain;
//! * external product `c ⊡ C = Σ_j g⁻¹(c)_j · C_j`, which costs `ℓ` ring products.

use crate::fft::{Fft, FourierPoly};
use crate::params::{N, T};
#[cfg(test)]
use crate::params::Q_BOOT;
use crate::ring::{mod_sym, poly_inverse_negacyclic};
use crate::sampler::{FheRng, KeyDistribution};

/// NGS secret key `f = 1 + t·f′` and its inverse modulo `(X^N+1, Q)`.
#[derive(Clone)]
pub struct NgsSecretKey {
    pub f: Vec<i32>,
    pub f_inv: Vec<i32>,
    /// The modulus `Q`.
    pub q: i64,
}

impl NgsSecretKey {
    /// Sample `f′` from `dist` until `f = 1 + t·f′` is invertible modulo `q` (upstream `get_invertible_vector`).
    pub fn generate(dist: &dyn KeyDistribution, rng: &mut FheRng, q: i64) -> Self {
        loop {
            let mut f: Vec<i32> = dist.sample(rng, N).into_iter().map(|x| x * T as i32).collect();
            f[0] += 1;
            let f64v: Vec<i64> = f.iter().map(|&x| x as i64).collect();
            if let Some(inv) = poly_inverse_negacyclic(&f64v, q) {
                return NgsSecretKey {
                    f,
                    f_inv: inv.into_iter().map(|x| x as i32).collect(),
                    q,
                };
            }
        }
    }
}

/// An NGS vector ciphertext (ℓ ring elements, Fourier domain).
pub type NgsVector = Vec<FourierPoly>;

/// Encrypt the integer `m` (degree-0 polynomial) as an NGS vector ciphertext with gadget base `base`
/// and length `len` (upstream `enc_ngs`).
pub fn encrypt_vector(
    m: i64,
    base: i64,
    len: usize,
    sk: &NgsSecretKey,
    noise: &dyn KeyDistribution,
    rng: &mut FheRng,
    fft: &Fft,
) -> NgsVector {
    let f_inv = fft.forward_new(&sk.f_inv);
    let mut gadget = m;
    let mut prod = Fft::zero();
    let mut coeffs = vec![0i64; N];
    let mut reduced = vec![0i32; N];
    (0..len)
        .map(|_| {
            let g = noise.sample(rng, N);
            let fg = fft.forward_new(&g);
            fft.mul(&mut prod, &fg, &f_inv);
            fft.inverse(&mut coeffs, &mut prod);
            coeffs[0] += gadget;
            for (r, &c) in reduced.iter_mut().zip(&coeffs) {
                *r = mod_sym(c, sk.q) as i32;
            }
            gadget *= base;
            fft.forward_new(&reduced)
        })
        .collect()
}

/// Reusable buffers for [`external_product`].
pub struct ExtProdScratch {
    abs: Vec<i32>,
    neg: Vec<bool>,
    digits: Vec<i32>,
    digit_fft: FourierPoly,
    acc_fft: FourierPoly,
    out: Vec<i64>,
}

impl ExtProdScratch {
    pub fn new() -> Self {
        ExtProdScratch {
            abs: vec![0; N],
            neg: vec![false; N],
            digits: vec![0; N],
            digit_fft: Fft::zero(),
            acc_fft: Fft::zero(),
            out: vec![0; N],
        }
    }
}

impl Default for ExtProdScratch {
    fn default() -> Self {
        Self::new()
    }
}

/// External product `c ⊡ C`, written into `res` reduced modulo `q` (the NGS modulus `Q`).
///
/// `c` must be in symmetric representation. The signed digit decomposition in base `2^log_base` is
/// the one in upstream `external_product`: digits lie in `[-B/2, B/2]` and are computed on `|c|`
/// and then given the sign of `c`.
pub fn external_product(
    res: &mut [i32],
    c: &[i32],
    ct: &[FourierPoly],
    log_base: u32,
    q: i64,
    fft: &Fft,
    s: &mut ExtProdScratch,
) {
    let base = 1i32 << log_base;
    let mask = base - 1;
    let bound = base >> 1;
    for i in 0..N {
        s.abs[i] = c[i].abs();
        s.neg[i] = c[i] < 0;
    }
    s.acc_fft.iter_mut().for_each(|z| *z = Default::default());
    for ct_j in ct {
        for i in 0..N {
            let a = &mut s.abs[i];
            let digit = *a & mask;
            let d = if digit > bound {
                *a = (*a >> log_base) + 1;
                digit - base
            } else {
                *a >>= log_base;
                digit
            };
            s.digits[i] = if s.neg[i] { -d } else { d };
        }
        fft.forward(&mut s.digit_fft, &s.digits);
        fft.mul_acc(&mut s.acc_fft, &s.digit_fft, ct_j);
    }
    debug_assert!(s.abs.iter().all(|&a| a == 0), "decomposition length too short");
    fft.inverse(&mut s.out, &mut s.acc_fft);
    for (r, &v) in res.iter_mut().zip(&s.out) {
        *r = mod_sym(v, q) as i32;
    }
}

/// `f·c` modulo `Q`: the NGS decryption numerator (`g + Δ·f·u`); used in tests and noise analysis.
pub fn times_secret(c: &[i32], sk: &NgsSecretKey, fft: &Fft) -> Vec<i32> {
    fft.mul_mod(c, &sk.f, sk.q)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sampler::{UniformTernary, seeded_rng, uniform_mod};

    #[test]
    fn key_inverse_is_correct() {
        let fft = Fft::new();
        let mut rng = seeded_rng(10);
        let sk = NgsSecretKey::generate(&UniformTernary, &mut rng, Q_BOOT);
        let one = fft.mul_mod(&sk.f, &sk.f_inv, Q_BOOT);
        assert_eq!(one[0], 1);
        assert!(one[1..].iter().all(|&x| x == 0));
    }

    /// External product with an encryption of `m ∈ {0,1}`: the result is `m·c + G/f` with small `G`.
    #[test]
    fn external_product_multiplies_by_message() {
        let fft = Fft::new();
        let mut rng = seeded_rng(11);
        let sk = NgsSecretKey::generate(&UniformTernary, &mut rng, Q_BOOT);
        let c: Vec<i32> = (0..N).map(|_| uniform_mod(&mut rng, Q_BOOT) as i32).collect();
        let mut s = ExtProdScratch::new();
        for (base, log_b, len) in [(8i64, 3u32, 7usize), (16, 4, 5)] {
            for m in [0i64, 1] {
                let ct = encrypt_vector(m, base, len, &sk, &UniformTernary, &mut rng, &fft);
                let mut res = vec![0i32; N];
                external_product(&mut res, &c, &ct, log_b, Q_BOOT, &fft, &mut s);
                // f·(res − m·c) = Σ digits·g_j must be small: ≤ ℓ·N·(B/2) in the worst case
                let diff: Vec<i32> = res
                    .iter()
                    .zip(&c)
                    .map(|(&r, &ci)| mod_sym(r as i64 - m * ci as i64, Q_BOOT) as i32)
                    .collect();
                let noise = times_secret(&diff, &sk, &fft);
                let max = noise.iter().map(|x| x.abs()).max().unwrap();
                // std ≈ sqrt(ℓ·N·E[d²]·2/3) ≈ 160 (B=8) or 270 (B=16)
                assert!(max < 5_000, "noise too large: {max}");
            }
        }
    }
}
