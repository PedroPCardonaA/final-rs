//! FINAL with an LWE base scheme (upstream `lwehe.cpp`).

use std::cell::RefCell;

use crate::bootstrap::{
    add_assign_mod, decompose_ksk, finalize_accumulator, gadget_first_column, normalize_exponent,
    rotate_minus_one, signed_row_sum,
};
use crate::fft::Fft;
use crate::ngs::{ExtProdScratch, NgsSecretKey, NgsVector, encrypt_vector, external_product};
use crate::params::{N, N2, Params, T};
use crate::ring::switch_truncate;
use crate::sampler::{FheRng, KeyConfig, gaussian, uniform_mod};

/// LWE ciphertext `(a, b)` with `b + ⟨a, s⟩ ≈ Δ·m (mod q)`.
#[derive(Clone, Debug)]
pub struct LweCiphertext {
    pub a: Vec<i32>,
    pub b: i32,
}

/// Key-switching key from NGS (`f`) to LWE (`s`): row `r` encrypts `P[r]`, the gadget-scaled
/// first column of `f`.
pub struct LweKsk {
    /// `N·ℓ_ksk × n`, row-major.
    pub a: Vec<i32>,
    pub b: Vec<i32>,
}

/// All keys of the LWE-based FINAL scheme.
pub struct SchemeLwe {
    pub params: Params,
    pub(crate) sk: Vec<i32>,
    pub(crate) sk_boot: NgsSecretKey,
    pub(crate) ksk: LweKsk,
    /// `bsk[block][i]` encrypts `s_{offset(block)+i}`.
    pub(crate) bsk: [Vec<NgsVector>; 2],
    lwe_stdev: f64,
    pub fft: Fft,
    rng: RefCell<FheRng>,
    scratch: RefCell<ExtProdScratch>,
}

impl SchemeLwe {
    /// Generate all keys with the given distributions and the default (128-bit) parameters.
    pub fn new(config: &KeyConfig, rng: FheRng) -> Self {
        Self::with_params(config, Params::lwe(), rng)
    }

    /// Generate all keys with the given distributions and parameter set (`params.kind` must be `Lwe`).
    pub fn with_params(config: &KeyConfig, params: Params, mut rng: FheRng) -> Self {
        assert_eq!(params.kind, crate::params::BaseKind::Lwe, "wrong base scheme for these parameters");
        let fft = Fft::new();
        let sk = config.base_secret.sample(&mut rng, params.n);
        let sk_boot = NgsSecretKey::generate(config.boot_secret.as_ref(), &mut rng, params.q_boot);

        // key-switching key: b = −⟨A_r, s⟩ + P[r] + e
        let rows = params.ksk_rows();
        let pf0 = gadget_first_column(&sk_boot.f, params.l_ksk);
        let a: Vec<i32> = (0..rows * params.n)
            .map(|_| uniform_mod(&mut rng, params.q) as i32)
            .collect();
        let b = a
            .chunks_exact(params.n)
            .zip(&pf0)
            .map(|(row, &p)| {
                let dot: i64 = row.iter().zip(&sk).map(|(&x, &y)| x as i64 * y as i64).sum();
                params.mod_q(-dot + p + gaussian(&mut rng, config.lwe_stdev)) as i32
            })
            .collect();
        let ksk = LweKsk { a, b };

        // bootstrapping key
        let mut offset = 0;
        let bsk = params.bsk.map(|blk| {
            let v = (offset..offset + blk.count)
                .map(|i| {
                    encrypt_vector(
                        sk[i] as i64,
                        blk.base,
                        blk.len,
                        &sk_boot,
                        config.ngs_noise.as_ref(),
                        &mut rng,
                        &fft,
                    )
                })
                .collect();
            offset += blk.count;
            v
        });
        fft.counters.reset();

        SchemeLwe {
            params,
            sk,
            sk_boot,
            ksk,
            bsk,
            lwe_stdev: config.lwe_stdev,
            fft,
            rng: RefCell::new(rng),
            scratch: RefCell::new(ExtProdScratch::new()),
        }
    }

    /// The NGS secret key (for analysis).
    pub fn boot_key(&self) -> &NgsSecretKey {
        &self.sk_boot
    }

    /// The LWE secret key (for analysis).
    pub fn secret(&self) -> &[i32] {
        &self.sk
    }

    /// Encrypt a bit (or any `m ∈ Z_t`) as `b = Δm + e − ⟨a,s⟩`.
    pub fn encrypt(&self, m: i64) -> LweCiphertext {
        let p = &self.params;
        let rng = &mut *self.rng.borrow_mut();
        let a: Vec<i32> = (0..p.n).map(|_| uniform_mod(rng, p.q) as i32).collect();
        let dot: i64 = a.iter().zip(&self.sk).map(|(&x, &y)| x as i64 * y as i64).sum();
        let b = p.mod_q(p.delta * m + gaussian(rng, self.lwe_stdev) - dot) as i32;
        LweCiphertext { a, b }
    }

    /// `b + ⟨a, s⟩ mod q` in symmetric representation.
    pub fn phase(&self, ct: &LweCiphertext) -> i64 {
        let dot: i64 = ct.a.iter().zip(&self.sk).map(|(&x, &y)| x as i64 * y as i64).sum();
        self.params.mod_q(ct.b as i64 + dot)
    }

    /// Decrypt: `round(t·phase/q)`.
    pub fn decrypt(&self, ct: &LweCiphertext) -> i64 {
        (self.phase(ct) as f64 * T as f64 / self.params.q as f64).round() as i64
    }

    /// Noise `phase − Δ·m` of a ciphertext known to encrypt `m`.
    pub fn noise(&self, ct: &LweCiphertext, m: i64) -> i64 {
        self.params.mod_q(self.phase(ct) - self.params.delta * m)
    }

    /// Key switching: turn the NGS accumulator (already switched to modulus `q`) into an LWE
    /// ciphertext of `(acc·f)_0`.
    pub fn key_switch(&self, acc: &[i32]) -> LweCiphertext {
        let p = &self.params;
        let digits = decompose_ksk(acc, p.l_ksk);
        let a = signed_row_sum(&digits, &self.ksk.a, p.n, p.q);
        let b = signed_row_sum(&digits, &self.ksk.b, 1, p.q)[0];
        LweCiphertext { a, b }
    }

    /// Bootstrap (upstream `SchemeLWE::bootstrap`): blind rotation with the binary CMux,
    /// then modulus switching `Q → q` and key switching.
    pub fn bootstrap(&self, ct: &LweCiphertext) -> LweCiphertext {
        let acc = self.blind_rotate(ct, None);
        let acc_q = finalize_accumulator(&acc, &self.params);
        self.key_switch(&acc_q)
    }

    /// Blind rotation of [`SchemeLwe::bootstrap`]: the accumulator modulo `Q` before the final
    /// rounding. If `after_block0` is given, it receives the accumulator after the first BSK block.
    pub(crate) fn blind_rotate(&self, ct: &LweCiphertext, mut after_block0: Option<&mut Vec<i32>>) -> Vec<i32> {
        let p = &self.params;
        let q = p.q;
        let n2 = N2 as i64;
        let b = switch_truncate(ct.b as i64, q, n2);

        // acc = ⌊Q/2t⌋ · X^{N/2 + b} · (1 + X + … + X^{N−1}) as a plain (noiseless) NGS ciphertext
        let (b_pow, b_sign) = normalize_exponent(N as i64 / 2 + b);
        let hd = self.params.half_delta_boot as i32;
        let mut acc: Vec<i32> = (0..N)
            .map(|i| if (i < b_pow) == (b_sign == 1) { -hd } else { hd })
            .collect();

        let mut tmp = vec![0i32; N];
        let mut prod = vec![0i32; N];
        let scratch = &mut *self.scratch.borrow_mut();
        let mut offset = 0;
        for (blk, keys) in p.bsk.iter().zip(&self.bsk) {
            for (i, key) in keys.iter().enumerate() {
                let c = switch_truncate(ct.a[offset + i] as i64, q, n2);
                if c == 0 {
                    continue;
                }
                let (k, sign) = normalize_exponent(c);
                // acc += ((X^c − 1)·acc) ⊡ bsk_i
                rotate_minus_one(&mut tmp, &acc, k, sign, self.params.q_boot);
                external_product(&mut prod, &tmp, key, blk.log_base, self.params.q_boot, &self.fft, scratch);
                add_assign_mod(&mut acc, &prod, self.params.q_boot);
            }
            offset += blk.count;
            if let Some(snap) = after_block0.take() {
                snap.clone_from(&acc);
            }
        }
        acc
    }

    fn add(&self, x: &LweCiphertext, y: &LweCiphertext) -> LweCiphertext {
        let p = &self.params;
        LweCiphertext {
            a: x.a.iter().zip(&y.a).map(|(&u, &v)| p.mod_q(u as i64 + v as i64) as i32).collect(),
            b: p.mod_q(x.b as i64 + y.b as i64) as i32,
        }
    }

    /// `c − ct` for a public constant `c`.
    fn const_minus(&self, c: i64, ct: &LweCiphertext) -> LweCiphertext {
        let p = &self.params;
        LweCiphertext {
            a: ct.a.iter().map(|&u| p.mod_q(-(u as i64)) as i32).collect(),
            b: p.mod_q(c - ct.b as i64) as i32,
        }
    }

    /// The ciphertext that NAND bootstraps: `nand_const − x − y`.
    pub fn nand_input(&self, x: &LweCiphertext, y: &LweCiphertext) -> LweCiphertext {
        self.const_minus(self.params.nand_const, &self.add(x, y))
    }

    pub fn nand(&self, x: &LweCiphertext, y: &LweCiphertext) -> LweCiphertext {
        self.bootstrap(&self.nand_input(x, y))
    }
    pub fn and(&self, x: &LweCiphertext, y: &LweCiphertext) -> LweCiphertext {
        self.bootstrap(&self.const_minus(self.params.and_const, &self.add(x, y)))
    }
    pub fn or(&self, x: &LweCiphertext, y: &LweCiphertext) -> LweCiphertext {
        self.bootstrap(&self.const_minus(self.params.or_const, &self.add(x, y)))
    }
    pub fn xor(&self, x: &LweCiphertext, y: &LweCiphertext) -> LweCiphertext {
        let s = self.add(x, y);
        self.bootstrap(&self.add(&s, &s))
    }
    /// NOT needs no bootstrapping.
    pub fn not(&self, x: &LweCiphertext) -> LweCiphertext {
        self.const_minus(self.params.delta, x)
    }
}
