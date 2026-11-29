//! FINAL with a matrix-NTRU base scheme (upstream `ntruhe.cpp`).
//!
//! A ciphertext of `m` is the row vector `c = gᵀ·F⁻¹ + …` with `⟨c, F·e₀⟩ = g₀ + Δ·m`, where
//! `F, G` are ternary `n×n` matrices. Only the first column `F·e₀` is needed for decryption and
//! bootstrapping.

use std::cell::RefCell;
use std::sync::Arc;

use crate::bootstrap::{
    add_assign_mod, decompose_ksk, finalize_accumulator, gadget_first_column, normalize_exponent,
    rotate_minus_one, signed_row_sum,
};
use crate::fft::{Fft, FourierPoly};
use crate::ngs::{ExtProdScratch, NgsSecretKey, NgsVector, encrypt_vector, external_product};
use crate::params::{N, N2, Params, T};
use crate::ring::{matrix_inverse_mod, switch_truncate};
use crate::sampler::{FheRng, KeyConfig, KeyDistribution};

/// MNTRU ciphertext: a vector of `Z_q^n`.
#[derive(Clone, Debug)]
pub struct MntruCiphertext(pub Vec<i32>);

/// Secret matrix `F` and its inverse modulo `q` (row-major).
pub struct MntruSecretKey {
    pub f: Vec<i32>,
    pub f_inv: Vec<i32>,
    pub n: usize,
}

impl MntruSecretKey {
    /// Sample `F` entrywise from `dist` until it is invertible mod `q` (upstream `get_invertible_matrix`).
    pub fn generate(dist: &dyn KeyDistribution, n: usize, q: i64, rng: &mut FheRng) -> Self {
        loop {
            let f = dist.sample(rng, n * n);
            if let Some(f_inv) = matrix_inverse_mod(&f, n, q) {
                return MntruSecretKey { f, f_inv, n };
            }
        }
    }

    /// First column `F·e₀`.
    pub fn first_column(&self) -> Vec<i32> {
        (0..self.n).map(|i| self.f[i * self.n]).collect()
    }
}

/// All keys of the MNTRU-based FINAL scheme.
pub struct SchemeNtru {
    pub params: Params,
    pub(crate) sk: MntruSecretKey,
    pub(crate) f0: Vec<i32>,
    pub(crate) sk_boot: NgsSecretKey,
    /// `N·ℓ_ksk × n`, row-major: `(G + P·e₀ᵀ)·F⁻¹`.
    pub(crate) ksk: Vec<i32>,
    /// `bsk[block][i] = [Enc([F_i0 = 1]), Enc([F_i0 = −1])]`.
    pub(crate) bsk: [Vec<[NgsVector; 2]>; 2],
    noise: Arc<dyn KeyDistribution>,
    ct_nand: MntruCiphertext,
    ct_and: MntruCiphertext,
    ct_or: MntruCiphertext,
    ct_not: MntruCiphertext,
    pub fft: Fft,
    rng: RefCell<FheRng>,
    scratch: RefCell<(ExtProdScratch, Vec<FourierPoly>)>,
}

/// `gᵀ·F⁻¹ mod q` for a vector `g` with arbitrary (small or large) entries.
fn vec_times_matrix(g: &[i64], m: &[i32], n: usize, q: i64) -> Vec<i32> {
    let mut acc = vec![0i64; n];
    for (&gi, row) in g.iter().zip(m.chunks_exact(n)) {
        match gi {
            0 => {}
            1 => acc.iter_mut().zip(row).for_each(|(a, &r)| *a += r as i64),
            -1 => acc.iter_mut().zip(row).for_each(|(a, &r)| *a -= r as i64),
            _ => acc.iter_mut().zip(row).for_each(|(a, &r)| *a += gi * r as i64),
        }
    }
    acc.into_iter().map(|x| crate::ring::mod_sym(x, q) as i32).collect()
}

impl SchemeNtru {
    /// Generate all keys with the given distributions and the default (128-bit) parameters.
    pub fn new(config: &KeyConfig, rng: FheRng) -> Self {
        Self::with_params(config, Params::ntru(), rng)
    }

    /// Generate all keys with the given distributions and parameter set (`params.kind` must be `Ntru`).
    pub fn with_params(config: &KeyConfig, params: Params, mut rng: FheRng) -> Self {
        assert_eq!(params.kind, crate::params::BaseKind::Ntru, "wrong base scheme for these parameters");
        let (n, q) = (params.n, params.q);
        let fft = Fft::new();
        let sk = MntruSecretKey::generate(config.base_secret.as_ref(), n, q, &mut rng);
        let f0 = sk.first_column();
        let sk_boot = NgsSecretKey::generate(config.boot_secret.as_ref(), &mut rng, params.q_boot);

        // key-switching key K = (G + P·e₀ᵀ)·F⁻¹, G ternary noise
        let pf0 = gadget_first_column(&sk_boot.f, params.l_ksk);
        let mut ksk = Vec::with_capacity(params.ksk_rows() * n);
        for &p in &pf0 {
            let mut g: Vec<i64> = config
                .mntru_noise
                .sample(&mut rng, n)
                .into_iter()
                .map(i64::from)
                .collect();
            g[0] += p;
            ksk.extend(vec_times_matrix(&g, &sk.f_inv, n, q));
        }

        // bootstrapping key: two NGS encryptions per coefficient of F·e₀
        let mut offset = 0;
        let bsk = params.bsk.map(|blk| {
            let v = (offset..offset + blk.count)
                .map(|i| {
                    let bits = [(f0[i] == 1) as i64, (f0[i] == -1) as i64];
                    bits.map(|bit| {
                        encrypt_vector(
                            bit,
                            blk.base,
                            blk.len,
                            &sk_boot,
                            config.ngs_noise.as_ref(),
                            &mut rng,
                            &fft,
                        )
                    })
                })
                .collect();
            offset += blk.count;
            v
        });

        let l_max = params.bsk.iter().map(|b| b.len).max().unwrap();
        let empty = MntruCiphertext(Vec::new());
        let mut s = SchemeNtru {
            params,
            sk,
            f0,
            sk_boot,
            ksk,
            bsk,
            noise: Arc::clone(&config.mntru_noise),
            ct_nand: empty.clone(),
            ct_and: empty.clone(),
            ct_or: empty.clone(),
            ct_not: empty,
            fft,
            rng: RefCell::new(rng),
            scratch: RefCell::new((ExtProdScratch::new(), vec![Fft::zero(); l_max])),
        };
        s.ct_nand = s.mask_constant(s.params.nand_const);
        s.ct_and = s.mask_constant(s.params.and_const);
        s.ct_or = s.mask_constant(s.params.or_const);
        s.ct_not = s.encrypt(1);
        s.fft.counters.reset();
        s
    }

    /// The NGS secret key (for analysis).
    pub fn boot_key(&self) -> &NgsSecretKey {
        &self.sk_boot
    }

    /// The MNTRU secret key (for analysis).
    pub fn secret(&self) -> &MntruSecretKey {
        &self.sk
    }

    /// Encryption of a constant: `(g + constant·e₀)ᵀ·F⁻¹` with fresh noise `g`.
    fn mask_constant(&self, constant: i64) -> MntruCiphertext {
        let p = &self.params;
        let rng = &mut *self.rng.borrow_mut();
        let mut g: Vec<i64> = self.noise.sample(rng, p.n).into_iter().map(i64::from).collect();
        g[0] += constant;
        MntruCiphertext(vec_times_matrix(&g, &self.sk.f_inv, p.n, p.q))
    }

    /// Encrypt `m` with scaling `Δ = 2⌊q/2t⌋`.
    pub fn encrypt(&self, m: i64) -> MntruCiphertext {
        self.mask_constant(m * self.params.delta)
    }

    /// `⟨c, F·e₀⟩ mod q`.
    pub fn phase(&self, ct: &MntruCiphertext) -> i64 {
        let s: i64 = ct.0.iter().zip(&self.f0).map(|(&c, &f)| c as i64 * f as i64).sum();
        self.params.mod_q(s)
    }

    pub fn decrypt(&self, ct: &MntruCiphertext) -> i64 {
        (self.phase(ct) as f64 / self.params.q as f64 * T as f64).round() as i64
    }

    /// Noise `phase − Δ·m` of a ciphertext known to encrypt `m`.
    pub fn noise(&self, ct: &MntruCiphertext, m: i64) -> i64 {
        self.params.mod_q(self.phase(ct) - self.params.delta * m)
    }

    /// Key switching from NGS (modulus already switched to `q`) to MNTRU: `g⁻¹(acc)ᵀ·K`.
    pub fn key_switch(&self, acc: &[i32]) -> MntruCiphertext {
        let p = &self.params;
        let digits = decompose_ksk(acc, p.l_ksk);
        MntruCiphertext(signed_row_sum(&digits, &self.ksk, p.n, p.q))
    }

    /// Bootstrap (upstream `SchemeNTRU::bootstrap`) using the ternary CMux
    /// `ACC += ((X^c − 1)·ACC) ⊡ (bsk⁺ − X^{−c}·bsk⁻)`.
    pub fn bootstrap(&self, ct: &MntruCiphertext) -> MntruCiphertext {
        let acc = self.blind_rotate(ct, None);
        let acc_q = finalize_accumulator(&acc, &self.params);
        self.key_switch(&acc_q)
    }

    /// Blind rotation of [`SchemeNtru::bootstrap`]: the accumulator modulo `Q` before the final
    /// rounding. If `after_block0` is given, it receives the accumulator after the first BSK block.
    pub(crate) fn blind_rotate(&self, ct: &MntruCiphertext, mut after_block0: Option<&mut Vec<i32>>) -> Vec<i32> {
        let p = &self.params;
        let n2 = N2 as i64;
        let hd = self.params.half_delta_boot as i32;
        // acc = ⌊Q/2t⌋·(−1, …, −1, 1, …, 1) (N/2 of each)
        let mut acc: Vec<i32> = (0..N).map(|i| if i < N / 2 { -hd } else { hd }).collect();

        let mut tmp = vec![0i32; N];
        let mut prod = vec![0i32; N];
        let (scratch, mux) = &mut *self.scratch.borrow_mut();
        let mut offset = 0;
        for (blk, keys) in p.bsk.iter().zip(&self.bsk) {
            let mux = &mut mux[..blk.len];
            for (i, [bk_pos, bk_neg]) in keys.iter().enumerate() {
                let c = switch_truncate(ct.0[offset + i] as i64, p.q, n2);
                if c == 0 {
                    continue;
                }
                let (k, sign) = normalize_exponent(c);
                let (kn, sign_n) = normalize_exponent(-c);
                // mux_j = bsk⁺_j − X^{−c}·bsk⁻_j
                let minus_x_neg_c = self.fft.monomial(kn, -sign_n);
                for ((m, pos), neg) in mux.iter_mut().zip(bk_pos).zip(bk_neg) {
                    self.fft.add_mul(m, pos, neg, minus_x_neg_c);
                }
                rotate_minus_one(&mut tmp, &acc, k, sign, self.params.q_boot);
                external_product(&mut prod, &tmp, mux, blk.log_base, self.params.q_boot, &self.fft, scratch);
                add_assign_mod(&mut acc, &prod, self.params.q_boot);
            }
            offset += blk.count;
            if let Some(snap) = after_block0.take() {
                snap.clone_from(&acc);
            }
        }
        acc
    }

    fn sub(&self, x: &MntruCiphertext, y: &MntruCiphertext) -> MntruCiphertext {
        let p = &self.params;
        MntruCiphertext(x.0.iter().zip(&y.0).map(|(&u, &v)| p.mod_q(u as i64 - v as i64) as i32).collect())
    }

    fn add(&self, x: &MntruCiphertext, y: &MntruCiphertext) -> MntruCiphertext {
        let p = &self.params;
        MntruCiphertext(x.0.iter().zip(&y.0).map(|(&u, &v)| p.mod_q(u as i64 + v as i64) as i32).collect())
    }

    /// The ciphertext that NAND bootstraps: `ct_nand − x − y`.
    pub fn nand_input(&self, x: &MntruCiphertext, y: &MntruCiphertext) -> MntruCiphertext {
        self.sub(&self.sub(&self.ct_nand, x), y)
    }

    pub fn nand(&self, x: &MntruCiphertext, y: &MntruCiphertext) -> MntruCiphertext {
        self.bootstrap(&self.nand_input(x, y))
    }
    pub fn and(&self, x: &MntruCiphertext, y: &MntruCiphertext) -> MntruCiphertext {
        self.bootstrap(&self.sub(&self.sub(&self.ct_and, x), y))
    }
    pub fn or(&self, x: &MntruCiphertext, y: &MntruCiphertext) -> MntruCiphertext {
        self.bootstrap(&self.sub(&self.sub(&self.ct_or, x), y))
    }
    pub fn xor(&self, x: &MntruCiphertext, y: &MntruCiphertext) -> MntruCiphertext {
        let s = self.add(x, y);
        self.bootstrap(&self.add(&s, &s))
    }
    /// NOT needs no bootstrapping.
    pub fn not(&self, x: &MntruCiphertext) -> MntruCiphertext {
        self.sub(&self.ct_not, x)
    }
}
