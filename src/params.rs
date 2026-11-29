//! Parameter sets of FINAL.
//!
//! Two families are provided (see [`ParamSet`]):
//! * [`ParamSet::Final2022`]: Table 1 of ePrint 2022/074 (`include/params.h` upstream), kept to replicate the paper.
//! * [`ParamSet::Sec128`] (default): the same moduli with a larger base dimension `n`, so that every key
//!   distribution offered by [`crate::KeyConfig`] reaches at least 128 bits under current estimators.
//!
//! Only `n` (and the block split of the bootstrapping key) differs between the two families. `q`, `N`, `Q`,
//! the key-switching base and the LWE error width are identical, so the NGS accumulator is unchanged.

/// Ring degree of the NGS (bootstrapping) scheme: `R_Q = Z_Q[X]/(X^N + 1)`.
pub const N: usize = 1024;
/// `2N`, the modulus the base ciphertext is switched to before blind rotation.
pub const N2: usize = 2 * N;
/// Ciphertext modulus of the NGS scheme in the predefined parameter sets (prime, ≈ 2^19.8).
/// Custom sets ([`Params::custom`]) may use another modulus: code should read [`Params::q_boot`].
pub const Q_BOOT: i64 = 912_829;
/// Plaintext modulus.
pub const T: i64 = 4;
/// `⌊Q/(2t)⌋`, the test-vector amplitude used by the bootstrapping (for [`Q_BOOT`]; see [`Params::half_delta_boot`]).
pub const HALF_DELTA_BOOT: i64 = Q_BOOT / (2 * T);
/// Decomposition base of the key-switching keys (fixed to 3 upstream).
pub const B_KSK: i64 = 3;
/// Standard deviation of the discrete Gaussian used for LWE errors.
pub const E_STDEV: f64 = 4.39;

/// Which hardness assumption the base scheme uses.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BaseKind {
    /// Matrix-NTRU base scheme.
    Ntru,
    /// LWE base scheme.
    Lwe,
}

/// Which family of parameters to use.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ParamSet {
    /// Table 1 of the FINAL paper: LWE `n = 610`, MNTRU `n = 800`.
    ///
    /// Below 128 bits with current estimators:
    /// * LWE: dual-hybrid 2^118.6 (lattice-estimator, native cost) and BDD 124.4 (FINAL's cost model).
    /// * MNTRU with the paper's ternary distribution `P(0) = 1/2`: 127.2 (NTRUFatigue, DSD).
    Final2022,
    /// 128-bit sets (default): LWE `n = 680`, MNTRU `n = 820`; see [`Params::lwe_sec128`] and [`Params::ntru_sec128`].
    #[default]
    Sec128,
}

impl ParamSet {
    /// Short name, as accepted by the examples' `--params` flag.
    pub fn name(self) -> &'static str {
        match self {
            ParamSet::Final2022 => "final2022",
            ParamSet::Sec128 => "sec128",
        }
    }

    /// Parse a name produced by [`ParamSet::name`].
    pub fn from_name(s: &str) -> Option<Self> {
        match s {
            "final2022" => Some(ParamSet::Final2022),
            "sec128" => Some(ParamSet::Sec128),
            _ => None,
        }
    }
}

/// Decomposition data for one block of external products (`(B_i, n_i)` in Table 1).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BskBlock {
    /// Decomposition base `B_i` (a power of two).
    pub base: i64,
    /// `log2(B_i)`.
    pub log_base: u32,
    /// Number `n_i` of base-scheme coefficients handled with this base.
    pub count: usize,
    /// Decomposition length `ℓ_i = ⌈log_{B_i} Q⌉`.
    pub len: usize,
}

/// Parameters of a base scheme together with its bootstrapping.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Params {
    pub kind: BaseKind,
    /// Base-scheme modulus `q` (prime, odd).
    pub q: i64,
    /// Base-scheme dimension `n`.
    pub n: usize,
    /// NGS (bootstrapping) modulus `Q` (odd; prime in the predefined sets).
    pub q_boot: i64,
    /// `⌊Q/(2t)⌋`, the test-vector amplitude.
    pub half_delta_boot: i64,
    /// The two blocks of external products.
    pub bsk: [BskBlock; 2],
    /// Key-switching decomposition length `ℓ_ksk = ⌈log_3 q⌉`.
    pub l_ksk: usize,
    /// `⌊q/(2t)⌋`.
    pub half_delta: i64,
    /// `2⌊q/(2t)⌋ ≈ q/4`, the message scaling of fresh encryptions.
    pub delta: i64,
    pub nand_const: i64,
    pub and_const: i64,
    pub or_const: i64,
}

/// `⌈log_b(x)⌉` computed exactly as upstream does (through `f64` logarithms).
fn ceil_log(x: i64, b: i64) -> usize {
    ((x as f64).ln() / (b as f64).ln()).ceil() as usize
}

impl Params {
    fn build(kind: BaseKind, q: i64, n: usize, counts: [usize; 2]) -> Self {
        Self::custom(kind, q, n, Q_BOOT, [(3, counts[0]), (4, counts[1])])
    }

    /// Parameters with a chosen NGS modulus `q_boot` and two bootstrapping-key blocks `[(log2 B_1, n_1), (log2 B_2, n_2)]`
    /// (`n_1 + n_2 = n`; a block may be empty). The predefined sets are `custom(kind, q, n, Q_BOOT, [(3, n_1), (4, n_2)])`.
    ///
    /// The `f64` FFT is exact while an external product stays below `2^52`: `ℓ·N·(B/2)·(Q/2)`, e.g. `≈ 2^35` for
    /// `Q < 2^21` and `B ≤ 16`. Security of a custom set is the caller's responsibility.
    pub fn custom(kind: BaseKind, q: i64, n: usize, q_boot: i64, blocks: [(u32, usize); 2]) -> Self {
        assert_eq!(blocks[0].1 + blocks[1].1, n, "block sizes must add up to n");
        assert!(q_boot % 2 == 1 && q_boot > 2 * T, "the NGS modulus must be odd and larger than 2t");
        assert!(q_boot < 1 << 30, "the NGS modulus must fit in i32 arithmetic");
        let block = |log_base: u32, count: usize| {
            let base = 1i64 << log_base;
            BskBlock { base, log_base, count, len: ceil_log(q_boot, base) }
        };
        let half_delta = q / (2 * T);
        Params {
            kind,
            q,
            n,
            q_boot,
            half_delta_boot: q_boot / (2 * T),
            bsk: [block(blocks[0].0, blocks[0].1), block(blocks[1].0, blocks[1].1)],
            l_ksk: ceil_log(q, B_KSK),
            half_delta,
            delta: 2 * half_delta,
            nand_const: 5 * half_delta,
            and_const: half_delta,
            or_const: 7 * half_delta,
        }
    }

    /// Parameters of the given base scheme and family.
    pub fn for_kind(kind: BaseKind, set: ParamSet) -> Self {
        match (kind, set) {
            (BaseKind::Lwe, ParamSet::Final2022) => Self::lwe_final2022(),
            (BaseKind::Lwe, ParamSet::Sec128) => Self::lwe_sec128(),
            (BaseKind::Ntru, ParamSet::Final2022) => Self::ntru_final2022(),
            (BaseKind::Ntru, ParamSet::Sec128) => Self::ntru_sec128(),
        }
    }

    /// Default LWE parameters ([`ParamSet::Sec128`]).
    pub fn lwe() -> Self {
        Self::lwe_sec128()
    }

    /// Default MNTRU parameters ([`ParamSet::Sec128`]).
    pub fn ntru() -> Self {
        Self::ntru_sec128()
    }

    /// LWE, Table 1 of the paper: `n = 610`, `q = 92683`, `(B1,n1) = (8,140)`, `(B2,n2) = (16,470)`.
    pub fn lwe_final2022() -> Self {
        Self::build(BaseKind::Lwe, 92_683, 610, [140, 470])
    }

    /// Matrix-NTRU, Table 1 of the paper: `n = 800`, `q = 131071`, `(B1,n1) = (8,750)`, `(B2,n2) = (16,50)`.
    pub fn ntru_final2022() -> Self {
        Self::build(BaseKind::Ntru, 131_071, 800, [750, 50])
    }

    /// LWE, 128-bit set: `n = 680`, `q = 92683`, `σ = 4.39`, binary secret, `(B1,n1) = (8,210)`, `(B2,n2) = (16,470)`.
    ///
    /// The 70 extra coefficients use the finer base `B = 8`, which keeps the refreshed noise at the level of
    /// Table 1 (putting them in the `B = 16` block is 4% cheaper but adds about 0.07 bit to log2 σ).
    ///
    /// lattice-estimator, minimum over all attacks: 2^131.2 (dual-hybrid, native cost) and
    /// 138.9 (BDD, FINAL's cost model `0.292β + 16.4 + log2(8d)`). `n = 660` gives 2^127.7.
    pub fn lwe_sec128() -> Self {
        Self::build(BaseKind::Lwe, 92_683, 680, [210, 470])
    }

    /// Matrix-NTRU, 128-bit set: `n = 820`, `q = 131071`, `(B1,n1) = (8,770)`, `(B2,n2) = (16,50)`.
    ///
    /// As for LWE, the 20 extra coefficients use `B = 8` to keep the noise at the Table 1 level.
    ///
    /// Dense-sublattice discovery is the cheapest attack. With the paper's ternary distribution (`P(0) = 1/2`):
    /// 131.4 (NTRUFatigue) and 133.1 / 136.2 (lattice-estimator, native / FINAL's cost model).
    /// With uniform ternary keys: 139.0 / 142.5 (lattice-estimator).
    pub fn ntru_sec128() -> Self {
        Self::build(BaseKind::Ntru, 131_071, 820, [770, 50])
    }

    /// Number of rows `N·ℓ_ksk` of a key-switching key.
    pub fn ksk_rows(&self) -> usize {
        N * self.l_ksk
    }

    /// Symmetric reduction modulo `q` into `[-(q-1)/2, (q-1)/2]`.
    #[inline]
    pub fn mod_q(&self, x: i64) -> i64 {
        crate::ring::mod_sym(x, self.q)
    }

    /// Number of NGS vector ciphertexts (each of `ℓ_i` ring elements) in the bootstrapping key,
    /// counted in ring elements.
    pub fn bsk_ring_elements(&self) -> usize {
        let per_coef = match self.kind {
            BaseKind::Lwe => 1,
            BaseKind::Ntru => 2,
        };
        self.bsk.iter().map(|b| per_coef * b.count * b.len).sum()
    }

    /// Bootstrapping-key size in bytes, counting 32 bits per coefficient as in the paper.
    pub fn bsk_bytes(&self) -> usize {
        self.bsk_ring_elements() * N * 4
    }

    /// Key-switching-key size in bytes, counting 32 bits per coefficient as in the paper.
    pub fn ksk_bytes(&self) -> usize {
        let cols = match self.kind {
            BaseKind::Lwe => self.n + 1,
            BaseKind::Ntru => self.n,
        };
        self.ksk_rows() * cols * 4
    }

    /// Theoretical number of products in `R_Q` (Hadamard products in the FFT domain) per bootstrap.
    pub fn ring_mults_per_bootstrap(&self) -> usize {
        // LWE: ℓ products per external product. MNTRU: ℓ more to build `bsk⁺ − X^{-c}·bsk⁻`.
        self.bsk_ring_elements()
    }

    /// Theoretical number of FFTs (forward + inverse) per bootstrap: `Σ n_i (ℓ_i + 1)`.
    pub fn ffts_per_bootstrap(&self) -> usize {
        self.bsk.iter().map(|b| b.count * (b.len + 1)).sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn table1_derived_values() {
        for p in [Params::lwe_final2022(), Params::ntru_final2022(), Params::lwe_sec128(), Params::ntru_sec128()] {
            assert_eq!(p.bsk[0].len, 7);
            assert_eq!(p.bsk[1].len, 5);
            assert_eq!(p.l_ksk, 11);
        }
    }

    #[test]
    fn table2_counts() {
        let (l, m) = (Params::lwe_final2022(), Params::ntru_final2022());
        assert_eq!(l.ring_mults_per_bootstrap(), 3330);
        assert_eq!(l.ffts_per_bootstrap(), 3940);
        assert_eq!(m.ring_mults_per_bootstrap(), 11000);
        assert_eq!(m.ffts_per_bootstrap(), 6300);
        let mib = |b: usize| b as f64 / (1024.0 * 1024.0);
        assert!((mib(l.bsk_bytes()) - 13.0).abs() < 0.05);
        assert!((mib(l.ksk_bytes()) - 26.3).abs() < 0.05);
        assert!((mib(m.bsk_bytes()) - 43.0).abs() < 0.05);
        assert!((mib(m.ksk_bytes()) - 34.4).abs() < 0.05);
    }

    #[test]
    fn sec128_counts() {
        let (l, m) = (Params::lwe_sec128(), Params::ntru_sec128());
        assert_eq!((l.n, l.q, m.n, m.q), (680, 92_683, 820, 131_071));
        assert_eq!(l.ring_mults_per_bootstrap(), 3820);
        assert_eq!(l.ffts_per_bootstrap(), 4500);
        assert_eq!(m.ring_mults_per_bootstrap(), 11280);
        assert_eq!(m.ffts_per_bootstrap(), 6460);
        assert_eq!(l.ksk_rows(), 11264);
        assert_eq!(Params::lwe(), l);
        assert_eq!(Params::ntru(), m);
        for set in [ParamSet::Final2022, ParamSet::Sec128] {
            assert_eq!(ParamSet::from_name(set.name()), Some(set));
        }
    }

    #[test]
    fn custom_matches_predefined_and_other_moduli() {
        assert_eq!(Params::custom(BaseKind::Lwe, 92_683, 680, Q_BOOT, [(3, 210), (4, 470)]), Params::lwe_sec128());
        assert_eq!(Params::custom(BaseKind::Ntru, 131_071, 800, Q_BOOT, [(3, 750), (4, 50)]), Params::ntru_final2022());
        assert_eq!((Params::lwe().q_boot, Params::lwe().half_delta_boot), (Q_BOOT, HALF_DELTA_BOOT));
        let p = Params::custom(BaseKind::Lwe, 92_683, 680, 2_097_143, [(2, 340), (3, 340)]);
        assert_eq!((p.bsk[0].base, p.bsk[0].len, p.bsk[1].base, p.bsk[1].len), (4, 11, 8, 7));
        assert_eq!(p.half_delta_boot, 2_097_143 / 8);
        assert_eq!(p.ffts_per_bootstrap(), 340 * 12 + 340 * 8);
    }
}
