//! Random sampling, and the [`KeyDistribution`] trait that makes the key distribution swappable.
//!
//! Randomness comes from `rand`/`rand_chacha` (ChaCha20, seeded from the OS unless a seed is
//! given) and Gaussian samples from `rand_distr`.

use std::sync::Arc;

use rand::{RngExt, SeedableRng};
use rand_chacha::ChaCha20Rng;
use rand_distr::{Distribution, Normal};

/// The RNG used throughout the crate.
pub type FheRng = ChaCha20Rng;

/// A fresh RNG seeded from the operating system.
pub fn os_rng() -> FheRng {
    rand::make_rng::<FheRng>()
}

/// A deterministic RNG (for reproducible experiments and tests).
pub fn seeded_rng(seed: u64) -> FheRng {
    FheRng::seed_from_u64(seed)
}

/// A distribution of small integer vectors used for secret keys or NTRU noise polynomials.
///
/// This is the hook for the research in `RESEARCH_PLAN.md`: every place where FINAL samples
/// `f′`, `F`, `s`, or a ternary noise vector `g` goes through one of these.
pub trait KeyDistribution: Send + Sync {
    /// Sample a vector of `len` coefficients.
    fn sample(&self, rng: &mut FheRng, len: usize) -> Vec<i32>;
    /// Short human-readable name, e.g. for reports.
    fn name(&self) -> String;
    /// Expected squared norm per coefficient `E[x²]`. Used by noise heuristics.
    fn variance(&self, len: usize) -> f64;
}

/// Uniform on `{-1, 0, 1}`: what upstream FINAL actually uses (`uniform_int_distribution(-1,1)`).
#[derive(Clone, Copy, Debug, Default)]
pub struct UniformTernary;

impl KeyDistribution for UniformTernary {
    fn sample(&self, rng: &mut FheRng, len: usize) -> Vec<i32> {
        (0..len).map(|_| rng.random_range(-1..=1)).collect()
    }
    fn name(&self) -> String {
        "uniform ternary".into()
    }
    fn variance(&self, _len: usize) -> f64 {
        2.0 / 3.0
    }
}

/// Ternary with `P(0) = 1/2`, `P(±1) = 1/4` (σ = 1/√2): the distribution described in the paper (§2.4).
#[derive(Clone, Copy, Debug, Default)]
pub struct HalfZeroTernary;

impl KeyDistribution for HalfZeroTernary {
    fn sample(&self, rng: &mut FheRng, len: usize) -> Vec<i32> {
        (0..len)
            .map(|_| match rng.random_range(0..4u8) {
                0 => 1,
                1 => -1,
                _ => 0,
            })
            .collect()
    }
    fn name(&self) -> String {
        "ternary P(0)=1/2".into()
    }
    fn variance(&self, _len: usize) -> f64 {
        0.5
    }
}

/// Uniform on `{0, 1}` (the LWE base secret upstream).
#[derive(Clone, Copy, Debug, Default)]
pub struct Binary;

impl KeyDistribution for Binary {
    fn sample(&self, rng: &mut FheRng, len: usize) -> Vec<i32> {
        (0..len).map(|_| rng.random_range(0..=1)).collect()
    }
    fn name(&self) -> String {
        "binary".into()
    }
    fn variance(&self, _len: usize) -> f64 {
        0.5
    }
}

/// Sparse ternary with **exactly** `h` nonzero coefficients, uniform positions and signs:
/// the CKKS-style "HWT" distribution. Not used in Phase 1; provided for Phase 2 experiments.
#[derive(Clone, Copy, Debug)]
pub struct FixedWeightTernary {
    pub h: usize,
}

impl KeyDistribution for FixedWeightTernary {
    fn sample(&self, rng: &mut FheRng, len: usize) -> Vec<i32> {
        assert!(self.h <= len, "Hamming weight larger than dimension");
        let mut v = vec![0i32; len];
        for idx in rand::seq::index::sample(rng, len, self.h) {
            v[idx] = if rng.random_bool(0.5) { 1 } else { -1 };
        }
        v
    }
    fn name(&self) -> String {
        format!("fixed-weight ternary (h={})", self.h)
    }
    fn variance(&self, len: usize) -> f64 {
        self.h as f64 / len as f64
    }
}

/// Sum of `parties` independent samples of `share`: what a naive additive DKG produces when every
/// party contributes its own share of a secret or noise term (variance `parties · var(share)`).
#[derive(Clone)]
pub struct SumOfShares {
    pub parties: usize,
    pub share: Arc<dyn KeyDistribution>,
}

impl KeyDistribution for SumOfShares {
    fn sample(&self, rng: &mut FheRng, len: usize) -> Vec<i32> {
        let mut acc = vec![0i32; len];
        for _ in 0..self.parties {
            for (a, x) in acc.iter_mut().zip(self.share.sample(rng, len)) {
                *a += x;
            }
        }
        acc
    }
    fn name(&self) -> String {
        format!("sum of {} × {}", self.parties, self.share.name())
    }
    fn variance(&self, len: usize) -> f64 {
        self.parties as f64 * self.share.variance(len)
    }
}

/// Rounded continuous Gaussian with standard deviation `sigma` (upstream `get_gaussian_vector`).
pub fn gaussian(rng: &mut FheRng, sigma: f64) -> i64 {
    Normal::new(0.0, sigma).unwrap().sample(rng).round() as i64
}

/// Uniform in `[-(q-1)/2, (q-1)/2]`.
pub fn uniform_mod(rng: &mut FheRng, q: i64) -> i64 {
    let half = q / 2;
    rng.random_range(-half..=half)
}

/// Which distribution is used for each secret or noise term of the scheme.
///
/// [`KeyConfig::upstream`] reproduces the FINAL reference code exactly.
pub struct KeyConfig {
    /// MNTRU secret matrix `F` (entries), or the LWE secret `s`.
    pub base_secret: Arc<dyn KeyDistribution>,
    /// `f′` in the NGS secret `f = 1 + t·f′`.
    pub boot_secret: Arc<dyn KeyDistribution>,
    /// Noise `g` in every NGS encryption (bootstrapping key).
    pub ngs_noise: Arc<dyn KeyDistribution>,
    /// Noise in MNTRU encryptions and in the MNTRU key-switching key.
    pub mntru_noise: Arc<dyn KeyDistribution>,
    /// Standard deviation of the Gaussian noise of LWE encryptions and of the LWE key-switching key.
    pub lwe_stdev: f64,
}

impl KeyConfig {
    /// The distributions of the upstream C++ code: uniform ternary everywhere, binary LWE secret.
    pub fn upstream(kind: crate::params::BaseKind) -> Self {
        let base_secret: Arc<dyn KeyDistribution> = match kind {
            crate::params::BaseKind::Lwe => Arc::new(Binary),
            crate::params::BaseKind::Ntru => Arc::new(UniformTernary),
        };
        KeyConfig {
            base_secret,
            boot_secret: Arc::new(UniformTernary),
            ngs_noise: Arc::new(UniformTernary),
            mntru_noise: Arc::new(UniformTernary),
            lwe_stdev: crate::params::E_STDEV,
        }
    }

    /// The distributions described in the paper (§2.4): ternary with `P(0) = 1/2`.
    pub fn paper(kind: crate::params::BaseKind) -> Self {
        let base_secret: Arc<dyn KeyDistribution> = match kind {
            crate::params::BaseKind::Lwe => Arc::new(Binary),
            crate::params::BaseKind::Ntru => Arc::new(HalfZeroTernary),
        };
        KeyConfig {
            base_secret,
            boot_secret: Arc::new(HalfZeroTernary),
            ngs_noise: Arc::new(HalfZeroTernary),
            mntru_noise: Arc::new(HalfZeroTernary),
            lwe_stdev: crate::params::E_STDEV,
        }
    }

    /// Emulation of the keys produced by a naive additive DKG among `parties` parties.
    ///
    /// Every party contributes a uniform-ternary share of `f′` and of each NTRU noise term, and a
    /// Gaussian share of each LWE error, so these become sums of `parties` samples
    /// (`f = 1 + t·Σ f′ᵢ` is still resampled until invertible). The base secrets `s` (binary) and `F` (ternary)
    /// keep their single-key distribution: the binary/ternary CMux needs it, so a threshold scheme must
    /// produce them with a prescribed distribution (approach 2 in RESEARCH_PLAN.md §2.4).
    /// `parties = 1` is identical to [`KeyConfig::upstream`].
    pub fn threshold_emulated(kind: crate::params::BaseKind, parties: usize) -> Self {
        assert!(parties >= 1);
        let sum = || -> Arc<dyn KeyDistribution> {
            if parties == 1 {
                Arc::new(UniformTernary)
            } else {
                Arc::new(SumOfShares { parties, share: Arc::new(UniformTernary) })
            }
        };
        KeyConfig {
            boot_secret: sum(),
            ngs_noise: sum(),
            mntru_noise: sum(),
            lwe_stdev: crate::params::E_STDEV * (parties as f64).sqrt(),
            ..Self::upstream(kind)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_weight_has_exact_weight() {
        let mut rng = seeded_rng(3);
        for h in [0, 1, 32, 192, 1024] {
            let v = FixedWeightTernary { h }.sample(&mut rng, 1024);
            assert_eq!(v.iter().filter(|&&x| x != 0).count(), h);
            assert!(v.iter().all(|&x| (-1..=1).contains(&x)));
        }
    }

    #[test]
    fn sum_of_shares_variance() {
        let mut rng = seeded_rng(5);
        let n = 200_000;
        for parties in [1, 4, 16] {
            let d = SumOfShares { parties, share: Arc::new(UniformTernary) };
            let v = d.sample(&mut rng, n);
            let m2 = v.iter().map(|&x| (x * x) as f64).sum::<f64>() / n as f64;
            assert!((m2 / d.variance(n) - 1.0).abs() < 0.02, "P={parties}: {m2}");
            assert!(v.iter().all(|x| x.unsigned_abs() as usize <= parties));
        }
    }

    #[test]
    fn empirical_variances() {
        let mut rng = seeded_rng(4);
        let n = 200_000;
        let dists: [&dyn KeyDistribution; 3] = [&UniformTernary, &HalfZeroTernary, &Binary];
        for d in dists {
            let v = d.sample(&mut rng, n);
            let m2 = v.iter().map(|&x| (x * x) as f64).sum::<f64>() / n as f64;
            assert!((m2 - d.variance(n)).abs() < 0.01, "{}: {m2}", d.name());
        }
    }
}
