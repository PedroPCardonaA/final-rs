//! # final-rs
//!
//! A safe-Rust re-implementation of **FINAL** (Bonte, Iliashenko, Park, Pereira, Smart,
//! *FINAL: Faster FHE instantiated with NTRU and LWE*, ePrint 2022/074), written to
//! replicate the paper's results and to experiment with other secret-key distributions.
//!
//! * [`params`]: parameter sets: Table 1 of the paper and the default 128-bit sets.
//! * [`sampler`]: the [`sampler::KeyDistribution`] trait and samplers.
//! * [`fft`]: negacyclic FFT on top of Zama's `tfhe-fft`.
//! * [`ngs`]: the NGS accumulator scheme and its external product.
//! * [`lwe`], [`mntru`]: the two base schemes, with bootstrapping and binary gates.
//!
//! The implementation follows the upstream C++ code (<https://github.com/KULeuven-COSIC/FINAL>)
//! function by function. The default parameters differ from the paper's Table 1 only in the base dimension `n`
//! (see [`params::ParamSet`]).
//!
//! ```no_run
//! use std::sync::Arc;
//! use final_rs::{BaseKind, KeyConfig, SchemeNtru, sampler::*};
//!
//! let mut cfg = KeyConfig::upstream(BaseKind::Ntru);
//! cfg.boot_secret = Arc::new(FixedWeightTernary { h: 256 }); // f = 1 + 4·f′ with |f′|₀ = 256
//! let s = SchemeNtru::new(&cfg, os_rng());
//! let (x, y) = (s.encrypt(1), s.encrypt(0));
//! assert_eq!(s.decrypt(&s.nand(&x, &y)), 1);
//! ```

#![forbid(unsafe_code)]

pub mod bootstrap;
pub mod experiment;
pub mod fft;
pub mod lwe;
pub mod mntru;
pub mod ngs;
pub mod noise_split;
pub mod params;
pub mod ring;
pub mod sampler;

pub use bootstrap::NoiseStats;
pub use lwe::{LweCiphertext, SchemeLwe};
pub use mntru::{MntruCiphertext, SchemeNtru};
pub use params::{BaseKind, ParamSet, Params};
pub use sampler::KeyConfig;
