//! Shared measurement harness for the examples: NAND-gate timing, refreshed-noise statistics and
//! operation counts, for either base scheme.

use std::time::Instant;

use rand::RngExt;

use crate::bootstrap::NoiseStats;
use crate::fft::Fft;
use crate::lwe::{LweCiphertext, SchemeLwe};
use crate::mntru::{MntruCiphertext, SchemeNtru};
use crate::params::Params;
use crate::sampler::seeded_rng;

/// The operations of a FINAL variant that the experiments need.
pub trait GateScheme {
    type Ct;
    /// Short name of the variant.
    fn variant(&self) -> &'static str;
    fn params(&self) -> &Params;
    fn fft(&self) -> &Fft;
    fn encrypt(&self, m: i64) -> Self::Ct;
    fn decrypt(&self, ct: &Self::Ct) -> i64;
    fn noise(&self, ct: &Self::Ct, m: i64) -> i64;
    fn nand(&self, x: &Self::Ct, y: &Self::Ct) -> Self::Ct;
}

macro_rules! impl_gate_scheme {
    ($scheme:ty, $ct:ty, $name:expr) => {
        impl GateScheme for $scheme {
            type Ct = $ct;
            fn variant(&self) -> &'static str {
                $name
            }
            fn params(&self) -> &Params {
                &self.params
            }
            fn fft(&self) -> &Fft {
                &self.fft
            }
            fn encrypt(&self, m: i64) -> $ct {
                <$scheme>::encrypt(self, m)
            }
            fn decrypt(&self, ct: &$ct) -> i64 {
                <$scheme>::decrypt(self, ct)
            }
            fn noise(&self, ct: &$ct, m: i64) -> i64 {
                <$scheme>::noise(self, ct, m)
            }
            fn nand(&self, x: &$ct, y: &$ct) -> $ct {
                <$scheme>::nand(self, x, y)
            }
        }
    };
}

impl_gate_scheme!(SchemeLwe, LweCiphertext, "mixed (LWE+NGS)");
impl_gate_scheme!(SchemeNtru, MntruCiphertext, "full-NTRU (MNTRU+NGS)");

/// Result of [`run_nand_trials`].
#[derive(Clone, Debug)]
pub struct NandReport {
    /// Ring multiplications and FFTs measured on one bootstrap.
    pub mults: u64,
    pub ffts: u64,
    pub ms_per_gate: f64,
    /// Noise of the refreshed (NAND output) ciphertexts.
    pub noise: NoiseStats,
    pub errors: usize,
    pub trials: usize,
}

/// Run `trials` NAND gates on random inputs (input RNG seeded with `input_seed`) and record time,
/// output noise and decryption errors. Encryption happens before the timed loop.
pub fn run_nand_trials<S: GateScheme>(s: &S, trials: usize, input_seed: u64) -> NandReport {
    let mut rng = seeded_rng(input_seed);
    let (x, y) = (s.encrypt(1), s.encrypt(1));
    s.fft().counters.reset();
    let _ = s.nand(&x, &y);
    let (mults, ffts) = (s.fft().counters.mults.get(), s.fft().counters.ffts());

    let inputs: Vec<_> = (0..trials)
        .map(|_| {
            let (a, b) = (rng.random_range(0..=1i64), rng.random_range(0..=1i64));
            (a, b, s.encrypt(a), s.encrypt(b))
        })
        .collect();
    let t0 = Instant::now();
    let outs: Vec<_> = inputs.iter().map(|(_, _, x, y)| s.nand(x, y)).collect();
    let ms_per_gate = t0.elapsed().as_secs_f64() * 1e3 / trials as f64;

    let mut noise = Vec::with_capacity(trials);
    let mut errors = 0;
    for ((a, b, _, _), ct) in inputs.iter().zip(&outs) {
        let m = 1 - (a & b);
        errors += (s.decrypt(ct) != m) as usize;
        noise.push(s.noise(ct, m));
    }
    NandReport {
        mults,
        ffts,
        ms_per_gate,
        noise: NoiseStats::from_samples(&noise),
        errors,
        trials,
    }
}
