//! End-to-end correctness of the homomorphic gates (mirrors upstream `test.cpp`), with the default
//! 128-bit parameters ([`final_rs::ParamSet::Sec128`]).
//!
//! The number of trials per (gate, input) pair is `FINAL_TEST_TRIALS` (default 10); the composition
//! chains run `20·FINAL_TEST_TRIALS` sequential gates, so every gate's output is fed back into a
//! bootstrap.

use final_rs::sampler::seeded_rng;
use final_rs::{BaseKind, KeyConfig, LweCiphertext, MntruCiphertext, SchemeLwe, SchemeNtru};
use rand::RngExt;

fn trials() -> usize {
    std::env::var("FINAL_TEST_TRIALS").ok().and_then(|s| s.parse().ok()).unwrap_or(10)
}

type Gate = (&'static str, fn(i64, i64) -> i64);

const GATES: [Gate; 4] = [
    ("NAND", |a, b| 1 - (a & b)),
    ("AND", |a, b| a & b),
    ("OR", |a, b| a | b),
    ("XOR", |a, b| a ^ b),
];

macro_rules! gate_suite {
    ($name:ident, $scheme:ty, $ct:ty, $config:expr, $seed:expr) => {
        #[test]
        fn $name() {
            let s = <$scheme>::new(&$config, seeded_rng($seed));
            let apply = |g: &str, x: &$ct, y: &$ct| -> $ct {
                match g {
                    "NAND" => s.nand(x, y),
                    "AND" => s.and(x, y),
                    "OR" => s.or(x, y),
                    "XOR" => s.xor(x, y),
                    _ => unreachable!(),
                }
            };
            // fresh encryptions decrypt correctly
            for m in [0, 1] {
                assert_eq!(s.decrypt(&s.encrypt(m)), m);
                assert_eq!(s.decrypt(&s.not(&s.encrypt(m))), 1 - m);
            }
            // truth tables
            for (g, f) in GATES {
                for a in [0, 1] {
                    for b in [0, 1] {
                        for _ in 0..trials() {
                            let out = apply(g, &s.encrypt(a), &s.encrypt(b));
                            assert_eq!(s.decrypt(&out), f(a, b), "{g}({a},{b})");
                        }
                    }
                }
            }
            // composition: out = g(out, fresh) repeatedly, including NOT
            let mut rng = seeded_rng($seed + 100);
            for (g, f) in GATES {
                let mut m = rng.random_range(0..=1i64);
                let mut ct = s.encrypt(m);
                for step in 0..20 * trials() {
                    let b = rng.random_range(0..=1i64);
                    let fresh = s.encrypt(b);
                    ct = apply(g, &ct, &fresh);
                    m = f(m, b);
                    if step % 3 == 0 {
                        ct = s.not(&ct);
                        m = 1 - m;
                    }
                    assert_eq!(s.decrypt(&ct), m, "composed {g} at step {step}");
                }
            }
        }
    };
}

// Default (128-bit) parameters with the upstream key distribution and with the one described in the paper.
gate_suite!(lwe_gates, SchemeLwe, LweCiphertext, KeyConfig::upstream(BaseKind::Lwe), 1);
gate_suite!(ntru_gates, SchemeNtru, MntruCiphertext, KeyConfig::upstream(BaseKind::Ntru), 2);
gate_suite!(lwe_gates_paper_dist, SchemeLwe, LweCiphertext, KeyConfig::paper(BaseKind::Lwe), 3);
gate_suite!(ntru_gates_paper_dist, SchemeNtru, MntruCiphertext, KeyConfig::paper(BaseKind::Ntru), 4);

/// Custom parameter sets (`Params::custom`): another NGS modulus (the largest prime below `2^21`) and an
/// empty second block. A short chain of gates, every output fed back into a bootstrap.
#[test]
fn custom_params_gates() {
    use final_rs::Params;
    const Q_21: i64 = 2_097_143;
    let lwe = [
        Params::custom(BaseKind::Lwe, 92_683, 680, Q_21, [(3, 210), (4, 470)]),
        Params::custom(BaseKind::Lwe, 92_683, 680, final_rs::params::Q_BOOT, [(3, 680), (4, 0)]),
    ];
    for (i, p) in lwe.into_iter().enumerate() {
        let s = SchemeLwe::with_params(&KeyConfig::upstream(BaseKind::Lwe), p, seeded_rng(20 + i as u64));
        chain(|m| s.encrypt(m), |x, y| s.nand(x, y), |c| s.decrypt(c));
    }
    let p = Params::custom(BaseKind::Ntru, 131_071, 820, Q_21, [(3, 770), (4, 50)]);
    let s = SchemeNtru::with_params(&KeyConfig::upstream(BaseKind::Ntru), p, seeded_rng(30));
    chain(|m| s.encrypt(m), |x, y| s.nand(x, y), |c| s.decrypt(c));
}

fn chain<C>(enc: impl Fn(i64) -> C, nand: impl Fn(&C, &C) -> C, dec: impl Fn(&C) -> i64) {
    let mut rng = seeded_rng(99);
    let mut m = 1i64;
    let mut ct = enc(m);
    for step in 0..10 * trials() {
        let b = rng.random_range(0..=1i64);
        ct = nand(&ct, &enc(b));
        m = 1 - (m & b);
        assert_eq!(dec(&ct), m, "step {step}");
    }
}
