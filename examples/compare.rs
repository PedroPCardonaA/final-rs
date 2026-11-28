//! Full-NTRU FINAL (MNTRU + NGS) vs mixed FINAL (LWE + NGS) under an emulated naive additive DKG
//! with `P` parties (see `KeyConfig::threshold_emulated`): how the refreshed noise and the failure
//! probability grow with `P` when the parameters are kept unchanged.
//!
//! ```text
//! cargo run --release --example compare -- [--parties 1,2,4,8,16] [--trials 300] [--scheme lwe|ntru|both]
//!                                          [--params sec128|final2022] [--seed S]
//! ```
//! `--params` defaults to the 128-bit sets (`sec128`).

use std::time::Instant;

use final_rs::experiment::{GateScheme, NandReport, run_nand_trials};
use final_rs::sampler::seeded_rng;
use final_rs::{BaseKind, KeyConfig, ParamSet, Params, SchemeLwe, SchemeNtru};

fn row<S: GateScheme>(s: &S, parties: usize, f: &[i32], keygen_s: f64, r: &NandReport) {
    let f_var = f.iter().map(|&x| (x as f64).powi(2)).sum::<f64>() / f.len() as f64;
    println!(
        "| {} | {} | {:.1} | {:.2} | {:.1} | {}/{} | {:.2} ms | {:.1} s |",
        parties,
        s.variant(),
        f_var,
        r.noise.std.log2(),
        r.noise.failure_probability(s.params().q).log2(),
        r.errors,
        r.trials,
        r.ms_per_gate,
        keygen_s,
    );
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |flag: &str| args.iter().position(|a| a == flag).and_then(|i| args.get(i + 1)).cloned();
    let parties: Vec<usize> = get("--parties")
        .unwrap_or_else(|| "1,2,4,8,16".into())
        .split(',')
        .map(|x| x.trim().parse().expect("--parties: comma-separated integers"))
        .collect();
    let trials: usize = get("--trials").and_then(|s| s.parse().ok()).unwrap_or(300);
    let which = get("--scheme").unwrap_or_else(|| "both".into());
    let seed: u64 = get("--seed").and_then(|s| s.parse().ok()).unwrap_or(1);
    let set = get("--params")
        .map(|s| ParamSet::from_name(&s).expect("--params: sec128 or final2022"))
        .unwrap_or_default();

    println!(
        "Full-NTRU vs mixed FINAL, emulated additive DKG, {trials} NAND gates per row, parameters: {}\n",
        set.name()
    );
    println!("| P | variant | ‖f‖²/N | log2 σ | p_fail (log2) | errors | time/gate | keygen |");
    println!("|---|---|---|---|---|---|---|---|");
    for &p in &parties {
        if which == "lwe" || which == "both" {
            let t = Instant::now();
            let s = SchemeLwe::with_params(
                &KeyConfig::threshold_emulated(BaseKind::Lwe, p),
                Params::for_kind(BaseKind::Lwe, set),
                seeded_rng(seed * 1000 + p as u64),
            );
            let kg = t.elapsed().as_secs_f64();
            let r = run_nand_trials(&s, trials, 7);
            row(&s, p, &s.boot_key().f, kg, &r);
        }
        if which == "ntru" || which == "both" {
            let t = Instant::now();
            let s = SchemeNtru::with_params(
                &KeyConfig::threshold_emulated(BaseKind::Ntru, p),
                Params::for_kind(BaseKind::Ntru, set),
                seeded_rng(seed * 1000 + p as u64),
            );
            let kg = t.elapsed().as_secs_f64();
            let r = run_nand_trials(&s, trials, 7);
            row(&s, p, &s.boot_key().f, kg, &r);
        }
    }
}
