//! Reproduce Table 2 of FINAL (ePrint 2022/074) on this machine.
//!
//! ```text
//! cargo run --release --example replicate -- [--trials 1000] [--scheme lwe|ntru|both] [--dist upstream|paper] [--seed S]
//! ```
//! For timings comparable with the paper (single core), pin the process: `taskset -c 0 …`.

use std::time::Instant;

use final_rs::experiment::{NandReport, run_nand_trials};
use final_rs::sampler::{os_rng, seeded_rng};
use final_rs::{BaseKind, KeyConfig, Params, SchemeLwe, SchemeNtru};

fn mib(b: usize) -> f64 {
    b as f64 / (1024.0 * 1024.0)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |flag: &str| args.iter().position(|a| a == flag).and_then(|i| args.get(i + 1)).cloned();
    let trials: usize = get("--trials").and_then(|s| s.parse().ok()).unwrap_or(1000);
    let which = get("--scheme").unwrap_or_else(|| "both".into());
    let dist = get("--dist").unwrap_or_else(|| "upstream".into());
    let seed: Option<u64> = get("--seed").and_then(|s| s.parse().ok());
    let rng = || seed.map(seeded_rng).unwrap_or_else(os_rng);
    let config = |k| match dist.as_str() {
        "paper" => KeyConfig::paper(k),
        _ => KeyConfig::upstream(k),
    };

    println!("FINAL replication — {trials} NAND gates per scheme, key distribution: {dist}\n");
    let mut rows: Vec<(&str, Params, f64, NandReport)> = Vec::new();
    if which == "lwe" || which == "both" {
        let t = Instant::now();
        let s = SchemeLwe::new(&config(BaseKind::Lwe), rng());
        let kg = t.elapsed().as_secs_f64();
        rows.push(("LWE", Params::lwe(), kg, run_nand_trials(&s, trials, 7)));
    }
    if which == "ntru" || which == "both" {
        let t = Instant::now();
        let s = SchemeNtru::new(&config(BaseKind::Ntru), rng());
        let kg = t.elapsed().as_secs_f64();
        rows.push(("MNTRU", Params::ntru(), kg, run_nand_trials(&s, trials, 7)));
    }

    println!("| Scheme | KSK (MB) | BSK (MB) | Mult. in R_Q | FFTs | Time/gate | log2 σ | p_fail (log2) | errors | keygen |");
    println!("|---|---|---|---|---|---|---|---|---|---|");
    for (name, p, kg, r) in &rows {
        println!(
            "| {} | {:.1} | {:.1} | {} (theory {}) | {} (theory {}) | {:.2} ms | {:.2} | {:.1} | {}/{} | {:.1} s |",
            name,
            mib(p.ksk_bytes()),
            mib(p.bsk_bytes()),
            r.mults,
            p.ring_mults_per_bootstrap(),
            r.ffts,
            p.ffts_per_bootstrap(),
            r.ms_per_gate,
            r.noise.std.log2(),
            r.noise.failure_probability(p.q).log2(),
            r.errors,
            r.trials,
            kg,
        );
    }
    println!("\nPaper (3.1 GHz Core i5, 1 core): LWE 26.3/13 MB, 3330 mults, 3940 FFTs, 48 ms, log2 σ = 9.46, p < 2^-52");
    println!("                                 MNTRU 34.4/43 MB, 11000 mults, 6300 FFTs, 92 ms, log2 σ = 9.85, p < 2^-60");
    println!("                                 TFHE 40/31 MB, 7560 mults, 6300 FFTs, 66 ms");
    for (name, _, _, r) in &rows {
        println!(
            "{} noise: mean {:.1}, std {:.1}, max |e| {} over {} samples",
            name, r.noise.mean, r.noise.std, r.noise.max_abs, r.noise.samples
        );
    }
}
