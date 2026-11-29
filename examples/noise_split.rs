//! Split the refreshed noise of NAND bootstraps by source (see `final_rs::noise_split`).
//!
//! ```text
//! cargo run --release --example noise_split -- [--scheme lwe|ntru|both] [--dist upstream|paper]
//!                                               [--params sec128|final2022] [--keys 4] [--trials 500] [--seed 1]
//! ```
//!
//! Inputs are chained: every NAND takes two earlier refreshed outputs, so the input noise is that of
//! bootstrapped ciphertexts, as in a real circuit.

use final_rs::noise_split::{NoiseSplit, SplitNand, SplitReport, Splitter};
use final_rs::sampler::seeded_rng;
use final_rs::{BaseKind, KeyConfig, ParamSet, Params, SchemeLwe, SchemeNtru};
use rand::RngExt;

fn run_chain<S: SplitNand>(s: &S, sp: &Splitter, trials: usize, seed: u64) -> Vec<NoiseSplit> {
    let mut rng = seeded_rng(seed);
    // warm-up: refresh a pool of fresh encryptions once, so that all measured inputs are bootstrapped
    let fresh: Vec<(i64, S::Ct)> = (0..8).map(|i| (i % 2, s.encrypt(i % 2))).collect();
    let mut pool: Vec<(i64, S::Ct)> = fresh
        .chunks(2)
        .flat_map(|c| {
            let (out, _) = s.nand_split(sp, &c[0].1, &c[1].1, c[0].0, c[1].0);
            let (out2, _) = s.nand_split(sp, &c[1].1, &c[0].1, c[1].0, c[0].0);
            [(1 - (c[0].0 & c[1].0), out), (1 - (c[0].0 & c[1].0), out2)]
        })
        .collect();
    let mut splits = Vec::with_capacity(trials);
    for _ in 0..trials {
        let i = rng.random_range(0..pool.len());
        let j = rng.random_range(0..pool.len());
        let ((a, x), (b, y)) = (pool[i].clone(), pool[j].clone());
        let (out, split) = s.nand_split(sp, &x, &y, a, b);
        splits.push(split);
        let k = rng.random_range(0..pool.len());
        pool[k] = (1 - (a & b), out);
    }
    splits
}

fn print_report(name: &str, r: &SplitReport, q: i64) {
    println!("| source | mean | σ | log2 σ | share of variance |");
    println!("|---|---|---|---|---|");
    for t in &r.terms {
        let l = if t.std > 0.0 { format!("{:.2}", t.std.log2()) } else { "–".into() };
        println!("| {} | {:.1} | {:.1} | {} | {:.1}% |", t.name, t.mean, t.std, l, 100.0 * t.share);
    }
    println!("| **total (measured)** | {:.1} | {:.1} | {:.2} | Σ Var / Var = {:.3} |", r.total.mean, r.total.std, r.total.std.log2(), r.var_ratio);
    println!();
    println!(
        "{name}: input side σ(e_in) = 2^{:.2}, σ(e_2N) = 2^{:.2}, σ(sum) = 2^{:.2}; min margin {:.0} (nominal q/8 = {:.0});",
        r.std_in.log2(), r.std_2n.log2(), r.std_in_total.log2(), r.min_margin, q as f64 / 8.0
    );
    println!(
        "p_fail: FINAL's erfc(q/16σ√2) = 2^{:.1}, Gaussian on the input side P(|e_in+e_2N| > q/8) = 2^{:.1}; {} errors; max residual {:.1e}.\n",
        r.p_fail_paper.log2(), r.p_fail_input.log2(), r.errors, r.max_residual
    );
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |flag: &str| args.iter().position(|a| a == flag).and_then(|i| args.get(i + 1)).cloned();
    let which = get("--scheme").unwrap_or_else(|| "both".into());
    let dist = get("--dist").unwrap_or_else(|| "upstream".into());
    let set = get("--params").map(|s| ParamSet::from_name(&s).expect("--params: final2022 or sec128")).unwrap_or(ParamSet::Sec128);
    let keys: usize = get("--keys").and_then(|s| s.parse().ok()).unwrap_or(4);
    let trials: usize = get("--trials").and_then(|s| s.parse().ok()).unwrap_or(500);
    let seed: u64 = get("--seed").and_then(|s| s.parse().ok()).unwrap_or(1);
    let config = |k| if dist == "paper" { KeyConfig::paper(k) } else { KeyConfig::upstream(k) };

    println!("# Noise split by source — {keys} key sets × {trials} chained NANDs, key distribution: {dist}, parameters: {}\n", set.name());
    for (kind, name) in [(BaseKind::Lwe, "LWE"), (BaseKind::Ntru, "MNTRU")] {
        if !(which == "both" || (which == "lwe") == (kind == BaseKind::Lwe)) {
            continue;
        }
        let p = Params::for_kind(kind, set);
        let mut all = Vec::new();
        let mut per_key = Vec::new();
        for k in 0..keys as u64 {
            let rng = seeded_rng(seed * 1000 + k);
            let splits = match kind {
                BaseKind::Lwe => {
                    let s = SchemeLwe::with_params(&config(kind), p.clone(), rng);
                    run_chain(&s, &Splitter::lwe(&s), trials, seed + k)
                }
                BaseKind::Ntru => {
                    let s = SchemeNtru::with_params(&config(kind), p.clone(), rng);
                    run_chain(&s, &Splitter::ntru(&s), trials, seed + k)
                }
            };
            per_key.push(SplitReport::new(&splits, p.q));
            all.extend(splits);
        }
        println!("## {name} (n = {}, q = {})\n", p.n, p.q);
        println!("### Pooled over the key sets\n");
        print_report(name, &SplitReport::new(&all, p.q), p.q);
        println!("### Per key set\n");
        println!("| key set | log2 σ total | log2 σ BSK | log2 σ KSK | log2 σ rounding | log2 σ(e_in+e_2N) | p_fail FINAL | p_fail input side |");
        println!("|---|---|---|---|---|---|---|---|");
        for (k, r) in per_key.iter().enumerate() {
            let var = |names: &[&str]| -> f64 {
                r.terms.iter().filter(|t| names.iter().any(|n| t.name.starts_with(n))).map(|t| t.std * t.std).sum::<f64>().sqrt().log2()
            };
            println!(
                "| {k} | {:.2} | {:.2} | {:.2} | {:.2} | {:.2} | 2^{:.1} | 2^{:.1} |",
                r.total.std.log2(), var(&["BSK"]), var(&["KSK"]), var(&["Q→q"]), r.std_in_total.log2(),
                r.p_fail_paper.log2(), r.p_fail_input.log2()
            );
        }
        println!();
    }
}
