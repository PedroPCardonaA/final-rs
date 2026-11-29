# final-rs

> **Personal experimentation only.** This is an unofficial, independent Rust port of FINAL, written
> for my own further experiments (key distributions, noise, threshold variants). It is **not** the
> reference implementation. It is not affiliated with or endorsed by the FINAL authors or KU Leuven,
> has not been audited, and must not be used to protect real data.

## Attribution

All of the cryptography here is the work of the FINAL authors. This repository only re-implements it.

- **Scheme (paper).** Charlotte Bonte, Ilia Iliashenko, Jeongeun Park, Hilder V. L. Pereira and
  Nigel P. Smart, *"FINAL: Faster FHE instantiated with NTRU and LWE"*, Advances in Cryptology –
  ASIACRYPT 2022. IACR ePrint [2022/074](https://eprint.iacr.org/2022/074).
- **Reference implementation (C++).** [KULeuven-COSIC/FINAL](https://github.com/KULeuven-COSIC/FINAL),
  © 2022 KU Leuven – COSIC, MIT License. `final-rs` follows that code function by function: the
  parameters, key distributions, gadget decompositions and modulus-switching rules are taken from it.
  The upstream copyright and permission notice are kept in [`LICENSE`](LICENSE).
- **FFT.** Zama's [`tfhe-fft`](https://github.com/zama-ai/tfhe-rs) crate.

If you use FINAL, cite the paper above and the original C++ code, not this repository.

## What it is

A safe-Rust (`#![forbid(unsafe_code)]`) re-implementation of both FINAL variants:

- **mixed:** LWE base scheme + NGS (NTRU) bootstrapping accumulator;
- **full-NTRU:** matrix-NTRU (MNTRU) base scheme + NGS.

In my runs it reproduces the paper's operation counts (Table 2), key sizes and refreshed-noise
estimates. It also makes the secret-key distribution pluggable (`KeyDistribution` trait), so other
distributions can be tried. Small deviations of the upstream code from the paper text (ternary
distribution, truncation in the modulus switch) are reproduced on purpose, and the paper's version is
available through `KeyConfig::paper`.

**Default parameters differ from the paper.** The paper's Table 1 is below 128 bits under current estimators
for two configurations. By default, `final-rs` uses a 128-bit set with a larger base dimension `n` (see
[Parameter sets and security level](#parameter-sets-and-security-level)). The paper's set is still available as
`ParamSet::Final2022` (`--params final2022`) for replication.

## Parameter sets and security level

| Set | LWE (mixed) | MNTRU (full-NTRU) | Everything else |
|---|---|---|---|
| `final2022` (paper, Table 1) | n = 610, blocks (8, 140) / (16, 470) | n = 800, blocks (8, 750) / (16, 50) | q = 92683 (LWE), 2¹⁷−1 (MNTRU); N = 1024, Q = 912829, σ = 4.39 |
| `sec128` (**default**) | n = 680, blocks (8, 210) / (16, 470) | n = 820, blocks (8, 770) / (16, 50) | identical |

**How security is measured.**
- Two estimators are used:
  - [lattice-estimator](https://github.com/malb/lattice-estimator), reported both in its native cost model and in
    FINAL's cost model `0.292β + 16.4 + log₂(8d)`;
  - Ducas–van Woerden's [NTRUFatigue](https://github.com/WvanWoerden/NTRUFatigue), which models dense-sublattice
    discovery (DSD) in NTRU lattices.
- The level of a configuration is the **minimum over all attacks, tools and cost models**.
- Reproduce with [`scripts/security_128.sage`](scripts/security_128.sage).

| Configuration | `final2022` | `sec128` | Cheapest attack |
|---|---|---|---|
| LWE base scheme and LWE KSK (binary s) | **118.6** ✗ | 131.2 | dual-hybrid (lattice-estimator, native cost) |
| MNTRU, uniform ternary keys (`KeyConfig::upstream`) | 134.8 | 139.0 | DSD (lattice-estimator) |
| MNTRU, P(0) = 1/2 ternary keys (`KeyConfig::paper`) | **127.2** ✗ | 131.4 | DSD (NTRUFatigue) |
| MNTRU KSK, one column of F seen as LWE | 140.5 | 143.8 | dual-hybrid |
| NGS accumulator, uniform ternary f′, g | 136.3 | 136.3 | DSD, FINAL's plain-ternary model (NTRUFatigue)\* |
| NGS accumulator, P(0) = 1/2 ternary f′, g | 128.5 | 128.5 | same\* |

\* FINAL's own model treats the NGS key as a plain ternary key, which is conservative. The real key `f = 1 + 4f′`
is best attacked through the inhomogeneous instance `4h·f′ − g = −h`, and that costs 156.8 (uniform ternary) and
152.9 (P(0) = 1/2) in native cost. The NGS parameters are the same in both sets.

**What changes in practice.** Only `n` grows, and the extra coefficients go into the bootstrapping block with
base 8, so the refreshed noise stays at the level of Table 1.

Measured with 1000 NANDs, back to back on one core:

| | n | KSK / BSK (MB) | Mult. in R_Q | FFTs | Time / gate | log₂ σ | Errors |
|---|---|---|---|---|---|---|---|
| LWE `final2022` | 610 | 26.3 / 13.0 | 3330 | 3940 | 16.12 ms | 9.49 | 0 / 1000 |
| LWE `sec128` | 680 | 29.3 / 14.9 | 3820 | 4500 | 18.19 ms (+13%) | 9.49 | 0 / 1000 |
| MNTRU `final2022` | 800 | 34.4 / 43.0 | 11000 | 6300 | 30.00 ms | 9.85 | 0 / 1000 |
| MNTRU `sec128` | 820 | 35.2 / 44.1 | 11280 | 6460 | 30.37 ms (+1%) | 9.86 | 0 / 1000 |

Over 3 key sets each with `sec128`, log₂ σ was:
- LWE: 9.50 / 9.50 / 9.50 (upstream keys) and 9.38–9.42 (paper keys);
- MNTRU: 9.83–9.90 (upstream keys) and 9.63–9.71 (paper keys).

With upstream keys this is within the spread of the Table 1 key sets below (LWE 9.43–9.56, MNTRU 9.80–9.94).
With paper keys, LWE is about 0.05 bit above its Table 1 range (9.31–9.37).

## Results compared with the paper

All results in this section use the paper's Table 1 parameters (`--params final2022`), which is what the paper
measured. The `sec128` sets are compared with them in the previous section.

These are my own measurements. The "Paper" values are copied from Tables 1–2 and the noise analysis of
Bonte et al. (2022). Upstream C++ means the unmodified [KULeuven-COSIC/FINAL](https://github.com/KULeuven-COSIC/FINAL)
code, rebuilt and run on the same machine as `final-rs`.

**Setup:**
- my machine: Intel Core Ultra 7 255H, one pinned core (`taskset`), Rust 1.100, GCC 16.2;
- the paper's machine: 3.1 GHz Core i5, one core;
- default key distribution (`KeyConfig::upstream`), 1000 NAND gates + bootstraps per scheme.

### Exact quantities

| Quantity | Paper LWE | final-rs LWE | Paper MNTRU | final-rs MNTRU |
|---|---|---|---|---|
| KSK / BSK size (MB) | 26.3 / 13 | 26.3 / 13.0 | 34.4 / 43 | 34.4 / 43.0 |
| Mult. in R_Q per bootstrap | 3330 | 3330 | 11000 | 11000\* |
| FFTs per bootstrap | 3940 | 3940 | 6300 | 6300\* |
| Gate errors | – | 0 / 1000 | – | 0 / 1000 |

\* Theoretical count. The counters measure 10986 / 6292 because coefficients that switch to 0 are
skipped, exactly as the upstream code does.

### Refreshed noise and failure probability

The failure probability is `p_fail = erfc(q / (16 σ √2))`, the paper's bound.

| | Paper log₂ σ | final-rs, 1000 gates (1 key set) | final-rs over key sets (500 gates each) | p_fail over key sets |
|---|---|---|---|---|
| LWE | 9.46 (p < 2⁻⁵²) | 9.54 | 9.43 – 9.56 (6 key sets) | 2⁻⁵⁴ … 2⁻⁴⁶ |
| MNTRU | 9.85 (p < 2⁻⁶⁰) | 9.87 | 9.80 – 9.94 (4 key sets) | 2⁻⁶⁴ … 2⁻⁵⁴ |

The noise matches the paper to within about 0.1 bit. σ varies between key sets by more than the
sampling error, and `p_fail` is very steep in σ. So the paper's `p < 2⁻⁵²` for LWE holds for some key
sets but not for all of them. With the distribution written in the paper (`--dist paper`, ternary with
`P(0) = 1/2`), LWE gives log₂ σ = 9.31 – 9.37 and p_fail = 2⁻⁶³ … 2⁻⁵⁹ (3 key sets).

### Noise by source

`src/noise_split.rs` decomposes the noise of every refreshed ciphertext exactly, using the secret keys
(the identity holds to about 1e-9; see the module documentation for the formulas). The run below covers
4 key sets × 500 chained NAND gates at the 128-bit parameters, with upstream key distributions:

| Source | LWE log₂ σ (share of variance) | MNTRU log₂ σ (share) |
|---|---|---|
| BSK noise `g_j`, `B = 8` block | 7.79 (9%) | 9.74 (83%) |
| BSK noise `g_j`, `B = 16` block | 9.19 (64%) | 8.56 (16%) |
| KSK error | 8.56 (27%) | 6.06 (0.5%) |
| rounding `Q → q`, times `t·f′` | 4.91 (0.2%) | 4.93 (0.1%) |
| `f′` through the test vector, rounding times 1, encoding offset | < 4 (0%) | < 4 (0%) |
| **total (measured)** | **9.52** | **9.86** |

- The blind rotation dominates. In LWE it is mostly the 470 coefficients of the `B = 16` block; in MNTRU,
  the 770 coefficients of the `B = 8` block, whose ternary CMux doubles the noise per coefficient.
- The KSK error is a quarter of the LWE noise (Gaussian errors), but negligible for MNTRU (ternary noise).
- `f′` matters only through the rounding `Q → q`, which is negligible. Sparser keys (`--dist paper`) lower σ
  through the BSK noise `g_j`: LWE 9.35, MNTRU 9.68.
- Failure is decided at the input of the next bootstrap. There, the noise of two refreshed inputs adds up with the
  error of the switch `q → 2N`, which is not small: 2^8.9 (LWE) and 2^9.8 (MNTRU). A Gaussian estimate
  on the measured input-side error gives `p_fail` ≈ 2⁻⁶³ (LWE) and 2⁻⁷⁶ (MNTRU). FINAL's
  `erfc(q/(16σ√2))` gives 2⁻⁴⁸ and 2⁻⁵⁹, so the paper's formula is conservative.

To reproduce, run `cargo run --release --example noise_split -- --keys 4 --trials 500 [--dist paper]`.

### Time per NAND gate (gate + bootstrap)

Median [IQR] over 10 interleaved rounds × 300 gates. Each run is a fresh process pinned to one P-core; the order is shuffled
every round, and the clock is fixed at 2.0 GHz with turbo off. Ratios are computed per round.

| | Paper (3.1 GHz) | Upstream C++ (my machine) | final-rs, Table 1 | final-rs, 128-bit |
|---|---|---|---|---|
| TFHE (n = 630, N = 1024, ℓ = 3) | 66 ms | 36.4 ms [36.3, 36.5] | – | – |
| FINAL, LWE | 48 ms | 32.9 ms [32.0, 33.8] | 18.2 ms [18.2, 18.3] | 20.6 ms |
| FINAL, MNTRU | 92 ms | 61.6 ms [59.4, 61.7] | 33.7 ms [33.6, 33.7] | 33.9 ms |
| MNTRU / LWE | 1.92 | 1.87 | 1.85 | 1.65 |
| FINAL-LWE / TFHE | 0.73 | 0.90 [0.88, 0.93] | 0.50 | – |
| FINAL-MNTRU / TFHE | 1.39 | 1.69 [1.63, 1.70] | 0.93 | – |

**Notes on the timings:**
- Absolute times are not comparable with the paper, because the CPUs differ.
- The MNTRU/LWE ratio is reproduced.
- Run-to-run variance is small: the coefficient of variation is 0.2–1.6% for final-rs, 0.3% for TFHE and 3–3.6% for
  the C++ FINAL code. So the smaller FINAL-vs-TFHE lead in my C++ runs is systematic (CPU, compiler, FFTW planning), not noise.
- `final-rs` is about 1.8× faster than the upstream C++ with identical operation counts. I attribute this to `tfhe-fft`'s SIMD FFT.
- The ratios to TFHE in the `final-rs` column compare the Rust code with TFHE's C++ code, so they are only indicative.

To reproduce, run `cargo run --release --example replicate -- --trials 1000` and `--seed N` for the
key-set sweep. See [Usage](#usage).

## Dependencies

| Crate | Used for |
|---|---|
| [`tfhe-fft`](https://docs.rs/tfhe-fft) (Zama) | f64 FFT; the negacyclic folding/twisting is built on it in `src/fft.rs` |
| [`dyn-stack`](https://docs.rs/dyn-stack) | scratch memory required by `tfhe-fft` |
| [`rand`](https://docs.rs/rand), [`rand_chacha`](https://docs.rs/rand_chacha), [`rand_distr`](https://docs.rs/rand_distr) | ChaCha20 RNG, uniform and Gaussian sampling |
| [`libm`](https://docs.rs/libm) | `erfc` for failure probabilities |
| [`criterion`](https://docs.rs/criterion) (dev) | benchmarks |

Two pieces are written by hand, because no maintained crate supports these non-NTT-friendly moduli
(`2N ∤ Q−1` for `Q = 912829`), both in `src/ring.rs` and tested against schoolbook arithmetic:

- polynomial inversion in `Z_Q[X]/(X^N+1)` (extended Euclid);
- matrix inversion mod `q` (Gauss–Jordan).

The crate itself contains no `unsafe`. `tfhe-fft` uses `unsafe` internally for its SIMD kernels.

## Layout

| File | Contents | Upstream counterpart |
|---|---|---|
| `src/params.rs` | parameter sets (`final2022` = Table 1, `sec128` default), key sizes, op counts | `include/params.h` |
| `src/sampler.rs` | `KeyDistribution` trait, samplers, `KeyConfig` | `src/sampler.cpp` |
| `src/ring.rs` | mod reduction, base-3 decomposition, inverses | `params.h`, NTL calls |
| `src/fft.rs` | negacyclic FFT + op counters | `src/fft.cpp` |
| `src/ngs.rs` | NGS keys, vector encryption, external product | `keygen.cpp` (`enc_ngs`), `lwehe.cpp` |
| `src/bootstrap.rs` | rotation, accumulator finalisation, key-switch helpers, noise stats | – |
| `src/experiment.rs` | `GateScheme` trait + NAND timing/noise harness used by the examples | – |
| `src/noise_split.rs` | exact split of the refreshed noise by source, input-side failure margin | – |
| `src/lwe.rs` | LWE base scheme, KSK/BSK, bootstrap, gates | `lwehe.cpp`, `keygen.cpp` |
| `src/mntru.rs` | MNTRU base scheme, ternary CMux bootstrap, gates | `ntruhe.cpp`, `keygen.cpp` |
| `scripts/security_128.sage` | security estimates of both parameter sets (lattice-estimator + NTRUFatigue) | – |

## Usage

```sh
cargo test --lib                        # unit tests (FFT vs schoolbook, inverses, Table 1/2 counts…)
cargo test --test gates                 # all gates + compositions, both schemes and both key distributions, 128-bit parameters (~1.5 min)
FINAL_TEST_TRIALS=100 cargo test --test gates   # more trials

# Table 2 with the paper's parameters (pin to one core for single-thread timings)
taskset -c 0 cargo run --release --example replicate -- --trials 1000
#   --params final2022|sec128 (default final2022)   --scheme lwe|ntru|both   --dist upstream|paper   --seed N
taskset -c 0 cargo run --release --example replicate -- --params sec128 --trials 1000

# security estimates (Sage; clone lattice-estimator and NTRUFatigue first)
LATTICE_ESTIMATOR=../lattice-estimator NTRU_FATIGUE=../NTRUFatigue sage scripts/security_128.sage sec128

# full-NTRU vs mixed FINAL with emulated naively summed keys from P parties (experiment only; --params, default sec128)
taskset -c 0 cargo run --release --example compare -- --parties 1,2,4,8,16 --trials 300

# noise split by source (BSK, KSK, rounding, f′) and input-side failure margin
cargo run --release --example noise_split -- --keys 4 --trials 500   # --dist paper, --params, --scheme

taskset -c 0 cargo bench                # criterion: external products and NAND gates
```

### Changing the key distribution

```rust
use std::sync::Arc;
use final_rs::{KeyConfig, SchemeNtru, BaseKind, sampler::*};

let mut cfg = KeyConfig::upstream(BaseKind::Ntru);
cfg.boot_secret = Arc::new(FixedWeightTernary { h: 256 });   // f = 1 + 4·f′ with |f′|₀ = 256
let scheme = SchemeNtru::new(&cfg, os_rng());                // default 128-bit parameters

// the paper's Table 1 parameters instead
use final_rs::{ParamSet, Params};
let scheme = SchemeNtru::with_params(&cfg, Params::for_kind(BaseKind::Ntru, ParamSet::Final2022), os_rng());
```

`KeyConfig::upstream` reproduces the C++ code (uniform ternary). `KeyConfig::paper` uses the
distribution described in the paper (`P(0)=1/2`, `P(±1)=1/4`).

Non-default distributions and the `compare` example are experiments. They change the noise and the
security level, so they come with no security claim.

## License

MIT. See [`LICENSE`](LICENSE), which also keeps the copyright notice of the original FINAL code
(© 2022 KU Leuven – COSIC).
