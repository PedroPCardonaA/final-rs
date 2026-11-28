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

## Results compared with the paper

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

### Time per NAND gate (gate + bootstrap)

| | Paper | Upstream C++ (my machine) | final-rs (my machine) |
|---|---|---|---|
| TFHE (n = 630, N = 1024, ℓ = 3) | 66 ms | 32.4 ms (35.3 ms in a second run) | – |
| FINAL, LWE | 48 ms | 28.2 ms | 18.3 ms |
| FINAL, MNTRU | 92 ms | 52.7 ms | 34.0 ms |
| MNTRU / LWE | 1.92 | 1.87 | 1.86 |
| FINAL-LWE / TFHE | 0.73 | 0.87 | 0.52 – 0.57 |
| FINAL-MNTRU / TFHE | 1.39 | 1.63 | 0.96 – 1.05 |

**Notes on the timings:**
- Absolute times are not comparable with the paper, because the CPUs differ.
- The MNTRU/LWE ratio is reproduced.
- FINAL's advantage over TFHE is smaller in my C++ runs than in the paper, and I have not identified
  why. Candidates are the compiler, FFTW planning, the CPU, and run-to-run variance (TFHE alone
  moved by about 9% between two runs).
- `final-rs` is about 1.55× faster than the upstream C++ with identical operation counts. I attribute
  this to `tfhe-fft`'s SIMD FFT.
- The ratios to TFHE in the `final-rs` column compare the Rust code with TFHE's C++ code, so they are
  only indicative.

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
| `src/params.rs` | Table 1 parameters, key sizes, op counts | `include/params.h` |
| `src/sampler.rs` | `KeyDistribution` trait, samplers, `KeyConfig` | `src/sampler.cpp` |
| `src/ring.rs` | mod reduction, base-3 decomposition, inverses | `params.h`, NTL calls |
| `src/fft.rs` | negacyclic FFT + op counters | `src/fft.cpp` |
| `src/ngs.rs` | NGS keys, vector encryption, external product | `keygen.cpp` (`enc_ngs`), `lwehe.cpp` |
| `src/bootstrap.rs` | rotation, accumulator finalisation, key-switch helpers, noise stats | – |
| `src/experiment.rs` | `GateScheme` trait + NAND timing/noise harness used by the examples | – |
| `src/lwe.rs` | LWE base scheme, KSK/BSK, bootstrap, gates | `lwehe.cpp`, `keygen.cpp` |
| `src/mntru.rs` | MNTRU base scheme, ternary CMux bootstrap, gates | `ntruhe.cpp`, `keygen.cpp` |

## Usage

```sh
cargo test --lib                        # unit tests (FFT vs schoolbook, inverses, Table 1/2 counts…)
cargo test --test gates                 # all gates + compositions, both schemes (~1.5 min)
FINAL_TEST_TRIALS=100 cargo test --test gates   # more trials

# Table 2 (pin to one core for single-thread timings)
taskset -c 0 cargo run --release --example replicate -- --trials 1000
#   --scheme lwe|ntru|both   --dist upstream|paper   --seed N

# full-NTRU vs mixed FINAL with emulated naively summed keys from P parties (experiment only)
taskset -c 0 cargo run --release --example compare -- --parties 1,2,4,8,16 --trials 300

taskset -c 0 cargo bench                # criterion: external products and NAND gates
```

### Changing the key distribution

```rust
use std::sync::Arc;
use final_rs::{KeyConfig, SchemeNtru, BaseKind, sampler::*};

let mut cfg = KeyConfig::upstream(BaseKind::Ntru);
cfg.boot_secret = Arc::new(FixedWeightTernary { h: 256 });   // f = 1 + 4·f′ with |f′|₀ = 256
let scheme = SchemeNtru::new(&cfg, os_rng());
```

`KeyConfig::upstream` reproduces the C++ code (uniform ternary). `KeyConfig::paper` uses the
distribution described in the paper (`P(0)=1/2`, `P(±1)=1/4`).

Non-default distributions and the `compare` example are experiments. They change the noise and the
security level, so they come with no security claim.

## License

MIT. See [`LICENSE`](LICENSE), which also keeps the copyright notice of the original FINAL code
(© 2022 KU Leuven – COSIC).
