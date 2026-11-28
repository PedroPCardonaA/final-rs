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
