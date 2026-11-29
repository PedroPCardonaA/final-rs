//! Exact decomposition of the refreshed noise by source (analysis only: it uses the secret keys).
//!
//! For one NAND bootstrap, the blind rotation is replayed in the clear, which gives the noiseless
//! accumulator `acc*`; the measured accumulator is `acc = acc* + E` (modulo `Q`). Writing
//! `v(f) = (f₀, −f_{N−1}, …, −f₁)` (so that `(a·f)₀ = ⟨a, v(f)⟩`), `f = 1 + t·f′`, `hd = ⌊Q/2t⌋`
//! (`8·hd = Q − 5`), `v = acc + hd` and the rounding error `r = round(q·v/Q) − q·v/Q`, the noise of the
//! output ciphertext is, exactly and modulo `q`, the sum of
//!
//! | term | value | source |
//! |---|---|---|
//! | `enc` | `(q/Q)·2hd·[0 ∈ I] − Δ·m` with `I = {i : acc*_i + hd ≠ 0}` | deterministic encoding offset |
//! | `fprime` | `−5·(q/Q)·Σ_{i∈I} v(f′)_i` | `f′` through the test vector |
//! | `br[0]`, `br[1]` | `(q/Q)·(E·f)₀`, split into the two BSK blocks | NGS noise `g_j` of the bootstrapping key |
//! | `ms1`, `ms_fprime` | `r₀` and `t·⟨r, v(f′)⟩` | rounding `Q → q` (times `1` and times `t·f′`) |
//! | `ksk` | `Σ_r d_r·ε_r` (`d` = base-3 digits, `ε_r` = noise of KSK row `r`) | key-switching key |
//!
//! `residual` is the difference between this sum and the measured noise (zero up to `f64` rounding).
//!
//! The input side decides whether the gate fails: `e_in` is the noise of the bootstrapped ciphertext
//! (two inputs and the gate constant), `e_2n` the error of the switch `q → 2N` (truncation), and
//! `margin` the distance of the rotated phase to the decision boundary `±q/4` (negative = wrong output).
//! The nominal margin of a NAND is `q/8`.

use crate::bootstrap::{NoiseStats, add_assign_mod, decompose_ksk, gadget_first_column, normalize_exponent, rotate_minus_one};
use crate::lwe::{LweCiphertext, SchemeLwe};
use crate::mntru::{MntruCiphertext, SchemeNtru};
use crate::params::{N, N2, Params, T};
use crate::ring::{mod_sym, switch_round, switch_truncate};

/// Noise of one bootstrap, split by source (in units of the base modulus `q`).
#[derive(Clone, Copy, Debug, Default)]
pub struct NoiseSplit {
    pub enc: f64,
    pub fprime: f64,
    /// Blind-rotation noise of the first (`B = 8`) and second (`B = 16`) BSK block.
    pub br: [f64; 2],
    pub ms1: f64,
    pub ms_fprime: f64,
    pub ksk: f64,
    /// Measured noise `phase − Δ·m` of the output.
    pub total: f64,
    pub residual: f64,
    pub e_in: f64,
    pub e_2n: f64,
    pub margin: f64,
    /// Whether the output decrypts correctly.
    pub correct: bool,
}

impl NoiseSplit {
    /// Names and values of the output-side terms, in table order.
    pub fn terms(&self) -> [(&'static str, f64); 7] {
        [
            ("enc", self.enc),
            ("f′ (test vector)", self.fprime),
            ("BSK g_j, B=8 block", self.br[0]),
            ("BSK g_j, B=16 block", self.br[1]),
            ("Q→q rounding × 1", self.ms1),
            ("Q→q rounding × t·f′", self.ms_fprime),
            ("KSK error", self.ksk),
        ]
    }
}

/// Symmetric representative of a real number modulo `m`.
fn sym_real(x: f64, m: f64) -> f64 {
    x - m * (x / m).round()
}

/// `X^c · a` modulo `(X^N + 1, Q)`.
fn rotate(a: &[i32], c: i64, big_q: i64) -> Vec<i32> {
    let (k, sign) = normalize_exponent(c);
    let mut out = vec![0i32; N];
    rotate_minus_one(&mut out, a, k, sign, big_q);
    add_assign_mod(&mut out, a, big_q);
    out
}

fn dot(a: &[i32], v: &[i64]) -> i64 {
    a.iter().zip(v).map(|(&x, &y)| x as i64 * y).sum()
}

fn diff_mod_q_boot(a: &[i32], b: &[i32], big_q: i64) -> Vec<i32> {
    a.iter().zip(b).map(|(&x, &y)| mod_sym(x as i64 - y as i64, big_q) as i32).collect()
}

/// Precomputed secret-dependent data shared by both variants.
struct Core {
    params: Params,
    /// `v(f)` and `v(f′)`.
    vf: Vec<i64>,
    vfp: Vec<i64>,
    /// Noise of every KSK row.
    eps: Vec<i64>,
}

/// The pieces of one bootstrap that the split needs.
struct Trace<'a> {
    /// Phase of the bootstrapped ciphertext and its ideal value.
    phase_in: i64,
    ideal_in: i64,
    /// `b̃` and the rotation exponents `ã_i·s_i` of each block (unreduced sums).
    b_tilde: i64,
    rot: [i64; 2],
    acc_mid: &'a [i32],
    acc: &'a [i32],
    m_out: i64,
    noise_out: i64,
}

impl Core {
    fn new(params: &Params, f: &[i32], ksk_phase: impl Fn(usize) -> i64) -> Self {
        let q = params.q;
        let vf: Vec<i64> = (0..N).map(|i| if i == 0 { f[0] as i64 } else { -(f[N - i] as i64) }).collect();
        let vfp: Vec<i64> = vf.iter().enumerate().map(|(i, &x)| (x - (i == 0) as i64) / T).collect();
        let w = gadget_first_column(f, params.l_ksk);
        let eps = (0..params.ksk_rows()).map(|r| mod_sym(ksk_phase(r) - w[r], q)).collect();
        Core { params: params.clone(), vf, vfp, eps }
    }

    fn split(&self, tr: &Trace) -> NoiseSplit {
        let p = &self.params;
        let (q, qf, big_q) = (p.q, p.q as f64, p.q_boot as f64);
        let (bq, hd64) = (p.q_boot, p.half_delta_boot);
        let scale = qf / big_q;
        let hd = hd64 as i32;
        // f = 1 + t·f′ and 2t·⌊Q/2t⌋ = Q − (Q mod 2t): the test vector leaves a term (Q mod 2t)·(q/Q)·Σ v(f′)
        let q_rem = (bq - 2 * T * hd64) as f64;

        // clear replay of the blind rotation
        let (b_pow, b_sign) = normalize_exponent(N as i64 / 2 + tr.b_tilde);
        let acc0: Vec<i32> = (0..N).map(|i| if (i < b_pow) == (b_sign == 1) { -hd } else { hd }).collect();
        let star_mid = rotate(&acc0, tr.rot[0], bq);
        let star = rotate(&star_mid, tr.rot[1], bq);

        // blind-rotation noise, per block
        let e_mid = diff_mod_q_boot(tr.acc_mid, &star_mid, bq);
        let e_all = diff_mod_q_boot(tr.acc, &star, bq);
        let br0 = mod_sym(dot(&rotate(&e_mid, tr.rot[1], bq), &self.vf), bq);
        let br_all = mod_sym(dot(&e_all, &self.vf), bq);
        let br1 = mod_sym(br_all - br0, bq);

        // message and f′ terms of the noiseless accumulator
        let in_i: Vec<bool> = star.iter().map(|&x| x + hd != 0).collect();
        let enc = scale * (2 * hd64) as f64 * in_i[0] as i64 as f64 - (p.delta * tr.m_out) as f64;
        let t_sum: i64 = in_i.iter().zip(&self.vfp).filter(|(b, _)| **b).map(|(_, &v)| v).sum();
        let fprime = -q_rem * scale * t_sum as f64;

        // rounding Q → q, then key switching
        let v: Vec<i64> = tr.acc.iter().map(|&a| mod_sym(a as i64 + hd64, bq)).collect();
        let acc_q: Vec<i32> = v.iter().map(|&x| switch_round(x, bq, q) as i32).collect();
        let r: Vec<f64> = v.iter().zip(&acc_q).map(|(&x, &y)| y as f64 - x as f64 * scale).collect();
        let ms1 = r[0];
        let ms_fprime = T as f64 * r.iter().zip(&self.vfp).map(|(&x, &y)| x * y as f64).sum::<f64>();
        let digits = decompose_ksk(&acc_q, p.l_ksk);
        let ksk = digits.iter().zip(&self.eps).map(|(&d, &e)| d as i64 * e).sum::<i64>() as f64;

        let total = tr.noise_out as f64;
        let sum = enc + fprime + scale * (br0 + br1) as f64 + ms1 + ms_fprime + ksk;
        let residual = sym_real(sum - total, qf);

        // input side
        let psi = tr.b_tilde + tr.rot[0] + tr.rot[1];
        let pos = (qf / N2 as f64 * psi as f64).rem_euclid(qf);
        let e_2n = sym_real(qf / N2 as f64 * psi as f64 - tr.phase_in as f64, qf);
        let e_in = mod_sym(tr.phase_in - tr.ideal_in, q) as f64;
        // with the test vector used here the output is 1 ⇔ the rotated phase lies in (q/4, 3q/4)
        let margin = if tr.m_out == 1 {
            (pos - qf / 4.0).min(3.0 * qf / 4.0 - pos)
        } else {
            qf / 4.0 - sym_real(pos, qf).abs()
        };
        NoiseSplit {
            enc,
            fprime,
            br: [scale * br0 as f64, scale * br1 as f64],
            ms1,
            ms_fprime,
            ksk,
            total,
            residual,
            e_in,
            e_2n,
            margin,
            correct: total.abs() < qf / (2.0 * T as f64),
        }
    }
}

/// A scheme whose NAND bootstraps can be split by noise source.
pub trait SplitNand {
    type Ct: Clone;
    fn params(&self) -> &Params;
    fn encrypt(&self, m: i64) -> Self::Ct;
    /// `NAND(x, y)` for inputs encrypting `a` and `b`, with the noise split of its bootstrap.
    fn nand_split(&self, sp: &Splitter, x: &Self::Ct, y: &Self::Ct, a: i64, b: i64) -> (Self::Ct, NoiseSplit);
}

/// Secret-dependent data for splitting the bootstraps of one key set.
pub struct Splitter {
    core: Core,
}

impl Splitter {
    pub fn lwe(s: &SchemeLwe) -> Self {
        let n = s.params.n;
        let ksk_phase = |r: usize| {
            let row = &s.ksk.a[r * n..(r + 1) * n];
            s.ksk.b[r] as i64 + row.iter().zip(&s.sk).map(|(&a, &k)| a as i64 * k as i64).sum::<i64>()
        };
        Splitter { core: Core::new(&s.params, &s.sk_boot.f, ksk_phase) }
    }

    pub fn ntru(s: &SchemeNtru) -> Self {
        let n = s.params.n;
        let ksk_phase = |r: usize| s.ksk[r * n..(r + 1) * n].iter().zip(&s.f0).map(|(&a, &k)| a as i64 * k as i64).sum::<i64>();
        Splitter { core: Core::new(&s.params, &s.sk_boot.f, ksk_phase) }
    }
}

/// Unreduced rotation exponents `Σ c̃_i·key_i` of the two BSK blocks.
fn rotations(p: &Params, coefs: &[i32], key: &[i32]) -> [i64; 2] {
    let n0 = p.bsk[0].count;
    let part = |r: std::ops::Range<usize>| -> i64 {
        r.map(|i| switch_truncate(coefs[i] as i64, p.q, N2 as i64) * key[i] as i64).sum()
    };
    [part(0..n0), part(n0..p.n)]
}

impl SplitNand for SchemeLwe {
    type Ct = LweCiphertext;
    fn params(&self) -> &Params {
        &self.params
    }
    fn encrypt(&self, m: i64) -> LweCiphertext {
        SchemeLwe::encrypt(self, m)
    }
    fn nand_split(&self, sp: &Splitter, x: &LweCiphertext, y: &LweCiphertext, a: i64, b: i64) -> (LweCiphertext, NoiseSplit) {
        let p = &self.params;
        let ct = self.nand_input(x, y);
        let mut mid = Vec::new();
        let acc = self.blind_rotate(&ct, Some(&mut mid));
        let out = self.key_switch(&crate::bootstrap::finalize_accumulator(&acc, p));
        let m_out = 1 - (a & b);
        let tr = Trace {
            phase_in: self.phase(&ct),
            ideal_in: p.nand_const - p.delta * (a + b),
            b_tilde: switch_truncate(ct.b as i64, p.q, N2 as i64),
            rot: rotations(p, &ct.a, &self.sk),
            acc_mid: &mid,
            acc: &acc,
            m_out,
            noise_out: self.noise(&out, m_out),
        };
        let split = sp.core.split(&tr);
        (out, split)
    }
}

impl SplitNand for SchemeNtru {
    type Ct = MntruCiphertext;
    fn params(&self) -> &Params {
        &self.params
    }
    fn encrypt(&self, m: i64) -> MntruCiphertext {
        SchemeNtru::encrypt(self, m)
    }
    fn nand_split(&self, sp: &Splitter, x: &MntruCiphertext, y: &MntruCiphertext, a: i64, b: i64) -> (MntruCiphertext, NoiseSplit) {
        let p = &self.params;
        let ct = self.nand_input(x, y);
        let mut mid = Vec::new();
        let acc = self.blind_rotate(&ct, Some(&mut mid));
        let out = self.key_switch(&crate::bootstrap::finalize_accumulator(&acc, p));
        let m_out = 1 - (a & b);
        let tr = Trace {
            phase_in: self.phase(&ct),
            ideal_in: p.nand_const - p.delta * (a + b),
            b_tilde: 0,
            rot: rotations(p, &ct.0, &self.f0),
            acc_mid: &mid,
            acc: &acc,
            m_out,
            noise_out: self.noise(&out, m_out),
        };
        let split = sp.core.split(&tr);
        (out, split)
    }
}

/// Statistics of one term over many bootstraps.
#[derive(Clone, Copy, Debug)]
pub struct TermStats {
    pub name: &'static str,
    pub mean: f64,
    pub std: f64,
    /// Share of the summed variances of all terms.
    pub share: f64,
}

/// Summary of many [`NoiseSplit`]s.
#[derive(Clone, Debug)]
pub struct SplitReport {
    pub terms: Vec<TermStats>,
    /// Measured output noise.
    pub total: NoiseStats,
    /// `Σ Var(term) / Var(total)` (1 when the terms are uncorrelated).
    pub var_ratio: f64,
    pub max_residual: f64,
    /// Standard deviations of the input-side errors and of their sum.
    pub std_in: f64,
    pub std_2n: f64,
    pub std_in_total: f64,
    pub min_margin: f64,
    /// `erfc(q/(16σ√2))` with the output σ (FINAL's estimate).
    pub p_fail_paper: f64,
    /// `P(|e_in + e_2n| > q/8)` for a centred Gaussian with the measured `std_in_total`.
    pub p_fail_input: f64,
    pub errors: usize,
}

fn mean_std(xs: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mean = xs.iter().sum::<f64>() / n;
    let var = xs.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0);
    (mean, var.sqrt())
}

impl SplitReport {
    pub fn new(splits: &[NoiseSplit], q: i64) -> Self {
        let names = splits[0].terms().map(|(n, _)| n);
        let cols: Vec<Vec<f64>> = (0..names.len()).map(|k| splits.iter().map(|s| s.terms()[k].1).collect()).collect();
        let stats: Vec<(f64, f64)> = cols.iter().map(|c| mean_std(c)).collect();
        let var_sum: f64 = stats.iter().map(|(_, s)| s * s).sum();
        let terms = names
            .iter()
            .zip(&stats)
            .map(|(&name, &(mean, std))| TermStats { name, mean, std, share: std * std / var_sum })
            .collect();
        let total_i: Vec<i64> = splits.iter().map(|s| s.total as i64).collect();
        let total = NoiseStats::from_samples(&total_i);
        let col = |f: fn(&NoiseSplit) -> f64| -> Vec<f64> { splits.iter().map(f).collect() };
        let std_in = mean_std(&col(|s| s.e_in)).1;
        let std_2n = mean_std(&col(|s| s.e_2n)).1;
        let std_in_total = mean_std(&col(|s| s.e_in + s.e_2n)).1;
        let qf = q as f64;
        SplitReport {
            terms,
            var_ratio: var_sum / (total.std * total.std),
            max_residual: splits.iter().map(|s| s.residual.abs()).fold(0.0, f64::max),
            std_in,
            std_2n,
            std_in_total,
            min_margin: splits.iter().map(|s| s.margin).fold(f64::INFINITY, f64::min),
            p_fail_paper: total.failure_probability(q),
            p_fail_input: libm::erfc(qf / 8.0 / (std_in_total * std::f64::consts::SQRT_2)),
            errors: splits.iter().filter(|s| !s.correct).count(),
            total,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::BaseKind;
    use crate::sampler::{KeyConfig, seeded_rng};

    fn check<S: SplitNand>(s: &S, sp: &Splitter) {
        let mut pool = vec![(1, s.encrypt(1)), (0, s.encrypt(0))];
        for i in 0..40 {
            let (a, x) = pool[i % pool.len()].clone();
            let (b, y) = pool[(i * 7 + 1) % pool.len()].clone();
            let (out, sp) = s.nand_split(sp, &x, &y, a, b);
            assert!(sp.residual.abs() < 1e-6, "residual {}", sp.residual);
            assert!(sp.enc.abs() < 2.0, "encoding offset {}", sp.enc);
            assert!(sp.correct && sp.margin > 0.0, "margin {}", sp.margin);
            // the margin is q/8 moved by the input-side error, towards or away from the boundary
            let (e, q8) = ((sp.e_in + sp.e_2n).abs(), s.params().q as f64 / 8.0);
            assert!(sp.margin > q8 - e - 8.0 && sp.margin < q8 + e + 8.0, "margin {} e {e}", sp.margin);
            pool.push((1 - (a & b), out));
        }
    }

    #[test]
    fn identity_is_exact_lwe() {
        let s = SchemeLwe::new(&KeyConfig::upstream(BaseKind::Lwe), seeded_rng(11));
        check(&s, &Splitter::lwe(&s));
    }

    #[test]
    fn identity_is_exact_ntru() {
        let s = SchemeNtru::new(&KeyConfig::upstream(BaseKind::Ntru), seeded_rng(12));
        check(&s, &Splitter::ntru(&s));
    }
}
