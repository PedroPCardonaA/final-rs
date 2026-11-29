//! Building blocks shared by the LWE and MNTRU bootstrapping procedures.

use crate::params::{B_KSK, N, N2, Params};
#[cfg(test)]
use crate::params::Q_BOOT;
use crate::ring::{mod_sym, switch_round};

/// Split an exponent `c ∈ Z_{2N}` into `(k, sign)` with `X^c = sign·X^k` and `0 ≤ k < N`.
#[inline]
pub fn normalize_exponent(c: i64) -> (usize, i32) {
    let mut c = c.rem_euclid(N2 as i64) as usize;
    let mut sign = 1;
    if c >= N {
        c -= N;
        sign = -1;
    }
    (c, sign)
}

/// `out = sign·X^k·acc − acc` modulo `q` (the NGS modulus; upstream "acc * (X^coef − 1)").
#[inline]
pub fn rotate_minus_one(out: &mut [i32], acc: &[i32], k: usize, sign: i32, q: i64) {
    let q = q as i32;
    let half = q / 2;
    let red = |x: i32| {
        if x > half {
            x - q
        } else if x < -half {
            x + q
        } else {
            x
        }
    };
    // inputs are in (-Q/2, Q/2], so the differences fit in (-Q, Q) and one correction is enough
    for i in 0..k {
        out[i] = red(-sign * acc[i + N - k] - acc[i]);
    }
    for i in k..N {
        out[i] = red(sign * acc[i - k] - acc[i]);
    }
}

/// Add `rhs` to `acc` modulo `q` (the NGS modulus).
#[inline]
pub fn add_assign_mod(acc: &mut [i32], rhs: &[i32], q: i64) {
    let q = q as i32;
    let half = q / 2;
    for (a, &r) in acc.iter_mut().zip(rhs) {
        let s = *a + r;
        *a = if s > half {
            s - q
        } else if s < -half {
            s + q
        } else {
            s
        };
    }
}

/// Last step of the blind rotation: add `⌊Q/2t⌋`, reduce modulo `Q`, then switch to the base modulus `q`.
pub fn finalize_accumulator(acc: &[i32], p: &Params) -> Vec<i32> {
    acc.iter()
        .map(|&a| {
            let v = mod_sym(a as i64 + p.half_delta_boot, p.q_boot);
            switch_round(v, p.q_boot, p.q) as i32
        })
        .collect()
}

/// Gadget-scaled first column of the negacyclic matrix of `f`: entry `i·ℓ + j` is
/// `3^j·f_0` for `i = 0` and `−3^j·f_{N−i}` for `i ≥ 1`, so that
/// `Σ_{i,j} g⁻¹(c_i)_j · P[i·ℓ+j] = (c·f)_0`.
pub fn gadget_first_column(f: &[i32], l_ksk: usize) -> Vec<i64> {
    let mut out = vec![0i64; N * l_ksk];
    for i in 0..N {
        let mut v = if i == 0 { f[0] as i64 } else { -(f[N - i] as i64) };
        for j in 0..l_ksk {
            out[i * l_ksk + j] = v;
            v *= B_KSK;
        }
    }
    out
}

/// Balanced base-3 digits of every coefficient of `poly` (row `i·ℓ + j` = digit `j` of `poly_i`).
pub fn decompose_ksk(poly: &[i32], l_ksk: usize) -> Vec<i8> {
    let mut out = vec![0i8; N * l_ksk];
    for (i, &c) in poly.iter().enumerate() {
        crate::ring::decompose_base3(c as i64, &mut out[i * l_ksk..(i + 1) * l_ksk]);
    }
    out
}

/// `Σ_i digits_i · rows_i` for digits in `{-1,0,1}` and rows of width `width`, reduced mod `q`.
///
/// Accumulates in `i32`: `N·ℓ_ksk·(q/2) = 11264·65535 < 2^31`, so no overflow is possible.
pub fn signed_row_sum(digits: &[i8], rows: &[i32], width: usize, q: i64) -> Vec<i32> {
    debug_assert!((digits.len() as i64) * (q / 2) < i32::MAX as i64);
    let mut acc = vec![0i32; width];
    for (d, row) in digits.iter().zip(rows.chunks_exact(width)) {
        match d {
            1 => acc.iter_mut().zip(row).for_each(|(a, &r)| *a += r),
            -1 => acc.iter_mut().zip(row).for_each(|(a, &r)| *a -= r),
            _ => {}
        }
    }
    acc.into_iter().map(|x| mod_sym(x as i64, q) as i32).collect()
}

/// Statistics of a set of noise samples.
#[derive(Clone, Copy, Debug)]
pub struct NoiseStats {
    pub samples: usize,
    pub mean: f64,
    pub std: f64,
    pub max_abs: i64,
}

impl NoiseStats {
    pub fn from_samples(xs: &[i64]) -> Self {
        let n = xs.len() as f64;
        let mean = xs.iter().map(|&x| x as f64).sum::<f64>() / n;
        let var = xs.iter().map(|&x| (x as f64 - mean).powi(2)).sum::<f64>() / (n - 1.0).max(1.0);
        NoiseStats {
            samples: xs.len(),
            mean,
            std: var.sqrt(),
            max_abs: xs.iter().map(|x| x.abs()).max().unwrap_or(0),
        }
    }

    /// Decryption failure probability as estimated in §7 of the paper:
    /// `1 − erf(q / (16·σ·√2))` (computed with `erfc` to keep precision for tiny values).
    pub fn failure_probability(&self, q: i64) -> f64 {
        libm::erfc(q as f64 / (16.0 * self.std * std::f64::consts::SQRT_2))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rotation_matches_definition() {
        let acc: Vec<i32> = (0..N as i32).collect();
        let mut out = vec![0; N];
        for (c, (k, s)) in [(3i64, (3usize, 1)), (N as i64 + 5, (5, -1)), (-1, (N - 1, -1))] {
            assert_eq!(normalize_exponent(c), (k, s));
            rotate_minus_one(&mut out, &acc, k, s, Q_BOOT);
            // coefficient i of X^c·acc
            for i in 0..N {
                let src = (i as i64 - c).rem_euclid(2 * N as i64) as usize;
                let (idx, sg) = if src < N { (src, 1) } else { (src - N, -1) };
                let want = mod_sym(sg * acc[idx] as i64 - acc[i] as i64, Q_BOOT) as i32;
                assert_eq!(out[i], want);
            }
        }
    }
}
