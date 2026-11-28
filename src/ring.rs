//! Integer and polynomial arithmetic helpers.
//!
//! The FFT itself is delegated to Zama's `tfhe-fft` (see [`crate::fft`]). This module holds the
//! exact arithmetic that no well-documented crate provides for our moduli: `Q = 912829` and the base
//! moduli are not NTT-friendly (`2N ∤ Q−1`), so inverting `f` in `Z_Q[X]/(X^N+1)` uses the
//! extended Euclidean algorithm, and the MNTRU key `F` is inverted with Gauss–Jordan elimination.

/// Symmetric reduction modulo an odd `q` into `[-(q-1)/2, (q-1)/2]` (upstream `lazy_mod_q`).
#[inline(always)]
pub fn mod_sym(x: i64, q: i64) -> i64 {
    let half = q / 2;
    let c = x % q;
    if c > half {
        c - q
    } else if c < -half {
        c + q
    } else {
        c
    }
}

/// Reduction into `[0, p)`.
#[inline(always)]
fn mod_pos(x: i64, p: i64) -> i64 {
    let r = x % p;
    if r < 0 { r + p } else { r }
}

/// `a^e mod p`.
pub fn pow_mod(mut a: i64, mut e: i64, p: i64) -> i64 {
    a = mod_pos(a, p);
    let mut r = 1i64;
    while e > 0 {
        if e & 1 == 1 {
            r = r * a % p;
        }
        a = a * a % p;
        e >>= 1;
    }
    r
}

/// Inverse modulo a prime `p` (Fermat).
pub fn inv_mod(a: i64, p: i64) -> Option<i64> {
    let a = mod_pos(a, p);
    if a == 0 { None } else { Some(pow_mod(a, p - 2, p)) }
}

/// Modulus switching with truncation toward zero: `(x·new)/old` in integer arithmetic.
/// This is what upstream does when switching base ciphertexts to `2N`.
#[inline(always)]
pub fn switch_truncate(x: i64, old: i64, new: i64) -> i64 {
    (x * new) / old
}

/// Modulus switching with rounding: `round(x·new/old)` (upstream `modulo_switch`, used `Q → q`).
#[inline(always)]
pub fn switch_round(x: i64, old: i64, new: i64) -> i64 {
    (x as f64 * (new as f64 / old as f64)).round() as i64
}

/// Balanced base-3 decomposition of `x` into `out.len()` digits in `{-1,0,1}`,
/// least-significant first, as in upstream `key_switch`.
#[inline]
pub fn decompose_base3(x: i64, out: &mut [i8]) {
    let sign: i8 = if x < 0 { -1 } else { 1 };
    let mut rem = x.abs();
    for d in out.iter_mut() {
        let digit = rem % 3;
        if digit > 1 {
            *d = -sign;
            rem = rem / 3 + 1;
        } else {
            *d = sign * digit as i8;
            rem /= 3;
        }
    }
    debug_assert_eq!(rem, 0, "value too large for the decomposition length");
}

/// Strip leading zero coefficients.
fn trim(p: &mut Vec<i64>) {
    while p.len() > 1 && *p.last().unwrap() == 0 {
        p.pop();
    }
}

/// Inverse of `a` in `Z_p[X]/(X^n + 1)` for a prime `p`, via the extended Euclidean algorithm.
///
/// `a` may be given in any representation; the result is in symmetric representation.
/// Returns `None` when `a` is not a unit.
pub fn poly_inverse_negacyclic(a: &[i64], p: i64) -> Option<Vec<i64>> {
    let n = a.len();
    // r0 = X^n + 1, r1 = a
    let mut r0 = vec![0i64; n + 1];
    r0[0] = 1;
    r0[n] = 1;
    let mut r1: Vec<i64> = a.iter().map(|&c| mod_pos(c, p)).collect();
    trim(&mut r1);
    let mut t0: Vec<i64> = vec![0];
    let mut t1: Vec<i64> = vec![1];

    while !(r1.len() == 1) {
        // (quot, rem) = r0 / r1
        let lead_inv = inv_mod(*r1.last().unwrap(), p).unwrap();
        let dr1 = r1.len() - 1;
        let mut rem = r0.clone();
        let mut quot = vec![0i64; rem.len() - dr1];
        while rem.len() > dr1 && !(rem.len() == 1 && rem[0] == 0) {
            let shift = rem.len() - 1 - dr1;
            let c = *rem.last().unwrap() * lead_inv % p;
            quot[shift] = c;
            for (i, &r) in r1.iter().enumerate() {
                rem[shift + i] = mod_pos(rem[shift + i] - c * r, p);
            }
            debug_assert_eq!(*rem.last().unwrap(), 0);
            rem.pop();
            if rem.is_empty() {
                rem.push(0);
            }
        }
        trim(&mut rem);
        // t2 = t0 - quot * t1
        let mut t2 = vec![0i64; (quot.len() + t1.len() - 1).max(t0.len())];
        for (i, &c) in t0.iter().enumerate() {
            t2[i] = c;
        }
        for (i, &qc) in quot.iter().enumerate() {
            if qc == 0 {
                continue;
            }
            for (j, &tc) in t1.iter().enumerate() {
                t2[i + j] = mod_pos(t2[i + j] - qc * tc, p);
            }
        }
        trim(&mut t2);
        r0 = std::mem::replace(&mut r1, rem);
        t0 = std::mem::replace(&mut t1, t2);
        if r1.len() == 1 && r1[0] == 0 {
            return None; // gcd is non-trivial
        }
    }
    // r1 is a nonzero constant c: a * t1 ≡ c (mod X^n+1)
    let c_inv = inv_mod(r1[0], p)?;
    let mut inv = vec![0i64; n];
    for (i, &c) in t1.iter().enumerate() {
        // reduce t1 modulo X^n + 1 (deg t1 < n in exact arithmetic, but be safe)
        let (idx, sgn) = (i % n, if (i / n).is_multiple_of(2) { 1 } else { -1 });
        inv[idx] = mod_pos(inv[idx] + sgn * c * c_inv, p);
    }
    Some(inv.into_iter().map(|c| mod_sym(c, p)).collect())
}

/// Schoolbook negacyclic product modulo `p` (reference implementation used in tests).
#[allow(clippy::needless_range_loop)] // index arithmetic is the point here
pub fn negacyclic_mul_naive(a: &[i64], b: &[i64], p: i64) -> Vec<i64> {
    let n = a.len();
    let mut out = vec![0i64; n];
    for i in 0..n {
        if a[i] == 0 {
            continue;
        }
        for j in 0..n {
            let k = i + j;
            let prod = a[i] * b[j] % p;
            if k < n {
                out[k] = (out[k] + prod) % p;
            } else {
                out[k - n] = (out[k - n] - prod) % p;
            }
        }
    }
    out.into_iter().map(|c| mod_sym(c, p)).collect()
}

/// Inverse of a square matrix (row-major, `dim × dim`) modulo a prime `p`, by Gauss–Jordan.
/// The result is in symmetric representation. Returns `None` if the matrix is singular.
pub fn matrix_inverse_mod(mat: &[i32], dim: usize, p: i64) -> Option<Vec<i32>> {
    let w = 2 * dim;
    // augmented [M | I] in [0, p)
    let mut a = vec![0i64; dim * w];
    for i in 0..dim {
        for j in 0..dim {
            a[i * w + j] = mod_pos(mat[i * dim + j] as i64, p);
        }
        a[i * w + dim + i] = 1;
    }
    for col in 0..dim {
        let pivot = (col..dim).find(|&r| a[r * w + col] != 0)?;
        if pivot != col {
            for j in 0..w {
                a.swap(col * w + j, pivot * w + j);
            }
        }
        let inv = inv_mod(a[col * w + col], p).unwrap();
        for j in col..w {
            a[col * w + j] = a[col * w + j] * inv % p;
        }
        let (before, rest) = a.split_at_mut(col * w);
        let (pivot_row, after) = rest.split_at_mut(w);
        let eliminate = |row: &mut [i64]| {
            let factor = row[col];
            if factor == 0 {
                return;
            }
            for j in col..w {
                // row[j] - factor * pivot[j] in [0,p): values < 2^17 so no overflow
                let v = row[j] - factor * pivot_row[j] % p;
                row[j] = if v < 0 { v + p } else { v };
            }
        };
        before.chunks_mut(w).for_each(eliminate);
        after.chunks_mut(w).for_each(eliminate);
    }
    let mut out = vec![0i32; dim * dim];
    for i in 0..dim {
        for j in 0..dim {
            out[i * dim + j] = mod_sym(a[i * w + dim + j], p) as i32;
        }
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{RngExt, SeedableRng};
    use rand_chacha::ChaCha20Rng;

    #[test]
    fn mod_sym_matches_upstream_asserts() {
        let q = crate::params::Q_BOOT;
        assert_eq!(mod_sym(0, q), 0);
        assert_eq!(mod_sym(1, q), 1);
        assert_eq!(mod_sym(q, q), 0);
        assert_eq!(mod_sym(q / 2, q), q / 2);
        assert_eq!(mod_sym(-q / 2, q), -q / 2);
    }

    #[test]
    fn base3_decomposition() {
        let mut d = [0i8; 3];
        decompose_base3(13, &mut d);
        assert_eq!(d, [1, 1, 1]);
        decompose_base3(-13, &mut d);
        assert_eq!(d, [-1, -1, -1]);
        decompose_base3(2, &mut d);
        assert_eq!(d, [-1, 1, 0]);
        let mut d = [0i8; 11];
        for x in -65535..=65535i64 {
            decompose_base3(x, &mut d);
            let back: i64 = d.iter().rev().fold(0, |acc, &v| acc * 3 + v as i64);
            assert_eq!(back, x);
        }
    }

    #[test]
    fn polynomial_inverse() {
        let p = crate::params::Q_BOOT;
        let n = 64;
        let mut rng = ChaCha20Rng::seed_from_u64(1);
        for _ in 0..20 {
            let a: Vec<i64> = (0..n).map(|_| rng.random_range(-1..=1) * 4).collect();
            let mut a = a;
            a[0] += 1;
            let inv = poly_inverse_negacyclic(&a, p).expect("invertible");
            let prod = negacyclic_mul_naive(&a, &inv, p);
            assert_eq!(prod[0], 1);
            assert!(prod[1..].iter().all(|&c| c == 0));
        }
        // X^n + 1 has root -1 when... use a multiple of (X + 1)'s structure: a = 0 is not a unit
        assert!(poly_inverse_negacyclic(&vec![0; n], p).is_none());
    }

    #[test]
    fn matrix_inverse() {
        let p = 131_071;
        let dim = 40;
        let mut rng = ChaCha20Rng::seed_from_u64(2);
        let m: Vec<i32> = (0..dim * dim).map(|_| rng.random_range(-1..=1)).collect();
        let inv = matrix_inverse_mod(&m, dim, p).expect("invertible");
        for i in 0..dim {
            for j in 0..dim {
                let s: i64 = (0..dim)
                    .map(|k| m[i * dim + k] as i64 * inv[k * dim + j] as i64)
                    .sum();
                assert_eq!(mod_sym(s, p), (i == j) as i64);
            }
        }
    }
}
