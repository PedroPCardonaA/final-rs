//! Negacyclic FFT over `R[X]/(X^N + 1)` built on Zama's [`tfhe_fft`].
//!
//! A real polynomial `a` of degree `< N` is folded into `N/2` complex numbers
//! `z_j = (a_j + i·a_{j+N/2})·ζ^j` with `ζ = e^{iπ/N}`, and a size-`N/2` FFT is applied. The result is
//! the evaluation of `a` at `N/2` of the primitive `2N`-th roots of unity; the other half are the
//! complex conjugates. Products in this domain are negacyclic products (the same technique as
//! `tfhe-rs`). The unordered plan of `tfhe-fft` is used because only pointwise operations happen in
//! the Fourier domain.
//!
//! Like upstream FINAL (FFTW, double precision), this is an `f64` FFT. Bounds: an external product
//! sums at most `ℓ·N·(B/2)·(Q/2) ≲ 2^35`, far below the `2^52` limit of exact rounding.

use std::cell::{Cell, RefCell};
use std::time::Duration;

use dyn_stack::{PodBuffer, PodStack};
use tfhe_fft::c64;
use tfhe_fft::unordered::{Method, Plan};

use crate::params::N;

/// Number of complex points of a polynomial in the Fourier domain.
pub const FOURIER_LEN: usize = N / 2;

/// A polynomial of `R_Q` in the Fourier domain (`N/2` complex values, plan-specific order).
pub type FourierPoly = Vec<c64>;

/// Operation counters (to check the FFT and ring-multiplication counts of Table 2).
#[derive(Default, Debug)]
pub struct OpCounters {
    pub forward: Cell<u64>,
    pub inverse: Cell<u64>,
    /// Pointwise products of two Fourier polynomials (= products in `R_Q`).
    pub mults: Cell<u64>,
}

impl OpCounters {
    pub fn reset(&self) {
        self.forward.set(0);
        self.inverse.set(0);
        self.mults.set(0);
    }
    pub fn ffts(&self) -> u64 {
        self.forward.get() + self.inverse.get()
    }
}

/// FFT engine for degree-`N` negacyclic polynomials.
pub struct Fft {
    plan: Plan,
    twist: Vec<c64>,
    scratch: RefCell<PodBuffer>,
    /// `FFT(X^i)` for `0 ≤ i < N`.
    pos_powers: Vec<FourierPoly>,
    /// `FFT(-X^i)` for `0 ≤ i < N`.
    neg_powers: Vec<FourierPoly>,
    pub counters: OpCounters,
}

impl Fft {
    /// Create the engine. The `tfhe-fft` plan measures candidate algorithms for ~10 ms.
    pub fn new() -> Self {
        let plan = Plan::new(FOURIER_LEN, Method::Measure(Duration::from_millis(10)));
        let scratch = RefCell::new(PodBuffer::try_new(plan.fft_scratch()).unwrap());
        let twist = (0..FOURIER_LEN)
            .map(|j| {
                let theta = std::f64::consts::PI * j as f64 / N as f64;
                c64::new(theta.cos(), theta.sin())
            })
            .collect();
        let mut fft = Fft {
            plan,
            twist,
            scratch,
            pos_powers: Vec::new(),
            neg_powers: Vec::new(),
            counters: OpCounters::default(),
        };
        let mut mono = vec![0i32; N];
        for i in 0..N {
            mono[i] = 1;
            fft.pos_powers.push(fft.forward_new(&mono));
            mono[i] = -1;
            fft.neg_powers.push(fft.forward_new(&mono));
            mono[i] = 0;
        }
        fft.counters.reset();
        fft
    }

    /// A zero polynomial in the Fourier domain.
    pub fn zero() -> FourierPoly {
        vec![c64::new(0.0, 0.0); FOURIER_LEN]
    }

    /// Forward transform of integer coefficients into `out`.
    pub fn forward(&self, out: &mut [c64], a: &[i32]) {
        debug_assert_eq!(a.len(), N);
        let h = FOURIER_LEN;
        for j in 0..h {
            out[j] = c64::new(a[j] as f64, a[j + h] as f64) * self.twist[j];
        }
        let mut buf = self.scratch.borrow_mut();
        self.plan.fwd(out, PodStack::new(&mut buf));
        self.counters.forward.set(self.counters.forward.get() + 1);
    }

    /// Forward transform into a freshly allocated buffer.
    pub fn forward_new(&self, a: &[i32]) -> FourierPoly {
        let mut out = Self::zero();
        self.forward(&mut out, a);
        out
    }

    /// Inverse transform; `buf` is used as scratch and destroyed. Coefficients are rounded.
    pub fn inverse(&self, out: &mut [i64], buf: &mut [c64]) {
        debug_assert_eq!(out.len(), N);
        {
            let mut s = self.scratch.borrow_mut();
            self.plan.inv(buf, PodStack::new(&mut s));
        }
        let h = FOURIER_LEN;
        let scale = 1.0 / h as f64;
        for j in 0..h {
            let z = buf[j] * self.twist[j].conj() * scale;
            out[j] = z.re.round() as i64;
            out[j + h] = z.im.round() as i64;
        }
        self.counters.inverse.set(self.counters.inverse.get() + 1);
    }

    /// `FFT(±X^k)` for a monomial `sign·X^k`, `0 ≤ k < N`, `sign = ±1`.
    pub fn monomial(&self, k: usize, sign: i32) -> &FourierPoly {
        if sign >= 0 { &self.pos_powers[k] } else { &self.neg_powers[k] }
    }

    /// `acc += a ⊙ b` (one ring multiplication).
    #[inline]
    pub fn mul_acc(&self, acc: &mut [c64], a: &[c64], b: &[c64]) {
        for ((r, x), y) in acc.iter_mut().zip(a).zip(b) {
            *r += x * y;
        }
        self.counters.mults.set(self.counters.mults.get() + 1);
    }

    /// `out = a ⊙ b` (one ring multiplication).
    #[inline]
    pub fn mul(&self, out: &mut [c64], a: &[c64], b: &[c64]) {
        for ((r, x), y) in out.iter_mut().zip(a).zip(b) {
            *r = x * y;
        }
        self.counters.mults.set(self.counters.mults.get() + 1);
    }

    /// `out = a + b ⊙ c` (one ring multiplication).
    #[inline]
    pub fn add_mul(&self, out: &mut [c64], a: &[c64], b: &[c64], c: &[c64]) {
        for (((r, x), y), z) in out.iter_mut().zip(a).zip(b).zip(c) {
            *r = x + y * z;
        }
        self.counters.mults.set(self.counters.mults.get() + 1);
    }

    /// Negacyclic product of two integer polynomials, reduced symmetrically modulo `q`.
    pub fn mul_mod(&self, a: &[i32], b: &[i32], q: i64) -> Vec<i32> {
        let fa = self.forward_new(a);
        let fb = self.forward_new(b);
        let mut prod = Self::zero();
        self.mul(&mut prod, &fa, &fb);
        let mut out = vec![0i64; N];
        self.inverse(&mut out, &mut prod);
        out.into_iter().map(|c| crate::ring::mod_sym(c, q) as i32).collect()
    }
}

impl Default for Fft {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::Q_BOOT;
    use crate::ring::negacyclic_mul_naive;
    use crate::sampler::{seeded_rng, uniform_mod};
    use rand::RngExt;

    #[test]
    fn matches_schoolbook_negacyclic_product() {
        let fft = Fft::new();
        let mut rng = seeded_rng(5);
        // the predefined NGS modulus and the largest prime below 2^21 (custom parameter sets)
        for q in [Q_BOOT, 2_097_143] {
            for _ in 0..5 {
                let a: Vec<i32> = (0..N).map(|_| uniform_mod(&mut rng, q) as i32).collect();
                let b: Vec<i32> = (0..N).map(|_| rng.random_range(-8..=8)).collect();
                let got = fft.mul_mod(&a, &b, q);
                let a64: Vec<i64> = a.iter().map(|&x| x as i64).collect();
                let b64: Vec<i64> = b.iter().map(|&x| x as i64).collect();
                let want = negacyclic_mul_naive(&a64, &b64, q);
                assert!(got.iter().zip(&want).all(|(&g, &w)| g as i64 == w));
            }
        }
    }

    #[test]
    fn monomials_rotate_negacyclically() {
        let fft = Fft::new();
        let mut a = vec![0i32; N];
        a[N - 1] = 7;
        let fa = fft.forward_new(&a);
        let mut p = Fft::zero();
        fft.mul(&mut p, &fa, fft.monomial(1, 1)); // X^{N-1}·X = X^N = -1
        let mut out = vec![0i64; N];
        fft.inverse(&mut out, &mut p);
        assert_eq!(out[0], -7);
        assert!(out[1..].iter().all(|&c| c == 0));
    }
}
