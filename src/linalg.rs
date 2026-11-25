//! Dense eigenvalues of a real square matrix, for the linear stability studies.
//!
//! Householder reduction to upper Hessenberg form, then shifted QR iteration in complex
//! arithmetic with Wilkinson shifts and deflation. Eigenvalues only (no vectors). This is the
//! textbook algorithm (Golub & Van Loan, *Matrix Computations*, §7.4–7.5), written out here so
//! the solver needs no linear-algebra dependency. It is meant for matrices of up to a few
//! thousand rows.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// A complex number.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct C64 {
    pub re: f64,
    pub im: f64,
}

impl C64 {
    pub const fn new(re: f64, im: f64) -> Self {
        C64 { re, im }
    }
    pub fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    pub fn conj(self) -> Self {
        C64::new(self.re, -self.im)
    }
    /// Argument in (−π, π].
    pub fn arg(self) -> f64 {
        self.im.atan2(self.re)
    }
    /// Principal square root.
    pub fn sqrt(self) -> Self {
        let r = self.abs();
        if r == 0.0 {
            return C64::default();
        }
        let re = (0.5 * (r + self.re)).sqrt();
        let im = (0.5 * (r - self.re)).sqrt();
        C64::new(re, if self.im < 0.0 { -im } else { im })
    }
    fn scale(self, s: f64) -> Self {
        C64::new(self.re * s, self.im * s)
    }
}

impl Add for C64 {
    type Output = C64;
    fn add(self, o: C64) -> C64 {
        C64::new(self.re + o.re, self.im + o.im)
    }
}
impl Sub for C64 {
    type Output = C64;
    fn sub(self, o: C64) -> C64 {
        C64::new(self.re - o.re, self.im - o.im)
    }
}
impl Mul for C64 {
    type Output = C64;
    fn mul(self, o: C64) -> C64 {
        C64::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
}
impl Div for C64 {
    type Output = C64;
    fn div(self, o: C64) -> C64 {
        let d = o.re * o.re + o.im * o.im;
        C64::new((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
    }
}
impl Neg for C64 {
    type Output = C64;
    fn neg(self) -> C64 {
        C64::new(-self.re, -self.im)
    }
}

/// Reduce the row-major `n × n` matrix `a` to upper Hessenberg form in place by Householder
/// similarity transforms. Entries below the first subdiagonal are left as rounding noise and
/// must be ignored.
pub fn hessenberg(a: &mut [f64], n: usize) {
    assert_eq!(a.len(), n * n);
    let mut v = vec![0.0; n];
    for k in 0..n.saturating_sub(2) {
        let norm: f64 = (k + 1..n).map(|i| a[i * n + k] * a[i * n + k]).sum::<f64>().sqrt();
        if norm == 0.0 {
            continue;
        }
        let x0 = a[(k + 1) * n + k];
        let alpha = if x0 > 0.0 { -norm } else { norm };
        for i in k + 1..n {
            v[i] = a[i * n + k];
        }
        v[k + 1] -= alpha;
        let vn: f64 = (k + 1..n).map(|i| v[i] * v[i]).sum::<f64>().sqrt();
        if vn == 0.0 {
            continue;
        }
        for i in k + 1..n {
            v[i] /= vn;
        }
        // A ← (I − 2vvᵀ) A on rows k+1.., columns k..
        for j in k..n {
            let d: f64 = (k + 1..n).map(|i| v[i] * a[i * n + j]).sum();
            for i in k + 1..n {
                a[i * n + j] -= 2.0 * v[i] * d;
            }
        }
        // A ← A (I − 2vvᵀ) on all rows, columns k+1..
        for i in 0..n {
            let row = &mut a[i * n..i * n + n];
            let d: f64 = (k + 1..n).map(|j| row[j] * v[j]).sum();
            for j in k + 1..n {
                row[j] -= 2.0 * d * v[j];
            }
        }
    }
}

/// All eigenvalues of the real row-major `n × n` matrix `a`, in no particular order.
/// Panics if the QR iteration fails to converge.
pub fn eigenvalues(a: &[f64], n: usize) -> Vec<C64> {
    let mut r = a.to_vec();
    hessenberg(&mut r, n);
    // Complex Hessenberg copy; only the band on and above the first subdiagonal is used.
    let mut h: Vec<C64> = r.iter().map(|&x| C64::new(x, 0.0)).collect();
    let at = |i: usize, j: usize| i * n + j;
    let scale = r.iter().fold(0.0f64, |m, x| m.max(x.abs())).max(f64::MIN_POSITIVE);
    let eps = f64::EPSILON;
    let mut eig = Vec::with_capacity(n);
    let mut rot: Vec<(C64, C64)> = vec![(C64::default(), C64::default()); n];
    let mut hi = n;
    let mut iter = 0usize;
    let mut total = 0usize;
    while hi > 0 {
        let hi1 = hi - 1;
        // Deflate: find the start l of the unreduced block ending at hi1.
        let mut l = hi1;
        while l > 0 {
            let s = h[at(l, l)].abs() + h[at(l - 1, l - 1)].abs();
            let s = if s == 0.0 { scale } else { s };
            if h[at(l, l - 1)].abs() <= eps * s {
                h[at(l, l - 1)] = C64::default();
                break;
            }
            l -= 1;
        }
        if l == hi1 {
            eig.push(h[at(hi1, hi1)]);
            hi -= 1;
            iter = 0;
            continue;
        }
        iter += 1;
        total += 1;
        assert!(total < 100 * n.max(10), "QR iteration did not converge");
        // Wilkinson shift: the eigenvalue of the trailing 2×2 block closer to its last entry.
        let (p, b, c, d) = (h[at(hi1 - 1, hi1 - 1)], h[at(hi1 - 1, hi1)], h[at(hi1, hi1 - 1)], h[at(hi1, hi1)]);
        let mu = if iter % 11 == 10 {
            // Exceptional shift to break cycles.
            d + C64::new(0.75 * h[at(hi1, hi1 - 1)].abs(), 0.0)
        } else {
            let half = (p - d).scale(0.5);
            let disc = (half * half + b * c).sqrt();
            let (m1, m2) = (d + half + disc, d + half - disc);
            if (m1 - d).abs() < (m2 - d).abs() { m1 } else { m2 }
        };
        for k in l..=hi1 {
            h[at(k, k)] = h[at(k, k)] - mu;
        }
        // H − μI = QR by Givens rotations from the left ...
        for k in l..hi1 {
            let (x, y) = (h[at(k, k)], h[at(k + 1, k)]);
            let nr = (x.re * x.re + x.im * x.im + y.re * y.re + y.im * y.im).sqrt();
            let (cs, sn) = if nr == 0.0 { (C64::new(1.0, 0.0), C64::default()) } else { (x.scale(1.0 / nr), y.scale(1.0 / nr)) };
            rot[k] = (cs, sn);
            for j in k..=hi1 {
                let (u, v) = (h[at(k, j)], h[at(k + 1, j)]);
                h[at(k, j)] = cs.conj() * u + sn.conj() * v;
                h[at(k + 1, j)] = cs * v - sn * u;
            }
        }
        // ... then RQ + μI by applying the rotations' adjoints from the right.
        for k in l..hi1 {
            let (cs, sn) = rot[k];
            for i in l..=(k + 1).min(hi1) {
                let (u, v) = (h[at(i, k)], h[at(i, k + 1)]);
                h[at(i, k)] = u * cs + v * sn;
                h[at(i, k + 1)] = v * cs.conj() - u * sn.conj();
            }
        }
        for k in l..=hi1 {
            h[at(k, k)] = h[at(k, k)] + mu;
        }
    }
    eig
}

/// Largest modulus among `eig`.
pub fn spectral_radius(eig: &[C64]) -> f64 {
    eig.iter().fold(0.0, |m, z| m.max(z.abs()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sorted(mut v: Vec<C64>) -> Vec<C64> {
        v.sort_by(|a, b| (a.re, a.im).partial_cmp(&(b.re, b.im)).unwrap());
        v
    }

    #[test]
    fn companion_matrix_roots() {
        // (λ − 1)(λ − 2)(λ − 3)(λ − 4)(λ − 5) = λ⁵ − 15λ⁴ + 85λ³ − 225λ² + 274λ − 120
        let c = [-120.0, 274.0, -225.0, 85.0, -15.0];
        let n = 5;
        let mut a = vec![0.0; n * n];
        for i in 1..n {
            a[i * n + i - 1] = 1.0;
        }
        for i in 0..n {
            a[i * n + n - 1] = -c[i];
        }
        let e = sorted(eigenvalues(&a, n));
        for (k, z) in e.iter().enumerate() {
            assert!((z.re - (k + 1) as f64).abs() < 1e-8 && z.im.abs() < 1e-8, "{z:?}");
        }
    }

    #[test]
    fn rotation_gives_complex_pair() {
        let t: f64 = 0.7;
        let a = [t.cos(), -t.sin(), 0.0, t.sin(), t.cos(), 0.0, 0.0, 0.0, 0.5];
        let e = eigenvalues(&a, 3);
        let mut ims: Vec<f64> = e.iter().map(|z| z.im).collect();
        ims.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert!((ims[0] + t.sin()).abs() < 1e-12 && (ims[2] - t.sin()).abs() < 1e-12);
        assert!(e.iter().any(|z| (z.re - 0.5).abs() < 1e-12 && z.im.abs() < 1e-12));
        assert!((spectral_radius(&e) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn trace_and_determinant_of_random_matrix() {
        let n = 60;
        let mut s = 0x9E3779B97F4A7C15u64;
        let mut a = vec![0.0; n * n];
        for x in a.iter_mut() {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            *x = (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5;
        }
        let e = eigenvalues(&a, n);
        assert_eq!(e.len(), n);
        let tr: f64 = (0..n).map(|i| a[i * n + i]).sum();
        let sum = e.iter().fold(C64::default(), |acc, &z| acc + z);
        assert!((sum.re - tr).abs() < 1e-9 && sum.im.abs() < 1e-9, "{sum:?} vs {tr}");
        // log|det| from the eigenvalues against Gaussian elimination with partial pivoting.
        let mut m = a.clone();
        let mut logdet = 0.0;
        for k in 0..n {
            let p = (k..n).max_by(|&i, &j| m[i * n + k].abs().partial_cmp(&m[j * n + k].abs()).unwrap()).unwrap();
            for j in 0..n {
                m.swap(k * n + j, p * n + j);
            }
            let piv = m[k * n + k];
            logdet += piv.abs().ln();
            for i in k + 1..n {
                let f = m[i * n + k] / piv;
                for j in k..n {
                    m[i * n + j] -= f * m[k * n + j];
                }
            }
        }
        let logdet_e: f64 = e.iter().map(|z| z.abs().ln()).sum();
        assert!((logdet - logdet_e).abs() < 1e-8, "{logdet} vs {logdet_e}");
    }
}
