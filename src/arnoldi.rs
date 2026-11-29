//! Matrix-free Arnoldi for the staggered (period-2) mode of one time step.
//!
//! [`crate::spectrum`] builds the dense Jacobian of the step, one pair of steps per unknown, and
//! computes every eigenvalue. That stops at a few thousand unknowns (the annulus at N ≈ 24).
//! This module needs only Jacobian-vector products, each a central difference of two steps,
//! J·v ≈ (S(x₀ + εv) − S(x₀ − εv)) / 2ε, which reaches the annulus at N = 128 and beyond.
//!
//! The staggered mode sits near λ = −1, among many other modes on or near the unit circle.
//! Arnoldi runs on the filter P = (I − J)/2 instead of J. P maps λ = −1 to 1, the mass mode
//! and the slow viscous modes near λ = 1 to about 0, and the unit disk into itself (|μ| ≤ 1, with
//! equality only at λ = −1). So for a damped scheme the staggered mode is P's dominant
//! eigenvalue, and the Krylov space converges to it first. The eigenvalue of J is λ = 1 − 2μ.
//!
//! The iteration is explicitly restarted Arnoldi with modified Gram–Schmidt applied twice,
//! restarted from the real part of the Ritz vector of the target. The target is the Ritz
//! value whose λ has |arg λ| > 0.9π and the largest |μ|, as in [`crate::spectrum::staggered`].
//! With flow on a curved wall the target is a complex-conjugate pair a few 1e-6 off the real
//! axis, not a real eigenvalue, so the mode is kept as a complex vector z. The real part of z
//! lies in the pair's invariant plane, so it is a valid restart. The result's residual
//! ‖Jz − λz‖ comes from two fresh products, not from the Arnoldi estimate.
//!
//! The Krylov dimension matters: at N = 16 the next mode on the branch is at |λ| = 0.9962, and
//! a dimension of 80 does not separate the pair in 60 cycles. A dimension of 150 converges it
//! in 4. At N = 128 (72,288 unknowns) the next mode is 1.8e-6 below the target: the default
//! of 200 stalls at a residual of 2.7e-6, and 500 converges in 31 cycles (440 s). Check
//! `estimate` against the tolerance before using a result.
//!
//! Use the 64-bit build. In 32 bits the differences are round-off.

use crate::lbm::Lbm;
use crate::linalg::{eigenvalues, C64};

/// Settings for [`staggered_mode`].
#[derive(Clone, Copy, Debug)]
pub struct ArnoldiOptions {
    /// Krylov dimension per cycle.
    pub krylov: usize,
    /// Maximum number of restart cycles.
    pub restarts: usize,
    /// Stop when the Arnoldi residual estimate of the target, relative to |μ|, is below this.
    pub tol: f64,
}

impl Default for ArnoldiOptions {
    fn default() -> Self {
        ArnoldiOptions { krylov: 200, restarts: 60, tol: 1e-12 }
    }
}

/// The staggered mode found by [`staggered_mode`].
#[derive(Clone, Debug)]
pub struct StaggeredMode {
    /// Number of unknowns ([`Lbm::state`]).
    pub n: usize,
    /// Its eigenvalue of J, from the Ritz value.
    pub lambda: C64,
    /// ‖Jz − λz‖ for the unit mode z, from two fresh products.
    pub residual: f64,
    /// Arnoldi's own residual estimate in the last cycle, relative to |μ|.
    pub estimate: f64,
    /// Jacobian-vector products used (two steps each).
    pub matvecs: usize,
    /// Restart cycles used.
    pub cycles: usize,
    /// The last cycle's Ritz values as eigenvalues of J, by |μ| largest first (at most 8).
    pub ritz: Vec<C64>,
    /// The mode z = re + i·im, a unit vector in the layout of [`Lbm::state`].
    pub re: Vec<f64>,
    pub im: Vec<f64>,
}

impl StaggeredMode {
    /// Growth rate per step, ln|λ|.
    pub fn rate(&self) -> f64 {
        self.lambda.abs().ln()
    }
}

/// Jacobian-vector products of one step about a base state.
pub struct StepOperator<'a> {
    base: &'a Lbm,
    x0: Vec<f64>,
    eps: f64,
}

impl<'a> StepOperator<'a> {
    pub fn new(base: &'a Lbm) -> Self {
        let x0 = base.state();
        // A unit vector spread over n entries has entries of about 1/√n. Scaling the
        // perturbation by √n makes each entry about 1e-5: round-off stays near 1e-12 and the
        // truncation error, from the 1/ρ in the equilibrium, near 1e-10.
        let eps = 1e-5 * (x0.len() as f64).sqrt();
        StepOperator { base, x0, eps }
    }

    pub fn n(&self) -> usize {
        self.x0.len()
    }

    /// J·v by a central difference of two steps.
    pub fn apply(&self, v: &[f64]) -> Vec<f64> {
        let nv = norm(v);
        if nv == 0.0 {
            return vec![0.0; v.len()];
        }
        let s = self.eps / nv;
        let run = |sign: f64| {
            let mut a = self.base.clone();
            let x: Vec<f64> = self.x0.iter().zip(v).map(|(x, d)| x + sign * s * d).collect();
            a.set_state(&x);
            a.step();
            let y = a.state();
            assert_eq!(y.len(), x.len(), "the state layout changed during the step");
            y
        };
        let (p, m) = rayon::join(|| run(1.0), || run(-1.0));
        p.iter().zip(&m).map(|(a, b)| (a - b) / (2.0 * s)).collect()
    }
}

/// The staggered mode of one step about `base`, by Arnoldi on P = (I − J)/2.
pub fn staggered_mode(base: &Lbm, opt: &ArnoldiOptions) -> StaggeredMode {
    let op = StepOperator::new(base);
    let n = op.n();
    let p = |v: &[f64]| -> Vec<f64> {
        let jv = op.apply(v);
        v.iter().zip(&jv).map(|(a, b)| 0.5 * (a - b)).collect()
    };
    // Deterministic random start, so runs are repeatable.
    let mut seed = 0x9E37_79B9_7F4A_7C15u64;
    let mut x: Vec<f64> = (0..n)
        .map(|_| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            (seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        })
        .collect();
    normalize(&mut x);
    let (mut matvecs, mut cycles) = (0usize, 0usize);
    let (mut theta, mut estimate, mut ritz) = (C64::default(), f64::INFINITY, Vec::new());
    let mut z = (x.clone(), vec![0.0f64; n]);
    while cycles < opt.restarts {
        cycles += 1;
        let m = opt.krylov.min(n);
        let mut v: Vec<Vec<f64>> = vec![x.clone()];
        let mut h = vec![0.0f64; (m + 1) * m];
        let mut dim = m;
        for j in 0..m {
            let mut w = p(&v[j]);
            matvecs += 1;
            for _ in 0..2 {
                for (i, vi) in v.iter().enumerate() {
                    let d = dot(&w, vi);
                    h[i * m + j] += d;
                    axpy(&mut w, -d, vi);
                }
            }
            let hn = norm(&w);
            h[(j + 1) * m + j] = hn;
            if hn < 1e-14 {
                dim = j + 1;
                break;
            }
            w.iter_mut().for_each(|a| *a /= hn);
            v.push(w);
        }
        let hm: Vec<f64> = (0..dim * dim).map(|k| h[(k / dim) * m + k % dim]).collect();
        let mut th = eigenvalues(&hm, dim);
        th.sort_by(|a, b| b.abs().partial_cmp(&a.abs()).unwrap());
        ritz = th.iter().take(8).map(|&t| to_lambda(t)).collect();
        theta = th
            .iter()
            .copied()
            .filter(|&t| to_lambda(t).arg().abs() > 0.9 * std::f64::consts::PI)
            .max_by(|a, b| a.abs().partial_cmp(&b.abs()).unwrap())
            .unwrap_or(th[0]);
        let y = small_eigenvector(&hm, dim, theta);
        estimate = h[dim * m + dim - 1].abs() * y[dim - 1].abs() / theta.abs();
        // Ritz vector z = V·y, phase-fixed so its largest entry is real.
        let k = (0..dim).max_by(|&a, &b| y[a].abs().partial_cmp(&y[b].abs()).unwrap()).unwrap();
        let ph = y[k].conj() / C64::new(y[k].abs(), 0.0);
        let (mut zr, mut zi) = (vec![0.0f64; n], vec![0.0f64; n]);
        for (c, vc) in y.iter().zip(&v) {
            let c = *c * ph;
            axpy(&mut zr, c.re, vc);
            axpy(&mut zi, c.im, vc);
        }
        z = (zr, zi);
        x = z.0.clone();
        normalize(&mut x);
        if estimate < opt.tol || dim < m {
            break;
        }
    }
    let lambda = to_lambda(theta);
    let (mut re, mut im) = z;
    let s = (dot(&re, &re) + dot(&im, &im)).sqrt();
    re.iter_mut().chain(im.iter_mut()).for_each(|a| *a /= s);
    // J z − λ z, with J real: (J re − λr re + λi im) + i (J im − λr im − λi re).
    let (jr, ji) = rayon::join(|| op.apply(&re), || op.apply(&im));
    matvecs += 2;
    let residual = (0..n)
        .map(|k| {
            let a = jr[k] - lambda.re * re[k] + lambda.im * im[k];
            let b = ji[k] - lambda.re * im[k] - lambda.im * re[k];
            a * a + b * b
        })
        .sum::<f64>()
        .sqrt();
    StaggeredMode { n, lambda, residual, estimate, matvecs, cycles, ritz, re, im }
}

fn to_lambda(mu: C64) -> C64 {
    C64::new(1.0 - 2.0 * mu.re, -2.0 * mu.im)
}

/// Unit eigenvector of the real row-major `n × n` matrix `a` for its eigenvalue `theta`, by
/// two steps of inverse iteration with a slightly shifted θ.
fn small_eigenvector(a: &[f64], n: usize, theta: C64) -> Vec<C64> {
    let shift = theta + C64::new(1e-10 * theta.abs().max(1e-300), 0.0);
    let mut y = vec![C64::new(1.0, 0.0); n];
    for _ in 0..3 {
        let mut m: Vec<C64> = a.iter().map(|&v| C64::new(v, 0.0)).collect();
        for i in 0..n {
            m[i * n + i] = m[i * n + i] - shift;
        }
        y = solve(&mut m, n, y);
        let s = y.iter().map(|z| z.abs().powi(2)).sum::<f64>().sqrt();
        y.iter_mut().for_each(|z| *z = *z / C64::new(s, 0.0));
    }
    y
}

/// Solve m·x = b by Gaussian elimination with partial pivoting; `m` is overwritten.
fn solve(m: &mut [C64], n: usize, mut b: Vec<C64>) -> Vec<C64> {
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| m[i * n + c].abs().partial_cmp(&m[j * n + c].abs()).unwrap()).unwrap();
        if p != c {
            for k in 0..n {
                m.swap(c * n + k, p * n + k);
            }
            b.swap(c, p);
        }
        let d = m[c * n + c];
        let d = if d.abs() == 0.0 { C64::new(1e-300, 0.0) } else { d };
        for r in c + 1..n {
            let f = m[r * n + c] / d;
            if f.abs() == 0.0 {
                continue;
            }
            for k in c..n {
                m[r * n + k] = m[r * n + k] - f * m[c * n + k];
            }
            b[r] = b[r] - f * b[c];
        }
    }
    let mut x = vec![C64::default(); n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for k in r + 1..n {
            s = s - m[r * n + k] * x[k];
        }
        let d = m[r * n + r];
        x[r] = s / if d.abs() == 0.0 { C64::new(1e-300, 0.0) } else { d };
    }
    x
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

fn normalize(a: &mut [f64]) {
    let s = norm(a);
    a.iter_mut().for_each(|x| *x /= s);
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    y.iter_mut().zip(x).for_each(|(y, x)| *y += a * x);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::benchmark::Walls;
    use crate::lbm::Collision;
    use crate::spectrum::{channel_lbm, settle, spectrum, staggered};

    const TRT: Collision = Collision::Trt { magic: 3.0 / 16.0 };

    /// On a damped channel the Arnoldi staggered eigenvalue matches the dense spectrum's.
    #[test]
    #[cfg_attr(not(feature = "f64"), ignore = "needs the 64-bit build")]
    fn arnoldi_matches_dense_staggered_mode() {
        for (walls, q) in [(Walls::CliDamped, 0.3), (Walls::Bouzidi, 0.3), (Walls::CliDamped, 0.8)] {
            let mut l = channel_lbm(8, q, walls, TRT, 0.8);
            settle(&mut l, 1e-14, 10);
            let dense = staggered(&spectrum(&l)).unwrap();
            let m = staggered_mode(&l, &ArnoldiOptions::default());
            assert!((m.lambda - dense).abs() < 1e-9, "{walls:?} q={q}: arnoldi {:?}, dense {dense:?}", m.lambda);
            assert!(m.residual < 1e-7, "{walls:?} q={q}: residual {:e}", m.residual);
        }
    }

    /// Plain CLI at rest: the staggered mode is exactly neutral, λ = −1.
    #[test]
    #[cfg_attr(not(feature = "f64"), ignore = "needs the 64-bit build")]
    fn arnoldi_finds_neutral_cli_mode() {
        let mut l = channel_lbm(8, 0.3, Walls::Cli, TRT, 0.8);
        settle(&mut l, 1e-14, 10);
        let m = staggered_mode(&l, &ArnoldiOptions::default());
        assert!((m.lambda.abs() - 1.0).abs() < 1e-9, "{:?}", m.lambda);
        assert!(m.residual < 1e-7, "residual {:e}", m.residual);
    }
}
