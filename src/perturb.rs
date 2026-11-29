//! Perturbation theory for the staggered wall mode (research plan WP1).
//!
//! Plain CLI leaves a period-2 eigenvalue at λ₀ = −1 at rest and makes it grow once the fluid
//! moves. This module explains the growth from the step's Jacobian J(s) about the manufactured
//! annulus flow of [`crate::mms`], where s is the signed Reynolds number. The base state is
//! analytic in s, so
//!
//! J(s) = J₀ + s J₁ + s² J₂ + O(s³),
//!
//! and J₁, J₂ are fitted from Jacobians at s = 0, ±a, ±2a by fourth-order central differences.
//! The eigenspace of λ₀ in J₀ may be degenerate. With R and L right and left bases of it,
//! biorthonormal (LᵀR = I), the eigenvalues that leave λ₀ are, to second order, those of the
//! m × m matrix
//!
//! λ₀ I + s M₁ + s² M₂,  M₁ = Lᵀ J₁ R,  M₂ = Lᵀ J₂ R + Lᵀ J₁ S J₁ R,
//!
//! with S = (λ₀ − J₀)⁻¹ on the complement of the eigenspace. S J₁ R is found by one bordered
//! solve, not a sum over the other modes, so no truncation is involved. All of this needs the
//! 64-bit build.

use crate::benchmark::Walls;
use crate::lbm::{Collision, Lbm, WallScheme};
use crate::linalg::{eigenvalues, null_space, Lu, C64};

/// A converged annulus flow with the wall switched to plain CLI.
pub struct Base {
    pub re: f64,
    pub u_max: f64,
    /// Relative velocity change over the last check interval of the damped-CLI run.
    pub residual: f64,
    pub lbm: Lbm,
}

/// The annulus of [`crate::mms::annulus`] at signed Reynolds number `re`, TRT at Λ = 3/16,
/// converged with damped CLI (the same steady state) and then switched to plain CLI.
pub fn annulus_cli(n: usize, tau: f64, re: f64) -> Base {
    let (tol, max_steps) = if re == 0.0 { (0.0, 2) } else { (1e-13, 20_000_000) };
    let (p, mut lbm) = crate::mms::annulus_base(n, Walls::CliDamped, Collision::TRT, tau, re, tol, max_steps);
    lbm.set_wall_scheme(WallScheme::Cli);
    Base { re, u_max: p.u_max, residual: p.residual, lbm }
}

/// A right and left basis of the eigenspace of λ₀, biorthonormal.
pub struct Eigenspace {
    pub lambda0: f64,
    /// Trailing diagonal of R in the pivoted QR of J − λ₀I: the rank gap.
    pub diag_tail: Vec<f64>,
    pub right: Vec<Vec<f64>>,
    pub left: Vec<Vec<f64>>,
    /// Smallest singular value of the m × m matrix LᵀR before normalisation, by the smallest
    /// |pivot|. Near zero means λ₀ is defective (a Jordan block), and the expansion in s does
    /// not apply.
    pub gram_min_pivot: f64,
}

/// The null space of J − λ₀I and of its transpose, the right and left eigenvectors of λ₀.
pub fn eigenspace(j: &[f64], n: usize, lambda0: f64, rtol: f64) -> Eigenspace {
    let mut a = j.to_vec();
    for i in 0..n {
        a[i * n + i] -= lambda0;
    }
    let (diag, right) = null_space(&a, n, n, rtol);
    let at: Vec<f64> = (0..n * n).map(|e| a[(e % n) * n + e / n]).collect();
    let (_, mut left) = null_space(&at, n, n, rtol);
    let m = right.len();
    assert_eq!(left.len(), m, "left and right null spaces differ in dimension");
    // G = LᵀR; replace L by L G⁻ᵀ so that LᵀR = I.
    let mut g = vec![0.0; m * m];
    for i in 0..m {
        for k in 0..m {
            g[i * m + k] = dot(&left[i], &right[k]);
        }
    }
    let gram_min_pivot = min_pivot(&g, m);
    if m > 0 {
        let gt: Vec<f64> = (0..m * m).map(|e| g[(e % m) * m + e / m]).collect();
        let lu = Lu::new(gt, m).expect("LᵀR is singular: λ₀ is defective");
        // New left vector k = Σ_i L_i (G⁻ᵀ)_{ik}: solve Gᵀ X = I column by column.
        let mut x = vec![0.0; m * m];
        for k in 0..m {
            let mut e = vec![0.0; m];
            e[k] = 1.0;
            lu.solve(&mut e);
            for i in 0..m {
                x[i * m + k] = e[i];
            }
        }
        let old = left.clone();
        for (k, lk) in left.iter_mut().enumerate() {
            for (t, v) in lk.iter_mut().enumerate() {
                *v = (0..m).map(|i| old[i][t] * x[i * m + k]).sum();
            }
        }
    }
    let tail = diag[diag.len().saturating_sub(m + 4)..].to_vec();
    Eigenspace { lambda0, diag_tail: tail, right, left, gram_min_pivot }
}

/// J₁ and J₂ in J(s) = J₀ + s J₁ + s² J₂, from Jacobians at s = 0, ±a, ±2a (fourth order).
pub fn expansion(j: [&[f64]; 5], a: f64) -> (Vec<f64>, Vec<f64>) {
    let [j0, jp, jm, jp2, jm2] = j;
    let j1 = (0..j0.len()).map(|e| (8.0 * (jp[e] - jm[e]) - (jp2[e] - jm2[e])) / (12.0 * a)).collect();
    let j2 = (0..j0.len()).map(|e| (16.0 * (jp[e] + jm[e]) - (jp2[e] + jm2[e]) - 30.0 * j0[e]) / (24.0 * a * a)).collect();
    (j1, j2)
}

/// The first- and second-order matrices M₁ and M₂ (row-major, m × m) of the module docs.
/// Also returns the vectors J₁R and S J₁R, column by column, for splitting M₂ by site.
pub struct Shift {
    pub m: usize,
    pub m1: Vec<f64>,
    pub m2: Vec<f64>,
    /// Lᵀ J₂ R alone, the direct part of M₂.
    pub m2_direct: Vec<f64>,
    pub j1r: Vec<Vec<f64>>,
    pub j2r: Vec<Vec<f64>>,
    pub sj1r: Vec<Vec<f64>>,
}

pub fn shift(j0: &[f64], j1: &[f64], j2: &[f64], n: usize, space: &Eigenspace) -> Shift {
    let (r, l) = (&space.right, &space.left);
    let m = r.len();
    let j1r: Vec<Vec<f64>> = r.iter().map(|v| matvec(j1, n, v)).collect();
    let j2r: Vec<Vec<f64>> = r.iter().map(|v| matvec(j2, n, v)).collect();
    // Bordered system [λ₀ − J₀, R; Lᵀ, 0] [w; z] = [(I − R Lᵀ) J₁ r_k; 0]. Its solution w is
    // S J₁ r_k, with Lᵀw = 0; z is zero up to rounding because the right side has no part
    // along R.
    let nb = n + m;
    let mut b = vec![0.0; nb * nb];
    for i in 0..n {
        for k in 0..n {
            b[i * nb + k] = -j0[i * n + k];
        }
        b[i * nb + i] += space.lambda0;
        for (t, rt) in r.iter().enumerate() {
            b[i * nb + n + t] = rt[i];
        }
    }
    for (t, lt) in l.iter().enumerate() {
        for k in 0..n {
            b[(n + t) * nb + k] = lt[k];
        }
    }
    let lu = Lu::new(b, nb).expect("bordered resolvent system is singular");
    let sj1r: Vec<Vec<f64>> = j1r
        .iter()
        .map(|v| {
            let mut rhs = v.clone();
            for (rt, lt) in r.iter().zip(l) {
                let c = dot(lt, v);
                axpy(&mut rhs, -c, rt);
            }
            rhs.resize(nb, 0.0);
            lu.solve(&mut rhs);
            rhs.truncate(n);
            rhs
        })
        .collect();
    let j1sj1r: Vec<Vec<f64>> = sj1r.iter().map(|w| matvec(j1, n, w)).collect();
    let (mut m1, mut m2, mut m2d) = (vec![0.0; m * m], vec![0.0; m * m], vec![0.0; m * m]);
    for i in 0..m {
        for k in 0..m {
            m1[i * m + k] = dot(&l[i], &j1r[k]);
            m2d[i * m + k] = dot(&l[i], &j2r[k]);
            m2[i * m + k] = m2d[i * m + k] + dot(&l[i], &j1sj1r[k]);
        }
    }
    Shift { m, m1, m2, m2_direct: m2d, j1r, j2r, sj1r }
}

/// A channel of vertical thickness `height` between two parallel straight walls of slope
/// `rise`/n in an n × n periodic box, driven along the walls by the body force of a planar
/// Poiseuille flow of peak speed `u_max`, and converged with `walls`. With `rise` = 0 the walls
/// are lattice rows and every link has the same q; with `rise` = n they are diagonals, again
/// with q the same along each wall; other rises make q vary along a straight wall. Mass is
/// restored every 8 steps, as in the annulus. The lower wall is y = (rise/n)·x + `offset`
/// (mod n). With `offset` = −height/2 the channel is symmetric under point inversion through
/// the origin, a cell corner, which maps the flow to its reverse. Returns the solver and its
/// measured peak speed.
#[allow(clippy::too_many_arguments)]
pub fn tilted_channel(n: usize, rise: usize, height: f64, offset: f64, tau: f64, u_max: f64, walls: Walls) -> (Lbm, f64) {
    use crate::lbm::Edges;
    use crate::Real;
    let nf = n as f64;
    let s = rise as f64 / nf;
    let b = offset;
    let inside = move |x: f64, y: f64| {
        let d = (y - s * x - b).rem_euclid(nf);
        !(d > 0.0 && d < height)
    };
    let nu = (tau - 0.5) / 3.0;
    let mut l = Lbm::new(n, n, nu as Real, Edges::periodic());
    l.collision = Collision::TRT;
    let mask: Vec<bool> = (0..n * n).map(|k| inside((k % n) as f64 + 0.5, (k / n) as f64 + 0.5)).collect();
    l.set_solid_mask(mask);
    l.set_curved_walls(inside);
    l.set_wall_scheme(walls.scheme());
    let norm = (1.0 + s * s).sqrt();
    let h = height / norm;
    let f = 8.0 * nu * u_max / (h * h);
    l.force = [(f / norm) as Real, (f * s / norm) as Real];
    l.init(|_, _| (1.0, 0.0, 0.0));
    let m0 = l.mass();
    l.step();
    l.step();
    let mut prev = l.state();
    if u_max != 0.0 {
        for _ in 0..20_000 {
            for k in 0..1000 {
                l.step();
                if (k + 1) % 8 == 0 {
                    let dm = m0 - l.mass();
                    l.add_mass(dm);
                }
            }
            let cur = l.state();
            let d = cur.iter().zip(&prev).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
            prev = cur;
            if d < 1e-15 || !l.is_healthy() {
                break;
            }
        }
    }
    let peak = l.ux.iter().zip(&l.uy).zip(l.solid()).filter(|(_, &sd)| !sd).fold(0.0f64, |m, ((&u, &v), _)| m.max((u as f64).hypot(v as f64)));
    (l, peak)
}

/// Split an eigenvalue μ of M₂ into the rows of the state it comes from:
/// μ = Σ_rows u_row (J₂v + J₁SJ₁v)_row / (u·v), with v = R y_r and u = L y_l built from the right
/// and left eigenvectors of M₂ (m = 2 only). Returns μ and the per-row contributions.
pub fn split_by_row(space: &Eigenspace, sh: &Shift, j1: &[f64], n: usize, which: usize) -> (C64, Vec<C64>) {
    assert_eq!(sh.m, 2);
    let [a, b, c, d] = [sh.m2[0], sh.m2[1], sh.m2[2], sh.m2[3]];
    let tr = 0.5 * (a + d);
    let disc = C64::new(0.25 * (a - d) * (a - d) + b * c, 0.0).sqrt();
    let mu = if which == 0 { C64::new(tr, 0.0) + disc } else { C64::new(tr, 0.0) - disc };
    let ca = C64::new(a, 0.0);
    // (M₂ − μ) y_r = 0 and y_lᵀ(M₂ − μ) = 0.
    let yr = [C64::new(b, 0.0), mu - ca];
    let yl = [C64::new(c, 0.0), mu - ca];
    let comb = |basis: &[Vec<f64>], y: &[C64; 2]| -> (Vec<f64>, Vec<f64>) {
        let re = (0..n).map(|t| basis[0][t] * y[0].re + basis[1][t] * y[1].re).collect();
        let im = (0..n).map(|t| basis[0][t] * y[0].im + basis[1][t] * y[1].im).collect();
        (re, im)
    };
    let (vr, vi) = comb(&space.right, &yr);
    let (ur, ui) = comb(&space.left, &yl);
    // w = Σ_k y_r,k (J₂ r_k + J₁ S J₁ r_k).
    let mut wr = vec![0.0; n];
    let mut wi = vec![0.0; n];
    for k in 0..2 {
        let j1s = matvec(j1, n, &sh.sj1r[k]);
        for t in 0..n {
            let x = sh.j2r[k][t] + j1s[t];
            wr[t] += yr[k].re * x;
            wi[t] += yr[k].im * x;
        }
    }
    let uv = C64::new(dot(&ur, &vr) - dot(&ui, &vi), dot(&ur, &vi) + dot(&ui, &vr));
    let rows: Vec<C64> = (0..n).map(|t| C64::new(ur[t], ui[t]) * C64::new(wr[t], wi[t]) / uv).collect();
    (mu, rows)
}

/// Eigenvalues of λ₀ I + s M₁ + s² M₂, largest modulus first.
pub fn predicted(space: &Eigenspace, sh: &Shift, s: f64) -> Vec<C64> {
    let m = sh.m;
    let a: Vec<f64> = (0..m * m)
        .map(|e| if e / m == e % m { space.lambda0 } else { 0.0 } + s * sh.m1[e] + s * s * sh.m2[e])
        .collect();
    let mut e = eigenvalues(&a, m);
    e.sort_by(|x, y| y.abs().partial_cmp(&x.abs()).unwrap());
    e
}

pub fn matvec(a: &[f64], n: usize, v: &[f64]) -> Vec<f64> {
    use rayon::prelude::*;
    a.par_chunks(n).map(|row| dot(row, v)).collect()
}

pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn axpy(y: &mut [f64], a: f64, x: &[f64]) {
    for (p, q) in y.iter_mut().zip(x) {
        *p += a * q;
    }
}

/// Smallest |pivot| of Gaussian elimination with partial pivoting, relative to the largest
/// entry: a cheap conditioning measure for a small matrix.
fn min_pivot(a: &[f64], n: usize) -> f64 {
    if n == 0 {
        return 1.0;
    }
    let scale = a.iter().fold(0.0f64, |m, x| m.max(x.abs()));
    let mut a = a.to_vec();
    let mut least = f64::INFINITY;
    for k in 0..n {
        let p = (k..n).max_by(|&i, &j| a[i * n + k].abs().partial_cmp(&a[j * n + k].abs()).unwrap()).unwrap();
        for j in 0..n {
            a.swap(k * n + j, p * n + j);
        }
        let d = a[k * n + k];
        least = least.min(d.abs());
        if d == 0.0 {
            break;
        }
        for i in k + 1..n {
            let f = a[i * n + k] / d;
            for j in k..n {
                a[i * n + j] -= f * a[k * n + j];
            }
        }
    }
    least / scale
}

#[cfg(all(test, feature = "f64"))]
mod tests {
    use super::*;

    /// A 4 × 4 matrix with a double eigenvalue −1 and a known second-order splitting.
    #[test]
    fn degenerate_shift_on_small_matrix() {
        // J(s) = diag(−1, −1, 0.5, 0.2) + s J₁ + s² J₂ with J₁ coupling the pair to the rest only.
        let n = 4;
        let mut j0 = vec![0.0; 16];
        for (i, d) in [-1.0, -1.0, 0.5, 0.2].iter().enumerate() {
            j0[i * n + i] = *d;
        }
        let mut j1 = vec![0.0; 16];
        j1[2] = 0.3; // (0,2)
        j1[2 * n] = 0.4; // (2,0)
        j1[n + 3] = 0.2; // (1,3)
        j1[3 * n + 1] = -0.5; // (3,1)
        let mut j2 = vec![0.0; 16];
        j2[1] = 0.1; // (0,1)
        let space = eigenspace(&j0, n, -1.0, 1e-12);
        assert_eq!(space.right.len(), 2);
        let sh = shift(&j0, &j1, &j2, n, &space);
        assert!(sh.m1.iter().all(|x| x.abs() < 1e-14));
        // Exact M₂ in the basis e₀, e₁: [[0.3·0.4/(−1.5), 0.1], [0, 0.2·(−0.5)/(−1.2)]].
        let want = [0.12 / -1.5, 0.1, 0.0, -0.1 / -1.2];
        // The basis may be any rotation of e₀, e₁; compare invariants.
        let tr = sh.m2[0] + sh.m2[3];
        let det = sh.m2[0] * sh.m2[3] - sh.m2[1] * sh.m2[2];
        assert!((tr - (want[0] + want[3])).abs() < 1e-12, "{tr}");
        assert!((det - (want[0] * want[3] - want[1] * want[2])).abs() < 1e-12, "{det}");
    }
}
