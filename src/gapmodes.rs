//! Gap modes of a flat channel with damped CLI walls, by the k = 0 reduction to D1Q3 (WP2).
//!
//! For modes uniform along the wall, the linearised D2Q9 TRT channel of
//! [`crate::spectrum::channel_lbm`], summed over each group of the velocity component along the
//! wall, is D1Q3 BGK at τ (weights ⅔, ⅙, ⅙, c_s² = ⅓) whatever Λ is. Its odd moment j is
//! conserved, so it has no odd non-equilibrium part. On a flat wall every crossing link has the
//! same cut fraction q, so the wall rule (2) of the paper maps to the same rule on D1Q3:
//!
//! f₊(0, t+1) = (1 − β) f*₋(0, t) + β f*₋(0, t−1) + κ [f*₋(1, t) − f*₊(0, t)],
//!
//! and its mirror at the last node. κ = (1 − 2q)/(1 + 2q).
//!
//! The module gives that map as an exact dense matrix ([`channel_matrix`]). It also gives the
//! normal-mode (GKS) form. For a given λ the bulk has two solutions f*(x) = v z^x, and one wall
//! condition fixes the ratio of the two amplitudes. This defines a reflection coefficient
//! ([`reflection`]), and a channel mode is a zero of the round trip
//! R_wall² (z_r/z_l)^H = 1, with H = w − 1 + 2q the distance between the walls.

use crate::linalg::{eigenvalues, C64};

/// Lattice speed of sound squared of D1Q3 (and D2Q9).
pub const CS2: f64 = 1.0 / 3.0;
const W: [f64; 3] = [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0];
const C: [f64; 3] = [-1.0, 0.0, 1.0];

/// The BGK post-collision operator C = (1 − 1/τ) I + (1/τ) E of linearised D1Q3, with E the
/// projection onto the equilibrium w_k(ρ + 3c_k j). Indices 0, 1, 2 are c = −1, 0, +1.
pub fn collision(tau: f64) -> [[f64; 3]; 3] {
    let om = 1.0 / tau;
    let mut m = [[0.0; 3]; 3];
    for k in 0..3 {
        for l in 0..3 {
            let e = W[k] * (1.0 + 3.0 * C[k] * C[l]);
            m[k][l] = om * e + if k == l { 1.0 - om } else { 0.0 };
        }
    }
    m
}

/// The one-step map of the D1Q3 channel of `w` nodes on the state (f*(0..w), h_L, h_R), where
/// f* is the post-collision population and h_L = f*₋(0, t−1), h_R = f*₊(w−1, t−1) the lagged
/// halfway terms. Row-major, dimension 3w + 2.
pub fn channel_matrix(w: usize, q: f64, tau: f64, beta: f64) -> (Vec<f64>, usize) {
    assert!(w >= 2);
    let n = 3 * w + 2;
    let (hl, hr) = (3 * w, 3 * w + 1);
    let kappa = (1.0 - 2.0 * q) / (1.0 + 2.0 * q);
    let idx = |x: usize, k: usize| 3 * x + k;
    // Streaming plus wall: pre-collision f(x, t+1) as rows over the state.
    let mut s = vec![0.0; 3 * w * n];
    for x in 0..w {
        // c = 0 stays.
        s[idx(x, 1) * n + idx(x, 1)] = 1.0;
        // c = +1 comes from x − 1, or from the left wall.
        let r = idx(x, 2) * n;
        if x > 0 {
            s[r + idx(x - 1, 2)] = 1.0;
        } else {
            s[r + idx(0, 0)] += 1.0 - beta;
            s[r + hl] += beta;
            s[r + idx(1, 0)] += kappa;
            s[r + idx(0, 2)] -= kappa;
        }
        // c = −1 comes from x + 1, or from the right wall.
        let r = idx(x, 0) * n;
        if x + 1 < w {
            s[r + idx(x + 1, 0)] = 1.0;
        } else {
            s[r + idx(w - 1, 2)] += 1.0 - beta;
            s[r + hr] += beta;
            s[r + idx(w - 2, 2)] += kappa;
            s[r + idx(w - 1, 0)] -= kappa;
        }
    }
    let c = collision(tau);
    let mut a = vec![0.0; n * n];
    for x in 0..w {
        for k in 0..3 {
            let row = idx(x, k) * n;
            for l in 0..3 {
                let srow = idx(x, l) * n;
                for col in 0..n {
                    a[row + col] += c[k][l] * s[srow + col];
                }
            }
        }
    }
    a[hl * n + idx(0, 0)] = 1.0;
    a[hr * n + idx(w - 1, 2)] = 1.0;
    (a, n)
}

/// Largest ln|λ| of the channel map, leaving out the mass mode λ = 1, and that eigenvalue.
pub fn leading(w: usize, q: f64, tau: f64, beta: f64) -> (f64, C64) {
    let (a, n) = channel_matrix(w, q, tau, beta);
    let e = eigenvalues(&a, n);
    let mut best = (f64::NEG_INFINITY, C64::default());
    let mut mass_seen = false;
    let mut sorted = e.clone();
    sorted.sort_by(|x, y| ((x.re - 1.0).hypot(x.im)).partial_cmp(&(y.re - 1.0).hypot(y.im)).unwrap());
    for (i, z) in sorted.iter().enumerate() {
        if i == 0 && (z.re - 1.0).hypot(z.im) < 1e-8 {
            mass_seen = true;
            continue;
        }
        let r = z.abs().ln();
        if r > best.0 {
            best = (r, *z);
        }
    }
    assert!(mass_seen, "no mass mode at λ = 1");
    best
}

/// The smallest β in (0, `hi`] at which the channel grows (leading rate above `tol`), by
/// bisection to relative width `rel`. `None` if it is damped at `hi`.
pub fn threshold(w: usize, q: f64, tau: f64, hi: f64, tol: f64, rel: f64) -> Option<f64> {
    if leading(w, q, tau, hi).0 <= tol {
        return None;
    }
    let (mut lo, mut hi) = (0.0, hi);
    while hi - lo > rel * hi {
        let mid = 0.5 * (lo + hi);
        if leading(w, q, tau, mid).0 > tol {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Some(hi)
}

fn cexp(z: C64) -> C64 {
    let r = z.re.exp();
    C64::new(r * z.im.cos(), r * z.im.sin())
}
fn cln(z: C64) -> C64 {
    C64::new(z.abs().ln(), z.arg())
}
fn cs(z: C64, s: f64) -> C64 {
    C64::new(z.re * s, z.im * s)
}

fn det3(m: &[[C64; 3]; 3]) -> C64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

/// λI − C·diag(z, 1, 1/z): the bulk condition on f*(x) = v z^x, since f₋(x, t+1) = f*₋(x+1, t)
/// and f₊(x, t+1) = f*₊(x−1, t).
fn bulk(lambda: C64, z: C64, tau: f64) -> [[C64; 3]; 3] {
    let c = collision(tau);
    let d = [z, C64::new(1.0, 0.0), C64::new(1.0, 0.0) / z];
    let mut m = [[C64::default(); 3]; 3];
    for k in 0..3 {
        for l in 0..3 {
            m[k][l] = -cs(d[l], c[k][l]) + if k == l { lambda } else { C64::default() };
        }
    }
    m
}

/// The two bulk roots z of det(λI − C D(z)) = 0, each with its null vector v normalised to
/// density Σv = 1.
pub fn bulk_roots(lambda: C64, tau: f64) -> [(C64, [C64; 3]); 2] {
    // z·det is a quadratic a z² + b z + c; fit it from three values of z.
    let p = |z: C64| z * det3(&bulk(lambda, z, tau));
    let (p1, pm, p2) = (p(C64::new(1.0, 0.0)), p(C64::new(-1.0, 0.0)), p(C64::new(2.0, 0.0)));
    // p(1) = a + b + c, p(−1) = a − b + c, p(2) = 4a + 2b + c.
    let b = cs(p1 - pm, 0.5);
    let ac = cs(p1 + pm, 0.5);
    let a = cs(p2 - ac - cs(b, 2.0), 1.0 / 3.0);
    let c = ac - a;
    let disc = (b * b - cs(a * c, 4.0)).sqrt();
    let two_a = cs(a, 2.0);
    let roots = [(-b + disc) / two_a, (-b - disc) / two_a];
    roots.map(|z| {
        let m = bulk(lambda, z, tau);
        // Null vector as the cross product of the two best-conditioned rows.
        let cross = |r: &[C64; 3], s: &[C64; 3]| [r[1] * s[2] - r[2] * s[1], r[2] * s[0] - r[0] * s[2], r[0] * s[1] - r[1] * s[0]];
        let cands = [cross(&m[0], &m[1]), cross(&m[0], &m[2]), cross(&m[1], &m[2])];
        let norm = |v: &[C64; 3]| v.iter().map(|x| x.abs()).sum::<f64>();
        let v = *cands.iter().max_by(|x, y| norm(x).partial_cmp(&norm(y)).unwrap()).unwrap();
        let rho = v[0] + v[1] + v[2];
        (z, [v[0] / rho, v[1] / rho, v[2] / rho])
    })
}

/// Left-wall condition on one bulk solution: f*₊(−1) of the bulk extension minus what the wall
/// rule supplies. A wall solution A·(z₁, v₁) + B·(z₂, v₂) needs A g₁ + B g₂ = 0.
fn wall_condition(lambda: C64, z: C64, v: &[C64; 3], q: f64, beta: f64) -> C64 {
    let kappa = (1.0 - 2.0 * q) / (1.0 + 2.0 * q);
    let one = C64::new(1.0, 0.0);
    let halfway = cs(one, 1.0 - beta) + cs(one / lambda, beta);
    v[2] / z - halfway * v[0] - cs(v[0] * z - v[2], kappa)
}

/// One wall's reflection at λ: (R_wall, z_l, z_r), where z_l is the incoming (left-going,
/// arg z > 0) root and z_r the outgoing one, and R_wall the ratio of outgoing to incoming
/// amplitude referred to the wall position, a distance q outside the first node. A channel
/// of width w has a mode at λ exactly when R_wall² (z_r/z_l)^H = 1, H = w − 1 + 2q.
pub fn reflection(lambda: C64, q: f64, tau: f64, beta: f64) -> (C64, C64, C64) {
    let [r0, r1] = bulk_roots(lambda, tau);
    let (l, r) = if r0.0.arg() > r1.0.arg() { (r0, r1) } else { (r1, r0) };
    let (gl, gr) = (wall_condition(lambda, l.0, &l.1, q, beta), wall_condition(lambda, r.0, &r.1, q, beta));
    let r_node = -(gl / gr);
    let r_wall = r_node * cexp(cs(cln(r.0 / l.0), -q));
    (r_wall, l.0, r.0)
}

/// Low-frequency coefficients at λ = e^{iω}: a = ln|R_wall|/ω² and the spatial attenuation
/// per cell α = ln|z_l/z_r|/ω², each at the given small ω. At leading order the channel's
/// threshold is a(β_c) = α H/2 for every gap mode at once.
pub fn low_frequency(q: f64, tau: f64, beta: f64, omega: f64) -> (f64, f64) {
    let lambda = C64::new(omega.cos(), omega.sin());
    let (rw, zl, zr) = reflection(lambda, q, tau, beta);
    (rw.abs().ln() / (omega * omega), (zl.abs() / zr.abs()).ln() / (omega * omega))
}

#[cfg(all(test, feature = "f64"))]
mod tests {
    use super::*;

    #[test]
    fn round_trip_matches_dense_eigenvalue() {
        // The leading gap mode of the dense map must satisfy R_wall² (z_r/z_l)^H = 1.
        let (w, q, tau, beta) = (12, 0.9, 0.505, 0.1);
        let (_, lam) = leading(w, q, tau, beta);
        let lam = if lam.im < 0.0 { lam.conj() } else { lam };
        let (rw, zl, zr) = reflection(lam, q, tau, beta);
        let h = w as f64 - 1.0 + 2.0 * q;
        let rt = rw * rw * cexp(cs(cln(zr / zl), h));
        assert!((rt.re - 1.0).hypot(rt.im) < 1e-8, "round trip {rt:?} at λ = {lam:?}");
    }

    #[test]
    fn attenuation_is_twice_nu_over_cs_cubed() {
        let tau = 0.6;
        let nu = (tau - 0.5) / 3.0;
        let (_, alpha) = low_frequency(0.7, tau, 0.1, 1e-3);
        let expect = 2.0 * nu / CS2.powf(1.5);
        assert!((alpha / expect - 1.0).abs() < 1e-3, "α = {alpha}, 2ν/c_s³ = {expect}");
    }
}
