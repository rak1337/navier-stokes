//! Solver accuracy against exact and benchmark solutions. Run with `cargo test --release`.

use navier_stokes::validation;

fn assert_pass(c: validation::Check) {
    assert!(c.pass, "{}: {} = {:.3e} exceeds {:.1e} ({})", c.name, c.metric, c.value, c.tolerance, c.detail);
}

#[test]
fn poiseuille_matches_parabola() {
    assert_pass(validation::poiseuille(32));
}

#[test]
fn taylor_green_energy_decay() {
    assert_pass(validation::taylor_green(64));
}

#[test]
fn cavity_matches_ghia_re100() {
    assert_pass(validation::cavity(64, 100.0));
}

/// Force-driven channel at several relaxation times, for both collision models. A regularized
/// collision that drops the first non-equilibrium moment under forcing applies only (3 − ω)/2
/// of the force, which shows up here as a 40% error at τ = 0.55 and none at τ = 1.
#[test]
fn forced_channel_is_independent_of_tau() {
    use navier_stokes::lbm::{Boundary, Edges, Lbm};
    use navier_stokes::Real;
    let ny = 20usize;
    for reg in [true, false] {
        for tau in [0.55f64, 0.65, 0.8, 1.0] {
            let nu = (tau - 0.5) / 3.0;
            let mut e = Edges::periodic();
            e.top = Boundary::Wall;
            e.bottom = Boundary::Wall;
            let mut l = Lbm::new(4, ny, nu as Real, e);
            l.regularized = reg;
            let f = 8.0 * nu * 0.05 / (ny * ny) as f64;
            l.force[0] = f as Real;
            let steps = (1.5 * (ny * ny) as f64 / nu) as u64;
            for _ in 0..steps {
                l.step();
            }
            let h = ny as f64;
            let (mut num, mut den) = (0.0, 0.0);
            for y in 0..ny {
                let yc = y as f64 + 0.5;
                let exact = f / (2.0 * nu) * yc * (h - yc);
                num += (l.ux[l.idx(1, y)] as f64 - exact).powi(2);
                den += exact * exact;
            }
            let err = (num / den).sqrt();
            assert!(err < 0.01, "regularized={reg} tau={tau}: rel. L2 error {err:.3e}");
        }
    }
}
