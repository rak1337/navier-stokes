//! Solver accuracy against exact and benchmark solutions. Run with `cargo test --release`.
// Casts from `Real` are needed with the `f64` feature; they are no-ops in the f32 build.
#![allow(clippy::unnecessary_cast)]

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

/// Force-driven channel at several relaxation times, for every collision model. A regularized
/// collision that drops the first non-equilibrium moment under forcing applies only (3 − ω)/2
/// of the force, which shows up here as a 40% error at τ = 0.55 and none at τ = 1.
#[test]
fn forced_channel_is_independent_of_tau() {
    use navier_stokes::lbm::{Boundary, Collision, Edges, Lbm};
    use navier_stokes::Real;
    let ny = 20usize;
    for col in [Collision::Regularized, Collision::Bgk, Collision::TRT] {
        for tau in [0.55f64, 0.65, 0.8, 1.0] {
            let nu = (tau - 0.5) / 3.0;
            let mut e = Edges::periodic();
            e.top = Boundary::Wall;
            e.bottom = Boundary::Wall;
            let mut l = Lbm::new(4, ny, nu as Real, e);
            l.collision = col;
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
            assert!(err < 0.01, "{col:?} tau={tau}: rel. L2 error {err:.3e}");
        }
    }
}

/// Damped CLI walls on the manufactured annulus: with TRT at fixed Λ the error does not
/// depend on τ, as for plain CLI (same steady state), while Bouzidi's does. A fixed step count
/// is used because f32 round-off stops the residual near 1.5e-7 for every wall model.
#[test]
fn damped_cli_annulus_error_is_independent_of_tau() {
    use navier_stokes::benchmark::Walls;
    use navier_stokes::lbm::Collision;
    let trt = Collision::Trt { magic: 3.0 / 16.0 };
    let spread = |walls| {
        let run = |tau| navier_stokes::mms::annulus(32, walls, trt, tau, 5.0, 0.0, 20_000).l2;
        let (a, b) = (run(0.55), run(0.65));
        assert!(a.is_finite() && b.is_finite() && a < 0.1 && b < 0.1, "{walls:?}: L2 {a:.3e}, {b:.3e}");
        (a / b - 1.0).abs()
    };
    let (damped, bouzidi) = (spread(Walls::CliDamped), spread(Walls::Bouzidi));
    assert!(damped < 2e-3, "damped CLI L2 changes by {damped:.1e} between tau 0.55 and 0.65");
    assert!(bouzidi > 5e-2, "Bouzidi L2 changes by only {bouzidi:.1e}; the test no longer discriminates");
}

/// Circular Couette flow with the inner wall rotating: the moving-wall term of each
/// interpolated rule. Without it the fluid stays at rest and the error is of order 1.
#[test]
fn rotating_wall_couette_flow() {
    use navier_stokes::benchmark::Walls;
    use navier_stokes::lbm::Collision;
    let trt = Collision::Trt { magic: 3.0 / 16.0 };
    for walls in [Walls::CliDamped, Walls::Bouzidi, Walls::Mgli] {
        let p = navier_stokes::mms::couette(64, walls, trt, 0.8, 5.0, 0.0, 30_000);
        assert!(p.l2 < 3e-3, "{walls:?}: Couette L2 {:.3e}", p.l2);
    }
}
