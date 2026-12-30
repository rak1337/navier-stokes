//! The model settings the studio offers (`scenarios::knobs`) must describe the builders: setting
//! every knob to its stated default gives the same flow as leaving it unset.

use navier_stokes::scenarios::{self, Params};

#[test]
fn knob_defaults_match_builders() {
    for info in scenarios::LIST {
        let knobs = scenarios::knobs(info.name);
        if knobs.is_empty() {
            continue;
        }
        let small = Params { detail: Some(0.4), ..Default::default() };
        let a = scenarios::build(info.name, &small).expect("default build");
        let mut p = small.clone();
        for k in knobs {
            assert!(k.min <= k.default && k.default <= k.max, "{} {} default outside its range", info.name, k.key);
            p.set_knob(k.key, k.default);
        }
        let b = scenarios::build(info.name, &p).expect("build with explicit defaults");
        assert_eq!((a.lbm.nx, a.lbm.ny), (b.lbm.nx, b.lbm.ny), "{} grid", info.name);
        assert_eq!(a.lbm.solid(), b.lbm.solid(), "{} walls", info.name);
        assert_eq!(a.l_ref, b.l_ref, "{} reference length", info.name);
        assert_eq!(a.lbm.viscosity(), b.lbm.viscosity(), "{} viscosity", info.name);
    }
}

#[test]
fn every_shape_builds() {
    for s in scenarios::SHAPES {
        let p = Params { detail: Some(0.4), shape: Some(s.to_string()), ..Default::default() };
        let sim = scenarios::build("cylinder", &p).unwrap_or_else(|e| panic!("{s}: {e}"));
        assert!(sim.lbm.solid().iter().any(|&w| w), "{s} has no solid cells");
    }
}

#[test]
fn ground_effect_road_and_underbody_gap() {
    use navier_stokes::lbm::Boundary;
    let base = Params { detail: Some(0.5), ride: Some(0.05), ..Default::default() };
    let rolling = scenarios::build("ground-effect", &base).unwrap();
    let fixed = scenarios::build("ground-effect", &Params { road: Some(0.0), ..base.clone() }).unwrap();
    let u = rolling.u_ref;
    assert_eq!(rolling.inlets().bottom, Boundary::MovingWall { ux: u, uy: 0.0 });
    assert_eq!(fixed.inlets().bottom, Boundary::Wall);
    // Only the road differs.
    assert_eq!(rolling.lbm.solid(), fixed.lbm.solid());

    // The wheels are outboard of the section, so the air under the body is open from nose to
    // tail: no cell lower than the ride height is solid, and the body comes down to it.
    let l = &rolling.lbm;
    let len = rolling.l_ref as f64;
    let ride = 0.05 * len;
    let gap_top = (l.ny as f64 - ride + 0.5) as usize;
    for x in 0..l.nx {
        for y in gap_top..l.ny {
            assert!(!l.solid()[y * l.nx + x], "solid cell under the body at ({x}, {y})");
        }
    }
    let y = (l.ny as f64 - ride - 1.5) as usize;
    assert!((0..l.nx).any(|x| l.solid()[y * l.nx + x]), "the body does not come down to the ride height");
    assert!(rolling.parts.iter().any(|p| !p.solid && p.role == navier_stokes::geometry::Role::Tyre));
}

#[test]
fn poiseuille_takes_re_and_les() {
    let small = Params { ny: Some(32), ..Default::default() };
    let a = scenarios::build("poiseuille", &small).unwrap();
    assert_eq!(a.default_steps, 32 * 32 * 40);
    let b = scenarios::build("poiseuille", &Params { re: Some(100.0), les: Some(0.1), ..small.clone() }).unwrap();
    assert!((b.reynolds() - 100.0).abs() < 1e-3, "Re {}", b.reynolds());
    assert_eq!(b.lbm.smagorinsky, 0.1);
    // The same centre speed, from a force that follows the viscosity.
    let peak = |s: &navier_stokes::sim::Sim| s.lbm.force[0] * (s.lbm.ny as navier_stokes::Real).powi(2) / (8.0 * s.lbm.viscosity());
    assert!((peak(&a) - 0.05).abs() < 1e-5 && (peak(&b) - 0.05).abs() < 1e-5, "{} {}", peak(&a), peak(&b));
}

#[test]
fn rayleigh_benard_says_that_re_is_not_used() {
    let small = Params { ny: Some(32), ..Default::default() };
    let warned = |p: &Params| scenarios::build("rayleigh-benard", p).unwrap().notes.iter().any(|n| n.contains("--re is not used"));
    assert!(!warned(&small));
    assert!(warned(&Params { re: Some(500.0), ..small.clone() }));
}

#[test]
fn rayleigh_number_is_the_one_asked_for() {
    let p = Params { ny: Some(32), ra: Some(3e4), pr: Some(2.0), ..Default::default() };
    let ra = scenarios::build("rayleigh-benard", &p).unwrap().rayleigh().unwrap();
    assert!((ra / 3e4 - 1.0).abs() < 1e-5, "Ra {ra}");
    assert_eq!(scenarios::build("cylinder", &Params { detail: Some(0.4), ..Default::default() }).unwrap().rayleigh(), None);
}

/// The studio takes command-line settings into its sliders by reading each knob back.
#[test]
fn every_knob_reads_back() {
    for info in scenarios::LIST {
        for k in scenarios::knobs(info.name) {
            let mut p = Params::default();
            assert_eq!(p.knob(k.key), None, "{} {}", info.name, k.key);
            p.set_knob(k.key, k.max);
            assert_eq!(p.knob(k.key), Some(k.max), "{} {}", info.name, k.key);
        }
    }
}

/// The inlet must end its ramp at exactly the speed that was asked for.
#[test]
fn inlet_reaches_full_speed() {
    use navier_stokes::sim::Sim;
    for ramp in [1u64, 7, 1000, 9221] {
        assert_eq!(Sim::ramp_factor(ramp, ramp - 1), 1.0, "ramp {ramp}: last step");
        assert_eq!(Sim::ramp_factor(ramp, ramp + 5), 1.0, "ramp {ramp}: after it");
    }
    let mut s = scenarios::build("cylinder", &Params { detail: Some(0.4), ..Default::default() }).expect("build");
    s.ramp = 20;
    for _ in 0..25 {
        s.step();
    }
    assert_eq!(format!("{:?}", s.lbm.edges.left), format!("{:?}", s.inlets().left));
}
