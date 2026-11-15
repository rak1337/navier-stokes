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
