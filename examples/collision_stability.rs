//! Whether a scenario survives `steps` steps without LES with each collision: a crude
//! stability comparison near τ = ½.
//!
//!     cargo run --release --no-default-features --example collision_stability -- <scenario> <Re> <steps> [ny]
use navier_stokes::lbm::Collision;
use navier_stokes::scenarios::{build, Params};

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let name = &a[1];
    let re: f64 = a[2].parse().unwrap();
    let steps: u64 = a[3].parse().unwrap();
    let ny: Option<usize> = a.get(4).map(|v| v.parse().unwrap());
    for col in ["bgk", "rbgk", "trt"] {
        let p = Params { re: Some(re), les: Some(0.0), ny, ..Default::default() };
        let mut s = build(name, &p).unwrap();
        s.lbm.collision = Collision::parse(col).unwrap();
        let mut died = None;
        for t in 0..steps {
            s.step();
            if (t % 500 == 0 || t + 1 == steps) && (!s.lbm.is_healthy() || s.lbm.max_speed() > 0.5) {
                died = Some(t);
                break;
            }
        }
        let what = match died {
            Some(t) => format!("blew up by step {t}"),
            None => format!("ok, max |u| {:.3}", s.lbm.max_speed()),
        };
        println!("{name} Re={re} {}x{} tau={:.4} {col}: {what}", s.lbm.nx, s.lbm.ny, s.lbm.tau);
    }
}
