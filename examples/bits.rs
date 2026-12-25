//! FNV hash of all populations and fields after N steps, over collisions, LES, forces and masks.
use navier_stokes::lbm::{Collision, Edges, Lbm};
fn main() {
    for (cn, c) in [("bgk", Collision::Bgk), ("rbgk", Collision::Regularized), ("trt", Collision::Trt { magic: 0.1875 })] {
        for cs in [0.0, 0.17] { for force in 0..3 { for (en, e) in [("chan", Edges::channel_x(0.05)), ("per", Edges::periodic()), ("box", Edges::closed_box())] {
            let (nx, ny) = (157usize, 91usize);
            let mut l = Lbm::new(nx, ny, 0.01, e);
            l.collision = c; l.smagorinsky = cs;
            l.set_solid_mask((0..nx * ny).map(|k| { let (x, y) = ((k % nx) as f64, (k / nx) as f64); (x - 40.0).hypot(y - 45.0) < 9.0 || (k * 2654435761usize) % 997 == 0 }).collect());
            if force == 1 { l.force = [1e-5, -2e-6]; }
            if force == 2 { l.force_field = Some((0..nx * ny).map(|k| if k % 5 == 0 { [0.0, 0.0] } else { [1e-6 * (k % 7) as f32, -1e-6 * (k % 3) as f32] }).collect()); }
            if force != 1 { l.sponge = Some((0..nx * ny).map(|k| 0.001 * (k % nx) as f32).collect()); }
            for _ in 0..400 { l.step(); }
            let mut h = 0xcbf29ce484222325u64;
            for v in l.f_shifted().iter().chain(&l.rho).chain(&l.ux).chain(&l.uy) { h = (h ^ v.to_bits() as u64).wrapping_mul(0x100000001b3); }
            println!("{cn} cs{cs} f{force} {en} {h:016x} {:?} {}", l.obstacle_force, l.is_healthy());
        } } }
    }
}
