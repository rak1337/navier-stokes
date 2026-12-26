//! The block-of-cells kernel against the cell-by-cell loop: every population, density, velocity
//! and force must be the same to the last bit.
use navier_stokes::lbm::{Collision, Edges, Lbm, WallScheme};
use navier_stokes::Real;

fn bits(l: &Lbm) -> Vec<u64> {
    let fields = l.f_shifted().iter().chain(&l.rho).chain(&l.ux).chain(&l.uy);
    // Exact in both precisions, and it keeps the sign of zero.
    fields.map(|&v| (v as f64).to_bits()).chain(l.obstacle_force.map(f64::to_bits)).collect()
}

fn same(name: &str, steps: usize, build: impl Fn() -> Lbm) {
    let (mut blocks, mut cells) = (build(), build());
    assert!(blocks.lanes, "blocks are the default");
    cells.lanes = false;
    for step in 1..=steps {
        blocks.step();
        cells.step();
        assert!(bits(&blocks) == bits(&cells), "{name}: differs after step {step}");
    }
    assert!(blocks.is_healthy(), "{name}: blew up, so it tests nothing");
    assert!(blocks.max_speed() > 0.0, "{name}: nothing moves, so it tests nothing");
}

/// Summing the obstacle force over rows depends on how the rows are split between threads, so
/// both kernels run on one thread.
fn on_one_thread(f: impl FnOnce() + Send) {
    rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(f);
}

fn start(nx: usize, ny: usize, edges: Edges) -> Lbm {
    let mut l = Lbm::new(nx, ny, 0.01, edges);
    l.init(|x, y| (1.0, 0.03 * (0.7 * x as Real).sin(), 0.02 * (0.4 * (x + 2 * y) as Real).cos()));
    l
}

fn disk(nx: usize, ny: usize) -> impl Fn(f64, f64) -> bool + Copy {
    let (cx, cy, r) = (nx as f64 * 0.37, ny as f64 * 0.48, ny as f64 * 0.17);
    move |x, y| (x - cx).hypot(y - cy) < r
}

fn mask(nx: usize, ny: usize) -> Vec<bool> {
    let d = disk(nx, ny);
    // A disk and a few single cells, so blocks start and stop at many places in a row.
    (0..nx * ny).map(|k| d((k % nx) as f64 + 0.5, (k / nx) as f64 + 0.5) || k % 211 == 100).collect()
}

const COLLISIONS: [Collision; 3] = [Collision::Bgk, Collision::Regularized, Collision::Trt { magic: 0.1875 }];

#[test]
fn collisions_forces_edges_and_widths() {
    on_one_thread(|| {
        for collision in COLLISIONS {
            for les in [0.0, 0.17] {
                for force in 0..3 {
                    for (e, edges) in [Edges::channel_x(0.05), Edges::periodic(), Edges::closed_box()].into_iter().enumerate() {
                        // Around one block and two blocks between the edges, and a remainder.
                        for nx in [9, 10, 11, 17, 18, 27, 65] {
                            let name = format!("{collision:?} les {les} force {force} edges {e} width {nx}");
                            same(&name, 12, || {
                                let ny = 21;
                                let mut l = start(nx, ny, edges);
                                l.collision = collision;
                                l.smagorinsky = les;
                                if nx > 20 {
                                    l.set_solid_mask(mask(nx, ny));
                                }
                                match force {
                                    0 => l.sponge = Some((0..nx * ny).map(|k| 0.003 * (k % nx) as Real).collect()),
                                    1 => l.force = [1e-5, -2e-6],
                                    // Some cells of a block have no force at all.
                                    _ => {
                                        let f = |k: usize| if k.is_multiple_of(5) { [0.0; 2] } else { [1e-6 * (k % 7) as Real, -1e-6 * (k % 3) as Real] };
                                        l.force_field = Some((0..nx * ny).map(f).collect());
                                    }
                                }
                                l
                            });
                        }
                    }
                }
            }
        }
    });
}

#[test]
fn curved_walls_at_rest_and_moving() {
    on_one_thread(|| {
        use WallScheme::*;
        for scheme in [Bouzidi, Cli, CliDamped, Mguli, Mgdli, Mgli] {
            for collision in COLLISIONS {
                for moving in [false, true] {
                    same(&format!("{scheme:?} {collision:?} moving {moving}"), 40, || {
                        let (nx, ny) = (61, 40);
                        let mut l = start(nx, ny, Edges::channel_x(0.05));
                        l.collision = collision;
                        l.set_curved_walls(disk(nx, ny));
                        l.set_wall_scheme(scheme);
                        if moving {
                            l.set_wall_velocity(|x, y| (0.001 * (y - 19.2), -0.001 * (x - 22.6)));
                        }
                        l
                    });
                }
            }
        }
    });
}

#[test]
fn shaped_and_filtered_inlets() {
    on_one_thread(|| {
        for local in [false, true] {
            for filter in [None, Some(0.02)] {
                if local && filter.is_some() {
                    continue; // one replaces the other
                }
                same(&format!("local {local} filter {filter:?}"), 40, || {
                    let (nx, ny) = (43, 33);
                    let mut l = start(nx, ny, Edges::channel_x(0.05));
                    l.set_solid_mask(mask(nx, ny));
                    l.inlet_profile = Some((0..ny).map(|y| (y * (ny - 1 - y)) as Real / 256.0).collect());
                    l.inlet_local_density = local;
                    l.inlet_density_filter = filter;
                    l
                });
            }
        }
    });
}
