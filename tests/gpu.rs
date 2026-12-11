//! The GPU solver against the CPU solver, step for step. Skipped when there is no GPU adapter.
#![cfg(feature = "gpu")]

use navier_stokes::gpu::flow::{Flow, Kernels, Readout};
use navier_stokes::scenarios::{build, Params};

fn compare(name: &str, nx: usize, ny: usize, steps: usize, frame: usize) {
    let p = Params { nx: Some(nx), ny: Some(ny), ..Default::default() };
    compare_sim(name, build(name, &p).unwrap(), steps, frame);
}

fn compare_sim(name: &str, mut sim: navier_stokes::sim::Sim, steps: usize, frame: usize) {
    let Some((device, queue)) = navier_stokes::gpu::headless() else {
        eprintln!("no GPU adapter: skipping {name}");
        return;
    };
    let k = Kernels::new(&device);
    let mut gpu = Flow::new(k, &device, &queue, &sim);
    let mut samples = Vec::new();
    let mut done = 0;
    while done < steps {
        let s = frame.min(steps - done);
        gpu.advance(s);
        done += s;
        for _ in 0..s {
            sim.step();
        }
        for r in gpu.finish() {
            if let Readout::Samples(v) = r {
                samples.extend(v);
            }
        }
    }
    let g = gpu.populations();
    let c = sim.lbm.f_shifted();
    let err = g.iter().zip(c).map(|(a, b)| (a - b).abs()).fold(0.0f32, f32::max);
    println!("{name}: max population error {err:.2e} after {steps} steps");
    assert!(err < 2e-5, "{name}: populations differ by {err:.2e}");

    // Obstacle force, every step.
    assert_eq!(samples.len(), steps);
    let hist = &sim.history[sim.history.len() - steps..];
    let scale = hist.iter().map(|s| s.fx.abs().max(s.fy.abs())).fold(1e-9, f64::max);
    // The GPU rounds each cell's force to a multiple of 1/FORCE_SCALE before its atomic sum, so
    // the total can be off by up to half a quantum per cell that touches a wall.
    let quantum = 0.5 / navier_stokes::gpu::shaders::FORCE_SCALE * wall_cells(&sim.lbm) as f64;
    let mut worst = 0.0f64;
    for (a, b) in samples.iter().zip(hist) {
        assert_eq!(a.step, b.step);
        let e = (a.fx - b.fx).abs().max((a.fy - b.fy).abs());
        worst = worst.max(e);
        assert!(e < 1e-3 * scale + quantum.max(1e-6), "{name}: force at step {} differs: {:?} vs {:?}", a.step, (a.fx, a.fy), (b.fx, b.fy));
    }

    println!("{name}: max force error {worst:.2e}, allowed {:.2e} + {:.2e}", 1e-3 * scale, quantum.max(1e-6));

    if let Some(th) = &sim.thermal {
        let ink = gpu.ink();
        let e = ink.iter().zip(&th.field.c).map(|(a, b)| (a[2] - b).abs()).fold(0.0f32, f32::max);
        println!("{name}: max temperature error {e:.2e}");
        assert!(e < 1e-4, "{name}: temperature differs by {e:.2e}");
    }
}

/// Cells, solid or fluid, with a neighbour of the other kind: the cells the force sum can touch.
fn wall_cells(l: &navier_stokes::lbm::Lbm) -> usize {
    let (nx, ny, solid) = (l.nx, l.ny, l.solid());
    let mut n = 0;
    for y in 0..ny {
        for x in 0..nx {
            let me = solid[y * nx + x];
            let near = (-1i64..=1).flat_map(|dy| (-1i64..=1).map(move |dx| (dx, dy))).any(|(dx, dy)| {
                let (xx, yy) = (x as i64 + dx, y as i64 + dy);
                xx >= 0 && yy >= 0 && (xx as usize) < nx && (yy as usize) < ny && solid[yy as usize * nx + xx as usize] != me
            });
            n += near as usize;
        }
    }
    n
}

#[test]
fn gpu_cylinder() {
    compare("cylinder", 160, 64, 300, 37);
}

#[test]
fn gpu_cavity() {
    // Re 1000 on 64 cells puts τ at 0.519, where f32 rounding differences between the two
    // summation orders grow fastest; the kernels agree exactly at step 1.
    compare("cavity", 64, 64, 100, 50);
}

#[test]
fn gpu_kelvin_helmholtz() {
    compare("kelvin-helmholtz", 64, 64, 200, 64);
}

#[test]
fn gpu_poiseuille() {
    compare("poiseuille", 32, 32, 200, 64);
}

#[test]
fn gpu_rayleigh_benard() {
    compare("rayleigh-benard", 96, 48, 200, 20);
}

#[test]
fn gpu_racecar_les() {
    compare("racecar", 192, 96, 200, 40);
}

#[test]
fn gpu_ground_effect_rolling_road() {
    compare("ground-effect", 300, 75, 200, 40);
}

/// The Schäfer–Turek 2D-2 channel at D = 10: parabolic inlet with local density, sponge, and a
/// cylinder with interpolated walls, for each rule the GPU kernel has.
fn schafer_turek(walls: navier_stokes::benchmark::Walls) {
    use navier_stokes::benchmark::{setup, Case};
    let c = Case { d: 10, re: 100.0, u_mean: 0.06, walls, collision: navier_stokes::lbm::Collision::Regularized };
    let sim = setup(&c);
    assert!(sim.lbm.curved_walls().and_then(|w| w.gpu_rule()).is_some(), "{} has no GPU rule", walls.name());
    compare_sim(&format!("2d2-{}", walls.name()), sim, 400, 50);
}

#[test]
fn gpu_curved_bouzidi() {
    schafer_turek(navier_stokes::benchmark::Walls::Bouzidi);
}

#[test]
fn gpu_curved_cli() {
    schafer_turek(navier_stokes::benchmark::Walls::Cli);
}

#[test]
fn gpu_curved_cli_damped() {
    schafer_turek(navier_stokes::benchmark::Walls::CliDamped);
}

/// Scenarios built with `--walls`: the race car's many parts and the airfoil's thin trailing edge
/// with interpolated walls, as the studio runs them.
fn scenario_walls(name: &str, walls: &str, nx: usize, ny: usize) {
    let p = Params { nx: Some(nx), ny: Some(ny), walls: Some(walls.into()), ..Default::default() };
    let sim = build(name, &p).unwrap();
    assert!(sim.lbm.curved_walls().and_then(|w| w.gpu_rule()).is_some(), "{name} with {walls} has no GPU rule");
    compare_sim(&format!("{name}-{walls}"), sim, 200, 40);
}

#[test]
fn gpu_scenario_walls_cylinder() {
    scenario_walls("cylinder", "bouzidi", 160, 64);
}

#[test]
fn gpu_scenario_walls_airfoil() {
    scenario_walls("airfoil", "cli-damped", 200, 80);
}

#[test]
fn gpu_scenario_walls_racecar() {
    scenario_walls("racecar", "cli", 192, 96);
}

/// TRT (Λ = 3/16) on the GPU against the CPU: plain flow, buoyancy forcing (the Guo source splits
/// into even and odd parts), LES, and curved walls with the shaped inlet.
fn trt(name: &str, nx: usize, ny: usize, steps: usize) {
    let p = Params { nx: Some(nx), ny: Some(ny), ..Default::default() };
    let mut sim = build(name, &p).unwrap();
    sim.lbm.collision = navier_stokes::lbm::Collision::TRT;
    compare_sim(&format!("{name}-trt"), sim, steps, 40);
}

#[test]
fn gpu_trt_cylinder() {
    trt("cylinder", 160, 64, 300);
}

#[test]
fn gpu_trt_rayleigh_benard() {
    trt("rayleigh-benard", 96, 48, 200);
}

#[test]
fn gpu_trt_racecar_les() {
    trt("racecar", 192, 96, 200);
}

#[test]
fn gpu_trt_curved_2d2() {
    use navier_stokes::benchmark::{setup, Case, Walls};
    let c = Case { d: 10, re: 100.0, u_mean: 0.06, walls: Walls::CliDamped, collision: navier_stokes::lbm::Collision::TRT };
    compare_sim("2d2-trt-cli-damped", setup(&c), 400, 50);
}

/// 2D-2 at D = 10 with the filtered inlet density, step for step.
#[test]
fn gpu_filtered_inlet_2d2() {
    use navier_stokes::benchmark::{setup, Case, Walls};
    let c = Case { d: 10, re: 100.0, u_mean: 0.06, walls: Walls::Bouzidi, collision: navier_stokes::lbm::Collision::Regularized };
    let mut sim = setup(&c);
    sim.lbm.inlet_density_filter = Some(0.2 / sim.lbm.nx as navier_stokes::Real);
    compare_sim("2d2-filtered-inlet", sim, 400, 50);
}

/// A slow filter run to a steady state. In plain f32 its update α(ρ − ρ_in) would round to zero
/// about 3e-4 short of the target density; the GPU's hi + lo state must reach the CPU's f64 one.
#[test]
fn gpu_filtered_inlet_converges() {
    use navier_stokes::lbm::{Boundary, Edges, Lbm};
    let edges = Edges {
        left: Boundary::Inlet { ux: 0.05, uy: 0.0 },
        right: Boundary::Outflow,
        top: Boundary::Wall,
        bottom: Boundary::Wall,
    };
    let mut l = Lbm::new(60, 12, 0.1, edges);
    l.inlet_local_density = true;
    l.inlet_density_filter = Some(2e-4);
    let sim = navier_stokes::sim::Sim::new("filtered channel", l, 0.05, 12.0);
    compare_sim("filtered-channel", sim, 60_000, 200);
}

/// Render a few scenarios on the GPU into `out/gpu_<name>.png` to look at the picture.
/// Run with `cargo test --release --test gpu preview -- --ignored --nocapture`.
#[test]
#[ignore]
fn preview() {
    use navier_stokes::gpu::paint::{Look, Painter};
    let Some((device, queue)) = navier_stokes::gpu::headless() else { return };
    std::fs::create_dir_all("out").unwrap();
    let k = Kernels::new(&device);
    let list = std::env::var("PREVIEW").unwrap_or("cylinder,racecar,kelvin-helmholtz,rayleigh-benard,cavity".into());
    for name in list.split(',') {
        let sim = build(name, &Params::default()).unwrap();
        let mut flow = Flow::new(k.clone(), &device, &queue, &sim);
        let (y0, y1) = flow.rows;
        let vh = (y1 - y0) as f32;
        let w = 1600u32;
        let h = (w as f32 * vh / flow.nx as f32).round() as u32;
        let no_parts = std::env::var("NOPARTS").is_ok();
        let mut painter = Painter::new(&device, &queue, &flow, if no_parts { &[] } else { &sim.parts }, w, h);
        let steps: usize = std::env::var("STEPS").ok().and_then(|s| s.parse().ok()).unwrap_or(6000);
        let t = std::time::Instant::now();
        let mut done = 0;
        while done < steps {
            flow.advance(40);
            done += 40;
            let _ = flow.poll();
        }
        let _ = flow.finish();
        let secs = t.elapsed().as_secs_f64();
        println!("{name}: {} x {}, {:.0} MLUPS", flow.nx, flow.ny, (flow.nx * flow.ny * steps) as f64 / secs / 1e6);
        flow.request_fields();
        for r in flow.finish() {
            if let navier_stokes::gpu::flow::Readout::Fields { mac, .. } = r {
                painter.observe(&flow, &mac);
            }
        }
        println!("  vorticity scale {:.2} U/L", painter.vorticity_scale());
        let env = |k: &str, d: f32| std::env::var(k).ok().and_then(|s| s.parse().ok()).unwrap_or(d);
        let look = Look {
            look: env("LOOK", 0.0) as u32,
            particles: env("PARTS", 1.0) > 0.5,
            bloom: env("BLOOM", Look::default().bloom),
            ..Default::default()
        };
        let nxf = flow.nx as f32;
        painter.render(&device, &queue, &mut flow, [0.0, y0 as f32, nxf, vh], &look, 1.0);
        painter.capture(&device, &queue);
        let (w, h, px) = painter.captured(&device, true).pop().unwrap();
        image::save_buffer(format!("out/gpu_{name}.png"), &px, w, h, image::ColorType::Rgba8).unwrap();
    }
}
