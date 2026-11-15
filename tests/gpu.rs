//! The GPU solver against the CPU solver, step for step. Skipped when there is no GPU adapter.
#![cfg(feature = "gpu")]

use navier_stokes::gpu::flow::{Flow, Kernels, Readout};
use navier_stokes::scenarios::{build, Params};

fn compare(name: &str, nx: usize, ny: usize, steps: usize, frame: usize) {
    let Some((device, queue)) = navier_stokes::gpu::headless() else {
        eprintln!("no GPU adapter: skipping {name}");
        return;
    };
    let p = Params { nx: Some(nx), ny: Some(ny), ..Default::default() };
    let mut sim = build(name, &p).unwrap();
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
    let c = sim.lbm.f();
    let err = g.iter().zip(c).map(|(a, b)| (a - b).abs()).fold(0.0f32, f32::max);
    println!("{name}: max population error {err:.2e} after {steps} steps");
    assert!(err < 2e-5, "{name}: populations differ by {err:.2e}");

    // Obstacle force, every step.
    assert_eq!(samples.len(), steps);
    let hist = &sim.history[sim.history.len() - steps..];
    let scale = hist.iter().map(|s| s.fx.abs().max(s.fy.abs())).fold(1e-9, f64::max);
    for (a, b) in samples.iter().zip(hist) {
        assert_eq!(a.step, b.step);
        let e = (a.fx - b.fx).abs().max((a.fy - b.fy).abs());
        assert!(e < 1e-3 * scale + 1e-6, "{name}: force at step {} differs: {:?} vs {:?}", a.step, (a.fx, a.fy), (b.fx, b.fy));
    }

    if let Some(th) = &sim.thermal {
        let ink = gpu.ink();
        let e = ink.iter().zip(&th.field.c).map(|(a, b)| (a[2] - b).abs()).fold(0.0f32, f32::max);
        println!("{name}: max temperature error {e:.2e}");
        assert!(e < 1e-4, "{name}: temperature differs by {e:.2e}");
    }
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
