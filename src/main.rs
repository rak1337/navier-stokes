use clap::{Args, Parser, Subcommand};
use navier_stokes::output::{self, GifOut, VideoOut};
use navier_stokes::render::{Mode, Renderer};
use navier_stokes::scenarios::{self, Params};
use navier_stokes::{audio, validation};
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

/// 2D Navier-Stokes simulator (lattice Boltzmann + Smagorinsky LES).
#[derive(Parser)]
#[command(name = "nsim", version)]
struct Cli {
    /// With no subcommand, opens the studio.
    #[command(subcommand)]
    cmd: Option<Cmd>,
}

#[derive(Subcommand)]
enum Cmd {
    /// List built-in scenarios.
    List,
    /// Run a scenario and write images, video, sound and a CSV history.
    Run(RunArgs),
    /// Open the interactive studio: watch, steer and take apart a running flow.
    Studio {
        /// Scenario to open with (default racecar).
        scenario: Option<String>,
    },
    /// Check the solver against analytic and benchmark solutions.
    Validate {
        /// Also run the slower cavity Re=1000 and cylinder Strouhal checks.
        #[arg(long)]
        full: bool,
    },
    /// Grid-convergence studies and the Schäfer–Turek cylinder benchmark. Writes CSV tables and
    /// a Markdown report.
    Study(StudyArgs),
}

#[derive(Args)]
struct StudyArgs {
    /// all, taylor-green, cylinder (Schäfer–Turek 2D-1, Re 20), cylinder-2d2 (Re 100), mms
    /// (manufactured solution in a curved annulus with a body force), stability or error-model
    /// (fit the 2D-1 drag error in h, Ū and Λ, check it on held-out runs, pick the cheapest run).
    #[arg(default_value = "all")]
    which: String,
    /// Cylinder diameters in cells, each a multiple of 10.
    #[arg(long, value_delimiter = ',', default_value = "10,20,40")]
    d: Vec<usize>,
    /// Taylor–Green grid sizes.
    #[arg(long, value_delimiter = ',', default_value = "16,32,64,128,256")]
    n: Vec<usize>,
    /// Wall models: staircase, bouzidi, cli (Ginzburg central linear interpolation), cli-damped (CLI with min(¼, 2q, 1 − q) of the halfway term taken from the previous step, capped near τ = ½ on q > ½ links, stable with flow), mguli, mgdli and mgli (Ginzburg's corrected linear interpolations, the last switching from MGULI to MGDLI at q = ½; for comparison), both (staircase and bouzidi) or all.
    #[arg(long, default_value = "both")]
    walls: String,
    /// Mean inflow Ū at the smallest diameter (peak inflow is 1.5 Ū).
    #[arg(long, default_value_t = 0.06)]
    u: f64,
    /// Velocity scaling with D: diffusive (Ū ∝ 1/D, fixed τ) or acoustic (fixed Ū).
    #[arg(long, default_value = "diffusive")]
    scaling: String,
    /// Relaxation times for the manufactured-solution study.
    #[arg(long, value_delimiter = ',', default_value = "0.8")]
    tau: Vec<f64>,
    /// Reynolds number of the manufactured-solution study, U_max·(r₂ − r₁)/ν.
    #[arg(long, default_value_t = 10.0)]
    re: f64,
    /// Collision operator: rbgk, bgk, trt (Λ = 3/16) or trt:<Λ>.
    #[arg(long, default_value = "rbgk")]
    collision: String,
    /// Wall distances q for the stability probe.
    #[arg(long, value_delimiter = ',', default_value = "0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.95")]
    q: Vec<f64>,
    /// Which sides of the stability box get wall distance q: corner (left and bottom; right and
    /// top stay at ½), flat (left and right; bottom and top at ½) or all.
    #[arg(long, default_value = "corner")]
    sides: String,
    /// Fluid cells across the stability box.
    #[arg(long, default_value_t = 12)]
    r#box: usize,
    /// Peak speed of the planar Poiseuille base flow for the spectrum study (0 = at rest).
    #[arg(long, value_delimiter = ',', default_value = "0")]
    flow: Vec<f64>,
    /// Steps per stability probe.
    #[arg(long, default_value_t = 20000)]
    probe_steps: u64,
    /// Error model: target relative drag error for the cheapest-run search.
    #[arg(long, default_value_t = 1e-3)]
    target: f64,
    /// Output directory.
    #[arg(short, long, default_value = "out/study")]
    out: PathBuf,
}

#[derive(Args)]
struct RunArgs {
    /// Scenario name (see `nsim list`).
    scenario: String,
    /// Grid width in cells.
    #[arg(long)]
    nx: Option<usize>,
    /// Grid height in cells.
    #[arg(long)]
    ny: Option<usize>,
    /// Reynolds number on the scenario's reference length.
    #[arg(long)]
    re: Option<f64>,
    /// Reference velocity in lattice units (keep <= 0.1).
    #[arg(long)]
    u: Option<f64>,
    /// Smagorinsky constant; 0 turns LES off.
    #[arg(long)]
    les: Option<f64>,
    /// Collision operator: bgk, rbgk, trt (Λ = 3/16) or trt:<Λ>. Default: the scenario's own.
    /// The studio runs all three on the GPU.
    #[arg(long)]
    collision: Option<String>,
    /// Wall rule for the scenario's bodies: staircase (default), bouzidi, cli or cli-damped.
    /// The studio runs all four on the GPU.
    #[arg(long)]
    walls: Option<String>,
    /// Obstacle image for `custom` (dark pixels = solid).
    #[arg(long)]
    mask: Option<PathBuf>,
    /// NACA 4-digit code for `airfoil`.
    #[arg(long)]
    naca: Option<String>,
    /// Angle of attack in degrees for `airfoil`.
    #[arg(long)]
    aoa: Option<f64>,
    /// Rayleigh number for `rayleigh-benard`.
    #[arg(long)]
    ra: Option<f64>,
    /// Prandtl number for `rayleigh-benard`.
    #[arg(long)]
    pr: Option<f64>,
    /// Resolution multiplier on the scenario's default grid (e.g. 1.5).
    #[arg(long)]
    detail: Option<f64>,
    /// Body shape for `cylinder`: circle, square, diamond, ellipse, plate, wedge.
    #[arg(long)]
    shape: Option<String>,
    /// Body size as a fraction of the domain (cylinder D/H, airfoil chord/H, ...).
    #[arg(long)]
    size: Option<f64>,
    /// Random seed for the `city` layout.
    #[arg(long)]
    seed: Option<u64>,
    /// Road under `ground-effect`: rolling (moves with the air) or fixed (to the car).
    #[arg(long, value_parser = ["rolling", "fixed"])]
    road: Option<String>,
    /// Ride height for `ground-effect`: gap from the body's lowest point to the road, over the car length.
    #[arg(long)]
    ride: Option<f64>,
    /// Number of time steps.
    #[arg(long)]
    steps: Option<u64>,
    /// Steps between rendered frames.
    #[arg(long)]
    every: Option<u64>,
    /// Output directory (default out/<scenario>).
    #[arg(long, short)]
    out: Option<PathBuf>,
    /// View: art, dye, vorticity, speed, pressure, temperature.
    #[arg(long)]
    mode: Option<Mode>,
    /// Integer pixels per cell (default: about 1080 px wide for the art view, else 1).
    #[arg(long)]
    scale: Option<usize>,
    /// Steps to run before the first frame (default: the scenario's).
    #[arg(long)]
    warmup: Option<u64>,
    /// Leave the equations out of the art view.
    #[arg(long)]
    no_equations: bool,
    /// Write every frame as PNG.
    #[arg(long)]
    frames: bool,
    /// Write an animated GIF.
    #[arg(long)]
    gif: bool,
    /// Write an MP4 (needs ffmpeg; falls back to GIF).
    #[arg(long)]
    video: bool,
    /// Write a WAV sonification of the wake (muxed into the MP4 when possible).
    #[arg(long)]
    audio: bool,
    /// Open the scenario in the studio instead of writing files.
    #[arg(long)]
    live: bool,
    /// Frames per second for GIF/MP4/audio timing.
    #[arg(long, default_value_t = 30, value_parser = clap::value_parser!(u32).range(1..))]
    fps: u32,
    /// Worker threads (default: all cores).
    #[arg(long)]
    threads: Option<usize>,
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    let res = match cli.cmd.unwrap_or(Cmd::Studio { scenario: None }) {
        Cmd::Studio { scenario } => studio(scenario.as_deref().unwrap_or("racecar"), &Params::default()),
        Cmd::List => {
            println!("{:<18} {:<12} {:<16} description", "scenario", "kind", "--re length");
            for s in scenarios::LIST {
                println!("{:<18} {:<12} {:<16} {}", s.name, s.kind, s.reference, s.about);
            }
            Ok(())
        }
        Cmd::Validate { full } => validate(full),
        Cmd::Study(a) => study(a),
        Cmd::Run(a) => run(a),
    };
    match res {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

fn validate(full: bool) -> Result<(), String> {
    let t0 = Instant::now();
    let checks = validation::run_all(full);
    println!("{:<26} {:<20} {:>10} {:>8}  result", "case", "metric", "value", "limit");
    let mut ok = true;
    for c in &checks {
        ok &= c.pass;
        println!(
            "{:<26} {:<20} {:>10.2e} {:>8e}  {}  ({})",
            c.name,
            c.metric,
            c.value,
            c.tolerance,
            if c.pass { "PASS" } else { "FAIL" },
            c.detail
        );
    }
    println!("{:.1}s", t0.elapsed().as_secs_f64());
    if ok {
        Ok(())
    } else {
        Err("validation failed".into())
    }
}

fn study(a: StudyArgs) -> Result<(), String> {
    use navier_stokes::benchmark::{self, Case, Walls};
    use navier_stokes::study;
    let walls = match a.walls.as_str() {
        "staircase" => vec![Walls::Staircase],
        "bouzidi" => vec![Walls::Bouzidi],
        "cli" => vec![Walls::Cli],
        "cli-damped" => vec![Walls::CliDamped],
        "mguli" => vec![Walls::Mguli],
        "mgdli" => vec![Walls::Mgdli],
        "mgli" => vec![Walls::Mgli],
        "both" => vec![Walls::Staircase, Walls::Bouzidi],
        "all" => vec![Walls::Staircase, Walls::Bouzidi, Walls::Cli, Walls::CliDamped],
        w => return Err(format!("unknown wall model {w}")),
    };
    if let Some(&d) = a.d.iter().find(|&&d| d < 10 || d % 10 != 0) {
        return Err(format!("D = {d}: diameters must be multiples of 10"));
    }
    let collision = navier_stokes::lbm::Collision::parse(&a.collision)?;
    let d0 = *a.d.iter().min().ok_or("no diameters")? as f64;
    let (u0, diffusive) = (a.u, a.scaling == "diffusive");
    let u_mean = move |d: usize| if diffusive { u0 * d0 / d as f64 } else { u0 };
    let t0 = Instant::now();
    let (mut tg, mut cyl) = (Vec::new(), Vec::new());
    match a.which.as_str() {
        "all" | "taylor-green" | "cylinder" => {
            if a.which != "cylinder" {
                eprintln!("Taylor-Green convergence, N = {:?}", a.n);
                tg = study::taylor_green(&a.n, 0.6, 0.08);
                for p in &tg {
                    eprintln!("  N={:<4} u0={:.4} steps={:<7} L2 error={:.3e}  ({:.1}s)", p.n, p.u0, p.steps, p.error, p.seconds);
                }
            }
            if a.which != "taylor-green" {
                eprintln!("Schafer-Turek 2D-1 (Re 20), D = {:?}, {} scaling", a.d, a.scaling);
                cyl = study::cylinder(&a.d, &walls, collision, u_mean, true);
            }
        }
        "cylinder-2d2" => {
            for &w in &walls {
                for &d in &a.d {
                    let c = Case { d, re: 100.0, u_mean: u_mean(d), walls: w, collision };
                    let o = benchmark::run_periodic(&c, 60.0, 30.0);
                    println!(
                        "2D-2 {:<9} D={:<3} C_d,max={:.4} C_l,max={:.4} C_d,min={:.4} C_l,min={:.4} mid C_d={:.4} mid C_l={:.4} mean C_d={:.4} mean C_l={:.4} St={:.4}  ({} steps, {:.0}s, {:.0} MLUPS)",
                        w.name(),
                        d,
                        o.cd_max.unwrap_or(f64::NAN),
                        o.cl_max.unwrap_or(f64::NAN),
                        o.cd_min.unwrap_or(f64::NAN),
                        o.cl_min.unwrap_or(f64::NAN),
                        0.5 * (o.cd_max.unwrap_or(f64::NAN) + o.cd_min.unwrap_or(f64::NAN)),
                        0.5 * (o.cl_max.unwrap_or(f64::NAN) + o.cl_min.unwrap_or(f64::NAN)),
                        o.cd_mean.unwrap_or(f64::NAN),
                        o.cl_mean.unwrap_or(f64::NAN),
                        o.st.unwrap_or(f64::NAN),
                        o.steps,
                        o.seconds,
                        o.mlups
                    );
                }
            }
            return Ok(());
        }
        "stability" => {
            use navier_stokes::stability::{box_growth, BoxWalls};
            println!("walls,collision,tau,sides,q,rate,drift");
            for &w in &walls {
                for &tau in &a.tau {
                    for &q in &a.q {
                        let b = match a.sides.as_str() {
                            "corner" => BoxWalls { left: q, right: 0.5, bottom: q, top: 0.5 },
                            "flat" => BoxWalls { left: q, right: q, bottom: 0.5, top: 0.5 },
                            "all" => BoxWalls { left: q, right: q, bottom: q, top: q },
                            s => return Err(format!("unknown sides {s}")),
                        };
                        let g = box_growth(a.r#box, b, w, collision, tau, a.probe_steps);
                        println!("{},{},{},{},{},{:.4e},{:.1e}", w.name(), collision.name(), tau, a.sides, q, g.rate, g.drift);
                    }
                }
            }
            return Ok(());
        }
        "spectrum" => {
            // Exact linearised spectrum of one step (64-bit build). `--sides channel` is the
            // y-periodic flat-wall channel, `--box` cells wide, with `--flow` its Poiseuille
            // peak speed; corner, flat and all are the closed stability box, at rest.
            use navier_stokes::spectrum::{box_spectrum, channel_spectrum};
            use navier_stokes::stability::BoxWalls;
            if std::mem::size_of::<navier_stokes::Real>() != 8 {
                eprintln!("warning: the spectrum study needs the f64 build; 32-bit differences are round-off");
            }
            let lag = std::env::var("NSIM_CLI_LAG").unwrap_or_default();
            let slope = std::env::var("NSIM_CLI_LAG_SLOPE").unwrap_or_default();
            println!("walls,lag,slope,collision,tau,sides,width,q,flow,u_max,n,mass_rate,stag_rate,lead_abs,lead_arg_over_pi,rate,next_abs");
            for &w in &walls {
                for &tau in &a.tau {
                    for &q in &a.q {
                        for &flow in &a.flow {
                            let r = match a.sides.as_str() {
                                "channel" => channel_spectrum(a.r#box, q, w, collision, tau, flow),
                                s => {
                                    let b = match s {
                                        "corner" => BoxWalls { left: q, right: 0.5, bottom: q, top: 0.5 },
                                        "flat" => BoxWalls { left: q, right: q, bottom: 0.5, top: 0.5 },
                                        "all" => BoxWalls { left: q, right: q, bottom: q, top: q },
                                        s => return Err(format!("unknown sides {s}")),
                                    };
                                    box_spectrum(a.r#box, b, w, collision, tau)
                                }
                            };
                            let next: Vec<String> = r.next.iter().map(|z| format!("{:.10}", z.abs())).collect();
                            println!(
                                "{},{},{},{},{},{},{},{},{},{:.5},{},{:.3e},{:.4e},{:.12},{:.4},{:.4e},{}",
                                w.name(), lag, slope, collision.name(), tau, a.sides, a.r#box, q, flow, r.u_max, r.n,
                                r.mass.map_or(f64::NAN, |z| z.abs().ln()),
                                r.stag.map_or(f64::NAN, |z| z.abs().ln()),
                                r.lead.abs(), r.lead.arg() / std::f64::consts::PI, r.lead.abs().ln(), next.join(";")
                            );
                        }
                    }
                }
            }
            return Ok(());
        }
        "mms" => {
            let periodic = std::env::var_os("NSIM_MMS_PERIODIC").is_some();
            let couette = std::env::var_os("NSIM_MMS_COUETTE").is_some();
            if couette && walls.contains(&Walls::Staircase) {
                return Err("a staircase wall cannot rotate, so nothing would drive the Couette flow; name curved walls, e.g. --walls cli-damped".into());
            }
            let max_steps: u64 = std::env::var("NSIM_MMS_MAX_STEPS").ok().and_then(|s| s.parse().ok()).unwrap_or(4_000_000);
            let tol = if std::mem::size_of::<navier_stokes::Real>() == 8 { if periodic { 1e-9 } else { 1e-11 } } else { 1e-6 };
            println!("walls,collision,n,tau,re,u_max,steps,l2,linf,rho_dev,residual,seconds");
            for &w in &walls {
                for &tau in &a.tau {
                    for &n in &a.n {
                        let p = if periodic {
                            navier_stokes::mms::periodic(n, collision, tau, a.re, tol, max_steps)
                        } else if couette {
                            navier_stokes::mms::couette(n, w, collision, tau, a.re, tol, max_steps)
                        } else {
                            navier_stokes::mms::annulus(n, w, collision, tau, a.re, tol, max_steps)
                        };
                        println!(
                            "{},{},{},{},{},{:.6},{},{:.6e},{:.6e},{:.3e},{:.1e},{:.1}",
                            w.name(),
                            collision.name(),
                            n,
                            tau,
                            a.re,
                            p.u_max,
                            p.steps,
                            p.l2,
                            p.linf,
                            p.rho_dev,
                            p.residual,
                            p.seconds
                        );
                    }
                }
            }
            return Ok(());
        }
        "error-model" => {
            use navier_stokes::errmodel as em;
            if std::mem::size_of::<navier_stokes::Real>() != 8 {
                eprintln!("warning: 32-bit build; the model's residuals are near f32 round-off. Build with --features f64.");
            }
            let csv = a.out.join("runs.csv");
            eprintln!("2D-1 error model: fit design");
            let fit_runs = em::measure(&em::fit_design(), &csv, true).map_err(|e| e.to_string())?;
            eprintln!("2D-1 error model: held-out design");
            let held = em::measure(&em::held_out_design(), &csv, true).map_err(|e| e.to_string())?;
            let m = em::fit(&fit_runs, &em::TERMS);
            let mut md = em::report(&m, &fit_runs, &held);
            let lambdas = fit_runs.iter().map(|r| r.p.lambda());
            let (l_min, l_max) = lambdas.fold((f64::MAX, f64::MIN), |(a, b), l| (a.min(l), b.max(l)));
            md.push_str(&format!("\n## Cheapest run for |E| ≤ {:.1e}\n\n", a.target));
            let d_min = fit_runs.iter().map(|r| r.p.d).min().unwrap_or(10);
            match em::cheapest(&m, a.target, d_min, 400, l_min, l_max) {
                Some((p, e, w)) => md.push_str(&format!(
                    "D = {}, Ū = {:.4}, Λ = {:.4} (τ = {:.4}): predicted E = {:+.2e}, work D³/Ū = {:.3e}. Margin 2 × RMS residual; D ≥ {} and Λ in {:.3}…{:.3}, the fitted range.\n",
                    p.d, p.u, p.lambda(), p.tau(), e, w, d_min, l_min, l_max
                )),
                None => md.push_str("No run up to D = 400 meets the target with the margin.\n"),
            }
            std::fs::create_dir_all(&a.out).map_err(|e| e.to_string())?;
            std::fs::write(a.out.join("report.md"), &md).map_err(|e| e.to_string())?;
            println!("{md}");
            return Ok(());
        }
        w => return Err(format!("unknown study {w}")),
    }
    let md = study::write(&a.out, &tg, &cyl).map_err(|e| e.to_string())?;
    println!("{md}");
    println!("wrote {} ({:.0}s)", a.out.display(), t0.elapsed().as_secs_f64());
    Ok(())
}

#[cfg(feature = "studio")]
fn studio(name: &str, p: &Params) -> Result<(), String> {
    navier_stokes::studio::run(name, p.clone())
}

#[cfg(not(feature = "studio"))]
fn studio(_: &str, _: &Params) -> Result<(), String> {
    Err("built without the `studio` feature; use `nsim run <scenario>`".into())
}

fn run(a: RunArgs) -> Result<(), String> {
    if let Some(t) = a.threads {
        rayon::ThreadPoolBuilder::new().num_threads(t).build_global().map_err(|e| e.to_string())?;
    }
    let params = Params {
        nx: a.nx,
        ny: a.ny,
        re: a.re,
        u: a.u,
        les: a.les,
        mask: a.mask.clone(),
        naca: a.naca.clone(),
        aoa: a.aoa,
        ra: a.ra,
        pr: a.pr,
        detail: a.detail,
        shape: a.shape.clone(),
        walls: a.walls.clone(),
        collision: a.collision.clone(),
        size: a.size,
        seed: a.seed,
        road: a.road.as_deref().map(|r| if r == "fixed" { 0.0 } else { 1.0 }),
        ride: a.ride,
        ..Default::default()
    };
    if a.live {
        return studio(&a.scenario, &params);
    }
    let mut sim = scenarios::build(&a.scenario, &params)?;
    for line in sim.describe() {
        println!("{line}");
    }
    let steps = a.steps.unwrap_or(sim.default_steps);
    let every = a.every.unwrap_or(sim.default_every).max(1);
    let warmup = a.warmup.unwrap_or(sim.default_warmup);
    let mode = a.mode.unwrap_or(sim.default_mode);
    let mut renderer = Renderer::new(mode, a.scale.unwrap_or_else(|| Renderer::auto_scale(mode, sim.lbm.nx)));
    renderer.art.header = !a.no_equations;
    if mode == Mode::Art {
        sim.enable_tracers();
        if !renderer.art.has_fonts() && !a.no_equations {
            eprintln!("note: no serif fonts found (STIX Two, Times, Liberation, DejaVu); set NSIM_FONT_DIR to show the equations");
        }
    }

    let out = a.out.clone().unwrap_or_else(|| PathBuf::from("out").join(&sim.name));
    std::fs::create_dir_all(&out).map_err(|e| format!("creating {}: {e}", out.display()))?;
    let (w, h) = renderer.size(&sim);

    let mut want_gif = a.gif;
    let mut video = None;
    if a.video {
        if output::ffmpeg_available() {
            video = Some(VideoOut::new(&out.join("video.mp4"), w, h, a.fps)?);
        } else {
            eprintln!("note: ffmpeg not found, writing animation.gif instead of video.mp4");
            want_gif = true;
        }
    }
    let mut gif = if want_gif { Some(GifOut::new(&out.join("animation.gif"), w, h, a.fps)?) } else { None };
    if a.frames {
        std::fs::create_dir_all(out.join("frames")).map_err(|e| e.to_string())?;
    }

    println!(
        "run        {warmup} warm-up + {steps} steps, frame every {every}, mode {}, {w}x{h} px, output {}",
        renderer.mode.name(),
        out.display()
    );
    let t_run = Instant::now();
    let t0 = Instant::now();
    let mut frames = 0u64;
    let cells = (sim.lbm.nx * sim.lbm.ny) as f64;
    let mut last_report = Instant::now();
    for _ in 0..warmup {
        sim.step();
        if sim.lbm.time % 500 == 0 && !sim.lbm.is_healthy() {
            return Err("unstable during warm-up. Try a lower --re, a higher --les or a lower --u.".into());
        }
        if last_report.elapsed().as_secs_f64() > 2.0 {
            let dt = t0.elapsed().as_secs_f64();
            eprint!("\r  warm-up {:>7}/{warmup}  {:6.0} MLUPS  ", sim.lbm.time, sim.lbm.time as f64 * cells / dt / 1e6);
            last_report = Instant::now();
        }
    }
    let first_sample = sim.history.len();
    let t0 = Instant::now();
    for step in 1..=steps {
        sim.step();
        if step % 500 == 0 && !sim.lbm.is_healthy() {
            return Err(format!(
                "unstable at step {step} (NaN or negative density). The usual cause is a local speed far \
                 above U: try a lower --u (with a lower --re to keep the relaxation time), a finer grid \
                 (--detail), or a higher --les."
            ));
        }
        if step % every == 0 {
            let need = a.frames || gif.is_some() || video.is_some();
            if need {
                let rgb = renderer.render(&sim);
                if a.frames {
                    output::save_png(&out.join("frames").join(format!("{frames:05}.png")), w, h, &rgb)?;
                }
                if let Some(g) = gif.as_mut() {
                    g.push(&rgb)?;
                }
                if let Some(v) = video.as_mut() {
                    v.push(&rgb)?;
                }
            }
            frames += 1;
        }
        if last_report.elapsed().as_secs_f64() > 2.0 || step == steps {
            let dt = t0.elapsed().as_secs_f64();
            eprint!(
                "\r  step {step:>7}/{steps}  {:5.1}%  {:6.0} MLUPS  {:5.1}s  ",
                100.0 * step as f64 / steps as f64,
                step as f64 * cells / dt / 1e6,
                dt
            );
            last_report = Instant::now();
        }
    }
    eprintln!();

    let rgb = renderer.render(&sim);
    output::save_png(&out.join("final.png"), w, h, &rgb)?;
    sim.write_history(&out.join("history.csv")).map_err(|e| e.to_string())?;
    let mut written = vec!["final.png".to_string(), "history.csv".to_string()];
    if a.frames {
        written.push(format!("frames/ ({frames} PNGs)"));
    }
    if gif.is_some() {
        written.push("animation.gif".into());
    }
    drop(gif);
    let video_path = match video {
        Some(v) => {
            let p = v.path.clone();
            v.finish()?;
            written.push("video.mp4".into());
            Some(p)
        }
        None => None,
    };
    if a.audio {
        let seconds = (frames as f64 / a.fps as f64).max(1.0);
        let samples = audio::sonify(&sim.history[first_sample..], seconds, 44_100);
        let wav = out.join("wake.wav");
        output::write_wav(&wav, &samples, 44_100)?;
        written.push("wake.wav".into());
        if let Some(vp) = &video_path {
            let av = out.join("video_with_sound.mp4");
            output::mux_audio(vp, &wav, &av)?;
            written.push("video_with_sound.mp4".into());
        }
    }

    let mut report = sim.describe();
    report.extend(sim.summary());
    report.extend(navier_stokes::machine::cost_lines(t_run.elapsed(), cells * (warmup + steps) as f64, rayon::current_num_threads()));
    std::fs::write(out.join("run.txt"), report.join("\n") + "\n").map_err(|e| e.to_string())?;
    written.push("run.txt".into());
    for line in &report[sim.describe().len()..] {
        println!("{line}");
    }
    println!("wrote      {} in {}", written.join(", "), out.display());
    Ok(())
}
