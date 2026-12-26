//! Grid-convergence studies: how fast the error falls as the grid is refined.
//!
//! A second-order method should cut the error by about 4× each time the cell size halves.
//! The *observed order* between grids N and 2N is p = log₂(e_N / e_2N). The studies write
//! CSV tables and a Markdown report to an output folder.
//!
//! * **Taylor–Green**: decaying periodic vortex array, compared point by point with the exact
//!   solution. Diffusive scaling: τ is fixed and the lattice velocity falls as 1/N, so the
//!   Mach number shrinks with the cell size and the scheme's second order shows cleanly.
//! * **Schäfer–Turek 2D-1**: drag, lift and pressure drop of the Re = 20 cylinder, staircase
//!   against interpolated (Bouzidi) walls, at several diameters in cells.

use crate::benchmark::{self, Case, Outcome, Walls, REF_2D1_CD, REF_2D1_CL, REF_2D1_DP};
use crate::lbm::{Collision, Edges, Lbm};
use crate::Real;
use std::f64::consts::PI;
use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

/// One Taylor–Green run.
#[derive(Clone, Debug)]
pub struct TgPoint {
    pub n: usize,
    pub u0: f64,
    pub tau: f64,
    pub steps: u64,
    /// Relative L2 error of the velocity field against the exact solution.
    pub error: f64,
    pub seconds: f64,
}

/// Taylor–Green vortex on an n × n periodic grid with the given τ and peak speed u0, run to
/// t = ln 2 /(2νk²), when the velocity has halved. The initial state is equilibrium at the
/// exact velocity and pressure.
pub fn taylor_green_point(n: usize, tau: f64, u0: f64) -> TgPoint {
    let nu = (tau - 0.5) / 3.0;
    let mut l = Lbm::new(n, n, nu as Real, Edges::periodic());
    let k = 2.0 * PI / n as f64;
    // Cell centres sit at integer positions here; the solution is periodic so the offset is free.
    let field = |x: usize, y: usize, decay: f64| {
        let (x, y) = (x as f64 * k, y as f64 * k);
        (-u0 * decay * x.cos() * y.sin(), u0 * decay * x.sin() * y.cos())
    };
    l.init_deviation(|x, y| {
        let (u, v) = field(x, y, 1.0);
        let (xs, ys) = (x as f64 * k, y as f64 * k);
        let p = -u0 * u0 / 4.0 * ((2.0 * xs).cos() + (2.0 * ys).cos());
        ((3.0 * p) as Real, u as Real, v as Real)
    });
    let steps = ((2.0f64).ln() / (2.0 * nu * k * k)).round() as u64;
    let t0 = Instant::now();
    for _ in 0..steps {
        l.step();
    }
    let seconds = t0.elapsed().as_secs_f64();
    let decay = (-2.0 * nu * k * k * steps as f64).exp();
    let (mut num, mut den) = (0.0, 0.0);
    for y in 0..n {
        for x in 0..n {
            let (u, v) = field(x, y, decay);
            let i = l.idx(x, y);
            num += (l.ux[i] as f64 - u).powi(2) + (l.uy[i] as f64 - v).powi(2);
            den += u * u + v * v;
        }
    }
    TgPoint { n, u0, tau, steps, error: (num / den).sqrt(), seconds }
}

/// Observed orders between consecutive entries of (h-level, error) pairs refined by 2×.
pub fn orders(errors: &[f64]) -> Vec<Option<f64>> {
    let mut v = vec![None];
    for w in errors.windows(2) {
        v.push((w[0] > 0.0 && w[1] > 0.0).then(|| (w[0] / w[1]).log2()));
    }
    v
}

/// Grid-converged estimate from three values on grids refined by 2× each time (coarse first),
/// without any reference value.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Richardson {
    /// Observed order p = log₂((f₁ − f₂)/(f₂ − f₃)).
    pub order: f64,
    /// Richardson extrapolation f₃ + (f₃ − f₂)/(2^p − 1).
    pub estimate: f64,
    /// Grid convergence index of the finest grid (Roache 1994), safety factor 1.25, as a
    /// fraction of f₃.
    pub gci: f64,
}

/// Richardson extrapolation of the last three values. None when the differences change sign,
/// vanish or do not shrink: no asymptotic order can be read from any of these.
pub fn richardson(v: &[f64]) -> Option<Richardson> {
    let [f1, f2, f3] = *v.get(v.len().checked_sub(3)?..)? else { return None };
    let (d12, d23) = (f1 - f2, f2 - f3);
    if d23 == 0.0 || !(d12 / d23 > 1.0) {
        return None;
    }
    let order = (d12 / d23).log2();
    let k = 2f64.powf(order) - 1.0;
    Some(Richardson { order, estimate: f3 - d23 / k, gci: 1.25 * (d23 / k).abs() / f3.abs() })
}

/// Taylor–Green convergence: grids `ns` (each twice the last), τ fixed, u0 = u_ref · n_ref / n.
pub fn taylor_green(ns: &[usize], tau: f64, u_ref: f64) -> Vec<TgPoint> {
    let n_ref = ns[0] as f64;
    ns.iter().map(|&n| taylor_green_point(n, tau, u_ref * n_ref / n as f64)).collect()
}

/// Schäfer–Turek 2D-1 at each diameter and wall model. Ū follows `u_mean(d)`.
pub fn cylinder(ds: &[usize], walls: &[Walls], collision: Collision, u_mean: impl Fn(usize) -> f64, log: bool) -> Vec<Outcome> {
    let mut out = Vec::new();
    for &w in walls {
        for &d in ds {
            let c = Case { d, re: 20.0, u_mean: u_mean(d), walls: w, collision };
            let o = benchmark::run_steady(&c, 1e-7, 400.0);
            if log {
                eprintln!(
                    "  2D-1 {:<9} {} D={:<3} tau={:.4} C_d={:.5} C_l={:+.5} dp={:.5}  ({} steps, {:.0}s, {:.0} MLUPS)",
                    w.name(),
                    collision.name(),
                    d,
                    0.5 + 3.0 * c.u_mean * d as f64 / c.re,
                    o.cd,
                    o.cl,
                    o.dp,
                    o.steps,
                    o.seconds,
                    o.mlups
                );
            }
            out.push(o);
        }
    }
    out
}

fn fmt_order(o: Option<f64>) -> String {
    o.map_or("–".into(), |p| format!("{p:.2}"))
}

/// Write `taylor_green.csv`, `cylinder_2d1.csv` and `report.md` into `dir`.
pub fn write(dir: &Path, tg: &[TgPoint], cyl: &[Outcome]) -> std::io::Result<String> {
    std::fs::create_dir_all(dir)?;
    let mut md = String::new();
    let _ = writeln!(md, "# Grid convergence\n");
    let _ = writeln!(md, "Generated by `nsim study`. Observed order p = log2(e_N / e_2N); 2 is second order.\n");
    let _ = writeln!(
        md,
        "Arithmetic: {}-bit floats{}.\n",
        8 * std::mem::size_of::<Real>(),
        if std::mem::size_of::<Real>() == 4 { " (build with `--no-default-features --features f64` for 64-bit)" } else { "" }
    );

    if !tg.is_empty() {
        let mut csv = String::from("n,u0,tau,steps,l2_error,order,seconds\n");
        let ord = orders(&tg.iter().map(|p| p.error).collect::<Vec<_>>());
        let _ = writeln!(md, "## Taylor–Green vortex\n");
        let _ = writeln!(
            md,
            "Periodic box, τ = {:.3} fixed, lattice velocity ∝ 1/N (diffusive scaling), run until the velocity has halved. Error: relative L2 norm of the velocity field against the exact solution.\n",
            tg[0].tau
        );
        let _ = writeln!(md, "| N | u₀ | steps | L2 error | order |\n| ---: | ---: | ---: | ---: | ---: |");
        for (p, o) in tg.iter().zip(&ord) {
            let _ = writeln!(csv, "{},{:.6},{:.4},{},{:.6e},{},{:.2}", p.n, p.u0, p.tau, p.steps, p.error, o.map_or(String::new(), |v| format!("{v:.4}")), p.seconds);
            let _ = writeln!(md, "| {} | {:.4} | {} | {:.3e} | {} |", p.n, p.u0, p.steps, p.error, fmt_order(*o));
        }
        md.push('\n');
        std::fs::write(dir.join("taylor_green.csv"), csv)?;
    }

    if !cyl.is_empty() {
        let mut models: Vec<Walls> = Vec::new();
        for o in cyl {
            if !models.contains(&o.case.walls) {
                models.push(o.case.walls);
            }
        }
        let mut csv = String::from("walls,d,nx,ny,u_mean,tau,steps,cd,cl,dp,err_cd,err_cl,err_dp,residual,seconds,mlups\n");
        let _ = writeln!(md, "## Schäfer–Turek 2D-1 (Re = 20, steady)\n");
        let _ = writeln!(
            md,
            "Reference: C_d = {:.5}, C_l = {:.6}, Δp = {:.5} (published bounds C_d {}–{}, C_l {}–{}, Δp {}–{}). Errors are relative to the reference.\n",
            REF_2D1_CD.target(),
            REF_2D1_CL.target(),
            REF_2D1_DP.target(),
            REF_2D1_CD.low,
            REF_2D1_CD.high,
            REF_2D1_CL.low,
            REF_2D1_CL.high,
            REF_2D1_DP.low,
            REF_2D1_DP.high
        );
        let _ = writeln!(
            md,
            "| walls | D | grid | Ū | τ | C_d | err | order | C_l | err | Δp | err | order |\n| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"
        );
        for &w in &models {
            let rows: Vec<&Outcome> = cyl.iter().filter(|o| o.case.walls == w).collect();
            let rel = |v: f64, r: f64| (v - r).abs() / r;
            let ecd: Vec<f64> = rows.iter().map(|o| rel(o.cd, REF_2D1_CD.target())).collect();
            let edp: Vec<f64> = rows.iter().map(|o| rel(o.dp, REF_2D1_DP.target())).collect();
            let (ocd, odp) = (orders(&ecd), orders(&edp));
            for (k, o) in rows.iter().enumerate() {
                let ecl = rel(o.cl, REF_2D1_CL.target());
                let _ = writeln!(
                    csv,
                    "{},{},{},{},{:.5},{:.4},{},{:.6},{:.6},{:.6},{:.4e},{:.4e},{:.4e},{:.2e},{:.1},{:.1}",
                    w.name(),
                    o.case.d,
                    o.nx,
                    o.ny,
                    o.case.u_mean,
                    o.tau,
                    o.steps,
                    o.cd,
                    o.cl,
                    o.dp,
                    ecd[k],
                    ecl,
                    edp[k],
                    o.residual.unwrap_or(f64::NAN),
                    o.seconds,
                    o.mlups
                );
                let _ = writeln!(
                    md,
                    "| {} | {} | {}×{} | {:.4} | {:.3} | {:.4} | {:.2}% | {} | {:.5} | {:.1}% | {:.4} | {:.2}% | {} |",
                    w.name(),
                    o.case.d,
                    o.nx,
                    o.ny,
                    o.case.u_mean,
                    o.tau,
                    o.cd,
                    100.0 * ecd[k],
                    fmt_order(ocd[k]),
                    o.cl,
                    100.0 * ecl,
                    o.dp,
                    100.0 * edp[k],
                    fmt_order(odp[k])
                );
            }
        }
        md.push('\n');

        // Order, extrapolation and error bar from the grids alone, then compared with the reference.
        let mut rt = String::new();
        for &w in &models {
            let rows: Vec<&Outcome> = cyl.iter().filter(|o| o.case.walls == w).collect();
            let doubling = rows.windows(2).all(|p| p[1].case.d == 2 * p[0].case.d);
            if rows.len() < 3 || !doubling {
                continue;
            }
            let quantities = [
                ("C_d", rows.iter().map(|o| o.cd).collect::<Vec<_>>(), REF_2D1_CD.target()),
                ("C_l", rows.iter().map(|o| o.cl).collect(), REF_2D1_CL.target()),
                ("Δp", rows.iter().map(|o| o.dp).collect(), REF_2D1_DP.target()),
            ];
            for (name, v, r) in quantities {
                let _ = match richardson(&v) {
                    Some(e) => writeln!(
                        rt,
                        "| {} | {} | {:.2} | {:.6} | {:+.2}% | {:.2}% |",
                        w.name(),
                        name,
                        e.order,
                        e.estimate,
                        100.0 * (e.estimate / r - 1.0),
                        100.0 * e.gci
                    ),
                    None => writeln!(rt, "| {} | {} | – | – | – | – |", w.name(), name),
                };
            }
        }
        if !rt.is_empty() {
            let _ = writeln!(
                md,
                "Richardson extrapolation from the three finest grids, without the reference: observed order p, grid-converged estimate, its deviation from the reference, and the grid convergence index (Roache 1994, safety factor 1.25) of the finest grid. A dash means the differences change sign or do not shrink.\n"
            );
            let _ = writeln!(md, "| walls | quantity | p | estimate | vs reference | GCI |\n| --- | --- | ---: | ---: | ---: | ---: |");
            md.push_str(&rt);
            md.push('\n');
        }
        if std::mem::size_of::<Real>() == 4 {
            let _ = writeln!(
                md,
                "32-bit floats, with the populations stored as f_i − w_i: up to D = 40 C_l is within 1·10⁻⁵ and C_d within 2·10⁻⁵ of the 64-bit study, and the 10⁻⁷ stopping test is met (docs/verification.md §4.2). Use the 64-bit build (`--no-default-features --features f64`) for finer grids.\n"
            );
        }
        std::fs::write(dir.join("cylinder_2d1.csv"), csv)?;
    }
    std::fs::write(dir.join("report.md"), &md)?;
    Ok(md)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn richardson_recovers_a_second_order_sequence() {
        // f(h) = 1 + 3 h² at h = 1, ½, ¼.
        let e = richardson(&[4.0, 1.75, 1.1875]).unwrap();
        assert!((e.order - 2.0).abs() < 1e-12);
        assert!((e.estimate - 1.0).abs() < 1e-12);
        assert!((e.gci - 1.25 * 0.1875 / 1.1875).abs() < 1e-12);
    }

    #[test]
    fn report_has_every_wall_model_that_ran() {
        let walls = [Walls::Staircase, Walls::Cli, Walls::CliDamped, Walls::Mgli];
        let cyl: Vec<Outcome> = walls
            .map(|walls| Outcome {
                case: Case { d: 10, re: 20.0, u_mean: 0.06, walls, collision: Collision::Regularized },
                nx: 220,
                ny: 41,
                tau: 0.59,
                steps: 1,
                seconds: 1.0,
                mlups: 1.0,
                cd: 5.6,
                cl: 0.01,
                dp: 0.12,
                cd_max: None,
                cl_max: None,
                cd_min: None,
                cl_min: None,
                cd_mean: None,
                cl_mean: None,
                st: None,
                residual: None,
            })
            .into();
        let dir = std::env::temp_dir().join(format!("nsim-study-{}", std::process::id()));
        let md = write(&dir, &[], &cyl).unwrap();
        let csv = std::fs::read_to_string(dir.join("cylinder_2d1.csv")).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        for w in walls {
            assert!(csv.contains(&format!("\n{},10,", w.name())), "{} missing from the CSV", w.name());
            assert!(md.contains(&format!("\n| {} | 10 |", w.name())), "{} missing from the report", w.name());
        }
    }

    #[test]
    fn richardson_rejects_oscillating_values() {
        assert!(richardson(&[1.0, 2.0, 1.5]).is_none());
        assert!(richardson(&[1.0, 2.0]).is_none());
    }

    #[test]
    fn richardson_rejects_differences_that_do_not_shrink() {
        assert!(richardson(&[3.0, 2.0, 1.0]).is_none());
        assert!(richardson(&[4.0, 3.0, 1.0]).is_none());
        assert!(richardson(&[f64::NAN, 2.0, 1.0]).is_none());
    }
}
