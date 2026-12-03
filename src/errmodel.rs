//! A priori error model for the Schäfer–Turek 2D-1 drag with TRT collision and CLI walls.
//!
//! With TRT at a fixed magic parameter Λ and the CLI wall rule, the steady solution in lattice
//! units depends on τ only through the physical parameters. At Re = 20 the run is then fixed by
//! three numbers: the cell size h = 1/D, the Mach number (set by the mean inflow Ū) and Λ. The
//! leading terms of the drag error are
//!
//! E = C_d / C_d,ref − 1 ≈ e₀ + (a + bΛ + cΛ²) h² + (m + nΛ) Ū²,
//!
//! the h² family from the second-order bulk and wall truncation (Λ moves the odd moments that
//! carry the wall error), the Ū² family from the compressibility of the lattice equilibrium and
//! its interaction with the wall rule, and e₀ the bias of the finite domain.
//! BGK is TRT with Λ = (τ − ½)², so a BGK run is a point the model never saw in its fit.
//!
//! The model is fitted by least squares to a design of runs, then checked against runs held out
//! of the fit. [`cheapest`] uses it to pick the (D, Ū, Λ) that meets a target error for the
//! least work, which scales as D³/Ū (cells ∝ D², steps to a steady state ∝ D/Ū).

use crate::benchmark::{self, Case, Walls, REF_2D1_CD};
use crate::lbm::Collision;
use std::fmt::Write as _;
use std::path::Path;

/// Reynolds number of the 2D-1 case.
pub const RE: f64 = 20.0;

/// One design point: diameter in cells, mean inflow, and collision (TRT at some Λ, or BGK).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Point {
    pub d: usize,
    pub u: f64,
    pub collision: Collision,
}

impl Point {
    pub fn tau(&self) -> f64 {
        0.5 + 3.0 * self.u * self.d as f64 / RE
    }

    /// The magic parameter Λ = (τ⁺ − ½)(τ⁻ − ½); for BGK both rates are τ.
    pub fn lambda(&self) -> f64 {
        match self.collision {
            Collision::Trt { magic } => magic as f64,
            Collision::Bgk => (self.tau() - 0.5).powi(2),
            Collision::Regularized => f64::NAN,
        }
    }

    fn key(&self) -> String {
        format!("{},{},{}", self.d, self.u, self.collision.name())
    }
}

/// One measured run.
#[derive(Clone, Copy, Debug)]
pub struct Run {
    pub p: Point,
    pub cd: f64,
    pub steps: u64,
    pub seconds: f64,
}

impl Run {
    /// Relative drag error against the reference value.
    pub fn error(&self) -> f64 {
        self.cd / REF_2D1_CD.exact.unwrap() - 1.0
    }
}

fn trt(l: f64) -> Collision {
    Collision::Trt { magic: l as crate::Real }
}

/// Runs the model is fitted to: TRT, D = 20…60, Ū = 0.01…0.0666, Λ = 0.02…1.
pub fn fit_design() -> Vec<Point> {
    let mut v = Vec::new();
    let mut add = |d, u, c| v.push(Point { d, u, collision: c });
    let l0 = 3.0 / 16.0;
    for u in [0.01, 0.02, 0.04, 0.0666] {
        add(20, u, trt(l0));
    }
    for l in [0.02, 0.05, 1.0 / 12.0, 0.25, 0.5, 1.0] {
        add(20, 0.02, trt(l));
    }
    for d in [30, 40] {
        for u in [0.02, 0.04] {
            add(d, u, trt(l0));
        }
        for l in [0.05, 0.5] {
            add(d, 0.04, trt(l));
        }
    }
    add(60, 0.04, trt(l0));
    // Large Λ at high Ū, where the h² and Ū² families can cancel.
    add(20, 0.04, trt(1.0));
    add(30, 0.04, trt(1.0));
    add(20, 0.0666, trt(0.5));
    v
}

/// Runs held out of the fit: new (D, Ū, Λ) combinations, BGK at three τ, and the model's own
/// cheapest picks.
pub fn held_out_design() -> Vec<Point> {
    vec![
        Point { d: 50, u: 0.03, collision: trt(0.1) },
        Point { d: 30, u: 0.0666, collision: trt(0.25) },
        Point { d: 20, u: 0.03, collision: Collision::Bgk },
        Point { d: 20, u: 0.0666, collision: Collision::Bgk },
        Point { d: 30, u: 0.05, collision: Collision::Bgk },
        Point { d: 40, u: 0.015, collision: Collision::Bgk },
        // The 1e-3 and 1e-2 picks of the model without the ΛŪ² term: their misses (1.4e-3,
        // 1.9e-3) showed that term was missing. Not in the fit.
        Point { d: 20, u: 0.0522, collision: trt(1.0) },
        Point { d: 20, u: 0.0613, collision: trt(1.0) },
        // The 1e-3 pick of the final model, and the conventional run that meets the same target.
        Point { d: 20, u: 0.0532, collision: trt(1.0) },
        Point { d: 40, u: 0.01, collision: trt(3.0 / 16.0) },
    ]
}

/// Read the runs already in `csv` (columns d,u,collision,tau,lambda,cd,err,steps,seconds).
pub fn load(csv: &Path) -> Vec<Run> {
    let Ok(text) = std::fs::read_to_string(csv) else { return Vec::new() };
    text.lines()
        .skip(1)
        .filter_map(|l| {
            let f: Vec<&str> = l.split(',').collect();
            let collision = Collision::parse(f.get(2)?).ok()?;
            Some(Run {
                p: Point { d: f[0].parse().ok()?, u: f[1].parse().ok()?, collision },
                cd: f.get(5)?.parse().ok()?,
                steps: f.get(7)?.parse().ok()?,
                seconds: f.get(8)?.parse().ok()?,
            })
        })
        .collect()
}

const HEADER: &str = "d,u,collision,tau,lambda,cd,err,steps,seconds\n";

/// Run every point not already in `csv`, appending each result as it finishes.
pub fn measure(points: &[Point], csv: &Path, log: bool) -> std::io::Result<Vec<Run>> {
    use std::io::Write;
    let mut have = load(csv);
    if !csv.exists() {
        if let Some(dir) = csv.parent() {
            std::fs::create_dir_all(dir)?;
        }
        std::fs::write(csv, HEADER)?;
    }
    let mut out = Vec::new();
    for p in points {
        if let Some(r) = have.iter().find(|r| r.p.key() == p.key()) {
            out.push(*r);
            continue;
        }
        let c = Case { d: p.d, re: RE, u_mean: p.u, walls: Walls::CliDamped, collision: p.collision };
        let o = benchmark::run_steady(&c, 1e-7, 400.0);
        let r = Run { p: *p, cd: o.cd, steps: o.steps, seconds: o.seconds };
        let mut f = std::fs::OpenOptions::new().append(true).open(csv)?;
        writeln!(f, "{},{},{},{:.6},{:.6},{:.8},{:.6e},{},{:.1}", p.d, p.u, p.collision.name(), p.tau(), p.lambda(), r.cd, r.error(), r.steps, r.seconds)?;
        if log {
            eprintln!("  D={:<3} U={:<6} {:<10} tau={:.4} Lambda={:.4} C_d={:.6} err={:+.3e} ({:.0}s)", p.d, p.u, p.collision.name(), p.tau(), p.lambda(), r.cd, r.error(), r.seconds);
        }
        have.push(r);
        out.push(r);
    }
    Ok(out)
}

/// Basis terms of the model, as functions of (h, Ū, Λ).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Term {
    H2,
    LambdaH2,
    Lambda2H2,
    U2,
    LambdaU2,
    H3,
    Const,
}

impl Term {
    pub fn eval(self, h: f64, u: f64, l: f64) -> f64 {
        match self {
            Term::H2 => h * h,
            Term::LambdaH2 => l * h * h,
            Term::Lambda2H2 => l * l * h * h,
            Term::U2 => u * u,
            Term::LambdaU2 => l * u * u,
            Term::H3 => h * h * h,
            Term::Const => 1.0,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Term::H2 => "h²",
            Term::LambdaH2 => "Λh²",
            Term::Lambda2H2 => "Λ²h²",
            Term::U2 => "Ū²",
            Term::LambdaU2 => "ΛŪ²",
            Term::H3 => "h³",
            Term::Const => "1",
        }
    }
}

/// The default model: E = e₀ + (a + bΛ + cΛ²) h² + (m + nΛ) Ū². The constant e₀ is the error left at
/// h → 0 and Ū → 0: the bias of the finite domain and its inlet and outlet treatment.
pub const TERMS: [Term; 6] = [Term::Const, Term::H2, Term::LambdaH2, Term::Lambda2H2, Term::U2, Term::LambdaU2];

/// A fitted model.
#[derive(Clone, Debug)]
pub struct Model {
    pub terms: Vec<Term>,
    pub coef: Vec<f64>,
    /// RMS residual of the fit, in relative drag error.
    pub rms: f64,
    pub n: usize,
}

impl Model {
    pub fn predict(&self, d: usize, u: f64, l: f64) -> f64 {
        let h = 1.0 / d as f64;
        self.terms.iter().zip(&self.coef).map(|(t, c)| c * t.eval(h, u, l)).sum()
    }

    /// The Λ that cancels the h² family, if the quadratic in Λ has a positive root.
    pub fn null_lambda(&self) -> Option<f64> {
        let get = |t| self.terms.iter().position(|&x| x == t).map(|i| self.coef[i]).unwrap_or(0.0);
        let (a, b, c) = (get(Term::H2), get(Term::LambdaH2), get(Term::Lambda2H2));
        let roots: Vec<f64> = if c.abs() < 1e-300 {
            vec![-a / b]
        } else {
            let disc = b * b - 4.0 * a * c;
            if disc < 0.0 {
                return None;
            }
            vec![(-b - disc.sqrt()) / (2.0 * c), (-b + disc.sqrt()) / (2.0 * c)]
        };
        roots.into_iter().filter(|r| r.is_finite() && *r > 0.0).reduce(f64::min)
    }
}

/// Least-squares fit of the relative drag error to the given terms (Householder QR on
/// column-scaled data, so the h² and Ū² columns of order 10⁻³ stay well conditioned).
pub fn fit(runs: &[Run], terms: &[Term]) -> Model {
    let (n, k) = (runs.len(), terms.len());
    assert!(n >= k, "need at least as many runs as terms");
    let mut a: Vec<Vec<f64>> = runs.iter().map(|r| terms.iter().map(|t| t.eval(1.0 / r.p.d as f64, r.p.u, r.p.lambda())).collect()).collect();
    let mut b: Vec<f64> = runs.iter().map(|r| r.error()).collect();
    let scale: Vec<f64> = (0..k).map(|j| a.iter().map(|row| row[j] * row[j]).sum::<f64>().sqrt().max(1e-300)).collect();
    for row in &mut a {
        for j in 0..k {
            row[j] /= scale[j];
        }
    }
    for j in 0..k {
        let norm = (j..n).map(|i| a[i][j] * a[i][j]).sum::<f64>().sqrt();
        let alpha = if a[j][j] > 0.0 { -norm } else { norm };
        let mut v: Vec<f64> = (j..n).map(|i| a[i][j]).collect();
        v[0] -= alpha;
        let vv: f64 = v.iter().map(|x| x * x).sum();
        if vv == 0.0 {
            continue;
        }
        for col in j..k {
            let s: f64 = (j..n).map(|i| v[i - j] * a[i][col]).sum::<f64>() * 2.0 / vv;
            for i in j..n {
                a[i][col] -= s * v[i - j];
            }
        }
        let s: f64 = (j..n).map(|i| v[i - j] * b[i]).sum::<f64>() * 2.0 / vv;
        for i in j..n {
            b[i] -= s * v[i - j];
        }
    }
    let mut x = vec![0.0; k];
    for j in (0..k).rev() {
        let s: f64 = (j + 1..k).map(|c| a[j][c] * x[c]).sum();
        x[j] = (b[j] - s) / a[j][j];
    }
    let coef: Vec<f64> = x.iter().zip(&scale).map(|(x, s)| x / s).collect();
    let mut m = Model { terms: terms.to_vec(), coef, rms: 0.0, n };
    m.rms = (runs.iter().map(|r| (m.predict(r.p.d, r.p.u, r.p.lambda()) - r.error()).powi(2)).sum::<f64>() / n as f64).sqrt();
    m
}

/// The cheapest run the model predicts to meet `target` (relative drag error) with a margin of
/// twice the fit's RMS residual, searching D = `d_min`…`d_max` in steps of 10, Ū up to 0.1/1.5
/// and Λ in [`l_min`, `l_max`]. Work is D³/Ū. Keep `d_min` and the Λ range inside the fitted
/// design: outside it the cancellation between terms the search exploits is not tested.
pub fn cheapest(m: &Model, target: f64, d_min: usize, d_max: usize, l_min: f64, l_max: f64) -> Option<(Point, f64, f64)> {
    let target = target - 2.0 * m.rms;
    if target <= 0.0 {
        return None;
    }
    let mut best: Option<(Point, f64, f64)> = None;
    let us: Vec<f64> = (1..=666).map(|i| i as f64 * 1e-4).collect();
    let ls: Vec<f64> = (0..=200).map(|i| l_min + (l_max - l_min) * i as f64 / 200.0).collect();
    for d in (d_min.max(10)..=d_max).step_by(10) {
        for &l in &ls {
            // For fixed D and Λ the cost falls with Ū, so take the largest Ū that meets the target.
            if let Some(&u) = us.iter().rev().find(|&&u| m.predict(d, u, l).abs() <= target) {
                let work = (d as f64).powi(3) / u;
                if best.as_ref().map_or(true, |b| work < b.2) {
                    best = Some((Point { d, u, collision: trt(l) }, m.predict(d, u, l), work));
                }
            }
        }
    }
    best
}

/// Markdown report: coefficients, fit residuals and held-out predictions.
pub fn report(m: &Model, fit_runs: &[Run], held: &[Run]) -> String {
    let mut s = String::new();
    let _ = writeln!(s, "# 2D-1 drag error model (TRT/BGK, cli-damped walls)\n");
    let _ = write!(s, "E = C_d/{:.5} − 1 =", REF_2D1_CD.exact.unwrap());
    for (t, c) in m.terms.iter().zip(&m.coef) {
        let _ = write!(s, " {:+.4e}·{}", c, t.name());
    }
    let _ = writeln!(s, "\n\nFitted to {} runs, RMS residual {:.2e}.", m.n, m.rms);
    if let Some(l) = m.null_lambda() {
        let _ = writeln!(s, "The h² family vanishes at Λ = {l:.4}.");
    }
    for (title, runs) in [("Fit runs", fit_runs), ("Held-out runs (not in the fit)", held)] {
        let _ = writeln!(s, "\n## {title}\n\n| D | Ū | collision | τ | Λ | C_d | measured E | predicted E | miss |\n| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |");
        for r in runs {
            let p = m.predict(r.p.d, r.p.u, r.p.lambda());
            let _ = writeln!(
                s,
                "| {} | {} | {} | {:.4} | {:.4} | {:.5} | {:+.3e} | {:+.3e} | {:+.1e} |",
                r.p.d,
                r.p.u,
                r.p.collision.name(),
                r.p.tau(),
                r.p.lambda(),
                r.cd,
                r.error(),
                p,
                p - r.error()
            );
        }
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synth(d: usize, u: f64, l: f64, e: f64) -> Run {
        let cd = REF_2D1_CD.exact.unwrap() * (1.0 + e);
        Run { p: Point { d, u, collision: trt(l) }, cd, steps: 0, seconds: 0.0 }
    }

    #[test]
    fn fit_recovers_exact_coefficients() {
        let truth = [-1.5e-3, 2.0, -12.0, 3.0, 9.0, -1.5];
        let f = |d: usize, u: f64, l: f64| {
            let h = 1.0 / d as f64;
            truth[0] + (truth[1] + truth[2] * l + truth[3] * l * l) * h * h + (truth[4] + truth[5] * l) * u * u
        };
        let runs: Vec<Run> = fit_design().iter().map(|p| synth(p.d, p.u, p.lambda(), f(p.d, p.u, p.lambda()))).collect();
        let m = fit(&runs, &TERMS);
        for (c, t) in m.coef.iter().zip(truth) {
            assert!((c - t).abs() < 1e-8 * t.abs().max(1.0), "{c} vs {t}");
        }
        assert!(m.rms < 1e-12);
        let nl = m.null_lambda().unwrap();
        assert!((truth[1] + truth[2] * nl + truth[3] * nl * nl).abs() < 1e-9);
    }

    #[test]
    fn cheapest_meets_target() {
        let m = Model { terms: TERMS.to_vec(), coef: vec![0.0, 2.0, -12.0, 3.0, 9.0, 0.0], rms: 0.0, n: 0 };
        let (p, e, _) = cheapest(&m, 1e-3, 20, 200, 0.01, 1.0).unwrap();
        assert!(e.abs() <= 1e-3);
        assert!(1.5 * p.u <= 0.1 + 1e-12);
    }

    #[test]
    fn bgk_lambda_is_tau_minus_half_squared() {
        let p = Point { d: 20, u: 0.03, collision: Collision::Bgk };
        assert!((p.tau() - 0.59).abs() < 1e-12);
        assert!((p.lambda() - 0.0081).abs() < 1e-12);
    }
}
