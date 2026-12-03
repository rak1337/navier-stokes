//! WP1 step 1: the multiplicity of λ = −1 for plain CLI on the annulus at rest.
//! cargo run --release --no-default-features --features f64 --target-dir target/f64 --example wp1_rest -- 16 0.8
use navier_stokes::perturb::*;
use navier_stokes::spectrum::jacobian;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).map_or(16, |s| s.parse().unwrap());
    let tau: f64 = args.get(2).map_or(0.8, |s| s.parse().unwrap());
    let b = annulus_cli(n, tau, 0.0);
    let (j, dim) = jacobian(&b.lbm);
    let mut e = navier_stokes::linalg::eigenvalues(&j, dim);
    e.sort_by(|a, b| (a.re + 1.0).hypot(a.im).partial_cmp(&(b.re + 1.0).hypot(b.im)).unwrap());
    println!("n={n} tau={tau} unknowns={dim}");
    println!("eigenvalues nearest -1:");
    for z in e.iter().take(12) {
        println!("  {:+.15} {:+.3e}i  |l+1|={:.3e} |l|={:.15}", z.re, z.im, (z.re + 1.0).hypot(z.im), z.abs());
    }
    let unit = e.iter().filter(|z| (z.abs() - 1.0).abs() < 1e-9).count();
    println!("on the unit circle (|abs-1| < 1e-9): {unit}");
    for rtol in [1e-8, 1e-9] {
        let s = eigenspace(&j, dim, -1.0, rtol);
        println!(
            "rtol {rtol:e}: geometric multiplicity {} gram_min_pivot {:.3e} diag tail {:?}",
            s.right.len(),
            s.gram_min_pivot,
            s.diag_tail.iter().map(|d| format!("{:.2e}", d.abs())).collect::<Vec<_>>()
        );
    }
}
