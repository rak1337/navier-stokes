//! WP2, W2.1: the k = 0 reduction of the D2Q9 TRT channel to D1Q3 BGK (`gapmodes`).
//! Part A: every D1Q3 eigenvalue is in the D2Q9 channel spectrum. Part B: the D1Q3 thresholds
//! against the bisected D2Q9 table of docs/verification.md §8.7.
//! Run with the fixed-lag overrides so the D2Q9 lag is β on every link:
//! NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG_TOP=0 NSIM_CLI_LAG_VISC=0 target/f64/release/examples/wp2_reduce
use navier_stokes::benchmark::Walls;
use navier_stokes::gapmodes::{channel_matrix, threshold};
use navier_stokes::lbm::Collision;
use navier_stokes::linalg::{eigenvalues, C64};
use navier_stokes::spectrum::{channel_lbm, jacobian, settle};

fn d2q9(w: usize, q: f64, tau: f64, beta: f64, magic: f64) -> Vec<C64> {
    let mut l = channel_lbm(w, q, Walls::CliDamped, Collision::Trt { magic: magic as _ }, tau);
    l.set_cli_lag(beta as _);
    settle(&mut l, 1e-14, 10);
    let (j, n) = jacobian(&l);
    eigenvalues(&j, n)
}

fn main() {
    for var in ["NSIM_CLI_LAG_SLOPE", "NSIM_CLI_LAG_TOP", "NSIM_CLI_LAG_VISC"] {
        assert_eq!(std::env::var(var).as_deref(), Ok("0"), "set {var}=0");
    }
    println!("A. D1Q3 eigenvalues inside the D2Q9 channel spectrum (q = 0.9, tau = 0.505, beta = 0.1)");
    for (w, magic) in [(3, 3.0 / 16.0), (4, 3.0 / 16.0), (12, 3.0 / 16.0), (4, 1.0 / 12.0), (4, 1.0)] {
        let full = d2q9(w, 0.9, 0.505, 0.1, magic);
        let (a, n) = channel_matrix(w, 0.9, 0.505, 0.1);
        let red = eigenvalues(&a, n);
        let worst = red.iter().map(|z| full.iter().map(|y| (*z - *y).abs()).fold(f64::INFINITY, f64::min)).fold(0.0, f64::max);
        let lead = red.iter().filter(|z| (z.re - 1.0).hypot(z.im) > 1e-8).map(|z| z.abs().ln()).fold(f64::NEG_INFINITY, f64::max);
        let lead_full = full.iter().filter(|z| (z.re - 1.0).hypot(z.im) > 1e-8).map(|z| z.abs().ln()).fold(f64::NEG_INFINITY, f64::max);
        println!("  w={w:2} Lambda={magic:.4}: {} D1Q3 of {} D2Q9 eigenvalues, worst distance {worst:.2e}; leading rate D1Q3 {lead:+.6e}, D2Q9 {lead_full:+.6e}", red.len(), full.len());
    }
    println!("C. D2Q9 leading rate at 0.995 and 1.005 times the D1Q3 threshold");
    for (w, q, tau) in [(3, 0.9, 0.501), (3, 0.95, 0.501), (3, 0.95, 0.5001), (4, 0.99, 0.52), (4, 0.9, 0.52), (12, 0.6, 0.5001)] {
        let b = threshold(w, q, tau, 1.0, 1e-12, 1e-7).unwrap();
        let rate = |beta: f64| d2q9(w, q, tau, beta, 3.0 / 16.0).iter().filter(|z| (z.re - 1.0).hypot(z.im) > 1e-8).map(|z| z.abs().ln()).fold(f64::NEG_INFINITY, f64::max);
        println!("  w={w} q={q} tau={tau}: beta_c(D1Q3) = {b:.6e}; D2Q9 rate {:+.3e} below, {:+.3e} above", rate(0.995 * b), rate(1.005 * b));
    }
    println!("B. thresholds, min over widths (width), D1Q3");
    let table: [(f64, [f64; 4]); 6] = [
        (0.6, [0.379, 0.453, 0.594, 0.898]),
        (0.7, [0.0213, 0.111, 0.284, 0.594]),
        (0.8, [0.0040, 0.0372, 0.149, 0.414]),
        (0.9, [0.00213, 0.0205, 0.0931, 0.300]),
        (0.95, [0.00175, 0.0171, 0.0791, 0.264]),
        (0.99, [0.00149, 0.0146, 0.0685, 0.237]),
    ];
    let taus = [0.5001, 0.501, 0.505, 0.52];
    for (q, measured) in table {
        let mut line = format!("  q={q:<5}");
        for (t, &tau) in taus.iter().enumerate() {
            let widths: &[usize] = if tau == 0.52 { &[4, 12, 24] } else { &[2, 3, 4, 12, 24] };
            let best = widths
                .iter()
                .filter_map(|&w| threshold(w, q, tau, 1.0, 1e-12, 1e-5).map(|b| (b, w)))
                .min_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
            match best {
                Some((b, w)) => line += &format!(" | {b:.4e} ({w}; table {:.4}, {:+.2}%)", measured[t], 100.0 * (b / measured[t] - 1.0)),
                None => line += " | none",
            }
        }
        println!("{line}");
    }
}
