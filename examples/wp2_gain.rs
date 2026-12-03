//! WP2: low-frequency wall gain a = ln|R_wall|/ω² of one damped CLI wall on D1Q3 (`gapmodes`),
//! its slope A = ∂a/∂β at β = 0 against the closed form √3 (q − ⅔)(q + ½) at τ → ½, and the
//! leading-order threshold a(β_c) = νH/c_s³.
//! Arguments: none prints the gain tables; `predict` prints the predicted thresholds.
use navier_stokes::gapmodes::{low_frequency, CS2};

fn slope(q: f64, tau: f64) -> (f64, f64) {
    // A = ∂a/∂β and B = ½∂²a/∂β² at β = 0, by differences in β, at ω = 1e-3.
    let h = 1e-4;
    let a = |b: f64| low_frequency(q, tau, b, 1e-3).0;
    let (ap, am, a0) = (a(h), a(-h), a(0.0));
    ((ap - am) / (2.0 * h), (ap - 2.0 * a0 + am) / (2.0 * h * h))
}

/// Smallest β > 0 with a(β) = ν H / c_s³, by bisection on (0, 1).
fn beta_asym(q: f64, tau: f64, h: f64) -> Option<f64> {
    let target = (tau - 0.5) / 3.0 * h / CS2.powf(1.5);
    let f = |b: f64| low_frequency(q, tau, b, 1e-3).0 - target;
    let (mut lo, mut hi) = (0.0, 1.0);
    if f(hi) < 0.0 {
        return None;
    }
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if f(mid) > 0.0 { hi = mid } else { lo = mid }
    }
    Some(hi)
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("predict") {
        println!("w, q, tau, H, beta_c leading order in omega, closed form eps*H/((q-2/3)(q+1/2)), C = beta_c(2q-1)/eps");
        for &w in &[24usize, 48, 96] {
            for &q in &[0.9, 0.99] {
                for &tau in &[0.501, 0.505] {
                    let h = w as f64 - 1.0 + 2.0 * q;
                    let eps = tau - 0.5;
                    let b = beta_asym(q, tau, h).unwrap();
                    let closed = eps * h / ((q - 2.0 / 3.0) * (q + 0.5));
                    println!("{w}, {q}, {tau}, {h:.2}, {b:.5e}, {closed:.5e}, {:.3}", b * (2.0 * q - 1.0) / eps);
                }
            }
        }
        return;
    }
    println!("q, A(q) at tau = 0.5 + 1e-6, closed form sqrt3 (q - 2/3)(q + 1/2), B(q); A at tau 0.505, 0.52, 0.8");
    for &q in &[0.05, 0.3, 0.5, 0.6, 2.0 / 3.0, 0.7, 0.8, 0.9, 0.95, 0.99, 0.999] {
        let (a, b) = slope(q, 0.5 + 1e-6);
        let closed = 3f64.sqrt() * (q - 2.0 / 3.0) * (q + 0.5);
        let others: Vec<String> = [0.505, 0.52, 0.8].iter().map(|&t| format!("{:+.6}", slope(q, t).0)).collect();
        println!("{q:.4}, {a:+.8}, {closed:+.8}, {b:+.6}, {}", others.join(", "));
    }
}
