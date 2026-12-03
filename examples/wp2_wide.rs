//! WP2: exact D1Q3 thresholds of the damped CLI wall at widths 24, 48 and 96 (`gapmodes`),
//! against the W2.3 leading-order prediction, with the crossing mode's frequency against the
//! fundamental πc_s/H. Optional arguments: a list of widths (default 24 48 96), `scan MAX`
//! for the minimum C over widths 2..=MAX, `table` for the §8.7 threshold table,
//! or `d2q9 W...` for full D2Q9 checks at those widths (`d2q9 0`: the extreme cells of the table;
//! WP2_NY=n sets a longer period along the walls and runs fixed narrow-gap cases).
use navier_stokes::benchmark::Walls;
use navier_stokes::gapmodes::{leading, threshold, CS2};
use navier_stokes::lbm::Collision;
use navier_stokes::linalg::eigenvalues;
use navier_stokes::spectrum::{channel_lbm_period, jacobian, settle};

/// Leading D2Q9 TRT (Λ = 3/16) rate in the channel at fixed lag β, mass mode excluded.
fn d2q9_rate(w: usize, q: f64, tau: f64, beta: f64, ny: usize) -> f64 {
    let mut l = channel_lbm_period(w, q, Walls::CliDamped, Collision::Trt { magic: 3.0 / 16.0 }, tau, ny);
    l.set_cli_lag(beta as _);
    settle(&mut l, 1e-14, 10);
    let (j, n) = jacobian(&l);
    eigenvalues(&j, n).iter().filter(|z| (z.re - 1.0).hypot(z.im) > 1e-8).map(|z| z.abs().ln()).fold(f64::NEG_INFINITY, f64::max)
}

/// Leading D2Q9 rate over the eigenvalues that are not D1Q3 (k = 0) ones, and its eigenvalue.
fn non_uniform_rate(w: usize, q: f64, tau: f64, beta: f64, ny: usize) -> (f64, navier_stokes::linalg::C64) {
    let mut l = channel_lbm_period(w, q, Walls::CliDamped, Collision::Trt { magic: 3.0 / 16.0 }, tau, ny);
    l.set_cli_lag(beta as _);
    settle(&mut l, 1e-14, 10);
    let (j, n) = jacobian(&l);
    let (a, m) = navier_stokes::gapmodes::channel_matrix(w, q, tau, beta);
    let red = eigenvalues(&a, m);
    let mut best = (f64::NEG_INFINITY, Default::default());
    for z in eigenvalues(&j, n) {
        if red.iter().any(|y| (z - *y).abs() < 1e-7) || z.abs() < 1e-12 {
            continue;
        }
        if z.abs().ln() > best.0 {
            best = (z.abs().ln(), z);
        }
    }
    best
}

/// `d2q9 W...`: the D2Q9 rate at 0.995 and 1.005 times the D1Q3 threshold. Needs the fixed-lag
/// overrides NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG_TOP=0 NSIM_CLI_LAG_VISC=0.
fn d2q9(cases: &[(usize, f64, f64)], ny: usize) {
    for var in ["NSIM_CLI_LAG_SLOPE", "NSIM_CLI_LAG_TOP", "NSIM_CLI_LAG_VISC"] {
        assert_eq!(std::env::var(var).as_deref(), Ok("0"), "set {var}=0");
    }
    for &(w, q, tau) in cases {
        let b = threshold(w, q, tau, 1.0, 1e-12, 1e-7).unwrap();
        let t = std::time::Instant::now();
        let (lo, hi) = (d2q9_rate(w, q, tau, 0.995 * b, ny), d2q9_rate(w, q, tau, 1.005 * b, ny));
        println!("w={w} ny={ny} q={q} tau={tau}: beta_c(D1Q3) = {b:.6e}; D2Q9 rate {lo:+.3e} below, {hi:+.3e} above ({:.0} s)", t.elapsed().as_secs_f64());
    }
}

const W23: [(usize, f64, f64, f64); 12] = [
    (24, 0.9, 0.501, 7.08042e-2),
    (24, 0.9, 0.505, 2.92153e-1),
    (24, 0.99, 0.501, 4.98880e-2),
    (24, 0.99, 0.505, 2.20705e-1),
    (48, 0.9, 0.501, 1.31823e-1),
    (48, 0.9, 0.505, 4.96691e-1),
    (48, 0.99, 0.501, 9.46846e-2),
    (48, 0.99, 0.505, 3.89694e-1),
    (96, 0.9, 0.501, 2.38909e-1),
    (96, 0.9, 0.505, 8.13706e-1),
    (96, 0.99, 0.501, 1.77045e-1),
    (96, 0.99, 0.505, 6.64226e-1),
];

/// For each case, C = β_c(2q−1)/ε at every width 2..=max, printing the minimum and its width.
fn scan(max: usize) {
    println!("q, tau, min C over widths 2..={max} (width), C at widths 2..8");
    for &(q, tau) in &[(0.9, 0.501), (0.9, 0.505), (0.99, 0.501), (0.99, 0.505), (0.7, 0.501), (0.8, 0.52)] {
        let c: Vec<(usize, f64)> = (2..=max)
            .filter_map(|w| threshold(w, q, tau, 1.0, 1e-12, 1e-6).map(|b| (w, b * (2.0 * q - 1.0) / (tau - 0.5))))
            .collect();
        let min = c.iter().cloned().fold((0, f64::INFINITY), |m, x| if x.1 < m.1 { x } else { m });
        let small: Vec<String> = c.iter().filter(|x| x.0 <= 8).map(|x| format!("{}:{:.2}", x.0, x.1)).collect();
        println!("{q}, {tau}, {:.3} (w {}), {}", min.1, min.0, small.join(" "));
    }
}

/// The §8.7 table, fresh: β_c minimised over widths 2..=24, its width, and C, over q and τ.
fn table() {
    let taus = [0.5001, 0.501, 0.505, 0.51, 0.5156, 0.52];
    println!("q, then for tau = {taus:?}: beta_c (width; C); none = no crossing below beta = 1");
    let mut worst = (f64::INFINITY, 0.0, 0.0, 0);
    let mut margin = (f64::INFINITY, 0.0, 0.0, 0);
    for &q in &[0.55, 0.6, 0.65, 0.7, 0.8, 0.9, 0.95, 0.99, 0.999] {
        let cells: Vec<String> = taus
            .iter()
            .map(|&tau| {
                let best = (2..=24)
                    .filter_map(|w| threshold(w, q, tau, 1.0, 1e-12, 1e-6).map(|b| (b, w)))
                    .fold((f64::INFINITY, 0), |m, x| if x.0 < m.0 { x } else { m });
                if best.1 == 0 {
                    return "none".to_string();
                }
                let c = best.0 * (2.0 * q - 1.0) / (tau - 0.5);
                if c < worst.0 {
                    worst = (c, q, tau, best.1);
                }
                let default = 0.25f64.min(2.0 * q).min(1.0 - q).min(8.0 * (tau - 0.5) / (2.0 * q - 1.0));
                if best.0 / default < margin.0 {
                    margin = (best.0 / default, q, tau, best.1);
                }
                format!("{:.4e} ({}; {:.2})", best.0, best.1, c)
            })
            .collect();
        println!("{q}, {}", cells.join(", "));
    }
    println!("min C = {:.3} at q = {}, tau = {}, width {}", worst.0, worst.1, worst.2, worst.3);
    println!("min beta_c / default lag = {:.3} at q = {}, tau = {}, width {}", margin.0, margin.1, margin.2, margin.3);
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("d2q9") {
        let ws: Vec<usize> = std::env::args().skip(2).map(|a| a.parse().unwrap()).collect();
        let mut cases: Vec<(usize, f64, f64)> = W23.iter().filter(|r| ws.contains(&r.0)).map(|r| (r.0, r.1, r.2)).collect();
        if ws.contains(&0) {
            cases = vec![(2, 0.55, 0.5156), (3, 0.8, 0.5156), (2, 0.6, 0.52), (3, 0.9, 0.52), (11, 0.6, 0.5001)];
        }
        let ny = std::env::var("WP2_NY").map_or(3, |v| v.parse().unwrap());
        if ny != 3 {
            // Oblique modes: a longer period along the walls, at the narrow and medium gaps.
            cases = vec![(3, 0.9, 0.501), (3, 0.99, 0.505), (3, 0.8, 0.5156), (12, 0.9, 0.501), (12, 0.6, 0.5001), (2, 0.55, 0.5156)];
        }
        return d2q9(&cases, ny);
    }
    if std::env::args().nth(1).as_deref() == Some("dense") {
        // `dense W Q TAU BETA NY`: leading rate of the dense D2Q9 channel (fixed-lag overrides needed).
        let a: Vec<f64> = std::env::args().skip(2).map(|v| v.parse().unwrap()).collect();
        let r = d2q9_rate(a[0] as usize, a[1], a[2], a[3], a[4] as usize);
        println!("dense w={} q={} tau={} beta={} ny={}: leading rate {r:+.3e}", a[0], a[1], a[2], a[3], a[4]);
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("rules") {
        // `rules W Q TAU NY`: leading rate of each wall rule at its own default, Λ = 3/16 and 1/4.
        let a: Vec<f64> = std::env::args().skip(2).map(|v| v.parse().unwrap()).collect();
        let (w, q, tau, ny) = (a[0] as usize, a[1], a[2], a[3] as usize);
        for walls in [Walls::Bouzidi, Walls::Cli, Walls::CliDamped, Walls::Mguli, Walls::Mgdli, Walls::Mgli] {
            for magic in [3.0 / 16.0, 0.25, 1.0 / 12.0] {
                let mut l = channel_lbm_period(w, q, walls, Collision::Trt { magic: magic as _ }, tau, ny);
                settle(&mut l, 1e-14, 10);
                let (j, n) = jacobian(&l);
                let r = eigenvalues(&j, n).iter().filter(|z| (z.re - 1.0).hypot(z.im) > 1e-8).map(|z| z.abs().ln()).fold(f64::NEG_INFINITY, f64::max);
                println!("{walls:?} Lambda={magic:.4} w={w} q={q} tau={tau} ny={ny}: {r:+.3e}");
            }
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("krate") {
        // `krate W Q TAU BETA K0 K1 N`: Bloch rate at N + 1 points k/π from K0 to K1.
        let a: Vec<f64> = std::env::args().skip(2).map(|v| v.parse().unwrap()).collect();
        for j in 0..=a[6] as usize {
            let kp = a[4] + (a[5] - a[4]) * j as f64 / a[6];
            let (r, z) = navier_stokes::gapmodes::bloch_leading(a[0] as usize, a[1], a[2], 3.0 / 16.0, a[3], std::f64::consts::PI * kp);
            println!("k/pi {kp:.4}: {r:+.3e}, arg/pi {:+.4}", z.im.atan2(z.re) / std::f64::consts::PI);
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("probe") {
        // `probe W Q TAU BETA...`: Bloch rate over k = πj/24 at each β; prints the worst k.
        let a: Vec<f64> = std::env::args().skip(2).map(|v| v.parse().unwrap()).collect();
        let (w, q, tau) = (a[0] as usize, a[1], a[2]);
        for &b in &a[3..] {
            let (r, j) = (0..=24)
                .map(|j| (navier_stokes::gapmodes::bloch_leading(w, q, tau, 3.0 / 16.0, b, std::f64::consts::PI * j as f64 / 24.0).0, j))
                .fold((f64::NEG_INFINITY, 0), |m, x| if x.0 > m.0 { x } else { m });
            println!("w={w} q={q} tau={tau} beta={b}: worst rate {r:+.3e} at k/pi = {:.4}", j as f64 / 24.0);
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("default-k") {
        // The default lag min(¼, 2q, 1 − q, 8(τ − ½)/(2q − 1)) over all k = πj/24 along the walls.
        let widths: Vec<usize> = std::env::args().skip(2).map(|a| a.parse().unwrap()).collect();
        let qs = [0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.125, 0.25, 0.4, 0.5, 0.55, 0.6, 0.7, 0.75, 0.8, 0.83, 0.9, 0.95, 0.99, 0.999];
        let taus = [0.5001, 0.501, 0.502, 0.505, 0.51, 0.52, 0.6, 0.8, 1.0, 2.0, 4.0, 8.0, 32.0];
        let (mut cases, mut growing) = (0, 0);
        let mut slowest = (f64::NEG_INFINITY, 0, 0.0, 0.0, 0.0);
        for &w in &widths {
            for &tau in &taus {
                for &q in &qs {
                    let mut b = 0.25f64.min(2.0 * q).min(1.0 - q);
                    if q > 0.5 {
                        b = b.min(8.0 * (tau - 0.5) / (2.0 * q - 1.0));
                    }
                    for j in 0..=24 {
                        let k = std::f64::consts::PI * j as f64 / 24.0;
                        let r = navier_stokes::gapmodes::bloch_leading(w, q, tau, 3.0 / 16.0, b, k).0;
                        cases += 1;
                        if r > 1e-12 {
                            growing += 1;
                            println!("GROWS w={w} q={q} tau={tau} k/pi={:.4} beta={b:.4e}: {r:+.3e}", j as f64 / 24.0);
                        }
                        if r > slowest.0 {
                            slowest = (r, w, q, tau, j as f64 / 24.0);
                        }
                    }
                }
            }
        }
        println!("{cases} cases, {growing} growing; slowest {:+.3e} at w={} q={} tau={} k/pi={:.4}", slowest.0, slowest.1, slowest.2, slowest.3, slowest.4);
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("kscan") {
        // `kscan W Q TAU NK`: the fixed-β threshold of the Bloch map at k = πj/NK, j = 0..=NK.
        let a: Vec<String> = std::env::args().skip(2).collect();
        let (w, q, tau, nk): (usize, f64, f64, usize) = (a[0].parse().unwrap(), a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap());
        println!("w={w} q={q} tau={tau}: k/pi, beta_c(k), arg/pi of the crossing mode");
        for j in 0..=nk {
            let k = std::f64::consts::PI * j as f64 / nk as f64;
            let grows = |b: f64| navier_stokes::gapmodes::bloch_leading(w, q, tau, 3.0 / 16.0, b, k).0 > 1e-12;
            if !grows(1.0) {
                println!("{:.4}, none below 1", j as f64 / nk as f64);
                continue;
            }
            let (mut lo, mut hi) = (0.0, 1.0);
            while hi - lo > 1e-5 * hi {
                let mid = 0.5 * (lo + hi);
                if grows(mid) { hi = mid } else { lo = mid }
            }
            let z = navier_stokes::gapmodes::bloch_leading(w, q, tau, 3.0 / 16.0, hi * 1.0001, k).1;
            println!("{:.4}, {hi:.5e}, {:+.4}", j as f64 / nk as f64, z.im.atan2(z.re) / std::f64::consts::PI);
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("bloch-check") {
        // The Bloch map at k = 0 and ±2π/3 against the dense D2Q9 channel with 3 cells along the walls.
        for var in ["NSIM_CLI_LAG_SLOPE", "NSIM_CLI_LAG_TOP", "NSIM_CLI_LAG_VISC"] {
            assert_eq!(std::env::var(var).as_deref(), Ok("0"), "set {var}=0");
        }
        for &(w, q, tau, magic, beta) in &[(4, 0.9, 0.505, 3.0 / 16.0, 0.1), (5, 0.3, 0.8, 0.25, 0.2), (6, 0.7, 0.52, 3.0 / 16.0, 0.8), (3, 0.99, 0.501, 1.0 / 12.0, 0.01)] {
            let mut l = channel_lbm_period(w, q, Walls::CliDamped, Collision::Trt { magic: magic as _ }, tau, 3);
            l.set_cli_lag(beta as _);
            settle(&mut l, 1e-14, 10);
            let (j, n) = jacobian(&l);
            let full: Vec<_> = eigenvalues(&j, n).into_iter().filter(|z| z.abs() > 1e-9).collect();
            let mut bl = Vec::new();
            for k in [0.0, 2.0 * std::f64::consts::PI / 3.0] {
                let (a, m) = navier_stokes::gapmodes::bloch_matrix(w, q, tau, magic, beta, k);
                bl.extend(eigenvalues(&a, m).into_iter().filter(|z| z.abs() > 1e-9));
            }
            let dist = |a: &[navier_stokes::linalg::C64], b: &[navier_stokes::linalg::C64]| a.iter().map(|z| b.iter().map(|y| (*z - *y).abs()).fold(f64::INFINITY, f64::min)).fold(0.0, f64::max);
            println!("w={w} q={q} tau={tau} magic={magic:.4} beta={beta}: {} Bloch, {} dense nonzero; worst Bloch->dense {:.2e}, dense->Bloch {:.2e}", bl.len(), full.len(), dist(&bl, &full), dist(&full, &bl));
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("localc") {
        // `localc W Q TAU NY...`: smallest β at which a non-k = 0 mode grows, for each period NY.
        let a: Vec<String> = std::env::args().skip(2).collect();
        let (w, q, tau): (usize, f64, f64) = (a[0].parse().unwrap(), a[1].parse().unwrap(), a[2].parse().unwrap());
        for ny in a[3..].iter().map(|v| v.parse::<usize>().unwrap()) {
            let f = |b: f64| non_uniform_rate(w, q, tau, b, ny).0 > 1e-12;
            if !f(1.0) {
                println!("w={w} q={q} tau={tau} ny={ny}: none below 1");
                continue;
            }
            let (mut lo, mut hi) = (0.0, 1.0);
            while hi - lo > 1e-5 {
                let mid = 0.5 * (lo + hi);
                if f(mid) { hi = mid } else { lo = mid }
            }
            let z = non_uniform_rate(w, q, tau, hi * 1.001, ny).1;
            println!("w={w} q={q} tau={tau} ny={ny}: beta_local = {hi:.5}, arg/pi {:+.4}", z.im.atan2(z.re) / std::f64::consts::PI);
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("local") {
        // `local W Q TAU NY`: D2Q9 against D1Q3 leading rate over β, to find a crossing that is not k = 0.
        let a: Vec<String> = std::env::args().skip(2).collect();
        let (w, q, tau, ny): (usize, f64, f64, usize) = (a[0].parse().unwrap(), a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap());
        for var in ["NSIM_CLI_LAG_SLOPE", "NSIM_CLI_LAG_TOP", "NSIM_CLI_LAG_VISC"] {
            assert_eq!(std::env::var(var).as_deref(), Ok("0"), "set {var}=0");
        }
        println!("w={w} q={q} tau={tau} ny={ny}: beta, D2Q9 rate, D1Q3 rate");
        for i in 0..=20 {
            let b = 0.05 * i as f64;
            let (r, z) = non_uniform_rate(w, q, tau, b, ny);
            println!("{b:.2}, {:+.3e}, {:+.3e}, non-k0 {r:+.3e} at arg/pi {:+.4}, |z| {:.6}", d2q9_rate(w, q, tau, b, ny), leading(w, q, tau, b).0, z.im.atan2(z.re) / std::f64::consts::PI, z.abs());
        }
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("table") {
        return table();
    }
    if std::env::args().nth(1).as_deref() == Some("scan") {
        return scan(std::env::args().nth(2).map_or(64, |a| a.parse().unwrap()));
    }
    let widths: Vec<usize> = std::env::args().skip(1).map(|a| a.parse().unwrap()).collect();
    let widths = if widths.is_empty() { vec![24, 48, 96] } else { widths };
    println!("w, q, tau, beta_c exact, W2.3, error, C, |arg| / (pi c_s / H), rate at 0.99x, 1.01x");
    for &(w, q, tau, pred) in W23.iter().filter(|r| widths.contains(&r.0)) {
        let b = threshold(w, q, tau, 1.0, 1e-12, 1e-6).expect("no crossing below beta = 1");
        let (_, z) = leading(w, q, tau, b * 1.0001);
        let h = w as f64 - 1.0 + 2.0 * q;
        let fund = std::f64::consts::PI * CS2.sqrt() / h;
        let (lo, hi) = (leading(w, q, tau, 0.99 * b).0, leading(w, q, tau, 1.01 * b).0);
        println!(
            "{w}, {q}, {tau}, {b:.5e}, {pred:.5e}, {:+.2}%, {:.2}, {:.4}, {lo:+.3e}, {hi:+.3e}",
            100.0 * (pred / b - 1.0),
            b * (2.0 * q - 1.0) / (tau - 0.5),
            z.im.atan2(z.re).abs() / fund
        );
    }
}
