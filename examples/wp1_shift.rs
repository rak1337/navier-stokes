//! WP1: first- and second-order shifts of the double λ = −1 of plain CLI on the annulus,
//! tested against dense spectra. See paper/predictions.md (WP1).
//! cargo run --release --no-default-features --features f64 --target-dir target/f64 --example wp1_shift -- 16 0.8 0.5
use navier_stokes::linalg::{eigenvalues, C64};
use navier_stokes::mms::{R1, R2};
use navier_stokes::perturb::*;
use navier_stokes::spectrum::jacobian;

fn sorted(mut e: Vec<C64>) -> Vec<C64> {
    e.sort_by(|a, b| b.abs().partial_cmp(&a.abs()).unwrap().then(a.im.partial_cmp(&b.im).unwrap()));
    e
}

/// The eigenvalues with |arg| > 0.9π and |λ| > 0.999, largest first.
fn branch(e: &[C64]) -> Vec<C64> {
    e.iter().copied().filter(|z| z.arg().abs() > 0.9 * std::f64::consts::PI && z.abs() > 0.999).collect()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let n: usize = args.get(1).map_or(16, |s| s.parse().unwrap());
    let tau: f64 = args.get(2).map_or(0.8, |s| s.parse().unwrap());
    let a: f64 = args.get(3).map_or(0.5, |s| s.parse().unwrap());
    let t0 = std::time::Instant::now();
    let res = [0.0, a, -a, 2.0 * a, -2.0 * a];
    let bases: Vec<Base> = res.iter().map(|&re| annulus_cli(n, tau, re)).collect();
    for b in &bases {
        println!("base re={:+} u_max={:+.6} residual={:.1e}", b.re, b.u_max, b.residual);
    }
    let js: Vec<(Vec<f64>, usize)> = bases.iter().map(|b| jacobian(&b.lbm)).collect();
    let dim = js[0].1;
    assert!(js.iter().all(|j| j.1 == dim));
    let u_per_re = bases[1].u_max / a;
    println!("unknowns={dim} u_max per unit Re={u_per_re:.6e}  ({:.0}s)", t0.elapsed().as_secs_f64());

    // W1.1: the spectrum is even in s.
    let ep = sorted(eigenvalues(&js[1].0, dim));
    let em = sorted(eigenvalues(&js[2].0, dim));
    // Match each eigenvalue at +a to the nearest at −a (sorting by modulus is ambiguous for ties).
    let worst = ep.iter().map(|p| em.iter().map(|q| (*p - *q).abs()).fold(f64::INFINITY, f64::min)).fold(0.0, f64::max);
    println!("W1.1 max |λ(+a) − λ(−a)| over sorted spectra = {worst:.2e}");
    let bp: Vec<String> = branch(&ep).iter().map(|z| format!("{:.12}@{:+.3e}", z.abs(), std::f64::consts::PI - z.arg().abs())).collect();
    let bm: Vec<String> = branch(&em).iter().map(|z| format!("{:.12}@{:+.3e}", z.abs(), std::f64::consts::PI - z.arg().abs())).collect();
    println!("  branch at +a: {}\n  branch at -a: {}", bp.join(" "), bm.join(" "));

    // Eigenspace of −1 and the expansion.
    let space = eigenspace(&js[0].0, dim, -1.0, 1e-8);
    println!("eigenspace m={} gram_min_pivot={:.3e}", space.right.len(), space.gram_min_pivot);
    let (j1, j2) = expansion([&js[0].0, &js[1].0, &js[2].0, &js[3].0, &js[4].0], a);
    let sh = shift(&js[0].0, &j1, &j2, dim, &space);
    let m = sh.m;
    let fmt = |v: &[f64]| v.iter().map(|x| format!("{x:+.6e}")).collect::<Vec<_>>().join(" ");
    println!("M1 (per Re) = [{}]", fmt(&sh.m1));
    println!("M2 (per Re^2) = [{}]", fmt(&sh.m2));
    println!("M2 direct LᵀJ₂R = [{}]", fmt(&sh.m2_direct));
    let e1 = eigenvalues(&sh.m1, m);
    let n1 = sh.m1.iter().fold(0.0f64, |s, x| s.max(x.abs()));
    println!("W1.2 eig(M1) = {:?}  max|M1 entry| = {n1:.3e}", e1);
    let e2 = eigenvalues(&sh.m2, m);
    println!("eig(M2) = {:?}  (per u²: divide by {:.4e})", e2, u_per_re * u_per_re);

    // W1.3: prediction against dense spectra at Re = 0.5, 1, 2, 4.
    let dense_rate = |re: f64| -> Vec<C64> {
        if (re - a).abs() < 1e-12 {
            return branch(&ep);
        }
        if (re - 2.0 * a).abs() < 1e-12 {
            return branch(&sorted(eigenvalues(&js[3].0, dim)));
        }
        let b = annulus_cli(n, tau, re);
        let (j, d) = jacobian(&b.lbm);
        branch(&sorted(eigenvalues(&j, d)))
    };
    println!("W1.3 re, predicted (|λ|, π−|arg|) x2, dense branch");
    for re in [0.5, 1.0, 2.0, 4.0] {
        let p = predicted(&space, &sh, re);
        let d = dense_rate(re);
        let ps: Vec<String> = p.iter().map(|z| format!("rate {:.5e} off {:.3e}", z.abs().ln(), std::f64::consts::PI - z.arg().abs())).collect();
        let ds: Vec<String> = d.iter().take(3).map(|z| format!("rate {:.5e} off {:.3e}", z.abs().ln(), std::f64::consts::PI - z.arg().abs())).collect();
        println!("  Re {re}: predicted [{}]  dense [{}]", ps.join(", "), ds.join(", "));
    }

    // W1.4: where the two rest modes live. Population part of each right vector, by cell.
    let nf = n as f64;
    let (c, r1, r2) = (0.5 * nf, R1 * nf, R2 * nf);
    let mut cells = Vec::new();
    for y in 0..n {
        for x in 0..n {
            let r = ((x as f64 + 0.5 - c).powi(2) + (y as f64 + 0.5 - c).powi(2)).sqrt();
            if !(r < r1 || r > r2) {
                cells.push(r);
            }
        }
    }
    let npop = 9 * cells.len();
    let region = |k: usize| -> usize {
        let r = cells[k / 9];
        if r - r1 < 2.0 {
            0
        } else if r2 - r < 2.0 {
            1
        } else {
            2
        }
    };
    // Gram matrices per region over the 2-dim space.
    let mut g = vec![vec![0.0; m * m]; 3];
    for i in 0..m {
        for k in 0..m {
            for t in 0..npop {
                g[region(t)][i * m + k] += space.right[i][t] * space.right[k][t];
            }
        }
    }
    let hist: f64 = space.right.iter().map(|v| v[npop..].iter().map(|x| x * x).sum::<f64>()).sum();
    println!("W1.4 history-slot weight in R = {hist:.3e}; regions inner/outer/bulk Gram:");
    for (name, gi) in ["inner", "outer", "bulk"].iter().zip(&g) {
        println!("  {name}: [{}]", fmt(gi));
    }
    if m == 2 {
        // Extremes of the inner fraction xᵀG_in x / xᵀG_tot x over the 2-dim space.
        let tot: Vec<f64> = (0..4).map(|e| g[0][e] + g[1][e] + g[2][e]).collect();
        let frac = |gi: &[f64], th: f64| {
            let v = [th.cos(), th.sin()];
            let q = |gm: &[f64]| (0..2).map(|i| (0..2).map(|k| v[i] * gm[i * 2 + k] * v[k]).sum::<f64>()).sum::<f64>();
            q(gi) / q(&tot)
        };
        let (mut best, mut bt) = (0.0, 0.0);
        for s in 0..20000 {
            let th = s as f64 * std::f64::consts::PI / 20000.0;
            let f = frac(&g[0], th);
            if f > best {
                best = f;
                bt = th;
            }
        }
        let bo = (0..20000).map(|s| frac(&g[1], s as f64 * std::f64::consts::PI / 20000.0)).fold(0.0, f64::max);
        println!(
            "  max inner fraction {best:.4} (its outer {:.4}); max outer fraction {bo:.4}",
            frac(&g[1], bt)
        );
    }
    // What the two rest modes are: per-cell moments of each right vector, times (−1)^(x+y).
    {
        use navier_stokes::lattice::{CX, CY};
        let mut xy = Vec::new();
        for y in 0..n {
            for x in 0..n {
                let r = ((x as f64 + 0.5 - c).powi(2) + (y as f64 + 0.5 - c).powi(2)).sqrt();
                if !(r < r1 || r > r2) {
                    xy.push((x, y));
                }
            }
        }
        for (v, rv) in space.right.iter().enumerate() {
            let mut acc = [[0.0f64; 2]; 3];
            for (k, &(x, y)) in xy.iter().enumerate() {
                let sg = if (x + y) % 2 == 0 { 1.0 } else { -1.0 };
                let (sx, sy) = (if x % 2 == 0 { 1.0 } else { -1.0 }, if y % 2 == 0 { 1.0 } else { -1.0 });
                let f = &rv[9 * k..9 * k + 9];
                let rho: f64 = f.iter().sum();
                let jx: f64 = (0..9).map(|i| CX[i] as f64 * f[i]).sum();
                let jy: f64 = (0..9).map(|i| CY[i] as f64 * f[i]).sum();
                for (a, m) in acc.iter_mut().zip([sg * rho, sx * jx, sy * jy]) {
                    a[0] += m;
                    a[1] += m * m;
                }
            }
            let cnt = xy.len() as f64;
            println!(
                "  mode {v}: mean / rms of (-1)^(x+y) rho, (-1)^x jx, (-1)^y jy: {:+.3e}/{:.3e}, jx {:+.3e}/{:.3e}, jy {:+.3e}/{:.3e}",
                acc[0][0] / cnt, (acc[0][1] / cnt).sqrt(), acc[1][0] / cnt, (acc[1][1] / cnt).sqrt(), acc[2][0] / cnt, (acc[2][1] / cnt).sqrt()
            );
        }
        // Where M₂'s growing eigenvalue comes from: rows set by a wall link (population i at a
        // fluid cell whose upstream neighbour x − c_i is solid), other rows of wall cells, bulk.
        let solid = bases[0].lbm.solid().to_vec();
        let is_solid = |x: i64, y: i64| solid[(y.rem_euclid(n as i64) as usize) * n + x.rem_euclid(n as i64) as usize];
        let mut kind = vec![2usize; npop];
        for (k, &(x, y)) in xy.iter().enumerate() {
            let wall_cell = (1..9).any(|i| is_solid(x as i64 - CX[i] as i64, y as i64 - CY[i] as i64));
            for i in 0..9 {
                kind[9 * k + i] = if i > 0 && is_solid(x as i64 - CX[i] as i64, y as i64 - CY[i] as i64) {
                    0
                } else if wall_cell {
                    1
                } else {
                    2
                };
            }
        }
        for which in 0..2 {
            let (mu, rows) = split_by_row(&space, &sh, &j1, dim, which);
            let mut part = [C64::default(); 4];
            for (t, z) in rows.iter().enumerate() {
                let kk = if t < npop { kind[t] } else { 3 };
                part[kk] = part[kk] + *z;
            }
            let tot = part.iter().fold(C64::default(), |a, b| a + *b);
            println!(
                "  M2 eigenvalue {which}: {:+.6e}{:+.6e}i (rows sum {:+.6e}{:+.6e}i); real part from wall-link rows {:+.4e}, other wall-cell rows {:+.4e}, bulk {:+.4e}, history {:+.4e}",
                mu.re, mu.im, tot.re, tot.im, part[0].re, part[1].re, part[2].re, part[3].re
            );
        }
    }
    println!("done in {:.0}s", t0.elapsed().as_secs_f64());
}
