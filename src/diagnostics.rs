//! Derived fields and scalar measurements.

use crate::lbm::Lbm;
use crate::Real;
use rayon::prelude::*;

/// Vorticity ω = ∂u_y/∂x − ∂u_x/∂y by central differences (one-sided at edges, 0 in solids).
/// Sign convention follows the y-down grid.
pub fn vorticity(l: &Lbm) -> Vec<Real> {
    let (nx, ny) = (l.nx, l.ny);
    let px = l.edges.periodic_x();
    let py = l.edges.periodic_y();
    let solid = l.solid();
    let mut w = vec![0.0; nx * ny];
    w.par_chunks_mut(nx).enumerate().for_each(|(y, row)| {
        for (x, out) in row.iter_mut().enumerate() {
            let k = y * nx + x;
            if solid[k] {
                continue;
            }
            let (xl, xr, dx) = neighbours(x, nx, px);
            let (yu, yd, dy) = neighbours(y, ny, py);
            let duy_dx = (l.uy[y * nx + xr] - l.uy[y * nx + xl]) / dx;
            let dux_dy = (l.ux[yd * nx + x] - l.ux[yu * nx + x]) / dy;
            *out = duy_dx - dux_dy;
        }
    });
    w
}

fn neighbours(i: usize, n: usize, periodic: bool) -> (usize, usize, Real) {
    if periodic {
        ((i + n - 1) % n, (i + 1) % n, 2.0)
    } else if i == 0 {
        (0, 1, 1.0)
    } else if i == n - 1 {
        (n - 2, n - 1, 1.0)
    } else {
        (i - 1, i + 1, 2.0)
    }
}

/// Mean kinetic energy per fluid cell, ½⟨|u|²⟩.
pub fn kinetic_energy(l: &Lbm) -> f64 {
    let solid = l.solid();
    let (sum, n) = (0..l.ux.len())
        .into_par_iter()
        .filter(|&k| !solid[k])
        .map(|k| (0.5 * (l.ux[k] as f64).powi(2) + 0.5 * (l.uy[k] as f64).powi(2), 1usize))
        .reduce(|| (0.0, 0), |a, b| (a.0 + b.0, a.1 + b.1));
    if n == 0 {
        0.0
    } else {
        sum / n as f64
    }
}

/// Mean squared velocity deviation from `u_ref · dir` over a rectangle `[x0, y0, x1, y1)`.
/// A cheap measure of wake unsteadiness.
pub fn region_fluctuation(l: &Lbm, r: [usize; 4], u_ref: Real, dir: [Real; 2]) -> f64 {
    let mut s = 0.0f64;
    let mut n = 0usize;
    for y in r[1]..r[3].min(l.ny) {
        for x in r[0]..r[2].min(l.nx) {
            let k = l.idx(x, y);
            if l.solid()[k] {
                continue;
            }
            let du = l.ux[k] - u_ref * dir[0];
            let dv = l.uy[k] - u_ref * dir[1];
            s += (du * du + dv * dv) as f64;
            n += 1;
        }
    }
    if n == 0 {
        0.0
    } else {
        s / n as f64
    }
}

/// Dominant frequency of a signal in cycles per sample, from upward mean crossings.
/// Returns `None` when fewer than three crossings exist.
pub fn crossing_frequency(sig: &[f64]) -> Option<f64> {
    if sig.len() < 8 {
        return None;
    }
    let mean = sig.iter().sum::<f64>() / sig.len() as f64;
    let sd = (sig.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / sig.len() as f64).sqrt();
    if sd < 1e-12 {
        return None;
    }
    let th = 0.1 * sd;
    let mut armed = false;
    let mut crossings = Vec::new();
    for (i, &v) in sig.iter().enumerate() {
        let d = v - mean;
        if d < -th {
            armed = true;
        } else if armed && d > 0.0 {
            crossings.push(i);
            armed = false;
        }
    }
    if crossings.len() < 3 {
        return None;
    }
    let span = (crossings[crossings.len() - 1] - crossings[0]) as f64;
    Some((crossings.len() - 1) as f64 / span)
}

/// Frequency of the strongest spectral peak, in cycles per sample. The signal is block-averaged
/// down to at most 4096 points, Hann-windowed, and scanned with a direct DFT; the peak is refined
/// by parabolic interpolation. Unlike counting crossings this survives broadband turbulence.
pub fn dominant_frequency(sig: &[f64]) -> Option<f64> {
    let n = sig.len();
    if n < 32 {
        return None;
    }
    let dec = n.div_ceil(4096);
    let x: Vec<f64> = sig.chunks_exact(dec).map(|c| c.iter().sum::<f64>() / dec as f64).collect();
    let m = x.len();
    let mean = x.iter().sum::<f64>() / m as f64;
    let w: Vec<f64> = x
        .iter()
        .enumerate()
        .map(|(i, v)| (v - mean) * (0.5 - 0.5 * (2.0 * std::f64::consts::PI * i as f64 / (m - 1) as f64).cos()))
        .collect();
    // Skip the lowest bins: fewer than 3 cycles in the record is drift, not shedding.
    let power: Vec<f64> = (0..m / 2)
        .map(|k| {
            if k < 3 {
                return 0.0;
            }
            let (mut re, mut im) = (0.0, 0.0);
            let dphi = 2.0 * std::f64::consts::PI * k as f64 / m as f64;
            for (i, v) in w.iter().enumerate() {
                let ph = dphi * i as f64;
                re += v * ph.cos();
                im -= v * ph.sin();
            }
            re * re + im * im
        })
        .collect();
    let (k, &pk) = power.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1))?;
    if pk <= 0.0 {
        return None;
    }
    let mut kf = k as f64;
    if k > 0 && k + 1 < power.len() {
        let (a, b, c) = (power[k - 1], pk, power[k + 1]);
        let den = a - 2.0 * b + c;
        if den.abs() > 0.0 {
            kf += 0.5 * (a - c) / den;
        }
    }
    Some(kf / m as f64 / dec as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dominant_frequency_of_a_noisy_sine() {
        let mut seed = 1u64;
        let s: Vec<f64> = (0..20_000)
            .map(|i| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let noise = (seed >> 33) as f64 / (1u64 << 31) as f64 - 0.5;
                (i as f64 * 0.01).sin() + 2.0 * noise
            })
            .collect();
        let f = dominant_frequency(&s).unwrap();
        let exact = 0.01 / (2.0 * std::f64::consts::PI);
        assert!((f / exact - 1.0).abs() < 0.03, "{f} vs {exact}");
    }

    #[test]
    fn crossing_frequency_of_a_sine() {
        let s: Vec<f64> = (0..2000).map(|i| (i as f64 * 0.05).sin()).collect();
        let f = crossing_frequency(&s).unwrap();
        let exact = 0.05 / std::f64::consts::TAU;
        assert!((f - exact).abs() / exact < 0.01);
    }
}
