//! Sonification of a run, in the spirit of the reference clip:
//!
//! * **wind** — filtered noise whose loudness and brightness follow the kinetic energy of the
//!   velocity fluctuations in the wake;
//! * **ticks** — a short percussive click each time the cross-flow velocity at the wake probe
//!   swings through its mean, i.e. once per shed vortex pair.
//!
//! The run is stretched to `seconds` of audio so it lines up with the rendered video.

use crate::sim::Sample;

pub fn sonify(history: &[Sample], seconds: f64, rate: u32) -> Vec<f32> {
    let n = (seconds * rate as f64).max(1.0) as usize;
    let mut out = vec![0.0f32; n];
    if history.len() < 4 {
        return out;
    }
    let len = history.len();

    // Wake energy envelope, normalised by its 99th percentile and smoothed.
    let mut e: Vec<f64> = history.iter().map(|s| s.wake.sqrt()).collect();
    let mut sorted = e.clone();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let top = sorted[(sorted.len() as f64 * 0.99) as usize].max(1e-12);
    let mut acc = 0.0;
    for v in e.iter_mut() {
        acc += 0.02 * ((*v / top).min(1.5) - acc);
        *v = acc;
    }

    // Wind: white noise through a one-pole low-pass whose cutoff rises with energy.
    let mut rng = 0x9E3779B97F4A7C15u64;
    let mut lp = 0.0f64;
    let mut lp2 = 0.0f64;
    for (i, o) in out.iter_mut().enumerate() {
        let pos = i as f64 / n as f64 * (len - 1) as f64;
        let k = pos as usize;
        let t = pos - k as f64;
        let env = e[k] * (1.0 - t) + e[(k + 1).min(len - 1)] * t;
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        let white = (rng >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0;
        let a = 0.02 + 0.18 * env.min(1.0);
        lp += a * (white - lp);
        lp2 += a * (lp - lp2);
        *o = (3.0 * lp2 * (0.15 + 1.6 * env)) as f32;
    }

    // Ticks at upward crossings of the detrended probe signal.
    let probe: Vec<f64> = history.iter().map(|s| s.probe).collect();
    let win = (len / 40).clamp(20, 2000);
    let mut detr = vec![0.0; len];
    let mut sum = 0.0;
    for i in 0..len {
        sum += probe[i];
        if i >= win {
            sum -= probe[i - win];
        }
        detr[i] = probe[i] - sum / (i.min(win - 1) + 1) as f64;
    }
    let sd = (detr.iter().map(|v| v * v).sum::<f64>() / len as f64).sqrt();
    if sd > 1e-12 {
        let th = 0.25 * sd;
        let mut armed = false;
        for i in 0..len {
            if detr[i] < -th {
                armed = true;
            } else if armed && detr[i] > th {
                armed = false;
                let at = (i as f64 / len as f64 * n as f64) as usize;
                click(&mut out, at, rate, (0.35 + 0.4 * e[i].min(1.0)) as f32);
            }
        }
    }

    let peak = out.iter().fold(0.0f32, |m, v| m.max(v.abs())).max(1e-9);
    for v in out.iter_mut() {
        *v *= 0.89 / peak;
    }
    out
}

fn click(out: &mut [f32], at: usize, rate: u32, amp: f32) {
    let len = (0.06 * rate as f64) as usize;
    for j in 0..len {
        let Some(o) = out.get_mut(at + j) else { break };
        let t = j as f32 / rate as f32;
        let tick = (std::f32::consts::TAU * 1250.0 * t).sin() * (-t / 0.004).exp();
        let thump = (std::f32::consts::TAU * 150.0 * t).sin() * (-t / 0.02).exp();
        *o += amp * (0.6 * tick + 0.5 * thump);
    }
}
