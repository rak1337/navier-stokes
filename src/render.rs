//! Field → RGB rendering.
//!
//! The default `dye` view follows the look of the reference clip: dye released at the inlet is
//! coloured by local speed relative to the free stream (steel = slower, ivory ≈ free stream,
//! gold = faster) over an obsidian background faintly tinted by vorticity.

use crate::diagnostics::vorticity;
use crate::sim::Sim;
use crate::Real;
use rayon::prelude::*;
use std::str::FromStr;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    Art,
    Dye,
    Vorticity,
    Speed,
    Pressure,
    Temperature,
}

impl Mode {
    pub const ALL: [Mode; 6] = [Mode::Art, Mode::Dye, Mode::Vorticity, Mode::Speed, Mode::Pressure, Mode::Temperature];

    pub fn name(self) -> &'static str {
        match self {
            Mode::Art => "art",
            Mode::Dye => "dye",
            Mode::Vorticity => "vorticity",
            Mode::Speed => "speed",
            Mode::Pressure => "pressure",
            Mode::Temperature => "temperature",
        }
    }
}

impl FromStr for Mode {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        Mode::ALL
            .into_iter()
            .find(|m| m.name() == s.to_ascii_lowercase())
            .ok_or_else(|| format!("unknown mode {s:?}; use art, dye, vorticity, speed, pressure or temperature"))
    }
}

type Rgb = [f32; 3];

// Obsidian & Gold.

const BG: Rgb = [0.043, 0.039, 0.035];
const STEEL: Rgb = [0.49, 0.53, 0.60];
const IVORY: Rgb = [0.94, 0.90, 0.82];
const GOLD: Rgb = [0.85, 0.64, 0.25];
const SOLID: Rgb = [0.80, 0.78, 0.74];

fn mix(a: Rgb, b: Rgb, t: f32) -> Rgb {
    let t = t.clamp(0.0, 1.0);
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
}

/// t ∈ [−1, 1]: steel ← ivory → gold.
fn diverging(t: f32) -> Rgb {
    if t < 0.0 {
        mix(IVORY, STEEL, -t)
    } else {
        mix(IVORY, GOLD, t)
    }
}

/// t ∈ [−1, 1]: steel ← dark → gold (for signed fields on a dark background).
fn diverging_dark(t: f32) -> Rgb {
    let a = t.abs().powf(0.75);
    if t < 0.0 {
        mix(BG, STEEL, a)
    } else {
        mix(BG, GOLD, a)
    }
}

fn ramp(stops: &[Rgb], t: f32) -> Rgb {
    let t = t.clamp(0.0, 1.0) * (stops.len() - 1) as f32;
    let i = (t.floor() as usize).min(stops.len() - 2);
    mix(stops[i], stops[i + 1], t - i as f32)
}

const SPEED: [Rgb; 5] = [BG, [0.12, 0.16, 0.22], STEEL, IVORY, GOLD];
/// Cold to hot: obsidian, slate, bronze, gold, ivory.
const HEAT: [Rgb; 5] = [
    [0.02, 0.02, 0.02],
    [0.12, 0.16, 0.24],
    [0.45, 0.27, 0.10],
    [0.85, 0.64, 0.25],
    [0.98, 0.95, 0.86],
];

/// Stateful renderer: keeps a smoothed vorticity scale so animations don't flicker.
pub struct Renderer {
    pub mode: Mode,
    pub scale: usize,
    w_scale: Option<f32>,
    /// State of the art view (fonts, header cache, smoothed scales).
    pub art: crate::art::Art,
}

impl Renderer {
    pub fn new(mode: Mode, scale: usize) -> Self {
        Renderer { mode, scale: scale.max(1), w_scale: None, art: crate::art::Art::new() }
    }

    /// Default pixel scale: about 1080 pixels across for the art view, 1 otherwise.
    pub fn auto_scale(mode: Mode, nx: usize) -> usize {
        if mode == Mode::Art {
            ((1080.0 / nx as f64).round() as usize).max(1)
        } else {
            1
        }
    }

    pub fn size(&self, sim: &Sim) -> (usize, usize) {
        if self.mode == Mode::Art {
            return self.art.size(sim, self.scale as f32);
        }
        (sim.lbm.nx * self.scale, sim.lbm.ny * self.scale)
    }

    /// Render to RGBA8 (opaque), `size()` pixels.
    pub fn render_rgba(&mut self, sim: &Sim) -> Vec<u8> {
        if self.mode == Mode::Art {
            return self.art.render(sim, self.scale as f32).take();
        }
        self.render(sim).chunks_exact(3).flat_map(|p| [p[0], p[1], p[2], 255]).collect()
    }

    fn vort_scale(&mut self, w: &[Real], solid: &[bool]) -> f32 {
        let mut s: Vec<f32> = w
            .iter()
            .zip(solid)
            .step_by(7)
            .filter(|(_, &sd)| !sd)
            .map(|(v, _)| v.abs() as f32)
            .collect();
        let new = if s.is_empty() {
            1e-3
        } else {
            let k = (s.len() as f32 * 0.985) as usize;
            let k = k.min(s.len() - 1);
            *s.select_nth_unstable_by(k, |a, b| a.total_cmp(b)).1
        }
        .max(1e-6);
        let v = match self.w_scale {
            Some(old) => 0.9 * old + 0.1 * new,
            None => new,
        };
        self.w_scale = Some(v);
        v
    }

    /// Render to tightly packed RGB8, `size()` pixels.
    pub fn render(&mut self, sim: &Sim) -> Vec<u8> {
        if self.mode == Mode::Art {
            return crate::art::to_rgb(&self.art.render(sim, self.scale as f32));
        }
        let l = &sim.lbm;
        let (nx, ny) = (l.nx, l.ny);
        let solid = l.solid();
        let u = sim.u_ref.max(1e-6);
        let mut mode = self.mode;
        if mode == Mode::Dye && sim.dye.is_none() {
            mode = Mode::Vorticity;
        }
        if mode == Mode::Temperature && sim.thermal.is_none() {
            mode = Mode::Speed;
        }
        let vort = matches!(mode, Mode::Dye | Mode::Vorticity).then(|| vorticity(l));
        let ws = vort.as_ref().map_or(1.0, |w| self.vort_scale(w, solid));
        let mean_rho = if mode == Mode::Pressure {
            l.rho.iter().map(|&r| r as f64).sum::<f64>() as f32 / l.rho.len() as f32
        } else {
            1.0
        };

        let colour = |k: usize| -> Rgb {
            if mode == Mode::Art {
                unreachable!()
            }
            if solid[k] {
                return SOLID;
            }
            let speed = ((l.ux[k] * l.ux[k] + l.uy[k] * l.uy[k]).sqrt() / u) as f32;
            match mode {
                Mode::Art => SOLID,
                Mode::Dye => {
                    let w = vort.as_ref().unwrap()[k] as f32 / ws;
                    let bg = mix(BG, diverging_dark(w.clamp(-1.0, 1.0)), 0.35);
                    let c = (sim.dye.as_ref().unwrap().c[k] as f32).clamp(0.0, 1.0);
                    let tint = diverging(((speed - 1.0) / 0.45).clamp(-1.0, 1.0));
                    mix(bg, tint, c.powf(0.8))
                }
                Mode::Vorticity => diverging_dark((vort.as_ref().unwrap()[k] as f32 / ws).clamp(-1.0, 1.0)),
                Mode::Speed => ramp(&SPEED, speed / 1.6),
                Mode::Pressure => {
                    let p = (l.rho[k] as f32 - mean_rho) / 3.0 / (0.5 * (u * u) as f32);
                    diverging(p.clamp(-1.0, 1.0))
                }
                Mode::Temperature => ramp(&HEAT, sim.thermal.as_ref().unwrap().field.c[k] as f32),
            }
        };

        let s = self.scale;
        let w = nx * s;
        let mut img = vec![0u8; w * ny * s * 3];
        img.par_chunks_mut(w * 3 * s).enumerate().for_each(|(y, block)| {
            let mut row = vec![0u8; w * 3];
            for x in 0..nx {
                let c = colour(y * nx + x);
                let px = [to8(c[0]), to8(c[1]), to8(c[2])];
                for dx in 0..s {
                    row[(x * s + dx) * 3..(x * s + dx) * 3 + 3].copy_from_slice(&px);
                }
            }
            for dy in 0..s {
                block[dy * w * 3..(dy + 1) * w * 3].copy_from_slice(&row);
            }
        });
        img
    }
}

fn to8(v: f32) -> u8 {
    (v.clamp(0.0, 1.0) * 255.0 + 0.5) as u8
}
