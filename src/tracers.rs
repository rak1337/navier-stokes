//! Lagrangian tracers: massless particles carried by the flow.
//!
//! * **Streaklines** release a particle from each seed on the inlet whenever the previous one
//!   has moved `spacing` cells away. Joined in release order they form the thin dye lines of a
//!   wind tunnel; where the flow stretches them apart the line breaks into dashes.
//! * **Trails** scatter particles over the whole domain and keep a short history of each, like
//!   long-exposure photos of seeding particles. They work for any flow, including closed boxes.
//!
//! Particles move with second-order Runge–Kutta on the bilinearly interpolated LBM velocity
//! (cells per step), and die on contact with a solid or when they leave the domain.

use crate::lbm::{Boundary, Lbm};
use crate::Real;
use rayon::prelude::*;
use std::collections::VecDeque;

#[derive(Clone, Copy, Debug)]
pub struct P {
    pub x: Real,
    pub y: Real,
    pub age: u32,
    pub alive: bool,
}

impl P {
    fn at(x: Real, y: Real) -> P {
        P { x, y, age: 0, alive: true }
    }
}

pub enum Kind {
    Streaks { seeds: Vec<[Real; 2]>, spacing: Real },
    Trails { points: usize, stride: u32, life: u32 },
}

pub struct Tracers {
    pub kind: Kind,
    /// Streaks: one line per seed, oldest particle first. Trails: one history per particle,
    /// newest position last.
    pub lines: Vec<VecDeque<P>>,
    /// Particles older than this (in steps) are dropped, so recirculation zones don't fill up.
    pub max_age: u32,
    /// Longest segment that is still drawn as part of a line, in cells.
    pub gap: Real,
    /// Trails: current head of each particle (moves every step; history records every `stride`).
    heads: Vec<P>,
    rng: u64,
}

/// Bilinear velocity at a point in cell coordinates (cell i spans [i, i+1)).
#[inline]
pub fn velocity_at(l: &Lbm, x: Real, y: Real) -> (Real, Real) {
    let gx = (x - 0.5).clamp(0.0, (l.nx - 1) as Real);
    let gy = (y - 0.5).clamp(0.0, (l.ny - 1) as Real);
    let x0 = (gx as usize).min(l.nx.saturating_sub(2));
    let y0 = (gy as usize).min(l.ny.saturating_sub(2));
    let tx = gx - x0 as Real;
    let ty = gy - y0 as Real;
    let k = y0 * l.nx + x0;
    let lerp = |f: &[Real]| {
        let a = f[k] + (f[k + 1] - f[k]) * tx;
        let b = f[k + l.nx] + (f[k + l.nx + 1] - f[k + l.nx]) * tx;
        a + (b - a) * ty
    };
    (lerp(&l.ux), lerp(&l.uy))
}

fn wrap(v: Real, n: usize, periodic: bool) -> Option<Real> {
    let n = n as Real;
    if periodic {
        Some(v.rem_euclid(n))
    } else if v < 0.0 || v >= n {
        None
    } else {
        Some(v)
    }
}

/// RK2 (midpoint) move of one particle by one step. Returns false when it dies; `wrapped`
/// is set when it crossed a periodic edge.
#[inline]
fn advect(l: &Lbm, p: &mut P, px: bool, py: bool, wrapped: &mut bool) -> bool {
    let (u1, v1) = velocity_at(l, p.x, p.y);
    let (u2, v2) = velocity_at(l, p.x + 0.5 * u1, p.y + 0.5 * v1);
    let (nx, ny) = (p.x + u2, p.y + v2);
    let (Some(wx), Some(wy)) = (wrap(nx, l.nx, px), wrap(ny, l.ny, py)) else {
        return false;
    };
    *wrapped = (wx - nx).abs() > 0.5 || (wy - ny).abs() > 0.5;
    p.x = wx;
    p.y = wy;
    p.age += 1;
    !l.is_solid((wx as usize).min(l.nx - 1), (wy as usize).min(l.ny - 1))
}

impl Tracers {
    /// Streaklines released from every inlet edge, one seed every `pitch` cells. Lines are
    /// pre-filled straight across the domain so the picture is full from the first frame.
    pub fn streaks(l: &Lbm, pitch: Real, spacing: Real) -> Option<Tracers> {
        let mut seeds = Vec::new();
        let (nx, ny) = (l.nx as Real, l.ny as Real);
        let line = |n: Real| {
            let count = (n / pitch).floor().max(1.0) as usize;
            let off = 0.5 * (n - (count - 1) as Real * pitch);
            (0..count).map(move |i| off + i as Real * pitch)
        };
        let inset = 1.0;
        if matches!(l.edges.top, Boundary::Inlet { .. }) {
            seeds.extend(line(nx).map(|x| [x, inset]));
        }
        if matches!(l.edges.bottom, Boundary::Inlet { .. }) {
            seeds.extend(line(nx).map(|x| [x, ny - inset]));
        }
        if matches!(l.edges.left, Boundary::Inlet { .. }) {
            seeds.extend(line(ny).map(|y| [inset, y]));
        }
        if matches!(l.edges.right, Boundary::Inlet { .. }) {
            seeds.extend(line(ny).map(|y| [nx - inset, y]));
        }
        if seeds.is_empty() {
            return None;
        }
        // Pre-fill: straight lines from each seed across the domain, in the inlet's direction.
        let lines = seeds
            .iter()
            .map(|&[sx, sy]| {
                let (dx, dy) = if sy <= inset {
                    (0.0, 1.0)
                } else if sy >= ny - inset {
                    (0.0, -1.0)
                } else if sx <= inset {
                    (1.0, 0.0)
                } else {
                    (-1.0, 0.0)
                };
                let span = if dx != 0.0 { nx } else { ny };
                let n = (span / spacing) as usize;
                // Oldest (farthest downstream) first.
                (0..n)
                    .rev()
                    .map(|i| {
                        let (x, y) = (sx + dx * i as Real * spacing, sy + dy * i as Real * spacing);
                        let mut p = P::at(x, y);
                        p.alive = !l.is_solid((x as usize).min(l.nx - 1), (y as usize).min(l.ny - 1));
                        p
                    })
                    .collect()
            })
            .collect();
        Some(Tracers {
            kind: Kind::Streaks { seeds, spacing },
            lines,
            max_age: u32::MAX,
            gap: 3.0 * spacing.max(1.0),
            heads: Vec::new(),
            rng: 1,
        })
    }

    /// `count` particles scattered over the fluid, each leaving a trail of `points` positions
    /// sampled every `stride` steps, respawned after `life` steps.
    pub fn trails(l: &Lbm, count: usize, points: usize, stride: u32, life: u32) -> Tracers {
        let mut t = Tracers {
            kind: Kind::Trails { points, stride: stride.max(1), life },
            lines: vec![VecDeque::with_capacity(points + 1); count],
            max_age: life,
            gap: 4.0 * stride as Real,
            heads: vec![P::at(0.0, 0.0); count],
            rng: 0x2545F4914F6CDD1D,
        };
        for i in 0..count {
            t.respawn(l, i);
            // Stagger lifetimes so particles don't all respawn at once.
            t.heads[i].age = (t.rand() * life as f64) as u32;
        }
        t
    }

    fn rand(&mut self) -> f64 {
        self.rng ^= self.rng << 13;
        self.rng ^= self.rng >> 7;
        self.rng ^= self.rng << 17;
        (self.rng >> 11) as f64 / (1u64 << 53) as f64
    }

    fn respawn(&mut self, l: &Lbm, i: usize) {
        for _ in 0..32 {
            let x = self.rand() as Real * l.nx as Real;
            let y = self.rand() as Real * l.ny as Real;
            if !l.is_solid((x as usize).min(l.nx - 1), (y as usize).min(l.ny - 1)) {
                self.heads[i] = P::at(x, y);
                self.lines[i].clear();
                self.lines[i].push_back(self.heads[i]);
                return;
            }
        }
    }

    pub fn particle_count(&self) -> usize {
        self.lines.iter().map(|l| l.len()).sum()
    }

    pub fn step(&mut self, l: &Lbm) {
        let (px, py) = (l.edges.periodic_x(), l.edges.periodic_y());
        match &self.kind {
            Kind::Streaks { seeds, spacing } => {
                let (seeds, spacing, max_age) = (seeds, *spacing, self.max_age);
                self.lines.par_iter_mut().zip(seeds.par_iter()).for_each(|(line, &[sx, sy])| {
                    let mut w = false;
                    for p in line.iter_mut().filter(|p| p.alive) {
                        p.alive = advect(l, p, px, py, &mut w) && !w;
                    }
                    while line.front().is_some_and(|p| !p.alive || p.age > max_age) {
                        line.pop_front();
                    }
                    let emit = match line.back() {
                        Some(b) if b.alive => (b.x - sx).powi(2) + (b.y - sy).powi(2) >= spacing * spacing,
                        _ => true,
                    };
                    if emit {
                        line.push_back(P::at(sx, sy));
                    }
                });
            }
            Kind::Trails { points, stride, life } => {
                let (points, stride, life) = (*points, *stride, *life);
                let dead: Vec<usize> = self
                    .heads
                    .par_iter_mut()
                    .zip(self.lines.par_iter_mut())
                    .enumerate()
                    .filter_map(|(i, (h, line))| {
                        let mut wrapped = false;
                        let ok = advect(l, h, px, py, &mut wrapped);
                        if !ok || h.age >= life {
                            return Some(i);
                        }
                        if wrapped {
                            line.clear();
                        }
                        if wrapped || h.age % stride == 0 {
                            line.push_back(*h);
                            while line.len() > points {
                                line.pop_front();
                            }
                        }
                        None
                    })
                    .collect();
                for i in dead {
                    self.respawn(l, i);
                }
            }
        }
    }

    /// Visit every drawable segment: `f(a, b, fade)` with fade in (0, 1], 1 at the newest end.
    pub fn segments(&self, mut f: impl FnMut(P, P, Real)) {
        let gap2 = self.gap * self.gap;
        let trails = matches!(self.kind, Kind::Trails { .. });
        for (i, line) in self.lines.iter().enumerate() {
            let n = line.len();
            let mut prev: Option<P> = None;
            let tail = if trails { Some(self.heads[i]) } else { None };
            for (j, &p) in line.iter().chain(tail.iter()).enumerate() {
                if let Some(a) = prev {
                    if a.alive && p.alive && (p.x - a.x).powi(2) + (p.y - a.y).powi(2) <= gap2 {
                        let fade = if trails { (j as Real / n.max(1) as Real).min(1.0) } else { 1.0 };
                        f(a, p, fade);
                    }
                }
                prev = Some(p);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lbm::Edges;

    #[test]
    fn streaks_follow_uniform_flow() {
        let mut l = Lbm::new(40, 80, 0.02, Edges::channel_down(0.05));
        l.init(|_, _| (1.0, 0.0, 0.05));
        let mut t = Tracers::streaks(&l, 4.0, 1.0).unwrap();
        let before: Vec<Real> = t.lines.iter().map(|ln| ln.front().unwrap().y).collect();
        for _ in 0..40 {
            t.step(&l);
        }
        // Uniform 0.05 cells/step downward: the oldest particle moved 2 cells (or left).
        let line = &t.lines[3];
        assert!(line.iter().all(|p| (p.x - t.lines[3][0].x).abs() < 1e-3), "stays on its column");
        assert!(line.len() > 70, "line stays populated: {}", line.len());
        assert!(before.iter().all(|&y| y > 70.0));
    }
}
