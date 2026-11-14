# Verification

This page records the evidence that the solver computes what [theory.md](theory.md) says it does.
For each case it gives the setup, the reference, the metric, the result and the command that
reproduces it.

Two kinds of evidence are kept apart, following Roache (1998):

* **Verification of the code** compares against exact solutions and checks that the error
  falls at the expected rate as the grid is refined (Taylor–Green, the channels).
* **Benchmark comparison** compares against trusted reference numbers for a harder flow
  (the lid-driven cavity, Schäfer–Turek).

All results are from the CPU solver in 32-bit floats unless a table says otherwise. Run times
are from one Apple-silicon laptop and are only a guide.

## 1. Checks in `nsim validate`

`nsim validate` runs the fast checks in a few seconds; `cargo test --release` runs them too.
`nsim validate --full` adds the slow ones. Each limit was set from what the scheme should reach
at that resolution. When a check fails, the cause is found and fixed; the limit is not raised.

| Case | Metric | Result | Limit |
| --- | --- | --- | --- |
| Poiseuille channel, 32 cells | relative L2 error | 2.9e-4 | 1e-2 |
| Forced channel, τ = 0.55, 20 cells | relative L2 error | 3.6e-3 | 1e-2 |
| Taylor–Green vortex, 64² | \|E/E_exact − 1\| | 1.3e-3 | 1e-2 |
| Lid-driven cavity Re 100, 64² | max \|u/U − Ghia\| | 5.9e-3 | 2e-2 |
| Lid-driven cavity Re 1000, 160² (`--full`) | max \|u/U − Ghia\| | 9.6e-3 | 4e-2 |
| Cylinder wake Re 100, D = 20 (`--full`) | \|St − 0.175\| | 1.8e-3 | 2e-2 |
| Schäfer–Turek 2D-1 drag, D = 20 (`--full`) | \|C_d/ref − 1\| | 8.8e-3 | 1.5e-2 |
| Schäfer–Turek 2D-1 pressure drop, D = 20 (`--full`) | \|Δp/ref − 1\| | 8.3e-3 | 1.5e-2 |
| Schäfer–Turek 2D-2 peak drag, D = 20 (`--full`) | \|C_d,max/ref − 1\| | 2.7e-2 | 4e-2 |
| Schäfer–Turek 2D-2 peak lift, D = 20 (`--full`) | \|C_l,max/ref − 1\| | 1.5e-2 | 3e-2 |
| Schäfer–Turek 2D-2 Strouhal, D = 20 (`--full`) | \|St − ref\| | 6.5e-4 | 5e-3 |

The Schäfer–Turek limits are 1.5–2 times the error measured at D = 20, except the Strouhal
limit, which is the half-width of the published band. `nsim validate --full` takes about five
minutes.

## 2. Convergence on an exact solution: Taylor–Green vortex

**Setup.** A periodic N × N box holds one period of the decaying vortex array
u = −u₀ e^(−2νk²t) cos kx sin ky, v = u₀ e^(−2νk²t) sin kx cos ky, with k = 2π/N. The initial
state is the equilibrium at the exact velocity and pressure. Each run lasts until the velocity has
halved. τ = 0.6 is fixed and u₀ = 0.08·16/N (diffusive scaling, see
[theory.md §7](theory.md#7-lattice-units-scaling-and-the-error-budget)), so Mach number and cell
size fall together.

**Metric.** The relative L2 norm of the velocity error over the whole field, against the exact
solution at the final time. The observed order between grids N and 2N is p = log₂(e_N / e_2N).

| N | u₀ | steps | L2 error (f32) | order | L2 error (f64) | order |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.0800 | 67 | 2.215e-2 | – | 2.215e-2 | – |
| 32 | 0.0400 | 270 | 5.485e-3 | 2.01 | 5.485e-3 | 2.01 |
| 64 | 0.0200 | 1 079 | 1.373e-3 | 2.00 | 1.375e-3 | 2.00 |
| 128 | 0.0100 | 4 315 | 3.160e-4 | 2.12 | 3.417e-4 | 2.01 |
| 256 | 0.0050 | 17 260 | 5.707e-4 | (floor) | 8.541e-5 | 2.00 |

**Reading.** The scheme is second order, as the Chapman–Enskog analysis predicts. In 32-bit
floats the error stops falling near 3·10⁻⁴: at N = 256 each step changes the populations by
less than the round-off of a 32-bit number, and those errors build up over 17 000 steps. In
64-bit floats the order stays at 2.00 to the finest grid. The 32-bit build is therefore fine for
errors down to about 10⁻³, which covers every scenario in the program; the 64-bit build is for
convergence studies.

```bash
nsim study taylor-green -o out/study-tg
cargo run --release --no-default-features --features f64 -- study taylor-green -o out/study-tg64
```

## 3. Forced channel at several relaxation times

**Setup.** A channel 20 cells wide, periodic along x, with halfway bounce-back walls, driven by a
uniform body force (Guo forcing) sized for a peak speed of 0.05. Steady state is the parabola
u(y) = F/(2ν)·y(H − y).

**Metric.** Relative L2 error of the profile against the parabola.

**What it found.** Before this check existed, the regularized collision rebuilt the
non-equilibrium part of the populations from the second moment alone, which dropped the
first-moment flux that the Guo force term adds. Every step then lost part of the force: the
momentum gained per step was (3 − ω)/2·F instead of F, with ω = 1/τ. At τ = 1 that factor is 1,
so the error was invisible in the default Poiseuille check (τ near 1). At τ = 0.55 the channel
carried 41% too little flow. The reconstruction now keeps the flux −F/2
([theory.md §4.1](theory.md#41-regularized-bgk)). The GPU kernel carried the same bug, so the
studio's buoyancy-driven flows were affected too; it has the same fix, and `tests/gpu.rs`
checks it step for step against the CPU solver.

| τ | (3 − ω)/2 | flow lost before the fix | regularized, now | plain BGK |
| ---: | ---: | ---: | ---: | ---: |
| 0.55 | 0.59 | 41% | < 1% | < 1% |
| 0.65 | 0.73 | 27% | < 1% | < 1% |
| 0.80 | 0.88 | 13% | < 1% | < 1% |
| 1.00 | 1.00 | 0% | < 1% | < 1% |

The "before" columns follow from the (3 − ω)/2 factor; the last two are the test
`forced_channel_is_independent_of_tau` in `tests/validation.rs`, which runs all eight
combinations and requires an L2 error below 0.01. At τ = 1.4 plain BGK misses that limit
because halfway bounce-back slips there, a known property of the scheme rather than a bug, so
the test stops at τ = 1.

```bash
cargo test --release forced_channel
```

## 4. Benchmark: Schäfer–Turek cylinder in a channel

**Setup** (Schäfer & Turek 1996). A cylinder of diameter D sits in a channel of height
H = 4.1 D and length L = 22 D, with its centre 2 D from the inlet and 2 D from the lower wall,
so it is 0.05 D off the centre line. The inflow is a parabola of mean speed Ū, the walls are
no-slip, and the outlet holds the pressure. The Reynolds number is Re = ŪD/ν.

* **2D-1:** Re = 20. The flow is steady. Reported: drag and lift coefficients
  C_d = 2F_x/(ρŪ²D), C_l = 2F_y/(ρŪ²D), and the pressure drop Δp between the front and back
  of the cylinder, scaled to the benchmark's units.
* **2D-2:** Re = 100. Vortices shed periodically. Reported: the maximum C_d and C_l over a
  period, and the Strouhal number St = fD/Ū.

The lattice setup is in `src/benchmark.rs`. The cylinder walls use either the cell staircase
("staircase") or interpolated bounce-back ("Bouzidi"). Forces come from momentum exchange.

**Reference values.** For 2D-1, the high-accuracy values computed by the benchmark's authors'
group with higher-order finite elements (Nabh 1998), which lie inside the 1996 bands:
C_d = 5.57954 (band 5.57–5.59), C_l = 0.010619 (0.0104–0.0110), Δp = 0.11752 (0.1172–0.1176). For 2D-2, the centre of the bands given by
Schäfer & Turek: C_d,max = 3.22–3.24, C_l,max = 0.99–1.01, St = 0.295–0.305.

### 4.1 Things that had to be right first

Three problems appeared in the first benchmark runs. Each is now fixed and each is a useful lesson
for anyone writing a lattice Boltzmann code.

1. **Surface pressure.** Δp needs the pressure exactly on the cylinder surface. The first version
   interpolated bilinearly between the four nearest cells, which mixed in solid cells and came
   out 49% low. The pressure is now extrapolated to the surface from the three nearest fluid
   cells along the x axis (a quadratic fit), after linear interpolation in y.
2. **The inlet profile.** The parabola is sampled at the ghost node each incoming population
   comes from, not at the first fluid cell, so the inflow matches the benchmark's profile at the
   true boundary.
3. **An acoustic mode.** The channel between the inlet and the pressure outlet rings like an
   organ pipe at period 4√3·nx steps. A start-up ramp shorter than that period excited the mode,
   and the ringing added to the instantaneous forces, so the 2D-2 C_d,max came out about 5%
   high. The ramp now lasts three periods, and the averaging window starts after it. See
   [theory.md §5.4](theory.md#54-inflow-and-outflow).

### 4.2 Re = 20 (2D-1), grid convergence

Diffusive scaling, τ = 0.59 (Ū = 0.06·10/D), converged until the relative change in drag over
one convective time is below 10⁻⁷.

| walls | D | grid | Ū | C_d | error | C_l | error | Δp | error |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| staircase | 10 | 220×41 | 0.060 | 5.9795 | +7.17% | 0.01807 | +70% | 0.12290 | +4.58% |
| staircase | 20 | 440×82 | 0.030 | 5.7119 | +2.37% | 0.01322 | +25% | 0.11753 | +0.01% |
| staircase | 40 | 880×164 | 0.015 | 5.6390 | +1.07% | 0.01282 | +21% | 0.11718 | −0.29% |
| Bouzidi | 10 | 220×41 | 0.060 | 5.8328 | +4.54% | 0.01422 | +34% | 0.12277 | +4.46% |
| Bouzidi | 20 | 440×82 | 0.030 | 5.6285 | +0.88% | 0.01179 | +11% | 0.11850 | +0.83% |
| Bouzidi | 40 | 880×164 | 0.015 | 5.5854 | +0.10% | 0.01151 | +8.4% | 0.11757 | +0.04% |

Errors are against the reference values above. The next table uses only the three grids, not the
reference: the observed order p from the ratio of successive differences, the Richardson estimate
of the grid-converged value, and the grid convergence index (GCI, Roache 1994) of the finest grid
with safety factor 1.25.

| walls | quantity | p | Richardson estimate | vs reference | GCI (D = 40) |
| --- | --- | ---: | ---: | ---: | ---: |
| Bouzidi | C_d | 2.24 | 5.5738 | −0.10% | 0.26% |
| Bouzidi | Δp | 2.21 | 0.11732 | −0.17% | 0.27% |
| Bouzidi | C_l | 3.16 | 0.01148 | +8.1% | 0.37% |
| staircase | C_d | 1.88 | 5.6118 | +0.58% | 0.60% |

**Reading.**

* With interpolated walls, drag and pressure drop converge at second order (p ≈ 2.2), and the
  reference lies within about one GCI of the finest grid. This is the main result: the solver
  converges to the right answer at the rate its theory predicts.
* With staircase walls, the drag converges more slowly and towards a value 0.6% too high: the
  staircase changes the body's shape, and refining does not fully remove that. The staircase Δp
  is close to the reference at D = 20 and 40 only because two errors happen to cancel; its
  differences change sign between grids, so no order can be read from it.
* **Lift does not converge to the reference.** With Bouzidi walls it settles fast, but to
  0.0115, 8% above the reference 0.01062. The lift here is tiny (0.2% of the drag) and comes
  from the cylinder sitting 0.05 D off the channel centre, so it is very sensitive to any
  asymmetry in the setup: the exact vertical position of the walls and the cylinder relative to
  the cells, the inlet profile near the walls, and the τ-dependent wall slip (at τ = 0.65 the
  D = 40 lift is 0.01122, so it falls with τ). This is the main open item for 2D-1, and a claim
  about lift should wait until it is explained.
* The Bouzidi runs and the D = 10 staircase run are steady to a relative change in C_d below
  10⁻⁷ per convective time. The staircase runs at D = 20 and 40 reached the cap of 400
  convective times with C_d still changing by 2·10⁻⁵ and 3·10⁻⁴: the staircase surface makes
  the momentum-exchange force flicker slightly. Those changes are far smaller than the errors
  in the table.

```bash
nsim study cylinder --d 10,20,40 --walls both -o out/study-cyl
```

### 4.3 The effect of τ at a fixed grid

At D = 20 with Bouzidi walls, changing the lattice velocity changes τ (Re is fixed), and the
drag error follows τ, not the Mach number:

| Ū | τ | C_d | error |
| ---: | ---: | ---: | ---: |
| 0.025 | 0.575 | 5.6163 | +0.66% |
| 0.030 | 0.590 | 5.6285 | +0.88% |
| 0.050 | 0.650 | 5.7012 | +2.18% |
| 0.0666 | 0.700 | 5.7931 | +3.83% |

The error grows faster than linearly in τ − ½, close to (τ − ½)². An earlier run, before the
inlet fix of §4.1, gave the same drag with plain BGK and with the regularized collision to
0.01%, so the collision model is not the cause. The cause is the walls: with a single
relaxation time, the effective position of a bounce-back-type wall moves with τ, which makes the
coefficient of the O(Δx²) error depend on τ. At fixed τ that error still falls at second order
(§4.2). A two-relaxation-time collision with Λ = 3/16 would make the wall position independent
of τ; it is on the roadmap. Until then, a good accuracy-per-cost choice for this benchmark is
τ ≈ 0.55–0.6.

```bash
nsim study cylinder --d 20 --walls bouzidi --u 0.025 -o out/tau-0575
```

### 4.4 Re = 100 (2D-2)

Ū = 0.06·20/D, τ = 0.536. Warm-up of 60 convective times after the ramp, then 30 convective
times of measurement. St comes from the peak of the windowed lift spectrum.

| walls | D | C_d,max | error | C_l,max | error | St |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| staircase | 20 | 3.4142 | 5.7% | 1.0751 | 7.5% | 0.2991 |
| staircase | 40 | 3.2787 | 1.5% | 0.9944 | 0.6% | 0.3000 |
| Bouzidi | 20 | 3.3172 | 2.7% | 0.9851 | 1.5% | 0.3006 |
| Bouzidi | 40 | 3.2328 | 0.1% | 0.9695 | 3.1% | 0.3009 |

Errors are against the centre of the reference band (3.23 and 1.00). St lies inside the band
(0.295–0.305) on every grid. C_d,max converges cleanly with Bouzidi walls. C_l,max does not
converge monotonically: with Bouzidi walls it falls from 0.985 at D = 20 to 0.970 at D = 40,
below the band. The peak lift is the most sensitive quantity in this benchmark, because it
depends on the phase of vortex formation at the rear of the cylinder; the published groups
spread over 0.99–1.01 on far finer grids. Possible causes are the τ = 0.536 used here (close to
the stability edge, where the regularized collision adds numerical dissipation), the sampling of
the maximum at discrete steps, and the outlet's effect on the wake. This is an open item and
worth a D = 80 run before any claim on C_l,max is published.

```bash
nsim study cylinder-2d2 --d 20,40 --walls both --u 0.06
```

## 5. Lid-driven cavity

**Setup.** A square cavity, N cells on a side, with a lid moving at U = 0.1 and no-slip walls,
run until steady. **Reference:** Ghia, Ghia & Shin (1982), the u velocity along the vertical
centre line at 17 points. **Metric:** the largest absolute difference in u/U at those points.
The Re = 1000 limit is looser because the corner vortices need more cells than the 160² grid has.

## 6. Cylinder wake at Re = 100

**Setup.** The default `cylinder` scenario (D = 20 cells, 12.5% blockage, uniform inflow), run
for four flow-throughs. **Metric:** |St − 0.175|. The unconfined value is about 0.165; the
blockage raises it. This is a sanity check of the program's own scenario. The Schäfer–Turek
2D-2 case above is the quantitative benchmark.

## 7. Throughput

The kernel is limited by memory bandwidth: each cell update reads and writes nine populations.
On the development laptop (Apple silicon, all cores, 32-bit floats) the `cylinder` scenario
runs at about 108 MLUPS (million lattice updates per second) on the CPU, median of five
20 000-step runs. Before the changes in this round (curved walls, the profile inlet and the
forcing fix) it ran at about 112 MLUPS, so they cost about 3–4%, which is close to the
run-to-run spread of ±3%. The GPU solver runs several hundred MLUPS on the same machine.

```bash
nsim run cylinder --steps 20000 --warmup 0 --every 20000 -o out/bench
```

## 8. Open items

* Steady lift in 2D-1 converges to a value 8% above the reference (§4.2).
* Peak lift in 2D-2 (§4.4) does not yet converge monotonically.
* The drag error at fixed grid depends on τ (§4.3); a TRT collision would remove that.
* The GPU solver has staircase walls only, so the studio does not reproduce §4's Bouzidi
  numbers. `tests/gpu.rs` checks it step for step against the CPU solver on staircase walls.

## References

* Ghia, U., Ghia, K. N. & Shin, C. T. (1982). *J. Comput. Phys.* 48, 387–411.
* Nabh, G. (1998). *On high order methods for the stationary incompressible Navier–Stokes
  equations.* PhD thesis, University of Heidelberg.
* Roache, P. J. (1998). *Verification and Validation in Computational Science and Engineering.*
  Hermosa.
* Schäfer, M. & Turek, S. (1996). Benchmark computations of laminar flow around a cylinder. In
  *Flow Simulation with High-Performance Computers II*, NNFM 48, 547–566. Vieweg.

Full references for the method are in [theory.md](theory.md#references).
