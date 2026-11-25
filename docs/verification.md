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

**Reference values.** For 2D-1, the high-accuracy values computed with high-order spectral
methods by Nabh (1998) and listed as the reference on the benchmark's FEATFLOW page (rounded here
to the digits used); they lie inside the 1996 bands:
C_d = 5.57954 (band 5.57–5.59), C_l = 0.010619 (0.0104–0.0110), Δp = 0.11752 (0.1172–0.1176). For 2D-2, the centre of the bands given by
Schäfer & Turek: C_d,max = 3.22–3.24, C_l,max = 0.99–1.01, St = 0.295–0.305. These 1996
bands come from the spread of the participating groups, not from a converged computation. The
benchmark's FEATFLOW page also lists a later Q2/P1 finite-element series (Crank–Nicolson, levels
3–6, up to 667 264 unknowns), with the maximum taken over one lift cycle. Its peak lift settles
*below* the band: C_l,max = 0.9805, 0.9838, 0.9860 and 0.9859 on levels 3–6 (k = 1/400 to level 5,
1/200 on level 6). Its peak drag is still rising, at 3.1958, 3.2122 and 3.2200 on levels 4–6, and
St = 0.3019 on level 6. The same page gives C_l,min = −1.0206, so the lift cycle is not
symmetric: the cylinder sits 0.01 below the channel centre line.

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

Diffusive scaling, τ = 0.59 (Ū = 0.06·10/D), **64-bit floats**, run until the relative change in
drag over one convective time is below 10⁻⁷. Every run reached that well before the cap of 400
convective times. Why this study needs 64-bit floats is explained below the tables.

| walls | D | grid | Ū | C_d | error | C_l | error | Δp | error |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| staircase | 10 | 220×41 | 0.060 | 5.9795 | +7.17% | 0.01810 | +70% | 0.12290 | +4.58% |
| staircase | 20 | 440×82 | 0.030 | 5.7117 | +2.37% | 0.01326 | +25% | 0.11752 | 0.00% |
| staircase | 40 | 880×164 | 0.015 | 5.6397 | +1.08% | 0.01215 | +14% | 0.11718 | −0.29% |
| Bouzidi | 10 | 220×41 | 0.060 | 5.8325 | +4.53% | 0.01425 | +34% | 0.12276 | +4.46% |
| Bouzidi | 20 | 440×82 | 0.030 | 5.6284 | +0.88% | 0.01196 | +12.6% | 0.11849 | +0.82% |
| Bouzidi | 40 | 880×164 | 0.015 | 5.5850 | +0.10% | 0.01125 | +5.9% | 0.11756 | +0.04% |

Errors are against the reference values above. The next table uses only the three grids, not the
reference: the observed order p from the ratio of successive differences, the Richardson estimate
of the grid-converged value, and the grid convergence index (GCI, Roache 1994) of the finest grid
with safety factor 1.25. `nsim study` writes this table into its report.

| walls | quantity | p | Richardson estimate | vs reference | GCI (D = 40) |
| --- | --- | ---: | ---: | ---: | ---: |
| Bouzidi | C_d | 2.24 | 5.5734 | −0.11% | 0.26% |
| Bouzidi | Δp | 2.20 | 0.11730 | −0.18% | 0.27% |
| Bouzidi | C_l | 1.68 | 0.01093 | +2.9% | 3.6% |
| staircase | C_d | 1.89 | 5.6132 | +0.60% | 0.59% |
| staircase | C_l | 2.12 | 0.01182 | +11.4% | 3.4% |

**Reading.**

* With interpolated walls, drag and pressure drop converge at second order (p ≈ 2.2), and the
  reference lies within about one GCI of the finest grid. This is the main result: the solver
  converges to the right answer at the rate its theory predicts.
* The Bouzidi lift converges more slowly (p ≈ 1.7) and from above. Its grid-converged estimate
  is 2.9% above the reference, inside the GCI of 3.6%, so the lift agrees with the reference
  within the uncertainty these three grids can give. The lift is the hardest quantity here: it
  is 0.2% of the drag and comes only from the cylinder sitting 0.05 D below the channel centre.
  A D = 80 grid would narrow the error bar; in 64-bit floats it takes about two hours.
* With staircase walls, the drag converges towards a value 0.6% too high and the lift towards one
  11% too high, outside its GCI: the staircase changes the body's shape, and refining does not
  fully remove that. The staircase Δp errors change sign between grids (+4.58%, 0.00%, −0.29%),
  so no order can be read from them; the formal p ≈ 4 that `nsim study` prints for it is
  meaningless.

```bash
cargo run --release --no-default-features --features f64 -- \
  study cylinder --d 10,20,40 --walls both -o out/study-cyl64
```

#### Why this study runs in 64-bit floats

An earlier 32-bit version of this table had a Bouzidi lift of 0.01179 at D = 20 and 0.01151 at
D = 40, an observed order of 3.16 and a grid-converged lift 8% above the reference, outside the
published band. Four checks found the cause:

1. **Symmetry.** With the cylinder moved to the channel centre (D = 20), the lift is
   +0.00002 ± 0.00005 over 300 convective times, zero within the noise. The setup and the force
   evaluation add no lift of their own.
2. **The force evaluation.** Momentum exchange counts, on every wall link, the population that
   leaves for the solid and the one that comes back, including Bouzidi's interpolated one. A
   control-volume momentum balance around the cylinder would therefore agree with it to round-off,
   so it is not an independent check, and the symmetric case above is the one that matters.
3. **The outlet sponge.** Removing it changes the D = 20 lift by less than the noise.
4. **Arithmetic.** In 32-bit floats the D = 20 lift never settles: it wanders by about ±10⁻⁴ (1%)
   around 0.0120 for as long as the run lasts, and the drag by about 10⁻⁵ of its value. In 64-bit
   floats the same run converges to 10⁻¹¹, to C_l = 0.011961, which is the mean of the 32-bit
   wander. At D = 40 the wander is about 3%. The 32-bit table values were single samples of that
   noise, and the order of 3.16 came from it.

The cause is round-off. The populations are stored as values close to their weights w_i, with a
32-bit relative precision of 6·10⁻⁸, while the dynamic pressure ½Ū² is only 10⁻⁴ of the density
at D = 40, and the lift is another factor 500 below the drag. The drag and Δp are not affected
(the 32-bit and 64-bit values agree to 10⁻⁵). One more effect follows: in 32-bit floats the drag's
change per convective time does not fall below about 10⁻⁵, so the 10⁻⁷ stopping test is met only
by chance or the run reaches its cap. That, not the staircase surface, is why the 32-bit staircase
runs at D = 20 and 40 used to end at the cap. Storing f_i − w_i instead of f_i keeps those digits
in 32-bit floats (Lehmann et al. 2022) and is on the roadmap.

### 4.3 The effect of τ at a fixed grid

At D = 20 with Bouzidi walls (default 32-bit build), changing the lattice velocity changes τ
(Re is fixed). The table below was first read as showing that the drag error follows τ rather
than the Mach number. At fixed D and Re, though, τ − ½ is proportional to Ū, so the table cannot
separate the two. With CLI walls, §4.5 does separate them: the error is mostly the Mach term.

| Ū | τ | C_d | error |
| ---: | ---: | ---: | ---: |
| 0.025 | 0.575 | 5.6163 | +0.66% |
| 0.030 | 0.590 | 5.6285 | +0.88% |
| 0.050 | 0.650 | 5.7012 | +2.18% |
| 0.0666 | 0.700 | 5.7931 | +3.83% |

The error grows close to quadratically in τ − ½, and so in Ū. An earlier run, before the
inlet fix of §4.1, gave the same drag with plain BGK and with the regularized collision to
0.01%, so the collision model is not the cause. With a single relaxation time the effective
wall position does move with τ, but §4.5 measures that part (BGK as TRT with Λ = (τ − ½)²) at
about 0.3% here; the rest is the Mach term, about 8.8·Ū² with CLI walls. Keep Ū low rather than
τ: at fixed grid that means τ ≈ 0.55–0.6 on this benchmark. With TRT, §4.5 gives a cheaper
choice.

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
the maximum at discrete steps, and the outlet's effect on the wake. With
TRT, a D = 80 run (§8.4) gives C_l,max = 0.985, still 1.5% below the band, though it barely
moves from D = 40. Resolution and the wall rule are therefore not the cause. **Resolved:** the
converged finite-element value on the FEATFLOW page is 0.9859–0.9860 (see "Reference values"
above), and the D = 80 TRT runs agree with it to 0.05% (0.9853–0.9855). The 1.5% "gap" is
between that value and the 1996 band, not between this solver and the converged answer. The
`validate` gate still measures against the band centre (1.00) and keeps its 3e-2 tolerance.

```bash
nsim study cylinder-2d2 --d 20,40 --walls both --u 0.06 -o out/study-2d2
```

### 4.5 An a priori drag error model (TRT and BGK, damped CLI walls)

With TRT at fixed Λ and CLI walls, the steady solution in lattice units depends on τ only
through the physical parameters (§8.3). At Re = 20 a 2D-1 run is then set by three numbers:
the cell size h = 1/D, the mean inflow Ū (the Mach number) and Λ. BGK is TRT with
Λ = (τ − ½)², so BGK runs fall inside the same family. `nsim study error-model` fits the
relative drag error E = C_d/5.57954 − 1 to

E = e₀ + (a + bΛ + cΛ²) h² + (m + nΛ) Ū²

by least squares over 22 TRT runs: D = 20 to 60, Ū = 0.01 to 0.0666 and Λ = 0.02 to 1 (64-bit
build, `--walls cli-damped`, steady to 1e-7). The fitted coefficients are:

| e₀ | a | b | c | m | n |
| ---: | ---: | ---: | ---: | ---: | ---: |
| −1.82e-3 | 1.686 | −8.363 | −1.867 | 8.760 | −0.392 |

The RMS residual is 2.2e-4. What the terms show:

* **Mach, not grid, dominates at Λ = 3/16.** At Ū = 0.04, D = 20, 30, 40 and 60 give C_d =
  5.6481, 5.6460, 5.6464 and 5.6483: flat in D to 4e-4, against an error of 1.2%: the Mach term
  8.76·Ū² (+1.40%) plus e₀ (−0.18%). The Λ = 0.05 shift from Λ = 3/16 falls by 2.17 from D = 20 to 30 and by 1.82 from 30
  to 40, against 2.25 and 1.78 for h². The h² family vanishes at Λ = 0.193, near the 3/16 that
  makes bounce-back exact for Poiseuille flow.
* **e₀ = −1.8e-3 is the bias of the setup, not of the grid.** It is what is left at h → 0 and
  Ū → 0, and it sits close to the −1.1e-3 of the Bouzidi Richardson limit in §4.2 (5.5734). The
  finite channel with its inlet and outlet treatment gives drag 0.1–0.2% below Nabh's value.
* **The §4.3 reading needs correcting.** At fixed D and Re, τ − ½ = 3ŪD/Re, so a (τ − ½)² term
  and a Ū² term cannot be told apart from that table. With CLI walls, BGK at D = 20 and τ = 0.70
  has E = +4.06%, of which the model assigns +3.9% to Ū², +0.34% to Λ = (τ − ½)² through the h²
  family, and −0.18% to e₀. The error follows the Mach number.

**Held-out runs.** None of these were in the fit. Four are new (D, Ū, Λ) combinations, four are
BGK, and the last four are the model's own cheapest picks:

| D | Ū | collision | τ | Λ | measured E | predicted E | miss |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 50 | 0.03 | TRT 0.1 | 0.725 | 0.1 | +6.61e-3 | +6.36e-3 | −2.5e-4 |
| 30 | 0.0666 | TRT 0.25 | 0.800 | 0.25 | +3.596e-2 | +3.602e-2 | +5.7e-5 |
| 20 | 0.03 | BGK | 0.590 | 0.0081 | +9.70e-3 | +1.010e-2 | +4.1e-4 |
| 20 | 0.0666 | BGK | 0.700 | 0.0399 | +4.055e-2 | +4.034e-2 | −2.1e-4 |
| 30 | 0.05 | BGK | 0.725 | 0.0506 | +2.094e-2 | +2.143e-2 | +4.9e-4 |
| 40 | 0.015 | BGK | 0.590 | 0.0081 | +1.19e-3 | +1.16e-3 | −3.3e-5 |
| 20 | 0.0522 | TRT 1 | 0.657 | 1 | −8.7e-4 | −3.8e-4 | +4.9e-4 |
| 20 | 0.0613 | TRT 1 | 0.684 | 1 | +7.74e-3 | +8.26e-3 | +5.2e-4 |
| 20 | 0.0532 | TRT 1 | 0.660 | 1 | −2.7e-6 | +5.0e-4 | +5.0e-4 |
| 40 | 0.01 | TRT 3/16 | 0.560 | 3/16 | −7.1e-4 | −9.2e-4 | −2.1e-4 |

Every miss is at most 5.2e-4, against errors of up to 4%. The model first had no ΛŪ² term. Its
picks for 1e-3 and 1e-2 (rows 7 and 8) met their targets but missed by 1.4e-3 and 1.9e-3, four
times the other misses. That showed the Ū² coefficient depends on Λ, which the design had not
sampled at high Ū. Three fit runs with large Λ at high Ū and the nΛŪ² term were added; rows 7
and 8 stayed out of the fit.

**Cheapest run for a target.** The work of a steady run scales as D³/Ū (cells ∝ D², steps to
converge ∝ D/Ū). `--target` searches D ≥ 20 in steps of 10, Ū ≤ 0.1/1.5 and Λ in the fitted
range for the least work whose predicted |E| plus twice the RMS residual meets the target. For
|E| ≤ 1e-3 it picks D = 20, Ū = 0.0532, Λ = 1 (τ = 0.660). There the negative h² term at
large Λ cancels the Mach term. The run took 25 s and gave E = −2.7e-6 (row 9). The conventional
choice that also meets 1e-3, Λ = 3/16 at D = 40 and Ū = 0.01 (row 10), took 650 s, 26 times
longer. The cancellation is a property of this benchmark and wall rule. It holds only inside
the fitted range, which is why the search stays there.

```bash
cargo build --release --no-default-features --features f64
nsim study error-model --target 1e-3 -o out/errmodel
```

The study runs every point of the design that is not yet in `out/errmodel/runs.csv` (about two
hours on 10 cores for all 32), then writes the fit, both tables and the pick to `report.md`.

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
On the development machine (Apple M4 Mac mini, 10 cores, 16 GB, 32-bit floats) the `cylinder`
scenario runs at about 108 MLUPS (million lattice updates per second) on the CPU, median of five
20 000-step runs. Before the changes in this round (curved walls, the profile inlet and the
forcing fix) it ran at about 112 MLUPS, so they cost about 3–4%, which is close to the
run-to-run spread of ±3%. The GPU solver runs 400–609 MLUPS on the same machine.

```bash
nsim run cylinder --steps 20000 --warmup 0 --every 20000 -o out/bench
```

Every `nsim run` writes the machine and the cost of the run (wall and CPU time, peak memory,
whole-run MLUPS) to `run.txt`, so a timing from another machine can be set beside this one. The
README's Performance section collects the measured figures.

## 8. Curved walls: a manufactured solution, and a stable CLI

### 8.1 The manufactured annulus

The channel and cylinder checks cannot separate the wall rule from the rest of the scheme.
`nsim study mms` (`src/mms.rs`) does: it prescribes a steady, divergence-free field in an annulus
r₁ = 0.17N ≤ r ≤ r₂ = 0.43N centred in an N × N box, with stream function
ψ = A s²(1 − s)²(1 + ½ cos 2θ + 0.3 sin θ), s = (r − r₁)/(r₂ − r₁), and applies the body force
F = (u·∇)u − ν∇²u that makes it exact. The double roots of ψ put u = 0 on both circles, which
cut the lattice links at irregular distances on every grid. Re = u_max·(r₂ − r₁)/ν = 5, and the
error is the relative L2 norm of u − u_exact over the fluid cells. A global mass correction runs
every 8 steps, because interpolated bounce-back does not conserve mass exactly; changing the
interval to 1 or 64 does not change the error. 64-bit floats, TRT with Λ = 3/16, τ = 0.8.

| N | Staircase | Bouzidi | CLI (damped, §8.3) |
| ---: | ---: | ---: | ---: |
| 32 | 1.58e-1 | 7.00e-2 | 4.37e-2 |
| 64 | 9.50e-2 | 1.09e-2 | 2.01e-2 |
| 128 | 2.54e-2 | 1.60e-3 | 3.20e-3 |
| 256 | 1.07e-2 | 3.94e-4 | 7.42e-4 |
| 512 | | | 2.13e-4 |

Staircase walls converge at about first order. Both interpolated rules converge at second
order (CLI 1.95 over N = 128–512).

The difference between them is τ. With TRT at fixed Λ the bulk solution depends on τ only
through Λ, and CLI keeps that property at the wall, which Bouzidi's two-branch rule does not
(Ginzburg, Verhaeghe & d'Humières 2008). At N = 128, sweeping τ from 0.51 to 2.0 (u_max from
0.0005 to 0.075):

| Wall rule | L2 error over τ = 0.52–2.0 |
| --- | --- |
| Bouzidi, TRT | 1.49e-3 to 7.25e-3 |
| Bouzidi, regularized BGK | 2.24e-3 to 1.96e-2 |
| CLI (damped), TRT | 3.14e-3 to 3.31e-3 |

The CLI spread that remains grows with u_max (Ma² compressibility): over τ = 0.51–0.8, where
u_max ≤ 0.015, the error is 3.212e-3 to 3.199e-3.

### 8.2 Plain CLI never settles

Plain CLI,

f_i(x_f, t+1) = f*_ī(x_f, t) + κ [f*_ī(x_f + c_i, t) − f*_i(x_f, t)],  κ = (1 − 2q)/(1 + 2q),

gives the same errors where it converges, but on this flow its residual stops falling and then
rises for every τ ≥ 0.55 at N = 128, and it diverges at τ = 2. Two probes locate the cause.

**At rest** (`nsim study stability`), a closed box of 12 × 12 fluid cells whose walls sit a
distance q from the first cell centres is perturbed and power-iterated. Halfway bounce-back and
plain CLI both leave one mode exactly neutral: a staggered momentum, j_x ∝ (−1)^(x+t) and
j_y ∝ (−1)^(y+t). This is the staggered invariant of Ginzburg, Verhaeghe & d'Humières (2008,
§5.4, Eq. 5.27–5.29): bounce-back, CLI and MR1 satisfy their closure relations exactly, so they
support a period-2 solution that nothing in the scheme damps. Bouzidi does not, and damps it
(−6.5e-3 to −9.5e-3 per step at τ = 0.8, −1.6e-3 at τ = 0.55; neutral at q = ½, where it is
halfway bounce-back). The probe reports the mean rate over the second half of the run. An
earlier version of this page reported a growing plain-CLI mode at rest for corner cells with
q = 0.01, from the last 500-step window alone. That was a slow transient: the averaged rate falls
from 1.8e-5 per step over 20k steps to 1.2e-6 over 100k and 4e-10 over 400k (τ = 0.52), and
plain CLI is neutral, not growing, at every rest point tested.

**With flow**, a twin run of the annulus perturbed by 10⁻⁹ and rescaled each window
(`NSIM_MMS_LYAP=1`) gives the largest Lyapunov exponent per step about the steady state
(N = 64, τ = 0.8):

| Wall rule | Exponent per step |
| --- | ---: |
| Periodic box, no walls (TRT and regularized BGK) | ±2e-11 |
| Staircase annulus | 1e-11 |
| Bouzidi | −4.2e-3 |
| Plain CLI | +5.7e-6 |

The growing CLI mode is the staggered momentum, spread over the whole annulus. Its exponent
grows as u_max² and hardly depends on Λ:

| Re | u_max | Exponent (plain CLI) |
| ---: | ---: | ---: |
| 0.5 | 0.0030 | 4.8e-8 |
| 1 | 0.0059 | 2.0e-7 |
| 2 | 0.0118 | 9.2e-7 |
| 5 | 0.0296 | 7.5e-6 |
| 10 | 0.059 | 2.9e-5 |

(7.0e-6 to 7.9e-6 at Re = 5 for Λ from 1/12 to 1.) So the CLI correction couples the base flow
into the one mode that nothing in the scheme damps. Bouzidi survives because it damps that
mode, at the cost of a τ-dependent wall. Ginzburg et al. (2008) treat the staggered solution as
a neutral invariant of the wall rule at rest; the growth driven by a mean flow, at a rate
∝ u_max², is not in that paper.

### 8.3 The fix: a lagged halfway term

Because the mode flips sign every step, any change that is zero at a steady state but acts on a
period-2 signal can damp it without touching the steady solution. `--walls cli-damped`
(`WallScheme::CliDamped`) takes a quarter of the halfway term from the previous step:

f_i(x_f, t+1) = ¾ f*_ī(x_f, t) + ¼ f*_ī(x_f, t−1) + κ [f*_ī(x_f + c_i, t) − f*_i(x_f, t)].

At a steady state the two halfway terms are equal, so the solution is exactly plain CLI's (the
N = 128 errors agree to all printed digits) and keeps its τ-independence. It costs one stored
value per wall link.

| Probe | Plain CLI | Damped CLI |
| --- | ---: | ---: |
| Flow, Re = 5, exponent per step | +5.7e-6 | −2.7e-3 |
| Flow, Re = 10, exponent per step | +2.4e-5 | −3.3e-3 |
| Steps to residual 1e-11, N = 128, τ = 0.8 | never (4M cap) | 20,480 |
| Converges at τ = 2, N = 128 | diverges | 8,192 steps |

**Against the prior-art remedy.** Ginzburg et al. (2008, Eq. 5.30) kill the staggered solution
by taking the halfway value entirely from the previous step, f_ī(t+1) = f̃_i(t−1), and warn that
this can worsen conservation and stability. In the notation here that is a lag of β = 1, and
`NSIM_CLI_LAG` sets β. The same probes, at the same settings:

| Probe | β = 0 (plain CLI) | β = ¼ (damped CLI) | β = 1 (full delay) |
| --- | ---: | ---: | ---: |
| Rest box, τ = 0.505–4, q = 0.01–0.99, corner and four-sided layouts: rate > 1e-8 per step (100k-step probe) | 6 of 144, all slow transients\* | 5 of 144 | 61 of 144 |
| Rest box, τ = 0.505–0.6 only | 6 of 80\* | 1 of 80 (+1.9e-6, τ = 0.505, q = 0.99) | 49 of 80 |
| Annulus with flow, N = 128, Re = 5, τ = 0.51–0.6 | residual stalls | converges, L2 3.211e-3 to 3.212e-3 | diverges within 2,048 steps |
| Annulus with flow, τ = 0.65–1.4 | residual stalls | converges | converges, same errors as β = ¼ |
| Annulus with flow, τ = 2 | diverges | converges, L2 3.31e-3 | settles on a wrong state, L2 0.52 |
| Annulus with flow, N = 64, τ = 0.8, Lyapunov exponent | +5.7e-6 | −2.3e-3 to −4.1e-3 | −2.2e-3 to −4.2e-3 |

\* Corner cells with q ≤ 0.25 at τ ≤ 0.55 (up to +3.4e-6). At q = 0.01 they fall to ≤ 4e-10 by 400k steps (§8.2):
the neutral staggered mode, approached slowly.

The full delay works only in a window around τ ≈ 0.8–1.4. The partial lag keeps its steady
solution and works across τ = 0.51–2 with flow, but it is not unconditionally stable:

* **Small q at large τ.** Any β > 0 makes a wall link with small q unstable at rest once τ is
  large, on a flat wall as well as in a corner. The largest unstable q, for a flat-walled box:

  | τ | β = 0.02 | β = 0.05 | β = ¼ |
  | ---: | ---: | ---: | ---: |
  | ≤ 1.5 | none ≥ 0.001 | none ≥ 0.001 | none ≥ 0.001 |
  | 1.7 | | | 0.005 |
  | 2 | 0.001 | 0.002 | 0.015 |
  | 3 | 0.002 | 0.004 | 0.03 |
  | 4 | 0.002 | 0.007 | 0.04 |
  | 8 | 0.004 | 0.01 | 0.04 |

  At τ = 2, q = 0.01, β = ¼ the mode grows at +0.031 per step. Plain CLI is neutral at the same
  points. The four unstable β = ¼ cases above τ = 0.6 in the rest table are all q = 0.01 at
  τ = 2 and 4. The annulus converges at τ = 2 only because none of its links has so small a q.
* **q near 1 at τ = 0.505.** Over 10⁶ steps the four-sided box grows at +8.7e-6 per step at
  q = 0.99 and +3.0e-5 at q = 0.999 (q = 0.97: −3.7e-5). By τ = 0.51 every q tested is damped.

**The q-dependent lag (default).** The lag only acts on unsteady and period-2 signals, so β can
depend on q without changing the steady solution or its τ-independence. In the table above the
unstable q at large τ is roughly β/5 or below, so cli-damped now uses β = min(¼, s·q) with
s = 2, which keeps the full ¼ on every link with q ≥ ⅛. Rest scans, with a rate above 1e-8 per
step or a NaN counted as unstable, in flat, corner and four-sided boxes:

| s | τ = 0.505–1, q = 0.001–0.99 (10⁵ steps) and τ = 1.2–8, q = 0.001–0.1 (2·10⁴ steps) | τ = 12, 16, 32, q = 0.001–0.5 (2·10⁴ steps) |
| ---: | ---: | ---: |
| 0 (β = ¼ on every link) | small q at τ ≥ 1.7 (table above) | |
| 1 | 0 of 420 | |
| 2 | 0 of 420 | 0 of 117 |
| 4 | 0 of 420 | 20 of 117 (q = 0.02–0.06) |
| 8 | 80 of 420 | |

With flow, s = 2 gives the same MMS errors as a fixed β = ¼ at N = 128 and τ = 0.51–2, to all
printed digits in L2 (3.2124e-3 at τ = 0.51), as it must for a steady solution. The
perturbation-growth (Lyapunov) estimate stays negative at τ = 0.505, 0.51 and 0.52 for Re = 5
and 10: −6.3e-5, −1.26e-4 and −2.5e-4 per step. On
2D-2 at D = 20, τ = 0.5045 (§8.4) the lift ripple stays flat: rms 1.07e-3 in both halves, max
4.5e-3, against 1.1e-3 and 4.7e-3 for a fixed β. The unsteady peaks move by 0.2% (C_d,max
3.3305) and 0.4% (C_l,max 0.9892), because the lag acts at order ∂f/∂t. Throughput on 2D-2 at
D = 20 is unchanged (142–147 MLUPS before, 148 after, same machine).

The fixed-β tables in this section and in §8.4 were measured before this change, with
β = ¼ on every link; `NSIM_CLI_LAG_SLOPE=0` reproduces them.

Other variants were tried and rejected. Averaging the whole correction over two steps,
½(Δ_t + Δ_{t−1}), makes the staggered mode exactly neutral but is unstable at rest for
q ≤ 0.1 at τ = 0.52. Over-weighting the previous correction damps the staggered mode but blows
up within 500 steps at τ ≤ 0.55. Applying memory to the symmetric or antisymmetric part of the
correction alone is unstable. A halfway-term weight of ½ instead of ¼ is unstable at
τ = 0.505–0.51 for q ≥ 0.9 (+1.2e-3 to +2.2e-3 per step at τ = 0.505).

**Status of the claim.** Ginzburg, Verhaeghe & d'Humières (2008, §5.4–5.5) already identify the
staggered solution supported by bounce-back and CLI, give its invariants, and propose the full
delay (β = 1) to remove it. Ginzburg & d'Humières (2003, *Phys. Rev. E* 68, 066614) was not
obtained and has not been checked. Against the 2008 paper, three things here appear to be new:
the flow-driven growth of the staggered mode under plain CLI at a rate ∝ u_max² (§8.2); the
partial lag β = ¼ on the halfway term alone, with the stability comparison above, showing it
stable where the full delay fails (τ ≤ 0.6 and τ = 2); the small-q, large-τ limit that any
fixed β > 0 has; and the q-dependent lag min(¼, 2q) that removes it up to τ = 32. MGULI and MGDLI, which the 2008 paper recommends because they do not support
staggered solutions, have not been compared.

**Prior-art search, 2026-11-25 (incomplete).** Read in full or in part:

* Zhao & Yong (2017) build a single-node scheme by replacing a non-local population with the
  same node's value one step earlier, f_ī(x_F, t+1) ≈ f_ī(x_F, t), which makes it first-order in
  time. Marson et al. (2021, Eq. 13n) describe that lag. It is a full lag on a different term,
  used for locality, not to damp a mode. Together with the β = 1 delay of Ginzburg et al.
  (2008), it means "use the previous step at the wall" is not new. Only the partial, q-dependent
  weight and its purpose can be.
* Zhao (2026, arXiv:2608.30253) proves rest-state power stability of TRT with halfway
  bounce-back and other reversible walls. It gives a counterexample showing that nonnegative
  interpolation weights do not guarantee stability. It treats neither CLI, nor period-2 modes,
  nor flow.

Not yet read, because the hosts refused automated access. These are the most likely to overlap:

* Ginzburg, Silva, Marson, Chopard & Latt (2023), *Phys. Rev. E* 107, 025303. Its LI+ family
  combines up to three pre- or post-collision populations, and it comes with a nonequilibrium
  linear stability criterion and tests in inertial flows. A pre-collision population at x_f at
  time t was a post-collision population at time t − 1, so an LI+ member could amount to a
  partial lag. This paper decides the novelty question.
* Ginzburg & d'Humières (2003); the 2008 TRT papers in full, including the passage that calls
  CLI "less stable" because it supports staggered invariants; and Marson's 2022 thesis
  (University of Geneva, open access).

Until these are checked, the novelty claims above are provisional.

Reproduce (64-bit build):

```bash
cargo build --release --no-default-features --features f64 --target-dir target/f64
target/f64/release/nsim study mms --n 32,64,128,256,512 --walls cli-damped --collision trt --tau 0.8 --re 5 -o out/mms
target/f64/release/nsim study mms --n 128 --walls cli-damped --collision trt --tau 0.51,0.52,0.55,0.6,0.7,0.8,1,1.4,2 --re 5 -o out/mms
NSIM_CLI_LAG_SLOPE=0 target/f64/release/nsim study stability --walls cli-damped --collision trt --tau 0.505,0.51,0.52,0.55,0.6,0.8,1,2,4 --q 0.01,0.05,0.1,0.25,0.5,0.75,0.9,0.99 --sides all --probe-steps 100000 -o out/stab
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG=1 target/f64/release/nsim study stability --walls cli-damped --collision trt --tau 0.505,0.51,0.52,0.55,0.6,0.8,1,2,4 --q 0.01,0.05,0.1,0.25,0.5,0.75,0.9,0.99 --sides all --probe-steps 100000 -o out/stab
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG=0.25 target/f64/release/nsim study stability --walls cli-damped --collision trt --tau 2,3,4,8 --q 0.001,0.002,0.004,0.007,0.01,0.015,0.02,0.03,0.04,0.06 --sides flat -o out/stab
target/f64/release/nsim study stability --walls cli-damped --collision trt --tau 1.2,1.5,1.7,2,3,4,8,12,16,32 --q 0.001,0.002,0.004,0.007,0.01,0.015,0.02,0.03,0.04,0.06,0.1 --sides flat --probe-steps 20000 -o out/stab  # also --sides corner, all
NSIM_MMS_LYAP=1 NSIM_MMS_TRACE=1 target/f64/release/nsim study mms --n 64 --walls cli-damped --collision trt --tau 0.505,0.51,0.52 --re 10 -o out/mms
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG=1 target/f64/release/nsim study mms --n 128 --walls cli-damped --collision trt --tau 0.51,0.52,0.55,0.6,0.65,0.7,0.8,1,1.4,2 --re 5 -o out/mms
NSIM_MMS_LYAP=1 NSIM_MMS_TRACE=1 NSIM_MMS_MAX_STEPS=30000 target/f64/release/nsim study mms --n 64 --walls cli --collision trt --tau 0.8 --re 5 -o out/mms
```

`tests/validation.rs` checks the τ-independence in 32-bit floats, where round-off stops every
wall rule's residual near 5e-6.

### 8.4 Unsteady flow: the 2D-2 cylinder

The lag in the halfway term is zero only at a steady state. In unsteady flow it adds
¼ (f*_ī(t−1) − f*_ī(t)), a change of order ∂f/∂t. 2D-2 (§4.4) measures how much that matters
and whether the staggered mode appears in a real open flow. All runs use TRT, 32-bit floats,
the §4.4 schedule (60 convective times of warm-up, 30 measured), Re = 100.

| D | Ū (τ) | walls | C_d,max | C_l,max | St | lift ripple, rms | lift ripple, max |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | 0.06 (0.536) | Bouzidi | 3.3687 | 1.0137 | 0.3002 | 1.8e-5 | 6.2e-5 |
| 20 | 0.06 (0.536) | CLI | 3.3760 | 1.0211 | 0.3002 | 2.6e-5 | 9.2e-5 |
| 20 | 0.06 (0.536) | damped CLI | 3.3758 | 1.0212 | 0.3002 | 1.5e-5 | 4.7e-5 |
| 40 | 0.03 (0.536) | Bouzidi | 3.2469 | 0.9821 | 0.3008 | | |
| 40 | 0.03 (0.536) | CLI | 3.2477 | 0.9827 | 0.3008 | | |
| 40 | 0.03 (0.536) | damped CLI | 3.2477 | 0.9830 | 0.3008 | | |
| 80 | 0.015 (0.536) | Bouzidi | 3.2332 | 0.9853 | 0.3009 | 9.2e-5 | 4.2e-4 |
| 80 | 0.015 (0.536) | damped CLI | 3.2352 | 0.9855 | 0.3009 | 6.4e-5 | 2.9e-4 |
| 20 | 0.03 (0.518) | Bouzidi | 3.3124 | 0.9736 | 0.2997 | | |
| 20 | 0.03 (0.518) | CLI | 3.3166 | 0.9776 | 0.2997 | | |
| 20 | 0.03 (0.518) | damped CLI | 3.3156 | 0.9773 | 0.2997 | | |
| 20 | 0.015 (0.509) | Bouzidi | 3.3064 | 0.9687 | 0.2995 | | |
| 20 | 0.015 (0.509) | CLI | 3.3091 | 0.9713 | 0.2995 | | |
| 20 | 0.015 (0.509) | damped CLI | 3.3082 | 0.9704 | 0.2995 | | |
| 20 | 0.0075 (0.5045) | Bouzidi | 3.3250 | 0.9855 | 0.2995 | 2.3e-3 | 8.9e-3 |
| 20 | 0.0075 (0.5045) | CLI | 3.3341 | 1.0043 | 0.2995 | 1.8e-2 | 4.3e-2 |
| 20 | 0.0075 (0.5045) | damped CLI | 3.3370 | 0.9934 | 0.2995 | 1.1e-3 | 4.7e-3 |

The lift ripple is half the second difference of C_l between consecutive steps, over the
measured window. It passes a period-2 signal in full and the shedding (hundreds to thousands
of steps per period) hardly at all.

* **The lag costs nothing measurable.** Down to τ = 0.509, damped CLI and plain CLI agree to
  0.03% in C_d,max, 0.1% in C_l,max and to all digits in St.
* **Plain CLI did not diverge** on 2D-2 at any τ tested, but at τ = 0.5045 it carries a
  period-2 lift ripple of up to 0.043, 4% of the peak lift. Its rms grows from 1.66e-2 to
  1.87e-2 between the two halves of the window (40,000 steps apart), about +3e-6 per step, the
  same order as the +5.7e-6 measured on the annulus (§8.2). The ripple raises the sampled
  C_l,max by 1.1% over damped CLI's.
* **Damped CLI has the smallest ripple of the three rules** at both τ, below Bouzidi's, and its
  rms stays flat (1.08e-3 and 1.06e-3 in the two halves).
* **Against the reference**, at D = 80 C_d,max is inside the band (3.22–3.24) with both rules:
  3.2332 (Bouzidi) and 3.2352 (damped CLI). St = 0.3009 is inside the band in every run. The
  peak lift is not: TRT moves the D = 40 value from 0.970 (regularized BGK with Bouzidi, §4.4)
  to 0.982–0.983, and D = 80 gives 0.9853–0.9855, 1.5% below the band (0.99–1.01). From D = 40
  to 80 it moves by only +0.003, so the shortfall is not under-resolution, and the two wall
  rules agree to 2e-4, so it is not the wall rule. Against the converged finite-element value on
  the benchmark's FEATFLOW page (C_l,max = 0.9859–0.9860, §4 "Reference values") the D = 80 runs
  differ by 0.05%: the band, not the solver, is off.
* At D = 80 both rules' ripple is flat between the two halves of the window, and damped CLI's
  is 30% below Bouzidi's.

These runs fix Re, so τ and the Mach number change together: the spread in C_d,max across τ at
D = 20 (3.31–3.38) is the same for every wall rule and is not a test of the wall's
τ-independence. §8.1 tests that.

Reproduce (32-bit build; `NSIM_2D2_RIPPLE=1` prints the ripple):

```bash
nsim study cylinder-2d2 --d 20,40 --walls cli-damped --collision trt --u 0.06 -o out/study-2d2
NSIM_2D2_RIPPLE=1 nsim study cylinder-2d2 --d 20 --walls cli --collision trt --u 0.0075 -o out/study-2d2
NSIM_2D2_RIPPLE=1 nsim study cylinder-2d2 --d 80 --walls cli-damped --collision trt --u 0.015 -o out/study-2d2  # about 30 min
```

### 8.5 Linear stability of the lag

The probes above find one mode by power iteration or a twin run. `nsim study spectrum` instead
builds the Jacobian of one step about a steady state, over the fluid populations and the lagged
wall history (`Lbm::state`), by central differences, and computes all its eigenvalues
(`src/linalg.rs`: Householder Hessenberg reduction, then shifted complex QR). The step is
quadratic in the populations at most, so the differences are exact to about 1e-12 in the 64-bit
build. Two geometries are offered: the closed box of §8.2 (`--sides corner|flat|all`) and a flat
channel of `--box` cells between two walls a distance q from the end cells, three cells long and
periodic along the walls (`--sides channel`), with an optional planar Poiseuille flow
(`--flow`, peak speed). The MMS annulus prints its spectrum at the converged state when
`NSIM_MMS_SPECTRUM` is set (`cli` swaps in plain CLI there, since its steady state is the same and
it does not converge on its own). The study reports the mass mode (the real eigenvalue nearest 1),
the leading eigenvalue apart from it, and the leading period-2 eigenvalue (|arg λ| > 0.9π). Rates
below are ln|λ| per step, TRT with Λ = 3/16, β fixed (`NSIM_CLI_LAG_SLOPE=0`) unless stated.

**Agreement with the probes.** In the 12 × 12 flat box at τ = 2, β = ¼, the spectrum gives
+3.13e-2 per step at q = 0.01 (probe: +0.031), unstable at q = 0.015 (+8.6e-3) and stable at
q = 0.02, the same threshold as the §8.3 table. The growing eigenvalue is real and negative: it is
the period-2 mode. On a 6-cell box with Bouzidi walls the spectral radius matches the power
iteration to 1e-4 (`spectrum_matches_power_iteration`).

**Flow along a flat wall does not drive the mode.** In the channel (width 12, q = 0.3, τ = 0.8)
plain CLI keeps |λ| = 1 to 4e-12 for Poiseuille flows up to u = 0.08, and the damped CLI and
Bouzidi rates (−7.32e-3) do not move with the flow. The u² growth of §8.2 needs a curved wall,
where the cut fractions vary along the boundary.

**In the annulus it is a single eigenvalue ∝ u².** At N = 16, τ = 0.8 (1,116 unknowns), plain
CLI has one eigenvalue near −1 whose rate scales as u_max²:

| Re | Plain CLI, period-2 rate | Mass mode rate |
| ---: | ---: | ---: |
| 0.5 | 3.16e-6 | 1.51e-6 |
| 1 | 1.260e-5 | 6.04e-6 |
| 2 | 4.993e-5 | 2.42e-5 |
| 4 | 1.940e-4 | 9.70e-5 |

At N = 24, Re = 2 it is 2.32e-5; the coefficient rate/u_max² is 0.022–0.023 on both grids, and
the N = 64 Lyapunov exponents of §8.2 give about 0.009. The mass mode also leaves 1 at a rate
∝ u² for every interpolated wall rule, Bouzidi included (2.36e-5 at N = 16, Re = 2 for all of
them): interpolation does not conserve mass with flow, which is why the MMS run corrects the
mass (§8.1). It is a slow drift of the mean density, not an oscillation. With the lag, the
period-2 mode is no longer the least damped: at N = 16, Re = 2, damped CLI (β = ¼ or the
default), β = 1 and Bouzidi all lead with a bulk mode near −3.55e-2, and at N = 24, Re = 5 the
damped period-2 rate is −2.97e-2 behind a bulk mode at −1.65e-2. At τ = 0.51 the damped and
Bouzidi leading rates are −1.95e-3 and −2.01e-3.

**How fast the lag damps the mode.** In the channel at q = 0.3, τ = 0.8, the period-2 rate is:

| β | width 6 | width 12 | width 24 |
| ---: | ---: | ---: | ---: |
| 0.05 | −1.89e-2 | −8.66e-3 | −3.49e-3 |
| ¼ | −7.31e-2 | −2.33e-2 | −6.67e-3 |
| 1 | −0.133 | −3.20e-2 | −7.86e-3 |

At β = 1 the rate falls as 1/H², like a diffusive mode: rate · H²/π² = 0.437 (width 12) and
0.443 (width 24). This staggered diffusivity is 0.146, 0.443 and 1.43 at τ = 0.6, 0.8 and 1.4,
about 4.4–4.8 ν, and identical to all printed digits for Λ = 1/12, 3/16, ¼ and 1. The
Λ-independence is exact: for modes uniform along the wall, the D2Q9 TRT populations summed over
each x-velocity group obey D1Q3 BGK at τ, whose odd part is the equilibrium one, so Λ drops out.

**The large-τ bound.** As τ → ∞ the bulk becomes free streaming. A period-2 wave meeting a wall
link of cut fraction q, with the lagged rule of §8.3, comes back with the reflection coefficient

R(λ) = [(1 − β) + β/λ + κλ] / (λ + κ),  R(−1) = −1 + 2β/(1 − κ),  1 − κ = 4q/(1 + 2q).

Plain CLI (β = 0) has R(−1) = −1: the neutral staggered invariant. The wave is damped at the wall
when |R(−1)| < 1, that is

0 < β < 4q/(1 + 2q),

with a dead-beat reflection, R(−1) = 0, at β = 2q/(1 + 2q). Bisecting the flat channel (width 12)
for the smallest stable q:

| τ | β = 0.01 | β = 0.05 | β = ¼ | β = 1 |
| ---: | ---: | ---: | ---: | ---: |
| 2 | q_c = β/27.3 | β/27.1 | β/25.9 | 0.052 |
| 4 | β/6.29 | β/6.21 | β/5.80 | 0.242 |
| 32 | β/4.15 | β/4.07 | β/3.67 | 0.463 |
| 1000 | 0.00251 | 0.0128 | 0.0713 | 0.4988 |
| τ → ∞, from the bound | 0.00251 | 0.0128 | 0.0714 | ½ |

Nothing is unstable for τ ≤ 1.7. The thresholds rise with τ to the bound, which is reached to
three digits at τ = 1000, so the bound is the worst case over τ for this geometry. It explains
the rest scans of §8.3:

* The default β = min(¼, 2q) is inside it for every q: 2q < 4q/(1 + 2q) for q < ½, and the full
  ¼ is used only from q = ⅛, above the 1/14 that ¼ needs.
* s = 4 leaves it for every q < 1/14, matching the failures at q = 0.02–0.06 for τ = 12–32.
* The full delay, β = 1, needs q > ½ and is unstable at large τ on every link with q < ½; at
  τ = 2 it already fails for q < 0.052.

The dead-beat value is not an optimum at finite τ. At q = 0.05 (dead-beat β = 0.091, bound 0.182)
the period-2 rate falls monotonically with β up to the bound at τ = 0.8 (−9.2e-3 at β = 0.02 to
−3.04e-2 at β = 0.19) and at τ = 2 (−1.08e-2 to −0.204); at τ = 1000 the leading rate is a bulk
mode at −5.5e-4 for every β ≤ 0.17 and turns positive at β = 0.19 (+1.80e-2).

What is not covered: the bound is derived and checked for a flat wall at rest; on curved walls
with flow it is checked only in the annulus spectra above, at N ≤ 24. The q-near-1 marginality
at τ = 0.505 (§8.3) is a small-ν effect outside this limit.

Reproduce (64-bit build, binary as in §8.3):

```bash
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG=0.25 target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 2 --q 0.01,0.015,0.02 --sides flat --box 12
target/f64/release/nsim study spectrum --walls cli --collision trt --tau 0.8 --q 0.3 --sides channel --box 12 --flow 0,0.02,0.04,0.08
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG=1 target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 0.6,0.8,1.4 --q 0.3 --sides channel --box 6  # also --box 12, 24
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG=0.25 target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 1000 --q 0.070,0.0713,0.072 --sides channel --box 12
for re in 0.5 1 2 4; do NSIM_MMS_SPECTRUM=cli target/f64/release/nsim study mms --n 16 --walls cli-damped --collision trt --tau 0.8 --re $re -o out/mms; done
```

## 9. Open items

* Steady lift in 2D-1 converges at order 1.7 only. The reference lies inside its GCI of 3.6%, but
  a D = 80 grid would narrow that bar (§4.2).
* In 32-bit floats the steady lift and the drag residual sit on a round-off floor (§4.2). Storing
  f_i − w_i would lower it.
* Peak lift in 2D-2 settles at 0.985 with TRT (D = 40 to 80 moves it by +0.003, §8.4). That is
  1.5% below the 1996 band but within 0.05% of the converged FEATFLOW finite-element value
  (0.9859–0.9860). Not yet compared: C_l,min (FEATFLOW −1.0206), the mean lift and the drag
  minimum, which the solver does not yet report.
* The drag error model (§4.5) covers 2D-1 with damped CLI walls at Re = 20 only. Re enters only
  through τ − ½ = 3ŪD/Re, so the coefficients should change with Re. The model is not fitted
  for Bouzidi walls, 2D-2 or lift.
* The forces of the demonstration scenarios are not verified against a reference. For the race
  car, the README gives a blockage study (C_d converges to about 1.0 per car length at 10%
  blockage) and a single grid check that moved C_d by 14%, so its drag is indicative only.
* Damped CLI with a fixed β is unstable at rest for small q at τ ≥ 2, and marginal for q ≥ 0.99
  at τ = 0.505 (§8.3). The large-τ bound β < 4q/(1 + 2q) (§8.5) is derived for a flat wall at
  rest; it is checked on curved walls with flow only in the N ≤ 24 annulus spectra.
* Ginzburg & d'Humières (2003) and Ginzburg et al. (2023, the LI+ family) have not been read
  against §8.2–8.3, and MGULI/MGDLI (Ginzburg et al. 2008), which do not support the staggered
  solution, have not been compared. The novelty of the partial lag depends on the 2023 paper
  (§8.3, "Prior-art search").
* Damped CLI is measured on 2D-2 at D = 20 to 80 (§8.4), but not on a moving body.
* The GPU solver has staircase walls only, so the studio does not reproduce §4's Bouzidi
  numbers. `tests/gpu.rs` checks it step for step against the CPU solver on staircase walls.

## References

* Ginzburg, I. & d'Humières, D. (2003). Multireflection boundary conditions for lattice
  Boltzmann models. *Physical Review E* 68, 066614.
* Ginzburg, I., Verhaeghe, F. & d'Humières, D. (2008). Two-relaxation-time lattice Boltzmann
  scheme: about parametrization, velocity, pressure and mixed boundary conditions.
  *Communications in Computational Physics* 3, 427–478.
* Ginzburg, I., Silva, G., Marson, F., Chopard, B. & Latt, J. (2023). Unified directional
  parabolic-accurate lattice Boltzmann boundary schemes for grid-rotated narrow gaps and curved
  walls in creeping and inertial fluid flows. *Physical Review E* 107, 025303.
* Marson, F., Thorimbert, Y., Latt, J. & Chopard, B. (2021). Enhanced single-node boundary
  condition for the lattice Boltzmann method. *Physical Review E* 103, 053308 (arXiv:2009.04604;
  author list and title as on arXiv, to be checked against the journal version).
* Zhao, J. (2026). Mesh-uniform power stability of two-relaxation-time vector lattice Boltzmann
  schemes with reversible boundaries. arXiv:2608.30253.
* Zhao, W. & Yong, W.-A. (2017). Single-node second-order boundary schemes for the lattice
  Boltzmann method. *Journal of Computational Physics* 329, 1–15.
* Ghia, U., Ghia, K. N. & Shin, C. T. (1982). *J. Comput. Phys.* 48, 387–411.
* FEATFLOW group, TU Dortmund. DFG flow around cylinder benchmark 2D-1, laminar case (Re = 20).
  https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html
  (reference values C_d = 5.57953523384, C_l = 0.010618948146, Δp = 0.11752016697).
* Nabh (1998). *On high order methods for the stationary incompressible Navier–Stokes
  equations.* Preprint 42/98, IWR, University of Heidelberg.
* Lehmann, M., Krause, M. J., Amati, G., Sega, M., Harting, J. & Gekle, S. (2022). Accuracy and
  performance of the lattice Boltzmann method with 64-bit, 32-bit, and customized 16-bit number
  formats. *Physical Review E* 106, 015308.
* Roache, P. J. (1994). Perspective: a method for uniform reporting of grid refinement studies.
  *Journal of Fluids Engineering* 116, 405–413.
* Roache, P. J. (1998). *Verification and Validation in Computational Science and Engineering.*
  Hermosa.
* Schäfer, M. & Turek, S., with F. Durst, E. Krause & R. Rannacher (1996). Benchmark
  computations of laminar flow around a cylinder. In E. H. Hirschel (ed.), *Flow Simulation with
  High-Performance Computers II*, Notes on Numerical Fluid Mechanics 48, 547–566. Vieweg.
  https://doi.org/10.1007/978-3-322-89849-4_39

Full references for the method are in [theory.md](theory.md#references).
