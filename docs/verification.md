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

| N | u₀ | steps | L2 (f32, f_i) | L2 (f32, f_i − w_i) | order | L2 (f64) | order |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 0.0800 | 67 | 2.215e-2 | 2.215e-2 | – | 2.215e-2 | – |
| 32 | 0.0400 | 270 | 5.485e-3 | 5.483e-3 | 2.01 | 5.485e-3 | 2.01 |
| 64 | 0.0200 | 1 079 | 1.371e-3 | 1.365e-3 | 2.01 | 1.375e-3 | 2.00 |
| 128 | 0.0100 | 4 315 | 3.146e-4 | 3.009e-4 | 2.18 | 3.417e-4 | 2.01 |
| 256 | 0.0050 | 17 260 | 5.699e-4 | 7.860e-5 | 1.94 | 8.541e-5 | 2.00 |
| 512 | 0.0025 | 69 039 | 8.270e-3 | 7.086e-4 | (floor) | 2.139e-5 | 2.00 |

The orders are those of the f_i − w_i column and of f64.

**Reading.** The scheme is second order, as the Chapman–Enskog analysis predicts, and in 64-bit
floats the order stays at 2.00 to the finest grid. 32-bit floats stop it at a round-off floor.

Until 0.6.5 the solver stored f_i, which is w_i plus a deviation of order u. A 32-bit float then
spends most of its 24 bits on the constant w_i, and the error stopped falling between N = 128 and
256 (the f_i column). The solver now stores f_i − w_i, as Lehmann et al. (2022) recommend, and
works in δρ = ρ − 1, so that nothing small is added to 1 and rounded. One more step mattered.
ρ and 1/ρ still round to within 6·10⁻⁸ of 1, so u = j/ρ (j the momentum) carries a relative
error of that size, and since the Taylor–Green density changes slowly it is the same in a cell
from step to step. In the equilibrium's linear term ρ·3c_i·u it made the collision gain or lose
that fraction of the momentum every step, and the error built up. The equilibrium now takes
3c_i·j for that term, which conserves the momentum exactly; u enters only the quadratic terms.
With the shift alone the N = 256 error was 3.3·10⁻⁴; with this step too it is 7.9·10⁻⁵. Computing
u = j − j·δρ/ρ instead gave the same accuracy but cost 9% of CPU throughput; the momentum form
costs nothing measurable (§7).

The 32-bit error now follows the 64-bit error to N = 256 and stops at N = 512. There a population
changes by about 5·10⁻⁶ of its deviation per step, about forty units in the last place of an f32,
and rounding each stored value (half a unit) is about 1% of that change. Storing f_i − w_i cannot help
with that. The 32-bit build is therefore good for errors down to about 10⁻⁴; the 64-bit build is
for convergence studies finer than that.

```bash
nsim study taylor-green --n 16,32,64,128,256,512 -o out/study-tg
cargo run --release --no-default-features --features f64 -- study taylor-green --n 16,32,64,128,256,512 -o out/study-tg64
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
runs at D = 20 and 40 used to end at the cap.

**Since 0.6.5 the 32-bit build stores f_i − w_i** (Lehmann et al. 2022; §2 gives the details),
and the 32-bit study now gives the 64-bit lift to 1·10⁻⁵ and drag to 2·10⁻⁵. The same Bouzidi
study in 32-bit floats, before and after:

| D | C_d (f_i) | C_l (f_i) | steps (f_i) | C_d (f_i − w_i) | C_l (f_i − w_i) | steps (f_i − w_i) | C_l (64-bit) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 5.8329 | 0.01430 | 28 891 | 5.8325 | 0.01424 | 20 040 | 0.01425 |
| 20 | 5.6284 | 0.01197 | 133 400 | 5.6283 | 0.01196 | 102 051 | 0.01196 |
| 40 | 5.5851 | 0.01109 | 336 042 | 5.5849 | 0.01125 | 274 701 | 0.01125 |

Every run now stops on the 10⁻⁷ test, and the Richardson lift is p = 1.69, 0.010937 (+2.99%),
GCI 3.53%, against the 64-bit 1.68, 0.01093, 3.6% (the unshifted 32-bit study gave p = 1.39 and
a GCI of 6.2%). The 64-bit build is still the one to use for grids finer than D = 40.

```bash
nsim study cylinder --d 10,20,40 --walls bouzidi -o out/study-cyl
```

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

Each cell update reads and writes nine populations. Memory bandwidth is not the only limit: skipping
the edge tests for interior cells made the kernel faster without changing its memory traffic.
On the development machine (Apple M4 Mac mini, 10 cores, 16 GB, 32-bit floats) the `cylinder`
scenario runs at 116 MLUPS (million lattice updates per second) on the CPU, median of five
20 000-step runs (107 to 120). The version without the interior fast path, run alternately with it,
had a median of 99 (96 to 100), and the two wrote identical `history.csv` files. Other programs were
using one to three cores at the time. Separate five-run sets of the new version had medians from 107
to 124, so compare versions only by alternating them. `examples/kernel_bench.rs` times the solver
without rendering or output. The GPU solver runs 400–609 MLUPS on the same machine. Adding the
curved-wall rules to the GPU kernel did not change its speed on `cylinder` (staircase walls): nine
alternating 40 000-step runs had medians of 830 MLUPS before (788 to 851) and 810 after (800 to
846), measured with the `preview` test of `tests/gpu.rs`, which also draws the picture.

Storing f_i − w_i (0.6.5, §2) costs nothing measurable. `examples/kernel_bench.rs` at its
defaults, eight alternating pairs of 3 × 400 steps: median 189 MLUPS against 193 before, a median
paired change of −0.8%, inside the noise (−7% to +1%). A first version that computed
u = j − j·δρ/ρ cost 9% in the same test. On the GPU (race car, `NOPARTS=1`, three alternating
runs) the medians are 860 and 856 MLUPS.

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
plain CLI is neutral, not growing, at every rest point tested here. (§8.7 has one exception
found later, a 3-cell gap at τ ≥ 16 with q ≲ 0.01 and a period of 6 along the wall.)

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
  The default lag removes this (§8.7). With its caps for q > ½, the exact spectra at τ = 0.505
  and 0.51 of the flat, corner and four-sided 8-cell boxes and the 8-cell channel at rest,
  q = 0.001 to 0.999, are all damped; the slowest is −1.3e-4 per step.

**The q-dependent lag (default).** The lag only acts on unsteady and period-2 signals, so β can
depend on q without changing the steady solution or its τ-independence. In the table above the
unstable q at large τ is roughly β/5 or below, so cli-damped now uses β = min(¼, s·q) with
s = 2, which keeps the full ¼ on every link with q ≥ ⅛. (Two further caps for q > ½, added
later, are in §8.7; the viscous one binds only for τ < 0.5156 and the 1 − q one only for q > ¾.) Rest scans, with a rate above 1e-8 per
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
perturbation-growth (Lyapunov) estimate with the current default (the caps of §8.7 included)
stays negative at N = 64 for τ = 0.505, 0.51 and 0.52 at Re = 10: −2.08e-4, −2.93e-4 and
−3.14e-4 per step (Re = 5: −2.16e-4 and −3.02e-4 at τ = 0.505 and 0.51). On 2D-2 at D = 20,
τ = 0.5045 (§8.4) the lift ripple stays flat: rms 1.19e-3 and 1.20e-3 in the two halves, max
5.3e-3, against 1.1e-3 and 4.7e-3 for a fixed β. The unsteady peaks move by 0.2% (C_d,max
3.3302) and 0.6% (C_l,max 0.9878), because the lag acts at order ∂f/∂t. Throughput on 2D-2 at
D = 20 is unchanged (142–147 MLUPS before, 148 after, same machine).

The fixed-β tables in this section and in §8.4 were measured before this change, with
β = ¼ on every link; `NSIM_CLI_LAG_SLOPE=0` reproduces them. `NSIM_CLI_LAG_TOP=0
NSIM_CLI_LAG_VISC=0` gives the s = 2 lag without the caps of §8.7.

Other variants were tried and rejected. Averaging the whole correction over two steps,
½(Δ_t + Δ_{t−1}), makes the staggered mode exactly neutral but is unstable at rest for
q ≤ 0.1 at τ = 0.52. Over-weighting the previous correction damps the staggered mode but blows
up within 500 steps at τ ≤ 0.55. Applying memory to the symmetric or antisymmetric part of the
correction alone is unstable. A halfway-term weight of ½ instead of ¼ is unstable at
τ = 0.505–0.51 for q ≥ 0.9 (+1.2e-3 to +2.2e-3 per step at τ = 0.505).

**Status of the claim.** Ginzburg, Verhaeghe & d'Humières (2008, §5.4–5.5) already identify the
staggered solution supported by bounce-back and CLI, give its invariants, and propose the full
delay (β = 1) to remove it. Ginzburg et al. (2023, §VI A 4) restate it for the LI+ family. Every
member with α̂ = 1 and β̂ = −β (bounce-back, CLI, CELI-UQ) supports the staggered invariant.
They see it as a ±j_x mode in an inclined Couette channel, and they remove it by averaging the
output over two steps. Their inertial tests note that CLI and MR1 "may not converge" at
intermediate and higher Re, and suggest the staggered solutions as a possible cause. So the
qualitative link between CLI, staggered modes and poor convergence with flow is prior art.

Against those two papers, five things here appear to be new:

1. a measured growth rate of the staggered mode under plain CLI, ∝ u_max², and its exact
   linear spectrum (§8.2, §8.5);
2. a partial lag β on the halfway term alone, which keeps CLI's steady state;
3. the small-q, large-τ instability that any fixed β > 0 has, and the bound
   β < 4q/(1 + 2q) that explains it (§8.5);
4. the q-dependent lag min(¼, 2q, 1 − q), which stays inside the all-frequency
   free-streaming bound β ≤ 4·min(q, 1 − q)/(1 + 2q) (§8.7);
5. the narrow-gap acoustic instability that a lag on q > ½ links has as τ → ½, with a
   threshold ∝ (τ − ½)/(2q − 1), and the viscous cap that removes it (§8.7).

The comparison with MGULI and MGDLI, which the 2008 and 2023 papers recommend because they do
not support staggered solutions, is in §8.6.

**Prior-art search, 2026-11-25.**

* **Ginzburg, Silva, Marson, Chopard & Latt (2023)**, read in full. The LI+ rule (their Eq. 21)
  combines post-collision populations at the boundary node with weights α̂ and β̂, and
  populations along the link with weights β and γ. The neighbour terms β and γ take a blend
  I(t)·(post-streaming) + (1 − I(t))·(pre-collision), and the pre-collision value at r_b is the
  post-streaming value one step earlier. So LI+ already contains a partial one-step lag. It is
  on the neighbour term (our κ·f*_ī(x_f + c_i)), not on the halfway term. It is introduced for
  locality and time accuracy, not to damp a mode, and its effect on the staggered branch is not
  analysed. The α̂ term is always taken at time t. In our notation, the I-lag replaces κ on the
  period-2 branch by κ(2I − 1). That changes the staggered mode's growth but does not remove the
  invariant at I = 1, and it moves the steady state off CLI's only when I varies in time.
  §8.6 measures it. Their stability criterion (Eq. 40) is for the time-independent class and
  does not cover a lagged α̂ term.
* **Zhao & Yong (2017)** build a single-node scheme by replacing a non-local population with the
  same node's value one step earlier, f_ī(x_F, t+1) ≈ f_ī(x_F, t), which makes it first-order in
  time. Marson et al. (2021, Eq. 13n) describe that lag. It is a full lag on a different term,
  used for locality, not to damp a mode. Together with the β = 1 delay of Ginzburg et al.
  (2008) and the I-blend of the 2023 paper, it means "use the previous step at the wall" is not
  new. Only the partial, q-dependent weight on the halfway term, its purpose and its bound can
  be.
* **Zhao (2026, arXiv:2608.30253)** proves rest-state power stability of TRT with halfway
  bounce-back and other reversible walls. It gives a counterexample showing that nonnegative
  interpolation weights do not guarantee stability. It treats neither CLI, nor period-2 modes,
  nor flow.

Not read:

* Ginzburg & d'Humières (2003), the paper that introduces CLI and multireflection;
* the 2008 TRT paper's later sections beyond §5;
* Marson's 2022 thesis (University of Geneva).

The 2023 paper cites all three for the staggered invariants and summarises them, so they are
unlikely to contain a lag on the halfway term. They have not been checked.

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
wall rule's residual near 1.5e-7 (5e-6 before the populations were stored as f_i − w_i, §2). The
L2 error at N = 32, τ = 0.55 is then within 1·10⁻⁶ (relative) of its 64-bit value.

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
measured window. It returns the peak-to-peak swing of a period-2 signal and hardly any of the
shedding (hundreds to thousands of steps per period).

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
  differ by 0.05% (damped CLI) and 0.07% (Bouzidi): the band, not the solver, is off.
* At D = 80 both rules' ripple is flat between the two halves of the window, and damped CLI's
  is 30% below Bouzidi's.

**The rest of the cycle.** `nsim study cylinder-2d2` also reports C_d,min, C_l,min and the
midpoints (max + min)/2, which is what FEATFLOW tabulates as the mean. TRT, Bouzidi walls, Ū as
in the table above; FEATFLOW level 6 (k = 1/200) for reference:

| D | C_d,min | C_l,min | (max + min)/2, C_d | (max + min)/2, C_l | time mean C_d | time mean C_l |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 3.2905 | −1.0500 | 3.3296 | −0.0181 | 3.3303 | −0.0189 |
| 40 | 3.1782 | −1.0164 | 3.2125 | −0.0171 | 3.2122 | −0.0180 |
| 80 | 3.1614 | −1.0197 | 3.1973 | −0.0172 | 3.1980 | −0.0180 |
| FEATFLOW | 3.1569 | −1.0206 | 3.1884 | −0.0173 | | |

At D = 80, C_l,min is within 0.09% of FEATFLOW and the lift midpoint within 1e-4. C_d,min is
0.14% above and C_d,max 0.41% above (3.2332 against 3.2200). FEATFLOW's drag is still rising
with the level (3.1958, 3.2122, 3.2200 on levels 4–6), so the drag gap is at least partly theirs.
The time means are over whole periods (between the first and last upward crossings of the lift
midline). They differ from the midpoints by about 1e-3, because the lift and drag cycles are not
symmetric.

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
(`src/linalg.rs`: Householder Hessenberg reduction, then shifted complex QR). The step divides
by the density, so it is not polynomial in the populations; the truncation error of the
differences is O(h²) ≈ 1e-12 at the step h = 1e-6 used, in the 64-bit build. Two geometries are
offered: the closed box of §8.2 (`--sides corner|flat|all`) and a flat channel of `--box` cells
between two walls a distance q from the end cells, three cells long and periodic along the walls
(`--sides channel`), with an optional planar Poiseuille flow (`--flow`, peak speed). The MMS
annulus prints its spectrum at the converged state when `NSIM_MMS_SPECTRUM` is set (`cli` swaps
in plain CLI there, since its steady state is the same and it does not converge on its own). The
study reports the mass mode (the real eigenvalue nearest 1), the leading eigenvalue apart from
it, and the leading period-2 eigenvalue (|arg λ| > 0.9π). Rates below are ln|λ| per step, TRT
with Λ = 3/16, β fixed (`NSIM_CLI_LAG_SLOPE=0`) unless stated.

**Agreement with the probes.** In the 12 × 12 flat box at τ = 2, β = ¼, the spectrum gives
+3.13e-2 per step at q = 0.01 (probe: +0.031), unstable at q = 0.015 (+8.6e-3) and stable at
q = 0.02, the same threshold as the §8.3 table. The growing eigenvalue is real and negative: it is
the period-2 mode. On a 6-cell box with Bouzidi walls the spectral radius matches the power
iteration to 1e-4 (`spectrum_matches_power_iteration`).

**Flow along a flat wall does not drive the mode.** In the channel (width 12, q = 0.3, τ = 0.8)
plain CLI keeps |λ| = 1 to 4e-12 for Poiseuille flows up to u = 0.08, and the damped CLI and
Bouzidi rates (−7.32e-3) do not move with the flow. A wall that is not aligned with a lattice
axis does drive it, straight or curved (see "Why it grows" below).

**In the annulus its rate is ∝ u².** At N = 16, τ = 0.8 (1,116 unknowns), plain CLI has one
growing mode near −1 whose rate scales as u_max². At every Re below it is a complex-conjugate
pair, not a real eigenvalue (at Re = 2, arg λ = ±(π − 8.5e-6)):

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

**Larger grids, by matrix-free Arnoldi.** `src/arnoldi.rs` finds the staggered mode alone from
Jacobian-vector products, by Arnoldi on (I − J)/2, which maps λ = −1 to the dominant
eigenvalue. At N = 16, Re = 2 it gives |λ| = 1.000049932693 against the dense 1.000049932694.
Plain CLI at τ = 0.8, Re = 5, with each residual ‖Jz − λz‖ ≤ 1e-11:

| N | unknowns | u_max | period-2 rate | rate/u_max² | λ |
| ---: | ---: | ---: | ---: | ---: | --- |
| 32 | 4,680 | 0.0601 | 7.313e-5 | 0.0203 | pair, ±(π − 2.0e-5) |
| 64 | 17,892 | 0.0300 | 8.295e-6 | 0.0092 | real |
| 128 | 72,288 | 0.0150 | 3.670e-7 | 0.0016 | real |

At N = 64 this confirms the Lyapunov exponent of §8.2 by an independent method (7.5e-6 in its
table, 8.30e-6 here). Plain CLI still grows at N = 128, but rate/u_max² is not constant in N:
it falls by 2.2× from N = 32 to 64 and by 5.6× from 64 to 128. So the growth is not a fixed
coefficient times u², and it depends on the grid's cut fractions. At N = 128 the next mode on
the branch is 1.8e-6 below the leading one, and a Krylov dimension of 500 is needed.

```bash
cargo build --release --no-default-features --features f64 --target-dir target/f64
for n in 32 64; do NSIM_MMS_ARNOLDI=cli target/f64/release/nsim study mms --n $n --walls cli-damped --collision trt --tau 0.8 --re 5 -o out/wp3; done
NSIM_ARNOLDI_KRYLOV=500 NSIM_MMS_ARNOLDI=cli target/f64/release/nsim study mms --n 128 --walls cli-damped --collision trt --tau 0.8 --re 5 -o out/wp3
```

**Why it grows.** At rest, plain CLI has λ = −1 exactly twice, semisimple, on the annulus at
N = 16, τ = 0.8. The two modes are global staggered-momentum fields, jx ∝ (−1)^x and
jy ∝ (−1)^y, of equal amplitude on every fluid cell, not wall modes. `src/perturb.rs` expands
the Jacobian in the signed flow strength s, J = J₀ + sJ₁ + s²J₂, and takes the eigenvalues that
leave −1 from the 2 × 2 matrix −I + sM₁ + s²M₂. Here M₁ = LᵀJ₁R and M₂ = LᵀJ₂R + LᵀJ₁SJ₁R, where
L and R span the left and right eigenspaces and S J₁R is found by one bordered solve. In the
annulus M₁ = 0 to 1.5e-12. M₂ has eigenvalues (−1.26379e-5 ± 2.40147e-6 i) per Re², which gives
the dense rates of the table above to 0.08%, 0.32%, 1.2% and 4.2% at Re = 0.5–4. Most of M₂
comes from J₁SJ₁. 91% comes from wall cells, as the difference of their interpolated-link rows
(+1.01e-4) and their other rows (−1.13e-4).

A straight wall drives the mode too. Take a channel of height 7.3 between parallel walls at
slope rise/16, periodic over 16 cells, at τ = 0.8. The flat wall (rise 0) stays at |λ| = 1 to
4e-12. At rise 5, M₁ has a real pair ±4.0e-3 per unit peak speed, so the rate grows ∝ u: 5.6e-5
at a target peak of 0.02, peak 0.0139. On the diagonal (rise 16), every link has the same cut
fraction. With the walls placed so that M₁ = 0, the rate is ∝ u² with M₂ = 0.170 per u_max²,
7.8 times the annulus coefficient (0.0219). So the growth needs a wall that the lattice cuts
obliquely, not curvature or varying q. It is ∝ u² only when a symmetry removes the first-order
term, as in the annulus. The second-order prediction matches the dense spectra to 1.1% at
u = 0.04 in every channel (`paper/predictions.md`, WP1).

```bash
cargo build --release --no-default-features --features f64 --target-dir target/f64 --examples
target/f64/release/examples/wp1_shift 16 0.8 0.5
target/f64/release/examples/wp1_channel_shift 16 7.3 16 -3.65 0.8 0.005
```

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

* The default β = min(¼, 2q, 1 − q) is inside it for every q: 2q < 4q/(1 + 2q) for q < ½, and
  the full ¼ is used only from q = ⅛, above the 1/14 that ¼ needs. (The 1 − q cap is for the
  low-frequency bound of §8.7 on q > ½; at q < ½ it never binds.)
* s = 4 leaves it for every q < 1/14, matching the failures at q = 0.02–0.06 for τ = 12–32.
* The full delay, β = 1, damps the period-2 wave only for q > ½, and is unstable at large τ on
  every link with q < ½; at τ = 2 it already fails for q < 0.052. For q > ½ it breaks the
  low-frequency bound of §8.7, which it meets only at q = ½.

The dead-beat value is not an optimum at finite τ. At q = 0.05 (dead-beat β = 0.091, bound 0.182)
the period-2 rate falls monotonically with β up to the bound at τ = 0.8 (−9.2e-3 at β = 0.02 to
−3.04e-2 at β = 0.19) and at τ = 2 (−1.08e-2 to −0.204); at τ = 1000 the leading rate is a bulk
mode at −5.5e-4 for every β ≤ 0.17 and turns positive at β = 0.19 (+1.80e-2).

What is not covered: the bound is derived for a flat wall at rest. On curved walls with flow it
is checked in the annulus spectra above, at N ≤ 24, and by the Lyapunov exponents of §8.6 at
N = 64 and 128. The q-near-1 growth at τ = 0.505 (§8.3) is a small-ν effect outside this limit;
§8.7 explains and removes it.

Reproduce (64-bit build, binary as in §8.3):

```bash
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG=0.25 target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 2 --q 0.01,0.015,0.02 --sides flat --box 12
target/f64/release/nsim study spectrum --walls cli --collision trt --tau 0.8 --q 0.3 --sides channel --box 12 --flow 0,0.02,0.04,0.08
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG=1 target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 0.6,0.8,1.4 --q 0.3 --sides channel --box 6  # also --box 12, 24
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG=0.25 target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 1000 --q 0.070,0.0713,0.072 --sides channel --box 12
for re in 0.5 1 2 4; do NSIM_MMS_SPECTRUM=cli target/f64/release/nsim study mms --n 16 --walls cli-damped --collision trt --tau 0.8 --re $re -o out/mms; done
```

### 8.6 Against MGULI and MGDLI

Ginzburg et al. (2008, §5.4) and Ginzburg et al. (2023) recommend the corrected linear
interpolations MGULI and MGDLI where CLI's staggered invariant is a concern, because they do
not support it. Both are in the code for comparison (`--walls mguli|mgdli|mgli`; `mgli` uses
MGULI for q < ½ and MGDLI for q ≥ ½, as the 2008 paper suggests). They take the halfway value
and the interpolation from the current step and add a correction built from the previous
step's pre-collision populations at the boundary node (`Lbm::needs_pre`). MGULI uses α̂ = 2q,
MGDLI α̂ = 1/(2q), with K̂⁻ = 1 − α̂ in both, so at a steady state the correction vanishes and
all three share CLI's solution.

**Steady accuracy is identical.** In the manufactured annulus (§8.1, Re = 5) MGLI and damped
CLI agree to four or more digits at every N and τ, as they must: N = 32 to 256 at τ = 0.8 give
L2 4.372e-2, 2.013e-2, 3.199e-3 and 7.416e-4 for both, and at N = 128 both hold
L2 = 3.2124e-3 from τ = 0.505 to 0.6 and 3.143e-3–3.310e-3 up to τ = 2. On the rotating-wall
Couette flow below the two are equal to all printed digits as well.
`mgli_family_has_cli_steady_state` checks the populations of all three variants against CLI's
to 1e-10.

**Damping at rest is complementary.** In the flat channel at rest (width 12, TRT,
Λ = 3/16), period-2 rate per step:

| q | MGULI, τ = 0.8 | MGDLI, τ = 0.8 | MGLI, τ = 0.8 | damped CLI, τ = 0.8 | MGLI, τ = 2 | damped CLI, τ = 2 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.1 | −3.52e-2 | +1.51 | −3.52e-2 | −2.74e-2 | −0.263 | −9.87e-2 |
| 0.3 | −2.90e-2 | +0.325 | −2.90e-2 | −2.33e-2 | −7.65e-2 | −5.83e-2 |
| 0.45 | −1.30e-2 | +2.68e-2 | −1.30e-2 | −2.13e-2 | −1.71e-2 | −4.68e-2 |
| 0.5 | 0 | 0 | 0 | −2.09e-2 | 0 | −4.45e-2 |
| 0.55 | +2.11e-2 | −1.14e-2 | −1.14e-2 | −2.05e-2 | −1.44e-2 | −4.26e-2 |
| 0.7 | +0.125 | −2.23e-2 | −2.23e-2 | −1.95e-2 | −4.08e-2 | −3.85e-2 |
| 0.9 | +0.279 | −2.62e-2 | −2.62e-2 | −1.03e-2 | −5.91e-2 | −1.37e-2 |

(0 means |λ| = 1 to 2e-11.) Each corrected branch is unstable on the wrong side of q = ½, so
the switch is not optional. At q = ½ both reduce to halfway bounce-back, which carries the
staggered mode undamped: MGLI leaves it exactly neutral at every τ from 0.505 to 8, while
damped CLI damps it there most strongly. Damped CLI is weakest at the two ends, where the cap
min(2q, 1 − q) reduces the lag; MGLI is weakest near q = ½. On a curved wall the cut fractions
spread over (0, 1), so each rule has some links on its weak side.

**With flow on a curved wall both are damped.** Perturbation-growth (Lyapunov) exponents per
step on the annulus, the same runs as §8.2:

| N | Re | τ | MGLI | damped CLI | Bouzidi |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5 | 0.505 | −6.35e-5 | −2.16e-4 | −6.35e-5 |
| 64 | 5 | 0.8 | −3.25e-3 | −3.52e-3 | −3.09e-3 |
| 64 | 20 | 0.505 | −6.35e-5 | −1.92e-4 | −6.35e-5 |
| 64 | 20 | 0.8 | −3.43e-3 | −3.38e-3 | −3.21e-3 |
| 128 | 5 | 0.505 | −3.57e-5 | −4.84e-5 | −3.57e-5 |
| 128 | 5 | 0.8 | −1.05e-3 | −1.06e-3 | −1.06e-3 |
| 128 | 20 | 0.505 | −3.94e-5 | −5.21e-5 | −3.94e-5 |
| 128 | 20 | 0.8 | −9.14e-4 | −1.14e-3 | −9.19e-4 |

Plain CLI is +5.7e-6 at N = 64, Re = 5 (§8.2). All three stable rules are negative at every
point, so the large-τ bound of §8.5, which is derived for a flat wall at rest, is not violated
by curvature or flow at these settings. MGLI and Bouzidi share the same rate at τ = 0.505, so
their leading mode there is a bulk mode. Damped CLI's estimate is more negative at τ = 0.505;
these are 60,000-step estimates (`NSIM_MMS_MAX_STEPS`), not converged exponents, so only their
sign is claimed. (Before the viscous cap of §8.7 damped CLI was the least damped of the three at
N = 128, τ = 0.505: −1.35e-5 at Re = 5.)

**The I-lag does not replace the halfway lag.** The LI+ family (Ginzburg et al. 2023) lags
the neighbour term, not the halfway term (§8.3, "Prior-art search"). Applied to CLI with
`NSIM_CLI_NB_LAG` = ½ or 1, it damps the staggered mode for q > ½ (−1.3e-2 to −4.3e-2 per
step at τ = 0.8–2) but makes it grow for q < ½ (+0.10 to +0.21 per step at q = 0.1), at every
τ tried. q = ½ stays neutral.

**Cost.** MGLI reads the previous step's pre-collision populations at each boundary node, a
second history array beside the post-collision one; damped CLI stores one value per wall link.
On the 2D-2 cylinder at D = 20 both run within the spread of plain CLI (§8.4).

In short: damped CLI and MGLI give the same steady solutions and both remove the instability
with flow. MGLI damps more near the ends of q and leaves q = ½ neutral; damped CLI damps
q = ½ hardest and is weakest near q → 0 and q → 1. Damped CLI does not need the switch at q = ½,
whose two branches each blow up on the other side.

Reproduce (64-bit build):

```bash
for w in mguli mgdli mgli cli-damped; do target/f64/release/nsim study spectrum --walls $w --collision trt --tau 0.8,2 --q 0.1,0.3,0.45,0.5,0.55,0.7,0.9 --sides channel --box 12; done
NSIM_MMS_LYAP=1 NSIM_MMS_TRACE=1 NSIM_MMS_MAX_STEPS=60000 target/f64/release/nsim study mms --n 64 --walls mgli --collision trt --tau 0.505 --re 5 -o out/mms-lyap
NSIM_CLI_NB_LAG=1 target/f64/release/nsim study spectrum --walls cli --collision trt --tau 0.52,0.8,2 --q 0.1,0.3,0.5,0.7,0.9 --sides channel --box 12
```

### 8.7 Links with q near 1, and τ near ½

**The acoustic bound.** The large-τ analysis of §8.5 looks at the period-2 wave alone. Taking
the same free-streaming reflection coefficient over every frequency, λ = e^{iω},

R(e^{iω}) = [(1 − β) + β e^{−iω} + κ e^{iω}] / (e^{iω} + κ),

R(1) = 1 at every β (mass is conserved at rest), and |R| ≤ 1 for all ω exactly when

0 ≤ β ≤ 4·min(q, 1 − q)/(1 + 2q).

For q < ½ this is the period-2 bound of §8.5, reached at ω = π. For q > ½, where κ < 0, low
frequencies are the first to exceed |R| = 1 (with β 2% above the bound, |R| peaks at ω/π = 0.09,
0.037, 0.022 and 0.006 at q = 0.6, 0.8, 0.9 and 0.99): the lag pumps long sound waves on links
whose wall lies near the next cell. β = ¼ violates it for q > 5/6, and the old default min(¼,
2q) has no cap there. The current default min(¼, 2q, 1 − q) is inside it for every q, since 1 −
q < 4(1 − q)/(1 + 2q) when q < 3/2.

This explains the marginal growth of §8.3 at q = 0.99, τ = 0.505. In the flat channel at rest,
τ = 0.505, leading rate per step for three versions of the default:

| width | lag | q = 0.9 | q = 0.95 | q = 0.99 | q = 0.999 |
| ---: | --- | ---: | ---: | ---: | ---: |
| 4 | min(¼, 2q) | +1.45e-3 | +1.80e-3 | +2.06e-3 | +2.12e-3 |
| 4 | min(¼, 2q, 1 − q) | +3.42e-5 | −2.84e-4 | −6.14e-4 | −3.98e-4 |
| 4 | default (with the viscous cap below) | −3.76e-4 | −3.35e-4 | −6.14e-4 | −3.98e-4 |
| 8 | min(¼, 2q) | +4.25e-4 | +6.52e-4 | +8.28e-4 | +8.66e-4 |
| 8 | min(¼, 2q, 1 − q) | −5.70e-5 | −1.19e-4 | −1.87e-4 | −1.74e-4 |
| 8 | default | −1.39e-4 | −1.30e-4 | −1.87e-4 | −1.74e-4 |
| 12 | min(¼, 2q) | +1.14e-4 | +2.11e-4 | +2.88e-4 | +3.09e-4 |
| 12 | min(¼, 2q, 1 − q) | −4.65e-5 | −6.77e-5 | −9.10e-5 | −9.71e-5 |
| 12 | default | −7.47e-5 | −7.13e-5 | −9.10e-5 | −9.71e-5 |

(`NSIM_CLI_LAG_TOP=0 NSIM_CLI_LAG_VISC=0` gives the first row of each group, `NSIM_CLI_LAG_VISC=0`
the second.) The growing eigenvalue has arg λ ≈ ±0.12π, ±0.065π and ±0.045π at widths 4, 8
and 12: a period of 2H/c_s, the round trip of sound across the gap, not the staggered mode.
The 1 − q cap alone leaves one case growing, q = 0.9 in the 4-cell gap, inside the acoustic
bound (β = 0.1 against 0.143). That is the next limit.

**τ → ½.** The free-streaming bound is the large-τ worst case. In the other limit it is not
enough. As τ → ½ the bulk loses its viscous damping of sound, and for q > ½ a lag well inside
the acoustic bound still makes the gap modes grow.

*Reduction to D1Q3.* For modes that are uniform along a flat wall (wavenumber k = 0 along it),
the D2Q9 TRT channel is exactly D1Q3 BGK at the same τ, whatever Λ is: summing the populations
over each value of the wall-normal velocity gives D1Q3 weights ⅔, ⅙, ⅙ with c_s² = ⅓, the only
odd moment is the conserved momentum, and every link of a flat wall has the same q, so rule (2)
maps unchanged. `gapmodes` builds this map, of dimension 3w + 2 for a w-cell gap. Its
eigenvalues lie in the D2Q9 spectrum to 1e-10 (widths 3, 4 and 12, Λ = 1/12, 3/16 and 1).

*Thresholds.* The smallest fixed β that makes the channel grow, from D1Q3 bisection over every
width 2–24, with the width that sets it and C = β_c(2q − 1)/(τ − ½):

| q | τ = 0.5001 | τ = 0.501 | τ = 0.505 | τ = 0.51 | τ = 0.5156 | τ = 0.52 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.55 | 0.679 (10; 679) | 0.722 (5; 72) | 0.820 (3; 16.4) | 0.904 (2; 9.0) | 0.972 (2; 6.2) | none below 1 |
| 0.6 | 0.385 (11; 770) | 0.455 (5; 91) | 0.595 (3; 23.8) | 0.699 (3; 14.0) | 0.792 (3; 10.2) | 0.845 (2; 8.4) |
| 0.65 | 0.134 (9; 403) | 0.241 (5; 72) | 0.416 (3; 25.0) | 0.532 (3; 16.0) | 0.630 (3; 12.1) | 0.695 (3; 10.4) |
| 0.7 | 0.0198 (5; 79) | 0.113 (4; 45) | 0.287 (3; 23.0) | 0.405 (3; 16.2) | 0.504 (3; 12.9) | 0.569 (3; 11.4) |
| 0.8 | 0.00403 (4; 24.2) | 0.0376 (4; 22.6) | 0.149 (3; 17.9) | 0.248 (3; 14.9) | 0.336 (3; 12.9) | 0.395 (3; 11.9) |
| 0.9 | 0.00215 (3; 17.2) | 0.0208 (3; 16.7) | 0.0935 (3; 15.0) | 0.169 (3; 13.5) | 0.240 (3; 12.3) | 0.290 (3; 11.6) |
| 0.95 | 0.00172 (3; 15.5) | 0.0169 (3; 15.2) | 0.0779 (3; 14.0) | 0.144 (3; 12.9) | 0.208 (3; 12.0) | 0.254 (3; 11.4) |
| 0.99 | 0.00149 (3; 14.6) | 0.0146 (3; 14.3) | 0.0686 (3; 13.4) | 0.128 (3; 12.6) | 0.187 (3; 11.8) | 0.230 (3; 11.3) |
| 0.999 | 0.00144 (3; 14.4) | 0.0142 (3; 14.2) | 0.0667 (3; 13.3) | 0.125 (3; 12.5) | 0.183 (3; 11.7) | 0.225 (3; 11.2) |

Full D2Q9 confirms these: at 0.995 and 1.005 times the D1Q3 value it is damped and growing, at
the extreme cells (2, 0.55, 0.5156), (3, 0.8, 0.5156), (2, 0.6, 0.52), (3, 0.9, 0.52) and
(11, 0.6, 0.5001) as (width, q, τ), and in six narrow cases with 8 and 16 cells along the walls as
well as 3. So in gaps this narrow, modes with k ≠ 0 along the wall do not cross first. An earlier version of this table, bisected
in D2Q9 over widths 2, 3, 4, 12 and 24 only (4–24 at τ = 0.52), was off by up to 1.7%.

For q < ½ nothing changes: β_c is 0.84–0.98 at q = 0.1 and 0.3 for every τ here (widths 4,
12 and 24), far above ¼. For q ≥ 0.8 the narrowest gaps, widths 3 and 4, set the threshold and
β_c is nearly proportional to τ − ½. C = β_c(2q − 1)/(τ − ½) is 11.2 or more for q ≥ 0.7. Below
q = 0.7 it is not the right scaling (see below) and falls to 6.2 at q = 0.55, τ = 0.5156, where
β_c = 0.97 is far above the default lag.

*Why, and wide gaps.* A gap mode uniform along the wall is a 1D sound wave between two walls.
One wall's reflection R_wall follows from the two D1Q3 bulk roots at each λ, and a channel mode
satisfies R_wall²(z_r/z_l)^H = 1 exactly, with H = w − 1 + 2q (checked against the dense
eigenvalue to 1e-8). At low frequency ln|R_wall| = a(β, q, τ)ω² + O(ω⁴), and the bulk attenuates
the wave by ln|z_l/z_r| = (2ν/c_s³)ω² + O(ω⁴) per cell of gap, there and back. For the
fundamental, ω = πc_s/H, the ω² cancels and the threshold is

a(β_c, q, τ) = νH/c_s³.

As τ → ½, ∂a/∂β at β = 0 is (q − ⅔)(q + ½)/c_s, a fit to 10⁻⁶ at eleven q from 0.05 to 0.999
that is not yet derived. So for q > ⅔ the linear threshold is
β_c ≈ (τ − ½)H/((q − ⅔)(q + ½)), and a is convex in β, which lowers it. For q < ⅔ the lag damps
the fundamental, and those gaps cross through another mode. Solving a(β_c) = νH/c_s³ with the full
a(β) predicts the exact D1Q3 threshold to 1.3–1.8% at width 24, 0.3–0.5% at 48 and 0.08–0.11% at
96, at q = 0.9 and 0.99 and τ = 0.501 and 0.505. At those widths the crossing mode is the
fundamental, |arg λ| = 0.994–0.999 πc_s/H. β_c grows with the gap. C is 43.9–57.5 at width 24,
76.7–105.9 at 48 and 130.3–191.3 at 96. Full D2Q9 confirms the k = 0 thresholds at widths 24
and 48 for all four cases, and at 96 for three of them.

*A wall-local mode.* The fourth case at width 96 (q = 0.9, τ = 0.505) grows in D2Q9 below the
k = 0 threshold of 0.814. The crossing mode there has k ≠ 0 along the wall. `gapmodes` also
builds the exact D2Q9 TRT channel map at any wavenumber k along the wall (a Bloch map; it matches
the dense lattice to 1e-10). Its thresholds β_c(k) at q = 0.9, τ = 0.505, for k/π = 0, 1/12,
1/6, 1/4, 1/3, 5/12 and 1/2:

| width | 0 | 1/12 | 1/6 | 1/4 | 1/3 | 5/12 | 1/2 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 0.096 | 0.137 | 0.239 | 0.365 | 0.453 | 0.557 | 0.652 |
| 24 | 0.296 | 0.457 | 0.623 | 0.718 | 0.683 | 0.686 | 0.706 |
| 48 | 0.498 | 0.715 | 0.862 | 0.722 | 0.683 | 0.686 | 0.706 |
| 96 | 0.814 | none below 1 | 0.866 | 0.722 | 0.683 | 0.686 | 0.706 |

The dip near k/π = 1/3 is the same at widths 24, 48 and 96 (0.6827 at k/π = 1/3). It is a mode bound to one wall, so the
threshold stops growing with the gap at about 0.68 (C ≈ 109), far above the default 0.05 there.
At q = 0.99, τ = 0.501 the same branch is width-independent from k/π = ¼ upward (0.339,
0.363, 0.413, … at widths 48 and 96) and lies above the k = 0 threshold, which crosses first at
both widths. The narrowest gaps, at k = 0, set the limit.

**The viscous cap (default).** On links with q > ½ the default lag is also capped at

β ≤ 8(τ − ½)/(2q − 1),

which keeps the default lag at least a factor 1.68 below every threshold of the table (closest
at q = 0.8, τ = 0.5156, width 3, where the cap and 1 − q bind together). The cap is below min(¼, 1 − q) only when
8(τ − ½) < max_q (2q − 1)·min(¼, 1 − q) = ⅛, that is for τ < 0.5156. Every result above that
τ, including the 2D-2 runs at τ = 0.518 and all of §8.5, is unchanged. `NSIM_CLI_LAG_VISC=0`
drops the cap, and `NSIM_CLI_LAG_VISC=c` sets its coefficient. With the cap, in the channel at
rest over widths 2, 3, 4, 6, 8, 12 and 24, τ = 0.5001, 0.501, 0.502, 0.505, 0.51 and 0.52, and
q = 0.55 to 0.999, all 336 cases are damped with 3 cells along the walls, as are Bouzidi and MGLI at the same points. The
slowest rate is then a bulk mode, ∝ ν:

| τ | 0.5001 | 0.501 | 0.502 | 0.505 | 0.51 | 0.52 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| damped CLI, slowest leading rate | −4.44e-7 | −4.45e-6 | −9.05e-6 | −2.25e-5 | −4.55e-5 | −5.78e-5 |
| Bouzidi and MGLI | −5.26e-7 | −5.26e-6 | −1.05e-5 | −2.63e-5 | −5.26e-5 | −1.05e-4 |
| damped CLI, slowest period-2 rate | −2.46e-6 | −1.90e-5 | −2.98e-5 | −4.44e-5 | −5.26e-5 | −5.78e-5 |
| Bouzidi and MGLI, period-2 | −2.79e-6 | −2.78e-5 | −5.54e-5 | −1.37e-4 | −2.71e-4 | −5.27e-4 |

The price of the two caps is a weaker lag near q = 1. The slowest period-2 decay is always
q = 0.999 in the 24-cell gap, where 1 − q leaves almost no lag: 3 to 9 times slower than
Bouzidi's at τ = 0.505–0.52. It is still damped; plain CLI leaves it neutral.

The rest scans of §8.3 used the lag before the 1 − q cap. With the full default, the exact
spectra of the flat, corner and four-sided 8-cell boxes and the 8-cell channel at τ = 0.52,
0.6, 0.8, 1, 2, 4, 8 and 32, q = 0.001 to 0.999, are all damped (544 cases; slowest −1.9e-4 per
step, the channel at τ = 0.52, q = 0.999).

*An exception: the 3-cell gap at large τ.* None of those scans had the 3-cell channel with a
period of 6 or more along the wall. The default lag is scanned with the Bloch map over
k = πj/24, j = 0–24, at widths 2, 3 and 4, 20 values of q from 0.001 to 0.999, and 13 values
of τ from 0.5001 to 32. Of the 19,500 cases, 2 grow: width 3, τ = 32, q = 0.001 and 0.005. At widths 5, 6, 8, 12 and
24 none of 32,500 grow (slowest −4.44e-7, the k = 0 bulk mode at width 24, q = 0.999,
τ = 0.5001).
The dense lattice with 6 cells along the walls agrees. At q = 0.001, τ = 100 and Λ = 3/16 it
grows at +3.92e-3 per step with plain CLI and at +5.26e-3 with the default lag. The mode has λ ≈ ±i,
at k/π ≈ 0.31–0.36. It appears only at width 3 (7, 9, 10, 11 and 15 are damped), for q ≲ 0.01,
and from τ = 16 (τ = 8 is damped). Plain CLI grows there at every Λ (+3.59e-3 to +4.48e-3 for Λ = ¼, 3/16 and 1/12), so the lag
does not cause it. The lag does make it faster, at +4.93e-3 to +5.81e-3. Bouzidi, MGULI and MGLI
are damped there, and MGDLI diverges (+6.35 per step). At q = 0.01 plain CLI is neutral (3e-11).
The damped rule there is damped at Λ = 3/16 but grows at +5.8e-4 at Λ = 1/12. A wall within
1% of a cell from the fluid node, in a 3-cell gap, at τ ≥ 16, is far outside the usual range.
But it is a counterexample to "damped at every rest configuration", and the rule should not be
used there.

Reproduce (64-bit build):

```bash
for w in 4 8 12; do NSIM_CLI_LAG_TOP=0 NSIM_CLI_LAG_VISC=0 target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 0.505 --q 0.9,0.999 --sides channel --box $w; done
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG=0.01 target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 0.501 --q 0.8,0.99 --sides channel --box 3
target/f64/release/examples/wp2_wide table
target/f64/release/examples/wp2_wide 24 48 96
target/f64/release/examples/wp2_gain
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG_TOP=0 NSIM_CLI_LAG_VISC=0 target/f64/release/examples/wp2_wide d2q9 0 24 48 96
for w in 48 96; do target/f64/release/examples/wp2_wide kscan $w 0.9 0.505 12; target/f64/release/examples/wp2_wide kscan $w 0.99 0.501 12; done
target/f64/release/examples/wp2_wide default-k 2 3 4
target/f64/release/examples/wp2_wide default-k 5 6 8 12 24
target/f64/release/examples/wp2_wide rules 3 0.001 100 6
for w in 2 3 4 6 8 12 24; do target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 0.5001,0.501,0.502,0.505,0.51,0.52 --q 0.55,0.6,0.7,0.8,0.9,0.95,0.99,0.999 --sides channel --box $w; done
for s in flat corner all channel; do target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 0.505,0.51,0.52,0.6,0.8,1,2,4,8,32 --q 0.001,0.005,0.01,0.02,0.05,0.1,0.125,0.25,0.4,0.5,0.6,0.75,0.83,0.9,0.95,0.99,0.999 --sides $s --box 8; done
```

### 8.8 A moving wall and a second body

**Moving walls.** `Lbm::set_wall_velocity` gives every cut link the wall velocity u_w where it
crosses the wall, and each rule adds its own multiple of 6w_i(c_i·u_w): 1 for halfway
bounce-back, Bouzidi at q < ½ and MGULI; 1/(2q) for Bouzidi at q ≥ ½ and MGDLI; 2/(1 + 2q) for
CLI and damped CLI. The lag needs no term of its own: it acts on the difference of two halfway
values, and u_w is steady.

The check is circular Couette flow in the annulus of §8.1 (`NSIM_MMS_COUETTE=1`), with the
inner wall rotating at speed U and the outer wall at rest. u_θ = Ar + B/r is exact; with p = 0
the force is the centripetal −u_θ²/r r̂. Re = 5 uses U and the gap. L2 of the velocity relative
to U:

| N | damped CLI (= MGLI) | Bouzidi |
| ---: | ---: | ---: |
| 32 | 1.584e-2 | 2.387e-2 |
| 64 | 1.381e-3 | 1.124e-3 |
| 128 | 3.410e-4 | 4.635e-4 |
| 256 | 5.211e-5 | 1.369e-4 |

(τ = 0.8.) MGLI agrees with damped CLI to all printed digits, as it must at a steady state.
At N = 128:

| τ | 0.51 | 0.6 | 0.8 | 1 | 1.4 | 2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| damped CLI | 3.697e-4 | 3.659e-4 | 3.410e-4 | 3.301e-4 | 6.137e-4 | 1.778e-3 |
| Bouzidi | 3.592e-4 | 2.965e-4 | 4.635e-4 | 8.551e-4 | 1.866e-3 | 3.826e-3 |

At fixed Re the wall speed rises with τ (U = 0.075 at τ = 2), so the large-τ rise of both
columns includes a Mach-number error. At τ = 2 damped CLI's error is half of Bouzidi's. Plain CLI
does not converge here, as in §8.2.

**A rotating cylinder.** 2D-2 at D = 20, Ū = 0.03 (τ = 0.518), TRT, with the cylinder turning
counter-clockwise at surface speed αŪ (`NSIM_2D2_ROTATE=α`). The forces are the momentum
exchange on the moving wall, with no correction for the wall's own momentum, so they compare
the rules with each other, not with a reference. "Ripple" is the period-2 part of the lift
(`NSIM_2D2_RIPPLE=1`): half the second difference of the recorded lift, which passes the
step-to-step mode and hardly any of the shedding, as rms and maximum over the record. The rms
of the two halves of the record is given where they differ.

| α | Rule | C_d,max | C_l,max | St | Ripple rms | Ripple max |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 0 | Bouzidi | 3.3124 | 0.9736 | 0.2997 | 6.79e-5 | 2.50e-4 |
| 0 | CLI | 3.3166 | 0.9776 | 0.2997 | 1.11e-4 | 4.05e-4 |
| 0 | damped CLI | 3.3166 | 0.9777 | 0.2997 | 4.48e-5 | 1.84e-4 |
| 1 | Bouzidi | 3.3097 | 4.7158 | 0.3042 | 7.18e-5 | 3.15e-4 |
| 1 | CLI | 3.3289 | 4.7392 | 0.3041 | 3.20e-2 (4.07e-2, then 1.97e-2) | 5.30e-2 |
| 1 | damped CLI | 3.3132 | 4.7153 | 0.3041 | 4.53e-5 | 1.71e-4 |

With the wall turning, plain CLI's staggered mode is driven: its lift ripple is 700 times
damped CLI's, 0.7% of C_l, and C_l,max is 0.5% above the other two. Damped CLI's ripple is the
same as at α = 0, and it agrees with Bouzidi to 0.1% in C_d,max and 0.01% in C_l,max. The
period-2 content of plain CLI's lift halves over the record, so at this τ it is a forced
transient, not a growing mode.

**A second body.** A NACA 0012 at 20° incidence replaces the cylinder (`NSIM_2D2_BODY=naca:0012:20`),
chord 2D = 40 cells, quarter chord at the cylinder centre, Ū = 0.03, forces normalised by D
as for the cylinder. Its trailing edge has links with q near 0 and 1 that the cylinder lacks.

| Rule | C_d,max | C_l,max | St | Ripple rms |
| --- | ---: | ---: | ---: | ---: |
| staircase | 1.9053 | 3.0639 | 0.3745 | 1.31e-4 |
| Bouzidi | 1.9138 | 2.9928 | 0.3745 | 8.59e-5 |
| CLI | 1.9156 | 2.9981 | 0.3744 | 1.41e-4 |
| damped CLI | 1.9156 | 2.9980 | 0.3744 | 6.77e-5 |
| MGLI | 1.9158 | 2.9978 | 0.3744 | 8.42e-5 |

The ripple of every rule is flat across the two halves. The three CLI-based rules agree to
0.01%, and they differ from Bouzidi by 0.1% in drag and 0.2% in lift. Damped CLI has the
smallest ripple.

Reproduce (32-bit build):

```bash
for a in 0 1; do for w in bouzidi cli cli-damped; do NSIM_2D2_ROTATE=$a NSIM_2D2_RIPPLE=1 nsim study cylinder-2d2 --d 20 --walls $w --collision trt --u 0.03 -o out/2d2-rot; done; done
for w in staircase bouzidi cli cli-damped mgli; do NSIM_2D2_BODY=naca:0012:20 NSIM_2D2_RIPPLE=1 nsim study cylinder-2d2 --d 20 --walls $w --collision trt --u 0.03 -o out/2d2-naca; done
NSIM_MMS_COUETTE=1 target/f64/release/nsim study mms --n 32,64,128,256 --walls cli-damped --collision trt --tau 0.8 --re 5 -o out/mms-couette
NSIM_MMS_COUETTE=1 target/f64/release/nsim study mms --n 128 --walls bouzidi --collision trt --tau 0.51,0.6,0.8,1,1.4,2 --re 5 -o out/mms-couette
```

### 8.9 A random disk bed

Ginzburg et al. (2023) note that CLI and MR1 "may not converge" at intermediate Re (§8.3). A
random disk bed is where CLI's τ-independent permeability matters most, and this section tests
whether the staggered mode stops it converging there.

**Setup** (`src/porous.rs`, `examples/wp4_porous.rs`, 64-bit build).
- The bed is 16 equal disks in a periodic unit square, at porosity φ = 0.5 or 0.7. They start on
  a 4 × 4 lattice and take 2,000 hard-disk Monte Carlo sweeps (seed 1), with every surface gap
  at least r/4.
- On an L × L grid the diameter is d = 2rL: 25.5 cells at φ = 0.5 and 19.8 at φ = 0.7 for
  L = 128.
- TRT at Λ = 3/16. A body force along x ramps from rest over max(2000, (L/8)²/ν) steps. Mass is
  restored every step. A correction every 8 steps is a period-8 kick whose ω = π part held a
  neutral one-step oscillation of 2.5e-6 in damped CLI.
- k = ν u_s/F, with u_s = Σ_fluid u_x/L², is reported as k/d²; Re = u_s d/ν.
- Two relative residuals over fluid cells: R₂₀₀ = ‖u(t) − u(t − 200)‖/‖u‖, the usual test, and
  the one-step S = ‖u(t) − u(t − 1)‖/‖u‖. A period-2 mode is invisible to R₂₀₀ except through its
  growth. Converged means both are below 1e-10.

**The growth rate.** Arnoldi on plain CLI's step (§8.5) about the damped-CLI steady state, which
is CLI's (φ = 0.5, L = 128):

| τ | Re | u_max | period-2 rate | mode residual | slowest transient |
| --- | --- | --- | --- | --- | --- |
| 0.52 | 0.100 | 0.0003 | +4.05e-8 | 8e-9 | — |
| 0.52 | 0.999 | 0.0029 | +2.53e-7 | 8e-6 | −4.2e-4 |
| 0.52 | 9.47 | 0.0251 | +1.55e-5 | 5e-5 | −6.2e-4 |
| 0.52 | 24.7 | 0.0550 | +1.33e-4 | 4e-6 | −1.11e-3 |
| 0.52 | 31.2 | 0.0658 | +2.02e-4 | 6e-9 | −1.09e-3 |
| 0.8 | 0.100 | 0.0044 | +7.47e-7 | 3e-6 | −7.9e-4 |
| 0.8 | 0.999 | 0.0435 | +8.93e-6 | 2e-10 | −9.1e-4 |

The mode grows at every Re. At τ = 0.8 the rate is ∝ Re^1.08, linear as for an oblique wall
(§8.5). The Re = 9.47 entry needs a 400-vector Krylov space; the default 200 gives 1.02e-5 with
a residual larger than the rate.

**Plain CLI from rest** (τ = 0.52, at most 2M steps):

| Re | R₂₀₀ < 1e-10 at step | final S | outcome | growth of S | Arnoldi |
| --- | --- | --- | --- | --- | --- |
| 1.0 | 80,400 | 1.0e-10 | converged, 152,800 steps | decays | +2.5e-7 |
| 3.0 | 78,600 | 1.0e-10 | converged, 183,200 steps | decays | — |
| 4.9 | 76,000 | 6.3e-8 | S fails | +3.58e-6 | 4.7e-6 |
| 7.7 | 71,600 | 6.9e-3 | S fails | +9.07e-6 | 1.06e-5 |
| 11.2 | 65,200 | 2.0 | saturates, k/12 | +2.17e-5 | 2.26e-5 |
| 15.3 | 61,400 | 2.0 | saturates, k/25 | +4.53e-5 | 4.54e-5 |
| 19.1 | 58,400 | 2.0 | lost at 1.58M | +7.60e-5 | 7.47e-5 |
| 24.7 | never | 2.0 | diverges at 1.01M | +1.33e-4 | +1.33e-4 |
| 31.2 | never | 2.0 | diverges at 0.66M | — | +2.02e-4 |

Re is the value reached, or damped CLI's at the same force where plain CLI collapsed. The
Arnoldi column is interpolated log-log between the rows above it. The forward growth is 0.77–1.02
of it.
- At τ = 0.8, Re = 1 grows at +8.92e-6 (Arnoldi 8.93e-6) to S = 0.14 at 2M steps.
- Re = 0.1 at τ = 0.8 still has S = 1.55e-10 at 2M.
- At Re = 1 and 3 the start-up S (2.2–2.7e-5 at every Re) is all decaying transients, and the
  growing mode's own seed is far below 1e-10. Back-extrapolated, that seed is about 1e-10 at
  Re = 5–8, and with it the time to R₂₀₀-failure gives an onset near Re = 20. The measured onset
  is between 19.1 and 24.7.
- Damped CLI meets both tests at every point, in 55,000–81,000 steps.

**τ-independence** (Re = 0.1, L = 128, τ = 0.51, 0.52, 0.6, 0.8, 1, 1.5, 2):

| φ | damped CLI spread of k | MGLI | Bouzidi spread | plain CLI fails S at |
| --- | --- | --- | --- | --- |
| 0.5 | 6.2e-5 | same as damped | 6.1e-2 | 6 of 7 τ (passes at 0.51) |
| 0.7 | 3.3e-4 | same as damped | 2.1e-2 | 2 of 7 τ (0.6, 2) |

Plain CLI's k, where it is computed, equals damped CLI's to 3e-9. At φ = 0.7 damped CLI's k falls
with τ roughly as (τ − ½)², by 3.3e-4 at τ = 2.
At L = 256 the change from τ = 0.52 to 2 is 8.5e-5, against 3.3e-4 at L = 128: a factor 3.9
for a doubling of resolution, so it is a second-order discretisation error, not a τ-dependence of
the wall rule.

**Resolution** (τ = 0.8, Re = 0.1; k/d²):

| L | 128 | 160 | 192 | 224 | 256 | 288 | 320 | 384 | 448 | 512 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| φ = 0.5, damped (×1e-3) | 3.5993 | 3.5804 | 3.5809 | 3.5785 | 3.5828 | 3.5854 | 3.5877 | 3.5899 | 3.5899 | 3.5901 |
| φ = 0.5, Bouzidi | 3.6507 | 3.6142 | 3.6039 | 3.5967 | 3.5960 | 3.5963 | 3.5963 | 3.5960 | 3.5946 | 3.5936 |
| φ = 0.7, damped (×1e-2) | 3.7307 | 3.7307 | 3.7260 | 3.7276 | 3.7284 | 3.7286 | 3.7281 | 3.7296 | 3.7297 | 3.7302 |
| φ = 0.7, Bouzidi | 3.7491 | 3.7423 | 3.7347 | 3.7344 | 3.7334 | 3.7325 | 3.7314 | 3.7319 | 3.7314 | 3.7315 |

- Damped CLI's k is not monotone in L, so no order can be read from it. A fit k∞ + CL^(−p) leaves
  an rms scatter of 1.5e-3 (φ = 0.5) and 3.5e-4 (φ = 0.7) at any p. The disks are fixed in box
  units, so every cut fraction changes with L, and the narrowest gaps are 3–13 cells wide.
- Bouzidi's error is a smooth trend, 1.6% at L = 128 at φ = 0.5, against damped CLI's 0.19%.
- Richardson extrapolation (p = 2, L = 256 and 512) gives 3.5925e-3 (damped) and 3.5929e-3
  (Bouzidi) at φ = 0.5, and 3.7308e-2 for both at φ = 0.7. The two rules agree to 1e-4.

Reproduce (64-bit build):

```bash
cargo build --release --no-default-features --features f64 --target-dir target/f64 --example wp4_porous
target/f64/release/examples/wp4_porous arnoldi 0.5 128 0.52 10 0.0036 400
target/f64/release/examples/wp4_porous sweep 0.5 128 0.52 1,3,5,8,12,17,22,30,40 cli
for t in 0.51 0.52 0.6 0.8 1 1.5 2; do target/f64/release/examples/wp4_porous run 0.7 128 $t 0.1 cli-damped,mgli,bouzidi,cli 0.0373; done
for L in 128 160 192 224 256 288 320 384 448 512; do target/f64/release/examples/wp4_porous run 0.5 $L 0.8 0.1 cli-damped,bouzidi; done
```

### 8.10 An independent reference

`paper/reference/` re-derives the main numbers with a separate code. It is Python standard
library only, written from the paper's Eqs. (1)–(3), with its own eigenvalue solver (Hessenberg
QR) and Arnoldi. Only the problem definitions are shared with `nsim`: the geometry, Re, Guo
forcing, link fractions by bisection, the halfway fallback for thin gaps, and the mass correction.

| Quantity | Reference | `nsim` |
| --- | ---: | ---: |
| Smallest stable q, 12-cell channel, τ = 1000, β = ¼ (D2Q9) | 0.071323 | 0.0713 |
| The same in D3Q19 | 0.071343 | — |
| Smallest growing β, q = 0.9, τ = 0.505, widths 2–8 (width 3) | 0.09350 | 0.0935 |
| Plain-CLI period-2 rate, N = 16 annulus, τ = 0.8, Re = 0.5 | 3.1565e-6 | 3.16e-6 |
| Re = 1 | 1.2596e-5 | 1.26e-5 |
| Re = 2 | 4.9926e-5 | 4.9931e-5 |
| Re = 4 | 1.9398e-4 | 1.94e-4 |

In D3Q19, a channel between the planes y − x/2 = const (about 4.5 cells apart along the normal,
modes with k_z and k_t in {0, π}) was checked at four placements. With the default lag it is
damped at τ = 0.505, 0.8, 2 and 32. With β = ¼ at τ = 1000 it grows (+0.114 per step) only at the
two placements that have a link at q = 0.033 < 1/14.

Reproduce (from `paper/reference/`):

```bash
python3 checks.py bound
python3 checks.py bound3d
python3 checks.py betac
python3 checks.py oblique
python3 annulus.py 16 0.8 0.5 1 2 4
```

## 9. The regularized collision beside a moving wall

**The problem.** Plane Couette flow between a wall at rest and an edge wall sliding at
U = 0.05 (64 × 32, periodic in x), started at the exact profile plus 1% noise. After 2000 steps,
the largest deviation from the exact profile, over U:

| ν | τ | BGK | regularized | TRT |
| ---: | ---: | ---: | ---: | ---: |
| 0.0005 | 0.5015 | 0.73 | 1.58 | 6.4e-3 |
| 0.0015 | 0.5045 | 2.0e-3 | 1.63 | 2.8e-3 |
| 0.003 | 0.509 | 1.2e-3 | 1.42 | 1.8e-3 |
| 0.006 | 0.518 | 1.0e-3 | 1.10 | 1.2e-3 |
| 0.02 | 0.56 | 5.5e-4 | 5.4e-4 | 5.6e-4 |

**A linear mode.** Uniform flow at the wall speed between two edge walls sliding at U is an exact
steady state of every collision, so its linearised step can be probed by power iteration
(`examples/moving_wall_spectrum.rs`, 64-bit). With the regularized collision at ν = 0.0015 and
U = 0.05 the least-damped mode grows by a factor 1.0352 per step; with BGK and TRT the factor is
1.0000 (neutral: mass is conserved). The same flow in a periodic box with no walls is neutral
with every collision. The mode is a checkerboard pinned to the walls: wavenumber π along the
wall, alternating in sign from row to row, with density and both momentum components, decaying
over about three rows into the fluid. It needs U ≠ 0 (factor 1.0000 with the walls at rest), and
it grows faster as τ → ½ and as U rises:

| U | τ − ½ below which it grows | growth per step at τ = 0.5045 |
| ---: | --- | ---: |
| 0.02 | between 0.0045 and 0.018 | 1.0095 |
| 0.05 | about 0.03 (1.0003 at τ = 0.53, neutral at 0.54) | 1.0352 |
| 0.1 | about 0.055 (1.0029 at τ = 0.55, neutral at 0.56) | 1.0749 |

So the run is unsafe once τ − ½ < 0.6·U, roughly. `nsim run` warns in that case.

**The cause: the xxyy ghost pinned to equilibrium.** On D2Q9 the populations have nine moments:
density, momentum, the three second-order moments, the two third-order ghosts (xxy, xyy) and the
fourth-order ghost (xxyy). BGK relaxes every non-equilibrium moment by 1 − 1/τ, close to −1 near
τ = ½. The regularized collision keeps only the second-order part, so it resets both ghost
families to their equilibrium every step, a relaxation rate of 1. Putting each family back with
BGK's factor, in an experimental kernel (ν = 0.0015, U = 0.05):

| what the third- and fourth-order ghosts do | growth per step |
| --- | ---: |
| both reset (the regularized collision) | 1.0352 |
| third order relaxed as BGK, xxyy reset | 1.0356 |
| xxyy relaxed as BGK, third order reset | 1.00002 |
| both relaxed as BGK (that is BGK) | 1.00003 |

Relaxing the xxyy ghost at a rate s₄ between 1 and 1/τ: the mode keeps growing until s₄ ≈ 1.95
at τ = 0.5045 (1/τ = 1.982), and until s₄ ≈ 1.8 at τ = 0.518. The xxyy moment has to relax at
nearly the BGK rate for the wall mode to stay neutral. TRT relaxes it at 1/τ as well, which is why
TRT is unaffected even at Λ as small as the regularized collision's odd-moment Λ, (τ − ½)/2
(factor 1.00002 at Λ = 0.00225). Two things that are *not* the cause: the density in the
moving-wall term (the local density instead of 1 gives 1.0335), and the missing third-order
part of f_neq that recursive regularization (Malaspinas 2015) rebuilds from Π and u (1.0352).

**Why it was not changed.** The experimental kernel that combined recursive regularization with
the xxyy ghost relaxed at 1/τ was neutral beside the moving walls from ν = 0.0015 up and matched
BGK in the Couette run (1.8e-3 U at ν = 0.0015). It was not kept, for two reasons. It cost about
3% of CPU throughput even when not selected (`kernel_bench`, five alternating runs: medians
176–182 against 183–188 MLUPS; a build without it, 184–186). And it gave no stability gain over
BGK or TRT elsewhere. Without LES, on the `cylinder` scenario at Re 1000 (960 × 240, τ = 0.507),
BGK and TRT ran 30 000 steps while the regularized collision blew up by step 7000
(`examples/collision_stability.rs`).

**A local fix does not work.** Switching only the cells next to the moving walls to BGK, which
would cost nothing in the interior, was tried after 0.4.0. In the power iteration with
32 rows, a BGK band of 1 to 4 cells beside each wall left the mode in place, still pinned to the
walls and still growing; only a band of 6 cells suppressed it, in that one case. The mode is a
property of the regularized fluid next to the wall region, not of the wall cells alone, so the
band was not kept. Beside a moving wall near τ = ½, use BGK or TRT:
`ground-effect` does, and `nsim run --collision` sets it for any scenario.

```bash
cargo run --release --no-default-features --example moving_wall_rbgk -- 0.0005,0.0015,0.003,0.006,0.02 2000
cargo run --release --no-default-features --features f64 --example moving_wall_spectrum -- 0.0015 0.05 rbgk
SHOW=1 cargo run --release --no-default-features --features f64 --example moving_wall_spectrum -- 0.0015 0.05 rbgk
cargo run --release --no-default-features --example collision_stability -- cylinder 1000 30000
```

## 10. Rayleigh–Bénard convection against Clever & Busse

**Setup.** The `rayleigh-benard` scenario at Pr = 0.71 in a periodic box one roll pair wide, at
the wavenumber α = 3.117 that Clever & Busse (1974) use: width 2π/α = 2.016 H. The plates are the
halfway no-slip walls at y = −½ and ny − ½, and the plate temperatures are held on those same
walls (the cell beyond each wall is the ghost 2 T_wall − T of the cell inside), so H = ny for
both the flow and the heat. The free-fall velocity is 0.05. Averages are over the last quarter
of 300 free-fall times (200 on 128 rows), sampled every 50 steps. "Volume" is the solver's
Nu = 1 + ⟨w T⟩ H/(κ ΔT); "plates" is the conduction through the two plates, from the wall value
and the first two rows. **Reference:** Clever & Busse (1974), steady 2D rolls, as tabulated by
Fei & Luo (2016, Table 3): Nu = 2.661 at Ra = 10⁴ and 4.245 at 5·10⁴.

| Ra | rows | volume | plates | error (plates) |
| ---: | ---: | ---: | ---: | ---: |
| 10⁴ | 16 | 2.6023 | 2.6436 | −0.65% |
| 10⁴ | 32 | 2.6418 | 2.6503 | −0.40% |
| 10⁴ | 64 | 2.6486 | 2.6504 | −0.40% |
| 10⁴ | 128 | 2.6489 | 2.6492 | −0.44% |
| 5·10⁴ | 16 | 3.7092 | 3.8332 | −9.7% |
| 5·10⁴ | 32 | 3.95 ± 0.36 | 3.9808 | unsteady |
| 5·10⁴ | 64 | 4.1435 | 4.1586 | −2.0% |
| 5·10⁴ | 128 | 4.1494 | 4.1533 | −2.2% |

* **Converged in the grid.** At Ra = 10⁴ the plate value moves by less than 0.05% from 32 to
  128 rows, and at 5·10⁴ by 0.13% from 64 to 128. The volume average approaches the plate value
  at second order or better (gap 0.041, 0.0085, 0.0018, 0.0003 at Ra = 10⁴). The 32-row run at
  5·10⁴ oscillates between 3.43 and 4.47; Shan (1996) also found an oscillatory state at Ra = 5·10⁴ when
  starting from rest.
* **What was first order.** Until this version the temperature was held on the centres of rows
  0 and ny − 1, with H = ny − 1, while the no-slip walls were half a cell further out: the flow
  layer was one cell deeper than the thermal layer. That one cell gave a first-order error,
  +7.0%, +3.2% and +1.3% on 32, 64 and 128 rows at Ra = 10⁴ (+9.7%, +3.8%, +0.7% at 5·10⁴).
  Its Richardson extrapolations, 2.648 and 4.145, agree with the converged values above, so
  the fix removed the error without moving the limit. Making the no-slip plane meet the held
  rows instead (rows 0 and ny − 1 solid, interpolated walls with q = 1) was tried first; it
  stayed first order, now from below, and made Nu oscillate.
* **Not the lattice velocity.** At fixed Ra and grid, lowering the free-fall velocity lowers Nu
  (table below), and the effect shrinks with the grid, so it is a resolution error that grows
  with the number of steps per free-fall time, not a compressibility error.

| free-fall velocity | τ on 32 rows | plates, 32 rows | plates, 64 rows |
| ---: | ---: | ---: | ---: |
| 0.05 | 0.540 | 2.6503 | 2.6504 |
| 0.025 | 0.520 | 2.6461 | |
| 0.0125 | 0.510 | 2.6388 | 2.6467 |

At 0.0125 the gap to 0.05 falls from 0.0115 on 32 rows to 0.0037 on 64.

* **Another lattice Boltzmann solver agrees.** The same table of Fei & Luo (2016) gives their
  thermal cascaded LBM (an energy distribution, not a Boussinesq scalar; 100 rows at Ra = 10⁴,
  150 at 5·10⁴, box about 2:1) at 2.650 and 4.181, 0.41% and 1.51% below Clever & Busse. They
  note that other lattice Boltzmann studies also slightly underestimate the heat transfer at high
  Ra. At Ra = 10⁴ this solver's 2.649 matches theirs to 0.04%. (Their table was read through a
  summary of the arXiv page, not the typeset paper.)
* **Open.** The converged values are 0.44% (Ra = 10⁴) and 2.2% (5·10⁴) below Clever & Busse,
  independent of the grid and the lattice velocity. The 10⁴ gap is shared by an independent
  solver; at 5·10⁴ this solver sits 0.7% below Fei & Luo's. Clever & Busse's paper has not been
  read, so it is not known whether its 5·10⁴ value is at α = 3.117 or how converged their
  Galerkin truncation is there.
* **Cost.** Holding the plate temperatures on the walls costs about 3% of `rayleigh-benard`
  throughput: ten alternating 20 000-step runs of the default scenario had medians of 84 MLUPS
  before (77 to 87) and 81 after (68 to 87).
* **The scenario's default** (Ra = 10⁵, aspect 4, 160 000 steps) is time-dependent, and no
  published value for that configuration was found. Over the second half, the volume Nu is
  5.12 (standard deviation 0.44) on 128 rows and 5.05 (0.71) on 64 rows. Before the fix these
  were 5.43 and 5.48.

```bash
cargo run --release --no-default-features --example rb_clever_busse -- 1e4 16,32,64 300
cargo run --release --no-default-features --example rb_clever_busse -- 1e4 128 200
cargo run --release --no-default-features --example rb_clever_busse -- 5e4 16,32,64 300
cargo run --release --no-default-features --example rb_clever_busse -- 5e4 128 200
U=0.025 cargo run --release --no-default-features --example rb_clever_busse -- 1e4 32 300
U=0.0125 cargo run --release --no-default-features --example rb_clever_busse -- 1e4 32,64 300
ASPECT=4 STEPS=160000 WINDOW=0.5 cargo run --release --no-default-features --example rb_clever_busse -- 1e5 64,128
nsim run rayleigh-benard --steps 20000 --warmup 0 --every 20000 -o out/bench-rb
```

## 11. Forces of the scenarios

The scenarios are demonstrations, so most have no published reference. Two checks, both with
Bouzidi walls (`--walls bouzidi`) and LES off.

**`airfoil` against a published drag.** NACA 0012 at zero incidence and Re = 1000 is steady.
Di Ilio et al. (2018) give C_d = 0.119 from a hybrid lattice Boltzmann solver and from XFOIL,
which agree there. The scenario's free-slip channel adds blockage, so the chord was varied
against the height:

| chord | chord/H | C_d | C_l |
| --- | --- | --- | --- |
| 80 | 0.10 | 0.119 | 0.000 |
| 80 | 0.15 | 0.123 | 0.000 |
| 80 | 0.20 | 0.123 | 0.000 |
| 120 | 0.15 | 0.122 | 0.000 |

At 10% blockage the drag matches the reference to the printed digit; refining the chord from 80
to 120 cells moves it by 0.001. Forces are the mean over the second half of 30 000 steps
(45 000 at chord 120), about 19 chord passes. The `St` that `nsim run` prints for these runs
(1.8–3.5) is not shedding: it scales with H/chord and is the channel's transverse acoustic
mode, at an amplitude far below the printed lift digit.

```
nsim run airfoil --naca 0012 --aoa 0 --re 1000 --les 0 --walls bouzidi --size 0.1 --ny 800 \
  --steps 30000 --every 30000 --warmup 0
```

**`ground-effect` under grid refinement.** With no reference for the car, the check is that its
forces settle on refinement. Laminar at Re = 1000 on the rolling road, run for 10 L/U:

| L (cells) | C_d | C_l | St |
| --- | --- | --- | --- |
| 200 | 0.444 | −0.845 | 0.634 |
| 300 | 0.442 | −0.834 | 0.636 |
| 450 | 0.447 | −0.852 | 0.631 |

The three grids agree within 1.1% in drag, 2.1% in downforce and 0.8% in Strouhal number, but
not monotonically, so no order or extrapolation is claimed: the spread is of the size the
time average over an unsteady wake carries. The default scenario (Re 3000 with LES) is not
covered, because refining the grid changes the Smagorinsky model with it.

```
nsim run ground-effect --detail 1 --re 1000 --les 0 --walls bouzidi --steps 100000 \
  --every 100000 --warmup 0
```

**The default car scenarios, with the LES filter held fixed.** The default `ground-effect` and
`racecar` run large-eddy simulation, and the Smagorinsky viscosity (C_s·Δ)²|S| uses the cell as
Δ. Refining the grid at a fixed C_s would narrow the filter and change the model along with the
grid, so C_s was scaled with `--detail` (0.17 × detail). The filter then has the same width in
car lengths on every grid, ν_t/ν is the same, and the grids solve the same filtered equations.
Default settings otherwise, staircase walls included. Standard errors are from 0.5 L/U blocks
over the averaging window.

| `ground-effect` L (cells) | C_s | C_d | C_l | St |
| --- | --- | --- | --- | --- |
| 200 | 0.113 | 0.465 ± 0.021 | −1.180 ± 0.088 | 0.835 |
| 300 (default) | 0.170 | 0.438 ± 0.015 | −1.108 ± 0.055 | 0.782 |
| 450 | 0.255 | 0.449 ± 0.016 | −1.148 ± 0.061 | 0.841 |

The three grids agree within 6% in drag and downforce, inside about two standard errors of the
9 L/U run's mean, so the default's forces are converged to the precision that run allows.

```
nsim run ground-effect --detail 1.5 --les 0.255
```

**`racecar`: a resonance, found and removed.** The same study on `racecar` gave second-half
drag means of 0.915, 1.001 and 0.990 at L = 137, 205 and 307 cells, but the instantaneous drag
swung between −9 and +11 on every grid, with half-window means of 1.4 and 0.4. The swing had
period 9 200 steps at L = 205 and 13 800 at L = 307, which is 4·n_y/c_s for the channel's
length (9 221 and 13 835): a quarter-wave organ-pipe mode, rung by the inlet ramp and
undamped. The race car was the only scenario whose inlet let its density float with the
interior (`inlet_local_density`, chosen to stop a flux shortfall at strong blockage). That makes
the inlet a velocity node and the channel a resonator, which is the trapped acoustic mode this
project rejected for the velocity bounce-back inlet. A ramp eight times longer weakened the mode
but left it; pinning the density at 1, as every other scenario does, removed it. The shortfall
it was meant to stop no longer occurs: the pinned inlet delivers 0.998–1.000 of the flux at the
default 10% blockage and 0.99 at 39%, while the floating inlet's flux swings between −0.05 and
2.2 (`examples/racecar_inlet.rs`). From 0.6.1 the inlet is pinned.

With the fix, drag follows the same history on all three grids through the start-up
(1 L/U means 2.18, 2.19, 2.18; at 5 L/U 0.88, 0.92, 0.92). Near 6 L/U the symmetric wake
breaks and the lift begins a slow flapping between about ±2.5, with a period of 6–8 L/U, so
the default 9 L/U run (C_d 0.904, C_l 0.720 over its second half) cannot average it. Two runs
of 30 L/U, averaged over 10–30 L/U with standard errors from 2 L/U blocks:

| L (cells) | C_s | C_d | C_l | max \|u\| |
| --- | --- | --- | --- | --- |
| 137 | 0.113 | 0.948 ± 0.071 | −0.06 ± 0.49 | 2.11 U |
| 205 (default) | 0.170 | 0.958 ± 0.058 | −0.52 ± 0.56 | 1.96 U |

The drag agrees within 1%, and the lift's mean is zero within its error, as the car's symmetry
requires.

```
nsim run racecar --warmup 0 --steps 307000 --every 307000
```

**The Schäfer–Turek 2D-2 inlet.** The benchmark's inlet also lets its density float, because
the channel carries a pressure drop. Is it ringing too? `examples/benchmark_inlet.rs` runs
2D-2 (Re 100, Bouzidi walls, 10 convective times of warm-up, then 12 measured) with the
density floating and pinned at 1. It reports the flux a quarter of the way down the channel
and the drag's amplitude at the channel's quarter-wave frequency f_a = c_s/(4 n_x) and at 2 f_a,
where an organ-pipe mode has no component:

| D | inlet | flux / Ū H | C_d at f_a | C_d at 2 f_a | St |
| --- | --- | --- | --- | --- | --- |
| 20 | floating | 1.001 ± 0.009 | 1.9e-2 | 5.7e-3 | 0.296 |
| 20 | pinned | 0.980 | 6.0e-3 | 3.4e-3 | 0.277 |
| 40 | floating | 1.000 ± 0.009 | 2.1e-2 | 9.0e-4 | 0.305 |
| 40 | pinned | 0.990 | 5.9e-3 | 3.5e-4 | 0.296 |

In these 10-convective-time runs the floating inlet carries the mode, weakly: about 0.02 in
C_d, 0.7% of C_d,max and well inside the benchmark's 4% band. The pinned inlet removes it but
delivers 1–2% too little flow, which moves the Strouhal number by 3–6%. (C_l,max here, 0.4–0.5,
is below the benchmark's because 10 convective times do not bring the shedding to full
amplitude; the comparison is between inlets, not with the reference.)

**A filtered inlet.** `Lbm::inlet_density_filter` keeps imposing the velocity but builds the
inlet populations on a low-passed copy of the inlet cells' density, ρ_in ← ρ_in + α(ρ − ρ_in)
each step. With α well below the quarter-wave frequency the inlet holds its density through a
sound wave, as the pinned inlet does, while over many periods ρ_in follows the pressure the
channel needs. At a steady state ρ_in equals the cell density, so the filtered inlet has the
floating inlet's steady flow exactly (test `filtered_inlet_reaches_the_floating_inlet_steady_state`).
The filter state is kept in 64-bit floats: in 32 bits the update α(ρ − ρ_in) rounds to zero
while ρ_in is still up to ~6·10⁻⁸/α away, which at α·n_x = 0.05 and D = 40 left the inlet
1·10⁻³ over-pressured and the flux 2% high. The GPU kernel, which has no 64-bit floats, keeps
ρ_in − 1 as an integer count of 2⁻³⁰ with the remainder carried forward, so it cannot stall
either; a two-sum in f32 pairs did stall, because Metal compiles with fast math and drops its
correction term. On a 60 × 12 channel at α = 2·10⁻⁴, run 60 000 steps to a steady state, the
GPU and CPU populations agree to 2.2·10⁻⁸ (`tests/gpu.rs`). With unshifted populations (before
0.6.5, §2) they agreed to 4.2·10⁻⁷, against 2.4·10⁻⁷ without the filter and 7.5·10⁻⁵ with the
two-sum. With α·n_x = 0.2 and the same 10 convective times:

| D | inlet | flux / Ū H | C_d at f_a | C_d at 2 f_a | St |
| --- | --- | --- | --- | --- | --- |
| 20 | filtered, α·n_x = 0.2 | 1.002 ± 0.001 | 6.2e-3 | 4.9e-3 | 0.300 |
| 40 | filtered, α·n_x = 0.2 | 1.001 ± 0.0002 | 5.6e-3 | 1.3e-3 | 0.304 |

It removes the mode as the pinned inlet does and keeps the floating inlet's flux and Strouhal
number. A slower filter (α·n_x = 0.05, time constant 20 n_x steps) has not settled in 10
convective times.

**With a longer warm-up the mode decays.** At D = 20 with 40 convective times of warm-up, the
three inlets agree:

| inlet | flux / Ū H | C_d,max | St | C_d at f_a |
| --- | --- | --- | --- | --- |
| floating | 1.002 ± 0.004 | 3.2373 | 0.3091 | 5.1e-3 |
| filtered, α·n_x = 0.2 | 1.002 ± 0.001 | 3.2387 | 0.3089 | 1.9e-3 |
| filtered, α·n_x = 0.05 | 1.003 ± 0.001 | 3.2401 | 0.3092 | 2.1e-3 |

The floating inlet's mode is a start-up transient that the channel damps slowly, not a
sustained ring: by 40 convective times it is down to a quarter of its 10-time amplitude, and
the benchmark itself warms up for 60. (The 3 f_a bin is not usable at D = 20: it lands on the
drag's own oscillation at twice the shedding frequency.) The filtered inlet brings the line
down faster and further, and changes C_d,max and St by less than 0.1%. The benchmark keeps its
floating inlet, whose numbers are quoted throughout; `NSIM_2D2_INLET=filtered:<k>` runs it with
the filtered one.

```
cargo run --release --example benchmark_inlet
D=20 WARMUP=40 MODES=floating,filtered:0.2,filtered:0.05 cargo run --release --example benchmark_inlet
```

## 12. Open items

* Steady lift in 2D-1 converges at order 1.7 only. The reference lies inside its GCI of 3.6%, but
  a D = 80 grid would narrow that bar (§4.2).
* 2D-2 at D = 80 with TRT agrees with FEATFLOW's level 6 on the whole lift cycle (C_l,max to
  0.07%, C_l,min to 0.09%, midpoint to 1e-4) and is 0.14–0.41% above it in drag (§8.4). Nothing
  finer than D = 80 has been run, and FEATFLOW's own drag has not settled.
* Rayleigh–Bénard now converges in the grid, but to values 0.44% (Ra = 10⁴) and 2.2% (5·10⁴)
  below Clever & Busse as Fei & Luo tabulate them (§10). Fei & Luo's own LBM is 0.41% and 1.51%
  below; the original paper has not been read.
* The regularized collision's moving-wall mode is explained (§9), but there is no fix that costs
  nothing. Relaxing the xxyy ghost as BGK does removes it, at about 3% of CPU throughput; a BGK
  band of up to 4 cells beside the wall does not.
* The drag error model (§4.5) covers 2D-1 with damped CLI walls at Re = 20 only. Re enters only
  through τ − ½ = 3ŪD/Re, so the coefficients should change with Re. The model is not fitted
  for Bouzidi walls, 2D-2 or lift.
* Only `airfoil` at Re = 1000, α = 0 has a published force to compare with (§11). The car
  scenarios are grid-converged with the LES filter fixed (§11), which says the code solves its
  model consistently, not that a 2D LES slice predicts a real car. The race car's 9 L/U default
  run is too short for a mean lift. The 2D-2 benchmark's floating-density inlet rings a weak
  organ-pipe mode at start-up, which decays to about 5·10⁻³ in C_d by 40 convective times (§11);
  the filtered inlet removes it faster but is not the default.
* The bounds of §8.5 and §8.7 are derived for a flat wall at rest. With flow on a curved wall
  they are checked by spectra at N ≤ 24 and by Lyapunov exponents at N = 64 and 128 (§8.6),
  not proved. The viscous cap's coefficient 8 is set from channel thresholds at widths 2–24;
  the corner and the curved wall are checked only at the points of §8.3 and §8.6.
* Near q = 1 the default lag is weak (β ≤ 1 − q), so the period-2 decay there is 3–9 times
  slower than Bouzidi's at τ = 0.505–0.52 (§8.7). Damped, but not strongly.
* Ginzburg & d'Humières (2003) and Marson's thesis have not been read against §8.2–8.3
  (§8.3, "Prior-art search").
* The disk bed of §8.9 is one realisation of 16 disks. Damped CLI's resolution error there is a
  scatter of about 0.15% with no measurable order; whether the changing cut fractions or the
  3–13-cell gaps cause it is not established.
* The rotating-cylinder forces (§8.8) omit the moving wall's own momentum, so they compare
  rules with each other, not with a reference.
* The GPU solver has Bouzidi, CLI and damped CLI walls and the shaped inlet, and
  `tests/gpu.rs` checks each against the CPU solver step for step: on the 2D-2 channel at D = 10
  and on `cylinder`, `airfoil` and `racecar` built with `--walls`, and since 0.6.0 with TRT on
  `cylinder`, `racecar` (with LES), `rayleigh-benard` (buoyancy forcing) and the 2D-2 channel
  with damped CLI walls. Since both store f_i − w_i (0.6.5), the populations agree to within
  2.2e-9 on the 2D-2 channel after 400 steps and 1.6e-8 on the scenarios after 200–300 steps;
  before, the figures were 8e-7 to 3.3e-6, mostly the round-off of storing values near w_i. The TRT branch
  costs the GPU kernel about 2% when it is off (median 791 against 810 MLUPS on `cylinder`,
  nine alternating runs). Scenarios stay staircase unless `--walls` is given.

## References

* Di Ilio, G., Chiappini, D., Ubertini, S., Bella, G. & Succi, S. (2018). Fluid flow around
  NACA 0012 airfoil at low-Reynolds numbers with hybrid lattice Boltzmann method. *Computers &
  Fluids* 166, 200–208 (arXiv:2006.10487).
* Ginzburg, I. & d'Humières, D. (2003). Multireflection boundary conditions for lattice
  Boltzmann models. *Physical Review E* 68, 066614.
* Ginzburg, I., Verhaeghe, F. & d'Humières, D. (2008). Two-relaxation-time lattice Boltzmann
  scheme: about parametrization, velocity, pressure and mixed boundary conditions.
  *Communications in Computational Physics* 3, 427–478.
* Ginzburg, I., Silva, G., Marson, F., Chopard, B. & Latt, J. (2023). Unified directional
  parabolic-accurate lattice Boltzmann boundary schemes for grid-rotated narrow gaps and curved
  walls in creeping and inertial fluid flows. *Physical Review E* 107, 025303.
* Marson, F., Thorimbert, Y., Chopard, B., Ginzburg, I. & Latt, J. (2021). Enhanced
  single-node lattice Boltzmann boundary condition for fluid flows. *Physical Review E* 103,
  053308 (arXiv:2009.04604).
* Zhao, J. (2026). Mesh-uniform power stability of two-relaxation-time vector lattice Boltzmann
  schemes with reversible boundaries. arXiv:2608.30253.
* Zhao, W. & Yong, W.-A. (2017). Single-node second-order boundary schemes for the lattice
  Boltzmann method. *Journal of Computational Physics* 329, 1–15.
* Ghia, U., Ghia, K. N. & Shin, C. T. (1982). *J. Comput. Phys.* 48, 387–411.
* FEATFLOW group, TU Dortmund. DFG flow around cylinder benchmark 2D-1, laminar case (Re = 20).
  https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html
  (reference values C_d = 5.57953523384, C_l = 0.010618948146, Δp = 0.11752016697).
* FEATFLOW group, TU Dortmund. DFG flow around cylinder benchmark 2D-2, periodic case
  (Re = 100), Q2/P1 levels 3–6.
  https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark2_re100.html
  (level 6: C_d 3.1569–3.2200, C_l −1.0206–0.9859, St 0.30188; "mean" is (max + min)/2).
* Clever, R. M. & Busse, F. H. (1974). Transition to time-dependent convection. *Journal of
  Fluid Mechanics* 65, 625–645.
* Fei, L. & Luo, K. H. (2016). Thermal cascaded lattice Boltzmann method. arXiv:1610.07114
  (Table 3 lists Clever & Busse's Nu at Pr = 0.71).
* Shan, X. (1996). Simulation of Rayleigh–Bénard convection using a lattice Boltzmann method.
  arXiv:comp-gas/9612001.
* Malaspinas, O. (2015). Increasing stability and accuracy of the lattice Boltzmann scheme:
  recursivity and regularization. arXiv:1505.06900.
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
