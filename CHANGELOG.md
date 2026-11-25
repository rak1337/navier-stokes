# Changelog

All notable changes to this project. Versions follow [Semantic Versioning](https://semver.org).

## Unreleased

### Added

- **A priori drag error model.** `nsim study error-model` fits the 2D-1 drag error with TRT or
  BGK and damped CLI walls to E = e₀ + (a + bΛ + cΛ²)h² + (m + nΛ)Ū². The fit uses 22 runs and
  has an RMS residual of 2.2e-4. It predicts 10 held-out runs, BGK included as
  Λ = (τ − ½)², to within 5.2e-4. `--target` picks the cheapest (D, Ū, Λ) for a drag accuracy.
  For 1e-3 it picks D = 20, Ū = 0.0532, Λ = 1, which measured −2.7e-6 in 25 s; the
  conventional D = 40 run took 650 s. At Λ = 3/16 the drag error is mostly Mach (8.8·Ū²), not
  grid. That corrects the τ reading of §4.3 (`docs/verification.md` §4.5).
- **Curved-wall verification.** `nsim study mms` runs a manufactured solution: a body-forced
  flow in an annulus whose walls cut the lattice at irregular distances. It checks the wall rule
  on its own and measures how the error changes with τ. Staircase walls converge at first order;
  Bouzidi and CLI walls converge at second order. `nsim study stability` measures the
  least-damped mode of a small closed box at rest, for any q per side. See
  `docs/verification.md` §8.
- **TRT collision** (`--collision trt`, Λ = 3/16) and two new curved-wall rules. `--walls cli`
  is Ginzburg's central linear interpolation, whose steady solution does not depend on τ at fixed
  Λ. `--walls cli-damped` takes a fraction β = min(¼, 2q) of the halfway term from the previous
  step, where q is the link's wall distance. It has the
  same steady solution as CLI, but it damps the staggered-momentum mode (the staggered invariant
  of Ginzburg et al. 2008, §5.4) that plain CLI amplifies once the fluid moves (+5.7e-6 per step
  at Re 5, growing as u²). Where the paper's full delay diverges (τ ≤ 0.6) or settles on a wrong
  state (τ = 2), the quarter lag converges to CLI's solution. A fixed β = ¼ is unstable at rest
  on wall links with q ≤ 0.005–0.04 at τ ≥ 1.7; capping β at 2q removes that in every rest case
  tried up to τ = 32, without changing the steady solution or the throughput. It stays marginal
  at τ = 0.505 for q ≥ 0.99 (`docs/verification.md` §8.3). `NSIM_CLI_LAG` and
  `NSIM_CLI_LAG_SLOPE` override β and the slope for studies. On the 2D-2 cylinder it matches
  plain CLI to 0.1% and, at τ = 0.5045, cuts the period-2 lift ripple from 4.3e-2 to 4.5e-3 (`NSIM_2D2_RIPPLE=1`
  prints it).
- `nsim study stability` reports the mean growth rate over the second half of the probe, not the
  last window, and rescales the lagged wall history with the populations. The last-window rate
  had reported a slow transient as a growing plain-CLI mode at rest.

### Changed

- **2D-2 peak lift is no longer an open item.** `docs/verification.md` now quotes the converged
  finite-element series on the benchmark's FEATFLOW page (C_l,max = 0.9859–0.9860 on levels 5–6).
  The D = 80 TRT runs (0.9853–0.9855) agree with it to 0.05%; the 1.5% shortfall was against the
  1996 band of 0.99–1.01, not against a converged value.
- **New colour scheme: Obsidian & Gold.** The art view, the field views (vorticity, speed,
  temperature), the GPU studio renderer and particles, the studio UI, the race car livery and the
  logo now share one palette. It has an obsidian ground (`#0b0a09`), slow flow in pewter steel
  (`#7d8799`), the free stream in ivory (`#efe6d2`) and fast flow in gold (`#d9a441`), with slate
  and bronze for the two senses of vorticity. Captions and the guide now say gold and steel
  instead of coral and teal.

## 0.2.0 (2026-11-15)

### Changed

- **Renamed** the crate to `navier-stokes` (library `navier_stokes`). Code that used the old
  crate name needs its `use` lines updated. The binary is still `nsim`.
- **Race car scenario widened.** `--size` now sets the car length as a fraction of the channel
  width, and the default is 10% blockage (was 39%). The defaults are now U 0.02 and Re 1500 (were
  0.05 and 3800, which drove the wing tips to Mach 0.5–0.7 and made the run unstable). A blockage
  study puts C_d at about 1.0 per car length, with a peak speed of 0.050 in lattice units
  (Mach 0.087). The run length is now measured in car-length flow-throughs.

### Added

- `nsim run` writes `run.txt`: settings, results, the machine (processor, model, cores, memory,
  OS), and the cost of the run (wall time, CPU time, average busy cores, peak memory, whole-run
  MLUPS). The machine and cost lines are also printed.
- The GPU solver supports the local inlet density used by the race car, so the studio matches
  the CPU solver for that scenario.
- A logo (`docs/logo/`), used in the README and as the studio window icon.
- `LICENSE-MIT`, `LICENSE-APACHE`, `CONTRIBUTING.md`, `CITATION.cff` and this changelog.
- GitHub Actions CI: headless tests and validation on Linux, a studio build check on Linux, and
  the full test suite on macOS.
- A JOSS paper draft in `paper/`.

### Documentation

- The README is rewritten: quick start, every way to run it, measured performance with the
  hardware named, the race car blockage study, reproducibility, troubleshooting and citation.
- `docs/verification.md` names the measuring machine and lists the race car forces as an open
  item.

## 0.1.0 (2026-11-14)

First version: D2Q9 regularized lattice Boltzmann solver with Smagorinsky LES, Bouzidi curved
walls, scalar transport, ten scenarios, the GPU studio, `nsim validate` against exact solutions
and the Schäfer–Turek benchmark, and `nsim study` grid-convergence studies.
