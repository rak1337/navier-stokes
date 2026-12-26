# AGENTS.md

A 2D lattice Boltzmann Navier–Stokes engine (Rust library `navier-stokes`, CLI `nsim`). See README.md for
the method, the scenarios and the validation results, and CONTRIBUTING.md for what a change must
show. CHANGELOG.md records each release.

## Working rules

- `cargo test --release` must pass, and `nsim validate --full` must pass after any change to
  `lbm.rs`, `lattice.rs`, the boundaries or `diagnostics.rs`. Do not loosen a tolerance to get a
  pass. Find the cause instead.
- The kernel in `lbm.rs` sets the throughput. Measure MLUPS before and after a change to it, on
  the same machine. `nsim run` prints it and writes it, with the machine, to `run.txt`.
- Lattice velocities stay at or below 0.1. New flow scenarios start from rest and use the inlet
  ramp and sponge (`Sim::with_inlets`).
- Boundaries that were tried and rejected: a velocity bounce-back (Ladd) inlet, which traps an
  organ-pipe acoustic mode together with the pressure outlet, and a zero-gradient outflow, which
  gives a cylinder Strouhal number that is too low.
- Generated output goes to `out/`, which is not source.
- A number quoted in the README or `docs/verification.md` comes from a fresh run. Update it when
  a change moves it.
- Releases: bump `version` in `Cargo.toml`, `CITATION.cff` and the README citation, add a
  CHANGELOG.md entry, then tag `vX.Y.Z` on main.

## Skills

Selected with skill-hub from agent-skills on 2026-11-12. Re-run skill-hub when the work changes.

| Skill | Why it is here |
| --- | --- |
| incremental-implementation | The solver grows one physical feature at a time (boundaries, LES, thermal), and each step is validated before the next. |
| codebase-design | Keeps solver, scenarios, rendering and I/O separate as 3D and GPU backends arrive. |
| performance-optimization | Throughput (MLUPS) is the main constraint; kernel changes need measurement, not guesses. |
| docs-writer | The README carries the method, the lattice-unit guidance and the validation tables, which must stay true. |

Plugins to install: none.
Missing setup: none (ffmpeg is installed for MP4 output and muxed audio).

## Merging and CI

- Merge only when every check on the pull request's latest commit has finished and passed. A check that is already red
  on `main` still blocks the merge. If the cause is a clear bug that you can fix and verify, fix it in its own pull
  request first. If the fix would change design, dependencies or anything else nobody asked for, leave this one open
  and say which check is red and what you would change. Do not loosen or skip a check to get there.
- In cloud sessions `gh pr`, `gh issue` and `gh release list` can fail because they need GraphQL. Use REST:
  `gh api repos/{owner}/{repo}/pulls -f title=... -f head=... -f base=main -f body=...`.
- To wait for CI, follow the run itself (`gh run watch <id>`) instead of sleeping for a fixed time.
