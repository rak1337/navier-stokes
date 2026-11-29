# Predictions

Each prediction is committed before the run that tests it, so the git history shows it came
first. Results are added below each one afterwards, marked **hit** or **miss**, and a miss is
explained or the claim it supports is withdrawn. See `paper/research-plan.md`.

## WP3. Matrix-free Arnoldi on P = (I − J)/2

Written 2026-11-29, before the tool exists.

All cases: the manufactured annulus of `src/mms.rs`, TRT at Λ = 3/16, τ = 0.8, 64-bit build.
The base state is converged with damped CLI, then the wall is switched to plain CLI (they share
the steady state; `NSIM_MMS_SPECTRUM=cli` does the same for the dense spectrum). The staggered
rate is ln|λ| of the Ritz value with |arg λ| > 0.9π and the largest modulus.

**W3.1 (reproduction).** At N = 16, Re = 2, the Arnoldi staggered eigenvalue equals the dense
spectrum's to within 1e-10 in λ. The dense rate is 4.993e-5 (`docs/verification.md` §8, the
N = 16 table).

**W3.2 (prediction, independent method).** At N = 64, Re = 5, the Arnoldi staggered rate lies
in [5.0e-6, 8.5e-6] per step. That band is the two Lyapunov estimates for this case in
`paper/paper.md` §3 (+5.7e-6 in the text and 7.5e-6 in the table), widened by 10%. The
Lyapunov run includes a mass correction every 8 steps and the Jacobian does not. The
prediction assumes the staggered mode carries no net mass, so the correction does not touch
it. A miss means either the Lyapunov runs or this assumption is wrong.

**W3.3 (measurement, no prediction).** The coefficient rate/u_max² at N = 32, 64 and 128,
Re = 5. The dense spectra give 0.022–0.023 at N = 16 and 24, and the Lyapunov runs give about
0.009 at N = 64 (`docs/verification.md` §8). The grid trend is an input to WP1, not a test.

### WP3 results (2026-11-29)

**W3.1: hit.** |λ| = 1.000049932693 (Arnoldi) against 1.000049932694 (dense), residual
‖Jz − λz‖ = 1.3e-11. The first attempt missed: with a Krylov dimension of 80 the iteration
stalled at a rate of 4.49e-5 after 60 cycles. The cause was that the mode is not a real
eigenvalue, as `docs/verification.md` and `paper/paper.md` §3 said, but a complex-conjugate
pair at arg λ = ±(π − 8.5e-6), with the next mode at |λ| = 0.9962. Treating the mode as complex
and raising the dimension to 150–200 fixed it. Both documents are corrected.

**W3.2: hit, near the edge of the band.** At N = 64, Re = 5: rate 8.295e-6, residual 2.7e-12,
a real eigenvalue. The predicted band was [5.0e-6, 8.5e-6]. The value is 11% above the paper's
table (7.5e-6) and 46% above its text (+5.7e-6). So the text value is the inaccurate one, and
§3 of the paper should quote the Arnoldi rate when it is rewritten (WP6).

**W3.3: measured.** Plain CLI, τ = 0.8, Re = 5:

| N | u_max | rate | rate/u_max² |
| ---: | ---: | ---: | ---: |
| 32 | 0.0601 | 7.313e-5 | 0.0203 |
| 64 | 0.0300 | 8.295e-6 | 0.0092 |
| 128 | 0.0150 | 3.670e-7 | 0.0016 |

N = 128 needed a Krylov dimension of 500. At 200 it stalled at a residual of 2.7e-6 and a
meaningless rate of −2e-7. **Input to WP1:** rate/u_max² is not constant in N. It falls 2.2×
and then 5.6× per doubling. So "rate ∝ u²" holds at a fixed grid (the N = 16 Re sweep) but
not across grids at fixed Re, and the coefficient depends on the grid's set of cut fractions.
WP1's prediction 2 should be stated at a fixed N. WP1 should also test whether the
coefficient follows the spread of q along the wall, which changes irregularly with N.
