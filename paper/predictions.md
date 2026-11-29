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

## WP1. Why the mode grows with flow

Written 2026-11-29, after measuring only the rest Jacobian J₀ and before computing any J₁ or J₂.

**Already measured (method step, not a prediction).** On the N = 16 annulus at rest, τ = 0.8
(1,116 unknowns), plain CLI has two eigenvalues within 2e-11 of −1. The pivoted QR of J₀ + I
drops by eight decades at rank 1,114 (2.3e-10 against 2.4e-2 before it), so the geometric
multiplicity is 2. The left and right null spaces have a well-conditioned LᵀR (its smallest
pivot is 1.0), so λ = −1 is semisimple, not a Jordan block. The next branch modes are a
degenerate pair at −0.99598. So the theory is degenerate: the eigenvalues that leave −1 are
those of the 2 × 2 matrix −I + s M₁ + s² M₂, with M₁ = LᵀJ₁R and M₂ = LᵀJ₂R + LᵀJ₁SJ₁R
(`src/perturb.rs`), where s is the signed Reynolds number. This explains the complex pair at
Re = 2 (W3.1): two eigenvalues interact.

**A symmetry.** The lattice annulus is invariant under the mirror x → N − x, which maps cell
centres to cell centres and the curved wall to itself. The manufactured stream function has
g(π − θ) = g(θ), so ψ is even in x, and the mirror maps the field (u, v) to (−u, −v). Its force
is then exactly the force for −s. So the mirror P gives P J(s) P⁻¹ = J(−s), and the spectrum is
even in s.

**W1.1 (symmetry).** The dense spectra of J(+a) and J(−a) at Re = ±0.5 agree to 1e-10. On the
eigenspace of −1, P M₁ P⁻¹ = −M₁, so the eigenvalues of M₁ come as ±μ or are both zero.

**W1.2 (no first-order growth).** The eigenvalues of M₁ have zero real part, to below 1e-6 of
‖M₁‖ (or M₁ = 0). A real ±μ would make one mode grow at a rate ∝ u, and the measured rates grow
by a factor 3.9–4.0 per doubling of u.

**W1.3 (second order reproduces the rates).** The largest |λ| of −I + s M₁ + s² M₂ gives the
dense plain-CLI rates at N = 16, τ = 0.8 (3.16e-6, 1.26e-5, 4.99e-5 and 1.94e-4 at Re = 0.5, 1,
2 and 4) within 5% each. It also predicts which of these are a complex pair, and at Re = 2 it
gives arg λ = ±(π − 8.5e-6) within 10%.

**W1.4 (where the two modes live).** Each of the two rest modes is concentrated on one wall:
more than 90% of |r|² lies within two cells of the inner circle for one and of the outer circle
for the other. If they are both spread over both walls, the "one neutral mode per wall" picture
is wrong.

**W1.5 (cut-fraction variation, not curvature).** Plain CLI grows ∝ u² along a straight wall
cutting the lattice at a slope that is not a lattice direction, where q varies along the wall:
a channel with both walls at slope 5/16 in a 16-periodic box, driven along the walls. The flat
channel (constant q) staying neutral is the control (`docs/verification.md` §8.5). If the
tilted channel stays neutral, the mechanism is curvature, and the paper says that instead.
