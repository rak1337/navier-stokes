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

### WP1 results (2026-11-29)

Tools: `src/perturb.rs` (eigenspace, expansion, shift, tilted channel), `src/linalg.rs`
(`Lu`, `null_space`), `examples/wp1_shift.rs`, `examples/wp1_tilted.rs` and
`examples/wp1_channel_shift.rs`. J₁ and J₂ are fourth-order central differences of Jacobians
at s = 0, ±a, ±2a (a = 0.5 in Re for the annulus, 0.005 in target peak speed for the channel).
The 64-bit build:

```bash
cargo build --release --no-default-features --features f64 --target-dir target/f64 --examples
target/f64/release/examples/wp1_shift 16 0.8 0.5
target/f64/release/examples/wp1_tilted 16 7.3 0.8
target/f64/release/examples/wp1_channel_shift 16 7.3 5 0.3137 0.8 0.005
```

**W1.1: hit.** The spectra of J(+a) and J(−a) agree to 2.4e-11 (nearest-match distance).

**W1.2: hit, and stronger than predicted.** M₁ = 0 to 1.5e-12 entrywise, so its eigenvalues
are both zero, not ±iμ. The mirror alone does not force this: the channel below has a symmetry
with the same effect on the spectrum and still has a real ±μ. What else makes M₁ vanish in the
annulus is open.

**W1.3: rates hit, phase missed.** M₂ = LᵀJ₂R + LᵀJ₁SJ₁R per Re² is
[−1.4979e-5, −4.4751e-6; 2.5134e-6, −1.0297e-5], with eigenvalues −1.26379e-5 ± 2.40147e-6 i.
The direct term LᵀJ₂R is [−1.908e-6, 2.127e-6; 2.115e-6, 4.80e-7]. So most of M₂ comes from
the first-order coupling to the rest of the spectrum, J₁SJ₁, and not from J₂.

| Re | predicted rate | dense rate | rate error | predicted π − arg λ | dense π − arg λ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.5 | 3.15947e-6 | 3.15690e-6 | 0.08% | 6.004e-7 | 5.962e-7 |
| 1 | 1.26378e-5 | 1.25971e-5 | 0.32% | 2.401e-6 | 2.334e-6 |
| 2 | 5.05504e-5 | 4.99314e-5 | 1.24% | 9.605e-6 | 8.456e-6 |
| 4 | 2.02187e-4 | 1.94000e-4 | 4.2% | 3.842e-5 | 1.016e-5 |

All four rates are within 5%. The errors grow about 4× per doubling of Re, as an O(s⁴)
remainder should. The theory predicts a complex pair at every Re, and the dense spectra have
one at every Re: hit. At Re = 2 the arg offset is 13.6% high against the 10% allowed: miss. The
offset is the small imaginary part of a nearly real pair, so it carries the remainder with less
headroom than the rate.

**W1.4: miss.** The two rest modes are not wall modes. Each region's Gram matrix is a multiple
of the identity, with exactly the region's share of the cells: inner 44/124, outer 72/124 and
bulk 8/124. The modes are global staggered-momentum fields, jx ∝ (−1)^x and jy ∝ (−1)^y, of
uniform amplitude on every fluid cell (|mean| = rms = 0.1796). The density and the other
momentum component are below 1e-11, and the wall history carries none of the weight. The "one
neutral mode per wall" picture is wrong.

**Where M₂ comes from.** The row split of μ (the eigenvalue of M₂ per Re², real part, the same
for both conjugates) is:

| rows | contribution |
| --- | ---: |
| wall-link rows of wall cells | +1.0149e-4 |
| other rows of wall cells | −1.1299e-4 |
| bulk cells | −1.14e-6 |
| history | 0 |
| total | −1.2638e-5 |

About 91% of the total comes from wall cells. It is the small remainder of two terms eight times
larger, so a model that keeps only the interpolated links gets even the sign wrong. The mode is
global, but the wall drives it.

**W1.5: hit on the main claim, miss on the scaling and on the stated mechanism.** The test used a
channel of height 7.3 between two parallel walls, τ = 0.8, periodic over 16 cells, driven along
the walls. A wall at slope rise/16 has lower edge y = (rise/16)·x + b. Rates are ln|λ| of the
leading period-2 eigenvalue. The prediction from `wp1_channel_shift` (columns 3–5) agrees with the
dense spectrum to 0.2% at u = 0.01 and to 1.1% at u = 0.04 in every case.

| rise | b | unknowns | M₁ eigenvalues (per u) | M₂ eigenvalues (per u²) | dense rate at u = 0.02 |
| ---: | ---: | ---: | --- | --- | ---: |
| 0 | 0.3137 | 1,152 | — | — | below 4e-12 |
| 5 | 0.3137 | 1,053 | −2.761e-3, +2.444e-3 | −1.73e-4, +1.589e-3 | +5.477e-5 |
| 5 | −3.65 | 1,044 | ±2.815e-3 | +2.85e-5, +1.387e-3 | +5.600e-5 |
| 16 | 0.3137 | 1,008 | ±8.58e-4 | −0.1627, +0.1116 | +6.748e-5 |
| 16 | −3.65 | 1,008 | 0 (1e-10) | −0.1628, +0.1117 | +6.494e-5 |

Here u is the target peak speed. The measured peak is 0.695 of it at rise 5 and 0.978 at
rise 16.

* A straight tilted wall drives the mode, so curvature is not needed.
* At slope 5/16 the growth is ∝ u, not u² as predicted. M₁ has a real pair ±μ, and the
  b = −3.65 channel is symmetric under point inversion through a cell corner, which reverses the
  flow. So the spectrum is even in u (the u = ±0.02 rates agree to all digits) but still grows
  at first order.
* The diagonal wall has the same cut fraction on every link, and it grows the fastest: ∝ u² once
  M₁ vanishes (b = −3.65), with M₂ = 0.163 per target u², or 0.170 per peak u². That is 7.8× the
  annulus at N = 16, whose 1.2638e-5 per Re² is 0.0219 per u_max².
* The stated mechanism, variation of q along the wall, is wrong. The flat wall is the only
  neutral case. What the growing cases share is a wall that is not aligned with a lattice axis,
  so the flow crosses the interpolated links obliquely.

**Consequences for the paper.** The mode is a global staggered-momentum mode at rest, and any
wall not aligned with a lattice axis couples it to the flow. A wall without a mirror symmetry
that keeps M₁ at zero makes the growth ∝ u. So the u² law of the annulus is a property of its
symmetry, not of plain CLI. This also bears on the WP3 finding that rate/u_max² is not constant
in N: as the grid changes, so does the balance of the two cancelling wall-cell terms.

## WP2. The viscous cap

Written 2026-11-29. The only data used are the thresholds already in `docs/verification.md` §8.7
(widths 2–24, the minimum over widths reported) and the free-streaming reflection coefficient
R(e^{iω}) given there. Nothing has been run at widths above 24, and no reduced model has been
built.

**Two facts used (derivations, not measurements).**
- *Reduction.* Take channel modes that are uniform along the wall (k = 0). Summed over each
  group of the velocity component along the wall, the linearised D2Q9 TRT equilibrium is the
  D1Q3 one (weights ⅔, ⅙, ⅙, c_s² = ⅓). The even and odd parts commute with the group sum.
  D1Q3's only odd moment is the conserved j, so its odd non-equilibrium part is zero, and the
  k = 0 dynamics is D1Q3 BGK at τ, whatever Λ is. On a flat wall every crossing link has the
  same q, and at k = 0 a diagonal neighbour carries the same value as the normal one. So rule (2)
  maps to the same rule on D1Q3.
- *Low-frequency gain.* Expanding the free-streaming R for small ω gives
  ln|R(e^{iω})| = −ω² β(1 + 3κ − β)/(2(1 + κ)²) + O(ω⁴). Its value at ω = 0 is zero, because
  R(1) = 1 by mass conservation, and it is even in ω. Assume the same structure holds with
  collisions. Then one reflection gains a(β, q, τ)·ω² + O(ω⁴). A gap sound mode has
  ω = c_s π/H, with H = w − 1 + 2q. Over a round trip it gains 2aω² ∝ 1/H². The D1Q3 bulk damps
  sound at the amplitude rate νk² (longitudinal diffusivity 2ν), which over the round trip
  2H/c_s is 2νπ²/(H c_s) ∝ 1/H. The threshold is where the two balance, a(β_c, q, τ) = ν H/c_s³.

**W2.1 (reduction).** A dense D1Q3 BGK channel with rule (2) has every eigenvalue in the D2Q9
channel spectrum to 1e-10, at widths 3, 4 and 12, τ = 0.505, q = 0.9, β = 0.1. The crossing
mode at every threshold of the §8.7 table with q ≥ 0.7 is a k = 0 mode: bisection on D1Q3
reproduces those β_c to 1% (relative). No prediction for q = 0.6, whose τ = 0.5001 threshold
is set at width 12 and does not fit the trend.

**W2.2 (wide gaps are safer).** For q ∈ {0.9, 0.99} and τ ∈ {0.501, 0.505}:
- At widths 24, 48 and 96, the crossing mode is the fundamental gap sound mode, with
  |arg λ| = π c_s/H within 10%.
- C(w) = β_c(2q − 1)/(τ − ½) grows linearly in w: C(96)/C(48) ∈ [1.8, 2.1] and
  C(48)/C(24) ∈ [1.6, 2.1].
- So inf_w C is reached at w ≤ 4, and the default coefficient 8 is not broken by wide gaps.
- The kill condition, as in the plan: if C(96) < C(24), the 1/H² gain argument is wrong and the
  default is suspect.

**W2.3 (closed form).** To follow, committed before any run at widths 48 or 96: a from the
half-space reflection of D1Q3 BGK with rule (2), and from a(β_c) = νH/c_s³ a predicted β_c at
widths 48 and 96.

### W2.3 numbers (2026-11-29, before any run at widths 24, 48 or 96)

`examples/wp2_gain` computes a = ln|R_wall|/ω² from the half-space reflection (`gapmodes::reflection`)
at ω = 10⁻³. Two facts came out of it before any channel run:

- The slope at β = 0 has a closed form as τ → ½: ∂a/∂β = √3 (q − ⅔)(q + ½), matched to 10⁻⁶ at
  eleven q from 0.05 to 0.999. It changes sign at q = ⅔: below it, the lag damps the fundamental,
  which is why q = 0.6 crosses through some other mode.
- With νH/c_s³ = √3 εH (ε = τ − ½), the linear threshold is β_c ≈ εH / ((q − ⅔)(q + ½)). The
  curvature of a in β is positive (½∂²a/∂β² ≈ 0.56–0.62 for q = 0.9–0.99), so the full solve
  gives lower β_c than this.

Predicted β_c, from a(β_c) = νH/c_s³ solved with the full a(β) (leading order in ω):

| w | q | τ | H | β_c | linear form | C = β_c(2q−1)/ε |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 0.9 | 0.501 | 24.80 | 7.080e-2 | 7.592e-2 | 56.6 |
| 24 | 0.9 | 0.505 | 24.80 | 2.922e-1 | 3.796e-1 | 46.7 |
| 24 | 0.99 | 0.501 | 24.98 | 4.989e-2 | 5.185e-2 | 48.9 |
| 24 | 0.99 | 0.505 | 24.98 | 2.207e-1 | 2.593e-1 | 43.3 |
| 48 | 0.9 | 0.501 | 48.80 | 1.318e-1 | 1.494e-1 | 105.5 |
| 48 | 0.9 | 0.505 | 48.80 | 4.967e-1 | 7.469e-1 | 79.5 |
| 48 | 0.99 | 0.501 | 48.98 | 9.468e-2 | 1.017e-1 | 92.8 |
| 48 | 0.99 | 0.505 | 48.98 | 3.897e-1 | 5.083e-1 | 76.4 |
| 96 | 0.9 | 0.501 | 96.80 | 2.389e-1 | 2.963e-1 | 191.1 |
| 96 | 0.9 | 0.505 | 96.80 | 8.137e-1 | 1.482 | 130.2 |
| 96 | 0.99 | 0.501 | 96.98 | 1.770e-1 | 2.013e-1 | 173.5 |
| 96 | 0.99 | 0.505 | 96.98 | 6.642e-1 | 1.007 | 130.2 |

Committed claim: the exact D1Q3 threshold (bisection on the channel map) agrees with this table to
within 15% at w = 24, 10% at w = 48 and 5% at w = 96, with the error falling as w grows, since the
neglected terms are O(ω⁴) with ω = πc_s/H. Kill condition: an error that does not fall with w.

This table also revises W2.2 before measurement. Because a is convex in β, C grows more slowly than
H at ε = 0.005: the predicted C(96)/C(48) is 1.81, 1.64, 1.87 and 1.70 in the order above, so two of
the four cases are predicted to fall below the [1.8, 2.1] band that W2.2 committed. W2.2 stands as
written and will be scored as written. This table is the sharper claim.
