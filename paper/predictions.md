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

### WP2 results (2026-11-29)

Tools: `src/gapmodes.rs`, which provides the D1Q3 channel map, the half-space reflection and an
exact D2Q9 TRT Bloch map at wavenumber k along the wall, and `examples/wp2_gain.rs` and
`examples/wp2_wide.rs`. `spectrum::channel_lbm_period` sets the number of cells along the walls.
The Bloch map matches the dense lattice to 1e-10 in four configurations (widths 3–6,
q = 0.3–0.99, τ = 0.501–0.8, Λ = 1/12, 3/16 and ¼), and a unit test checks it.

```bash
cargo build --release --no-default-features --features f64 --target-dir target/f64 --examples
target/f64/release/examples/wp2_wide 24 48 96
target/f64/release/examples/wp2_wide table
NSIM_CLI_LAG_SLOPE=0 NSIM_CLI_LAG_TOP=0 NSIM_CLI_LAG_VISC=0 target/f64/release/examples/wp2_wide d2q9 24 48 96
target/f64/release/examples/wp2_wide kscan 48 0.9 0.505 12
```

**W2.3: hit.** Exact D1Q3 β_c from bisection, and the error of the prediction:

| w | q = 0.9, τ = 0.501 | q = 0.9, τ = 0.505 | q = 0.99, τ = 0.501 | q = 0.99, τ = 0.505 | error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 7.19068e-2 | 2.95902e-1 | 5.07770e-2 | 2.24170e-1 | −1.27% to −1.75% |
| 48 | 1.32330e-1 | 4.98230e-1 | 9.51169e-2 | 3.91213e-1 | −0.31% to −0.45% |
| 96 | 2.39126e-1 | 8.14327e-1 | 1.77242e-1 | 6.64863e-1 | −0.08% to −0.11% |

The error falls by about 4 per doubling of w, as O(ω²) relative terms with ω = πc_s/H would.
It lies well inside the committed 15%, 10% and 5%. The kill condition did not trigger.

**W2.2: three of four parts hit, one split.**
- Fundamental: hit. At every threshold above, the crossing D1Q3 mode has
  |arg λ| = 0.994–0.999 πc_s/H.
- C(48)/C(24) = 1.84, 1.68, 1.87 and 1.75, all inside [1.6, 2.1]: hit.
  C(96)/C(48) = 1.807, 1.634, 1.864 and 1.699: two of four are below 1.8, a miss for those two.
  This is the split W2.3 predicted beforehand, from the convexity of a in β.
- inf_w C at w ≤ 4: hit. Scanning every width up to 64, the minimum is at w = 3 in all four
  cases (C_min = 16.67, 14.96, 14.34 and 13.44).
- Kill condition (C(96) < C(24)): not triggered.

**W2.1: part A hit, part B missed the 1% figure.** The D1Q3 eigenvalues lie in the D2Q9 spectrum
to 9.5e-11. D1Q3 bisection reproduces the old §8.7 table to within 1.75%, not the committed 1%.
The old table was the imprecise one: it was bisected in D2Q9 over widths 2, 3, 4, 12 and 24
only, and in places it named width 4 where width 3 sets the threshold. Full D2Q9 confirms the
fresh D1Q3 thresholds to ±0.5%. At 0.995 and 1.005 times each, the mode is damped and growing
respectively, at the extreme cells (2, 0.55, 0.5156), (3, 0.8, 0.5156), (2, 0.6, 0.52),
(3, 0.9, 0.52) and (11, 0.6, 0.5001), at all four cases at widths 24 and 48, and at three of the
four at width 96. Six narrow cases were checked with 8 and 16 cells along the walls as well as 3.
Over the fresh 9 × 6 table the minimum C is 6.23 (q = 0.55, τ = 0.5156, w = 2, β_c = 0.97). The
smallest ratio of β_c to the default lag is 1.68 (q = 0.8, τ = 0.5156, w = 3). At q = 0.55,
τ = 0.52 nothing crosses below β = 1.

**Unpredicted 1: the slope.** As τ → ½, ∂a/∂β at β = 0 is (q − ⅔)(q + ½)/c_s, to 10⁻⁶ at
eleven q. It is a fit, not yet derived. It explains the q = 0.6 anomaly: below q = ⅔ the lag
damps the fundamental.

**Unpredicted 2: a wall-local branch at k ≠ 0.** The exception at width 96 (q = 0.9,
τ = 0.505) is not the fundamental. With 3 cells along the wall, D2Q9 grows at +2.8e-3 per step
already at 0.995 × 0.814. The Bloch map gives β_c(k) for k/π = 0, 1/12, …:
- at w = 4: 0.096, 0.137, 0.239, 0.365, 0.453, …, 0.804 at k = π, rising monotonically;
- at w = 24: 0.296, 0.457, 0.623, 0.718, 0.683, 0.686, 0.706, …, 0.807;
- at w = 48: 0.498, 0.715, 0.862, 0.722, 0.683, 0.686, 0.706, 0.732, …;
- at w = 96: 0.814, none below 1, 0.866, 0.722, 0.683, 0.686, 0.706, 0.732, ….
Near k/π = 1/3 the minimum is 0.6827 at w = 24, 48 and 96 alike, with arg λ ≈ ±0.17–0.28π. It does
not depend on the gap, so it is a mode bound to one wall. Wide-gap thresholds therefore do not
grow without limit. At q = 0.9, τ = 0.505 they stop near 0.68, which is C ≈ 109, against the
default lag of 0.05 there. The k = 0 analysis governs every width up to about 48. Beyond that the
wall-local branch does, and it is still 13 times above the default. At q = 0.99, τ = 0.501 the
branch is width-independent too (0.339, 0.363, 0.413, … from k/π = ¼ at w = 48 and 96), but
k = 0 crosses first at both widths (0.0951 and 0.177).

**Unpredicted 3: a width-3 resonance of plain CLI.** The default lag was scanned with the Bloch
map over k = πj/24, j = 0–24, at widths 2–4, 20 values of q and 13 values of τ from 0.5001 to 32.
Of the 19,500 cases, 2 grow, both at w = 3, τ = 32, with q = 0.001 and 0.005. At widths 5, 6,
8, 12 and 24 none of 32,500 grow (slowest −4.44e-7). The dense lattice
with 6 cells along the walls confirms the growth. At q = 0.001, τ = 100 and Λ = 3/16 it grows at
+3.92e-3 per step for plain CLI and at +5.26e-3 with the default lag (`wp2_wide rules 3 0.001
100 6`). The growth appears only at width 3 (widths 7, 9, 10, 11 and 15 are damped), for
q ≲ 0.01, at τ ≥ 16 (τ = 8 is damped), and for k/π ≈ 0.31–0.36, with λ ≈ ±i. Plain CLI grows
there at every Λ (+3.59e-3 to +4.48e-3), so the lag did not create it. It does make it worse
(+4.93e-3 to +5.81e-3). Bouzidi, MGULI and MGLI are damped, and MGDLI diverges (+6.35). At
q = 0.01, plain CLI is neutral (3e-11). The damped rule is damped there at Λ = 3/16, but grows at
+5.8e-4 at Λ = 1/12. The scans of §8.3 and §8.7 could not show this, because their channels are
8 cells wide or have a period of 3 along the wall, and k = π/3 needs a period of 6. This refutes
the paper's earlier sentence that every rest configuration tested was damped, so that sentence
goes.

## WP4. Porous media at moderate Re

Written 2026-11-29, before any forward run of plain CLI, MGLI or Bouzidi beyond two pilots.

**Setup** (`src/porous.rs`, `examples/wp4_porous.rs`; `nsim study porous` is not wired in yet
because `src/main.rs` carries unrelated uncommitted work).
- The bed is 16 equal disks in a periodic unit square, at porosity φ = 0.5 or 0.7. The disks
  start on a 4 × 4 lattice and take 2,000 hard-disk Monte Carlo sweeps (seed 1). Every surface
  gap is at least r/4; the realised minimum is 0.253r at φ = 0.5 and 0.297r at φ = 0.7.
- It is sampled on an L × L grid with d = 2rL, so d = 25.5 cells at φ = 0.5 and L = 128.
- TRT runs at Λ = 3/16. A body force F along x ramps linearly from rest over
  max(2000, (L/8)²/ν) steps.
- Mass is restored after every step. A correction every 8 steps, as in `mms.rs`, is a period-8
  kick. Its ω = π component kept a neutral 2.5e-6 one-step oscillation in damped CLI, which a
  residual over an even interval cannot see.
- k = ν u_s/F with u_s = Σ_fluid u_x/L², and Re = u_s d/ν.
- Two residuals, both relative, over fluid cells: R₂₀₀ = ‖u(t) − u(t − 200)‖/‖u‖ (the usual
  test, even interval) and the one-step S = ‖u(t) − u(t − 1)‖/‖u‖, which sees the staggered
  mode. "Converged" means both are below 1e-10.

**Pilots (damped CLI and one Bouzidi, used to size the runs).**
- φ = 0.5, L = 128: k/d² = 3.5993e-3 at τ = 0.52 and τ = 0.8, the same to 1e-5. Bouzidi gives
  3.6507e-3 at τ = 0.8.
- φ = 0.7: k/d² = 3.73e-2.
- Damped CLI converges at Re = 0.1–24.7 (τ = 0.52) in 55,000–81,000 steps, at 115–130 MLUPS.
- At L = 128 and τ = 0.52, u_max ≤ 0.1 allows Re ≲ 45.

**The staggered rate about the damped steady state** (WP3 Arnoldi on plain CLI's step, φ = 0.5,
L = 128). The slowest transient's decay is fitted from damped-CLI histories where 1e-9 < R₂₀₀ <
1e-3.

| τ | Re | u_max | plain-CLI σ (per step) | mode residual | transient decay | σ/decay |
| --- | --- | --- | --- | --- | --- | --- |
| 0.52 | 0.100 | 0.0003 | +4.05e-8 | 8e-9 | — | — |
| 0.52 | 0.999 | 0.0029 | +2.53e-7 | 8e-6 | 4.2e-4 | 6e-4 |
| 0.52 | 9.47 | 0.0251 | +1.02e-5 | 1e-4 | 6.0e-4 | 0.017 |
| 0.52 | 24.7 | 0.0550 | +1.33e-4 | 4e-6 | 1.11e-3 | 0.12 |
| 0.52 | 31.2 | 0.0658 | +2.02e-4 | 6e-9 | 1.09e-3 | 0.19 |
| 0.8 | 0.100 | 0.0044 | +7.47e-7 | 3e-6 | 7.9e-4 | 9e-4 |
| 0.8 | 0.999 | 0.0435 | +8.93e-6 | 2e-10 | 9.1e-4 | 0.010 |

- σ > 0 at every point: plain CLI's staggered mode grows with any flow through this bed.
- At τ = 0.8, σ ∝ Re^1.08, linear in u as WP1 predicts for walls not aligned with the lattice.
- At τ = 0.52 it steepens: exponents 0.8, 1.6, 2.7 and 1.8 between successive points.
- The Re = 9.47 rate has a mode residual 10× its value, so it is the least certain entry.

**W4.1 (the plan's onset criterion is not where failure happens).** The plan's criterion is σ
overtaking the slowest transient's decay. Extrapolating σ/decay (log-log slope 1.9–2.0 over the
last three τ = 0.52 points) puts that at Re ≈ 70–75 (35–150). That is beyond u ≤ 0.1 at L = 128, so
by that criterion plain CLI converges at every reachable Re. The prediction instead is that
failure is set by the seeded amplitude.
- The start-up seeds the mode at a one-step amplitude A₀, read at the end of the ramp of each
  plain run. It then grows as A₀e^{σt}.
- R₂₀₀ sees it as 200σA(t).
- So under the usual R₂₀₀ test alone, plain CLI stops converging where
  200σA₀e^{σt_c} = 1e-10, with t_c the damped run's convergence time (75k, 64k and 53k steps at
  Re = 1, 9.5 and 24.7).
- With σ interpolated log-log in Re, this gives Re* ≈ 12 for A₀ = 1e-8, 6 for 1e-7 and 20 for
  1e-10.
- Prediction: the measured onset of R₂₀₀-failure at τ = 0.52 (Re = 1, 3, 5, 8, 12, 16, 20, 25
  and 31, at most 2M steps) lies within a factor of 2 of the Re* computed from the measured A₀.

**W4.2 (the one-step test).**
- If A₀ ≥ 1e-10, then since σ > 0, S never falls below 1e-10. Plain CLI then fails the full test
  at every Re, including 0.1.
- Where σ·2M > ln(1/A₀) (τ = 0.52, Re ≳ 10; τ = 0.8, Re ≳ 1) the mode reaches O(1) within 2M
  steps and the run blows up.
- Damped CLI meets both tests at every Re.

**W4.3 (the rate is the rate).** In plain-CLI forward runs where 2M steps give at least 10
e-folds (τ = 0.52, Re ≥ 9.5; τ = 0.8, Re = 1), the late-time growth rate of S matches the
Arnoldi σ within a factor of 2. A mismatch beyond that means the mode in the runs is not the
one Arnoldi finds.

**W4.4 (τ spread).** At Re = 0.1 and L = 128, over τ ∈ {0.51, 0.52, 0.6, 0.8, 1, 1.5, 2}, for
φ = 0.5 and 0.7:
- Damped CLI's spread (max − min)/mean of k is ≤ 1e-4.
- MGLI has CLI's steady state, so where it converges its k equals damped CLI's to 1e-6.
- Bouzidi's spread is ≥ 1e-2, at least 100× damped CLI's. The plan asked for ≥ 10×.

**W4.5 (order).**
- At Re = 0.1, τ = 0.8 and L = 128, 256, 512, damped CLI's observed order is in [1.5, 2.5].
- The Richardson-extrapolated k of damped CLI and Bouzidi agree within 0.5%.
- The disks are fixed in box units, so q changes with L and the order may be erratic. If so,
  that is reported, not hidden.

**Kill criterion, from the plan.** If plain CLI converges under both tests at every reachable Re,
WP4 becomes one paragraph.

### WP4 results (2026-11-29)

All runs use the 64-bit build. Raw output is in `out/wp4/` (`plain_summary.csv` and
`plain_t*_re*.txt` for the plain-CLI Re sweep, `tau_spread_L128.csv`, `order_t08.csv`,
`order_t08_more.csv` and the `arnoldi_*.txt` files).

**Correction to the Arnoldi table.** The Re = 9.47 entry, rerun with a 400-vector Krylov space,
gives σ = +1.55e-5 (mode residual 4.6e-5), not 1.02e-5. Log-log interpolation of the forward
rates at Re = 7.69 and 11.2 gives 1.47e-5 there, so the new value is the right one.

**Plain CLI over Re, φ = 0.5, L = 128, τ = 0.52** (Re is the value reached; where plain CLI
collapsed it is damped CLI's Re at the same force):

| Re | steps | R₂₀₀ < 1e-10 first at | final S | outcome | late growth of S | Arnoldi σ |
| --- | --- | --- | --- | --- | --- | --- |
| 0.999 | 152,800 | 80,400 | 1.0e-10 | converged | decays, −1.3e-5 | +2.5e-7 |
| 2.98 | 183,200 | 78,600 | 1.0e-10 | converged | decays | — |
| 4.91 | 2M | 76,000 | 6.3e-8 | S fails | +3.58e-6 | 4.7e-6 (interp.) |
| 7.69 | 2M | 71,600 | 6.9e-3 | S fails | +9.07e-6 | 1.06e-5 (interp.) |
| 11.2 | 2M | 65,200 | 2.0 | saturates; k wrong ×12 | +2.17e-5 | 2.26e-5 (interp.) |
| 15.3 | 2M | 61,400 | 2.0 | saturates; k wrong ×25 | +4.53e-5 | 4.54e-5 (interp.) |
| 19.1 | 1.58M | 58,400 | 2.0 | unhealthy | +7.60e-5 | 7.47e-5 (interp.) |
| 24.7 | 1.01M | never (min 5.9e-10) | 2.0 | blows up | +1.33e-4 | +1.33e-4 |
| 31.2 | 0.66M | never (min 5.3e-9) | 2.0 | blows up | — | +2.02e-4 |

At τ = 0.8: Re = 0.1 passes R₂₀₀ at 17,800 steps but S is still 1.55e-10 at 2M (decaying at
−2.2e-7 per step); Re = 1 passes R₂₀₀ at 18,800 and then S grows at +8.92e-6 (Arnoldi 8.93e-6)
to 0.14 at 2M. Damped CLI meets both tests at every one of these points.

**W4.1: missed as written.** The measured onset of R₂₀₀-failure at τ = 0.52 lies between
Re = 19.1 and 24.7. The one-step amplitude at the end of the ramp is 2.2–2.7e-5 at every Re;
taking that as A₀, as the prediction says, gives Re* < 1, off by more than 10×. The ramp's S is
mostly decaying transients, not the growing mode. Back-extrapolating the growing part of S to
the ramp's end gives a seed of about 1e-10 at Re = 5–8 (5e-10 to 9e-8 at higher Re), and A₀ =
1e-10 gives Re* ≈ 20, inside the measured bracket. That is a post-hoc reading, not a hit.

**W4.2: partly missed.**
- Plain CLI did meet both tests at τ = 0.52, Re = 1 and 3, both times only just (S = 9.995e-11
  and 9.996e-11), because the growing mode's own seed is far below 1e-10 there.
- At Re = 0.1 over τ = 0.51–2 it fails the one-step test at 6 of 7 τ for φ = 0.5 (passing at
  τ = 0.51) and at 2 of 7 for φ = 0.7 (τ = 0.6 and 2; three of the five passes stop within 0.2%
  of the threshold).
- At τ = 0.52 it fails at every Re ≥ 4.9. The O(1) prediction holds: S reaches 7e-3 at
  Re = 7.7, saturates at Re ≥ 11, and the run is lost from Re = 19.
- Damped CLI meets both tests everywhere: Re = 0.1–24.7 at τ = 0.52, every τ at Re = 0.1, and
  every resolution below.

**W4.3: hit.** The late growth rate of S is 0.77–1.02 times the Arnoldi σ (log-log
interpolated between the Arnoldi points) at every fitted point, and equals it at Re = 24.7
(τ = 0.52) and Re = 1 (τ = 0.8).

**W4.4: hit at φ = 0.5, partly missed at φ = 0.7.** k/d² at Re = 0.1, L = 128:

| φ | damped CLI spread | MGLI vs damped | Bouzidi spread | ratio |
| --- | --- | --- | --- | --- |
| 0.5 | 6.2e-5 | identical (all printed digits) | 6.1e-2 | 1,000 |
| 0.7 | 3.3e-4 | identical | 2.1e-2 | 63 |

At φ = 0.7 damped CLI's k falls with τ roughly as (τ − ½)² (relative change 1.4e-5, 5.0e-5,
1.6e-4 and 3.3e-4 at τ = 0.8, 1, 1.5 and 2 against τ = 0.51), which misses the ≤ 1e-4 bound and
the ≥ 100× ratio, though it meets the plan's ≥ 10×. It is a discretisation error: at L = 256
the change from τ = 0.52 to 2 is 8.5e-5, 3.9× smaller than at L = 128. Where plain CLI is computed its k equals
damped CLI's to 3e-9: the same steady state.

**W4.5: order missed (not measurable), Richardson agreement hit.** k/d² at τ = 0.8, Re = 0.1,
over L = 128–512 (ten resolutions):

| L | 128 | 160 | 192 | 224 | 256 | 288 | 320 | 384 | 448 | 512 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| φ = 0.5, damped (×1e-3) | 3.5993 | 3.5804 | 3.5809 | 3.5785 | 3.5828 | 3.5854 | 3.5877 | 3.5899 | 3.5899 | 3.5901 |
| φ = 0.5, Bouzidi | 3.6507 | 3.6142 | 3.6039 | 3.5967 | 3.5960 | 3.5963 | 3.5963 | 3.5960 | 3.5946 | 3.5936 |
| φ = 0.7, damped (×1e-2) | 3.7307 | 3.7307 | 3.7260 | 3.7276 | 3.7284 | 3.7286 | 3.7281 | 3.7296 | 3.7297 | 3.7302 |
| φ = 0.7, Bouzidi | 3.7491 | 3.7423 | 3.7347 | 3.7344 | 3.7334 | 3.7325 | 3.7314 | 3.7319 | 3.7314 | 3.7315 |

- Damped CLI's k is not monotone in L: the 128–256–512 differences change sign at φ = 0.5, and
  a fit k∞ + CL^(−p) over all ten points runs to the edge of the p range with an rms scatter of
  1.5e-3 (φ = 0.5) and 3.5e-4 (φ = 0.7). The scatter, not a power law, sets its error. The
  disks are fixed in box units, so every link's q changes with L, and the 0.25r gaps are 3–13
  cells wide; which of these drives the scatter is not established.
- Bouzidi's error is a smooth, larger trend: 1.6% at L = 128 against damped CLI's 0.19%
  (φ = 0.5), measured from the extrapolated value.
- Richardson (p = 2, L = 256 and 512): damped 3.59252e-3, Bouzidi 3.59285e-3 at φ = 0.5
  (9e-5 apart); 3.73077e-2 and 3.73083e-2 at φ = 0.7 (2e-5 apart). A p = 2 fit over L ≥ 256
  agrees to 1e-4 and 2e-5. Within 0.5%: hit.

**Kill criterion: not triggered.** Plain CLI fails the one-step test at Re = 0.1 for most τ and
at every Re ≥ 4.9 (τ = 0.52), and from Re = 11 it gives the wrong permeability by an order of
magnitude or blows up. Damped CLI gives the CLI steady state in every case.

## WP5. An independent reference code

Written 2026-12-02, before any line of the reference code.

**Change of method.** The plan asked for NumPy, SciPy, SymPy and mpmath, which would be a PyPI
download. The three checks are small, so the reference uses the Python standard library only, in
`paper/reference/`. That needs no download, and it has no dependencies shared with anything else.
It is written from the paper's Eqs. (1)–(3) and the problem definitions only. Those are the
geometry, Re, Guo forcing with TRT, the link fractions found by bisection, and the fallback to
halfway bounce-back when x_f + c_i is solid; they were read from `src/mms.rs`, `src/spectrum.rs`
and `src/lbm.rs`. No kernel code is ported. Eigenvalues come from its own complex Hessenberg
QR. For the annulus they come from Arnoldi on P = (I − J)/2, with J·v from central differences
of the step.

**Predictions.**
- **W5.1 (bound 5).** In the 12-cell flat channel (D2Q9, TRT Λ = 3/16, three cells along the
  wall, so wavenumbers 0 and ±2π/3), τ = 1000, fixed β = ¼ on every link: the smallest stable q
  is 0.0713 ± 0.0002. `nsim` gives 0.0713 and the bound gives 0.0714.
- **W5.2 (one β_c point).** At q = 0.9, τ = 0.505, modes uniform along the wall, widths 2–24:
  the smallest growing fixed β is 0.0935 within 0.5%, set by width 3 or 4.
- **W5.3 (u² growth).** N = 16 annulus, τ = 0.8. The base is the damped-CLI steady state with
  mass restored every 8 steps; then plain CLI's step is linearised. The period-2 growth rates at
  Re = 0.5, 1, 2 and 4 match `nsim`'s 3.16e-6, 1.26e-5, 4.99e-5 and 1.94e-4 within 1%. Rate/u_max²
  is constant within 3% over the four. The annulus has 124 fluid cells (1,116 unknowns).
- **W5.4 (3D, flat).** D3Q19 TRT, the same 12-cell flat channel at τ = 1000, fixed β = ¼: the
  smallest stable q is again 0.0713 ± 0.0003, because (5) is a per-link argument and every link
  of a flat wall has the same q.
- **W5.5 (3D, oblique).** D3Q19 at rest, a channel whose walls are planes x/2 − y = const
  (normal (1, −2, 0), cutting the lattice obliquely), modes with k_z = 0 and k_z = π. With the
  default (3), nothing grows at τ = 0.505, 0.8, 2 and 32. With a fixed β = ¼ at τ = 1000, a
  placement with some link at q < 1/14 grows, and a placement whose links all have q ≥ 0.1 does
  not.

**Kill criterion.** If W5.1–W5.3 miss and the miss traces to `nsim` rather than to the
reference, the affected numbers in the paper are withdrawn until the cause is found.

### WP5 results (2026-12-02)

The reference is in `paper/reference/`, and the raw output is in `out/wp5/`.

| | Prediction | Reference | `nsim` | Verdict |
| --- | --- | --- | --- | --- |
| W5.1 | q_c = 0.0713 ± 0.0002 (D2Q9, τ = 1000, β = ¼) | 0.071323 | 0.0713 | hit |
| W5.2 | β_c = 0.0935 within 0.5%, from width 3 or 4 | 0.09350 (width 3; widths 2–8 bisected, 12–24 damped at 1.005 β_c) | 0.0935 | hit |
| W5.3 | rates within 1% | 3.1565e-6, 1.2596e-5, 4.9926e-5, 1.9398e-4 at Re = 0.5, 1, 2, 4 | 3.16e-6, 1.26e-5, 4.99e-5, 1.94e-4 (4.9931e-5 at Re 2 from a fresh run) | hit (0.01% at Re 2) |
| W5.3 | rate/u_max² constant within 3% | 0.02185, 0.02180, 0.02160, 0.02098: 4.0% spread | the same ratios | **missed as written** |
| W5.4 | D3Q19 flat q_c = 0.0713 ± 0.0003 | 0.071343 | — | hit |
| W5.5 | oblique D3Q19: default damped everywhere; β = ¼ at τ = 1000 grows iff some link q < 1/14 | default damped in all 16 cases (4 placements × τ = 0.505, 0.8, 2, 32; k_z, k_t ∈ {0, π}); β = ¼ grows (+0.114) only in the two placements with min q = 0.033; the two with min q = 0.133 and 0.147 decay | — | hit |

**Notes.**
- **One reference bug, found by the comparison.** The first annulus run linearised the step
  without the body force, which enters through u = (j + F/2)/ρ and the Guo source. That run gave
  2.36e-5 at Re = 2. The force belongs in the step by definition, and with it the rate is
  4.9926e-5. The two base states agree to 3e-4 relative velocity (the reference finds the
  field's peak speed by refinement, `nsim` by a 400 × 201 sample, a 6e-5 difference in
  amplitude), and their L2 errors are 0.15553 and 0.15542.
- **The u² miss.** Both codes give the same 4% drift in rate/u_max² from Re = 0.5 to 4. That is a
  property of the scheme (u⁴ terms at u_max = 0.096), not a disagreement. The paper's "a factor
  four per doubling" holds as 3.99, 3.96 and 3.89.
- **3D scope.** The oblique channel is narrow: about 4.5 cells between the walls along the
  normal (the planes are 5 or 5.25 cells apart in y). Its modes are restricted to k_z, k_t ∈
  {0, π}. It tests the per-link argument of (5), not 3D flow.
- **Kill criterion.** Not triggered.
- The plan's NumPy/SciPy stack was replaced by the standard library, which avoided the PyPI
  download.
