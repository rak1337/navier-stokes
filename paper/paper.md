---
title: 'A lagged halfway term makes central linear interpolation walls stable with flow in the two-relaxation-time lattice Boltzmann method'
authors:
  - name: Rakshak
    orcid: 0000-0000-0000-0000   # TODO(author): ORCID iD, or remove this line
    affiliation: 1
affiliations:
  - name: AFFILIATION            # TODO(author): institution, city, country (or "Independent researcher")
    index: 1
date: 26 November 2026           # TODO(author): set to the submission date
bibliography: paper.bib
---

# Abstract

Central linear interpolation (CLI) is the curved-wall rule of the two-relaxation-time (TRT)
lattice Boltzmann method whose steady solution does not depend on the relaxation time at fixed
magic parameter [@Ginzburg2003; @Ginzburg2008]. It supports a neutral staggered-momentum
solution at rest [@Ginzburg2008]. We show that with flow past a curved wall this mode grows, at
a rate proportional to the square of the flow speed, so that a manufactured-solution test never
converges and diverges at τ = 2. In a random disk bed it stops plain CLI converging from
Re ≈ 5 and makes it diverge from Re ≈ 20. We remove the mode by taking a fraction β of the
halfway bounce-back term from the previous time step. The change vanishes at a steady state, so CLI's
steady solution and its τ-independence are kept exactly, and it costs one stored value per wall
link. A free-streaming reflection analysis gives the exact condition β ≤ 4·min(q, 1 − q)/(1 + 2q)
for a wall link at cut fraction q, which explains an instability of every fixed β at small q and
large τ. Near τ = ½ the sound modes of a narrow gap set a second, viscous limit. For modes
uniform along a flat wall the scheme reduces exactly to D1Q3, and a balance of wall gain against
bulk attenuation predicts the threshold of wide gaps to 0.1%. For q ≥ 0.7 the limit is
β ≳ 11.2 (τ − ½)/(2q − 1), set by 3- and 4-cell gaps. The default lag
β = min(¼, 2q, 1 − q, 8(τ − ½)/(2q − 1)) is damped in channels and boxes at rest from τ = 0.5001
to 32, with one exception: a 3-cell gap at τ ≥ 16 with q ≲ 0.01, where plain CLI also grows. It is
also damped on a manufactured curved-wall flow, a rotating-wall Couette flow, the
unsteady cylinder benchmark 2D-2, a rotating cylinder and an aerofoil at 20° incidence. It is
compared with the prior remedies: the full one-step delay, which diverges at τ ≤ 0.6, and the
corrected interpolations MGULI and MGDLI, each of which is unstable on one side of q = ½.

# 1. Introduction

Interpolated bounce-back rules place a no-slip wall at its true position between lattice nodes.
For a wall link from fluid node x_f along c_i, cut at a fraction q of the link, the two most
common are the two-branch linear rule of @Bouzidi2001 and the central linear interpolation (CLI)
of @Ginzburg2003. With the TRT collision at fixed magic parameter Λ, the bulk solution depends
on the relaxation time τ only through Λ, and CLI is the linear rule that keeps that property at
the wall [@Ginzburg2008]. The Bouzidi rule does not: on the curved-wall test of §3 its error
changes by a factor of five between τ = 0.52 and 2, while CLI's changes by 5%.

CLI has a known weakness. @Ginzburg2008 [§5.4] show that halfway bounce-back, CLI and the
multireflection rule MR1 satisfy their closure relations exactly and so support a staggered
solution, a period-2 momentum j ∝ (−1)^(x+t) that nothing in the scheme damps. They remove it by
a full one-step delay of the halfway term and recommend the corrected rules MGULI and MGDLI,
which do not support it. @Ginzburg2023 restate the staggered invariants for the LI+ family and
note that CLI and MR1 "may not converge" at intermediate Reynolds numbers, suggesting the
staggered solutions as a cause. Their LI+ family already admits a fixed blend I(t) ∈ [0, 1] of
current and previous-step values in the neighbour term, which leaves the steady state unchanged
and sets the boundary time step; the halfway term stays at the current step. Single-node
schemes take values from the previous step for
locality [@ZhaoYong2017; @Marson2021], and @Zhao2026 proves rest-state stability of TRT with
reversible walls, which excludes interpolated rules.

This paper makes four contributions.

1. It measures the staggered mode under plain CLI with flow: on a curved wall it grows, at a rate
   ∝ u², and its exact linear spectrum shows a single eigenvalue near −1 (§3).
2. It proposes a partial lag β on the halfway term alone, which keeps CLI's steady state
   exactly (§2).
3. It derives the exact free-streaming bound on β, which explains an instability of every fixed
   β at small q and large τ, and identifies a second, viscous limit near τ = ½ (§4).
4. It verifies the resulting q- and τ-dependent default on steady, moving-wall and unsteady flows,
   and compares it with the full delay, MGULI, MGDLI and the LI+ neighbour lag (§5–§7). In a
   random disk bed it removes a non-convergence of plain CLI that sets in at Re ≈ 5 (§3, §5).

All results come from the open-source solver `navier-stokes` (Rust, CLI `nsim`); §9 gives the
commands. The supporting tables, with more cases than are shown here, are in
`docs/verification.md` §8 of the repository.

# 2. The scheme

We use D2Q9 with the TRT collision at Λ = 3/16 unless stated. Let f*_i be post-collision
populations, ī the direction opposite to i, and κ = (1 − 2q)/(1 + 2q). For a wall link where
c_ī points from x_f to the wall, plain CLI reconstructs the population entering the fluid as

f_i(x_f, t+1) = f*_ī(x_f, t) + κ [f*_ī(x_f + c_i, t) − f*_i(x_f, t)].   (1)

The first term is halfway bounce-back. The damped rule replaces it by a blend of the current and
the previous step,

f_i(x_f, t+1) = (1 − β) f*_ī(x_f, t) + β f*_ī(x_f, t−1) + κ [f*_ī(x_f + c_i, t) − f*_i(x_f, t)].   (2)

At a steady state f*_ī(x_f, t−1) = f*_ī(x_f, t), so (2) has exactly the steady solutions of (1),
for every β, including CLI's τ-independence at fixed Λ. In unsteady flow it adds
β(f*_ī(t−1) − f*_ī(t)), a change of order ∂f/∂t. For a period-2 signal it is a change of order
one, which is what damps the staggered mode. The rule stores one value per wall link.

The lag may depend on the link, since it does not touch the steady state. The default is

β(q, τ) = min(¼, 2q, 1 − q), and for q > ½ also β ≤ 8(τ − ½)/(2q − 1).   (3)

The factor 2q follows from the large-τ bound of §4.1, the factor 1 − q from its low-frequency
branch, and the last cap from the narrow-gap modes of §4.2. The last cap binds only for
τ < 0.5156, since max_q (2q − 1)·min(¼, 1 − q) = ⅛.

Moving walls add each rule's own multiple of 6w_i ρ(c_i·u_w) to the reconstructed population: 1
for halfway bounce-back, Bouzidi at q < ½ and MGULI; 1/(2q) for Bouzidi at q ≥ ½ and MGDLI;
2/(1 + 2q) for CLI and (2). The lag needs no term of its own, because it acts on the difference
of two halfway values and u_w is steady.

# 3. Plain CLI grows with flow on a curved wall

**The test.** A steady, divergence-free field is prescribed in an annulus
r₁ = 0.17N ≤ r ≤ r₂ = 0.43N centred in an N × N periodic box, with stream function
ψ = A s²(1 − s)²(1 + ½ cos 2θ + 0.3 sin θ), s = (r − r₁)/(r₂ − r₁). A body force
F = (u·∇)u − ν∇²u makes it exact. The double roots of ψ put u = 0 on both circles, which cut the
lattice links at irregular distances on every grid. Re = u_max(r₂ − r₁)/ν = 5, and the error is
the relative L2 norm of the velocity over the fluid cells, in 64-bit floats. A global mass
correction every 8 steps compensates the mass leak of interpolated walls; an interval of 1 or 64
gives the same error.

**The failure.** With plain CLI the residual stops falling and then rises for every τ ≥ 0.55 at
N = 128, and the run diverges at τ = 2. A twin run perturbed by 10⁻⁹ and rescaled each window
gives the largest Lyapunov exponent about the steady state. At N = 64 and τ = 0.8 it is
+5.7·10⁻⁶ per step for plain CLI, −4.2·10⁻³ for Bouzidi, and 10⁻¹¹ for staircase walls and for
the periodic box without walls. The growing perturbation is the staggered momentum, spread over
the annulus. Its exponent scales as u_max²:

| Re | 0.5 | 1 | 2 | 5 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: |
| u_max | 0.0030 | 0.0059 | 0.0118 | 0.0296 | 0.059 |
| exponent per step | 4.8e-8 | 2.0e-7 | 9.2e-7 | 7.5e-6 | 2.9e-5 |

and hardly depends on Λ (7.0·10⁻⁶ to 7.9·10⁻⁶ at Re = 5 for Λ from 1/12 to 1).

**The spectrum.** The Jacobian of one step about the converged state, over the populations and
the lagged wall history, is built by central differences (exact to about 10⁻¹² because the step
is at most quadratic in f) and all its eigenvalues computed. At N = 16, τ = 0.8 (1,116 unknowns),
plain CLI has one growing mode near −1 (a complex-conjugate pair, 8.5·10⁻⁶ off the real axis
at Re = 2), with rate 3.16·10⁻⁶, 1.26·10⁻⁵, 4.99·10⁻⁵ and
1.94·10⁻⁴ at Re = 0.5, 1, 2 and 4: a factor four per doubling of u. Flow along a flat wall does
not drive it: in a flat channel at q = 0.3, plain CLI keeps |λ| = 1 to 4·10⁻¹² for Poiseuille
flows up to u = 0.08.

At rest the eigenvalue −1 is double and semisimple. Its two modes are global staggered-momentum
fields, jx ∝ (−1)^x and jy ∝ (−1)^y, uniform over the fluid, not wall modes. Degenerate
perturbation theory in the flow strength s reduces the problem to the 2 × 2 matrix
−I + sM₁ + s²M₂. The annulus mirror makes the spectrum even in s, and in this geometry M₁
vanishes. The eigenvalues of M₂ then give the dense rates to within 0.1–4% over Re = 0.5–4.
The wall cells supply 91% of M₂, as the small difference of two terms each about eight times
larger. Curvature is not needed. A straight channel wall at slope 5/16 drives the mode at first
order, rate ∝ u, and a diagonal wall, with the same cut fraction on every link, drives it at
second order with a coefficient 7.8 times the annulus one. The flat wall is the only neutral
case tested: the growth needs a wall cut obliquely by the lattice.

**A porous bed.** Porous media are where CLI's τ-independent permeability matters most. A
periodic bed of 16 random disks at porosity 0.5 (minimum gap r/4, diameter d = 25.5 cells on a
128² grid), driven from rest by a ramped body force at τ = 0.52, shows the non-convergence that
@Ginzburg2023 note at intermediate Re. Matrix-free Arnoldi on
(I − J)/2 about the damped-CLI steady state, which is CLI's, gives a growing staggered mode at
every Re: 2.5·10⁻⁷ per step at Re = u_s d/ν = 1, 1.6·10⁻⁵ at 9.5 and 1.33·10⁻⁴ at 25. Runs from
rest grow at 0.77–1.02 of these rates. A residual over an even interval of 200 steps sees the
mode only through its growth, and still reaches 10⁻¹⁰ up to Re = 19. The one-step residual stays
above 10⁻¹⁰ at every Re ≥ 4.9. From Re = 11 the mode saturates within 2·10⁶ steps and the
permeability comes out 12 to 25 times too small; from Re = 19 the run is lost. At Re = 0.1 the
one-step test fails at six of seven τ between 0.51 and 2. The damped rule of §2 converges under
both tests at every point. The staggered mode is therefore enough to explain the reported
non-convergence, and it appears at Re of order 5, below the intermediate range.

At rest the staggered mode of the closed box is exactly neutral for halfway bounce-back and
plain CLI at every point tested, as @Ginzburg2008 predict; Bouzidi damps it except at q = ½,
where it reduces to halfway bounce-back.

# 4. Stability of the lag

## 4.1 The free-streaming bound

As τ → ∞ the bulk becomes free streaming, and a wave on a wall link is reflected by (2) alone.
Write a(t) = f*_ī(x_f, t) for the population travelling to the wall and b(t) = f_i(x_f, t) for
the reflected one. In free streaming f*_ī(x_f + c_i, t) = a(t + 1) and f*_i(x_f, t) = b(t), so
(2) reads b(t+1) = (1 − β) a(t) + β a(t−1) + κ[a(t+1) − b(t)]. For a, b ∝ λ^t the reflection
coefficient is

R(λ) = [(1 − β) + β/λ + κλ] / (λ + κ).   (4)

R(1) = 1 for every β: mass is conserved at rest. On the unit circle, λ = e^{iω} with c = cos ω,
a short calculation gives

|N|² − |D|² = 2β (c − 1) [2κc + 1 + κ − β],

where N and D are the numerator and denominator of (4). Since c ≤ 1, |R| ≤ 1 at every frequency
exactly when the linear factor is non-negative at c = ±1, that is

0 ≤ β ≤ min(1 − κ, 1 + 3κ) = 4·min(q, 1 − q)/(1 + 2q).   (5)

For q < ½ the binding end is c = −1, the period-2 wave, where R(−1) = −1 + 2β/(1 − κ). Plain CLI
(β = 0) has R(−1) = −1: the neutral staggered invariant. Any β inside (5) damps it, and
β = 2q/(1 + 2q) is dead-beat. For q > ½, where κ < 0, the binding end is c = 1, and the first
frequency to exceed |R| = 1 is a low one: ω/π = 0.09, 0.037, 0.023 and 0.007 at q = 0.6, 0.8,
0.9 and 0.99.

**Check.** In a 12-cell flat channel with a fixed β, the smallest stable q found by bisection on
the exact spectrum rises with τ to the bound (5): at β = ¼ it is β/25.9 at τ = 2, β/5.80 at
τ = 4, β/3.67 at τ = 32 and 0.0713 at τ = 1000, against 0.0714 from (5). Nothing is unstable for
τ ≤ 1.7. So every fixed β > 0 is unstable at rest on links with small enough q once τ is large:
at τ = 2, q = 0.01, β = ¼ the mode grows at +0.031 per step. The cap 2q < 4q/(1 + 2q) of (3)
keeps every q < ½ inside (5), and the full ¼ is used only from q = ⅛, above the 1/14 that ¼
needs. Rest scans of flat, corner and four-sided boxes with this cap find no unstable case in 420
configurations at τ = 0.505–8 and 117 at τ = 12–32; a slope of 4 instead of 2 fails 20 of the
117, at q = 0.02–0.06, as (5) predicts. The full delay of @Ginzburg2008, β = 1, satisfies (5)
only for q > ½ and fails at τ = 2 for every q < 0.052.

## 4.2 Narrow gaps near τ = ½

The bound (5) is the large-τ worst case. As τ → ½ the bulk loses its viscous damping of sound,
and on links with q > ½ a lag well inside (5) still makes the modes of a narrow gap grow. In a
flat channel at rest, τ = 0.505, the cap min(¼, 2q) alone gives growing modes for q ≥ 0.9 at
widths 4, 8 and 12 (+2.1·10⁻³ per step at width 4, q = 0.999). Their eigenvalues have
arg λ ≈ ±0.12π, ±0.065π and ±0.045π at widths 4, 8 and 12, a period of 2H/c_s: the round trip of
sound across the gap, not the staggered mode. The 1 − q cap of (3), from the low-frequency branch
of (5), damps all but one of these cases.

*Reduction.* For modes uniform along a flat wall, the D2Q9 TRT channel is exactly D1Q3 BGK at
the same τ, for every Λ. Summing over each value of the normal velocity gives the D1Q3 weights
⅔, ⅙, ⅙ with c_s² = ⅓. The only odd moment of D1Q3 is the conserved momentum, so Λ drops out.
All links of a flat wall share q, so rule (2) maps unchanged. The D1Q3 map, of dimension 3w + 2
for a w-cell gap, has its eigenvalues in the D2Q9 spectrum to 10⁻¹⁰.

The smallest fixed β that makes the channel grow, minimised over widths 2–24 (D1Q3 bisection,
confirmed in D2Q9 at 0.995 and 1.005 times each value checked):

| q | τ = 0.5001 | τ = 0.501 | τ = 0.505 | τ = 0.51 | τ = 0.52 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.6 | 0.385 | 0.455 | 0.595 | 0.699 | 0.845 |
| 0.7 | 0.0198 | 0.113 | 0.287 | 0.405 | 0.569 |
| 0.8 | 0.00403 | 0.0376 | 0.149 | 0.248 | 0.395 |
| 0.9 | 0.00215 | 0.0208 | 0.0935 | 0.169 | 0.290 |
| 0.99 | 0.00149 | 0.0146 | 0.0686 | 0.128 | 0.230 |

For q ≥ 0.8 the 3- or 4-cell gap sets every entry. C = β_c(2q − 1)/(τ − ½) is 11.2 or more for
q ≥ 0.7. For q < ½ the threshold is 0.84–0.98 at every τ tested, far above ¼.

*Why.* A gap mode uniform along the wall is a 1D sound wave between two walls. For a given λ the
D1Q3 bulk has two solutions v z^x. One wall fixes their amplitude ratio, a reflection
coefficient R_wall. A channel mode satisfies R_wall²(z_r/z_l)^H = 1 exactly, with
H = w − 1 + 2q. At low frequency ln|R_wall| = a(β, q, τ)ω² + O(ω⁴), and the bulk attenuates
the wave by (2ν/c_s³)ω² per cell. For the fundamental, ω = πc_s/H, the ω² cancels, and the
threshold is

a(β_c, q, τ) = νH/c_s³.     (6)

As τ → ½, ∂a/∂β at β = 0 is (q − ⅔)(q + ½)/c_s. We have this to 10⁻⁶ at eleven q but have not
derived it. So for q > ⅔ the wide-gap threshold is β_c ≈ (τ − ½)H/((q − ⅔)(q + ½)), lowered
somewhat by the convexity of a in β. For q < ⅔ the lag damps the fundamental, which is why
q = 0.6 crosses through another mode. Solved with the full a(β), (6) predicts the exact threshold
to 1.3–1.8% at width 24, 0.3–0.5% at 48 and 0.1% at 96 (q = 0.9 and 0.99, τ = 0.501 and
0.505). These predictions were recorded before the runs. The threshold grows with the gap, so
the narrowest gaps set the limit. The last cap of (3), with coefficient 8, keeps the default at
least a factor 1.68 below every threshold of the table.

*Modes along the wall.* An exact D2Q9 map at wavenumber k along the wall shows one more branch,
a mode bound to a single wall near k = π/3. Its threshold is the same at widths 24, 48 and 96: 0.683
at q = 0.9, τ = 0.505. So the thresholds of wide gaps stop growing near there, still 13 times
the default. At that q and τ the k = 0 fundamental crosses first up to width 48, and the
wall mode crosses first at width 96.

**Check.** With the default (3), all 336 rest cases in the channel at widths 2, 3, 4, 6, 8, 12
and 24, τ = 0.5001, 0.501, 0.502, 0.505, 0.51 and 0.52, and q = 0.55 to 0.999 are damped, as are
the flat, corner and four-sided 8-cell boxes and the 8-cell channel at τ = 0.505 to 32
(680 cases, q = 0.001 to 0.999). Over every k = πj/24 along the wall at widths 2, 3, 4, 5, 6, 8, 12
and 24, τ = 0.5001 to 32 and q = 0.001 to 0.999, 2 of 52,000 cases grow. Both are in the 3-cell gap at τ = 32, with
q = 0.001 and 0.005, at λ ≈ ±i and k ≈ π/3. Plain CLI grows there too, at every Λ (+3.9·10⁻³
per step at q = 0.001, τ = 100, Λ = 3/16; +5.3·10⁻³ with the lag). Bouzidi and MGLI are damped
there. The
price is a weak lag near q = 1: the slowest period-2 decay is at q = 0.999 in the 24-cell gap,
3 to 9 times slower than Bouzidi's at τ = 0.505–0.52. It is damped where plain CLI is neutral.

# 5. Steady accuracy

On the annulus of §3 at τ = 0.8 the damped rule converges at second order, with L2 errors
4.37·10⁻², 2.01·10⁻², 3.20·10⁻³, 7.42·10⁻⁴ and 2.13·10⁻⁴ at N = 32 to 512 (order 1.95 over
N = 128–512). Bouzidi gives 1.60·10⁻³ and 3.94·10⁻⁴ at N = 128 and 256, staircase walls converge
at first order. At N = 128, sweeping τ from 0.52 to 2 at fixed Re:

| Wall rule | L2 error over τ = 0.52–2 |
| --- | --- |
| Bouzidi, TRT | 1.49e-3 to 7.25e-3 |
| Bouzidi, regularized BGK | 2.24e-3 to 1.96e-2 |
| damped CLI, TRT | 3.14e-3 to 3.31e-3 |

The remaining CLI spread grows with u_max (U = 0.075 at τ = 2): over τ = 0.51–0.8, where
u_max ≤ 0.015, it is 3.199·10⁻³ to 3.212·10⁻³. Plain CLI has the same steady solution but does not
reach it. The damped rule reaches a residual of 10⁻¹¹ in 20,480 steps at N = 128, τ = 0.8, and
converges at τ = 2. The Lyapunov exponent on the annulus at N = 64 is negative for every τ and Re
tested: −2.1·10⁻⁴ to −3.1·10⁻⁴ per step at τ = 0.505–0.52 and −2.3·10⁻³ to −4.1·10⁻³ at τ = 0.8.

**Permeability of a disk bed.** For the bed of §3 at Re = 0.1, L = 128 and τ = 0.51–2, the
permeability k = νu_s/F of damped CLI varies by 6.2·10⁻⁵ at porosity 0.5 and 3.3·10⁻⁴ at 0.7
(where it falls roughly as (τ − ½)², and four times less at L = 256); Bouzidi's varies by 6.1% and 2.1%. MGLI gives damped CLI's
values to every printed digit. Over ten resolutions L = 128–512 at τ = 0.8, damped CLI's k is
not monotone: it scatters by about 0.15% (porosity 0.5) around its limit, so no order can be
read from it, while Bouzidi's approaches from above with an error of 1.6% at L = 128. Richardson
extrapolation from L = 256 and 512 gives 3.5925·10⁻³d² and 3.5929·10⁻³d² for the two rules at
porosity 0.5, and 3.7308·10⁻²d² for both at 0.7.

**A moving wall.** Circular Couette flow in the same annulus, inner wall rotating at speed U,
outer wall at rest, has the exact solution u_θ = Ar + B/r. At τ = 0.8 and Re = 5:

| N | 32 | 64 | 128 | 256 |
| --- | ---: | ---: | ---: | ---: |
| damped CLI | 1.58e-2 | 1.38e-3 | 3.41e-4 | 5.21e-5 |
| Bouzidi | 2.39e-2 | 1.12e-3 | 4.64e-4 | 1.37e-4 |

At N = 128 from τ = 0.51 to 1 the damped CLI error stays within 3.30·10⁻⁴ to 3.70·10⁻⁴, while
Bouzidi's ranges from 2.97·10⁻⁴ to 8.55·10⁻⁴; at τ = 2 it is half of Bouzidi's.

# 6. Unsteady flow

The lag changes unsteady solutions at order ∂f/∂t. The 2D-2 benchmark of @Schafer1996, the
periodic wake of a cylinder at Re = 100, measures how much. Runs use TRT in 32-bit floats,
60 convective times of warm-up and 30 measured. The "ripple" is half the second difference of
the lift between consecutive steps, which passes a period-2 signal in full and the shedding
hardly at all.

| D | Ū (τ) | walls | C_d,max | C_l,max | St | ripple rms | ripple max |
| ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | 0.06 (0.536) | Bouzidi | 3.3687 | 1.0137 | 0.3002 | 1.8e-5 | 6.2e-5 |
| 20 | 0.06 (0.536) | CLI | 3.3760 | 1.0211 | 0.3002 | 2.6e-5 | 9.2e-5 |
| 20 | 0.06 (0.536) | damped CLI | 3.3758 | 1.0212 | 0.3002 | 1.5e-5 | 4.7e-5 |
| 20 | 0.0075 (0.5045) | Bouzidi | 3.3250 | 0.9855 | 0.2995 | 2.3e-3 | 8.9e-3 |
| 20 | 0.0075 (0.5045) | CLI | 3.3341 | 1.0043 | 0.2995 | 1.8e-2 | 4.3e-2 |
| 20 | 0.0075 (0.5045) | damped CLI | 3.3302 | 0.9878 | 0.2995 | 1.2e-3 | 5.3e-3 |
| 80 | 0.015 (0.536) | Bouzidi | 3.2332 | 0.9853 | 0.3009 | 9.2e-5 | 4.2e-4 |
| 80 | 0.015 (0.536) | damped CLI | 3.2352 | 0.9855 | 0.3009 | 6.4e-5 | 2.9e-4 |

Down to τ = 0.509 damped and plain CLI agree to 0.03% in C_d,max and 0.1% in C_l,max. At
τ = 0.5045 plain CLI carries a period-2 lift ripple of up to 4% of the peak lift, and its rms
grows between the two halves of the record; damped CLI's is flat (1.19·10⁻³ and 1.20·10⁻³) and
below Bouzidi's. At D = 80 both rules are inside the reference band for C_d,max (3.22–3.24) and
St, and C_l,max agrees with the converged finite-element value 0.9859–0.9860 of the benchmark's
FEATFLOW series to 0.05%.

**A rotating cylinder.** With the 2D-2 cylinder at D = 20, Ū = 0.03 (τ = 0.518), turning at
surface speed Ū, plain CLI's staggered mode is driven: its lift ripple has rms 3.2·10⁻², 700
times damped CLI's (4.5·10⁻⁵), and its C_l,max is 0.5% above the other rules. Damped CLI agrees
with Bouzidi to 0.1% in C_d,max and 0.01% in C_l,max (3.3132 and 4.7153 against 3.3097 and
4.7158), and its ripple is the same as for the fixed cylinder. These forces omit the moving
wall's own momentum, so they compare rules with each other only.

**An aerofoil.** A NACA 0012 at 20° incidence, chord 40 cells, at the same Ū, adds trailing-edge
links with q near 0 and 1. Damped CLI, plain CLI and MGLI agree to 0.01% (C_d,max 1.9156,
C_l,max 2.9980 for damped CLI) and differ from Bouzidi by 0.1% in drag and 0.2% in lift. Damped
CLI has the smallest ripple of the five rules tested (6.8·10⁻⁵, against 8.6·10⁻⁵ for Bouzidi and
1.4·10⁻⁴ for plain CLI), flat over the record.

# 7. Comparison with prior remedies

**The full delay** of @Ginzburg2008 [Eq. 5.30] is β = 1 in (2). In the box at rest over
τ = 0.505–4, it has 61 of 144 configurations unstable (the default: none in the scans of §4).
On the annulus at N = 128 it diverges within 2,048 steps for τ = 0.51–0.6, converges at
τ = 0.65–1.4, and settles on a wrong state at τ = 2 (L2 = 0.52). Its large-τ failure on q < ½
links is (5).

**MGULI and MGDLI** [@Ginzburg2008; @Ginzburg2023] take the halfway value and the interpolation
from the current step and add a correction built from the previous step's pre-collision
populations at the boundary node, with α̂ = 2q and 1/(2q) respectively. The correction vanishes
at a steady state, so they share CLI's solution; in our runs MGLI (MGULI for q < ½, MGDLI for
q ≥ ½) agrees with damped CLI to four or more digits on the annulus and to all printed digits on
Couette flow. Their damping at rest is complementary. In a 12-cell channel at τ = 0.8 the
period-2 rate per step is:

| q | 0.1 | 0.3 | 0.5 | 0.7 | 0.9 |
| --- | ---: | ---: | ---: | ---: | ---: |
| MGULI | −3.52e-2 | −2.90e-2 | 0 | +0.125 | +0.279 |
| MGDLI | +1.51 | +0.325 | 0 | −2.23e-2 | −2.62e-2 |
| damped CLI | −2.74e-2 | −2.33e-2 | −2.09e-2 | −1.95e-2 | −1.03e-2 |

Each corrected branch is unstable on the wrong side of q = ½, so the switch is essential, and at
q = ½ both reduce to halfway bounce-back and leave the staggered mode exactly neutral at every τ
from 0.505 to 8. Damped CLI needs no switch and damps q = ½ most strongly; it is weakest near
q → 0 and q → 1, where (3) reduces the lag. With flow on the annulus all three of MGLI, damped
CLI and Bouzidi have negative Lyapunov exponents at N = 64 and 128, Re = 5 and 20, τ = 0.505 and
0.8. MGLI stores the previous step's pre-collision populations at boundary nodes; damped CLI
stores one value per wall link. Both run within the run-to-run spread of plain CLI on 2D-2.

**The LI+ neighbour lag** of @Ginzburg2023 blends post-streaming and pre-collision values in the
neighbour term, not the halfway term. Applied to CLI it damps the staggered mode for q > ½ but
makes it grow for q < ½ (+0.10 to +0.21 per step at q = 0.1) at every τ tried.

# 8. Limitations

The bounds of §4 are derived (4.1) or measured (4.2) for a flat wall at rest. With flow on a
curved wall they are checked by spectra at N ≤ 24 and by Lyapunov exponents at N = 64 and 128,
not proved. The viscous coefficient 8 is set from channel thresholds at widths 2–24; the corner
and the curved wall are checked only at the points reported. Near q = 1 the lag is weak by
construction. All flows are two-dimensional, D2Q9, TRT at Λ = 3/16 (with Λ-independence of the
staggered diffusivity checked for 1/12 to 1). In D3Q19 only rest states are checked: the flat
channel reproduces the threshold of (5) (q_c = 0.07134 at τ = 1000, β = ¼), and a narrow channel
between oblique planes is damped with the default (3) at τ = 0.505–32 and grows with β = ¼ at
τ = 1000 only when a link has q < 1/14. The Lyapunov estimates run for 60,000 steps and
only their sign is claimed. The disk bed of §3 and §5 is one realisation of 16 disks; its
resolution error is a scatter of about 0.15% with no measurable order. For prior partial lags of the halfway term we read
@Ginzburg2023 and @Silva2022 in full and ran keyword searches; neither paper has one, and the
only previous-step blends in them act on the neighbour term. We have not yet read @Ginzburg2003,
@Ginzburg2008 beyond its delay and MGULI/MGDLI rules as others summarise them, or the papers
that cite it.

# 9. Reproducibility

The solver, the tests and every study above are in the `navier-stokes` repository
(`src/lbm.rs` for the wall rules; `src/mms.rs`, `src/spectrum.rs`, `src/stability.rs` and
`src/benchmark.rs` for the studies; `src/porous.rs` and `examples/wp4_porous.rs` for the disk
bed). An independent reference in `paper/reference/`, Python standard library only and written
from Eqs. (1)–(3), reproduces the threshold of §4.1 (0.07132 against 0.0713), the β_c of §4.2 at
q = 0.9, τ = 0.505 (0.09350 against 0.0935), and the four annulus rates of §3 to 0.2% or better.
It also runs the D3Q19 rest checks of §8. The spectra need the 64-bit build
(`cargo build --release --no-default-features --features f64`). Each table in
`docs/verification.md` §8 ends with the commands that produce it; for example:

```bash
target/f64/release/nsim study mms --n 32,64,128,256 --walls cli-damped --collision trt --tau 0.8 --re 5 -o out/mms
for w in 2 3 4 6 8 12 24; do target/f64/release/nsim study spectrum --walls cli-damped --collision trt --tau 0.5001,0.501,0.502,0.505,0.51,0.52 --q 0.55,0.6,0.7,0.8,0.9,0.95,0.99,0.999 --sides channel --box $w; done
NSIM_2D2_RIPPLE=1 nsim study cylinder-2d2 --d 20 --walls cli-damped --collision trt --u 0.0075 -o out/2d2
```

`NSIM_CLI_LAG`, `NSIM_CLI_LAG_SLOPE`, `NSIM_CLI_LAG_TOP` and `NSIM_CLI_LAG_VISC` override β and
the three caps of (3). The tests `damped_cli_gap_modes_stay_damped_near_half`,
`mgli_family_has_cli_steady_state` and `rotating_wall_couette_flow` check the main claims.

# References
