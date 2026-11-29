# WP0 novelty gate: interim record (2026-11-30)

This records the WP0 check in `paper/research-plan.md`. Every rule that uses a previous time
step is written in the notation of Eq. (2) of the draft:

    f_i(x_f, t+1) = (1 − β) f*_ī(x_f, t) + β f*_ī(x_f, t−1) + κ [f*_ī(x_f + c_i, t) − f*_i(x_f, t)]

The first term is the halfway term and the bracket is the neighbour term. In Ginzburg 2023's
Eq. (21) the halfway term is α̂ f̃q(rb, t). Their β fq(rb, t+1) is the neighbour's post-collision
value f*_ī(x_f + c_i, t) after it streams to rb, and fq(rb, t) is the same value one step older.

## Rules found

| Source | Rule | In Eq. (2) notation | Previous step on | Fixed blend 0 < β < 1 of the halfway term? |
| --- | --- | --- | --- | --- |
| Ginzburg 2023, Eq. (21) | LI+ / MR flag I(t) ∈ [0, 1] on the β and γ terms | κ [I f*_ī(x_f+c_i, t) + (1−I) f*_ī(x_f+c_i, t−1) − f*_i(x_f, t)], halfway term unchanged | neighbour term (and the second neighbour for MR) | No. A fixed partial blend is allowed, but on the neighbour term. The paper says the steady state does not depend on I(t) and the boundary time step δt(I) does (Eq. 41). It is used to make δt = ½ or 1 reachable (Table II), not to damp anything. |
| Ginzburg 2023, §IV | I(t) = 0 on cut links with no upstream fluid neighbour | the whole neighbour value from t−1 | neighbour term | No (locality fallback, I = 0). |
| Ginzburg 2023, App. C | ZLI(I = 0) and GLI [their ref. 63]: "convex conditions combine the two time-step populations" | the neighbour slot from t−1, with convex coefficients | neighbour slot | No. The halfway coefficient α̂ acts at time t. |
| Ginzburg 2023, §VI A 4 | Staggered invariants of LI+ with α̂ = 1, β = −β̂ (BB, CLI, CELI-UQ) and MR1; "an averaging over every two time steps" removes them | output post-processing, not a wall rule | — | No. |
| Ginzburg 2023, §VI B | "CLI4 and MR1 may not converge" at intermediate Re, delayed by staggered solutions | observation, no remedy | — | No. |
| Ginzburg, Verhaeghe & d'Humières 2008, Eq. 5.30 | full one-step delay of the halfway term | β = 1 | halfway term | No (β = 1). **Original not read**; known from secondary statements. |
| Ginzburg et al. 2008 | MGULI, MGDLI: current-step halfway and interpolation plus a correction from the boundary node's previous pre-collision populations | α̂ = 2q or 1/(2q), plus a correction ∝ the difference between t and t−1 | a separate correction term | No, as far as the secondary description goes. **Original not read.** The names do not appear in Ginzburg 2023's text. |
| Silva & Ginzburg 2022, Eq. (40) | linkwise slip rule (CLI, MR1 slip) | κ coefficients on time-t post-collision and t+1 post-streaming values only | none | No. Steady flows only. A "linearisation around a previous time-step solution" (their ref. 46) concerns the nonlinear in-node LSOB solve, not a wall rule. |
| Ladd 1994 (arXiv comp-gas/9306004) | staggered momentum parallel to walls is damped by bounce-back | none | — | No. |

## Search

Read in full: `paper/refs/ginzburg2023.pdf` (by grep and section reading of the PDFKit text,
about 46,500 words) and `paper/refs/silva2022.pdf`.

Web searches on 2026-11-30, generic terms only: interpolated bounce-back with staggered
invariants and a time delay; "central linear interpolation" with "staggered" and TRT;
"time-lagged" or "relaxed" interpolated bounce-back with a convex combination of time steps;
MGULI/MGDLI with staggered damping; the Khirevich, Ginzburg & Tallarek (JCP 2015) sphere-packing
paper. None returned a partial lag of the halfway term. Khirevich et al. 2015 compare CLI with
upwind and downwind variants for stability and staggered invariants in sphere packings. Only
the abstract-level record was reachable, so it goes on the to-read list. Google Scholar's
"cited by" list for the 2008 paper cannot be reached from here, so the forward-citation search is
**incomplete**.

## Interim decision

No source read so far has a fixed blend 0 < β < 1 of the halfway term. The gate is not closed,
because the 2003, 2008 and 2009 papers and a real cited-by search are still missing.

What is already published, and what the draft must therefore not claim as new:
- A previous-step value in an interpolated wall rule that leaves the steady state unchanged.
  Ginzburg 2023's I(t) ∈ [0, 1] does exactly that, on the neighbour term, with the
  steady-state independence stated.
- The staggered invariants of CLI, and non-convergence that the staggered solutions may cause.

What remains new on present evidence: the partial lag of the halfway term, its use as a
stabiliser, the free-streaming and viscous bounds on β, and the measurements in §3–§7. The draft
already reports that the neighbour lag, applied to CLI, makes the staggered mode grow for
q < ½ (§7).

## Still needed to close WP0

- Ginzburg & d'Humières, PRE 68, 066614 (2003).
- Ginzburg, Verhaeghe & d'Humières, CiCP 3:427 (2008), with §5.4 and Eq. 5.30, and the
  companion CiCP 3:519.
- d'Humières & Ginzburg, Comput. Math. Appl. 58:823 (2009).
- Khirevich, Ginzburg & Tallarek, J. Comput. Phys. (2015).
- The Google Scholar "cited by" list of the 2008 paper, searched for "delay", "time-lagged",
  "relaxed bounce-back" and "staggered".
