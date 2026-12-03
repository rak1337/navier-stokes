# WP0 novelty gate: interim record (2026-11-30, updated 2026-12-03)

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
| d'Humières & Ginzburg 2002, ITWM report 38 (the preprint of the 2003 PRE paper), p. 18 | MR1's staggered invariants "can be killed by using f_q(r_b + c_q, t) instead of f_q(r_b + c_q, t + 1) in (21)", "as for bounce-back", citing Cornubert's 1991 thesis | in their Eq. (21) the κ₁ term f_q(r_b + c_q, t + 1) is the halfway value f̃_q(r_b, t), so this is β = 1 | halfway term | No (β = 1). They call a new coefficient set with κ₁ ≠ 1 "a probably better way". |
| Same report, §6 (moving boundaries) | the velocity at a neighbour of a new fluid node may be taken at t + 1 instead of t | equilibrium refill of uncovered nodes, not a wall rule | — | No. |
| Cornubert 1991 (PhD thesis, Paris 6), via the 2002 report | delayed bounce-back | β = 1 | halfway term | No (β = 1). **Not read**; known only from that citation. |
| Ginzburg, Verhaeghe & d'Humières 2008, Eq. 5.30 (read) | "delayed" bounce-back, f̄_q(r_b, t + 1) = f̃_q(r_b, t − 1), which "can worsen … the conservation and stability" | β = 1 | halfway term | No (β = 1). |
| Ginzburg et al. 2008, §4 (p. 441) | for second-type links, κ₋₁ f_q(r_b − c_q, t + 1) replaced by its value at t, "the same steady solution" | the whole of a neighbour value from one step earlier | neighbour term | No. |
| Ginzburg et al. 2008, §5.2.2 (p. 450) | MLI family: the neighbour value is "either already updated, … or taken from the previous time step, … or combined" | blend of time levels in the neighbour term | neighbour term | No. This is the earliest neighbour-term blend found, the forerunner of 2023's I(t). |
| Ginzburg et al. 2008, Eq. (5.5) | MGULI, MGDLI, MGYLI: ULI, DLI and YLI coefficients plus −α(β(p⋆) + β(f⋆)) m_q^(F), with m_q^(F) = m_q + S_q⁻ the node's local non-equilibrium antisymmetric component | current-step local correction, no t − 1 value | none | No. The earlier row's "correction ∝ the difference between t and t−1" was wrong: the correction is local, built from the pre- and post-collision values at the boundary node. MGULI/MGDLI "do not support staggered solutions". |
| Ginzburg et al. 2008, §5.4.1 | MCLI damps the staggered solution (except δ_q = 0) through its parabolic correction | current step | — | No. |
| Ginzburg, Verhaeghe & d'Humières 2008b, CiCP 3:519, §3.1.1–§3.1.2 (read) | staggered invariants of BB, CLI, MR1 and MCLI (δ = 0) in an open channel and in boxes; amplitude formula recalled from the 2008 paper's Eq. (5.34); "CLI solutions may oscillate in time" if the invariant is present initially; CLI combined with MGULI/MGDLI on adjacent walls "suppresses the staggered oscillations" | no new rule; all wall rules act at the current step | none | No. No previous-step value in any wall rule; the only time-dependent items are explicit forcing and time-dependent Dirichlet data. |
| Silva & Ginzburg 2022, Eq. (40) | linkwise slip rule (CLI, MR1 slip) | κ coefficients on time-t post-collision and t+1 post-streaming values only | none | No. Steady flows only. A "linearisation around a previous time-step solution" (their ref. 46) concerns the nonlinear in-node LSOB solve, not a wall rule. |
| Ladd 1994 (arXiv comp-gas/9306004) | staggered momentum parallel to walls is damped by bounce-back | none | — | No. |

## Search

Read in full: `paper/refs/ginzburg2023.pdf` (by grep and section reading of the PDFKit text,
about 46,500 words) and `paper/refs/silva2022.pdf`.

Added 2026-12-02: `paper/refs/ginzburg2008.pdf`, the full CiCP 3:427 paper (52 pages, the
publisher's free copy), searched in its text layer and with §4, §5.1–§5.5 and Eq. (5.5) read on
the rendered pages. `paper/refs/ginzburg2003_report.pdf`, Fraunhofer ITWM report 38 (2002), the
preprint of the 2003 PRE paper from the RPTU repository; its body is a scan, so it was read by
OCR (macOS Vision) and the boundary-rule pages (pp. 10, 18) on the rendered images. The PRE
version may differ from the report.

Web searches on 2026-11-30, generic terms only: interpolated bounce-back with staggered
invariants and a time delay; "central linear interpolation" with "staggered" and TRT;
"time-lagged" or "relaxed" interpolated bounce-back with a convex combination of time steps;
MGULI/MGDLI with staggered damping; the Khirevich, Ginzburg & Tallarek (JCP 2015) sphere-packing
paper. None returned a partial lag of the halfway term. Khirevich et al. 2015 compare CLI with
upwind and downwind variants for stability and staggered invariants in sphere packings. Only
the abstract-level record was reachable, so it goes on the to-read list. Google Scholar's
"cited by" list for the 2008 paper cannot be reached from here, so the forward-citation search is
**incomplete**.

Web searches on 2026-12-03, as a partial stand-in for the cited-by list: interpolated
bounce-back with "staggered", "previous time step" and a halfway term; linear-interpolation
walls with "time-lagged", "relaxed bounce-back" or "delayed bounce-back". None returned a delay
of any kind in an interpolated wall rule. These searches do not replace the cited-by list. The
companion paper CiCP 3:519 has a free publisher PDF on global-sci.org and a HAL record
(hal-02589752). No free copy of the 2009 or 2015 paper was found.

Added 2026-12-03: `paper/refs/ginzburg2008b.pdf`, the full CiCP 3:519 paper (63 pages, the
publisher's free copy through the OJS galley link), searched in its PDFKit text layer for
"delay", "previous", "lag", "staggered", "invariant", "t − 1", "implicit" and "explicit", with
§3.1.1–§3.1.2, §3.3, §4.1 and the conclusions read in context.

Forward citations, 2026-12-03. Google Scholar answered from here only with its "unusual
traffic" block, so the cited-by search used OpenAlex instead (work W2470003930, 561 citing works
listed, 547 retrieved without an API key). Titles and the 336 available abstracts were searched
for delay, time-lag, lagged, relaxed bounce, staggered, checkerboard, previous time, odd-even,
period-2 and spurious oscillation. OpenAlex's full-text index (281 of the citing works) was
searched for "staggered invariant(s)", "staggered solution(s)", "staggered mode", "delayed
bounce-back", "time-lagged", "previous time step" with "bounce-back", and "delayed" with
"halfway". The hits that were not already read were checked in their text:
- Zecevic, Kirkpatrick & Armfield, ANZIAM J. 53 (2012): the staggered invariant of the bulk
  scheme (after Zanetti), removed by changing the discretisation; no wall rule.
- Narváez et al., J. Stat. Mech. P11026 (2010), arXiv v3: "staggered" only in the title of a
  cited Qian paper; walls are simple bounce-back and a midplane rule; nothing at t − 1.
- Wissocq, Coreixas & Boussuge (2020), arXiv v1: "staggered" only in a reference; bulk
  stability, no wall rule.
- Mattila, PhD thesis, Jyväskylä (2010): "halfway" is halfway reflection, "delayed" is about
  publication; no lag.
- Weinmiller et al., PRE 113, 045302 (2026): fullway bounce-back, which "introduces" a one-step
  delay, that is β = 1 again; its partial weights blend collision rules at one time level.
- Narváez, Yazdchi, Luding & Harting, J. Stat. Mech. P02038 (2013), arXiv:1212.3705
  (`paper/refs/narvaez2013.pdf`, read 2026-12-03): walls are mid-plane bounce-back; "staggered"
  only in a reference title; nothing at t − 1.
The 16 hits for "previous time step" with "bounce-back" are particle, free-surface and
non-Newtonian papers; their titles and abstracts show nothing on interpolated-wall stability, and
they were not opened. None of the checked papers has a partial lag of the halfway term. This is
a forward-citation search through one index, not an exhaustive one: about 40% of the citing
works have no abstract in OpenAlex and about half have no indexed full text.

## Interim decision (updated 2026-12-02)

No source read so far has a fixed blend 0 < β < 1 of the halfway term. Every halfway-term delay
found is the full one, β = 1: for bounce-back in Cornubert (1991), for MR1 in the 2002 report,
and as Eq. (5.30) in the 2008 paper. The 2008 companion paper (CiCP 3:519) has no
previous-step wall rule at all. Every partial blend of time levels found is on the
neighbour term: the MLI family's "combined" neighbour value (2008, §5.2.2) and the LI+ flag I(t)
(2023). An OpenAlex forward-citation search of the 2008 paper (2026-12-03) found none either.
The gate is still not closed, because the 2009 paper and Khirevich et al. 2015 are unread.

What is already published, and what the draft must therefore not claim as new:
- A previous-step value in an interpolated wall rule that leaves the steady state unchanged:
  the full halfway delay since 1991, and a blend in the neighbour term since 2008.
- That CLI solutions can oscillate in time through the staggered invariant, and that mixing in
  MGULI/MGDLI suppresses it (2008b).
- The staggered invariants of CLI and MR1, their removal by the full delay or by rules whose
  halfway coefficient is not 1 (MGULI, MGDLI, MCLI), and non-convergence that the staggered
  solutions may cause (2023).

What remains new on present evidence: the partial lag of the halfway term, its use as a
stabiliser with a link-dependent β, the free-streaming and viscous bounds on β, the mechanism of
the growth with flow, and the measurements in §3–§7.

## Still needed to close WP0

- d'Humières & Ginzburg, Comput. Math. Appl. 58:823 (2009), DOI 10.1016/j.camwa.2009.02.008. It
  is free in Elsevier's open archive, but ScienceDirect answers scripted downloads with an HTML
  page and the browser with a CAPTCHA, so the PDF has to be saved by hand.
- Khirevich, Ginzburg & Tallarek, J. Comput. Phys. (2015).
- Optional: a Google Scholar cited-by pass from a browser that Scholar does not block, to cover
  citing works missing from OpenAlex.
- Optional: the PRE version of the 2003 paper, to confirm the report's p. 18 survived into it.
