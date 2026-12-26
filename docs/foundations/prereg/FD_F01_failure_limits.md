# F01: strengths, criteria of failure and reserve factors in an analysis file

Task F01 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP05_Strength_Fatigue_Fracture.md`, gate G2. Base commit `ff94e10`.

## Need

A limit of an analysis file compares one stress with one number for the whole part. It cannot tell tension from compression, which decides for cast iron, ceramics, concrete and many polymers, and in a part of two materials the largest stress is not the one that is closest to failure. `optimization.strength` has the criteria (von Mises, Tresca, Drucker–Prager, Raghava, Tsai–Wu) for designs; the analysis does not use it.

## Method

- `optimization.strength.Criterion` gets two criteria of principal stresses, `max_principal` (Rankine) and `mohr_coulomb` with a cut-off in tension. No second module.
- A material of the file gets `strength: {tension, compression, basis}`. A limit `{failure: criterion, safety}` and a result `{failure: criterion}` give the index: 1 where the material fails, in proportion to the stress, so that its inverse over the safety factor is the reserve factor. Every place is compared with the strengths of its own material.
- Without a strength the verdict is UNVERIFIED and says for which material; a place that fails is a FAIL all the same. A yield stress alone is taken for von Mises and Tresca only and not as a strength in compression. A material with two different strengths is refused for these two.
- Tsai–Wu is not offered: the file has no materials with directions.
- New measures of a stress: `tresca`, `mean`.

## Known before this commit

`examples/analysis/clamp.yaml` was run once with 6 kN (index 1.69); its load was then set to 1.5 kN so that it passes. No test was run.

## Checks

`tests/toporlogy/test_failure_limits.py`; the older `test_strength.py` keeps its own.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| FC1 | Six criteria in tension, compression, shear, tension from two and three sides: index 1 at the stress in closed form, 0.37 at 0.37 of it; pressure from all sides | 1e-13 | rounding of one eigenvalue problem |
| FC2 | 400 random stresses in random axes against the definitions with principal stresses from my own Jacobi iteration in long numbers; the measures of a stress; equal strengths make two criteria those without a difference; plane strain and bodies of revolution | 1e-13 of the largest component | as above; eigenvalues of a symmetric matrix are known to rounding of its size |
| FC3 | Gradients of the two new criteria against central differences | 1e-6 | step 1e-4 of a function with kinks only where two principal stresses meet |
| FC4 | A bar with 200 MPa in tension and in compression, strengths 240 and 820: value, reserve, verdict; the load times its reserve brings the index to 1 | 1e-9 | statics; rounding of the solution |
| FC4 | `failure: von_mises` with a yield stress against the old limit on the stress, under tension and bending: reserve, place, uncertainty, verdict | 1e-12 | the same number divided at another place |
| FC5 | Two materials side by side: the weaker one counts and not the one with more stress; strengths that are missing for one, for all, for compression only | 1e-6; verdicts as said | closed form; the plan: missing allowables are NOT_VERIFIED |
| FC6 | Tresca stress at the bore of a thick tube, 2 p b²/(b² − a²); a strip in plane strain that gets warm: −E α ΔT across the plane | 1 %; 1e-9 | error of the mesh at the bore; uniform state |
| FC7 | Terminal, page, ParaView file, results; six wrong files | as said | what a user sees |
| FC8 | States of a history with a metal that yields; the example | as said; reserve 1 to 1.6 | known from the first look: 1.18 |

Before and after: `results.json` of the fifteen examples that exist.

**Falsifiers.** FC4 with the same verdict in tension and compression. FC5 with the larger stress in front. A PASS where a strength is missing.

**What the tests can show.** That the formulas are those of the criteria. Whether a criterion fits a material only a test of this material can say, and a reserve factor is no certificate.

## Not here

Strengths by temperature, direction or thickness; records of the catalogue in the file (M06). Notches and critical distances (F02), fatigue from the stresses of an analysis (T07). A criterion for foams or wood.

## Result

First run (`docs/olcumler/fd_f01_ilk_kosu.txt`): 4 of 16 new checks failed, all by mistakes in my files (a region that touches the edge of a drawing, a wrong key of a load); one older test lists the criteria by name and had to learn the two new ones. Final run: 16 passed. **No limit was missed.**

| ID | Measured | Verdict |
|---|---|---|
| FC1 | below 1e-13 | met |
| FC2 | at most 3.8e-15 of the largest component | met |
| FC3 | met | met |
| FC4 | bar 1e-9; the old limit and the new one agree to 1e-12 | met |
| FC5 | the weaker material counts (index 0.83 at 100 MPa against 0.33 at 300 MPa); four cases of missing strengths | met |
| FC6 | bore 160.04 for 160; warm strip 0.25 | met |
| FC7, FC8 | as said; reserve of the example 1.18 | met |

The 2638 numbers of the fourteen older examples are the same.

**A property to know.** The cone of Drucker and Prager through strengths of 1 to more than 3 is open: pressure from two sides never makes it fail. The library says so in its notes; Mohr–Coulomb and Raghava do not have this.

**State.** Reserve factors for parts of several materials, with tension and compression apart. **Not there:** strengths that depend on temperature, thickness or direction, records of the catalogue in the file (M06). The strengths are numbers that the user writes; `basis` repeats in the report what they are.
