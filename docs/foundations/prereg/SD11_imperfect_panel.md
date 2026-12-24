# SD11 — the limits of a panel that is not flat (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/composite-structures`. Risk S25, the highest score of the register: a linear buckling factor taken for the load at which a panel fails. Work package WP09-T4 (part) and WP18-T1. Production code: `optimization/imperfect_panel.py`, `optimization/laminate_design.py:LaminateModel.moved`, post step `imperfect` of `configuration/laminate_build.py`. Step 4 of `examples/foundations/composite_panel.py` uses it. Tests: `tests/toporlogy/test_imperfect_panel.py`; PN5 of SD7b.

## Method

The nodes move by a given amplitude along the buckling mode of the load case, to the side to which the load bends the panel. The load grows with large deflections (SD7a), and after every step **every** local limit of the study is taken from the strains of the bent shell: plies, wrinkling, dimpling, crimping, core shear, delamination. The first index that reaches 1 ends the elastic path; its factor over the required one is the capacity. A step that is more than ten times larger than its tangent predicts, or finds no equilibrium, is halved up to six times; then the path ends as a jump.

SD7b had this analysis only in the example, and only for the plies and for wrinkling.

**Considered and not used:** Koiter's initial slopes (give the sensitivity of the bifurcation load, not the strength); a knock-down factor on the eigenvalue (needs tests of such panels); arc length instead of load steps (the load at which a panel jumps under dead load is the question, not the path behind it).

**Limits:** one shape of the imperfection, assumed amplitude, moderate rotations, elastic plies up to the first limit; no derivative, so it is a check of a finished design and no constraint.

## Known before this commit

Pilots on the panel of SD7b (24 × 16 elements, 0.5 mm): first ply 1.937 and wrinkling 2.243 times the load, 1.936 and 2.241 from the old loop with other steps. **The new part changes a statement of SD7b:** with large deflections the growth of a delamination under three plies is reached at 1.60, dimpling at 1.72 and core shear at 1.91 times the load. The capacity of the imperfect panel over the required 1.5 is therefore 1.07 and not 1.29. SD7b had not computed these three and named the first ply as the next one. On 12 × 8 facets from the file: 1.69. **Not run before this commit:** all tests.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| IP1 | crooked column, three cases, against P/t + 6 P a₀/((1 − P/P_cr) t²) = strength; **control:** linear strength and bifurcation | 0.5 %; both at least 10 % too high | 60 elements, moderate rotations below 3 degrees, interpolation between 40 steps |
| IP2 | panel: 20 load steps by the separately written loop of SD7b, plies and wrinkling | 1e-6 | same path, other code for the limits; tolerance of the equilibrium 1e-8 |
| IP3 | all limits of a sandwich plate at 1/1000 of the load with an imperfection of 1e-6 mm against the linear analysis | 0.1 % | quadratic terms of the size of the load |
| IP4 | strip that expands freely: 80 K change nothing; gravity against the same pressure | 1e-6 | I expected no effect at all, only rounding of the equilibrium |
| IP5 | sine arch that tips over sideways when its thrust is the second Euler load, at a fifth of the symmetric limit load, imperfection 1e-3 of the thickness | −5 to +0.5 %; no state on the far side | (1e-3)^(2/3) = 1 % for an unstable bifurcation; step of 10 %, halved six times |
| IP6 | steps `plies` and `imperfect` from the example file against the functions; 8 mm out of flat has to fail; refusals | 1e-12 | the same functions |
| PN5 | the panel: deflection against the amplified imperfection, first ply below the linear one, capacity at least 1 | 8 % as before | the limit of SD7b: one mode only |

## Result (2026-12-25)

First run: 6 passed, 4 failed; logs `docs/olcumler/sd11_ilk_kosu.txt`, `sd11_son_kosu.txt`.

| ID | Measured | |
|---|---|---|
| IP1 | −0.31, −0.23, −0.40 % against the closed form; bifurcation 0.02 and −0.27 %. Linear strength 1.4 to 10 times too high | passed; **the control failed for the slender column**: its bifurcation is only 7 % above the load it carries |
| IP2 | plies 4.1e-8, wrinkling 4.4e-8, bifurcation 3e-16 | passed |
| IP3 | 8 limits with a stress, largest difference 0.05 % | passed (run 2) |
| IP4 | gravity against pressure 1e-16; 80 K change the load by 0.20 % | **missed as registered** (1e-6); see below |
| IP5 | first version: **went on to 1.5 times the load from the far side**; now the path ends at 0.989 of the closed form | **failed, fault of the code** |
| IP6 | the file gives the numbers of the functions; 8 mm out of flat fails at 1.46; refusals | passed |
| PN5 | first ply 1.98 as before; delamination 1.66, dimpling 1.78, core shear 1.99 on the coarse mesh | passed |

**IP5 found a fault of the method.** The registered rule compared a step with ten times the prediction of its tangent. Close to a limit point the tangent is so soft that its prediction becomes as large as the jump, and the rule let it pass: the solver landed on the arch that had already tipped over and went on from there. Now the inertia of the tangent is examined at the new state and half way to it (`NonlinearShell.stable`). Between a state and one behind a jump lies a region with a negative eigenvalue, whatever the step. An analysis under load control without such a check can report a panel as sound that has already jumped.

**Faults of the tests.** IP1: a slender column carries nearly its Euler load however crooked it is; the control for the bifurcation now belongs to the two stocky ones. IP3: a factor was multiplied in place of divided, and the count of limits that carry a stress was guessed. IP4: I expected that free expansion changes nothing. The strip becomes 0.21 % longer, and the quadratic strains know that; the check now allows 1.5 times this strain. This limit was written **after** the first run.

**The panel on 24 × 16 elements** (complete output of the example: `docs/olcumler/sd11_panel.txt`): bifurcation 3.06 times the load; reached at 1.60 (delamination), 1.72 (dimpling), 1.91 (core shear), 1.94 (first ply) and 2.24 (wrinkling). The search over whole plies now excludes 18 lighter combinations by its bound alone, the one with 18 mm of core with 0.961.

**What it says about the panel.** The continuous optimum of the example file lies at the limits of the flat panel, dimpling among them. With 0.5 mm out of flat it reaches dimpling at 1.31 times the load, where 1.5 is required: an optimum under linear limits has no reserve for its own imperfection. The stack of whole plies holds.
