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
| IP4 | strip that expands freely: 80 K change nothing; gravity against the same pressure | 1e-6 | exact |
| IP5 | sine arch that tips over sideways when its thrust is the second Euler load, at a fifth of the symmetric limit load, imperfection 1e-3 of the thickness | −5 to +0.5 %; no state on the far side | (1e-3)^(2/3) = 1 % for an unstable bifurcation; step of 10 %, halved six times |
| IP6 | steps `plies` and `imperfect` from the example file against the functions; 8 mm out of flat has to fail; refusals | 1e-12 | the same functions |
| PN5 | the panel: deflection against the amplified imperfection, first ply below the linear one, capacity at least 1 | 8 % as before | — |
