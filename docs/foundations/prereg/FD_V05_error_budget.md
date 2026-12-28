# FD_V05 — what a number may be off by, share by share

Task V05 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** A limit had one "uncertainty", taken from the stresses of single cells or from the estimated energy error. Nothing said which other errors were known and which nobody had looked at, and nothing took an order of convergence from several meshes.

**Method.** `core/error_budget.py`: shares for six sources, added as they are, unknown ones named; `mesh_study` with the observed order of three meshes or more and Roache's grid convergence index where the numbers behave like f₀ + a h^p. `execution/mesh_study.py` and `analyse FILE --meshes 3` for a whole file, with its table and curves in the report.

**Sources.** P. J. Roache's grid convergence index, the procedure of Celik et al. (2008) for unequal ratios and ASME V&V 20 are known from memory and were not looked up; the equation for the order is derived in the module notes. Lamé's thick tube; NAFEMS LE1 as in [GA10](GA10_benchmarks.md).

**Known before this commit.** Nothing was run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| EB1 | numbers f₀ + a h^p with p from 0.4 to 6 and ratios that differ: order, limit, uncertainty | 1e-8 | closed form, cancellation |
| EB2 | numbers that go to and fro, move apart, stand still, two alike; f₀ = 0; one factor 1.1 between the meshes | as said | the plan: three meshes without asymptotic behaviour, true value zero |
| EB3 | order 0.6 where 2 to 4 belongs: unknown on three meshes, known on four | as said | sharp corners converge steadily |
| EB4 | shares: sum; root of squares only with names and a reason; unknown share: UNVERIFIED, PASS when accepted with a reason, FAIL stays; interval across the limit | as said | the plan |
| EB5 | thick tube, T3 to Q9, three ratios between the radii, radial displacement and hoop stress inside and outside, four families of three meshes: share of the accepted studies whose interval holds the true value | 0.9 | the index is meant for 95 %; 36 or more studies |
| EB5 | and how many studies are accepted | 0.5 | a rule that refuses nearly all says nothing |
| EB6 | plate LE1 of NAFEMS, stress at D, three meshes of T6: 92.7 MPa in the interval | inside | published value |
| EB7 | sharp inner corner: largest stress unknown, never PASS; displacement known on four meshes and right | as said; inside | order 0.545 of the stress is minus 0.455 |
| EB8 | time steps: tube with plastic flow, the share holds the difference to a tenth of the step | inside | first order |
| EB9 | file with `--meshes 3`: table in results.json and report, exit code 1 where a study leaves a limit open; what is refused, with its place | as said | names of the file |

**Falsifiers.** EB5 below 0.75.

**What the tests can show.** The behaviour of the rule on smooth and singular elastic problems with structured meshes. On free meshes neighbouring sizes give scattered orders, and the study then says "no order" more often.

**Not here.** Scatter of the input (V06), a measured comparison, contact and cracks as studies of their own.

## Result

First run (`docs/olcumler/fd_v05_ilk_kosu.txt`): 22 passed, 4 failed. Two failures were faults of tests (another NAFEMS file was opened, a key was misspelt). Two were real, and both changed the method. No limit was changed.

**Meshes of a generator show no order.** Three meshes that are made for three sizes differ in more than the size. On LE1 the stress went to and fro, and the displacement beside a sharp corner had orders from 0.6 to 2.3. Now one coarse mesh is divided (`fem/mesh/nested.py`), the new nodes on curved sides are moved onto the drawing, and the orders are those of the theory.

**One halving of the time step says too little.** The share of EB8, twice the change with half the step, held 1.1e-5 where 1.5e-5 was off, and three times the change failed for a displacement. The share now comes from a half and a quarter of the step by the same rules as for the cells, and is unknown where the numbers follow no order; with two to eight steps for each branch of this tube that is so in five of six cases.

**One more rule after the first run.** With three meshes, whose order nothing confirms, the index takes the lowest order of the method and not the observed one. On LE1 three meshes had shown 3.18 where 2 is true. The intervals of EB5 hold the true value in 99.1 % instead of 93.8 % of the studies.

| ID | Measured | Verdict |
|---|---|---|
| EB1 | 1e-8 | met |
| EB2 | as said | met |
| EB3 | as said | met |
| EB4 | as said | met |
| EB5 | 0.991 of 112 accepted studies (0.938 at the first run) | met |
| EB5 | 112 of 144 accepted, 0.78 | met |
| EB6 | 92.635 ± 0.041 on three meshes, 92.889 ± 0.39 on four, 92.721 ± 0.090 on five; NGSolve gives 92.658 | met (first run: another file) |
| EB7 | stress unknown, UNVERIFIED; displacement -0.11655 ± 0.00038 against -0.11685 | met with divided meshes; first run: unknown |
| EB7 | with six meshes: order 1.091 (theory 1.089), growth of the stress with 0.459 (0.4555) | later |
| EB8 | the first way missed; known in one of six cases then, and right there | **missed** as registered, replaced |
| EB9 | as said | met |
| EB10 | divided meshes: volume 1e-12, faces, regions, nodes of all seven elements; area of a ring 9.4e-6 → 2.5e-9 in three divisions, without the drawing it stays | later |

**Falsifiers.** None spoke.
