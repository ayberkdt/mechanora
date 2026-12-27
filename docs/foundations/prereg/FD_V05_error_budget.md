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
