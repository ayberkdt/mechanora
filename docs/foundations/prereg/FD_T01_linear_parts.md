# FD_T01: one linear part, its load cases, cuts and walls

Task T01 of [the foundation plan](../../foundation_plan/README.md). Written on 26 December 2026, before `tests/toporlogy/test_sections.py` was run.

## Need

One command already reads a part, supports, ties, contact, bolts, load cases and combinations, solves them together and writes a report with reactions and limits. Two things that a stress engineer asks of such a report were missing, and two that a reviewer asks:

* the force and the moment in a cut. Reactions exist only where a part is held, so the force in one leg of a bracket, in a rib or in a screw boss could not be had;
* stresses that can be judged beside a sharp corner. `analyse` refuses to give PASS or FAIL for a largest stress that still grows with the mesh ("UNVERIFIED"), which is right, but leaves the user without an answer. The plan asks for "stress average away singularity" and forbids "PASS from raw mesh maximum";
* a mark that tells to which problem a number belongs. The report named the file and the date;
* the factors of the stiffness were made again for every call, also when only loads had changed.

## Method

**Cuts** (`fem/mesh/sections.py`, `section_forces`). With a function χ that falls from 1 to 0 over the layer of cells about the plane and a rigid motion r, F · r = −∫ σ : ∇(χ r) dV. χ r is taken at the nodes, so this is the virtual work of the discrete equations themselves: the result is the balance of the part on one side and does not contain the error of a stress. Area, centroid and inertia of the cut come from −∫ ∇χ · n f dV. It is the mean over the layer; the distance of its middle from the plane is reported (`offset`) and is not zero at the end of a part only.

**Lines through a wall** (`linearized`). Membrane, bending and peak part. In a body of revolution what acts along the wall is weighed with the radius. Bending is taken only of the components along the wall. The formulas were derived here; the rules for pressure vessels (ASME VIII-2, Annex 5-A) were **not** read, only descriptions of them, and no agreement with that code is claimed.

**In a file**: `results: [{section: point, normal: x}, {line: [A, B]}]`, `limits: [{line: [A, B], take: membrane | linear, upper: …}]`. The uncertainty of such a value is the difference between the smooth stress and that of the single cells along the same line.

**Digests**: of the file, and of each load case (part, supports, material, loads, prescribed motions and temperature; not its name and not the other cases). Combinations have one of their factors and cases.

**Factors** are kept by `ElasticModel` while the matrix, the fixed unknowns and the method stay the same.

No existing name changes. New keys in `results.json`: `digests`; `parts` beside a value that is a list.

**Known before this commit.** Formulas checked on paper; the module was type-checked, and `points_through` was tried on one rectangle while it was written. No check of this file was run.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| TL1 | force and moment in straight and oblique cuts through blocks and plates on uneven, coarse meshes of seven kinds of cells, against the load at the end; both sides of a cut | 1e-8 to 1e-9 of the load | a balance of the discrete equations has no error of the mesh |
| TL2 | an angle section under its own weight: shear force, area, centroid | 1e-9 | the same balance; edges are straight |
| | its moments of inertia | 2e-3 | rule of the cells against the polygon's formula |
| | its bending moment | difference to the parabola at most what the mean over the layer gives | the mean of a square is not the square of the mean |
| | a heated bar between walls: N = −E α ΔT A | 1e-9 | exact state |
| TL3 | a closed rectangular frame with a bracing action (three forces that statics alone does not give): N, V, M in five cuts against `Frame` | 3 % of the load and of load × 100 mm | corners of 12 mm in legs of 300 and 400 mm are stiffer than the lines of the members |
| TL4 | a vessel with a round head: N = p π a² | 1e-6 | the bore is made of parabolas |
| | load on the point of a rigid face | 1e-7 | balance; the constraint is solved with it |
| TL5 | tube under pressure: membrane p a / (b − a) around the axis; the linear part against an integral of Lamé's solution | 2e-3 around, 5e-3 through | error of stresses with eight cells |
| | hot tube with free ends: the membrane part along the axis is zero, a mean without the radius is not | 2e-3 of the stress; the plain mean at least 5e-2 | Saint-Venant at ten walls from the end |
| | bending and tension in the plane and in space | 1e-6 | exact state of quadratic cells |
| TL6 | angle bracket with a sharp inner corner, cells of 2, 0.5 and 0.05 mm there: largest stress | more than twice as large | it has no value |
| | membrane, linear and bending part beside it | 5 % over all three, 2 % between the last two | force and moment in the wall do not depend on the corner |
| | limits on them | PASS, PASS, FAIL on all three meshes | a verdict that does not depend on the mesh |
| TL7 | forces on faces inside a T10 mesh in CalculiX (`*SECTION PRINT`) for the same nodal loads | 3 % | CalculiX sums stresses that it extrapolates to the faces; no balance is asked of it |
| TL8 | factors used again after a change of loads only: same displacements as a new model; new after supports, springs or `forget` | 1e-11 | same matrix |
| | digests: equal for the same case, with any name and beside other cases; different after a change of one bit in load, material or motion | equal or not | a digest has no tolerance |
| TL9 | a file with cuts, lines, limits, combinations, JSON, printed lines and report | 1e-6 | the same balance as in TL1 |
| | twenty-two wrong inputs | refused, with the place | failing closed |

Falsified if a cut on any mesh differs from the loads behind it by more than rounding, or if a linear part grows with the mesh.

## Not here

Stress categories (primary, secondary) and limits of a design code; cuts along curved surfaces; cuts through shells and frames (their section forces exist); lines through shells.

## Result

First run (`docs/olcumler/fd_t01_ilk_kosu.txt`): 9 of 21 tests failed. Final run: 28 tests, all passed but for one that is kept as missed.

| Failed at first | Why | What was done |
|---|---|---|
| TL1, solids | **a real gap**: the force in an oblique cut was 1.6 % off. The layer about the cut reached the loaded face, and a load inside the layer counts only by its share. The claim "on any mesh, up to rounding" was wrong as the code stood | the layer now stops before the next support or load on a face across the cut (`ElasticModel.acts` knows them); a cut in such a face is refused, because the force has two values there. New test with loads and supports beside the cut, a shoulder, pressure along a side, a tie of meshes that do not fit |
| TL6 | **two gaps**. 1) `locate` called a few points inside small cells outside (15 of 20 000 in cells of 0.05 mm at (20, 20), every sixth for the same part 1 m from the origin): it asked Newton's method for more digits than the coordinates have. So a valid line was refused, and values at points could be missing in any fine mesh | coordinates are taken from the middle of the cell (TL10) |
| | 2) the linear part beside the corner did depend on the mesh: 14 % and 5 % for the membrane part. The stress there is singular, and an integral of it along the line loses what lies in the last cell | in the plane the stress along the wall and the shear through it are taken from the forces in the wall, as in a cut: exact on every mesh |
| TL2, moment | the limit was right, its formula in the test took the wrong lever arm | formula written for the plane of the cut: w h²/6 |
| TL6, TL9 | `{line: …, stress: …}` was taken for two entries, as feared while it was written | a key that belongs to another entry is no name |
| TL7, TL8 | a number with 22 characters (CalculiX reads 20); a test that held one edge at two values | tests repaired |

| ID | Measured | Verdict |
|---|---|---|
| TL1 | below 1e-9 of the load for seven kinds of cells, five cuts, both sides; the same 0 to 3 mm from both ends, on both sides of a shoulder, in a tie | met after the repair |
| TL2 | V, A, centroid, N of a heated bar 1e-9; M less than the parabola by w h²/6 to six digits | met |
| TL3 | 1.3 % of the load | met |
| TL4 | | met |
| TL5 | around the tube 1e-7 (membrane) and 3e-5 (ends), through it 9e-7; along the hot tube 3e-11, where a mean without the radius gives 20 MPa | met |
| TL6 | largest stress 111, 211, 585; stress along the wall 4 ± 84 MPa on all meshes, which is what statics gives; von Mises stress of the linear part within 1.6 % and 3.3 %, 0.5 % and 1.2 % between the last two | met |
| | von Mises stress of the membrane part | **missed as registered**: 19 % and 7 %. It holds the mean of the stress *across* the wall, which no force gives; the integral converges as h^0.54 |
| | verdicts PASS, PASS, FAIL on all meshes | met |
| TL7 | CalculiX 708.3 / −313.0 / 509.7 for 700 / −300 / 500 (at most 1.4 % of the size of the force, 1.3 % for the moment) | met |
| TL8, TL9, TL10 | | met |

**Uncertainty of such a value.** The registered measure, smooth against raw stress, showed 1.4 % where 2.7 % were missing and 4 % where 10 % were. A second way of the integral was added: in the last cell the stress is continued from the next ones as if there could be a corner of 90° (a + b r + c r^−0.456). It has no constant that was fitted. For four corners from 60° to 135° and three meshes each, what is missing was 0.2 to 1.9 times the difference between the two ways. It is an estimate, not a bound, and it is too careful in a smooth wall with few cells (6 % with eight cells across, 1 % with sixteen).

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_sections.py::test_tl6_membrane_von_mises_in_the_corner` | finding | `test_sections.py::test_tl6_the_uncertainty_shows_what_is_missing[90]`, `[-90]`, `[60]`, `[135]` |
<!-- /vv_kapanan -->
