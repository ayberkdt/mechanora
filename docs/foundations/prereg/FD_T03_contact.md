# FD_T03 — parts that touch, part and slide

Task T03 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Base commit: that of [D02](FD_D02_component_modes.md). Limits below were written before the first run of the tests.

**Need.** Contact existed for flat faces whose nodes lie on each other ([Z13](ASM_Z13_contact.md), friction in the plane), and no part model or file could use it. Asked for: meshes that do not fit, curved faces, friction in space, use from the file with pressures, gaps and slip, Hertz within 3 %, another program.

**Method.** `fem/mesh/touching.py`: mortar conditions (dual multipliers of the tie, in the changed basis on quadratic facets), condensed onto the contacts through one factorisation of K + BᵀRB, laws solved in the small dense system by a semismooth Newton method. `ElasticModel.contact`, connection `contact`, results and limits `contact`. Each load case and each combination is calculated for itself.

**Sources.** Alart and Curnier 1991 (from memory). Closed forms: Hertz (line and point contact), Cattaneo and Mindlin (partial slip), Lamé (press fit), from memory and standard. CalculiX 2.21, `*CONTACT PAIR, TYPE=MORTAR`, run here.

**Known before this commit.** Trials with the finished code: patch 1e-12; Hertz with 32 cells along each side of the bodies: largest pressure 0.995 to 1.000 of the closed form, radius from the closed area 0.994 to 1.053, from the shape of the pressure 0.98 to 1.025; press fit 0.9991 to 1.0017 (Q4), 2e-6 (Q9); stick zone 0.633 and 0.703 against 0.632; CalculiX 0.42 % without and 1.3 % with friction. The limits of TF3, TF4 and TF6 therefore are not blind; they are the ones of the plan where it has one.

| ID | Check | Limit | Reason |
|---|---|---|---|
| TF1 | two blocks, meshes that do not fit (H8, T4, T10, T6, Q9; body of revolution), pressed: pressure uniform | 1e-9 | patch test |
| TF2 | block pressed at its edge: gap ≥ 0, force ≥ 0, their product, balance of forces and moments; the same with the roles of the faces exchanged | 1e-10; 1e-10; 1e-10; 1e-8; 2 % | conditions; the plan; two discretisations |
| TF3 | Hertz: sphere and cylinder on a block, Q4, Q9, T6: largest pressure, radius from the closed area on two meshes | 3 %; 3 % or one cell | the plan |
| TF4 | the cylinder pushed sideways with 0.6 of what friction holds: half width of the part that sticks, friction along the contact in the mean square | 5 % or half a cell; 12 % | cells of 0.12 of the half width |
| TF5 | the flat case with nodes on nodes of [Z13](ASM_Z13_contact.md), without friction | 1e-8 | the same problem, Q4: a nodal condition is the mortar one there |
| TF6 | CalculiX, two blocks of T10 whose meshes do not fit, one lifted at its end: displacements, without and with friction | 1 %; 3 % | other steps, regularised friction there |
| TF7 | press fit of two rings against Lamé, Q4, Q9 | 0.5 %; 0.01 % | two orders of cells, thick rings |
| TF8 | friction in space: block pushed along (3, 4): force on the table, direction of the slip, nothing above μF; more than μF: no state | 1e-9; 2°; 1e-9 | statics; a block that is nearly rigid |
| TF9 | what friction remembers: pushed to 0.9 μF and released: slip and friction stay behind, energy taken ≥ 0; one step against forty | > 0; 3 % | friction depends on the path, the push here grows along one line |
| TF10 | from a file: the forces of the Python model; refinement with `solve.error`; what is refused, with its place | 1e-9; reaches it; as said | the same model twice |

**Falsifiers.** TF1 above 1e-6: the multipliers do not carry a uniform pressure. TF6 above 10 %.

**What the tests can show.** Small displacements and slip small against the cells. Hertz forms are for half spaces; the blocks here are 25 radii wide. No experiment.

**Not here, so the task stays partial there.** Sliding over many cells, faces that touch themselves, contact together with yielding or large displacements, in dynamics, and in histories.

## Result

First run (`docs/olcumler/fd_t03_ilk_kosu.txt`): 19 passed, 11 failed. No limit was changed.

Nine failures were faults of tests: six times Hertz got a strip of the round face that is flat and lies too high (facets picked by their middle, not by their corners), the block of TF5 lifted off almost everywhere, TF10 asked for an accuracy that the first mesh had, and one mistake was expected at another place of the file.

**Missed: the direction of the slip (TF8).** It points 4.8° (H8) and 3.9° (T10) beside the push, asked were 2°. The limit took the block for rigid; it also widens under the pressure, and only a part of it slides. Both stay as strict xfails. The law itself is checked now without that: in one step from the pressed state every sliding node is held back against its way to -1 + 1e-9.

| ID | Measured | Verdict |
|---|---|---|
| TF1 | 3.6e-13 to 4.3e-12 | met |
| TF2 | gap -3.6e-18, products 1e-14, balance 2e-14; roles of the faces exchanged 1.06 % | met |
| TF3 | largest pressure 0.12 to 0.43 % off on the finer mesh, 0.14 to 0.56 % on the coarser; radius within a cell (cells of 0.20 and 0.22 of it), at most 5.6 % off | met |
| TF4 | half width of the part that sticks 0.641 against 0.632 of the contact (cells 0.108); friction 8.2 % | met |
| TF5 | 1.1e-13 | met |
| TF6 | 0.42 % without, 1.29 % with friction 0.3 | met |
| TF7 | 0.17 % (Q4), 1.8e-7 (Q9) | met |
| TF8 | force 1e-9, nothing above μF, no state beyond μF | met |
| TF8 | direction 4.8° and 3.9° | **missed** |
| TF9 | slip and friction stay; one step and forty differ by 1.7e-13 | met |
| TF10 | as said; 0.46 % reached of 0.6 % | met |

**Falsifiers.** None spoke.

**Found on the way.** Free strains of a wrong shape were spread over the points of a history without a word: `(8, 3)` for 24 points became strains along x only. They are refused now.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_touching.py::test_tf8_friction_in_space[H8-True]` | check corrected | `test_touching.py::test_tf8_friction_in_space[H8]` |
| `test_touching.py::test_tf8_friction_in_space[T10-True]` | check corrected | `test_touching.py::test_tf8_friction_in_space[T10]` |
<!-- /vv_kapanan -->
