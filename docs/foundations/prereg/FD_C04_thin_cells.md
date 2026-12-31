# FD_C04 — H8 cells that bend like plates and shells

Task C04 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G2). Base commit `abbea3f`. Limits below were written before the first run of the tests.

**Need.** The library has a four-node shell with six unknowns per node (`fem/laminated_shell.py`) for parametric surfaces, and solids of T10 cells. A thin wall in a general part, with loads and supports on its two faces, with bolts, ties and other solids beside it, had only T10 cells: 6 times the unknowns, and cells that must not be much wider than thick. Ordinary H8 cells give 0.1 to 13 % of the deflection there. The plan asks for a solid-shell and for one table of thickness sweeps.

**Method.** `fem/mesh/solid_shell.py`: transverse shear from the middles of the edges, thickness strain from the corners of the middle plane, eight added strains that are eliminated in every cell. The elimination is written as one strain matrix B = B̃ − M H⁻¹ L, so that stiffness, stresses at any point, smooth stresses, estimated errors, buckling, vibration, thermal stresses and the next terms of large displacements ([FD_V01b](FD_V01b_assumptions_and_sources.md)) use the cells without knowing them. Faces and unknowns are those of H8. In Python `ElasticModel(…, thin=True)`, in a file `mesh: {thin: true}`. Smooth stresses take eight points of a thin cell instead of its middle. A model with ordinary H8 cells more than five times as wide as thick is warned about them.

**Considered and not used:** reduced integration with stabilisation (a number to choose, and motions without energy to watch); a new shell of the general mesh with rotations (needs its own loads, supports and connections); hybrid stresses (the same quality for elastic plates, more to store).

**Sources.** Dvorkin and Bathe 1984 (abstract), Simo and Rifai 1990, Betsch and Stein 1995 (not read): whose ideas these are. The formulas were written down here. Reference values of the shells as in `test_laminated_shell.py` (MacNeal and Harder 1985 and later corrections there).

**Known before this commit.** While the element was written: single cells have six motions without energy and hold constant strains to 1e-14; supported plates with 16 cells along half a side 0.9921, 0.9996, 0.9996 of the series at 1/10, 1/100, 1/1000; clamped 1.0009 and 0.9993; roof 0.997, hemisphere 0.998, cylinder 0.988 with 32 cells per side; twisted beam 0.995 to 0.999 with four cells across; stress in the middle of a plate 0.995; frequencies within 1.7 %; a plate under edge loads buckles like one of T10 cells; a temperature across the wall exact; first terms of large displacements within 2 % of T10 cells. None of the tests below had been run; TC1 (tapered cells), TC4, TC5 (true error), the strip in its own plane and the files had not been tried.

| ID | Check | Limit | Reason |
|---|---|---|---|
| TC1 | 20 crooked, turned cells of ratio 1/50, any anisotropic material, thickness along each of the three directions: motions without energy, constant strains, work of a constant stress | exactly six; 1e-11; 1e-12 | exact for parallel faces |
| TC1 | constant strain on the rim of a warped and tapered shell, 4, 8, 16 cells | 0.5 % with 16; at most 0.6 of the error with half the cells | not exact there; it has to vanish at least in the first order |
| TC2 | supported square plate, 1/10, 1/30, 1/100, 1/300, 1/1000, straight and crooked cells, against the series with shear | 3 % everywhere; from 1/100 on no more than 0.2 % between them; ordinary H8 below 5 % at 1/1000 | the 3 % of the plan; locking is a trend with the thickness |
| TC2 | clamped plate, 1/30 to 1/1000, against 0.00126532 | 1 %; 0.6 % between them from 1/100 on | as above; 16 cells |
| TC2 | cantilever of ten cells, 1/10 to 1/1000, force across, force in the plane, moment, straight and crooked | 1 %; crooked 10 % | closed forms; crooked long cells lose accuracy in their plane, how much is to be measured |
| TC3 | roof, hemisphere, twisted beam (two thicknesses, two loads) | 1 % | published values are rounded to three or four digits |
| TC3 | pinched cylinder | 3 % | a point force on a solid has no finite answer in the end; the plan's 3 % |
| TC4 | panel with a hole, 200 × 120 × 2, bent and twisted, against CalculiX with C3D10 cells: displacements of three places | 2 % | two discretisations |
| TC5 | stress in the middle of a plate; estimated over true error of the stresses, 8 and 16 cells | 1 %; 0.75 to 1.25 | as GA5 for solids |
| TC6 | four frequencies of a supported plate; buckling of a clamped strip; 1/30 and 1/1000 | 2.5 %; 1 % | 20 cells: the fourth shape has two half waves each way, (π/20)²/… ≈ 2 % |
| TC6 | temperature that changes across the wall, free and held, at the points and at the faces | 1e-9 of E α ΔT times the ratio | exact; rounding grows with the ratio |
| TC7 | first terms of large displacements of a clamped strip and a strut, against T10 | 3 % | two discretisations |
| TC8 | thin cells beside ordinary ones, constant stress; a clamped panel from a file against a series; the same with ordinary cells is warned about; refusals | 1e-9; 2 % | exact with parallel faces; the coefficient of the series has three digits |
| TC9 | plate of 1/10, one, two and three layers | 0.985 to 0.995 with one; nearer to one with three | constant shear in a cell |

**Falsifiers.** A seventh motion without energy, or a negative one. A trend with the thickness in TC2. TC4 beyond 5 %.

**What the tests can show.** Closed forms, published values, one other program. Not a measurement.

**Not here.** Histories with thin cells (yielding, large displacements): the added strains need an answer of the law there. Shells that meet at an angle share an edge of solid cells, as in T10. Layers of different materials come with L02.

## Result

First run (`docs/olcumler/fd_c04_ilk_kosu.txt`): 19 passed, 8 failed. (The reason of TC8 stood under the table; it was put into its cell after the run.)

**A fault that none of the registered checks saw.** A thin-walled channel, tried on a file after the first run, buckled by twisting at 3.1 times its load, a seventh of the true factor. The stiffness that a stress adds had been taken with the strains of ordinary H8 cells. When a wall turns, its small stresses across and through the wall do work on the square of the turn, and only with the strains of the cells themselves do these parts take each other away. All registered cases were flat walls under a stress in their plane, where both are the same. Corrected (`ThinCells.prestress`); TC10 below compares with the theory of thin-walled bars and checks the added stiffness against the quadratic strain for any displacements.

**The way through the wall.** It was the thinnest direction of each cell, and wrong for cells as wide as thick (TC2 at 1/10, 0.85 to 0.88 across). Now it is the shortest way through the cells from surface to surface.

**Faults of tests.** TC1: the smallest stiffness of a cell of ratio 1/50 is 1e-9 of the largest and was compared with 1e-7; now with the six motions, which are 1e6 times smaller. TC1: the constant strain was asked for with displacements on the whole rim, which is nearly every node of a wall; now the forces of the constant stress are applied. TC5: the true error was taken at the points at which the stress is best.

| ID | Measured | Verdict |
|---|---|---|
| TC1 | six motions; constant strains 1e-14; forces of a constant stress in the plane of the wall 1e-15 | met |
| TC1 | a constant stress across the wall in crooked cells: up to a third of its force is wrong | **expectation wrong**, strict xfail. No load of a thin wall makes such a stress alone |
| TC1 | warped and tapered: 30, 7.0, 1.5 % with 4, 8, 16 cells | falls fourfold; the 0.5 % **missed**, strict xfail |
| TC2 | supported plate, 1/10 … 1/1000: 0.9913, 0.9985, 0.9994, 0.9994, 0.9995; crooked 0.9906, 0.9978, 0.9986, 0.9987, 0.9987; ordinary H8 0.80, 0.67, 0.24, 0.035, 0.003 | met, no trend |
| TC2 | clamped plate, 1/30 … 1/1000: 1.0176, 1.0009, 0.9995, 0.9993 | met at 1/100 and beyond; at 1/30 the reference has no shear, which is 1.8 % there |
| TC2 | cantilever, straight: across 0.9965 to 0.9989, in its plane 0.9965, moment 1.0000 to 1.0013; crooked: 0.9938 to 0.9944 and 1.000 | met |
| TC2 | cantilever, crooked (one side of a cell four times the other), in its plane: 0.745 | **missed** (0.9), strict xfail |
| TC3 | 32 cells: roof 0.9972, hemisphere 0.9984, twisted beam 0.9949 to 0.9975, pinched cylinder 0.9884 | met |
| TC4 | 8 148 unknowns against 27 972 of CalculiX: 0.47, 0.48, 0.76 % apart | met |
| TC5 | stress in the middle 0.9831 with 8 cells, 0.9958 with 16 | met |
| TC5 | estimated over true error 1.47, 1.27, with 32 cells 1.15 | **missed** (1.25), strict xfail; too careful, and better with smaller cells |
| TC6 | frequencies 0.3 % (1/30), 1.1 % (1/1000); buckling 1.0003 and 1.0018 | met |
| TC6 | temperature: 1/10 6e-13; 1/1000 free 6.5e-5 of E α ΔT, held 1e-12 | 1/1000 free **missed**, strict xfail: rounding grows with the square of the ratio, not with the ratio. A solution by a direct method cannot do better, and a stress of 6e-5 does not matter |
| TC7 | strip (0.000488, −0.1735) against (0.000486, −0.1707); strut (0.0772, 0.0535) against (0.0772, 0.0536) | met |
| TC8 | constant stress through both kinds of cells 1e-10; panel from a file 0.3 % from the series, with ordinary cells a eleventh | met |
| TC9 | one, two, three layers 0.9915, 0.9855, 0.9876 of the series | **expectation wrong**, strict xfail: a solid of T10 cells gives 0.9901, so the series, whose shear factor is 5/6, is the approximation here |
| TC10 | after the first run: channel 40 × 60 × 2 × 800, load on the back of its web. Factors 11.98 (bends) and 22.60 (turns) against 12.16 and 22.46 of Vlasov's theory, with 4 248 unknowns; T10 12.02 and 21.82 with 60 417 | 1.5 and 0.6 % |
| TC11 | after the first run: walls along lines | areas and circles exact |

**A mesh with rows through the wall.** Quadrilaterals made of the triangles of a drawing have no direction through a thin wall; the same channel from a drawing had ten times the cells and was 2 to 8 % too stiff. New part `wall` (`fem/mesh/wall.py`): a middle line of straight, round or smooth pieces, a thickness, rows through it. Cells that lean are warned about.

**Falsifiers.** None spoke: six motions, no trend with the thickness, TC4 below 1 %. The buckling fault shows what they were blind to.

**State.** The plan asks for one consistent family of shells, a solid-shell with a table of benchmarks and that it works together with the shell that is there; for a sweep from 10 to 1000 without locking and 3 % on chosen quantities. All met for elastic parts. The four-node shell (`fem/laminated_shell.py`) stays for layered surfaces given by a formula; both are compared with the same references. Not verified by a measurement.

## 31 December 2026: the shear at the height of a point

While the open checks were gone through, the warped and tapered shell of TC1 was tried with more than 16 cells. The table above says that the error falls fourfold with half the size, down to 1.5 % with 16 cells. It did not go on: 2.5, 3.0 and 3.3 % with 24, 32 and 48 cells. For a stress across the wall alone the error rose from 7 % to 17.5 % and stayed there. **The cells did not converge on a wall that grows thicker and whose lines through the thickness lean.**

*Cause.* The shear through the wall was taken from the middles of the edges at mid-height and used at every height, as it is usually written. In a tapered wall the base vector along the cell changes from the lower to the upper face by the slope of the taper times the length of the cell, so this part of the shear is no smaller, compared with the rest, in a small cell than in a large one. The strain that is missing is odd in the height. Where the lines through the wall lean, a part of it is a bending strain of the wall, and its effect on the displacements does not vanish.

*Change.* The shear is taken from the middles of the edges at the height of the point (`solid_shell.py`). Flat cells of one thickness keep the same matrix. The six motions, the constant strains and all other checks of this page hold as before.

| Check | Before | Now |
|---|---|---|
| warped and tapered, any stress, 16 / 32 / 48 cells | 1.5 / 3.0 / 3.3 % | 2.4 / 0.64 / 0.29 %, order 1.96 |
| the same, stress along the wall | 2.3 / 1.5 % (16 / 32) | 4.8 / 1.2 / 0.55 %, order 1.98 |
| the same, stress across the wall | 16 / 17.5 % (16 / 32) | 1.2 / 0.36 / 0.17 %, order 1.91 |

The value of 1.5 % with 16 cells was two errors of opposite sign. The registered 0.5 % at 16 cells is not reached by a cell of this kind; it holds with 48 (TC1c, which asks for the order as well).

*The other open checks of this page.* TC1, stress through the wall in crooked cells: up to 23 % of the forces, written as a check from both sides (TC1b). TC2, uneven cells in their plane: 26 % too stiff with one row, 10 % with two, 3.5 % with four; `check_model` now names cells with sides of more than two to one (`uneven_thin_cells`, TC2b). TC5: the estimate is too careful, 1.47, 1.27, 1.15 (TC5b). TC6, free plate of 1/1000: the limit is now three times what one rounding of every entry of the equations can do, computed in the test (3.6e-4; measured 3e-5 to 7e-5). TC9: the comparison with T10 cells stands (0.6 %).

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_thin_cells.py::test_tc1_forces_of_any_constant_stress` | finding | `test_thin_cells.py::test_tc1b_forces_of_a_stress_through_the_wall` |
| `test_thin_cells.py::test_tc1_warped_cells_at_sixteen` | check corrected | `test_thin_cells.py::test_tc1c_warped_cells_converge[any stress]`, `[along the wall]`, `[across the wall]` |
| `test_thin_cells.py::test_tc2_cantilever_from_10_to_1000[0.3-in]` | finding | `test_thin_cells.py::test_tc2b_uneven_cells_are_too_stiff_in_their_plane` |
| `test_thin_cells.py::test_tc5_estimated_error[8]` | finding | `test_thin_cells.py::test_tc5b_the_estimate_is_too_careful_on_coarse_meshes` |
| `test_thin_cells.py::test_tc5_estimated_error[16]` | finding | `test_thin_cells.py::test_tc5b_the_estimate_is_too_careful_on_coarse_meshes` |
| `test_thin_cells.py::test_tc6_a_temperature_across_the_wall[1000]` | check corrected | `test_thin_cells.py::test_tc6_a_temperature_across_the_wall[1 to 10]`, `[1 to 100]`, `[1 to 1000]` |
| `test_thin_cells.py::test_tc9_more_layers_come_nearer_to_the_series` | check corrected | `test_thin_cells.py::test_tc9_thick_plates` |
<!-- /vv_kapanan -->
