# SD3 — progressive damage of the plies of a laminate in its plane (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Work package WP03-T3. Production code: `core/ply_damage.py`, `fem/mesh/laminate_damage.py`, `HistoryProblem.follow` and plane stress in `fem/mesh/history.py`, a linear combination as the controlled displacement and early termination in `solvers/continuation.py:displacement_control`, a straight first row in `fem/mesh/open_hole.py:strip_mesh`. Tests: `tests/toporlogy/test_ply_damage.py`.

## Method

First-ply failure says when a ply reaches a criterion. This law says what the laminate does afterwards. The notes of `core/ply_damage.py` derive it; in short:

- a complementary energy with three integrities; cracks close when the stress changes its sign;
- four histories: fibre tension, fibre compression by a kink band, matrix tension with shear (cracks along the fibres), matrix compression; shear damage follows the matrix modes with its own softening;
- softening m(r) = exp(A(1 − r))/r with A from the energy per crack area and the width of the band;
- histories and stresses solved together by Newton, consistent tangent, not symmetric;
- dissipation by mode, never negative.

The energy function, the crack band and the idea of thresholds that only grow are those of Camanho, Maimí and Dávila (2007), whose manuscript was read by an automatic reader (NTRS 20070035071). Its index functions differ from the ones here (LaRC04 with g for the matrix), and its softening law is only given in general form.

**The height of the band is physical in a laminate.** All plies of an element share one strain. In a low band the ±45° plies are stretched to their own strength while the 0° plies still carry, and the strength rises as the mesh becomes finer. This is not a question of the energy, which is right for every height. In the part a broken ply recovers its stress over the length X_t t/(2S_L) through the shear strength of its two interfaces; the band gets this height, 1.65 mm for plies of 0.131 mm. The value is an estimate from ply data (perfectly plastic shear lag). It was fixed before any strip was calculated with it, but after the pilot had shown that something has to fix it.

**Matrix cracks** of a ply between others repeat at a distance of about its thickness, so their band is not wider than one ply thickness.

**Symmetry.** The quarter model has a row of elements on the plane of symmetry. The crack of the whole strip spreads over this row and its mirror image, so its energy width is twice the row.

**Beyond the largest load** both the load and the grips go back. The path is controlled by the opening of the first element beside the hole. Where that goes back too, the grips move on by 0.2 % and stand still while the damage runs with a small viscosity until the law holds again, as in a test machine. These events are counted.

**Considered and not used:** deleting elements when an index reaches 1 (no energy, no mesh objectivity; the implementation programme rules it out); prescribed dissipation per step as the second control (written and tried in the pilot: it went round in circles at the same points); viscosity everywhere (it raises the strength by an amount that depends on the step); a pull-out tail for fibre tension with parameters fitted to notched strengths.

## Known before this commit

Pilots, not kept: energies of the five modes at two widths; tangents of 3000 random points; kink band within 0.2 % of `LaRC04LinearShear`; the 6 mm hole of Camanho et al. with every ply given the embedded strengths: band 1.65 mm, cells 0.4, 0.2, 0.1 mm: 436, 440, 441 MPa (measured 438.7); band 0.4 mm: 493 to 524 MPa; band 3.3 mm: 442 to 448 MPa; an even earlier mesh with radial rows gave 413 to 514 MPa depending on the row. The laminate without a hole: 866 MPa for wide bands.
**Not run before this commit:** the holes of 2, 4, 8 and 10 mm, all holes of Wisnom et al., the strengths of the outer plies, the bar of PD6, the mixed cracks of PD4, all checks in the form below.

The measured strengths of Camanho et al. were known when the model was written, those of Wisnom et al. were known from SB5. No parameter was adjusted to either.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| PD1 | energy per crack area and strength of the five modes in uniaxial stress, bands of 5, 30 and 80 % of the widest | 1 %; 1e-6 | acceptance criterion of WP03-T3; the path ends at A(r − 1) = 30 |
| PD2 | unloading along the secant, closure of a transverse crack, reloading; a kink band costs the tension, a broken fibre still carries compression | 1e-9; ≤ 0.3 of the stiffness | the same linear law; coupling through X_c |
| PD3 | 1000 random paths of a [0/90/45/−45] laminate: tangent against differences, histories, dissipation, energy balance | 0.5 % of the points beyond 1e-6; never less; ≥ 0; median 1e-3, largest 2 % | difference quotients across corners; trapezoidal rule over the steps |
| PD4 | mixed cracks: energy a²G_mt + b²G_s; the points that begin to fail are those of `ply_failure_index` | 1 %; the same points | closed form of the module notes; the same surfaces |
| PD5 | kink band against `LaRC04LinearShear`: angle, envelope of compression and shear | 1e-12; 0.5 % | the same equation; constant angle against one that turns with the load |
| PD6 | bar with a weak cell, three meshes, through the snap-back: stress and end displacement against the closed form, energy; control: band without the cell size | 0.2 %; 1 %; energy in the ratio of the cell sizes | Poisson coupling of the ends of the bar; acceptance criterion |
| PD7 | the laminate of Camanho et al. without a hole, from ply data | 5 % of 845.1 MPa | scatter of the ply strength 5.8 % |
| PD8 | hole of 6 mm, two meshes along the ligament | 3 %; 10 % of the test | pilot 1 %; acceptance criterion |
| PD9 (slow) | five holes of Camanho et al.; four **not run before** | 10 % each | acceptance criterion of WP03-T3; the paper's own simulation: −3.7 to +10.5 % |
| PD10 (slow) | **blind:** four holes of Wisnom et al., another lay-up, width and laboratory | 10 % each | the same criterion |
| PD11 (slow) | height of the band times ½ and 2; controls: height times ¼, half the energy width | 5 %; both at least 5 % too strong | pilot; the test must see both faults |
| PD12 | viscosity, thermal stresses, refusals | — | — |

Not checked here: compression with a hole, unloading of a structure, delamination, bending, other materials.

## Result

Added after the runs; everything above is as committed before the first one. Logs: `docs/olcumler/sd3_ilk_kosu.txt`, `docs/olcumler/sd3_uzun_kosu.txt` (PD9 to PD11, first run), `docs/olcumler/sd3_son_kosu.txt`.

| ID | Run 1 | Last run |
|---|---|---|
| PD1 | **failed**: fault of the test | energies +0.1 to +0.4 %, strengths exact |
| PD2 | passed | 1e-14; 0.2 % of the tension is left after a kink band |
| PD3 | passed | 4 of 10 000 tangents beyond 1e-6, no history ever fell, balance 3e-4 median, 1.4e-3 largest |
| PD4 | passed | 0.06 to 0.08 %; the same 884 of 2000 points begin |
| PD5 | passed | angle 1e-15, envelope 0 to +0.2 % |
| PD6 | **failed**: faults of the test | stress and end displacement 5e-5 to 1.6e-4, energy 0.01 to 0.17 %; the ends go back to 1/2.6 to 1/3.0 of their displacement at the largest load; wrong band: energy ratio 4.20 |
| PD7 | passed | 874.0 MPa, +3.4 % |
| PD8 | passed | 434.8 and 437.2 MPa, −0.9 and −0.3 % |
| PD9 | **failed**: 2 mm +14.5 %, 8 mm +10.2 % | the same, kept as a strict expected failure |
| PD10, blind | passed | +7.9, −1.1, −0.5, +0.6 % |
| PD11 | passed | height × ½, 1, 2: 444.7, 437.2, 444.3 MPa; × ¼: 490; half the energy width: 514 |
| PD12 | **failed**: fault of the test | passed |

| Hole (mm) | Test (MPa) | This model | Error | Simulation in the paper |
|---:|---:|---:|---:|---:|
| Camanho et al.: 2 | 555.7 ± 15.3 | 636.1 | +14.5 % | 553.6 |
| 4 | 480.6 ± 21.4 | 485.9 | +1.1 % | 463.0 |
| 6 (known from the pilot) | 438.7 ± 25.3 | 437.2 | −0.3 % | 430.0 |
| 8 | 375.7 ± 15.1 | 414.0 | +10.2 % | 415.0 |
| 10 | 373.7 ± 14.1 | 393.3 | +5.2 % | 405.6 |
| Wisnom et al.: 3.175, blind | 478 | 515.7 | +7.9 % | — |
| 6.35, blind | 433 | 428.1 | −1.1 % | — |
| 12.7, blind | 374 | 372.1 | −0.5 % | — |
| 25.4, blind | 331 | 333.1 | +0.6 % | — |

**The acceptance criterion of WP03-T3 is not met as it was written**, 10 % for all five holes. At 2 mm the reason is clear. The band is 1.65 mm high and averages the stress peak of a hole of the same size; the smallest hole of the second laminate shows the same tendency. `NotchedLaminate` warns when the band is higher than half the hole. At 8 mm the model is 0.2 % beyond the limit and as far off as the simulation of the paper. The test value there lies as low as the one for 10 mm, which no size effect explains, but this does not change the result of the check.

**What the model adds.** The cohesive crack of SB5 needs the strength of the laminate without a hole and the toughness of the lay-up, and the choice between its two toughness values decides about 20 % of the strength. Here both follow from the plies, and the four strengths of the second laboratory come out blind within 8 %.

**What decides the result is the height of the band.** From 0.8 to 3.3 mm it changes the strength by less than 2 %, below that the laminate becomes too strong, by 12 % at 0.4 mm. A finer mesh across the crack is therefore not a better one. The estimate from the shear strength of the interfaces lies in the plateau. For other materials and thick blocked plies this has to be looked at again, since delamination takes over there.

**Faults of the tests.** PD1 asked for 80 % of the widest band, where the option for wide bands begins; it now takes 75 %. PD6 measured the last stresses relative to themselves and made steps so large that all cells of the bar softened together. That is a warning for users too: right after the first damage the steps must be small, or the damage does not find the weakest place. PD12 expected tension in a cooled laminate that is held; the fibres put it into compression, and the check is now against `Laminate.thermal_resultants`. While PD1 was repaired, a combination of a very wide band and a weakened matrix turned up for which the kink band has no stable path; it is refused now.

**Conformance suite (added after the complete suite had found the law missing there, 24 Dec 2026).** `core/conformance.py` knew three-dimensional laws only; a law in plane stress now goes along the in-plane part of the same path, with the same limits. `LaminateDamage` passed every check that applies at the first try: tangent 5.6e-12, energy balance 2.9e-5 with 64 steps and 1.1e-6 with 256, no change of the state inside the elastic domain or after a small step back and forth. Three planted faults (plies claimed isotropic, cracks that close by 1e-6 of their size, symmetrised tangent) are found. Its update has no derivative from equations; `update_derivative` refuses it unless differences are asked for.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_ply_damage.py::test_pd9_five_holes` | finding | `test_ply_damage.py::test_pd9b_five_holes_and_a_band_as_high_as_the_hole` |
<!-- /vv_kapanan -->
