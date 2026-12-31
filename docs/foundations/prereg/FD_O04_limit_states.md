# FD_O04: strength, fatigue, buckling and collapse as limits of a design

Plan item O04 (design against stress, buckling, fatigue and nonlinear limit states). Branch `foundation/g4`.

## Need

The library has stress, fatigue and linear buckling as limits of densities, and it finds the load at which a crooked part collapses. Three things were missing: fatigue on general meshes, the collapse as a limit of a design, and limits that hold on the part instead of on its densities. The last one is the main point of the criterion in the plan.

## What was there

Stress with relaxation and adaptive aggregates, `BucklingKS`, `FatigueIndex` on grids, `MeshFailureIndex`, the returned part of O03 (outline of the filtered field, mesh of the part, limits on it), `ImperfectStructure.limit` and `.worst` with derivatives by the factor of every cell.

## Method

**Collapse.** `optimization/collapse.py`: `CollapseLoad` follows the whole part with large displacements and a deviation of its shape to the first maximum of the load; the value is required / largest load, and the derivative is the energy that every cell takes from the motion in which the part gives way. The deviation is given or is the worst one of its size. `switches` names the evaluations in which another motion or another deviation took over. A path that leaves sideways is an error with its name.

**Fatigue on general meshes.** `FatigueBlocks` holds the blocks and what they do with the stresses; `FatigueIndex` (grid) and `MeshFatigueIndex` use the same one.

**Limits on the part.** `configuration/mesh_post.py`: stresses are taken at the nodes of the part's cells, and all limits are calculated on meshes whose cells are halved until no value changes by more than `within`; the last change is added to a value before it is compared. Before, the centres of the cells of the first mesh were used. `hold_on_the_part` (keys `rounds` and `iterations` of `returned_part`): what the part misses is asked for again. A limit on the whole is divided by the ratio of part to densities; every value of a stress field gets the factor by which the part exceeds it within one and a half cells of that place (`local_factors`). Then the design goes on with half of the step.

**Reasons to stop.** Step of the design and optimality are separate in `Study.run` since O07 (`tol`, `kkt_tol`); here they are shown on a nonlinear limit.

Demonstrations: `examples/research/strong_mbb2d.yaml` (half beam, least volume with stress, fatigue, buckling and deflection as limits that hold on the part) and `examples/foundations/arch_against_collapse.py` (widths of a clamped arch by collapse, by linear buckling, and one width).

## Sources

Theory of shallow arches: written out from equilibrium in `tests/toporlogy/_arch_reference.py`; the statement that a clamped arch under a load in the middle gives way without going sideways is known from memory (Schreyer and Masur) and was not used. Wriggers and Simo for limit points: not read. Heywood's formula for a strip with a hole: from memory, textbook. The rule of the damage: as in the older fatigue record.

## Known before this commit

Clamped arch, L = 200, h = 4, E = 70000: solid 69.53 and 126.53 for rises of 8 and 12, theory 70.57 and 129.66; no maximum for rises of 4. The reference had been wrong at first (the compression as the parameter of the path); it follows the deflection now. Linear buckling 210 for a rise of 12, 105.1 with the worst deviation of 0.28 (root mean square). The derivative with the worst deviation was 0.2 % off with the search stopped at 1e-6 of the load and 2e-6 with 1e-12, which is used now. On hinges a rise of 12 leaves the path sideways at 97.4; with the worst deviation to either side 72.0. The example was run while it was written, with leaning loads in place of loads beside the middle: 16.6 g with one width, 7.6 g by linear buckling (gives way at 38.6 N of 100), 14.9 g by collapse. A lean of 5 degrees changed nothing, 10 mm beside the middle took 10 %.

The beam was tried with other sizes, meshes and optimizers. MMA in place of GCMMA found nothing feasible. With the mesh of the example the densities hold every limit at 0.387 of the space, and the part has 1.41 times the stress and 1.48 times the damage index that are allowed: it has notches where struts meet. On its first mesh, at the centres of the cells, the stress looked like 1.01 of the limit. Three ways to correct it were tried. Tightening the limit as a whole led to 0.70 of the space. A factor for the cell nearest to every place of the part ended between 1.08 and 1.24. The largest value of the neighbourhood over that of the design, as written above, gave a part with 1.00 and 1.03 of the limits after one further round of 30 steps, at 0.392 of the space; the rounds after that were worse (1.07 to 1.14). `within` was then set to 0.03, and the example ended after one further round: stress 1.0006, damage index 0.1779 for 0.1778, buckling factor 4.2 for 3, compliance 97.6 for 110, on a mesh of the part with 56 000 cells, at 0.392 of the space. That it settles this well was not to be expected from the rounds seen before. No check below was run.

Faults found and repaired on the way: `buckling` on general meshes failed since H06, `buckling.exclude` never worked from a file, `vtu` failed for cells of the second degree, `validate` failed for drawings, and the column "densities" of `returned_part` was wrong for local limits.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| LS1 | clamped arches with L/h of 50, 100 and 200 and a rise of 2 h, as drawn and with a deviation, against the theory of shallow arches; a rise of h has no maximum | 2 %, 0.5 %, 0.2 %, each a third of the one before at most | the theory leaves out shear and squares of the slope, both of order (h/L)² |
| LS2 | derivative of `CollapseLoad` by the widths of 40 columns at three designs, for a given and for the worst deviation; one factor for all widths | 1e-5; 1e-9 | as everywhere in the plan; the load goes with the width |
| LS3 | arch on hinges: as drawn it is refused by name; the worst deviations to both sides give one load and opposite derivatives, and a lopsided arch is weaker to one side; `switches` names the evaluation in which the side changes | 1e-9; 1e-6 for the derivatives; 0.5 % between the sides | mirror images |
| LS4 | `MeshFatigueIndex` against `FatigueIndex` on one mesh; a bar in tension by hand; derivatives of all limits of the beam's file | 1e-12; 1e-10; 1e-5 | the same points; closed form; as in the plan |
| LS5 | the beam from its file: every limit holds on the part, with the error of its mesh; one of stress and buckling is used by more than 85 % | 3 % | `within` of the file; the design shall not be heavy for nothing |
| LS5 | a strip with a hole: the stress of the part's meshes settles at the textbook value, and a still finer mesh differs by less than one and a half times the last change | 3 % | Heywood's formula is a fit; the change is what the error is judged by |
| LS6 | a design for stiffness with the volume of that part | misses one of the three limits by more than 10 % | else the limits cost nothing |
| LS7 | the arches on a mesh with half the cells: collapse | 0.5 % beside the coarser mesh | convergence of the bending |
| LS7 | by collapse at least 5 % lighter than one width; by linear buckling it gives way below half of the load and is heavier when widened until it holds; both arches that hold stay elastic | as said; load at least 0.99 of the required one | the claim of the example |
| LS8 | load 5 and 10 mm beside the middle and leaning by 5 degrees: the design for one place loses more than 5 %, the one for two places holds at all of them, its mass lies between | 0.99 at the places asked for, 0.98 between and leaning | what was not asked for may lose a little |
| LS9 | three arches in CalculiX as bricks with their real widths and the deviation as their shape | 3 % | plane stress stands for a width of up to 15 times the thickness |
| LS10 | the same study stopped by its step, by optimality and by its count: three reasons, one mass | 0.5 % between the first two | the plan asks for them separately |
| LS11 | `hold_on_the_part` with a known ratio ends in two rounds; with a ratio that runs away it says that nothing holds; the factors of a field are those of the place; wrong use is refused | 1e-3 | one correction is exact there |

## Added after the first run, before its own first run

| ID | Check | Limit | Reason |
|---|---|---|---|
| LS1b | the arches of LS1 with 80 columns in place of 40: from L/h = 50 to 100 the difference from the theory falls to a third or less, and at 200 it is small | 0.1 % at L/h = 200 | the +0.12 % of the first run had the sign of the mesh, not of the theory |
| LS9b | the bricks of LS9 without Poisson's ratio | 1 % for each arch | a wide strip is stiffer in bending by up to 1/(1 − ν²) because it cannot curl; if that is all, nothing is left without ν |

## Falsifiers

A part that misses its limits on a finer mesh than the one it was judged on. An arch that gives way in the other program at another load than the design was made for.

## Not here

Plasticity at the collapse: the strain is compared with yielding, and the example stays below. Collapse of designs with densities near zero. Buckling out of the plane. Smoothing of the returned outline; a CAD outline. Any claim of a global optimum, and any design data: the strengths of the beam are made up.

## Result

Runs: `docs/olcumler/fd_o04_ilk_kosu.txt`. No limit was changed.

| ID | Measured | Verdict |
|---|---|---|
| LS1 | -1.40, -0.26 and +0.12 % for L/h = 50, 100 and 200; no maximum for the flat arch | met |
| LS1 | a third each time: from 100 to 200 only a half, and the sign changes | **missed** |
| LS2 | given deviation at most 4.1e-10, worst deviation at most 1.4e-6; one factor for all widths 1.5e-12 | met |
| LS3 | 72.00 to both sides; lopsided 72.33 to one and 71.44 to the other; the change of the side is named | met |
| LS4 | grid and mesh 5.6e-16, bar 1.6e-12, derivatives at most 1.3e-9 | met |
| LS5 | beam: the first part has 1.48 times the stress and 1.55 times the damage index that are allowed; after one correction stress 1.001 (last halving 0.020), damage index 0.1779 for 0.1778, buckling factor 4.2 for 3, compliance 97.6 for 110, at 39.7 % of the space | met |
| LS5 | strip: 3.534, 3.715, 3.761, 3.778; 2.3 % above Heywood's fit; one more halving adds 0.39 %, the last one had added 0.46 % | met |
| LS6 | the stiffest beam of that volume: 1.18 times the stress and 1.23 times the damage index | met |
| LS7 | half the cells: at most 0.2 % in the collapse load | met |
| LS7 | one width 16.56 g; by linear buckling 7.57 g, gives way at 38.6 N instead of 100 N, 19.6 g when widened until it holds; by collapse 14.91 g; the arches that hold strain by at most 0.35 %, the material yields at 0.354 % (the one by linear buckling reaches 0.39 %) | met |
| LS8 | load 5 and 10 mm beside the middle: 94.0 and 90.4 N for the arch of one place, 103.0 and 100.0 N for the one of two, which has 16.33 g; leaning by 5 degrees 108.4 N | met |
| LS9 | bricks of CalculiX: +3.4 % (one width), +1.6 %, +2.1 % | **missed** by the arch of one width |
| LS10 | step 17 iterations, optimality 38, count 3; the masses of the first two differ by 0.001 % | met |
| LS11 | two rounds; nothing holds; as said | met |
| LS1b | -1.44, -0.35 and -0.06 % | met (later) |
| LS9b | without Poisson's ratio -0.05, -0.10 and -0.04 % | met (later) |

**What the missed ones say.** LS1: the last step of the comparison was as small as the error of the mesh; with twice as many cells the sign is that of the theory. LS9: the arch is calculated in plane stress. A real width cannot curl freely when it bends, which makes it stiffer; without Poisson's ratio both agree to 0.1 %. The difference is on the safe side for these arches.

**Falsifiers.** None spoke. The beam holds its limits on a mesh finer than the last one it was judged on; the arches give way in the other program where the design was made for, but for the width.

**Faults of the tests**, corrected before the numbers above: a domain made by a function that does not exist, a load at a boundary shared by two cells, a view of a result that cannot be replaced.

**What LS5 says about the densities.** They held every limit, and the part made of them did not: 48 % too much stress. A verdict on densities is no verdict on a part.

**State of O04.** The criteria of the plan are met: the returned design holds its limits with an estimate of the error, the reasons why a run ended are told apart, changes of the branch are named, wrong derivatives are found. NOT VERIFIED: any measured strength, life or collapse of a designed part.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_limit_states_of_a_design.py::test_ls1_a_third_each_time` | check corrected | `test_limit_states_of_a_design.py::test_ls1b_on_twice_as_many_cells` |
| `test_limit_states_of_a_design.py::test_ls9_with_their_real_widths_in_calculix[one]` | finding | `test_limit_states_of_a_design.py::test_ls9_with_their_real_widths_in_calculix[one-0.0-0.05]`<br>`test_limit_states_of_a_design.py::test_ls9b_it_is_the_width[one]` |
<!-- /vv_kapanan -->
