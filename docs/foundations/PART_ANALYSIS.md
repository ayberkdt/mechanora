# Analysis of a part: what there is, what it was checked against, what is missing

Status of 27 December 2026. Before, the library could analyse regular grids and meshes that somebody else had made; there was no way from a part, held here and loaded there, to a stress. Now there is one, from one file: `python -m toporlogy analyse FILE` ([examples and all keys](../../examples/analysis/README.md)).

| Step | Module | Slice |
|---|---|---|
| Drawings: lines, arcs, ellipses, splines, holes, regions | `core/drawing.py`, `core/curves.py` | [GA2](prereg/GA2_planar_mesher.md), [GA8](prereg/GA8_curves.md) |
| Triangles and quadrilaterals inside a drawing | `fem/mesh/planar.py` | [GA2](prereg/GA2_planar_mesher.md) |
| Solids: pushed up, turned, joined and cut from shapes | `fem/mesh/solid.py`, `stuffing.py`, `creases.py`, `solids.py` | [GA3](prereg/GA3_solid_meshes.md), [GA12](prereg/GA12_shapes_in_files.md) |
| Solids of STEP files; cells whose size changes from place to place, by gmsh | `fem/mesh/cad.py`, `cad_worker.py` | [FD_C05](prereg/FD_C05_cad_meshes.md) |
| Meshes of other programs: gmsh, Abaqus, CalculiX (for VTK: written only) | `fem/mesh/files.py` | [GA1](prereg/GA1_mesh_files.md) |
| Supports, connections, loads, reference points, bolts | `fem/mesh/model.py`, `mortar.py` | [GA4](prereg/GA4_boundary_conditions.md), [GA13](prereg/GA13_found_by_use.md) |
| Heat, steady and in time, k(T) and c(T), and its temperatures as a load | `fem/mesh/heat_model.py`, `nonlinear_heat.py` | [GA9](prereg/GA9_heat_and_fields.md), [FD_H01](prereg/FD_H01_heat.md) |
| Expansion, stiffness and yield stress at the temperature of the place | `configuration/analysis.py`, `fem/mesh/model.py` | [FD_H02](prereg/FD_H02_thermal_stress.md) |
| Smooth stresses, estimated error, refinement | `fem/mesh/recovery.py` | [GA5](prereg/GA5_error_and_adaptivity.md) |
| Laws, courses of loads, large displacements | `fem/mesh/history.py`, `part_history.py` | [FD_T02](prereg/FD_T02_nonlinear_parts.md), [FD_S04](prereg/FD_S04_limit_loads.md) |
| Rubber and other parts that hardly change their volume | `fem/mesh/kernels.py`, `mesh.py` (T7, T11), `history.py` | [FD_M03](prereg/FD_M03_rubber.md) |
| Buckling, frequencies under load | `fem/mesh/stability.py` | [FD_T05](prereg/FD_T05_stability.md) |
| Parts that are not as drawn; beyond the limit load | `fem/mesh/stability.py`, `part_history.py` | [FD_T06](prereg/FD_T06_crooked_parts.md), [FD_S04](prereg/FD_S04_beyond.md) |
| Bodies of revolution | `fem/mesh/problem.py`, `kernels.py` | [FD_C03](prereg/FD_C03_revolution.md) |
| Stresses along a line, forces in a cut | `fem/mesh/sections.py` | [FD_T01](prereg/FD_T01_linear_parts.md) |
| Materials of the catalogue with their sources | `configuration/analysis.py`, `core/material_data.py` | [FD_M06](prereg/FD_M06_records.md) |
| Indices of failure; sharp corners and means over a distance | `execution/analyse.py`, `fem/mesh/notches.py` | [FD_F01](prereg/FD_F01_failure_limits.md), [FD_F02](prereg/FD_F02_notches.md) |
| How long a part lasts under loads that come again | `configuration/fatigue_section.py`, `fem/mesh/life.py`, `execution/part_fatigue.py`, `core/fatigue.py` | [FD_F03](prereg/FD_F03_life.md) |
| What a results file says of itself | `execution/analyse.py` | [FD_C08](prereg/FD_C08_results.md) |
| Large systems | `solvers/amg.py`, `fem/mesh/iterative.py`, `fem/mesh/matrix_free.py` | [GA6](prereg/GA6_multigrid.md), [FD_S03](prereg/FD_S03_matrix_free.md) |
| File, command, page | `configuration/analysis.py`, `configuration/values.py`, `execution/analyse.py` | [GA7](prereg/GA7_analysis_file.md), [GA14](prereg/GA14_wrong_files.md) |
| Evidence: claims for YKN, theories, what a calculation rests on | `configuration/ykn_contracts.py`, `science/` | [GA11](prereg/GA11_ykn.md) |

## Checked against

| Against | What | Difference |
|---|---|---|
| CalculiX 2.21, same mesh | displacements and reactions with supports, a tie, weight, pressure, temperature; temperatures; frequencies | to the digits of its files; 7e-4 for rotation, 9e-4 for convection, 2e-3 for frequencies, where it integrates more coarsely |
| NAFEMS LE1, LE10, LE11, T4, FV32 ([GA10](prereg/GA10_benchmarks.md)) | stresses, temperature, frequencies from files of the examples | 0.05, 1.8, 0.4, 0.01 and at most 0.1 % of converged values |
| NGSolve, cells of order 5 to 10 | the converged values above | — |
| NGSolve, the same cells | forces of a pad of rubber pressed by 20 % and sheared by 30 %, H8 and T11 | 2e-14 |
| NGSolve, own mesh | Cook's membrane of rubber, κ/μ = 2 and 5000 | at most 0.7 % |
| Closed solutions | thick pipe (cold, hot, turning), elliptic holes, thick sphere, beams, Kirsch | see the slices |
| One mesh instead of two | bond over part of a face | below 1 % in energy |
| rainflow 3.3.0, fatpack 1.3.0 | counts of cycles, damage of a record | none; 2e-13 |

## What went wrong on the way

Kept here because each of these had passed the checks that came before it.

* Stuffing without edges missed 27 % of the pressed area of a thick sphere; the displacement was 45 % wrong (GA3).
* A tie of nodes disturbs a constant stress by 15 to 24 %, however fine the mesh is (GA4). The tie in the mean that replaced it held some nodes to the ground when the bond covers a facet by less than 5 %: a joint came out twenty times too stiff (GA13).
* The error estimate of thin parts with one layer of cells was 4 to 10 times too large (GA7).
* The same drawing had another mesh in metres than in millimetres, first for straight sides (GA7), then again for curves (GA13).
* The rule for four-node faces in a tie was not exact (GA13).
* One file in ten with a single mistake in it ended in an exception from somewhere inside, a missing support among them; a limit on the largest tension failed under pure compression (GA14).

* A heated part in plane strain had its stress across the plane without the part that the heat makes; von Mises came out too small (FD_T01).
* Newton accepted a step with 4 to 100 % of the load out of balance once the displacements were huge, "at the rounding level"; and most cells knew no limit load for a metal, because they hold their volume at too many points (FD_S04). Both let a part carry more than it does.
* Cells that hold their volume at every point can hardly deform when the material keeps its volume. With ν = 0.4999 linear cells missed about 70 % of the displacement of Cook's membrane, and the page estimated 16 to 18 % for triangles and tetrahedra; a thin bonded pad of T6 cells was up to 14 times too stiff (FD_M03). There was a warning from ν = 0.49 on, and nothing that a file could do about it.
* Whether a tetrahedron is curved was decided by comparing a length with a volume: a part drawn in metres was worked out with 18 points in every cell instead of 4, with the same result and four times the work (FD_S03).
* A support that prescribes cos(π/2) contradicted one that prescribes 0 (FD_M03).
* Buckling under a load that grows beside one that is held took the stresses of the part without the held one, up to 1.6 % beside CalculiX (FD_T05, found before it was merged).

## Limits

* Contact of elastic parts that slide by less than a cell ([FD_T03](prereg/FD_T03_contact.md)); not with a `history`, vibration or buckling. No motion in time. Lives are those of elastic stresses and of a curve that the file brings; none comes with the library, and a part that yields has none. A stiffness that depends on temperature is that of one state in one analysis, and not for histories. Large displacements not for bodies of revolution, bolts, faces that move as a whole, and heat.
* A path beyond the limit load shows equilibria. A part under a dead load jumps there, and where two paths part a real one takes the other; that is named, not followed.
* The estimated error is an estimate and no bound; at a point the error can be larger than in energy. At sharp inner corners, ends of supports and point loads the stress has no finite value; sharp corners between free faces are found and named, the others only by the refinement.
* Near ν = 0.5 the cells T3 and T4 stay as stiff as they are; the page names them. Rubber in a body of revolution only at small strains.
* Without gmsh free solids have cells of one size. A wall thinner than a cell gets holes, and a mesh that has lost a tenth of the volume is refused. Next to drawn edges flat cells can remain; they are counted in the remarks.
* The edge of a bond that ends inside cells is known to one facet. Gaps are bridged without moving nodes, which resists rotation in proportion to the gap.
* Regions inside a drawing must not touch its outline or each other.
* Nothing was compared with a measured part.

## Next

Contact in the file; regions that share sides with the outline; the error of a chosen result (`goal_error` exists in Python) in the page; a life from the strains of a history. In the order of the plan: [open tasks](../foundation_plan/AUDIT.md).
