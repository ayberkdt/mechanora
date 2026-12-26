# Analysis of a part: what there is, what it was checked against, what is missing

Status of 26 December 2026. Before, the library could analyse regular grids and meshes that somebody else had made; there was no way from a part, held here and loaded there, to a stress. Now there is one, from one file: `python -m toporlogy analyse FILE` ([examples and all keys](../../examples/analysis/README.md)).

| Step | Module | Slice |
|---|---|---|
| Drawings: lines, arcs, ellipses, splines, holes, regions | `core/drawing.py`, `core/curves.py` | [GA2](prereg/GA2_planar_mesher.md), [GA8](prereg/GA8_curves.md) |
| Triangles and quadrilaterals inside a drawing | `fem/mesh/planar.py` | [GA2](prereg/GA2_planar_mesher.md) |
| Solids: pushed up, turned, joined and cut from shapes | `fem/mesh/solid.py`, `stuffing.py`, `creases.py`, `solids.py` | [GA3](prereg/GA3_solid_meshes.md), [GA12](prereg/GA12_shapes_in_files.md) |
| Meshes of other programs: gmsh, Abaqus, CalculiX (for VTK: written only) | `fem/mesh/files.py` | [GA1](prereg/GA1_mesh_files.md) |
| Supports, connections, loads, reference points, bolts | `fem/mesh/model.py`, `mortar.py` | [GA4](prereg/GA4_boundary_conditions.md), [GA13](prereg/GA13_found_by_use.md) |
| Steady heat, and its temperatures as a load | `fem/mesh/heat_model.py` | [GA9](prereg/GA9_heat_and_fields.md) |
| Smooth stresses, estimated error, refinement | `fem/mesh/recovery.py` | [GA5](prereg/GA5_error_and_adaptivity.md) |
| Large systems | `solvers/amg.py`, `fem/mesh/iterative.py` | [GA6](prereg/GA6_multigrid.md) |
| File, command, page | `configuration/analysis.py`, `configuration/values.py`, `execution/analyse.py` | [GA7](prereg/GA7_analysis_file.md), [GA14](prereg/GA14_wrong_files.md) |
| Evidence: claims for YKN, theories, what a calculation rests on | `configuration/ykn_contracts.py`, `science/` | [GA11](prereg/GA11_ykn.md) |

## Checked against

| Against | What | Difference |
|---|---|---|
| CalculiX 2.21, same mesh | displacements and reactions with supports, a tie, weight, pressure, temperature; temperatures; frequencies | to the digits of its files; 7e-4 for rotation, 9e-4 for convection, 2e-3 for frequencies, where it integrates more coarsely |
| NAFEMS LE1, LE10, LE11, T4, FV32 ([GA10](prereg/GA10_benchmarks.md)) | stresses, temperature, frequencies from files of the examples | 0.05, 1.8, 0.4, 0.01 and at most 0.1 % of converged values |
| NGSolve, cells of order 5 to 10 | the converged values above | — |
| Closed solutions | thick pipe (cold, hot, turning), elliptic holes, thick sphere, beams, Kirsch | see the slices |
| One mesh instead of two | bond over part of a face | below 1 % in energy |

## What went wrong on the way

Kept here because each of these had passed the checks that came before it.

* Stuffing without edges missed 27 % of the pressed area of a thick sphere; the displacement was 45 % wrong (GA3).
* A tie of nodes disturbs a constant stress by 15 to 24 %, however fine the mesh is (GA4). The tie in the mean that replaced it held some nodes to the ground when the bond covers a facet by less than 5 %: a joint came out twenty times too stiff (GA13).
* The error estimate of thin parts with one layer of cells was 4 to 10 times too large (GA7).
* The same drawing had another mesh in metres than in millimetres, first for straight sides (GA7), then again for curves (GA13).
* The rule for four-node faces in a tie was not exact (GA13).
* One file in ten with a single mistake in it ended in an exception from somewhere inside, a missing support among them; a limit on the largest tension failed under pure compression (GA14).

## Limits

* Linear elasticity, small displacements, loads that keep their direction and do not change in time. No contact (between faces that touch, use a tie or `fem.mesh.contact` from Python), yielding, buckling or fatigue in this path.
* The estimated error is an estimate and no bound; at a point the error can be larger than in energy. At sharp inner corners, ends of supports and point loads the stress has no finite value; the refinement says so when it sees it.
* Free solids have cells of one size. A wall thinner than a cell gets holes, and a mesh that has lost a tenth of the volume is refused. Next to drawn edges flat cells can remain; they are counted in the remarks.
* The edge of a bond that ends inside cells is known to one facet. Gaps are bridged without moving nodes, which resists rotation in proportion to the gap.
* Regions inside a drawing must not touch its outline or each other.
* Nothing was compared with a measured part.

## Next

Contact in the file; regions that share sides with the outline; graded tetrahedra; axisymmetric cells; yielding with a load history; the error of a chosen result (`goal_error` exists in Python) in the page.
