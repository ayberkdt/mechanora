# FD_O02: shape and section sizes as a design

Plan item O02 (size, shape and multi-material design). Branch `foundation/g5`. Written with the code and the tests, before the first run of the tests.

## Need

Densities, fibre angles, ply thicknesses and phases could be designed. The outline of a part could not, and neither could the width, height or wall of the section of a beam: the two things that most parts are designed by.

## What was there

`Frame` with sections and an exact member stiffness (`FD_C03_frames.md`); `ElasticProblem` on any mesh; the mesh quality measures; `VariableDomain` and `VariableRange`, by which the laminate design puts a list of numbers into a `Study`. Several materials in one design: `multiphase_simp`, `tensor_phases` with their tests (`test_multi_material.py`), bounds of the interpolation (`simp_admissible_penal`); nothing of this is changed here.

## Method

**Shape** (`optimization/shape.py`). Nodes X(p) = X₀ + Σ pᵢVᵢ; `motion_field` takes the inside along like an elastic body whose small cells are stiff. The weak form and the work of a pressure on a moving face are written as functions of the nodes in torch; autograd gives their derivatives, which are exact for the discrete problem. The solution comes from `ElasticProblem` on the moved mesh. A design with folded or flat cells raises `BadShape`; GCMMA takes a shorter step then.

**Sizes** (`optimization/sizing.py`). Rectangle, tube, rod and box: their section values in torch, held against `Section`. `Frame.resize` and `Frame.change_of_members`: the member matrices are linear in compliance and mass but for one inverse. Responses: mass, stress at the corners along the members, lowest frequencies; compliance and displacement as elsewhere. Loads along members and own weight are differentiated too.

## Sources

The derivative of the energy by the nodes at fixed displacements is the discrete form of Eshelby's tensor (textbook; derived in the module notes). The hole of constant hoop stress is an ellipse with a/b = σx/σy for stresses of one sign (Cherepanov 1974, Banichuk 1977; **not read**; in the test it follows from Inglis's formula for the ellipse). K. Svanberg 1987, the cantilever of five hollow squares, published optimum 1.340 (from memory; the closed form is derived in the test). Lamé's cylinder is a textbook formula.

## Known before this commit

`test_frame.py` passes after the two additions to `Frame` (53 passed, 4 known misses). Nothing of the new modules was run.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| SZ1 | section values in torch against `Section` for 20 random sizes of every family | 1e-13 | the same formulas |
| SZ2 | change of the member matrices and loads against Ridders' differences: plane and space, bars, with and without shear, load along a member, weight, temperature | 1e-7 | |
| SZ3 | a frame in space with a bar, weight and three groups: mass, compliance, displacement, stress, frequency | 1e-6; the frequency 1e-5 | the plan |
| SZ4 | Svanberg's cantilever | objective and sizes 1e-4 of the closed form; 1.340 to three digits | `kkt_tol` 1e-5 |
| SZ5 | stepped cantilever, every step at its stress limit: heights √(6M/(bσ)) | 1e-3 | statically determinate |
| SZ6 | least mass for a frequency, three steps, against SciPy's SLSQP with differences | 1e-4 | |
| SZ7 | wrong groups, sizes and frames | named errors | |
| SH1 | energy and pressure work in torch against the assembled matrix and load, eight elements, curved cells | 1e-11 | the same integrals |
| SH2 | compliance, displacement, volume and stress of moving meshes in 2-D and 3-D, pressure on a moving curved face | 1e-6 | the plan |
| SH3 | fields that move the whole part, or enlarge it: derivative of the compliance under given forces | 1e-9 of the compliance | in the plane the stiffness has no length |
| SH4 | hole in a plate under 2 : 1, from a circle, least compliance for the same area of the hole, plate 20 radii wide | a/b = 2 within 3 %; hoop stress even within 4 %; compliance not above that of the exact ellipse by more than 1e-4 | the plate is finite: about (r/w)², 1 %; six cosines |
| SH5 | cylinder under inner pressure: thinnest wall for a stress limit, outer radius moving, then inner radius with its pressure moving | 1e-3 of Lamé's solution at the same points | |
| SH6 | a range so wide that cells fold | `BadShape`; GCMMA ends with a valid mesh and counts the refused designs | |
| SH7 | the outline of SH4 meshed anew and calculated by `ElasticModel` | compliance 1e-3, largest hoop stress 3 % | the numbers must not belong to the mesh of the design |

## Falsifiers

A derivative by the nodes that changes with the numbering of a facet. A hole whose compliance is lower than that of the exact ellipse of the same area by more than the finite plate explains.

## Not here

Frames from a file, shapes from a file: Python only. Thermal loads and body forces on moving shapes. Choice from a list of profiles. Buckling. No statement about the safety of a real part.
