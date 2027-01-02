# Time and memory

Records: [GP_G15a](../foundations/prereg/GP_G15a_times.md), [GP_G15b](../foundations/prereg/GP_G15b_faster.md); the solver by size: `docs/foundation_plan` (S06). Data: [times_before.json](times_before.json), [times_after.json](times_after.json), [same_answers.json](same_answers.json), [times_together.json](times_together.json), [times_rebuilding.json](times_rebuilding.json).

```
python -m toporlogy times part.step                                                   # where the time goes for one file
python examples/geometry_program/times_of_parts.py LIBRARY OUT.json --parts 24 --cells 6000
```

20 parts of the FreeCAD library with 3 to 720 faces, about 6000 tetrahedra asked for, 17964 to 75231 unknowns, every part in a process of its own, one thread, nothing else on the machine: a cloud machine with 2 cores, Python 3.13.18, NumPy 2.5.3, SciPy 1.17.1. *Before* is the state `0fa92c7` of this library, *now* is `9890b83`; every stage gives the same numbers in both (findings, features, walls, cells, unknowns, stresses).

| Stage | Before (s) | Now (s) | Share now | Grows with | Exponent | Scatter (decades) |
|:---|---:|---:|---:|:---|---:|---:|
| read | 26.0 | 22.9 | 4 % | faces of the file | 0.22 | 0.22 |
| examine | 2.5 | 2.5 | 0 % | faces | 0.42 | 0.50 |
| contacts | 157.7 | 148.8 | 28 % | faces of the file | 1.57 | 0.72 |
| triangles | 2.0 | 1.7 | 0 % | faces | 0.40 | 0.68 |
| repair | 7.3 | 7.1 | 1 % | faces | 0.63 | 0.54 |
| features | 9.0 | 8.5 | 2 % | faces | 1.28 | 0.30 |
| walls | 35.1 | 31.4 | 6 % | faces | 1.39 | 0.27 |
| narrow places | 2.7 | 2.4 | 0 % | faces | 0.54 | 0.65 |
| simplify | 4.0 | 3.6 | 1 % | faces | too few times | |
| mesh | 30.9 | 13.9 | 3 % | faces | 0.28 | 0.13 |
| mesh report | 118.9 | 115.3 | 21 % | unknowns | 1.00 | 0.25 |
| assemble | 3.9 | 3.7 | 1 % | unknowns | 0.95 | 0.07 |
| solve | 18.3 | 18.2 | 3 % | unknowns | 0.98 | 0.12 |
| stresses | 9.4 | 9.5 | 2 % | unknowns | 1.02 | 0.06 |
| second mesh | 11.4 | 5.8 | 1 % | unknowns | 1.06 | 0.07 |
| carry a field | 1114.6 | 132.9 | 25 % | unknowns | 1.67 | 0.33 |
| store | 8.7 | 8.8 | 2 % | unknowns | 0.14 | 0.04 |
| **all** | **1562.3** | **537.0** | | | | |

The largest memory of a part was 2.6 GB before and is 2.3 GB now. Parts that did not come to their end within 300 s are not in the table. Before: `Concrete block 14x39x19.step` (22 faces), limit of 300 s; `Lac-Can-400ml-cap.step` (7 faces), limit of 300 s; `LinearSlide-MGN9H.step` (28 faces), limit of 300 s; `Sprocket ISO606 simplex 6x2,8 z17.step` (126 faces), limit of 300 s.

## The way back, and whole studies

From a finished density to one valid CAD solid (`workflow.rebuild`), each design in a process of its own, one thread, nothing else on the machine ([times_rebuilding.json](times_rebuilding.json)):

| Density | Voxels | Patches | Faces of the solid | Finished density (s) | Solid (s) | Memory (GB) |
|:---|---:|---:|---:|---:|---:|---:|
| cantilever | 571200 | 1506 | 560 | 4 | 16 | 1.3 |
| bridge | 747840 | 1626 | 757 | 5 | 21 | 1.4 |
| bracket | 931392 | 1522 | 945 | 8 | 49 | 1.4 |
| stool | 705600 | 1966 | 860 | 7 | 101 | 1.7 |
| crank | 708032 | 1020 | 477 | 5 | 69 | 1.3 |

Parts made lighter by their dimensions ([GP_G11c](../foundations/prereg/GP_G11c_parts_by_dimensions.md)), from the first drawing to the last, every part drawn, meshed until its stress settles, and judged. Other work ran beside these:

| Part | Dimensions | Unknowns of NGSolve's check | Rounds | Whole study (s) |
|:---|---:|---:|---:|---:|
| hanger, stress of two loads | 6 | 43065 | 10 | 202 |
| bracket, stress and a frequency | 5 | 152007 | 3 | 145 |
| column, stress and buckling | 5 | 51264 | 3 | 143 |
| journal, fatigue | 4 | 55680 | 10 | 369 |
| two solids, stiffness and stress | 4 | 13365 | 10 | 69 |

The stages of whole chains with their times are in [page 18](18_DEMONSTRATORS.md).

## What was made faster

* **Which form a face has** (`cad.fitting`, `cad.adjacency`): distances with derivatives in closed form instead of differences, and one answer for the same face instead of three. 100 spline faces of foreign parts: 21.4 s, then 1.1 s, with the same kinds and radii.
* **Which cell holds a point** (`fem.mesh.locate`): one product for flat cells, a bound that drops most curved ones, Newton's method for the few that are left. Points in the cells of 10 foreign parts: 23.2 s, then 3.2 s, with the same cells and coordinates.
* **Reading a mesh with a set for every face** (`fem.mesh.files`, `fem.mesh.cad`): the facets of all cells were sorted once for every face of the part; now they are sorted once. 10 meshes of foreign parts with 8 to 20 faces: 5.7 s, then 1.4 s, bit for bit the same. A rebuilt part of 945 faces in 59 973 cells: 56.0 s, then 12.8 s, 6.7 s of it in gmsh.
* **Contact**: the matrices of Newton's method are sparse now; 1885 contact conditions took 98.5 s and take 37.6 s, tension equal to 1e-14.
* **Contacts of an assembly** (`cad.contacts`): places are spread over a part once and not for every pair of its faces. A coin of seven bodies and 903 faces: 191 s, then 141 s, both with other work beside them, the same nine candidates. This came out of the table above, which is the state before it.
* **Stresses of several load cases** (`fem.mesh.recovery.recover_stresses`): the polynomials of a patch are fitted for all cases at once.
* **Parts of thin walls**: factors instead of iterations, `solver="direct"` (108 663 unknowns: 19.1 s, then 5.3 s). It is a choice of the caller; `"auto"` takes iterations above 100 000 unknowns, which is right for thick parts and for little memory.

## What the programme asked to look into

| | What there is |
|---|---|
| Parallel work, parts beside each other | 24 parts two at a time, each in a process of its own: 467 s instead of 925 s on two cores, the same numbers. The dense and sparse kernels use the threads they are given; nothing here splits one part over several processes. |
| Spatial index, vectorized queries | trees of points and boxes for near faces, contacts and cells; points on surfaces by arrays |
| Adjacency | faces, edges and wires as numbered tables, built once for a part (`cad.adjacency`) |
| Changes of a drawing, stored meshes, less to calculate again | the digital thread: ten changes of one part take 82 s with the store and 165 s without ([page 15](15_RESULTS_AND_DIGITAL_THREAD.md)) |
| Large files | results are written in blocks and read by parts (`exchange.result_store`), measured in [GP_G13a](../foundations/prereg/GP_G13a_result_store.md) |

What the package costs before it does anything: about 2 s and 600 MB for its imports, most of it for torch.

## What the parts of others brought to light

* An assembly of 26 bodies ended the search for contacts with an error, because one of its faces gets no triangles. It has 91 candidates now (CC7 of [GP_G8a](../foundations/prereg/GP_G8a_candidates.md)).
* Three of the 24 parts, two pin headers and a connector, have no quadratic mesh in either state: the mesh program counts other faces than our kernel does, and `mesh_part` refuses to guess which is which.
* The seconds that the system charges to a process are 0.88 to 0.99 of the clock for 22 parts and 0.82 and 0.84 for the two shortest. 0.85 was asked for (TP5). What the processor does not see is the wait for the disk at the start, 0.6 to 2.2 s for a part of 7 s as for one of two minutes; these seconds are limited now, not their share.

## Limits

One machine with two shared cores, one thread. The exponents are straight lines through twenty parts and scatter; they are no promise for a part of ten thousand faces. No GPU was measured: there is none here.
