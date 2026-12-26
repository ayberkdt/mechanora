# GA2 — meshes of plane parts drawn with lines and arcs (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `fem/mesh/planar.py`. Tests: `tests/toporlogy/test_planar_mesher.py`.

## Need

`rectangle` and `box` are the only generators. A plate with a hole, a fillet or a lug cannot be meshed without gmsh, and the stress at a curved edge is the usual question. The adaptive analysis (GA5) needs a mesher that takes a size field.

## Method

A drawing of lines and arcs with named sides, holes, inner boundaries between materials and named points; a size field that is the lower envelope of cones; Delaunay refinement after Ruppert in rounds of independent points on Qhull's triangulation; smoothing by weighted patch centres between two refinements; midside nodes on the arcs; quadrilaterals by cutting each triangle in three.

**Considered and not used:** gmsh and Triangle as dependencies (gmsh is optional today and stays so; Triangle's licence forbids commercial use); advancing front (no guarantee); structured blocks (every drawing would need its own); recombination of triangle pairs into quadrilaterals (leaves triangles over, and the library takes one cell type per mesh).

**Limits:** the proof of termination holds to 20.7° and corners of 60°; the default of 28° is an experience. A drawing whose refinement does not end is refused. Cutting triangles in three gives quadrilaterals with poorer angles than a mapped mesh.

## Known before this commit

Six drawings were meshed and looked at while the module was written (plate with bore, L with fillet, sharp corner of 10°, two materials, 3 × 1 with 0.01, a hook): smallest angles 28 to 34°, 35 000 nodes in 4 s. A first version took the sagitta of an arc for a wall thickness and meshed a disc with 22 000 instead of 280 nodes; it was corrected before any test. **Not run before this commit:** every test below; no field has been solved on any of these meshes.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| PM1 | areas and side lengths of T3 (polygons) and of T6 and Q9 (arcs): exact, and the order in the arc angle | 1e-12; order 4 ± 0.3 (T6), 2 ± 0.2 (T3) | three nodes on an arc: the error of the area goes with the fourth power |
| PM2 | 150 random drawings (star-shaped polygons with corners from 12°, rounded corners, holes, inner regions): every edge has one or two cells, edges with one cell are exactly the named sides, no angle below 28° except at corners sharper than 60°, every cell in its region, area | exact; 28°; 1e-12 | the promise of the module |
| PM3 | sizes: no edge longer than 1.7 h, `near` reached within a factor 0.5 to 1.1 at its side, growth, wall layers, arc angle | as given | a triangle of circumradius 0.95 h has edges up to 1.65 h |
| PM4 | two materials, named points, node sets of curved sides on the arc | exact; 1e-14 | — |
| PM5 | thick cylinder under pressure on a quarter of a ring against Lamé: orders of the energy error for T3, T6, Q4, Q9; **control:** T6 with straight sides loses half an order | 1, 2, 1, 2 (±0.15); control below 1.7 | approximation theory; the straight side is wrong by h² and its load too |
| PM6 | the same drawing meshed by Triangle and by gmsh, number of cells and angles; a comparison in the record, no test | — | other programs, no licence question for a table |
| PM7 | refusals: crossing and touching boundaries, hole outside, radius that does not fit, open path, unknown name, size that asks for too many points, a path that does not close | — | — |
| PM8 | reproducible: two runs give the same mesh bit for bit; a moved, turned and scaled drawing gives a mesh of the same quality | exact; 28° | no random numbers |
