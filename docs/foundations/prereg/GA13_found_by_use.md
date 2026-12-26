# GA13 — what the examples and changed formulas found (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `fem/mesh/mortar.py`, `fem/mesh/model.py` (`tie`, `ModelSolution.stress`, `warnings`), `fem/mesh/planar.py` (`_walls`), `fem/mesh/recovery.py`, `fem/mesh/findings.py`. Tests: `tests/toporlogy/test_found_by_use.py`.

## Need

Six example files were written and run, and YKN changed the formulas of ten functions one at a time and ran the tests on each changed copy. Both found gaps that the checks of GA2 to GA9 had left open.

1. **The tie of two faces was wrong when the master ends inside facets of the slave.** Example: a tab bonded to the end of a plate. The displacement at the load was 0.033 mm; with the same joint as one mesh it is 0.70 mm. The weights of slave nodes on facets that are covered by less than 5 % did not add up to one, because I had added a small matrix to make the equations solvable: such a node was held to the ground. The tests of GA4 had faces that lie on each other as a whole, and one partial cover in the plane that does not reach 5 %.
2. A side that meets another at a sharp angle was taken for a thin wall, and the mesh became very fine at the corner (cells of 0.3 instead of 3 at an angle of 65°). In a turned body they became flat tetrahedra.
3. What a model remarked about itself (`notes`: nodes without a partner, bridged gaps) never reached the results or the page.
4. Changed formulas that no test noticed: the thickness in the heat through a film and in both error norms, the thermal strain in the spread of the stress at a node, a film coefficient of zero.

## Method

* **Ties.** The dual functions of a partly covered facet continue the motion of the covered part. That is kept as long as ∫|ψ|/∫ψ is at most 2.5 times its value for a covered facet; nodes that only belong to other facets are held one by one at the nearest point of the master, and are free beside it. For a point within the tolerance beside the master the shape functions are continued, so that every rigid motion of the pair stays possible. A bond that is mostly held node by node gives a warning. *Considered:* cutting the multiplier functions at the edge (Popp and others, for contact) keeps the mean equations there; it needs a second set of functions for each cut facet, and at the edge of a bond the stress is singular anyway.
* **Walls:** two sides are a wall only if they face each other within 45°.
* `Finding`s of the levels note and warning carry the remarks of the model.
* The stresses for the error estimate come from gradients instead of strain matrices, with one geometry: 6.6 s → 1.7 s for 25 700 T10.

## Known before this commit

The lap joint below was used to find and to repair the defect; its energies are known (one mesh 8.51 and 8.60, tied 8.52 to 8.62 instead of 0.21 to 8.55 before). `test_mesh_model.py` passes. The identity for the energy norm was tried on three meshes. **Not run before this commit:** the test file, among it the random pairs of FU1.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| FU1 | 200 random pairs of faces that overlap partly (lines and faces; T3, T6, Q4, L2, L3; shifted, turned in their plane): weights add up to one; linear fields; size of the weights | 1e-12; 1e-10 of the size; 10 | rigid motions; the limit 2.5 on the functions |
| FU2 | lap joint, tied both ways, three meshes, against the same joint as one mesh: energy; force and moment balance | 2 %; 1e-9 | the edge of the bond is known to a facet: 20 mm long, cells of 2 to 5 mm |
| FU3 | master smaller than the facets of the slave: refused with a hint; mostly node by node: a warning in the results of an analysis; notes in the results | exact | — |
| FU4 | wedges of 30, 50, 65 and 80°, and a thin wall between them: smallest cell; layers through the wall | not below a fifth of the size for 50° and more; two layers | the rule of 45° |
| FU5 | energy norm² = twice the strain energy (thickness 0.3, T6, T10, two materials) and = heat times temperature difference (thickness 0.1) | 1e-9 | identities |
| FU6 | heat through films with thickness; spread of the stress is zero for free thermal expansion with a linear temperature; film coefficient zero refused | 1e-9 | balance; free expansion |
| FU7 | the stresses from gradients against those from strain matrices, two materials, with temperature | 1e-12 | the same numbers |
