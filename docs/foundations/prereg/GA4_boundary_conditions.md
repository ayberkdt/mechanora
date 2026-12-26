# GA4 — supports, connections and loads on general meshes (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `fem/mesh/model.py`. Tests: `tests/toporlogy/test_mesh_model.py`.

## Need

`ElasticProblem` takes prescribed displacements of nodes and nothing else; its `constrain` always raises. On a general mesh there is no oblique guide, no elastic foundation, no load or mass at a distance, no moment on a face, no tie of meshes that do not fit, no sector of a ring, no bolt force, no thermal strain, no reaction per support. All of these exist on the regular grid or not at all.

## Method

A model that collects materials per region, equations C u = d, springs, reference points and loads per case, eliminates the equations with the existing sparse elimination, and reads every support's reaction from the multipliers. Total forces and moments on a face become the traction a + b × (x − c) with that resultant; for a reference point that follows the mean motion of a face this is the same operator transposed. Ties bind nodes to the interpolation of the other face. A bolt is cut, and its two halves are pulled together by one more unknown.

**Considered and not used:** penalty stiffnesses (a number to choose, and a worse condition); mortar ties (pass every patch test, but need the intersection of facets in space; the disturbance of the simple tie is measured below instead); contact between general faces (the repository has it for fitting faces).

**Limits:** small displacements and rotations; ties disturb the stress in a layer of one cell under loads that cross them; a held reference point with mean motion couples all nodes of its face (dense rows).

## Known before this commit

The module was imported and type-checked. **Not run before this commit:** every test below; no model has been solved.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| BC1 | bar under force, moment (bending) and torque on its end faces, held so that it can deform freely: displacement and stress of the exact solutions; T6, Q9, T10, H8 (tension only) | 1e-9; round shaft T10: 0.5 % | the loads are the exact end tractions of these solutions, quadratic cells hold them; the shaft is a polygon of parabolas |
| BC2 | the bar turned in space on rollers of oblique faces against the bar along the axes; a sector of a thick ring on rollers against the ring | 1e-10; same mesh, 1e-9 | same equations |
| BC3 | block on an elastic foundation, straight and turned: settlement p/k and sliding t/k_t | 1e-10 | uniform solution |
| BC4 | reference point, rigid: the face moves as a rigid body, the work of the load is twice the energy; mean motion: same displacements as the total force and moment, motion of the point = area mean; held point: reaction = load | 1e-10 | identities |
| BC5 | tie of two meshes that do not fit: prescribed linear field; bar in tension: displacement of the end, largest disturbance of the stress in the cells at the tie and away from it, two finenesses | 1e-10; end 1 %; away from the tie below 2 % | consistent only for prescribed fields, see the limits |
| BC6 | rotating disc with holes: a sector with cyclic faces against the full ring, fitting and not fitting meshes | 1e-9; 1 % | same equations; interpolation |
| BC7 | bolt: rod between fixed ends, tightened by a force and by a length | 1e-10 | F = E A δ / L |
| BC8 | bearing, hydrostatic, weight, centrifugal, temperature: resultants in closed form, free expansion without stress, restrained bar −E α ΔT, thermostat strip against Timoshenko 1925 | 1e-10; strip 1 % | — |
| BC9 | reactions: overhanging beam against statics, a corner node of two supports, balance of every model of this file | 1e-10 | — |
| BC10 | natural frequencies: rod in tension with and without a mass at its end; free body has six zeros; cantilever against Euler–Bernoulli | 0.1 %; 1 % | slender, quadratic cells |
| BC11 | the same T10 body in CalculiX under weight, rotation, temperature and pressure: displacements and reactions, run where `ccx` is installed; **otherwise NOT VERIFIED** | 1e-5; 1e-5 | seven printed digits, same element |
| BC12 | refusals, and what the message says about a body that can still move | — | — |
