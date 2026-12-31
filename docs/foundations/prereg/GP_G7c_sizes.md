# GP_G7c: sizes of cells from the geometry, and layers that are counted

Geometry programme, task G7.2. Branch `geometry/program`. Code: `toporlogy.cad.nearness`, `toporlogy.workflow.meshing` (`size_plan`, `mesh_with_layers`, `layers_through`), `toporlogy.fem.mesh.splitting`.

## Need

`size_plan` gave sizes at holes, roundings, grooves and thin walls. Missing: narrow places (a bridge between two holes, a hole near an edge), walls that are thin here and thick there, and any proof that the asked number of cells lies in a wall: a size is a wish.

## Method

`near_faces` asks the kernel for the smallest distance of two faces. Walls with different thickness get their sizes at the places where rays measured it. After meshing the edges of cells between two faces are counted; where there are too few the edges that go through are cut in the middle, which cuts every cell around them in two and moves nothing.

## Sources

None; the kernel's `BRepExtrema_DistShapeShape` for distances.

## Known before this commit

Trials on four parts (two holes 1.5 mm apart, a hole 1.2 mm from an edge, a tray, two crossing bores): two layers everywhere after 21 to 1472 cuts, least mean ratio 0.26 to 0.33. A first version that made the places finer and meshed again did not come to an end on the tray. Splitting kept the volume of curved meshes to 1e-15 in one trial. One comparison of unknowns with uniform meshes was begun and stopped by the memory of the machine: energies of uniform meshes 1.4 % (3135 unknowns) to 0.08 % (47 856) below the finest.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| SZ1 | distances of planted bridges, slots, gaps between two parts: 60 plates by lot with two holes and a slot, a shaft in a bore | 1e-9 mm; the way through material or empty space right every time | closed forms |
| SZ2 | cutting 30 % of the edges of T3, T6, T4, T10 meshes with bent cells: volume, areas of the sets, a quadratic field, old nodes; the border has the same area and no crack | 1e-12 | nothing else may change |
| SZ3 | two and three layers on six parts, counted by edges, and by 400 straight lines per pair that must cross as many cells | all | the asked number |
| SZ4 | a bridge between holes and a hole near an edge: strain energy and highest stress at the narrow place against a fine solution; unknowns of uniform meshes with the same error over those of the planned one | above 1 for both parts and both quantities; numbers reported | the claim of the task |
| SZ5 | the plan names every narrow place and every rule has a reason; a size below the smallest is said | all | nobody should guess |

## Falsifiers

A line through a wall that crosses fewer cells than were counted. A uniform mesh that is as good with the same number of unknowns.

## What the tests can show

That the number of layers is reached and that sizes from the geometry pay on parts with a narrow place. Not that they are the best sizes: that takes an error estimate (`toporlogy.fem.mesh.goals`).

## After the first run

`docs/olcumler/GP_G7c_ilk_kosu.txt` (all but SZ4, which needs the machine for itself): 17 passed, 1 failed.

- **SZ1**: all distances were right; for one slot of sixty the way through empty space was taken for material. The two nearest points lay at the end of the slot, so that the middle between them is on a surface. The way is now judged by the normal at its ends. Behind this the test hid a wrong expectation of its own: the plane faces of a hub end at the rim of its bore, and are as near to the shaft as the bore is.
- **SZ4** (`GP_G7c_ilk_kosu_SZ4.txt`): one of eight gains is 0.99. In the plate with two holes the narrow bridge hardly matters for the energy, and the planned mesh has the energy error of a uniform one with as many unknowns. **This stays missed** (strict expected failure). All others are above 1, those of the stress in the narrow place 21 to 105.

## Result

**Second run (`docs/olcumler/GP_G7c_ikinci_kosu.txt`): 21 passed, 1 strict expected failure.**

| part, quantity | planned mesh: unknowns, error | uniform meshes need so many times the unknowns |
|---|---|---|
| hole near an edge, energy | 18 711, 1.9e-3 and 63 603, 6.0e-4 | 1.9 and 1.7 |
| hole near an edge, stress in the bridge | the same meshes, 2.6e-2 and 3.9e-3 | 21 and 105 |
| two holes, energy | 18 327, 2.3e-3 and 58 554, 6.0e-4 | 0.99 and 1.02 (**limit missed**) |
| two holes, stress in the bridge | the same meshes, 3.0e-3 and 1.2e-3 | 30 and 30 |

Where the planned mesh is better than the finest uniform one, the gain is read off a straight line in logarithms, that is, extrapolated: all four gains for the stress are estimates of this kind.

**Not shown**: that the sizes are the best ones. For the energy of a part whose narrow places do not matter they are not.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_workflow_sizes.py::test_sz4_fewer_unknowns_for_the_same_error[two holes-energy]` | finding | `test_workflow_sizes.py::test_sz4b_a_narrow_bridge_hardly_matters_for_the_energy` |
<!-- /vv_kapanan -->
