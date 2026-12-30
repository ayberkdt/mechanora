# GP_G17b — A finished CAD part in other hands

## Need

G17 asks for independent reference results of every demonstrator. A comparison on our own mesh cannot see a fault of the mesh or of the CAD file.

## Method

`execution.second_opinion.SecondOpinion`: the part goes out as a STEP file, Netgen reads it and makes a mesh of its own, NGSolve assembles and solves. Faces are found again by their place and size. `as_mesh` returns that mesh with Netgen's own marks on its faces, so that our solvers and CalculiX can work on a mesh that this library did not make.

## Sources

Netgen and NGSolve as programs; closed forms of a bar and a slender beam.

## Known before this commit

**A fault that the first draft of these tests found:** Netgen brings an OpenCASCADE of its own and opens it to all libraries that are loaded later. A script that loaded `ngsolve` before our CAD kernel got parts with a volume but without faces, and no error. The kernel now looks at one box when it is loaded and refuses to work in that order; loaded first, it works beside Netgen, and all numbers here were made in that order.

The first draft of SO4 asked for 1e-6 with round faces, too. That was wrong by reasoning and not only by result: Netgen's `SecondOrder` puts the middle node on the surface, NGSolve's `Curve(2)` fits the side as a whole, so one mesh has two shapes, 2e-5 apart in volume at the size 3. Flat faces keep a sharp limit.

A hanger of 85 mm: compliance 383.17 against 383.09, first frequency 564.5 against 562.9 Hz, buckling 3.905 against 3.890, each on a mesh of its own. A bracket whose Netgen mesh was solved by CalculiX: displacement 0.7 %, frequency 0.2 % beside ours.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| SO1 | bar without lateral strain, pulled: compliance F²L/(EA), stress F/A at 20 places, mass; two materials one behind the other: F²(L₁/E₁ + L₂/E₂)/A; two loads on two faces; a face that is guided along one axis moves along no other; a face that is moved, its force EAδ/L (both added for D4 before it was run) | 1e-9 | the exact answer is in the space |
| SO2 | slender beam 100 × 5 × 5: deflection with shear, first two pairs of frequencies, Euler load of the column that is held at its foot, and with both ends held and pressed by a motion, with the shear of the column (Engesser) | 1 % | a beam is a model; the solid is a little stiffer at its root |
| SO3 | regions whose names are patterns (`a`, `ab`, `.*`, `a\|b`) keep apart; a face that is not in the file, too many materials, cells of another order: refused | exact | |
| SO4 | `as_mesh`, volume, area of every region and compliances of our own solution on it against NGSolve's, no cell turned over: a block with a step and a slot; a plate with a hole and round corners, size 6 and 3 | 1e-8 with flat faces; 1e-3 and 1e-4 with round ones | the same functions on the same cells; the two programs curve the sides in two ways |
| SO5 | `as_mesh` with two solids: the material of each cell, volume of each | 1e-9 | flat faces |
| SO6 | Netgen loaded before our kernel in a process of its own: refused with the reason, or all six faces of a box are there | exact | never a part without faces |

## Falsifiers

A region that moves to another face without an error.

## What the tests can show

The same linear model in another program. Not that the model describes a real part.

## Result

First run `docs/olcumler/GP_G17b_ilk_kosu.txt`, second run after the additions of SO1 `docs/olcumler/GP_G17b_ikinci_kosu.txt`: 5 passed, all limits kept. On the mesh of Netgen our own solution and that of NGSolve have the same compliance to 7e-10 (coarse) and 2e-10 (fine), and the same areas of the round faces to 5.6e-5 and 2.7e-5. Cells that Netgen has folded at a small round corner get straight edges, and `moved` says how many middle nodes that took; that was added with demonstrator D1 and has a test of its own.

## Added later: the two kernels in a run of the whole suite

30 December 2026. The tests had been run file by file. In one process for all of them, as the server runs them, `test_rubber.py` imports NGSolve while it is collected, so that Netgen's OpenCASCADE came first: our kernel would have refused its work in every test of the exact geometry, and the process crashed at its end (exit code 139 where 0 stands now). The server's results cannot be seen from here; this was found by collecting the whole suite. `conftest.py` now loads our kernel before the first import of either program, `test_the_suite_loads_our_kernel_first` holds that, and the ledger's test asks for a clean end of the collection.

The command of the server's job for the exact geometry was run here afterwards as it stands there, all of its tests in one process and without FreeCAD: 439 passed, 34 skipped (FreeCAD), 4 expected failures, 1 failed, in 21.5 minutes with 3.4 GB at most. The failed one (PS7) belonged to a state of `part_study` between two commits and passes since.
