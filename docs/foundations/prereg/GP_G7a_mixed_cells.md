# GP_G7a: tetrahedra, prisms, pyramids and bricks in one mesh

Geometry programme, task G7.1. Branch `geometry/program`. Code: `toporlogy.fem.mesh.blocks`.

## Need

`Mesh` holds one element type and refuses mixed ones. Bricks through a thin wall and tetrahedra in a lug need pyramids between them; layers on a free surface need prisms. Other programs write such meshes.

## Method

Blocks of cells over common nodes, each block with its own element; the stiffness is the sum. Functions of prisms and bricks are products, those of pyramids the space of Bergot, Cohen and Duruflé (five functions for the first degree, fourteen for the second). `transition` turns chosen bricks into tetrahedra with pyramids at the faces to the others.

## Sources

Bergot, Cohen, Duruflé 2010: from memory, not read. Node orders of gmsh from its manual.

## Known before this commit

Nothing was run.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| MC1 | functions of all eight cells: 1 at their own node, 0 at the others, sum 1, gradients against differences; polynomials of the degree of the cell on affine cells; on the faces the functions of the face alone | 1e-12; 1e-6 for the differences | definitions |
| MC2 | the same functions and gradients by gmsh at random places | 1e-12 | another program |
| MC3 | patches on meshes of tetrahedra, pyramids and bricks, and of prisms, with moved nodes: constant strain; for the second degree a linear strain on affine cells | 1e-10 | consistency |
| MC4 | rates of the error of the strain energy norm and of the displacement for a smooth solution: prisms, pyramids and bricks alone, and all together with tetrahedra | within 0.15 of 1 and 2 (first degree), 2 and 3 (second) | rates of the theory |
| MC5 | the same meshes of the first degree solved by NGSolve | 1e-9 of the energy | another program, the same spaces |
| MC6 | laws of a structure, volume, border of `transition` meshes for ten random choices of cells | 1e-12; the border is that of the box | nothing overlaps or is left open |
| MC7 | two materials, traction, weight: closed forms of a bar | 1e-9 | regions and loads |

## Falsifiers

A rate below that of the lowest degree in the mixed mesh. An energy that differs from that of NGSolve.

## What the tests can show

That these cells can be used together for linear elasticity. Not incompressible material, not contact or plasticity, not curved pyramids.

## After the first run

`docs/olcumler/GP_G7a_ilk_kosu.txt`: 31 passed, 1 failed (MC5 for prisms: 3.1e-5 against 1e-9). The cause is the points of integration: on prisms that are not affine the integrals are rational and the two programs use different points of the usual degree. The energies of both come nearer to each other with finer points (from 3e-5 to 5e-14 for twelve more degrees), so MC5 now compares them with eight more degrees on both sides, and what the usual points leave out is printed and held below 2e-4. This is a change of the test, not of its limit.

Added before the second run:

- the elements without nodes in the middle of faces: H20, W15, P13 and the face Q8, in all of MC1 to MC4 and MC7; prisms in the mixed mesh, which had none;

| ID | Check | Limit | Reason |
|---|---|---|---|
| MC8 | the table of what is stored and what is solved against the code; six rigid motions and no more for every solid cell | 1e-9 | storing a cell is not a formulation |
| MC9 | files: `.msh` out and in again with regions, sets of faces, a sheet beside the solid, mirrored cells; gmsh opens them and integrates the same volumes; VTK reads the `.vtu` | bit for bit; 1e-12; 1e-6 for VTK, which cuts cells into tetrahedra | other programs |

## Result

**Second run (`docs/olcumler/GP_G7a_ikinci_kosu.txt`): 51 of 51 passed** (with the older tests of mesh files and `.vtu` files 100). Functions of all twelve elements equal to those of gmsh to 1e-11; patches to 1e-10; energy against NGSolve to 1e-10 for pyramids and below 1e-13 for the others.

Rates of the energy norm and of the displacement on the last pair of meshes: first degree 1.00 and 1.99 to 2.00 (prisms, pyramids, bricks and all four together), second degree 1.99 and 3.00 to 3.02, together 2.09 and 3.12. The points of the usual degree change the energy by 3e-5 to 8e-5 on a mesh of 27 cells whose nodes were moved by a fifth of a cell; `BlockModel(finer=…)` adds points.

**Not shown**: prisms and pyramids near ν = 1/2, in contact, with plasticity; curved pyramids.
