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
| MC4 | rates of the error of the strain energy norm and of the displacement for a smooth solution: prisms, pyramids and bricks alone, and all together with tetrahedra | within 0.15 of 1 and 2 (first degree), 2 and 3 (second) | theory |
| MC5 | the same meshes of the first degree solved by NGSolve | 1e-9 of the energy | another program, the same spaces |
| MC6 | laws of a structure, volume, border of `transition` meshes for ten random choices of cells | 1e-12; the border is that of the box | nothing overlaps or is left open |
| MC7 | two materials, traction, weight: closed forms of a bar | 1e-9 | regions and loads |

## Falsifiers

A rate below that of the lowest degree in the mixed mesh. An energy that differs from that of NGSolve.

## What the tests can show

That these cells can be used together for linear elasticity. Not incompressible material, not contact or plasticity, not curved pyramids.
