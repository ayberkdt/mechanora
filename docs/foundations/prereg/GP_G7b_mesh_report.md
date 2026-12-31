# GP_G7b: a report on the quality of a mesh, with places

Geometry programme, task G7.5. Branch `geometry/program`. Code: `toporlogy.fem.mesh.mesh_report`, `toporlogy.fem.mesh.quality` (prisms, pyramids, second-degree bricks), `toporlogy.workflow.meshing.report_of`.

## Need

There were mean ratio, scaled Jacobian, condition, edge ratio and certified determinants for meshes of one kind of cell. Missing: skewness, orthogonality, how well a cell approximates, how far the border is from the CAD surface, prisms and pyramids, and where the bad cells are.

## Method

Definitions in the module. New is `approximation`: the constant of the interpolation estimate of the gradient on the cell itself, by an eigenvalue problem over the polynomials one degree above the element, over that of the regular cell. The determinant of prisms is a product of polynomials, that of pyramids a polynomial in the coordinates of the collapsed cube; the Bernstein bound works on both.

## Sources

Measures of skewness, orthogonality and mean ratio as in Verdict (Stimpson et al. 2007) and the manual of gmsh: from memory, not read; compared with the programs.

## Known before this commit

One trial run printed the report of a mesh of 132 cells and constants for thin triangles (right angle 1.5, 3.1, 9.3, 29; flat 1.0, 13, 403, 12700 for heights 1, 0.1, 0.01, 0.001). No comparison with another program was made.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| QR1 | regular cells: mean ratio, scaled Jacobian, orthogonality 1, skewness 0; closed forms on right and flat triangles, sheared squares and bricks | 1e-12 | definitions |
| QR2 | the constant of interpolation: not exceeded by 2000 random polynomials on random cells of all 13 kinds, and reached by one; 1/√12 on the square and the cube | 1e-9 | it is a supremum |
| QR3 | the bound of the determinant is below its smallest value at 4000 places, for 200 random cells of every kind; positive cells whose bound is negative are counted | 1e-12 | a certificate may be careful but not wrong |
| QR4 | skewness, mean ratio, edge ratio, scaled Jacobian against VTK's Verdict on random cells; the least determinant of gmsh lies between bound and sample | 1e-6; 1e-6 | other programs |
| QR5 | planted cells (inverted, flat with regular faces, needle, one moved node, node off the CAD surface) in a mesh of thousands: first in the list of the measure that is meant for them, with their place; `require` refuses; the mesh is not changed | all | the purpose |
| QR6 | distance of straight and curved facets from a cylinder and a ball: r(1 − cos φ) at the middle of a chord | 1e-3 of it | the sagitta |

## Falsifiers

A planted cell that no measure lists. A certificate that is wrong once.

## What the tests can show

That the measures are what they say. Not which value is good enough for a calculation.

## After the first run

`docs/olcumler/GP_G7b_ilk_kosu.txt`. What failed and what was changed:

- **QR2**, a wrong statement of mine: "the worst case over all polynomials of degree r + 1" has no meaning on a curved cell of the second degree, which does not hold all parabolas; the sixteen terms of lower degree depend on the place of the origin. The constant is now defined with the derivatives of order r and r + 1 in the middle of the nodes, which is the old one on affine cells and charges a curved cell for the parabolas that it lost. On cells that are not affine the integrals are of rational functions; the points are now of degree 4 r + 2 (before 3 r + 1, 5e-4 off on moved prisms), and the change by finer points is printed (limit 1e-4, new).
- **QR3**: the certificate was never wrong. For second-degree prisms with strongly moved nodes it certified none of 24 positive cells. Cells whose bound is not positive are now cut into parts, twice at most. The test had asked for half of the positive cells, which was not registered; it prints the counts.
- **QR4**: the call of VTK was ambiguous. In tetrahedra Verdict takes the angles between faces into the skewness, too; this is better (it sees a flat tetrahedron with regular faces, which the corners alone rate as harmless), and the measure does it now. Its "MeanRatio" is the 3/2 power of the usual one, its "Shape" is the usual one.
- **QR5**: the flat tetrahedron of the test was inverted.

Two findings about other programs, held by the tests: VTK 9.7.3 looks for the longest edge of a brick among the first six of twelve only; `minDetJac` of gmsh 5.0.0 on second-degree pyramids lies up to a tenth above determinants that gmsh itself gives inside the cell.

## Result

**Second run (`docs/olcumler/GP_G7b_ikinci_kosu.txt`): 43 of 43 passed**, with the older tests of quality 75.

Skewness, mean ratio, scaled Jacobian and edge ratio are those of Verdict to 1e-15. The bound of the determinant was below 4000 samples in every one of 3200 random cells, in all four depths; with two cuts it certified 59 of 72 second-degree tetrahedra that were positive at all samples, 190 of 198 bricks H27, but only 4 of 24 prisms W18 with strongly moved nodes. Planted cells came first in the lists of their measures, with their places. Largest distance from the CAD surface over the size of a facet, a plate with a hole and 30° per cell: 0.111 for T4, 4.5e-4 for T10.

**Not shown**: which value is good enough for a calculation.
