# GP_G15b — The slowest steps made faster

## Need

GP_G15a: finding the form of free surfaces, and looking for the cells that hold points. Added before the first run that counts: reading the mesh of a part with hundreds of faces, found while the topology-optimized arm of GP_G17 was calculated.

## Method

**Forms through points** (`cad.fitting`): the distances get their derivatives by the parameters in closed form instead of differences; a form that a quick fit leaves farther than a thousandth of the size from a point is not fitted to the last digit. `cad.adjacency.true_form` keeps the answer for the same points, since repair, features and walls ask for the same faces.

**Cells that hold points** (`fem.mesh.locate`): a simplex is flat or deviates from the flat one through its corners by no more than B = Λ max|δ|, with δ the ways of its other nodes and Λ the largest sum of their shape functions. Flat cells are done with one product; a curved cell is dropped if one coordinate of the flat one falls short by more than B |∇λ|, which is a bound and no guess; Newton's method is left for the few others. Pairs come from the kernel of SciPy without lists, points in groups of 40 000, so the memory does not grow with their number.

**Meshes with a set for every face** (`fem.mesh.files`, `fem.mesh.cad`): the facets of all cells were sorted, and the middles of all cells were calculated, once for every face of the part. Both are done once now, or only for the cells beside the face. Whether a cell is folded is asked of the determinants alone and not of its condition number, too.

## Known before this commit

Trials: 157 spline faces of foreign parts, the same kinds, radii equal to 6e-12 of the size, 29.7 s and 1.6 s. Points in 27 meshes of nine kinds of cells: the same cells, states and numbers of hits, coordinates equal to 1.5e-15. The end stop: carrying took 0.96 s instead of 15.5 s and 12 MB instead of 760 MB. A rebuilt part of 945 faces in 59 973 cells: 56.0 s and 12.8 s for the whole mesh, 6.7 s of it in gmsh, with the same nodes, cells and sets.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| FF1 | derivatives of the distances by all parameters of ball, cylinder, cone (also beyond its tip) and ring against differences, 200 random cases | 1e-6 relative | central differences |
| FF2 | planted forms with noise of nothing, cut out pieces of 30° to 360°: found with their numbers; free surfaces: none | 1e-9 of the size; as before | what recognition is for |
| FF3 | Λ for T6, T7, T10, T11 against a search from 10 000 random points; the true deviation of random curved cells against B | never above | a bound |
| FF4 | points made by x(ξ) in random cells of nine kinds, straight and curved: their cell and ξ; points outside: none | the cell or one that shares the place; 1e-10; none | inverse of the map |
| FF5 | 200 000 points in one call: largest memory that Python holds during it | below 200 MB | the points are taken in groups |
| FF7 | the old and the new way to read a mesh and to look it over, on the ten meshes of FF6 | the same nodes, cells, sets and areas, bit for bit; less than half of the time altogether | nothing but the order of the work has changed |
| FF6 | old and new module side by side on 100 spline faces of foreign parts and on meshes of ten foreign parts (`examples/geometry_program/same_answers.py`) | same kinds and cells; 1e-9; factor of time reported with both states named | the accept of G15.2 |

## Falsifiers

One point in another cell; one face with another form.

## What the tests can show

That both give the answers of before, faster. Other slow stages stay as they are and are listed in page 16.

## Added later

The first run of `same_answers.py` that was to count (30 December 2026) ended without a file: on a mesh of more than 27 000 cells the state of before asked for more memory than the machine has. Meshes of more than 20 000 cells are left out of FF6 and FF7 since then, and the parts are 60 by lot instead of 40, because 40 have only 83 spline faces with twelve points and more. The limits of the checks are those of above.

## Result

Second run (`docs/olcumler/GP_G15_ikinci_kosu.txt`), all checks met. FF1 1.9e-9; FF2 2.9e-15; FF3 at most 0.94 of the bound; FF5 114 MB. FF6: 100 spline faces have the same kinds with numbers equal to 2.8e-12, 21.4 s before and 1.1 s now; points in the cells of ten meshes are in the same cells, 23.2 s and 3.2 s. FF7: ten meshes, the same bit for bit, 5.7 s and 1.4 s. Carrying a field to a second mesh, the slowest stage of GP_G15a, took 1115 s for twenty parts and takes 133 s.
