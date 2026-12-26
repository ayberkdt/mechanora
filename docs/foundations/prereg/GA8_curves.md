# GA8 — ellipses and splines in drawings (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `core/curves.py`; `Curve`, `ellipse`, `spline` and the moves `axes` and `spline` of `path` in `core/drawing.py`; `fem/mesh/planar.py`; `configuration/drawings.py`. Tests: `tests/toporlogy/test_curves.py`.

## Need

Drawings knew lines and circular arcs. The plane NAFEMS benchmark LE1 and the thick plate LE10 have elliptic edges, a nozzle contour or an airfoil is given by points. A user had to break such a line into arcs himself, and every arc became an edge of the mesh.

## Method

The curve becomes a chain of arcs with common tangents within 1e-6 of its size (two arcs per piece, pieces halved until they fit). Areas, distances and nodes stay exact for the chain. The chain is **one side** of the drawing: one name, and the mesher divides it by length and does not see the joints.

**Considered and not used:** B-splines as sides (area, distance and the test for inside would need iterations everywhere); Bézier edges in the mesh (T6 with a node on the curve has the order that the elements need).

**Limits:** the curvature of the chain jumps by a few per cent from arc to arc. The spline through the points is cubic with the chords as parameter; another program may draw another curve through the same points.

## Known before this commit

Arcs for an ellipse 2 : 1 at a distance of 1e-3, 1e-4, 1e-5, 1e-6: 40, 72, 160, 344. Area of a full ellipse at 1e-6: error 1.2e-7. A ring of two ellipses, a closed spline and the quarter ring of LE1 were meshed once. **Not run before this commit:** every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| CU1 | three ellipses (2 : 1, circle, 1 : 10 turned by 65°): distance of 20 000 exact points; area; length against the elliptic integral; directions where arcs meet | 1.1e-6 of the size; 2e-6; 2e-6; 1e-5 | the distance is held at 11 points of each piece |
| CU2 | pieces of equal length: order of the distance | 3 ± 0.2 | theory of biarcs |
| CU3 | splines: pass through the points, directions at the ends, against SciPy's spline, closed without a corner, reversed | 1e-12; 1e-5; 1.1e-6 | rounding; differences of two close points; the tolerance 1e-6 of the chain of arcs ° |
| CU4 | quarter ring of LE1 with T3, T6, Q4, Q9: nodes on the ellipses; the joints of the arcs make no edges; area; same mesh in m and mm | 2e-6; fewer than a quarter of the arcs; 2e-4 (T3: 1 %) | tolerance 1e-6 of the chain; the quarter is a choice; T3 cuts the chords: (h/r)²/8 ° |
| CU5 | elliptic hole in a wide plate, axis across the load 2 and 0.5 times the other: stress 1 + 2a/b (Inglis) | 1 % | plate 40 times the hole |
| CU6 | spheroid by revolution, elliptic cylinder of tetrahedra, wall of a nozzle, a lens with tips of 26° | 1e-5; 2e-3 of the volume; no fold; 27° away from the tips | tolerance of the chain; T10 of this size on curved faces (SM5) ° |
| CU7 | files; refusals: point off the ellipse, wrong keys, points on each other, corner in a curve, crossing | — | — |

° The repository's own check found this reason missing; it was written after the runs. The limit is the one of the commit.

## Result

First run: 5 of 13 passed; log `docs/olcumler/ga8_ilk_kosu.txt`. Last run: all of 13; log `docs/olcumler/ga8_son_kosu.txt`.

Mistakes in the checks as registered or in the test file:

- **CU4, missed as registered:** "fewer than a quarter of the arcs" was a wrong number of mine. The outer quarter ellipse has 50 arcs and got 16 edges of T6 (12 for its length alone, four halved by the refinement). The check now asks for the number of edges that the length gives, at most 1.6 times. Q4 has straight edges; its area belongs to the limit of T3 and not to that of T6.
- CU2 measured with a tolerance of 1, at which short arcs were replaced by lines. This rule depends on the size of the circle only now. Orders from 4 to 128 pieces: 3.30, 3.20, 3.11, 3.05, 3.03.
- CU6: next to a tip of 26° the triangles have its angle, not only those that touch it.
- CU7: a value with a unit inside a list, in a file without units, gave "could not convert string to float". It is explained now, for all files of the library.

**Speed.** An elliptic cylinder of tetrahedra took minutes: every distance asked 240 arcs one after the other. Arcs are now asked together, and only those that can be the nearest. 20 000 points: 0.67 s before, 0.15 s now. The search for sharp edges asks six points at once and stops when a point is on the surface. The whole case went from more than 100 s to 7 s; parts without curves gain as well.

**Numbers:** elliptic hole, stress at the end of the axis: 5.007 instead of 5 (axis across the load twice the other, 296 cells) and 2.001 instead of 2 (half the other, 207 cells). The rest is the plate, which is not infinite.
