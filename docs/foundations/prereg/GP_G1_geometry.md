# GP_G1: exact geometry: topology, measures, queries, triangles with a known error

Geometry programme, tasks G1.1 to G1.4. Branch `geometry/program`. Code: `toporlogy.cad` (`kernel`, `model`, `queries`, `tessellation`).

## Need

A CAD part was a list of numbered faces with areas. Holes, thin walls, repairs, faces that are found again and middle surfaces all need edges, neighbours, normals, curvatures and distances, and every approximation of a part needs its error.

## Method

* **Kernel.** OpenCASCADE 8.0.1 through its Python binding, loaded by the first call that needs it (ADR-005). All its names are in one module, so that another version either has them or is refused with a sentence.
* **Topology.** `cad_part` numbers vertices, edges, wires, faces, shells and solids in the order in which the kernel meets them and stores for each what it is made of, with senses. Formulas of planes, cylinders, cones, balls and rings are kept in a form that does not depend on how the file wrote them: a cone by its tip and half angle, an axis by its point nearest to the face's centre. `inside` tells a shaft from a hole by the normal.
* **Measures.** Volume, centre and second moments by the kernel's integration with an error of 1e-12 asked for, handed over as `MassDistribution` of `core/mass_properties.py`; no second representation of a mass.
* **Queries.** Inside or outside by the kernel's classifier; nearest points by its extrema; normals and curvatures by our own formulas on analytic faces, by the kernel on splines. Each answer names its kind.
* **Triangles.** The kernel's mesh on a copy of the part, its distance from the faces measured at 15 places of every triangle, and again with a finer setting until the measured distance is within the wanted one.

## Sources

The formula of Euler and Poincaré with loops, shells and handles: Mäntylä 1988 (**not read**, from memory; GT2 checks it against triangles). Class documentation of OpenCASCADE for the calls.

## Known before this commit

Tried by hand, not blind: volumes and areas of cylinder, cone, ball, ring, plate with a hole and two crossed rods (relative errors up to 2e-16, the crossed rods 4e-11 to 3e-13); counts and handles of seven parts; 200 points each on ball, box and ring for the nearest point (1e-15); triangles of seven parts for 0.01 mm (measured 0.005 to 0.0097); three positions of two boxes. The kernel's own triangles were 0.0206 mm off where 0.01 mm was asked for, which is why the distance is measured. Not yet run: everything below as a test, the other seven parts, curvatures, rigid motions, the order of loading.

## Checks

Fourteen parts with closed forms (`tests/toporlogy/_cad_samples.py`).

| ID | Check | Limit | Reason |
|---|---|---|---|
| GK1 | without the package: the library and its other modules load; a CAD call names the extra | | optional means optional |
| GK2 | kernel, torch and PARDISO in one process, loaded in three orders; each calculates something | right results | three libraries with their own threads and allocators |
| GT1 | relations: edges of a face against faces of an edge, vertices against edges, solids against faces, neighbours | the same both ways | |
| GT2 | handles by Euler and Poincaré; Euler number of the triangles | those known by construction | the second one does not use the kernel's topology |
| GT3 | closed solids: every edge is used twice, once in each sense | all | orientation |
| GT4 | numbers of vertices, edges, faces, wires of eight parts | those known by construction | |
| GT5 | five parts under three random rigid motions: lengths, areas, volume, principal moments; centre | 1e-10; 1e-9 mm | a measure does not depend on where the part is |
| GM1 | volume, area, centre, second moments against closed forms | 1e-9 | the kernel's tolerance (1e-7 mm) over the size of the parts, with the integration's error far below; crossed rods 1e-9 |
| GM2 | 7000 random points on each part (98 000), without those nearer than 1e-6 mm to the surface where a distance is known: inside or outside | all right | |
| GM3 | signed distance of 500 points for the parts with a formula, and the nearest point lies on the surface | 1e-9 mm; for the ball of splines 1e-6 mm | closed forms in the kernel; iteration on splines |
| GM4 | normals and both principal curvatures on plane, cylinder (shaft and hole), cone, ball, ring | 1e-9 | our formulas against closed forms written in the test in another way (differences of normals) 1e-6 |
| GM4 | the same on the ball of splines | 1e-6 | second derivatives of a rational spline |
| GM5 | distance: ball and ball, ball and box, skew rods, ball in the opening of a ring; common volume: boxes, two balls; touching boxes | 1e-9 mm; 1e-9 relative; "touching" | closed forms |
| GM6 | wrong input: points of the wrong shape, no solid, no such face, a mirror as a rigid motion | named errors | |
| GA1 | triangles for a hundredth and a thousandth of the size on all parts: measured deviation, closed surface | never above the wanted one; closed | the promise of the function |
| GA2 | deviation at 20 000 random places of the triangles, by the closed form of the distance, against the reported one | at most 1.1 × reported | 15 places of each triangle against random ones |
| GA3 | volume between triangles and faces | at most area × deviation × 1.05 | first order; the triangles lie on both sides |
| GA4 | the implicit shape against the closed form of the distance, 2000 points within its band | deviation + 1e-9 mm | the distance to two surfaces that are δ apart differs by δ at most |

## Falsifiers

A handle more or less after a motion. A point inside that is called outside. A reported deviation that random places exceed by more than a tenth.

## What the tests can show

That we ask the kernel correctly and turn its answers round correctly. The kernel itself is checked by closed forms on simple parts, not on trimmed spline faces of real ones.

## Result

First run (`docs/olcumler/GP_G1_ilk_kosu.txt`): 121 passed, 5 failed.

* **GT3**, frustum and cone: an edge was used twice in the same sense. `cad_part` turned every wire forwards and forgot how the face uses it. Now `wire_senses` holds it and `CadPart.loops` gives the borders as they are seen from outside. A fault of ours.
* **GT4** asked for eight parts with known numbers, seven had been written down. The rounded box was added (24, 48, 26, 26).
* **GM1**, elliptic prism: area 1.0e-3 off; ball of splines: 1.1e-9. **The kernel's integration is wrong and says that it is right.** Its adaptive rule gives the area of the extruded ellipse with an error of 1.5e-3 and reports 1.7e-16; its plain rule is 3.7e-3 off on the ball of splines. On 1 909 faces of 39 files of the FreeCAD library the plain rule is right to 2e-14 on analytic surfaces with lines and circles, and up to 2e-3 off on 26 of 45 cylinders with other edges. So those faces are integrated by a method of our own (`cad/measures.py`): Green's theorem along the edges, Gauss's theorem for the volume, splines evaluated by arrays, pieces halved until nothing changes. Our first version of it was wrong, too, by 4e-5 on the ball of splines, while it reported 1e-16, because only the integral along the edges was checked and not the one across; the second one checks both.
* **GM5**, two balls: 4.4e-9 where 1e-9 was the limit. Stays missed (strict expected failure).

Added after the first run: GM7 (the reported bound of area and volume covers the true error on all parts), MI1 (our integration on every face of all parts without the kernel's rules: 1e-11), MI2 (splines against the kernel and against differences).

Second run: 142 passed, 1 expected failure; the same with Python 3.11 and NumPy 1.26, and beside gmsh and PARDISO.

**Decision.** G1.1, G1.2, G1.4: PASS. G1.3: PARTIAL (GM5).

## 31 December 2026: GM5

The circle in which two balls meet is stored on each ball as a spline that is good to 1e-7, and exactly in space. Our integrals took the first and were 4.4e-9 off; they take the exact edge now, put onto the surface, and are 1e-15 off. The same for cylinders, cones and balls that are cut at an angle (GM5b).

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_cad_geometry.py::test_gm5_common_volume_of_two_balls` | method fixed | itself |
<!-- /vv_kapanan -->
