# F02: sharp corners have no largest stress, averages over a distance have a value

Task F02 of `docs/foundation_plan/plan/02_WORK_PACKAGES`, gate G2. Base commit `02d50d7`.

## Need

The plan: "sharp corner flagged with no mesh max PASS; area-average documented". Today a stress limit on a part whose largest stress lies at a corner that was drawn sharp is judged with the number of the mesh, `PASS` included; only a run that refines the mesh by itself (`solve.error`, `solve.peak`) notices that the stress goes on growing. There is no mean of a stress over a distance.

## Method

- `fem/mesh/notches.py::sharp_corners`: the angle of the material around every node of the boundary (plane) and every edge of it (space), added up from the cells. More than 210° is a corner. Between a free face and one that a support keeps in its plane (roller, or one component held) the angle counts twice, as for the whole part that the half stands for.
- `corner_exponent(ω)`: the smallest root of sin(λω) = −λ sin ω; the stress grows like r^(λ − 1), so by 2^(1 − λ) in cells of half the size. The findings say this number.
- A limit on a stress or an index of failure whose worst place is such a corner is `UNVERIFIED` with the reason. This changes verdicts: `PASS` and `FAIL` become `UNVERIFIED` there.
- `average: distance` in a stress result or limit: the mean of every component of the calculated stress over the cells of the same material within the distance, mirrored at planes of symmetry; then the measure of the mean. Rules with 49 (triangle) or 125 (tetrahedron) points in the cells around. Uncertainty: the larger of the differences to the mean of the smooth stress and to the mean from the points of the stiffness alone; 100 % if there is none of these within the distance.
- There is no default for the distance, as the plan asks.

## Known before this commit

The corner of an L in seven kinds of cells was found with 270°. The fourteen older examples were run: one new finding (`flange.yaml`, a bore that is drawn with few cells, 218°), no other number and no verdict changed. The new example `inner_corner.yaml` was run. No mean was compared with a known value.

## Checks

`tests/toporlogy/test_notches.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| NT1 | Angles: L (270°) in T3, T6, Q4, Q9, H8, T4, T10; 45° steps between 225° and 315° in a fan of T3; tip of a crack in a whole part (360°) and in half of one with a roller (360°); none on a round hole, a square, a cube, a cavity's round wall | 1e-9° for straight sides | sums of angles in double precision |
| NT2 | Exponents of the tables: 0.7520, 0.6736, 0.6157, 0.5445, 0.5122, 0.5015 for 210, 225, 240, 270, 300, 330 degrees, and the residual of the equation | 5e-5 | the tables have four digits |
| NT3 | Hole in a pulled plate (Kirsch's field on the outer edge, a quarter of the plate, T6 and Q9): largest stress; mean at the edge of the hole over 0.1, 0.3 and 1 radius, three measures, against the integral of the exact field over the whole disc | 3 %; 1 % | the plan; the cut cells of a disc of two or more cell sizes |
| NT4 | The exact field of a 270° corner on the outer edges of an L, Q9: means over 0.5, 0.1 and 0.02 of the size against the closed form; largest stress of the mesh in three meshes | 1 %; grows by 2^(1−λ) for every halving, within 10 % | as NT3; the exponent of a single node is less regular |
| NT5 | An elliptic hole, 2:1, in a wide plate: largest stress 5 times the load, and no corner is found | 3 % | the plan's limit for finite radii |
| NT6 | A bar in pure bending in space (T10) and in the plane (T6): the mean at its surface over the distance r is σ (1 − 2z/h), z = 3r/8 for the half ball and 4r/(3π) for the half disc | 0.5 % | the stress is linear and exact in these cells, so only the cut is left |
| NT7 | Two materials side by side in one bar: means on their common edge are those of each material | 1e-9 | constant stresses |
| NT8 | Files: the limit on the largest stress of `inner_corner.yaml` is not judged, whatever its number; the one with `average` is; the same with a fillet of 3 mm is judged; an index of failure at the corner is not; `region` and `where` | as said | the plan |
| NT9 | A distance shorter than the cells: `UNVERIFIED`, 100 %, and the reason; `take: mean` with `average`, a distance ≤ 0, a history with large displacements | as said | no silent answer |
| NT10 | 40 000 nodes in one limit: the node with the largest mean is found though its own stress is not the largest | same place as a search over all nodes | the first estimate chooses 150 nodes |

Before and after: the numbers of the older examples but for the finding named above.

**Falsifiers.** NT4 above 5 % for the means (they are not finite, or the mirrored material is wrong). NT1 finds a corner on a round hole of 16 cells or none in a crack.

## What the tests can show

That the mean is the mean of the stress of the exact solution over that region, for plane fields and for one linear field in space, and that the corners which free surfaces make are found. Nothing about which distance belongs to a material, nothing about fatigue notch factors, and nothing about corners between materials, ends of clamped faces and single forces, which are not found.

## Not here

Hot-spot extrapolation to a weld toe, notch sensitivity, a mean over a surface or a line (a line through a wall is there: `{line: …}`), means for the index of failure.

## Result

First run (`docs/olcumler/fd_f02_ilk_kosu.txt`): 30 of 32 passed. One mesh of the test was not a mesh (nodes in the middle of a side had been graded with the others), one was too coarse, see NT5. Final run: 32 passed, 1 expected failure.

| ID | Measured | Verdict |
|---|---|---|
| NT1, NT2 | as said | met |
| NT3 | largest stress 1.0018 and 0.9998 of 3; means within 0.17 % for all three distances and measures, the shear stress of the half that is there is taken away by the mirrored one | met |
| NT4 | means within 0.22, 0.28 and 0.54 % at the distances 0.5, 0.1 and 0.02; the largest stress of the mesh grows by 1.385 and 1.378 for a predicted 1.371 | met |
| NT5 | 4.4 % below 5 with 28 cells between hole and edge: **missed**; with 70 cells 0.2 % | missed as registered, strict expected failure |
| NT6 | 0.10 to 0.12 % in the plane, 0.17 to 0.26 % in space | met |
| NT7 | exact to rounding | met |
| NT8 | the largest stress of the corner is not judged, with an allowed value of 1 as with one of a million; its mean over 1 mm is; with a fillet of 3 mm both are | met |
| NT9 | as said. In the first run the value was no number (no point at all within the distance), which a results file cannot hold; now it is the stress at the node, with 100 % uncertainty | met after a repair |
| NT10 | 19 553 nodes: 0.3 mm beside the largest of the first estimate, 0.1 % higher; the largest stress lies elsewhere, at the corner | met |

The numbers of the fourteen older examples are the same; `flange.yaml` has the new finding.

**Time.** 150 means in a part of 6444 T10 cells: 3.6 s for a distance of 1 % of the size of the part, 14 s for 3 %, more than the solution itself (2.7 s).

**State.** The acceptance of the plan is met: hole within 0.2 % of 3, a sharp corner is named and no limit on its stress passes, the mean is documented with its region and its uncertainty and has no default distance. Not there: hot spots of welds and notch sensitivity, for which the plan asks for sourced data.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_notches.py::test_nt5_an_elliptic_hole[28-0.03]` | check corrected | `test_notches.py::test_nt5_an_elliptic_hole[70-0.01]` |
<!-- /vv_kapanan -->
