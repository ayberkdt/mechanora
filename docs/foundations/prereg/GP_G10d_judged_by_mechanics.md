# GP_G10d — A reconstruction judged and corrected by its mechanics

## Need

A solid can have the volume and the topology of a design and still do less: rounded joints, members a little thinner, holes that cut where the field was grey. Until now nothing told the reconstruction. The programme asks for the loss of performance with and without a feedback, by another mesher and another solver, on at least five designs, and forbids to call a design good before that.

## Method

`workflow.reshape`. `mechanics_of` meshes the CAD solid with T10 cells, holds and loads the exact faces, and gives compliance, the von Mises stress that a thousandth of the volume exceeds, the first frequency and the buckling factor; `mechanics_of_field` does the same on the surface of the finished density. `corrected`: the free surface moves by σ:ε over its mean minus one, cut off at ±1, times a step, at equal volume; the solid is built and calculated again; a step without a gain is taken back and halved. The second opinion: STEP file, Netgen's own mesh, NGSolve with quadratic (and, for one design, cubic) functions, loads and supports on faces that are found again by place and area.

The rule is that of fully stressed surfaces and of the first shape derivatives of the compliance. It is not new; what is measured is how much of a design a reconstruction loses and gives back.

## Sources

The derivative of the compliance for a free surface: from memory (any book on shape optimization), checked by MJ1.

## Known before this commit

Trials on the cantilever: compliance 45.84, 45.71, 45.91 and 45.87 with patches of 4, 3, 2 and 1.5 mm at equal volume, so that the patches cost less than half a per cent. The triangles of the field, meshed with cells of 2.5, 1.7 and 1.3 mm, have 48.33, 47.25 and 47.11 with volumes that are 1.6, 1.0 and 0.7 % too small. The correction in steps of 0.6 mm: 45.66, 42.90, 41.23, 40.42. Netgen and NGSolve on the uncorrected solid: 45.62 and 45.67 (quadratic), 45.75 (cubic), first frequency 1911 and 1907 Hz against 1909.5. The other four designs have been rebuilt, none was calculated.

The five designs were calculated once with an earlier state of the code to see that the chain runs. The cantilever was complete: compliance 16.016 on the triangles of the field, 15.208 without and 12.944 with the correction, Netgen and NGSolve 15.203 and 12.943. The other four stopped, none for its numbers: too little memory for our own frequencies and buckling after the mesh of the others, for which every stage has a process of its own now; one handle too many for the bracket; and no mesh for the crank with patches of 2 mm (both in GP_G10c). All five are calculated again for the first run that counts.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| MJ1 | the change of the compliance of the crank for a small motion of its free surface against −∫ σ:ε v dS | within 10 % | the direction of the correction is a derivative |
| MJ2 | five designs without the correction, patches of 3 mm: compliance times volume against patches of 2 mm (the limit of the field), and against the triangles of the field with cells of 1.5 mm | within 2 %; within 4 % | what the size of the patches costs; the triangles are chords |
| MJ3 | five designs with at most five rounds: compliance with the correction over that without, volume; the same quotient from Netgen and NGSolve | ≤ 0.99; within 3e-3; ≤ 0.99, and both programs within 1 % of each other on every compliance | the feedback has to give something, and others have to see it |
| MJ4 | first frequency by both programs on all ten solids; stress and buckling are reported before and after | within 1 % | the same solid for both |
| MJ5 | the corrected solids: sound, one body, the right handles, every protected face as in GP_G10c | equal; 1e-9 | exact faces do not move |
| MJ6 | cantilever and crank with patches of 4, 3 and 2 mm: faces, compliance times volume against 2 mm | within 2 % | the cost in patches |

## Falsifiers

A correction that only this library's mesh can see. A corrected part whose bore has moved.

## What the tests can show

That these five reconstructions carry their loads as well as the designs they come from, or by how much they do not. Nothing about other designs, other objectives, or strength: a peak of the stress in a corner depends on the mesh.

## After the first run: the bracket was held where it should not be

30 December 2026. Demonstrator D7 is a camera arm drawn like the bracket here, and it came out 14 times stiffer than any body of its volume can be that is held at its wall. The reason holds for the bracket as well: the holes of its bolts are cylinders without an end, they go through the whole part, and `DUTY` holds the wall of a hole wherever there is material around it, nearly up to the lug. The densities were made for bolts that hold in the bosses only (x < 6). The least compliance under the two loads for a steel body of 15 739 mm³ that is held at x < 6 is 1.146 N mm (a shear field as the test motion); the table of the first run has 0.289 and 0.073.

What the five designs show about surfaces, patches and two programs is not touched: both programs had the same supports, and the comparisons are between solids under one duty. But the bracket was judged under supports that it was not made for, and what was said about it has to be read so. The numbers stay as they are. A sixth calculation is added with the same densities and holes in two roles, one behind the other, of which only the one in the boss is held:

| ID | Check | Limit | Reason |
|---|---|---|---|
| MJ7 | the bracket held in its bosses: compliance times volume with patches of 3 mm against patches of 2 mm, and against the triangles of its field; the correction by both programs; compliance over the least possible one | within 2 %; within 4 %; as MJ3; ≥ 1 | the limits of MJ2 and MJ3; no body is stiffer than possible |

The limits were set before anything of it was calculated, except that one solid with patches of 4 mm was built to see that the kernel keeps the two roles apart (the held walls have 2π · 3 · 6 = 113.10 mm² each).

## Result

First run that counts: `docs/olcumler/GP_G10d_tasarimlar.json` (the designs, every stage in a process of its own), tests `docs/olcumler/GP_G10d_ilk_kosu.txt`.

| Design | Against patches of 2 mm (%) | Against the triangles (%) | Corrected, here / other programs (%) | First frequency (Hz) | Buckling factor | Stress (MPa) |
|---|---:|---:|---|---|---|---|
| cantilever | -0.4 | -4.3 | -14.9 / -14.9 | 1939 → 1948 | 273 → 290 | 75.6 → 44.0 |
| bridge | -0.1 | -2.8 | -9.2 / -9.5 | 6790 → 7501 | 752 → 1054 | 18.5 → 18.4 |
| bracket | +22.1 | +50.3 | -74.8 / -75.0 | 48014 → 46464 | 1217 → 2095 | 12.1 → 3.8 |
| stool | -0.2 | -4.4 | -19.5 / -19.4 | 4454 → 5474 | 382 → 528 | 53.0 → 36.5 |
| crank | +1.1 | +0.5 | -12.3 / -12.3 | 1828 → 1916 | 199 → 180 | 28.3 → 24.4 |

* **MJ1** met: a motion of the surface by its energy density lowers the compliance times volume of the crank by 0.180 of 9.200 N mm where the derivative says 0.168, 7.5 % more (10 % allowed).
* **MJ2** met by the bridge and the crank, **missed by three**. The cantilever and the stool are 4.3 and 4.4 % stiffer than the triangles of their field (4 % allowed in both directions): the triangles are chords and lose volume and stiffness, and against patches of 2 mm nothing is lost (−0.4 and −0.2 %). **The bracket loses 22 % against patches of 2 mm and 50 % against the triangles** under a duty that it was not made for (the section before this one, MJ7): held along the whole of its holes, its load goes only through the lug around the bore, a ring with a wall of 3 mm, as thick as a patch; 62 % of the energy on its free surface lies there, on 15 % of it. How far the free material reaches around this ring decides the stiffness, and patches of 3 mm round its edge off.
* **MJ3, MJ4** met: every design becomes stiffer at equal volume, and Netgen with NGSolve sees the same: compliances of the ten solids within 0.53 %, first frequencies within 0.52 %. The bracket ends with a quarter of its compliance, since the correction puts material around the lug; that is no gain on the design, which had been made for other supports.
* **MJ5** met: the exact faces do not move.
* **MJ6** met: cantilever +0.2 and −0.4 % with patches of 4 and 3 mm against 2 mm, crank +0.4 and +1.1 %, with 608, 1506 and 2776 patches and 506, 1020 and 2270.
* **MJ7** met, tests `docs/olcumler/GP_G10d_braket_mesnedi.json`: the bracket held in its bosses loses 3.1 % against the triangles of its field and nothing against patches of 2 mm (−0.1 %); the correction gives 17.0 %, 17.0 % by Netgen and NGSolve; its compliance is 7.3 times the least that a body of its volume can have, and with the correction its first frequency goes from 5794 to 7037 Hz (by NGSolve). So the third of its stiffness was lost to the wrong supports and not to the patches of this design.

The buckling factors in the table are printed and not judged, and they are not converged: these are bulky parts whose lowest mode is a wrinkle beside a load. For the bracket without its correction this library finds 1636 and NGSolve 1217. With the correction only NGSolve was asked, because the factors of 404 thousand unknowns do not fit into 8 GB: 2095. The row of the bracket therefore holds the two numbers of NGSolve.

What follows for use: the volume, the topology and the distance of a rebuilt part say nothing about its stiffness where a member as thin as a patch carries the load. `mechanics_of` does, and it has to be asked. And agreement of two programs says nothing about supports that both were given: the least compliance that any body of the volume can have is one formula, and it would have shown the mistake at once.

A fault that the designs found before this run stands in the record of its module: gmsh's own area of a face with a cut border of splines is up to 1.4 % off, so that a right mesh was refused for the bridge ("counts the faces in another order"); the kernel's areas are used now (GP_G7f, AG6).

## 1 January 2027: all of it again, with meshes of the field that keep its edges

The meshes in which the field is calculated cut the edges of the design space off and lost the volume of their chords (`docs/olcumler/robustness.md`,
31 December 2026), and MJ2 had measured that as well as the patches. The new meshes keep edges, corners and volume and have no triangles that cut each other, and the volume of a
field is counted by places inside of its cells. All six calculations were repeated with this code, every stage in a process of its own; the fields once more when the
rims of bores had been put back too (`toporlogy.post.edges`: a first form of these meshes had cut them off, and the walls of three bolt holes kept 78 to 85 % of their area). The solids
of the bridge, the stool and the crank are those of the first run to the last digit; those of the cantilever and the bracket have 0.2 to 0.3 % less volume, which is what
their densities have.

| Design | Against patches of 2 mm (%) | Against the triangles (%) | Corrected, here / other programs (%) | First frequency (Hz) | Stress (MPa) |
|---|---:|---:|---|---|---|
| cantilever | -0.4 | -0.0 | -15.0 / -15.0 | 1939 → 1948 | 76.9 → 44.2 |
| bridge | -0.1 | +1.0 | -9.2 / -9.5 | 6790 → 7501 | 18.5 → 18.4 |
| bracket | +21.6 | +44.0 | -74.8 / -75.0 | 47933 → 49199 | 12.2 → 3.8 |
| stool | -0.2 | -0.6 | -19.5 / -19.4 | 4454 → 5474 | 53.0 → 36.5 |
| crank | +1.1 | +1.2 | -12.3 / -12.3 | 1828 → 1916 | 28.3 → 24.4 |

* **MJ2 holds as registered for four of the five designs**: no more than 1.2 % between the solid and the triangles of its field, where the first run had 4.3 and 4.4 % for the cantilever and the stool.
  What was missed there was a fault of the mesh of the field. The bracket, held along its whole holes, is what it was: a ring as thin as a patch.
* **The triangles by the size of their cells** (`GP_G10d_ucgenler.json`): cells of 2, 1.5 and 1 mm give the cantilever +0.0, 0 and +0.2 %, where it was +2.5 and −1.9 %; cells of 2, 1.5 and 1.25 mm the
  stool +3.0, 0 and +0.4 % (+21 and +3.9 % before). Its thinnest walls measure 0.6 mm.
* **MJ7**: the bracket in its bosses -0.1 % against patches of 2 mm, +1.8 % against its triangles; the correction -17.0 %, by Netgen and NGSolve -17.2 %; 8.8 times the least possible compliance before the correction.
* **MJ3, MJ4**: compliances of the ten solids within 0.67 %, first frequencies within 0.61 %, the quotients within 0.77 % (bracket).
* The buckling factors were not calculated again where they are missing in the data: the machine gave 6 GB this time, and they were never judged.

<!-- vv_kapanan: generated -->
## What became of the misses (2027-01-01)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_reshape.py::test_mj2_what_patches_cost[cantilever]` | method fixed | itself |
| `test_reshape.py::test_mj2_what_patches_cost[bracket]` | check corrected | `test_reshape.py::test_mj2b_a_load_through_a_ring_as_thin_as_a_patch`<br>`test_reshape.py::test_mj7_the_bracket_held_in_its_bosses` |
| `test_reshape.py::test_mj2_what_patches_cost[stool]` | method fixed | itself |
<!-- /vv_kapanan -->
