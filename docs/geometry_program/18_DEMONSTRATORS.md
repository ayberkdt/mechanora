# Eight demonstrators

Record: [GP_G17](../foundations/prereg/GP_G17_demonstrators.md). Scripts, drawings and targets: `examples/geometry_program/demos`. Reports with every number, target, stage and digest: [demos](demos/), CAD files: [demos/cad](demos/cad/).

```
python examples/geometry_program/demos/d1_satellite_bracket.py             # the full size, into runs/d1_satellite_bracket
python examples/geometry_program/demos/d1_satellite_bracket.py --reduced   # in some minutes
```

They need FreeCAD for the drawings (`TOPORLOGY_FREECADCMD` or `FreeCADCmd` in the path) and the extras `cad` and `mesh`; NGSolve, CalculiX and PanelAero are the other judges. Without one of them its targets are NOT VERIFIED.

**Status of all eight: verified against other programs and closed forms as far as the targets say, not validated.** No part was built, no measurement of one exists, and none is cleared for use.

| | Targets kept | Missed | Not verified | Time, threads |
|:---|---:|:---|:---|---:|
| [D1. Satellite equipment bracket](demos/d1_satellite_bracket.md) | 13 of 13 | none | none | 28 min, 2 |
| [D2. A composite half wing](demos/d2_composite_wing.md) | 13 of 13 | none | none | 27 min, 1 |
| [D3. An angle on a base with two bolts](demos/d3_bolted_assembly.md) | 16 of 17 | C11 | none | 35 min, 2 |
| [D4. Stiffened panel between solid ends](demos/d4_stiffened_panel.md) | 13 of 13 | none | none | 35 min, 1 |
| [D5. A sandwich panel that lets less sound through](demos/d5_quiet_sandwich.md) | 11 of 11 | none | none | 8 min, 1 |
| [D6. Rotor of a small turbopump](demos/d6_shaft.md) | 16 of 16 | none | none | 8 min, 2 |
| [D7. Camera arm](demos/d7_topology.md) | 14 of 14 | none | none | 45 min, 2 |
| [D8. A spring clip that has to hold but not too hard](demos/d8_robust_clip.md) | 11 of 11 | none | none | 27 min, 1 |

Times on a cloud machine with 2 cores and 8 GB, mostly with other work beside them. Python 3.13.18, NumPy 2.5.3, SciPy 1.17.1, OpenCASCADE 8.0.1 (cadquery-ocp-novtk 8.0.1.2), gmsh 5.0.0, FreeCAD 1.1.4 with OpenCASCADE 7.6.3, Netgen and NGSolve 6.2.2608, CalculiX 2.21, PanelAero 2025.8.

## D1. Satellite equipment bracket

FreeCAD document → STEP → holes and ribs recognized → stress, stiffness, frequency → six dimensions as variables → document → CalculiX on a mesh of Netgen.

The bracket as drawn, 132 g, is 81 % softer than allowed; with its three thicknesses raised by one factor, as by hand, it keeps the limits with 164 g. The study lets FreeCAD draw 125 parts and ends after eight rounds at 142.5 g: a thinner base (3.8 mm), a thicker wall (7.5 mm), a thin rib (2.5 mm) with the longest reach that is allowed and the largest round corner. Its derivatives promise nothing more there. The compliance is at its limit, the stress away from the holes at 39 % of what is allowed, and the first frequency with the equipment is 142 Hz where 120 are asked for. CalculiX, on a mesh that Netgen made of the STEP file, moves 0.7 % less, has the first frequency of the bare part 0.5 % higher and 3.3 % more stress along the round corner between base and wall. The first run had missed two targets and led to two repairs in the library: the study had ended before its optimum, at 154 g, and the stresses had been smoothed over cells as large as the radius.

Stages: the document, drawn by FreeCAD 2 s, STEP and features 1 s, the first part 140 s, thicker by one factor, as by hand 469 s, its dimensions as variables 892 s, the final part on a finer mesh 124 s, back to FreeCAD 1 s, CalculiX on a mesh of Netgen 67 s.

## D2. A composite half wing

document → middle surfaces of skin and spars → shells and a beam → plies → vibration, divergence, flutter → thinnest plies → walls of the document → PanelAero for the air.

Six ply thicknesses instead of one factor for all: even plies keep 55 m/s with 570 g, the study ends at 501 g. Its first turn was 4 % lighter still and broke a limit as soon as the wing was drawn again and calculated on a finer mesh; the second turn kept them: the lowest critical speed is 55.3 m/s, the tip moves 0.243 m of the 0.25 m that are allowed. Every turn ends with a scan of sixty motions. It stands there because an earlier state of this demonstrator, which looked at the lowest motions only, made the skin behind the rear spar so thin that it fluttered at 31 m/s in a motion of 169 Hz. The final wing flutters in none of them below 57.4 m/s. In metal the shells and hexahedra in NGSolve differ by 1.1 % in the first three frequencies, and the flutter speed is 56.1 m/s with the doublets here and 56.2 m/s with those of PanelAero.

Stages: the document, drawn by FreeCAD 2 s, skin and spars 1 s, shells and a beam in metal 48 s, plies, vibration, air 122 s, thicker by one factor, as by hand 133 s, the thinnest plies that keep the speed 1078 s, back in FreeCAD, and analysed again from there 216 s, every motion of the final wing 16 s, another program for the air 4 s.

## D3. An angle on a base with two bolts

assembly → contacts and bolts found → tightened, pulled and let go, with friction → life of angle and bolts → CalculiX with its own contact.

Two bolts, tightened to 28 kN each, hold an angle on a base, and 6 kN pull at its upper end. Under the full pull 40 % of the faces between them still touch, and the tension of a bolt rises by 0.45 kN only; with its bending that is a range of 29 MPa in the thread, ten million turns by the class of a standard. The same joint tightened by feel to 15 kN has 121 MPa there and lasts 0.14 million. The angle itself is stressed most in its round corner, between the bolts, with 178 MPa to both sides, the same by a search over all planes and by hand: nine million turns. CalculiX, with its own contact, finds the tension of the pulled bolt within 0.7 % and the displacements under the pull within 0.4 % of the largest. **C11 is missed all the same**: when the bolts are only tightened nothing moves by more than 0.05 mm, and at four of 19 068 nodes, on the rim of a hole under a nut, the two programs are 3.2 µm apart, 6.5 % of that. The ring of a nut has one cell across; with one bolt alone the difference falls with the cells (1.5, 1.3 and 0.7 µm for cells of 4, 2.8 and 2 mm). The first run had also missed C13, because the calculation by hand had put the shear stresses into the tensor in a wrong order, and its cells at the round corner were larger than the radius; they are half as large as the radius now, and cells of 1.4 times the size give the same amplitude to 1 %.

Stages: assembly, drawn by FreeCAD 1 s, faces that touch, and bolts 1 s, tightened and pulled 508 s, coarser 227 s, tightened by feel 246 s, CalculiX 1096 s, fatigue 2 s.

* **C11 FAIL**: displacements in CalculiX with its own contact, tightened and pulled: largest difference over the largest: 0.06549 (at most 0.03)

## D4. Stiffened panel between solid ends

document → middle surfaces → solid ends and shells in one model → buckling → deviations from the drawing → two thicknesses → document → NGSolve, solid all through.

The panel as drawn buckles at 51.6 kN, and 62 kN are asked for. One factor for both thicknesses needs 555 g between the ends; the study ends at 526 g with a thicker skin (1.94 mm) and thinner blades (0.86 mm). With solid ends and shells on a finer mesh this panel buckles at 61.3 kN, 1.2 % below what was asked for, and in NGSolve, solid all through, at 62.0 kN. Deviations from the drawing of 0.05 to 1.6 mm in the shape of the first mode change the load of the first yield by 9 % only: a panel like this carries on after it has buckled. With the tolerated 0.5 mm the final one yields at 1.9 times the service load. Until 31 December 2026 the shells had the strips of the blades inside of the skin twice and were 0.9 % too stiff; the mass of the joined model is that of the part now. The first run of the full size missed P8 (0.991 of the mass by hand, 0.97 asked): its search zigzagged where two modes change places and ended at its limit of steps. Now the edge on which a panel just carries its load is followed.

Stages: the document, drawn by FreeCAD 3 s, walls, middles, one model 3 s, the first panel 28 s, small deviations from the drawing 1434 s, thicker by one factor, as by hand 15 s, two thicknesses with the least mass 274 s, the final panel, back in FreeCAD 227 s, Netgen and NGSolve on the final STEP file 140 s.

## D5. A sandwich panel that lets less sound through

assembly → layers in their order → sound → three thicknesses at equal mass → document → NGSolve from the final STEP file.

The first panel, 1 mm of aluminium on both sides of 15 mm of foam, has a resonance at 176 Hz, inside of the band of 160 to 320 Hz: 1.7 dB are left there, 9.5 dB over the band. The study ends at 1.08, 7.67 and 1.08 mm, with the same mass and with the deflection at its limit: 19.5 dB over the band, 13.7 dB at its lower end, where the final panel lets most through. With the layers drawn one by one the gain is the same to 0.04 dB, and NGSolve, which reads the layers from the final STEP file, differs by at most 0.014 dB. Five of six starts end within 0.01 dB of each other, the sixth at 13.1 dB: a single start would not have been enough.

Stages: layers of the drawing 1 s, the first panel is heard 84 s, three thicknesses 335 s, back in FreeCAD 1 s, the final panel, layer by layer 14 s, NGSolve 21 s.

## D6. Rotor of a small turbopump

body of revolution → axis and sections → beams, solid, both joined → whirl → heat → critical speed cold and warm → CalculiX.

The first critical speed is 1760 rad/s with beams and 1703 with a solid that turns, 3.3 % apart, since beams do not know the root of the disc; cells of 14 mm instead of 9 change it by 0.1 %. CalculiX, on the same mesh but with its own integration and its own bearings, has the whirl at the running speed within 0.14 % of ours. With the disc and its shoulders as a solid and both ends as beams the free rotor bends at 929.3 Hz where the solid has 930.1, with 64 % of the unknowns. 100 W enter at the rim and leave at the journals: the shaft beside the disc gets 183 K warmer than they are, 182 K by two bars by hand, and the softer steel takes 2.3 % off the critical speed, 2.2 % by the change of the strain energy. That leaves 1.45 times the running speed. By hand, a disc on an even shaft without its hub, it would be 1580 rad/s.

Stages: drawing 1 s, axis and sections 3 s, rotor of beams 30 s, rotor of tetrahedra 317 s, whirl in CalculiX 39 s, beams joined to a solid disc 24 s, heat 1 s, warm rotor 68 s, spin and heat 10 s.

## D7. Camera arm

density → surface → patches → solid with exact bores → correction → FreeCAD reads it, Netgen meshes it, NGSolve calculates it.

The first drawing of this arm was wrong, and every target was kept with it: the holes of its bolts went through the whole block, and their walls held the arm up to the lug. All programs had been given the same supports and agreed on a part 14 times stiffer than any body of its volume can be. The holes end in their bosses now, with space for heads and tools before them, and target T14 compares with that least, by a formula. The solid of 1708 faces is as stiff as the density that it comes from (0.1 % less), and moving its free surface by its own energy takes 11 % off the compliance at equal mass: 38.5 N mm for both loads, 8.2 times the least. Netgen and NGSolve, from the STEP file, have the compliances within 0.3 % and the first frequency, 4600 Hz, within 0.1 %. An arm of the same 53 g as somebody would draw it by hand, a plate with a web and a flange, gives 2.6 times as much. The STEP file of the arm has 11 MB and is made by the script; the kept document of FreeCAD holds the same solid.

Stages: densities 42 s, smooth field 143 s, CAD solid, corrected by its mechanics 1916 s, mechanics of the final part 396 s, in FreeCAD 12 s, in Netgen and NGSolve 163 s, a plain arm of the same mass 6 s.

## D8. A spring clip that has to hold but not too hard

document → tolerances of sizes and faces → large deflections → probability of a miss → robust sizes → document → NGSolve with large deflections.

The lightest clip that takes no notice of tolerances, 1.28 mm thick and 9.0 mm wide, lies on the lower limit of its force: half of its parts would miss a limit, and 15 of 32 that were drawn and calculated one by one do. With three standard deviations of room from each of the three limits the thickness becomes 1.34 mm. That costs 1.7 % of mass; none of 32 parts misses a limit, and the fitted surface gives a probability between 0.17 and 0.21 %. A form error of the faces of 8 µm scatters the force 0.6 times as much as the sizes do. NGSolve, where the large deflections are written out a second time, finds 36.06 N for the 36.00 N here.

Stages: the document, drawn by FreeCAD 2 s, the drawn clip is mounted 46 s, clips all over the range 496 s, the lightest clip, without and with tolerances 43 s, parts drawn from the tolerances, one by one 830 s, the robust clip, back in FreeCAD 12 s, faces that are not flat 149 s, Netgen and NGSolve on the robust STEP file 14 s.
