# FD_H03 — heat between faces that see each other, and across joints

Task H03 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G4). Limits below were written before the first run of the tests.

**Need.** `HeatModel` holds temperatures and cools by a film. Above a few hundred degrees, in a vacuum and between hot parts that do not touch, heat goes as radiation, from one face to the other and past what stands between them. Parts that touch had to share their nodes, which is a joint without any resistance.

**What was there.** `core/heat_transfer.py` has closed view factors, the contour integral for polygons and an enclosure of faces with one temperature each; they are used here. `fem/steady_heat.py` radiates from a regular grid to one surrounding temperature, with weights for the density of a design; it knows no general mesh and no exchange between faces.

**Method.** `fem/mesh/radiation.py`. View factors from every facet: the exact factor from a point to a polygon, integrated over the facet; the contour integral for close pairs that are free; in the plane every direction goes to the first facet that it meets, exactly; in space the hidden part of a pair is measured by lines between the points of both rules. Reciprocity is imposed as the mean, the rows of a closed room by scaling A F from both sides. Grey diffuse radiosity per facet, with T⁴ as its mean over the facet, so the heat of a closed room adds up to zero exactly. The Newton method of `NonlinearHeat` gets the exact dense block of the faces. `HeatModel.radiation`, `.enclosure`, `.joint`; `heat.boundaries: radiation, room` and `heat.joints` in analysis files; a table of view factors, conductors and joints in the report.

**Sources.** Radiosity, reciprocity, the string rule of Hottel and the conductors of a network are textbook heat transfer (Howell, Siegel and Mengüç; Modest), from memory, not read. The factor from a point to a polygon is Lambert's formula, derived in the module notes by the angles between the edges. The value 927.0 K of the NAFEMS test T2 is from memory and agrees with the equation of the slab, which is solved in the test.

**Known before this commit.** Nothing of the new code was run but the import and the type checker. The references of `tests/toporlogy/_radiation_references.py` were not run either.

| ID | Check | Limit | Reason |
|---|---|---|---|
| RD1 | plane strips, 10 facets each: opposite, shifted, with a common edge (strings); past a thin strip between them | 1e-3 | the plan asks for 2 % in the flux |
| RD2 | unit squares, 4 × 4 facets, quadrilaterals and triangles: opposite at 1 and 0.25, at a right angle with a common edge | 1e-3 | closed forms |
| RD3 | unit squares with a thin square between them, 8 × 8 facets | 2 % | lines through a shadow edge hit or miss |
| RD4 | L-shaped room in the plane, boxes of H8 and of distorted T4 cells: rows and reciprocity after the correction; before it | 1e-12; 5 % and less with smaller facets | the plan wants the tolerance declared |
| RD5 | two grey plates with open sides against the integral equation, ε = 0.8/0.3, 1/1, 1/0.05: 8 and 32 facets; order for the grey pair | 2 % (the plan's), 0.1 %; 1.8 | one radiosity per facet is of second order in the total |
| RD6 | tube in a tube with conduction in both walls, 48 facets around; the outer face sees itself past the inner one, 1 − r₁/r₂; a cube in a room | 2 % (the plan's); 1 %; 1e-12 | closed forms; from a convex body everything meets the room |
| RD7 | slab with one radiating face (NAFEMS T2) against its equation and 927.0 K, in kelvin and in degrees Celsius; thin fin to space at 0 K against its first integral | 1e-9, 0.1 K, 1e-8 K; 1e-3 | linear temperature; the fin is not quite one-dimensional |
| RD8 | a body that cools to space in time: temperature against the closed form, and the error that the history tells | 1 %; 20 % of it | first order in time |
| RD9 | tangent against differences | 1e-6 | central differences |
| RD10 | a block in a closed box without any other boundary: heat lost in the history, final temperature | 1e-5 (the plan's); 1e-3 | nothing leaves |
| RD11 | two slabs and two tubes with a joint, meshes that do not match: temperatures, heat, step, resistance | 1e-9; 1e-5 | linear and logarithmic temperatures |
| RD12 | same mesh as the grid code; irregular triangles against scikit-fem | 1e-8 K | the same equations in another code |
| RD13 | cube of six faces: conductors against the exchange of isothermal faces; against the lumped enclosure, black and grey | 1e-10; 0.2 % and 2 % | the lumped one has one radiosity per face |
| RD14 | CalculiX with cavity radiation, two plates of H8 cells, sides open to 300 K: temperatures of the faces | 2 % of the drop | another team's view factors |
| RD15 | example file: heat made is heat that leaves, the lid is cooler with a shiny shield, assumptions, report, the same in metres and kelvin | 1e-6; sign; 1e-6 K | a file that works |
| RD16 | refusals: a room with a hole, emissivity, below absolute zero, a facet twice, body of revolution, faces apart, no units | as said | no silent answers |

**Falsifiers.** RD10: any loss above rounding. RD5: an order of one. RD14: a difference that does not get smaller than the 2 %.

**What the tests can show.** That the equations of grey diffuse faces are solved. No experiment is compared, and an emissivity from a table is often 10 to 50 % off for a real surface.

**Not here.** Mirrors, colours, sunlight as a beam, gases that take part, bodies of revolution whose faces see each other, radiation through openings of one part of the model into another room, contact conductance that follows the pressure (`core/heat_transfer.contact_conductance` gives one number for it).

## Result

Runs: `docs/olcumler/fd_h03_ilk_kosu.txt` (first), then the corrections below. First run: 14 passed, 4 failed. No limit was changed.

**What the first run corrected in the code.** A joint between two meshes that do not match was integrated at the points of one of them, and the temperatures were off by 3e-3 K where they are linear (RD11, 4e-7 in the heat). It is integrated over the pieces that the facets of both cut out of each other now, with the code that ties already use.

**Faults of the tests.** RD6: the rings were turned inside out. RD12: the triangles were moved by more than their size. RD15: a key of the example was wrong; its corners were rounded afterwards, and because the arcs were forgotten in the list of the faces the room had four holes. The program said so: 13 % of the view from one facet met nothing.

| ID | Measured | Verdict |
|---|---|---|
| RD1 | 2e-16 without anything between, also at the common edge; past a strip 1.6e-5 and 9e-6 | met |
| RD2 | 2.1e-7 at most | met |
| RD3 | 0.03 % with 8 × 8 facets, 0.08 % with 4 × 4 | met |
| RD4 | 1e-12 after the correction; before it 1.6e-4 and 4.5e-5 with four times the facets, 5e-7 and 4e-8 for boxes | met |
| RD5 | 8 facets 0.071 and 0.12 %, 32 facets 4.5e-5 and 7.6e-5; order 1.998; black 3e-16 | met |
| RD6 | heat 5.4e-5 with 12, 3e-6 with 48 facets around; 0.375000 for 0.375; cube 1e-15 | met after the correction of the test |
| RD7 | 927.004 K for 927.0 K, equation 2e-15; the same in Celsius; fin 3.2e-5, tip 0.0018 K of 528 K | met |
| RD8 | 1.88 K of 1200 K with 100 steps; told 1.86 K | met |
| RD9 | 2.3e-11 | met |
| RD10 | 4.6e-15; final temperature 1.6e-10 K | met |
| RD11 | 3e-12 K; tubes 2.6e-7 | met after the correction |
| RD12 | grid 1.1e-13 K; scikit-fem 8.5e-13 K | met after the correction of the test |
| RD13 | 7e-16; black 2e-9, grey 1.9 % | met |
| RD14 | 906.64 and 418.21 °K for 906.70 and 418.32 in CalculiX: 0.12 % of the drop | met |
| RD15 | 600 000 made and lost; lid 87.9 °C with the shiny shield, 50 degrees more with a black one; metres and kelvin 5e-13 K | met after the correction of the example |
| RD16 | as said | met |

**Tolerance of the view factors**, which the plan wants declared: after the correction both rules hold to 1e-12. What the correction took away is in `raw` and in the report; an analysis warns above 5 % and refuses above 25 %.

**Falsifiers.** None spoke.

**State of H03.** The criteria of the plan are met: power of a closed room 5e-15 (1e-5), flux of two plates 0.07 to 0.12 % with eight facets (2 %). NOT VERIFIED: any experiment.
