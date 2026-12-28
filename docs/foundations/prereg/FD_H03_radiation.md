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
