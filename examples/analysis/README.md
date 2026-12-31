# Analysing a part from one file

```bash
python -m toporlogy analyse examples/analysis/lug.yaml --check    # mesh it, name its faces, look for missing supports
python -m toporlogy analyse examples/analysis/lug.yaml            # solve it
python -m toporlogy analyse --keys load                           # what a load can be; without a word: every entry
```

A run writes a folder with `report.html` (the deformed part to turn and to point at, verdicts, load cases, reactions, remarks about the model, what is known about the method), `results.json` with every number, and `fields.vtu` for ParaView. Exit code 1 means that something needs a look: a limit that fails or cannot be decided, an error in the model. Exit code 2 means that there is nothing to calculate yet: the lines above it name the place in the file and what is expected there.

<img src="../../docs/assets/analysis_flange.png" width="720" alt="Report of the flange: two limits passed, and the part coloured by von Mises stress, largest next to a bolt hole.">

| File | What it shows | Cells | Outcome |
|---|---|---|---|
| [`lug.yaml`](lug.yaml) | drawing pushed up, pin load, load combination, natural frequencies | 1 488 T10 | passes, reserve factor 1.26 |
| [`bracket.yaml`](bracket.yaml) | plane part with a fillet; mesh refined until the errors are below 2 % | 552 T6 | **fails** by design: 266 MPa against 200; with 9 mm instead of 6 mm it passes |
| [`hot_bracket.yaml`](hot_bracket.yaml) | conduction, convection and heat flux; the temperatures as a load; a pressure given by a formula | 459 T6 | passes |
| [`flange.yaml`](flange.yaml) | solid joined and cut from shapes, circle of holes, faces named by shapes, a moment | 16 762 T10 | passes, with remarks on coarse cells at the holes |
| [`nozzle.yaml`](nozzle.yaml) | contour with splines, turned by 30°, symmetry on both cuts, hot gas and coolant | 6 444 T10 | passes |
| [`bonded_plates.yaml`](bonded_plates.yaml) | two parts of two materials, glued where they touch, with cells that do not fit | 3 288 T10 | passes |
| [`autofrettage.yaml`](autofrettage.yaml) | body of revolution; a metal that yields; pressed to 550 MPa, released, put to work: a `history` | 32 Q9 | passes; the inside is left in compression |
| [`pressed_tube.yaml`](pressed_tube.yaml) | the same tube in service: how often its working pressure may come and go, from the stresses it really has after the pressing (`fatigue` with `states`) | 32 Q9 | passes; without the pressing it would last a third as long and fail |
| [`notched_bar.yaml`](notched_bar.yaml) | round bar with a groove, overloaded once and released; mesh refined for the whole `history` (`solve.error`) | 74 T6 | passes; the groove keeps a compressive stress of 346 MPa |
| [`thin_channel.yaml`](thin_channel.yaml) | channel of 2 mm sheet pressed on its web: buckling by bending and by twisting, with flat cells that bend like plates (part `wall`, `mesh.thin`) | 2 080 H8 | passes; it bends at 11.7 times the load and turns at 20.7 |
| [`layered_tube.yaml`](layered_tube.yaml) | tube of six carbon plies, pressed and twisted: stress along the fibres, shear between two plies, buckling (`orthotropic`, `plies`, `joint`) | 5 184 H8 | passes; it buckles at 3.9 times the load |
| [`cracked_hole.yaml`](cracked_hole.yaml) | crack of 4 mm at the edge of a bolt hole: K at its tip against the toughness (`lines`, `cracks`) | 638 T6 | passes with a reserve factor of 1.4 |
| [`growing_crack.yaml`](growing_crack.yaml) | crack of 2 mm at the edge of a bolt hole, a programme of flights: how many until the strip breaks (`growth`, a new mesh for each of 22 steps) | 676 T6 | passes; 13 900 flights, at least 13 400 |
| [`dropped_frame.yaml`](dropped_frame.yaml) | a frame with a heavy box falls flat on a hard floor with 1 m/s: stress of the blow, how long it presses, how far the box swings (`motion`, support `floor`) | 436 T6 | passes; 75.9 MPa after 0.32 ms |
| [`tapped_plate.yaml`](tapped_plate.yaml) | free plate and the records of a hammer and seven sensors (`tapped_plate.csv`, made by a program): modes with error bars, their calculated partners, one sensor held back, the stiffness that would agree (`modal_test`) | 276 H8, thin | passes; E 66.0 instead of 70 GPa |
| [`notched_beam.yaml`](notched_beam.yaml) | beam of concrete with a sawn notch, pressed down in the middle until it is broken (`breaking`, three meshes; about half a minute) | 309 T6 | passes; carries 5.18 times its load, 8.7 % open |
| [`shaken_bracket.yaml`](shaken_bracket.yaml) | instrument on an angle of sheet that is shaken by what it is bolted to, under the pull of a cable: largest acceleration of the band and the stresses at the resonances (`response`, a `mass` at a point) | 800 H8 | passes; the instrument feels 20.7 times the acceleration of the structure |
| [`bolted_joint.yaml`](bolted_joint.yaml) | bolt tightened with a torque through two plates that may part, pulled by a force: what the bolt gets of it, how much of the plates still touches (`contact`, `bolt` with a `cut`) | 1 008 T6 | passes; the bolt keeps 17.97 kN of its 18 kN, and 10 % of the plates touch |
| [`welded_panel.yaml`](welded_panel.yaml) | crooked plate with stresses along its welds, pushed over its largest load: measured shape and stresses from tables (`imperfection`, `residual`), thin cells that yield | 336 H8 | carries 511 kN, 15 % less at the end |
| [`scattered_strap.yaml`](scattered_strap.yaml) | strap with a hole whose load, thickness and yield stress scatter, the last one from a table of twelve specimens: how often it yields, and which number matters (`scatter`, `--scatter`) | 140 T6 | passes; it yields in 1 to 5 of 100 draws |
| [`rubber_bush.yaml`](rubber_bush.yaml) | rubber with large strains, a pressure that turns with its walls: a `history` with `large` | 668 T7 | passes |
| [`bridge_bearing.yaml`](bridge_bearing.yaml) | rubber with two steel plates in it under the weight of a bridge that moves sideways: a material that hardly changes its volume | 1 946 T7 | passes, reserve factor 1.46 |
| [`printed_lug.yaml`](printed_lug.yaml) | a lug of printed metal that yields earlier along the direction in which it was built (published yield stresses): `law: {type: hill}`, stresses on the plane of the layers | 412 T6 | passes, reserve factor 1.09 |
| [`strut.yaml`](strut.yaml) | slender strut with holes and a guided end: buckling factors, natural frequencies while the load acts, a limit on both | 2 142 T10 | passes; buckles at 3.6 times its load |
| [`crooked_strut.yaml`](crooked_strut.yaml) | steel strut that is 1 mm crooked: a `history` with large displacements and yielding up to 1.5 times its load | 200 Q9 | passes |
| [`inner_corner.yaml`](inner_corner.yaml) | angle bracket with an inner corner that was drawn sharp: a limit on the largest stress and one on the mean over a distance | 1438 T6 | the first limit cannot be judged |
| [`cad_bracket.yaml`](cad_bracket.yaml) | aluminium bracket from a STEP file ([`cad_bracket.step`](cad_bracket.step)), meshed by gmsh with cells that are small where the refinement wants them | 11 600 T10 | passes |
| [`rocker_arm.yaml`](rocker_arm.yaml) | steel arm with a steady and a repeated load, started and stopped every day: how many days its fillet lasts (`fatigue`, `life`) | 597 T6 | passes |
| [`chilldown.yaml`](chilldown.yaml) | aluminium bracket on a pipe that is filled with liquid nitrogen: temperatures in time (`heat.time`) and the stresses after ten seconds, with all properties from the laws of the alloy's record | 508 T6 | passes |
| [`heat_shield.yaml`](heat_shield.yaml) | heater in a closed box with a thin shield above it: radiation between faces that see each other (`room`), convection and radiation outside, heat through a joint into a cooled plate (`heat.joints`) | 1626 T6 | passes |
| [`warm_coupon.yaml`](warm_coupon.yaml) | titanium coupon with a hole that is pulled fast: first colder, then warmed by its plastic work (`history.heating`), with the balance of energy | 394 T6 | passes |
| [`clicker.yaml`](clicker.yaml) | flat arch of spring steel that clicks: its limit load, the load that is left behind it, its new shape (`beyond` in a `history`) | 826 T6 | passes |
| [`clamp.yaml`](clamp.yaml) | brittle frame with a strength in tension and another one in compression: index of failure after Mohr and Coulomb; mesh refined | 575 T6 | passes, reserve factor 1.18 |
| `nafems_*.yaml` | five public benchmarks with known answers: LE1, LE10, LE11, FV32, T4 ([results](../../docs/foundations/prereg/GA10_benchmarks.md)) | 233 to 5 382 | within 0.05 to 1.8 % of the converged values |

**What it does not do:** contact of parts that yield, move far or vibrate (of elastic parts with small displacements it does), creep, the growth of cracks in solids, vibration after a blow or under loads that do not repeat, collapse of thin shells (a buckling factor is not that). Yielding and large displacements need a `history`; a file without one stays with an elastic part and small displacements, whatever the load. The page of every run says so, too. A limit is only ever compared with the numbers of the model.

**How places are named.** `where: bore` is a side of the drawing, a face or a set of a mesh file; `where: [bore, left]` several of them. `{x: min}`, `{z: [0, 5]}`, `{x: [80, max]}` and `{set: bore, z: max}` choose by position, `{shape: {type: cylinder, …}}` takes what lies on the surface of a shape. With `units`, every value may carry one: `210 GPa`, `5 kN`, `7850 kg/m^3`. A formula such as `field: "0.2 * (30 - z)"` uses x, y, z and r in the units of the file.

## Reference

<!-- reference: begin -->
**Bold** keys are needed, the others may be left out.

### Parts

`part: {type: …}`, or `parts: {name: {type: …}, …}` with sets `name.side`.

| Type | Keys | |
|---|---|---|
| `rectangle` | **size**, **cells**, origin | regular grid of a rectangle; sides `left right bottom top` |
| `box` | **size**, **cells**, origin | regular grid of a box; faces `left right bottom top back front` |
| `drawing` | **outline**, holes, inside, marks, lines, region = part | plane part with a drawn outline, holes, regions inside, named points (`marks`) and `lines` that the cells follow (points, or a path), such as a crack |
| `extruded` | **outline**, holes, inside, marks, lines, region = part, height, n = 1, layers, start | a drawing pushed up in z; the sides keep their names, the ends are `lower` and `upper`; `layers` with own heights and regions make steps |
| `wall` | **line**, thickness, through = 1, plies, **height**, n, start | a wall of one thickness along `line`, the middle of it, pushed up in z, for profiles, tubes and curved shells: a list of points, a polyline, a path that may end anywhere, or a closed outline. `through` rows of cells through the wall, `n` along z (default: from the size). Faces `left right start end` as seen along the line, `inner outer` of a closed one, `lower upper`; a piece of the line with a name is a region with the faces `NAME.left` … |
| `revolved` | **outline**, holes, inside, marks, lines, region = part, angle = 360.0, n = 24 | a drawing in (radius, z) turned about z; the cuts are `start` and `end` |
| `solid` | **shapes**, faces, bounds, sharp = 40.0 | shapes joined and cut in order, filled with tetrahedra of one size, or with `mesh: {program: gmsh}` with cells whose size changes from place to place; `faces` names faces by shapes; edges sharper than `sharp` degrees are kept |
| `file` | **path**, scale = 1.0, names | a mesh from gmsh (.msh), Abaqus or CalculiX (.inp); `names` renames its sets |
| `step` | **path**, scale = 1.0, names | a solid of a CAD program (.step), meshed by gmsh (`pip install "toporlogy[mesh]"`). Its faces are `face1`, `face2`, …: `analyse FILE --check` lists them with their kind, size and centre, and `names: {bore: 15, holes: [11, 12]}` gives them names. Several bodies are the regions of the mesh |

### Outlines and holes

inside a drawing.

| Type | Keys | |
|---|---|---|
| `polygon` | **points**, names, radii, corners | corners in order; `names` of the sides, `radii` of round corners, `corners` names the arcs |
| `rectangle` | **lo**, **hi**, names, radii, corners | sides `bottom right top left` if not named |
| `circle` | **centre**, **radius**, name | one side |
| `ellipse` | **centre**, **semi_axes**, angle, name | one side; `angle` turns the first axis |
| `spline` | **points**, name | closed curve through the points |
| `slot` | **a**, **b**, **radius**, name | two half circles about `a` and `b` and two straight sides |
| `path` | **start**, **moves** | `moves`: `{to: [x, y]}` a line; with `centre` (and `clockwise`) or `radius` an arc; with `axes` a piece of an ellipse; with `spline: [points between]` a curve; each may have a `name` |

### Middle lines of walls

`line: …` of a part `wall`: a list of points, any outline, or.

| Type | Keys | |
|---|---|---|
| `polyline` | **points**, names, radii, corners | points in order; `names` of the pieces, `radii` of round corners, `corners` names the arcs |

### Supports

`supports: [{type: …}]`.

| Type | Keys | |
|---|---|---|
| `fixed` | **where**, components = all, name | held in all or in the named components (`x`, `yz`, …) |
| `roller` | **where**, name | held along the normal, free along the face, whatever its shape |
| `floor` | **where**, normal, gap, friction, name | a rigid plane that does not move: the face presses on it where it touches and lifts off where it is pulled; `normal` points from the plane to the part (default: against the face), `gap`: how far the plane lies below the lowest place of the face, `friction` as for a contact; `name` for a limit on its pressure |
| `springs` | **where**, normal, tangential | elastic bed, stiffness per area |
| `point` | **point**, components = all, stiffness, name | holds or springs a reference point |

### Connections

`connections: [{type: …}]`.

| Type | Keys | |
|---|---|---|
| `tie` | **from**, **to**, tol, method = mortar | glues two faces whose cells need not fit; `from` is best the smaller or finer one |
| `cyclic` | **low**, **high**, **degrees**, axis = z | one sector of a ring: `high` moves like `low`, turned |
| `contact` | **from**, **to**, name, friction, gap, within, sliding = small | two faces press on each other where they touch and part where they do not; they slide where the force along them reaches `friction` times the pressing one. `gap`: a clearance, negative an interference; faces farther apart than `within` cannot meet. `sliding: finite`: they may slide over many cells, small keeps the partners of the drawing. The same face for both: the sides of a slot that can close. Each load case and each combination is calculated for itself, the cases of a combination in the order in which they are written |
| `bolt` | **name**, between, cut, force, shortening, case, torque, diameter, nut_factor | cuts a shank between two regions, or along a line of its drawing across it (`cut`), and pulls the halves together with a `force`, a `torque` over `nut_factor` times `diameter`, or by a length; in the other load cases the shank keeps its length, and in a `history` while the factor of its force stays the same |
| `joint` | **points**, free | two of the `points` move together but for the `free` motions: `rz` is a pin along z, `[rx, ry, rz]` a ball |
| `spring` | **points**, **stiffness** | between two of the `points`, `stiffness: {ux: …, rz: …}` |

### Loads

`loads: [{type: …}]`, or load cases `loads: {name: [{type: …}], …}`.

| Type | Keys | |
|---|---|---|
| `pressure` | **where**, value, field | against the face; a number or a formula |
| `traction` | **where**, value, field | force per area as a vector; numbers or formulas |
| `force` | **where**, force, moment, about | a total force and moment about a point (default: the middle of the face), spread over the face |
| `hydrostatic` | **where**, **density**, **level**, **g**, up | pressure of a fluid with this surface level |
| `bearing` | **where**, **force** | a pin in a bore: presses on the half that faces the force |
| `gravity` | **acceleration** | weight; needs `rho` |
| `spin` | **rate**, axis = z, point | steady rotation about an axis; needs `rho` |
| `temperature` | change, field, from | a change, a formula, or `from: heat`, of heat in time `from:` a name of its report; needs `alpha` |
| `displacement` | **where**, components = all, **value**, name | moves a face by given values |
| `point` | **point**, force, moment | force and moment on a reference point |

### Laws of materials

`material: {…, law: {type: …}}`, with a section `history`.

| Type | Keys | |
|---|---|---|
| `j2` | hardening, saturation, rate | metal that yields at `yield` (of the material) by von Mises and hardens in all directions: stress = yield + hardening p + (saturation − yield)(1 − exp(−rate p)) with the plastic strain p; with `history.large` the same in large strains |
| `chaboche` | **C**, **gamma**, Q, b | metal under loads that change their sign: one backstress for each pair `C`, `gamma`, and isotropic hardening `Q` (1 − exp(−`b` p)); small strains |
| `hill` | hardening, saturation, rate, across, between, angle = 45.0, r, coefficients, axis = x, normal | metal whose yield stress depends on the direction (Hill 1948), printed or rolled: `yield` of the material along `axis`; for one that is the same all around its axis `across` it and `between`, at `angle` degrees from it; for a sheet with the given `normal` three r-values at 0, 45 and 90 degrees to the axis; or `coefficients` F, G, H, L, M, N; hardening as j2; small strains |
| `mooney_rivlin` | **C10**, C01, **kappa** | rubber: C10 (I1 − 3) + C01 (I2 − 3) + kappa/2 (ln J)^2; without `C01` neo-Hookean |
| `yeoh` | **C10**, C20, C30, **kappa** | rubber: C10 x + C20 x^2 + C30 x^3 + kappa/2 (ln J)^2 with x = I1 − 3; `C20` may be negative as long as the material does not get weaker |
| `gent` | **mu**, **Jm**, **kappa** | rubber that locks at I1 − 3 = Jm |
| `arruda_boyce` | **mu**, **N**, **kappa** | rubber of chains with N links |
| `ogden` | **mu**, **alpha**, **kappa** | rubber: a sum of powers of the stretches |

### Heat

`heat: {boundaries: [{type: …}], source, reference}`; faces without an entry are insulated.

| Type | Keys | |
|---|---|---|
| `temperature` | **where**, value, field, name | holds the temperature |
| `convection` | **where**, **h**, **ambient**, name | heat `h` (ambient − T) per area |
| `flux` | **where**, value, field, name | heat per area into the part |
| `radiation` | **where**, **emissivity**, **surroundings**, name | heat `emissivity` sigma (`surroundings`^4 - T^4) per area, absolute temperatures, from large surroundings; needs `units` |
| `room` | **faces**, surroundings, name | faces that see each other, each {`where`, `emissivity`}, with what stands between them; they close a room, or their openings show the `surroundings` |

### Limits

`limits: [{stress: von_mises, upper: …}]`; verdict PASS, FAIL or UNVERIFIED.

| Type | Keys | |
|---|---|---|
| `stress` | **stress**, **upper**, safety = 1.0, average, direction, where, region, cases | `von_mises`, `tresca`, `max_principal` (the largest tension), `min_principal` (the largest compression), `mean` of the three normal stresses or a component (their magnitude); `normal` and `shear` act on the plane with the normal `direction`, a layer or a joint; `where` or `region` leave out places where the stress has no finite value, and with `average: distance` the mean of the stress over the material within that distance is judged |
| `strain` | **strain**, **upper**, safety = 1.0, where, region, cases | `plastic`: the equivalent plastic strain at the times of the history |
| `failure` | **failure**, safety = 1.0, where, region, cases | how close the material is to its own `strength`, 1 where it fails: `von_mises` and `tresca` (metals that yield; `yield` if there is no `strength`), `max_principal` and `mohr_coulomb` (brittle), `drucker_prager` and `raghava` (pressure helps); UNVERIFIED without the strengths |
| `displacement` | **displacement**, **upper**, safety = 1.0, where, cases | `size`, `x`, `y` or `z` (their magnitude) |
| `frequency` | **frequency**, **lower** | number of the mode and its lowest allowed frequency |
| `response` | **response**, watch, stress, **upper**, safety = 1.0 | name of an entry of the section `response`: the largest amplitude in its band at the place `watch`, or the largest `stress: von_mises` |
| `motion` | **motion**, watch, stress, **upper**, safety = 1.0 | name of an entry of the section `motion`: the largest `stress: von_mises` of the whole motion, or the largest displacement or speed of what it follows (`watch`) |
| `buckling` | **buckling**, **lower** | load case of the section `buckling` and the smallest factor that is allowed; the limit counts for its first factor |
| `breaking` | **breaking**, **lower**, safety = 1.0 | load case of the section `breaking` and the factor of its loads that the part has to carry; UNVERIFIED while the answer still changes with the width of the crack by more than there is to spare |
| `life` | **life**, **lower**, safety = 1.0, where, region | name of a programme of the section `fatigue` and how often it must be borne at least (`lower`), `safety` times as often with a scatter factor; UNVERIFIED where the answer needs the life curve beyond its data |
| `growth` | **growth**, **lower**, safety = 1.0 | name of an entry of the section `growth` and how many programmes the crack must take at least (`lower`), `safety` times as many; PASS needs them without the effect of overloads and inside the data of the law |
| `modal_test` | **modal_test**, **within**, mac = 0.9, first | name of an entry of the section `modal_test`: every measured mode (the `first` n) has a calculated one whose frequency lies `within` this share of it and whose shape has at least this `mac` |
| `temperature` | **temperature**, upper, lower, where | `max`, `min` or `mean`; of heat in time the largest or smallest of all steps |
| `crack` | **crack**, **upper**, safety = 1.0, cases | K = sqrt(E' G) of all modes at the worst place of a front against the toughness `upper` (such as 30 MPa*m^0.5); UNVERIFIED where the faces press on each other or the plastic zone is not small |
| `joint` | **joint**, **between**, **upper**, safety = 1.0, average, cases | between two regions that touch, such as two plies: `shear` along their face or `normal` to it (what pulls it open), from the forces that they put on each other; where the joint ends at the surface it has no finite value, a mean over a distance (`average`) has |
| `contact` | **contact**, upper, closed, friction_used, safety = 1.0, cases | of a connection `contact`: the largest pressure (`upper`), the least share of the area that has to stay `closed`, or the largest share of the friction that may be used (`friction_used`, 1 slides) |
| `bolt` | **bolt**, **tension**, shear, safety = 1.0, cases | of a connection `bolt`: `tension` and `shear` that its shank bears; index (V/shear)^2.5 + (N/tension)^1.5 of NASA-STD-5020B for a shank in the shear plane, bending left out and told |
| `line` | **line**, stress = von_mises, take = linear, **upper**, safety = 1.0, cases | from one side of a wall to the other: its `membrane` part, or `linear` (membrane and bending, the larger end); also beside a sharp corner |

### Results

`results: [{displacement: x, where: …}]`.

| Type | Keys | |
|---|---|---|
| `displacement` | **displacement**, where, at, take = max, name | `take`: `max`, `min` or `mean` |
| `stress` | **stress**, average, direction, where, at, region, take = max, name | as for limits; `at`: the nearest node |
| `strain` | **strain**, where, at, region, take = max, name | `plastic`, as for limits |
| `failure` | **failure**, where, at, region, take = max, name | the index, as for limits |
| `reaction` | **reaction**, about, name | force and moment of a support |
| `point` | **point**, name | motion of a reference point |
| `temperature` | **temperature**, where, at, name | `max`, `min` or `mean`, of heat in time at every time of the report |
| `section` | **section**, **normal**, up, about, region, name | what passes through the cut at a point with a normal: N, V, M in the plane, N, Vy, Vz, T, My, Mz in space (y is the part of `up` across the normal), N of a body of revolution; moments about the centroid or `about`; `region`: only there |
| `line` | **line**, stress = von_mises, name | from one side of a wall to the other: membrane, membrane with bending, and all of the stress at both ends; `through`, `along` and `across`: normal stresses in the axes of the line |
| `joint` | **joint**, **between**, average, name | `shear` or `normal` between two regions, as for limits |
| `crack` | **crack**, name | K_I, K_II, K_III and K of all modes at the worst place; along the whole front in results.json |
| `contact` | **contact**, name | of a connection `contact`: the force that presses, friction and the share of it that is used, the largest pressure and its place, the share of the area that touches |
| `bolt` | **bolt**, name | of a connection `bolt` where its shank is cut: tension, shear, bending, torsion, shortening |

### Goals of the refinement

`solve: {error: 0.01, goal: {displacement: y, where: tip}}`; `error` is then the relative error of this number, estimated with a second solution.

| Type | Keys | |
|---|---|---|
| `displacement` | **displacement**, **where**, case | mean over the face `where`; a point has no such estimate |
| `reaction` | **reaction**, **along**, case | the force of a support |
| `point` | **point**, **motion**, case | `ux` … `rz` of a reference point |
| `stress` | **stress**, region, case | mean over the part or a `region` |

### Mesh, material and the rest

| Section | Keys | |
|---|---|---|
| `mesh` | size, element, near, growth = 0.3, arc, layers = 2.0, min_angle = 28.0, program, thin | `size` of the cells; `element`: T3, T6, Q4, Q9 in the plane, T4, T10, H8 in space; `near: {side: size}`: finer there; `growth`: how fast cells become larger away from it; `arc`: largest angle of a cell on an arc in degrees; `layers` of cells through a thin wall; smallest angle of the triangles; `program: gmsh` for solids of simple shapes; `thin: true`: H8 cells that bend like a plate or a shell, one or a few through the wall, however thin it is |
| `material` | E, nu, rho, alpha, yield, k, c, law, orthotropic, strength, fatigue, growth, fracture, catalog, card, at, basis = A | Young's modulus, Poisson's ratio, density, thermal expansion, yield stress (only compared with the result, or where the `law` yields), conductivity `k`, specific heat `c`; several: `materials: {region: {…}}`. `k`, `c`, `alpha`, `E` and `yield` may depend on temperature: `{table: [[20 degC, 160 W/m/K], …]}`, straight between the pairs, or `{law: "@al_6061_t6.k"}` from a record; `k` may be one number for every axis. `catalog: al_6061_t6` takes them from a record with sources (`python -m toporlogy materials`), `at: 77 K` those that are known at that temperature, `basis: B` the B-basis strengths |
| `strength` | tension, compression, basis | of a material: `tension` and `compression` where it fails, both positive; `basis` in words (tabulated minimum, mean of tests, …) is repeated in the report |
| `life curve` | strength, life, k, range, cycles, amplitude, **mean**, ultimate, endurance, source | `material: {…, fatigue: {…}}`: the amplitude `strength` of a fully reversed stress is borne `life` cycles, `k` is the exponent of the line, `range` where it is known; or the measured points `cycles` and `amplitude`. `mean`: what a mean stress does, `goodman` or `gerber` with the `ultimate` strength, `swt` or `none`; `endurance`: an amplitude without damage as long as no cycle is above it |
| `fatigue` | **blocks**, stress = worst | `fatigue: {name: {blocks: […]}}`: a programme that comes again until the part fails; `stress`: `normal`, `shear` (twice, as in a bar in tension) or the `worst` of both, on the worst plane |
| `block` | cycles = 1.0, loads, file, states | of a programme: `cycles` times through the states of `loads: {case: [0, 1], other: 1}` (factors of load cases or combinations), of a table in a `file` whose first line names the cases, or of `states`: times of the report of a `history`, or load cases as they are, where stresses do not add |
| `growth law` | **rate**, **at**, **m**, **range**, gamma = 1.0, threshold, toughness, forman, source | `material: {…, growth: {…}}`: a cycle whose stress intensity goes from 0 to `at` lengthens a crack by `rate`; `m` is the slope, `range` the two ends of what was measured, `gamma` Walker's exponent for cycles that do not begin at 0, `threshold` the range below which nothing grows, `toughness` where the part breaks, `forman`: faster and faster towards it |
| `growth` | **crack**, **programme**, until, step, retardation | `growth: {name: {crack: …, programme: …}}`: how a crack that is a line of points in a drawing grows under a programme of the section `fatigue`: the crack becomes longer by `step` at a time, each time with a new mesh, until it has grown by `until` or the part breaks |
| `retardation` | **exponent**, yield, zone | of `growth`: after an overload the crack grows slower in its plastic zone (Wheeler): `exponent` from tests, `yield` stress, `zone` = its length over (K_max / yield)^2 |
| `modal test` | **kind**, **data**, time, frequency, **forces**, **sensors**, measures = acceleration, taps, noise, **band**, most = 20, hold_out = (), update, trust = 0.005, source | `modal_test: {name: {kind: measured, data: tap.csv, time: t, …}}`: records (`time`, with `taps` or `noise`) or responses (`frequency`) of a vibration test; its modes in the `band` and their calculated partners, `hold_out`: sensors that are only predicted, `update: {material.E: 0.1}`: numbers of this file that may move so that the frequencies agree, with the share by which each is not known, `trust`: the same for a calculated frequency |
| `taps` | **length**, decay, level = 0.2 | of a `modal_test`: `length` of the time after a blow that is used, `decay`: a window that falls to 1/e in that time, `level` of the largest force at which a blow is seen |
| `noise` | **length**, overlap = 0.5, estimator = H1, window = hann | of a `modal_test`: `length` of a segment, their `overlap`, the `window`, the `estimator` H1 or H2 |
| `sensors` | **at**, **along**, column, unit | of a `modal_test`: `sensors: {a1: {at: [x, y, z], along: -z, unit: m/s^2}}` and `forces` in the same way; the `column` of the data has the name of the sensor if none is given |
| `points` | **where**, at, rigid = True, mass, inertia | `points: {name: {where: face, at: [x, y, z]}}` carries loads and supports; with `rigid: false` the face may deform and the point follows in the mean; `mass`, and `inertia` about it along the axes, for what is fastened there and not drawn: it swings and weighs with the part |
| `heat` | boundaries, joints, source, reference, start, time | see above; `reference`: the temperature without stress; `start`: the temperature at the time 0 |
| `time` | **step**, **report** | of `heat`: `time: {step: 0.5 s, report: {warm: 10 s, end: 5 min}}` follows the temperatures from `start` through the times of the report; the boundaries act from the first moment on |
| `joints` | **from**, **to**, **h**, name | of `heat`: heat `h` (difference of the temperatures) per area across the faces `from` and `to` of parts that touch; their meshes need not match |
| `source` | value, field, region | heat made per volume |
| `cracks` | face, between, where, radii | by name: a `face`, that is one of the `lines` of a drawing or a named side of a region in it, or the face `between` two regions, where its places lie in the ranges `where: {x: [0, 10]}`. The cells are opened there; `NAME_a` and `NAME_b` are its faces, b the upper one. `radii` of the rings around the front (default: four, up to six cells wide) |
| `layers` | **height**, n = 1, regions, angle, name | of an extruded part, from below; with an `angle` (degrees from x towards y) a layer turns the directions of its material, and with a `name` it is a region of its own |
| `plies` | **thickness**, angle, n = 1, name | of a part `wall`, in place of `thickness`: from the face `right` to `left`, in a closed wall from `inner` to `outer`; `angle` in degrees from z towards the direction of the line, `n` rows of cells; each is a region (`ply1`, … without a `name`) |
| `orthotropic` | **E**, **nu**, **G**, alpha, axis, normal | of a material with directions of its own (fibres, grain, rolled sheet), in place of `E`, `nu` and `alpha`: `E` (E1, E2, E3), `nu` (nu12, nu13, nu23; nu12 = -e2/e1 when pulled along 1), `G` (G12, G13, G23), `alpha` along 1, 2, 3. In plies 1 is turned by their angle and 3 goes through the wall; elsewhere 1 is `axis` (default x) and 3 `normal` (default z) |
| `history` | loads, **step**, smallest, **report**, large, beyond, heating | loads that come and go, with laws that yield or stretch far: a `course` for every load case, the largest `step` of time and the `smallest` after a step that failed, the times to `report` by name; `large`: large displacements. Thin walls stay `mesh.thin`; a wall that yields needs two or more of them across |
| `course` | ramp, hold, table | the factor of a load case over time: from 0 to 1 until `ramp`, always there with `hold: true`, or straight lines through the pairs `[time, factor]` of `table` |
| `heating` | share, kelvin = True, together | of `history`: the work of the part heats it, and the section `heat` (with `start` and `reference`, without `time`) goes along in every step. `share`: the part of the plastic work that becomes heat, one number or one per material; without it what the law loses. `kelvin: false` leaves out that a pulled part gets colder; `together`: both fields at once instead of in turns |
| `beyond` | case, **displacement**, points = 40 | of a `history`: after its last time the other loads stay, the factor of the load `case` is found, and the part is followed over its limit load until a node has moved by `displacement`, in about `points` points |
| `modes` | **number**, under | natural frequencies: `modes: 4`, or with `under` a load case or combination that acts all the time; every material needs `rho` |
| `response` | name, load, base, **from**, **to**, under, damping, loss, **watch**, points = 200 | `response: [{load: push, from: 10, to: 500, damping: 0.02, watch: […]}]`: the loads of the case (or combination) `load` swing as F cos(2 pi f t), or with `base` in place of it all supports; `under`: loads that act all the time. `damping`: part of the critical damping of every mode, or `loss`: loss factor, one or material → number, which couples the modes. `points` of the curve |
| `base` | **along**, **acceleration** | of a `response`: the supports move together `along` an axis with this amplitude of the `acceleration`; accelerations of the part are absolute then, displacements and velocities relative to the supports |
| `watch` | name, at, point, **along**, take = displacement | of a `response`: the motion of the node nearest to `at`, or of a `point`, `along` an axis; `take`: `displacement`, `velocity` or `acceleration`; its largest amplitude in the band is enclosed by bounds |
| `motion` | **until**, step, velocity, loads, start, restitution, damping, watch, steps = 200000 | `motion: {drop: {velocity: [0, -3 m/s], until: 2 ms, step: 1 us}}`: the part falls, is struck, or is let go from the state at rest under a load case (`start`), and is followed step by step; `velocity` of the whole part or of regions, `loads`: load case → `ramp`, `hold` or `table` over the time, `restitution`: share of its speed that a node keeps when it meets a face (0 for a body that is drawn), `steps`: the most that are allowed; without `step` a wave crosses the smallest cell in one |
| `motion damping` | **ratio**, **at** | of a `motion`: `damping: {ratio: 0.02, at: 1 kHz}`, a part of the critical damping at one frequency that grows in proportion to the frequency |
| `motion watch` | name, at, point, **along**, take = displacement | of a `motion`: the node nearest to `at`, or a `point`, `along` an axis; `take`: `displacement` or `velocity` |
| `buckling` | case, held, modes = 2 | `buckling: [{case: push}]`: factors at which the load `case` (or combination) buckles the part, smallest first, `modes` of them; `held`: a case that acts with its full size from the start |
| `fracture` | **strength**, **energy**, source | `material: {…, fracture: {strength: 3 MPa, energy: 0.1 N/mm}}`: a brittle material cracks where its largest principal stress reaches the `strength`, and the crack takes this `energy` per area |
| `breaking` | case, width, first, until = 0.02 | `breaking: [{case: pull}]`: the loads of the `case` grow until the part is broken; what it carries, how much stiffness is left on the way. `width` of the crack in the mesh, small beside the part; `first`: the width to begin with; `until` this share of the stiffness is left |
| `imperfection` | case, held, shape = 1, size, file, where, factor = 1.0 | `imperfection: [{case: push, size: 0.5 mm}]`: the part deviates from the drawing by its buckling shape number `shape` under the load `case` (with `held` acting), `size` where it moves most, negative to the other side; or as it was measured, `{file: scan.csv, where: outside}`: a table with the places x, y, z and the ways dx, dy, dz, or the way n along the normal of the face `where`, or nothing else, which is a scan of that face; all `factor` times. For a `history` with `large` |
| `residual` | file, region, factor = 1.0, xx, yy, zz, yz, xz, xy | stresses that are in the part before the loads of a `history`: `residual: [{file: weld.csv}]`, a table with the places (a missing one does not matter) and the stresses xx to xy, or numbers for a `region`; all `factor` times. The part finds its balance with them first |
| `scatter` | samples = 200, seed, probability = 0.05, values, correlation, table | which numbers of the file scatter; with `analyse FILE --scatter` the whole file is run `samples` times and every limit may be missed with a `probability` at most. `values: {material.E: {normal: [210 GPa, 6 GPa]}}`: the place of a number, with mean and standard deviation (`normal`, `lognormal`) or `uniform: [low, high]`; `correlation: [{between: [place, place], value: 0.3}]`; `table`: from specimens |
| `specimens` | **file**, **columns**, unit, like = normal | of `scatter`, `table: {file: specimens.csv, columns: {material.yield: Rp02}}`: one line for each specimen, normal or `like: lognormal`; the draws are like the next specimen, so few of them scatter more; `unit: {material.yield: MPa}` says what the columns are in |
| `solve` | method = auto, error, peak, goal, rounds = 12, max_cells = 200000, dilatation = auto | `error` and `peak`: refine until the estimated energy error, and the change of the largest stress that the limits ask for, are this small; with a `history` the whole history again on finer meshes until the error of every state is; `goal`: refine for one number instead; `method`: auto, direct or iterative; `dilatation`: `auto` lets all points of a cell change their volume together where the material hardly changes it (nu from 0.45 on, rubber) or flows, `full` nowhere, `projected` everywhere |
| `output` | folder = runs, vtu = True, report = True, points, store | folder of the runs, file for ParaView, HTML page; `points`: also `points.npz` with the stresses at the integration points as they were calculated; `store`: also `results.h5` with all fields, their units and their origin, for results that are too large for the memory (needs h5py) |

### Assumptions

Every report says what its calculation takes for granted. Some of it the program calculates, the rest it cannot know. A reason can be given for these, and is printed with the result: `assumptions: {rigid_supports: the wall is 200 mm of concrete}`.

| Name | What it says | |
|---|---|---|
| `small_displacements` | The part moves so little that equilibrium can be written for its shape as drawn. | calculated |
| `linear_elastic` | The material is linear elastic. | calculated |
| `dead_loads` | Loads keep their size and direction while the part moves. | calculated |
| `quasi_static` | The loads grow so slowly that inertia does not matter. | for you to judge |
| `linear_vibration` | The motion is so small, and the damping such, that the response is proportional to the load. | for you to judge |
| `small_displacements_in_motion` | While it moves the part turns so little that forces and stiffness do not change their directions. | calculated |
| `impact_law_of_the_nodes` | A node that meets another face keeps the given share of its speed (Newton's law of impact). | for you to judge |
| `uncoupled_damping` | Damping does not couple the modes: every point of a mode moves in phase with the others or against them. | calculated |
| `one_damping_for_all_modes` | Every mode has the same damping ratio or loss factor. | for you to judge |
| `supports_move_alike` | All supports have the same motion. | for you to judge |
| `coulomb_friction` | Friction has one coefficient, the same at rest and in motion, and does not wear. | for you to judge |
| `torque_makes_the_force` | The force in a bolt is its torque over the nut factor and the diameter. | for you to judge |
| `rigid_supports` | Supports do not give way, and what is held is held all over its face. | for you to judge |
| `stress_free_start` | The part is free of stress before it is loaded. | for you to judge |
| `no_new_contact` | Faces that do not touch at the start do not touch later, and what is tied stays together. | for you to judge |
| `plane_state` | The model lies in a plane: nothing changes, or nothing is held, across it. | for you to judge |
| `perfect_shape` | The part has exactly the shape of the drawing, and the loads act exactly where the file puts them. | for you to judge |
| `straight_before_it_buckles` | The part is linear elastic, and moves little, before it buckles. | calculated |
| `isotropic_stiffness` | The stiffness is the same in all directions. | for you to judge |
| `constant_properties` | Stiffness, expansion and strength are the same at all temperatures that occur. | for you to judge |
| `free_faces_at_the_corner` | The faces at a corner are free, or a plane of symmetry lies beside it. | for you to judge |
| `one_material_within_the_distance` | One material fills the distance over which the stress is averaged. | for you to judge |
| `isotropic_hardening` | Hardening forgets its direction: the yield surface grows and does not move. | for you to judge |
| `small_strains` | Strains are small against one, so their elastic, plastic, thermal and creep parts add up. | calculated |
| `steady_heat` | The temperatures do not change with time any more. | for you to judge |
| `boundaries_from_the_start` | Boundaries act from the first moment on and do not change. | for you to judge |
| `no_latent_heat` | Nothing melts, freezes or boils. | for you to judge |
| `constant_heat_properties` | Conductivity, heat transfer and expansion do not depend on the temperature. | for you to judge |
| `fixed_share_of_the_work` | A fixed part of the plastic work becomes heat. | for you to judge |
| `work_warms_nothing` | The work of the history does not warm the part. | calculated |
| `grey_diffuse_faces` | Faces send and reflect heat evenly in all directions, and their emissivity is one number. | for you to judge |
| `clear_between_faces` | What is between faces that see each other lets the heat through and sends none. | for you to judge |
| `joint_conducts_evenly` | Heat passes a joint with one conductance everywhere, whatever the pressure. | for you to judge |
| `elastic_cycles` | The stresses of the cycles are elastic: fatigue of many cycles. | calculated |
| `miner` | Damages add up, and the order of the loads does not count (Miner's rule). | for you to judge |
| `plane_of_the_material` | The normal stress, or twice the shear stress, of a plane of the material counts against a curve from bars in tension. | for you to judge |
| `programme_repeats` | The programme of loads comes again without end. | for you to judge |
| `small_scale_yielding` | The metal yields only in a zone around the tip of the crack that is small against the crack and the material around it. | calculated |
| `closed_faces_are_free` | The faces of the crack do not press on each other. | calculated |
| `crack_is_long` | The crack is long beside the grains of the metal, as those were with which its law was measured. | for you to judge |
| `law_of_this_sheet` | The law of crack growth was measured on this metal, with this thickness, temperature and environment. | for you to judge |
| `cycles_grow_alone` | Every cycle grows the crack as if the ones before it had not been there. | for you to judge |
| `overload_slows_in_its_zone` | An overload slows the crack inside its plastic zone, by the ratio of the zones to a power (Wheeler). | for you to judge |
| `straight_softening` | A crack that opens carries less and less, along a straight line, until it has taken its energy. | for you to judge |
| `one_strength` | The strength is the same everywhere in the part. | for you to judge |
| `cracked_stays_soft` | Material that was cracked is soft under pressure, too. | for you to judge |
<!-- reference: end -->

Shapes of a `solid` part: `box`, `ball`, `cylinder`, `capsule`, `halfspace`, `prism`, `slot`, `cone`, `torus`, `extruded` and `revolved` drawings, `surface` (an STL file); made from others: `moved`, `turned`, `mirrored`, `scaled`, `repeated`, `grown`, `hollow`, `blended`, `group`; `op: cut` takes away, `op: intersect` keeps what is common. `python -m toporlogy list shape` prints their keys.
