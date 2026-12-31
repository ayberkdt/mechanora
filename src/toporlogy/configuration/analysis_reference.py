"""Every entry of an analysis file with its keys, as tables (``examples/analysis/README.md``)::

    python -m toporlogy.configuration.analysis_reference --write examples/analysis/README.md

The keys come from the tables that the reader checks files with, so that the page cannot name others; the sentences are
written here, one for each entry. ``python -m toporlogy analyse --keys`` shows them in the terminal
(:func:`keys_text`), for those who have only the installed package.
"""
from __future__ import annotations

import argparse
import textwrap
from collections.abc import Mapping
from pathlib import Path

from toporlogy.configuration import analysis as A
from toporlogy.configuration.assumptions import ASSUMPTIONS, CALCULATED, OF_AN_ANALYSIS
from toporlogy.configuration.drawings import LINES, OUTLINES
from toporlogy.configuration.registry import Param
from toporlogy.configuration.values import Kind

__all__ = ["keys_text", "reference", "write_reference"]

ASSUMED = ("Every report says what its calculation takes for granted. Some of it the program calculates, the rest it "
           "cannot know. A reason can be given for these, and is printed with the result: `assumptions: "
           "{rigid_supports: the wall is 200 mm of concrete}`.")
BEGIN, END = "<!-- reference: begin -->", "<!-- reference: end -->"

SAYS: dict[str, dict[str, str]] = {
    "part": {
        "rectangle": "regular grid of a rectangle; sides `left right bottom top`",
        "box": "regular grid of a box; faces `left right bottom top back front`",
        "drawing": "plane part with a drawn outline, holes, regions inside, named points (`marks`) and `lines` that "
                   "the cells follow (points, or a path), such as a crack",
        "extruded": "a drawing pushed up in z; the sides keep their names, the ends are `lower` and `upper`; `layers` "
                    "with own heights and regions make steps",
        "wall": "a wall of one thickness along `line`, the middle of it, pushed up in z, for profiles, tubes and "
                "curved shells: a list of points, a polyline, a path that may end anywhere, or a closed outline. "
                "`through` rows of cells through the wall, `n` along z (default: from the size). Faces `left right "
                "start end` as seen along the line, `inner outer` of a closed one, `lower upper`; a piece of the line "
                "with a name is a region with the faces `NAME.left` …",
        "revolved": "a drawing in (radius, z) turned about z; the cuts are `start` and `end`",
        "solid": "shapes joined and cut in order, filled with tetrahedra of one size, or with `mesh: {program: gmsh}` "
                 "with cells whose size changes from place to place; `faces` names faces by shapes; edges sharper than "
                 "`sharp` degrees are kept",
        "file": "a mesh from gmsh (.msh), Abaqus or CalculiX (.inp); `names` renames its sets",
        "step": "a solid of a CAD program (.step), meshed by gmsh (`pip install \"toporlogy[mesh]\"`). Its faces are "
                "`face1`, `face2`, …: `analyse FILE --check` lists them with their kind, size and centre, and `names: "
                "{bore: 15, holes: [11, 12]}` gives them names. Several bodies are the regions of the mesh"},
    "outline": {
        "polygon": "corners in order; `names` of the sides, `radii` of round corners, `corners` names the arcs",
        "rectangle": "sides `bottom right top left` if not named", "circle": "one side",
        "ellipse": "one side; `angle` turns the first axis", "spline": "closed curve through the points",
        "slot": "two half circles about `a` and `b` and two straight sides",
        "path": "`moves`: `{to: [x, y]}` a line; with `centre` (and `clockwise`) or `radius` an arc; with `axes` a "
                "piece of an ellipse; with `spline: [points between]` a curve; each may have a `name`"},
    "line": {
        "polyline": "points in order; `names` of the pieces, `radii` of round corners, `corners` names the arcs"},
    "support": {
        "fixed": "held in all or in the named components (`x`, `yz`, …)",
        "roller": "held along the normal, free along the face, whatever its shape",
        "floor": "a rigid plane that does not move: the face presses on it where it touches and lifts off where it is "
                 "pulled; `normal` points from the plane to the part (default: against the face), `gap`: how far the "
                 "plane lies below the lowest place of the face, `friction` as for a contact; `name` for a limit on "
                 "its pressure",
        "springs": "elastic bed, stiffness per area", "point": "holds or springs a reference point"},
    "connection": {
        "tie": "glues two faces whose cells need not fit; `from` is best the smaller or finer one",
        "cyclic": "one sector of a ring: `high` moves like `low`, turned",
        "contact": "two faces press on each other where they touch and part where they do not; they slide where the "
                   "force along them reaches `friction` times the pressing one. `gap`: a clearance, negative an "
                   "interference; faces farther apart than `within` cannot meet. `sliding: finite`: they may slide "
                   "over many cells, small keeps the partners of the drawing. The same face for both: the sides of a "
                   "slot that can close. Each load case and each combination "
                   "is calculated for itself, the cases of a combination in the order in which they are written",
        "bolt": "cuts a shank between two regions, or along a line of its drawing across it (`cut`), and pulls the "
                "halves together with a `force`, a `torque` over "
                "`nut_factor` times `diameter`, or by a length; in the other load cases the shank keeps its length, "
                "and in a `history` while the factor of its force stays the same",
        "joint": "two of the `points` move together but for the `free` motions: `rz` is a pin along z, `[rx, ry, rz]` "
                 "a ball",
        "spring": "between two of the `points`, `stiffness: {ux: …, rz: …}`"},
    "load": {
        "pressure": "against the face; a number or a formula",
        "traction": "force per area as a vector; numbers or formulas",
        "force": "a total force and moment about a point (default: the middle of the face), spread over the face",
        "hydrostatic": "pressure of a fluid with this surface level",
        "bearing": "a pin in a bore: presses on the half that faces the force",
        "gravity": "weight; needs `rho`", "spin": "steady rotation about an axis; needs `rho`",
        "temperature": "a change, a formula, or `from: heat`, of heat in time `from:` a name of its report; needs "
                       "`alpha`",
        "displacement": "moves a face by given values", "point": "force and moment on a reference point"},
    "law": {
        "j2": "metal that yields at `yield` (of the material) by von Mises and hardens in all directions: stress = "
              "yield + hardening p + (saturation − yield)(1 − exp(−rate p)) with the plastic strain p; with "
              "`history.large` the same in large strains",
        "chaboche": "metal under loads that change their sign: one backstress for each pair `C`, `gamma`, and "
                    "isotropic hardening `Q` (1 − exp(−`b` p)); small strains",
        "hill": "metal whose yield stress depends on the direction (Hill 1948), printed or rolled: `yield` of the "
                "material along `axis`; for one that is the same all around its axis `across` it and `between`, at "
                "`angle` degrees from it; for a sheet with the given `normal` three r-values at 0, 45 and 90 degrees "
                "to the axis; or `coefficients` F, G, H, L, M, N; hardening as j2; small strains",
        "mooney_rivlin": "rubber: C10 (I1 − 3) + C01 (I2 − 3) + kappa/2 (ln J)^2; without `C01` neo-Hookean",
        "yeoh": "rubber: C10 x + C20 x^2 + C30 x^3 + kappa/2 (ln J)^2 with x = I1 − 3; `C20` may be negative as long "
                "as the material does not get weaker",
        "gent": "rubber that locks at I1 − 3 = Jm", "arruda_boyce": "rubber of chains with N links",
        "ogden": "rubber: a sum of powers of the stretches"},
    "boundary": {
        "temperature": "holds the temperature", "convection": "heat `h` (ambient − T) per area",
        "flux": "heat per area into the part",
        "radiation": "heat `emissivity` sigma (`surroundings`^4 - T^4) per area, absolute temperatures, from large "
                     "surroundings; needs `units`",
        "room": "faces that see each other, each {`where`, `emissivity`}, with what stands between them; they close a "
                "room, or their openings show the `surroundings`"},
    "limit": {
        "stress": "`von_mises`, `tresca`, `max_principal` (the largest tension), `min_principal` (the largest "
                  "compression), `mean` of the three normal stresses or a component (their magnitude); `normal` and "
                  "`shear` act on the plane with the normal `direction`, a layer or a joint; `where` or "
                  "`region` leave out places where the stress has no finite value, and with `average: distance` the "
                  "mean of the stress over the material within that distance is judged",
        "strain": "`plastic`: the equivalent plastic strain at the times of the history",
        "failure": "how close the material is to its own `strength`, 1 where it fails: `von_mises` and `tresca` "
                   "(metals that yield; `yield` if there is no `strength`), `max_principal` and `mohr_coulomb` "
                   "(brittle), `drucker_prager` and `raghava` (pressure helps); UNVERIFIED without the strengths",
        "displacement": "`size`, `x`, `y` or `z` (their magnitude)",
        "frequency": "number of the mode and its lowest allowed frequency",
        "response": "name of an entry of the section `response`: the largest amplitude in its band at the place "
                    "`watch`, or the largest `stress: von_mises`",
        "motion": "name of an entry of the section `motion`: the largest `stress: von_mises` of the whole motion, or "
                  "the largest displacement or speed of what it follows (`watch`)",
        "buckling": "load case of the section `buckling` and the smallest factor that is allowed; the limit counts for "
                    "its first factor",
        "breaking": "load case of the section `breaking` and the factor of its loads that the part has to carry; "
                    "UNVERIFIED while the answer still changes with the width of the crack by more than there is to "
                    "spare",
        "life": "name of a programme of the section `fatigue` and how often it must be borne at least (`lower`), "
                "`safety` times as often with a scatter factor; UNVERIFIED where the answer needs the life curve "
                "beyond its data",
        "modal_test": "name of an entry of the section `modal_test`: every measured mode (the `first` n) has a "
                      "calculated one whose frequency lies `within` this share of it and whose shape has at least this "
                      "`mac`",
        "growth": "name of an entry of the section `growth` and how many programmes the crack must take at least "
                  "(`lower`), `safety` times as many; PASS needs them without the effect of overloads and inside the "
                  "data of the law",
        "temperature": "`max`, `min` or `mean`; of heat in time the largest or smallest of all steps",
        "crack": "K = sqrt(E' G) of all modes at the worst place of a front against the toughness `upper` (such as 30 "
                 "MPa*m^0.5); UNVERIFIED where the faces press on each other or the plastic zone is not small",
        "contact": "of a connection `contact`: the largest pressure (`upper`), the least share of the area that has to "
                   "stay `closed`, or the largest share of the friction that may be used (`friction_used`, 1 slides)",
        "bolt": "of a connection `bolt`: `tension` and `shear` that its shank bears; index (V/shear)^2.5 + "
                "(N/tension)^1.5 of NASA-STD-5020B for a shank in the shear plane, bending left out and told",
        "joint": "between two regions that touch, such as two plies: `shear` along their face or `normal` to it (what "
                 "pulls it open), from the forces that they put on each other; where the joint ends at the surface it "
                 "has no finite value, a mean over a distance (`average`) has",
        "line": "from one side of a wall to the other: its `membrane` part, or `linear` (membrane and bending, the "
                "larger end); also beside a sharp corner"},
    "result": {
        "displacement": "`take`: `max`, `min` or `mean`", "stress": "as for limits; `at`: the nearest node",
        "strain": "`plastic`, as for limits", "failure": "the index, as for limits",
        "reaction": "force and moment of a support", "point": "motion of a reference point",
        "temperature": "`max`, `min` or `mean`, of heat in time at every time of the report",
        "section": "what passes through the cut at a point with a normal: N, V, M in the plane, N, Vy, Vz, T, My, Mz "
                   "in space (y is the part of `up` across the normal), N of a body of revolution; moments about the "
                   "centroid or `about`; `region`: only there",
        "contact": "of a connection `contact`: the force that presses, friction and the share of it that is used, the "
                   "largest pressure and its place, the share of the area that touches",
        "bolt": "of a connection `bolt` where its shank is cut: tension, shear, bending, torsion, shortening",
        "joint": "`shear` or `normal` between two regions, as for limits",
        "crack": "K_I, K_II, K_III and K of all modes at the worst place; along the whole front in results.json",
        "line": "from one side of a wall to the other: membrane, membrane with bending, and all of the stress at both "
                "ends; `through`, `along` and `across`: normal stresses in the axes of the line"},
    "goal": {
        "displacement": "mean over the face `where`; a point has no such estimate",
        "reaction": "the force of a support",
        "point": "`ux` … `rz` of a reference point", "stress": "mean over the part or a `region`"},
    "section": {
        "mesh": "`size` of the cells; `element`: T3, T6, Q4, Q9 in the plane, T4, T10, H8 in space; "
                "`near: {side: size}`: finer there; `growth`: how fast cells become larger away from it; `arc`: "
                "largest angle of a cell on an arc in degrees; `layers` of cells through a thin wall; smallest angle "
                "of the triangles; `program: gmsh` for solids of simple shapes; `thin: true`: H8 cells that bend like "
                "a plate or a shell, one or a few through the wall, however thin it is",
        "material": "Young's modulus, Poisson's ratio, density, thermal expansion, yield stress (only compared with "
                    "the result, or where the `law` yields), conductivity `k`, specific heat `c`; several: "
                    "`materials: {region: {…}}`. `k`, `c`, `alpha`, `E` and `yield` may depend on temperature: "
                    "`{table: [[20 degC, 160 W/m/K], …]}`, straight between the pairs, or `{law: \"@al_6061_t6.k\"}` "
                    "from a record; `k` may be one number for every axis. "
                    "`catalog: al_6061_t6` takes them from a record with sources (`python -m toporlogy materials`), "
                    "`at: 77 K` those that are known at that temperature, `basis: B` the B-basis strengths",
        "strength": "of a material: `tension` and `compression` where it fails, both positive; `basis` in words "
                    "(tabulated minimum, mean of tests, …) is repeated in the report",
        "life curve": "`material: {…, fatigue: {…}}`: the amplitude `strength` of a fully reversed stress is borne "
                      "`life` cycles, `k` is the exponent of the line, `range` where it is known; or the measured "
                      "points `cycles` and `amplitude`. `mean`: what a mean stress does, `goodman` or `gerber` with "
                      "the `ultimate` strength, `swt` or `none`; `endurance`: an amplitude without damage as long as "
                      "no cycle is above it",
        "fatigue": "`fatigue: {name: {blocks: […]}}`: a programme that comes again until the part fails; `stress`: "
                   "`normal`, `shear` (twice, as in a bar in tension) or the `worst` of both, on the worst plane",
        "block": "of a programme: `cycles` times through the states of `loads: {case: [0, 1], other: 1}` (factors of "
                 "load cases or combinations), of a table in a `file` whose first line names the cases, or of "
                 "`states`: times of the report of a `history`, or load cases as they are, where stresses do not add",
        "growth law": "`material: {…, growth: {…}}`: a cycle whose stress intensity goes from 0 to `at` lengthens a "
                      "crack by `rate`; `m` is the slope, `range` the two ends of what was measured, `gamma` "
                      "Walker's exponent for cycles that do not begin at 0, `threshold` the range below which nothing "
                      "grows, `toughness` where the part breaks, `forman`: faster and faster towards it",
        "growth": "`growth: {name: {crack: …, programme: …}}`: how a crack that is a line of points in a drawing "
                  "grows under a programme of the section `fatigue`: the crack becomes longer by `step` at a time, "
                  "each time with a new mesh, until it has grown by `until` or the part breaks",
        "retardation": "of `growth`: after an overload the crack grows slower in its plastic zone (Wheeler): "
                       "`exponent` from tests, `yield` stress, `zone` = its length over (K_max / yield)^2",
        "modal test": "`modal_test: {name: {kind: measured, data: tap.csv, time: t, …}}`: records (`time`, with `taps` "
                      "or `noise`) or responses (`frequency`) of a vibration test; its modes in the `band` and their "
                      "calculated partners, `hold_out`: sensors that are only predicted, `update: {material.E: 0.1}`: "
                      "numbers of this file that may move so that the frequencies agree, with the share by which each "
                      "is not known, `trust`: the same for a calculated frequency",
        "taps": "of a `modal_test`: `length` of the time after a blow that is used, `decay`: a window that falls to "
                "1/e in that time, `level` of the largest force at which a blow is seen",
        "noise": "of a `modal_test`: `length` of a segment, their `overlap`, the `window`, the `estimator` H1 or H2",
        "sensors": "of a `modal_test`: `sensors: {a1: {at: [x, y, z], along: -z, unit: m/s^2}}` and `forces` in the "
                   "same way; the `column` of the data has the name of the sensor if none is given",
        "points": "`points: {name: {where: face, at: [x, y, z]}}` carries loads and supports; with `rigid: false` the "
                  "face may deform and the point follows in the mean; `mass`, and `inertia` about it "
                  "along the axes, for what is fastened there and not drawn: it swings and weighs with the part",
        "heat": "see above; `reference`: the temperature without stress; `start`: the temperature at the time 0",
        "time": "of `heat`: `time: {step: 0.5 s, report: {warm: 10 s, end: 5 min}}` follows the temperatures from "
                "`start` through the times of the report; the boundaries act from the first moment on",
        "heating": "of `history`: the work of the part heats it, and the section `heat` (with `start` and `reference`, "
                   "without `time`) goes along in every step. `share`: the part of the plastic work that becomes heat, "
                   "one number or one per material; without it what the law loses. `kelvin: false` leaves out that a "
                   "pulled part gets colder; `together`: both fields at once instead of in turns",
        "joints": "of `heat`: heat `h` (difference of the temperatures) per area across the faces `from` and `to` of "
                  "parts that touch; their meshes need not match",
        "source": "heat made per volume",
        "cracks": "by name: a `face`, that is one of the `lines` of a drawing or a named side of a region in it, or "
                  "the face `between` two regions, where its places lie in the ranges `where: {x: [0, 10]}`. The cells "
                  "are opened there; `NAME_a` and `NAME_b` are its faces, b the upper one. `radii` of the rings "
                  "around the front (default: four, up to six cells wide)",
        "layers": "of an extruded part, from below; with an `angle` (degrees from x towards y) a layer turns the "
                  "directions of its material, and with a `name` it is a region of its own",
        "plies": "of a part `wall`, in place of `thickness`: from the face `right` to `left`, in a closed wall from "
                 "`inner` to `outer`; `angle` in degrees from z towards the direction of the line, `n` rows of cells; "
                 "each is a region (`ply1`, … without a `name`)",
        "orthotropic": "of a material with directions of its own (fibres, grain, rolled sheet), in place of `E`, `nu` "
                       "and `alpha`: `E` (E1, E2, E3), `nu` (nu12, nu13, nu23; nu12 = -e2/e1 when pulled along 1), "
                       "`G` (G12, G13, G23), `alpha` along 1, 2, 3. In plies 1 is turned by their angle and 3 goes "
                       "through the wall; elsewhere 1 is `axis` (default x) and 3 `normal` (default z)",
        "history": "loads that come and go, with laws that yield or stretch far: a `course` for every load case, the "
                   "largest `step` of time and the `smallest` after a step that failed, the times to `report` by name; "
                   "`large`: large displacements. Thin walls stay `mesh.thin`; a wall that yields needs two or more "
                   "of them across",
        "beyond": "of a `history`: after its last time the other loads stay, the factor of the load `case` is found, "
                  "and the part is followed over its limit load until a node has moved by `displacement`, in about "
                  "`points` points",
        "course": "the factor of a load case over time: from 0 to 1 until `ramp`, always there with `hold: true`, or "
                  "straight lines through the pairs `[time, factor]` of `table`",
        "modes": "natural frequencies: `modes: 4`, or with `under` a load case or combination that acts all the time; "
                 "every material needs `rho`",
        "response": "`response: [{load: push, from: 10, to: 500, damping: 0.02, watch: […]}]`: the loads of the case "
                    "(or combination) `load` swing as F cos(2 pi f t), or with `base` in place of it all supports; "
                    "`under`: loads that act all the time. `damping`: part of the critical damping of every mode, or "
                    "`loss`: loss factor, one or material → number, which couples the modes. `points` of the curve",
        "base": "of a `response`: the supports move together `along` an axis with this amplitude of the "
                "`acceleration`; accelerations of the part are absolute then, displacements and velocities relative to "
                "the supports",
        "watch": "of a `response`: the motion of the node nearest to `at`, or of a `point`, `along` an axis; `take`: "
                 "`displacement`, `velocity` or `acceleration`; its largest amplitude in the band is enclosed by "
                 "bounds",
        "motion": "`motion: {drop: {velocity: [0, -3 m/s], until: 2 ms, step: 1 us}}`: the part falls, is struck, or "
                  "is let go from the state at rest under a load case (`start`), and is followed step by step; "
                  "`velocity` of the whole part or of regions, `loads`: load case → `ramp`, `hold` or `table` over the "
                  "time, `restitution`: share of its speed that a node keeps when it meets a face (0 for a body that "
                  "is drawn), `steps`: the most that are allowed; without `step` a wave crosses the smallest cell in "
                  "one",
        "motion damping": "of a `motion`: `damping: {ratio: 0.02, at: 1 kHz}`, a part of the critical damping at one "
                          "frequency that grows in proportion to the frequency",
        "motion watch": "of a `motion`: the node nearest to `at`, or a `point`, `along` an axis; `take`: "
                        "`displacement` or `velocity`",
        "buckling": "`buckling: [{case: push}]`: factors at which the load `case` (or combination) buckles the part, "
                    "smallest first, `modes` of them; `held`: a case that acts with its full size from the start",
        "fracture": "`material: {…, fracture: {strength: 3 MPa, energy: 0.1 N/mm}}`: a brittle material cracks where "
                    "its largest principal stress reaches the `strength`, and the crack takes this `energy` per area",
        "breaking": "`breaking: [{case: pull}]`: the loads of the `case` grow until the part is broken; what it "
                    "carries, how much stiffness is left on the way. `width` of the crack in the mesh, small beside "
                    "the part; `first`: the width to begin with; `until` this share of the stiffness is left",
        "imperfection": "`imperfection: [{case: push, size: 0.5 mm}]`: the part deviates from the drawing by its "
                        "buckling shape number `shape` under the load `case` (with `held` acting), `size` where it "
                        "moves most, negative to the other side; or as it was measured, `{file: scan.csv, where: "
                        "outside}`: a table with the places x, y, z and the ways dx, dy, dz, or the way n along the "
                        "normal of the face `where`, or nothing else, which is a scan of that face; all `factor` "
                        "times. For a `history` with `large`",
        "residual": "stresses that are in the part before the loads of a `history`: `residual: [{file: weld.csv}]`, a "
                    "table with the places (a missing one does not matter) and the stresses xx to xy, or numbers for "
                    "a `region`; all `factor` times. The part finds its balance with them first",
        "scatter": "which numbers of the file scatter; with `analyse FILE --scatter` the whole file is run `samples` "
                   "times and every limit may be missed with a `probability` at most. `values: {material.E: {normal: "
                   "[210 GPa, 6 GPa]}}`: the place of a number, with mean and standard deviation (`normal`, "
                   "`lognormal`) or `uniform: [low, high]`; `correlation: [{between: [place, place], value: 0.3}]`; "
                   "`table`: from specimens",
        "specimens": "of `scatter`, `table: {file: specimens.csv, columns: {material.yield: Rp02}}`: one line for each "
                     "specimen, normal or `like: lognormal`; the draws are like the next specimen, so few of them "
                     "scatter more; `unit: {material.yield: MPa}` says what the columns are in",
        "solve": "`error` and `peak`: refine until the estimated energy error, and the change of the largest stress "
                 "that the limits ask for, are this small; with a `history` the whole history again on finer meshes "
                 "until the error of every state is; `goal`: refine for one number instead; `method`: auto, direct or "
                 "iterative; `dilatation`: `auto` lets all points of a cell change their volume together where the "
                 "material hardly changes it (nu from 0.45 on, rubber) or flows, `full` nowhere, `projected` "
                 "everywhere",
        "output": "folder of the runs, file for ParaView, HTML page; `points`: also `points.npz` with the stresses "
                  "at the integration points as they were calculated; `store`: also `results.h5` with all fields, "
                  "their units and their origin, for results that are too large for the memory (needs h5py)"},
}
HEADS = {
    "part": ("Parts", "`part: {type: …}`, or `parts: {name: {type: …}, …}` with sets `name.side`"),
    "outline": ("Outlines and holes", "inside a drawing"),
    "line": ("Middle lines of walls", "`line: …` of a part `wall`: a list of points, any outline, or"),
    "support": ("Supports", "`supports: [{type: …}]`"),
    "connection": ("Connections", "`connections: [{type: …}]`"),
    "load": ("Loads", "`loads: [{type: …}]`, or load cases `loads: {name: [{type: …}], …}`"),
    "law": ("Laws of materials", "`material: {…, law: {type: …}}`, with a section `history`"),
    "boundary": ("Heat", "`heat: {boundaries: [{type: …}], source, reference}`; faces without an entry are insulated"),
    "limit": ("Limits", "`limits: [{stress: von_mises, upper: …}]`; verdict PASS, FAIL or UNVERIFIED"),
    "result": ("Results", "`results: [{displacement: x, where: …}]`"),
    "goal": ("Goals of the refinement", "`solve: {error: 0.01, goal: {displacement: y, where: tip}}`; `error` is then "
             "the relative error of this number, estimated with a second solution"),
}


def _keys(table: Mapping[str, Param]) -> str:
    def one(p: Param) -> str:
        if p.required:
            return f"**{p.name}**"
        return p.name if p.default in (None, [], "", 0.0) else f"{p.name} = {p.default}"
    return ", ".join(one(p) for p in table.values())


def reference() -> str:
    """The tables as Markdown. Bold keys are needed; the others show their default if they have one."""
    tables = {**A.TABLES, "outline": OUTLINES, "line": LINES, "limit": A.LIMITS, "result": A.RESULTS,
              "goal": A.GOALS}
    out = ["**Bold** keys are needed, the others may be left out."]
    for kind, (title, how) in HEADS.items():
        out += ["", f"### {title}", "", f"{how}.", "", "| Type | Keys | |", "|---|---|---|"]
        out += [f"| `{name}` | {_keys(keys)} | {SAYS[kind][name]} |" for name, keys in tables[kind].items()]
    out += ["", "### Mesh, material and the rest", "", "| Section | Keys | |", "|---|---|---|"]
    out += [f"| `{name}` | {_keys(keys)} | {SAYS['section'][name]} |" for name, keys in A.SECTIONS.items()]
    out += ["", "### Assumptions", "", ASSUMED, "", "| Name | What it says | |", "|---|---|---|"]
    out += [f"| `{a}` | {ASSUMPTIONS[a].says} | {'calculated' if a in CALCULATED else 'for you to judge'} |"
            for a in OF_AN_ANALYSIS]
    return "\n".join(out) + "\n"


def _says(p: Param) -> str:
    """A key with what it takes, for the terminal."""
    plain = {float: "a number", int: "a whole number", bool: "true | false", list: "a list", str: "a text"}
    kind = p.type.says() if isinstance(p.type, Kind) else plain.get(p.type, "")
    if p.name in ("where", "from", "to", "low", "high") and not kind:
        kind = "a place"
    start = "" if p.required or p.default in (None, [], "") else f" (else {p.default})"
    unit = f" [{p.unit}]" if p.unit else ""
    return f"{p.name}{'*' if p.required else ''}: {kind or 'see the sentence above'}{unit}{start}"


def keys_text(word: str = "") -> str:
    """The same for the terminal, with ranges and units: all entries, or those of which the name, the section or the
    keys contain ``word``. ``*``: needed."""
    tables = {**A.TABLES, "outline": OUTLINES, "line": LINES, "limit": A.LIMITS, "result": A.RESULTS,
              "goal": A.GOALS, "section": A.SECTIONS}
    heads = {**HEADS, "section": ("Mesh, material and the rest", "`mesh: {size: …}`, `material: {E: …}`, …")}
    out = []
    for kind, (title, how) in heads.items():
        rows = {n: t for n, t in tables[kind].items() if not word or word.lower() in (n, kind, kind + "s", *t)}
        if rows:
            out += ["", f"{title.upper()}   {how}".replace("`", "")]
        for name, table in rows.items():
            out += [f"  {name}", *textwrap.wrap(SAYS[kind][name].replace("`", ""), 108, initial_indent=" " * 6,
                                                subsequent_indent=" " * 6)]
            out += [f"        {_says(p)}" for p in table.values()]
    names = [a for a in OF_AN_ANALYSIS if not word or word.lower() in ("assumption", "assumptions", a)]
    if names:
        out += ["", "ASSUMPTIONS   assumptions: {rigid_supports: \"why it holds here\", ...}"]
        out += [f"  {a}: {ASSUMPTIONS[a].says}" for a in names]
    text = "\n".join(out[1:])
    for a, b in (("…", "..."), ("→", "->"), ("−", "-")):                     # a console may have no such letters
        text = text.replace(a, b)
    return text


def write_reference(path: Path, write: bool = True) -> bool:
    """Put the tables between the two marks of a page. Returns whether they were up to date."""
    text = path.read_text(encoding="utf-8")
    head, rest = text.split(BEGIN)
    new = f"{head}{BEGIN}\n{reference()}{END}{rest.split(END)[1]}"
    if write and new != text:
        path.write_text(new, encoding="utf-8", newline="\n")
    return new == text


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--write", metavar="PAGE", type=Path, required=True)
    print("up to date" if write_reference(p.parse_args().write) else "written")
