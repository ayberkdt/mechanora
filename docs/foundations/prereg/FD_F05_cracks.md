# FD_F05 — Cracks in parts, and K_I, K_II, K_III along their fronts

Task F05 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G2). Base commit `de41c3a` and the commit after it. Limits below were written before the first run of the tests.

**Need.** The library had the J-integral and K_I, K_II at the tip of a straight crack in a plane mesh, for a crack cut by hand along y = const, and nothing in space: no mode III, no curved front, and no crack in a part from a file. The plan asks for one response of a crack tip, the energy it sets free, and contour diagnostics.

**Method.** `fem/mesh/crack_front.py`. Any set of facets inside a mesh is opened (nodes split by the groups of cells that stay joined). In space the interaction integral over a tube around the front, for any plane crack with a front of any shape; in the plane the integrals that were there. For a curved front the auxiliary field is made compatible and its missing equilibrium is counted, and the stresses that it leaves on the faces of the crack and on the surface at the ends of the front are taken off. A drawing can have open `lines` that the cells follow, so that a crack may begin at a side. In a file `cracks: {name: {face: line}}` or `{between: [region, region]}`; results and limits `{crack: name}`. The limit compares √(E′G) of all modes with the toughness and gives no verdict if faces press on each other or the plastic zone is not small.

**Considered and not used:** crack closure in space (needs equal cells before and behind the front; kept in `crack_closure.py` for the specimens); quarter-point cells (a mesh that depends on the crack, for a gain of one or two per cent); extended elements (another set of unknowns for every load, support and result).

**Sources.** Rice 1968 (not read), Shih, Moran and Nakamura 1986 (abstract): the form of the integral over a domain. The interaction with an auxiliary field, its terms at curved fronts and at surfaces were derived here. The exact round crack under shear is the limit of the elliptic one that He and Hutchinson 2000 quote (seen in a search result). The polynomial of the edge crack and the closed forms are from memory, as in the tests of the plane integral.

**Known before this commit.** While it was written: blocks with the exact field of one mode on their sides gave K within 2.5 % at every node (T10 of an eighth of the crack) and a radius dependence below 0.6 %; a round crack under tension 0.98 to 1.03, under shear within 3 % of the largest value with cells of 0.25 and 0.15 of its radius. Two terms were missing first and were found by these trials: at the ends modes II and III mixed (0.77 of the other mode), and K_II around the round crack was wrong altogether and depended on the radius. Not tried: pressure on the faces, energies, lines in drawings, everything from a file.

| ID | Check | Limit | Reason |
|---|---|---|---|
| CF1 | number of nodes that split, fronts, their normals and directions; cracks inside, from a side, through | exact | counting |
| CF2 | exact fields of one mode on a block: K of three modes at all nodes, radius, J against K | 0.03; 2 %; 5 % | a coarse mesh; what it gave in the trials |
| CF3 | round crack: tension, pressure on its faces, shear; every radius, all nodes but the ends | 5 % of the largest K; radii within 2 % | the plan's 5 %; the body ends at five radii, which is about 1 % |
| CF3 | control: without the term on the faces of the crack | K_II changes with the radius by more than half of itself | it must be seen that the term matters |
| CF4 | edge crack in a block: energy of three lengths against J and K along the front | 2 %; 4 % | a difference of energies needs no field at the crack |
| CF5 | edge crack over 0.3 of a strip, from a file | 1 % | the polynomial is right to 0.5 % |
| CF6 | crack at 45 degrees from a file: K_I and K_II at both tips | 2 % | endless plate; the sides are 14 half lengths away |
| CF7 | buried ellipse from a file, K_I along the front against the exact one; verdicts of a pressed crack, a tough and a brittle material | 6 % | cells of half the short axis; the body ends at 7 half axes |
| CF8 | units with half powers; refusals | exact | reading |
| CF9 | lines in drawings: length, nothing opened, refusals | exact | counting |

**Falsifiers.** K that changes with the radius by more than a few per cent. A wrong sign in CF6. Energies in CF4 that do not agree with J.

**What the tests can show.** Closed forms and an energy balance. Not a measurement, no growth of cracks (F06), no plasticity at the tip.

**Not here.** Cracks between different materials, in rubber, in histories, in bodies of revolution as sections, curved crack faces, contact of the faces.
