# FD_A01 — sound: cavities, absorbing walls, radiation into the open

Tasks A01, A02 and A03 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G4). Limits below were written before the first run of the tests.

**Need.** The library had no field of pressure waves at all; what it has for periodic structures are elastic waves.

**Method.** `fem/mesh/acoustics.py`, module notes. The matrices are those of heat conduction with other numbers, so elements, faces, bodies of revolution and named places are the ones that exist. New are complex impedances, a layer in which the coordinates are stretched, the ledger of the power, and the integral over the body for places beyond the mesh. Natural frequencies are counted as those of structures are.

**Sources.** The equations, the ledger, the stretched layer for boxes, circles and balls, and the integral are derived in the module notes. The idea of the layer belongs to Berenger (1994), the profile c/(L − x) to Bermúdez and others (2007), the formula for the wrong wave length of finite elements to Ihlenburg and Babuška (1997); all three from memory, not read. Each is tested here.

**Known before this commit.** Nothing was run but the import.

| ID | Check | Limit | Reason |
|---|---|---|---|
| AC1 | natural frequencies of a box (H8, T10) and a rectangle (Q9, T6), twelve each: zero first, none missing; a cube: three equal ones as one group; an open side | 1 %; 1e-3 | the plan's limit; cells of a tenth of a wave and less |
| AC2 | piston in a tube with a rigid or soft end: pressure and velocity against the closed form, order | 1 % (5 % for the velocity in the cells); 1.9 for Q4, 3.8 for Q9 | closed form; the velocity is a derivative |
| AC3 | impedance at the end, five values and one that depends on the frequency: R from the pressures at two places, absorption also from the power | 1 % | the plan's limit |
| AC4 | ledger of the power with walls, source, lining, loss and layer | 1e-10 | an identity |
| AC5 | a sphere that breathes, ka = 0.5, 2, 5, with a round border and with a layer: pressure at three places, power, pressure at 5 m | 1 % | tighter than the plan's 3 % |
| AC6 | a sphere that shakes (dipole): layer and far field; the border made for one wave has to be worse at ka = 0.5 | 1 %; three times | closed form; the control has to see the difference |
| AC7 | line source in a box with a layer of 1, 2, 4 cells, three frequencies | 3 % with four cells | the plan's limit |
| AC8 | half a sphere on a rigid floor, far field with images | 1 % | equals the whole sphere |
| AC9 | a room with a sloping wall, a lining and a vibrating floor against NGSolve with cells of order 5 | 1 % | another team's code, equations written a second time |
| AC10 | phase at the end of six waves against the estimate of the module; warning on a coarse mesh | within a factor of 2 | an estimate, not a bound |
| AC11 | from one fluid into another | 1 % | closed form |
| AC12 | levels, air, refusals | as said | definitions |

**Falsifiers.** AC4: any rest above rounding (a wrong sign somewhere). AC5 and AC7: an error that does not fall with the cells of the layer.

**What the tests can show.** That the equations are solved. No measured sound field is compared.

**Not here.** Structures that shake with the fluid (A04), transmission through panels (A05), flow, porous materials, analysis files.
