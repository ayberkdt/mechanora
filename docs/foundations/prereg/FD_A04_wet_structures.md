# FD_A04 — structures and the fluid beside them, transmission, and both in time

Tasks A04, A05 and H05 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G4). Limits below were written before the first run of the tests.

**Need.** The sound field of FD_A01 knows walls that are rigid, lined or moved. A wall that gives way under the pressure, the mass that water adds, and what gets through a panel need the structure in the same equations.

**Method.** `fem/mesh/vibroacoustics.py`, module notes. One matrix of the wet faces, integrated over the faces of the fluid and with the motion of the structure at these points, stands in both equations, so meshes need not match and what one side gives the other one gets. Natural frequencies of both together are counted through the inertia of a symmetric matrix that depends on the frequency. In time the pressure is the derivative of a potential; the coupling is then skew and the trapezoidal rule keeps the energy. For H05 the plan leaves the choice between slow flow and acoustic loading: this is the acoustic one, solved at once and in turns by two solvers that know only their half.

**Sources.** The equations, the count and the factor of a plain round are derived in the module notes. That plain rounds fail for heavy fluids is widely reported (Causin, Gerbeau and Nobile 2005, from memory, not read); the factor is tested here. References of the tests are written in `tests/toporlogy/_wet_references.py` from the physics: slabs and layers along a line, a hinged plate over a box as a double series with the count of Wittrick and Williams, a breathing ball with spherical Bessel functions, Korteweg's speed with the thick wall of Lamé, the piston in a wall with J₁ (textbook formulas from memory, each a closed form that an error of either side would show).

**Known before this commit.** Nothing of the module was run but the import. The double series was run alone to see that it has converged (42.464, 124.405, 253.467 Hz) and to keep the frequencies of the response away from resonances.

| ID | Check | Limit | Reason |
|---|---|---|---|
| VA1 | slab on springs before a closed tube, air and water, equal and unequal meshes: displacement, pressure, three natural frequencies | 1 % | tighter than the plan's 3 %, closed form |
| VA2 | flexible wall over a box of water: five natural frequencies and the pressure at three places for four frequencies, equal and unequal meshes; the same in space with shell elements, four frequencies | 1 %, 2 %; 3 % for the shell | plan 3 %; linear cells of the fluid and shells beside each other in space |
| VA3 | ledger with force, loss, lining, drum: rest; power through the wet face from both sides; force and moment of the fluid on the wall from both meshes | 1e-10 | an identity; the plan asks for 1e-5 |
| VA4 | very light fluid: natural frequencies of the structure alone, sound of a wall that is moved | 1e-6 | the coupling has to vanish |
| VA5 | hollow ball in the sea, pressure inside, 300 and 700 Hz: motion, power, pressure 30 m away | 2 %, 3 %, 3 % | closed form with added mass and radiation; the plan's 3 % |
| VA6 | ring in a narrow ring of water: added mass over own mass, 0.5 and 3 | 1 % | closed form for a fluid that cannot be compressed |
| VA7 | in a cycle: rounds that are put together against the solution at once; plain rounds fail for the ratio 3 with the predicted growth, and come through for 0.5 | 1e-6; 5 % of the growth | the same equations; ω² m_a/abs(k − ω² m) |
| VA8 | in time: the factor of a plain round for steps of 2 and 0.5 ms and mass ratios 0.5 and 2; the second one ends with NotCoupled; rounds that are put together against the solution at once | 5 % of the factor; 1e-6 | the claim that no step is small enough |
| VA9 | loss of one and of two walls at a right angle, six frequencies from 50 to 1000 Hz: mass law, exact layers | 1 dB; 0.1 dB | the plan's 1 dB; closed form |
| VA10 | insertion loss equals transmission loss before an endless tube, not before a closed one | 0.1 dB; at least 3 dB apart | the two definitions |
| VA11 | piston in a wall, ka = 1 and 3: radiation efficiency, directivity, pressure on the axis | 1 %; 0.01 of the largest; 1 % | closed form |
| VA12 | band of two halves, 20 and 40 dB: the sum of the powers; bands that are not covered are left out; table with units | 0.01 dB | a mean of decibels would give 30 |
| VA13 | push on a slab before endless water: velocity, pressure at three places over time; order in the step; energy; residuals | 1 %, 2 %; 1.8; 1e-10; 1e-10 | closed form with a kink at the front; second order |
| VA14 | pipe of steel full of water: three natural frequencies; sudden flow: pressure, arrival of the front, motion of the wall; energy | 1 %; 2 %, 2 %, 3 %; 1e-10 | Korteweg with the thick wall; long waves only |
| VA15 | wall between two rooms of water, three frequencies, against NGSolve with cells of order 4 | 1 % | another team's code, equations written a second time |
| VA16 | refusals | as said | no silent answers |

**Falsifiers.** VA3: any rest above rounding. VA6 and VA8: a ratio of masses that does not come back. VA8: a factor that falls with the step.

**What the tests can show.** That the equations of linear sound and a linear structure are solved together. No measurement is compared: not of a transmission loss, nor of a structure in water.

**Not here.** Flow, waves on a free surface, sound at an angle to a wall (field incidence), porous fillings, leaks, a mesh of the fluid that moves, analysis files.

## Added after the first run, before its own first run

The first run (`docs/olcumler/fd_a04_ilk_kosu.txt`) showed that VA13 is badly made for an order: a push that comes at once lets the slab ring and sends a kink through the water. One more check was written for that:

| ID | Check | Limit | Reason |
|---|---|---|---|
| VA17 | the slab of VA13 under a smooth push of 200 µs: velocity and pressure at 0, 0.2 and 0.5 m for steps of 8, 4 and 2 µs | 1 %; order 1.8 | closed form without a kink; second order |
