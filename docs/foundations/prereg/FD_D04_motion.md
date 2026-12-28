# FD_D04 — parts in motion that hit something

Task D04 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** Contact existed for parts at rest (T03), motion existed only as a sum of modes without contact (D01). A part that falls, bounces or is struck could not be calculated, and nothing could stand on a floor that only pushes.

**Method.** `fem/mesh/motion.py`, module notes: the unknowns of a step are velocities and impulses, not forces (Moreau, Jean); the mean of both ends of the step, Newton's restitution at every node that meets a face, a linear complementarity problem over the closed gaps. The balance of energy of the step holds to the last digit; a gap that was opening when it is closed again is given restitution 1, so that an impact never adds energy. `ElasticModel.floor`: a rigid plane as a contact pair whose master does not move. Section `motion`, support `floor` and a limit `motion` in analysis files; every motion is run with the step of the file and with twice that step, and the difference goes into the uncertainty of the verdict.

**Sources.** Moreau 1988, Jean 1999: from memory, not read. The balance of energy, the rule for opening gaps and the bound of the depth are derived in the module notes. St Venant's solution for bars that hit is derived from the waves (d'Alembert).

**Known before this commit.** Trials: the bar on a rigid wall (impulse over 2mv 0.989, 0.993, 0.996 with 50, 100, 200 cells; end of contact 1.010, 1.010, 1.005 of 2L/c; mean force 1.0000 of ρcAv; energy closed to 6e-13; 0.6 % lost with 100 cells). A strip lifted from a floor: the closed share is 0.6058 of the strip where beam theory says 0.60. The example with its box glued on as something rigid: the largest stress lies at the end of the rigid face and grows with every refinement (85.9, 104, 158 with cells of 5, 2.5 and 1.25 mm), so the example holds the box softly now (75.9, 75.2, 80.8). Not tried in any form: MO1 to MO6, MO8 to MO11, MO13 to MO15, MO17, MO18.

| ID | Check | Limit | Reason |
|---|---|---|---|
| MO1 | a clamped bar let go in two of its modes, 180 steps: against the closed solution of the scheme, cos(k·2 arctan(ωh/2)) | 1e-8 | the same recurrence, solved by hand |
| MO2 | a bar let go in the shape sin(πy/2L), three step lengths: order against cos(ωt); size of the error | 2 ± 0.05; 10 % from ωt(ωh)²/12 | the phase error of the scheme |
| MO3 | damping given at twice the frequency of a mode: motion against the closed solution with half the ratio; a body that flies freely keeps its speed | 1e-3; 1e-12 | phase error 3e-4 at this step; rigid motion has no strain rate |
| MO4 | restitution 1 between two planes, more than 20 impacts at each, 3000 steps: total energy | 1e-9 | exact balance, rounding of 3000 solutions |
| MO5 | twelve random cases (restitution 0, 1 and between, damping, gaps, loads): the loss never falls; balance; depth; momentum against the printed forces | 1e-11 of the energy; 1e-9; h times the largest speed; 1e-10 | derived in the module notes |
| MO6 | a rigid body falls and keeps 0.8 of its speed: heights of the next three flights against 0.8²ᵏ H, steps of 1/500 and 1/2000 of the fall | 4h/t summed over the impacts | an impact is seen up to a step too early or too late |
| MO7 | a bar on a rigid wall, 100 cells, restitution 0: mean force ρcAv; impulse 2mv; contact 2L/c; loss | 1 %; −2 % to 0.5 %; −1 % to 2 %; 1 % | St Venant; trials |
| MO8 | a bar of length L hits one of length 2L: force ρcAv/2; the short one keeps, the long one gets | 1 %; 2 % of mv | St Venant |
| MO9 | the same small matrices followed from event to event with their modes, impacts and contact under weight: difference at the end with the finest step; with the coarsest one | 1 %; at least twice as large | another method in time, exact but for the events |
| MO10 | a rigid body with nine places of contact lands and stays: at rest, force = weight, impulse = momentum + weight × time; random singular problems | 1e-9; conditions to 1e-9 | the impulses are not unique, their sum is |
| MO11 | a heavy point glued on as rigid and softly: kinetic energy of a uniform velocity | 1e-12 | ½(m + M)v² |
| MO12 | a strip whose end is lifted from the floor: height against q s⁴/(24 EI); place where it leaves; reaction | 3 %; 1.5 cells; 1e-9 | beam theory, slender 100:1 |
| MO13 | a cylinder on a rigid plane: largest pressure; width; reaction | 2 %; one cell; 1e-3 | Hertz; T03 had 0.4 % with two bodies |
| MO14 | a block pushed along a floor with friction: 0.9 μW is held by the shear forces, 1.1 μW is refused | 1e-9; as said | Coulomb |
| MO15 | a cantilever of linear tetrahedra shaken by a load that goes up and down, 100 steps, against CalculiX (`*DYNAMIC`, α = 0): every node, every step | 1e-3 of the largest | the same scheme in another team's code |
| MO16 | the example: kinetic energy at the start against the drawing; verdicts; page; a weight that has no state at rest | 2e-3; as said | — |
| MO17 | a beam let go from its state under a load: strain energy ½Fu; period of its first mode; never higher than at the start | 1e-3; 2 %; 2 % | the shape is not one mode alone |
| MO18 | the change with twice the step against the error that is left (a run with an eighth of the step) | error at most twice the change + 0.2 % (stress 0.5 %) | first order: error and change are equal |
| MO19 | friction, moved supports, no density, faces in each other, unknown loads, too many steps, nothing that moves | refused with a reason | — |

**Falsifiers.** MO5: a loss that falls by more than rounding; MO9: an error that does not fall with the step; MO15: a difference above 1 %.

**What the tests can show.** That the equations are solved, for elastic bodies whose faces meet where they were drawn. Whether a real body follows Newton's law of impact, and with which number, no test here can show; no measured drop was compared.

**Not here.** Friction during a motion, yielding, large turns, faces that meet somewhere else than at the start, explicit steps for long wave calculations, sound.
