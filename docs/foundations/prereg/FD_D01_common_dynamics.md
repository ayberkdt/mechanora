# FD_D01 — natural frequencies and frequency responses on the common model

Task D01 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Base commit: that of [C07](FD_C07_interface_map.md). Limits below were written before the first run of the tests.

**Need.** The modal analysis with its proof ([DY8](DY8_modal_analysis.md)) and the frequency responses with their bounds ([DY11](DY11_frequency_response.md)) took grids, meshes and shells whose supports hold single unknowns. Ties, reference points, hinges, oblique rollers and beams were refused, a preload was known to one method of the part model alone, and an analysis file could not ask for a response.

**Method.** `StructuralModel` carries the elimination u = T z of the conditions and the groups of its unknowns, so that everything on top of it (modes with their count, masses, responses, resonances, random vibration) takes any `LinearStructure`. `stability.vibrating` is a part under load, K + K_σ; `Frame.stiffness_of_tension` the same for beams, ∫ N/A ∫_A |∂u_across/∂x|² dA dx with the motions of the member. The analysis file has a section `response`: loads or supports that swing, `under` loads that stay; damping as a ratio of every mode, one loss factor, or one for each material; the largest amplitude in the band enclosed; the stresses at the resonances at the worst instant of the cycle.

**Sources.** Closed forms of the Bernoulli beam: roots of cos βL cosh βL = 1, and of the cantilever with a mass at its tip, 1 + cos x cosh x + (M/m) x (cos x sinh x − sin x cosh x) = 0 (textbook; derived again). CalculiX 2.21: `*FREQUENCY`, `*STEADY STATE DYNAMICS`, `*MODAL DAMPING`, run here. Nothing new was read.

**Known before this commit.** Trials: a free beam of 16 members gives 26.6627 and 39.9838 Hz (closed form 26.6681, 40.0021); beams under tension from −0.9 to 3 times the buckling load agree with √(1 + N/N_cr) to 1e-4; the part with a point and a mass has the frequencies of `ElasticModel.modes`; CalculiX gives 584.5929 Hz for a cantilever that has 584.5927 here. No test was run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| VR1 | free beam in space: six rigid motions, then bending in both planes, against the closed form; masses: rigid motions carry all of it, the others none | 0.2 %; 1e-6 | rotary inertia is worth 0.02 to 0.1 % here and is not in the closed form |
| VR2 | pinned beam under N = −0.9 … 3 N_cr, two frequencies against √(1 + N/(n² N_cr)); the load at which the first one vanishes | 0.1 %; 0.1 % | the same |
| VR3 | cantilever with a mass at the tip, 0.5 and 2 times its own: Frame against the closed form, and a solid with a reference point against the Frame | 0.1 %; 1 % | the plan; the solid is a coarse mesh |
| VR4 | part with a tie of two meshes, a point with a mass, an oblique roller: frequencies against `ElasticModel.modes`, free and under load | 1e-7 | two solutions of one eigenproblem |
| VR5 | the same part, two forces and two places: responses from 6 modes against direct solutions, 40 frequencies: inside the bound, and over the largest; reciprocity | bound; 1 %; 1e-9 | the plan |
| VR6 | CalculiX, same mesh of T10: 6 frequencies; response of the tip with 2 % damping from the same 12 modes; frequencies under a load that stretches | 1e-4; 0.1 %; 0.1 % | the plan asks for 1 % |
| VR7 | mass on a light block that shakes with its support: transmissibility against the oscillator, and its largest value | 0.1 % | the block has 1e-6 of the mass |
| VR8 | two materials with loss factors 0.001 and 0.2: small model against direct solutions; modal answers are refused; peak against the energies of the first mode | 1e-4; refused; 5 % | weak coupling |
| VR9 | square plate of thin cells on simple supports, 5 frequencies against the plate theory | 1 % | the plan; a/h = 100 |
| VR10 | the largest amplitude of a file against a sweep of 4000 frequencies: never below it, never above by more than | 0.5 % | half width of the peak over 200 steps |
| VR11 | the instant of the largest stress against 720 instants of the cycle | 1e-4 | (π/720)² / 2 = 1e-5 |
| VR12 | what files are refused, with the place in the file; verdicts of limits | as said | — |

**Falsifiers.** VR4 beyond 1e-5: T is not used as it should. VR6 beyond 1 %.

**What the tests can show.** The equations are solved right and agree with beam theory, plate theory and another code. No measured frequency response was compared; damping is an input.

**Not here.** Dampers that couple modes with a modal answer; gyroscopic terms; sound; contact.

## Result

First run (`docs/olcumler/fd_d01_ilk_kosu.txt`): 16 passed, 6 failed. No limit was changed.

**Faults of tests.** VR2: the sign of the unit force in the eigenproblem for the critical load. VR9: 16 cells along a side are too coarse for the fifth mode, whose waves are 11 cells long: (k h)²/12 = 1.3 % for the shorter side alone; measured 0.3 to 3.8 %. The registered 1 % is that of a converged mesh, so 32 cells are taken, and the test asks that the errors fall to less than 0.35 of those with 16. VR10, VR12: the file had a change of temperature and no thermal expansion; the words of one message.

**Faults of the library.** The assumptions of a response were made and never listed (VR10, VR12). A structure with nodes on a line in one dimension lost its moving base; the test of [DY11](DY11_frequency_response.md) found it.

| ID | Measured | Verdict |
|---|---|---|
| VR1 | rigid motions below 6e-6 Hz; bending 0.02 to 0.1 % below the closed form | met |
| VR2 | −8e-5 and −3.6e-4 at every load; critical load 2e-6 | met |
| VR3 | 1.7e-4 and 5.6e-5; solid 0.75 and 0.70 % above the beam | met |
| VR4 | 1e-13, free and under load | met |
| VR5 | 0.98 % of the largest with 6 modes and the static answer of the others, always inside the bound (0.9999 of it at the worst place); reciprocity 5e-13 | met |
| VR6 | frequencies at most 7e-5; response 1e-4 of the largest; under load at most 3.4e-4, 26 % above those without | met |
| VR7 | 7e-6; largest value 1e-6 | met |
| VR8 | 9e-10; peak 2.8e-6 from the energies of the mode | met |
| VR9 | at most 0.77 %; 5 to 8.6 times less than with 16 cells | met |
| VR10 | the sweep stays 1.1e-4 below the value and below the upper bound | met |
| VR11 | 4.5e-8 below the closed form | met |
| VR12 | as said | met |

**Falsifiers.** None spoke.

**State.** The plan asks for modes and responses with several inputs on one model of beams, shells and solids, with a preload. Met; the modes are counted up to 60 000 unknowns, beyond that they are calculated and the page says that they were not counted.
