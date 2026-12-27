# FD_T04 — bolts, pins, springs and what they bear

Task T04 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Same commit as [T03](FD_T03_contact.md). Limits below were written before the first run of the tests.

**Need.** A bolt could be tightened, but the plates under it could not part, and in every load case other than its own a bolt that had been tightened by a *force* had no stiffness along its axis: it kept that force whatever the loads did, in natural frequencies as well. That is not how a tightened bolt behaves. Pins, joints and springs between two parts were missing, and a file could not ask whether a bolt bears its load.

**Method.** A bolt keeps its length after the case that tightens it (`ElasticModel.constraints`, one small system for the shortenings; in contact a row of the condensed system). `ElasticModel.joint` (two reference points move together but for some motions), `spring_between`. `ModelSolution.bolt`: tension, shear, bending and torsion where the shank is cut. In a file: `bolt` with `torque`, `diameter`, `nut_factor` or `cut`, connections `joint` and `spring`, limits on a `bolt` (index of NASA-STD-5020B, Sec. 4.4, for a shank in the shear plane) and on a `contact` (stays closed, friction used).

**Sources.** NASA-STD-5020B up to Sec. 4.4, read for [the bolted joint](../../../src/toporlogy/core/bolted_joint.py). Statics and springs in series and parallel.

**Known before this commit.** A trial with a body of revolution (bolt, two plates, 10 kN): the bolt keeps 9.94 to 10.9 kN up to a pull of 10 kN, and at 12 and 15 kN, with the plates apart, it carries exactly these. No test was run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| BJ1 | bar in series and parallel: a shank inside a sleeve, both between rigid plates, tightened with F, pulled with P below separation: tension F + φP with φ = k_b/(k_b + k_c) from the areas; above it P | 1e-6 | uniform stress, ν = 0 |
| BJ2 | the same joint without contact, sleeve and plates one piece: the bolt takes its part of P in a case of its own; the case that tightens is as before | 1e-8 | linear |
| BJ3 | solution from superposed shortenings against a model with the length given; natural frequencies with a tightened bolt against those with a solid shank | 1e-9; 1e-6 | the same equations; mass of the cut is the same |
| BJ4 | force and moment balance of the bolted joint in space, loaded aside: bolt, contact and friction | 1e-8 | the plan |
| BJ5 | two bars joined by a pin: no moment there; free motion; a rigid joint: the bar as one piece | 1e-9; 1e-6 | statics |
| BJ6 | springs in series: a block on a spring on a block, extension F(1/k₁ + 1/k₂) | 1e-9 | statics |
| BJ7 | reserve factor of a bolt: at reserve times the forces the index is 1; tension alone gives N_u/N | 1e-9 | definition |
| BJ8 | from a file: torque 36 N·m, 10 mm, factor 0.2 give 18 kN; limits PASS and FAIL; what is refused | 1e-9; as said | — |

**Falsifiers.** BJ1 beyond 1 %.

**What the tests can show.** The mechanics of ideal joints. The scatter of the torque, relaxation, threads and prying of real flanges are inputs or not there; `core/bolted_joint.py` has the preload range of the standard.

**Not here.** Threads and their stripping; bolts that yield; a margin in the sense of a certification.
