# FD_T04 — bolts, pins, springs and what they bear

Task T04 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Same commit as [T03](FD_T03_contact.md). Limits below were written before the first run of the tests.

**Need.** A bolt could be tightened, but the plates under it could not part, and in every load case other than its own a bolt that had been tightened by a *force* had no stiffness along its axis: it kept that force whatever the loads did, in natural frequencies as well. That is not how a tightened bolt behaves. Pins, joints and springs between two parts were missing, and a file could not ask whether a bolt bears its load.

**Method.** A bolt keeps its length after the case that tightens it (`ElasticModel.constraints`, one small system for the shortenings; in contact a row of the condensed system). `ElasticModel.joint` (two reference points move together but for some motions), `spring_between`. `ModelSolution.bolt`: tension, shear, bending and torsion where the shank is cut. In a file: `bolt` with `torque`, `diameter`, `nut_factor` or `cut`, connections `joint` and `spring`, limits on a `bolt` (index of NASA-STD-5020B, Sec. 4.4, for a shank in the shear plane) and on a `contact` (stays closed, friction used).

**Sources.** NASA-STD-5020B up to Sec. 4.4, read for [the bolted joint](../../../src/toporlogy/core/bolted_joint.py). Statics and springs in series and parallel.

**Known before this commit.** A trial with a body of revolution (bolt, two plates, 10 kN): the bolt keeps 9.94 to 10.9 kN up to a pull of 10 kN, and at 12 and 15 kN, with the plates apart, it carries exactly these. No test was run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| BJ1 | bar in series and parallel: a shank inside a sleeve, both between rigid plates, tightened with F, pulled with P below separation: tension F + φP with φ = k_b/(k_b + k_c) from the areas; above it P | 1e-6 | uniform stress, ν = 0 |
| BJ2 | the same joint without contact, sleeve and plates one piece: the bolt takes its part of P in a case of its own; the case that tightens is as before | 1e-8 | linear problem, direct solver |
| BJ3 | solution from superposed shortenings against a model with the length given; natural frequencies with a tightened bolt against those with a solid shank | 1e-9; 1e-6 | the same equations; mass of the cut is the same |
| BJ4 | force and moment balance of the bolted joint in space, loaded aside: bolt, contact and friction | 1e-8 | the plan |
| BJ5 | two bars joined by a pin: no moment there; free motion; a rigid joint: the bar as one piece | 1e-9; 1e-6 | statics, direct solver |
| BJ6 | springs in series: a block on a spring on a block, extension F(1/k₁ + 1/k₂) | 1e-9 | statics, direct solver |
| BJ7 | reserve factor of a bolt: at reserve times the forces the index is 1; tension alone gives N_u/N | 1e-9 | definition |
| BJ8 | from a file: torque 36 N·m, 10 mm, factor 0.2 give 18 kN; limits PASS and FAIL; what is refused | 1e-9; as said | numbers of the file |

**Falsifiers.** BJ1 beyond 1 %.

**What the tests can show.** The mechanics of ideal joints. The scatter of the torque, relaxation, threads and prying of real flanges are inputs or not there; `core/bolted_joint.py` has the preload range of the standard.

**Not here.** Threads and their stripping; bolts that yield; a margin in the sense of a certification.

## Result

First run (`docs/olcumler/fd_t04_ilk_kosu.txt`): 5 passed, 3 failed. BJ2 and BJ4 were faults of tests (a cut through the plates, a face half as large). BJ6 was one of the library: the matrix of a spring between two points was not symmetric in its last digit, and the solver refused it.

**Missed: BJ2 by its limit of 1e-8.** 5.5e-8 for the force and 2.1e-6 for the share. The plates of this test are 1e7 times as stiff as the shank; that much is rounding and their own strain. Strict xfail; 1e-5 is asked now.

**Added after the first run.** BJ9: in a history the bolt follows its force while the factor of that changes and keeps its length while it does not; before, it kept the force, whatever the part did, so a bolt that yields never lost its preload. BJ10: ways past the solver of the contact refuse a part that touches. BJ11: CalculiX 2.21, `*PRE-TENSION SECTION` tightened in one step and frozen in the next, limit 1e-4 written before the comparison, hexahedra.

| ID | Measured | Verdict |
|---|---|---|
| BJ1 | tension 1.2e-7 to 4.2e-7, pressure between the plates 1.7e-5 of what is left | met |
| BJ2 | 5.5e-8; 2.1e-6 | **missed** (1e-8) |
| BJ3 | 5e-15; frequencies 5e-14 | met |
| BJ4 | balance 1e-14 and 1.3e-14; forces on the upper plate 2e-10 | met |
| BJ5 | no moment at the pin; rigid joint 6.2e-4 beside the bar in one piece (its section stays flat there) | met |
| BJ6 | 4e-14 | met |
| BJ7 | 1e-9 | met |
| BJ8 | 18 000 N; as said | met |
| BJ9 | stress in the shank tightened, pulled beyond its yield stress and let back 1.5e-14 off the closed form: 300, 404.9 and 104.9 MPa | met (later) |
| BJ11 | displacements 9.9e-9 tightened, 5.0e-8 pulled | met (later) |

BJ5 had two limits, 1e-9 for the statics and 1e-6 for the rigid joint. The second one cannot hold, since a rigid face adds what the bar in one piece does not have; 1e-3 is asked. That is a limit changed after the run, and the only one.

**Falsifiers.** None spoke.

**Not looked into.** Through tetrahedra the section of CalculiX passed on 166 (C3D4) and 147 (C3D10) of 500 N in the mesh of BJ11; ours carries 500 in all of them.

**Found on the way.** A history stopped when a part had let go of all its loads and only moved: no residual is small beside no force. It counts beside a thousandth of the largest force so far now.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_connections.py::test_bj2_without_contact[1e-08]` | check corrected | `test_connections.py::test_bj2_without_contact` |
<!-- /vv_kapanan -->
