# FD_T07 — a life from the states that a part really has

Task T07 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** `fatigue` added the elastic stresses of load cases. A part that yields once and then swings around the stresses left behind, or a bolted joint, could not be judged: the file refused `fatigue` beside a `history` and beside contact.

**Method.** A block of a programme names finished `states`: times of the report of a history, or cases and combinations as they are. The rest is what [F1A](F1A_part_life.md) built: cycles counted on every plane, the curve of the material, `least` and `most`. New are the reasons for which a verdict stays open (`execution/part_fatigue.py`, module notes) and the digests of the states used.

**Sources.** Nothing new.

**Known before this commit.** The example: a tube pressed to 550 MPa, then 300 MPa on and off. At 350 MPa in service it lasted 1.94 programmes, 0.49 without the pressing. The registered tests were not run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| LH1 | a history with a linear law through four states against the same states as factors of load cases: life, plane, cycles | 1e-9 | the same stresses |
| LH2 | a notched bar that yields once: life of the file against a count by hand from the solution of the library (normal stress on the reported plane, rainflow, curve) | 1e-9 | direct use of the library |
| LH2 | the overload in tension makes the life longer than that of the same bar without it | longer | the notch stays in compression |
| LH3 | states that do not come back; a load that turns between them; a bar that yields in every pass; a state that was not reached | UNVERIFIED, with the reason | the plan |
| LH4 | digests: in `fatigue`, of the accepted states, and of the solution | the same | the plan |
| LH5 | cycles beyond the data of the curve; no curve | UNVERIFIED | the plan |
| LH6 | bolted joint with contact: tightened and pulled, against `part_life` on the stresses of the solution | 1e-9 | direct use of the library |
| LH7 | refusals with their place; `loads` beside a history or contact | as said | names of the file |
| LH8 | the example passes, and fails without its pressing | as said | the sentence of its page |

**Falsifiers.** LH1 or LH2 beyond 1e-6.

**What the tests can show.** That the numbers are those of the states and the curve. Whether a stress life describes a material that has flowed once is a question for tests of the material.

**Not here.** Lives from strains: the function is there (`core.fatigue.strain_life`), the file does not reach it. Growth under a history of many cycles (ratcheting) is only seen as far as the history goes.

## Result

First run (`docs/olcumler/fd_t07_ilk_kosu.txt`): 6 passed, 9 failed, all nine for the same reason: the drawing of the notched bar in the tests was no valid file. After that the count by hand of LH2 was wrong once: the mean of a shear stress is the trace of the stress, and the test took the shear. No limit was changed, and the library was not.

| ID | Measured | Verdict |
|---|---|---|
| LH1 | 1e-13; the same plane and cycles | met |
| LH2 | 1e-15; 5747 programmes against 630 without the overload | met |
| LH3 | all five UNVERIFIED with their reasons | met |
| LH4 | the same | met |
| LH5 | UNVERIFIED | met |
| LH6 | the same to the last digit | met |
| LH7 | as said | met |
| LH8 | PASS with 6.64, FAIL with 2.07 programmes without the pressing, ratio 3.2 | met |

**Falsifiers.** None spoke.

## Added later: what LH1 rests on

LH1 asks for equal lives, planes and cycles to 1e-9; its test asks the same of `least` and `most`, and they are equal: both ways take the same steps. That is less than it looks like. `least` is the life with the stress enlarged by its doubt, and the doubt is taken on the plane that was found. The damage is flat around the worst plane, so its direction is known to the root of the rounding only, about 1e-8, and the doubt changes with it in the first power. A sum in another order in the recovery of the stresses (30 December 2026) left the life the same to 1e-13 and moved `least` by 9e-9. That change was taken back; the limit stays as it was registered. Two calculations that do not share their arithmetic will agree in `least` and `most` to about 1e-7.

They do not share it with the oldest versions that this package supports (NumPy 1.26, SciPy 1.12): there `least` differs by 1.1e-8 and the life by 1e-13, also in the state before the geometry programme (30 December 2026). The test had put more under the limit than the record does. It holds the life to the registered 1e-9 now, and `least` and `most`, which the record does not name, to 1e-6, the number of the falsifier.
