# FD_O05: designs with several kinds of physics, response by response

Plan item O05 (dynamic, acoustic and coupled design). Branch `foundation/g4`.

## Need

A study can hold limits of different physics at once: heat and load (H06), sound, motion and stiffness (A06), vibration and stiffness. What was missing is a check of the finished design that believes nothing of the run: every response calculated anew, again on the returned geometry by another model, its derivative at this design, and a rival that cost as much. Each of these existed for one example or another and in another form each time.

## What was there

`confirm_result` (stored values against the same study), `check_responses`, `returned_part`, `compare_starts`; the bracket of H06 calculated again with other solvers, the panel of A06 with its real faces.

## Method

`optimization/audit.py`. `audit(study, result, fresh, part)`: `fresh` builds the study once more, so no matrix, field or scale of the run is used; the continuation is moved to the state of the result; the model has to have the same digest. One row for every response with the columns stored, calculated anew, on the part, error of that, derivative. The columns are not added up. The value on the part plus its error decides about a limit; without one it is UNVERIFIED. A stored value that is not that of the design fails. A factor that an adaptive aggregate brought from the run is said and not held against it. `at_equal_cost(study, evaluations, start)`: a rival gets as many starts as it takes to spend at least the evaluations of the design.

Three designs are held to it: the vibrating bracket of `vibration_bracket2d.yaml` at 150 Hz with a limit on its static compliance, the bracket of `start_stop_bracket2d.yaml`, and the panel of `quiet_panel.py` as the lightest one with limits on loss, motion and stiffness.

## Sources

None beyond those of the slices that are used (TMD T6, H06, A06, O01, O03).

## Known before this commit

The bracket at 50 and 80 Hz, as in the example file, shakes as little as the stiffest one of the same volume: 0.1 and 0.2 % more. At 100 and 120 Hz without a limit on the stiffness the optimizer softens it to a static compliance of 37 000. With that limit (1.1 of the best) the gain is 0.02 % at 80 Hz, 0.04 to 0.2 % at 120 Hz and 0.6 to 0.7 % at 150 Hz, on the densities. So the example file does not show that its objective is worth its cost; this is why the check is made at 150 Hz and the claim is small. From H06: on the outline of the heated bracket the fatigue index is 0.7 % over its limit, the other values are 2 to 5 % on the safe side. From A06: the panel of SP9 is 3.3 % heavier than the sheet; with its real faces it was calculated for SP7 only. No row below was calculated on a part, and nothing of the audit was run.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| MA1 | a small study: stored values are those of a study built anew; verdicts from the part's value and its error; a changed stored value, a response that gives back its first value, another load, another state of the continuation and wrong use are found and named; a rival gets at least the evaluations | 1e-12; 1e-6 for the derivatives | the same arithmetic; differences |
| MA2 | shaken bracket: every response anew, its derivative, and on the part as a solid with cells of six nodes, whose error is the change with half the cells | 1e-9; 1e-5; limits hold within 1 %, part within 3 % of the densities | rounding; as in the plan; returned parts of O03 and H06 differ by 1 to 5 % |
| MA2 | against the stiffest bracket of equal volume and at least equal cost: gain at 150 Hz, on the densities and on the parts | below 2 % on the densities, at most 1 % worse on the parts | it was 0.6 to 0.7 % before; a part differs by about 1 % |
| MA3 | heated bracket with the numbers of H06's other solvers: temperature, displacement, buckling, fatigue on the outline | verdict PASS with 2 % room; without room the fatigue on the outline fails; derivatives 1e-5 | 0.7 % over is known from H06 |
| MA3 | the stiffest bracket of the same volume for the load alone, at no less than half of the evaluations | misses one of the four limits by more than 5 % | the design is asked for four limits, the rival for none |
| MA4 | the panel with limits on loss, motion of its face and compliance, all three and the mass on the solid with real faces in air | limits hold within 1 %, 3 % beside the frame, derivatives 1e-5 | SP7 found 0.02 dB; beams of 1 to 4 mm on 31 mm |
| MA5 | an aggregate with a factor from the run | said, verdict PASS | the value on the part decides |

## Added after the first run, before its own first run

| ID | Check | Limit | Reason |
|---|---|---|---|
| MA1b | a frame that is sized: one digest whatever its sizes are at the moment, the frame is left as it was, and a stored design is found again | same digest; 1e-12 | MA4 failed because the sizes of the last design were in the digest of the model |

## Falsifiers

A stored value that no new study gives. A limit that holds on the densities and fails on the part beyond the room given.

## Not here

One study with all three physics at once: the library has no grid physics that vibrates and is heated. Parts in three dimensions. Rivals by other programs.

## Result

Runs: `docs/olcumler/fd_o05_ilk_kosu.txt`. No limit was changed.

| ID | Measured | Verdict |
|---|---|---|
| MA1 | as said; stored values and those of a new study are equal to the last digit | met |
| MA2 | anew to the last digit, derivatives at most 1.3e-7; the part 2.1 % beside the densities in the answer at 150 Hz and 1.1 % in the compliance, its limits hold | met |
| MA2 | against the stiffest bracket with 341 evaluations for 303: 0.49 % better on the densities, 0.71 % worse on the parts | met: no gain |
| MA3 | verdict PASS with 2 % of room; without it the fatigue on the outline has 0.1007 for 0.1 and fails; derivatives at most 8.8e-8 | met |
| MA3 | the stiffest bracket (801 evaluations, 800 for the design): temperature 2.1 % and fatigue 3.1 % over the limit | **missed**: 5 % were asked |
| MA4 | 19.21 dB for the 19.21 dB asked for, at 3.3 % more mass than the even sheet; on the solid with real faces 19.20 dB, motion of the face 0.665 of the limit (0.663), compliance 0.6 % over it | met |
| MA5 | as said | met |
| MA1b | one digest; equal to the last digit | met (later) |

**What the missed one says.** Heating is not much of a rival problem here: a bracket that is only stiff misses two of the four limits, but by 2 and 3 per cent. That is what the design for all four gains, and no more.

**What MA2 says.** Designing this bracket for its answer at 150 Hz gained nothing over designing it for stiffness: the difference is smaller than the one between densities and part. It was said before that it might be so.

**A fault of the library**, found by MA4 before anything was compared: the digest of a frame that is sized had the sizes of the last design in it, so a stored design was refused as one of another model. A physics can now say what it looks like at rest (`SizingPhysics.at_rest`); MA1b holds it.

**Falsifiers.** None spoke.

**State of O05.** The criteria of the plan are met: every response is calculated anew for the returned design and on its part, errors stand beside the values, derivatives are tested, rivals had the same cost, and a stored value counts for nothing. NOT VERIFIED: any measurement on a designed part.

## Addition, 1 January 2027: what belonged to the first designs only

The subproblems of MMA and GCMMA are now solved to the end (`optimizers/_mma_core.sharpened`), and MMA damps variables that swing. Both studies then stop at other designs, as good as the first ones: the shaken bracket answers 0.02 % less, the heated one is 0.014 % heavier. Three numbers of this page went with the designs.

| Check | First design | Design of today | What holds for both |
|---|---|---|---|
| MA2, part within 3 % of the densities | 2.1 % at 150 Hz, 1.1 % static | **3.8 %** at 150 Hz, 1.9 % static | At 150 Hz the bracket answers twice its static compliance, and a change of its stiffness counts twice there too: 1/(1 - r^2) for r = f/f_1. The limit is now held by the static compliance and the volume, and the answer has to differ by 2.03 times as much (within 0.5 %; 0.1 measured). That the first design met 3 % at 150 Hz was chance: with the outline at equal volume it has 3.8 and the new one 3.6 %. |
| MA3, without room the fatigue on the outline fails | 0.1007 for 0.1 | 0.0999: it holds | The verdict without room has to name the responses that are over their limit, and no others; the value of the first design is given to it once more and has to fail. |
| MA3, the stiffest bracket misses a limit by more than 5 % | 3.1 % | 7.1 % | Two starts of the rival end equally stiff within 0.3 %: one misses the fatigue by 3 to 4 % and the temperature by 2, the other by 7 and by 3 %. Which of them is the stiffest is decided in the third digit. Both are looked at now; the 5 % are true of one of them alone. |

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_audit_of_a_design.py::test_ma3_beside_the_stiffest_bracket` | finding | `test_audit_of_a_design.py::test_ma3b_beside_the_stiffest_bracket` |
<!-- /vv_kapanan -->
