# GP_G9c — Bulk data of Nastran

## Need

Aerospace models are exchanged as bulk data. The library could neither read nor write a single card.

## Method

`exchange.bulk_data`: the three ways to write a card, continuation, numbers without an E. `exchange.nastran.read_bdf`: executive and case control as far as they say which sets belong to which subcase, and the common cards of statics, modes and buckling. `exchange.nastran_write.write_bdf`: the way back. The model is `exchange.model.EngineeringModel` and is solved by `exchange.solving`, as for GP_G9b.

## Sources

The cards from the Quick Reference Guide of MSC Nastran, **from memory**; it was not at hand. Checks against pyNastran 1.4.1 (BSD-3, S. Doyle and others), an independent reader and writer, and against its folder of models: 83 files with input and 71 with results of MSC Nastran and NX Nastran. They are **not** in this repository; the tests take them from the folder in `TOPORLOGY_NASTRAN_MODELS` and are skipped without.

## Known before this commit

The reader was written while looking at the input files, so which of them are taken in was seen: 41 of 80 are supported or approximate. **No result of Nastran was looked at.** The limits for them below are guesses by formulation.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| NB1 | numbers in 8 and 16 characters and back, 4000 by lot between 1e-9 and 1e9; one deck in fields of 8, of 16, between commas, with commas and a star, in small letters with tabs and remarks | 5e-4 and 1e-10; the same model without any difference | digits that fit; ways to write the same |
| NB2 | models built here: each solid, shells of four kinds, plies, bars, beams, springs, masses, rigid bodies and means, equations, all loads, given displacements in turned axes; written in three ways, read, and solved | matrices and loads 1e-9 in 16 characters, 2e-3 in 8; displacements and frequencies 1e-7 and 1e-2 | the same model; digits that are lost |
| NB3 | pyNastran reads the files that are written here: places, elements, properties, sum of loads, mass, centre, inertia. Files of others, written again by pyNastran in 8, 16 and double: the same model as from the original | 1e-9; 1e-5, 1e-5 and 1e-12 of the numbers | another program; its number of digits |
| NB4 | sum of the forces and moments of the supports in the files of MSC and NX, for all subcases of all files that are taken in and stand on supports | 1e-5 of the largest | single precision; the loads are read as they are meant |
| NB5 | displacements in the files of MSC and NX, by the elements of a model: tetrahedra, bars with numbers, rods, springs and bushes 1e-5; bars with sections by name 2 %; meshes of shells and bricks 5 %; frequencies 2 % | as said | the same formulation; own formulas for shear and torsion; other shells and bricks on meshes that are not fine; lumped masses |
| NB6 | every card of the 80 files is in its report; no card that this reader does not know is called anything but "unknown" | all | the rule of the programme |
| NB7 | files as untrusted data: INCLUDE of other folders, rubbish, a missing node, a number that is none, continuations that do not belong together | an error with the line | they may come from anywhere |

## Falsifiers

A card that is left out without a line. A model of tetrahedra or bars that is called supported and moves otherwise than in MSC or NX. Loads whose sum differs.

## What the tests can show

That these cards mean here what they mean in two versions of Nastran, for the ways in which the examples use them. **Not** that the files written here run in Nastran: it is not at hand. pyNastran reads them, which is a weaker statement.

## After the first run

`docs/olcumler/GP_G9c_ilk_kosu.txt`: 34 failed, 19 passed. What was found, in the order of its weight:

- **PLOAD1 with an empty P2** was read as an even load; in the results of MSC it goes to zero. The limit of NB4 found it. **pyNastran 1.4.1 makes the same mistake** when it writes such a card again: P2 becomes P1. Its file `pload1.bdf` is left out of NB3 for that reason.
- An empty line within a card is no line: a card of which eight fields are empty lost them in fields of 8. Continuation lines begin with a plus now.
- The point of the axis of a rotation was written twice; in a solution 103 the static subcases lost their loads.
- Conditions in turned directions on a node of which only one rotation exists (a rod that is twisted, along z) were dropped; now they say what they say about the unknown that is there. This was a mistake in `exchange.solving`, for all formats.
- A bush with a stiffness along its line alone needs no nodes of its own: they made a mechanism of the end of a truss.
- A line between commas with more than eight entries is refused. NX takes such lines; what it does with the rest is not known here.

**Changes of checks:** the limit for files that pyNastran writes in double precision is 1e-10, not 1e-12: its fields have eleven digits. Bricks and prisms are not moved for the comparison of masses, because pyNastran has the volume of warped cells by a rule of thumb (0.2 to 0.5 % off). Its inertia puts the mass of each element at its middle and is not compared. NB5 says meshes; the test takes single cells, too, and has them as missed limits.

NumPy 2.5 has two names not any more that pyNastran 1.4.1 asks for (`in1d`, `chararray`); the tests give them back to it.

## Result

**Second run (`docs/olcumler/GP_G9c_ikinci_kosu.txt`): 53 passed, 3 strict expected failures.**

| what | result |
|---|---|
| models built here, written in three ways, read again | all, within the limits |
| pyNastran reads files that are written here | places, elements, loads, mass and centre to 1e-15 in fields of 16, 1e-8 in fields of 8 |
| 77 of 83 files of others, written by pyNastran in three ways | the same model |
| sums of forces and moments at the supports, MSC and NX | 80 subcases in 26 files, largest difference 1.3e-7 |
| tetrahedra T4 and T10, bars, beams with an axis beside the centre, rods, bushes | displacements 1e-9 to 2e-7: all digits of the results |
| bars with sections by name | 2e-8 and 5e-7 |
| shells, plies, bricks on their meshes (25 to 129 cells) | 8e-4 to 1.8 % |
| a bar in vibration | bending and stretching 0.1 to 1.5 %, twist 26 %: **limit missed** |
| a model with one cell of each kind, in vibration | 14 %: **limit missed**; masses are lumped there, the share of that was not measured |
| one single prism of the first degree | 5 to 75 %: **limit missed**; Nastran has terms against locking in it, the prism here has none |

Four of 83 files are refused with their line (materials for heat alone, a template, a line with too many entries).

**Not shown**: that Nastran reads the files that are written here. Contact, heat, scalar points, shear panels, damping, dynamics and all else in the list of known cards is reported and not taken in.

## Later: the two misses in vibration, and the prism (31 December 2026)

`solve_step(like="nastran")` puts the mass of the elements on their nodes, as Nastran does without `PARAM, COUPMASS`, and keeps of the inertia of rotation that of a CBEAM about its axis alone. The limit of NB5 is the registered one, 2 %.

| model | largest difference in a frequency, consistent mass | mass on the nodes |
|---|---|---|
| a bar in vibration (five frequencies) | 26 % (the first twist) | 0.40 %; the stretching mode agrees in eight digits |
| one cell of each kind (three) | 14 % | 1.0 % |

So the share of the mass was all of it. Both checks hold now without a mark. The single prism stays as it was: `test_nb5b_a_single_prism_of_the_first_degree` states the differences (4.9, 64.7 and 75.2 %) from both sides.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_exchange_bdf.py::test_nb5_missed[beam_modes/broken/beam_modes.dat]` | method fixed | itself |
| `test_exchange_bdf.py::test_nb5_missed[sol_101_elements/mode_solid_shell_bar.bdf]` | method fixed | itself |
| `test_exchange_bdf.py::test_nb5_missed[unit/pload4/cpenta.bdf]` | finding | `test_exchange_bdf.py::test_nb5b_a_single_prism_of_the_first_degree` |
<!-- /vv_kapanan -->
