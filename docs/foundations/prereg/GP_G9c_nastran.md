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
