# GP_G9b — One description of a model, and the input files of Abaqus and CalculiX

## Need

Models live in the files of other programs. The library read their meshes and handed its own models to CalculiX; the materials, sections, conditions, loads and steps of a foreign file were dropped without a word.

## Method

`exchange.model`: plain data with a version, a meaning and a unit for every field, checked before use. `exchange.abaqus`: every keyword of a file gets a line in the report: supported, approximate, unsupported, unknown, decision. `exchange.solving`: all parts in one system over the nodes of the file; stops where the report has something that nobody accepted. Solids with the points of integration of CalculiX, so that the numbers can be compared digit by digit.

## Sources

The keywords from the manuals of CalculiX 2.21 and Abaqus, from memory and from the files. Foreign models: 355 files of the test suite of CalculiX (Debian package `calculix-ccx-test` 2.11, GPL-2, by G. Dhondt), 32 files that FreeCAD wrote (`Mod/Fem/femtest/data/calculix`, LGPL). They are **not** in this repository; the tests take them from the folders in `TOPORLOGY_CCX_TESTS` and `TOPORLOGY_FREECAD_INP` and are skipped without.

## Known before this commit

The reader was written while looking at these files, so the numbers below were seen: 64 of the 355 and 26 of the 32 models were taken in whole and solved. Solids: 2e-8 to 5e-7 from CalculiX, which prints seven digits; one file is solved there iteratively, with 1.7e-3. Frequencies of solids 1e-7 to 4e-5. Buckling 1e-7. Shells 0.1 to 3 %, 8 and 10 % on two very coarse meshes; beams of 1 to 5 elements 0.3 to 14 %, where the closed forms agree with this library. One beam (`ccx_cantilever_ele_seg2`, B31R) is 80 times too soft in CalculiX. Written and read again all matrices are the same, and CalculiX prints the same digits for the written files.

Mistakes that were found by these files while the reader was made: the middle node of B32 is the second one; words may be written without blanks; sets may be used before they are given; sets name nodes that do not exist; a line may have more numbers than nodes.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| EM1 | a model with every kind of part, saved and read: no difference; every field has a meaning, and a unit where it has a dimension | equal bit by bit | shortest texts of the numbers |
| EM2 | other version, unknown field, wrong type: refused with the place; 24 planted mistakes: each is found at its place, and nothing where there is none | all | nobody should search |
| IN1 | models built here of each solid, plane, shell and beam element, with pressure, weight, rotation, temperature, forces, given displacements in turned axes, orthotropic and layered material: written, read, the same matrices, loads and conditions | 1e-12 | the same model |
| IN2 | the same in CalculiX: solids and plane strain | 2e-6 of the largest displacement; frequencies 1e-4 | seven printed digits, on small numbers beside large ones |
| IN3 | shells and beams in CalculiX on fine meshes | 2 % | shells and beams are solids there |
| IN4 | every word of a file is in its report; words that nobody knows are "unknown"; a model with an unsupported word is not solved unless it is accepted by name | all | the rule of the programme |
| IN5 | closed forms: rigid body with its own turning node, mean motion with weights, springs, masses, tie of meshes that do not match under constant stress, amplitudes, `OP=NEW`, temperature tables | 1e-9; the tie 1e-6 | exact answers |
| IN6 | files as untrusted data: `*INCLUDE` of other folders, binary rubbish, an unfinished file | an error with the line, nothing else is read | they may come from anywhere |
| IN7 | foreign files, where the folders are there: at least 80 models solved here and there; those of the same formulation, written and read again, and the written file in CalculiX | 1e-6 but for the iterative one; frequencies 1e-4; 1e-12; 1e-6 | as above |

## Falsifiers

A keyword that is dropped without a line. A solid model that is read "supported" and differs from CalculiX by more than its printed digits.

## What the tests can show

That these keywords mean here what they mean in CalculiX. **Not** that the files of Abaqus are read as Abaqus reads them: Abaqus is not at hand, and nothing was compared with it.
