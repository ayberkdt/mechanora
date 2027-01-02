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

## After the first run

`docs/olcumler/GP_G9b_ilk_kosu.txt`: 47 failed, 25 passed. Most of them had one cause in the test: a planted mistake (EM2) changed a material that all the models share, and every test after it met the mistake. With a copy for each model these were left:

- **IN2**, frequencies of C3D4: CalculiX uses one point for its mass. That was only done for models whose elements still had the names of a file; a model built here, written and solved "like calculix", gets the same now.
- **IN5**, springs and masses: the certified count of modes needed a mass for every unknown. `solvers/eigen_count.py` takes masses that are only semidefinite now, counts the unknowns that have one and refuses to look for more modes than that.
- **IN5**, meshes that do not match, tied node by node, do not carry an even stress (1 %). The tie is by the mean over both meshes (mortar) now; with `like="calculix"` it is node by node, as there.
- **IN3**, the triangle S3 of CalculiX: 31 % off. It locks: CalculiX's own S8R on the same plate agrees with the triangle here within 1.2 %. Bent beams with a rectangle or a box as section: 13 to 22 % off. The beam is twisted, CalculiX puts one solid brick across the section, and the closed form is on the side of this library. These four stay as strict expected failures, with two tests that say why.
- The limit 1e-15 for numbers in the written file was not in the table and is 1e-13 now: CalculiX reads 20 characters.

**Second run** (`GP_G9b_ikinci_kosu.txt`, with the foreign files): 1 failed (IN7), 71 passed, 4 expected failures. The report named a beam section by another word than the file does. Two more things came out while that was repaired: words without any data had no line of their own, and `DLOAD BX`, a force per volume, had been read as one per mass (it was reported as unsupported, so no model was solved with it; now it is not read at all).

**One change of a check:** in IN7 a file is not compared after writing if the writer itself calls a part "approximate". It is one file, `distcoup.inp`: the rotation of a reference node on which nothing depends is not written, and the report says so.

## Result

**Third run (`docs/olcumler/GP_G9b_ucuncu_kosu.txt`): 72 passed, 4 strict expected failures.**

| what | result |
|---|---|
| models with solids and plane strain, built here, against CalculiX | displacements 6.6e-8 to 4.4e-7 of the largest, frequencies up to 2.6e-7 |
| fibres in turned and in cylindrical directions; warmth with conditions in turned axes | 1.2e-7; 1.8e-7 |
| shells S4, S6, S8R, flat and curved; layers | 0.05 %, 1.0 to 1.5 %; 0.18 % |
| shell S3; beams with rectangle or box, twisted | 31 %; 13 to 22 %: **limit missed**, the closed forms are on this side |
| beams with rod or tube | 1.2 %, 0.4 % |
| 387 foreign files: 6175 lines with words, every word in a report | all |
| of these solved here and there | 90 files; 59 steps with the same formulation, largest difference 2.2e-3 (frequencies under a preload), all others within the table |
| other formulations in these files (shells, beams of few elements) | 0.1 to 16 %; one beam B31R is 80 times too soft in CalculiX |

297 of the 387 files are not solved: contact, large displacements, plasticity, heat, fluids, cyclic symmetry and others. Each has a report that names the words.

**Not shown**: anything about Abaqus itself, which is not at hand.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_exchange_inp.py::test_in1_in3_shells[S3-24-0.0]` | finding | `test_exchange_inp.py::test_in3b_the_s3_of_calculix_locks`<br>`test_exchange_inp.py::test_in3_the_triangle_against_the_better_shell` |
| `test_exchange_inp.py::test_in1_in3_beams[L3-rectangle-values0]` | finding | `test_exchange_inp.py::test_in3c_twisted_sections_that_are_not_round[L3-rectangle-values0]`<br>`test_exchange_inp.py::test_in3_the_bent_beam_by_formula[rectangle-values0]` |
| `test_exchange_inp.py::test_in1_in3_beams[L2-rectangle-values2]` | finding | `test_exchange_inp.py::test_in3c_twisted_sections_that_are_not_round[L2-rectangle-values1]`<br>`test_exchange_inp.py::test_in3_the_bent_beam_by_formula[rectangle-values0]` |
| `test_exchange_inp.py::test_in1_in3_beams[L3-box-values4]` | finding | `test_exchange_inp.py::test_in3c_twisted_sections_that_are_not_round[L3-box-values2]`<br>`test_exchange_inp.py::test_in3_the_bent_beam_by_formula[box-values1]` |
<!-- /vv_kapanan -->
