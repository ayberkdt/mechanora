# GP_G0: audit of geometry, CAD, meshes and exchange, and the decisions before anything is built

Geometry programme, tasks G0.1 and G0.2. Branch `geometry/program`, audited commit `742cc92a`.

## Need

The programme asks for an audit before any change of the architecture: what is there, how well it is proven, what is missing, what depends on what. The audit of the foundation plan has one task about CAD meshes.

## Method

`audit.json` holds 24 items (the 17 that the programme names and seven more: other solvers, assemblies, idealization, repairs, FreeCAD, parameters, results). `tasks.json` holds 72 tasks with what is there, what is missing, what to do, a criterion and the tasks that they need. The pages 00 and 02, the graph and the matrix of evidence are written from these files.

Two measurements belong to the audit: what the present reader makes of ten STEP files whose content is known (`tests/toporlogy/_cad_samples.py`), and of 171 files of the FreeCAD library, drawn by lot from its 106 categories (seed 20261229; up to six from each).

## Known before this commit

The reading of the code; the results of the first measurement; 25 files of the second. The criteria of the tasks were written before any of the new code existed.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| GP0-1 | every task has a criterion; every file, function, test, claim and record that it names exists; a class has its evidence | none missing | a name that does not exist is a claim without a base |
| GP0-2 | the needs of the tasks exist and make no circle | none | the order of work follows from them |
| GP0-3 | the same for the audit; an item is only called verified with code and tests | none | |
| GP0-4 | the pages are those that the data give | equal | no page that says something else |
| GP0-5 | links between the pages lead to files | all | |
| GP0-6 | records that say too much (verified without evidence, partial without a word on what is missing, code that does not exist) are found | all six | the check itself is checked |

## What the tests can show

That the records fit together and to the code. Not that the reading of the code was right: a wrong class with an existing test passes.
