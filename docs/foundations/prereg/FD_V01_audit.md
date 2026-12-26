# FD_V01: where the library stands against the 84 tasks of the foundation plan

Task V01 of [the foundation plan](../../foundation_plan/README.md). Written on 26 December 2026, before `tests/toporlogy/test_foundation_plan.py` was run for the first time. Audited state: `main`, `4a26224`.

## Need

The plan was written from the documents of the repository, not from its code, and says so itself. Three programmes were worked through before it (93 tasks, 589 items, the slices DY, GA, RB), so many of its tasks exist in part under another name. Building a second version of something that is there would be the most expensive mistake; calling something done because a function of that name exists would be the second.

## Method

One record per task in `docs/foundation_plan/audit.json`: a class, what is there, what is missing, the code, the tests, the main claims and the earlier slices. The classes are those of the plan: MISSING, PARTIAL, EXISTING_NOT_VERIFIED, EXISTING_VERIFIED, NOT_APPLICABLE. The records were written by hand after looking at the module, its public functions and its tests. The page `AUDIT.md` is generated, and a test keeps both honest: every reference has to exist, a class has to have what it needs, and the state of a gate is worked out from its tasks and never written down.

Known before this commit: all references of the first version of the records were checked by a script; two were wrong and were corrected (the class of the flat shell; a sentence that said the Scordelis–Lo roof had not been computed, although slice SD1 has it). The tests of ten main claims were run on `4a26224` in the environment with every independent code (numbers under Result). The full suite was not run again for the audit: the tree of `src` and `tests` at `4a26224` is that of `7cd6aad`, whose suite is recorded in the last slice.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| V01-1 | every task of the plan has one record with a class of the list, and no record belongs to no task | 84 of 84 | the plan has 84 tasks |
| V01-2 | EXISTING_VERIFIED needs evidence that shares no code with the library: a claim with an analytic, manufactured, published, external or experimental test, or a test file that is classified as analytical or independent | every such record | a test that compares the library with itself does not verify |
| V01-3 | MISSING names no code; PARTIAL names code, tests and what is missing; every file, function, test and claim that is named exists | no defect | a record that cannot be followed is an opinion |
| V01-4 | wrong records are seen: a class without evidence, a file that does not exist, a finished task without a result | each of six planted faults | a check that cannot fail shows nothing |
| V01-5 | a gate is open only when every task up to it is EXISTING_VERIFIED | computed, not stored | the plan: a package with an open criterion is PARTIAL and opens no gate |
| V01-6 | ten claims from eight packages pass their tests on the audited commit in the environment with every independent code | 10 of 10 | a claim that fails would lower the class of its task |
| V01-7 | the page is the one that the records give | equal | a page that is edited by hand drifts |

Falsified if a task turns out to be finished, or missing, against its record; such a correction is kept in the record of the slice that found it.
