# SB6 — what each main claim rests on, and a state that nobody writes by hand (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; tasks WP16-T1 and WP16-T5 of `docs/advanced_mechanics_materials_research/`,
step 6 of Sprint B in the implementation program. Production code: `configuration/claims.py`, `configuration/ykn.py`, command `toporlogy evidence`. Tests:
`tests/toporlogy/test_claims.py`, `tests/toporlogy/test_limits_have_reasons.py`.

## Why

The library has about 250 modules, 252 references and more than 5 000 tests. Nobody can read from them what a single statement rests on. Prototype P14 showed that YKN, the
author's note checker, can carry such a chain, and that its scan sees 3 of the citations of this library, because they are given by a decorator. The status words in the
documents were written by hand; nothing took them back when the code changed.

## Design

- **Twelve claims**, each with statement, equation and the file that derives it, assumptions, sources with what was read of them, code, tests with their numbers and
  the record that prints them, the range it was shown for, and what it does not show.
- **No field says "verified".** `claim_state` derives one of three states from the chain, from digests of the source at hand and from the last confirmed run:
  *stale* if a module or test is not that of the run, *incomplete* if a link is missing or a test did not pass, *grounded* otherwise. Only grounded is printed as
  VERIFIED, always with "in its scope". The words and their order are those of YKN.
- **A confirmed run** is written from pytest's own reports (`--junitxml`), several if a test needs another environment. It ships with the package, so an installed
  copy with changed code answers NOT VERIFIED.
- **A claim needs evidence from outside:** a closed form, a manufactured solution, another code, printed values, differences of the function, or a measurement. Tests that compare the
  library with itself do not carry a claim alone.
- **Export to YKN:** all citations and claims as notes. YKN is not needed for this, only for its own check.
- **The rule on limits (WP16-T5):** from this file on, a preregistration gives a reason for every numerical limit; a test reads the tables. The 112 older files are exempt and listed.

**Known before this commit:** during development the number of cited objects (99) and one check by YKN of 309 notes for the state "never run" (no defect) were
looked at. No test of this slice was run.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| TR1 | at least ten claims; every chain is complete: files, code, tests and references exist, every number stands in its record | no defect | a claim with a missing link is what this slice is to prevent |
| TR2 | fifteen planted faults, among them a number that is one digit off and a number that is only a part of the printed one | each is named, state incomplete | negative controls |
| TR3 | state for each claim: all passed; one module changed; one test failed, skipped, expected to fail or not run; a test changed; never run | exactly the claims concerned change | the definition of the three states |
| TR4 | digest of source: comments, documentation, blank lines and line ends do not count; constants, formats and signatures do; one fixed value on every version of Python | equal, different | a digest that depends on the system would make every claim stale elsewhere |
| TR5, TR6 | outcomes of a real pytest report with failure, error, skip, expected failure and names with blanks; merging of reports; revisions count changes | exact | a test passes if it passed once and failed nowhere |
| TR7 | every object with a citation in the source is exported with exactly its references | exact | compared with the syntax tree, not with the adapter |
| TR8 | the notes obey YKN's rules in six situations, checked here without YKN | no defect | rules read in YKN 43af8a1 |
| TR9 | YKN's own checker: no defect, and the same state for each claim in the six situations | equal | two programs with the same definition |
| TR10, TR11 | files, refusal of a folder with other files, the command | exact | — |
| TR12 | the published table is what the code at hand gives | equal text | a table that is not derived could be wrong |
| TL1 | new preregistrations have a reason for every limit with a number; the test sees a missing column and an empty cell | none missing | WP16-T5 |

**Expected difficulties:** the Chaboche claim needs NEML, which only runs under Python 3.11; its tests come from a second report. The delamination claim takes about 100 s.

## Not in this slice

The digests cover the modules that a claim lists, not everything they import. A state says that the chain is complete and current; whether the statement is true is
decided by the evidence, and a wrong test would not be noticed. The older status documents are not converted.

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sb6_ilk_kosu.txt`, at `75e4212`, with YKN 43af8a1): 75 passed, 3 failed.

- **TR1, flaw of the check:** the search for forbidden field names found "state" inside "statement".
- **TR7, flaw of the check:** the key `3dsystems_1989` starts with a digit; an id of YKN has to start with a letter, so the note is called `n3dsystems_1989`. The test expected the bare key.
- **TR12:** no confirmed run existed yet. This is the state the slice starts from.
- **Run 2,** after a confirmed run: 78 passed, 6 s.

**The confirmed run** took two environments: 33 test functions under Python 3.13 (153 s, 95 of them for the delamination), the NEML comparison under Python 3.11 (7 s). All twelve claims are grounded.

| Check | Result |
|---|---|
| TR2 | all fifteen planted faults named, among them "4.5e-16" for a printed 4.4e-16 and "4.4e-1" as a part of it |
| TR3 | a change in any of the 23 modules makes exactly its claims stale |
| TR4 | the same digest under Python 3.11, 3.12 and 3.13 for the sample and for all 251 files of the library |
| TR7 | 98 objects with 102 citation decorators, all exported; P14 had seen 3 |
| TR9 | YKN finds no defect in 309 or 310 notes and derives the same state for each of the twelve claims in the six situations |
| `toporlogy evidence` | 2.4 s, most of it import |

**While writing the chains down, one statement had to be narrowed.** The first text of the open-hole claim said "within the scatter of the tests" for both laminates. The difference at 12.7 mm is 1.2 % with a standard deviation
of 1.0 %, and the first laminate, on which the choice of the energy was made, has one hole with 6.2 %. The claim now speaks of the second laminate only.

**What the table makes visible:** for eight of the twelve claims no primary source was read, for one there is no record of it. Their equations are written down and partly derived in the records, and the chain says so.

**Not verified:** the CI job has not run on GitHub. Digests see the listed modules only.

**After Sprint C (24 December 2026):** three claims were added, `history_gradient`, `mesh_responses` and `derivative_events`. The history solver, the buckling code and `core.validity` had changed in the meantime, so
`history_newton`, `linear_buckling` and `ellipticity_limits` were stale. All tests ran again in both environments, and all fifteen claims are grounded. For the three new ones the equations were derived in the records and no primary source was read.
