# GA11 — claims, theories and calculations as evidence that YKN can judge (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `configuration/ykn_contracts.py`, `configuration/claims.py` (claims of this round, `study` and `shares` of an evidence), `execution/analyse.py` (`rests_on`), `execution/analysis_report.py`. Data: `science/claims/*.method.json`, `science/references.json`, `science/theories/*.theory.toml`, `[tool.ykn]` in `pyproject.toml`. Tests: `tests/toporlogy/test_ykn_contracts.py`, the hook in `tests/toporlogy/conftest.py`, `tests/toporlogy/_studies.py`.

## Need

The library kept its own table of claims and could export it as notes; YKN could read them, but not run or judge anything. Whether a claim is shown was decided by code of this repository about this repository. Nobody checked the closed formulas behind the reference values, and the page of a calculation did not say what is known about the methods it used.

## Method

* **One table.** The claims stay in `configuration/claims.py`; the contracts of YKN are written from it and compared with it by a test.
* **The scope of a claim is the list of its checks** (test file, function, case). A set such as "plane cantilevers" is no set that a program can go through. YKN calls a claim shown when every check passed on the code of today, including everything that code calls.
* **Raw numbers instead of verdicts** where YKN has a judge for them: the errors of a series of meshes (order), estimated against true errors (effectivity).
* **Theories.** Three derivations in YKN's language: the wall of a thick pipe (cold, hot, turning), the free rotation of a body with the growth of a small wobble, and the bounds of an error estimate by a smoothed stress. YKN derives the results from the assumptions and says which are needed.
* **Evidence behind a calculation.** `results.json`, the page and the terminal name the claims that speak of what a calculation used, whether exactly this code passed their tests, and what they do not show.

**Division of work** (work package 16 of the program): toporlogy calculates and estimates its own numerical error; YKN keeps the evidence of statements about code and formulas; Uncertis would bring uncertain inputs. Nothing here measures how well a model describes a real part.

**What YKN's own rules leave to a person:** the sentences and the scopes of the claims are proposals until the owner of the repository has confirmed them; nothing here is marked as reviewed; the bibliography is `unchecked` until `ykn refs verify --online` has been run, which this session cannot do (no network access to Crossref).

## Known before this commit

`ykn catalog build` was run several times while the bridge was written: 40 of 41 contracts were refused at first because classes were named as implementations (YKN takes functions and methods), and one paper stood in the bibliography under two keys (`le_2010`, `le_norato_2010`; they are one now). `ykn check --offline`: no errors, 30 warnings about sources without a place in the text. The three theories were checked while they were written. Two things came out of that: the sum of the stresses in a pipe needs 1 + ν > 0, which I had not stated (YKN found ν = −1 as a counterexample), and "the disturbance about the second axis is small" is not needed for the wobble. A small project of one claim was tried by hand: shown; no longer shown after the code changed; contradicted after a wrong result.

**Not run before this commit:** `tests/toporlogy/test_ykn_contracts.py`; `ykn test` on all claims (only four test files were tried, and the claims that need others were not shown); YK5 with the finite element solution.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| YK1 | the files in `science/` are those that the table of claims gives | equal | one source |
| YK2 | every check of a claim gets one mark, with a scope that is exactly this check; the marks of a claim make up its scope; every named function exists in the code of the claim | exact | otherwise YKN calls something shown or open that is not |
| YK3 | no reference key, identifier or DOI twice; every citation of a contract is in the bibliography | exact | — |
| YK4 | YKN reads all contracts and theories (with YKN installed): no error; small project: shown, not shown after a change of the code, contradicted after a wrong result, shown again after the repair | exact | the bridge from end to end |
| YK5 | what the theory of the pipe says holds for the closed formulas that other tests use as references (cold, hot), and for the finite element stresses of a hot and of a turning pipe | formulas 1e-9; elements 1 % of the change through the wall | differences of smooth functions; meshes with 16 cells through the wall |
| YK6 | exponent of `spin_verdict` against the formula of the theory for random bodies | 1e-12 | same formula |
| YK7 | a calculation names the claims of what it uses (plane drawing, solid from shapes, heat only, iterative solver) and calls them confirmed only if the digests agree; changing one module changes the verdict of exactly the claims that name it | exact | — |
| YK8 | `ykn test` over all claims, together with the environment for NEML: every claim shown | 42 of 42 | they are confirmed in this repository's own way; a difference would be a defect of one of the two |

YK8 is a run of the command, not a test function; its output is kept in `docs/olcumler/ga11_ykn_test.txt`.

## Result (2026-12-26)

First run: all 9 tests; log `docs/olcumler/ga11_ilk_kosu.txt`. Much of it had been tried by hand while the bridge was written, so this is no surprise.

| ID | Result |
|---|---|
| YK1, YK2, YK3 | passed; 42 contracts, 334 entries of the bibliography, none twice |
| YK4 | YKN reads everything without a complaint; the small project goes from shown to open to contradicted and back |
| YK5 | closed formulas to 1e-9; the slopes of the finite element stresses of the hot and the turning pipe within 1 % |
| YK6 | the exponent of `spin_verdict` is the one that YKN derives |
| YK7 | passed |
| **YK8** | `ykn test`, all claims in one environment (Python 3.11, NumPy 1.26.4, SciPy 1.12.0, torch 2.2.2, with NEML, pyfe3d, scikit-fem, CalculiX and NGSolve): **293 tests passed, 42 of 42 claims shown**, 21 minutes on one busy core; output `docs/olcumler/ga11_ykn_test.txt` |

The claims of the library were confirmed with the reports of the same run; both ways agree. One claim was added while writing (`filled_solids`, 42 instead of 41) and one check later (`test_fu2_bond_over_part_of_a_face` for `part_analysis`).

**What YKN is used for beyond that:** it changed 209 single operators and numbers in the new formulas and showed where the tests did not notice ([GA13](GA13_found_by_use.md), [record](../../olcumler/ga13_degisen_formuller.txt)).

**NOT VERIFIED:** the bibliography against Crossref (`ykn refs verify --online`), the CI job on GitHub. The sentences of the claims have not been confirmed by a person.
