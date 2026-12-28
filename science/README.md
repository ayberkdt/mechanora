# What the library claims, in a form that a program can judge

These files are for [YKN](https://github.com/ayberkdt/YKN), which runs the tests behind a claim, keeps the evidence and says what is shown, what is no longer shown because the code changed, and what is contradicted. The library itself does not need YKN.

| Here | What it is | Where it comes from |
|---|---|---|
| `claims/*.method.json` | one contract for each main claim: the sentence, the code it speaks of, its assumptions, the tests it rests on, what it does not show | written from `src/toporlogy/configuration/claims.py`; do not edit |
| `references.json` | the entries of the bibliography that something cites | written from `src/toporlogy/references/`; do not edit |
| `sources/*.method.json` | for each function that follows a source: which one, for what, and how much of it was read | written from the citations beside the functions; do not edit |
| `benchmarks/*.yaml`, `datasets.yaml` | problems with a target, a tolerance and where both come from ([more](benchmarks/README.md)); measured data that is public and could be compared, with its licence and what was not possible so far | written by hand |
| `theories/*.theory.toml` | derivations behind reference values and formulas in the code, checked by exact algebra; a table `[code.NAME]` ties a result to the function that calculates it | written by hand |

Assumptions have one name everywhere. `A.small_strains` in a claim, in a derivation and in the report of an analysis is the same sentence of [`docs/varsayimlar.md`](../docs/varsayimlar.md), written from `src/toporlogy/configuration/assumptions.py`.

```bash
pip install "ykn @ git+https://github.com/ayberkdt/YKN"

ykn test                                    # run the tests of all claims (about 40 minutes), then the verdicts
ykn test -- tests/toporlogy/test_curves.py  # only some of them
ykn verification coverage                   # which checks are open, without running anything
ykn verification gaps --claim "toporlogy.claims.drawn_meshes#main"
ykn theory check                            # do the results follow from the assumptions? (about two minutes)
ykn theory needs science/theories/thick_pipe.theory.toml sum
ykn theory code science/theories            # does the code of the functions follow from the derivations? (seconds)
ykn impact A.small_strains                  # what rests on an assumption (about two minutes)
ykn impact REF-WOHLMUTH-2000                # what rests on a source
ykn check --offline                         # contracts, bibliography and theories
```

After a change of the claims or of the bibliography:

```bash
python -m toporlogy.configuration.ykn_contracts --write science
```

A test (`test_ykn_contracts.py::test_yk1_files_are_up_to_date`) fails as long as this is not done.

## How a claim gets shown

The scope of a claim is the list of its checks: a test and its case, such as `test_heat_analysis.py::test_he1_convection_from_a_plate[T6]`. A claim is shown when each of them has passed on the code of today, everything which that code calls included. The marks are set when the tests are collected (`tests/toporlogy/conftest.py`), so the test files do not mention YKN. Tests that measure an order of convergence or the quality of an error estimate also hand over their raw numbers, and YKN judges those again.

Some checks need programs that not everybody has: CalculiX (`ccx`), NGSolve, NEML (Python 3.11 at most), pyfe3d, scikit-fem. Without them the claims that rest on them stay open; the records of several environments add up in `.science/evidence`.

## What is left to a person

* **The sentences and scopes were written by an AI model** together with the code, and are proposals until you have read and confirmed them. No record here says that anybody reviewed anything.
* The bibliography has not been compared with a register: `ykn refs verify --online` does that. Most citations have no place in the text yet, because most papers could not be read; every contract says how much was.
* Shown means that these checks passed. It does not mean that a model describes your part.

## Three programs, three questions

| Question | Program |
|---|---|
| What does the part do, and how large is the error of the calculation? | toporlogy |
| What follows if material, load or geometry are not known exactly? | [Uncertis](https://github.com/ayberkdt/Stats-Lab) |
| What is a statement about code or a formula based on, and does it still hold? | YKN |
