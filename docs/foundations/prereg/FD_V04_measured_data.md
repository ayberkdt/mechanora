# FD_V04: measured data to compare with

Task V04 of [the foundation plan](../../foundation_plan/README.md). Written on 26 December 2026, before `tests/toporlogy/test_datasets.py` was run.

## Need

The plan wants one candidate for a comparison with a measurement in every family, or the reason why there is none, with source, licence, conditions and a split that is fixed before the numbers are seen. The repository has four sets of numbers from three papers and one table of candidates for vibrations. Nothing listed them together, said which licence allows what, or noticed a set that nobody tests.

## Method

`science/datasets.yaml` lists the sets; `configuration/datasets.py` reads it and refuses entries that leave something open. A set is *in use*, *ready* (open, licence seen, not downloaded) or *blocked* with a reason. `python -m toporlogy datasets` shows them and compares downloaded files with the checksums of the source; `spot_check` looks into the sets in the repository.

Sources were searched on 26 December 2026 (seven searches, six pages read through a web reader). **No file was downloaded**: the network settings of the workspace refuse zenodo.org (one attempt, 403), so no number of a "ready" set was seen beyond what its page says. Entries say what was seen.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DS1 | every family that the plan names (plate modal, open hole, cyclic metal, crack growth, sandwich, acoustic tube, aeroelastic) has an entry that is in use or ready, or a blocked one with its reason | all seven | that is the acceptance of the task |
| DS2 | sets in use: checksum, title, link and licence as in their own source file, tests exist, code to compare with exists; every measured set in the repository is listed | all | two places that say different things about one set are worse than one |
| DS3 | spot check of the four sets in the repository | no row in a fit and in a comparison, no scatter above half of the value, no unlikely number; empty cells only where the specimen has no hole | a leak would make the comparison worthless |
| DS4 | the spot check finds: a doubled row in two roles, a value in the wrong unit, an empty cell, a scatter of 80 % | found and named | a check that never finds anything proves nothing |
| DS5 | sixteen entries that leave something open or claim too much, a calculated set among them | refused, with the place | failing closed |
| DS6 | files that were changed, are missing or have no known checksum | told apart | a download may be cut off |
| DS7 | command and page | the page is what the list gives | generated pages must not be edited by hand |

Falsified if a set that is used for a fit and for a comparison passes, or if a set without a licence is called ready.

## Not here

The comparisons themselves; they need the files. New measured numbers. Digitised curves.
