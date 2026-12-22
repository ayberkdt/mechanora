# TMD_T5 — fail-safe design (preregistration)

Preregistered 2026-12-22 (commit time of this file), branch `feat/thermal-materials-design`. Production code
`src/toporlogy/optimization/fail_safe.py`, YAML in `configuration/components/mechanical.py` (response
`fail_safe_compliance`, post step `damage_check`); tests `tests/toporlogy/test_fail_safe.py`. Before this commit the
code was imported, linted and type-checked and the tests were collected; nothing was solved.

## Why

A minimum-compliance design uses every member; the loss of one can turn it into a mechanism. Aircraft and spacecraft
primary structure has to survive the loss of one member. Until now the repository could not state that requirement.

## Method

Local damage model (Jansen et al. 2014; Zhou & Fleury 2016 for patches without overlap): one patch loses its stiffness
at a time, the largest compliance over all positions is minimised through a p-norm. Records and abstracts only.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| FS1 | compliance of every damage case, 2-D and 3-D, two weighted load cases, partial loss | dense solve with an element matrix written in the test | 1e-10 |
| FS2 | design gradient: p-norm, KS, overlap with partial loss and weights, protected supports | Richardson differences | 1e-6 |
| FS3 | tension bar, damaged section | springs in series, 1 + (p/L)(1/r − 1) | 1e-10 |
| FS4 | c_d ≥ c_0; max ≤ p-norm ≤ N^(1/p) max | — | rounding |
| FS5 | 40 × 20 cantilever, 5 × 5 patches: nominal against fail-safe design, both 0/1 at equal volume | — | worst loss ratio better by ≥ 5; intact compliance 1.0 … 2.5 times the nominal one |
| FS6 | loss 0 | ordinary compliance | value 1e-12, gradient 1e-10 |
| FS7 | number of patches, cover, protected nodes, keep cells, refusals | counted by hand | exact |
| FS8 | YAML, `damage_check.json`, refusals | — | — |

Predictions (not criteria): FS5 gains more than a factor 100, because the nominal design has members that carry
everything; the price in intact compliance is 1.2 to 1.6.

Not in this slice: loss of a support or load, dynamic failure, stress in the damaged state, two patches at once.

Run: `python -m pytest tests/toporlogy/test_fail_safe.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/tmd_t5_ilk_kosu.txt`.
