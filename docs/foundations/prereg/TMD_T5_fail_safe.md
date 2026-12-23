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

## Result (2026-12-22)

**Run 1** (`docs/olcumler/tmd_t5_ilk_kosu.txt`, at `9cb684c`): 11 passed, 2 failed, both by my hand counts in FS7 and
FS8: a protected node inside a patch loses all its elements, so that patch is left out; I had counted it as kept. The
code did what the method says. **Run 2** (`tmd_t5_ikinci_kosu.txt`, counts corrected): 13 passed.

| ID | Measured |
|---|---|
| FS1 | 4.8e-14 (27 cases, 2-D), 2.6e-14 (15 cases, 3-D) |
| FS2 | 1.9e-11 … 1.6e-10 |
| FS3 | 5.1e-15, 4.8e-14 |
| FS4 | intact 73.2, damaged 81.8 … 207, p-norm 221.7 |
| FS5 | worst loss ratio 44.1 → 6.2 (better by 7.1), intact compliance × 1.249 |
| FS6 | 0; 2.7e-17 |

The prediction "more than a factor 100" was wrong: one patch does not cut the nominal design completely. The predicted
price (1.2 to 1.6) held.

**Example** (`examples/research/fail_safe2d.yaml`, 60 × 30, 6 × 6 patches, 49 damage cases, 66 s): the loss of the
worst patch multiplies the compliance by 2.06; for the nominal design of the same volume by 40.7. The intact compliance
of the fail-safe 0/1 design is 13.5 % higher. The run ends at its 120 iterations ("not converged"). With move limits
that shrink as the projection sharpens (`run.move_beta_ref: 2`, in the example since) it converges after 155: factor
2.06, intact compliance 13.0 % higher.
