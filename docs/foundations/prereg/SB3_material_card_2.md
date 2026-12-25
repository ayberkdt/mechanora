# SB3 — material card 2.0 (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP14-T1 of
`docs/advanced_mechanics_materials_research/`, section 1.3 of the implementation program. Production code: `optimization/card_data.py` (new),
`optimization/material_cards.py`, the quantity "volume" in `core/validity.py`, `toporlogy materials --card FILE`. Tests:
`tests/toporlogy/test_material_card2.py`. Examples: `examples/foundations/materials2/`.

## Why

A card of schema 1 knows one word about its numbers: `synthetic`. It cannot say that E comes from a handbook, the yield stress from a fit and the hardening
from a guess, and a real card without that word looks as if everything in it had been measured.

## What schema 2 adds

- **Five classes.** Every number of `parameters` needs an entry in `data` with its class: measured, literature, fitted, assumed or synthetic. No class is a
  default. Each class has its own required and allowed keys, so one cannot pass for another: a measured or published number needs a source and the place in it,
  a fit needs a calibration record, an assumption needs a reason and a range to be examined and may not name a source.
- **22 fields.** Twelve are written in `record`, ten follow from the rest of the card. What is not there reads `NOT RECORDED`, also for cards of schema 1.
- **Sources** state title, link, licence and what of the source was read.
- **Calibration and comparison.** A comparison with test data that a fit has used is refused. The verdict is calculated from prediction, measurement and band;
  it cannot be written by hand. A comparison names the file in which its band was fixed beforehand, or says that it is post hoc.
- **Errors.** Standard deviations with units and a correlation matrix give a covariance in SI units.
- **Properties** beside the model, in nine groups, as numbers or tables over temperature, strain rate and orientation, with units; for a fixed rate and angle they are
  property functions of temperature that the existing models take. No extrapolation, or with a warning if the card says so.
- **Eight more models:** Chaboche, finite J2, Mooney–Rivlin, Gent, Arruda–Boyce, Ogden, a cohesive law, orthotropic elasticity.
- **Validity from the card:** rotation, strain, stretch and volume beside the four ranges of schema 1; the history solver takes them. A finite-strain law carries the
  stretches at which it loses strong ellipticity (SB2), and a card whose range of stretches and volumes contains such a state is refused.

Cards of schema 1 load as before. `MATERIAL_MODELS` keeps its eight entries.

**Known before this commit:** nothing of this slice was run except ruff, mypy and imports.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| MR1 | round trip through YAML: same card, same record | equal | — |
| MR2 | the ten cards of schema 1 load with the same content; 22 fields, unknown ones NOT RECORDED; new models are refused there | equal | — |
| MR3 | 45 broken cards are refused, and the message starts with the path of the entry | — | — |
| MR4 | every class has a way in and decides the label of the card | — | — |
| MR5 | the verdict of a comparison is calculated | — | — |
| MR6 | covariance in SI units against the products by hand | 1e-14 | three multiplications |
| MR7 | tables over temperature, rate and angle against `scipy.interpolate.RegularGridInterpolator`, 200 points | 1e-12 | rounding of a logarithm over seven decades |
| MR7b | outside the table: refused, or the edge value with a warning; NaN always refused | — | — |
| MR8 | the property laws build a `ThermoElasticPoint` | 1e-3 Pa of 65 GPa | rounding |
| MR9 | the eight new models have the same parameters as those built by hand in SI | 1e-14 | one multiplication by a unit factor and the elastic constants |
| MR10 | a card with stretches at which its law loses ellipticity is refused, and passes with a smaller range | — | SB2 |
| MR11 | rotation, temperature and volume limits of a card reach the history solver; `forbid` stops, `warn` warns | — | — |
| MR12, MR13 | the record has 22 fields in a fixed order and hides nothing, in Python and on the command line | — | — |
| MR14 | the example from MIL-HDBK-5J agrees with the values the library already holds | 1e-5 (k: 1e-4) | digits written in the card |
| MR15 | units exist for every property, no name twice, the input is not changed | — | — |

**Acceptance of the task.** "22 fields; a missing one shows as NOT RECORDED": MR2, MR12, MR13. "The five classes cannot be mixed": MR3, MR4. "Cards of schema 1 are
still read": MR2. Left over from SB2, "the limit is read from the material card" and "the card carries the stretch at which ellipticity is lost": MR10, MR11.

A card states where a number comes from. Whether that is true, nobody can check but the reader of the source.

Run: `OMP_NUM_THREADS=1 python -m pytest tests/toporlogy/test_material_card2.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/sb3_ilk_kosu.txt`.

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sb3_ilk_kosu.txt`, at `f14e24c`): 66 passed, 4 failed.

- **MR1 found a flaw in the record.** Its text followed the order of the keys in the file, so the same card saved by YAML, which sorts keys, had another record. The
  order is now fixed.
- **MR9, Chaboche and finite J2:** the helper of the test tried to read names as numbers, and it did not look into the small-strain law inside the finite one,
  so it would have compared two numbers of five. The helper was corrected; the limit was not touched.
- **Added after run 1:** a card of schema 2 in a run file (MR16). Dates that YAML reads as dates are now kept as text, otherwise the resolved run file could not be
  written. A run with such a card says in its first note what its numbers are (`demonstration`, `with assumptions`, `sourced`).
- **Run 2:** 71 passed; with seven neighbouring files 336 passed, 1 expected failure from before.

| Check | Result |
|---|---|
| MR3 | 45 broken cards, each refused at the right path |
| MR7 | 6.7e-16 against SciPy |
| MR10 | Ogden with α = 0.5: stretches from 0.3 to 3 accepted, from 0.1 to 8 refused, and from 0.3 to 3 without a range of volumes refused as well |
| MR14 | the handbook card agrees with the values of the library |

**What is not here:** the history optimisation (`analysis: history`) still takes only the two models it supports, whatever the schema; the cards of schema 1 in the
repository were not rewritten; a study report prints the label only in its notes.
