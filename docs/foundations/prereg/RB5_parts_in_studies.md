# RB5 — parts of finished designs, moving bases (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `research/certified-band-gaps`. Production code: `fem/pixel_structure.py` (`from_grid`, `box_sides`), `fem/pixel_response.py` (`PixelLoad.patch`, absolute acceleration), `configuration/components/mechanical.py` (`part` in the steps `modal_report` and `frequency_response`). Tests: PR9 to PR11 in `tests/toporlogy/test_part_response.py`.

## Need

RB3 and RB4 take arrays. A finished design comes from a study file, with supports and patches given as sets of nodes, and the requirement for equipment on a moving base is an absolute acceleration.

## Method

* The acceleration at a place is that of the base minus ω²H: the polygons of RB4 are moved by a number, the bounds from absolute values get it added or taken away.
* A pixel side on the box is held if all components of all its nodes are, and loaded if all its nodes are selected. Supports of single nodes or components are refused, not ignored: a continuum does not feel a point, so that the bounds would belong to another part.
* `part: true` adds the bounds to the report and holds the limit against the upper bound for the part.

**Limits:** loss factor only; no carried masses (a point mass on a continuum has no meaning, a patch of heavy pixels has); supports and patches on the box.

## Known before this commit

Nothing of this was run.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| PR9 | rod on a moving base against 1/cos(kL), four bands, with and without a scatter of the modulus | enclosed; upper bound at most 1.05 of the exact value | the claim; as PR4 |
| PR10 | the same part from a grid with thickness 2 and by hand; the sum of the forces of a patch; refusals | equal to 1e-12; messages | only the bookkeeping differs |
| PR11 | the three steps in a study file against direct calls; the limit; refusals | equal to 1e-9; mesh and part within 10 % | the same numbers; a beam of four elements over the height |

## Result

The numbers of PR11 are those of the last run (`rb4_son_kosu.txt`), after the second repair of RB4; the upper bounds were 0.01 % larger in the first.

First run: 3 of 3 passed (`docs/olcumler/rb5_ilk_kosu.txt`).

| ID | Measured |
|---|---|
| PR9 | lower bound 0.08 to 1.1 % below, upper one 0.55 to 1.8 % above the exact largest acceleration |
| PR10 | frequencies identical, responses equal to 1e-12, force of the patch 3.0 of 3.0 |
| PR11 | direct calls and files give the same numbers. Beam of 16 x 4 elements, loss factor 0.03: the step says of its mesh that the largest displacement lies between 8298.5 and 8298.7; that of the part lies between 8509.8 and 8602.1. First frequency 0.009837 Hz on the mesh, 0.009659 to 0.009669 Hz for the part |

The last row is the reason for the slice: a bound without gaps for the mesh is 2.5 to 3.7 % too low for the part, and nothing in the old report said so.
