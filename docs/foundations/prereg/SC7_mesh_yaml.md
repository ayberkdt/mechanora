# SC7 — stress, buckling and frequency on a general mesh from YAML (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task NEW-8 of `docs/advanced_mechanics_materials_research/backlog.json`, found while SC3 was written. Production code: `configuration/mesh_build.py`,
`configuration/components/responses.py`, `configuration/helpers.py` (masks), rules in `configuration/catalog.py`. Tests: `tests/toporlogy/test_mesh_yaml_responses.py`.

## Why

SC3 gave general meshes the responses that the grid has, in Python. A configuration with `domain: {type: mesh}` still knew compliance, a volume constraint and MMA only, so the command line, the run folder, the report and the sweeps could not reach them.

## What a mesh configuration may say now

- **physics:** `elasticity` or `modal`, which solves the statics as well; `material.rho` belongs to `modal`.
- **objective:** `compliance`, `volume`, `stress`, `buckling`, or `maximize` of `min_eigenvalue_ks`.
- **constraints:** `volume`, `compliance`, `stress`, `buckling`, `min_frequency`, with the parameters and default bounds of the grid.
- **stress:** at the centre of every cell, von Mises or Tresca against `sigma_lim`; `exclude` leaves out the cells whose centre lies in the shapes.
- **optimizer:** `mma` or `gcmma`.

Everything else is refused as before, with the key and the reason. Shells keep compliance and volume. Load histories stay in Python: a path, a law and a response of the path are functions there.

**Known before this commit:** the refusals of the old path, from the rules of the compatibility matrix. For the two demands of the example the uniform column was computed with the Python API of SC3: load factor 1.54 at density 0.5 and 12.3 when
solid, frequency 0.002422 and 0.004844. Of the new path nothing has run but ruff and mypy.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| MY1 | value and gradient of the objective and of every constraint at a random design, against the same study written in Python: stress on Q4, T3, H8, in plane strain, with Tresca and with a zone left out; buckling with and without a held load; lowest frequency; volume as objective, compliance as constraint; the largest lowest eigenvalue | bits | the configuration only builds objects; the numbers go through unchanged |
| MY2 | the example `mesh_column2d.yaml` (least volume of a column under a buckling and a frequency limit) through the command line: exit code 0, so converged and both limits held; volume | below 0.45 | the uniform column needs a density of 0.51 for the same two limits (E and stress modulus go with its cube, mass with its first power); a design that does not save a tenth shows nothing |
| MY3 | the resolved configuration builds the same study | bits | it is what a run folder keeps |
| MY4 | refusals: 19 configurations, each with an error at its key; on a shell all new keys | exact | a silent change of the problem is worse than an error |
| MY5 | GCMMA with a stress limit on a T3 mesh: feasible, and less volume than at the start | order | that it runs through this path; its quality is not judged here |

The anchors of the older mesh and shell configurations (AY1 to AY6, AX1 to AX8, SY and SX) stay in the suite. Three configurations that AY4 expects to be refused (`objective: volume`, a compliance constraint, `physics: modal`) work now; they move from there to MY1.

## Not in this slice

Quadratic cells in YAML; projection and its schedule; orthotropic cells and strengths of other criteria; load histories.

## Result (2026-12-24)

**Run 1** (`docs/olcumler/sc7_ilk_kosu.txt`, at `485973d`): 28 passed, 9 failed. All nine were faults of the set-up; the production code was not changed after it.

- **MY1, five cases:** the study written in Python took the length of the loaded edge as 1. The configuration divides by the computed length, which is 1 up to its last bit, so the loads differed there. The Python side divides now as well.
- **MY1, held load:** the load to be held buckled the beam by itself, and the code said so. It is 25 times smaller now.
- **MY2:** the design was not converged after 150 iterations, so the exit code was 1. The example now allows 400 and stops at 225 with the same tolerance.
- **MY4, one refusal:** objective and constraint were both the compliance, and the error about the name came before the one about the missing bound.
- **MY5:** after 30 iterations the design was 0.4 % over its limit, because the scale that ties the aggregate to the largest stress still moved. The table had set no number of iterations. With 90 allowed it converges after 82.

**Last run** (`docs/olcumler/sc7_son_kosu.txt`): 37 passed.

| Check | Result |
|---|---|
| MY1, MY3 | nine studies, value and gradient equal to the last bit, also from the resolved configuration |
| MY2 | exit code 0; volume 0.273 (0.276 before the correction below) against 0.51 for a uniform column; buckling limit reached, lowest frequency at least 8 % above its limit; 25 s |
| MY4 | 19 refusals and 7 on a shell, each at its key |
| MY5 | volume 0.500 → 0.350, stress at 1.0001 of the limit |

**Corrected after the first run with the oldest supported versions** (24 December 2026, NumPy 1.26.4, SciPy 1.12.0): there the example of MY2 did not converge within 400 iterations. That was not a matter of the versions. With other perturbations of the mesh (seeds 1 to 3) it did not converge in the main environment either, and in
four of the twelve runs of the table a limit was missed, by 0.2 to 3 % (`docs/olcumler/sc7_ayarlar.txt`). After the first 100 steps the largest change of a density per step stayed between 0.02 and 0.2, the move limit; the registered run had stopped in a quiet moment.

| Setting of MMA | Runs that converge | Volume |
|---|---|---|
| default asymptotes, 400 iterations | 3 of 12 (four meshes, three environments) | 0.270 to 0.280 |
| `asyinit: 0.1, asyincr: 1.05`, 400 iterations | 24 of 24 (eight meshes, three environments), after 239 to 386 iterations | 0.2734 to 0.2745 |

The example now uses the second setting and allows 600 iterations. The limit of MY2 did not change. GCMMA with its defaults reaches the same volume (0.2731 to 0.2736), but in one of four runs only within 400 iterations and at four times the cost.

**What this does not show:** the column is grey (70 %), because the mesh path has no projection; its volume is not that of a part. Stress at the centre of a linear cell is a coarse measure.
