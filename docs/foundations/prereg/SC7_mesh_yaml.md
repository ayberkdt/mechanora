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
