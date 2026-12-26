# C08: results that say what they are and where they come from

Task C08 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP01_Computational_Mechanics_Core.md`, gate G2. Base commit `acde93b`.

## Need

The audit of 26 December 2026: the result of an analysis does not say which code made it; the file for ParaView holds the smooth stress at the nodes and not that it is smooth; the calculated stresses at the integration points cannot be had without Python. Writing and reading `.vtu` without loss, meshes to and fro, digests of the load cases (T01) and the steps of a history as a table (T02) are there.

## Method

- `results.json` gets `made by` (version, commit, digest of all source files, versions of Python, NumPy, SciPy, platform) and `fields` (components, axes, and for each stress whether it is calculated or smoothed). `fields.vtu` carries the same with the units and digests in its field data, where `read_vtu` finds it.
- `fields.vtu` gets the mean of the calculated stress over the points of a cell beside the smooth one at the nodes.
- `output: {points: true}` writes `points.npz`: stress at every integration point of every case, plastic strain of a history, places and volumes, in double precision.

## Known before this commit

`bracket.yaml` was run once and its files looked at.

## Checks

`tests/toporlogy/test_result_files.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| RF1 | `fields.vtu` read back: points, displacement, stress of the cells against the solution, T6, T10, Q9 with two cases and a combination | the same bits | the writer prints the shortest text that gives the same number |
| RF2 | `points.npz`: stresses, places, volumes against the solution; weighted sum against the mean of the cell; load that the stresses carry through the part against the force on it | same bits; 1e-12; 1e-9 | as above; the same sum; statics |
| RF3 | What the file says of itself: components in the order of the arrays for plane stress, plane strain, a body of revolution, solid; units, digests | as said | a reader without this library |
| RF4 | Smooth and calculated stress of a coarse mesh differ, and the names say which is which | as said | the reason for the task |
| RF5 | A part and its loads turned by 90° about z: calculated stresses in the axes of the file turn with it | 1e-10 | the same problem in other axes; rounding of the solution |
| RF6 | `made by`: the same code has the same digest, one more line another one; no repository, no version: None and no error | as said | the plan: source hashes |
| RF7 | A history: stresses and plastic strain of its states; a file with heat only | as said | other kinds of files |

Before and after: all other entries of `results.json` of the older examples.

**Falsifiers.** RF1 or RF2 with one bit of difference. RF5 above 1e-6.

## Not here

A binary form of the `.vtu` (ParaView reads the text), a series of files for a history, restart of a history from the command (from Python: `PartHistory.checkpoint`). Results of designs, which have their own record.
