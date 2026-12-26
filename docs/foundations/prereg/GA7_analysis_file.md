# GA7 — from a part to a verdict: one file, one command, one page (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `configuration/analysis.py`, `configuration/drawings.py`, `execution/analyse.py`, `execution/analysis_report.py`, `fem/mesh/findings.py`, `ModelSolution.combined`, `recovery.local_spread`, `adapt(watch=…)`; for topology studies `configuration/mesh_build.py` (generators `drawing` and `file`), `MeshDomain(keep, void)`, drawings of mesh designs in `execution/report.py`. Tests: `tests/toporlogy/test_analysis_file.py`.

## Need

Meshers, supports, solver and error estimate existed as Python functions only. A user with a drawing and a load had to write a program, and nothing told him whether the number at the end can be trusted. Topology studies could only use rectangles and boxes on the mesh path.

## Method

A YAML file with units, checked as a whole before anything is calculated (every problem with its place). Verdicts compare intervals: a limit is PASS or FAIL only if the uncertainty of the value does not reach it, else UNVERIFIED. For a stress the uncertainty is the difference between the single cells and the smooth stress there. The page draws the part with WebGL from data inside the file.

**Considered and not used:** a graphical editor (much larger, and files can be compared and kept); plotly or vtk.js (megabytes and a network); the key `on` for places (YAML 1.1 reads it as true — found while writing, now `where`).

**Limits:** linear statics and natural frequencies. No contact, plasticity, buckling in this path; the Python interface and the study files have some of it. No verdict says that a part is safe.

## Known before this commit

Five files were run while writing: a lug, an L-bracket with refinement, two bonded plates, a hook as topology study, and wrong files. The page was looked at in Chrome (light, dark, 420 px wide). **Not run before this commit:** every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| AN1 | the lug from a file against the same model written in Python | 1e-12 | rounding: the same operations ° |
| AN2 | every kind of part (rectangle, box, drawing, extruded with height and with layers, revolved, solid, `.msh` and `.inp` file, two tied parts): reactions against the known load | 1e-8 of the load | rounding times the condition of the stiffness, 1e-16 · 1e7 ° |
| AN3 | the same part in mm, N and in m, N: stresses and displacements | 1e-9 relative | rounding in two systems of units ° |
| AN4 | combinations with a thermal case against a solution with both loads at once: displacement, stress, energy, reactions | 1e-9 | linear superposition; rounding ° |
| AN5 | verdicts: a bar with σ = F/A against limits 1 % above and below; a coarse mesh whose uncertainty reaches the limit; a sharp corner with and without `where` | PASS, FAIL, UNVERIFIED as expected | — |
| AN6 | wrong files: each problem is named with its place, all in one message; `on:` is explained | — | — |
| AN7 | written files: `results.json` holds the summary, `fields.vtu` reads back with the displacements, the numbers in the page are the numbers of the solution to 2⁻¹⁵ of the range | — | — |
| AN8 | cantilever, first bending frequency against Euler–Bernoulli (length 20 h); its estimated error against a finer mesh | 1 %; factor 3 | shear and the T6 mesh of a beam 20 h long; an estimate of the right size ° |
| AN9 | what is noticed: linear cells, open gap, large displacement, nearly incompressible, yield, coarse mesh; nothing for a good model | — | — |
| AN10 | command: exit codes 0, 1, 2; `--check` prints names and free motions | — | — |
| AN11 | topology study on a drawing and on a mesh file: cells of `keep` stay 1, volume constraint met with them counted, same result when the resolved config is run again; the report shows the design | 1e-6; bits | bisection of the volume multiplier; the same operations ° |
| AN12 | `adapt(watch=…)`: with a singular support corner the watched fillet settles, the note still names the corner | — | — |

° The repository's own check found this reason missing; it was written after the runs. The limit is the one of the commit.

## Additions after the first run (written before AN13 and AN14 ran as tests)

First run: 19 of 24 passed; log `docs/olcumler/ga7_ilk_kosu.txt`. AN3 and AN8 led to two changes of the code, which get checks of their own:

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| AN13 | estimated energy error of thin parts in bending with **one layer of cells** (bar and plate of T10, strips of T6 and Q9) against a finer mesh | estimated / true between 0.5 and 1.5 | seen while repairing: 0.64 to 1.02; before the repair 4 to 10 |
| AN14 | the same drawing in mm, in m and at another place: same cells, points to round-off, corners and named points exactly where they were drawn | 1e-12 of the size | 32 random drawings; before the repair 39 of 40 other drawings gave another mesh |

## Result

Last run: all of 24, and the eight cases of AN13 and AN14; log `docs/olcumler/ga7_son_kosu.txt`. Of the five failures of the first run

- **AN3 found a defect:** the same part in metres had another mesh than in millimetres (same number of cells, points up to 0.03 mm apart), and displacements 2e-5 apart. The mesher decides between equals many times (four corners on one circle, triangles of one size), and round-off decided. It now works in units of the part with rounded numbers and puts the boundary back exactly. Results of two units agree to 1e-9. The same measure makes meshes equal between machines that round differently; that was not tested.
- **AN8 found a defect:** the estimated error of a beam with one layer of T10 cells was 0.25 instead of 0.014 in the frequency. A patch of long thin shape did not determine its polynomial well enough and fell back to a constant. The polynomials now live in the principal axes of the patch, and one degree is given up before the slope is. Estimated over true error for one layer of cells: 0.64 to 1.02 (before: 4 to 10). On the thick cylinder and the sphere of GA5 nothing changed by more than 0.03.
- **AN9 found a defect:** `joined(a, b, tol=0)` still united nodes at exactly the same place. Two parts of a file that touch were bonded without a tie being asked for, where their nodes met. `tol=0` now leaves them apart.
- **AN6 found a gap:** an unknown key at the top hid all problems outside the parts.
- AN11 failed for a mistake in the test (a module called as a function); AN6 had one more (a crossing polygon whose two halves cancel is refused for having no area).

**What the uncertainty in a verdict is:** the difference between the single cells and the smooth stress at the place of the limit. It is an experience and not a bound. The thin-part check (AN13) shows an estimate that is up to 36 % too small on one layer of cells.

**Not covered:** the page was looked at in one browser (Chrome) at three widths. Contact, plasticity and buckling are not in this path.
