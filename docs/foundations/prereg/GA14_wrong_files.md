# GA14 — analysis files with mistakes (preregistration)

Preregistered 2026-12-26 (commit time of this file), branch `feat/analysis`. Production code: `configuration/values.py` (new), `configuration/analysis.py`, `configuration/drawings.py`, `configuration/registry.py` (`respell`), `configuration/analysis_reference.py` (`keys_text`), `execution/analyse.py`, `execution/cli.py`, `core/drawing.py` (`check`), `fem/mesh/model.py` (`check_constraints`, words for free motions). Tests: `tests/toporlogy/test_wrong_files.py`.

## Need

A file is what a user writes, and everybody makes mistakes in it. GA7 checked nine wrong files by hand. Here every entry of five small files, which together use every kind of part, support, connection, load, limit and result, was replaced by 17 wrong values and left out once:

| | 7 956 changed files |
|---|---|
| read, meshed and set up | 1 046 |
| refused with the place in the file | 6 066 |
| **ended in an exception from somewhere inside** | **844** (10.6 %) |

Among them the commonest mistakes of all: a missing support, a thickness or a cell size of zero, Poisson's ratio 0.5, a safety factor of zero (division by zero), contradicting supports. Further gaps seen on the way:

1. A limit at a place that does not exist was found only after the whole calculation.
2. A key given twice (two sections `loads:`) lost the first one without a word.
3. A cell size in the wrong unit (0.005 for 5 mm) would have filled the memory.
4. A hole inside a hole gave a message about edges of the mesh; the place named for a crossing was the corner at which the side begins, up to a whole side away.
5. **Limits on principal stresses compared magnitudes:** a limit of 30 for the largest tension failed where all three principal stresses are compressive, −50 the largest.
6. The advice after an error named commands for studies; a study given to `analyse` got a list of unknown keys. Whoever has only the installed package could not look up the keys.

## Method

* **Kinds of values** (`values.py`): number with a range, list of numbers with a length (also as many as the part has directions), words, tables of names. The tables of the reader state them once for every key; the refusal, the unit and the text of `analyse --keys` come from the same statement.
* **One kind of error.** `run_analysis` raises `ConfigError` with a place for problems of the mesh, the model and the solution, too. The cause stays attached. Exit code 2.
* Places and names in results and limits are looked up before the calculation. Keys given twice are refused by the reader of the studies, which files of parts now use as well.
* The number of cells is estimated from the area or the sampled volume; above `solve.max_cells` (200 000 if not given) the file is refused before a mesh is made.
* `max_principal` is judged by the largest tension, `min_principal` by the largest compression, components and displacements by their magnitude; the reference says so.

## Known before this commit

The table above, and the same files with the new checks: no other exception in 7 956, a refusal names the section that was changed in 98 % of the cases (the others name what depends on it: a support at a side that has lost its name). The files of WF3 without `plane` were calculated: no other exception. The factors for the number of cells were measured on a plate and a block. **Not run before this commit:** the test file; WF2, WF5, WF6, WF7 and WF9 in any form.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| WF1 | the 7 956 files: other exceptions | 0 | each is a mistake that a user can make |
| WF2 | 1 500 examples with two entries changed at once, drawn at random, values that were not used before: other exceptions | 0 | blind test of the same rule |
| WF3 | everything that WF1 lets through is calculated and written as a page: other exceptions | 0 | nothing may fail after the calculation |
| WF4 | refusals that name the section that was changed | 95 % | a removed name shows at the entries that use it |
| WF5 | a value outside for every range, length and word in the tables; 16 values that depend on the rest of the file | refused at that key, all | exact |
| WF6 | cube with the same stress everywhere, four states: value, verdict, reserve factor | 1e-9 | constant stress is exact |
| WF7 | the place named for a crossing: circles over an edge and over each other in a plate of 100, polygons that cross themselves | 1 mm; 0.05 mm | arcs are checked as chains of straight pieces; four digits are printed |
| WF8 | terminal: exit code, place, next command; both wrong commands; all keys shown, ASCII | exact | — |
| WF9 | estimated number of cells against the mesh, seven parts; refusal of a size a thousand times too small | within 50 %; 1 s | it only has to tell thousands from millions |
| WF10 | `center` and `centre`; a polygon that repeats its first point; an open range | same mesh | exact |

## Result (2026-12-26)

First run: 9 of 15 tests; log `docs/olcumler/ga14_ilk_kosu.txt`. All six failures were mistakes in the test file: a name looked up in the wrong module (four times), an empty name counted as wrong where it is allowed, a file used after it had been overwritten; a count of values that I had guessed (944 instead of more than 1 000). The slow part then had one real failure, WF2.

**WF2 was missed as registered, and it mattered:** one of the 1 500 files filled the memory until the system killed the process. One corner of a drawing had moved to 100 m, which leaves a sliver with an angle of a hundredth of a degree. The sides of such a sliver do not appear in the triangulation; the mesher halved them again and again, 6 500, 63 000, … 1.8 million pieces. My estimate of the number of cells looks at the area only and could not see it. Now every step of the mesher counts and stops (`mesh_outline(…, most=…)`, for files `solve.max_cells`), a refinement ends there with a remark, and sides that have become eight times as many are given up as nearly degenerate.

| ID | Measured |
|---|---|
| WF1 | 7 956 files: no other exception |
| WF2 | after the repair none in 1 500 with the registered seed, none in 1 500 with another one; the longest takes 11 s (the sliver) |
| WF3 | 1 045 files calculated or refused with a place: no other exception |
| WF4 | 98 % |
| WF5 | 944 values and 16 in files, each refused at its own key |
| WF6 | values and reserve factors exact, verdicts as registered |
| WF7 | within the limits for 80 pairs of circles and 40 polygons |
| WF8, WF10 | as registered |
| WF9 | estimate within 50 % for the seven parts, refused in less than a second |

**Added after the first run** (`test_wf11`, `test_wf12`):

* Folders of results were named after the analysis as written: `flange v2/3` made two folders in each other, a colon fails on Windows, and two runs in the same second wrote into one folder. Names with markup are shown as text on the page.
* The limit on the number of cells, for a size, a side, an arc, the layers of a wall and a growth of nearly nothing.
* A density that does not go with the modulus (7850 next to N and mm, the commonest mistake in a file without `units`) gives a warning: √(E/ρ) is a speed of sound, and between rubber in m/s and diamond in mm/s nothing lies outside 20 to 3·10⁷.
* The pages said that a `.vtu` can be read as a mesh. It cannot, only written; the sentences are corrected.

**What stays:** a range can only refuse what is never right. A force of 5 kN written as 5 N, or a wrong sign, gives a clean answer to the wrong question; the summary shows loads, reactions and the deformed part for that reason.
