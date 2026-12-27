# V01, continued: what a result takes for granted, and where it comes from

Asked for by the user on 27 December 2026 ("YKN ile birlikte varsayımları kaynakçaları falan da işleyelim"); task V01 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP12_Verification.md` and the part of V05 that wants errors of the model beside those of the calculation. Base commit `579788a`.

## Need

- The 55 claims carried 127 sentences about what they assume, each in its own words. "Small displacements" stood there four times in four versions, so nobody could ask what falls when displacements are not small. YKN had 127 conditions without a single one in common.
- An analysis of a part prints what its method was tested for, and not what it assumes about the part. Whoever reads the report has to know that supports are rigid, that the part has no residual stress and that inertia is left out.
- One assumption was looked at, by a rule of thumb: a warning when the largest displacement passes 5 % of the size of the part. **It misses the common dangerous case.** A strip between two walls that bends by half of its thickness, 1 % of its length, is 12 % stiffer than the linear solution says; the rule is silent. For a cantilever whose end moves by a tenth of its length it warns, and the linear solution is right to 1 %.
- The bibliography has 350 entries. How much of a source was read stood in free text, in some two dozen wordings; 143 entries are named nowhere in this repository. The notes for YKN recorded unread sources as `basis: source`, which YKN's own rule SSS-MEM-006 forbids.

## Method

- **A register** (`configuration/assumptions.py`): one name for one assumption, why it is made (YKN's words: idealization, condition, truncation, hypothesis, law) and what happens when it does not hold. Claims, analyses and theories name them. YKN gets them as conditions `A.<name>` with the same text in every contract, and as one axiom each.
- **The next terms of large displacements** (`fem/mesh/second_order.py`). With ε + ½ HᵀH in the place of ε and Hooke's law, u(λ) = λu₁ + λ²u₂ + λ³u₃ + …; each term follows from the one before with the factors of the linear solution. Two numbers come out of two back substitutions: by what part the loads move their points further, and by what part the largest stress changes. A third one says what pressures that turn with their faces would add. The rigid face of a reference point has the second term of its turn; the third term of the series is not calculated then. The warning `large_displacement` now goes by these numbers where the solution was a direct one, and by the old rule elsewhere.
- **`assumptions`** in `results.json`, in the report and in the terminal (`execution/assumed.py`): *holds* and *does not hold* are calculated, *open* means that the program cannot know it. The section `assumptions` of an analysis file takes a reason for an open one, which is printed.
- **Sources**: `Reference.read` with one of five words; `docs/kaynakca.md` and `docs/kaynakca.bib` say what is used where; a contract in `science/sources` for each function that names its sources, so that `ykn impact REF-…` finds what rests on one. An unread source is `background` and never `implements`. `ykn refs verify --online` needs a network that this workspace does not have; a weekly job (`.github/workflows/sources.yml`) runs it.
- **Theories**: eight more files in `science/theories`. Seven tables `[code.…]` tie functions of the library to them; YKN reads the source of the function and derives it from the assumptions.

## Known before this commit

- Trials while writing `second_order`: cantilever with a way of 10 % of its length, −1.03 % calculated and −1.01 % found with large displacements; clamped strip with a deflection of 0.1, 0.5 and 1 times its thickness, −0.68, −17.5 and −70 % against −0.66, −11.8 and −26 %; strut with 5, 10 and 30 % of its buckling load, 6.3, 13.4 and 50 % against 6.3, 13.6 and 58 %. The terms agreed with those of a separate energy in torch to 1e-8 for a plate in both plane states, a solid and a warm ring.
- The first version left out the work that the face forces of a reference point do on the second term of its turn; the comparison with a stiff block in its place (AS4) was 10 % off and showed it.
- AS5 was tried with two thicknesses: 0.2047 and 0.2134 for 2/9 = 0.2222.
- YKN derived all seven functions in a trial. One API call to Crossref was refused by the network (HTTP 403).
- Not run before this commit: `test_assumptions.py`.

## Checks

`tests/toporlogy/test_assumptions.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| AS1 | Second and third term of five parts (both plane states, solid, warm ring, Q4 with pressure) against those of an energy written separately in torch and solved with ± h and ± 2 h times the loads | 1e-5 of the larger term | the four solutions leave an error of the order h⁴ with h = 0.05 |
| AS2 | Strut: 3/2 P ∫w′² over the work of the loads; strip between walls: the energy of the mean stretch ½ w′² | 1 % and 2 % | shear is left out in the closed forms; it adds about (h/L)² times a small number, more for the strip |
| AS3 | Nine beams, changes up to a tenth: the terms against the solution with large displacements | a quarter of the change, and the sign | a number for a decision, not a result; the next term of the series is of that size at 10 % |
| AS4 | A force on an arm, plane and in space: rigid face of a reference point against a block a million times stiffer | 1e-3 | the block is not quite rigid, and its cells are a little different |
| AS5 | Ring under pressure: the share of the turning is 2/9 of the second term | 1 % after going to a thin ring in two steps | 3 E I/R³ against 4, known; the ratio changes with t/R in a straight line |
| AS6 | Histories, iterative solutions, a part that does not move | refused with a reason; zero | nothing may be told that was not calculated |
| AS7 | Strip between walls at 1 % of its length: does not hold; cantilever at 8 %: holds | the verdicts | the two cases that the old rule gets wrong |
| AS8 | Each of the five other calculated assumptions: one file where it holds or is open, one where it does not | the verdicts | a check that cannot fail is none |
| AS9 | Reasons in the file: printed, wrong names and empty reasons refused at their place | as said | the rules of this file |
| AS10 | A load that comes during t_r: exceeds the static answer by 1/(π f t_r) at most, 200 random cases; the time in the report | the bound itself, reached to 1 %; 5 % for the printed time | the bound is derived in `slow_load.theory.toml`; the time is printed with two digits |
| AS11 | Heat, frequencies without loads | the names that belong there | an assumption about loads has no place where there are none |
| AS12 | One name, one text, one condition; every name is used; conditions of the theories are in the register | exact | the purpose of the register |
| AS13 | `toporlogy assumptions [NAME]` | as said, ASCII | the rule of the command line |
| AS14 | No contract says `implements` about an unread source, no note calls it a source; what the notes say about the reading agrees with `read` | exact | rules SSS-PRV-002 and SSS-MEM-006 of YKN |
| AS15 | Used and unused entries: store, page and register agree | exact | one place that says it |
| AS16 | BibTeX: every entry with balanced braces, year, title and DOI of the register, journal and pages where they are told | exact | a file that another program reads |
| AS17 | YKN reads all contracts without a complaint and derives every function that a theory names | no diagnostic; "follows" for all | it is a derivation or it is not |

**Falsifiers.** AS1 above 1e-3 for one part. AS3 with a wrong sign, or off by more than half where the change is below 5 %. AS7 the other way round.

## What the tests can show

That the shares are the first terms of the solution with large displacements, and that decisions with 5 % go the right way for beams, struts and rings. They do not show how good the terms are for shells with many buckling shapes close to each other; there the third term says little. The texts of the register are statements of mechanics that a person should read; a test cannot judge them. Whether an entry of the bibliography exists as it is written is not shown here at all: NOT VERIFIED until the job with a network has run.

## Not here

Contact that closes under load (T03 brings the search for it). The third term with reference points. Terms for iterative solutions. A judgement about `open` assumptions. DOIs for the 150 used entries that have none.

## Result

First run (`docs/olcumler/fd_v01b_ilk_kosu.txt`): 11 passed, 16 failed, 1 skipped (YKN is not in that environment). Fifteen failures were faults of the tests: a material without a region, a part without an expansion, `element` at the part instead of the mesh, keys of a fatigue curve that do not exist, and in the case for `dead_loads` a pressure on the side of a beam, which does next to nothing when it turns (it presses on the end of a strut now). The page of the sources was not up to date. No limit was changed. **Two faults of the new code came to light:** shares of rounding errors were told for a part that does not move, and 100 % was printed as `1e+02 %`.

| ID | Measured | Verdict |
|---|---|---|
| AS1 | at most 2.9e-08 of the larger term, over five parts | met |
| AS2 | strut 0.05924 against 0.05922; strip −0.00706 against −0.00697 | met |
| AS3 | cantilever with a way of 25 % of its length: −6.4 % told, −5.8 % found; strip with a quarter of its thickness: −4.3 and −3.8 %; strut at 8 % of its buckling load: 10.5 and 10.6 % | met |
| AS4 | 1e-05 and 2e-05 for the second term, 5e-05 for the stresses | met |
| AS5 | 0.2221 for a thin ring, 2/9 = 0.2222 | met |
| AS6 to AS9 | as said | met |
| AS10 | bound reached to better than 1 %, never passed | met |
| AS11 to AS16 | as said; 232 of 350 entries are used here, 5 were read as a whole, 17 in parts, 14 as abstracts, 139 not, 57 without a record | met |
| AS17 | 236 contracts, no diagnostic, seven functions derived (YKN `08f5ba5`) | met |

**Falsifiers.** None spoke.

**Behaviour that changed.** The warning `large_displacement` goes by the calculated shares after a direct solution. A slender cantilever no longer gets it at 5 % of its length, a clamped strip gets it at 0.6 %. The key `large_displacement` and its level stayed. A claim names its assumptions by their names in the register, and `Source` has no field for the reading any more; it asks the bibliography.

**Not verified.** The DOIs against Crossref: the network of this workspace refuses the register. The job `sources` has not run yet.

## Added on 27 December 2026: bodies of revolution with a pressure

`second_order` took what turning pressures add from the module for buckling, which refuses bodies of revolution. Every file with `plane: axisymmetric` and a pressure ended with that refusal from `cb127f2` on, among them two examples of the library; the tests of the slice had none, and the whole suite was not run after it. The turning of pressures has a function of its own now, with the growth of the rings.

| ID | Check | Limit | Reason |
|---|---|---|---|
| AS18 | a tube under pressure whose ends cannot move, once as a ring in plane strain and once as the section of a body of revolution: all shares of `second_order` against each other | 1e-3 | the same mechanics; both meshes are fine |
| AS18 | the derivative of follower loads around an axis against differences of the loads | 1e-8 | the loads are a polynomial of the third degree in the displacements |

**Result.** Both met: the shares agree to 1e-9 (−0.0525, 0.0054, −0.0249, 0.0357, 0.0454), and the two examples and the files with a pressure run again.
