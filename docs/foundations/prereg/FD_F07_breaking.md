# FD_F07 — a brittle part until it is broken

Task F07 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** Damage with a crack band and a phase field existed for single problems. No part could be followed until it breaks: no largest load, no stiffness that is left, no word on how far the answer depends on the mesh. The crack band was tried first in a part with cells from the mesher: it took 1.7 to 2.4 times the energy of the crack, because a crack through crooked cells keeps on pulling. It was not built in.

**Method.** `fem/mesh/breaking.py`, module notes: the cohesive phase field (`core/phase_field.py`, density 2d − d²) with the largest principal stress as its driving force; the load is an unknown that follows the energy of the crack; the part is broken again and again with a crack half as wide. Section `breaking` of an analysis file, `material.fracture`.

**Sources.** Wu's cohesive phase field is used from memory; the paper was not read. What it promises (strength, energy, a straight softening line, no influence of the width) is tested here.

**Known before this commit.** Trials with a bar, a notched strip and a notched beam. In them the first criterion for the end of a step was too weak (the bar carried 4 % too much); it is the change of the stiffness now. The registered tests were not run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| BR1 | bar with a nick, half of it, moved and pulled, widths 8 and 4: largest force over strength times the smallest section | 2 % | the first step takes 1/32 of the energy or less |
| BR1 | its stress over the opening against the straight line; energy of the crack over energy times section | 8 % of the strength; 0.98 to 1.12 | a crack in cells of h takes h/(π ℓ) more on each side of the plane of symmetry |
| BR2 | two widths: largest force | 1 % | what the model is for |
| BR3 | stiffness left at five steps against a linear problem with these damaged cells, put together elsewhere | 1e-8 | the same equations |
| BR4 | edge of a crack of 300 mm where E G/f² is 30 mm: largest load against K = √(E G) with K from the integral of F05 | 5 % | a crack that is long beside its softening zone; the zone costs about 2 % |
| BR5 | notched strip: largest force against the crack band on even square cells, ν = 0 | 5 % | two regularizations of one law |
| BR6 | strip with a crack in the middle: half with a plane of symmetry against the whole: load; energy | 1 %; 5 % | the mirror image |
| BR7 | on every path: work that did not come back never falls; it is that of the crack | -1e-6; 15 % | no energy from nothing; principal stress as driving force |
| BR8 | from a file: verdicts, ParaView file, page; refusals; a part that is not followed to its end | as said | the plan: no failure without its uncertainty |
| BR9 | bar in space, H8 | 2 % | the same code |

**Falsifiers.** BR4 above 15 %, BR5 above 15 %.

**What the tests can show.** That the largest load follows from strength and energy for one crack in a brittle part. No tested part was compared.

**Not here.** Metals that tear, fatigue, dynamics and branching, a crack that closes, parts of several materials, scatter of the strength over the volume (Weibull).

## Result

First run (`docs/olcumler/fd_f07_ilk_kosu.txt`): 9 passed, 1 failed. No limit was changed.

**The falsifier of BR4 spoke.** The check stopped at a mistake of the test (its crack was looked for with a list where a function is needed). With that corrected, the part carried 16 % more than fracture mechanics says, beyond the 15 % at which the method was to be given up. The search went through the driving force (the energy of all tensile principal stresses instead of the largest one: no change), quadratic cells, cells that are even around the crack, and steps, until the turns between displacements and damage showed the cause: a mistake in the code. What the damage of a node lacks to balance was measured by the volume of the largest cell in the mesh. Here cells of 120 mm lie beside cells of 0.45 mm; the small ones counted as balanced from the first turn on, and the energy of a step stayed spread over too much material. Measured by its own volume, with nothing else changed (force, cells, tolerance, the registered mesh), the part carries 1.020 times what fracture mechanics says. The method stands. The other checks passed before because their cells are all of one size.

**Changed after the first run.**

- Cracks that are in the part from the beginning have the damage 1 on their faces and the profile of a crack around them (`cracks`): 0.997 instead of 1.020.
- Displacements of second degree with linear damage (T6, T10): the analysis takes the cells of the file as they are.
- The beam of BR8 stood on two points. It stands on two faces of 6 mm now, and a block on two points is a check of its own: material gets soft at the points without being cracked, the part loses 5 times the energy of its crack, and the analysis says so (`energy_of_the_crack`).
- The work that did not come back is summed with a power law between two points of the path; straight lines were far too much at its end.

| ID | Measured | Verdict |
|---|---|---|
| BR1 | force 1.0086 and 1.0033 times strength times section; line 7.3 and 6.5 %; energy 1.040 | met |
| BR2 | 0.52 % | met |
| BR3 | 2e-14 | met |
| BR4 | 1.162 in the first run; 0.997 with the mistake corrected and the crack opened (1.020 as it was called then) | **missed**, met after the correction |
| BR5 | 146.9 N against 143.5 N, +2.4 % | met |
| BR6 | loads the same to 13 digits, energies too | met |
| BR7 | never falls; 1.0006 (bar), 0.905 (strip), 0.991 (long crack) | met |
| BR8 | 1.453 with 14 % open; PASS, FAIL and the refusals as said | met |
| BR9 | 1.0108 | met |

**Mesh and width**, long crack of BR4, load over that of fracture mechanics (checks added after the first run; the softening zone lowers the load by some per cent, so 1 is not the goal):

| cells | h/ℓ 0.60 | 0.45 | 0.33 | 0.23 | 0.17 | 0.12 |
|---|---|---|---|---|---|---|
| T6, ℓ = 3 mm | 0.986 | 0.970 | 0.959 | 0.952 | 0.947 | |
| T3, ℓ = 3 mm | | 1.032 | 1.003 | 0.993 | 0.987 | 0.979 |

T6 with h/ℓ = 1/3 gives 0.959, 0.963 and 0.957 for ℓ = 3, 2 and 1.5 mm. The load grows with h/ℓ by 0.09 (T6) and 0.16 (T3) of itself; the uncertainty of an analysis takes 0.3 and 0.5 times h/(π ℓ), 0.095 and 0.159.

**Example.** [`notched_beam.yaml`](../../../examples/analysis/notched_beam.yaml): widths 24, 12 and 6 mm carry 5.03, 5.01 and 5.18 times the load, 34 s.
