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
