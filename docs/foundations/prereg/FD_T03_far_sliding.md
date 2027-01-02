# FD_T03 — faces that slide over many cells, and faces that touch themselves

Task T03 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3), what was open after [FD_T03_contact](FD_T03_contact.md). Limits below were written before the first run of the tests.

**Need.** The faces kept the partners of the drawing. A pin that rides over a cam got the height of the tangent at its start, and a warning; the plan leaves the task partial as long as large sliding and self contact are missing.

**Method.** `fem/mesh/touching.py`, module notes, who meets whom: pairs, normals and gaps are made again at the places that the nodes have reached and the state is solved again until these places stay (1e-8 of the size of the parts); with friction the way comes in steps, and the slip of a step is measured with the pairs at its end. `ElasticModel.contact(..., far=True)`, in files `sliding: finite`. One face for both sides is split by who looks at whom (`_two_sides`). The stiffness is assembled once.

**Known before this commit.** Trials. A block pushed 0.7 and 3.37 over a base with cells of 0.5 against one that is drawn there: 6e-7 to 8e-7 of the largest displacement at a strain of 1e-6 (the difference grows with the load, since the pairs are made at the deformed places). In space, tetrahedra and hexahedra, with friction 0.3, after a way of 3.37 against one of 0.05: 9.3e-6 and 2.4e-6. Friction force over normal force 0.29999987 on the way there and back. A round tip on a wave at four places: height within 8e-4 of the amplitude; with the partners of the drawing it is wrong by more than ten amplitudes. A slot that closes as one face and as two named ones: no difference. CalculiX 2.21 was run on the block in space, too: its long way (`*CONTACT PAIR, TYPE=SURFACE TO SURFACE`, NLGEOM) differs from its own short one by 4.8 % of the largest elastic displacement without friction and by 18 % with it; on the short way it agrees with this code to 1.4 %. It is therefore no reference for a long way, and none is claimed. Not tried in any form: the force along the way of FS4, FS5's refusals, FS6 on a base that ends under the block, FS7.

**A fault found on the way.** Where a face of quadratic triangles was covered in part, the area of a node could come out negative (the functions of its corners have a positive integral over a whole facet only), and the calculation ended in a singular matrix. Such facets are not used in the mean any more, and nodes that are held one by one get their share of the whole facet times what is covered.

| ID | Check | Limit | Reason |
|---|---|---|---|
| FS1 | a block pushed over 6.7 cells without friction against the same block drawn there, Q4, Q9, T6 and H8, T10 | 1e-5 of the largest displacement | strain 1e-6; stop at 1e-8 of the size |
| FS2 | with friction 0.3, T10 and H8: after a long way against a short one that ends at the same place | 1e-4 | steady sliding forgets the way |
| FS3 | there and back: friction over normal force on both ways; just after turning back it lies between | 1e-5; as said | Coulomb's law |
| FS4 | a round tip pressed on a wavy track at seven places: height against the envelope; force along the track against the weight times the slope of the envelope | 0.5 % of the amplitude; 2 % of the largest | geometry; virtual work, no friction |
| FS4 | the same with the partners of the drawing: height | off by more than one amplitude at the far places | control: the check can fail |
| FS5 | a slot that closes: one face for both against the two named sides; a round hole and a face that sees nobody | 1e-12; refused with the reason | the same pairs |
| FS6 | a block that hangs over the end of its base, all elements: areas positive, balance of forces | as said; 1e-6 | the fault above |
| FS7 | from a file: `sliding: finite` gives the height of FS4 and no `slides_far`; with `small` the warning names the key; a motion refuses it | as said | — |

**Falsifiers.** FS4: an error of the height that does not fall with the cells of the track.

**What the tests can show.** That the faces meet where they are and that friction acts over the whole way, for parts that stay in the theory of small strains and small turns.

**Not here.** Parts that turn far or yield while they touch, wear, contact in a history or a vibration.

## Result

First run (`docs/olcumler/fd_t03_uzak_ilk_kosu.txt`): 10 passed, 8 failed. No limit was changed.

**A limit that is missed (FS4, the force along the track).** 6.0 % of the largest slope instead of 2 %. A tip pressed as lightly as this rests on one node, and the force has the normal of that node; the normals of neighbouring nodes are 1.9 degrees apart with 24 cells across the tip. With 48 cells it is 2.0 %, with 96 cells 1.1 %; the height does not depend on it. The first stays as an expected failure, the run with 96 cells was added.

**Faults of the tests.** FS1 combined a load case that did not exist (no push where the block is drawn at its place). FS5 compared the face that is split with two named ones whose roles were exchanged (7e-10 apart); with the same roles there is no difference. FS5's round hole needs a distance `within` that reaches across it. FS7 had a wrong key.

**Faults of the code that FS7 showed.** Without friction the slip was not calculated, so that the warning `slides_far` could not come: it comes now. A part that is only moved got the error `balance` (rounding compared with forces that are zero) and, since it moves far, `large_displacement`; the first compares with the size of the inner forces now, the second looks at the motion of each part without its mean where faces slide far.

| ID | Measured | Verdict |
|---|---|---|
| FS1 | Q4 8.0e-9, Q9 4.8e-9, T6 1.7e-7, H8 1.4e-8, T10 2.1e-8 | met after the correction of the test |
| FS2 | H8 8.5e-8, T10 1.8e-7 | met |
| FS3 | 0.29999987 on both ways; 0.110 just after turning back | met |
| FS4 | height 7.5e-4 of the amplitude at the worst of seven places | met |
| FS4 | force along the track 6.0 % with 24 cells, 1.1 % with 96 | missed; met with the finer tip |
| FS4 | partners of the drawing: 4.6 and 7.6 too high for an amplitude of 0.5 | met |
| FS5 | no difference; refusals as said | met after the correction of the test |
| FS6 | areas positive; forces 1e-8 | met |
| FS7 | as said | met after the correction of the code |

**Falsifiers.** None spoke: with twice the cells of the track the height is as good (7.7e-4, it is the tip that decides), with twice the cells of the tip it is 3.0e-4.

**State.** The plan leaves the task partial while large sliding and self contact are missing. Both are there now, for parts that stay in small strains and small turns. Contact with yielding, in histories and in vibrations is not there. NOT VERIFIED with any measured contact.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_far_sliding.py::test_fs4_the_force_along_the_wave[24]` | check corrected | `test_far_sliding.py::test_fs4_the_force_along_the_wave` |
<!-- /vv_kapanan -->
