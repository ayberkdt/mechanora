# FD_F06 — how long a crack takes to grow

Task F06 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** `paris_life` knew one crack with one factor Y and one load. A part with a crack had K (F05) and a programme of loads (F03, F04) and nothing that brought them together: no variable amplitude, no overloads, no crack that finds its own way through a mesh, no word on when the answer ends.

**Method.** `core/crack_growth.py` (laws of Paris, Walker and Forman, Wheeler's overloads, the sum over a programme), `execution/part_growth.py` (a new mesh for every step, direction from K_I and K_II, three lives), section `growth` of an analysis file; module notes. In the plane a crack may turn now (`fem/mesh/crack_front.py`): each tip has the axes of the piece that ends there.

**Sources.** The equations are those that are written everywhere. The papers of Paris and Erdogan, Walker, Forman, Wheeler, and Erdogan and Sih were not read; the angle of the largest hoop stress is derived. The stress intensities of a crack in a strip (Feddersen, with Tada's correction) and of an arc under pull from all sides are used from memory; both are met here by a calculation that does not know them.

**Known before this commit.** Trials: a crack in the middle of a plate gave 0.3 to 0.5 % more programmes than the closed form, cracks at 30, 45 and 60 degrees turned within 0.05 degrees of theory, an arc 0.04 to 0.7 % in K_I. The registered tests were not run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| CG1 | K that does not depend on the length; Paris, Walker with R = 0.5, Forman: rounds for a given growth | 1e-12 | a quotient |
| CG2 | K = S √(πa), m = 2, 3 and 4.5: against the closed integral | 1e-9 | Gauss points in 400 parts |
| CG3 | programme of three blocks: growth of one round against the programme written out and counted by `rainflow` | 1e-12 | the same cycles |
| CG4 | small cycles that begin to grow at a certain length: against the sum of two closed integrals | 2e-3 | one part of 400 |
| CG5 | constant K, one overload: cycles of delay against the closed form of Wheeler's law | 1e-3 | one cycle in a thousand |
| CG6 | overload in every 50 and every 500 cycles, K = S √(πa): leaps against a loop over every cycle | 5e-3 | two passes that differ by 10 % at most |
| CG7 | file: crack in the middle of a plate, 5 to 30 mm of a half width of 50 mm: programmes; K at every step | 1 %; 0.5 % | the plan; F05 |
| CG8 | the same with steps of 1, 2 and 5 mm | 0.3 % | K²/a is smooth |
| CG9 | the whole plate with two tips against the half with a plane of symmetry | 0.5 % | two meshes |
| CG10 | crack at 30, 45, 60 degrees to the load: first turn; after 12 mm the way at right angles to the load | 0.5 degrees; 10 degrees | K_II within 1 %; it straightens |
| CG11 | arc of 60 and 120 degrees under pull from all sides: K_I; K_II | 1 %; 2 % | plate 15 times as wide; the piece taken for straight |
| CG12 | 5 to 15 mm and, from a file with that line, on to 30 mm: sum against one calculation | 0.3 % | other meshes |
| CG13 | toughness: length at which it breaks; threshold: no end; three lives in order; overloads never help to pass a limit; loads that pull in different directions, contact, history, a crack that is no line: refused | 1 %; as said | closed form; the plan |

**Falsifiers.** CG7 above 3 %, CG10 above 5 degrees.

**What the tests can show.** That K, its direction and the sum are right for a law that is given. How a real alloy grows is in the numbers of the law.

**Not here.** Cracks in solids; short cracks; closure of the faces before K = 0; NASGRO's equation (no source read); a measured growth curve: public ones could not be reached from here, so the comparison with a test is NOT VERIFIED.
