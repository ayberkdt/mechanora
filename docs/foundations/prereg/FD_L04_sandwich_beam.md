# FD_L04 — sandwich beams in bending, cores as they were measured

Task L04 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** Wrinkling, dimpling and crimping of a panel were there (SD5), but no beam test, no crushing of the core under a load, no core that does not stay elastic, and no overview of which way of failing comes first.

**Method.** `core/sandwich_beam.py`, module notes: stiffness from the sections that exist, six ways of failing as loads, curves of the core only as measured points, a card that lists what was not checked, a map over the thicknesses.

**Sources.** The formulas of beam theory are derived; wrinkling and dimpling come from `core/sandwich.py`. No strength, curve or knockdown has a default. No measured beam was compared: none is at hand.

**Known before this commit.** The module was run once on an invented beam to see that it runs. No finite element calculation had been made.

| ID | Check | Limit | Reason |
|---|---|---|---|
| SB1 | stiffness in three- and four-point bending against plane finite elements of faces and core with pads, span over height 9 to 18, core over face stiffness 1/700 and 1/70 | 5 % | the plan's target; the elements know the local bending of the faces |
| SB2 | mean stress of the faces and mean shear stress of the core in the same elements, half way between load and support | 3 % | equilibrium; the core carries a little moment |
| SB3 | a core of square cells with square holes, drawn hole by hole, against the beam with the effective core of one cell (`homogenize_mesh_elasticity`) | 5 % | the plan's target; four cells over the height |
| SB4 | a core that yields (J2 with hardening) in the elements, against the beam with the shear curve of the same material, up to 1.25 times the load at which the core begins to yield | 5 % of the deflection | the shear force does not depend on the stiffness |
| SB5 | curve of a core: strength at the first peak, strain of a stress, energy, end of the data | exact; 1e-12; nan or refused | definitions |
| SB6 | the border between face failure and core shear in the map against t = τL/(2σ); every way of failing against its formula by hand | the cell on each side; 1e-9, wrinkling 2 % | closed forms; thick isotropic core 0.794 (E E_c G_c)^(1/3) |
| SB7 | missing data named, nothing left out; a turned core uses its other strength; two strengths for the shear refused | as said | — |

**Falsifiers.** SB1, SB3: a difference that does not get smaller for longer beams.

**What the tests can show.** That the beam formulas agree with elasticity and plasticity in finite elements. Strengths of real sandwiches are not tested by anything here.

**Not here.** Local bending of a face on a crushing core (indentation), debonding, fatigue, honeycomb walls that buckle, analysis files (a sandwich as `plies` of a wall is there since L02).

## Result

First run (`docs/olcumler/fd_l04_ilk_kosu.txt`): 2 passed, 9 failed. No limit was changed.

**A fault of the code (SB2).** The section was bent the wrong way round: the upper face, on which the loads press, was pulled. With two equal faces nothing shows; with a stronger lower face the loads of the two face failures would have been exchanged.

**What the elements knew and the formula did not (SB1, SB4).** With point loads the short beam with the soft core came out 11.8 % too soft. The pads of the test have a length: the shear force rises under them step by step, which is in the integrals now (5.7 % left). Where it still jumps, the faces have to bend along; that is in the shear angle now (3.9 % left). The yielding core profits from the first of the two (11 % before, 4.8 % after).

**A limit that is missed (SB3, span over height 9).** A core of square cells drawn hole by hole is stiffer than its effective material: 8.5 % with four cells over the height, 5.5 % with eight. The faces hold the rows of cells next to them, and one repeated cell knows nothing of faces. The longer beam has 4.0 % and 2.4 %. The short one stays as an expected failure; the run with eight cells was added.

**Faults of the tests.** The effective cell has to include its hole. SB4's drawing had no node at the support. The handbook formula of wrinkling leaves out that the face touches the core half a thickness below its middle, 3.2 % here; the check has it now, from the stiffness of a half space.

| ID | Measured | Verdict |
|---|---|---|
| SB1 | −3.9, −2.1, −1.3, −0.4, −0.7, −0.2 % | met after the correction |
| SB2 | shear 0.13 %, faces 0.07 % | met after the correction |
| SB3 | −4.0 % (long), −8.5 % (short) | met; missed |
| SB4 | 1.0 % before the core yields, 4.8 % at 1.25 times that load, where the beam is 1.45 times as far down as an elastic one | met after the correction |
| SB5 | as said | met |
| SB6 | as said; wrinkling −0.29 % | met after the correction of the test |
| SB7 | as said | met |

**Falsifiers.** None spoke: all differences fall for longer beams.

**State.** The plan asks for a stiffness within 5 % of solid elements, for no invented strength and no universal crushing curve, and for a card and a map. That is so, with the exception named. NOT VERIFIED with any measured beam.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_sandwich_beam.py::test_sb3_a_core_with_holes[200.0-4]` | finding | `test_sandwich_beam.py::test_sb3b_few_cells_in_a_short_beam_are_stiffer_than_the_repeated_one`<br>`test_sandwich_beam.py::test_sb3_a_core_with_holes[4]`, `[8]` |
<!-- /vv_kapanan -->
