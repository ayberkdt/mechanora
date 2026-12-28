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
