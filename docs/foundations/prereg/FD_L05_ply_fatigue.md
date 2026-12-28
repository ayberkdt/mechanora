# FD_L05 — plies under repeated loads

Task L05 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests.

**Need.** Fatigue of the library was that of metals. A laminate fails in other places, in a certain order, and gets softer on the way; nothing could say so, and the metal laws must not stand in for it.

**Method.** `core/ply_fatigue.py`, module notes: constant-life diagrams from curves at measured stress ratios, fibre and matrix as two modes (the matrix by a quadratic form of σ₂₂ and τ₁₂), strength and stiffness that are left as functions of the used life, stresses that move from plies that soften to the others (midpoint rule), failures one after the other. States that were reached give a `LaminateSection` for the shell elements that exist.

**No predictive claim.** The plan asks for a measured data set before a life may be called predicted. None is here (the data sets named in the plan are on hosts that cannot be reached), so every result carries `validated = False`, no strength, curve or exponent has a default, lives outside of the data are named, and `against` puts measured coupons beside the calculation without judging them. All numbers in the tests are invented.

**Sources.** Hashin and Rotem 1973, Broutman and Sahu 1972: from memory, not read. The two-step formula, the energy sum and the equations of the cross-ply are derived.

**Known before this commit.** Three laminates were run to see that the code runs; the two ways to the dissipated energy agreed to the last digits there. None of the checks below had been calculated.

| ID | Check | Limit | Reason |
|---|---|---|---|
| PF1 | life at every measured point, at the static strengths, between two ratios on the straight line; against a scan of a million lives; contradicting curves, shear with two strengths, a metal curve refused | 1e-9; 1; 1e-9; 1e-5; refused | definition of the diagram |
| PF2 | one ply at 0, 90, 45 and 30 degrees: its stress does not change, so the life is that of the diagram at the first cycle | 1e-9 | statically determinate |
| PF3 | two load levels in both orders, exponents 0.5, 1 and 2.5: cycles left at the second against the closed formula; the sum of used lives above 1 for high–low and below 1 for low–high at k = 1 | 1e-8; as said | derived in the test |
| PF4 | cross-ply without Poisson's ratio: stiffness and the cycle at which the matrix fails against SciPy's integrator on the one equation that is left; order of the steps | 1e-4; 2 ± 0.3 | midpoint rule |
| PF5 | twenty random laminates and loads: integrities, strengths and stiffness along the load never rise, energies never fall; the two ways to the energy | 1e-12 of their size; 1e-10 | derived in the notes |
| PF6 | the same laminate mirrored (θ → −θ), with its plies in another order under membrane loads, and in other units: life | 1e-9 | symmetry; no unit in the code |
| PF7 | a cross-ply plate after half of its life: frequencies from the shell elements against the closed form with the softer section; drop of the first one; a broken state gives no section | 1.5 %; at least 3 %; refused | LS11 had 1.2 % on this mesh; the plies shall have softened noticeably |
| PF8 | loads above the static strength; loads below every curve; coupons of another law through `against` | life 0; none, and named; the log ratio that was put in, within 0.02 | — |

**Falsifiers.** PF4: an order below 1.5. PF5: a negative dissipation.

**What the tests can show.** That the equations of the notes are solved. Nothing about a real laminate.

**Not here.** Delamination and the number of transverse cracks, temperature and moisture, residual stresses from curing, input from an analysis file.
