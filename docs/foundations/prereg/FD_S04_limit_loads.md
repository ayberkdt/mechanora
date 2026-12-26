# S04 on parts: what a history does at a limit load

Part of task S04 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP02_High_performance_Solvers.md` ("singular cases flagged", "rollback after forced rejection") and of the locking table of C02. Base commit `6533097`.

## Need

Check NH4 of [T02](FD_T02_nonlinear_parts.md) pressed an ideally plastic tube to 1.2 times its limit load, and the history went on as if nothing had happened. Two faults of the library were behind it, both older than T02:

1. **Newton called states converged that are not in equilibrium.** `solvers.newton` and `solvers.continuation` accept a relative residual of `rtol` or a backward error of `eta_tol`. The second is there because rounding allows no smaller residual where stiffness times displacement is much larger than the load. At a collapse load the displacements grow without bound. Seen in a tube (T6 around the axis): displacements of 1e13 mm, a backward error of 3e-16, and 4 to 100 % of the load out of balance, accepted as "at the rounding level". `HistoryProblem`, the grid solver for plasticity and the path followers use this rule.
2. **Most cells have no limit load.** A metal keeps its volume when it flows; a cell that asks for this at more points than its displacements can serve cannot flow. This is known (Nagtegaal, Parks and Rice 1974; Sloan and Randolph 1982, not read again for this, cited from memory). The library had a warning for linear elastic cells near ν = 1/2 and nothing for plasticity.

Both errors are on the unsafe side: a file would have said that a part carries what it cannot carry.

## Method

- A backward error excuses a residual only up to `EXCUSED` = 1e-6 of the load. Larger ones are not converged, whatever the displacements are.
- `HistoryProblem(dilatation="projected")`: the change of volume of every cell is replaced by the nearest polynomial of one degree less than the displacements (mean dilatation for Q4 and H8, linear for Q9, T6 and T10). `PartHistory` uses it wherever a law yields, except in plane stress and with large strains, for which it does not exist here.
- Findings of a history name cells that still cannot flow (T3 and T4 anywhere, every cell with too many points with large strains).

## Known before this commit

`/home/claude/impl/fp/limit_loads.py` was run with and without the projection: tubes and a sphere, Q4, T6, Q9, H8, T10 in two meshes. With the full change of volume all quadrilaterals, hexahedra, curved T10 and all cells around the axis went to 1.3 times the limit load, where the script ended. Projected: quadratic cells 0.998 to 1.000, linear ones 1.000 to 1.022 (steps down to 1e-3). T3 and T4 in plane strain and in space 1.005 to 1.034 without a projection. LL2 and LL3 are therefore no blind checks. The old path of `HistoryProblem` still gives the same bits in twenty histories. LL4, LL5 and LL6 were not run.

## Checks

`tests/toporlogy/test_limit_loads.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| LL1 | Newton on two unknowns with a load that nothing carries: the backward error falls below 1e-13 with 5 % of the load out of balance | not converged | the fault itself, without a mesh |
| LL1 | A tube in 1.3 times its limit load: largest residual of an accepted step; largest displacement | 1e-6; the size of the tube | the new rule; a real state has displacements of the size of the part at most |
| LL2 | Collapse pressure over 2/√3 σ_y ln(b/a) (tubes) and 2 σ_y ln(b/a) (sphere), 22 cases | T6, Q9, T10: 0.99 to 1.01; T3, Q4, H8: 0.99 to 1.03 | half of the 2 % of the plan; coarse linear cells come from above |
| LL3 | Eight of these with the full change of volume | reach 1.3 | otherwise the projection is not what helps |
| LL4 | Strip with two deep notches (ligament a tenth of the width), plane strain: force over 2 σ_y/√3 (1 + π/2) b with four and eight cells on the ligament; growth of the force over the last three of twenty steps | 0.99 to 1.05 on the finer mesh, not above the coarser one; 0.5 % | slip line solution for deep notches; the field turns sharply at the tip, which cells smear |
| LL5 | Displacements that are linear on the surface of uneven meshes, ν = 0.4999: inside linear, stress constant, eight cells | 1e-9; 1e-7 | patch test; stress loses three digits to the bulk modulus |
| LL5 | Elastic tube, ν = 0.4999: displacement inside; without the projection Q4 is wrong by | 2 % and falling by more than 0.6 at a halving; more than 30 % | order 2 would be 0.25; the check must see locking |
| LL6 | J2 in CalculiX with full H8 and Q4, loaded and released | 1e-5 | the same cells there; seven printed digits |
| LL6 | What `dilatation` refuses and what "auto" means | as said | no silent choice |

**Falsifiers.** LL4 above 1.1 or still growing: the cells do not flow around a tip and the projection is no cure. LL5 patch above 1e-6: the projection destroys consistency.

## Not here

A projection for large strains (F-bar) and mixed cells for them; T3 and T4 made able to flow; loads beyond the limit load (arc length, T06).
