# S04, second part: parts beyond their limit load

Task S04 (and the open half of T06) of `docs/foundation_plan/plan`, gate G2. Base commit `4386fbd`.

## Need

The audit of 26 December 2026 for S04: a history of a part ends at its limit load; grids and shells can go on by arc length, parts cannot. The plan asks for a "stable path tracked; singular cases flagged" (S04) and "trace passing limit point; reference peak load; unresolved branches labeled" (T06). A pressure on a part has no displacement that could be given in its place, so that its way behind the limit load cannot be calculated today at all.

## Method

- `HistoryProblem.beyond` gives the equilibrium under λ times one load, with everything else that a part can have (conditions u = T z + u0, springs, other loads, pressures that follow, free strains), to the arc length of `toporlogy.solvers.continuation`, which is not changed but for two hooks: the load may turn with the part, and a problem may ask for the record of an accepted step. Every point commits the materials like a step of a history (the code that does this is now one function for both).
- `PartHistory.run(..., beyond=Beyond(case, displacement, points))` and `history: {beyond: {case, displacement, points}}` in a file: after the last time of the loads, or where the history ended. The factors that are found become the course of the case, so that states, energies, digests, the table and the page need nothing new. New states `limit of <case>` and `beyond, <case>`.
- The limit load is the point where the factor falls for the first time. What lies between two points is not seen: the largest of the points is a little lower than the largest of the path.
- A factor that grows by less than 1 % over the second half of the path is said to stand still (a metal without hardening).
- Branches are not followed. The negative eigenvalues of the tangent at every point are counted (by the factorisation that the next step needs anyway) and compared with the turns of the factor so far; more of them than turns means that another path begins, which is said.

## Known before this commit

The code was tried on an arch of T6 cells with clamped ends (it went over the limit load, along a branch and back), on a block of an ideal metal under half a load (the factor stood still), and on the new example `clicker.yaml` (limit load 4.36 times its load). None of these is compared with anything below. PF2 of `FD_T06_crooked_parts.md` knows the limit load of the first arch from the steps of a history (0.990 of the closed form).

## Checks

`tests/toporlogy/test_beyond.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| BL1 | Flat sine arch (rise 1.3 thicknesses): every point of the path down to the snapped shape against the closed form (two terms, a cubic), and both extreme loads | 5 % of the limit load; 5 % | the closed form is for flat arches; same limit as PF2 |
| BL2 | A bar of a metal with hardening in tension, 3D: load over elongation up to twice the elongation at the largest load, against the closed form of the logarithmic law; largest load (Considère) | 1e-6; 1e-3 | constant strains, so that only the tolerance of Newton is left; second order in the distance of the points |
| BL3 | An arch with a force on one node: the path against the same mesh with that displacement given: this library, and CalculiX | 1e-6; 1e-5 | the same discrete equations; T02 agreed with CalculiX to 1e-6 or better |
| BL4 | A rubber balloon (sphere, neo-Hooke with κ = 200 G) under a pressure that follows: pressure over radius to three times its size, against the closed form for no change of volume; the largest pressure | 2 % of the largest pressure | T10 cells, change of volume about p/κ < 1 % |
| BL5 | A tube of an ideal metal under inner pressure, plane strain, small strains, to 20 times the displacement at first yield: the factor stands still at (2/√3) σ_y ln(b/a) | 1.5 %; `still` | S04 measured 0.998 to 1.020 for such limit loads |
| BL6 | Arch of BL1 with 15, 30 and 60 points: the difference of work and stored energy; the limit load | falls by 3 to 5 with half the distance; 2 % between the coarse and the fine one | trapezoidal rule, second order; the largest point is second order too |
| BL7 | Half of the limit load held and the other half found; interrupted by a checkpoint | 1e-3; the same numbers within 1e-9 | the same path with other points; the same operations |
| BL8 | Arch of four thicknesses without deviation: the branch is reported at the closed form of its tip-over load, the limit load at that of the symmetric path. The same arch with a deviation: ends at its lower limit load and reports no branch before it | 10 %; 5 %; 1 % from PF2's way (steps of a history) | the branch lies between two points of the path, and PF2 found 2.9 % less for a crooked arch; PF2; steps of a history end below by their smallest step |
| BL9 | What is refused or said: unknown case, a case that moves supports, heats, or has no force; an end that was passed before; too few points; names; the same in a file with the place of the mistake | as said | the plan: singular and unsupported cases flagged |
| BL10 | A file with `beyond`: states, factors, table, page; limits look at the times of the report only; a history that ends early keeps its error | as said | the example |

Before and after: the 1739 numbers of the fourteen older examples, `test_part_history.py`, `test_crooked_parts.py`, and the tests that use the arc length.

**Falsifiers.** BL2 above 1e-4 or BL3 above 1e-3 (the path is not the equilibrium of the same part). BL4 above 5 %. A limit load above the closed form by more than its limit.

## What the tests can show

That the points of the path are equilibria of the part under the factor that is reported, that the materials remember them like any step, and that limit loads are found where closed forms and another program have them. Nothing about which path a real part takes at a branch, and nothing about dynamics: a part under a dead load jumps, it does not follow the falling path.

## Not here

Following a branch (grids can), a factor for a case that moves supports (its own steps go past the limit load) or heats, trust regions, measured deviations.
