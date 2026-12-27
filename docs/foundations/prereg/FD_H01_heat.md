# H01: heat in a part with properties that depend on temperature, and in time

Task H01 of `docs/foundation_plan/plan/02_WORK_PACKAGES`, gate G2. Base commit `28e5709`.

## Need

The plan: "steady/transient conduction; k(T), cp(T), anisotropy, volumetric/surface heat, convection, units and signed flux; nonlinear tangent and time integration", accepted with "energy balance and converged temperature ≤ 1 % matched ref; time-step convergence, invalid temp/property flagged". `HeatModel` and the section `heat` of a file know the steady state with numbers only. The nonlinear solver in time (`NonlinearHeat`, H04 of the earlier programme) was verified, took one material without a direction, factored its matrix in every step, and could not be reached from a file.

## Method

- **No second solver.** `HeatModel` keeps its linear path for numbers and hands everything else to `NonlinearHeat`, which now takes one law per region, bodies of revolution, factors of the conductivity along the axes and any nodal load.
- **Laws.** `k` and `c` in a file: a number, `{table: [[T, value], …]}` (straight between the pairs), `{law: "@al_6061_t6.k"}` from a record, and for `k` one number for every axis. Temperatures of the file are turned into absolute ones with its units.
- **Time.** `heat: {start, time: {step, report: {name: t}}}`: backward Euler in the enthalpy, so the heat that enters is the heat that is stored in every step. The boundaries act from the first moment on and are constant. A load takes the temperatures of a time by its name.
- **Error of the steps.** The method is of first order; a second run with half as many steps gives the size of the error at every time of the report and in the hottest and the coldest place over time.
- **Range of a law.** Without given heat no temperature can leave the range of start, held temperatures and surroundings (maximum principle); given heat opens one end. A temperature inside these bounds must be in the range of every law of its region, else the analysis is refused with place and time. A calculated temperature outside the bounds is an overshoot of the method: its size is recorded, above 1 % of the temperatures it is a finding, a law keeps its end value there, and the bound counts for limits on the hottest and the coldest place.
- **Limits.** `temperature: max` and `min` of heat in time are over all steps, not only over the times of the report. Uncertainty: the mesh as before, plus the error of the steps.
- **Speed.** Sums over the cells as matrix products; one factorisation for all steps of a size when the properties are numbers; integrals of the record laws for all points at once.

## Known before this commit

Tried by hand, with numbers that no test here uses: a law with equal ends gives the linear solution (1e-13); a slab with k from 50 to 30 between 20 and 500 °C (6e-9 beside the closed solution); a history that ends in the steady state; an overshoot of 58 K after a jump of 480 K with steps 600 times too short for the cells, and the refusals of temperatures beyond a table; directions as a stretched problem in the steady state (5e-14); a bracket with the laws of al_6061_t6 from a file, and its page. The new sums against the old ones on random temperatures: residual 3e-16, tangent 8e-16. The tests of `NonlinearHeat` (NH) and of steady heat (HE) pass. No comparison in time with a series, with another method or with CalculiX was made.

## Checks

`tests/toporlogy/test_heat_in_time.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| HL1 | Slab with k(T) from a file (Q4, Q9, T6), Kirchhoff's transform inverted by hand: temperatures; heat through it | 1e-6 of the range; 1e-9 | 8 cells; the flux is constant |
| HL2 | Pipe as a body of revolution, k(T) in three pairs, held inside, convection outside; the outer temperature from one scalar equation | 1e-4; 1e-4 | 12 quadratic cells in ln r |
| HL3 | Two materials, k(T) beside a number 60 times smaller; the temperature between them from one scalar equation; estimated error | 1e-6; 1e-3 | the flux is constant, the smooth flux does not cross the materials |
| HL4 | Slab cooled in time, held surface and convection (Biot number 1), against the series at Fourier numbers 0.1 and 0.5 | 1 % of the jump | the plan |
| HL5 | Steps halved against the exact solution of the equations of the mesh (eigenvalues): ratio of the errors; estimated error over the true one | 1.9 … 2.1; 0.7 … 1.4 | first order |
| HL6 | Two materials with k(T) and c(T), heated by a hot gas, against finite volumes on 1500 cells with SciPy's BDF | 0.5 % of the range | half of the plan's 1 % for a reference that is itself a calculation |
| HL7 | The same run: heat in every step; stored heat of the whole run against an integral in the test | 1e-9; 1e-9 | rounding |
| HL8 | CalculiX on the same irregular mesh (T10) with k(T), c(T), a held face, a flux and the same steps | 1 % of the range | the plan; CalculiX integrates the heat capacity with four points |
| HL9 | Start at the end of a table and very short steps: accepted, the overshoot is a finding, the peaks stay within the bounds. A held temperature beyond the table, and a body that heats up until it leaves the table: refused with place, range, source and the first time step at which it is true | as said; time exact | the plan: invalid temperature flagged |
| HL10 | Insulated body with a source: ∫ ρ c dT = s t with a table and with the law of a record (SciPy's `quad`) | 1e-9 | exact in this method |
| HL11 | The same part in mm, N, °C and in m, N, K, with a table, a record law and a stress case | 1e-8 | rounding, as MR18 |
| HL12 | Wrong files: every missing or impossible entry of the new keys, one message for each, with its place | as said | |
| HL13 | A face that warms up and cools down again between the times of the report: highest temperature against the series; a limit between it and the reported values FAILs, one above it PASSes | 1 % of the range; as said | a limit has to hold all the time |
| HL14 | Stress in a strip that is quenched: Eα(T̄ − T) with the series, surface and middle at Fourier number 0.1 | 2 % of EαΔT | the plan (H02): reference ≤ 2 % |
| HL15 | Conductivity along the axes: slabs along both; in time the same as an isotropic body stretched by √k | 1e-9 | the same problem |
| HL16 | `NonlinearHeat`: residual and tangent against the sums written out; tangent against differences; constant properties: one factorisation for all steps, same temperatures as with one in every step | 1e-13; 1e-6; 1 and 1e-10 | rounding; differences |
| HL17 | Files and page: `heat.csv`, `results.json` without NaN, names in `fields.vtu`, card on the page, lines of the command | as said | |
| HL18 | Refinement for the stresses with temperatures in time | reached | the two sections work together |
| HL19 | `crosscheck` of a part whose load is a time of the heat, with CalculiX | AGREES | as V03 |

**Falsifiers.** Heat that is not balanced to rounding in a step; an error in time that does not halve with the steps; a temperature outside a table that is used without a word; an analysis with numbers only whose results change (the fourteen older examples, compared number by number).

## What the tests can show

That the equations are solved, for the plane, for bodies of revolution and for one solid mesh. The laws are taken as given: whether a table describes a real alloy is not a question of these tests.

## Not here

Boundaries that change in time, radiation, melting, a density that changes, contact resistance between parts, anisotropy with axes that are turned, laws and time across ties and bolts. α(T) and E(T) of the stress analysis (H02).
