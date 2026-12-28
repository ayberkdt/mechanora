# FD_H04 — work that heats a part and heat that deforms it

Task H04 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G4). Limits below were written before the first run of the tests.

**Need.** Heat acts on stress here (FD_H02), but not the other way. A bar that is bent to and fro gets warm, a pressed layer relaxes with a time that depends on its stiffness, and a polymer that is shaken heats itself until it is soft.

**What was there.** `HistoryProblem` and `PartHistory` (steps with internal variables, thermal strain at the points), `NonlinearHeat` (backward Euler with an exact enthalpy), `core/thermomechanics.AdiabaticPerzyna` (one point that keeps all its heat, no conduction, no effect of Kelvin).

**Method.** `fem/mesh/self_heating.py`, equations in its notes. ρ c is the capacity at constant stress, so Kelvin's effect is −T α : σ̇. The heat of a step uses the means of its two ends; then the balance of energy holds to rounding for any step. `HistoryProblem.step` is cut in two, `trial` and `accept`, and `NonlinearHeat.step(keep=False)` with `accept` does the same for heat, so that a step can be tried at several temperatures before it counts. Ways through a step: in turns with the rounds put together (`solvers/fixed_point.py`), plain rounds, and Newton's method on both fields. In this form the rounds of a purely elastic part always shrink: their factor is at most 9 K α² T/(ρ c_p) = 1 − c_v/c_p, below one for every possible material. With the capacity at constant strain it would be c_p/c_v − 1, which has no such bound.

**Sources.** Kelvin's formula, the balance of energy and the split of the plastic work after Taylor and Quinney (1934) are textbook thermomechanics, from memory, not read; so are Simo and Miehe (1992) and Anderson (1965). The solution of the layer (TM4) is derived in the test: under a constant pressure across it the equations of the coupled problem become one heat equation with another capacity.

**Known before this commit.** Nothing of the new code was run but the import and the type checker.

| ID | Check | Limit | Reason |
|---|---|---|---|
| TM1 | cube pulled and released without exchange of heat, 1, 4, 16 steps: temperature against the closed form of the steps; back to the start; elongation; T₀ exp(−α σ/ρ c) | 1e-9 K; 1e-9; error 14 times smaller with 4 times the steps | exact for the scheme; second order |
| TM2 | cube pressed or pulled with all sides held, 9 K α² T/ρ c = 0.31: temperature, force, stiffer than isothermal; both ways | 1e-9; more than 10 % | closed form with the means of the step |
| TM3 | bar and sheet that yield, share 0.9, 0 and what the law loses: temperature; rest that stays | 1e-6 of the plastic work | linear hardening is exact for the mean of two ends |
| TM4 | layer under sudden pressure, cooled at one face: temperature at two times, thickness, against the series; order in time | 1 %; 1e-3; 1 ± 0.15 | without the coupling the rate is more than 10 % off |
| TM5 | viscous heat of a Maxwell body in shear, 12 cycles: heat per cycle against π G″ γ² | 1 % | 60 steps per cycle |
| TM6 | no share and no effect of Kelvin: heat model alone, linear part at that temperature, history without heat | 1e-8 K; 1e-9; 1e-9 | limit without coupling |
| TM7 | plate with a hole that yields, held and cooled: in turns, plain, together: temperatures, displacements; missing energy; the last round | 1e-7; 1e-8; 1e-9 | the same equations |
| TM8 | creep that softens with heat, long steps: plain rounds fail, the other two agree; a linear example of the rounds | 1e-6 K; at most 5 rounds | the plan asks for both methods and relaxation |
| TM9 | made-up solution of the coupled equations on crooked cells, Q4, Q9, T6: orders of temperature and displacement | 2, 3, 3 less 0.25 | the theory of the elements |
| TM10 | strip that yields between cold ends against a series: 100 steps | 1 % | first order in time |
| TM11 | plate of TM7 with 1/2, 1/4, 1/8 of the step: order; the error that the history tells over the true one | 1 ± 0.25; 0.5 to 2 | first order |
| TM12 | one point of `AdiabaticPerzyna` | 1e-3 | same metal, heat taken at the end of the step there |
| TM13 | refusals | as said | no silent answers |

Balance of energy in every test above: 1e-9 of the largest term (TM7: 1e-8).

**Falsifiers.** TM4: the rate of the uncoupled layer. TM7: two answers. The balance: any drift.

**What the tests can show.** That the equations are solved. How much of the plastic work becomes heat has to be measured for each metal; no experiment is compared.

**Not here.** Large strains (necks, shear bands), stiffness and yield stress that depend on the temperature, contact and friction heat, latent heat, inertia.

## Added after the first run, before its own first run

TM4 at the early time and in the thickness is limited by 80 steps of first order. TM9 expected order 3 for the temperature of quadratic cells. That was wrong: without conduction the temperature is as accurate as the stress that heats it, and that is of order 2.

| ID | Check | Limit | Reason |
|---|---|---|---|
| TM14 | the layer of TM4 with 160 and 320 steps: temperature at both times, thickness; order | 1 %; 1e-3; 1 ± 0.15 | the limits of TM4 |
| TM15 | the made-up solution with the conductivity 45 and 4.5e8 W/(m K), Q9 and T6: orders of the displacement and of the temperature | 3 and 2; 3 and 3, less 0.25 | the heat that is conducted smooths what the stresses leave |
| TM16 | example `warm_coupon.yaml` (`history.heating`): first colder, then warmer, hottest beside the hole; balance; in turns and together; the assumption that work warms nothing is refused for the same file without heating; report; refusals | below 19.5 and above 25 °C; 1e-9; 1e-6 K; as said | a file that works |
