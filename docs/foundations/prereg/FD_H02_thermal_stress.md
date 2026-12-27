# H02: stresses of a warm part whose expansion, stiffness and yield stress depend on the temperature

Task H02 of `docs/foundation_plan/plan/02_WORK_PACKAGES`, gate G2. Base commit `3f079a4`.

## Need

The plan: "thermal expansion with reference temperature and integral of α(T); temperature-dependent E/yield; constrained/free expansion, import thermal field to accepted state and geometric stiffness", accepted with "free expansion stress scaling ≤ 1e-8 ideal; converged reactions/temperature and reference ≤ 2 %; no wrong temperature units". The temperatures of a part load it already (GA9), also before buckling and vibrations (FD_T05), with one α and one E. For aluminium between 20 and −150 °C the expansion at room temperature makes 15 % too much of the strain, and nothing said so.

## Method

- **Expansion.** `alpha` as `{table: …}` or `{law: "@al_6061_t6.alpha"}`: the free strain is ∫ α dT from `heat.reference` to the temperature of the node, for a record the difference of its contraction. The model keeps one number α₀ per material and gets the strain over α₀ in place of a change of temperature, for every node of every cell, so stresses, energies, the stress across a plane strain part, the error estimate and histories need nothing new.
- **Stiffness.** `E` as a table or law: every cell has one stiffness, the mean of E over its points at the temperatures of one state; ν does not change. A linear analysis has one stiffness for all its load cases. So all loads that take temperatures must take those of the same state, else the file is refused; mechanical cases are those of the warm part.
- **Yield stress.** `yield` as a table: the index of failure compares every node with the yield stress at its temperature; the finding on yielding takes the lowest one of the material.
- **Range.** As in FD_H01: a temperature of the part outside a table is refused with its place, an overshoot is not.
- **What is said.** A warning where the expansion of a record at one temperature is more than 5 % away from what the record knows; one where E changes by more than 10 % inside a cell; in the results the state of the stiffness with its smallest and largest factor.
- Histories take α(T), not E(T) or a yield stress that depends on temperature. CalculiX gets α(T) of one material as the equal change of temperature; E(T) is not handed over, and `crosscheck` says so.
- **Found on the way.** A part that is equally warm was said to miss 45 % of its heat flux: the estimate compared rounding with rounding. Such a part has no flux and no error now.

## Known before this commit

By hand, with numbers that no test here uses: a bar between walls at 90 °C (−154.42 MPa and an index of 0.55648, as from the formulas); the bracket of FD_H01 with the laws of its record (largest stress at the start of the cooling 131 instead of 156 MPa). The tests of FD_H01, GA7, GA9, GA14, FD_M06 and FD_F01 pass with the new code. No comparison with a cylinder, a bimetal strip or CalculiX was made.

## Checks

`tests/toporlogy/test_thermal_stress.py`.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| HQ1 | Free parts with α(T) and E(T): a plate with a hole and a solid, equally warm; a body of revolution, equally warm; a plate with a linear temperature, constant α and E(T). Largest stress over E α ΔT | 1e-8 | the plan |
| HQ2 | Bar between walls: equally warm; with 20 to 400 °C along it, −∫ε dx / ∫ dx/E | 1e-9; 0.1 % | exact; a slender bar, h/L = 1/100 |
| HQ3 | Thin ring, hot inside: hoop stress at both edges with α(T) against the closed solution for any strain ε(r), with α(T) and E(T) against the equations of the ring solved by SciPy | 0.5 % of the largest | the plan asks for 2 % |
| HQ4 | CalculiX on the same irregular mesh with tables of E and of the secant expansion and the temperatures of the nodes | 1 % | 72 cells; it evaluates E at the points, this library once per cell |
| HQ5 | Column between rollers that gets warm: buckling factor from the free strain, π² h² / 12 L² (E cancels); natural frequencies of the warm part, free and under the thermal load, against the same part with the numbers at that temperature typed in | 1 %; 1e-9 | shear 0.1 %; the same problem |
| HQ6 | Bar of 6061-T6 that is cooled from 293 to 77 K: shortening against the equation of NIST typed in; the same part in mm, °C and m, K with tables and with the record's laws of E and α | 1e-9; 1e-8 | the same equation; rounding, as HL11 |
| HQ7 | A pull on the warm bar: displacement with E at its temperature; a combination with the thermal case | 1e-9; 1e-12 | exact |
| HQ8 | Bar between walls with 20 to 400 °C: index of failure σ/σ_y(T), largest at the hot end; the same with one yield stress | 0.5 %; place | HQ2 |
| HQ9 | Wrong files: a law without heat, without a load that names a state, two states with E(T), a change without temperature, a history with E(T), a law of another quantity, temperatures outside a table | as said | nothing is guessed |
| HQ10 | Strip of two materials with α(T) and E(T) each, from a mesh file: curvature against the theory of composite beams | 1 % | slender, h/L = 1/25 |
| HQ11 | Pull on a bar whose E changes from cell to cell: stress and estimated error; its lengthening against ∫ σ/E dx for 4, 8, 16 cells | 1e-9; order ≥ 1.9 | exact; one stiffness per cell is a rule of second order |
| HQ12 | What is said: expansion of a record at one temperature, E inside one cell, and no error of the flux in a part that is equally warm | as said | |
| HQ13 | `crosscheck`: α(T) in one material; E(T) | AGREES; NOT VERIFIED with the reason | |
| HQ14 | History: bar between walls that yields, α(T); stress when warm and after it is cold again | 1e-6 | closed form with linear hardening |

**Falsifiers.** Stress in a free part; a file in °C and one in K that differ; an analysis without laws whose results change (the older examples, number by number).

## Not here

ν(T); expansion that differs with the direction, from a file; E(T) or σ_y(T) in a history; several states of the stiffness in one file; heat that the deformation makes (H04).
