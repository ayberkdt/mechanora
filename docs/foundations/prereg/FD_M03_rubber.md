# M03: material that hardly changes its volume, and Yeoh's law

Task M03 of `docs/foundation_plan/plan/02_WORK_PACKAGES/WP03_Materials.md`, gate G2. Base commit `9d7c566`.

## Need

The audit of 26 December 2026 for M03: Mooney–Rivlin, Gent, Arruda–Boyce and Ogden are there and can be named in an analysis file, Yeoh is not; for large strains there is no cell for a material that hardly changes its volume. The plan asks for "Compressible neo-Hookean, Mooney–Rivlin/Ogden/Yeoh with declared split and parameter domain", "near incompressible mixed solve", an "AD oracle without shared tangent implementation", and a "mixed formulation compared to independent code".

What it means for a user today: rubber has a bulk modulus of about 1000 times its shear modulus. A cell that is asked for a constant volume at more points than its displacements can serve can hardly deform. The page says so with a warning for ν from 0.49 on and names a module that an analysis file cannot use.

## Method

- **The change of volume of a cell** (`fem/mesh/kernels.py`: `mean_volume`, `soft_strains`, `volume_degrees`). In cells of a material with ν ≥ 0.45 it is replaced by the nearest constant (Q4, H8) or linear function (Q9, T7, T11) in the cell. Small strains: B̄ (Hughes 1980), in linear parts (`ElasticModel(dilatation=…)`) and in histories. Large strains: the law sees F̄ = (Θ/J)^{1/3} F, with forces and a tangent derived from the energy ∫ W(F̄) (`HistoryProblem`; the projection method of Simo, Taylor and Pister 1985). Cells of other materials beside them stay as they are.
- **T7 and T11** (`fem/mesh/reference.py`, `mesh.bubbled`): T6 and T10 with one more node in the middle, whose function is zero on the boundary (Crouzeix and Raviart 1973). T6 and T10 have no good pair: with a linear change of volume they are too stiff and their mean stress jumps, with a constant one their stresses lose an order. An analysis file turns T6 and T10 into T7 and T11 when one of its materials has ν ≥ 0.45; `solve: {dilatation: full}` leaves all as it was, `projected` does it in all cells.
- **Metals and creep.** What S04 did for metals at small strains (the change of volume projected where a law yields) now also holds at large strains and for laws that creep. A law whose shear stiffness fades counts with its last value.
- **Rounds with own volumes** (`history._OwnVolumes`). Newton's method on displacements alone needs many small steps when the bulk modulus is large. A step now begins with rounds in which each cell has Θ and its mean stress as unknowns of their own; they are gone from the equations before these are solved. Newton's method without them begins where they end and decides alone what is accepted, so results do not change, only the way there.
- **Yeoh** (`core/hyperelastic.py`): C10 x + C20 x² + C30 x³ with x = Ī₁ − 3 and U = κ/2 (ln J)² as in the other laws; refused when ∂W/∂Ī₁ is not positive for every stretch, that is for C20 ≤ −√(3 C10 C30). In material cards and analysis files.
- **Stresses between the points.** A cell that is nearly inside out at the place where a stress is wanted (det F below half of its smallest value at its own points) gives the value of the polynomial through its points; the law is no longer asked there, which could end a report after the calculation.
- A symmetric rule of 14 points and degree 5 for tetrahedra, solved again from its 56 moments in forty digits.

## Known before this commit

All of this was tried while it was written, so most numbers below are known in size.

- Linear Cook membrane, ν = 0.4999, displacement of the corner: Q4 and H8 with 16 cells −70 %, T3 and T4 −72 %, Q9 with 8 −5.3 %, T6 with 8 −6.4 %, T10 −7.8 %; the page's estimated error for T3 and T4 is 16 and 18 % then. With the change of volume reduced: Q4 −2.0, H8 −2.2, Q9 −0.5 %.
- Bonded pad 10 : 1, ν = 0.4999, one, two and four layers: T6 +1394, +22, +4 %; Q9 +811, +23, +5 %; reduced: T7 +6.7, +0.7, +0.3 %, Q9 +2.5, −0.8, −0.3 %; Q4 with 2, 4, 8 layers +34, +8, +2 % (before: +1236, +311, +80 %).
- Constant change of volume in T6: displacements within 1 to 2 %, but the mean and the shear stresses of the spinning tube 9 % off with four cells and only half of that with eight. That is why T7 exists.
- Spinning tube, ν = 0.4999, T7 with 4 and 8 cells: mean stress 1.07 and 0.40 % (T6: 1262 and 312 %).
- Inf-sup values: T7 0.38 to 0.39, Q9 0.48 to 0.52 (n = 2, 4, 8), T6 with a linear pressure: 0 for more than one mode; T11 0.019, 0.029, 0.035 (n = 3, 4, 5).
- Large strains, Cook, κ/μ = 5000, neo-Hookean: NGSolve 6.923 and 6.929 (orders 4 and 5); Q9 with 16 cells 6.920, T7 6.880, Q4 with 32 6.884; full cells: Q4 with 32 2.86. A block pressed on a part of its top: NGSolve 42.4 to 42.6 %, H8 with 8 cells 42.6, T11 with 4 cells 43.6.
- Newton's method: a bonded block with κ/μ = 11, 111 and 1667 took 31, 41 and 149 iterations for ten steps, with the rounds 26, 30 and 30. The bearing of the example took 292 s before and 9 s after, with the same end. The first version of the rounds forgot the thickness of the plate and never converged in the example; it was seen because the example did not get faster.
- A tube in steady creep (n = 5), rate of the inner radius with 8 Q4 cells: −19 % before, −1 % after.
- The first run of the example ended in an exception after the calculation (a cell inside out between its points); then a single cell held 99.9 % of the estimated error for the same reason.
- `test_element_checks.py`, the common protocol of C02, was run with T7 and T11 and found that the mass needs a rule of degree 6 and 8; two older tests that expected refusals (`LL6`: large strains; `AX1`: a rule for tetrahedra) were changed.
- Not run before this commit: `test_rubber.py`, and what is new in it: the derivatives of the cell energy by torch, the pad in space in NGSolve, the tube that flows at large strains, the files.

## Checks

`tests/toporlogy/test_rubber.py`; the solutions of NGSolve are in `_ngsolve_rubber.py`. `test_hyperelastic.py` has Yeoh among its laws now.

| ID | Check | Limit | Reason for the limit |
|:---|:---|:---|:---|
| RU1 | Uniaxial, planar and equibiaxial stretches from 0.4 to 3.5 for the five laws against the closed forms of an incompressible material; the parameters of Yeoh that are refused, with the strain from which on the material would pull itself apart | 1e-11; 1e-3 for the strain in the message | at constant volume the closed forms are exact for these laws; the message has four digits |
| RU2 | Forces and tangents of Q4, Q9, T7, H8, T11, in all cells and with a mixture of degrees, thickness and factors, against the derivatives by torch of the energy written again from its definition; the equations of the rounds at the fields that belong to a displacement, and their first-order change | 1e-11 and 1e-10; 1e-12; order above 1.5 | rounding with κ = 900 μ; the condensed equations are the same algebra; what is left out is of second order |
| RU3 | A uniform deformation on uneven meshes with free inner nodes; forces of a turned body; a turn alone | 1e-9 of the size and of κ; 1e-11; 1e-12 κ | such states are in the functions of every cell |
| RU4 | Inf-sup values of T7, Q9, T11 and of T6 with a linear pressure | no second zero, no fall by more than 15 % with cells half the size (T11: 3 to 4 cells); T7 and Q9 above 0.2; T6: a second zero | a pair is stable when the value stays; for T11 only small meshes can be done here |
| RU5 | Stiffness of a bonded pad 10 : 1 in plane strain for ν = 0.3, 0.45, 0.49, 0.4999 against Q9 with twelve layers, and that against the theory of thin layers; a square pad in space, T11 beside H8 | 1.5 % (Q9, T7, two layers), 3 % (Q4, eight layers); 5 %; 3 % | the pressure is a parabola over the width and the displacement one over the height, which the quadratic cells have; the theory leaves out terms of the order 1/S² = 4 %; two kinds of cells on coarse meshes |
| RU6 | A spinning tube (closed form, the mean stress changes along the radius) for ν = 0.45 and 0.4999: displacement, mean stress of the cells, hoop stress of the page; a tube under pressure around its axis and in space, ν = 0.4999 | 0.5 %; 1 % (Q4 5 %), order at least 1.4 (Q4 0.8); 0.5 %; 1 % | second order for a linear, first order for a constant change of volume, with room for eight cells on a quarter |
| RU7 | Cook's membrane at large strains, κ/μ = 2 and 5000, against NGSolve | Q9 0.5 %, T7 1 %, Q4 2 % | two methods on their own meshes with a singular corner |
| RU8 | Half of a bonded square pad pressed by 20 % and sheared by 30 %, forces against NGSolve; H8 and T11 | 3 % | coarse cells at the sharp edges of the bond |
| RU9 | A tube of rubber blown up to 1.5 times its inner radius in four steps, κ = 10 000 μ, against the closed form; the volume in the cells | 1 %; 1e-3 | as NH6 of T02 with ten steps and κ = 1000 μ |
| RU10 | Iterations of the same history for κ/μ = 10, 1e3, 1e5, and of Newton's method alone | at most 7 a step, at most 2 more for the largest; alone more than twice as many; the same end to 1e-7 | the rounds see κ only in linear equations |
| RU11 | An ideally plastic tube widened by a tenth of its inner radius: pressure against (2/√3) σ_y ln(b/a) of the radii of now; Q4, Q9, T6, H8 | 2 %; Q4 with full cells above 1.3 times | elastic parts are of the order σ_y/E = 1e-3; S04 measured 1.3 times for such cells at small strains |
| RU12 | A tube in steady creep against the closed form; Q4, Q9, T6; a viscoelastic law whose shear stiffness fades | 3 %; Q4 with full cells below −10 %; as said | eight straight cells through the wall |
| RU13 | Analysis files: T6 and T10 become T7 and T11 for rubber, not for κ/μ = 5, not in plane stress; what the page says for each choice; the file for ParaView; a linear gasket, `auto`, `full`, `projected` against a fine mesh | as said; 3 %, and three times worse with `full` | the rules of this file format; RU5 |
| RU14 | T7 and T11 as meshes: shape and volume of curved cells, writing with and without the middle nodes, what CalculiX is told, the rule of 14 points; steel beside rubber number by number; nothing changes below 0.45 | 1e-14; 1e-13; the same; none | algebra of the shape functions; the plan: no change without need |
| RU15 | A cell that is inside out at a corner and not at its points: stresses at the corners | finite, and the value of the polynomial | the page must not end there |
| RU16 | The example `bridge_bearing.yaml`: verdict, steps, stiffness sideways and down | as said; half to one and a half times G A/h; ten times that of a pad without shims | the weight on the bearing makes it softer sideways; what shims are for |

Before and after: the numbers of the older examples; `rubber_bush.yaml` changes, no other does.

**Falsifiers.** RU2 above 1e-6 in any cell. RU7 or RU8 off by more than 5 %. An error in RU5 that grows from ν = 0.45 to 0.4999 by more than three times. A step that is accepted at another end than by Newton's method alone (RU10).

## What the tests can show

RU2 shows that forces and tangents belong to the stated energy, by a second hand that shares only shape functions and points. RU4 to RU6 show that the cells do not get worse when the volume becomes constant, in closed forms. RU7 and RU8 compare with another program, another mesh and another method (two fields with continuous mean stress). Nothing is compared with a measured piece of rubber: the constants of the examples are plausible and not those of a compound.

## Not here

Bodies of revolution at large strains (refused as before), so no O-ring yet; shells; the arc length still steps with displacements alone; T3 and T4 stay as stiff as they are and are named; contact between rubber faces. Rubber that heals, softens after its first stretch (Mullins) or fails is not in any law here. The texts of Hughes 1980, Simo, Taylor and Pister 1985, Crouzeix and Raviart 1973, Walkington 2000 and Yeoh 1993 were not read; the formulas are derived here.

## Result

First run (`docs/olcumler/fd_m03_ilk_kosu.txt`): 53 passed, 9 failed, 4 were left out for want of NGSolve; with NGSolve these four gave 2 passed and 2 failed.

- Five of the nine (RU11) stopped at a fault of older code. A support that prescribes a cos(π/2) = 6e-17 beside another one that prescribes 0 was a contradiction: the elimination compared the difference with the two numbers and not with the size of the given values. A difference below 1e-14 of the largest given value is none now (`fem/mesh/constraints.py`). After that four passed and one is a missed limit.
- Four were faults of the tests: a step so small that only rounding was left (RU2, H8), a random movement that turned cells inside out before the calculation (RU3, T11), and an attribute that the outcome of an analysis does not have (RU13, RU16).
- Three are missed limits: RU8 twice, RU11 once.

| ID | Measured | Verdict |
|---|---|---|
| RU1 | at most 1.7e-15; the message names the strain | met |
| RU2 | forces at most 2.1e-15, tangents 1.5e-15; the equations of the rounds 5.8e-15, order 2.00 | met |
| RU3 | uniform states 8.5e-12, turned forces 1.9e-14, a turn alone 2.2e-15 κ | met |
| RU4 | T7 0.387 and 0.388, Q9 0.520 and 0.492, T11 0.0189 and 0.0286; T6 with a linear pressure 0 | met |
| RU5 | ν = 0.4999: Q9 −0.75 %, T7 +0.71 %, Q4 +2.19 %; with full cells +22.9 (Q9), +22.5 (T6) and +80.1 % (Q4). The theory of thin layers is 2.4 % off. T11 beside H8 0.8 and 1.9 % | met |
| RU6 | mean stress at ν = 0.4999: Q9 0.084 %, T7 0.301 %, Q4 2.16 %; orders 2.00, 1.43 and 1.00; the tube around its axis at most 0.07 %, in space 0.27 % | met |
| RU7 | κ/μ = 5000: Q9 −0.06 %, T7 −0.62 %, Q4 −0.57 %; κ/μ = 2: −0.13, −0.18, −0.69 % | met |
| RU8 | H8 −1.4 % across and −5.1 % along, T11 +4.2 and +2.5 %: **missed** (limit 3 %) | missed as registered, two strict expected failures; see below |
| RU9 | inner radius at most 0.20 % off, det F within 1.4e-5 of 1, three iterations a step | met |
| RU10 | 3 or 4 iterations a step for κ/μ = 10, 1e3 and 1e5; Newton's method alone 62 iterations for the four steps; the same end | met |
| RU11 | Q4 and H8 −0.38 %, Q9 −0.01 %, T6 +0.02 %. Q4 with full cells carries 1.094 times the pressure and not 1.3 times: **missed** | missed as registered, strict expected failure: at large strains the locking of such cells is smaller than S04 measured at small ones |
| RU12 | Q4 −1.1 %, Q9 −0.03 %, T6 −0.15 %; Q4 with full cells −18.8 % | met |
| RU13 | as said; gasket 14.01 with `auto` and `projected`, 17.60 with `full`, 13.69 with 504 cells Q9 | met |
| RU14, RU15 | as said | met |
| RU16 | reserve 1.46 against yielding of the plates; 36 iterations for ten steps | met |

**RU8 and what came of it.** The forces of a bonded pad converge slowly, because the stress at the edges of the bond has no finite value. Both programs come from above: H8 with 6, 8 and 12 cells through the height gives −2.785, −2.729 and −2.673, NGSolve with finer meshes and higher orders −2.806, −2.790, −2.743 and −2.703, with small cells at the edges −2.671 and −2.591. All rows end between about −2.5 and −2.6; the reference that had been registered, −2.935, is itself about 15 % above that, further than the cells it was to judge. The check says nothing about them, and its limit is not touched.

It was replaced by a sharper one: the same corners of cells in NGSolve, with the same functions and volumes of their own (`pad_on`, `test_ru8_the_same_cells_in_ngsolve`). The forces of the same pad agree to 2.2e-14 for H8 and 9.8e-15 for T11, at 20 % compression and 30 % shear. The two programs share the corners, the law's numbers and the degree of the rules; shape functions, derivatives, assembly and solution are their own.

**Falsifiers.** Two of the four spoke.

- "RU7 or RU8 off by more than 5 %": RU8, H8, 5.1 %. The cause is the reference, see above.
- "An error in RU5 that grows from ν = 0.45 to 0.4999 by more than three times": Q9 from 0.09 to 0.75 %, Q4 from 0.32 to 2.19 %. The limits hold, but the words of the falsifier are fulfilled. What it was meant to find is an error without end; it was looked for afterwards: at ν = 0.499999 the three errors are 0.76, 0.72 and 2.23 % and fall to a third with cells half the size (`test_ru5_the_error_stops_growing`).

**Before and after.** Of the fourteen older examples only `rubber_bush.yaml` changes: T7 instead of T6, largest principal stress 4.430 → 4.450 MPa, energy −0.43 %, estimated error 8.5 → 5.0 %. The numbers of the other thirteen are the same.

**State.** The acceptance of the plan is met: laws with a declared split and domain, derivatives by a second hand, and nearly incompressible cells beside independent code. No measured piece of rubber was compared.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_rubber.py::test_ru8_a_pad_pressed_and_sheared_in_ngsolve[H8]` | check corrected | `test_rubber.py::test_ru8_the_same_cells_in_ngsolve[H8]` |
| `test_rubber.py::test_ru8_a_pad_pressed_and_sheared_in_ngsolve[T11]` | check corrected | `test_rubber.py::test_ru8_the_same_cells_in_ngsolve[T11]` |
| `test_rubber.py::test_ru11_a_tube_that_flows[Q4-full]` | finding | `test_rubber.py::test_ru11b_cells_that_hold_their_volume_at_every_point` |
<!-- /vv_kapanan -->
