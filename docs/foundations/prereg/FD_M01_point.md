# FD_M01: one point, one contract: plane stress for every law, a driver for finite strain, capabilities as data

Task M01 of [the foundation plan](../../foundation_plan/README.md). Written on 26 December 2026, before `tests/toporlogy/test_material_point.py` was run and before the new cases of `test_conformance.py` were run.

## Need

The contract of the material laws (state, trial, commit, rollback, consistent tangent, time) and its 17 checks are there since SB1. The audit found three gaps: a law of three dimensions cannot be used in plane stress (every history law of the library refuses it, and most parts that are cut from sheet are plane stress); the driver of a single point takes small strain only, so that a tension test of a finite-strain law has to be done with a mesh; and what a law can do is known from its text only. Beside these, a stored state of another law or another body was taken over without a word.

## Method

* `core/plane_stress.py`: `PlaneStress(law)` wraps any law that fulfils the contract. It looks for the strains across the plane at which the stresses across it vanish (three for small strain, so that a ply whose fibres leave the plane may shear; the thickness for finite strain) with Newton's method on the consistent tangent, shortens a step where the stress across does not fall, and condenses the tangent. The strain across the plane joins the state. `HistoryProblem(mesh, PlaneStress(law), plane="stress")` uses it.
* `drive_material_point` takes laws of plane stress (three components) and of finite strain: prescribed are entries of F − 1 with F upper triangular, or entries of the first Piola–Kirchhoff stress, whose derivative is worked out from S and dS/dE. For small strain nothing changes, not even the order of the operations.
* `core/capabilities.py`: `capabilities(law)` asks the law and notes what it answers; `suits(law, plane, …)` says why a law cannot be used for a calculation. The page `docs/foundations/LAW_CAPABILITIES.md` is written from the answers.
* `StateStore.restore` refuses a state whose fields or shapes are not those of the law and the body.

**Known before this commit.** The laws themselves pass their 17 checks. No wrapped law and no finite-strain point was calculated before. The closed form of the twisted tube is textbook knowledge (Prandtl and Reuss); it was derived again: with σ = Y cos θ, τ = Y/√3 sin θ on the yield surface and the axial strain held, 0 = dσ/E + ⅔ dλ σ gives dλ = 3/2 tan θ dθ/E, and dγ = dτ/G + 2 dλ τ integrates to γ = Y/√3 [(1/G − 3/E) sin θ + 3/E ln(sec θ + tan θ)]; for E = 3G this is the known tanh.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| CF1, new cases | 20 wrapped laws (elastic ply that leans, seven plastic laws, creep, damage, voids, viscoelastic, six of finite strain) through the 17 checks of SB1 | those of SB1 | same contract, same limits; the search across the plane ends at 1e-12 of the stress |
| M01-1 | wrapped linear laws (isotropic, ply, leaning ply) against the plane stiffness by the compliance; the neo-Hooke law against its own plane stress at 30 random deformations | 1e-12; 1e-11 (tangent 1e-10) | one linear system; two iterations that end at about 1e-12, and a condensation more for the tangent |
| M01-2 | the twisted tube without hardening, up to θ = 75°, in 25, 50, 100, 200 steps | 0.5 % of the yield stress with 200 steps; order at least 0.9 | the return mapping is an implicit Euler step: first order |
| M01-3 | metal: tension to the stretch e^0.3 and back by one yield strain, force, side stretch, plastic strain, Cauchy stress; the same in plane stress. Rubber: tension and compression between 0.6 and 2.0 against the minimum of the energy written down again; simple shear | 1e-9, on the way back 1e-8; 1e-6; 1e-9 | radial path, so the Euler step is exact; differences of the energy have about 1e-7; closed form |
| M01-4 | four finite-strain laws: a random path by strain, then by the stresses found; tangent of the driver by differences; wrong shapes | 1e-6; 1e-5; refused | the way back multiplies the 1e-9 of the iteration with the condition of the tangent; differences of first kind |
| M01-5 | restart from a stored state; states with a missing, a foreign and a wrongly shaped field and of another law; a rejected step of a part; a strip in uniaxial tension against the point | same bits; refused, nothing touched; same bits; 1e-8 | the same operations; the tolerance of the equilibrium |
| M01-6 | strip with a hole, four displacements up to far beyond yield, force against (a) the same cells drawn out to one layer of solid cells, (b) CalculiX with the same quadrilaterals | 0.5 %; 2 % | at a thickness of a fifteenth of the hole a slab is nearly in plane stress; CalculiX draws the cells out itself and uses other element formulations |
| M01-7 | what the laws answer, against what is claimed of them in the conformance cases; the page is current; reasons why a law does not suit | equal | the same facts from two sides |
| M01-8 | derivative of an update of a wrapped law | refused unless differences are asked for | no derivative is made up |

Falsified if a law passes its checks in three dimensions and fails them in plane stress for a reason that is not one of the law.

Not covered: a law of finite strain that shears across the plane is refused; gradients of a wrapped law through its equations; temperature-dependent laws are wrapped as they are (the thickness strain then holds the thermal part, too).

## Result

First run (`docs/olcumler/fd_m01_ilk_kosu.txt`): 80 of 92 passed. What failed:

| Failed at first | Why | What was done |
|---|---|---|
| the wrapped Mooney–Rivlin and Ogden laws, most checks | **fault of the wrapper**: a law of finite strain forms its stress from F, so its rounding is ε times the bulk modulus and does not shrink with the strain; the search across the plane asked for less | the bound counts F, not F − 1, for finite strain |
| objectivity of all wrapped laws of finite strain | **fault of the conformance harness** (SB1): it turned a plane law with rotations in space; there was no plane law of finite strain before | rotations in the plane |
| the way back of the driver for the metal | **the check was wrong**: the random path has a mean stress of six yield stresses, more than the hardening modulus of 2 GPa. The same nominal stress then belongs to two deformations, and the driver finds the one that has gone back into the elastic range; both are in balance to 1e-8 | kept as an expected failure; a test shows the two; the check runs with a path without change of volume and 20 GPa |
| slab against plane stress | **missed as registered**: 0.63 % instead of 0.5 % | kept as an expected failure; see below |
| three mistakes of the tests (name of a state field, numbering of the reactions, two laws that were believed to have a plane stress of their own) and the page that had not been written yet | | repaired |

| ID | Measured | Verdict |
|---|---|---|
| CF1 | 19 wrapped laws (20 were announced; the count was wrong) pass all checks that apply to them, with the limits of SB1 | met after the two repairs |
| M01-1 | within 1e-12, 1e-11 and 1e-10; a fibre that leaves the plane is refused at finite strain | met |
| M01-2 | tension 1.35, 0.69, 0.35, 0.18 % of the yield stress, shear 0.45, 0.23, 0.12, 0.06 %; order 0.97 to 0.99 | met |
| M01-3 | metal and rubber within their limits, in space and in plane stress | met |
| M01-4 | four laws there and back within 1e-6; tangent within 1e-5 | met for the changed path |
| M01-5 | same bits after restart and after a rejected step; four foreign states refused; the strip equals the point | met |
| M01-6 (a) | 0.13, 0.63, 0.57, 0.57 % | **missed** |
| M01-6 (b) | CalculiX 2.21: 0.12, 0.66, 0.59, 0.58 %; it draws the cells out itself, and its forces are within 0.03 % of those of the slab | met |
| M01-6b | (written after the first run) largest difference 1.04, 0.63, 0.24 % for 6, 12, 24 cells across; 0.61 % for a tenth of the thickness | the difference is one of the cells |
| M01-7 | the answers of 33 cases agree with what is claimed; the page is current | met |
| M01-8 | refused | met |

**About M01-6.** The reason given for the limit spoke of the thickness and forgot the cells. A solid cell with a displacement that is linear through the thickness has one thickness strain per place in the plane, but the stress across vanishes only in the average over a cell; it is stiffer than plane stress, which holds the condition at every point. The difference falls with the size of the cells, faster than linearly, and hardly changes with the thickness.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_material_point.py::test_m01_4_the_registered_path_back` | check corrected | `test_material_point.py::test_m01_4_two_deformations_of_one_nominal_stress`<br>`test_material_point.py::test_m01_4_driver` |
| `test_material_point.py::test_m01_6_thin_slab` | check corrected | `test_material_point.py::test_m01_6b_slab_and_size_of_the_cells` |
<!-- /vv_kapanan -->
