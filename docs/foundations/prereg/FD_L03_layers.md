# FD_L03 (b) — plies that crack and layers that come loose, together

Task L03 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3), second of two parts ([first](FD_L03_compression.md)). Limits below were written before the first run of the tests.

**Need.** Ply damage (SD3) and delamination (DCB, ENF, MMB with elastic arms) were two calculations. In the first all plies of a point share one strain, so nothing can come loose beside a crack; in the second no ply can crack.

**Method.** `fem/mesh/laminate_layers.py`, module notes: every layer is a membrane with its own displacements and the ply law of SD3, unchanged; between two layers a face carries shear by the cohesive law of Z1, unchanged. `HistoryProblem` got one place where such a face hands in its forces, their derivative and its state (`between`). The path is followed as in SD3.

**Sources.** The balance of forces, the stiffness of a face (linear shear stress through a layer), the force at which it comes loose and the reference of LD5 are derived in the module notes and in the test. The idea that a ply crack drives a delamination, and the energy balance for it, belong to T. K. O'Brien (1985); quoted from memory, not read. Ply data as in SD3; ν₂₃ = 0.45 is assumed (it enters G₂₃ only).

**Known before this commit.** Nothing of this module has been run. By hand: a 90° layer of 2 mm (half) between 0.25 mm of 0° plies comes loose at 0.73 of the force at which it cracks, one of 0.25 mm at 2.4 times that force.

| ID | Check | Limit | Reason |
|---|---|---|---|
| LD1 | two layers with an elastic face, one of them pulled: slip along the bar against sinh/cosh, three meshes | 1e-3 on the finest; order ≥ 1.9 | linear cells |
| LD2 | the face comes loose where a layer is pulled, two shear strengths: force against slip from the first integral; energy per new area over G_IIc; work = stored + spent; the steady force does not depend on the strength | 0.5 %; 0.5 %; 0.5 %; 0.2 % | closed form for a long face; 18 cells in the process zone |
| LD3 | stiffness left between cracks in the 90° layer, three laminates, three distances: against the closed form; the loss of stiffness against plane elements of the section with the plies as solids | 0.1 %; 10 % of the loss | same theory; the shear lag is an approximation and this is what it is worth |
| LD4 | the 90° layer cracks by itself, then its face comes loose, for a thin and a thick layer: both forces, their order, the energy of the crack, work = stored + cracks + faces | 1 %; 1 %; as derived; 2 %; 1 % | closed forms |
| LD5 | 40 mm with a random strength of ±10 %: the first ten cracks one after another between grips. Reference: exact solution of the shear lag for the cracks that are there, next crack where the stress first reaches the strength | the first six in the same cells and order, their loads within 2 %; flexibility at the end 1 % | independent, brittle cracks; the model has a softening band of 0.1 mm |
| LD6 | [0₄/90₄]s with a hole of 4 mm, faces that hold: path and strength against `NotchedLaminate` | 1 % | the same laminate in one piece |
| LD7 | the same with real faces, cells of 0.4 and 0.2 mm: strength; energy spent at the same opening | 3 %; 10 % | the limits of PD8; the plan asks for convergence of load and energy |
| LD8 | tangent of three layers with cracks and damaged faces against differences; sum of the forces of the faces; nothing kept by an evaluation; faces that never were bonded; refusals | 1e-6; 1e-14; as said | definitions |

**Falsifiers.** LD2: a steady force that depends on the shear strength. LD4: an order of events that does not turn with the thickness. LD5: cracks that pile up in neighbouring cells.

**What the tests can show.** That the calculation solves the stated model, and how far this model of shear between flat layers is from plane elasticity. Whether real laminates do the same is not tested: no measured delamination beside ply cracks is at hand. The strengths of blocked laminates with a hole, which delaminate in tests (Wisnom and others 2010), could not be read (garbled rows), and their ±45° layers would need the whole strip instead of a quarter.

**Not here.** Opening of a face (mode I), peel at free edges, bending, loose plies that buckle, ±θ in layers of their own with a quarter model, fatigue.

## Result

Runs: `docs/olcumler/fd_l03b_ilk_kosu.txt` (all, one after the other). First run: 3 passed, 8 failed. No limit was changed.

**A fault of older code (LD5): cracks in the wrong places.** When a crack forms between grips there is no equilibrium next to the last one, and `HistoryProblem.follow` lets the damage run at constant grips with a small viscosity, in time steps that grew fourfold however much had changed. With a large step the implicit equation has several solutions. Newton's method landed in one with cracks at three cells whose stress had never reached their strength, beside the cell that had begun to crack. Now a step in which a history more than doubles, or a face loses more than half of what holds it, is refused and repeated with a shorter time. The ten cracks then come in the same cells and the same order as in the reference, with 200 and with 400 steps and with a tenth of the viscosity. The strengths of the notched laminates in tension (SD3) did not change by a digit: their paths hardly have such events.

**Faults of the new code.** The energy of a face was summed by a trapezoid over steps in which a point loses all of its strength, 1.5 to 1.8 % too much; it is exact along the law now. A thick layer is so soft in shear that the cohesive law with its stiffness does not exist (LD4 refused 2 mm); `face_law` lowers the strength of the face then and says so.

**Faults of the tests.** A strip one cell wide could crack on one side only; it is as narrow as a cell is long now. LD5 read the flexibility while a crack was running. LD6 compared points by their number behind the first event. LD8 asked for a law that does not exist.

**Limits that are missed.** LD3: with both layers 0.25 mm thick the loss of stiffness is 9.4 to 13.7 % larger than in the section; the section with cells of half the size moves by 0.3 %, so it is the shear lag. What is lost there is 1 to 3 % of the stiffness. LD7: the strength with real faces is 457, 442 and 457 MPa with cells of 0.4, 0.2 and 0.1 mm at the hole, 3.4 % between the first two and no trend; the energy spent at the opening of the largest load falls from 9.7 to 7.7 and 6.5 N mm, and at 1.5 times this opening the three agree within 8 %. Which of the small cracks comes first depends on the cells.

| ID | Measured | Verdict |
|---|---|---|
| LD1 | 2.8e-4, order 2.00 | met |
| LD2 | force 0.03 %, energy per area 1.0002, balance 1.4e-6, two strengths 5e-5 apart, steady force +0.02 % | met after the correction |
| LD3 | closed form 2e-5; section −5.1 to +4.0 %; +9.4 to +13.7 % | met; two laminates met, one missed |
| LD4 | crack exact; face +0.18 % (thin), +0.22 % (thick); order of events as derived; energy of the crack 1.008; balance 4e-5. Added: 0.90, 0.45, 0.22, 0.12 % with 60 to 480 cells | met after the corrections |
| LD5 | ten of ten in the same cells and order; loads +0.2 to +0.4 %; flexibility +0.27 % | met after the correction |
| LD6 | strength 0.05 %, path 0.04 % | met after the correction of the test |
| LD7 | strength 3.4 %; energy 27 % | missed |
| LD8 | tangent 1.9e-10, forces 4e-17 | met |

**Falsifiers.** LD2's steady force does not depend on the strength; LD4's order turns with the thickness. LD5's falsifier (cracks that pile up) spoke in the first run and found the fault above.

**State of L03.** The plan asks for closed forms of the criteria, convergence of load and energy, blind errors as they are, and no fitting. The first three are there with the misses named here and in part (a); nothing was fitted. NOT VERIFIED: any laminate in which plies crack and layers come loose, against a measurement.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_laminate_layers.py::test_ld3_stiffness_between_cracks[0.25-0.25]` | finding | `test_laminate_layers.py::test_ld3b_shear_lag_between_layers_of_one_thickness` |
| `test_laminate_layers.py::test_ld7_strength_and_energy_with_the_size_of_the_cells` | finding | `test_laminate_layers.py::test_ld7b_strength_and_energy_with_the_size_of_the_cells` |
<!-- /vv_kapanan -->
