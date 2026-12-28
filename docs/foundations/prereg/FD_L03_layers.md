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
