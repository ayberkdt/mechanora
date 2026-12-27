# FD_T06b — thin walls that turn far and yield, shapes and stresses that were measured

Second part of task T06 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G2, "postbuckling, geometric defects and limit load"); the first is [FD_T06](FD_T06_crooked_parts.md). Base commit `83ee4d2`. Limits below were written before the first run of the tests.

**Need.** The plan asks for imperfections that were measured or imported, residual stresses in equilibrium, a nonlinear shell against reference results (largest load within 5 %) and for unresolved branches to be labelled. Until now deviations could only have the form of buckling shapes, a history could not start with stresses, and thin cells ([FD_C04](FD_C04_thin_cells.md)) were for elastic parts with small displacements: a shell had to be made of T10 cells, several across the wall.

**Method.**

* *Thin cells in histories* (`fem/mesh/thin_history.py`): Green–Lagrange strains at the places of the linear ones; the eight further strains are found in every cell whenever displacements are tried, with the tangent of the law; laws of large strains see the stretch √(I + 2E). The stiffness that stresses add is taken with the stresses that the last system of equations foresaw (Magisano, Leonetti and Garcea 2017), which changes the way of the iteration and not its end.
* *Free strains at large displacements* (`fem/mesh/history.py`): F = F̂ (I + free strain), the law sees F̂. Temperature loads work with `history.large` with it.
* *Stresses before the loads* (`residual`): the material gets the strains −D⁻¹σ₀ and the part finds its balance in a first step without loads. With an elastic law the result is the projection of the given field on the balanced ones in the norm of the energy, so it is the nearest one; the share that was taken away is told.
* *Measured shapes* (`fem/mesh/measured.py`, `configuration/measured_section.py`): tables of ways, of ways along the normal of a face, or of points of a scan; between the points the function that bends least through the 24 nearest ones (Duchon 1977), on a surface in its tangent plane.
* `history.most`: the largest force of a support that is moved by a given way, if it fell afterwards.

**Sources.** Sze, Liu and Lo 2004 (author's copy at the University of Hong Kong): problem definitions and single rows of tables 2a, 4a, 5a, 9a and 9d were read out by a tool; which edges of the roof are hinged is not said there and was taken from two manuals (straight edges). Bisshopp and Drucker 1945 for the cantilever, from memory. Magisano et al. and Duchon from memory, not read. The projection of residual stresses is derived here.

**A finding about CalculiX 2.21.** With `*PLASTIC` in a calculation with `NLGEOM` it counts `*INITIAL CONDITIONS, TYPE=STRESS` twice: the force that a held panel needs before any load comes is −1.01 MPa with an elastic material and −2.03 MPa with a plastic one that does not yield there. With half of the stresses in the deck it is −1.01 MPa again. RS5 compares with that deck and checks the first number.

**Known before this commit** (trials, no test had been run). Cantilever with 8, 16 and 32 cells within 0.1 to 0.5 % of the table. Roof of 12.7: largest load 0.7250 and 0.7238 of 3000 with 8 × 8 × 2 and 16 × 16 × 2 cells against 0.7421 in the table, and 0.7202 with C3D20R of CalculiX (8 × 8 × 2); of 6.35: 0.1943 against 0.1953, lowest −0.1256 against −0.1288. Hemisphere with 16 × 16 cells 1.3 to 4.4 % below the table. Slit ring with 6 × 40 cells 0.6 to 2.2 % below. A panel beyond yield: 226.18 and 225.58 MPa with 8 × 8 × 2 and 16 × 16 × 2 cells against 226.17 of CalculiX; with residual stresses 222.85 against 222.87. The whole thin roof has another path from 0.178 on, and with a deviation of 1 % of its thickness that is not symmetric it carries 0.180 instead of 0.206.

| ID | Check | Limit | Reason |
|---|---|---|---|
| SH1 | a curved wall turned by 100° and shifted, with each law: forces over E times thickness; the same loads turned with the part give the turned displacements | 1e-10; 1e-6 | no strain; the law is objective |
| SH2 | tangent against differences of the forces: elastic and yielding, small and large | 1e-6 | central differences |
| SH3 | small displacements: a history of an elastic law gives the linear solution of the same cells | 1e-9 | the same strains |
| SH4 | cantilever to a tip deflection of two thirds of its length, 16 cells: elastica in closed form at three loads; Sze table 2a | 1 %; 1 % | trial; one cell across |
| SH5 | slit ring plate, 6 × 40 cells, ends lifted by 17: Sze table 4a at three loads | 3 % | trial |
| SH6 | hemisphere with a hole, 16 × 16 cells: Sze table 5a at three loads | 5 % | trial; the table has an element of reduced order |
| SH7 | hinged roofs of 12.7 and 6.35: first largest load; lowest load after it | 5 %; 5 % of the largest load | the plan; the lowest load is a difference |
| SH7 | the same roof with steps half as long: largest load | 0.2 % | the path does not depend on the steps |
| SH8 | roof of 12.7, C3D20R of CalculiX, displacement given to 15 mm: load all along | 2 % of the largest | another code, cells and strain |
| SH9 | the whole roof of 6.35: another path is named before the largest load; with 1 % of the thickness of a shape that is not symmetric the part carries less than the path without it, within 5 % of the load at which the branch was named | as said | a branch that was not followed has to be labelled |
| SH10 | strip in bending, perfectly plastic, 1, 2 and 4 cells across: fully plastic moment over the one of the theory (plane strain) | 1.155 ± 0.03; 1 ± 0.02; 1 ± 0.02 | the points of one cell lie at ±t/√12 |
| SH11 | panel with deviations of 0.02 to 0.8 thicknesses, metal that yields: largest force | falls with each | sensitivity |
| RS1 | a balanced field in a held strip, large and small displacements: what is left | 1e-9 | nothing has to move |
| RS2 | a field with a force and a moment in a free strip: what is left in the middle against the field less mean and linear part | 1e-3 | beam theory; the ends are far away |
| RS3 | two bars side by side with ± s, perfectly plastic: loads up to first yield and to collapse | 1e-6 | (Y − s) A, Y A |
| RS4 | energy: work of the loads against stored (less what was there before) and dissipated; a run that stops and goes on from a checkpoint | 0.5 %; 1e-12 | the time steps; the same arithmetic |
| RS5 | panel with a weld profile, C3D20R of CalculiX (finding above): force of the end before the loads; largest force | 0.05 MPa; 1 % | digits of the table; trial |
| TL1 | free expansion by 1 % with large displacements: stress over E; size | 1e-12; 1e-12 | F = 1.01 I |
| TL2 | heated strut between walls, slightly crooked: way of its middle against the shallow theory in closed form up to three thicknesses | 2 % | squares of the slope are below 1e-3 |
| MS1 | linear field; smooth field on a plane, a cylinder and a line with 20 points for a wave; places beyond the points | 1e-9; 1 %; as said | the function reproduces linear fields; trial |
| MS2 | scan of a circle and of a cylinder: deviation and foot | 1e-3 of the deviation | curved facets of the second order |
| MS3 | one shape in three kinds of tables: the same mesh | 1e-3 of the deviation | the same shape |
| MS4 | wrong tables and entries | named with their place | — |
| MS5 | the example: deviation, stresses, largest force on the page and in the terminal | as said | — |

**Falsifiers.** SH1 above 1e-6: the strains are not those of a large turn. SH7 beyond 5 %: no reference for collapse. RS2 beyond 1 %: what is left is not the nearest balanced field.

**What the tests can show.** Elastic shells against tables that were calculated with another shell element, one shell and one yielding panel against another code. No experiment is compared. The deviations and stresses of the example are invented.

**Not here.** Following a second path (it is named, and a deviation leads onto it); residual stresses in a linear calculation and in its buckling; thin cells that move to another mesh; contact.
