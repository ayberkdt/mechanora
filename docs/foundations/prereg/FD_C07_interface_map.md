# FD_C07 — motions and forces across an interface

Task C07 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Base commit `c196eaa`. Limits below were written before the first run of the tests.

**Need.** `ElasticModel.tie` glues two meshes of one part. What the plan asks for besides is an object of its own that carries motions one way and forces the other between two models that do not share a system of equations: components that are reduced one by one (D02), contact (T03), a fluid, a beam at the end of a solid. Its weights are there ([GA4](GA4_boundary_conditions.md), `fem/mesh/mortar.py`); the object, the check of its work, points with rotations, and what happens across a gap are not.

**Method.** `fem/interface_map.py`: u_to = T u_from, f_from = Tᵀ f_to, four ways to make T (`mortar`, `nearest`, `rigid`, `mean`) in a table by name. Across a gap d = x − y the point is carried by the turn of the face, u(x) = u(y) + (d·tᵅ) ∂u/∂sᵅ − (d·n)(∂u/∂sᵅ·n) tᵅ (derived here). `tie` uses the same arms.

**Sources.** Weights as in the earlier slice (Wohlmuth 2000, Popp 2012). Nothing new was read.

**Known before this commit.** A trial on perturbed meshes of H8, T4 and T10 cells, with a gap of 0.05 of the size: work 1e-16, rigid motions 4e-15, resultants 4e-16; without the arms a rigid turn is wrong by 5.8 % of its size there. No test was run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| IM1 | work of a random motion and force, both ways, all maps, meshes of T3, T6, Q4, Q9 lines and of T4, T10, H8 facets, flat and curved, with and without a gap | 1e-10 | the plan |
| IM2 | rigid motions arrive as such; force and moment as they left | 1e-10; 1e-8 | the plan; without the arms the turn is wrong by more than 1 % (control) |
| IM3 | a constant traction on one mesh arrives as the constant traction on the other (mortar, faces that lie on each other) | 1e-10 of the largest nodal force | the multipliers sum to one |
| IM4 | a wave on the face: error in the mean falls with the size of the facets, linear and quadratic | order 1.8 and 2.7 | 2 and 3 less a tenth |
| IM5 | two halves of a bar with different meshes, coupled by T: displacements and force against `tie` of one model | 1e-9 | the same equations |
| IM6 | tie across a gap of a fifth of a facet: forces and moments of the supports against the loads; turning both halves as a whole | 1e-8; no force above 1e-9 of E times size | the plan; without the arms F times the gap is lost |
| IM7 | `rigid` and `mean` with a point: force and moment on the point against the resultants on the face; the mean of a rigid motion | 1e-12 | the definition |
| IM8 | faces of another kind, points too far away, unknown names, a line as a face | refused | — |

**Falsifiers.** IM2 above 1e-6: the arms are not those of a turn. IM5 beyond 1e-6: T is not the condition of the tie.

**What the tests can show.** Algebra and order of convergence. No physics of an interface is in here.

**Not here.** Contact, fluids, sound: they bring their own residual and sign. Maps in time.

## Result

First run (`docs/olcumler/fd_c07_ilk_kosu.txt`): 22 passed. Afterwards the message for an empty face was made one of its own (it had come from a division by zero, with a warning), and its test asks for that message.

| ID | Measured | Verdict |
|---|---|---|
| IM1 | at most 2e-16 | met |
| IM2 | rigid motions at most 4e-15, force and moment 1e-16; without the arms a turn is wrong by 5.8 % at a gap of a twentieth of the part | met |
| IM3 | at most 1e-14 of the largest nodal force | met |
| IM4 | mortar: 2.00 (T4), 1.95 (H8), 2.97 (T10); nearest: 1.93, 1.94, 2.98 | met |
| IM5 | 3e-13 | met |
| IM6 | force 3e-12, moment 3e-12 of what there is; a turn leaves 1e-14 | met |
| IM7, IM8 | within the limits | met |

**Falsifiers.** None spoke.

**What changed for a user.** `ElasticModel.tie` across a gap (more than 1e-13 of the face) now carries the moment F g and does not strain a body that turns as a whole. Faces that lie on each other: the same numbers as before.
