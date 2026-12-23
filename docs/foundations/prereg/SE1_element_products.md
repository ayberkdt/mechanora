# SE1 — element products of the general mesh in two steps (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP11-T1 of
`docs/advanced_mechanics_materials_research/`. Production code: `fem/mesh/kernels.py` (`btcb`, `bts`, `cell_blocks`), used by
`fem/mesh/history.py`, `fem/mesh/phase_field.py` and `fem/mesh/interface.py`. Tests: `tests/toporlogy/test_element_products.py`.
Before this commit the code was imported, linted and type-checked and the tests were collected; nothing was run.

## Why

K_e = Σ_q w_q B_qᵀ C_q B_q was one sum over four operands, `einsum("eqki,eqkl,eqlj,eq->eij")`. NumPy evaluates such a sum
without BLAS in O(k² n²) operations per point (k = 6 strain components, n = 24 or 30 displacements). In the prototypes P11 and P20
of the research programme it took 92 % of a non-linear run (29.5 of 32.1 s at 8 019 unknowns, measured again on 24 Dec 2026
before this change).

## Method

First C B per point, then AᵀCB per cell with the points stacked: O(k² n + k n²), both as matrix products (BLAS). The cells go
through in blocks whose work space is 2 MiB, so the intermediate does not grow with the mesh. `C` is used as given; nothing is
symmetrised. In finite strain the non-linear B(F) is built and dropped block by block.

The element loads (`bts`) and, in the phase-field solver, the constant matrix Σ ∇N ∇Nᵀ dV follow the same scheme.

**Not changed:** `kernels.stiffness`, `optimization/creep_topology.py` and `optimization/viscoelastic_topology.py`. Their results are
recorded bit for bit in the reference environment (`test_checkpoint_adjoint`, `test_creep_constraint`, `test_kkt_stop`,
`test_mesh_yaml_comb`), and those records cannot be written again from this machine.

## Checks

| ID | Check | Reference | Threshold |
|---|---|---|---|
| EP1 | `btcb` for Q4, Q9, T3, T6, H8, T4, T10 on distorted meshes; C constant, per cell, per point; symmetric and not | the four-operand sum, written in the test | 1e-13 of the largest entry |
| EP2 | a tangent that is not symmetric | skew part of K_e from the four-operand sum; negative control: a symmetrised C | 1e-13; control > 1e-3 |
| EP3 | rectangular product with a second operator on the left, loads `bts` | same sums | 1e-13 |
| EP4 | partition into blocks: 1 cell, 7 cells, all cells | — | bit for bit equal |
| EP5 | work space of `btcb` on 4 096 H8 cells beyond the result | `tracemalloc` | ≤ 3 MiB |
| EP6 | `HistoryProblem`: internal force and tangent, small strain (J2; Drucker–Prager not associated) and finite strain (Hencky J2), H8, T10, Q4 | formulas of the module notes evaluated in the test point by point | 1e-12 |
| EP7 | tangent of the same problems against central differences of the internal force in three random directions | — | 1e-6 |
| EP8 | phase field (all three tangent blocks, both residuals) and cohesive interface at a random state | the previous sums, written in the test | 1e-13 |
| EP9 | speed: `btcb` against the four-operand sum on 2 000 H8 cells in the same process | — | recorded run ≥ 20 times; the test asks for 5 |
| EP10 | shapes that do not belong together | `ValueError` | — |

Thresholds: a sum of m terms of similar size carries a relative rounding error of the order √m ε to m ε; with m ≤ 8·36·… per entry
that is 1e-15 to 1e-13. EP6 gets one digit more because the material response is evaluated twice.

Prediction (not a criterion): every existing test keeps its result, because the tests of these solvers compare with tolerances
of 1e-12 or larger, or two runs of the same code with each other.

Run: `OMP_NUM_THREADS=1 python -m pytest tests/toporlogy/test_element_products.py -q -s -p no:randomly -p no:cacheprovider`;
log `docs/olcumler/se1_ilk_kosu.txt`.
