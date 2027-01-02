# Where a limit in a test comes from

A limit without a reason cannot be judged: nobody can say whether 1e-6 is strict or generous. From 24 December 2026 on, every numerical limit in a preregistration has a reason next to it
(`tests/toporlogy/test_limits_have_reasons.py`). Limits written before stay as they are.

There are six kinds of reasons. A check names one of them and gives the estimate in numbers.

| Kind | How large | Example in this library |
|---|---|---|
| Rounding | c · 2.2e-16 · condition number; c grows like the square root of the number of terms if signs vary | solutions of two factorisations: 1e-16 · κ (`SE2_mesh_factorization.md`) |
| Iteration | the tolerance of the iteration, times the factor that links the residual to the compared quantity | states from two Newton starts (`SE3_history_newton.md`, HN4) |
| Discretisation | the order: error(h/2) / error(h) → 2^(−p); a limit on the observed order, not on the error | orders above p − 0.2 on the finest pair (`docs/olcumler/fem_genel_onkayit.md`, V3) |
| Finite differences | rounding / h + (step error) · h²; the best step gives about 1e-10 for central differences of a smooth function | tangents: 1e-6 leaves four digits for scaling (`SB1_conformance.md`) |
| Scatter of tests | two standard deviations of the test and of the inputs, added in squares | open holes (`SB5_measured_data.md`) |
| Definition or choice | none; say that it is a choice | 1 % of the strength for the rotation limit (`SB2_validity.md`) |

**Rules**

- The reason is written before the first run. If the run misses the limit, the limit stays; the check becomes an expected failure, and a better one is added as post hoc. The failure is closed when the method keeps the limit, or when the reason is known and the right check stands in its place ([`vv_kapanan.md`](../vv_kapanan.md)); never by a wider limit.
- If a result is far better than its limit, the limit stays too.
- "Identical bits" is a limit of its own. It is right for code that must not change a result, and wrong for two different algorithms.
- The number of digits that two codes share says nothing about the size of the error they share.
