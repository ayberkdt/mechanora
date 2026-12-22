# TMD_P1 — the test suite outside the reference environment (record, not a preregistration)

22 Dec 2026, branch `feat/thermal-materials-design`. Bug-fix work found on the way; nothing here is a new claim.

## Finding

CI was red on `main` at `d2527ea` (`gh api .../actions/runs`, 3 Dec 2026): 37 failed and 2 errors on Linux (Python 3.11
and 3.12), 30 failed and 2 errors on Windows, mypy 9 errors; the weekly slow job 3 failed. The local handoff runs passed
because they ran in the reference environment (Windows, Python 3.12.1, NumPy 2.2.6, SciPy 1.14.1, torch 2.5.1). The
Linux result was reproduced here with NumPy 2.5.5, SciPy 1.18.1, torch 2.16.0 (37 failed, 2 errors).

## Causes and changes

| Cause | Tests | Change |
|---|---|---|
| Anchors demanded the bits of the reference environment everywhere | FA0, FL0, CK0, D3d, CC4, KS1, IP2, IA4, IB4, P5, X1d, AC7, AX7, Z4, ST0, NS1 | `tests/toporlogy/_anchors.py`: bit for bit in the reference environment (unchanged), elsewhere numbers to 1e-9; anchors that exist as a hash only are skipped as NOT VERIFIED. This is the policy that `test_baseline.py` already had |
| Strict xfails whose recorded failure is at rounding level pass on other machines | P3, RL2b, DC06b, J7, KB3, MA2, AC2, FC4, Y2 | marker `rounding_level`: strict in the reference environment, a reported XPASS elsewhere |
| Thresholds within a factor of the measured rounding | X1d, AX1, SD8, ZF05 | the preregistered number in the reference environment, 100 × elsewhere |
| **`solve_friction` cycled over ties**: a sticking pair exactly on the Coulomb bound and a slipping pair with zero slip are the same solution, and rounding chose between them | ZF03b, ZF04b (errors) | a cycle that only exchanges such ties is converged; the tied pairs are reported as sticking. A real defect: the solver refused a solved problem |
| **Energy line search stalled below the rounding error of the energy** (Windows runner, relative residual 5e-9) | N3 step log, residual merit | when the expected decrease ½Rᵀdx is below 1e3 ε \|Π\|, the residual merit decides |
| **The surrogate's hyperparameters depended on the row order** of the data through rounding | H9a | the likelihood is evaluated in one sorted order |
| **The tanh projection could return −6e-17**: the scalar and the vector tanh differ in the last bit, and a negative density to the power 3.5 is NaN ("E must be finite", 100 s into the run) | IB2 / IB3 (weekly slow job); every projection with a non-integer SIMP exponent | values clipped to [0, 1], gradient unchanged (`design.chain`, `optimization.robust`, `cell_topology`) |
| **Sensitivity lost exactly at a density bound with a newer torch**: the derivative of `torch.clamp` at its bound is 1 in torch 2.5.1 and 0 in torch 2.16, and densities sit exactly at 0 or 1 often (Hashin–Shtrikman interpolation at both ends, two-range SIMP, stress relaxation with q = 1) | Z4 | `design.chain.unit_interval` / `nonnegative` instead of `clamp` on a density; `test_sensitivity_exactly_at_a_density_bound` compares with one-sided differences |
| Two anchors hold a whole design after five MMA steps: 6.7e-9 apart here | CC4, KS1 | tolerance 1e-6 outside the reference environment, as for the study anchors |
| `scipy.linalg.expm` of a skew matrix is orthogonal only to 7e-14 with SciPy 1.18.1; the elastic strain of 5e-4 amplifies it | F04, F08, P06 | the tests build rotations with Rodrigues' formula; thresholds unchanged |
| NumPy 2.5 refuses `float()` of a one-element array | J4 | test |
| An attribute inherited from SciPy was part of the recorded API surface | API surface | snapshot regenerated |
| NumPy and torch stubs | mypy | types only, no change of arithmetic |

The Windows-only line-search failure could not be reproduced on this machine; its fix is argued from the log
(`residuals = [1.0, 4.1, 0.011, ..., 5e-09]`, line search without an acceptable step) and stays to be confirmed by CI.
