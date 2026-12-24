# SC2 — exact gradients of a history on a general mesh (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP15-T1 of `docs/advanced_mechanics_materials_research/`, second step of
Sprint C in the implementation program (section 3.2, general history adjoint). Production code: `optimization/history_adjoint.py`, `core/regions.py`, `HistoryProblem(scale=…)` and
`HistoryProblem.restart` in `fem/mesh/history.py`. Tests: `tests/toporlogy/test_history_adjoint.py`.

## Why

`HistoryProblem` solves any law of the library on any mesh along any path of loads. It had no gradient, so nothing that depends on a path could be designed or fitted on a general
mesh. Three older codes have such a gradient, each for one case: J2 plasticity on the regular grid, linear viscoelasticity, Norton creep (2-D, with a private copy of the law).

## Method

The derivative of the discrete equations, step by step backwards. For each step one factorisation of the converged tangent, solved with its transpose; the derivative of the law comes
from SC1. The equations are in the notes of the module. Nothing in it depends on the law, the element or the response.

- **Responses** are ordinary torch functions of displacements, reactions, state, stress, loads and cell factors at any step.
- **Derivatives** are returned by the factor of every cell (the design), the parameters of the law, the loads and the prescribed displacements of every step, and the initial state.
- **The factor of a cell** multiplies stress and tangent of its law: moduli, strength and viscosity scale alike. That is one choice of interpolation between solid and void, not the only
  one; the creep code scales the moduli only. A separate law per cell (`MaterialRegions`) covers such cases (HA3).
- **Memory:** displacements of all steps, states at every k-th step. The states in between are found again by running the law along the known displacements; no equilibrium is
  iterated. Revolve-type schedules were considered and not used: they save the cost of recomputing whole steps, but here a recomputed step costs one call of the law, about a hundredth of a
  step with its factorisations, and with √N kept states each step is recomputed once at most.

**Known before this commit:** nothing of this code was run but ruff, mypy, the test of the public names and the constructors of the laws.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| HA1 | J2 with Voce hardening against the path adjoint of the grid physics (2-D and 3-D cantilever, ten load steps, more than 5 % of the points plastic): value; gradient | 1e-9; 1e-8 | both codes solve equilibrium to 1e-12, and the condition of the problem costs three digits; the gradient limit is the acceptance of WP15-T1 |
| HA2 | viscoelastic beam, twelve steps from 0.5 s to 300 s, against `viscoelastic_topology` | 1e-8 | acceptance of WP15-T1 |
| HA3 | creep, compliance grown at least 1.5 times, one law per cell, against `creep_topology`, which scales the moduli only | 1e-8 | acceptance of WP15-T1 |
| HA4 | Chaboche beam under a reversed load (T6, 12 steps) and Drucker–Prager without associated flow (H8, displacement controlled); four responses each. Remainder of the Taylor series: median order over h = 2⁻⁶ … 2⁻¹¹; best central difference | order 1.8; 1e-6 | acceptance: second order. Points that start or stop to yield between the two designs add kinks, each of size h, in a number that grows with h, so single orders scatter around 2 and the median is judged. Central differences: rounding 1e-12/h and the kinks leave six digits |
| HA5 | states found again: values and gradients for every 1, 4, 5 and 12 steps are the same bits; a run is not changed by a later run of the same problem; the default keeps about √N states above a memory limit | bits | same operations on the same numbers |
| HA6 | work of an elastic body under prescribed displacements: W = ½ Σ w u·k·u, dW/dw = ½ u·k·u, dW/du = reaction | 1e-12; 1e-10 | closed form; rounding, and rounding times the condition of the system |
| HA7 | six parameters of the law, loads, support displacements, initial plastic strain: against central differences, best of three steps | 1e-6 | rounding of 1e-12 over a step of 1e-5 leaves seven digits; a point that starts to yield between the two values may cost one |
| HA8 | planted faults: the history cut, the tangent instead of its transpose | at least 1e-2; 1e-4 | negative controls. The first is a wrong derivative for any cyclic path; the second matters only through the part of the tangent that is not symmetric, so less is asked |
| HA9 | laws without a derivative are refused before anything is solved, wrong input is refused; by differences on request, GTN | 1e-5 | the derivative of the law then has about nine digits and passes through three steps |
| HA10 | error of the gradient against the tolerance of the equilibrium, 1e-3 to 1e-9 | 100 times the tolerance | the error is first order in the residual; the factor covers the condition of the problem |
| HA11 | four responses need one factorisation per step, and give the same as four single passes | 1e-12 | rounding of a solve with four right-hand sides |
| HA12 | a point within 1e-8 of the yield stress from the surface is counted, one at 1e-2 is not | exact | the counter looks at 1e-6 |
| HA13 | two metals in series against two separate bars; mixed laws against each law alone | 1e-10; bits | statically determinate, so the stress is known; the points are only handed on |
| HA14 | as a torch function of the design, with a filter-like map in front; the same value after a restart | 1e-14; bits | chain rule by hand |

**Expected difficulties:** the finite difference side of HA4 and HA7 where a point sits next to a switch; the comparison HA1, because the older code works in units of the modulus and
integrates with its own rule; nodes without any cell.

## Not in this slice

Finite strains; contact; adaptive steps (`advance` changes the step sizes when a step fails, and the gradient is that of the steps taken, not of the control); jumps of the path; laws
with a temperature that itself depends on the design; a run in YAML.
