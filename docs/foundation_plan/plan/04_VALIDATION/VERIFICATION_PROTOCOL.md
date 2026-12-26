# Verification, Validation & Acceptance Protocol

## 1. Evidence classes
| Level | Evidence | What can be claimed |
|---|---|---|
| E0 | Not implemented or no evidence | MISSING / UNKNOWN |
| E1 | Unit test, invariant, mathematical derivation | Small-scope implementation, not validated |
| E2 | Closed form / manufactured solution; convergence and fail cases | Numerical verification for specific formulation |
| E3 | Independent code or published numerical benchmark, genuinely comparable inputs | Cross-verification in tested domain; not experimental |
| E4 | Experimental validation with provenance, measurement uncertainty, holdout | Model checked for tested material/geometry/load range |
| E5 | Integrated demonstration, independent re-analysis, documented scope | Research workflow maturity, not product certification |

Do not convert these levels into an invented probability of correctness. A feature may be E3 for one element/material and E1 for another. Keep a per-combination matrix: physics + element + material + dimension + load + solver + response + derivative + validation level.

## 2. Metrics (define before first run)
- Scaled algebraic residual: r = ||Ax−b|| / (||A|| ||x|| + ||b|| + eps_scale); state residual scaling per unit/field. If the denominator is zero, use declared absolute tolerance.
- Relative QoI error = abs(q−q_ref)/max(abs(q_ref), q_scale). q_scale fixed from physical typical value, not adjusted after run. For near-zero reference use absolute error.
- Energy norm (SPD only): sqrt((u−u_ref)ᵀK(u−u_ref)); if K indefinite use physically meaningful norms, not an energy norm with negative radicand.
- Eigen backward residual, mass normalization, subspace angle for clustered/degenerate modes; ignore arbitrary eigenvector phase/sign.
- FD tangent: directional check Jv ≈ [R(x+h v)−R(x−h v)]/(2h) across step sweep. Smooth derivative error should decrease then round off. Compare with independent AD/oracle where feasible.
- Adjoint Taylor: J(x+h v)−J(x)−h dJ·v scales as O(h²) in smooth regions. Track changing active constraints, branch and mesh/state dependence explicitly.
- Balance: external work, stored energy, plastic/damage/viscous dissipation, heat flux and interface power. Scale by input work or declared reference.
- Experimental validation: signed error, MAE/RMSE/relative where meaningful, confidence/measurement interval, uncertainty sources and residual plots. Do not choose acceptance threshold using holdout data.
- Performance: wallclock median and dispersion, cold/warm, peak RSS/device memory, assembly/setup/iteration, convergence vs actual QoI; fixed hardware, thread count, precision, backend versions, mesh and seed.

## 3. Suggested numerical gate targets
These are research targets for selected well-conditioned examples—not universal tolerances nor certified accuracy.

| Test family | Target on stated reference |
|---|---|
| Element affine patch / rigid mode | 1e-10 normalized for float64, good conditioning |
| Symmetry, orientation, work reciprocity | 1e-10–1e-12 scaled |
| Linear backward error | 1e-10 direct; 1e-8 iterative (reference conditioned) |
| Material consistent tangent | 1e-6 scaled smooth; step sweep |
| Static displacement and reactions | 1% on converged matched benchmark |
| Averaged stress away singularities | 3% on converged matched benchmark |
| Eigenfrequency | 1% matched refined case; separate mode shape/cluster tests |
| Nonlinear force path/limit | 2–5% convergence target, only matched law/geometry |
| FRF amplitude/phase | use normalized complex error plus separate peak frequency/amplitude; 1–3% where reference is well-resolved |
| Acoustics | cavity mode 1%, pressure 3% where nonzero, dB 1 target on defined case |
| Aeroelasticity | typical section closed form; matched numerical flutter 3–5%; experimental error reported separately |
| Calibration/prediction | preregister domain-specific; test measurement uncertainty and data leakage |
| Optimization | primal feas. plus KKT; smooth Taylor convergence, returned geometry verified |

Stop a test if threshold is incompatible with conditioning or reference uncertainty; record WHY and register a new test, do not retroactively weaken old test.

## 4. Convergence and error decomposition
Use at least 3 refinement levels where possible. For monotonic asymptotic convergence with constant refinement ratio, p=ln(abs((q_coarse−q_mid)/(q_mid−q_fine)))/ln(r). GCI/Richardson only when assumptions apply. Nonmonotonic or nonasymptotic sequences must not produce a fake bound. Keep solver error below target discretization error; in dynamics independently refine h_mesh and Δt/frequency grid. For eigenvalue gap/peak use continuous interval checks if supported; finite sampling alone cannot guarantee a band maximum.

## 5. Scientific guardrails
- Before code: reference source read level, derivation, benchmark ID, expected effect, falsifier, budget and metric.
- At first run: preserve raw log incl failures. Strict xfail records include defect ID, affected scope, reason and expiry/review.
- After fix: re-run all relevant cases; distinguish faulty test reference from faulty implementation; record change and evidence.
- Verification is not experimental validation; independent code same mathematical model tests numerical implementation, not model realism.
- “Certified” reserved for proof with stated arithmetic/model assumptions; double precision with margins does not automatically constitute rounding-rigorous certificate.
- Use applicable public data and license. Do not fabricate allowables, curve parameters, experiments or standards compliance. Data inaccessible → NOT_VERIFIED.

## 6. Benchmark manifest (template)
```json
{
  "benchmark_id": "B-UNIQUE",
  "task_ids": [],
  "model_hash": null,
  "source": {"url": null, "read_level": "not_read", "version": null, "license": "check", "kind": "analytical"},
  "geometry": {"units": "SI", "parameters": {}},
  "material": {"law": null, "parameters": {}, "data_record": null},
  "bc": [], "loads": [],
  "discretization": {"element": null, "mesh_levels": [], "time_steps": []},
  "solver": {"backend": null, "tol": null, "precision": "float64"},
  "qoi": {"name": null, "unit": null, "reference": null, "scale": null, "metric": null, "threshold": null},
  "falsifier": null,
  "preregistered_commit": null,
  "run": {"result": "NOT_RUN", "log": null, "qoi_values": [], "warnings": [], "elapsed_s": null, "peak_memory_bytes": null},
  "limitations": []
}
```
Fields null are placeholders to resolve, not values to pass to a solver.

## 7. Regression matrix
Run existing unit, architecture and catalog checks; pre-existing known failures must remain strict, not deleted. Run task targeted suite then small end-to-end cases then main suite according to repo instructions. Optional reference backend tests require actual installed version; skipped ≠ verified. Save output and system information. Full unit count is useful for regression only. Safe re-evaluation of engineering requirements requires independent re-analysis or documented uncertainty policy.
