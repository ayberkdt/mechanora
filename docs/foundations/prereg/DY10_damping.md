# DY10 — damping: one modulus for frequency, poles and time; passive, causal, identified (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/structural-dynamics`. WP03 of the structural dynamics program. Production code: `core/damping.py`. Tests: `tests/toporlogy/test_damping.py`. The use in structures is DY11 and DY12.

## Need

The repository has a loss factor and Rayleigh's coefficients for harmonic motion, damping ratios for modes, and, without a connection to them, relaxation series, fractional models and temperature shifts for quasistatic problems. Nothing says whether a set of numbers damps or feeds a vibration, whether it can be used in time, or whether a test can determine it.

## Method

Every model is a function g(s) of the exponent of the motion e^{st}, with its derivative. The relaxation series and the fractional model are those of `core.viscoelastic` and `core.fractional`; a power law with a constant loss factor is the causal counterpart of structural damping; structural damping is kept for harmonic motion and refused elsewhere. A relaxation series becomes a second order system with symmetric semidefinite matrices when each branch gets its unknowns, so that the solver of DY5 gives all poles. The bands in which a fitted series with negative terms feeds a vibration are enclosed with a bound of the slope, not searched on a grid. Caughey's series, the energy estimate of the loss factor, a fit with terms ≥ 0 and the Cramér–Rao bound of its terms complete the module.

**Considered and not used:** the oscillators of Golla, Hughes and McTavish and the anelastic displacement fields of Lesieutre (other internal variables for the same class of functions; the branches of a relaxation series are measured and stored already); a damping matrix from Caughey's series (dense from the third term on; its ratios are applied to modes); a Kramers–Kronig integral of measured data (needs all frequencies; the misfit of the best relaxing solid is a statement about the measured band alone).

**Limits:** linear damping; friction and joints, whose loss depends on the amplitude, are not here. Internal variables exist for relaxation series only; the other models have to be fitted first. The bound of the spread assumes the model and the noise that are given to it.

## Known before this commit

`ruff` and `mypy`; the example of three equal ratios in the docstring, computed by hand. **Not run before this commit:** the module and every test below.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DM1 | values against `complex_modulus` and `fractional_zener_modulus` over twelve decades; loss factor of the constant model; shifts; derivatives; storage modulus from the loss modulus alone by quadrature | 1e-12; 1e-9; 1e-6 | rounding of powers; fourth order differences with 1e-3; the principal value integral is computed to 1e-11, its ends are cut at 200 and 40 e-folds |
| DM2 | step response of an oscillator with three branches: sum over the poles against numerical inversion of the Laplace transform and against the ODE of the internal variables; transfer function of both forms | 1e-10; 1e-9; 1e-11 | 30 digits in the inversion; tolerance 1e-12 of the integrator; condition of a system with factors 1e4 apart |
| DM3 | all 24 poles of six unknowns with two branches from the undamped modes; stability; energy estimate for a chain of two materials at three loss factors | 1e-9 of the smallest pole; order 0.8 to 2.3, 2 % at the lowest | QZ on a pencil with poles that are 1e3 apart; the estimate is of first order, its relative error grows with the loss |
| DM4 | bands of 200 random series over six decades against the roots of a polynomial with 80 digits; a band that 401 points do not see; the work of one cycle by integration | 1e-8 of each end; none missed; 1e-6 | rounding of the sum at its zero, divided by the slope; integrator tolerance |
| DM5 | displacement before an impulse: closed form against the Fourier integral at three loss factors, −η/4 for the smallest; causal model with the same loss | 1e-7; 1e-3; 1e-12 | quadrature 1e-11 at the time −1e-9; next term of the series; nothing but rounding |
| DM6 | fit of a series that is among the candidates; structural damping over four decades cannot be fitted, the constant loss model can; spread of 300 fits to noisy data against the bound; two times a factor 1.5 apart are not identified | 1e-7; misfit ≥ 5 % and ≤ 0.1 %; 15 %; spread ≥ 30 %, at most three combinations known | condition of the columns; the stiffness has to grow by (10⁴)^0.19 = 5.5; three standard errors of a standard deviation from 300 samples are 12 %; 1 % noise against second moments of 1e-3 |
| DM7 | Caughey: prescribed ratios, Rayleigh, edge of the negative band against a square root, poles of a matrix with this damping | 1e-14 times the condition; 1e-14; 1e-12; 1e-10 | rounding, magnified by the condition that the function reports |
| DM8 | refusals: structural damping off the axis, values out of range, equal frequencies, internal variables of a power law | — | — |

## Result

Not run yet.
