# SE11 — local iterations at strains where rounding decides (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; found by UL2 of SE10. Production code: `settled` in `core/constitutive.py`, used by `J2Plasticity`, `PhysicalJ2`, `Chaboche`, `Hill48` and the creep laws. Tests: `tests/toporlogy/test_local_iterations.py`.

## Why

A plastic law with a saturating yield stress solves one scalar equation per point, g(Δp) = q* − 3GΔp − κ(p + Δp) = 0, and stopped when |g| ≤ 1e-13 σ_y. Where the trial stress q* is much larger than σ_y, g is a small difference of large numbers and its rounding error, about 1e-16 q*, exceeds that tolerance.
The iteration then runs to its limit and the law refuses a state for which it already has the answer.

No solid part of a body gets there. A nearly empty cell of a design does: its strain may be 1 or 100 while it carries nothing. The whole load step is then refused because of a cell that does not matter.

## Method

An iteration also ends where its next correction, g/g′, is at most four units in the last place of the unknown. No further step can improve the unknown there. The old condition stays, so nothing changes where it is met first: with 1e-13 σ_y that is up to a trial stress of about 100 σ_y, with 1e-12 σ_y up to 1 000 σ_y.

**Considered:** a tolerance relative to q*. It says the same for the radial laws, but not for Hill48 and creep, whose residuals have other terms. **Not treated:** the porous law `GTN` refuses strains near 1 and above because cosh overflows, which is a limit of the law. With nucleation and coalescence a single
point of it may take up to 5 s when a strain of 0.1 comes in one step.

**Known before this commit** (former code, 200 random strains per size from the virgin state; scripts not kept): refused from a norm of the strain of 10 on (`PhysicalJ2` with Voce hardening, all creep laws), 100 (`Chaboche`), 1e4 (`Hill48`). Three beams with random cell factors down to 1e-6 were refused in their
first load step, at every trial step of the line search, by the return mapping. The new code has not been run.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| LI1 | seven laws, one step from the virgin state to random strains of norm 1, 10, 100, 1e3, 1e4: answers for all 200 points; stress and inelastic strain of 8 points against the same equations solved with 40 digits, relative to the trial stress and to the strain | 16 eps = 3.6e-15 | about ten roundings of numbers of that size |
| LI2 | negative controls: with the former condition each law refuses at least one size; with an end at a relative correction of 1e-3, LI1 finds the error | caught | a check that cannot fail shows nothing |
| LI3 | the four plastic laws, two steps, strains of norm 1e-3, 1e-2, 0.1 (trial stress up to 50 σ_y): same bits as with the former condition | exact | the new condition is weaker than the old one only above 100 σ_y |
| LI4 | the three refused beams, three load steps from two different first iterates; displacements apart | accepted; 1e-6 | as UL2: residual 1e-10 and cells down to 1e-6 |
