# SB1 — conformance of every material law (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/solver-engineering`; task WP01-T2 of
`docs/advanced_mechanics_materials_research/`, section 1.1 of the implementation program. Production code: `core/conformance.py`
(`LawCase`, `check_law`). Tests: `tests/toporlogy/test_conformance.py`, registry `tests/toporlogy/_laws.py`.

## Why

The library has 28 classes that implement the constitutive contract. Their tests were written one by one over months, and what one law is
checked for, another is not. Prototype P01 ran nine checks on 24 of these classes. This slice makes the checks part of the library, so that a law
from outside can be checked too, adds the missing properties of section 1.1, and shows for every check that it finds a law that is wrong.

## Method

- A `LawCase` states what is claimed of a law: size of the elastic domain, isotropy or a group of rotations, symmetric tangent, fields that count time.
  A check that does not fit says so with its reason and does not count as passed.
- One closed, non-proportional strain path in 64 steps; finite-strain laws get F = exp ε. All thresholds below hold for every law.
- The test finds the classes by itself. A new law without a case makes CF2 fail.
- 23 planted faults: a good law with one error, or a wrong claim about a good law. The named check has to find it.

**Known before this commit** from P01, for 24 of the 28 classes: zero, initial tangent, objectivity, symmetry, tangent, balance, dissipation,
convergence. **New:** all other checks, the four laws with temperature or cure, and all planted faults. Nothing of this slice was run.

## Checks

| Check | Limit | Reason for the limit |
|---|---|---|
| zero | 1e-12 | exact property; 1e4 units of rounding |
| initial tangent | eigenvalue ratio > 1e-9, skew ≤ 1e-12 | the ratio of shear to bulk modulus of the rubbers is 1e-3; below 1e-9 the solver could not tell the matrix from a singular one |
| objectivity, symmetry | 1e-10 | exact property; rounding times the ratio of bulk to shear modulus (1e3) times a hundred steps |
| direction | > 1e-3 | a law that differs less from an isotropic one makes the claim empty |
| stress from energy | 1e-6 | central differences of an energy: about eps^(2/3), times 1e3 for the bulk modulus |
| tangent | 1e-6 | central differences of the stress, best of three steps |
| tangent symmetric | 1e-10 | exact property where it is claimed |
| energy balance | ≤ 2 % with 256 steps and at most half the value of 64 steps | error of the backward Euler step: first order would give a quarter |
| dissipation | ≥ −1e-10 of the largest increment | second law; rounding of a difference of energies |
| convergence | changes fall by at least 1.4 when the step is halved, or are ≤ 1e-10 | first order gives 2; corners of the path and the yield point disturb it |
| elastic domain | 1e-10 | exact property |
| unload and reload | 1e-9 | exact up to the tolerance of the local solution (1e-12 to 1e-14 of the yield stress), a hundred steps |
| rollback, repeatable | bit for bit | the same instructions on the same numbers |
| points | 1e-12 | vectorised log and exp round differently at the end of an array (SE6) |
| parameters | none accepted | — |

| ID | Test |
|---|---|
| CF1 | every law, every check that applies |
| CF2 | every public class of `toporlogy.core` with `evaluate` and `state_fields` has a case |
| CF3 | 23 planted faults are found by the named check |
| CF4 | every check has at least one planted fault |
| CF5 | the interface: selection, skipping with a reason, refusals, a law that raises |

A pass means that the law is implemented as a consistent law of its kind. It says nothing about a material.

Run: `OMP_NUM_THREADS=1 python -m pytest tests/toporlogy/test_conformance.py -q -s -p no:randomly -p no:cacheprovider`; log
`docs/olcumler/sb1_ilk_kosu.txt`.
