"""Stresses of a part that swings, U e^{iωt}, over a cycle.

The components of the stress at a point reach their largest values at different times. The largest von Mises stress of
the cycle is known in closed form (:func:`~toporlogy.fem.frequency_response.cycle_peak`), and so is the time at which it
is reached: xᵀVx e^{2iθ} is real and positive there. :func:`worst_instant` finds the point and the instant, and gives
the part at that instant as a :class:`~toporlogy.fem.mesh.model.ModelSolution`, so that everything that looks at a load
case (smooth stresses, their spread, the estimated error) looks at it in the same way.

:func:`loss_parts` cuts the stiffness into the parts of the materials with their own loss factors; the modes are coupled
then, and :class:`~toporlogy.fem.frequency_response.FrequencyResponse` does not pretend otherwise.
"""
from __future__ import annotations

import cmath
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
import scipy.sparse as sp

from toporlogy.core.damping import StructuralLoss
from toporlogy.core.random_vibration import von_mises_form
from toporlogy.fem.frequency_response import cycle_peak
from toporlogy.fem.mesh.model import ElasticModel, ModelSolution
from toporlogy.fem.mesh.recovery import recover_stress
from toporlogy.fem.modal_analysis import StructuralModel

__all__ = ["at_instant", "loss_parts", "worst_instant"]


def loss_parts(model: ElasticModel, structure: StructuralModel, loss: Mapping[int, float]) -> list[tuple[Any, Any]]:
    """[(K_m, modulus function)] on the free unknowns of ``structure``: the cells of every material number of ``loss``
    with its loss factor, and what remains (other materials, springs, the stresses that act) elastic."""
    parts: list[tuple[Any, Any]] = []
    rest = structure.K
    for i, eta in loss.items():
        K = model.problem.stiffness_of(model.material_of == i)
        K.resize((model.n_total, model.n_total))
        Kf = sp.csr_matrix(K[structure.free][:, structure.free] if structure.follow is None else
                           structure.follow.T @ K @ structure.follow)
        parts.append((Kf, StructuralLoss(float(eta))))
        rest = rest - Kf
    return [(sp.csr_matrix(rest), None), *parts]


def at_instant(model: ElasticModel, U: np.ndarray, names: Sequence[str] = ("",)) -> ModelSolution:
    """Real motions (n_total, cases) as load cases: the forces are those that hold them."""
    K, red = model.stiffness(), model.reduce(["load"])
    V = np.asarray(U, float).reshape(model.n_total, -1)
    return ModelSolution(model, list(names), V, np.asarray(K @ V), K, red, np.zeros(len(red.rows), np.int64))


def worst_instant(model: ElasticModel, U: np.ndarray, names: Sequence[str]) -> tuple[ModelSolution, int, np.ndarray]:
    """(the part at the instants, the number of the worst one, the largest von Mises stresses (motions,)) for complex
    amplitudes ``U`` (n_total, motions): each at the instant of its cycle at which its largest von Mises stress is
    reached, from smooth stresses."""
    m = U.shape[1]
    both = at_instant(model, np.hstack([U.real, U.imag]), [f"{p} {k}" for p in ("re", "im") for k in range(m)])
    V = von_mises_form(3 if model.dim == 2 and model.plane == "stress" else 6)
    phase, top = np.ones(m, complex), np.zeros(m)
    for k in range(m):
        a, b = (recover_stress(both, f"{p} {k}") for p in ("re", "im"))
        x = _components(a, model) + 1j * _components(b, model)
        size = cycle_peak(x, V)
        i = np.unravel_index(int(np.argmax(size)), size.shape)
        top[k] = float(size[i])
        q = complex(x[i] @ V @ x[i])
        phase[k] = cmath.exp(-0.5j * cmath.phase(q)) if q else 1.0
    return at_instant(model, (U * phase).real, names), int(np.argmax(top)), top


def _components(r: Any, model: ElasticModel) -> np.ndarray:
    """(…, 3) in plane stress, (…, 6) otherwise: xx, yy, zz, yz, xz, xy."""
    v = np.asarray(r.full)
    if model.dim == 3 or model.plane == "stress":
        return v
    out = np.zeros((*v.shape[:-1], 6))
    out[..., [0, 1, 2, 5]] = v
    return out
