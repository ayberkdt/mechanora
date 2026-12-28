"""The largest load of a part with large displacements and a shape that is not quite the drawn one, as a limit of a
design (``docs/foundations/prereg/FD_O04_limit_states.md``).

Linear buckling (:class:`~toporlogy.optimization.buckling.BucklingKS`) takes the part as undeformed and perfect until it
buckles. A shallow arch flattens under its load and snaps through at a part of that number, and a deviation of its shape
takes away more. :class:`CollapseLoad` follows the whole part (:class:`~toporlogy.fem.imperfect.ImperfectStructure`) to
the first maximum of its load λ* and is the response λ₀/λ* for a constraint with ``upper`` 1.

**The deviation** is given, or it is the one of a given size that takes away most of the load. The search for that one
starts from the same shape for every design, so a value does not depend on the designs before it.

**Derivative.** At the maximum the part moves on without more load along φ, and dλ* = −φᵀ dr/φᵀf: the energy that every
cell takes from this motion, without a further solution. A deviation that is the worst one does not move the load to
first order, so the derivative with it held is the right one, as long as there is one worst deviation and not two. The
load feels an error of the deviation only squared, the derivative feels it as it is: so the search goes on until the
load stands still to twelve digits.

**Where the value jumps or bends.** Two motions can give way at the same load, or two deviations take away the same: a
part that is its own mirror image has one to each side. Between them the derivative jumps, and :meth:`CollapseLoad.
switches` lists the evaluations in which that happened. A part that leaves its path sideways before the maximum has no
maximum on it: the response raises an error that says so, and a deviation with a share of that motion takes the part
there. A part without a maximum up to the largest displacement that is looked at has the value 0.

General meshes with cells of any kind (bending needs those of second degree), one load case, small strains, elastic:
:meth:`CollapseLoad.strain` says how large the strains are at the maximum.
Densities near zero have cells that nothing holds under large displacements: this is for designs whose stiffness stays
away from zero, such as widths, and for finished parts.
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Any

import numpy as np
import torch

from toporlogy.fem.cubic_model import StVKSolid
from toporlogy.fem.imperfect import ImperfectStructure, LimitPoint
from toporlogy.fem.koiter import deviation_norm
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshElasticity
from toporlogy.optimization.responses import EvalContext, Meaning, Response

__all__ = ["CollapseLoad", "ShapeDeviation"]


@dataclass(frozen=True, eq=False)
class ShapeDeviation:
    """The shape less the drawn one: ``shape`` (ndof,) as it is, or with ``worst`` as the start of the search for the
    one that takes away most of the load among all of the same size: root of the mean of |ψ|² + ``length``² |∇ψ|² over
    the part (:func:`~toporlogy.fem.koiter.deviation_norm`), so none is much shorter than ``length``."""

    shape: np.ndarray
    worst: bool = False
    length: float = 0.0


class CollapseLoad(Response):
    """``required``/λ* (module notes): λ* multiplies the forces of load ``case``. ``step``: first increment of the
    largest displacement, a fifth of the thickness of a thin part; ``most``: where the search ends. ``last``: the
    :class:`~toporlogy.fem.imperfect.LimitPoint` of the last evaluation, None without a maximum, ``found``: those of
    all evaluations with the deviations that belong to them."""

    name = "collapse"
    needs: frozenset[str] = frozenset()
    not_the_model = ("last", "last_deviation", "found")

    def __init__(self, physics: MeshElasticity, required: float, deviation: ShapeDeviation, step: float,
                 most: float = math.inf, case: int = 0) -> None:
        if not isinstance(physics, MeshElasticity):
            raise TypeError(f"CollapseLoad needs the physics MeshElasticity (a general mesh), got "
                            f"{type(physics).__name__}")
        if not (required > 0.0 and step > 0.0 and most > step):
            raise ValueError("required > 0 and 0 < step < most are required")
        self.modal = MeshModal(physics)
        self.physics, self.required, self.step, self.most, self.case = physics, float(required), step, most, int(case)
        n = self.modal.domain.ndof
        psi = np.asarray(deviation.shape, float).reshape(-1)
        if psi.shape != (n,) or not np.isfinite(psi).all():
            raise ValueError(f"deviation: {n} finite numbers, one for every unknown")
        self.deviation = ShapeDeviation(psi, bool(deviation.worst), float(deviation.length))
        self._weight = deviation_norm(StVKSolid(self.modal), self.deviation.length)
        self.size = math.sqrt(float(psi @ (self._weight @ psi)))
        if self.deviation.worst and not self.size > 0.0:
            raise ValueError("the search for the worst deviation starts from one that is not zero")
        self.meaning = Meaning("1", "kinks", "where two deviations take away the same load, or another maximum comes "
                               "first", ("linear_elastic", "quasi_static", "dead_loads"))
        self.last: LimitPoint | None = None
        self.last_deviation = psi
        self.found: list[tuple[LimitPoint | None, np.ndarray]] = []

    def limit(self, E: np.ndarray, F: np.ndarray) -> LimitPoint | None:
        """The first maximum for the moduli ``E`` of the cells and the forces ``F`` (ndof,)."""
        part = ImperfectStructure(StVKSolid(self.modal, E), F, self.deviation.shape)
        at = part.limit(self.step, most=self.most)
        if at is not None and self.deviation.worst:
            part, at = part.worst(self._weight, self.size, self.step, at, tol=1e-12, reach=self.most)
        self.last, self.last_deviation = at, part.psi
        self.found.append((at, part.psi))
        return at

    def strain(self) -> float:
        """The largest principal strain, by its size, in the part at the last maximum of the load: whether it is still
        elastic there. 0 without a maximum."""
        if self.last is None:
            return 0.0
        s = StVKSolid(self.modal)

        def green(H: np.ndarray) -> np.ndarray:
            return np.asarray(0.5 * (H + H.swapaxes(-1, -2) + np.einsum("eqki,eqkj->eqij", H, H)))
        p = self.last_deviation
        e = green(s._gradient(self.last.u + p)) - green(s._gradient(p))
        return float(np.abs(np.linalg.eigvalsh(e)).max())

    def switches(self) -> list[int]:
        """The evaluations (from 1) in which the part gave way in another motion than in the one before, or another
        deviation was the worst: a cosine below 0.7 between the two."""
        def turned(a: np.ndarray, b: np.ndarray) -> bool:
            size = float(np.linalg.norm(a) * np.linalg.norm(b))
            return size > 0.0 and float(a @ b) < 0.7 * size

        out = []
        for i, ((a, p), (b, q)) in enumerate(itertools.pairwise(self.found), 1):
            if (a is None) != (b is None) or a is not None and b is not None and (turned(a.mode, b.mode)
                                                                                  or turned(p, q)):
                out.append(i)
        return out

    def __call__(self, ctx: EvalContext) -> torch.Tensor:
        if ctx.F is None or self.case >= ctx.F.shape[1]:
            raise ValueError(f"CollapseLoad: there is no load case {self.case}")
        out: torch.Tensor = _Limit.apply(ctx.E.reshape(-1), self, np.asarray(ctx.F, float)[:, self.case])
        return self.required * out


class _Limit(torch.autograd.Function):
    """E → 1/λ*."""

    @staticmethod
    def forward(ctx: Any, E: torch.Tensor, owner: CollapseLoad, F: np.ndarray) -> torch.Tensor:
        e = E.detach().numpy()
        at = owner.limit(e, F)
        ctx.slope = np.zeros(len(e)) if at is None else -at.by_factor / e / at.load ** 2
        return torch.tensor(0.0 if at is None else 1.0 / at.load, dtype=torch.float64)

    @staticmethod
    def backward(ctx: Any, g: torch.Tensor) -> tuple[torch.Tensor, None, None]:
        return g * torch.from_numpy(ctx.slope), None, None
