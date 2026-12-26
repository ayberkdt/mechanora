"""Plane stress for a law that is written in three dimensions (``docs/foundations/prereg/FD_M01_point.md``).

:class:`PlaneStress` wraps any law of the library that fulfils the constitutive contract in 3-D. At every point it finds
the strains across the plane for which the stresses across it vanish, with Newton's method and the consistent tangent
of the law, and condenses the tangent:

* small strain: three unknowns ε_zz, γ_yz, γ_xz for σ_zz = σ_yz = σ_xz = 0. The law may be anisotropic; a layer whose
  axes do not lie in the plane shears across it, and that is found, too;
* finite strain: one unknown, the stretch across the plane, for S_zz = 0. F keeps no shear across the plane, which is
  right for an isotropic law and for one with the plane as a plane of symmetry; another one is refused at the first
  point where S_yz or S_xz does not vanish.

    C_ps = C_ii − C_io C_oo⁻¹ C_oi            (i: xx, yy, xy;  o: across the plane)

The strain across the plane joins the state as ``through``: the start of the next search, and what the thickness has
become. Everything else (state, energy, dissipation, time, temperature) is that of the law. The wrapped law says
``plane_stress = True`` and is taken by :class:`~toporlogy.fem.mesh.history.HistoryProblem` with ``plane="stress"``.

A plate where the stress across it is not zero (near a hole as wide as the plate is thick, at a crack tip) is no case
for plane stress, however exact the condensation is.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np

from toporlogy.core.constitutive import (InadmissibleState, Kinematics, MaterialRequest, MaterialResponse,
                                         ReturnMappingFailure)

__all__ = ["PlaneStress"]

_IN, _OUT = np.array([0, 1, 5]), np.array([2, 3, 4])
_EPS = float(np.finfo(float).eps)


class PlaneStress:
    """The law ``base`` under plane stress (module notes). ``tol``: stress left across the plane, relative to the
    largest stress of the point; ``max_iter`` iterations."""

    plane_stress = True

    def __init__(self, base: Any, tol: float = 1e-12, max_iter: int = 50) -> None:
        if getattr(base, "plane_stress", False):
            raise ValueError(f"{base.name} is a law for plane stress already")
        if not callable(getattr(base, "evaluate", None)) or not hasattr(base, "state_fields"):
            raise ValueError("PlaneStress wraps a law that fulfils the constitutive contract (evaluate, state_fields)")
        if "through" in base.state_fields:
            raise ValueError("the law has a state field 'through' of its own")
        if not (tol > 0.0 and max_iter >= 1):
            raise ValueError("tol > 0 and max_iter >= 1 are required")
        self.base, self.tol, self.max_iter = base, float(tol), int(max_iter)
        self.name = f"{base.name}, plane stress"
        self.kinematics, self.conservative = str(base.kinematics), bool(base.conservative)
        self.state_fields = (*base.state_fields, "through")
        self.finite = self.kinematics == "finite"

    def __getattr__(self, name: str) -> Any:
        """Strength, moduli and the like of the law; not its stiffness matrix, which is another one here."""
        if name in ("base", "Ce6") or name.startswith("__"):
            raise AttributeError(name)
        return getattr(self.base, name)

    def initial_state(self, n: int) -> dict[str, np.ndarray]:
        return {**self.base.initial_state(n), "through": np.zeros((n, 1 if self.finite else 3))}

    # ------------------------------------------------------------------------------------------------------ update
    def _full(self, grad: np.ndarray, x: np.ndarray) -> np.ndarray:
        """Displacement gradients (n, 3, 3) with the strains x across the plane."""
        H = np.zeros((len(grad), 3, 3))
        H[:, :2, :2] = grad
        H[:, 2, 2] = x[:, 0]
        if not self.finite:
            H[:, 1, 2] = H[:, 2, 1] = 0.5 * x[:, 1]
            H[:, 0, 2] = H[:, 2, 0] = 0.5 * x[:, 2]
        return H

    def evaluate(self, kin: Kinematics, params: Mapping[str, Any] | None = None,
                 committed: Mapping[str, np.ndarray] | None = None,
                 request: MaterialRequest = MaterialRequest()) -> MaterialResponse:  # noqa: B008 - frozen, no state
        if kin.dim != 2 or kin.plane != "stress":
            raise ValueError(f"{self.name}: plane kinematics with plane='stress' are needed, got {kin.plane!r}")
        if kin.measure != self.kinematics:
            raise ValueError(f"{self.name} is a {self.kinematics}-strain law, got {kin.measure} kinematics")
        if committed is None:
            committed = self.initial_state(kin.n)
        old = {k: committed[k] for k in self.base.state_fields}
        ask = MaterialRequest(request.energy, True, request.tangent_kind, request.step)
        out = _OUT[:1] if self.finite else _OUT

        def law(y: np.ndarray) -> tuple[MaterialResponse, np.ndarray, np.ndarray]:
            H = self._full(kin.grad, y)
            r = self.base.evaluate(Kinematics(H, self.kinematics, "3d"), params, old, ask)
            assert r.tangent is not None
            size = np.abs(H).max(axis=(1, 2)) + (1.0 if self.finite else 0.0)             # what a stress is formed from
            big = np.abs(r.tangent).max(axis=(1, 2)) * size
            return r, r.stress[:, out], self.tol * np.abs(r.stress).max(axis=1) + 32.0 * _EPS * big
        x = np.array(committed["through"], float)
        r, g, limit = law(x)
        left = np.abs(g).max(axis=1)
        for _ in range(self.max_iter):
            open_ = left > limit
            if not open_.any():
                break
            J = r.tangent[:, out[:, None], out]  # type: ignore[index]
            if self.finite:
                J = J * (1.0 + x)[:, :, None]                                            # dE_zz = (1 + H_zz) dH_zz
            try:
                dx = np.where(open_[:, None], -np.linalg.solve(J, g[:, :, None])[:, :, 0], 0.0)
            except np.linalg.LinAlgError as e:
                raise ReturnMappingFailure(f"{self.name}: no stiffness across the plane") from e
            if self.finite:
                dx = np.maximum(dx, -0.5 * (1.0 + x))                                    # the thickness stays positive
            step = np.ones(len(x))
            for _ in range(12):                                         # shorter where the stress across does not fall
                y = x + step[:, None] * dx
                r1, g1, limit1 = law(y)
                now = np.abs(g1).max(axis=1)
                worse = open_ & ~(now <= np.maximum((1.0 - 1e-4 * step) * left, limit1))
                if not worse.any():
                    break
                step = np.where(worse, 0.5 * step, step)
            x, r, g, limit, left = y, r1, g1, limit1, now
        if (left > limit).any():
            share = left / np.maximum(np.abs(r.stress).max(axis=1), 1e-300)
            raise ReturnMappingFailure(f"{self.name}: {int((left > limit).sum())} point(s) keep a stress across the "
                                       f"plane, up to {float(share.max()):.1e} of the largest")
        if self.finite:
            across = np.abs(r.stress[:, 3:5]).max(axis=1)
            if (across > 1e-8 * np.maximum(np.abs(r.stress).max(axis=1), 1e-300)).any():
                raise InadmissibleState(f"{self.name}: the law shears across the plane; finite strain is condensed for "
                                        "laws with the plane as a plane of symmetry only")
        C = None
        if request.tangent:
            D = r.tangent
            assert D is not None
            Coo, Coi = D[:, out[:, None], out], D[:, out[:, None], _IN]
            C = D[:, _IN[:, None], _IN] - D[:, _IN[:, None], out] @ np.linalg.solve(Coo, Coi)
        diag = {**r.diagnostics, "thickness_strain": x[:, 0].copy()}
        return MaterialResponse(r.stress[:, _IN], C, r.energy, {**(r.trial_state or {}), "through": x}, r.dissipation,
                                diag)
