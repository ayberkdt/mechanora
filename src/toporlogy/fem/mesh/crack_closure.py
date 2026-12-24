"""Virtual crack closure (VCCT) on a two-dimensional interface, and the energy release rates of the delamination
specimens of :mod:`toporlogy.fem.mesh.delamination` split into modes I and II.

**Closure integral.** Growing a straight crack by one element of length Δa takes the work that would close the last
element behind the tip again. In a finite element solution it is ½ Σ F·Δu over the node pairs: F the nodal force that
the bonded part transmits at the tip (and, with quadratic elements, at the middle node ahead of it), Δu the relative
displacement of the pair one element (half an element) behind the tip,

    G_I = Σ F_n Δu_n / (2 b Δa) ,   G_II = Σ F_t Δu_t / (2 b Δa) .

The faces before and behind the tip must have the same length. The split into modes depends on nothing else here, as the
crack lies between equal materials; between different ones (plies of a laminate) it would depend on Δa.

:func:`energy_release` makes the linear reference solutions of the DCB, ENF and MMB specimens and returns C, G_I, G_II
and B = G_II/(G_I + G_II) for unit load. The two halves are tied ahead of the tip by springs that are ``bond`` times
stiffer than an element. This matters: a cohesive penalty of a few element stiffnesses lets the tip open, and the
closure integral then misses up to 8 % with linear elements. The function is a check of the compliance method
(G = P²/(2b) dC/da) and of the J-integral, not a way to follow a crack.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.delamination import (DCB, ENF_FACTORS, FACTORS, _bonded, _enf_dofs, _load_dofs, _mmb_bc,
                                             _mmb_check, _mmb_nodes, _split)
from toporlogy.fem.mesh.interface import InterfaceElements
from toporlogy.fem.mesh.linear import Factorization
from toporlogy.fem.mesh.problem import ElasticProblem
from toporlogy.references import cite

__all__ = ["SPECIMENS", "crack_closure", "energy_release"]

SPECIMENS = ("dcb", "enf", "mmb")


@cite("krueger_2004", note="closure formulas for linear and quadratic elements, written from their definition; the "
                           "paper was not read")
def crack_closure(points: np.ndarray, minus_faces: np.ndarray, plus_faces: np.ndarray, u: np.ndarray, force: np.ndarray,
                  tip: float, width: float = 1.0, tol: float = 1e-9) -> tuple[float, float]:
    """(G_I, G_II) of the crack x < ``tip`` along the paired faces (nf, 2 or 3 nodes) of a plane y = const.
    ``u``: displacements, ``force``: nodal force (2 per node) that the bonded faces x ≥ tip exert on the plus side
    (internal force, positive when it pulls the two sides together)."""
    P = np.asarray(points, float)
    mf, pf = np.asarray(minus_faces), np.asarray(plus_faces)
    order = np.argsort(P[mf, 0], axis=1)
    mf, pf = np.take_along_axis(mf, order, 1), np.take_along_axis(pf, order, 1)               # nodes along x
    low, high, L = P[mf[:, 0], 0], P[mf[:, -1], 0], float(np.ptp(P[:, 0]))
    ahead, behind = np.flatnonzero(np.abs(low - tip) <= tol * L), np.flatnonzero(np.abs(high - tip) <= tol * L)
    if len(ahead) != 1 or len(behind) != 1:
        raise ValueError(f"crack_closure: the tip {tip} must lie between two faces of the plane")
    f, k = int(ahead[0]), int(behind[0])
    da = float(high[f] - low[f])
    if abs(float(high[k] - low[k]) - da) > 1e-6 * da:
        raise ValueError("crack_closure: the faces before and behind the tip must have the same length")
    uu, ff = np.asarray(u, float).reshape(-1, 2), np.asarray(force, float).reshape(-1, 2)
    n = mf.shape[1]
    G = np.zeros(2)
    for i in range(n - 1):                              # tip with the far node behind, middle node with middle node
        G += ff[pf[f, i]] * (uu[pf[k, i]] - uu[mf[k, i]])
    G /= 2.0 * width * da
    return float(G[1]), float(G[0])


def energy_release(specimen: str, spec: DCB, D: np.ndarray, nx: int, ny_arm: int, cracks: Any,
                   alpha: float | None = None, element: str = "Q9", bond: float = 1e3,
                   tol: float = 1e-9) -> dict[str, np.ndarray]:
    """Unit-load compliance ``C`` [m/N], ``G_I`` and ``G_II`` [J/m² per N²] from crack closure and ``B`` for every
    crack length. ``specimen``: ``"dcb"``, ``"enf"`` (closed, frictionless precrack faces) or ``"mmb"`` (with the lever
    ratio ``alpha``)."""
    if specimen not in SPECIMENS:
        raise ValueError(f"specimen: {' | '.join(SPECIMENS)}, got {specimen!r}")
    if (alpha is None) == (specimen == "mmb"):
        raise ValueError("alpha belongs to the MMB specimen, and only to it")
    a = np.atleast_1d(np.asarray(cracks, float))
    if specimen == "mmb" and alpha is not None:
        _mmb_check(DCB(spec.length, spec.arm, float(a.min()), spec.width), alpha)
    if specimen != "dcb" and float(a.max()) >= 0.5 * spec.length:
        raise ValueError(f"{specimen}: crack lengths must lie in (0, L)")
    sm = _split(spec, nx, ny_arm, element)
    Kb = ElasticProblem(sm.mesh, D, thickness=spec.width).K
    ndof, stiff = sm.mesh.n_nodes * 2, bond * float(np.abs(D).max()) * nx / spec.length
    out: dict[str, list[float]] = {"C": [], "G_I": [], "G_II": []}
    for crack in a:
        keep = _bonded(sm, spec, 0.0 if specimen == "enf" else float(crack), tol)
        it = InterfaceElements(sm.mesh, sm.minus_faces[keep], sm.plus_faces[keep], sm.minus_centroids[keep],
                               sm.plus_centroids[keep], thickness=spec.width)
        spring = np.zeros((it.nf, it.nq, 3, 3))
        spring[..., 0, 0] = stiff                                                   # closed faces of the ENF as well
        spring[..., 1, 1] = np.where(it.x[..., 0] < crack, 0.0, stiff)
        K = (Kb + it.pattern.assemble(kn.btcb(it.B, spring, it.dA))).tocsr()
        u, load, held = np.zeros(ndof), np.zeros(ndof), np.zeros(0, np.int64)
        if specimen == "mmb":
            assert alpha is not None
            held, load = _mmb_bc(ndof, _mmb_nodes(sm.mesh.points, spec, tol), alpha)
        else:
            held = _load_dofs(sm, spec, tol) if specimen == "dcb" else _enf_dofs(sm, spec, tol)
            u[held] = FACTORS if specimen == "dcb" else ENF_FACTORS
            load = -(K @ u)
        free = np.setdiff1d(np.arange(ndof), held)
        u[free] = Factorization(K[free][:, free], "symmetric_indefinite").solve(load[free])
        if specimen == "mmb":
            C = float(load @ u)
        else:                                                                       # scaled to unit load
            P = float((K @ u)[held[0]]) * (1.0 if specimen == "dcb" else -1.0)
            u, C = u / P, 1.0 / P
        t = np.einsum("fqij,fqj->fqi", spring, it.separations(u).reshape(it.nf, it.nq, 3))
        fe = kn.bts(it.B, t, it.dA)
        fe[it.x[..., 0].mean(axis=1) < crack] = 0.0                                 # the bonded part only
        force = np.bincount(it.dofs.ravel(), fe.ravel(), ndof)
        g1, g2 = crack_closure(sm.mesh.points, sm.minus_faces, sm.plus_faces, u, force, float(crack), spec.width, tol)
        for key, v in (("C", C), ("G_I", g1), ("G_II", g2)):
            out[key].append(v)
    res = {k: np.asarray(v) for k, v in out.items()}
    res["B"] = res["G_II"] / (res["G_I"] + res["G_II"])
    return res

