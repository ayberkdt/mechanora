"""A STEP file calculated by others: meshed by Netgen from its own reading of the file, solved by NGSolve
(GP_G10d). Regions are found again by the middle and the area of their faces."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import pytest

Where = Mapping[str, Sequence[tuple[tuple[float, float, float], float]]]                 # region: (centre, area) of its faces


def by_others(step: Path, where: Where, held: Sequence[str], cases: Mapping[str, Sequence[tuple[str, Sequence[float]]]], E: float,
              nu: float, rho: float, size: float, order: int = 2, modes: int = 0) -> dict[str, Any]:
    """Compliance of every case, volume, number of tetrahedra and unknowns, the first frequencies."""
    ng = pytest.importorskip("ngsolve")
    occ = pytest.importorskip("netgen.occ")
    shape = occ.OCCGeometry(str(step)).shape
    faces = list(shape.faces)
    centre, area = np.array([[q.center[i] for i in range(3)] for q in faces]), np.array([q.mass for q in faces])
    span = float(np.ptp(centre, axis=0).max())
    word = {name: f"r{i}" for i, name in enumerate(where)}
    for q in faces:
        q.name = "free"
    for name, those in where.items():
        for c, a in those:
            d = np.linalg.norm(centre - np.asarray(c), axis=1) + np.abs(area - a) / span
            i = int(d.argmin())
            assert d[i] < 1e-4 * span, (name, c, a, d[i])
            faces[i].name = word[name]                                                 # NGSolve reads names as patterns
    mesh = ng.Mesh(occ.OCCGeometry(shape).GenerateMesh(maxh=size, grading=0.4))
    assert set(word.values()) <= set(mesh.GetBoundaries())
    mesh.Curve(order)
    V = ng.VectorH1(mesh, order=order, dirichlet="|".join(word[q] for q in held))
    u, v = V.TnT()
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    eps = 0.5 * (ng.Grad(u) + ng.Grad(u).trans)
    a = ng.BilinearForm(V, symmetric=True, condense=order > 3)
    a += (2 * mu * ng.InnerProduct(eps, 0.5 * (ng.Grad(v) + ng.Grad(v).trans)) + lam * ng.div(u) * ng.div(v)) * ng.dx
    a.Assemble()
    inv = a.mat.Inverse(V.FreeDofs(), inverse="sparsecholesky")
    out: dict[str, Any] = {"compliance": {}, "volume": ng.Integrate(ng.CoefficientFunction(1.0), mesh), "cells": mesh.ne, "unknowns": V.ndof,
                           "areas": {n: ng.Integrate(ng.CoefficientFunction(1.0), mesh, definedon=mesh.Boundaries(word[n])) for n in where}}
    for case, loads in cases.items():
        f = ng.LinearForm(V)
        for name, force in loads:
            t = tuple(float(q) / out["areas"][name] for q in force)
            f += ng.InnerProduct(ng.CoefficientFunction(t), v) * ng.ds(word[name])
        f.Assemble()
        x = ng.GridFunction(V)
        x.vec.data = inv * f.vec
        out["compliance"][case] = float(ng.InnerProduct(f.vec, x.vec))
    if modes:
        m = ng.BilinearForm(V, symmetric=True)
        m += rho * ng.InnerProduct(u, v) * ng.dx
        m.Assemble()
        lam_, _ = ng.solvers.PINVIT(a.mat, m.mat, inv, num=modes, maxit=12, printrates=False)
        out["frequency"] = [float(np.sqrt(q) / (2 * np.pi)) for q in lam_]
    return out
