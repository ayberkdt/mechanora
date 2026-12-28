"""Sound with NGSolve (another team's finite element code, LGPL), for tests that are skipped without the package. The
equations are written out here a second time, from the physics and not from the library."""
from __future__ import annotations

import numpy as np


def cabin(corners, points, f: float, rho: float, c: float, Z: complex, v: float, order: int = 5, h: float = 0.25) -> np.ndarray:
    """Pressure at ``points`` in a polygon whose edges at the largest y have the impedance Z, and whose edge from the second
    to the third corner moves into the room with the velocity v; e^{i omega t}."""
    import netgen.occ as occ
    import ngsolve as ngs
    w = occ.WorkPlane().MoveTo(*corners[0])
    for q in corners[1:]:
        w = w.LineTo(*q)
    face = w.Close().Face()
    top, a, b = max(y for _, y in corners), corners[1], corners[2]
    mid = 0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])
    for e in face.edges:
        q = e.center
        e.name = "roof" if abs(q.y - top) < 1e-9 else "panel" if abs(q.x - mid[0]) + abs(q.y - mid[1]) < 1e-9 else "wall"
    mesh = ngs.Mesh(occ.OCCGeometry(face, dim=2).GenerateMesh(maxh=h))
    V = ngs.H1(mesh, order=order, complex=True)
    p, q = V.TnT()
    om = 2 * np.pi * f
    A = ngs.BilinearForm(ngs.grad(p) * ngs.grad(q) / rho * ngs.dx - om ** 2 / (rho * c ** 2) * p * q * ngs.dx
                         + 1j * om / Z * p * q * ngs.ds("roof")).Assemble()
    B = ngs.LinearForm(1j * om * v * q * ngs.ds("panel")).Assemble()
    g = ngs.GridFunction(V)
    g.vec.data = A.mat.Inverse() * B.vec
    return np.array([g(mesh(*x)) for x in points])
