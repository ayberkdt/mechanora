"""Two parts of rubber at large strains in NGSolve: its own meshes, displacement and mean stress as two fields with continuous
functions of order k and k - 1, and its own derivatives of the energy. Nothing is shared with the library but the numbers of the law.

W = C10 (I1 J^(-2/3) - 3) + C01 (I2 J^(-4/3) - 3) + p ln J - p²/(2 κ), which is U = κ/2 (ln J)² once p is gone.

:func:`pad_on` is the other kind of comparison: the corners of the library's own cells, and in NGSolve the element that H8 and T11
say they are, from its own functions: three fields u, Θ, p with Θ and p free in each cell, W with U(Θ) + p (J - Θ)."""
from __future__ import annotations

import ngsolve as ng
import numpy as np


def _energy(F, p, C10, C01, kappa, dim):
    J, C = ng.Det(F), F.trans * F
    I1 = ng.Trace(C) + (1 if dim == 2 else 0)
    I2 = 0.5 * (I1 * I1 - ng.InnerProduct(C, C) - (1 if dim == 2 else 0))
    return C10 * (J ** (-2 / 3) * I1 - 3) + C01 * (J ** (-4 / 3) * I2 - 3) + p * ng.log(J) - p * p / (2 * kappa)


def _solve(X, a, g, lam, size, steps):
    t, dt = 0.0, 1.0 / steps
    while t < 1 - 1e-12:
        dt = min(dt, 1 - t)
        old = g.vec.CreateVector()
        old.data = g.vec
        lam(t + dt)
        ok = False
        for _ in range(25):
            r, w = g.vec.CreateVector(), g.vec.CreateVector()
            a.Apply(g.vec, r)
            a.AssembleLinearization(g.vec)
            w.data = a.mat.Inverse(X.FreeDofs(), inverse="umfpack") * r
            g.vec.data -= w
            e = abs(ng.InnerProduct(w, r))
            if not e < 1e30:
                break
            if e < 1e-16 * size:
                ok = True
                break
        if ok:
            t, dt = t + dt, 1.5 * dt
        else:
            g.vec.data, dt = old, dt / 2
        assert dt > 1e-4


def cook(C10: float, C01: float, kappa: float, load: float, h: float = 4.0, order: int = 4) -> float:
    """Cook's membrane in plane strain, 48 long, 44 high at the wall and 16 at the end, whose edge carries ``load`` per area
    upwards that keeps its direction: how far the upper corner of the end rises."""
    from netgen.geom2d import SplineGeometry
    geo = SplineGeometry()
    P = [geo.AppendPoint(*p) for p in ((0, 0), (48, 44), (48, 60), (0, 44))]
    for a, b, n in ((0, 1, "low"), (1, 2, "right"), (2, 3, "top"), (3, 0, "left")):
        geo.Append(["line", P[a], P[b]], bc=n)
    mesh = ng.Mesh(geo.GenerateMesh(maxh=h))
    X = ng.VectorH1(mesh, order=order, dirichlet="left") * ng.H1(mesh, order=order - 1)
    u, p = X.TrialFunction()
    now = ng.Parameter(0.0)
    a = ng.BilinearForm(X, symmetric=True)
    a += ng.Variation(_energy(ng.Id(2) + ng.Grad(u), p, C10, C01, kappa, 2) * ng.dx(bonus_intorder=2))
    a += ng.Variation(-now * load * u[1] * ng.ds("right"))
    g = ng.GridFunction(X)
    _solve(X, a, g, now.Set, load * 16.0 * 7.0, 8)
    return float(g.components[0](mesh(48, 60))[1])


def pad(C10: float, C01: float, kappa: float, press: float, push: float, h: float = 0.5, order: int = 3) -> tuple[float, float]:
    """Half of a square pad, 2 × 2 × 1, bonded below and above; its top goes down by ``press`` and sideways by ``push``:
    the force on the top across and along (fx, fz) of the half 0 ≤ y ≤ 1."""
    from netgen.occ import Box, OCCGeometry, Pnt
    s = Box(Pnt(0, 0, 0), Pnt(2, 1, 1))
    for f in s.faces:
        c = f.center
        f.name = "low" if abs(c.z) < 1e-9 else "top" if abs(c.z - 1) < 1e-9 else "middle" if abs(c.y) < 1e-9 else "free"
    mesh = ng.Mesh(OCCGeometry(s).GenerateMesh(maxh=h))
    X = ng.H1(mesh, order=order, dirichlet="low|top") * ng.H1(mesh, order=order, dirichlet="low|top|middle") * \
        ng.H1(mesh, order=order, dirichlet="low|top") * ng.H1(mesh, order=order - 1)
    ux, uy, uz, p = X.TrialFunction()
    F = ng.Id(3) + ng.CF((ng.Grad(ux), ng.Grad(uy), ng.Grad(uz)), dims=(3, 3))
    a = ng.BilinearForm(X, symmetric=True)
    a += ng.Variation(_energy(F, p, C10, C01, kappa, 3) * ng.dx(bonus_intorder=2))
    g, last = ng.GridFunction(X), [0.0]

    def to(t):
        """The movement of the top, spread through the height as the next guess."""
        d = t - last[0]
        for i, v in ((0, push), (2, -press)):
            w = ng.GridFunction(g.components[i].space)
            w.Set(d * v * ng.z)
            g.components[i].vec.data += w.vec
        last[0] = t
    t, n = 0.0, 8
    for k in range(n):
        t = (k + 1) / n
        to(t)
        for _ in range(25):
            r, w = g.vec.CreateVector(), g.vec.CreateVector()
            a.Apply(g.vec, r)
            a.AssembleLinearization(g.vec)
            w.data = a.mat.Inverse(X.FreeDofs(), inverse="umfpack") * r
            g.vec.data -= w
            if abs(ng.InnerProduct(w, r)) < 1e-18:
                break
        else:
            raise RuntimeError("no convergence")
    r = g.vec.CreateVector()
    a.Apply(g.vec, r)                                                         # forces on all functions: the reactions
    out = []
    for i in (0, 2):
        one = ng.GridFunction(X)
        one.components[i].Set(ng.CF(1.0), definedon=mesh.Boundaries("top"))
        out.append(float(ng.InnerProduct(one.vec, r)))
    return out[0], out[1]


def pad_on(points, corners, C10: float, C01: float, kappa: float, press: float, push: float, steps: int = 4) -> tuple[float, float]:
    """The forces of :func:`pad` on given cells: 8 corners each (functions of first order, one Θ and p per cell) or 4 (second
    order and the bubble of fourth order, Θ and p linear in each cell), with NGSolve's own points of integration."""
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, MeshPoint, Pnt
    from netgen.meshing import Mesh as Netgen
    hexes, m = corners.shape[1] == 8, Netgen(dim=3)
    pid = [m.Add(MeshPoint(Pnt(*map(float, x)))) for x in points]
    solid = m.AddRegion("pad", dim=3)
    where = {"low": (2, 0.0), "top": (2, 1.0), "middle": (1, 0.0), "free": None}
    face = {}
    for k, name in enumerate(where):
        face[name] = m.Add(FaceDescriptor(bc=k + 1, domin=1, domout=0, surfnr=k + 1))
        m.SetBCName(k, name)
    sides: dict = {}
    for c in corners:
        m.Add(Element3D(solid, [pid[i] for i in c]))
        for f in (((0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)) if hexes else
                  ((0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3))):
            sides.setdefault(tuple(sorted(c[list(f)])), []).append(c[list(f)])
    for f in (v[0] for v in sides.values() if len(v) == 1):
        on = next(n for n, w in where.items() if w is None or np.all(np.abs(points[f, w[0]] - w[1]) < 1e-9))
        m.Add(Element2D(face[on], [pid[i] for i in f]))
    mesh = ng.Mesh(m)
    U = [ng.H1(mesh, order=1 if hexes else 2, dirichlet=held) for held in ("low|top", "low|top|middle", "low|top")]
    if not hexes:
        for V in U:
            V.SetOrder(ng.TET, 4)
            V.Update()
    Q = ng.L2(mesh, order=0 if hexes else 1)
    X = U[0] * U[1] * U[2] * Q * Q
    ux, uy, uz, theta, p = X.TrialFunction()                                  # theta: Θ - 1
    F = ng.Id(3) + ng.CF((ng.Grad(ux), ng.Grad(uy), ng.Grad(uz)), dims=(3, 3))
    J, C = ng.Det(F), F.trans * F
    I1 = ng.Trace(C)
    I2 = 0.5 * (I1 * I1 - ng.InnerProduct(C, C))
    W = C10 * (J ** (-2 / 3) * I1 - 3) + C01 * (J ** (-4 / 3) * I2 - 3) + kappa / 2 * ng.log(1 + theta) ** 2
    a = ng.BilinearForm(X, symmetric=True)
    a += ng.Variation((W + p * (J - 1 - theta)) * ng.dx)
    g = ng.GridFunction(X)
    for _ in range(steps):
        for i, v in ((0, push), (2, -press)):
            w = ng.GridFunction(g.components[i].space)
            w.Set(v / steps * ng.z)
            g.components[i].vec.data += w.vec
        for _ in range(25):
            r, w = g.vec.CreateVector(), g.vec.CreateVector()
            a.Apply(g.vec, r)
            a.AssembleLinearization(g.vec)
            w.data = a.mat.Inverse(X.FreeDofs(), inverse="umfpack") * r
            g.vec.data -= w
            if abs(ng.InnerProduct(w, r)) < 1e-18:
                break
        else:
            raise RuntimeError("no convergence")
    r = g.vec.CreateVector()
    a.Apply(g.vec, r)
    out = []
    for i in (0, 2):
        one = ng.GridFunction(X)
        one.components[i].Set(ng.CF(1.0), definedon=mesh.Boundaries("top"))
        out.append(float(ng.InnerProduct(one.vec, r)))
    return out[0], out[1]
