"""Two parts of rubber at large strains in NGSolve: its own meshes, displacement and mean stress as two fields with continuous
functions of order k and k - 1, and its own derivatives of the energy. Nothing is shared with the library but the numbers of the law.

W = C10 (I1 J^(-2/3) - 3) + C01 (I2 J^(-4/3) - 3) + p ln J - p²/(2 κ), which is U = κ/2 (ln J)² once p is gone."""
from __future__ import annotations

import ngsolve as ng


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
