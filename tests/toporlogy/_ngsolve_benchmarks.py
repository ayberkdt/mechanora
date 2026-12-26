"""Four NAFEMS benchmarks with NGSolve (another team's finite element code, LGPL): cells of high order with curved sides,
so that the numbers can serve as references with more digits than the published targets. Used by tests that are skipped
without the package (``pip install ngsolve``). Every function returns the value the benchmark asks for."""
from __future__ import annotations

import numpy as np


def _quarter_ring(occ):
    WP = occ.WorkPlane
    f = (WP().Ellipse(3.25, 2.75).Face() - WP().Ellipse(2, 1).Face()) * WP().Rectangle(4, 4).Face()
    return f


def _ring_name(c) -> str:
    return "y0" if abs(c.y) < 1e-9 else "x0" if abs(c.x) < 1e-9 else \
        "outer" if (c.x / 3.25) ** 2 + (c.y / 2.75) ** 2 > 0.5 else "inner"


def _elastic(ngs, E, nu, dim, plane=False):
    mu, lam = E / (2 * (1 + nu)), E * nu / (1 - nu ** 2) if plane else E * nu / ((1 + nu) * (1 - 2 * nu))
    eps = lambda w: ngs.Sym(ngs.Grad(w))
    return eps, lambda w: 2 * mu * eps(w) + lam * ngs.Trace(eps(w)) * ngs.Id(dim)


def le1(order: int = 6, h: float = 0.3) -> float:
    """Elliptic membrane: stress in y at (2, 0), MPa."""
    import netgen.occ as occ
    import ngsolve as ngs
    s = _quarter_ring(occ)
    for e in s.edges:
        e.name = _ring_name(e.center)
    for v in s.vertices:
        if abs(v.p.x - 2) < 1e-6 and abs(v.p.y) < 1e-6:
            v.maxh = 0.05
    m = ngs.Mesh(occ.OCCGeometry(s, dim=2).GenerateMesh(maxh=h, grading=0.3))
    m.Curve(5)
    fes = ngs.VectorH1(m, order=order, dirichletx="x0", dirichlety="y0")
    u, v = fes.TnT()
    eps, sig = _elastic(ngs, 210e3, 0.3, 2, plane=True)
    a = ngs.BilinearForm(ngs.InnerProduct(sig(u), eps(v)) * ngs.dx).Assemble()
    f = ngs.LinearForm(10 * ngs.InnerProduct(ngs.specialcf.normal(2), v) * ngs.ds("outer")).Assemble()
    g = ngs.GridFunction(fes)
    g.vec.data = a.mat.Inverse(fes.FreeDofs(), "sparsecholesky") * f.vec
    return float(sig(g)[1, 1](m(2, 0)))


def le10(order: int = 4, h: float = 0.4) -> float:
    """Thick plate: stress in y at (2, 0, 0.6), MPa."""
    import netgen.occ as occ
    import ngsolve as ngs
    low = _quarter_ring(occ).Extrude(0.3)
    s = occ.Glue([low, low.Move((0, 0, 0.3))])
    for f in s.faces:
        z = f.center.z
        f.name = "top" if abs(z - 0.6) < 1e-9 else "bottom" if abs(z) < 1e-9 else "middle" if abs(z - 0.3) < 1e-9 else \
            _ring_name(f.center)
    for e in s.edges:
        c = e.center
        if abs(c.z - 0.3) < 1e-9 and _ring_name(c) == "outer":
            e.name = "line"
    for v in s.vertices:
        if abs(v.p.x - 2) < 1e-6 and abs(v.p.y) < 1e-6 and abs(v.p.z - 0.6) < 1e-6:
            v.maxh = 0.1
    m = ngs.Mesh(occ.OCCGeometry(s).GenerateMesh(maxh=h, grading=0.3))
    m.Curve(order)
    fes = ngs.H1(m, order=order, dirichlet="x0|outer") * ngs.H1(m, order=order, dirichlet="y0|outer") * \
        ngs.H1(m, order=order, dirichlet_bbnd="line")
    trial, test = fes.TnT()

    def grad(w):
        return ngs.CF(tuple(ngs.Grad(w[i])[j] for i in range(3) for j in range(3)), dims=(3, 3))
    mu, lam = 210e3 / 2.6, 210e3 * 0.3 / (1.3 * 0.4)
    eps = lambda G: 0.5 * (G + G.trans)
    sig = lambda G: 2 * mu * eps(G) + lam * ngs.Trace(G) * ngs.Id(3)
    a = ngs.BilinearForm(ngs.InnerProduct(sig(grad(trial)), eps(grad(test))) * ngs.dx).Assemble()
    f = ngs.LinearForm(-1.0 * test[2] * ngs.ds("top")).Assemble()
    g = ngs.GridFunction(fes)
    g.vec.data = a.mat.Inverse(fes.FreeDofs(), "sparsecholesky") * f.vec
    return float(sig(grad(g.components))[1, 1](m(2.0, 1e-9, 0.6 - 1e-9)))


def le11(order: int = 5, h: float = 0.15, near: float = 1e-4) -> float:
    """Solid of cylinder, cone and sphere with the temperature r + z, as an axisymmetric problem: stress in z at
    r = 1, z = 0, MPa. ``near``: size of the cells there (the temperature has a kink in the plane of symmetry) and at
    the inner edge, where the stress has no finite value."""
    import netgen.occ as occ
    import ngsolve as ngs
    r0, c30 = np.sqrt(0.5), np.sqrt(3) / 2
    f = occ.WorkPlane().MoveTo(1, 0).LineTo(1.4, 0).ArcTo(1.4 * c30, 0.7, occ.gp_Vec2d(0, 1)).LineTo(1, 1.39).LineTo(
        1, 1.79).LineTo(r0, 1.79).LineTo(r0, r0).ArcTo(1, 0, occ.gp_Vec2d(1, -1)).Close().Face()
    for e in f.edges:
        e.name = "held" if abs(e.center.y) < 1e-9 or abs(e.center.y - 1.79) < 1e-9 else "free"
    for v in f.vertices:
        x, y = v.p.x, v.p.y
        v.maxh = near if abs(x - 1) + abs(y) < 1e-6 or abs(x - r0) + abs(y - r0) < 1e-6 else \
            0.003 if abs(x - 1.4 * c30) < 1e-6 or abs(y - 1.39) < 1e-6 else h
    m = ngs.Mesh(occ.OCCGeometry(f, dim=2).GenerateMesh(maxh=h, grading=0.4))
    m.Curve(order)
    r, z = ngs.x, ngs.y
    E, nu, alpha = 210e3, 0.3, 2.3e-4
    mu, lam = E / (2 * (1 + nu)), E * nu / ((1 + nu) * (1 - 2 * nu))
    D = ngs.CF((lam + 2 * mu, lam, lam, 0, lam, lam + 2 * mu, lam, 0, lam, lam, lam + 2 * mu, 0, 0, 0, 0, mu), dims=(4, 4))
    hot = (3 * lam + 2 * mu) * alpha * (r + z) * ngs.CF((1, 1, 1, 0))
    fes = ngs.VectorH1(m, order=order, dirichlety="held")
    u, v = fes.TnT()
    eps = lambda w: ngs.CF((ngs.Grad(w)[0, 0], ngs.Grad(w)[1, 1], w[0] / r, ngs.Grad(w)[0, 1] + ngs.Grad(w)[1, 0]))
    dx = ngs.dx(bonus_intorder=6)
    a = ngs.BilinearForm(ngs.InnerProduct(D * eps(u), eps(v)) * r * dx).Assemble()
    b = ngs.LinearForm(ngs.InnerProduct(hot, eps(v)) * r * dx).Assemble()
    g = ngs.GridFunction(fes)
    g.vec.data = a.mat.Inverse(fes.FreeDofs(), "sparsecholesky") * b.vec
    return float((D * eps(g) - hot)[1](m(1, 0)))


def fv32(order: int = 8, h: float = 1.0) -> np.ndarray:
    """Tapered membrane: the first six natural frequencies, Hz."""
    import netgen.occ as occ
    import ngsolve as ngs
    import scipy.sparse as sp
    from scipy.sparse.linalg import eigsh
    s = occ.WorkPlane().MoveTo(0, -2.5).LineTo(10, -0.5).LineTo(10, 0.5).LineTo(0, 2.5).Close().Face()
    for e in s.edges:
        e.name = "root" if abs(e.center.x) < 1e-9 else "free"
    m = ngs.Mesh(occ.OCCGeometry(s, dim=2).GenerateMesh(maxh=h))
    fes = ngs.VectorH1(m, order=order, dirichlet="root")
    u, v = fes.TnT()
    eps, sig = _elastic(ngs, 200e9, 0.3, 2, plane=True)
    K = ngs.BilinearForm(ngs.InnerProduct(sig(u), eps(v)) * ngs.dx).Assemble().mat
    M = ngs.BilinearForm(8000.0 * u * v * ngs.dx).Assemble().mat
    free = np.flatnonzero(np.array(fes.FreeDofs()))

    def part(A):
        i, j, x = A.COO()
        return sp.csr_matrix((np.array(x), (np.array(i), np.array(j))), shape=(A.height, A.width))[free][:, free].tocsc()
    w = eigsh(part(K), k=6, M=part(M), sigma=0)[0]
    return np.sqrt(np.sort(w)) / (2 * np.pi)
