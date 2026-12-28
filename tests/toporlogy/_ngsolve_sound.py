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


def wall_between_rooms(points, f: float, fluid: tuple[float, float], solid: tuple[float, float, float], Z: complex, v: float,
                       order: int = 4, h: float = 0.12) -> tuple[np.ndarray, np.ndarray]:
    """An elastic wall x = 1 ... 1.02 (plane strain, held below and above) between two rooms of the height 0.8 that end at
    x = 0, where the border moves with the velocity v, and at x = 1.8, where it has the impedance Z. Pressure at the
    ``points``, and the displacement across the wall in its middle."""
    import netgen.occ as occ
    import ngsolve as ngs
    faces = []
    for x0, x1, name in ((0.0, 1.0, "room1"), (1.0, 1.02, "wall"), (1.02, 1.8, "room2")):
        q = occ.WorkPlane().MoveTo(x0, 0.0).Rectangle(x1 - x0, 0.8).Face()
        q.faces.name = name
        faces.append(q)
    whole = occ.Glue(faces)
    for e in whole.edges:
        q = e.center
        for name, hit in (("drum", abs(q.x) < 1e-9), ("end", abs(q.x - 1.8) < 1e-9), ("wet1", abs(q.x - 1.0) < 1e-9),
                          ("wet2", abs(q.x - 1.02) < 1e-9), ("held", 1.0 < q.x < 1.02)):
            if hit:
                e.name = name
    mesh = ngs.Mesh(occ.OCCGeometry(whole, dim=2).GenerateMesh(maxh=h))
    rho, c = fluid
    E, nu, rs = solid
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    V = ngs.VectorH1(mesh, order=order, definedon="wall", dirichlet="held", complex=True)
    Q = ngs.H1(mesh, order=order, definedon="room1|room2", complex=True)
    X = V * Q
    (u, p), (s, q) = X.TnT()
    om = 2 * np.pi * f

    def eps(a):
        return 0.5 * (ngs.Grad(a) + ngs.Grad(a).trans)
    air, wall = ngs.dx("room1|room2"), ngs.dx("wall")
    A = ngs.BilinearForm(X)
    A += (2 * mu * ngs.InnerProduct(eps(u), eps(s)) + lam * ngs.Trace(eps(u)) * ngs.Trace(eps(s))) * wall
    A += -om ** 2 * rs * u * s * wall
    # the normal out of the wall is -x at the left face and +x at the right one
    A += -p * s[0] * ngs.ds("wet1") + p * s[0] * ngs.ds("wet2") - u[0] * q * ngs.ds("wet1") + u[0] * q * ngs.ds("wet2")
    A += (ngs.grad(p) * ngs.grad(q) / (rho * om ** 2) - p * q / (rho * c ** 2)) * air + 1j / (om * Z) * p * q * ngs.ds("end")
    A.Assemble()
    B = ngs.LinearForm(1j / om * v * q * ngs.ds("drum")).Assemble()
    g = ngs.GridFunction(X)
    g.vec.data = A.mat.Inverse(X.FreeDofs()) * B.vec
    return np.array([g.components[1](mesh(*x)) for x in points]), np.array(g.components[0](mesh(1.01, 0.4)))


def wave_through_a_panel(corners, f: float, fluid: tuple[float, float], solid: tuple[float, float, float], loss: float,
                         width: float = 0.5, middle: float = 0.5, length: float = 1.0, order: int = 4, h: float = 0.06) -> float:
    """Transmission loss of a panel (plane strain, held at its two ends) with the ``corners`` of its section across a duct
    of the ``width`` and ``length``: a plane wave of 1 comes in at x = 0, and plane waves leave at both ends. All sides of
    the section are along x or y."""
    import netgen.occ as occ
    import ngsolve as ngs
    rho, c = fluid
    E, nu, rs = solid
    P = np.asarray(corners, float)

    def within(x: float, y: float) -> bool:
        a, b = P, np.roll(P, -1, axis=0)
        cut = (a[:, 1] > y) != (b[:, 1] > y)
        return bool((cut & (x < a[:, 0] + (y - a[:, 1]) * (b[:, 0] - a[:, 0]) / np.where(cut, b[:, 1] - a[:, 1], 1.0))).sum() % 2)

    def closed(points):
        w = occ.WorkPlane().MoveTo(*points[0])
        for q in points[1:]:
            w = w.LineTo(*q)
        return w.Close().Face()
    wall = closed([tuple(map(float, q)) for q in corners])
    air = closed([(0.0, 0.0), (length, 0.0), (length, width), (0.0, width)]) - wall
    wall.faces.name, air.faces.name = "wall", "air"
    wall.faces.maxh = 4e-3
    whole = occ.Glue([air, wall])
    normals = {"xm": (-1.0, 0.0), "xp": (1.0, 0.0), "ym": (0.0, -1.0), "yp": (0.0, 1.0)}
    for e in whole.edges:
        q = e.center
        if abs(q.x) < 1e-9 or abs(q.x - length) < 1e-9:
            e.name = "in" if abs(q.x) < 1e-9 else "out"
            continue
        way = [k for k, n in normals.items() if within(q.x - 1e-6 * n[0], q.y - 1e-6 * n[1])
               and not within(q.x + 1e-6 * n[0], q.y + 1e-6 * n[1])]
        if len(way) == 1:                                                              # its normal out of the wall
            e.name = "held" if min(abs(q.y), abs(q.y - width)) < 1e-9 else way[0]
    mesh = ngs.Mesh(occ.OCCGeometry(whole, dim=2).GenerateMesh(maxh=h))
    lam, mu = (v * (1 + 1j * loss) for v in (E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))))
    V = ngs.VectorH1(mesh, order=order, definedon="wall", dirichlet="held", complex=True)
    Q = ngs.H1(mesh, order=order, definedon="air", complex=True)
    X = V * Q
    (u, p), (s, q) = X.TnT()
    om = 2 * np.pi * f

    def eps(a):
        return 0.5 * (ngs.Grad(a) + ngs.Grad(a).trans)
    A = ngs.BilinearForm(X)
    A += (2 * mu * ngs.InnerProduct(eps(u), eps(s)) + lam * ngs.Trace(eps(u)) * ngs.Trace(eps(s))
          - om ** 2 * rs * u * s) * ngs.dx("wall")
    A += (ngs.grad(p) * ngs.grad(q) / (rho * om ** 2) - p * q / (rho * c ** 2)) * ngs.dx("air")
    A += 1j / (om * rho * c) * p * q * ngs.ds("in|out")
    for k, n in normals.items():
        out = ngs.CoefficientFunction(n)
        A += (p * (s * out) + (u * out) * q) * ngs.ds(k)
    A.Assemble()
    B = ngs.LinearForm(1j / om * 2.0 / (rho * c) * q * ngs.ds("in")).Assemble()
    g = ngs.GridFunction(X)
    g.vec.data = A.mat.Inverse(X.FreeDofs()) * B.vec
    behind = ngs.Integrate(ngs.Norm(g.components[1]) ** 2 * ngs.ds("out"), mesh)
    return float(10.0 * np.log10(width / abs(behind)))
