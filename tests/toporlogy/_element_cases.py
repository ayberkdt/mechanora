"""Cases of all elements of the library for :func:`toporlogy.fem.element_checks.check_element`.

A new element gets a line in :func:`cases`; ``test_element_checks.py::test_c02_1_every_element_has_a_case`` fails until it has
one, or a reason in :data:`WITHOUT`."""
from __future__ import annotations

from collections.abc import Callable
from itertools import product

import numpy as np

from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.linear_elastic import isotropic_plane_stress, isotropic_stiffness
from toporlogy.fem.element_checks import ElementCase, ExactState, _bending, _box_moments, mesh_element, same_cell
from toporlogy.fem.elements import ke_h8_from_D, ke_q4_from_D, ke_q4im_from_D
from toporlogy.fem.frame import Frame, Section
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.assembly import Pattern
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
from toporlogy.fem.mesh.model import Elastic, ModelError
from toporlogy.fem.mesh.problem import HeatProblem
from toporlogy.fem.mesh.reference import ELEMENTS as REFERENCE
from toporlogy.fem.mesh.reference import get
from toporlogy.fem.modal import element_mass
from toporlogy.fem.shell import ShellMesh
from toporlogy.fem.structure import MatrixStructure, ShellStructure, Unknowns

WITHOUT = {
    "T10": "the tetrahedron of post/verify.py is compared with mesh:T10 entry by entry (test_mesh_assembly.py::test_g10)",
    "mesh:TH-": "two fields and no energy to minimise: its own condition (inf-sup) is in test_mesh_locking.py",
}
"""Beginning of a name in the catalogue → why it has no case."""
NAMES = tuple(n for n, r in REFERENCE.items() if r.dim > 1)


# ---------------------------------------------------------------------------------------- squares and cubes of the grid
def grid_element(name: str) -> ElementCase:
    dim = 2 if name.startswith("Q4") else 3
    E, nu, rho, h = 2.0, 0.3, 1.5, 0.3
    counts = (3, 3) if dim == 2 else (3, 2, 2)
    m = rectangle(*counts, *(h * c for c in counts)) if dim == 2 else box(*counts, *(h * c for c in counts))
    L, t = [h * c for c in counts], 1.0
    if dim == 2:
        D = E * isotropic_plane_stress(1.0, nu)
        KE = ke_q4_from_D(D) if name == "Q4" else ke_q4im_from_D(D)[0]
    else:
        D = E * isotropic_stiffness(1.0, nu)
        KE = ke_h8_from_D(D, name)[0] * h

    ways = [list(w) for w in same_cell(get(m.element))]
    corner = 0.5 * h * (get(m.element).nodes + 1)

    def build(points, cells):
        """The matrix of a grid cell belongs to the axes: every cell begins at its lowest corner."""
        own = [next(c[w] for w in ways if np.allclose(points[c[w]] - points[c[w[0]]], corner, atol=1e-9)) for c in cells]
        dofs = (dim * np.array(own)[:, :, None] + np.arange(dim)).reshape(len(cells), -1)
        n = dim * len(points)
        p = Pattern(dofs, (n, n))
        return MatrixStructure((Unknowns("displacement", tuple("xyz"[:dim]), "length", points),),
                               p.assemble(np.repeat(KE[None], len(cells), 0)),
                               p.assemble(np.repeat(rho * h ** dim * element_mass(dim)[None], len(cells), 0)))
    V = float(np.prod(L)) * t
    pairs = [(i, i) for i in range(dim)] + ([(0, 1)] if dim == 2 else [(1, 2), (0, 2), (0, 1)])
    states = []
    for a, (i, j) in enumerate(pairs):
        G = np.zeros((dim, dim))
        G[i, j] += 0.5
        G[j, i] += 0.5
        states.append(ExactState(f"strain {i}{j}", lambda X, G=G: X @ G.T, 0.5 * D[a, a] * V))
    if name.endswith("IM"):                                          # the extra modes hold a pure bending on rectangles
        states.append(_bending(E, nu, L, t, "stress" if dim == 2 else "solid"))
    quarter = np.eye(dim)[:, [1, 0, *range(2, dim)]] * np.array([1.0, -1.0, 1.0][:dim])
    return ElementCase(f"grid {name}", build, m.points, m.cells, np.setdiff1d(np.arange(m.n_nodes), m.boundary_nodes()),
                       tuple(states), None, _box_moments(L, rho * t), {}, same_cell(get(m.element)), (quarter.T, np.arange(dim) * 0.7),
                       skip={"loads": "no load of its own", "refused": "a grid has no broken cells",
                             "convergence": "test_fem_mms.py, test_fem_mms_extended.py"})


# ------------------------------------------------------------------------------------------------------ layered shell
def shell_element() -> ElementCase:
    """MITC4 on a distorted flat patch that stands obliquely in space."""
    E, nu, t, rho = 2.0, 0.3, 0.05, 1.5
    section = LaminateSection.isotropic(E, nu, t, rho=rho)
    A, D, S = E * t / (1 - nu ** 2), E * t ** 3 / 12 / (1 - nu ** 2), 5 / 6 * E / 2 / (1 + nu) * t
    L = (1.2, 0.9)
    flat = perturb(rectangle(3, 3, *L), 0.06, seed=5)
    a, b = np.array([2.0, 1.0, 0.5]), np.array([-1.0, 1.0, 0.3])
    e1 = a / np.linalg.norm(a)
    e3 = np.cross(e1, b)
    e3 /= np.linalg.norm(e3)
    e2 = np.cross(e3, e1)
    T = np.stack([e1, e2, e3], axis=1)                                                      # local to global
    points = np.column_stack([flat.points, np.zeros(flat.n_nodes)]) @ T.T

    def build(X, cells):
        return ShellStructure(LaminatedShell(ShellMesh(X, cells), section))

    def state(name, u, theta, energy, balanced=True):
        def values(X):
            x = X @ T
            return np.hstack([np.asarray(u(x)) @ T.T, np.asarray(theta(x)) @ T.T])
        return ExactState(name, values, energy, balanced)
    o = np.zeros
    n = len(points)
    area = L[0] * L[1]
    G = 0.5 * (1 - nu)
    states = (
        state("membrane x", lambda x: np.column_stack([x[:, 0], o(n), o(n)]), lambda x: o((n, 3)), 0.5 * A * area),
        state("membrane y", lambda x: np.column_stack([o(n), x[:, 1], o(n)]), lambda x: o((n, 3)), 0.5 * A * area),
        state("membrane xy", lambda x: 0.5 * np.column_stack([x[:, 1], x[:, 0], o(n)]), lambda x: o((n, 3)), 0.5 * A * G * area),
        state("bending x", lambda x: np.column_stack([o(n), o(n), -0.5 * x[:, 0] ** 2]),
              lambda x: np.column_stack([o(n), x[:, 0], o(n)]), 0.5 * D * area),
        state("bending y", lambda x: np.column_stack([o(n), o(n), -0.5 * x[:, 1] ** 2]),
              lambda x: np.column_stack([-x[:, 1], o(n), o(n)]), 0.5 * D * area),
        state("twist", lambda x: np.column_stack([o(n), o(n), -0.5 * x[:, 0] * x[:, 1]]),
              lambda x: 0.5 * np.column_stack([-x[:, 0], x[:, 1], o(n)]), 0.5 * D * G * area),
        state("shear x", lambda x: np.column_stack([o(n), o(n), x[:, 0]]), lambda x: o((n, 3)), 0.5 * S * area, False),
        state("shear y", lambda x: np.column_stack([o(n), o(n), x[:, 1]]), lambda x: o((n, 3)), 0.5 * S * area, False))
    x, w = np.polynomial.legendre.leggauss(2)                            # Rᵀ M R of a plate with its thickness
    P = np.array([(0.5 * L[0] * (1 + p), 0.5 * L[1] * (1 + q), 0.5 * t * r) for p, q, r in product(x, x, x)])
    W = np.array([0.125 * area * t * p * q * r for p, q, r in product(w, w, w)])
    X = P @ T.T
    zero = np.zeros(len(X))
    turn = np.stack([np.stack([zero, X[:, 2], -X[:, 1]], 1), np.stack([-X[:, 2], zero, X[:, 0]], 1),
                     np.stack([X[:, 1], -X[:, 0], zero], 1)], 1)
    R = np.concatenate([np.broadcast_to(np.eye(3), (len(X), 3, 3)), turn], axis=2)
    body = rho * np.einsum("p,pai,paj->ij", W, R, R)

    def errors(count: int) -> dict[str, float]:
        """A simply supported plate under a sine load against the closed form with shear."""
        m = perturb(rectangle(count, count), 0.15 / count, seed=count)
        X, every = m.points, np.arange(m.n_nodes)
        x_end, y_end = (np.flatnonzero(np.isclose(X[:, i] * (1 - X[:, i]), 0.0)) for i in (0, 1))
        fixed = [6 * np.concatenate([x_end, y_end]) + 2, *(6 * every + c for c in (0, 1, 5)), 6 * x_end + 3, 6 * y_end + 4]
        shell = LaminatedShell(ShellMesh(np.column_stack([X, 0.0 * X[:, 0]]), m.cells), section, np.unique(np.concatenate(fixed)))

        def shape(x):
            return np.sin(np.pi * x[:, 0]) * np.sin(np.pi * x[:, 1])
        k2 = 2 * np.pi ** 2
        exact = shape(X) / (D * k2 ** 2) * (1 + D * k2 / S)
        f = np.zeros(6 * m.n_nodes)
        f[2::6] = HeatProblem(m).body_force(lambda x: shape(x)[:, None], degree=6)
        found = np.asarray(shell.solve(1.0, f)).reshape(-1)[2::6]
        return {"l2": float(np.linalg.norm(found - exact) / np.linalg.norm(exact))}
    inside = np.setdiff1d(np.arange(n), flat.boundary_nodes())
    return ElementCase("MITC4", build, points, flat.cells, inside, states, None, body, {}, same_cell(get("Q4")), None,
                       errors=errors, orders={"l2": 2.0}, sizes=(6, 12, 24),
                       skip={"loads": "test_laminated_shell.py", "refused": "test_element_checks.py::test_c02_6_refusals"})


# -------------------------------------------------------------------------------------------------------------- frames
def timoshenko_frequency(k: float, EI: float, GA: float, m: float, mr: float) -> float:
    """Lowest circular frequency of a simply supported beam that bends as sin kx: m mass, mr rotary inertia per length."""
    a, b, c = m * mr, -(m * (EI * k * k + GA) + mr * GA * k * k), GA * k * k * EI * k * k
    return float(np.sqrt(2 * c / (-b + np.sqrt(b * b - 4 * a * c))))


def beam_element(section: Section, dim: int = 3, shear: bool = True, turned: bool = True) -> ElementCase:
    """Four members of different lengths on an oblique line. Tension, twist, pure bending and bending with shear are exact."""
    E, nu, rho, L = 2.0, 0.3, 1.5, 2.2
    G, material = E / 2 / (1 + nu), Elastic(E, nu, rho=rho)
    s = np.array([0.0, 0.5, 0.9, 1.6, L])
    e1 = np.array([2.0, 1.0, 0.7])[:dim]
    e1 /= np.linalg.norm(e1)
    points = np.array([0.3, -0.2, 0.4])[:dim] + s[:, None] * e1
    up = np.array([0.2, 0.1, 1.0])
    if dim == 2:
        T = np.array([[e1[0], e1[1], 0], [-e1[1], e1[0], 0], [0, 0, 1.0]])
    else:
        e2 = up - up @ e1 * e1
        e2 /= np.linalg.norm(e2)
        T = np.array([e1, e2, np.cross(e1, e2)])                                             # rows: local axes
    cells = np.column_stack([np.arange(4), np.arange(1, 5)])

    def build(X, c):
        return Frame(X, c, section, material, up=None if dim == 2 else up, shear=shear).gravity([0.3, -1.0, 0.6][:dim], case="weight")

    def state(name, f, energy):
        """``f(x)``: u, v, w, θx, θy, θz along the member in its own axes."""
        def values(X):
            d = np.stack(f((X - points[0]) @ e1), axis=1)
            u, r = d[:, :3] @ T, d[:, 3:] @ T
            return np.hstack([u[:, :dim], r[:, 2:] if dim == 2 else r])
        return ExactState(name, values, energy)

    def o(x):
        return np.zeros_like(x)
    EA, EIy, EIz, GJ = E * section.A, E * section.Iy, E * section.Iz, G * section.J
    ky = 1 / (section.ky * G * section.A) if shear else 0.0
    kz = 1 / (section.kz * G * section.A) if shear else 0.0
    # a unit shear force at the far end: M = L − x bends, V = 1 shears
    states = [state("tension", lambda x: (x, o(x), o(x), o(x), o(x), o(x)), 0.5 * EA * L),
              state("bending z", lambda x: (o(x), x * x / 2, o(x), o(x), o(x), x), 0.5 * EIz * L),
              state("shear y", lambda x: (o(x), (L * x * x / 2 - x ** 3 / 6) / EIz + ky * x, o(x), o(x), o(x), (L * x - x * x / 2) / EIz),
                    0.5 * (L ** 3 / 3 / EIz + ky * L))]
    if dim == 3:
        states += [state("twist", lambda x: (o(x), o(x), o(x), x, o(x), o(x)), 0.5 * GJ * L),
                   state("bending y", lambda x: (o(x), o(x), -x * x / 2, o(x), x, o(x)), 0.5 * EIy * L),
                   state("shear z", lambda x: (o(x), o(x), (L * x * x / 2 - x ** 3 / 6) / EIy + kz * x, o(x), -(L * x - x * x / 2) / EIy, o(x)),
                         0.5 * (L ** 3 / 3 / EIy + kz * L))]
    # Rᵀ M R about the origin: a rigid body that is a line of sections
    x, w = np.polynomial.legendre.leggauss(2)
    J = rho * T.T @ np.diag([section.Iy + section.Iz, section.Iy, section.Iz]) @ T           # of a section, per length
    m = rho * section.A
    body = np.zeros((6, 6))
    for p, q in zip(x, w, strict=True):
        r = np.append(points[0], 0.0)[:3] + 0.5 * L * (1 + p) * np.append(e1, 0.0)[:3]
        A = np.array([[0, r[2], -r[1]], [-r[2], 0, r[0]], [r[1], -r[0], 0]])                 # θ × r = A θ
        N = np.hstack([np.eye(3), A])
        body += 0.5 * L * q * (m * N.T @ N + np.pad(J, ((3, 0), (3, 0))))
    if dim == 2:
        body = body[np.ix_([0, 1, 5], [0, 1, 5])]

    def errors(count):
        """The second frequency of a simply supported beam in the plane."""
        X = np.column_stack([np.linspace(0, 1, count + 1), np.zeros(count + 1)])
        slim = Section(0.02, 0.02 * 0.05 ** 2 / 12)
        f, _ = Frame(X, np.column_stack([np.arange(count), np.arange(1, count + 1)]), slim, material, shear=shear).fix(
            0, "x y").fix(count, "y").modes(4)
        k, GA = 2 * np.pi, slim.ky * G * slim.A if shear else 1e9
        want = timoshenko_frequency(k, E * slim.Iz, GA, rho * slim.A, rho * slim.Iz) / 2 / np.pi
        return {"frequency": float(np.abs(f - want).min() / want)}
    return ElementCase("beam", build, points, cells, np.array([1, 2, 3]), tuple(states), None, body,
                       {"weight": body[:, :dim] @ np.array([0.3, -1.0, 0.6])[:dim]}, ((0, 1), (1, 0)), None, errors=errors,
                       orders={"frequency": 2.0 if shear else 4.0},                          # FD_C03: one shear strain per member
                       broken={"no length": (lambda: build(np.zeros((2, dim)), cells[:1]), ModelError)},
                       skip={} if turned else {"turned": "the height of the section belongs to a direction of the room"})


def bar_element(dim: int) -> ElementCase:
    """Bars from one point to pairs of opposite points: forces of a uniform strain are in balance there. The rotations, which a
    bar does not know, are left out."""
    E, rho, section = 2.0, 1.5, Section(0.3)
    d = np.array([[1.0, 0.2, 0.1], [0.3, 0.9, -0.2], [-0.5, 0.6, 0.8]])[:dim, :dim]
    points = np.array([0.4, 0.3, 0.2])[:dim] + np.vstack([np.zeros(dim), d, -d])
    cells = np.column_stack([np.zeros(2 * dim, int), np.arange(1, 2 * dim + 1)])

    def build(X, c):
        s = Frame(X, c, section, Elastic(E, rho=rho), bars=range(len(c))).gravity([0.3, -1.0, 0.6][:dim], case="weight")
        g = s.unknowns()[0]
        n = g.numbers().ravel()
        names, F = s.loads()
        return MatrixStructure((Unknowns(g.quantity, g.components, g.unit, g.places),), s.stiffness()[n][:, n], s.mass()[n][:, n],
                               dict(zip(names, F[n].T, strict=True)))
    states = []
    for i, j in product(range(dim), repeat=2):
        if j >= i:
            G = np.zeros((dim, dim))
            G[i, j] = 1.0
            strain = [v @ G @ v / (v @ v) for v in d]
            states.append(ExactState(f"strain {i}{j}", lambda X, G=G: X @ G.T, sum(
                E * section.A * e ** 2 * np.linalg.norm(v) for e, v in zip(strain, d, strict=True))))
    x, w = np.polynomial.legendre.leggauss(2)
    turns = 1 if dim == 2 else 3
    body = np.zeros((dim + turns,) * 2)
    for v in np.vstack([d, -d]):
        for p, q in zip(x, w, strict=True):
            r = np.append(points[0] + 0.5 * (1 + p) * v, 0.0)[:3]
            A = np.array([[0, r[2], -r[1]], [-r[2], 0, r[0]], [r[1], -r[0], 0]])
            N = np.hstack([np.eye(3), A])[:dim][:, [0, 1, 5] if dim == 2 else range(6)]
            body += rho * section.A * 0.5 * np.linalg.norm(v) * q * N.T @ N
    return ElementCase("bar", build, points, cells, np.array([0]), tuple(states), None, body,
                       {"weight": body[:, :dim] @ np.array([0.3, -1.0, 0.6])[:dim]}, ((0, 1), (1, 0)), None,
                       broken={"no length": (lambda: build(np.zeros((2, dim)), cells[:1]), ModelError)},
                       skip={"convergence": "test_frame.py: exact for the static load, frequencies there"})


def cases() -> dict[str, Callable[[], ElementCase]]:
    out: dict[str, Callable[[], ElementCase]] = {}
    out["beam tube"] = lambda: beam_element(Section.tube(0.3, 0.05))
    out["beam rectangle"] = lambda: beam_element(Section.rectangle(0.2, 0.3), turned=False)
    out["beam without shear"] = lambda: beam_element(Section.tube(0.3, 0.05), shear=False)
    out["beam in the plane"] = lambda: beam_element(Section.rectangle(0.2, 0.3), dim=2)
    out["bar in the plane"], out["bar in space"] = lambda: bar_element(2), lambda: bar_element(3)
    for n in NAMES:
        for physics in (("plane stress", "plane strain", "axisymmetric", "heat", "axisymmetric heat") if get(n).dim == 2 else
                        ("solid", "heat")):
            out[f"mesh:{n} {physics}"] = lambda n=n, physics=physics: mesh_element(n, physics)
    for n in ("Q4", "Q4IM", "H8", "H8IM"):
        out[f"grid {n}"] = lambda n=n: grid_element(n)
    out["MITC4"] = shell_element
    return out
