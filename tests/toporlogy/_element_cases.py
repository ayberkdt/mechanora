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
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh.assembly import Pattern
from toporlogy.fem.mesh.mesh import box, perturb, rectangle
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


def cases() -> dict[str, Callable[[], ElementCase]]:
    out: dict[str, Callable[[], ElementCase]] = {}
    for n in NAMES:
        for physics in (("plane stress", "plane strain", "heat") if get(n).dim == 2 else ("solid", "heat")):
            out[f"mesh:{n} {physics}"] = lambda n=n, physics=physics: mesh_element(n, physics)
    for n in ("Q4", "Q4IM", "H8", "H8IM"):
        out[f"grid {n}"] = lambda n=n: grid_element(n)
    out["MITC4"] = shell_element
    return out
