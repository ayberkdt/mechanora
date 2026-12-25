"""The rigid part of the motion of deformable bodies, free bodies under load, and the mass that hangs on the supports
(docs/foundations/prereg/DY3_body_motion.md)."""
from __future__ import annotations

from typing import Any

import numpy as np
import pytest
import scipy.linalg as sla
import torch

from toporlogy.configuration.build import build_setup
from toporlogy.configuration.registry import ConfigError
from toporlogy.core.domain import Domain
from toporlogy.core.laminate_section import LaminateSection
from toporlogy.core.mass_properties import mass_properties, point_masses
from toporlogy.core.random_vibration import PSD
from toporlogy.core.tensor import random_rotations
from toporlogy.fem.base_motion import base_motion
from toporlogy.fem.body_motion import BodyMotion, determinate_supports, rigid_motions
from toporlogy.fem.dynamics_newmark import Newmark
from toporlogy.fem.elastic import Elasticity
from toporlogy.fem.elements import D_iso, D_plane_stress
from toporlogy.fem.free_body import FreeBodyElasticity
from toporlogy.fem.laminated_shell import LaminatedShell
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle
from toporlogy.fem.mesh.quadrature import rule
from toporlogy.fem.modal import Modal
from toporlogy.fem.random_response import random_response
from toporlogy.fem.shell import flat_rectangle
from toporlogy.optimization.dynamics import LinearMass
from toporlogy.optimization.mesh_responses import MeshModal
from toporlogy.optimization.mesh_study import MeshDomain, MeshElasticity

RNG = np.random.default_rng


def rel(a: Any, b: Any, size: float | None = None) -> float:
    return float(np.abs(np.asarray(a) - np.asarray(b)).max() / (np.abs(np.asarray(b)).max() if size is None else size))


def solid(dim: int = 3, seed: int = 0) -> tuple[Domain, Modal, np.ndarray, np.ndarray]:
    """Free block of the grid far from the origin, with a random density: domain, model, densities, nodes."""
    d = Domain((5, 4, 3), h=0.7, origin=(40.0, -7.0, 3.0)) if dim == 3 else Domain((9, 5), h=0.7, thickness=0.3, origin=(40.0, -7.0))
    rho = RNG(seed).uniform(0.1, 1.0, d.ne)
    return d, Modal(d, [], sigma=-1e-3), rho, np.asarray(d.node_coords(), float)


def test_dt1_mass_of_a_matrix() -> None:
    """RᵀMR against the mass properties found without a matrix: grid, straight and curved meshes, shell; a lumped matrix."""
    err: dict[str, float] = {}
    for dim in (2, 3):
        d, m, rho, X = solid(dim)
        got, want = BodyMotion(m.whole_mass(rho), X).distribution, mass_properties(d, rho.reshape(d.shape), 1.0)
        J = np.asarray(want.inertia)
        err[f"grid {dim}"] = max(rel(got.mass, want.mass), rel(got.centre, want.centre), rel(got.inertia, J) if dim == 3 else
                                 rel(got.inertia[2, 2], J[2, 2]))
        lumped = np.bincount(m.edof.ravel(), weights=np.repeat(rho * m.mgeom / 2 ** dim, m.edof.shape[1]), minlength=d.ndof)
        b = BodyMotion(np.diag(lumped), X).distribution
        excess = (b.inertia - got.inertia)[2, 2] / (got.mass * d.h ** 2)
        err[f"lumped {dim}"] = max(rel(b.mass, got.mass), rel(b.centre, got.centre), abs(excess - 1 / 3))
    curved = {}
    for e in ("T3", "Q4", "T6", "Q9", "T4", "T10", "H8"):
        flat = e in ("T3", "Q4", "T6", "Q9")
        straight = perturb(rectangle(4, 3, 2.0, 1.0, e) if flat else box(3, 2, 2, 1.5, 1.0, 0.8, e), 0.15, seed=2)
        for bent in (False, True) if e in ("T6", "Q9", "T10") else (False,):
            mesh = Mesh(straight.points + 0.03 * np.sin(2.0 * straight.points[:, ::-1]), straight.cells, e) if bent else straight
            dom = MeshDomain(mesh)
            rho = RNG(1).uniform(0.1, 1.0, mesh.n_cells)
            model = MeshModal(MeshElasticity(dom, D_plane_stress(0.3) if flat else D_iso(0.3), []), sigma=-1e-3)
            got = BodyMotion(model.whole_mass(rho), mesh.points).distribution
            want = kn.cell_moments(mesh.ref, mesh.cell_points()).properties(rho)
            v = max(rel(got.mass, want.mass), rel(got.centre, want.centre),
                    rel(got.inertia[2, 2], np.asarray(want.inertia)[2, 2]) if flat else rel(got.inertia, want.inertia))
            (curved if bent or e == "H8" else err)[f"{e}{' curved' if bent else ''}"] = v              # not affine: rule
            if e == "H8":
                g = kn.geometry(mesh.ref, mesh.cell_points(), rule(mesh.ref.cell, 4))
                M = model.elastic.problem.pattern.assemble(rho[:, None, None] * kn.mass(g, 1.0, 3, 1.0))
                err["H8, exact rule"] = rel(BodyMotion(M, mesh.points).distribution.inertia, want.inertia)
    a, b_, t, r = 2.0, 1.2, 0.05, 3.0
    s = LaminateSection.isotropic(70.0, 0.3, t, rho=r)
    shell = LaminatedShell(flat_rectangle(a, b_, 5, 4), s)
    got = BodyMotion(shell.mass_matrix(), shell.mesh.nodes, 6).distribution
    m_ = r * a * b_ * t
    err["shell"] = max(rel(got.mass, m_), rel(got.inertia, m_ / 12 * np.diag([b_ ** 2 + t ** 2, a ** 2 + t ** 2, a ** 2 + b_ ** 2])))
    print("DT1", {k: float(f"{v:.1e}") for k, v in err.items()}, "curved", curved)
    assert max(err.values()) <= 1e-11 and max(curved.values()) <= 1e-4


@pytest.mark.parametrize("dim", [2, 3])
def test_dt2_momentum_in_large_motion(dim: int) -> None:
    """A body turned and shifted by any amount: P = m v_c and L = J ω of the turned body, about its centre and another point;
    control: with the positions before the motion."""
    d, m, rho, X = solid(dim)
    b = BodyMotion(m.whole_mass(rho), X)
    body = b.distribution
    Q = random_rotations(1, RNG(3))[0] if dim == 3 else np.array([[np.cos(2.0), -np.sin(2.0)], [np.sin(2.0), np.cos(2.0)]])
    Q3, shift = np.eye(3), np.zeros(3)
    Q3[:dim, :dim], shift[:dim] = Q, [3.0, 5.0, -2.0][:dim]
    x = X @ Q.T + shift[:dim]
    now = body.moved(Q3, shift)
    w = np.array([0.3, -1.1, 0.7]) if dim == 3 else np.array([0.0, 0.0, 0.7])
    vc, x3 = np.array([1.0, -2.0, 0.5 * (dim == 3)]), np.pad(x, ((0, 0), (0, 3 - dim)))
    v = (vc + np.cross(w, x3 - now.centre))[:, :dim].ravel()
    P, L = b.momentum(v, x - X)
    o = np.array([1.0, 2.0, 3.0 * (dim == 3)])
    _, Lo = b.momentum(v, x - X, o)
    want = now.inertia @ w
    mm = b.mean(v, x - X)
    size = np.abs(want).max()
    err = max(rel(P, now.mass * vc), rel(L, want), rel(Lo, want + now.mass * np.cross(now.centre - o, vc)), rel(mm.velocity, vc),
              rel(mm.spin, w), abs(mm.rigid / (0.5 * now.mass * vc @ vc + 0.5 * w @ want) - 1), mm.elastic / mm.rigid)
    control = rel(b.momentum(v)[1], want, size)
    print("DT2", dim, err, "reference positions", control)
    assert err <= 1e-12 and control >= 0.1


@pytest.mark.parametrize("kind", ["plane", "solid", "shell"])
def test_dt3_the_rest_carries_no_momentum(kind: str) -> None:
    rng = RNG(4)
    if kind == "shell":
        mesh = flat_rectangle(2.0, 1.2, 5, 4)
        mesh.nodes[:, 2] = 0.2 * np.sin(2.0 * mesh.nodes[:, 0])
        s = LaminatedShell(mesh, LaminateSection.isotropic(70.0, 0.3, 0.05, rho=3.0))
        M: Any = s.mass_matrix()
        b = BodyMotion(M, mesh.nodes, 6)
    else:
        d, m, rho, X = solid(2 if kind == "plane" else 3)
        M = m.whole_mass(rho)
        b = BodyMotion(M, X)
    v = rng.normal(size=b.R.shape[0])
    mm = b.mean(v)
    whole = 0.5 * float(v @ (M @ v))
    P, L = b.momentum(mm.rest)
    p0 = np.sqrt(2 * whole * b.distribution.mass)
    least = min(0.5 * float((e := mm.rest - b.R @ (1e-3 * rng.normal(size=b.R.shape[1]))) @ (M @ e)) for _ in range(20))
    print("DT3", kind, "energies", (mm.rigid + mm.elastic) / whole - 1, "momentum of the rest", np.abs(P).max() / p0,
          np.abs(L).max() / p0, "other splits", least / mm.elastic - 1)
    assert abs((mm.rigid + mm.elastic) / whole - 1) <= 1e-12 and max(np.abs(P).max(), np.abs(L).max()) <= 1e-12 * p0 and \
        least > mm.elastic
    f = rng.normal(size=(b.R.shape[0], 2))
    g, a = b.balance(f)
    assert np.abs(b.R.T @ g).max() <= 1e-12 * np.abs(b.R.T @ f).max() and rel((f - g)[:, 1], M @ (b.R @ a[:, 1])) <= 1e-11
    u = b.without_rigid_part(f)
    assert np.abs(b.MR.T @ u).max() <= 1e-12 * np.abs(b.MR.T @ f).max()


@pytest.mark.parametrize("dim", [2, 3])
def test_dt4_axes_that_turn_with_the_body(dim: int) -> None:
    """The rotation is found again exactly when the deformation is measured in it; no other rotation leaves less; the axes
    follow a motion of the whole; control: the angular velocity of the mean axes does not integrate to them."""
    rng = RNG(5)
    d, m, rho, X = solid(dim)
    M = m.whole_mass(rho)
    b = BodyMotion(M, X)
    grow = b.without_rigid_part(0.05 * rng.normal(size=X.size)).reshape(X.shape)
    Q = random_rotations(1, rng)[0] if dim == 3 else np.array([[-0.8, -0.6], [0.6, -0.8]])
    x = (X - b.centre + grow) @ Q.T + [7.0, -9.0, 11.0][:dim]
    f = b.frame(x - X)

    def left(R: np.ndarray) -> float:
        e = ((x - f.centre) @ R - (X - b.centre)).ravel()
        return float(e @ (M @ e))
    others = []
    for _ in range(50):
        S = rng.normal(size=(dim, dim)) * 0.01
        others.append(left(Q @ sla.expm(S - S.T)))
    T = random_rotations(1, rng)[0] if dim == 3 else np.array([[0.0, -1.0], [1.0, 0.0]])
    g = b.frame(x @ T.T - X)
    p, q = (X - b.centre) @ f.rotation.T, (M @ (x - f.centre).ravel()).reshape(X.shape)
    cond = p.T @ q - q.T @ p                                                                              # Σ p × q as a matrix
    err = {"rotation": rel(f.rotation, Q), "centre": rel(f.centre, [7.0, -9.0, 11.0][:dim]), "deformation": rel(f.deformation, grow),
           "follows": rel(g.rotation, T @ f.rotation), "condition": float(np.abs(cond).max() / left(Q) ** 0.5 / b.distribution.mass)}
    print("DT4", dim, err, "other rotations", min(others) / left(Q) - 1)
    assert max(err.values()) <= 1e-11 and min(others) >= left(Q) * (1 - 1e-12)


def test_dt4b_turning_without_angular_momentum() -> None:
    """Six masses whose distances go round a closed cycle with L = 0 at every instant end with the shape they had, turned;
    Tisserand's angular velocity is zero all the time. The angle is the integral of the connection along the cycle."""
    ang = np.arange(6) * np.pi / 3
    X = np.stack([np.cos(ang), np.sin(ang)], 1)
    M = np.eye(12)
    b = BodyMotion(M, X)

    along = np.stack([-X[:, 1], X[:, 0]], 1)

    def shape(s: float) -> np.ndarray:                                            # outwards and sideways, 90° apart
        c1, c2 = 0.3 * np.cos(s), 0.3 * np.sin(s)
        return X * (1 + c1 * np.cos(2 * ang))[:, None] + along * (c2 * np.cos(2 * ang))[:, None]
    n = 4000
    s = np.linspace(0, 2 * np.pi, n + 1)
    x = np.array([shape(v) for v in s])
    mid, dx = 0.5 * (x[1:] + x[:-1]), np.diff(x, axis=0)
    spin = -(mid[..., 0] * dx[..., 1] - mid[..., 1] * dx[..., 0]).sum(1) / (mid ** 2).sum((1, 2))
    th = spin.sum()
    zero = max(abs(b.mean((dx[k] + spin[k] * np.stack([-mid[k, :, 1], mid[k, :, 0]], 1)).ravel(), mid[k] - X).spin[2]) for k in (0, 700, 3000))
    R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]])
    f = b.frame(x[-1] @ R.T - X)
    turned = float(np.arctan2(f.rotation[1, 0], f.rotation[0, 0]))
    print("DT4b turned by", turned, "of", th, "with the mean angular velocity", zero)
    assert abs(turned - th) <= 1e-12 and zero <= 1e-12 and abs(th) >= 0.05


@pytest.mark.parametrize("dim", [2, 3])
def test_dt5_modes_of_a_free_body(dim: int) -> None:
    d, m, rho, X = solid(dim)
    b, nr = BodyMotion(m.whole_mass(rho), X), 3 if dim == 2 else 6
    lam, phi = m.modes_numpy(np.full(d.ne, 1.0), rho, nr + 6)
    s = phi[:, :nr] - b.R @ np.linalg.solve(b.A, b.MR.T @ phi[:, :nr])
    unit = np.linalg.norm(b.MR.T @ phi[:, nr:] / np.sqrt(np.diag(b.A))[:, None], axis=0)
    print("DT5", dim, "λ", lam[:nr] / lam[nr], "rigid modes outside R", np.abs(s).max() / np.abs(phi).max(), "momentum", unit.max())
    assert np.abs(lam[:nr]).max() <= 1e-9 * lam[nr] and np.abs(s).max() <= 1e-9 * np.abs(phi).max() and unit.max() <= 1e-9


def free_model(dim: int, seed: int = 0, symmetric: bool = False) -> tuple[FreeBodyElasticity, np.ndarray, np.ndarray]:
    d = Domain((8, 4), h=0.5, thickness=0.3) if dim == 2 else Domain((4, 3, 3), h=0.5)
    X = np.asarray(d.node_coords(), float)
    fixed = d.dim * np.flatnonzero(X[:, 1] < 1e-9) + 1 if symmetric else ()
    m = FreeBodyElasticity(d, LinearMass(d, rho0=1.3), fixed)
    m.add_point_mass(np.flatnonzero(X[:, 0] > X[:, 0].max() - 1e-9)[:4], 0.2)
    return m, X, RNG(seed).uniform(0.3, 1.0, d.ne)


@pytest.mark.parametrize("dim", [2, 3])
def test_dt6_free_body_against_the_bordered_system(dim: int) -> None:
    """[[K, MR], [RᵀM, 0]] by dense algebra with matrices assembled here; any other supports without redundancy; reactions;
    the acceleration from the mass properties; a half with a symmetry plane."""
    m, X, x = free_model(dim)
    d, n = m.domain, m.domain.ndof
    rho, E, F = 1.3 * x, 0.01 + x ** 3, RNG(1).normal(size=(n, 2))
    K, M = np.zeros((n, n)), np.diag(m.point_mass)
    for e in range(d.ne):
        i = m.mech.edof[e]
        K[np.ix_(i, i)] += m.mech.geom * E[e] * m.mech.KE
        M[np.ix_(i, i)] += rho[e] * m._me
    R = rigid_motions(X)
    kkt = np.block([[K, M @ R], [R.T @ M, np.zeros((R.shape[1],) * 2)]])
    want = np.linalg.solve(kkt, np.vstack([F, np.zeros((R.shape[1], 2))]))[:n]
    U, a = m.solve_numpy(E, F, rho)
    f = F - M @ (m.R @ a)
    reaction = np.abs((K @ U - f)[m.held]).max() / np.abs(f).max()
    other = np.random.default_rng(9).permutation(n)[:n // 2]
    held = np.sort(other[determinate_supports(R[other])])
    e2 = Elasticity(d, held)
    U2 = BodyMotion(M, X).without_rigid_part(e2.solve_numpy(E, f))
    ac, al = m.acceleration(rho, a)
    parts = mass_properties(d, x.reshape(d.shape), 1.3)
    at = m.point_mass[::dim] > 0
    from toporlogy.core.mass_properties import MassDistribution
    whole = MassDistribution.from_inertia(float(parts.mass), np.asarray(parts.centre), np.asarray(parts.inertia)) + point_masses(m.point_mass[::dim][at], X[at])
    F3, X3 = np.pad(F.reshape(-1, dim, 2), ((0, 0), (0, 3 - dim), (0, 0))), np.pad(X, ((0, 0), (0, 3 - dim)))
    torque = np.cross(X3 - whole.centre, F3[..., 0]).sum(0)
    J = whole.inertia if dim == 3 else np.diag([1.0, 1.0, whole.inertia[2, 2]])
    err = {"bordered system": rel(U, want), "other supports": rel(U2, U), "reactions": reaction,
           "acceleration": rel(ac[:, 0], F3[..., 0].sum(0) / whole.mass), "angular": rel(al[:, 0], np.linalg.solve(J, torque))}
    print("DT6", dim, err)
    assert max(err.values()) <= 1e-9


def test_dt6b_symmetric_half() -> None:
    """The upper half of a plate with its symmetry plane held against the whole plate."""
    whole, half = Domain((10, 8), h=0.5), Domain((10, 4), h=0.5, origin=(0.0, 2.0))
    Xw, Xh = np.asarray(whole.node_coords(), float), np.asarray(half.node_coords(), float)
    x = RNG(2).uniform(0.3, 1.0, half.shape)
    xw = np.concatenate([x[:, ::-1], x], axis=1)
    mw = FreeBodyElasticity(whole, LinearMass(whole))
    mh = FreeBodyElasticity(half, LinearMass(half), 2 * np.flatnonzero(Xh[:, 1] < 2.0 + 1e-9) + 1)
    Fw, Fh = np.zeros(whole.ndof), np.zeros(half.ndof)
    for y, s in ((0.0, -1.0), (4.0, 1.0)):
        i = int(np.flatnonzero(np.abs(Xw - [5.0, y]).max(1) < 1e-9)[0])
        Fw[2 * i:2 * i + 2] = [1.0, 0.4 * s]
    i = int(np.flatnonzero(np.abs(Xh - [5.0, 4.0]).max(1) < 1e-9)[0])
    Fh[2 * i:2 * i + 2] = [1.0, 0.4]
    Uw = mw.solve_numpy(xw.ravel() ** 3, Fw, xw.ravel())[0].reshape(-1, 2)
    Uh = mh.solve_numpy(x.ravel() ** 3, Fh, x.ravel())[0].reshape(-1, 2)
    same = np.array([np.flatnonzero(np.abs(Xw - p).max(1) < 1e-9)[0] for p in Xh])
    print("DT6b motions left", mh.R.shape[1], "half against whole", rel(Uh, Uw[same]))
    assert mh.R.shape[1] == 1 and rel(Uh, Uw[same]) <= 1e-11


def test_dt7_bar_and_beam_in_closed_form() -> None:
    """Pulled at one end: C = F²L/(3EA) (1 − 1/(4n²)) of linear elements; pushed across at one end: a free uniform beam has
    M(x) = F x (1 − x/L)², so C = F²L³/(105 EI) + (6/5)(2/15) F²L/(GA)."""
    d = Domain((12, 2), h=0.5, thickness=0.7)
    X = np.asarray(d.node_coords(), float)
    end = np.flatnonzero(X[:, 0] > 6 - 1e-9)
    w = np.where((X[end, 1] < 1e-9) | (X[end, 1] > 1 - 1e-9), 0.25, 0.5)
    F = np.zeros(d.ndof)
    F[2 * end] = 3.0 * w
    m = FreeBodyElasticity(d, LinearMass(d, rho0=2.0), nu=0.0)
    U, _ = m.solve_numpy(np.full(d.ne, 5.0), F, np.full(d.ne, 2.0))
    bar = float(F @ U[:, 0]) / (9.0 * 6.0 / (3 * 5.0 * 0.7) * (1 - 1 / (4 * 144))) - 1
    out = []
    for ny in (4, 8):
        d = Domain((25 * ny, ny), h=4.0 / ny)
        X = np.asarray(d.node_coords(), float)
        end = np.flatnonzero(X[:, 0] < 1e-9)
        y = X[end, 1]
        q = 1.5 * (1 - (y / 2 - 1) ** 2)                                                         # parabolic shear on the end
        F = np.zeros(d.ndof)
        F[2 * end + 1] = q / q.sum()
        m = FreeBodyElasticity(d, LinearMass(d), nu=0.0, element="Q4IM")
        U, _ = m.solve_numpy(np.full(d.ne, 1.0), F, np.ones(d.ne))
        want = 100.0 ** 3 / (105 * 4.0 ** 3 / 12) + 1.2 * 2 / 15 * 100.0 / (0.5 * 4.0)
        out.append(float(F @ U[:, 0]) / want - 1)
    print("DT7 bar", bar, "beam", out)
    assert abs(bar) <= 1e-12 and abs(out[-1]) <= 3e-3


@pytest.mark.parametrize("symmetric", [False, True])
def test_dt8_design_derivatives(symmetric: bool) -> None:
    """Compliance (no further solution) and a functional that is not its own adjoint, against fourth order differences."""
    m, X, x = free_model(2, 3, symmetric)
    rng = RNG(5)
    F, g = rng.normal(size=(m.domain.ndof, 2)), rng.normal(size=(m.domain.ndof, 2))
    F[m.fixed] = 0.0
    v = rng.normal(size=x.size)

    def value(z: np.ndarray, k: int, grad: bool = False) -> Any:
        t = torch.tensor(z, requires_grad=grad)
        U = m.solve(0.01 + t ** 3, F, t)
        J = (torch.as_tensor(F) * U).sum() if k == 0 else (torch.as_tensor(g) * U).sum() + 0.1 * (U ** 2).sum()
        if not grad:
            return float(J)
        J.backward()
        return t.grad.numpy()                                                                                # type: ignore[union-attr]
    err = []
    for k in (0, 1):
        n = m.mech.n_adjoint_solves
        d = float(value(x, k, True) @ v)
        solves = m.mech.n_adjoint_solves - n
        h = 2.5e-4
        fd = (value(x - 2 * h * v, k) - 8 * value(x - h * v, k) + 8 * value(x + h * v, k) - value(x + 2 * h * v, k)) / (12 * h)
        err.append(d / fd - 1)
        assert solves == k
    print("DT8", symmetric, err)
    assert np.abs(err).max() <= 1e-7


def test_dt9_impulse_and_momentum_of_the_time_integrator() -> None:
    """Average acceleration on a free plate: the momentum changes by the impulse of the trapezoidal rule in every step."""
    d, m, rho, X = solid(2)
    nm = Newmark(d, [], rayleigh=(0.0, 0.02))
    rng = RNG(6)
    f1, f2, v0 = (torch.tensor(rng.normal(size=d.ndof)) for _ in range(3))
    force = lambda t: f1 * np.sin(3 * t) + f2 * t                                                          # noqa: E731
    r = nm.run(torch.ones(d.ne, dtype=torch.float64), torch.tensor(rho), torch.zeros(d.ndof, dtype=torch.float64), v0, 0.05, 200, force)
    b = BodyMotion(m.whole_mass(rho), X)
    P = np.array([np.r_[tuple(b.momentum(v))] for v in r.v.numpy()])
    J = np.array([b.R.T @ np.asarray(force(t)) for t in r.t])
    impulse = np.cumsum(0.5 * 0.05 * (J[1:] + J[:-1]), axis=0)
    got = (P - P[0])[1:][:, [0, 1, 5]]
    e = np.array([0.5 * float(v @ (m.whole_mass(rho) @ v)) for v in r.v.numpy()])
    err = float((np.abs(got - impulse) / np.abs(impulse).max(0)).max())
    print("DT9", err, "energy", e.min(), e.max())
    assert err <= 1e-10


def test_dt10_the_mass_next_to_the_supports() -> None:
    """Repair of finding F4: share of the first mode of a cantilever against the beam (0.61308) on three meshes, all modes
    and the part that the supports carry against the whole mass; the old load as the control; a rocking base."""
    first, old = [], []
    for n in (1, 2, 4):
        d = Domain((40 * n, 2 * n), h=1.0 / n)
        X = np.asarray(d.node_coords(), float)
        left = np.flatnonzero(X[:, 0] < 1e-9)
        m = Modal(d, (2 * left[:, None] + np.arange(2)).ravel(), nu=0.0, element="Q4IM")
        E, rho = np.ones(d.ne), np.ones(d.ne)
        out = random_response(m, E, rho, PSD((1e-5, 1e-2), (1.0, 1.0)), [0.0, 1.0], n_modes=3)
        first.append(float(out.effective_mass[0]) / 0.613076 - 1)
        lam, phi = m.solve_numpy(E, rho, 1)
        r = np.tile([0.0, 1.0], d.nn)[m.free]
        Mr = m.mass_matrix(rho) @ r
        old.append(float((phi[:, 0] @ Mr) ** 2 / (r @ Mr)) / 0.613076 - 1)
    d = Domain((8, 3), h=1.0)
    X = np.asarray(d.node_coords(), float)
    left = np.flatnonzero(X[:, 0] < 1e-9)
    m = Modal(d, (2 * left[:, None] + np.arange(2)).ravel())
    rho = RNG(1).uniform(0.2, 1.0, d.ne)
    E, W = rho ** 2, np.column_stack([m.whole_mass(rho) @ e for e in np.eye(d.ndof)])
    K, fr = m.stiffness(E).toarray(), m.free
    lam, phi = sla.eigh(K, W[np.ix_(fr, fr)])
    held = np.setdiff1d(np.arange(d.ndof), fr)
    err = {}
    for name, r in (("shift", np.tile([0.6, 0.8], d.nn)), ("rocking", rigid_motions(X, [0.0, 1.5])[:, 2])):
        b = base_motion(lambda q: np.linalg.solve(K, q), W, r, fr, lam[:7], phi[:, :7], 0.03)
        every = base_motion(lambda q: np.linalg.solve(K, q), W, r, fr, lam, phi, 0.03)
        S = W[np.ix_(held, held)] - W[np.ix_(held, fr)] @ np.linalg.solve(W[np.ix_(fr, fr)], W[np.ix_(fr, held)])
        err[name + " masses"] = abs((every.effective_mass.sum() + r[held] @ S @ r[held]) / float(r @ W @ r) - 1)
        w = 0.3 * np.sqrt(lam[0])
        C = W[np.ix_(fr, fr)] @ phi @ np.diag(2 * 0.03 * np.sqrt(lam)) @ phi.T @ W[np.ix_(fr, fr)]
        want = np.linalg.solve(K + 1j * w * C - w ** 2 * W[np.ix_(fr, fr)], -(W @ r)[fr])
        err[name + " answer"] = rel(b.displacement[fr] @ b.coordinates(w / (2 * np.pi))[0][:, 0], want)
    print("DT10 share of the first mode", first, "before", old, err)
    assert max(err["shift masses"], err["rocking masses"]) <= 1e-11 and max(err["shift answer"], err["rocking answer"]) <= 2e-3
    assert np.abs(first).max() <= 0.004 and old[0] >= 5 * abs(first[0])


def _config(**kw: Any) -> dict[str, Any]:
    return {"domain": {"type": "box", "shape": [24, 12]}, "material": {"E0": 1.0, "nu": 0.3, "rho": 1.0},
            "physics": {"type": "free_body", "mass": "two_range", "added_mass": 40.0,
                        "added_mass_at": {"type": "box", "min": ["max", "min"], "max": ["max", "max"]}},
            "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["min", "mid"]}, "force": [1.0, 0.3]}]}],
            "chain": [{"type": "density_filter", "rmin": 1.5}], "interpolation": {"type": "two_range_simp"},
            "objective": "compliance", "constraints": [{"response": "volume", "upper": 0.5}], "optimizer": "mma",
            "run": {"max_iter": 12}, **kw}


def test_dt11_study_from_a_file() -> None:
    """A free plate with a payload at one end and a thrust at the other: derivatives of a compliance and of a stress
    constraint in the study, twelve steps, and the balance of the result; with a symmetry plane."""
    setup = build_setup(_config(constraints=[{"response": "volume", "upper": 0.5}, {"response": {"type": "stress", "sigma_lim": 1.0},
                                                                                     "upper": 1.0}]))
    s = setup.study
    rng = RNG(3)
    x, v, h = rng.uniform(0.4, 0.8, s.n_var), rng.normal(size=s.n_var), 1e-4
    ev = s.evaluate(x)
    p, q = s.evaluate(x + h * v, False), s.evaluate(x - h * v, False)
    e0 = float(ev.df0 @ v) / ((p.f0 - q.f0) / (2 * h)) - 1
    e1 = float(np.asarray(ev.dg)[-1] @ v) / ((p.g[-1] - q.g[-1]) / (2 * h)) - 1
    study = build_setup(_config()).study
    first = study.evaluate(study.default_start(), False).f0
    res = study.run(max_iter=12)
    ph = study.physics
    acc, spin = ph.last_acceleration
    half = build_setup(_config(supports=[{"type": "fixed", "where": {"type": "plane", "axis": "y", "at": "min"}, "dofs": "y"}])).study.physics
    print("DT11", e0, e1, "compliance", first, "to", res.objective, "acceleration", acc[:, 0], spin[:, 0],
          "motions of the half", half.R.shape[1])
    assert abs(e0) <= 1e-6 and abs(e1) <= 1e-5 and half.R.shape[1] == 1 and res.objective <= 0.8 * first


def test_dt12_refusals() -> None:
    d, m, rho, X = solid(2)
    with pytest.raises(ValueError, match="mass matrix of the order"):
        BodyMotion(np.eye(4), X)
    with pytest.raises(ValueError, match="differs between directions"):
        BodyMotion(np.diag(np.tile([1.0, 2.0], d.nn)), X).distribution                                     # noqa: B018
    with pytest.raises(ValueError, match="not defined"):
        BodyMotion(np.eye(9), np.array([[0.0, 0, 0], [1, 0, 0], [2, 0, 0]])).frame(np.zeros(9))
    with pytest.raises(ValueError, match="rotations of a shell"):
        BodyMotion(np.eye(24), np.eye(4, 3), 6).frame(np.zeros(24))
    with pytest.raises(ValueError, match="cannot hold the body"):
        determinate_supports(rigid_motions(np.array([[0.0, 0, 0], [1, 0, 0], [2, 0, 0]])))
    with pytest.raises(ValueError, match="hold the body in every direction"):
        FreeBodyElasticity(d, LinearMass(d), d.dofs(np.arange(3)))
    with pytest.raises(ValueError, match="must cover all"):
        base_motion(lambda b: b, np.eye(3), np.ones(4), np.arange(1, 4), np.ones(1), np.ones((3, 1)))
    with pytest.raises(ValueError, match="needs the physical density"):
        FreeBodyElasticity(d, LinearMass(d)).solve(torch.ones(d.ne), np.zeros(d.ndof))
    with pytest.raises(ConfigError, match="rigid motions free"):
        build_setup(_config(constraints=[{"response": "volume", "upper": 0.5}, {"response": "buckling", "upper": 1.0}]))
