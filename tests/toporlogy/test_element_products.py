"""Element products of the general mesh in two steps (docs/foundations/prereg/SE1_element_products.md, EP1-EP10)."""
from __future__ import annotations

import time
import tracemalloc
from typing import Any

import numpy as np
import pytest

from toporlogy.core.cohesive import CohesiveLaw
from toporlogy.core.constitutive import TimeStep
from toporlogy.core.finite_plasticity import FiniteJ2Hencky
from toporlogy.core.linear_elastic import isotropic_plane_strain
from toporlogy.core.viscoplastic import DruckerPrager, PhysicalJ2
from toporlogy.fem.mesh import kernels as kn
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.fem.mesh.interface import CohesiveProblem, InterfaceElements, split_mesh
from toporlogy.fem.mesh.mesh import Mesh, box, perturb, rectangle
from toporlogy.fem.mesh.phase_field import PhaseFieldProblem
from toporlogy.fem.mesh.quadrature import rule

K, G, SY = 160e9, 80e9, 400e6                               # synthetic metal [Pa]
FOUR = "eqki,eqkl,eqlj,eq->eij"


def _mesh(element: str) -> Mesh:
    if element in ("H8", "T4", "T10"):
        return perturb(box(3, 2, 2, 1.5, 1.0, 1.0, element=element), 0.05, seed=3)
    return perturb(rectangle(4, 3, 2.0, 1.5, element=element), 0.05, seed=3)


def _geometry(m: Mesh) -> tuple[np.ndarray, np.ndarray]:
    g = kn.geometry(m.ref, m.cell_points(), rule(m.ref.cell, kn.default_degree(m.ref, m.cell_points())))
    return kn.strain_matrix(g.dNdx), g.dV


def _rel(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.abs(a - b).max() / np.abs(b).max())


@pytest.mark.parametrize("element", ["Q4", "Q9", "T3", "T6", "H8", "T4", "T10"])
def test_ep1_two_steps_equal_the_four_operand_sum(element: str) -> None:
    B, w = _geometry(_mesh(element))
    ne, nq, k, _ = B.shape
    rng = np.random.default_rng(1)
    worst = 0.0
    for shape in ((k, k), (ne, k, k), (ne, nq, k, k)):
        for symmetric in (True, False):
            C = rng.standard_normal(shape)
            if symmetric:
                C = C + np.swapaxes(C, -1, -2)
            full = np.broadcast_to(C if len(shape) != 3 else C[:, None], (ne, nq, k, k))
            worst = max(worst, _rel(kn.btcb(B, C, w), np.einsum(FOUR, B, full, B, w)))
    print(f"EP1 {element}: {worst:.1e}")
    assert worst <= 1e-13


def test_ep2_a_tangent_that_is_not_symmetric_stays_so() -> None:
    B, w = _geometry(_mesh("H8"))
    C = np.random.default_rng(2).standard_normal((*B.shape[:2], 6, 6))
    old, new = np.einsum(FOUR, B, C, B, w), kn.btcb(B, C, w)
    skew = lambda A: 0.5 * (A - np.swapaxes(A, 1, 2))                       # noqa: E731
    size = float(np.abs(old).max())
    assert float(np.abs(skew(new) - skew(old)).max()) <= 1e-13 * size
    control = kn.btcb(B, 0.5 * (C + np.swapaxes(C, 2, 3)), w)
    print(f"EP2 skew part {np.abs(skew(old)).max() / size:.2f} of the matrix, control {_rel(control, old):.2f}")
    assert _rel(control, old) > 1e-3


def test_ep3_second_operator_and_loads() -> None:
    B, w = _geometry(_mesh("T10"))
    ne, nq, k, n = B.shape
    rng = np.random.default_rng(3)
    A, C, s = rng.standard_normal((ne, nq, 4, 7)), rng.standard_normal((ne, nq, 4, k)), rng.standard_normal((ne, nq, k))
    assert _rel(kn.btcb(B, C, w, left=A), np.einsum(FOUR, A, C, B, w)) <= 1e-13
    assert _rel(kn.bts(B, s, w), np.einsum("eqkj,eqk,eq->ej", B, s, w)) <= 1e-13


def test_ep4_blocks_do_not_change_a_bit(monkeypatch: pytest.MonkeyPatch) -> None:
    B, w = _geometry(_mesh("H8"))
    C = np.random.default_rng(4).standard_normal((*B.shape[:2], 6, 6))
    per_cell = B.shape[1] * 6 * B.shape[3] * 8
    out = []
    for cells in (1, 7, len(B)):
        monkeypatch.setattr(kn, "BLOCK_BYTES", cells * per_cell)
        assert len(kn.cell_blocks(len(B), per_cell)) == -(-len(B) // cells)
        out.append(kn.btcb(B, C, w))
    assert np.array_equal(out[0], out[1]) and np.array_equal(out[0], out[2])


def test_ep5_work_space_does_not_grow_with_the_mesh() -> None:
    B, w = _geometry(box(16, 16, 16))
    C = np.random.default_rng(5).standard_normal((*B.shape[:2], 6, 6))
    tracemalloc.start()
    Ke = kn.btcb(B, C, w)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    extra = peak - Ke.nbytes
    print(f"EP5 {len(B)} cells: result {Ke.nbytes / 2**20:.0f} MiB, work space {extra / 2**20:.2f} MiB (C B alone "
          f"{B.nbytes / 2**20:.0f} MiB)")
    assert extra <= 3 * 2 ** 20


def _internal_by_hand(p: HistoryProblem, u: np.ndarray, step: TimeStep) -> tuple[np.ndarray, np.ndarray]:
    """f_int and K from the formulas of the module notes, one point at a time, dense."""
    r = p._evaluate(u, step)
    pairs = [(0, 0), (1, 1), (0, 1)] if p.dim == 2 else [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    s, C = r.stress.reshape(p.ne, p.nq, p.k), r.tangent.reshape(p.ne, p.nq, p.k, p.k)
    f, Kg = np.zeros(p.ndof), np.zeros((p.ndof, p.ndof))
    for e in range(p.ne):
        d = p.cell_dofs[e]
        ue = u[d].reshape(-1, p.dim)
        fe, Ke = np.zeros(len(d)), np.zeros((len(d), len(d)))
        for q in range(p.nq):
            dN = p.geom.dNdx[e, q]
            F = np.eye(p.dim) + (ue.T @ dN if p.measure == "finite" else 0.0)
            B = np.zeros((p.k, len(d)))
            for v, (i, j) in enumerate(pairs):
                for a in range(len(dN)):
                    for c in range(p.dim):
                        B[v, a * p.dim + c] = F[c, i] * dN[a, j] + (F[c, j] * dN[a, i] if i != j else 0.0)
            S = np.zeros((p.dim, p.dim))
            for v, (i, j) in enumerate(pairs):
                S[i, j] = S[j, i] = s[e, q, v]
            geo = np.kron(dN @ S @ dN.T, np.eye(p.dim)) if p.measure == "finite" else 0.0
            fe += p.dV[e, q] * (B.T @ s[e, q])
            Ke += p.dV[e, q] * (B.T @ C[e, q] @ B + geo)
        f[d] += fe
        Kg[np.ix_(d, d)] += Ke
    return f, Kg


CONE = "Drucker-Prager, not associated, under pressure, H8"
CASES = {
    "J2 H8": (lambda: PhysicalJ2(K, G, SY, hardening=2e9), "H8", 6e-3),
    "J2 T10": (lambda: PhysicalJ2(K, G, SY, hardening=2e9), "T10", 6e-3),
    "J2 Q4": (lambda: PhysicalJ2(K, G, SY, hardening=2e9), "Q4", 6e-3),
    "Drucker-Prager, not associated, H8": (lambda: DruckerPrager(K, G, 0.3, SY, hardening=2e9, a_flow=0.05), "H8",
                                           6e-3),
    "finite J2 H8": (lambda: FiniteJ2Hencky(K, G, SY, hardening=2e9), "H8", 3e-2),
    "finite J2 T10": (lambda: FiniteJ2Hencky(K, G, SY, hardening=2e9), "T10", 3e-2),
    # post hoc: the first Drucker-Prager state lies on the apex, where the tangent is symmetric
    CONE: (lambda: DruckerPrager(K, G, 0.3, SY, hardening=2e9, a_flow=0.05), "H8", 6e-3),
}


def _state(name: str) -> tuple[HistoryProblem, np.ndarray, TimeStep]:
    make, element, size = CASES[name]
    m = _mesh(element)
    p = HistoryProblem(m, make())
    rng = np.random.default_rng(6)
    A = size * rng.standard_normal((m.dim, m.dim))
    if name == CONE:
        A -= np.eye(3) * (np.trace(A) + size) / 3.0                  # mean strain -size/3: compression, cone branch
    u = (m.points @ A.T + 0.02 * size * rng.standard_normal(m.points.shape)).reshape(-1)
    return p, u, TimeStep(0.0, 1.0)


@pytest.mark.parametrize("name", CASES)
def test_ep6_history_problem_against_its_formulas(name: str) -> None:
    p, u, step = _state(name)
    f, Kt = p.linearize(u, step)
    f0, K0 = _internal_by_hand(p, u, step)
    ef, ek = _rel(f, f0), _rel(Kt.toarray(), K0)
    print(f"EP6 {name}: force {ef:.1e}, tangent {ek:.1e}, skew part "
          f"{np.abs(K0 - K0.T).max() / np.abs(K0).max():.1e}")
    assert ef <= 1e-12 and ek <= 1e-12
    if name == CONE:
        assert np.abs(K0 - K0.T).max() > 1e-3 * np.abs(K0).max()


@pytest.mark.parametrize("name", CASES)
def test_ep7_tangent_is_the_derivative_of_the_force(name: str) -> None:
    p, u, step = _state(name)
    _, Kt = p.linearize(u, step)
    rng = np.random.default_rng(7)
    worst = 0.0
    for _ in range(3):
        v = rng.standard_normal(p.ndof)
        v *= np.abs(u).max() / np.abs(v).max()
        h = 1e-6
        fd = (p.linearize(u + h * v, step)[0] - p.linearize(u - h * v, step)[0]) / (2 * h)
        worst = max(worst, _rel(fd, Kt @ v))
    print(f"EP7 {name}: {worst:.1e}")
    assert worst <= 1e-6


def test_ep8_phase_field_blocks() -> None:
    p = PhaseFieldProblem(perturb(rectangle(4, 3, 2.0, 1.5), 0.05, seed=3), 210e9, 0.3, 2.7e3, 0.4)
    rng = np.random.default_rng(8)
    u, d = 1e-3 * rng.standard_normal(p.nu_dof), rng.uniform(0.0, 0.9, p.nd)
    f = p._fields(u, d, tangent=True)
    sp = f["sp"]
    Dv = p._voigt4(f["g"][:, None, None, None, None] * sp.D_plus + sp.D_minus).reshape(p.ne, p.nq, 3, 3)
    sv = p._voigt(f["g1"][:, None, None] * sp.sig_plus).reshape(p.ne, p.nq, 3)
    c = p.Gc / p.cd.c_w
    m = (f["g2"] * sp.psi_plus + c / p.ell * f["w2"]).reshape(p.ne, p.nq)
    src = (f["g1"] * sp.psi_plus + c / p.ell * f["w1"]).reshape(p.ne, p.nq)
    flux = (2.0 * c * p.ell * f["gd"]).reshape(p.ne, p.nq, 2)
    sig = p._voigt(f["g"][:, None, None] * sp.sig_plus + sp.sig_minus).reshape(p.ne, p.nq, 3)
    kuu = p.pat_uu.assemble(np.einsum(FOUR, p.B, Dv, p.B, p.dV))
    kud = p.pat_ud.assemble(np.einsum("eqki,eqk,qn,eq->ein", p.B, sv, p.N, p.dV))
    kdd = p.pat_dd.assemble(np.einsum("qn,qm,eq,eq->enm", p.N, p.N, m, p.dV)
                            + 2.0 * c * p.ell * np.einsum("eqnj,eqmj,eq->enm", p.G, p.G, p.dV))
    ru = np.bincount(p.udofs.ravel(), np.einsum("eqkj,eqk,eq->ej", p.B, sig, p.dV).ravel(), p.nu_dof)
    rd = np.bincount(p.ddofs.ravel(), (np.einsum("qn,eq,eq->en", p.N, src, p.dV)
                                       + np.einsum("eqnj,eqj,eq->en", p.G, flux, p.dV)).ravel(), p.nd)
    got = (*p.tangent(u, d), *p.residual(u, d))
    err = [_rel(a.toarray(), b.toarray()) for a, b in zip(got[:3], (kuu, kud, kdd), strict=True)]
    err += [_rel(a, b) for a, b in zip(got[3:], (ru, rd), strict=True)]
    print("EP8 phase field: K_uu, K_ud, K_dd, r_u, r_d", " ".join(f"{e:.1e}" for e in err))
    assert max(err) <= 1e-13


def test_ep8_cohesive_interface() -> None:
    m = rectangle(4, 4, 2.0, 2.0)
    s = split_mesh(m, axis=1, value=1.0)
    it = InterfaceElements(s.mesh, s.minus_faces, s.plus_faces, s.minus_centroids, s.plus_centroids)
    law = CohesiveLaw(1e14, 30e6, 60e6, 300.0, 800.0, 1.5)
    p = CohesiveProblem(s.mesh, isotropic_plane_strain(70e9, 0.3), it, law)
    u = 3e-6 * np.random.default_rng(9).standard_normal(p.ndof)
    f, Ki, upd = it.assemble(law, u, p.state)
    t = upd.traction.reshape(it.nf, it.nq, 3).copy()
    C = upd.tangent.reshape(it.nf, it.nq, 3, 3).copy()
    t[..., 2], C[..., 2, :], C[..., :, 2] = 0.0, 0.0, 0.0
    f0 = np.bincount(it.dofs.ravel(), np.einsum("fqrj,fqr,fq->fj", it.B, t, it.dA).ravel(), p.ndof)
    K0 = it.pattern.assemble(np.einsum("fqri,fqrs,fqsj,fq->fij", it.B, C, it.B, it.dA))
    print(f"EP8 interface: force {_rel(f, f0):.1e}, tangent {_rel(Ki.toarray(), K0.toarray()):.1e}")
    assert _rel(f, f0) <= 1e-13 and _rel(Ki.toarray(), K0.toarray()) <= 1e-13


def test_ep9_speed_against_the_four_operand_sum() -> None:
    B, w = _geometry(box(20, 10, 10))
    C = np.random.default_rng(10).standard_normal((*B.shape[:2], 6, 6))

    def best(f: Any, n: int) -> float:
        ts = []
        for _ in range(n):
            t = time.perf_counter()
            f()
            ts.append(time.perf_counter() - t)
        return min(ts)
    old, new = best(lambda: np.einsum(FOUR, B, C, B, w), 1), best(lambda: kn.btcb(B, C, w), 5)
    print(f"EP9 {len(B)} H8 cells: four operands {old:.3f} s, two steps {new:.4f} s, {old / new:.0f} times")
    assert old >= 5.0 * new


def test_ep10_refusals() -> None:
    B, w = _geometry(_mesh("Q4"))
    with pytest.raises(ValueError, match="C must be"):
        kn.btcb(B, np.eye(6), w)
    with pytest.raises(ValueError, match="do not belong together"):
        kn.btcb(B, np.eye(3), w[:-1])
    with pytest.raises(ValueError, match="do not belong together"):
        kn.btcb(B, np.eye(3), w, left=B[:-1])
    with pytest.raises(ValueError, match="do not belong together"):
        kn.bts(B, np.zeros((len(B), 1, 3)), w)
