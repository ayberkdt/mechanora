"""Derivative of one material update: stress and new state with respect to strain, old state and parameters (WP15-T2).

A gradient of anything that depends on the history needs more than the consistent tangent: how the new state follows
from the old one, and how both follow from the parameters. The laws of the library do not return that. Here a law is
written down a second time, as equations and not as an algorithm, in Mandel components, where the double contraction of
two tensors is a dot product:

    r(z1; e, z0, theta) = 0 ,        sigma = sigma(e, z0, z1, theta)

with strain e, old state z0, new state z1 and parameters theta. The update is not differentiated. Its converged result
is put in, and the implicit function theorem gives, for x = (e, z0, theta),

    dz1/dx = -(dr/dz1)^-1 dr/dx ,        dsigma/dx = (dsigma/dx) + (dsigma/dz1) dz1/dx .

The partial derivatives of r and sigma are taken by complex steps of 1e-30, that is, exactly to rounding. The second
writing checks the first: the equations must vanish at the result of the update, and the derivative with respect to the
strain must be the consistent tangent of the law.

A law can be differentiated in one of three ways (:func:`derivative_method`):

* ``"equations"``: the laws of :data:`EQUATIONS`;
* ``"tangent"``: laws without a state; their tangent is the whole derivative, parameters are not offered;
* ``"differences"``: everything else, only if asked for, by differences of fourth order of the law itself: about nine
  digits, no parameters, and wrong next to a switch between branches.

Anything else raises :class:`DerivativeUnavailable`. Nothing falls back to a wrong or approximate derivative by itself.

**States a law cannot have.** Most laws keep their plastic or creep strain free of volume. The derivative with respect
to such a field is meant for changes that keep it so; what a volume would do is not defined by the law, and the answer
of this module can differ from that of another correct derivative. In the damage law the largest strain and the damage
follow from each other; a change of one alone is not a change of a state of the law either.

**Switches.** At the yield surface the update has two one-sided derivatives. The branch that the update took is used.
``margin`` tells for every point how far the step was from the other branch, in units of the yield stress: negative for
elastic points (distance to the surface), positive for flowing ones (the overstress that was returned).
"""
from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from toporlogy.core import tensor as T
from toporlogy.core.constitutive import J2Plasticity, Kinematics, MaterialRequest, MaterialResponse, TimeStep
from toporlogy.core.creep import NortonBaileyCreep, NortonCreep
from toporlogy.core.creep_plasticity import CreepPlasticJ2
from toporlogy.core.cyclic_plasticity import Chaboche, Hill48
from toporlogy.core.damage import IsotropicDamage
from toporlogy.core.regions import MaterialRegions
from toporlogy.core.viscoelastic import GeneralizedMaxwell
from toporlogy.core.viscoelastic_aniso import AnisotropicMaxwell
from toporlogy.core.viscoplastic import DruckerPrager, Perzyna, PhysicalJ2

__all__ = ["EQUATIONS", "DerivativeUnavailable", "LawEquations", "RegionDerivative", "StateVector", "UpdateDerivative",
           "derivative_method", "derivative_parameters", "update_derivative"]

_H = 1e-30                                     # complex step: no difference is formed, so nothing cancels
_I = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
_S32, _S2 = math.sqrt(1.5), math.sqrt(2.0)
_VOIGT = {3: ([0, 1, 2, 3, 4, 5], np.array([1.0, 1.0, 1.0, _S2, _S2, _S2])), 2: ([0, 1, 5], np.array([1.0, 1.0, _S2]))}
_BLOCK = 4096                                  # points differentiated at once
_KEEP = 256 * 1024 ** 2                        # bytes of derivative kept between two products


class DerivativeUnavailable(NotImplementedError):
    """The law gives no derivative of its update in the way that was asked for."""


# ---------------------------------------------------------------------------------------------- states as vectors
class StateVector:
    """The state fields of a law in one vector per point. Symmetric tensors (…, 3, 3) become six Mandel components, so
    that dot products are double contractions; other fields are taken as they are."""

    def __init__(self, model: Any) -> None:
        self.fields: list[tuple[str, slice, tuple[int, ...], bool]] = []
        start = 0
        for name in model.state_fields:
            shape = np.asarray(model.initial_state(1)[name]).shape[1:]
            tensor = shape[-2:] == (3, 3)
            size = int(np.prod(shape, dtype=int)) // (9 if tensor else 1) * (6 if tensor else 1)
            self.fields.append((name, slice(start, start + size), shape, tensor))
            start += size
        self.size = start

    def __getitem__(self, name: str) -> slice:
        return next(s for f, s, _, _ in self.fields if f == name)

    def pack(self, state: Mapping[str, np.ndarray], n: int) -> np.ndarray:
        """(n, size); works for states and for their cotangents (the symmetric part of a tensor counts). Missing: 0."""
        out = np.zeros((n, self.size))
        for name, s, _shape, tensor in self.fields:
            if name in state and state[name] is not None:
                a = np.asarray(state[name], float)
                if tensor:
                    a = a.reshape(-1, 3, 3)
                    a = T.tensor_to_mandel(0.5 * (a + np.swapaxes(a, 1, 2)))
                out[:, s] = a.reshape(n, -1)
        return out

    def unpack(self, z: np.ndarray) -> dict[str, np.ndarray]:
        out = {}
        for name, s, shape, tensor in self.fields:
            a = z[:, s]
            out[name] = (T.mandel_to_tensor(a.reshape(-1, 6)) if tensor else a).reshape(len(z), *shape).copy()
        return out


# ---------------------------------------------------------------------------------------------- pieces of the equations
def _tr(v: np.ndarray) -> np.ndarray:
    return v[:, 0] + v[:, 1] + v[:, 2]


def _dev(v: np.ndarray) -> np.ndarray:
    return v - (_tr(v) / 3.0)[:, None] * _I


def _iso(e: np.ndarray, K: Any, G: Any) -> np.ndarray:
    return 2.0 * G * e + ((K - 2.0 * G / 3.0) * _tr(e))[:, None] * _I


def _norm(v: np.ndarray) -> np.ndarray:
    return np.sqrt(np.sum(v * v, axis=1))                      # analytic, unlike a norm with conjugates


class LawEquations:
    """Equations of one law (module notes). ``parameters``: attribute of the law for every name; ``branch`` 0 stands for
    "nothing evolves": there the equations are z1 = z0 unless the subclass says otherwise."""

    parameters: Mapping[str, str] = {}

    def __init__(self, model: Any) -> None:
        self.model, self.z = model, StateVector(model)
        self.names = tuple(k for k in self.parameters if self._value(k) is not None)
        self.theta = np.array([self._value(k) for k in self.names], float)

    def _value(self, name: str) -> float | None:
        v = getattr(self.model, self.parameters[name])
        return None if v is None or not np.isfinite(v) else float(v)

    def named(self, th: np.ndarray) -> dict[str, Any]:
        return dict(zip(self.names, th, strict=True))

    def branch(self, trial: Mapping[str, np.ndarray], committed: Mapping[str, np.ndarray],
               diagnostics: Mapping[str, np.ndarray]) -> np.ndarray:
        """Which equations hold at each point (n,), from what the update did."""
        raise NotImplementedError

    def residual(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, on: np.ndarray,
                 step: TimeStep | None) -> np.ndarray:
        """(n, nz), of the size of a strain."""
        raise NotImplementedError

    def stress(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray) -> np.ndarray:
        """Mandel stress (n, 6)."""
        raise NotImplementedError

    def margin(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, on: np.ndarray) -> np.ndarray | None:
        """Signed distance to the other branch in units of the yield stress (module notes); None: no switch."""
        return None


class _Flow(LawEquations):
    """Isotropic elasticity and a flow along (3/2) s/q: state = inelastic strain and its accumulated length."""

    strain, length = "plastic_strain", "alpha"

    def branch(self, trial: Mapping[str, np.ndarray], committed: Mapping[str, np.ndarray],
               diagnostics: Mapping[str, np.ndarray]) -> np.ndarray:
        return (np.asarray(trial[self.length]) > np.asarray(committed[self.length])).astype(int)

    def stress(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray) -> np.ndarray:
        return _iso(e - z1[:, self.z[self.strain]], th[0], th[1])

    def law(self, q: np.ndarray, p0: np.ndarray, p1: np.ndarray, th: dict[str, Any], step: TimeStep | None,
            at: np.ndarray) -> np.ndarray:
        """The scalar equation of the flowing points ``at``."""
        raise NotImplementedError

    def residual(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, on: np.ndarray,
                 step: TimeStep | None) -> np.ndarray:
        r = (z1 - z0).astype(np.result_type(e, z0, z1, th))
        a = np.flatnonzero(on)
        if len(a):
            s = _dev(self.stress(e[a], z0[a], z1[a], th))
            q, (i, j) = _S32 * _norm(s), (self.z[self.strain], self.z[self.length].start)
            p0, p1 = z0[a, j], z1[a, j]
            r[a, i] = z1[a, i] - z0[a, i] - (1.5 * (p1 - p0) / q)[:, None] * s
            r[a, j] = self.law(q, p0, p1, self.named(th), step, a)
        return r

    def margin(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, on: np.ndarray) -> np.ndarray | None:
        th = self.named(self.theta)
        if "yield_stress" not in th:
            return None
        j = self.z[self.length].start
        q = _S32 * _norm(_dev(self.stress(e, z0, z1, self.theta)))
        free = (q - self.kappa(z0[:, j], th)) / th["yield_stress"]
        return np.where(on > 0, 3.0 * th["G"] * (z1[:, j] - z0[:, j]) / th["yield_stress"], np.minimum(free, 0.0))

    @staticmethod
    def kappa(p: np.ndarray, th: Mapping[str, Any]) -> np.ndarray:
        k = th["yield_stress"] + th.get("hardening", 0.0) * p
        if "saturation_stress" in th:
            k = k - (th["saturation_stress"] - th["yield_stress"]) * np.expm1(-th["saturation_rate"] * p)
        return np.asarray(k)


class _PhysicalJ2(_Flow):
    parameters = {"K": "K", "G": "G", "yield_stress": "sy", "hardening": "H", "saturation_stress": "s_inf",
                  "saturation_rate": "delta"}

    def __init__(self, model: Any) -> None:
        super().__init__(model)
        if model.s_inf is None:
            self.names, self.theta = self.names[:4], self.theta[:4]

    def law(self, q: np.ndarray, p0: np.ndarray, p1: np.ndarray, th: dict[str, Any], step: TimeStep | None,
            at: np.ndarray) -> np.ndarray:
        return np.asarray((q - self.kappa(p1, th)) / (3.0 * self.theta[1]))


class _UnitJ2(_PhysicalJ2):
    """The unit-modulus law of :mod:`toporlogy.core.constitutive`: the same equations with E = 1."""

    parameters = {**_PhysicalJ2.parameters, "G": "mu"}


class _Perzyna(_Flow):
    parameters = {"K": "K", "G": "G", "yield_stress": "sy", "hardening": "H", "tau0": "tau0", "sigma_ref": "sigma_ref",
                  "m": "m"}

    def law(self, q: np.ndarray, p0: np.ndarray, p1: np.ndarray, th: dict[str, Any], step: TimeStep | None,
            at: np.ndarray) -> np.ndarray:
        assert step is not None                                # overstress of the rate: keeps its digits for slow flow
        over = th["sigma_ref"] * ((p1 - p0) * th["tau0"] / step.dt) ** (1.0 / th["m"])
        return np.asarray((q - self.kappa(p1, th) - over) / (3.0 * self.theta[1]))


class _Creep(_Flow):
    strain, length = "creep_strain", "p_cr"
    parameters = {"K": "K", "G": "G", "A": "A", "sigma_ref": "sigma_ref", "n": "n"}

    def _factor(self, step: TimeStep, at: np.ndarray) -> Any:
        f = self.model.arrhenius
        if f is None:
            return 1.0
        v = np.asarray(f.step_average(step.temperature_prev, step.temperature), float)
        return v if v.ndim == 0 else v[at]

    def law(self, q: np.ndarray, p0: np.ndarray, p1: np.ndarray, th: dict[str, Any], step: TimeStep | None,
            at: np.ndarray) -> np.ndarray:
        assert step is not None
        return np.asarray(p1 - p0 - step.dt * self._factor(step, at) * th["A"] * (q / th["sigma_ref"]) ** th["n"])


class _NortonBailey(_Flow):
    """The clock ``t_load`` does not depend on anything else; the derivative with respect to it is not offered (0)."""

    strain, length = "creep_strain", "p_cr"
    parameters = {"K": "K", "G": "G", "B": "B", "sigma_ref": "sigma_ref", "n": "n"}

    def residual(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, on: np.ndarray,
                 step: TimeStep | None) -> np.ndarray:
        assert step is not None
        self._clock = z0[:, self.z["t_load"].start].real
        r = super().residual(e, z0, z1, th, on, step)
        r[:, self.z["t_load"].start] -= step.dt
        return r

    def law(self, q: np.ndarray, p0: np.ndarray, p1: np.ndarray, th: dict[str, Any], step: TimeStep | None,
            at: np.ndarray) -> np.ndarray:
        assert step is not None
        m, dt, c = self.model.m, step.dt / self.model.t_ref, th["B"] * (q / th["sigma_ref"]) ** th["n"]
        if self.model.hardening == "time":
            t = self._clock[at] / self.model.t_ref
            return np.asarray(p1 - p0 - c * ((t + dt) ** m - t ** m))
        return np.asarray(p1 - (p0 ** (1.0 / m) + dt * c ** (1.0 / m)) ** m)


class _CreepPlastic(LawEquations):
    """Creep and plastic flow along one direction; branch 1: creep, 2: both."""

    parameters = {"K": "K", "G": "G", "A": "A", "sigma_ref": "sigma_ref", "n": "n", "yield_stress": "sy",
                  "hardening": "H"}

    def branch(self, trial: Mapping[str, np.ndarray], committed: Mapping[str, np.ndarray],
               diagnostics: Mapping[str, np.ndarray]) -> np.ndarray:
        moved = np.asarray(trial["p_cr"]) > np.asarray(committed["p_cr"])
        return np.where(np.asarray(trial["alpha"]) > np.asarray(committed["alpha"]), 2, moved.astype(int))

    def stress(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray) -> np.ndarray:
        return _iso(e - z1[:, self.z["creep_strain"]] - z1[:, self.z["plastic_strain"]], th[0], th[1])

    def residual(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, on: np.ndarray,
                 step: TimeStep | None) -> np.ndarray:
        assert step is not None
        r = (z1 - z0).astype(np.result_type(e, z0, z1, th))
        a, t = np.flatnonzero(on), self.named(th)
        if len(a):
            s = _dev(self.stress(e[a], z0[a], z1[a], th))
            q = _S32 * _norm(s)
            for strain, length in (("creep_strain", "p_cr"), ("plastic_strain", "alpha")):
                i, j = self.z[strain], self.z[length].start
                r[a, i] = z1[a, i] - z0[a, i] - (1.5 * (z1[a, j] - z0[a, j]) / q)[:, None] * s
            j = self.z["p_cr"].start
            f = _Creep._factor(self, step, a)                                              # type: ignore[arg-type]
            r[a, j] = z1[a, j] - z0[a, j] - step.dt * f * t["A"] * (q / t["sigma_ref"]) ** t["n"]
            b, j = on[a] == 2, self.z["alpha"].start
            r[a[b], j] = (q[b] - t.get("yield_stress", 0.0) - t["hardening"] * z1[a[b], j]) / (3.0 * self.theta[1])
        return r

    def margin(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, on: np.ndarray) -> np.ndarray | None:
        t = self.named(self.theta)
        if "yield_stress" not in t:
            return None
        j = self.z["alpha"].start
        q = _S32 * _norm(_dev(self.stress(e, z0, z1, self.theta)))
        free = (q - t["yield_stress"] - t["hardening"] * z0[:, j]) / t["yield_stress"]
        return np.where(on == 2, 3.0 * t["G"] * (z1[:, j] - z0[:, j]) / t["yield_stress"], np.minimum(free, 0.0))


class _DruckerPrager(LawEquations):
    """Branch 1: cone, 2: apex (no deviator, plastic volume from the flow rule)."""

    parameters = {"K": "K", "G": "G", "a": "a", "b0": "b0", "hardening": "h", "a_flow": "a_g"}

    def branch(self, trial: Mapping[str, np.ndarray], committed: Mapping[str, np.ndarray],
               diagnostics: Mapping[str, np.ndarray]) -> np.ndarray:
        on = (np.asarray(diagnostics["plastic"]) > 0).astype(int)
        return np.where(np.asarray(diagnostics["apex"]) > 0, 2, on)

    def stress(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray) -> np.ndarray:
        return _iso(e - z1[:, self.z["plastic_strain"]], th[0], th[1])

    def residual(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, on: np.ndarray,
                 step: TimeStep | None) -> np.ndarray:
        r = (z1 - z0).astype(np.result_type(e, z0, z1, th))
        t, i, j = self.named(th), self.z["plastic_strain"], self.z["kappa"].start
        for kind in (1, 2):
            a = np.flatnonzero(on == kind)
            if not len(a):
                continue
            sig, dl, de = self.stress(e[a], z0[a], z1[a], th), z1[a, j] - z0[a, j], z1[a, i] - z0[a, i]
            strength = -_tr(sig) / 3.0 * t["a"] + t["b0"] + t["hardening"] * z1[a, j]
            if kind == 1:
                s = _dev(sig)
                q = _S32 * _norm(s)
                r[a, i] = de - (1.5 * dl / q)[:, None] * s - (t["a_flow"] * dl / 3.0)[:, None] * _I
                r[a, j] = (q - strength) / (3.0 * self.theta[1])
            else:
                r[a, i] = -_dev(e[a] - z1[a, i]) + ((_tr(de) - t["a_flow"] * dl) / 3.0)[:, None] * _I
                r[a, j] = -strength / (3.0 * self.theta[1])
        return r

    def margin(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, on: np.ndarray) -> np.ndarray | None:
        t, j = self.named(self.theta), self.z["kappa"].start
        sig = self.stress(e, z0, z1, self.theta)
        f = _S32 * _norm(_dev(sig)) + t["a"] * _tr(sig) / 3.0 - t["b0"] - t["hardening"] * z0[:, j]
        return np.where(on > 0, 3.0 * t["G"] * (z1[:, j] - z0[:, j]) / t["b0"], np.minimum(f / t["b0"], 0.0))


class _Chaboche(LawEquations):
    def __init__(self, model: Any) -> None:
        super().__init__(model)
        m = model.m
        self.m = m
        self.names = ("K", "G", "yield_stress", "Q", "b", *(f"C_{i + 1}" for i in range(m)),
                      *(f"gamma_{i + 1}" for i in range(m)))
        self.theta = np.array([model.K, model.G, model.sy, model.Q, model.b, *model.C, *model.gamma])

    def branch(self, trial: Mapping[str, np.ndarray], committed: Mapping[str, np.ndarray],
               diagnostics: Mapping[str, np.ndarray]) -> np.ndarray:
        return (np.asarray(trial["alpha"]) > np.asarray(committed["alpha"])).astype(int)

    def stress(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray) -> np.ndarray:
        return _iso(e - z1[:, :6], th[0], th[1])

    def _over(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, X: np.ndarray
              ) -> tuple[np.ndarray, np.ndarray]:
        xi = _dev(self.stress(e, z0, z1, th)) - X.reshape(len(e), self.m, 6).sum(axis=1)
        return xi, _S32 * _norm(xi)

    def residual(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, on: np.ndarray,
                 step: TimeStep | None) -> np.ndarray:
        r = (z1 - z0).astype(np.result_type(e, z0, z1, th))
        r[:, 7:] = r[:, 7:] / (2.0 * self.theta[1])
        a = np.flatnonzero(on)
        if len(a):
            y0, y1, m = z0[a], z1[a], self.m
            xi, q = self._over(e[a], y0, y1, th, y1[:, 7:])
            dp, de = y1[:, 6] - y0[:, 6], y1[:, :6] - y0[:, :6]
            r[a, :6] = de - (1.5 * dp / q)[:, None] * xi
            r[a, 6] = (q - th[2] + th[3] * np.expm1(-th[4] * y1[:, 6])) / (3.0 * self.theta[1])
            X0, X1 = y0[:, 7:].reshape(-1, m, 6), y1[:, 7:].reshape(-1, m, 6)
            C, g = th[5:5 + m], th[5 + m:]
            rx = X1 - X0 - (2.0 / 3.0) * C[None, :, None] * de[:, None] + g[None, :, None] * X1 * dp[:, None, None]
            r[a, 7:] = rx.reshape(len(a), -1) / (2.0 * self.theta[1])
        return r

    def margin(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, on: np.ndarray) -> np.ndarray | None:
        th = self.theta
        q = self._over(e, z0, z1, th, z0[:, 7:])[1]
        free = (q - th[2] + th[3] * np.expm1(-th[4] * z0[:, 6])) / th[2]
        return np.where(on > 0, 3.0 * th[1] * (z1[:, 6] - z0[:, 6]) / th[2], np.minimum(free, 0.0))


class _Hill48(_Flow):
    """Parameters without the coefficients of the quadratic form and without the material axes."""

    parameters = _PhysicalJ2.parameters

    def __init__(self, model: Any) -> None:
        super().__init__(model)
        if model.s_inf is None:
            self.names, self.theta = self.names[:4], self.theta[:4]
        axes = T.mandel_to_tensor(np.eye(6))
        Q = T.tensor_to_mandel(model.R.T[None] @ axes @ model.R[None]).T                  # global → material axes
        self.M = Q.T @ model.M @ Q

    def residual(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, on: np.ndarray,
                 step: TimeStep | None) -> np.ndarray:
        r = (z1 - z0).astype(np.result_type(e, z0, z1, th))
        a = np.flatnonzero(on)
        if len(a):
            sig = self.stress(e[a], z0[a], z1[a], th)
            Ms = sig @ self.M
            q = np.sqrt(np.sum(sig * Ms, axis=1))
            r[a, :6] = z1[a, :6] - z0[a, :6] - ((z1[a, 6] - z0[a, 6]) / q)[:, None] * Ms
            r[a, 6] = (q - self.kappa(z1[a, 6], self.named(th))) / (3.0 * self.theta[1])
        return r

    def margin(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, on: np.ndarray) -> np.ndarray | None:
        th = self.named(self.theta)
        sig = self.stress(e, z0, z1, self.theta)
        free = np.sqrt(np.maximum(np.sum(sig * (sig @ self.M), axis=1), 0.0)) - self.kappa(z0[:, 6], th)
        return np.where(on > 0, 3.0 * th["G"] * (z1[:, 6] - z0[:, 6]), np.minimum(free, 0.0)) / th["yield_stress"]


class _Maxwell(LawEquations):
    """Linear viscoelasticity: explicit recurrences, one branch."""

    def __init__(self, model: Any) -> None:
        super().__init__(model)
        s, b = model.shear, model.bulk
        self.k, self.b = len(s.taus), len(b.taus)
        self.names = ("shear_inf", "bulk_inf", *(f"shear_{i + 1}" for i in range(self.k)),
                      *(f"shear_tau_{i + 1}" for i in range(self.k)), *(f"bulk_{i + 1}" for i in range(self.b)),
                      *(f"bulk_tau_{i + 1}" for i in range(self.b)))
        self.theta = np.array([s.inf, b.inf, *s.amplitudes, *s.taus, *b.amplitudes, *b.taus], float)
        self.scale = 2.0 * float(s.inf + np.sum(s.amplitudes))

    def branch(self, trial: Mapping[str, np.ndarray], committed: Mapping[str, np.ndarray],
               diagnostics: Mapping[str, np.ndarray]) -> np.ndarray:
        return np.ones(len(trial["strain_prev"]), int)

    def _split(self, th: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        k, b = self.k, self.b
        return th[2:2 + k], th[2 + k:2 + 2 * k], th[2 + 2 * k:2 + 2 * k + b], th[2 + 2 * k + b:]

    def stress(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray) -> np.ndarray:
        n, S, P = len(e), self.z["s"], self.z["p"]
        return np.asarray(2.0 * th[0] * _dev(e) + z1[:, S].reshape(n, self.k, 6).sum(axis=1)
                          + (th[1] * _tr(e) + z1[:, P].sum(axis=1))[:, None] * _I)

    def residual(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, on: np.ndarray,
                 step: TimeStep | None) -> np.ndarray:
        n, S, P = len(e), self.z["s"], self.z["p"]
        dxi = self.model._dxi(step, n)
        Gi, ts, Kj, tk = self._split(th)
        r = np.zeros(z1.shape, np.result_type(e, z0, z1, th))
        r[:, :6] = z1[:, :6] - e
        d = e - z0[:, :6]
        a, c = dxi[:, None] / ts[None], dxi[:, None] / tk[None]

        def phi(x: np.ndarray) -> np.ndarray:                                   # (1 − exp(−x))/x, 1 for no time
            return np.where(x == 0.0, 1.0, -np.expm1(-x) / np.where(x == 0.0, 1.0, x))
        s0, s1 = z0[:, S].reshape(n, self.k, 6), z1[:, S].reshape(n, self.k, 6)
        rs = s1 - np.exp(-a)[..., None] * s0 - (2.0 * Gi[None] * phi(a))[..., None] * _dev(d)[:, None]
        r[:, S] = rs.reshape(n, -1) / self.scale
        r[:, P] = (z1[:, P] - np.exp(-c) * z0[:, P] - Kj[None] * phi(c) * _tr(d)[:, None]) / self.scale
        return r


class _AnisotropicMaxwell(LawEquations):
    """As :class:`_Maxwell` with full tensors; parameters are not offered."""

    def branch(self, trial: Mapping[str, np.ndarray], committed: Mapping[str, np.ndarray],
               diagnostics: Mapping[str, np.ndarray]) -> np.ndarray:
        return np.ones(len(trial["strain_prev"]), int)

    def stress(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray) -> np.ndarray:
        return np.asarray(e @ self.model._M_inf.T + z1[:, 6:].reshape(len(e), -1, 6).sum(axis=1))

    def residual(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, on: np.ndarray,
                 step: TimeStep | None) -> np.ndarray:
        assert step is not None
        M, n = self.model, len(e)
        a = step.dt / M.taus
        phi = np.where(a == 0.0, 1.0, -np.expm1(-a) / np.where(a == 0.0, 1.0, a))
        r = np.zeros(z1.shape, np.result_type(e, z0, z1, th))
        r[:, :6] = z1[:, :6] - e
        s0, s1 = z0[:, 6:].reshape(n, -1, 6), z1[:, 6:].reshape(n, -1, 6)
        rs = s1 - np.exp(-a)[None, :, None] * s0 - phi[None, :, None] * np.einsum("bij,nj->nbi", M._Mb, e - z0[:, :6])
        r[:, 6:] = rs.reshape(n, -1) / float(np.abs(M._M_inf).max() + np.abs(M._Mb).sum(axis=0).max())
        return r


class _Damage(LawEquations):
    """Branch 1: the largest strain grows, 2: the damage grows with it, 3: it has reached its bound."""

    parameters = {"K": "K", "G": "G", "tensile_strength": "s0", "fracture_energy": "Gf"}

    def __init__(self, model: Any) -> None:
        if model.s0.ndim or model.h.ndim:
            raise DerivativeUnavailable("isotropic_damage with a strength or a band width per point: the derivative is "
                                        "written for one value of each")
        super().__init__(model)

    def branch(self, trial: Mapping[str, np.ndarray], committed: Mapping[str, np.ndarray],
               diagnostics: Mapping[str, np.ndarray]) -> np.ndarray:
        k = np.asarray(trial["kappa"]) > np.asarray(committed["kappa"])
        d = np.asarray(trial["damage"]) > np.asarray(committed["damage"])
        return np.where(np.asarray(diagnostics["loading"]) > 0, 2, np.where(d, 3, k.astype(int)))

    @staticmethod
    def _tension(e: np.ndarray) -> np.ndarray:
        """√(Σ⟨e_i⟩²) of the principal strains; the first order of the imaginary part goes through its gradient."""
        lam, V = np.linalg.eigh(T.mandel_to_tensor(e.real))
        lp = np.maximum(lam, 0.0)
        v = np.sqrt(np.sum(lp ** 2, axis=1))
        if not np.iscomplexobj(e):
            return v
        g = T.tensor_to_mandel(np.einsum("nia,na,nja->nij", V, lp, V)) / np.where(v > 0.0, v, 1.0)[:, None]
        return np.asarray(v + 1j * np.sum(g * e.imag, axis=1))

    def stress(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray) -> np.ndarray:
        return (1.0 - z1[:, 1])[:, None] * _iso(e, th[0], th[1])

    def residual(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray, on: np.ndarray,
                 step: TimeStep | None) -> np.ndarray:
        r = (z1 - z0).astype(np.result_type(e, z0, z1, th))
        a, t = np.flatnonzero(on), self.named(th)
        if len(a):
            r[a, 0] = z1[a, 0] - self._tension(e[a])
        a = np.flatnonzero(on == 2)
        if len(a):
            K, G, s0 = t["K"], t["G"], t["tensile_strength"]
            first = s0 * (3.0 * K + G) / (9.0 * K * G)
            last = 2.0 * t["fracture_energy"] / (float(self.model.h) * s0)
            r[a, 1] = z1[a, 1] - 1.0 + first / (last - first) * (last / z1[a, 0] - 1.0)
        a = np.flatnonzero(on == 3)
        r[a, 1] = z1[a, 1] - (1.0 - self.model.k)
        return r

    def margin(self, e: np.ndarray, z0: np.ndarray, z1: np.ndarray, on: np.ndarray) -> np.ndarray | None:
        first = float(self.model.eps0)
        return (self._tension(e) - np.maximum(z0[:, 0], first)) / first


EQUATIONS: dict[type, Callable[[Any], LawEquations]] = {
    PhysicalJ2: _PhysicalJ2, Perzyna: _Perzyna, DruckerPrager: _DruckerPrager, Chaboche: _Chaboche, Hill48: _Hill48,
    NortonCreep: _Creep, NortonBaileyCreep: _NortonBailey, CreepPlasticJ2: _CreepPlastic, GeneralizedMaxwell: _Maxwell,
    AnisotropicMaxwell: _AnisotropicMaxwell, IsotropicDamage: _Damage, J2Plasticity: _UnitJ2}


# ---------------------------------------------------------------------------------------------- the derivative
def derivative_method(model: Any) -> str:
    """How the update of ``model`` can be differentiated: equations | tangent | differences (module notes). For a body
    with several laws the least exact of theirs."""
    if type(model) is MaterialRegions:
        found = {derivative_method(m) for m in model.laws}
        return next(k for k in ("differences", "equations", "tangent") if k in found)
    if type(model) in EQUATIONS:
        return "equations"
    return "tangent" if not tuple(model.state_fields) else "differences"


def derivative_parameters(model: Any) -> dict[str, float]:
    """Names and values of the parameters with a derivative; empty where none is offered. The parameters of the k-th law
    of a body with several are called ``k.name``."""
    if type(model) is MaterialRegions:
        return {f"{k}.{n}": v for k, m in enumerate(model.laws) for n, v in derivative_parameters(m).items()}
    if derivative_method(model) != "equations":
        return {}
    q = EQUATIONS[type(model)](model)
    return dict(zip(q.names, map(float, q.theta), strict=True))


@dataclass(frozen=True)
class _Point:
    """What the update did: strain (n, 6), old and new state (n, nz), branches, time step."""

    e: np.ndarray
    z0: np.ndarray
    z1: np.ndarray
    on: np.ndarray
    step: TimeStep | None


def _strain(kin: Kinematics) -> np.ndarray:
    H = 0.5 * (kin.grad + np.swapaxes(kin.grad, 1, 2))
    if kin.dim == 2:
        full = np.zeros((kin.n, 3, 3))
        full[:, :2, :2] = H
        H = full
    return T.tensor_to_mandel(H)


class UpdateDerivative:
    """Derivative of one update at the points of a call (module notes). Vectors are in the conventions of the contract:
    ``stress`` Voigt with the physical shear, ``strain`` Voigt with the engineering shear, ``state`` a mapping of the
    state fields, ``parameters`` in the order of :attr:`names`."""

    def __init__(self, model: Any, dim: int, state: StateVector, names: tuple[str, ...],
                 blocks: Callable[[slice], np.ndarray], n: int, margin: np.ndarray | None) -> None:
        self.model, self.state, self.names, self.n, self.margin = model, state, names, n, margin
        self._at, self._w = _VOIGT[dim]
        self._blocks = blocks
        width = 8 * (6 + state.size + len(names))
        self._rows = next((m for m in (6 + state.size, 6) if n * m * width <= _KEEP), 0)    # kept: all rows | stress
        self._cache: dict[int, np.ndarray] = {}

    def _parts(self, rows: int = 0) -> Any:
        """Blocks of the matrix, computed once if they can be kept; ``rows``: how many of its rows are needed."""
        for i in range(0, self.n, _BLOCK):
            s = slice(i, min(i + _BLOCK, self.n))
            D = self._cache.get(i)
            if D is None or (rows or 6 + self.state.size) > D.shape[1]:
                D = self._blocks(s)
                if self._rows:
                    self._cache[i] = D[:, :self._rows] if self._rows == D.shape[1] else D[:, :self._rows].copy()
            yield s, D[:, :rows] if rows else D

    def matrix(self) -> np.ndarray:
        """(n, 6 + nz, 6 + nz + n_parameters): Mandel stress and state by Mandel strain, state and parameters."""
        return np.concatenate([D for _, D in self._parts()])

    def vjp(self, stress_bar: np.ndarray | None = None, state_bar: Mapping[str, np.ndarray] | np.ndarray | None = None
            ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Cotangents of stress (n, k) and new state → cotangents of strain (n, k), old state (n, nz; as a vector, see
        :meth:`StateVector.unpack`) and parameters, summed over the points. A weight goes into the arguments."""
        nz, n = self.state.size, self.n
        out = np.zeros((n, 6 + nz))
        if stress_bar is not None:
            out[:, self._at] = np.asarray(stress_bar, float) / self._w
        if state_bar is not None:
            out[:, 6:] = self.state.pack(state_bar, n) if isinstance(state_bar, Mapping) else state_bar
        back, par = np.zeros((n, 6 + nz)), np.zeros(len(self.names))
        rows = 6 if state_bar is None else 6 + nz                             # a second product often has stresses only
        for s, D in self._parts(rows):
            v = np.einsum("nij,ni->nj", D, out[s, :rows])
            back[s] = v[:, :6 + nz]
            par += v[:, 6 + nz:].sum(axis=0)
        return back[:, self._at] / self._w, back[:, 6:], par

    def jvp(self, strain: np.ndarray | None = None, state: Mapping[str, np.ndarray] | None = None,
            parameters: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
        """Changes of strain (n, k), old state and parameters → changes of stress (n, k) and new state (n, nz)."""
        nz, n = self.state.size, self.n
        x = np.zeros((n, 6 + nz + len(self.names)))
        if strain is not None:
            x[:, self._at] = np.asarray(strain, float) / self._w
        if state is not None:
            x[:, 6:6 + nz] = self.state.pack(state, n)
        if parameters is not None:
            x[:, 6 + nz:] = np.asarray(parameters, float)[None]
        y = np.concatenate([np.einsum("nij,nj->ni", D, x[s]) for s, D in self._parts()])
        return y[:, self._at] / self._w, y[:, 6:]


class RegionDerivative:
    """:class:`UpdateDerivative` of a body with several laws, put together from those of its regions."""

    def __init__(self, model: MaterialRegions, parts: list[UpdateDerivative | None]) -> None:
        self.model, self.state, self.n = model, StateVector(model), len(model.index)
        self._parts = [(i, d, np.concatenate([np.arange(self.state.size)[self.state[f]] for f in m.state_fields])
                        if tuple(m.state_fields) else np.zeros(0, int))
                       for i, d, m in zip(model.points, parts, model.laws, strict=True) if d is not None]
        self._names = [tuple(derivative_parameters(m)) for m in model.laws]
        self.names = tuple(f"{k}.{n}" for k, names in enumerate(self._names) for n in names)
        first = np.cumsum([0, *map(len, self._names)])
        self._own = [slice(int(first[k]), int(first[k + 1])) for k, d in enumerate(parts) if d is not None]
        self.margin: np.ndarray | None = np.full(self.n, np.nan)
        for i, d, _ in self._parts:
            if d.margin is not None:
                self.margin[i] = d.margin

    def vjp(self, stress_bar: np.ndarray | None = None, state_bar: Mapping[str, np.ndarray] | np.ndarray | None = None
            ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        z = self.state.pack(state_bar, self.n) if isinstance(state_bar, Mapping) else state_bar
        back = np.zeros((self.n, self.state.size)) if z is None else np.array(z)             # fields without a law stay
        par, strain = np.zeros(len(self.names)), np.zeros((self.n, len(self._parts[0][1]._at)))
        for (i, d, c), own in zip(self._parts, self._own, strict=True):
            e, b, p = d.vjp(None if stress_bar is None else np.asarray(stress_bar)[i],
                            None if z is None else z[np.ix_(i, c)])
            strain[i], back[np.ix_(i, c)], par[own] = e, b, p
        return strain, back, par

    def jvp(self, strain: np.ndarray | None = None, state: Mapping[str, np.ndarray] | None = None,
            parameters: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
        z = np.zeros((self.n, self.state.size)) if state is None else self.state.pack(state, self.n)
        out, stress = z.copy(), np.zeros((self.n, len(self._parts[0][1]._at)))
        for (i, d, c), own in zip(self._parts, self._own, strict=True):
            s, b = d.jvp(None if strain is None else np.asarray(strain)[i], d.state.unpack(z[np.ix_(i, c)]),
                         None if parameters is None else np.asarray(parameters)[own])
            stress[i], out[np.ix_(i, c)] = s, b
        return stress, out


def _complex(fun: Callable[..., np.ndarray], args: list[np.ndarray], which: int, columns: int) -> np.ndarray:
    """∂fun/∂args[which] over the last axis, by complex steps: (…, columns)."""
    out = []
    for j in range(columns):
        a = list(args)
        a[which] = args[which].astype(complex)
        a[which][..., j] += 1j * _H
        out.append(fun(*a).imag / _H)
    return np.stack(out, axis=-1)


def _by_equations(q: LawEquations, p: _Point, s: slice) -> np.ndarray:
    args = [p.e[s], p.z0[s], p.z1[s], q.theta]
    on, nz, k, n = p.on[s], q.z.size, len(q.theta), len(args[0])

    def r(e: np.ndarray, z0: np.ndarray, z1: np.ndarray, th: np.ndarray) -> np.ndarray:
        return q.residual(e, z0, z1, th, on, p.step)

    S1, sizes = _complex(q.stress, args, 2, nz), ((0, 6), (1, nz), (3, k))
    S = np.concatenate([_complex(q.stress, args, i, m) if m else np.zeros((n, 6, 0)) for i, m in sizes], axis=2)
    Z = np.zeros((n, nz, 6 + nz + k))
    Z[:, np.arange(nz), 6 + np.arange(nz)] = 1.0                                     # nothing evolves: z1 follows z0
    a = np.flatnonzero(on)
    if len(a):
        args, on = [args[0][a], args[1][a], args[2][a], q.theta], on[a]
        R1 = _complex(r, args, 2, nz)                                                    # by the new state
        R = np.concatenate([_complex(r, args, i, m) if m else np.zeros((len(a), nz, 0)) for i, m in sizes], axis=2)
        col = np.abs(R1).max(axis=1)
        A = R1 / col[:, None, :]                                                         # stresses and strains mixed
        row = np.abs(A).max(axis=2)
        Z[a] = -np.linalg.solve(A / row[:, :, None], R / row[:, :, None]) / col[:, :, None]
    return np.concatenate([S + S1 @ Z, Z], axis=1)


def _by_differences(model: Any, p: _Point, z: StateVector, s: slice, step: float) -> np.ndarray:
    n = len(p.e[s])
    request = MaterialRequest(tangent=False, step=p.step)
    base = np.concatenate([p.e[s], p.z0[s]], axis=1)
    size = np.concatenate([np.full(6, max(float(np.abs(p.e).max()), 1e-6)),
                           np.maximum(np.abs(p.z1).max(axis=0), 1e-3 * np.abs(p.z1).max(initial=0.0))])

    def f(x: np.ndarray) -> np.ndarray:
        old = z.unpack(x[:, 6:])
        kin = Kinematics(T.mandel_to_tensor(x[:, :6]), "small")
        u = model.evaluate(kin, None, old, request)
        return np.concatenate([u.stress * _VOIGT[3][1], z.pack(u.trial_state, n)], axis=1)
    cols = []
    for j in range(base.shape[1]):
        h = step * float(size[j])
        if h == 0.0:
            cols.append(np.zeros((n, 6 + z.size)))
            continue
        d = np.zeros(base.shape[1])
        d[j] = h
        cols.append((8.0 * (f(base + d) - f(base - d)) - (f(base + 2 * d) - f(base - 2 * d))) / (12.0 * h))
    return np.stack(cols, axis=2)


def update_derivative(model: Any, kin: Kinematics, committed: Mapping[str, np.ndarray], request: MaterialRequest,
                      response: MaterialResponse | None = None, differences: bool = False,
                      step: float = 1e-4) -> UpdateDerivative | RegionDerivative:
    """The derivative of ``model.evaluate(kin, None, committed, request)`` for a small-strain law (module notes).
    ``response``: what that call returned, if it is at hand. ``differences=True`` allows the approximate way for laws
    without equations; ``step`` is its relative step."""
    how = derivative_method(model)
    if kin.measure != "small":
        raise DerivativeUnavailable(f"{model.name}: derivatives of the update are written for small-strain laws")
    if how == "differences" and not differences:
        raise DerivativeUnavailable(f"{model.name}: the equations of this law are not written down for derivatives; "
                                    "differences=True takes them by differences, with about nine digits")
    if type(model) is MaterialRegions:
        parts: list[UpdateDerivative | None] = []
        for k, m in enumerate(model.laws):
            if not len(model.points[k]):
                parts.append(None)
                continue
            d = update_derivative(m, *model.part(k, kin, committed, request), None, differences, step)
            assert isinstance(d, UpdateDerivative)
            parts.append(d)
        return RegionDerivative(model, parts)
    if response is None:
        response = model.evaluate(kin, None, committed, request)
    n, z = kin.n, StateVector(model)
    if how == "tangent":
        C = response.tangent
        if C is None:
            raise ValueError("a law without a state is differentiated by its tangent: request.tangent must be True")
        at, w = _VOIGT[kin.dim]
        full = np.zeros((n, 6, 6))
        full[np.ix_(np.arange(n), at, at)] = C * w[:, None] * w[None, :]
        return UpdateDerivative(model, kin.dim, z, (), lambda s: full[s], n, None)
    trial = response.trial_state
    assert trial is not None
    p = _Point(_strain(kin), z.pack(committed, n), z.pack(trial, n), np.zeros(n, int), request.step)
    if how == "differences":
        return UpdateDerivative(model, kin.dim, z, (), lambda s: _by_differences(model, p, z, s, step), n, None)
    q = EQUATIONS[type(model)](model)
    p = _Point(p.e, p.z0, p.z1, q.branch(trial, committed, response.diagnostics), p.step)
    return UpdateDerivative(model, kin.dim, q.z, q.names, lambda s: _by_equations(q, p, s), n,
                            q.margin(p.e, p.z0, p.z1, p.on))
