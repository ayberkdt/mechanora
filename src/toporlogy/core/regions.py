"""Several material laws in one body: each point follows the law of its region.

:class:`MaterialRegions` is a law of the constitutive contract that hands the points on, so a history problem on a mesh
with an insert, a coating or a graded part needs nothing new. All laws must use the same strain measure. A state field
that two laws share must have the same shape in both (a Chaboche law with one backstress and one with two do not go
together); fields that a law does not have stay at zero at its points. Diagnostics are merged in the same way.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import replace
from typing import Any

import numpy as np

from toporlogy.core.constitutive import Kinematics, MaterialRequest, MaterialResponse, TimeStep

__all__ = ["MaterialRegions"]


class MaterialRegions:
    """``laws`` and the region ``index`` (n,) of every point; :meth:`of_cells` repeats the region of a cell for its
    quadrature points."""

    name = "regions"
    conservative = False

    def __init__(self, laws: Sequence[Any], index: Any) -> None:
        self.laws = tuple(laws)
        self.index = np.asarray(index, np.int64).reshape(-1)
        if not self.laws or self.index.min(initial=0) < 0 or self.index.max(initial=0) >= len(self.laws):
            raise ValueError(f"MaterialRegions: the index must name one of the {len(self.laws)} laws")
        kinds = {(m.kinematics, bool(getattr(m, "physical", False))) for m in self.laws}
        if len(kinds) != 1:
            raise ValueError("MaterialRegions: all laws must use the same strain measure and the same kind of units, "
                             "got " + ", ".join(sorted({f"{m.name}: {m.kinematics}" for m in self.laws})))
        self.kinematics, self.physical = kinds.pop()
        self.plane_stress = all(getattr(m, "plane_stress", False) for m in self.laws)
        self.points = [np.flatnonzero(self.index == k) for k in range(len(self.laws))]
        shapes: dict[str, tuple[int, ...]] = {}
        for m, i in zip(self.laws, self.points, strict=True):
            for f, v in m.initial_state(max(1, len(i))).items():                       # some laws know their points
                if shapes.setdefault(f, v.shape[1:]) != v.shape[1:]:
                    raise ValueError(f"MaterialRegions: the state field {f!r} has the shapes {shapes[f]} and "
                                     f"{v.shape[1:]} in two laws")
        self.shapes, self.state_fields = shapes, tuple(shapes)
        self.viscosity = max(float(getattr(m, "viscosity", 0.0)) for m in self.laws)         # see HistoryProblem.follow

    @classmethod
    def of_cells(cls, laws: Sequence[Any], cell_region: Any, points_per_cell: int) -> MaterialRegions:
        return cls(laws, np.repeat(np.asarray(cell_region, np.int64), points_per_cell))

    def initial_state(self, n: int) -> dict[str, np.ndarray]:
        out = {f: np.zeros((n, *s)) for f, s in self.shapes.items()}
        if n == len(self.index):
            for m, i in zip(self.laws, self.points, strict=True):
                for f, v in m.initial_state(len(i)).items():
                    out[f][i] = v
        return out

    def part(self, k: int, kin: Kinematics, committed: Mapping[str, np.ndarray], request: MaterialRequest
             ) -> tuple[Kinematics, dict[str, np.ndarray], MaterialRequest]:
        """The arguments of the law ``k`` at its points."""
        i, st = self.points[k], request.step
        if st is not None:
            hot = [v[i] if isinstance(v, np.ndarray) and v.ndim else v for v in (st.temperature, st.temperature_prev)]
            st = TimeStep(st.t, st.dt, *hot)
        state = {f: committed[f][i] for f in self.laws[k].state_fields}
        return Kinematics(kin.grad[i], kin.measure, kin.plane), state, replace(request, step=st)

    def evaluate(self, kin: Kinematics, params: Mapping[str, Any] | None, committed: Mapping[str, np.ndarray],
                 request: MaterialRequest) -> MaterialResponse:
        if kin.n != len(self.index):
            raise ValueError(f"MaterialRegions: written for {len(self.index)} points, called with {kin.n}")
        out: dict[str, np.ndarray] = {}
        diagnostics: dict[str, np.ndarray] = {}
        state = {f: np.array(committed[f]) for f in self.state_fields}
        missing: set[str] = set()

        def put(into: dict[str, np.ndarray], name: str, i: np.ndarray, v: Any) -> None:
            if name not in into:
                into[name] = np.zeros((kin.n, *np.shape(v)[1:]))
            into[name][i] = v
        for k, i in enumerate(self.points):
            if not len(i):
                continue
            kin_k, state_k, request_k = self.part(k, kin, committed, request)
            r = self.laws[k].evaluate(kin_k, params, state_k, request_k)
            for name in ("stress", "tangent", "energy", "dissipation"):
                v = getattr(r, name)
                if v is None:
                    missing.add(name)
                else:
                    put(out, name, i, v)
            for f, v in (r.trial_state or {}).items():
                state[f][i] = v
            for f, v in r.diagnostics.items():
                put(diagnostics, f, i, v)
        return MaterialResponse(out["stress"], None if "tangent" in missing else out["tangent"],
                                None if "energy" in missing else out.get("energy"), state,
                                None if "dissipation" in missing else out.get("dissipation"), diagnostics)
