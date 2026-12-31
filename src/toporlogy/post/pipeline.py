"""Optimised density → manufacturing-ready, measured surface (one call: :func:`finalize`).

Stages and defaults (h = element size of the optimisation grid, h_f = h / upsample):

1. **Fine grid** h_f = h/4 (``upsample=4``), padded by the largest morphology radius + h + 2 h_f.
2. **Density → field**: normalised trilinear interpolation (``interp_order=1``; 3 = cubic B-spline, smoother), then
   normalised Gaussian blur(ρ·w)/blur(w) over the *care* region w = inside the Bounds and outside the Cuts
   (σ = h/2 by default: removes the C⁰ creases of the trilinear interpolant at the element faces, keeps skins at
   the envelope, which a plain Gaussian over the empty exterior would dilute). Outside the care region the field
   takes the value of the nearest care sample (EDT feature transform): members continue straight through envelope
   faces and holes are bridged, so the later morphology does not round the edges that the exact re-imposition creates.
3. **Volume-preserving threshold**: Brent root search on the level so that the finished part (exact interfaces included)
   has the optimised volume Σ frac·x̄·h³; sub-voxel volume from the partial-volume estimate.
4. **Signed distance**: sub-voxel redistancing (:func:`toporlogy.post.sdf.redistance`).
5. **Islands** (bodies without load path: neither largest nor touching a Keep) removed.
6. **Adaptive opening** from r = h (``r_open``) down until topology is unchanged and the loss ≤ 2 %
   (``max_open_loss``; a typical value from earlier use, not from a standard).
7. **Adaptive closing** from r = max(h, r_fillet_min) down, topology unchanged, gain ≤ 5 % (``max_close_gain``,
   typical value). A radius below ``r_fillet_min`` is reported as a failed fillet requirement.
8. **Exact re-imposition**: union with Keep, intersection with Bound (envelope, planes), Cut subtracted — functional
   surfaces have nominal size and position. Optional final level shift to restore the optimised volume
   (``volume_match="final"``; the shift acts on the free surface only).
9. **Clean-up**: islands again, enclosed voids filled (``fill_voids=True``; trapped powder) or reported.
10. **Surface**: flying edges on the field; Taubin λ|μ (20 passes, λ 0.5, μ −0.53) with functional vertices
    projected back after every pass; tangential relaxation (5 passes) with every vertex projected onto the implicit
    shape (cubic-spline φ + exact primitives); optional decimation to ``target_faces`` followed by relaxation.
11. **Report**: per-stage volumes, radii trials, grid and mesh topology, interface measurements (bore radius
    mean/min/max over the full face, face flatness), comparison with the raw iso-surface (volume change, Hausdorff
    both ways, normal deviation), triangle quality.

The envelope (outer boundary of the design domain) is, by default (``envelope="voxel"``), the 0.5 level of the
element partial volumes interpolated to the fine grid: within ~h of the CAD surface, wavy at the element scale on
curved faces (bracket, h = 7.5 mm: p95 1.29 mm off the CAD). ``envelope="cad"`` samples the signed distance to the
part geometry itself (CSG shapes or the STL triangles, :func:`toporlogy.geometry.mesh_sdf_grid`) on the fine grid.

Smoothing changes stiffness, stress and even feasibility (Swierstra, Gupta & Langelaar 2020; Subedi, Verma &
Suresh 2020 — neither read in this session), so the finished part is re-verified (:mod:`toporlogy.post.verify`).
"""
from __future__ import annotations

import time
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np
from scipy import ndimage

from toporlogy.post import mesh as M
from toporlogy.post import sdf as S
from toporlogy.post import smooth as SM
from toporlogy.post.primitives import (Bound, BoxPrimitive, Cut, CylinderPrimitive, GridPrimitive, Keep, PlanePrimitive,
                                          Primitive, Role, SpherePrimitive, assemble)
from toporlogy.post.regularize import adaptive_closing, adaptive_opening, fill_voids, remove_islands
from toporlogy.post.topology import grid_topology

__all__ = ["PostParams", "PostResult", "finalize", "measure_interfaces", "Implicit", "print_variant",
           "optimised_volume", "remesh"]


@dataclass
class PostParams:
    upsample: int = 4
    interp_order: int = 1
    sigma: float | None = None            # Gaussian σ (length); None → 0.5 h
    volume_match: str = "threshold"       # "threshold" | "final" | "none" (then ``level`` is used)
    level: float = 0.5
    r_open: float | None = None           # start radius (length); None → 1.0 h; 0 = no opening
    max_open_loss: float = 0.02
    r_close: float | None = None          # start radius (length); None → max(1.0 h, r_fillet_min); 0 = none
    r_fillet_min: float = 0.0             # required minimum concave fillet radius (length)
    max_close_gain: float = 0.05
    radius_factor: float = 0.75
    radius_trials: int = 6
    keep_bodies: str = "interfaces"       # "largest" | "interfaces" | "all"
    fill_voids: bool = True
    smoothing: str = "taubin"             # "taubin" | "sinc" | "none"
    smooth_iter: int = 20
    lam: float = 0.5
    mu: float = -0.53
    pass_band: float = 0.1                # windowed sinc only
    relax_iter: int = 5
    project_to_implicit: bool = True
    feature_tol: float | None = None      # vertex-to-functional-surface distance for locking; None → 0.75 h_f
    feature_angle_deg: float = 60.0
    adaptive_radius: float = 0.0          # > 0: curvature-adaptive Taubin weights 1/(1 + (κ r)²)
    target_faces: int | None = None
    envelope: str = "voxel"               # "voxel" (element partial volumes) | "cad" (signed distance to the part)


def optimised_volume(domain: Any, xphys: np.ndarray) -> float:
    """Σ frac · x̄ · h³ over the part."""
    return float((np.asarray(domain.frac) * np.asarray(xphys).reshape(domain.shape)).sum()) * domain.h ** 3


class Implicit:
    """φ(X) of the finished shape at arbitrary points: cubic-spline free field + exact primitives."""

    def __init__(self, grid: S.Grid, phi_free: np.ndarray, roles: Sequence[Role]) -> None:
        self.grid, self.roles = grid, list(roles)
        self._c = ndimage.spline_filter(np.asarray(phi_free, float), order=3)

    def without(self, role: Role) -> Callable[[np.ndarray], np.ndarray]:
        """The same shape as if this role were not there."""
        roles = [r for r in self.roles if r is not role]
        return lambda X: assemble(self.free(X), roles, X)

    def free(self, X: np.ndarray) -> np.ndarray:
        return ndimage.map_coordinates(self._c, self.grid.index_coords(X), order=3, mode="nearest", prefilter=False)

    def __call__(self, X: np.ndarray) -> np.ndarray:
        X = np.atleast_2d(X)
        return assemble(self.free(X), self.roles, X)

    def volume(self, phi: np.ndarray, k: int = 3, seed: int = 0) -> float:
        """Volume of the shape, ``phi`` its field on the grid: cells beside the surface by k³ places, one by lot in each
        of their parts. The rule of partial volumes, a cell by the distance of its middle, has up to half a per cent too
        much where a part has many sharp edges."""
        h, near = self.grid.h, np.argwhere(np.abs(phi) <= self.grid.h)
        rng, inside = np.random.default_rng(seed), 0
        part = np.stack(np.meshgrid(*[np.arange(k)] * 3, indexing="ij"), axis=-1).reshape(-1, 3)
        for s in range(0, len(near), 40_000):
            c = near[s:s + 40_000, None] + (part[None] + rng.random((len(near[s:s + 40_000]), k ** 3, 3))) / k - 0.5
            inside += int((self(np.asarray(self.grid.origin, float) + h * c.reshape(-1, 3)) < 0.0).sum())
        return float(((phi < -h).sum() + inside / k ** 3) * h ** 3)


@dataclass
class PostResult:
    V: np.ndarray
    F: np.ndarray
    V_raw: np.ndarray
    F_raw: np.ndarray
    grid: S.Grid
    phi: np.ndarray                   # final field on the grid (MC input)
    phi_free: np.ndarray              # smooth free-form part before re-imposition
    roles: list[Role]
    implicit: Implicit
    params: PostParams
    report: dict[str, Any] = field(default_factory=dict)
    fields: dict[str, np.ndarray] = field(default_factory=dict)   # stage fields, ``finalize(keep_fields=True)``

    def checks(self, **kw: Any) -> Any:
        from toporlogy.post.checks import manufacturing_checks
        return manufacturing_checks(self, **kw)

    def export(self, folder: Any, name: str = "part", **kw: Any) -> dict[str, str]:
        from toporlogy.post.export import export_result
        return export_result(self, folder, name, **kw)


def _explained_by(domain: Any, cuts: Sequence[Role], samples: int = 6) -> bool:
    """Whether the cells of the domain that are partly empty are those that ``cuts`` take material from: then the
    domain is a box with exact holes in it."""
    frac = np.asarray(domain.frac, float).ravel()
    partly = np.flatnonzero(frac < 1.0)
    at = np.stack(np.unravel_index(partly, tuple(domain.shape)), axis=1).astype(float)
    off = (np.stack(np.meshgrid(*[np.arange(samples)] * 3, indexing="ij"), axis=-1).reshape(-1, 3) + 0.5) / samples
    X = np.asarray(domain.origin, float) + float(domain.h) * (at[:, None] + off[None]).reshape(-1, 3)
    left = np.ones(len(X), bool)
    for r in cuts:
        left &= r.shape.sdf(X) >= 0.0
    return bool(np.abs(left.reshape(-1, samples ** 3).mean(axis=1) - frac[partly]).max(initial=0.0) <= 0.5 / samples)


def _envelope_role(domain: Any, grid: S.Grid, mode: str = "voxel", part: Any = None, cuts: Sequence[Role] = ()
                   ) -> Role:
    """Bound role of the design domain's outer boundary on ``grid`` (see the module notes). ``cuts``: exact holes that
    are put into the part afterwards; a box with nothing but these in it has the box for its envelope, not a field that
    is rounded where a hole comes out of a face.

    ``mode="cad"`` needs ``part``: a :class:`toporlogy.geometry.Shape` (CSG) or a closed triangle surface ``(V, F)``
    in the length unit of the domain. Its signed distance is sampled on the fine grid (exact within 3 h_f of the
    surface for a mesh; the CSG bound with exact zero level for shapes)."""
    if mode not in ("voxel", "cad"):
        raise ValueError(f'envelope: "voxel" | "cad", got "{mode}"')
    if mode == "cad":
        if part is None:
            raise ValueError('envelope="cad" needs the part geometry (a domain built from CSG shapes or an STL '
                             "surface; Python: finalize(..., part=shape or (V, F)))")
        from toporlogy import geometry as G
        if isinstance(part, G.Shape):
            phi = part.sdf(grid.points()).reshape(grid.shape)
        else:
            V, F = part
            phi = G.mesh_sdf_grid(V, F, grid.origin, grid.h, grid.shape, band=3.0 * grid.h)
        return Bound(GridPrimitive(phi, grid.origin, grid.h, name="envelope"), functional=False, name="envelope")
    if np.all(np.asarray(domain.frac) >= 1.0) or (cuts and _explained_by(domain, cuts)):
        lo = np.asarray(domain.origin, float)
        return Bound(BoxPrimitive(lo, lo + domain.h * np.asarray(domain.shape)), functional=True, name="envelope")
    return Bound(GridPrimitive(S.envelope_field(domain, grid), grid.origin, grid.h, name="envelope"), functional=False,
                 name="envelope")


def _stock_offset(r: Role, d: float) -> Primitive:
    try:
        return r.shape.offset(d)
    except ValueError as e:
        raise ValueError(f"{r.role} {r.name or r.shape.kind!r}: machining stock {r.stock:g}: {e}") from None


def _cache(roles: Sequence[Role], X: np.ndarray, shape: tuple[int, ...]) -> dict[int, np.ndarray]:
    return {id(r): r.shape.sdf(X).reshape(shape) for r in roles}


def finalize(domain: Any, xphys: np.ndarray, preserve: Sequence[Role] = (), params: PostParams | None = None,
             envelope: Role | None = None, target_volume: float | None = None,
             log: Callable[[str], None] | None = None, part: Any = None, keep_fields: bool = False) -> PostResult:
    """Run the whole pipeline on the physical density ``xphys`` (``domain.shape``) of a 3-D :class:`Domain`.

    ``envelope`` (a Bound role) replaces the one built from ``params.envelope``; ``part`` is the part geometry that
    ``params.envelope="cad"`` needs (see :func:`_envelope_role`). ``keep_fields``: keep the part's field φ (roles
    re-imposed) after every stage in ``PostResult.fields`` — "threshold", "islands_removed", "opened", "closed",
    "final" — for a per-stage record (:mod:`toporlogy.post.chain`); the result is otherwise unchanged."""
    p = params or PostParams()
    for r in preserve:                      # a bore whose stock removes it fails here, not after the pipeline
        if r.stock > 0 and isinstance(r, Cut):
            _stock_offset(r, -r.stock)
    say = log or (lambda s: None)
    t_start = time.perf_counter()
    times: dict[str, float] = {}
    tic = time.perf_counter()
    h = domain.h
    r_open = h if p.r_open is None else float(p.r_open)
    r_close = max(h, p.r_fillet_min) if p.r_close is None else float(p.r_close)
    sigma = 0.5 * h if p.sigma is None else float(p.sigma)
    grid = S.grid_for_domain(domain, p.upsample, pad=max(r_open, r_close) + h)
    hf = grid.h
    X = grid.points()
    holes = [r for r in preserve if isinstance(r, Cut) and r.stock == 0.0]
    env = envelope if envelope is not None else _envelope_role(domain, grid, p.envelope, part, holes)
    roles: list[Role] = [env] + list(preserve)
    cache = _cache(roles, X, grid.shape)

    def combine(phi: np.ndarray) -> np.ndarray:
        return assemble(phi, roles, cache=cache)

    keep_masks = [cache[id(r)] < 0 for r in roles if isinstance(r, Keep)]
    times["grid"] = time.perf_counter() - tic
    say(f"post: fine grid {grid.shape} h_f={hf:g} ({grid.size / 1e6:.2f} M samples)")
    # ---- density → field → volume-matched threshold
    tic = time.perf_counter()
    rf = S.upsample(domain, xphys, grid, order=p.interp_order)
    # "care" region = inside every Bound, outside every Cut. Outside it the density is a don't-care: it is replaced by
    # the value of the nearest care sample, so members run straight through envelope faces and across holes, and
    # opening/closing never round the edges that the exact re-imposition cuts later (bore mouths, envelope faces)
    care_phi = np.full(grid.shape, -np.inf)
    for r in roles:
        if isinstance(r, Bound):
            care_phi = np.maximum(care_phi, cache[id(r)])
        elif isinstance(r, Cut):
            care_phi = np.maximum(care_phi, -cache[id(r)])
    w = S.partial_volume(care_phi, hf)
    rf = S.normalised_blur(rf, w, sigma / hf)
    rf = S.extrapolate(rf, care_phi < 0)
    target = optimised_volume(domain, xphys) if target_volume is None else float(target_volume)
    stages: dict[str, float] = {"target": target}
    if p.volume_match in ("threshold", "final"):
        t_level, phi_t, v_t = S.volume_threshold(rf, grid, target, combine, redistanced=True)
    elif p.volume_match == "none":
        t_level = p.level
        g = np.gradient(rf, hf)
        phi_t = (t_level - rf) / np.maximum(np.sqrt(sum(x * x for x in g)), 1e-3 / hf)
        v_t = S.solid_volume(combine(phi_t), hf)
    else:
        raise ValueError("volume_match: threshold | final | none")
    stages["thresholded"] = v_t
    phi0 = phi_t if p.volume_match != "none" else S.redistance(phi_t, hf)
    kept: dict[str, np.ndarray] = {}
    if keep_fields:
        kept["threshold"] = combine(phi0)
    times["threshold_sdf"] = time.perf_counter() - tic
    say(f"post: level {t_level:.4f} -> volume {v_t:.6g} (target {target:.6g})")
    # ---- islands, opening, closing
    tic = time.perf_counter()
    phi0, isl = remove_islands(phi0, combine, keep_masks, hf, p.keep_bodies)
    stages["islands_removed"] = S.solid_volume(combine(phi0), hf)
    if keep_fields:
        kept["islands_removed"] = combine(phi0)
    if r_open > 0:
        phi_o, op = adaptive_opening(phi0, combine, hf, r_open, p.max_open_loss, p.radius_factor, p.radius_trials)
    else:
        phi_o, op = phi0, {"r_used": 0.0, "volume_change": 0.0, "trials": []}
    stages["opened"] = S.solid_volume(combine(phi_o), hf)
    if keep_fields:
        kept["opened"] = combine(phi_o)
    say(f"post: opening r={op['r_used']:g} ({100 * op['volume_change']:+.2f} %)")
    # closing acts on the free field united with the Keep bodies (junction fillets); Bounds and Cuts are re-imposed
    # afterwards, so their sharp edges never enter the morphology (the free field runs through them)
    phi1 = S.redistance(assemble(phi_o, [r for r in roles if isinstance(r, Keep)], cache=cache), hf)
    if r_close > 0:
        phi_c, cl = adaptive_closing(phi1, combine, hf, r_close, p.max_close_gain, p.radius_factor, p.radius_trials)
    else:
        phi_c, cl = phi1, {"r_used": 0.0, "volume_change": 0.0, "trials": []}
    stages["closed"] = S.solid_volume(combine(phi_c), hf)
    if keep_fields:
        kept["closed"] = combine(phi_c)
    say(f"post: closing r={cl['r_used']:g} ({100 * cl['volume_change']:+.2f} %)")
    times["morphology"] = time.perf_counter() - tic
    # ---- optional final volume match (free surface only), clean-up
    tic = time.perf_counter()
    delta = 0.0
    if p.volume_match == "final":
        a, b = -2 * hf, 2 * hf                        # φ + δ: δ > 0 shrinks
        for _ in range(40):
            delta = 0.5 * (a + b)
            v = S.solid_volume(combine(phi_c + delta), hf)
            if abs(v - target) <= 1e-6 * target:
                break
            if v > target:
                a = delta
            else:
                b = delta
        phi_c = phi_c + delta
    phi_c, isl2 = remove_islands(phi_c, combine, keep_masks, hf, p.keep_bodies)
    phi = combine(phi_c)
    phi_filled, voids = fill_voids(phi, hf, p.fill_voids)
    if voids["filled"]:
        cav = (phi_filled < 0) & ~(phi < 0)
        phi_c = np.where(cav, np.minimum(phi_c, -0.5 * hf), phi_c)
        phi = combine(phi_c)
    stages["final_grid"] = S.solid_volume(phi, hf)
    topo_grid = grid_topology(phi < 0)
    times["cleanup"] = time.perf_counter() - tic
    # ---- surface
    tic = time.perf_counter()
    Vr, Fr = M.extract(phi, grid)
    implicit = Implicit(grid, phi_c, roles)
    stages["shape"] = implicit.volume(phi)
    functional = [r for r in roles if r.functional]
    feats = SM.Features(functional, p.feature_tol if p.feature_tol is not None else 0.75 * hf, p.feature_angle_deg,
                        rest=implicit.without if p.project_to_implicit else None)
    feats.update(Vr, Fr)
    proj = implicit if p.project_to_implicit else None
    step = 1e-3 * hf
    V = Vr.copy()
    weights = None
    if p.adaptive_radius > 0:
        kap = _mean_curvature(phi_c, hf)
        weights = SM.curvature_weights(V, lambda P: grid.sample(kap, P), p.adaptive_radius)
    if p.smoothing == "taubin":
        V = SM.taubin(V, Fr, p.smooth_iter, p.lam, p.mu, features=feats, weights=weights)
    elif p.smoothing == "sinc":
        V = SM.windowed_sinc(V, Fr, p.smooth_iter, p.pass_band, features=feats)
    elif p.smoothing != "none":
        raise ValueError("smoothing: taubin | sinc | none")
    if p.relax_iter:
        V = SM.relax(V, Fr, p.relax_iter, features=feats, phi=proj, phi_step=step, max_move=hf)
    F = Fr
    dec = {"applied": False}
    if p.target_faces:
        V, F, dec = M.decimate(V, F, int(p.target_faces))
        if dec.get("applied"):
            feats.update(V, F)
            V = SM.relax(V, F, max(p.relax_iter, 5), features=feats, phi=proj, phi_step=step, max_move=hf)
    moved = 0.0
    if p.project_to_implicit:
        V = SM.onto_rims(V, F, feats, step, hf, phi=proj)
        V, moved = _volume_of_the_field(V, F, feats, stages["shape"], hf)
    V, F = M.clean(V, F)
    if M.enclosed_volume(V, F) < 0:
        F = F[:, ::-1].copy()
    times["surface"] = time.perf_counter() - tic
    # ---- report
    tic = time.perf_counter()
    rep: dict[str, Any] = {
        "params": asdict(p), "grid": {"shape": list(grid.shape), "h_fine": hf, "origin": grid.origin.tolist()},
        "radii": {"r_open_start": r_open, "r_close_start": r_close, "sigma": sigma},
        "threshold_level": float(t_level), "final_level_shift": float(delta),
        "volumes": stages, "volume_mesh": M.enclosed_volume(V, F), "volume_raw_mesh": M.enclosed_volume(Vr, Fr),
        "moved_for_chords": moved,
        "volume_vs_target": M.enclosed_volume(V, F) / target - 1.0,
        "islands": {"after_threshold": isl, "final": isl2}, "voids": voids,
        "opening": _strip(op), "closing": _strip(cl),
        "fillet_radius_ok": bool(cl["r_used"] >= p.r_fillet_min - 1e-12),
        "topology_grid": topo_grid, "topology_mesh": _topo_summary(M.mesh_topology(V, F)),
        "edges": M.edge_report(F, len(V)), "crossings": int(len(M.crossings(V, F))),
        "decimation": dec, "quality": M.quality(V, F),
        "quality_raw": M.quality(Vr, Fr), "vs_raw": M.compare(V, F, Vr, Fr),
        "vs_implicit": _implicit_error(V, implicit),
        "interfaces": measure_interfaces(V, F, roles, hf),
        "roles": [r.describe() for r in roles],
        "locked_vertices": int(feats.locked.sum()) if feats.assign.size else 0,
    }
    times["report"] = time.perf_counter() - tic
    rep["seconds"] = {**times, "total": time.perf_counter() - t_start}
    say(f"post: {len(F)} triangles, volume {rep['volume_mesh']:.6g} ({100 * rep['volume_vs_target']:+.2f} % vs "
        f"target), {rep['seconds']['total']:.1f} s")
    if keep_fields:
        kept["final"] = phi
    return PostResult(V, F, Vr, Fr, grid, phi, phi_c, roles, implicit, p, rep, kept)


def _volume_of_the_field(V: np.ndarray, F: np.ndarray, feats: SM.Features, volume: float, hf: float,
                         held: np.ndarray | None = None) -> tuple[np.ndarray, float]:
    """The free surface moved by one small distance along its normals, so that the triangles enclose the volume of the
    field. They are chords: on members of four cells of the fine grid they lose half a per cent. At most a twentieth of
    a cell; points on functional surfaces stay, those of ``held``, and where two sides of a gap would pass each other.
    Returns the distance too."""
    free = ~feats.locked if feats.assign.size else np.ones(len(V), bool)
    if held is not None:
        free &= ~held
    n, corner = M.vertex_normals(V, F), M.area(V, F, per_face=True) / 3.0
    own = np.bincount(F.ravel(), np.repeat(corner, 3), len(V))
    room = float(own[free].sum())
    lost = volume - abs(M.enclosed_volume(V, F))
    if room <= 0.0 or abs(lost) > 0.05 * hf * room:
        return V, 0.0
    turn = 1.0 if M.enclosed_volume(V, F) > 0 else -1.0
    out = V.copy()
    out[free] += turn * lost / room * n[free]
    return SM.kept_apart(V, out, F), lost / room


def _strip(d: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in d.items()}


def _topo_summary(t: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in t.items() if k != "shell_list"} | {"shells_faces": [s["faces"] for s in t["shell_list"]]}


def _implicit_error(V: np.ndarray, implicit: Implicit) -> dict[str, float]:
    d = np.abs(implicit(V))
    return {"max": float(d.max()), "mean": float(d.mean())} if len(d) else {}


def _mean_curvature(phi: np.ndarray, h: float) -> np.ndarray:
    g = np.gradient(ndimage.gaussian_filter(phi, 1.0), h)
    n = np.sqrt(sum(x * x for x in g)) + 1e-12
    div = np.zeros_like(n)
    for k in range(3):
        div = div + np.asarray(np.gradient(g[k] / n, h, axis=k))
    return 0.5 * div


def _split(V: np.ndarray, F: np.ndarray, cut: np.ndarray, box: np.ndarray, over: np.ndarray
           ) -> tuple[np.ndarray, np.ndarray]:
    """Triangles split at the points ``cut`` (nf, 3) of their sides 01, 12, 20 (−1: none). One that is cut on all three,
    or is one of ``over``, lies over a corner of the ``box`` (2, 3) and gets that corner."""
    n_cut = (cut >= 0).sum(axis=1)
    out = [F[(n_cut == 0) & ~over]]
    for f in np.flatnonzero((n_cut > 0) | over):
        v, c = F[f], cut[f]
        if n_cut[f] in (0, 3):
            off = np.abs(V[c if n_cut[f] else v][:, None] - box[None])                  # (3 points, 2 faces, 3 axes)
            V = np.concatenate([V, box[off.min(axis=0).argmin(axis=0), np.arange(3)][None]])
            ring = [v[0], c[0], v[1], c[1], v[2], c[2]] if n_cut[f] else v.tolist()
            out.append(np.array([[ring[k], ring[(k + 1) % len(ring)], len(V) - 1] for k in range(len(ring))]))
            continue
        k = int(np.flatnonzero(c >= 0)[0]) if n_cut[f] == 1 else (int(np.flatnonzero(c < 0)[0]) + 1) % 3
        v, c = np.roll(v, -k), np.roll(c, -k)
        if n_cut[f] == 1:                                                                    # the side v0 v1
            out.append(np.array([[v[0], c[0], v[2]], [c[0], v[1], v[2]]]))
        else:                                                                             # the sides beside v1
            short = np.linalg.norm(V[v[0]] - V[c[1]]) < np.linalg.norm(V[c[0]] - V[v[2]])
            two = [[v[0], c[0], c[1]], [v[0], c[1], v[2]]] if short else [[v[0], c[0], v[2]], [c[0], c[1], v[2]]]
            out.append(np.array([[c[0], v[1], c[1]], *two]))
    return V, np.concatenate(out)


def _with_edges_of_boxes(V: np.ndarray, F: np.ndarray, roles: Sequence[Role], phi: Callable[[np.ndarray], np.ndarray],
                         e: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The mesh with the edges and corners of its boxes. Contouring joins a point on one face of a box to one on the
    next by a side that cuts the edge between them off, by up to a cell ``e``. A point that is nearer to the edge than a
    third of a cell goes onto it; the other sides that cross it are split there, and a triangle over a corner gets the
    corner. Only where the edge belongs to the shape, |φ| small. Returns the points on the boxes, too."""
    near, held = 1e-3 * e, np.zeros(len(V), bool)
    for r in roles:
        if not isinstance(r.shape, BoxPrimitive):
            continue
        box: np.ndarray = np.array([list(r.shape.lo), list(r.shape.hi)], float)

        def side(X: np.ndarray, box: np.ndarray = box) -> np.ndarray:
            """(n, 3) on which face of each axis: −1 none, 0 lower, 1 upper."""
            d = np.abs(X[:, None] - box[None]) < near
            inside = ((box[0] - near < X) & (box[1] + near > X)).all(axis=1)
            return np.where(d[:, 1], 1, np.where(d[:, 0], 0, -1)) * inside[:, None] - ~inside[:, None]
        V, on = V.copy(), side(V)
        # onto the edge, but never a whole triangle of them
        one = (on >= 0).sum(axis=1) == 1
        for axis in range(3):
            d = np.abs(V[:, axis, None] - box[:, axis].T)
            k = d.argmin(axis=1)
            go = np.flatnonzero(one & (on[:, axis] < 0) & (d.min(axis=1) < e / 3.0))
            P = V[go].copy()
            P[:, axis] = box[k[go], axis]
            go, P = go[np.abs(phi(P)) < 0.02 * e], P[np.abs(phi(P)) < 0.02 * e]
            before = SM.least_angles(V, F)
            W = V.copy()
            W[go] = P
            for _ in range(8):
                bad = SM.least_angles(W, F) < np.minimum(before, 20.0) - 1e-9
                if not bad.any():
                    break
                back = np.unique(F[bad])
                W[back] = V[back]
            V, on = W, side(W)
            one = (on >= 0).sum(axis=1) == 1
        s = np.sort(np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1)
        s, back_to = np.unique(s, axis=0, return_inverse=True)
        # sides whose ends lie on no common face: across an edge, or from an edge to the third face over a corner
        a, b = s.T
        A, B = on[a] >= 0, on[b] >= 0
        n = A.sum(axis=1) + B.sum(axis=1)
        cross = np.flatnonzero(A.any(axis=1) & B.any(axis=1) & ~(A & B).any(axis=1) & (n <= 3))
        a, b, A, B, n = a[cross], b[cross], A[cross], B[cross], n[cross]
        wall = np.where(A, np.take_along_axis(box, np.maximum(on[a], 0), axis=0),
                        np.take_along_axis(box, np.maximum(on[b], 0), axis=0))                    # (…, 3), where A or B
        away = np.stack([np.linalg.norm(np.where(Q, V[k] - wall, 0.0), axis=1) for k, Q in ((a, B), (b, A))], axis=1)
        share = away[:, 0] / np.maximum(away.sum(axis=1), 1e-300)
        P = np.where(A | B, wall, V[a] + share[:, None] * (V[b] - V[a]))
        good = (away.max(axis=1, initial=0.0) < 2.0 * e) & (np.abs(phi(P)) < 0.02 * e if len(P) else np.zeros(0, bool))
        # a triangle between the three edges that meet in a corner
        three = on[F] >= 0
        over = three.any(axis=2).all(axis=1) & three.any(axis=1).all(axis=1) & ~three.all(axis=1).any(axis=1)
        for _ in range(6):                                         # without the splits that leave slivers
            number = np.full(len(s), -1, np.int64)
            new, which = np.unique(P[good], axis=0, return_inverse=True)                      # a corner only once
            number[cross[good]] = len(V) + which.reshape(-1)
            cut = number[back_to.reshape(3, -1).T]
            W, G = _split(np.concatenate([V, new]), F, cut, box, over & (cut < 0).all(axis=1))
            bad = np.unique(G[SM.least_angles(W, G) < 10.0]) - len(V)
            bad = bad[(bad >= 0) & (bad < len(new))]
            if not len(bad):
                break
            good[np.flatnonzero(good)[np.isin(which.reshape(-1), bad)]] = False
        V, F = W, G
        held = np.concatenate([held, np.zeros(len(V) - len(held), bool)]) | (side(V) >= 0).any(axis=1)
        # two triangles beside each other may both have got the same corner: one point, and what lay double goes
        _, first, which = np.unique(V, axis=0, return_index=True, return_inverse=True)
        F = first[which.reshape(-1)][F]
        _, which, times = np.unique(np.sort(F, axis=1), axis=0, return_inverse=True, return_counts=True)
        F = F[times[which.reshape(-1)] == 1]
    return V, F, held


# places of the grid that :func:`remesh` tries, in sixths of a cell: every pair of axes in all its combinations
_PLACES = ((0, 0, 0), (1, 1, 1), (2, 2, 2), (0, 1, 2), (1, 2, 0), (2, 0, 1), (0, 2, 1), (1, 0, 2), (2, 1, 0))


def _start(lo: np.ndarray, e: float, roles: Sequence[Role]) -> np.ndarray:
    """The first point of a grid of spacing ``e``, less than a cell below ``lo``, whose planes stay as far from the
    faces of the boxes as they can. A face in a plane of the grid is zero at the points of the grid, and contouring
    makes of it triangles without a size, which smoothing then turns over at the edge of a wedge."""
    out = np.array(lo, float)
    for k in range(3):
        at = [float(v[k]) for r in roles if isinstance(r.shape, BoxPrimitive) for v in (r.shape.lo, r.shape.hi)]
        if at:
            s = np.arange(64) / 64.0
            away = np.abs(((np.array(at) - lo[k]) / e + s[:, None]) % 1.0 - 0.5).max(axis=1)
            out[k] -= e * s[int(away.argmin())]
    return out


def remesh(res: PostResult, edge: float | None = None, target_faces: int | None = None, relax_iter: int = 8,
           max_halvings: int = 3) -> tuple[np.ndarray, np.ndarray, dict[str, Any]]:
    """Isotropic remesh of the finished shape at edge length ``edge`` (or for about ``target_faces`` triangles).

    The implicit shape (fine field ∧ exact primitives) is sampled on a grid of spacing ``edge`` over its bounding box,
    contoured (flying edges), and the vertices are relaxed tangentially with projection onto the implicit shape and
    the functional primitives. Those beside an edge of the shape are moved onto it: contouring cuts every edge off, and
    the corners of a member carry most of its bending. The mesh has the volume of the finished one. If the topology
    (bodies, χ) differs from the finished mesh, the grid is moved by a part of a cell: where a shape nearly touches
    itself, it is chance what a grid sees there, at any spacing. If no place of the grid helps, or triangles cut each
    other, the spacing is halved. Unlike decimation this keeps triangles near-equilateral and of one size, which is
    what a tetrahedral mesher wants.
    """
    if edge is None:
        if not target_faces:
            raise ValueError("give edge or target_faces")
        edge = float(np.sqrt(4 * M.area(res.V, res.F) / (np.sqrt(3) * target_faces))) * 0.85   # MC: ~1.4 tri/cell
    ref, volume = M.mesh_topology(res.V, res.F), float(res.report.get("volumes", {}).get(
        "shape", M.enclosed_volume(res.V, res.F)))
    roles = [r for r in res.roles if r.functional]
    hi = res.V.max(axis=0) + 2.0 * edge
    info: dict[str, Any] = {"tries": []}
    e = float(edge)
    for _ in range(max_halvings + 1):
        first, whole = _start(res.V.min(axis=0) - 2.0 * edge, e, roles), 0
        for part in _PLACES:
            lo = first - e / 6.0 * np.array(part)
            shape = tuple(int(np.ceil((hi[k] - lo[k]) / e)) + 1 for k in range(3))
            g = S.Grid(lo, e, shape)                                    # type: ignore[arg-type]
            V, F = M.extract(res.implicit(g.points()).reshape(shape), g)
            t = M.mesh_topology(V, F)
            row = {"edge": e, "place": part, "faces": int(len(F)), "bodies": t["bodies"], "euler": t["euler"],
                   "crossings": 0, "ok": False}
            info["tries"].append(row)
            if (t["bodies"], t["euler"]) != (ref["bodies"], ref["euler"]) or whole == 3:
                continue
            whole += 1                                                  # the rest takes most of the time
            feats = SM.Features(roles, 0.5 * e, res.params.feature_angle_deg, rest=res.implicit.without)
            feats.update(V, F)
            V = SM.relax(V, F, relax_iter, features=feats, phi=res.implicit, phi_step=1e-3 * e, max_move=e)
            V = SM.onto_rims(V, F, feats, 1e-3 * e, e, phi=res.implicit)
            V, F, held = _with_edges_of_boxes(V, F, roles, res.implicit, e)
            feats.update(V, F)
            V, _ = _volume_of_the_field(V, F, feats, volume, e, held)
            V, F = M.clean(V, F)
            t = M.mesh_topology(V, F)
            row.update({"faces": int(len(F)), "crossings": int(len(M.crossings(V, F))), "euler": t["euler"]})
            row["ok"] = not row["crossings"] and t["euler"] == ref["euler"] and M.is_watertight(F, len(V))
            if row["ok"]:
                info.update({"edge": e, "faces": int(len(F)), "quality": M.quality(V, F),
                             "volume": M.enclosed_volume(V, F), "volume_finished": M.enclosed_volume(res.V, res.F)})
                return V, F, info
        e *= 0.5
    info["reason"] = "topology not reproduced at any spacing; finished mesh returned"
    return res.V, res.F, info


def measure_interfaces(V: np.ndarray, F: np.ndarray, roles: Sequence[Role], h: float, band: float = 2.0,
                       angle_deg: float = 45.0) -> list[dict[str, Any]]:
    """Size / flatness of every functional surface over its full face.

    Face vertices: |g| ≤ band·h and normal within ``angle_deg`` of ∇g (locked or not). Cylinder: radius (distance to
    the axis) mean/min/max vs nominal; sphere: radius; plane: signed offset mean and flatness (max − min); other
    shapes: oriented distance statistics.
    """
    n = M.vertex_normals(V, F)
    out = []
    c = np.cos(np.radians(angle_deg))
    for r in roles:
        if not r.functional:
            continue
        g = r.oriented(V)
        on = (np.abs(g) <= band * h) & (np.einsum("ij,ij->i", n, r.oriented_grad(V)) >= c)
        row: dict[str, Any] = {"name": r.name or r.shape.kind, "role": r.role, "shape": r.shape.kind,
                               "vertices": int(on.sum())}
        if on.any():
            P = V[on]
            sh = r.shape
            if isinstance(sh, CylinderPrimitive):
                rad = sh.radial(P)
                row.update({"nominal_radius": sh.radius, "radius_mean": float(rad.mean()),
                            "radius_min": float(rad.min()), "radius_max": float(rad.max()),
                            "radius_rel_error_max": float(np.max(np.abs(rad - sh.radius)) / sh.radius)})
            elif isinstance(sh, SpherePrimitive):
                rad = np.linalg.norm(P - np.asarray(sh.center, float), axis=1)
                row.update({"nominal_radius": sh.radius, "radius_mean": float(rad.mean()),
                            "radius_min": float(rad.min()), "radius_max": float(rad.max())})
            elif isinstance(sh, PlanePrimitive):
                d = sh.sdf(P)
                row.update({"offset_mean": float(d.mean()), "flatness": float(d.max() - d.min())})
            gg = r.oriented(P)
            row.update({"distance_mean": float(gg.mean()), "distance_min": float(gg.min()),
                        "distance_max": float(gg.max())})
        out.append(row)
    return out


def print_variant(res: PostResult, log: Callable[[str], None] | None = None) -> dict[str, Any]:
    """Print geometry with machining stock on every role with ``stock > 0``.

    Cut (bore) → printed smaller: shape offset by −stock. Keep → printed larger: offset by +stock. Bound plane
    (mounting face) → the face is moved out by stock and the part's footprint on the face is extruded into the new
    slab. Other Bound shapes with stock are not supported (raise). Returns ``{"V", "F", "report"}``.
    """
    grid, roles = res.grid, res.roles
    X = grid.points()
    new_roles: list[Role] = []
    slabs = []
    for r in roles:
        if r.stock <= 0:
            new_roles.append(r)
            continue
        if isinstance(r, Cut):
            new_roles.append(Cut(_stock_offset(r, -r.stock), r.functional, 0.0, r.name + "_print"))
        elif isinstance(r, Keep):
            new_roles.append(Keep(r.shape.offset(r.stock), r.functional, 0.0, r.name + "_print"))
        elif isinstance(r, Bound) and isinstance(r.shape, PlanePrimitive):
            new_roles.append(Bound(r.shape.offset(r.stock), r.functional, 0.0, r.name + "_print"))
            slabs.append(r)
        else:
            raise ValueError(f"stock on {r.role} {r.shape.kind} is not supported (use a PlanePrimitive bound)")
    phi_free = res.phi_free.copy()
    phi = assemble(phi_free, new_roles, X)
    for r in slabs:
        n = r.shape._n()                                          # type: ignore[attr-defined]
        s = r.shape.sdf(X)
        Xin = X - (np.maximum(s, 0.0) + 0.5 * grid.h)[:, None] * n   # just inside the nominal face
        foot = grid.sample(res.phi, Xin).reshape(grid.shape)
        slab = np.maximum(foot, np.maximum(s.reshape(grid.shape) - r.stock, -s.reshape(grid.shape) - grid.h))
        phi = np.minimum(phi, slab)
    for r in new_roles:                                           # holes stay open through the slabs
        if isinstance(r, Cut):
            phi = np.maximum(phi, -r.shape.sdf(X).reshape(grid.shape))
    V, F = M.extract(phi, grid)
    feats = SM.Features([r for r in new_roles if r.functional], 0.75 * grid.h, res.params.feature_angle_deg)
    feats.update(V, F)
    V = SM.taubin(V, F, res.params.smooth_iter, res.params.lam, res.params.mu, features=feats)
    V, F = M.clean(V, F)
    rep = {"volume": M.enclosed_volume(V, F), "volume_nominal": M.enclosed_volume(res.V, res.F),
           "edges": M.edge_report(F, len(V)), "crossings": int(len(M.crossings(V, F))),
           "interfaces": measure_interfaces(V, F, new_roles, grid.h),
           "stock": {r.name or r.shape.kind: r.stock for r in roles if r.stock > 0}}
    if log:
        log(f"post: print variant volume {rep['volume']:.6g} (nominal {rep['volume_nominal']:.6g})")
    return {"V": V, "F": F, "report": rep}
