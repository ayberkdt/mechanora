"""Component constructors: mechanical design (fail-safe compliance and the damage check of a finished design)."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.helpers import _case_weights
from toporlogy.configuration.registry import BuildContext, register

PROTECT = ("loads", "supports")


def _patches(ctx: BuildContext, size: Any, stride: Any, protect: Any) -> Any:
    """Damage patches of the config: loaded nodes (and supported nodes, on request) keep at least one element."""
    from toporlogy.fem.elastic import Elasticity
    from toporlogy.optimization.fail_safe import damage_patches
    if type(ctx.physics) is not Elasticity:
        raise ValueError("fail-safe analysis needs physics elasticity")
    names = [protect] if isinstance(protect, str) else list(protect or ())
    if unknown := set(names) - set(PROTECT):
        raise ValueError(f"protect: {sorted(unknown)} unknown; choose from {PROTECT}")
    dim, F = ctx.domain.dim, ctx.bc.F("all")
    nodes = np.flatnonzero(np.any(F != 0, axis=1)) // dim if "loads" in names else np.empty(0, int)
    if "supports" in names:
        nodes = np.concatenate([nodes, np.asarray(ctx.fixed, int) // dim])
    return damage_patches(ctx.domain, size, stride, nodes)


def register_mechanical() -> None:
    """Register the mechanical-design components."""

    def fail_safe_compliance(ctx: BuildContext, size: Any, stride: Any = None, protect: Any = ("loads",),
                             loss: float = 1.0, floor: float = 1e-9, aggregate: str = "pnorm",
                             parameter: float | None = 12.0, weights: list | None = None, scale: float = 1.0) -> Any:
        """Worst compliance after the loss of any one patch of size elements per axis (every stride elements; null =
        no overlap): fail-safe design, local damage model. loss: share of the stiffness lost in the patch; floor:
        modulus left at loss 1, relative to material.E0; protect: loads, supports (nodes that keep an element);
        aggregate: pnorm | ks | max | … over the damage cases. One factorisation per damage case and evaluation
        (optimization.fail_safe)."""
        from toporlogy.optimization.fail_safe import FailSafeCompliance
        return FailSafeCompliance(_patches(ctx, size, stride, protect), float(loss),
                                  float(floor) * float(ctx.material["E0"]), aggregate, parameter,
                                  _case_weights(ctx, weights), scale)

    def damage_check(ctx: BuildContext, size: Any, stride: Any = None, protect: Any = ("loads",), loss: float = 1.0,
                     floor: float = 1e-9, volume: Any = "constraint", threshold: float = 0.5,
                     max_ratio: float | None = None) -> Any:
        """Damage tolerance of the finished 0/1 design: compliance after the loss of each patch over the intact one.
        volume, threshold: how the design is made 0/1, as in discrete_check. Writes damage_check.json (corner cell and
        ratio of every patch). Fails when the worst ratio is above max_ratio (null = information only)."""
        import torch

        from toporlogy.optimization.benchmark import binarize
        from toporlogy.optimization.fail_safe import damage_scan
        from toporlogy.optimization.responses import Volume
        patches = _patches(ctx, size, stride, protect)
        E0 = float(ctx.material["E0"])

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            d = study.domain
            vol = next((float(c.upper) for c in study.constraints if type(c.response) is Volume
                        and not c.response.weighted), None) if volume == "constraint" else volume
            x = binarize(res.xphys, d, None if vol is None else float(vol), float(threshold))
            E = study.interp(torch.as_tensor(np.asarray(x, float))).detach().numpy().ravel()[d.active_elements]
            r = damage_scan(study.physics, E, np.asarray(study.F), patches, loss=float(loss), E_floor=float(floor) * E0)
            ratio = r["compliance"] / float(r["intact"])
            worst = int(np.argmax(ratio))
            rows = [{"corner": [int(v) for v in c], "ratio": float(q)}
                    for c, q in zip(patches.corners, ratio, strict=True)]
            out: dict[str, Any] = {
                "design": f"0/1 at threshold {float(threshold):g}" if vol is None else f"0/1 at volume {float(vol):g}",
                "intact_compliance": float(r["intact"]), "patches": len(patches), "skipped": patches.skipped,
                "worst_ratio": float(ratio[worst]), "worst_corner": rows[worst]["corner"],
                "median_ratio": float(np.median(ratio)), "size": list(patches.size), "stride": list(patches.stride),
                "loss": float(loss)}
            if max_ratio is not None:
                out["passed"] = bool(ratio[worst] <= float(max_ratio))
            if folder is not None:
                Path(folder, "damage_check.json").write_text(json.dumps({**out, "cases": rows}, indent=1) + "\n",
                                                             encoding="utf-8", newline="\n")
            out["summary"] = (f"worst loss of one {'x'.join(map(str, patches.size))} patch: compliance x "
                              f"{ratio[worst]:.4g} at cell {rows[worst]['corner']} ({len(patches)} cases, "
                              f"{patches.skipped} skipped)")
            return out
        return step

    register("response", "fail_safe_compliance", fail_safe_compliance, types={"size": None, "stride": None,
                                                                             "protect": None})
    register("post", "damage_check", damage_check, types={"size": None, "stride": None, "protect": None,
                                                          "volume": None})
