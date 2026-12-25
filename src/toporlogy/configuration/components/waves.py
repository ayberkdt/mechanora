"""Component constructors: waves in periodic structures, the design of a cell for a band gap and the report of a
finished cell."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from toporlogy.configuration.helpers import _density
from toporlogy.configuration.registry import BuildContext, register


def _law(ctx: BuildContext, density_ratio: float) -> Any:
    from toporlogy.optimization.dynamics import LinearMass
    if not 0.0 < float(density_ratio) <= 1.0:
        raise ValueError("density_ratio: density where the design is 0 over the one where it is 1, in (0, 1]")
    return LinearMass(ctx.domain, _density(ctx, "waves"), float(density_ratio))


def _phases(given: Any, dim: int, per: int) -> np.ndarray:
    from toporlogy.optimization.band_gap import edges
    if isinstance(given, str):
        if given != "edges":
            raise ValueError('phases: "edges" or a list of phases in units of pi')
        return edges(dim, int(per))
    return np.pi * np.atleast_2d(np.asarray(given, float))


def register_waves() -> None:
    def band_gap(ctx: BuildContext, band: int, density_ratio: float, phases: Any = "edges", per: int = 4,
                 upper: int = 3, p: float = 100.0) -> Any:
        """Relative gap 2(b - a)/(b + a) between the waves below and above band number band of the design as a cell that
        repeats in all directions, a smooth lower bound over the phases (edges of the irreducible zone, per steps
        each, or a list in units of pi). To be maximised: {type: maximize, response: {type: band_gap, ...}}; > 0 is a
        gap at these phases, the post step band_structure proves it for all. density_ratio: density where the design
        is 0 over that where it is 1; the ratio of the moduli is emin_ratio of the interpolation. Two solids: their
        ratios; holes: density_ratio not above emin_ratio. Needs a start that is not uniform (run.start, or a kept
        core) (optimization.band_gap)."""
        from toporlogy.optimization.band_gap import RelativeBandGap
        return RelativeBandGap(ctx.domain, int(band), _law(ctx, density_ratio), float(ctx.material["nu"]),
                               _phases(phases, ctx.domain.dim, per), int(upper), float(p))

    def band_structure(ctx: BuildContext, density_ratio: float, band: int | None = None, bands: int = 8,
                       per: int = 12, tol: float = 0.01, volume: Any = None, threshold: float = 0.5,
                       most: int = 5000) -> Any:
        """Waves of the finished 0/1 design as a periodic cell: the lowest bands along the edges of the irreducible
        zone, and the gap above band number band (default: the widest one on the edges) enclosed over all phases to tol
        of its frequency, with a proof. density_ratio as in band_gap. 0/1 at the threshold, or at a volume: a bound on
        the volume need not be reached when a gap is the aim. most: eigenvalue solutions before the question is left
        open. Writes band_structure.json and band_structure.csv (fem.bloch)."""
        import torch

        from toporlogy.configuration.components.mechanical import _binary
        from toporlogy.fem.bloch import PeriodicCell
        from toporlogy.optimization.band_gap import edges
        law = _law(ctx, density_ratio)

        def step(res: Any, study: Any, folder: Any) -> dict[str, Any]:
            d = study.domain
            x, label = _binary(study, res, volume, threshold)
            xt, act = torch.as_tensor(np.asarray(x, float)), d.active_elements
            E, rho = (f(xt).detach().numpy().ravel()[act] for f in (study.interp, law))
            cell = PeriodicCell.from_grid(d, E, rho, float(ctx.material["nu"]))
            at = np.vstack([edges(d.dim, int(per)), np.zeros((1, d.dim))])
            w = np.stack([cell.bands(p, int(bands)).omega[:int(bands)] for p in at]) / (2.0 * np.pi)
            low, high = w[:, :-1].max(axis=0), w[:, 1:].min(axis=0)
            n = int(np.argmax(2.0 * (high - low) / (high + low))) + 1 if band is None else int(band)
            rec: dict[str, Any] = {"design": label, "phases_over_pi": (at / np.pi).round(6).tolist(),
                                   "bands_hz": w.tolist(), "band": n, "mass": float(rho @ cell.volumes()),
                                   "on_the_edges_hz": [float(low[n - 1]), float(high[n - 1])]}
            try:
                g = cell.gap(n, float(tol), most=int(most))
            except RuntimeError as e:
                rec |= {"open": False, "closed": False, "undecided": str(e), "summary": f"band {n}: {e}"}
            else:
                hz = [[float(v) / (2.0 * np.pi) if np.isfinite(v) else None for v in q] for q in (g.bottom, g.top)]
                rec |= {"highest_below_hz": hz[0], "lowest_above_hz": hz[1], "open": g.open, "closed": g.closed,
                        "relative_width": list(g.width), "solves": g.solves}
                rec["summary"] = (
                    f"no wave between {hz[0][1]:.5g} and {hz[1][0]:.5g} Hz above band {n}, proven for all directions "
                    f"(relative width at least {g.width[0]:.3g})" if g.open else
                    f"bands {n} and {n + 1} overlap" if g.closed else
                    f"no gap wider than {max(g.width[1], 0.0):.2g} above band {n}, not decided at tol {tol}")
            if folder is not None:
                Path(folder, "band_structure.json").write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8",
                                                               newline="\n")
                head = [f"phase_{c}_over_pi" for c in "xyz"[:d.dim]] + [f"f{i + 1}_hz" for i in range(int(bands))]
                rows = [",".join(head)] + [",".join(f"{v:.9g}" for v in (*a / np.pi, *b)) for a, b in zip(
                    at, w, strict=True)]
                Path(folder, "band_structure.csv").write_text("\n".join(rows) + "\n", encoding="utf-8", newline="\n")
            return rec
        return step

    register("response", "band_gap", band_gap, types={"phases": None})
    register("post", "band_structure", band_structure, types={"volume": None, "band": None})
