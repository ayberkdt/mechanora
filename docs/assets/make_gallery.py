"""The pictures of the README gallery, drawn from runs of the examples in ``examples/research``.

    python docs/assets/make_gallery.py RUNS        # RUNS/<name> are run folders; a missing one is run first

Needs matplotlib and pyvista. Every number in the captions of the README is in the files of these runs
(``summary.json``, ``damage_check.json``, ``michell_reference.json``).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pyvista as pv
import yaml

from toporlogy.configuration.build import build_setup
from toporlogy.execution.runner import run_setup

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, to_rgb  # noqa: E402

HERE = Path(__file__).resolve().parent
EXAMPLES = HERE.parents[1] / "examples" / "research"
INK, SOLID, MARK = "#191919", "#3c4b5f", "#f47230"
BLUE = LinearSegmentedColormap.from_list("blue", ["#ffffff", "#9cc4f2", "#257de0", "#0d3b73"])      # light to dark
HEAT = LinearSegmentedColormap.from_list("heat", ["#fff4e8", "#fbb27c", "#f47230", "#8a2f06"])


def run(runs: Path, name: str, example: str | None = None, sets: tuple[str, ...] = ()) -> Path:
    d = runs / name
    if not (d / "summary.json").is_file():
        src = EXAMPLES / f"{example or name}.yaml"
        setup = build_setup(yaml.safe_load(src.read_text(encoding="utf-8")), sets)
        run_setup(setup, d, source=src.name, overrides=sets)
    return d


def density(d: Path) -> np.ndarray:
    with np.load(d / "result.npz") as z:
        return np.asarray(z["xphys"], float)


def record(d: Path, name: str) -> dict:
    return json.loads((d / f"{name}.json").read_text(encoding="utf-8"))


def cells(d: Path, name: str, shape: tuple[int, ...]) -> np.ndarray:
    """A point field of ``result.vtu`` (plane grid) averaged to the elements; a vector becomes its length."""
    m = pv.read(d / "result.vtu")
    v = np.asarray(m.point_data[name], float)
    v = np.linalg.norm(v, axis=1) if v.ndim == 2 else v
    p = np.asarray(m.points)[:, :2]
    ij = np.rint((p - p.min(0)) / np.ptp(p, axis=0) * shape[:2]).astype(int)
    g = np.zeros((shape[0] + 1, shape[1] + 1))
    g[ij[:, 0], ij[:, 1]] = v
    return 0.25 * (g[1:, 1:] + g[:-1, 1:] + g[1:, :-1] + g[:-1, :-1])


def figure(ratio: float, n: int = 1) -> tuple[plt.Figure, list[plt.Axes]]:
    fig, ax = plt.subplots(n, 1, figsize=(6.4, 6.4 * ratio * n + 0.12 * (n - 1)), dpi=150)
    axes = list(np.atleast_1d(ax))
    for a in axes:
        a.set_xticks([])
        a.set_yticks([])
        for s in a.spines.values():
            s.set_color("#d8d8d4")
    fig.subplots_adjust(0.005, 0.008, 0.995, 0.992, hspace=0.04)
    return fig, axes


def image(a: plt.Axes, x: np.ndarray, **kw: object) -> None:
    a.imshow(np.swapaxes(x, 0, 1), origin="lower", extent=(0, x.shape[0], 0, x.shape[1]), aspect="equal", **kw)


def solid(a: plt.Axes, x: np.ndarray, color: str = SOLID, alpha: float = 1.0) -> None:
    image(a, np.dstack([np.full(x.shape, c) for c in to_rgb(color)] + [np.clip(x, 0, 1) * alpha]), interpolation="none")


def label(a: plt.Axes, x: float, y: float, text: str, ha: str = "left") -> None:
    a.text(x, y, text, ha=ha, va="center", fontsize=21, color=INK)


def save(fig: plt.Figure, name: str) -> None:
    fig.savefig(HERE / f"gallery_{name}.png", dpi=150, facecolor="white")
    plt.close(fig)


def fail_safe(runs: Path) -> None:
    designs = (run(runs, "nominal", "fail_safe2d", ("objective=compliance",)), run(runs, "fail_safe2d"))
    fig, ax = figure(0.5, 2)
    for a, d in zip(ax, designs, strict=True):
        solid(a, density(d))
        r = record(d, "damage_check")
        w = max(r["cases"], key=lambda c: c["ratio"])
        a.add_patch(plt.Rectangle(w["corner"], *r["size"], fill=False, ec="#c8312f", lw=3.5))
        label(a, 1.2, 15, f"× {w['ratio']:.1f}")
    save(fig, "fail_safe")


def hot_bracket(runs: Path) -> None:
    d = run(runs, "hot_bracket2d")
    x = density(d)
    t = cells(d, "temperature", x.shape)
    fig, ax = figure(0.5)
    image(ax[0], np.where(x > 0.5, t, np.nan), cmap=HEAT, interpolation="none")
    top = record(d, "summary")["constraints"]
    limit = next(c for c in top if c["name"] == "peak_temperature")
    assert limit["value"] <= 1.001                                  # the hottest point is at most 85 degC
    label(ax[0], 1.2, 16, "20 °C")
    label(ax[0], 62.8, 25, "85 °C", "right")
    save(fig, "hot_bracket")


def flow(runs: Path) -> None:
    d = run(runs, "double_pipe2d")
    x = density(d)
    fig, ax = figure(x.shape[1] / x.shape[0])
    image(ax[0], cells(d, "velocity", x.shape), cmap=BLUE, interpolation="bilinear")
    solid(ax[0], x, alpha=0.88)
    save(fig, "double_pipe")
    d = run(runs, "cold_plate2d")
    x = density(d)
    fig, ax = figure(x.shape[1] / x.shape[0])
    image(ax[0], cells(d, "temperature", x.shape), cmap=HEAT, interpolation="bilinear")
    ax[0].contour(np.arange(x.shape[0]) + 0.5, np.arange(x.shape[1]) + 0.5, x.T, [0.5], colors=INK, linewidths=1.6)
    save(fig, "cold_plate")


def michell(runs: Path) -> None:
    d = run(runs, "michell_cantilever2d")
    x, m = density(d), record(d, "michell_reference")
    fig, ax = figure(0.5)
    solid(ax[0], x, "#c3cbd6")
    big = max(b["area"] for b in m["truss"])
    ax[0].add_collection(LineCollection([[b["from"], b["to"]] for b in m["truss"]], colors=MARK,
                                        linewidths=[0.3 + 3.2 * b["area"] / big for b in m["truss"]]))
    label(ax[0], 118.5, 5, f"× {m['ratio']:.2f}", "right")
    save(fig, "michell")


def gyroid(runs: Path) -> None:
    s = pv.read(run(runs, "graded_gyroid3d") / "lattice.stl")
    cut = s.clip(normal=(0, 1, 0), origin=s.center, invert=False)
    c = np.asarray(cut.center)
    p = pv.Plotter(off_screen=True, window_size=(1920, 960))
    p.set_background("white")
    p.add_mesh(cut, color="#8fa3bb", smooth_shading=False, specular=0.25, specular_power=20, ambient=0.25)
    p.camera_position = [tuple(c + np.array([-70.0, -150.0, 70.0])), tuple(c), (0, 0, 1)]
    p.reset_camera(bounds=cut.bounds)
    p.camera.zoom(1.8)
    p.enable_anti_aliasing("ssaa")
    fig, ax = figure(0.5)
    ax[0].imshow(p.screenshot(None, return_img=True), interpolation="antialiased")
    save(fig, "gyroid")


if __name__ == "__main__":
    folder = Path(sys.argv[1] if len(sys.argv) > 1 else "runs/gallery")
    for draw in (fail_safe, hot_bracket, flow, michell, gyroid):
        draw(folder)
