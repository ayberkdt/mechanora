"""Figures of RESULTS.md from the files in ``results/``.

    python research/01_certified_band_gaps/experiments/figures.py
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

RESULTS = Path(__file__).resolve().parents[1] / "results"
INK, SOFT, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": GRID, "axes.labelcolor": SOFT,
                     "xtick.color": SOFT, "ytick.color": SOFT, "text.color": INK, "svg.hashsalt": "e"})


def bare(ax: Any) -> None:
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)


def cost() -> None:
    rows = json.loads((RESULTS / "e1_cost.json").read_text())
    fig, ax = plt.subplots(figsize=(6.4, 3.6), dpi=200)
    for name, label, color in (("slope only", "slope of the bands only", ORANGE),
                               ("DY20, constants of second order", "test of DY20", YELLOW),
                               ("present, phase spread evenly", "present, phase spread evenly", AQUA),
                               ("present, phase where waves are slow", "present", BLUE)):
        p = [(100 * r["tol"], r["solves"]) for r in rows if r["test"] == name and r["solves"]]
        ax.plot(*zip(*p, strict=True), color=color, lw=2, marker="o", ms=5, mec="white", mew=1.0)
        ax.annotate(f"{label}: " + f"{p[-1][1]:,}".replace(",", " "), p[-1], xytext=(8, 0),
                    textcoords="offset points", va="center", fontsize=8.5)
    ax.set(xscale="log", yscale="log", xlim=(4.6, 0.155), ylim=(60, 50000))
    ax.set_xticks([4, 2, 1, 0.5], ["4 %", "2 %", "1 %", "0.5 %"])
    ax.set_yticks([100, 1000, 10000], ["100", "1 000", "10 000"])
    ax.minorticks_off()
    ax.grid(axis="y", color=GRID, lw=0.8)
    ax.set_xlabel("tolerance of the frequency at the edges of the gap")
    ax.set_title("Eigenvalue problems for the proof of one gap, all wave vectors", loc="left", fontsize=10)
    bare(ax)
    fig.tight_layout()
    fig.savefig(RESULTS / "e1_cost.png")


def designs() -> None:
    rows = json.loads((RESULTS / "e4_designs.json").read_text())
    cases = sorted({(r["band"], r["seed"]) for r in rows})
    names = (("edges", "edges of the zone"), ("critical", "critical wave vectors"),
             ("critical, bounds", "critical, bounds of the medium"))
    fig, axes = plt.subplots(1, 3, figsize=(8.6, 3.9), dpi=200, sharex=True, sharey=True)
    for ax, (name, title) in zip(axes, names, strict=True):
        for y, case in enumerate(cases):
            r = next((q for q in rows if (q["band"], q["seed"]) == case and q["variant"] == name), None)
            if r is None or isinstance(r["gap of the medium"], str):
                continue
            seen = r["gap on the edges, mesh" if name == "edges" else "gap at critical phases, mesh"]
            a, b = r["gap of the medium"]
            ax.plot([a, b], [y, y], color=BLUE, lw=4, solid_capstyle="round", zorder=2)
            ax.plot([seen], [y], "o", color=ORANGE, ms=6, mec="white", mew=1.0, zorder=3)
        ax.set_title(title, loc="left", fontsize=9.5)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.set_yticks(range(len(cases)), [f"band {n}, start {s}" for n, s in cases])
        ax.invert_yaxis()
        bare(ax)
    axes[1].set_xlabel("relative width of the gap")
    fig.legend(handles=[plt.Line2D([], [], color=ORANGE, marker="o", ls="", ms=6, label="promised by the design"),
                        plt.Line2D([], [], color=BLUE, lw=4, label="gap of the medium, enclosed for all waves")],
               loc="upper left", ncols=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.09, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(RESULTS / "e4_designs.png")


if __name__ == "__main__":
    cost()
    designs()
