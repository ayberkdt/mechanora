"""P14: does YKN's note core carry a toporlogy evidence chain? One material law from assumption to finite-element use.

Isolated prototype. Needs a clone of https://github.com/ayberkdt/YKN (BSD-3-Clause, standard library only) on
PYTHONPATH. The statements quote the result files of this folder. Nothing here is a new claim: a grounded note says
that the chain of dependencies is complete and current, not that the statement is true.

``--scan <toporlogy>`` adds the counts of ``ykn scan`` (static heuristics: nothing is imported or run) and, next to
them, the number of ``@cite`` decorators in the source, which the scan does not recognise as references.

Usage: PYTHONPATH=<YKN>/src python p14_ykn_traceability.py [--json results/p14.json] [--store results/p14_notes]
       [--scan <toporlogy>]
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

from ykn.memory import dependents, footprint, standing

R = Path(__file__).parent / "results"


def notes() -> list[dict[str, Any]]:
    p01 = json.loads((R / "p01_constitutive_conformance.json").read_text(encoding="utf-8"))
    p10 = json.loads((R / "p10_independent_oracle_neml.json").read_text(encoding="utf-8"))
    p04 = json.loads((R / "p04_newton_robustness.json").read_text(encoding="utf-8"))["mesh refinement (PhysicalJ2)"]
    tan = next(v for k, v in p01["Chaboche"].items() if "tangent" in k and isinstance(v, float))
    neml = max(v["max_rel_difference"] for k, v in p10.items() if k.startswith("Chaboche"))
    fine = [m for m, r in p04.items() if None in r["library"]]
    return [
        {
            "id": "topo.mech.contract",
            "kind": "definition",
            "rev": 1,
            "statement": (
                "A material law maps displacement gradient, committed state and time step to stress, "
                "tangent, energy and trial state; the trial state is committed only when the step converges."
            ),
        },
        {
            "id": "topo.mech.small_strain",
            "kind": "axiom",
            "rev": 1,
            "basis": "assumption",
            "statement": "Strains and rotations are small and the strain splits additively.",
        },
        {
            "id": "topo.mat.af_recovery",
            "kind": "axiom",
            "rev": 1,
            "basis": "assumption",
            "statement": (
                "Each backstress follows the Armstrong-Frederick law. Textbook statement; the original "
                "report was not read, so the basis is an assumption and not a source."
            ),
        },
        {
            "id": "topo.mat.chaboche",
            "kind": "definition",
            "rev": 1,
            "statement": "Von Mises plasticity with m Armstrong-Frederick backstresses and Voce isotropic hardening.",
            "uses": ["topo.mech.contract@1", "topo.mech.small_strain@1", "topo.mat.af_recovery@1"],
        },
        {
            "id": "topo.num.chaboche_update",
            "kind": "method",
            "rev": 1,
            "statement": (
                "Backward Euler with one scalar unknown and the consistent tangent "
                "(toporlogy.core.cyclic_plasticity.Chaboche)."
            ),
            "uses": ["topo.mat.chaboche@1"],
        },
        {
            "id": "topo.obs.p01_tangent",
            "kind": "observation",
            "rev": 1,
            "statement": (
                f"P01: tangent against central differences on a non-proportional path, largest relative "
                f"difference {tan:.1e}."
            ),
        },
        {
            "id": "topo.obs.p10_neml",
            "kind": "observation",
            "rev": 1,
            "statement": f"P10: stresses against NEML 1.5.4 with equal steps, largest relative difference {neml:.1e}.",
        },
        {
            "id": "topo.res.chaboche_update_ok",
            "kind": "result",
            "rev": 1,
            "statement": "The implemented update solves the backward Euler equations of the law in the tested range.",
            "uses": ["topo.num.chaboche_update@1", "topo.obs.p01_tangent@1", "topo.obs.p10_neml@1"],
        },
        {
            "id": "topo.q.cyclic_data",
            "kind": "question",
            "rev": 1,
            "statement": (
                "Does the law with two backstresses describe measured cyclic curves of an aerospace "
                "alloy within their scatter?"
            ),
        },
        {
            "id": "topo.res.ratcheting_margin",
            "kind": "result",
            "rev": 1,
            "statement": "A design margin against ratcheting computed with this law may be used.",
            "uses": ["topo.res.chaboche_update_ok@1", "topo.q.cyclic_data@1"],
        },
        {
            "id": "topo.q.fe_step",
            "kind": "question",
            "rev": 1,
            "statement": "Which Newton start does HistoryProblem need for prescribed displacements?",
        },
        {
            "id": "topo.try.library_loop",
            "kind": "attempt",
            "rev": 1,
            "goal": "topo.q.fe_step@1",
            "outcome": "fail",
            "statement": "Prescribed values written into the first iterate, interior unchanged: rejected on "
            + " and ".join(fine)
            + " H8.",
        },
        {
            "id": "topo.obs.p04_refinement",
            "kind": "observation",
            "rev": 1,
            "statement": "P04: with a tangent predictor every mesh of the refinement study converges.",
        },
        {
            "id": "topo.dec.predictor",
            "kind": "decision",
            "rev": 1,
            "statement": "Propose the tangent predictor for HistoryProblem.step (package P0-1).",
            "uses": ["topo.obs.p04_refinement@1", "topo.try.library_loop@1"],
        },
    ]


def write(store: list[dict[str, Any]], folder: Path) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    for old in folder.glob("*.md"):
        old.unlink()
    for n in store:
        (folder / f"{n['id']}@{n['rev']}.md").write_text(
            "---\n" + json.dumps(n, indent=2) + "\n---\n\nRecorded by p14_ykn_traceability.py.\n", encoding="utf-8"
        )


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", default="")
    ap.add_argument("--store", default=str(R / "p14_notes"))
    ap.add_argument("--scan", default="", help="path of a toporlogy checkout")
    a = ap.parse_args()
    s = notes()
    write(s, Path(a.store))
    p = subprocess.run([sys.executable, "-m", "ykn", "check", "--store", a.store], capture_output=True, text=True)  # noqa: S603
    out: dict[str, Any] = {
        "check": (p.stdout + p.stderr).strip().replace(a.store, Path(a.store).name),
        "check_exit": p.returncode,
    }
    print(out["check"])
    ids = [n["id"] for n in s if n["kind"] in ("result", "decision", "method")]
    out["standing"] = {i: standing(s, i)[0] for i in ids}
    f = footprint(s, "topo.res.chaboche_update_ok")
    out["footprint of chaboche_update_ok"] = {k: v for k, v in f.items() if v}
    s2 = s + [
        {
            **next(n for n in s if n["id"] == "topo.mat.chaboche"),
            "rev": 2,
            "statement": "As revision 1 with static recovery of the backstresses.",
        }
    ]
    out["dependents of the law"] = dependents(s, "topo.mat.chaboche")
    out["standing after a new revision of the law"] = {i: standing(s2, i)[0] for i in ids}
    if a.scan:
        r = subprocess.run(  # noqa: S603
            [sys.executable, "-m", "ykn", "scan", "--json", "--quiet", a.scan], capture_output=True, text=True
        )
        out["scan"] = json.loads(r.stdout)["summary"]
        out["scan"]["cite_decorators_in_source"] = sum(
            line.lstrip().startswith("@cite(")
            for f in Path(a.scan, "src").rglob("*.py")
            for line in f.read_text(encoding="utf-8").splitlines()
        )
    for k, v in out.items():
        if k not in ("check", "check_exit"):
            print(f"{k}: {json.dumps(v)}")
    if a.json:
        Path(a.json).write_text(json.dumps(out, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
