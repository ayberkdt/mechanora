"""The HTML report of a run: complete, self-contained, and with the numbers of the run folder."""
from __future__ import annotations

import base64
import json
import re
import struct
import zlib
from html.parser import HTMLParser
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from toporlogy.configuration.build import build_setup
from toporlogy.execution.cli import main
from toporlogy.execution.report import write_report
from toporlogy.execution.runner import run_setup

VOID = {"meta", "br", "line", "path", "rect", "img", "circle"}


class _Balanced(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.stack: list[str] = []
        self.links: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        self.links += [v for k, v in attrs if k in ("src", "href") and v]
        if tag not in VOID:
            self.stack.append(tag)

    def handle_startendtag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        pass

    def handle_endtag(self, tag: str) -> None:
        if tag not in VOID:
            assert self.stack.pop() == tag


def _run(folder: Path, shape: list[int], post: list[Any], **more: Any) -> dict[str, Any]:
    dim = len(shape)
    c = {"name": "report <test>", "domain": {"type": "box", "shape": shape}, "material": {"E0": 1.0, "nu": 0.3},
         "supports": [{"type": "fixed", "where": {"type": "plane", "axis": "x", "at": "min"}}],
         "load_cases": [{"loads": [{"type": "force", "where": {"type": "point", "at": ["max"] * dim},
                                    "force": [0.0, -1.0, 0.0][:dim]}]}],
         "objective": "compliance", "constraints": [{"response": "volume", "upper": 0.5}], "run": {"max_iter": 6}, "post": post, **more}
    return run_setup(build_setup(c), folder)


def test_plane_report_shows_the_design_and_the_checks(tmp_path: Path) -> None:
    _run(tmp_path / "r", [16, 8], [{"type": "damage_check", "size": 4}, {"type": "michell_reference", "max_nodes": 60}])
    page = write_report(tmp_path / "r").read_text(encoding="utf-8")
    p = _Balanced()
    p.feed(page)
    assert not p.stack and not p.links and "http" not in page and "report &lt;test&gt;" in page
    s = json.loads((tmp_path / "r" / "summary.json").read_text(encoding="utf-8"))
    assert f"{s['objective']:.5g}" in page and "damage_check" in page and "test_gradients.py::test_compliance_single_case" in page
    # the picture is the density, first row = top of the part
    png = base64.b64decode(re.search(r"mask-image:url\(data:image/png;base64,([^)]+)\)", page)[1])
    w, h = struct.unpack(">II", png[16:24])
    data = b"".join(png[m.start() + 4: m.start() + 4 + struct.unpack(">I", png[m.start() - 4: m.start()])[0]]
                    for m in re.finditer(b"IDAT", png))
    a = np.frombuffer(zlib.decompress(data), np.uint8).reshape(h, 1 + 2 * w)[:, 2::2] / 255.0
    with np.load(tmp_path / "r" / "result.npz") as z:
        x = z["xphys"]
    k = w // 16
    assert np.abs(a[::k, ::k] - x.T[::-1]).max() <= 0.51 / 255 and page.count("<rect") == len(
        json.loads((tmp_path / "r" / "damage_check.json").read_text(encoding="utf-8"))["cases"])


def test_space_report_and_the_command(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    _run(tmp_path / "s", [8, 4, 4], [])
    assert main(["report", str(tmp_path / "s"), "--out", str(tmp_path / "page.html")]) == 0
    page = (tmp_path / "page.html").read_text(encoding="utf-8")
    p = _Balanced()
    p.feed(page)
    assert "REPORT" in capsys.readouterr().out and not p.stack and 'class="q2"' in page and "8 × 4 × 4 elements" in page
    assert main(["report", str(tmp_path)]) == 2 and "summary.json" in capsys.readouterr().err


def test_report_names_the_steps_of_the_schedule(tmp_path: Path) -> None:
    _run(tmp_path / "r", [12, 6], [], schedule={"type": "interpolation_continuation", "values": [1, 2.5], "every": 3})
    page = write_report(tmp_path / "r").read_text(encoding="utf-8")
    assert "the curves can jump: exponent p 1, then 2.5 (iteration 4)." in page
    _run(tmp_path / "s", [12, 6], [])
    assert "The schedule" not in write_report(tmp_path / "s").read_text(encoding="utf-8")
