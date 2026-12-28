"""V04 of the foundation plan: measured data to compare with (``docs/foundations/prereg/FD_V04_measured_data.md``)."""
from __future__ import annotations

import ast
import copy
import datetime
import hashlib
from pathlib import Path

import numpy as np
import pytest
import yaml

from toporlogy.configuration.datasets import check_files, datasets_page, read_datasets, spot_check
from toporlogy.configuration.registry import ConfigError
from toporlogy.execution.cli import main
from toporlogy.optimization.measured_data import data_checksum, read_measured

REPO = Path(__file__).resolve().parents[2]
LIST = REPO / "science" / "datasets.yaml"


@pytest.fixture(scope="module")
def sets():
    return read_datasets(LIST)


def test_ds1_every_family_of_the_plan(sets):
    for family in ("plate modal", "open hole laminate", "cyclic metal", "crack growth", "sandwich bending", "acoustic tube", "aeroelastic"):
        found = [e for e in sets.values() if e.family == family]
        usable = [e.name for e in found if e.state in ("in use", "ready")]
        print(family, usable or [f"blocked: {e.blocker}" for e in found])
        assert usable or (found and all(e.blocker for e in found)), family


def test_ds2_sets_in_use(sets):
    here = {p.parent.relative_to(REPO).as_posix() for p in (REPO / "examples").rglob("source.yaml")}
    used = {e.folder: e for e in sets.values() if e.state == "in use"}
    assert set(used) == here
    for folder, e in used.items():
        d = read_measured(REPO / folder)
        assert len(d) > 2
        raw = yaml.safe_load((REPO / folder / "source.yaml").read_text())
        assert (raw["title"].strip(), raw["link"].strip(), raw["licence"].strip()) == (e.title, e.link, e.licence), e.name
        for t in e.tests:
            text, name = (REPO / "tests" / "toporlogy" / t).read_text(), Path(folder).name
            assert "read_measured" in text and (name in text or name.split("_hole_")[-1] in text), (e.name, t)
    for e in sets.values():
        if ".py:" in e.compare_with and "none yet" not in e.compare_with:
            path, name = e.compare_with.split(":")
            tree = ast.parse((REPO / "src" / "toporlogy" / path).read_text())
            assert name in {n.name for n in tree.body if isinstance(n, ast.ClassDef | ast.FunctionDef)}, e.compare_with


def test_ds3_the_sets_in_the_repository_are_sound(sets):
    for e in sets.values():
        if e.state != "in use":
            continue
        d = read_measured(REPO / e.folder)
        said = spot_check(d)
        print(e.name, len(d), "rows", said)
        assert not [s for s in said if "empty" not in s and "has no result" not in s] and not any("no reason" in s for s in said), e.name
        # no number is missing but that of a test that the source calls invalid, the width of a specimen without a hole and a
        # scatter that the source does not give
        kept = np.array([not any(s.startswith(f"row {i + 1} ") for s in said) for i in range(len(d))])
        for k in d.names[0]:
            empty = np.isnan(d.column(k)) & kept
            assert not empty.any() or "sd" in k or k == "cv" or (k == "width" and (d.column("diameter")[empty] == 0.0).all()), (e.name, k)


def made(folder, rows):
    folder.mkdir()
    (folder / "values.csv").write_text(rows)
    meta = {k: "for a test" for k in ("name", "title", "link", "licence", "read", "acquisition", "split")}
    (folder / "source.yaml").write_text(yaml.safe_dump({**meta, "sha256": data_checksum(folder / "values.csv")}))
    return read_measured(folder)


def test_ds4_what_the_spot_check_finds(tmp_path):
    good = "layup,strength [MPa],sd [MPa],role\nA,500,20,calibration\nB,450,15,validation\n"
    assert spot_check(made(tmp_path / "a", good)) == []
    leak = spot_check(made(tmp_path / "b", good + "A,500,20,validation\n"))
    assert len(leak) == 1 and "rows 1 and 3 are the same, one for calibration and one for validation" in leak[0]
    assert spot_check(made(tmp_path / "c", good + "A,500,20,calibration\n")) == ["rows 1 and 3 are the same"]
    assert "0.0005 (SI) is not a likely value" in spot_check(made(tmp_path / "d", good.replace("strength [MPa]", "strength [Pa]").replace("500", "0.0005").replace("450", "4e8")))[0]
    assert "1 of 2 cells are empty" in spot_check(made(tmp_path / "e", good.replace("450", "")))[0]
    assert spot_check(made(tmp_path / "g", "layup,strength [MPa],sd [MPa],note,role\nA,500,20,,calibration\nB,,,broke in the grip,validation\n")) == [
        "row 2 has no result: broke in the grip"]
    assert "the scatter reaches 80 % of the value" in spot_check(made(tmp_path / "f", good.replace("500,20", "500,400")))[0]


def test_ds5_refusals(tmp_path):
    raw = yaml.safe_load(LIST.read_text())
    one = {"ready": "plate_free_delft", "used": "in625_orientation", "blocked": "sandwich_printed_cores"}
    cases = [("ready", {"licence": "not seen"}, "licence"), ("ready", {"access": "open, licence not seen"}, "access"),
             ("ready", {"kind": "calculation"}, "kind"), ("ready", {"link": "zenodo 7758683"}, "link"),
             ("ready", {"checked": datetime.date(2126, 1, 1)}, "checked"), ("ready", {"checked": "today"}, "checked"),
             ("ready", {"measured": {}}, "measured"), ("ready", {"measured": {"acceleration": "m/sec2"}}, "measured.acceleration"),
             ("ready", {"split": None}, "split"), ("ready", {"uncertainty": ""}, "uncertainty"), ("ready", {"numbers_seen": "some"}, "numbers_seen"),
             ("ready", {"family": "plates"}, "family"), ("ready", {"folder": "examples"}, "folder"), ("ready", {"licance": "CC0"}, "licance"),
             ("used", {"tests": []}, "folder"), ("blocked", {"blocker": "?"}, "blocker"), ("ready", {"files": {"a.zip": {"sum": "md5:12"}}}, "files.a.zip.sum")]
    for kind, change, at in cases:
        bad = copy.deepcopy(raw)
        bad["sets"][one[kind]].update(change)
        p = tmp_path / "list.yaml"
        p.write_text(yaml.safe_dump(bad))
        with pytest.raises(ConfigError) as e:
            read_datasets(p)
        assert [where for where, _ in e.value.errors] == [f"sets.{one[kind]}.{at}"], (change, e.value.errors)
    p.write_text("sets: {}")
    with pytest.raises(ConfigError, match="is required"):
        read_datasets(p)


def test_ds6_downloaded_files(tmp_path):
    raw = yaml.safe_load(LIST.read_text())
    text = b"a file of a data set"
    raw["sets"]["plate_free_delft"]["files"] = {"a.txt": {"sum": "md5:" + hashlib.md5(text).hexdigest()}, "b.txt": {"bytes": len(text)}, "c.txt": {}, "d.txt": {"sum": "sha256:" + "0" * 64},
                                                "e.txt": {"bytes": 3}}
    p = tmp_path / "list.yaml"
    p.write_text(yaml.safe_dump(raw))
    for n in "abde":
        (tmp_path / f"{n}.txt").write_bytes(text)
    assert check_files(read_datasets(p)["plate_free_delft"], tmp_path) == {
        "a.txt": "as listed", "b.txt": "no checksum known", "c.txt": "missing", "d.txt": "other content", "e.txt": "other content"}
    assert main(["datasets", "plate_free_delft", "--file", str(p), "--check", str(tmp_path)]) == 1


def test_ds7_command_and_page(sets, capsys, monkeypatch):
    monkeypatch.chdir(REPO)
    assert main(["datasets"]) == 0
    text = capsys.readouterr().out
    assert all(e.name in text for e in sets.values())
    assert main(["datasets", "cyclic_steel_epfl"]) == 0 and "CC BY 4.0" in capsys.readouterr().out
    assert main(["datasets", "cyclic_steal"]) == 2 and "cyclic_steel_epfl" in capsys.readouterr().err
    assert (REPO / "docs" / "foundation_plan" / "DATASETS.md").read_text(encoding="utf-8") == datasets_page(sets)
