"""Every entry of an analysis file with its keys, as tables (``examples/analysis/README.md``)::

    python -m toporlogy.configuration.analysis_reference --write examples/analysis/README.md

The keys come from the tables that the reader checks files with, so that the page cannot name others; the sentences are
written here, one for each entry.
"""
from __future__ import annotations

import argparse
from collections.abc import Mapping
from pathlib import Path

from toporlogy.configuration import analysis as A
from toporlogy.configuration.drawings import OUTLINES
from toporlogy.configuration.registry import Param

__all__ = ["reference", "write_reference"]

BEGIN, END = "<!-- reference: begin -->", "<!-- reference: end -->"

SAYS: dict[str, dict[str, str]] = {
    "part": {
        "rectangle": "regular grid of a rectangle; sides `left right bottom top`",
        "box": "regular grid of a box; faces `left right bottom top back front`",
        "drawing": "plane part with a drawn outline, holes, regions inside and named points (`marks`)",
        "extruded": "a drawing pushed up in z; the sides keep their names, the ends are `lower` and `upper`; `layers` "
                    "with own heights and regions make steps",
        "revolved": "a drawing in (radius, z) turned about z; the cuts are `start` and `end`",
        "solid": "shapes joined and cut in order, filled with tetrahedra of one size; `faces` names faces by shapes; "
                 "edges sharper than `sharp` degrees are kept",
        "file": "a mesh from gmsh (.msh), Abaqus or CalculiX (.inp) or a .vtu; `names` renames its sets"},
    "outline": {
        "polygon": "corners in order; `names` of the sides, `radii` of round corners, `corners` names the arcs",
        "rectangle": "sides `bottom right top left` if not named", "circle": "one side",
        "ellipse": "one side; `angle` turns the first axis", "spline": "closed curve through the points",
        "slot": "two half circles about `a` and `b` and two straight sides",
        "path": "`moves`: `{to: [x, y]}` a line; with `centre` (and `clockwise`) or `radius` an arc; with `axes` a "
                "piece of an ellipse; with `spline: [points between]` a curve; each may have a `name`"},
    "support": {
        "fixed": "held in all or in the named components (`x`, `yz`, …)",
        "roller": "held along the normal, free along the face, whatever its shape",
        "springs": "elastic bed, stiffness per area", "point": "holds or springs a reference point"},
    "connection": {
        "tie": "glues two faces whose cells need not fit; `from` is best the smaller or finer one",
        "cyclic": "one sector of a ring: `high` moves like `low`, turned",
        "bolt": "cuts a shank between two regions and pulls the halves together with a force or by a length"},
    "load": {
        "pressure": "against the face; a number or a formula",
        "traction": "force per area as a vector; numbers or formulas",
        "force": "a total force and moment about a point (default: the middle of the face), spread over the face",
        "hydrostatic": "pressure of a fluid with this surface level",
        "bearing": "a pin in a bore: presses on the half that faces the force",
        "gravity": "weight; needs `rho`", "spin": "steady rotation about an axis; needs `rho`",
        "temperature": "a change, a formula, or `from: heat`; needs `alpha`",
        "displacement": "moves a face by given values", "point": "force and moment on a reference point"},
    "boundary": {
        "temperature": "holds the temperature", "convection": "heat `h` (ambient − T) per area",
        "flux": "heat per area into the part"},
    "limit": {
        "stress": "`von_mises`, `max_principal`, `min_principal` or a component; `where` or `region` leave out places "
                  "where the stress has no finite value",
        "displacement": "`size`, `x`, `y` or `z`", "frequency": "number of the mode and its lowest allowed frequency",
        "temperature": "`max`, `min` or `mean`"},
    "result": {
        "displacement": "`take`: `max`, `min` or `mean`", "stress": "as for limits; `at`: the nearest node",
        "reaction": "force and moment of a support", "point": "motion of a reference point",
        "temperature": "`max`, `min` or `mean`"},
    "section": {
        "mesh": "`size` of the cells; `element`: T3, T6, Q4, Q9 in the plane, T4, T10, H8 in space; "
                "`near: {side: size}`: finer there; `growth`: how fast cells become larger away from it; `arc`: "
                "largest angle of a cell on an arc in degrees; `layers` of cells through a thin wall; smallest angle "
                "of the triangles",
        "material": "Young's modulus, Poisson's ratio, density, thermal expansion, yield stress (only compared with "
                    "the result), conductivity; several: `materials: {region: {…}}`",
        "points": "`points: {name: {where: face, at: [x, y, z]}}` carries loads and supports; with `rigid: false` the "
                  "face may deform and the point follows in the mean",
        "heat": "see above; `reference`: the temperature without stress", "source": "heat made per volume",
        "layers": "of an extruded part, from below",
        "solve": "`error` and `peak`: refine until the estimated energy error, and the change of the largest stress "
                 "that the limits ask for, are this small; `method`: auto, direct or iterative",
        "output": "folder of the runs, file for ParaView, HTML page"},
}
HEADS = {
    "part": ("Parts", "`part: {type: …}`, or `parts: {name: {type: …}, …}` with sets `name.side`"),
    "outline": ("Outlines and holes", "inside a drawing"),
    "support": ("Supports", "`supports: [{type: …}]`"),
    "connection": ("Connections", "`connections: [{type: …}]`"),
    "load": ("Loads", "`loads: [{type: …}]`, or load cases `loads: {name: [{type: …}], …}`"),
    "boundary": ("Heat", "`heat: {boundaries: [{type: …}], source, reference}`; faces without an entry are insulated"),
    "limit": ("Limits", "`limits: [{stress: von_mises, upper: …}]`; verdict PASS, FAIL or UNVERIFIED"),
    "result": ("Results", "`results: [{displacement: x, where: …}]`"),
}


def _keys(table: Mapping[str, Param]) -> str:
    def one(p: Param) -> str:
        if p.required:
            return f"**{p.name}**"
        return p.name if p.default in (None, [], "", 0.0) else f"{p.name} = {p.default}"
    return ", ".join(one(p) for p in table.values())


def reference() -> str:
    """The tables as Markdown. Bold keys are needed; the others show their default if they have one."""
    tables = {**A.TABLES, "outline": OUTLINES, "limit": A.LIMITS, "result": A.RESULTS}
    out = ["**Bold** keys are needed, the others may be left out."]
    for kind, (title, how) in HEADS.items():
        out += ["", f"### {title}", "", f"{how}.", "", "| Type | Keys | |", "|---|---|---|"]
        out += [f"| `{name}` | {_keys(keys)} | {SAYS[kind][name]} |" for name, keys in tables[kind].items()]
    out += ["", "### Mesh, material and the rest", "", "| Section | Keys | |", "|---|---|---|"]
    out += [f"| `{name}` | {_keys(keys)} | {SAYS['section'][name]} |" for name, keys in A.SECTIONS.items()]
    return "\n".join(out) + "\n"


def write_reference(path: Path, write: bool = True) -> bool:
    """Put the tables between the two marks of a page. Returns whether they were up to date."""
    text = path.read_text(encoding="utf-8")
    head, rest = text.split(BEGIN)
    new = f"{head}{BEGIN}\n{reference()}{END}{rest.split(END)[1]}"
    if write and new != text:
        path.write_text(new, encoding="utf-8", newline="\n")
    return new == text


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--write", metavar="PAGE", type=Path, required=True)
    print("up to date" if write_reference(p.parse_args().write) else "written")
