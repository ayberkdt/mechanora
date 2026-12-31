"""The same sections by another program: sectionproperties (Robbie van Leeuwen, MIT licence), record GP_G6_sections.

    python -m venv other && other/bin/pip install sectionproperties
    other/bin/python examples/geometry_program/sections_elsewhere.py docs/olcumler/GP_G6_sections_elsewhere.json

It works out torsion, shear and warping by finite elements of its own on meshes of its own. Nothing of toporlogy is
imported here; the tests compare the numbers. Coordinates (x, y) there are (y, z) here."""
import json
import sys
from importlib.metadata import version

from sectionproperties.analysis import Section
from sectionproperties.pre import Geometry
from shapely import Polygon

SHAPES = {
    "angle": [[(0, 0), (60, 0), (60, 6), (6, 6), (6, 90), (0, 90)]],
    "channel": [[(0, 0), (50, 0), (50, 7), (6, 7), (6, 93), (50, 93), (50, 100), (0, 100)]],
    "I section": [[(-30, 0), (30, 0), (30, 8), (3, 8), (3, 92), (20, 92), (20, 100), (-20, 100), (-20, 92), (-3, 92), (-3, 8), (-30, 8)]],
    "Z section": [[(0, 0), (40, 0), (40, 5), (5, 5), (5, 65), (-35, 65), (-35, 60), (0, 60)]],
    "box of two cells": [[(0, 0), (100, 0), (100, 40), (0, 40)], [(4, 4), (56, 4), (56, 36), (4, 36)], [(60, 4), (94, 4), (94, 36), (60, 36)]],
    "D tube": [[(0, 0), (30, 0), (30, 12), (20, 20), (0, 20)], [(3, 3), (27, 3), (27, 10.5), (18.5, 17), (3, 17)]],
}


def constants(loops: list, size: float) -> dict:
    s = Section(Geometry(Polygon(loops[0], loops[1:])).create_mesh(mesh_sizes=[size]))
    s.calculate_geometric_properties()
    s.calculate_warping_properties()
    ixx, iyy, ixy = s.get_ic()
    asx, asy = s.get_as()
    xs, ys = s.get_sc()
    cx, cy = s.get_c()
    return {"A": s.get_area(), "Iz": iyy, "Iy": ixx, "Iyz": ixy, "J": s.get_j(), "Cw": s.get_gamma(), "ky": asx / s.get_area(), "kz": asy / s.get_area(),
            "centroid": [cx, cy], "shear_centre": [xs, ys], "cells": len(s.elements)}


if __name__ == "__main__":
    out = {"program": f"sectionproperties {version('sectionproperties')}", "shapes": SHAPES,
           "sections": {k: [constants(v, a) for a in (4.0, 1.0)] for k, v in SHAPES.items()}}
    with open(sys.argv[1], "w", encoding="utf-8") as f:
        f.write(json.dumps(out, indent=1) + "\n")
    for k, v in out["sections"].items():
        print(k, v[1])
