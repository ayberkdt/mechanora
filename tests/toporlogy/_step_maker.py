"""STEP files for the tests, made with OpenCASCADE through gmsh in a process of their own::

    <python with gmsh> tests/toporlogy/_step_maker.py NAME FILE.step
"""
from __future__ import annotations

import sys
from math import pi


def cylinder(o):
    o.addCylinder(0, 0, 0, 0, 0, 20, 5)


def plate(o):
    """100 x 60 x 8 with four holes of radius 5."""
    o.cut([(3, o.addBox(0, 0, 0, 100, 60, 8))], [(3, o.addCylinder(x, y, -1, 0, 0, 10, 5)) for x in (20, 80) for y in (15, 45)])


def holed(o):
    """60 x 40 x 10 with one hole of radius 6 in the middle."""
    o.cut([(3, o.addBox(0, 0, 0, 60, 40, 10))], [(3, o.addCylinder(30, 20, -1, 0, 0, 12, 6))])


def octant(o):
    """An eighth of a hollow sphere, radii 10 and 20."""
    ball, _ = o.cut([(3, o.addSphere(0, 0, 0, 20))], [(3, o.addSphere(0, 0, 0, 10))])
    o.intersect(ball, [(3, o.addBox(0, 0, 0, 30, 30, 30))])


def frustum(o):
    o.addCone(0, 0, 0, 0, 0, 12, 8, 4)


def torus(o):
    o.addTorus(0, 0, 0, 20, 5)


def rib(o):
    """A block 40 x 40 x 10 with a wall 40 x 1 x 15 on it."""
    o.fuse([(3, o.addBox(0, 0, 0, 40, 40, 10))], [(3, o.addBox(0, 19.5, 10, 40, 1, 15))])


def sheet(o):
    """40 x 40 x 1."""
    o.addBox(0, 0, 0, 40, 40, 1)


def pinned(o):
    """The plate ``holed`` with a pin that fills its hole and stands out by 5 on both sides."""
    a, _ = o.cut([(3, o.addBox(0, 0, 0, 60, 40, 10))], [(3, o.addCylinder(30, 20, -1, 0, 0, 12, 6))])
    o.addCylinder(30, 20, -5, 0, 0, 20, 6)


def surface(o):
    o.addRectangle(0, 0, 0, 10, 10)


def bracket(o):
    """The part of examples/analysis/cad_bracket.yaml: a foot with four holes, a wall with a bore, a round corner between them."""
    body = [(3, o.addBox(0, 0, 0, 70, 50, 8))]
    body, _ = o.fuse(body, [(3, o.addBox(0, 0, 8, 10, 50, 42))])
    fill, _ = o.cut([(3, o.addBox(10, 0, 8, 6, 50, 6))], [(3, o.addCylinder(16, -1, 14, 0, 52, 0, 6))])
    body, _ = o.fuse(body, fill)
    holes = [(3, o.addCylinder(x, y, -1, 0, 0, 10, 3.5)) for x in (30, 58) for y in (12, 38)]
    o.cut(body, [*holes, (3, o.addCylinder(-1, 25, 32, 12, 0, 0, 9))])


VOLUMES = {"cylinder": pi * 500, "plate": 48000 - 800 * pi, "holed": 24000 - 360 * pi, "octant": pi / 6 * 7000, "frustum": pi * 4 * 112, "torus": 2 * pi ** 2 * 500,
           "rib": 16600.0, "sheet": 1600.0, "pinned": 24000 + 360 * pi}


if __name__ == "__main__":
    import gmsh
    gmsh.initialize(["-noenv"], readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("m")
    globals()[sys.argv[1]](gmsh.model.occ)
    gmsh.model.occ.synchronize()
    gmsh.write(sys.argv[2])
    gmsh.finalize()
