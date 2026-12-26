"""Writes the reference files of this folder with gmsh, and gmsh_reference.json with the areas and volumes that gmsh
integrates itself (``python write_with_gmsh.py FOLDER``; the files here come from gmsh 5.0.0). Not a test."""

import json
import sys
from pathlib import Path
import gmsh
import numpy as np

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
rec = {"gmsh": gmsh.__version__, "files": {}}


def integral(dim, tag=-1):
    """Measure of entities by gmsh's Jacobians; the length of a curved side is no polynomial and takes more points."""
    total = 0.0
    types, _, _ = gmsh.model.mesh.getElements(dim, tag)
    for t in types:
        xi, w = gmsh.model.mesh.getIntegrationPoints(t, "Gauss6" if dim == gmsh.model.getDimension() else "Gauss20")
        _, det, _ = gmsh.model.mesh.getJacobians(t, xi, tag)
        total += float((np.abs(np.array(det)).reshape(-1, len(w)) @ w).sum())
    return total


def save(name, versions=(2.2, 4.1), dim=2):
    info = {}
    groups = {}
    for d, tag in gmsh.model.getPhysicalGroups():
        ents = gmsh.model.getEntitiesForPhysicalGroup(d, tag)
        groups[gmsh.model.getPhysicalName(d, tag)] = [d, sum(integral(d, int(e)) for e in ents) if d else len(ents)]
    info["groups"] = groups
    info["measure"] = integral(dim)
    types, tags, nodes = gmsh.model.mesh.getElements(dim)
    info["cells"] = int(sum(len(t) for t in tags))
    info["nodes"] = int(len(np.unique(np.concatenate([np.array(n) for n in nodes]))))
    for v in versions:
        gmsh.option.setNumber("Mesh.MshFileVersion", v)
        f = f"{name}_v{str(v)[0]}.msh"
        gmsh.write(str(out / f))
        rec["files"][f] = info


def start(name):
    gmsh.clear()
    gmsh.model.add(name)
    gmsh.option.setNumber("Mesh.SaveAll", 0)
    gmsh.option.setNumber("Mesh.Binary", 0)


gmsh.initialize()
gmsh.option.setNumber("General.Terminal", 0)
# 1. plate with a hole in two materials, T6 with curved sides, named sides
start("plate")
o = gmsh.model.occ
r1 = o.addRectangle(0, 0, 0, 2, 1)
d = o.addDisk(0.7, 0.5, 0, 0.2, 0.2)
o.cut([(2, r1)], [(2, d)])
r2 = o.addRectangle(2, 0, 0, 1, 1)
o.fragment([(2, r1)], [(2, r2)])
o.synchronize()


def curves(sel):
    return [t for (_, t) in gmsh.model.getEntities(1) if sel(np.array(o.getCenterOfMass(1, t)))]


surf = {round(o.getCenterOfMass(2, t)[0], 3): t for _, t in gmsh.model.getEntities(2)}
left_s, right_s = surf[min(surf)], surf[max(surf)]
gmsh.model.addPhysicalGroup(2, [left_s], 1, "steel")
gmsh.model.addPhysicalGroup(2, [right_s], 2, "aluminium")
gmsh.model.addPhysicalGroup(1, curves(lambda c: abs(c[0]) < 1e-9), 3, "clamped side")
gmsh.model.addPhysicalGroup(1, curves(lambda c: abs(c[0] - 3) < 1e-9), 4, "pulled")
gmsh.model.addPhysicalGroup(1, curves(lambda c: abs(c[0] - 0.7) < 1e-6 and abs(c[1] - 0.5) < 1e-6), 5, "bore")
pts = [t for (_, t) in gmsh.model.getEntities(0) if np.allclose(gmsh.model.getValue(0, t, []), [3, 0, 0])]
gmsh.model.addPhysicalGroup(0, pts, 6, "corner")
gmsh.option.setNumber("Mesh.MeshSizeMax", 0.35)
gmsh.option.setNumber("Mesh.ElementOrder", 2)
gmsh.model.mesh.generate(2)
save("plate_t6")
# 2. the same outline without groups, T3
start("plain")
r1 = o.addRectangle(0, 0, 0, 1, 1)
o.synchronize()
gmsh.option.setNumber("Mesh.ElementOrder", 1)
gmsh.option.setNumber("Mesh.MeshSizeMin", 0.4)
gmsh.option.setNumber("Mesh.MeshSizeMax", 0.5)
gmsh.option.setNumber("Mesh.SaveAll", 1)
gmsh.model.mesh.generate(2)
save("plain_t3")
gmsh.option.setNumber("Mesh.MeshSizeMin", 0)
# 3. quadrilaterals of degree 1 and 2
for order, nm in ((1, "quad_q4"), (2, "quad_q9")):
    start(nm)
    r1 = o.addRectangle(0, 0, 0, 2, 1)
    o.synchronize()
    for c in gmsh.model.getEntities(1):
        gmsh.model.mesh.setTransfiniteCurve(c[1], 5)
    gmsh.model.mesh.setTransfiniteSurface(r1)
    gmsh.model.mesh.setRecombine(2, r1)
    gmsh.model.addPhysicalGroup(2, [r1], 1, "body")
    gmsh.model.addPhysicalGroup(1, curves(lambda c: abs(c[0]) < 1e-9), 2, "left")
    gmsh.option.setNumber("Mesh.ElementOrder", order)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 0)
    gmsh.model.mesh.generate(2)
    save(nm)
# 4. a block with a cylindrical bore, T4 and T10
for order, nm in ((1, "block_t4"), (2, "block_t10")):
    start(nm)
    b = o.addBox(0, 0, 0, 2, 1, 1)
    c = o.addCylinder(1, 0.5, -1, 0, 0, 3, 0.25)
    o.cut([(3, b)], [(3, c)])
    o.synchronize()

    def faces(sel):
        return [t for (_, t) in gmsh.model.getEntities(2) if sel(np.array(o.getCenterOfMass(2, t)))]

    gmsh.model.addPhysicalGroup(3, [t for _, t in gmsh.model.getEntities(3)], 1, "block")
    gmsh.model.addPhysicalGroup(2, faces(lambda c: abs(c[0]) < 1e-9), 2, "back")
    gmsh.model.addPhysicalGroup(2, faces(lambda c: np.allclose(c, [1, 0.5, 0.5], atol=1e-6)), 3, "bore")
    gmsh.option.setNumber("Mesh.ElementOrder", order)
    gmsh.option.setNumber("Mesh.HighOrderOptimize", 2)  # without it one cell at the bore has a negative Jacobian
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.7)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.9)
    gmsh.model.mesh.generate(3)
    save(nm, dim=3)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0)
# 5. bricks
start("brick")
b = o.addBox(0, 0, 0, 2, 1, 1)
o.synchronize()
for c in gmsh.model.getEntities(1):
    gmsh.model.mesh.setTransfiniteCurve(c[1], 3)
for s in gmsh.model.getEntities(2):
    gmsh.model.mesh.setTransfiniteSurface(s[1])
    gmsh.model.mesh.setRecombine(2, s[1])
gmsh.model.mesh.setTransfiniteVolume(b)
gmsh.model.addPhysicalGroup(3, [b], 1, "brick")
gmsh.model.addPhysicalGroup(
    2, [t for (_, t) in gmsh.model.getEntities(2) if abs(o.getCenterOfMass(2, t)[2] - 1) < 1e-9], 2, "roof"
)
gmsh.option.setNumber("Mesh.ElementOrder", 1)
gmsh.model.mesh.generate(3)
save("brick_h8", dim=3)
# 6. what must be refused: 8-node quadrilaterals, mixed cells
start("q8")
r1 = o.addRectangle(0, 0, 0, 1, 1)
o.synchronize()
for c in gmsh.model.getEntities(1):
    gmsh.model.mesh.setTransfiniteCurve(c[1], 2)
gmsh.model.mesh.setTransfiniteSurface(r1)
gmsh.model.mesh.setRecombine(2, r1)
gmsh.option.setNumber("Mesh.ElementOrder", 2)
gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)
gmsh.option.setNumber("Mesh.SaveAll", 1)
gmsh.model.mesh.generate(2)
save("refused_q8", (4.1,))
gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 0)
gmsh.option.setNumber("Mesh.ElementOrder", 1)
start("mixed")
r1 = o.addRectangle(0, 0, 0, 1, 1)
r2 = o.addRectangle(1, 0, 0, 1, 1)
o.fragment([(2, r1)], [(2, r2)])
o.synchronize()
gmsh.option.setNumber("Mesh.SaveAll", 1)
gmsh.option.setNumber("Mesh.MeshSizeMin", 0.6)
gmsh.option.setNumber("Mesh.MeshSizeMax", 0.6)
gmsh.model.mesh.setRecombine(2, 1)
gmsh.model.mesh.generate(2)
save("refused_mixed", (2.2,))
gmsh.finalize()
(out / "gmsh_reference.json").write_text(json.dumps(rec, indent=1, sort_keys=True) + "\n")
for f, i in rec["files"].items():
    print(f, (out / f).stat().st_size, i)
