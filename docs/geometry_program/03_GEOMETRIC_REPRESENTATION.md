# Exact geometry

Package `toporlogy.cad` (extra `cad`: OpenCASCADE through `cadquery-ocp-novtk`). Without the extra everything else of the library works, and a call says in one sentence what to install. Record: [GP_G1_geometry](../foundations/prereg/GP_G1_geometry.md).

## A part

```python
from toporlogy.cad.files import read_cad, write_cad

machine = read_cad("bracket.step")            # an assembly, also when it holds a single part
part = machine.parts["bracket"]
part.volume, part.errors                       # mm³, and how far each number may be off
part.faces[7].kind, part.faces[7].form         # "cylinder"; axis, radius
part.mass(7.85e-9).principal                   # moments, axes, radii of gyration
part.fingerprint                               # changes when the shape changes, not when it is moved
```

A `CadPart` holds plain numbered tuples of vertices, edges, wires, faces, shells and solids beside the kernel's own object. Nothing of the rest of the library sees the kernel.

| Question | Call | How it is answered |
|:---|:---|:---|
| area, volume, centre, inertia | `part.area`, `volume`, `mass()` | formulas for planes, cylinders, cones, spheres and tori with edges that are lines and circles; our own integration on the kernel's surfaces for all others |
| is a point inside, how far is it away | `queries.inside_part`, `nearest_on` | kernel |
| normal and curvature at a face | `queries.at_face` | formulas, or the kernel's derivatives |
| two parts: distance, common volume | `queries.between`, `common_part` | kernel |
| triangles | `tessellation.triangles_of(part, deviation)` | kernel; the largest distance from the surface is measured and part of the answer, and a call that cannot keep it is refused |
| which faces meet, and at what angle | `adjacency` | convex, concave and smooth edges with the interval of the angle along the edge |

## What was found about the kernel

The plain integration of OpenCASCADE is wrong by up to 4e-3 on faces made of splines and by up to 2e-3 on 26 of 45 cylinders with free edges in the files of others. Its adaptive rule gives the area of an extruded ellipse with an error of 1.5e-3 and reports 1.7e-16. Every program that uses its plain rule inherits this, gmsh among them. Our own integration (Gauss points in pieces of the parameter plane, refined where two rules disagree) agrees with closed forms to 1e-13 on the same faces. It gives up after four million values, so that a sliver cannot hold a program for minutes, and then the number carries the larger error.

## What it does not do

No constraints, no history, no drawing in two dimensions: a part is what it is now. How it came to be is in FreeCAD, and [05](05_FREECAD_INTEGRATION.md) is the way there. Distances between parts of thousands of faces take seconds.
