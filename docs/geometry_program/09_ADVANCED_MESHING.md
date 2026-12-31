# Meshes

Records: [GP_G7a_mixed_cells](../foundations/prereg/GP_G7a_mixed_cells.md), [GP_G7b_mesh_report](../foundations/prereg/GP_G7b_mesh_report.md), [GP_G7c_sizes](../foundations/prereg/GP_G7c_sizes.md), [GP_G7d_metric](../foundations/prereg/GP_G7d_metric.md), [GP_G7e_carrying](../foundations/prereg/GP_G7e_carrying.md). Code: `fem.mesh.cells`, `fem.mesh.blocks`, `fem.mesh.mesh_report`, `fem.mesh.splitting`, `fem.mesh.metric`, `fem.mesh.carrying`, `workflow.meshing`.

## Several kinds of cells

`BlockMesh` holds lines, triangles, quadrilaterals, tetrahedra, prisms, pyramids and bricks of the first and second degree with regions and sets; `Mesh` stays for one kind, and with it everything that the library had before. What a cell can do is in the code (`toporlogy.fem.mesh.blocks.cell_support`):

| Cell | stored, `.msh` in and out, `.vtu` out | functions and points of integration | elastic solid (`BlockModel`) | all of `ElasticModel` | shell |
|:---|:---:|:---:|:---:|:---:|:---:|
| L2, L3 | yes | yes | - | - | - |
| T3, Q4 | yes | yes | - | in the plane | yes |
| T6 | yes | yes | - | in the plane | yes |
| Q9 | yes | yes | - | in the plane | - |
| Q8 | yes | yes | - | - (plane parts by `FlatModel`) | - |
| T4, T10, H8 | yes | yes | yes | yes | - |
| W6, W15, W18, P5, P13, P14, H20, H27 | yes | yes | yes | - | - |

Functions as in gmsh to 1e-11, patches to 1e-10, energies as in NGSolve to 1e-10, rates of the theory for every kind and for all together. `BlockModel` takes directions of the material, pressure, temperature, rotation, incompatible modes for bricks and the stiffness by stresses; `FlatModel` is the same for plane parts and bodies of revolution on mixed cells. Triangles for shells are `TriangleShell` and `SixNodeShell` ([GP_G9a_triangle_shell](../foundations/prereg/GP_G9a_triangle_shell.md)). `transition` puts pyramids between bricks and tetrahedra, `swept` pushes a plane mesh along a line or round an axis.

## Sizes from the geometry

```python
from toporlogy.workflow.meshing import mesh_with_layers

pm = mesh_with_layers(part, size=8.0, through=2, cells=3)
for q in pm.plan: print(q)       # 0.75 mm at 2 places between faces 6 7: 1.5 mm between them, 2 layers
for q in pm.layers: print(q)     # 2 layers through 1.5 mm between faces 6 and 7
```

Curvature, walls, narrow places between faces, grooves and ribs give sizes with a reason each. Then the layers are **counted**: the least number of edges of cells between two faces; where there are too few, edges are cut in two and nothing is moved. Six parts, two and three layers: reached between all pairs of faces, checked by 40 000 lines through the walls. For the stress in a narrow place uniform meshes need 21 to 105 times the unknowns; for the energy 1.7 to 1.9 times where the place matters for it and as many where it does not (one missed limit).

## Where a mesh fails

Two faces that meet at a small angle, or lie closer to each other than the bow of an edge, cross in their facets; a face that is mostly a hole comes out with another area. `mesh_part` asks the mesh program again with a quarter of the size at the place that it names, up to `again` times, and `plan` of the answer says what was done. Nothing of the geometry is changed, and the checks of the finished mesh stay. Of the 27 parts of others that had no mesh before, 20 have one with straight cells and 16 with curved ones ([meshed_again.json](meshed_again.json), record [GP_G7f](../foundations/prereg/GP_G7f_finer_where_it_failed.md)).

## Triangles that follow a direction

```python
from toporlogy.fem.mesh.metric import adapt_by_metric

levels = adapt_by_metric(solve, mesh, nodes=2000, p=math.inf)      # dual=... for a goal
```

Second derivatives of the solution give a metric, and edges are cut, merged, turned and moved until they are about one unit long in it. A circular front takes 5.8 to 6.7 times fewer nodes than bisection for the same error of the gradient. In the plane, for linear triangles.

## Fields from mesh to mesh

`carry_field(old, u, new, way)`: values at the nodes, the nearest field that keeps the integral and the first moments (heat, momentum, moment of momentum: 1e-15), or the same within bounds. After forty transfers to and fro a bump has 0.993 of its square by the second way and 0.65 by the first. `carry_cells` for one value per cell, `carry_forces` for forces with the same work. States of plastic parts go with their law by `fem.mesh.transfer.transfer_state`.

## How good a mesh is

```python
from toporlogy.fem.mesh.mesh_report import mesh_report
from toporlogy.workflow.meshing import report_of

print("\n".join(report_of(pm).lines()))                             # every measure, and where the worst cell lies
mesh_report(mesh).require(mean_ratio=0.05, certified=True)            # refuses with the places
```

Mean ratio, scaled Jacobian, condition, edge ratio, skewness, orthogonality, the constant of the interpolation error, a certificate that the determinant is positive everywhere in the cell, and for a CAD part the distance and the tilt of every facet against its own face. Equal to Verdict to 1e-15.

Found on the way: VTK 9.7.3 looks for the longest edge of a brick among six of its twelve; `minDetJac` of gmsh 5.0.0 is not the least determinant of pyramids with 13 and 14 nodes.

## Limits

Mixed meshes carry linear elasticity only. Refinement at contact faces and at crack fronts is by hand or by an error estimate (`fem.mesh.goals`), not from the drawing. Cells that follow a direction do not exist in space.
