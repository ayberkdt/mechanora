# Architecture

What each part of the library holds, what it hands on, and what it does not know. The decisions and what was rejected are in [ADR-005](adr/ADR-005_exact_kernel.md) (kernel), [ADR-006](adr/ADR-006_layers_of_the_program.md) (places), [ADR-007](adr/ADR-007_licences.md) (licences) and [ADR-008](adr/ADR-008_freecad.md) (FreeCAD). The state of every task is in the [master plan](00_MASTER_PLAN.md).

## Eight things that are not each other

| | Type | What it is | Exact? |
|:---|:---|:---|:---|
| Exact geometry | `cad.model.CadPart`, `cad.assembly.CadAssembly` | vertices, edges, wires, faces, shells and solids of a CAD file, as plain data beside the kernel's own object | surfaces are formulas; they meet within the kernel's tolerance (1e-7 mm unless the file says otherwise) |
| Approximate geometry | `geometry.Shape`, triangles (`cad.tessellation`, `post`) | a signed distance or a surface of triangles | within a deviation that is stated and measured |
| Mesh | `fem.mesh.Mesh` | nodes, cells, named faces and regions | within the size of its cells |
| Physical model | `fem.mesh.ElasticModel`, `fem.structure` | supports, loads, materials on a mesh, a shell, a frame or a mixture | as good as its assumptions |
| State | result objects of the solvers | displacements, stresses, modes | within the error of the mesh and of the solver |
| Design variables | studies in `optimization`, `cad.parameters` | numbers with bounds and units | |
| Measurements | `materials.datasets` | data with their source and scatter | |
| Finished geometry | `post`, `cad.reconstruct` | what a design is turned into | compared with the design, then calculated again |

A type of one row never holds an object of another one, except that a physical model holds its mesh. They are joined by **names** (a face, a region, a parameter) and by **digests**.

## Four kinds of answers

Every query of `toporlogy.cad` says how its answer was found:

| Kind | Meaning | Error |
|:---|:---|:---|
| `closed_form` | computed from the formula of a plane, a cylinder, a cone, a sphere, a torus, a line or a circle | rounding |
| `kernel` | computed by the kernel on its surfaces, by its integration or iteration | the kernel's tolerance, or the error that it reports |
| `triangles` | computed on triangles | the largest distance of the triangles from the surface, which is part of the answer |
| `mesh` | computed on finite elements | the size of the cells |

## Who starts whom

```
        toporlogy (one process: numpy, scipy, torch, and OpenCASCADE when a CAD call is made)
          |-- gmsh worker           B-rep file in, mesh out        (fem/mesh/cad_worker.py)
          |-- FreeCADCmd worker     .FCStd copy in, B-rep out      (cad/freecad.py)
          |-- ccx                   .inp in, .frd and .dat out     (execution/calculix.py)

        FreeCAD (its own process, its own Python)
          |-- Mechanora workbench   study as document objects      (freecad/Mechanora)
                |-- python -m toporlogy …   progress as lines, results as files, can be ended at any time
```

A crash or an endless loop of a worker ends the worker. The caller gets an error with the last lines that the worker wrote.

## From a drawing to a report

1. `cad.files` reads the file and says what it did not take over. `cad.findings` says what is wrong with the shapes. Nothing is repaired unless it is asked for (`cad.healing`), and then it is written down.
2. `cad.features` and `cad.identity` give faces names that mean the same face after a change, or say that they cannot.
3. `workflow` makes what the calculation needs: solids, middle surfaces, axes with sections, or a mixture, with an estimate of what that costs.
4. `fem.mesh` makes and judges the mesh. The physical model and the solvers are those of the library.
5. `optimization` changes parameters or densities; `cad.reconstruct` turns a density into a CAD solid.
6. The CAD solid is meshed and calculated again, by us and by another program, before anybody calls the design finished.
7. Every step leaves its inputs, outputs and digests (`workflow.thread`); a change upstream makes everything after it invalid.

## What stays as it was

`toporlogy.geometry`, `toporlogy.solids`, `toporlogy.post`, `fem/mesh/cad.py` and `fem/mesh/files.py` keep their names and meanings. Studies, files and results of earlier versions go on working; the tests of the foundation plan are part of every gate's regression run.
