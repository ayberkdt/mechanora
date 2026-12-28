# ADR-005: OpenCASCADE through its Python binding is the exact kernel, and it is optional

29 December 2026 · accepted

## Question

Exact faces, edges, projections, distances, repairs and STEP files with assemblies need a CAD kernel. Which one, and how tightly?

## Decision

* The kernel is OpenCASCADE 8 through `cadquery-ocp-novtk` (extra `cad`). It is imported by `toporlogy.cad.kernel` when a call needs it, never when the library is imported. Without it every call that needs it raises `NoCadKernel` with the name of the extra.
* What comes out of the kernel is turned into plain Python data (`toporlogy.cad.model`). Solvers, studies and reports never hold a kernel object.
* gmsh stays the maker of meshes, in its own process, and gets B-rep files. `toporlogy.fem` does not import `toporlogy.cad`.

## What was looked at

| Kernel | Why (not) |
|:---|:---|
| OpenCASCADE, `cadquery-ocp-novtk` 8.0.1 | Whole class library, wheels for Linux, Windows and macOS, no window system; loads in 0.8 s; works beside torch and PARDISO in either order (measured) |
| gmsh's own binding | Hides edges, projections, normals and repairs; the process ends with it when it crashes |
| `pythonocc-core` | No wheels on PyPI |
| `build123d`, `cadquery` | Layers for drawing on the same binding; a second vocabulary of shapes that this library would have to follow |
| FreeCAD as the kernel | Would make a CAD program a requirement for reading a STEP file |
| A kernel of our own | Not credible |

## What follows

* OpenCASCADE is also inside gmsh (the same version, 8.0.1) and inside FreeCAD (7.6.3 in the build that is used here). Agreement between them is agreement of **versions and of callers**, not of independent kernels. Checks that must be independent use closed forms, a reader of the STEP text that has no kernel (`toporlogy.cad.step_text`), triangles, or the finite element codes.
* The binding follows OpenCASCADE's version numbers: a new major version can rename classes. The version is part of every report, and the supported range is `>=7.8,<9`; only 8.0.1 is tested.
