# ADR-006: Where geometry, idealization and exchange live

29 December 2026 · accepted

## Question

The programme proposes five packages (`geometry/`, `interoperability/`, `meshing/`, `reconstruction/`, `design_automation/`) with some fifty folders. The library has twelve packages, a test that fixes who may import whom, and users who import its names.

## Decision

No package is renamed and nothing is moved. Three packages are new, everything else extends what is there:

| Programme | Here | May import |
|:---|:---|:---|
| `geometry/kernel, brep, topology, curves, surfaces, healing, recognition, assembly, parametrization, reverse_engineering` | `toporlogy.cad` (new) | `core`, `references`, `geometry`, `solids` |
| `geometry/implicit` | `toporlogy.geometry`, `toporlogy.solids` (as before) | |
| `geometry/idealization`, `reconstruction/verification`, `design_automation` with CAD | `toporlogy.workflow` (new) | `cad`, the physics, `post`, `optimization` |
| `interoperability/freecad` | `toporlogy.cad.freecad` and the addon in `freecad/Mechanora` | the adapter: `cad`; the addon: nothing of the library, it starts a process |
| `interoperability/step, iges, brep` | `toporlogy.cad.files` | |
| `interoperability/abaqus, calculix, nastran, hdf5` | `toporlogy.exchange` (new) | the physics |
| `interoperability/gmsh, vtk` | `toporlogy.fem.mesh.files`, `toporlogy.fem.mesh.cad` (as before) | |
| `interoperability/fmi` | not done: nothing in the programme uses it | |
| `meshing/*` | `toporlogy.fem.mesh` (as before) | |
| `reconstruction/surface_fitting, topology_recovery, nurbs, feature_preservation` | `toporlogy.cad.reconstruct` | |

## Rules

* `fem` does not import `cad`. A CAD solid reaches the mesh generator as a file; faces are named by the caller.
* `cad` knows nothing of materials beyond a name and a density, nothing of loads, meshes or solvers.
* Exact geometry, triangles, meshes, the physical model, the state of a solver and design variables are different types. Each has its own digest; none holds another by reference, except the physical model its mesh.
* What a kernel says and what somebody concludes from it are different fields (`cad.features`: observation, interpretation).

## Rejected

Following the proposed folders. It would rename public names of a library in use, give two places for meshes, files and signed distances, and put fifty nearly empty folders beside working code. The programme allows this: its names are proposals to be reconciled with what is there.
