# Capability audit

Written from `audit.json` and `tasks.json` by `python tests/toporlogy/test_geometry_program.py --write`.

## What there was at `742cc921`

Read in the code and tried on files. The class says how much of the item is there and proven, not how good it is.

| | Item | Class | What there is | What there is not |
|:---|:---|:---|:---|:---|
| A01 | STEP reader | EXISTING_PARTIAL | gmsh in a process of its own reads the solids of a file in millimetres and gives faces with kind, area, centre and radius; the unit of the file is understood | Names of parts in an assembly, levels, repeated parts, placements, colours, materials; edges and anything between faces; a word about what was left out |
| A02 | STEP writer | EXISTING_PARTIAL | Closed triangle surfaces are written as an AP214 solid of planar facets, checked by reading them again with OpenCASCADE | Curved faces, assemblies, names, colours; AP242 |
| A03 | OpenCASCADE | EXISTING_PARTIAL | Only behind gmsh, which hides edges, projections, normals, distances and repairs | Direct access |
| A04 | gmsh | EXISTING_VERIFIED | Meshes of triangles and tetrahedra of first and second degree with sizes near faces, on curves and from a background field; the worker process keeps a crash away from the caller; volume and areas are held to the kernel within 2 % | Hexahedra, prisms, layers near walls, sizes from thickness |
| A05 | STL, PLY, OBJ | EXISTING_PARTIAL | STL is read and written, PLY and OBJ are written; STL can be voxelized | PLY and OBJ cannot be read; no 3MF; no word about holes or wrong normals of a foreign STL |
| A06 | Boundary representation | MISSING | Closed triangle surfaces with checks of edges and components | Vertices, edges, wires, faces, shells and solids with their relations |
| A07 | Meshes from CAD files | EXISTING_VERIFIED | STEP, BREP and IGES through gmsh to T4 and T10 meshes with named faces and bodies | Mixed cells; sizes from features; faces found again after a change |
| A08 | Primitives | EXISTING_VERIFIED | Boxes, balls, capsules, half spaces, polygons, cylinders, prisms, slots, tori, cones, extruded and revolved drawings, by distance or by a bound of it | Exact faces |
| A09 | Booleans | EXISTING_PARTIAL | Union, intersection and difference of implicit shapes by minimum and maximum; the result is a bound of the distance near the joins and not the distance | Booleans that give faces and edges |
| A10 | Signed distances | EXISTING_VERIFIED | Distances of grids with a contract that is tested, opening and closing by balls, redistancing; distance to triangles | Distance to an exact face |
| A11 | Voxels | EXISTING_VERIFIED | Volume fractions of implicit shapes and of closed triangle surfaces, bores along an axis | Bores in other directions |
| A12 | Mesh format | ARCHITECTURAL_LIMITATION | One element type per mesh, 13 types of cells, regions, named facets with sides | Several kinds of cells in one mesh; prisms and pyramids |
| A13 | Names of boundaries and regions | EXISTING_PARTIAL | Names of facets and regions go through files, meshes, refinement and cutting; sides of drawings are found again on every mesh | Names on CAD faces that survive a change of the drawing |
| A14 | Refinement | EXISTING_PARTIAL | Newest-vertex bisection of triangles, sizes from estimated errors for drawn parts, solids and CAD solids | Refinement by direction; sizes from the geometry |
| A15 | Post-processing of designs | EXISTING_VERIFIED | From densities to a closed surface: threshold by volume, exact interfaces put back, smoothing, walls, bodies, overhang, thinnest wall, with a gate for manufacture | Smooth CAD faces |
| A16 | Calculating the finished part again | EXISTING_VERIFIED | Tetrahedra of second degree by gmsh on the finished surface; for meshes the outline is cut out of the cells | The same on a CAD solid with smooth faces, and a way back to the design |
| A17 | Tests of CAD | EXISTING_PARTIAL | Thirteen checks with files that were written here, facet STEP files read by OpenCASCADE | A file that somebody else has drawn; another program than gmsh |
| A18 | Other solvers | EXISTING_PARTIAL | CalculiX calculates whole models that were set up here; meshes go in and out of .inp and .msh | A foreign model with materials, loads and steps; Nastran; a report on what was not understood |
| A19 | Assemblies | EXISTING_PARTIAL | Bodies of a file as regions of one mesh, tied where they touch, contact between named faces, bolts | Levels, instances, meshes of their own, candidates for contact, mass by part |
| A20 | Idealization | MISSING | Shells and frames are entered by hand; faces can be tied to a point with rotations | Middle surfaces, axes and sections from a solid; mixed models |
| A21 | Repairs and simplification | MISSING | Triangle surfaces are cleaned (post/mesh.py) | Everything for a CAD solid |
| A22 | FreeCAD | MISSING | Nothing | Everything |
| A23 | Parameters of a CAD part | MISSING | Outlines and sections in the plane are design variables (optimization/shape_study.py) | A solid |
| A24 | Results and their origin | EXISTING_PARTIAL | Result files carry units, versions and digests of model and study | Digest of the CAD file, dependency of steps, large results by pieces |

### Which kind of geometry each item holds

| Kind | Items |
|:---|:---|
| exact | A03 OpenCASCADE |
| exact in the kernel, a list of numbers here | A01 STEP reader |
| facets | A02 STEP writer |
| implicit | A08 Primitives, A09 Booleans, A10 Signed distances |
| mesh | A04 gmsh, A07 Meshes from CAD files, A12 Mesh format, A14 Refinement, A16 Calculating the finished part again |
| none of its own | A13 Names of boundaries and regions, A17 Tests of CAD, A18 Other solvers, A19 Assemblies, A20 Idealization, A21 Repairs and simplification, A22 FreeCAD, A23 Parameters of a CAD part, A24 Results and their origin |
| triangles | A05 STL, PLY, OBJ, A06 Boundary representation, A15 Post-processing of designs |
| voxels | A11 Voxels |

## What was measured

* Files of known content, read by the reader of `fem/mesh/cad.py`: a plate in millimetres, in inches, as AP203, AP214 and AP242 gives the right volume and seven faces; of a machine with two joints of two plates and a pin each, six bodies called body1 to body6 are left; a hollow ball is right; a box without a lid is refused with "there is no solid body in it"
* 171 STEP files of the FreeCAD library, drawn by lot from its 106 categories: 169 are read, two reach the time limit of 90 s (5.6 and 51 MB); 74 hold several bodies, and in 52 of these none keeps a name; median 7 s for each

## Technical debt

* **STEP reader** (G2.1, G2.3, G3.3): Faces are called face1, face2 by the numbers of the kernel: after a change of the drawing the same name can be another face.
* **STEP writer** (G2.2, G10.3): A design with ten thousand triangles becomes a solid with thousands of faces that a CAD program can open and hardly use.
* **gmsh** (G7.1, G7.2): The 2 % are a guard and not an error estimate.
* **Voxels** (G4.2): find_bores calls a round hole a bore; it does not ask what it is for.
* **Mesh format** (G7.1): Mixed files are refused with a clear sentence.
* **Other solvers** (G9.1, G9.2, G9.3): Keywords of a foreign .inp that are not about the mesh are listed as ignored, and nothing says what that means for the model.

## The tasks by class

| Class | Meaning | Before | Now |
|:---|:---|---:|---:|
| EXISTING_VERIFIED | there, with evidence that does not come from itself | 0 | 69 |
| EXISTING_PARTIAL | part of it is there | 31 | 3 |
| EXISTING_UNVERIFIED | there, without independent evidence | 1 | 0 |
| MISSING | not there | 29 | 0 |
| ARCHITECTURAL_LIMITATION | the present design cannot hold it | 1 | 0 |
| RESEARCH_REQUIRED | nobody has a finished method | 10 | 0 |

| Task | Title | Before | Now | Decision |
|:---|:---|:---|:---|:---|
| G0.1 | Audit of geometry, CAD, meshes and exchange | MISSING | EXISTING_VERIFIED | PASS |
| G0.2 | Decisions: kernel, layers, optional packages, licences | MISSING | EXISTING_VERIFIED | PASS |
| G1.1 | Exact kernel as an optional package | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G1.2 | Canonical topology: vertex, edge, wire, face, shell, solid | MISSING | EXISTING_VERIFIED | PASS |
| G1.3 | Measures and queries on exact geometry | EXISTING_PARTIAL | EXISTING_PARTIAL | PARTIAL |
| G1.4 | From exact to approximate, with the error | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G2.1 | Reading STEP with assemblies, names, units and placements | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G2.2 | Writing CAD and surface files | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G2.3 | What is wrong with a file | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G2.4 | Round trips and other readers | EXISTING_UNVERIFIED | EXISTING_PARTIAL | PARTIAL |
| G2.5 | Files that others have drawn | MISSING | EXISTING_VERIFIED | PASS |
| G3.1 | FreeCAD without its window | MISSING | EXISTING_VERIFIED | PASS |
| G3.2 | Parameters of a FreeCAD document as design variables | MISSING | EXISTING_VERIFIED | PASS |
| G3.3 | Faces that are found again | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G3.4 | A workbench in FreeCAD | MISSING | EXISTING_VERIFIED | PASS |
| G3.5 | Exchange in both directions | MISSING | EXISTING_VERIFIED | PASS |
| G3.6 | Looking into an FCStd file before opening it | MISSING | EXISTING_VERIFIED | PASS |
| G4.1 | How faces meet | MISSING | EXISTING_VERIFIED | PASS |
| G4.2 | Holes, shafts and hollow sections | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G4.3 | Fillets, chamfers, slots, pockets, bosses and ribs | MISSING | EXISTING_VERIFIED | PASS |
| G4.4 | Thin walls, flanges and patterns | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G4.5 | What a feature may mean | MISSING | EXISTING_VERIFIED | PASS |
| G5.1 | Repairs that are written down | MISSING | EXISTING_VERIFIED | PASS |
| G5.2 | Leaving details out | MISSING | EXISTING_VERIFIED | PASS |
| G5.3 | What a detail is worth: a budget of errors | RESEARCH_REQUIRED | EXISTING_VERIFIED | PASS |
| G6.1 | Middle surfaces of thin parts | MISSING | EXISTING_VERIFIED | PASS |
| G6.2 | Axes and sections of slender parts | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G6.3 | Solids, shells and beams in one model | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G6.4 | The simplest model that is good enough | RESEARCH_REQUIRED | EXISTING_VERIFIED | PASS |
| G7.1 | Meshes of several kinds of cells | ARCHITECTURAL_LIMITATION | EXISTING_VERIFIED | PASS |
| G7.2 | Cell sizes from the geometry | EXISTING_PARTIAL | EXISTING_PARTIAL | PARTIAL |
| G7.3 | Cells that follow a direction | MISSING | EXISTING_VERIFIED | PASS |
| G7.4 | Fields from mesh to mesh | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G7.5 | A report on the quality of a mesh | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G8.1 | Assemblies: parts, places, masses | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G8.2 | Which faces may touch | MISSING | EXISTING_VERIFIED | PASS |
| G8.3 | From an assembly to its vibration | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G9.1 | One description of an engineering model | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G9.2 | Abaqus and CalculiX input files | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G9.3 | Nastran bulk data | MISSING | EXISTING_VERIFIED | PASS |
| G9.4 | Results and meshes for other programs | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G10.1 | Surfaces of a design | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G10.2 | Smooth surfaces | MISSING | EXISTING_VERIFIED | PASS |
| G10.3 | A solid that CAD takes | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G10.4 | Faces that must not change | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G10.5 | A reconstruction judged by its mechanics | RESEARCH_REQUIRED | EXISTING_VERIFIED | PASS |
| G11.1 | Parameters of a design | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G11.2 | Derivatives with respect to a CAD parameter | RESEARCH_REQUIRED | EXISTING_VERIFIED | PASS |
| G11.3 | Optimization of a CAD part | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G12.1 | Tolerances | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G12.2 | Surfaces that are not as drawn | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G12.3 | Designs that can be made | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G13.1 | One place for results | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G14.1 | What depends on what | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G14.2 | Reusing what is still true | MISSING | EXISTING_VERIFIED | PASS |
| G15.1 | Time and memory from CAD to result | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G15.2 | Faster where it counts | MISSING | EXISTING_VERIFIED | PASS |
| G16.1 | Levels of evidence | EXISTING_PARTIAL | EXISTING_VERIFIED | PASS |
| G17.1 | Satellite equipment bracket | MISSING | EXISTING_VERIFIED | PASS |
| G17.2 | Composite wing | MISSING | EXISTING_VERIFIED | PASS |
| G17.3 | Bolted assembly | MISSING | EXISTING_VERIFIED | PASS |
| G17.4 | Stiffened thin panel | MISSING | EXISTING_VERIFIED | PASS |
| G17.5 | Sandwich panel and its sound | MISSING | EXISTING_VERIFIED | PASS |
| G17.6 | Shaft and bearings | MISSING | EXISTING_VERIFIED | PASS |
| G17.7 | Topology-optimized part | MISSING | EXISTING_VERIFIED | PASS |
| G17.8 | Part that keeps its strength with its tolerances | MISSING | EXISTING_VERIFIED | PASS |
| R1 | Error-controlled choice of solid, shell and beam | RESEARCH_REQUIRED | EXISTING_VERIFIED | PASS |
| R2 | Reconstruction that keeps the mechanics | RESEARCH_REQUIRED | EXISTING_VERIFIED | PASS |
| R3 | Simplifying geometry for a goal | RESEARCH_REQUIRED | EXISTING_VERIFIED | PASS |
| R4 | Robust optimization of CAD parts | RESEARCH_REQUIRED | EXISTING_VERIFIED | PASS |
| R5 | Derivatives through new meshes and new topology | RESEARCH_REQUIRED | EXISTING_VERIFIED | PASS |
| R6 | Choice of models for large assemblies | RESEARCH_REQUIRED | EXISTING_VERIFIED | PASS |
