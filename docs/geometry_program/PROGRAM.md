# MECHANORA
# GEOMETRY, CAD/CAE INTEROPERABILITY & DESIGN AUTOMATION PROGRAM
# Advanced Computational Engineering Infrastructure

Repository:
https://github.com/ayberkdt/mechanora

## 0. MISSION

Mechanora is evolving from a topology optimization library into
a comprehensive computational mechanics and multidisciplinary
engineering research framework.

The previous foundation development program focused on:

- Finite element analysis
- Computational solid mechanics
- Nonlinear mechanics
- Structural optimization
- Composite and sandwich materials
- Fracture mechanics
- Fatigue
- Structural dynamics
- Vibroacoustics
- Aeroelasticity
- Thermomechanics
- Multiphysics
- Large-scale numerical solvers
- Verification and validation

The next strategic program shall establish a production-quality,
research-oriented geometric and CAD/CAE infrastructure.

The ultimate objective is to enable a complete computational
engineering workflow:

CAD DESIGN
→ GEOMETRIC UNDERSTANDING
→ PHYSICAL ABSTRACTION
→ MESH GENERATION
→ NUMERICAL SIMULATION
→ MULTIDISCIPLINARY OPTIMIZATION
→ CAD RECONSTRUCTION
→ INDEPENDENT REANALYSIS
→ ENGINEERING VALIDATION

Mechanora shall become capable of working with realistic,
complex engineering components instead of relying primarily
on manually defined academic benchmark geometries.

FreeCAD shall be a major integration target for interactive
and parametric design.

Mechanora shall retain its independence as a numerical and
scientific research library.


## 1. FUNDAMENTAL DEVELOPMENT PRINCIPLES

Before developing any new functionality:

1. Inspect the complete repository.
2. Review all existing architecture documentation.
3. Review the previous 84-task foundation program.
4. Identify existing geometry, mesh, CAD, solver,
   optimization and interoperability implementations.
5. Review current benchmark results and unresolved failures.
6. Identify reusable infrastructure.
7. Do not duplicate existing implementations.
8. Preserve backward compatibility where technically possible.
9. Do not introduce placeholder implementations.
10. Do not report untested functionality as verified.

Classify every proposed development item as:

- EXISTING_VERIFIED
- EXISTING_PARTIAL
- EXISTING_UNVERIFIED
- MISSING
- ARCHITECTURAL_LIMITATION
- RESEARCH_REQUIRED

An existing function is not automatically equivalent to
a complete engineering capability.

For every new implementation:

- Establish a mathematical or engineering specification.
- Document assumptions and limitations.
- Identify relevant literature and official documentation.
- Define acceptance criteria before execution.
- Implement numerical verification.
- Perform regression testing.
- Record failed criteria without hiding them.
- Provide reproducible examples.

Do not modify acceptance criteria after observing results
unless the original criterion is mathematically incorrect.
Document every such modification.

The objective is not maximum feature count.

The objective is scientifically credible, interoperable,
robust and extensible computational engineering software.


## 2. ARCHITECTURAL DESIGN

Design a modular architecture around the following conceptual
subsystems.

These are proposed responsibilities, not mandatory directory
names. Reconcile them with the current architecture.

mechanora/
    geometry/
        kernel/
        brep/
        topology/
        curves/
        surfaces/
        implicit/
        healing/
        recognition/
        idealization/
        assembly/
        parametrization/
        tolerances/
        reverse_engineering/

    interoperability/
        freecad/
        step/
        iges/
        brep/
        abaqus/
        calculix/
        nastran/
        gmsh/
        vtk/
        hdf5/
        fmi/

    meshing/
        surface/
        volume/
        hybrid/
        adaptive/
        anisotropic/
        high_order/
        quality/
        remeshing/
        transfer/

    reconstruction/
        surface_fitting/
        topology_recovery/
        nurbs/
        feature_preservation/
        manufacturing/
        verification/

    design_automation/
        parametric/
        sensitivity/
        multidisciplinary/
        robust_design/
        inverse_design/
        studies/

Maintain a clear boundary between:

- Exact CAD geometry
- Approximate geometry
- Computational mesh
- Physical model
- Solver state
- Optimization parameters
- Experimental data
- Postprocessed geometry

Do not allow these representations to become
unnecessarily coupled.


## 3. PROGRAM G0 — ARCHITECTURAL AUDIT

Perform a complete technical audit of the existing
CAD and geometry infrastructure.

Inspect at minimum:

- Existing STEP readers and writers
- OpenCASCADE integration
- Gmsh integration
- STL/PLY/OBJ workflows
- B-rep approximations
- Existing CAD meshing
- Geometry primitives
- Boolean operations
- Existing SDF infrastructure
- Voxel representations
- General mesh format
- Named boundary and region management
- Mesh refinement
- Existing optimization postprocessing
- Geometric reanalysis
- Current CAD-related tests
- Known interoperability limitations

Produce:

- GEOMETRY_ARCHITECTURE.md
- CAD_CAPABILITY_MATRIX.md
- INTEROPERABILITY_AUDIT.md
- GEOMETRY_TECHNICAL_DEBT.md
- GEOMETRY_DEVELOPMENT_PLAN.md
- Machine-readable audit.json

Establish a dependency graph for all subsequent program gates.

Do not begin major architecture changes before completing
this audit.


## 4. PROGRAM G1 — CANONICAL GEOMETRIC REPRESENTATION

Implement or consolidate a robust internal representation
for engineering geometry.

Support:

- Vertices
- Edges
- Wires
- Faces
- Shells
- Solids
- Compound objects
- Assemblies
- Local coordinate systems
- Geometric transformations
- Material regions
- Named geometric entities

Represent topology separately from tessellated geometry.

Establish explicit relationships:

Vertex → Edge → Wire → Face → Shell → Solid → Assembly

Support geometric queries including:

- Point containment
- Point projection
- Closest point
- Signed distance
- Surface normal
- Tangent direction
- Surface curvature
- Principal curvatures
- Geometric adjacency
- Bounding boxes
- Intersection detection
- Minimum separation
- Area and volume
- Centroid
- Mass properties
- Inertia tensor

Where possible use exact CAD kernel operations.

For approximate operations, quantify the approximation error.

Distinguish between:

- Exact geometry
- Kernel-tolerance geometry
- Tessellated approximation
- Discrete mesh approximation

Implement dimensional consistency and explicit units.


## 5. PROGRAM G2 — ADVANCED CAD IMPORT AND EXPORT

Develop a comprehensive CAD interoperability layer.

Priority formats:

P0:
- STEP AP203/AP214/AP242 supported subsets
- OpenCASCADE BREP
- STL

P1:
- IGES
- FreeCAD FCStd through supported FreeCAD APIs
- OBJ
- PLY

P2:
- 3MF
- Additional open engineering geometry formats
  where justified

Do not claim complete format-standard conformance if only
a subset is implemented.

For CAD import:

- Preserve exact geometric surfaces where available.
- Preserve solid and assembly relationships.
- Preserve part names.
- Preserve supported metadata.
- Preserve units.
- Preserve transformations.
- Preserve supported material associations.
- Preserve available surface identifiers.
- Preserve coordinate systems.
- Report unsupported content.

Support STEP files with:

- Single solids
- Multiple solids
- Compound geometry
- Nested assemblies
- Repeated instances
- Transformed components
- Thin-walled parts
- Internal cavities
- Curved surfaces
- Complex trimmed surfaces

Establish robust import diagnostics.

Detect:

- Open shells
- Invalid solids
- Self-intersections
- Duplicate faces
- Degenerate edges
- Non-manifold topology
- Small geometric gaps
- Inconsistent orientations
- Unsupported entities
- Inconsistent units

Never silently repair topology in a manner that may
change engineering behavior.

All substantial repairs shall be documented.

Validate against independent CAD kernel measurements:

- Volume
- Surface area
- Centroid
- Inertia
- Component count
- Connected components
- Surface deviation
- Assembly transformations

Implement CAD round-trip testing:

CAD → Mechanora → CAD → Independent CAD reader

A file opening successfully is not sufficient evidence
of geometric correctness.


## 6. PROGRAM G3 — FREECAD INTEGRATION

FreeCAD shall become a first-class optional design
environment for Mechanora.

Mechanora must continue functioning without FreeCAD
installed.

Do not embed the entire FreeCAD application into the
Mechanora core.

Instead, design a clean integration architecture.

Potential layers:

1. Headless FreeCAD adapter
2. FreeCAD document bridge
3. Parametric geometry interface
4. Engineering metadata interface
5. FreeCAD workbench
6. Mechanora solver interface
7. Result visualization interface

Review official FreeCAD documentation, source code and
version-specific API behavior.

Select and document supported FreeCAD versions.

Do not invent unsupported APIs.

### G3.1 — Headless FreeCAD Integration

Develop an optional adapter capable of invoking a supported
FreeCAD Python environment or executable.

Support:

- Opening FCStd documents
- Inspecting document objects
- Recomputing parametrized models
- Extracting Part and PartDesign geometry
- Exporting B-rep and STEP
- Reading geometric properties
- Reading transformations
- Reading supported assembly information
- Reading supported parameter expressions
- Saving modified document copies

Provide:

- Dependency detection
- Version detection
- Capability detection
- Timeout control
- Structured error reporting
- Process isolation where appropriate
- Explicit execution policies

Do not automatically execute untrusted macros, expressions
or embedded executable content from imported documents.

Treat FCStd files from external sources as untrusted input.

### G3.2 — Parametric FreeCAD Design Bridge

Enable Mechanora to use FreeCAD design parameters as
optimization variables.

Examples:

- Wall thickness
- Hole diameter
- Fillet radius
- Rib thickness
- Rib spacing
- Extrusion distance
- Sketch dimensions
- Bracket dimensions
- Flange thickness
- Shell dimensions
- Wing structural dimensions
- Frame section dimensions

Implement parameter discovery and explicit parameter binding.

Support FreeCAD spreadsheets or equivalent supported
parameter interfaces where appropriate.

Example workflow:

FreeCAD document
→ discover exposed design variables
→ modify design variables
→ recompute CAD
→ validate geometry
→ generate computational mesh
→ run Mechanora analysis
→ evaluate constraints
→ calculate objective
→ propose new design
→ update FreeCAD document

Support:

- Design variable bounds
- Parameter units
- Dependent parameters
- Parameter expressions
- Geometric feasibility constraints
- Invalid geometry handling
- Recompute failure handling
- Reproducible parameter snapshots
- Design history

Never silently overwrite original user CAD files.

### G3.3 — Persistent Geometric Referencing

Implement a robust strategy for referencing:

- Loaded surfaces
- Fixed supports
- Bolt-hole surfaces
- Contact interfaces
- Material regions
- Acoustic boundaries
- Aerodynamic interfaces

Simple identifiers such as Face1 or Face17 are not
sufficient across arbitrary geometry modifications.

Investigate and implement geometric identity mechanisms
using combinations of:

- Persistent identifiers
- Geometric signatures
- Topological adjacency
- Surface type
- Surface area
- Surface centroid
- Principal dimensions
- Curvature
- Relative geometric relationships

Provide explicit confidence or ambiguity reporting.

Under topology-changing operations, require user
confirmation or reject the binding when unique geometric
identity cannot be established.

A load must never be silently transferred to an
unrelated face.

### G3.4 — FreeCAD Workbench

Develop an optional Mechanora Workbench for FreeCAD.

The workbench shall focus on engineering functionality,
not duplicating the FreeCAD design interface.

Initial workbench capabilities:

- Create Mechanora study
- Select geometry or assembly
- Select material
- Define fixed supports
- Define forces and pressures
- Define contact interfaces
- Define thermal conditions
- Define mesh settings
- Create named geometry groups
- Launch Mechanora solver
- Inspect solver progress
- Inspect validation warnings
- Import simulation results
- Visualize deformed geometry
- Visualize stress and displacement
- Visualize temperature
- Visualize vibration modes
- Visualize topology optimization density
- Import reconstructed optimized geometry

Advanced capabilities:

- Parameter studies
- Parametric optimization
- Modal optimization
- Buckling optimization
- Fatigue-oriented optimization
- Thermomechanical optimization
- Aeroelastic optimization
- Acoustic optimization
- Robust design studies
- Multidisciplinary studies

Provide asynchronous solver execution.

The FreeCAD GUI must not become unresponsive during
long-running Mechanora computations.

Provide cancellation, logging and recovery.

Mechanora's solver must remain usable independently
through Python and CLI.

### G3.5 — Bidirectional Model Exchange

Support both directions:

FreeCAD → Mechanora

Mechanora → FreeCAD

FreeCAD to Mechanora:

- Geometry
- Parameters
- Named regions
- Transformations
- Supported materials
- Supported load definitions
- Supported boundary conditions
- Mesh data

Mechanora to FreeCAD:

- Updated geometry
- Optimized design parameters
- Reconstructed CAD
- Deformed geometry
- Field results
- Engineering reports
- Design iteration history

Explicitly distinguish native FreeCAD FEM data from
Mechanora-specific study data.

Use supported conversion mechanisms and document
all semantic differences.

Validate each supported transfer path.

Do not treat visually similar results as equivalent
without numerical checks.


## 7. PROGRAM G4 — GEOMETRIC FEATURE RECOGNITION

Develop an advanced geometric feature extraction engine.

Automatically identify candidate engineering features:

- Through holes
- Blind holes
- Countersunk holes
- Counterbores
- Slots
- Pockets
- Fillets
- Chamfers
- Ribs
- Bosses
- Flanges
- Thin walls
- Cylindrical shafts
- Hollow sections
- Internal cavities
- Repeated geometric patterns

Extract relevant dimensions:

- Radius
- Diameter
- Depth
- Width
- Local thickness
- Surface orientation
- Feature direction
- Relative positions
- Spacing

Develop recognition using:

- B-rep topology
- Analytic surface classification
- Geometric adjacency graphs
- Curvature
- Geometric constraints
- Spatial reasoning

Characterize confidence.

Do not classify every cylindrical surface as a bolt hole.

Distinguish geometric observations from engineering
interpretations.

Example:

Observation:
Two aligned cylindrical surfaces have matching diameters.

Interpretation:
They may define a mechanical fastener interface.

The interpretation shall not be treated as confirmed
without sufficient model information.

Applications:

- Automatic contact candidate generation
- Automatic bolt placement suggestions
- Local mesh refinement
- Stress concentration identification
- Manufacturing-aware design
- Reduced-order geometry generation
- Structural abstraction
- CAD reconstruction


## 8. PROGRAM G5 — GEOMETRIC HEALING AND DEFEATURING

Implement controlled geometric repair and simplification.

Support:

- Duplicate entity removal
- Small gap detection
- Sewing compatible surfaces
- Degenerate edge handling
- Sliver face detection
- Small surface detection
- Short edge detection
- Shell orientation correction
- Non-manifold detection
- Controlled solid reconstruction

Develop engineering-aware defeaturing.

Possible operations:

- Suppressing very small fillets
- Removing nonstructural markings
- Removing insignificant geometric details
- Collapsing narrow regions
- Removing unnecessary holes
- Simplifying curved features

Do not remove features solely because they are small.

A small hole or fillet may dominate:

- Fatigue life
- Crack initiation
- Local stress
- Fluid leakage
- Acoustic transmission
- Contact behavior

Defeaturing shall therefore support:

- Analysis-aware criteria
- Local geometric sensitivity
- Estimated error contribution
- User-defined protected features
- Adaptive geometric detail levels

Develop a geometric simplification error budget.

Separate:

- Geometry approximation error
- Mesh discretization error
- Constitutive model error
- Solver error
- Model idealization error

Validate on stress concentration, buckling, vibration
and fatigue-sensitive benchmark problems.


## 9. PROGRAM G6 — AUTOMATIC STRUCTURAL IDEALIZATION

This is a strategically important research direction.

Develop algorithms that convert detailed CAD solids
into efficient structural representations.

### G6.1 — Midsurface Extraction

Support thin-walled CAD geometry.

Investigate:

- Opposing surface identification
- Local thickness estimation
- Offset surface construction
- Median surface construction
- Medial axis and medial surface approaches
- Skeletonization
- Variable thickness extraction

Generate:

- Structural midsurfaces
- Thickness fields
- Shell normals
- Material orientation fields
- Physical offsets
- Regions requiring solid treatment

Handle:

- Curved panels
- Cylindrical shells
- Conical shells
- Aircraft skins
- Brackets
- Stiffened panels
- Composite laminates
- Sandwich structures

Quantify where shell assumptions are invalid.

### G6.2 — Beam and Frame Extraction

Extract structural beam models from appropriate CAD
components.

Support:

- Axis extraction
- Cross-section identification
- Variable cross-sections
- Area
- Second moments of area
- Polar moment
- Torsional constants
- Shear area
- Section orientation
- Section offsets

Handle:

- Rods
- Spars
- Frames
- Tubes
- Trusses
- Structural lattices
- Stiffeners

Do not assume that polar moment equals torsional
constant for arbitrary sections.

### G6.3 — Hybrid Structural Models

Allow a single engineering model to combine:

- Solid finite elements
- Shell elements
- Beam elements
- Rod elements
- Springs
- Concentrated masses
- Rigid connections
- Constraint equations

Implement or extend:

- Beam-to-shell coupling
- Shell-to-solid coupling
- Beam-to-solid coupling
- Mortar interfaces
- Nonconforming interfaces
- Compatible constraint transformations

Verify:

- Force transfer
- Moment transfer
- Energy consistency
- Patch tests
- Rigid body modes
- Modal accuracy
- Absence of artificial constraints
- Absence of artificial stiffness

### G6.4 — Error-Controlled Model Idealization

Develop a framework to compare:

- Detailed 3D model
- Shell representation
- Beam representation
- Hybrid representation
- Reduced-order representation

Compare:

- Compliance
- Displacements
- Strain energy
- Reaction forces
- Natural frequencies
- Buckling loads
- Contact forces
- Fatigue-relevant stresses
- Thermal deformation

Develop automatic indicators to determine where
local model enrichment is necessary.

Investigate optimization of computational model
complexity under a prescribed error tolerance.

Treat this as a possible original scientific
research program.


## 10. PROGRAM G7 — ADVANCED MESH INFRASTRUCTURE

The current single-element-type limitations shall be
audited and addressed through a justified architecture.

### G7.1 — Mixed and Hybrid Meshes

Design a general mesh representation supporting
multiple element blocks.

Support where implemented and verified:

- Triangles
- Quadrilaterals
- Tetrahedra
- Hexahedra
- Prisms
- Pyramids
- Beam elements
- Shell elements
- Higher-order elements

Distinguish:

- Mesh storage support
- Mesh import support
- Numerical integration support
- Physical element formulation support
- Solver support

A mesh reader accepting an element does not mean
the element has a verified FE formulation.

Develop region-specific element formulations.

Preserve compatibility with existing Mesh-based code
through adapters or controlled migration.

### G7.2 — Geometry-Conforming Meshing

Improve:

- Curvature-based refinement
- Proximity refinement
- Local thickness refinement
- Feature-based refinement
- Contact interface refinement
- Crack-front refinement
- High-stress region refinement
- High-order curved element generation

Provide mesh-size fields derived from CAD features.

### G7.3 — Anisotropic Adaptive Meshing

Investigate:

- Hessian-based adaptation
- Metric tensor fields
- Directional error estimation
- Goal-oriented adaptation
- Stress-gradient-based refinement
- Eigenmode-based refinement
- Acoustic wavelength resolution
- Thermally driven refinement

Respect geometric interfaces and protected features.

### G7.4 — Remeshing and Field Transfer

Develop robust transfer of:

- Displacement
- Temperature
- Velocity
- Acceleration
- Stress
- Strain
- Plastic strain
- Damage history
- Internal variables
- Design density

Investigate:

- Conservative projection
- L2 projection
- Mortar transfer
- Constraint-preserving transfer
- Energy-aware transfer

Quantify:

- Conservation errors
- Projection errors
- History variable violations
- Transfer-induced artificial energy

### G7.5 — Mesh Quality and Robustness

Develop comprehensive quality assessment.

Include:

- Scaled Jacobian
- Aspect ratio
- Skewness
- Orthogonality
- Element orientation
- Condition measures
- Curvature conformity
- Approximation quality

Reject invalid elements.

Do not silently replace invalid meshes with unrelated
lower-fidelity representations.

Provide detailed mesh quality reports and spatial
identification of problematic elements.


## 11. PROGRAM G8 — ASSEMBLY MODELING

Develop a canonical assembly representation.

Support:

- Nested assemblies
- Component instances
- Repeated components
- Local and global transforms
- Component-level materials
- Independent meshes
- Shared and non-shared interfaces
- Component identification
- Hierarchical geometry

Develop automatic contact candidate detection.

Investigate:

- Spatial acceleration structures
- Bounding volume hierarchies
- Surface proximity
- Gap distributions
- Interference detection
- Intersection volume
- Interface normal consistency

Support candidate identification for:

- Bonded interfaces
- Sliding contact
- Bolted joints
- Welded joints
- Adhesive joints
- Press fits
- Bearings
- Springs
- Hinges

Separate candidate generation from physical
boundary-condition assignment.

Geometry alone is not sufficient to determine
the physical behavior of a joint.

Enable component-level reduction and assembly-level
structural dynamics.

Reuse existing Craig–Bampton and modal reduction
infrastructure where applicable.

Provide assembly mass and inertia calculations.

Demonstrate on:

- Satellite equipment panel
- Bolted bracket assembly
- Stiffened composite panel
- Shaft and bearing assembly
- Wing spar and rib assembly


## 12. PROGRAM G9 — GENERAL CAE INTEROPERABILITY

Move beyond mesh-only exchange.

Develop a canonical engineering model schema.

The schema shall represent supported:

- Geometry
- Nodes
- Elements
- Element formulations
- Sections
- Materials
- Composite layups
- Coordinate systems
- Boundary conditions
- Loads
- Load histories
- Contact definitions
- Constraint equations
- Analysis procedures
- Solver settings
- Units
- Results

Establish a versioned serialization format.

Provide model validation before execution.

Develop staged import/export adapters for:

- Abaqus INP
- CalculiX INP
- Nastran BDF
- Gmsh MSH
- Appropriate Code_Aster-compatible workflows
- VTK/VTU
- XDMF/HDF5
- FreeCAD FEM-supported exchange mechanisms

Implement import support by explicit keyword
and semantic coverage.

Generate machine-readable compatibility reports:

- Fully supported
- Approximately supported
- Recognized but unsupported
- Unrecognized
- Requires user decision

Do not silently ignore unsupported solver keywords.

Provide round-trip tests.

Compare independently solved models where equivalent
physical formulations exist.

For each supported adapter demonstrate:

1. Original external model
2. Imported Mechanora model
3. Mechanora numerical result
4. Independent external solver result
5. Exported model
6. Reimported model
7. Numerical and semantic comparison


## 13. PROGRAM G10 — CAD RECONSTRUCTION

This is another strategically important
research direction.

Develop a geometry reconstruction system that converts
optimization outputs into engineering CAD models.

Existing approximate or faceted STEP export must
not be represented as equivalent to smooth,
engineering-grade B-rep reconstruction.

### G10.1 — Surface Extraction

Investigate and improve:

- Marching cubes
- Marching tetrahedra
- Dual contouring
- Implicit surface extraction
- Signed distance reconstruction
- Feature-preserving smoothing
- Adaptive surface sampling
- Surface simplification

Quantify:

- Volume error
- Surface deviation
- Topological changes
- Connectivity changes
- Minimum thickness violations

### G10.2 — Smooth Surface Reconstruction

Investigate:

- B-spline fitting
- NURBS fitting
- Surface segmentation
- Quad-dominant surface layouts
- Analytic surface recognition
- Patch boundary reconstruction
- Surface continuity
- Curvature regularization

Support appropriate continuity targets between patches:

- G0
- G1
- G2

Investigate exact recovery of:

- Planar faces
- Cylindrical surfaces
- Conical surfaces
- Spherical surfaces
- Original interface surfaces
- Bolt holes
- Machining surfaces

### G10.3 — Valid B-rep Construction

Generate valid engineering solids from fitted surfaces.

Require:

- Watertightness
- Valid shell orientation
- No self-intersections
- Valid topology
- No unintended disconnected bodies
- Consistent units
- Valid trimmed surfaces

Validate using an independent CAD reader.

### G10.4 — Feature-Preserving Reconstruction

Preserve protected features:

- Supports
- Load interfaces
- Bolt holes
- Contact faces
- Assembly interfaces
- Minimum wall thickness
- Required manufacturing surfaces
- Functional cavities

Provide protected geometry constraints during fitting.

### G10.5 — Physics-Aware Reconstruction

Do not optimize surface-fit error alone.

A geometrically accurate reconstruction may exhibit
poor mechanical performance.

Evaluate reconstructed CAD using:

- Compliance
- Maximum stress
- Stress concentration
- Natural frequencies
- Buckling loads
- Fatigue indicators
- Thermal response
- Acoustic response
- Manufacturing constraints

Investigate a coupled objective involving:

- Geometric reconstruction error
- Mechanical performance error
- Manufacturing complexity
- Surface smoothness
- CAD model complexity

Establish a feedback loop:

Optimized density or implicit design
→ CAD reconstruction
→ Independent remeshing
→ Physical analysis
→ Constraint evaluation
→ Geometry correction
→ Final verification

Do not report an optimized design as successful
until the reconstructed geometry has been reanalyzed.

Develop performance-preserving reconstruction as
a potential publication-grade research program.


## 14. PROGRAM G11 — PARAMETRIC AND DIFFERENTIABLE CAD

Develop a general design parameter framework.

Supported parameter categories:

- Dimensions
- Positions
- Angles
- Thicknesses
- Radii
- Cross-sections
- Material region assignments
- Composite parameters
- Primitive shapes
- Surface control points
- Assembly positions

Establish:

Geometry θ
→ Mesh θ
→ Physical model θ
→ State solution θ
→ Objective and constraints

Investigate:

- Finite-difference geometric sensitivities
- Complex-step differentiation where valid
- Analytic shape derivatives
- Adjoint shape sensitivities
- Mesh deformation
- Implicit surface differentiation
- Automatic differentiation on compatible operations
- Surrogate-based geometry optimization

Do not assume that arbitrary CAD kernel operations
are differentiable.

Explicitly handle:

- Topology changes
- Feature disappearance
- Boolean operation discontinuities
- Remeshing discontinuities
- Invalid geometries
- Non-smooth response functions
- Mode switching

Verify sensitivities through:

- Taylor remainder tests
- Independent finite differences
- Analytic solutions
- Mesh convergence
- Directional derivative tests

Integrate with existing optimization algorithms.

Develop:

- Parametric shape optimization
- Size optimization
- Feature optimization
- Multi-component optimization
- Assembly optimization
- Composite structural optimization

Support multi-objective problems involving:

- Mass
- Stiffness
- Strength
- Fatigue life
- Natural frequency
- Buckling load
- Thermal performance
- Acoustic transmission
- Flutter and divergence speeds


## 15. PROGRAM G12 — GEOMETRIC UNCERTAINTY AND
## MANUFACTURING-ROBUST DESIGN

Develop geometry-aware uncertainty quantification.

Represent:

- Manufacturing tolerances
- Thickness variations
- Surface imperfections
- Hole position errors
- Radius variations
- Assembly misalignment
- Interface gaps
- Initial geometric imperfections

Investigate:

- Parametric uncertainty
- Random geometric fields
- Correlated imperfections
- Measured surface deviations
- Shape perturbation
- Imperfection modes

Support:

- Monte Carlo
- Quasi-Monte Carlo
- Sensitivity analysis
- Reliability analysis
- Robust optimization
- Worst-case optimization
- Probability-of-failure constraints

Reuse existing uncertainty and reliability
infrastructure where applicable.

Explore integration with Uncertis only where
it provides verified scientific value.

Do not create a hard dependency unless justified.

Investigate manufacturing-aware objectives:

- Minimum feature size
- Minimum wall thickness
- Machining accessibility
- Overhang constraints
- Support volume
- Geometric complexity
- Standard fastener compatibility
- Assembly accessibility

Quantify manufacturing robustness independently
of nominal design performance.


## 16. PROGRAM G13 — RESULTS AND ENGINEERING DATA

Develop a scalable, structured result representation.

Support:

- Nodal fields
- Element fields
- Integration-point fields
- Time histories
- Frequency-domain fields
- Modes and mode shapes
- Complex-valued results
- Material internal variables
- Geometry-associated results
- Assembly-associated results

Support result export for:

- FreeCAD visualization
- ParaView
- VTK
- XDMF/HDF5
- Python analysis

Where appropriate support lazy loading and chunked
storage for large-scale simulations.

Implement:

- Result provenance
- Geometry version identification
- Mesh version identification
- Material version identification
- Solver configuration recording
- Unit metadata
- Model assumptions
- Numerical tolerances
- Warnings and validation status

A result shall always be traceable to the exact
geometry and analysis model which produced it.


## 17. PROGRAM G14 — ENGINEERING DIGITAL THREAD

Establish reproducibility across the complete
design and simulation lifecycle.

For each engineering study record:

- Original CAD file hash
- Geometry parameters
- Geometry revision
- Geometry healing operations
- Feature extraction results
- Simplification decisions
- Mesh generation parameters
- Mesh quality
- Material data and sources
- Physical model configuration
- Loads and boundary conditions
- Solver configuration
- Optimization history
- Reconstructed geometry
- Reanalysis results
- Verification evidence

Develop a dependency graph.

When a CAD parameter changes, determine which
downstream results become invalid.

Invalidate and regenerate affected:

- Geometry
- Meshes
- Material mappings
- Boundary mappings
- Reduced-order models
- Solver states
- Optimization results

Implement safe caching.

Never reuse stale numerical results after a
relevant model change.


## 18. PROGRAM G15 — PERFORMANCE AND SCALABILITY

Benchmark CAD-to-simulation workflows across
increasing geometric complexity.

Measure:

- CAD import time
- Geometry healing time
- Feature recognition time
- Meshing time
- Mesh transfer time
- Assembly construction time
- Solver time
- Optimization time
- Reconstruction time
- Memory usage

Investigate:

- Parallel geometric processing
- Spatial indexing
- Efficient adjacency representation
- Incremental geometry updates
- Mesh caching
- Reduced recomputation
- Component-level parallelism
- Efficient large-file I/O
- Vectorized geometry queries

Benchmark realistic engineering geometries.

Do not rely only on cubes, spheres and simple
cantilevers.

Report hardware, software versions, thread counts,
problem sizes and numerical accuracy.

Do not report speedup without identifying a
comparable baseline.


## 19. PROGRAM G16 — VERIFICATION AND VALIDATION

Develop a comprehensive V&V hierarchy.

Level 1:
- Geometric identities
- Analytic properties
- Geometric invariants

Level 2:
- Independent CAD kernel comparisons
- Independent mesh quality calculations

Level 3:
- Analytical mechanics benchmarks
- Patch tests
- Convergence studies
- Conservation checks

Level 4:
- Independent solver comparisons
- CalculiX
- NGSolve
- Code_Aster
- Other justified reference tools

Level 5:
- Realistic engineering demonstrators
- Independent CAD-to-simulation workflows

Level 6:
- Experimental validation where accessible

Use preregistered acceptance criteria.

Examples of relevant checks:

- Geometric round-trip error
- Mass and centroid error
- Surface deviation
- Mesh convergence
- Boundary-condition mapping accuracy
- Force and moment conservation
- Mechanical energy consistency
- Natural frequency error
- Buckling load error
- Optimization feasibility
- Reconstructed CAD performance loss

Set thresholds according to the numerical method,
geometry and reference quality.

Do not apply one universal percentage threshold
to unrelated physical quantities.

For measured data:

- Record source and measurement uncertainty.
- Separate calibration data from validation data.
- Use held-out validation cases where possible.
- Do not classify synthetic data as experimental.

Report all failed checks.


## 20. PROGRAM G17 — INTEGRATED DEMONSTRATORS

Develop at least eight substantial, reproducible
engineering demonstrators.

D1 — Satellite Equipment Bracket

FreeCAD parametric design
→ STEP/FCStd import
→ Automatic feature recognition
→ Static analysis
→ Modal analysis
→ Stress-constrained optimization
→ CAD reconstruction
→ CalculiX reanalysis

D2 — Composite Wing Structure

Parametric FreeCAD geometry
→ Skin and spar extraction
→ Shell/beam idealization
→ Composite assignment
→ Structural dynamics
→ Aeroelasticity
→ Flutter-constrained optimization
→ Updated CAD model

D3 — Bolted Multi-Component Assembly

CAD assembly
→ Contact candidate detection
→ Bolt interface recognition
→ Pretension
→ Nonlinear contact
→ Structural and fatigue assessment

D4 — Thin-Walled Stiffened Panel

Exact CAD
→ Automatic midsurface extraction
→ Shell/solid hybrid model
→ Buckling analysis
→ Imperfection sensitivity
→ Thickness optimization

D5 — Acoustic Sandwich Panel

Parametric panel geometry
→ Layer recognition
→ Vibroacoustic analysis
→ Transmission loss optimization
→ CAD update
→ Independent verification

D6 — Rotating Shaft Assembly

Shaft and bearing geometry
→ Axis and section extraction
→ Beam/solid hybrid model
→ Rotor dynamics
→ Thermomechanical loading
→ Critical speed analysis

D7 — Topology-Optimized Engineering Component

Design domain
→ Topology optimization
→ Smooth surface reconstruction
→ Valid B-rep generation
→ FreeCAD import
→ Independent remeshing
→ Strength and frequency verification

D8 — Manufacturing-Robust Structural Component

Parametric CAD
→ Manufacturing tolerances
→ Geometric uncertainty
→ Nonlinear analysis
→ Reliability assessment
→ Robust optimization
→ Verified final CAD design

For every demonstrator deliver:

- Original geometry
- Analysis configuration
- Reproducible execution script
- Numerical results
- Independent reference results
- Convergence evidence
- Performance measurements
- Final CAD files where appropriate
- Known limitations
- Explicit validation status

Do not use demonstrators exclusively as
attractive visual examples.

They must exercise meaningful engineering capabilities.


## 21. SCIENTIFIC RESEARCH PROGRAM

Alongside engineering implementation, investigate
potential original research contributions.

Research Direction R1:

Error-controlled automatic solid-shell-beam
model idealization.

Research Direction R2:

Physics-preserving reconstruction of optimized
topologies into engineering-grade CAD.

Research Direction R3:

Goal-oriented geometric simplification and
adaptive geometric fidelity.

Research Direction R4:

Robust CAD-based structural optimization under
manufacturing uncertainty.

Research Direction R5:

Differentiable geometry-to-physics optimization
with remeshing and topology changes.

Research Direction R6:

Automatic selection of structural model fidelity
for large engineering assemblies.

For each direction:

- Perform a rigorous literature review.
- Identify existing algorithms and prior art.
- Identify what Mechanora currently implements.
- Determine whether a genuine methodological
  research gap exists.
- Formulate mathematical research questions.
- Establish falsifiable hypotheses.
- Define independent baselines.
- Define computational experiments.
- Identify counterexamples.
- Quantify accuracy and computational cost.
- Produce reproducible benchmark datasets.

Do not describe routine implementation of known
methods as scientific novelty.

Do not claim potential journal acceptance as
established scientific contribution.

Maintain a research registry containing:

- Open problem
- Literature review
- Current methodology
- Potential contribution
- Hypothesis
- Falsification criteria
- Experimental protocol
- Evidence
- Remaining limitations


## 22. LICENSING AND DEPENDENCY POLICY

Review the applicable licenses and distribution
requirements of:

- FreeCAD
- OpenCASCADE
- Gmsh
- CAD-related Python packages
- Mesh generation packages
- File-format readers
- External solvers
- Third-party datasets

Confirm compatibility with Mechanora's license and
intended distribution model.

Do not copy third-party source code without an
appropriate license and attribution.

Prefer optional adapters for large external
dependencies.

Do not make the entire Mechanora package depend
on a FreeCAD graphical installation.

Provide a minimal core installation and documented
optional extras.

Document third-party version compatibility.


## 23. REQUIRED DELIVERABLES

Create a complete development program under:

docs/geometry_program/

Proposed deliverables:

00_MASTER_PLAN.md
01_ARCHITECTURE.md
02_CAPABILITY_AUDIT.md
03_GEOMETRIC_REPRESENTATION.md
04_CAD_INTEROPERABILITY.md
05_FREECAD_INTEGRATION.md
06_FEATURE_RECOGNITION.md
07_GEOMETRIC_HEALING.md
08_STRUCTURAL_IDEALIZATION.md
09_ADVANCED_MESHING.md
10_ASSEMBLY_MODELING.md
11_CAE_INTEROPERABILITY.md
12_CAD_RECONSTRUCTION.md
13_PARAMETRIC_DESIGN.md
14_MANUFACTURING_ROBUSTNESS.md
15_RESULTS_AND_DIGITAL_THREAD.md
16_PERFORMANCE.md
17_VERIFICATION_VALIDATION.md
18_DEMONSTRATORS.md
19_RESEARCH_OPPORTUNITIES.md
20_LIMITATIONS.md

Also provide:

- audit.json
- tasks.json
- dependency_graph.json
- benchmark_registry.json
- validation_matrix.json
- research_registry.json

Implement the production code, tests, documentation
and examples associated with completed tasks.

Do not stop at architecture documentation.

Each completed task must provide:

- Working implementation
- Documentation
- Automated tests
- Numerical verification evidence
- Known limitations
- Reproducible execution instructions


## 24. EXECUTION STRATEGY

Proceed through explicit development gates.

G0:
Architectural audit and baseline.

G1–G2:
Canonical geometry and CAD interoperability.

G3:
FreeCAD integration and parametric design bridge.

G4–G6:
Geometric understanding, healing and physical
idealization.

G7–G9:
Advanced meshing, assembly handling and CAE exchange.

G10–G11:
CAD reconstruction and parametric optimization.

G12–G15:
Manufacturing robustness, data management,
digital thread and performance.

G16–G17:
Comprehensive verification and demonstrators.

Research activities may proceed alongside the
engineering gates.

Do not require every speculative research task
to succeed before delivering useful software.

However, document abandoned or unsuccessful
research approaches.

Preserve a functional repository after every gate.

Use focused commits and documented development
decisions.

Run regression tests before merging substantial
architecture changes.

Report each gate using:

- Tasks planned
- Tasks implemented
- Tasks independently verified
- Tasks partially verified
- Failed acceptance criteria
- Unresolved limitations
- Newly identified problems
- Regression status
- Next dependencies


## 25. FINAL OBJECTIVE

The success of this program shall not be measured
by the number of supported CAD formats or
implemented functions.

Success means that Mechanora can take a realistic
engineering component designed in FreeCAD or
another CAD environment and:

1. Understand its geometry.
2. Identify its structural features.
3. Build an appropriate computational model.
4. Perform reliable multidisciplinary analyses.
5. Optimize its design.
6. Reconstruct valid engineering CAD geometry.
7. Return the improved design to the CAD environment.
8. Independently verify the final component.
9. Quantify numerical and geometric uncertainty.
10. Preserve reproducibility throughout the process.

The resulting infrastructure should be suitable
for advanced computational mechanics research,
aerospace structural engineering, multidisciplinary
design optimization and future publication-grade
methodological research.

Prioritize scientific depth, numerical correctness,
architectural coherence and engineering usefulness
over superficial feature expansion.