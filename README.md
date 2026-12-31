<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/banner-dark.svg">
  <img src="docs/assets/banner-light.svg" width="100%"
       alt="toporlogy: topology optimisation you can take apart. A cantilever designed by toporlogy, clamped on the left and loaded at the right, coloured by strain energy density, next to the same run at iterations 6, 18 and 45.">
</picture>

**toporlogy** designs parts by topology optimisation: structures, heat paths and flow channels, on 2-D and 3-D grids
and on unstructured meshes. One YAML file states the requirements, the material and the checks; the run returns the
design with a verdict for every requirement. The methods are small, replaceable pieces, and what each one has been
verified against is written down. The repository is called Mechanora; the package, the command and the import stay
`toporlogy`.

The banner is one of its results ([`docs/assets/make_banner.py`](docs/assets/make_banner.py) re-runs and redraws
it).

## What it looks like

Six examples, each one YAML file in [`examples/research/`](examples/research/README.md). The pictures are drawn from
the runs by [`docs/assets/make_gallery.py`](docs/assets/make_gallery.py).

| | | |
|:---:|:---:|:---:|
| <img src="docs/assets/gallery_fail_safe.png" width="270" alt="Two cantilevers of equal volume. Above, the stiffest one: losing the marked patch multiplies its compliance by 40.7. Below, the fail-safe one: at worst 2.1."> | <img src="docs/assets/gallery_hot_bracket.png" width="270" alt="A bracket coloured by temperature, cool at the wall on the left and hot at the box on the right."> | <img src="docs/assets/gallery_gyroid.png" width="270" alt="A cantilever filled with a gyroid whose walls grow towards the flanges, cut open."> |
| **Loses a member, keeps the load.** The worst loss multiplies the compliance by 2.1 instead of 40.7, for 13.0 % more intact compliance. `fail_safe2d` | **Load and heat together.** The lightest 6061-T6 bracket that keeps the box below 85 °C and the tip within 0.05 mm: 32 % of the volume. `hot_bracket2d` | **Printable infill.** The density field is a graded gyroid with a homogenised stiffness, exported as a watertight STL. `graded_gyroid3d` |
| <img src="docs/assets/gallery_double_pipe.png" width="270" alt="Two channels that merge into one and split again, coloured by speed."> | <img src="docs/assets/gallery_cold_plate.png" width="270" alt="Temperature of a cooled plate with the outline of its channels."> | <img src="docs/assets/gallery_michell.png" width="270" alt="An optimised cantilever in grey with the best truss for the same load drawn over it."> |
| **Flow.** Two channels merge, because one wide channel costs less power. Six published designs are reproduced to every printed digit. `double_pipe2d` | **Flow and heat.** Where to leave metal in a water-cooled plate, with a bounded pressure drop. `cold_plate2d` | **How good is it?** The optimum against the best truss for the same load, a linear program with a proof: 1.17 times its compliance. `michell_cantilever2d` |

**From requirements to a checked part.** One config can state the requirement, the material and the checks (each line
is built by [`test_readme_workflow.py`](tests/toporlogy/test_readme_workflow.py)):

| Question | Say it in YAML |
|:---|:---|
| Which material? | `toporlogy materials --rank light_stiff_beam`, then `material: {catalog: al_6061_t6}` |
| Strong enough, with a factor? | `{type: stress, sigma_lim: "@al_6061_t6.Fty / 1.4"}` |
| Too hot? | `physics: thermomechanical`, `{type: peak_temperature, T_max: "85 degC"}` |
| What if a member fails? | `objective: {type: fail_safe_compliance, size: 6}`; for any design `post: [{type: damage_check, size: 6}]` |
| What does the motor do to it? | `{type: harmonic_compliance, frequency: 50, added_mass: "2 kg", …}` |
| Does it survive the launch? | `post: [{type: random_vibration, axis: y, psd: [[20, 0.026], …], allowable: "@al_6061_t6.Fty"}]` |
| Which natural frequencies, and is none missing? | `post: [{type: modal_report, n_modes: 10}]` |
| How strongly does it vibrate anywhere in a band? | `{type: band_peak, band: [20, 2000], added_mass: "2 kg", …}` |
| How long does it last? | `{type: fatigue, blocks: [{amplitude: 1, cycles: 1.0e+6}, {amplitude: 2, cycles: 1.0e+4}], …}` |
| Do the bolts hold? | `post: [{type: bolt_check, thread: M6, torque: "8 N*m", …}]` |
| Could a better design exist? | `post: [michell_reference]` |
| What do I hand over? | `toporlogy report RUN`: one HTML page with the design, the checks and the tests behind them |

## What is inside

- **materials:** one tensor algebra for NumPy and Torch; linear elastic materials from isotropic to general
  anisotropic; per-element orientation; phases with their own elasticity tensors; a constitutive protocol with
  hyperelastic laws and small-strain J2 plasticity; classical lamination theory; property records with their
  sources, high-rate strength, crystal texture and lattices;
- **mechanics:** linear and geometrically non-linear elasticity; Newton and arc-length path following; harmonic and
  random vibration; modal analysis and linear buckling; periodic homogenisation, also of large voxel cells by FFT; general-mesh elements (Q4, Q9, T3, T6, H8, T4, T10; T7 and T11 for rubber) and a Taylor–Hood u-p formulation;
- **dynamics:** mass, axes and momentum of bodies that turn; modes that are counted, so that none is missing; the
  largest vibration of a whole band between proven bounds; general damping; random loads on several axes at once;
  rotating structures; large amplitudes; fatigue under stresses out of phase; waves in periodic structures with band
  gaps proven for all directions; what a structure carries with an imperfect shape
  ([below](#structural-dynamics));
- **analysis of a part:** from a drawing, a solid made of shapes or a mesh file to stresses, temperatures and natural
  frequencies, with a mesh that is refined where the estimated error asks for it and a verdict for every limit; loads
  that come and go on metals that yield and rubber, buckling, crooked parts, limit loads and what comes after them;
  parts that touch, slide, are bolted or hit each other; vibration of assemblies; cracks that grow and parts that
  break; what a result may be off by, source by source ([below](#analysing-a-part));
- **CAD files:** exact faces, edges and solids of STEP, BREP, IGES and FreeCAD documents with their units, names and
  faults; holes, ribs, fillets and thin walls found again; solids, shells and beams from one drawing with an estimate of
  what the simpler model costs; assemblies with contacts and bolts; input files of Abaqus, CalculiX and Nastran; a finished
  density back to a CAD solid; dimensions, tolerances and digests of a drawing ([below](#from-a-cad-file-and-back));
- **frames:** bars and beams with shear, oblique sections, warping and pinned ends (`fem.frame`);
- **heat and flow:** steady conduction with convection and radiation from surfaces that follow the design, transient
  heat, laminar flow, conjugate heat transfer, and thermoelasticity with the temperature of the design;
- **design:** a differentiable design chain with density, phase and fibre-angle blocks; four optimisers (OC, MMA,
  GCMMA, SiMPL);
- **responses:** stress, buckling (with a reliability record), frequency, vibration amplitude, temperature, pressure
  drop, compliance after the loss of any patch, manufacturing and one-body constraints; mass properties, centre of
  mass and inertia as constraints; scenario (robust) and per-case compliance for robust and Pareto studies;
  identification tools;
- **load histories:** plasticity, cyclic plasticity, creep, viscoelasticity and damage on general meshes, with exact
  gradients of any response of the whole path; stress, buckling and frequency on the same meshes
  ([below](#load-histories-on-general-meshes));
- **composites:** laminated and sandwich shells with ply and interlaminar stresses, face and core failure, delamination,
  buckling, large deflections, vibration and shock; design of ply thicknesses, angles, stacking sequences and fibre
  paths; progressive damage of notched laminates in tension and compression, layers that come loose, lives of plies
  ([below](#laminated-and-sandwich-shells));
- **checks of the finished part:** damage tolerance, random-vibration margin, bolts after NASA-STD-5020B, and the
  distance from the best structure that theory allows;
- **solvers:** direct solvers with a nested-dissection order (SuperLU, supernodal Cholesky and LU, also for tangents
  that are not symmetric), multigrid for any mesh, with quadratic cells without the matrix, a GPU multigrid solver for
  grids, and implicit differentiation of any residual;
- **post-processing:** a pipeline that turns the density field into a checked, printable surface, VTU field
  export;
- **verification:** pre-registered checks, a ledger of every check that missed its limit and what became of it,
  catalogs and a compatibility matrix of what is verified and what is not.

Derivatives come from PyTorch autograd; only the state solves (elastic, thermal, flow, harmonic) have hand-written
adjoints. A new objective or constraint is therefore a forward computation and a finite-difference test, nothing more.
[`docs/deriving_methods.md`](docs/deriving_methods.md) works through four derivations, each executed by a test.

Every number in this file names the test or record behind it; those of the gallery come from its runs. Tests registered before their first run are marked
as **pre-registered**; their thresholds are never loosened. A check that failed stays in the suite as a strict expected
failure until the method is better or the reason is known and the right check stands in its place. What was asked for, what
was measured and what holds today is in [`docs/vv_kapanan.md`](docs/vv_kapanan.md) (see
[Verification](#verification-and-validation)).

> **Proprietary software — all rights reserved.** No licence to use, copy, modify or distribute this code is
> granted; see [LICENSE](LICENSE). Access to the repository does not imply permission.

| | |
|:---|:---|
| Version | 0.2.0 (research code; interfaces may change) |
| Python | ≥ 3.11 |
| Core dependencies | numpy, scipy, torch, pyyaml |
| Developed and tested on | Windows 11 and Linux, CPU; CUDA for the multigrid solver |

**Contents:** [Gallery](#what-it-looks-like) · [Inside](#what-is-inside) · [Install](#install) ·
[Quickstart](#quickstart) · [Analysing a part](#analysing-a-part) · [CAD files](#from-a-cad-file-and-back) · [Configuration](#configuration) · [Python API](#python-api) ·
[Architecture](#architecture) · [Materials](#materials-and-tensors) · [Physics](#physics) ·
[Heat, flow, service](#heat-flow-and-design-for-service) · [Dynamics](#structural-dynamics) · [Stress](#stress) · [Buckling](#buckling) ·
[Load histories](#load-histories-on-general-meshes) · [Composites](#laminated-and-sandwich-shells) ·
[One body](#keeping-the-part-in-one-body) · [Solvers](#solvers) · [Verification](#verification-and-validation) ·
[Limitations](#known-limitations) · [Development](#development) · [Licence](#licence)

## Install

```bash
pip install -e .                       # core: numpy, scipy, torch, pyyaml
pip install -e ".[post,fast,mesh,cad,exchange,dev]" # everything but the other codes
```

| Extra | Adds | Needed for |
|:---|:---|:---|
| `post` | pyvista, vtk, numba | surfaces, manufacturing checks, STL/PLY/OBJ and faceted STEP export |
| `fast` | pypardiso | MKL PARDISO direct solver (SuperLU otherwise) |
| `mesh` | gmsh | tetrahedral (T10) re-analysis of the finished part, meshes of CAD parts |
| `cad` | cadquery-ocp-novtk (OpenCASCADE 8) | exact geometry: STEP, BREP, IGES, features, reconstruction. FreeCAD is optional and only started as a program (`FreeCADCmd` or `TOPORLOGY_FREECADCMD`) |
| `exchange` | h5py | results over many steps in one HDF5 file with an XDMF index |
| `plot` | matplotlib | plots |
| `oracle`, `reference` | neml (Python 3.11), pyfe3d; ngsolve | tests against independent codes; CalculiX (`ccx`) comes from the system |
| `dev` | pytest, pytest-timeout, pytest-xdist, hypothesis, mypy, ruff, scikit-fem | tests and static checks |

On Windows, torch and MKL each ship `libiomp5md.dll`, and loading MKL after torch aborts the process. `import toporlogy`
loads PARDISO first, so import it **before** torch. If torch came first, the direct solver falls back to SuperLU.

## Quickstart

```bash
python -m toporlogy validate examples/mbb2d.yaml     # supports, loads, resultants, rigid-body modes
python -m toporlogy run examples/mbb2d.yaml --out runs/mbb
```

`run` prints one line per iteration and ends with a `RESULT` line: status, objective, constraints, iterations,
time and grey fraction. The run folder holds everything needed to reproduce and inspect the run:

| File | Content |
|:---|:---|
| `config.resolved.yaml` | the config with every default filled in, plus git revision and overrides |
| `setup.json` | environment (Python, NumPy, torch, machine) and study settings |
| `history.jsonl` | one row per iteration: objective, constraints, design change, schedule state |
| `result.npz` | final design vector `x` and physical density `xphys` |
| `result.json` | iterations, convergence flag, time, objective, constraint values, settings |
| `summary.json` | objective and constraints of the returned design, each constraint's verdict (PASS / FAIL / UNVERIFIED) and the source of its value, post-processing results, status |

A real part, from primitives to a printable surface:

```bash
python -m toporlogy run examples/lbracket_bore3d.yaml --out runs/lbracket
```

That example builds an L-bracket by CSG, finds its bore, applies a bearing load, and enforces a minimum and a
maximum member size. It keeps the part in one body and exports a smoothed STL with a quality report.

| Command | Purpose |
|:---|:---|
| `run CONFIG [--set key.path=value] [--sweep key.path=v1,v2]` | one run, or every combination of a sweep (`sweep.csv`) |
| `validate CONFIG` | build the study and check the boundary conditions without optimising |
| `analyse FILE [--check]` | stresses, displacements, temperatures and frequencies of a part from one file ([below](#analysing-a-part)); `--check` only meshes it and looks at supports and names |
| `calibrate FILE` | numbers of a material law from the tables of tests: error bars, what the tests cannot tell, tests that were held out, and a material card that `analyse` takes ([`examples/calibration/`](examples/calibration/README.md)) |
| `crosscheck FILE` | the same file here and in CalculiX, number beside number; without that program NOT VERIFIED |
| `benchmarks [NAME] [--run]` | benchmarks whose reference, limit and falsifier are written down in a file before the run ([`science/benchmarks/`](science/benchmarks/README.md)); every run is kept, also one that fails |
| `datasets [NAME] [--check DIR]` | published measurements to compare with: source, licence, state of the files |
| `show RUN_DIR` | summary of a finished run |
| `compare RUN_DIR...` | several runs side by side |
| `report RUN_DIR` | one self-contained HTML page: design, histories, checks, what is verified about the combination |
| `materials [ID] [--at K] [--rank INDEX] [--card FILE]` | the material records with their sources; ranking by an Ashby index; a material card with the class and source of every number |
| `evidence [NAME] [--ykn DIR]` | what the main claims rest on, what was read, and whether the code on this machine is the code that was tested; [YKN](science/README.md) runs and judges the same claims with `ykn test` |
| `assumptions [NAME]` | what the calculations take for granted: one register, with what looks at each assumption, what to use where it does not hold, and which claims and derivations rest on it ([docs/varsayimlar.md](docs/varsayimlar.md)) |
| `bench [--bar N ...] [--compare FILE]` | time and memory of the parts of an analysis and of whole elastic-plastic problems, against an earlier record |
| `bench --ladder N ... [--modes N] [--memory GB] [--csv FILE]` | one problem from a thousand to a million unknowns at equal accuracy: set-up, first and second load, memory, and a word for what does not fit ([record](docs/olcumler/fd_s06_ladder.csv)) |
| `list [KIND]` | every registered component with its parameters and units |
| `explore CONFIG --var key.path=lo:hi ... --budget N` | preliminary design: surrogate-guided runs, the range that can still meet `--require`, verified candidates ([below](#preliminary-design-exploration)) |

Exit codes:

- **0:** ok.
- **1:** the run finished but failed a check: not converged, a constraint violated or unverified, the objective
  unverified, or a post step failed (for example the one-body gate).
- **2:** configuration error, including a combination the compatibility matrix refuses.

Only a value computed on the returned design can PASS or FAIL. A value read from an older run folder or from the
last iterate is UNVERIFIED, and is never shown as "ok".

## Analysing a part

`analyse` answers what a given part does under given loads. It needs no other program: it makes the mesh, solves,
estimates its own error, refines the mesh where that error sits, and compares the result with your limits.

```yaml
name: bracket
units: {length: mm, force: N}
part:
  type: drawing
  outline:
    type: polygon
    points: [[0, 0], [100, 0], [100, 25], [30, 25], [30, 110], [0, 110]]
    names: [bottom, tip, upper, inner, top, wall]
    radii: [0, 4, 4, 8, 4, 0]
    corners: ["", "", "", fillet, "", ""]
thickness: 6 mm
mesh: {size: 8, element: T6}
material: {E: 70 GPa, nu: 0.33, yield: 240 MPa}
supports: [{type: fixed, where: wall}]
loads: [{type: force, where: tip, force: [0, -1 kN]}]
solve: {error: 0.02, peak: 0.02}                       # refine until the errors are below 2 %
limits: [{stress: von_mises, upper: 240 MPa, safety: 1.2, where: fillet}, {displacement: y, upper: 1 mm}]
```

<img src="docs/assets/analysis_flange.png" width="640" alt="Report of a flange: two limits passed, and the part coloured by von Mises stress, largest next to a bolt hole.">

- **Part and mesh.** Drawings of lines, arcs, ellipses and splines with holes and regions inside; pushed up in layers or
  turned; solids joined and cut from shapes; solids of CAD programs from their STEP file, whose faces `--check` lists
  and `names` names (with gmsh, `pip install "toporlogy[mesh]"`); meshes from gmsh, Abaqus or CalculiX files. Triangles keep an angle of
  28° away from sharper corners, and named sides stay exactly the drawn ones.
- **Supports, connections, loads.** Fixed, rollers on any face, springs, reference points; faces glued although their
  cells do not fit, sectors of a ring, bolts with a preload; pressure and traction as numbers or formulas, forces and
  moments, pins, fluids, weight, rotation.
- **Heat**, steady or in time (`heat.time`), with held temperatures, convection, given flows and sources. The
  temperatures of any time load the part. Conductivity, specific heat, expansion, modulus and yield stress may depend on
  the temperature, from a table or the law of a record. The error of the time steps is estimated, and a temperature
  outside a table is refused with its place.
- **Materials** with their sources: `material: {catalog: al_6061_t6}` takes stiffness, density, conductivity and A- or
  B-basis strengths of a record, with `at: 77 K` those that are known there; the page repeats table and page of every
  number, and what the record does not know is left out and said.
- **Your own material.** `toporlogy calibrate` fits a law of rubber or of a metal that is strained back and forth to
  your tables and writes a card, `material: {card: FILE}`. It names the numbers that the tests cannot tell and gives no
  card then, compares the law with tests that you held back, and an analysis says where a part goes beyond the tests.
- **Loads over time** (`history`). Every load case gets a course; metals yield with isotropic or cyclic hardening, printed
  and rolled ones earlier in one direction than in another (`law: {type: hill}`), rubber and metals stretch far, pressures follow their faces. Rubber hardly changes its volume, which makes ordinary cells far
  too stiff; such parts get cells that are not. Stresses that remain are those of the report's last time.
- **How much does it carry?** Buckling factors, also with a load that is held; a part that deviates from its drawing
  (`imperfection`); after the last time of a history the factor of one load can be found instead of given, over the
  limit load and down behind it (`beyond`).
- **How long does it last?** A life curve of the material and a programme of the load cases, `fatigue: {day: {blocks:
  [{cycles: 200, loads: {preload: 1, work: [0.1, 1]}}, …]}}`, or a record in a table: the cycles of the whole programme
  are counted on the worst plane of the worst place, those between the blocks included. Where the answer needs the curve
  beyond its data, a limit on the life is not judged.
- **What is a limit about?** Von Mises, Tresca, principal stresses, plastic strain, the index of failure of materials
  with different strengths in tension and compression, stresses along a line through a wall or on a plane such as a layer or a joint, forces in a
  cut, the mean of a stress over a distance. At a corner that was drawn sharp no stress is finite: such a place is found and named,
  and a limit on it is not judged.
- **Thin walls.** With `mesh: {thin: true}` flat cells bend like plates at any thickness and keep the faces of a solid, for
  loads, bolts and parts beside them. The part `wall` makes profiles, tubes and curved shells from a middle line and a
  thickness. A channel that buckles by twisting takes 4 000 unknowns instead of 60 000.
- **Fibres and layers.** `material: {orthotropic: {E, nu, G}}` has directions of its own, `plies: [{thickness, angle}]`
  stacks them through a wall, flat or curved. Stresses come along the fibres (`s11`, `s22`, `s12`), and between two
  layers from the forces that they put on each other (`joint: shear`), which is right with one row of cells per ply.
- **Parts that shake.** Loads or supports that swing, also while other loads act: the largest amplitude in a band of
  frequencies is enclosed by bounds, the modes are counted, and the stresses are those of the worst instant.
- **Numbers that scatter.** Any number of an analysis file can have a distribution, or a table of specimens; `--scatter`
  says how often each limit is missed, with an interval, and which numbers matter.
- **What a number may be off by.** `analyse FILE --meshes 3` divides the cells twice, finds the order of convergence of
  every number and lists the error of each limit by its sources; what nobody has looked at stays unknown and the verdict
  open.
- **Joints that open.** Parts press on each other, part, stick and slide although their meshes do not fit; a tightened
  bolt keeps its length and not its force, and is judged with tension and shear together.
- **Assemblies from reduced parts.** Parts are made small one by one, joined across meshes that do not fit, and every
  natural frequency of the whole comes with a lower and an upper bound that is proven without assembling it.
- **Thin walls that give way.** Thin cells follow a shell through large turns and yielding, over its largest load and
  back. The part may start as crooked as a table or a scan says and with the stresses that a weld left in it; the result
  says how much of them could be in balance, and where another path begins that the calculation did not follow.
- **Parts that fall and hit.** `motion: {drop: {velocity: [0, -3 m/s], until: 2 ms}}` follows the part step by step:
  the stress of the blow, the force and the momentum of the contact, what is damped and lost. `{type: floor}` is a
  support that only pushes, at rest and in motion. Every motion runs with twice the step, too, and the difference goes
  into the verdict.
- **Sound, and the fluid beside a part (Python).** Natural frequencies of rooms with their count, linings, waves that
  leave the mesh, sound power with a ledger that closes, and the pressure far outside. A part and the water or air
  around it move together, in a cycle and in time, on meshes that need not match: added mass, common natural
  frequencies, transmission loss of walls, water hammer in a pipe. No sound was measured.
- **Heat that shines and heat from work.** `heat.boundaries: [{type: room, faces: …}]` exchanges heat between faces that
  see each other, past what stands between them; `heat.joints` lets it pass between parts that touch;
  `history.heating: {share: 0.9}` turns plastic work into heat in the same step, with the balance of energy in the
  report.
- **Wings in a stream (Python).** Lift along the span of swept and tapered wings, steady and swinging, below the speed
  of sound; divergence and flutter of a structure of beams, shells or solids under it, with a count of the motions that
  grow; gusts and turbulence. The lattices agree with those of the German Aerospace Center; no wind tunnel stands behind
  them.
- **A vibration test beside the calculation.** `modal_test: {tapped: {data: tapped.csv, …}}` reads the records of a
  hammer or a shaker: modes with error bars, which calculated mode each one is, what the calculation says about a sensor
  that was held back, and which number of the file would have to be another. Tried with synthetic data only.
- **A brittle part until it is broken.** `breaking: [{case: press}]` with the strength of the material and the energy
  that a crack takes: the crack finds its way, the load follows it, and the answer is what the part carries, with how
  much of it the mesh leaves open, and what is left of its stiffness.
- **A crack that grows.** `growth: {slow: {crack: flaw, programme: flight}}` makes a crack in a drawing longer step by
  step, with a new mesh each time, along the way that it finds itself, and says after how many programmes the part
  breaks: by the law of the material, by its data alone, with and without the effect of overloads.
- **Cracks.** A line in a drawing, or the face between two regions, is opened as a crack (`cracks`). K_I, K_II and K_III
  come at the tip or along a front of any shape, from several rings around it that have to agree, and a limit compares
  them with the toughness, unless the faces press on each other or too much of the part yields.
- **How large may it be?** Parts with quadratic cells are solved without their matrix: three million unknowns in 3.2 GB
  and a minute and a half with one thread.
- **How good is it?** The error is estimated from the difference between the stresses of the cells and a smooth stress,
  beyond yield also from the strains, and `solve: {error: 0.02}` refines the mesh until it is small enough, also for a
  history. With `goal: {displacement: y, where: tip}` the mesh is made for that one number, whose error is then known.
  A limit is PASS or FAIL only if that uncertainty does not reach it, otherwise UNVERIFIED.
- **What does it take for granted?** The report lists what the calculation assumed, looks at each assumption where the
  result can tell (does it hold, by what number), and says what to use where it does not. After a linear calculation the
  next terms of large displacements say whether the part gets softer or stiffer. `assumptions: {perfect_shape: measured}`
  records your own reason for one that no calculation can see.
- **What is known about the method.** The page names the claims of the library that the calculation rests on, whether
  exactly this code passed their tests, and what they do not show.
- **Mistakes in a file** come back with their place, all at once and before the calculation: `material.nu  expected a
  number above -1 and below 0.5`. `analyse FILE --check` stops after the mesh; `analyse --keys load` shows what a load
  can be.

39 files to start from, among them six of NAFEMS benchmarks, and a table of every key:
[`examples/analysis/`](examples/analysis/README.md). From Python: `toporlogy.fem.mesh`. What was built for this in
which order, against which registered limits and with which misses: [`docs/foundation_plan/`](docs/foundation_plan/README.md).

## From a CAD file and back

```bash
pip install -e ".[cad,mesh]"                      # OpenCASCADE's kernel and gmsh; FreeCAD is optional and only started as a program
python -m toporlogy times bracket.step            # read, examined, features, walls, meshed, calculated: and how long each took
```

```python
from toporlogy.cad.features import find_features
from toporlogy.cad.files import read_cad
from toporlogy.cad.queries import nearest_on
from toporlogy.fem.mesh.model import Elastic
from toporlogy.workflow.idealize import Question, simplest

part = read_cad("bracket.step").one()                                    # exact faces, units, names, what was left out
print(find_features(part).text())                                        # holes, ribs, pockets, fillets, sections, patterns
root, tip = nearest_on(part, [(0, 0, 0), (200, 0, 0)]).face
question = Question((root,), {"up": [(tip, (0, 0, 90.0))]}, modes=2)
c = simplest(part, Elastic(E=210e3, nu=0.3, rho=7.85e-9), question, tolerance=0.05, size=4.0)
c.kind, c.answer.values, c.answer.within                                 # beam, shell or solid, and how far it may be off
```

STEP, BREP, IGES, STL and FreeCAD documents come in with their units, names and faults; nothing is repaired without being
said, and no document runs code. Bodies become solids, middle surfaces, beams or a mixture in one model; assemblies come
with candidates for contacts and bolts that somebody has to confirm. Input files of Abaqus, CalculiX and Nastran are read
and written with a report of every keyword that is not understood. A finished density goes back to a CAD solid with the
exact planes and bores of the drawing, dimensions of a FreeCAD document are variables of an optimization, tolerances are
random dimensions, and every result knows the drawing it came from.

| What was checked | Against | Result | Record |
|:---|:---|:---|:---|
| Volume, area, centre, inertia of 14 parts | closed forms; the kernel's own numbers | 1e-11; the kernel is wrong by up to 4e-3 on splines, its adaptive rule by 1.5e-3 where it reports 1e-16 | [`GP_G1`](docs/foundations/prereg/GP_G1_geometry.md) |
| 171 CAD files of others | their own text, read without a kernel | 169 arrive completely; 145 are sound, 118 became a mesh at once and 138 with smaller cells where it failed | [`04`](docs/geometry_program/04_CAD_INTEROPERABILITY.md), [`09`](docs/geometry_program/09_ADVANCED_MESHING.md) |
| Faces of a FreeCAD drawing after 800 changes | the roles known by construction | 95.6 % found again, no wrong one | [`05`](docs/geometry_program/05_FREECAD_INTEGRATION.md) |
| 2742 planted holes, ribs, fillets, pockets | the drawing | all found, none invented | [`06`](docs/geometry_program/06_FEATURE_RECOGNITION.md) |
| Beams and shells instead of solids, 392 answers of 28 held-back parts | fine solids | 91 to 97 % inside the range that is given with the answer; within 5 % a simple model for every part | [`08`](docs/geometry_program/08_STRUCTURAL_IDEALIZATION.md) |
| Input files of CalculiX and Nastran | CalculiX 2.21; results of MSC and NX Nastran | 59 steps to 2.2e-3 or better, most to seven digits; sums of supports to 1.3e-7 | [`11`](docs/geometry_program/11_CAE_INTEROPERABILITY.md) |
| Five parts made lighter by their dimensions | Netgen and NGSolve on the final STEP file | every limit kept (at most 1.006 of it) | [`13`](docs/geometry_program/13_PARAMETRIC_DESIGN.md) |
| Finished densities of five designs as CAD solids | Netgen and NGSolve on the STEP files | the same compliances within 0.7 %; at equal volume within 1.6 % of the density, and 9 to 19 % stiffer after the correction | [`12`](docs/geometry_program/12_CAD_RECONSTRUCTION.md) |
| Eight demonstrators from a drawing to a changed drawing | formulas, CalculiX, Netgen and NGSolve, PanelAero | 107 of 108 targets kept in the last runs; three first runs had missed five | [`18`](docs/geometry_program/18_DEMONSTRATORS.md) |

What was missed is in the records, and what is not known is in [`20_LIMITATIONS.md`](docs/geometry_program/20_LIMITATIONS.md).
No part of this was built or measured.

The programme behind it, gate by gate, with everything that was missed:
[`docs/geometry_program`](docs/geometry_program/00_MASTER_PLAN.md). Eight demonstrators from a drawing to a changed drawing
and a second program: [`18_DEMONSTRATORS.md`](docs/geometry_program/18_DEMONSTRATORS.md).

## Configuration

A study is one YAML file. The half MBB beam (`examples/mbb2d.yaml`):

```yaml
name: mbb2d
domain: {type: box, shape: [60, 20], h: 1.0}
material: {E0: 1.0, nu: 0.3}
supports:
  - {type: fixed, where: {type: plane, axis: x, at: min}, dofs: x}        # symmetry line
  - {type: fixed, where: {type: point, at: [max, min]}, dofs: y}          # roller at the bottom right
load_cases:
  - name: centre
    loads:
      - {type: force, where: {type: point, at: [min, max]}, force: [0, -1]}
chain:
  - {type: density_filter, rmin: 2.0}
interpolation: {type: simp, penal: 3.0, emin_ratio: 1.0e-9}
objective: compliance
constraints:
  - {response: volume, upper: 0.5}
optimizer: {type: oc, move: 0.2, bisection_tol: 1.0e-3}
run: {max_iter: 300, tol: 0.01}
```

`examples/` holds seven examples:

- 2-D and 3-D compliance;
- several load cases;
- eigenfrequency maximisation;
- symmetry with an additive-manufacturing filter;
- connectivity;
- the full post-processing chain.

Twenty-eight more are in [`examples/research/`](examples/research/README.md): stress, buckling, mechanisms, fibre angles,
general meshes, a part inside a drawn outline, shells, a sandwich panel of plies, units, heat, flow, coupled load and heat, fail-safe design,
vibration, a printable lattice and the comparison with the best truss.

173 components in 13 kinds can be used from YAML. `python -m toporlogy list` documents them, and
[`docs/registry.md`](docs/registry.md) shows how to add one in a single line.

**Units and schema.** A config may carry `schema_version: "1"` (another version is refused) and a `units` section.
Without `units`, every value is a plain number in one consistent set of units chosen by the user. With
`units: {length: mm, force: N}`, a parameter with a physical unit may be given as `"210 GPa"`, `"-1 kN"` or
`"0.001 m"`. The value is converted into that consistent system (time in s, mass = force·s²/length); a value of the
wrong dimension (a mass for a force, a force for a modulus) is refused with both dimensions named
([`birimler_onkayit.md`](docs/olcumler/birimler_onkayit.md)). Duplicate YAML/JSON keys, non-finite loads and a
volume bound outside (0, 1] are refused.

**Materials.** `material: {catalog: al_6061_t6}` takes the elastic constants of a record, and any parameter with a
physical unit can name a property: `sigma_lim: "@al_6061_t6.Fty / 1.4"`, `conductivity: "@al_6061_t6.k(250 K)"`.
`python -m toporlogy materials` lists the records with their sources, and
`python -m toporlogy materials --rank light_stiff_beam` ranks them by an Ashby index. The numbers come from NIST
(conductivity, specific heat, modulus and contraction against temperature) and MIL-HDBK-5J (A- and B-basis strengths);
every number carries its table and licence, and a property that the sources read do not give stays missing. The
handbook is superseded by MMPDS: do not use these values for airworthiness substantiation
([`TMD_T2_material_data.md`](docs/foundations/prereg/TMD_T2_material_data.md)). Records named `synthetic_*` are
invented numbers for tests.

**Outputs.** `post: [{type: vtu}]` writes the fields of the design (density, modulus, displacements, solid von
Mises stress) as `result.vtu`, an exact ASCII roundtrip that vtk reads; `post: [{type: homogenize}]` writes the
effective stiffness of the design as a periodic cell. The responses `effective_stiffness` (C_ij, `negate: true` for a
lower bound) and `effective_poisson` (`convention` required: `uniaxial` = ν_ij = −ε_j/ε_i under uniaxial stress,
2-D and 3-D; `stiffness_ratio` = the legacy C12/C11, which is ν21 of an uncoupled cell) make the cell's properties an
objective or a constraint
(inverse homogenisation, no state solve); `density_filter: {periodic: true}` wraps the filter across the cell faces.

## Python API

```python
import numpy as np
import toporlogy as T            # before torch: loads MKL PARDISO first

d = T.Domain((60, 20, 10), h=1.0)
X = d.node_coords()
fixed = d.dofs(np.flatnonzero(X[:, 0] == 0))
tip = np.flatnonzero((X[:, 0] == X[:, 0].max()) & (X[:, 2] == 0))
F = d.load_vector(); F[3 * tip + 2, 0] = -1.0 / len(tip)

chain = T.standard_chain(d, rmin=1.5)
study = T.Study(d, T.Elasticity(d, fixed), F, chain, T.SIMP(d), T.Compliance(),
                [T.Constraint(T.Volume(), 0.3)], T.MMA(), T.BetaContinuation(chain, 1, 16, 25))
result = study.run(max_iter=150)
result.objective, result.constraint_values, result.xphys   # all of the returned design
```

Each `run()` starts from the schedule's initial state and a fresh optimizer, so running a study twice gives the same
result. `study.run(checkpoint=path, checkpoint_every=k)` writes the run state atomically (design, chain, schedule,
optimizer, response scales, random states); `study.run(resume=path)` in a study built from the same configuration
continues it, and the resumed MMA, GCMMA or OC run is bit for bit the uninterrupted one
([`checkpoint_onkayit.md`](docs/olcumler/checkpoint_onkayit.md)). A physics with its own state saves it too when it
provides `checkpoint_state()`; `NonlinearElasticity` does (warm start, cutoff floor, model epoch), so a resumed
non-linear run is also bit for bit ([`kullanilabilirlik_onkayit.md`](docs/olcumler/kullanilabilirlik_onkayit.md)). From YAML: `run: {checkpoint_every: k}` and
`python -m toporlogy run CONFIG --out DIR --resume`. When the physics changes its model (the adaptive cutoff of the
non-linear energy interpolation), `Study` resets the optimizer so that asymptotes of the old model are not reused
(`reset_on_model_change`, default on; [`model_donemi_onkayit.md`](docs/olcumler/model_donemi_onkayit.md)). The energy interpolation sees the real
density: `Study` hands the physics the inverse of its SIMP / RAMP interpolation, so γ stays right when the SIMP
exponent is continued ([`gercek_yogunluk_onkayit.md`](docs/olcumler/gercek_yogunluk_onkayit.md)). `run.start`
perturbs the uniform start (`{type: cosine, amplitude, periods}` or `{type: random, amplitude}` with `run.seed`;
`study.perturbed_start(spec)`), for objectives at which a uniform design is stationary
([`baslangic_tasarimi_onkayit.md`](docs/olcumler/baslangic_tasarimi_onkayit.md)). To give boundary conditions by geometry instead of DOF numbers, use `toporlogy.boundary`
(`BoundaryConditions`, `OnCylinder`, `BearingLoad`, `RemoteForce`, `check()`). For surfaces, use
`toporlogy.post.finalize(...)`.

## Preliminary design exploration

`explore` narrows the design space with as few optimisation runs as it can, before you commit to fine-mesh final
runs. Each `--var` is a config path with a range. `--require` states what an acceptable design must deliver, and
`--minimize` / `--maximize` states what is better:

```powershell
python -m toporlogy explore examples/mbb2d.yaml --var constraints.0.upper=0.25:0.6 --var chain.0.rmin=1.2:3.5 --minimize volume --require "objective<=300" --budget 30 --high-budget 10 --low run.max_iter=25
```

What it does, in order:

1. **Space-filling start.** It runs a maximin Latin hypercube, about 10 runs per variable.
2. **Waves.** It fits a Gaussian-process surrogate to every output. Half of each batch improves the goal
   (constrained log expected improvement). The other half goes where the surrogate is least sure whether a design
   meets `--require`. Designs whose implausibility exceeds 3 are ruled out, as in history matching.
3. **Bridge (optional).** With `--high-budget`, the waves use the cheap analysis given by `--low` overrides. A
   few expensive runs then calibrate a two-fidelity co-Kriging model, `high ≈ ρ·low + δ`.
4. **Candidates.** From the near-optimal region it picks `--candidates` designs far from each other and runs them
   with the expensive analysis. It reports the predicted value, the computed value and their standardised error.

The report gives:

- the range of each variable that is not ruled out, and the near-optimal range;
- a warning when the near-optimal region reaches a limit you gave, because the best design may lie outside it;
- Sobol screening of variables with no visible effect;
- the surrogate's leave-one-out Q²;
- the `run` command for the best verified design.

`--workers N` runs the cache misses of a wave in N processes (each with `TOPORLOGY_TORCH_THREADS` threads); the
rows, the cache and the report are the same as with one process.

Every run goes through a cache keyed by the resolved config and the source code. A repeated or extended exploration
re-uses finished runs; `--reuse-any-code` also accepts runs made by other code and counts them in the report.
`exploration.json` and `samples.csv` hold every run.

From Python, `explore(space, evaluate, ...)` works with any `evaluate(points, fidelity)` function, including
analytic models:

```python
from toporlogy.optimization.design_space import DesignSpace, DesignVariable
from toporlogy.optimization.exploration import Objective, explore
from toporlogy.optimization.history_matching import Requirement

space = DesignSpace((DesignVariable("t", 1.0, 5.0), DesignVariable("w", 10.0, 40.0)))
def evaluate(points, fidelity):
    return [{"outputs": {"mass": p["t"] * p["w"], "stress": 900.0 / (p["t"] * p["w"] ** 0.5)}} for p in points]
res = explore(space, evaluate, budget=30, objectives=[Objective("mass")],
              requirements=[Requirement("stress", upper=60.0)], candidates=3)
res.final["region"], res.final["best_verified"]
```

Measured behaviour, the five pre-registered checks that failed, and an MBB demonstration:
[`kesif.md`](docs/olcumler/kesif.md). Robustness checks (property tests, mutation testing, branch coverage, fault
injection, modularity measure): [`kesif_saglamlik.md`](docs/olcumler/kesif_saglamlik.md). Sources, with what was read of each:
[`kesif_kaynakca.md`](docs/olcumler/kesif_kaynakca.md).

## Limits that hold on the finished part

Densities can hold every limit that the part made of them breaks. In `examples/research/strong_mbb2d.yaml` the first
part had 1.48 times the stress that was allowed. So the limits of a design are asked for again on the part:

- **The part.** `post: [{type: returned_part}]` cuts it out of the mesh along the outline of the design, with the loads
  and supports of the file on faces of the same names, and calculates every limit on cells that are halved until the
  values change by less than `within`. The last value plus its last change is held against the limit. With `rounds` the
  design goes on with stresses that are corrected where the part broke a limit, and it keeps every correction. The beam
  needs one such round, the bracket among the six parts below three.
- **Why a run ended.** `run: {kkt_tol: 1.0e-4}` stops at the conditions of an optimum instead of at a small step.
  `summary.json` says which of the two it was, that the count of iterations ran out, or that the constraints cannot be
  met together.
- **Derivatives.** Every response states its quantity, its assumptions and where it has no derivative.
  `python -m toporlogy validate FILE --derivatives` holds all derivatives of a file against differences first.
- **What can be a limit** besides compliance, volume, stress, displacement and frequency: life under blocks of load and
  under starts and stops, buckling also because of heat, the stress while a part warms up, and the probability that a
  limit is missed (`reliability`). From Python also the load at which a structure with a crooked shape gives way
  (`optimization.collapse`), the sound that a panel lets through (`optimization.sound`), and divergence and flutter of
  a wing (`optimization.flutter`).
- **Outlines and sections** instead of densities: `shape_study` and `sizing_study`, from Python.
- **An audit** of a stored design: `optimization.audit` builds its study anew, compares every stored value, tests the
  derivatives, puts the values of the part and their errors beside them, and gives a rival the same number of
  evaluations.

| Example | What came out |
|---|---|
| [`arch_against_collapse.py`](examples/foundations/arch_against_collapse.py) | an arch for 100 N: 16.6 g with one width, 14.9 g designed by its collapse load; the 7.6 g that linear buckling asks for give way at 39 N |
| [`tailored_wing.py`](examples/foundations/tailored_wing.py) | a wing swept forward without divergence and flutter below 30 m/s: 37.5 g with equal plies, 26.3 g balanced, 24.4 g with free angles |
| [`quiet_panel.py`](examples/foundations/quiet_panel.py) | a stepped panel keeps back 21.2 dB between 100 and 300 Hz, the even one of the same mass 17.2 dB |

None of these was made or measured. What was asked before the first run, what came out and what was missed:
[gate G5](docs/foundation_plan/gates/G5.md).

### Six parts from the load to the design

[`examples/demonstrators/`](examples/demonstrators) takes six parts through the whole library, each with one file of
numbers and targets that was written before the first run: the support of an instrument box, a composite wing, a
sandwich panel, a shaft with a disc, a bolted joint and an optimized bracket. Where it is possible another program
calculates the same mesh. The reports, with the targets that were missed: [demonstrators](docs/foundation_plan/demos/README.md).

```powershell
python examples/demonstrators/a_equipment_support.py --reduced
```

## Architecture

The library follows the optimisation pipeline. Every stage is a module that can be used alone or replaced. Every
module, class and config component has one name: there are no alias modules and no second names for old paths.

| Stage | Module | Provides |
|:---|:---|:---|
| Tensors and materials | `core` (`tensor`, `linear_elastic`, `anisotropy`, `material`, `material_field`, `constitutive`, `laminate`, `mass_properties`, `vtu`; `material_data`, `material_selection`, `johnson_cook`, `crystal`, `lattice`, `heat_transfer`, `bolted_joint`, `random_vibration`, `shock`; `rigid_motion`, `damping`, `cross_spectra`, `stress_peaks`, `irregular_noise`, `critical_plane`, `spectral_fatigue`; `laminate_section`, `lamination`, `sandwich`, `sublaminate`, `ply_damage`, `cohesive`) | tensor algebra, linear elastic family, directional analysis, failure strengths, phase material fields, the constitutive protocol (SVK, neo-Hooke, J2 plasticity), lamination theory, mass properties, VTU I/O; sourced material records and Ashby indices, high-rate strength, texture, lattice laws; relations for thermal boundary conditions, bolts, vibration, shock, rotation, damping and fatigue that need no mesh; sections, instabilities and damage of laminates and sandwiches |
| Geometry | `geometry` | CSG primitives, STL voxelisation with partial volumes, bore detection |
| Exact geometry | `cad` (`model`, `files`, `findings`, `healing`, `features`, `identity`, `simplify`, `assembly`, `contacts`, `middle`, `sheets`, `cross_sections`, `patches`, `triangle_faces`, `reconstruct`, `makeable`, `parameters`, `freecad`) | faces, edges and solids as plain data beside OpenCASCADE's own; files with units, names and faults; features; middle surfaces, axes and sections; faces for a finished density; FreeCAD as a program of its own |
| From a drawing to an answer | `workflow` | meshes with sizes by feature and thickness, estimates for left-out details, solids, shells and beams in one model, assemblies, studies over dimensions and tolerances, rebuilt designs, results that know which drawing they came from |
| Other programs | `exchange`, `execution` (`second_opinion`, `stored_results`) | Abaqus, CalculiX and Nastran files with a report of what is not understood; HDF5 with XDMF, VTU; the same part calculated by CalculiX |
| Boundary conditions | `boundary` | 18 geometric selectors; 5 support types (fixed, roller, symmetry, pinned bore, springs); nodal and 9 distributed load types incl. bearing and remote loads; load cases and combinations; resultant and rigid-body checks |
| Design chain | `design` (`chain`, `pde_filter`, `interp`, `phases`, `manufacturing`) | cone density filter, Helmholtz (PDE) filter, tanh projection, keep/void regions; SIMP, RAMP, Hashin–Shtrikman and multi-phase interpolation; AM overhang filter, symmetry, extrusion and pattern tying, casting/milling pull direction |
| Physics | `fem`, `solvers` | Q4, Q4IM, H8 and H8IM elasticity with any material D (per element if needed) or element tensors (`tensor_elastic`); geometrically non-linear elasticity; heat conduction, steady and transient (`transient_heat`); thermoelasticity (`thermoelastic`, also as Study physics `physics: {type: thermoelastic, alpha, delta_T}` with compliance F_totᵀ U); Newmark dynamics (`dynamics_newmark`); modal analysis; linear buckling; periodic homogenisation (`homogenization`, large voxel cells `homogenization_fft`); steady heat with convection and radiation (`steady_heat`); laminar flow and conjugate heat (`flow`); `thermomechanical`; harmonic and random vibration (`harmonic`, `random_response`); Mindlin–Reissner plate bending (`plate`, Q4 with reduced shear); layered shells (`laminated_shell`, `shell_nonlinear`) and structures on moving supports (`base_motion`); [structural dynamics](#structural-dynamics) (`modal_analysis`, `body_motion`, `free_body`, `frequency_response`, `resonance`, `transient`, `multi_axis_random`, `rotating`, `cubic_model`, `bloch`, `koiter`, `imperfect`); the general-mesh package `fem.mesh`; direct (SuperLU, supernodal Cholesky), multigrid, Newton and arc-length solvers (`solvers.newton`, `solvers.continuation`) |
| Responses | `optimization` | compliance, end compliance, volume, phase volume, mass, cost; robust minimum solid/void size; maximum thickness; one-body constraints; eigenfrequencies; von Mises stress and failure indices; buckling load factor; displacement; temperature, dissipated flow power and pressure drop; compliance after a loss (`fail_safe`); vibration amplitude (`harmonic`), peaks, mean square and stress of a band (`band`); cycles (`fatigue`); gap between bands of waves (`band_gap`); sums and ratios of responses; least-volume trusses (`truss_layout`) |
| Method toolkit | `optimization` (`aggregates`, `local`, `benchmark`, `diagnostics`, `stress_recovery`, `stress_singularity`, `implicit`, `mode_tracking`, `uq`, `pareto`, `identification`, `rom`, `laminate_failure`) | six smooth aggregates with proven bounds; any local criterion as one aggregated constraint or as an augmented Lagrangian; evaluation of the thresholded design; optimizer-independent first-order optimality; stress output types; peak-stress convergence diagnosis; implicit differentiation of a residual; mode tracking by MAC; sampling and uncertainty propagation; Pareto scalarisations; parameter identification; POD reduced models; first-ply failure; lay-ups (`laminate_design`, `laminate_responses`, `stacking`, `whole_plies`, `imperfect_panel`, `fiber_steering`) |
| Preliminary design | `optimization` (`design_space`, `surrogate`, `acquisition`, `history_matching`, `exploration`), `execution.exploration_runs` | Gaussian-process (Kriging) surrogate with REML hyperparameters and closed-form leave-one-out; recursive two-fidelity co-Kriging; log expected improvement, probability of feasibility, 2-D expected hypervolume improvement; history-matching waves that rule out the space that cannot meet the requirements; diverse candidates verified by real runs; a run cache keyed by the resolved config and the source code |
| Optimisation | `optimizers`, `optimization.study` | OC and SiMPL (volume-like constraints, one or several), MMA and GCMMA (any number of constraints), continuation of β and of the interpolation exponent, multiplier updates, move-limit control; run folders with git revision |
| Configuration | `configuration` (`registry`, `catalog`, `units`) | YAML components; schema version and unit-checked values; versioned catalogs of elements, physics, solvers, benchmarks and materials; a compatibility matrix checked at build time |
| Post-processing | `post` | density → signed distance → topology-preserving opening/closing → exact functional faces → smooth surface (optionally clipped to the exact CAD envelope) → manufacturing checks → T10 re-analysis with a mesh-convergence verdict → STL/PLY/OBJ, faceted STEP; symmetry report |

## Materials and tensors

```yaml
material:
  E0: 40000.0                       # with orthotropic: must equal E1 (the modulus the interpolation scales)
  plane: stress                     # 2-D only: stress | strain
  orthotropic: {E1: 40000, E2: 9000, E3: 9000, G12: 4000, G13: 4000, G23: 3200,
                nu12: 0.28, nu13: 0.28, nu23: 0.4, angle: 30}        # or axes: [[1,0,0],[0,1,0]] in 3-D
  strength: {Xt: 1500, Xc: 1200, Yt: 50, Yc: 200, S12: 70, safety_factor: 1.5}
  # isotropic strength: {tension: 300, compression: 450, safety_factor: 1.5}
```

**Tensor core (`core.tensor`).** One implementation for NumPy and Torch; Torch paths are differentiable. It covers:

- Voigt order `[xx, yy, zz, yz, xz, xy]`, with separate maps for stress (physical shear) and strain (engineering
  shear);
- the orthonormal Mandel form, used for eigenvalues and condition numbers;
- rotations and invariants;
- kinematics from F to the Hencky strain, with explicit errors for J ≤ 0;
- the PK1, PK2, Kirchhoff and Cauchy stresses. PK1 has no Voigt form and is refused.

Every other module calls this core; there is no second copy of the mathematics.

**Linear elastic family (`core.linear_elastic`, `core.anisotropy`).**

- `ElasticTensor` is built from isotropic, cubic, transversely isotropic or orthotropic constants, or from C or S.
  It refuses a non-symmetric matrix (no silent symmetrisation) and a matrix that is not positive definite (Cholesky
  plus a scaled Mandel eigenvalue).
- Strong ellipticity is checked by sampling the acoustic tensor.
- Plane stress eliminates σzz, σyz and σxz together. Eliminating σzz alone is 26 % off after a general rotation.
- Directional analysis gives E(n), ν(n, m), G(n, m) and the linear compressibility β(n). The extrema of ν over m
  come from a 2 × 2 eigenproblem; the extrema over n are sampled and refined, and labelled as such.
- Derivatives: dC/dparameter, dS = −S dC S, rotated stiffness, plane-stress condensation, and an SPD-preserving
  Cholesky parametrisation.

**Interpolation admissibility.** `hs_admissible_exponents(nu, dim, plane)` gives the SIMP exponent below which SIMP
violates the Hashin–Shtrikman bounds of a porous solid. At ν = 0.3 it is 3.08 in 2-D plane stress, 3.5 in 2-D plane
strain and 2.63 in 3-D. So p = 3 is not admissible in 2-D at ν = 0.3. The Hashin–Shtrikman interpolation
(`interpolation: hashin_shtrikman`) does not penalise grey material: use it to judge a grey design.

**Phases with their own tensors and the fibre angle (`core.material_field`, `design.phases`,
`design.orientation`).** `interpolation: tensor_phases` mixes phases that each have their own `ElasticTensor`
(own ν, anisotropy and orientation) as a convex combination of positive definite tensors (rules `simplex` and
`recursive`; the latter equals `multiphase_simp` for scalar multiples of one D). `physics: tensor_elasticity`
solves it on Q4 / H8 with the adjoint dJ/dC. In 2-D the fibre angle is a design block
(`embed: {angle: {location: element | global, rmin}}`), filtered in the doubled-angle representation so that +89°
and −89° average to 90°. Checked against Voigt/Reuss bars, an independent assembly, the off-axis modulus in closed
form and a 1-D angle sweep, whose minimum MMA and GCMMA both reach (a variable that swings around an optimum inside
its bounds is brought to rest, see `optimizers/mma.py`). In 3-D the block designs the fibre direction (azimuth
and elevation; `elevation_bounds`, `elevation_start`, `keep_elevation`) of phases transversely isotropic about
their axis 1. The stiffness depends on a ⊗ a only (Spencer's form), and the filter acts on that orientation
tensor, so neither the sign of a nor the poles enter
([`aci3d_onkayit.md`](docs/olcumler/aci3d_onkayit.md), example `examples/research/fiber_angle_cantilever3d.yaml`).

**Constitutive protocol (`core.constitutive`).** Material laws share one protocol: small or finite kinematics,
explicit stress and tangent measures, a trial state that never touches the committed one, commit only after a
converged step. It covers St. Venant–Kirchhoff and neo-Hooke (moved, bit for bit the same results), small-strain
linear elasticity and J2 plasticity with isotropic hardening (radial return, consistent tangent; closed-form
material-point checks, FE loading/unloading, dissipation and energy balance). A pressure can follow the deformed
surface (`fem.follower.FollowerPressure`; YAML `follower_where` / `follower_p` on `nonlinear_elasticity`): the
unsymmetric load stiffness enters Newton, which then factors by sparse LU, and the adjoint uses the transposed
tangent ([`takipci_yuk_onkayit.md`](docs/olcumler/takipci_yuk_onkayit.md)).

**Laminates (`core.laminate`, `optimization.laminate_failure`).** Classical lamination theory: ply Q and Q̄, ABD,
thermal resultants, ply stresses, angle and thickness derivatives; first-ply failure by Tsai–Wu and Hashin
(strengths are user input). Structures of laminates: [below](#laminated-and-sandwich-shells).

Records: [`tensor_elastisite.md`](docs/olcumler/tensor_elastisite.md),
[`malzeme_modelleri.md`](docs/olcumler/malzeme_modelleri.md), [`malzeme_tasarimi.md`](docs/olcumler/malzeme_tasarimi.md),
[`nonlineer_cozucu.md`](docs/olcumler/nonlineer_cozucu.md), [`laminat_uq.md`](docs/olcumler/laminat_uq.md).

### Physical material models (Foundations II)

Material-point laws with physical parameters (Pa, s, K, J/mol) and physical time, separate from the unit-modulus laws
above (`docs/foundations/MATERIAL_CONTRACT.md`): `MaterialRequest.step = TimeStep(t, dt, T, T_prev)` carries time and
temperature; `drive_material_point(..., times=, temperatures=)` integrates mixed strain/stress histories; these
models set `physical = True` and the element-modulus FE physics refuse them.

| Module | Content | Evidence |
|---|---|---|
| `core.properties` | E(T), ν(T) / K(T), G(T) from two independent functions, piecewise-linear / PCHIP / polynomial properties with validity box (no extrapolation), ε_th = ∫α dT, enthalpy, thermoelastic point | `docs/foundations/prereg/P_properties.md` |
| `core.viscoelastic` | Maxwell, Kelvin–Voigt, SLS, Burgers closed forms; 3-D generalized Maxwell with independent shear and bulk Prony series (exact piecewise-linear update, algorithmic tangent, energy, dissipation); WLF / Arrhenius shift; DMA complex moduli | `prereg/V_viscoelastic.md` |
| `core.creep` | Norton and Norton–Bailey (time / strain hardening) J2 creep, Arrhenius factor, adaptive long-hold integration with rollback | `prereg/C_creep.md` |
| `core.viscoplastic` | physical J2, Perzyna overstress, Eyring rate law, Drucker–Prager (associated and non-associated) | `prereg/R_rate.md` |
| `core.cure` | n-th order and Kamal–Sourour cure kinetics (bounded implicit step), DiBenedetto Tg, reaction heat, chemical shrinkage, Avrami / Nakamura crystallisation | `prereg/TS_cure.md` |
| `core.spectral` | functions of symmetric tensors (exp, log, sqrt, power) with Fréchet derivative, JVP, VJP at repeated eigenvalues | `prereg/T_spectral.md` |
| `core.viscoelastic_aniso`, `core.fractional` | anisotropic generalized Maxwell (PSD branch tensors); fractional Maxwell/KV/Zener with Mittag-Leffler and a Prony bridge | `prereg/VA_anisotropic_ve.md`, `prereg/VF_fractional.md` |
| `core.creep_plasticity`, `core.thermomechanics` | coupled J2 creep + plasticity (one local residual); adiabatic Perzyna with Taylor–Quinney heating | `prereg/C8_creep_plasticity.md`, `prereg/R5_adiabatic.md` |
| `core.thermoplastic`, `core.micromechanics` | glass-transition property model, crystallinity mixing, crystallising point; Voigt/Reuss, Hashin–Shtrikman, Mori–Tanaka, SIMP/RAMP admissibility | `prereg/TP_thermoplastic.md`, `prereg/MM_micromechanics.md` |
| `fem.mesh.history` | small-strain history solid on a general mesh (Newton, commit after convergence, rollback, reactions); every physical model above checked against its material point | `prereg/H_history.md`, `H6_physical_models_fe.md`, `H8_more_models_fe.md` |
| `fem.mesh.cure_slab`, `fem.mesh.nonlinear_heat` | coupled thermo-chemical cure slab with residual stress; nonlinear transient heat with k(T), ρc_p(T) in enthalpy form | `prereg/TS7_cure_slab.md`, `prereg/NH_nonlinear_heat.md` |
| `fem.mesh.topology`, `quality`, `locate` | mesh validation by id, quality with a Jacobian certificate, inverse map / point location, renumbering | `prereg/M_mesh.md` |
| `solvers.saddle` | saddle-point block operator, Schur complement, block-diagonal (MINRES) and block-triangular (GMRES) preconditioners | `prereg/L6_saddle.md` |
| `solvers.eigen` | eigenpair reliability report (backward error, clusters by principal angles), MAC, mode tracking through sweeps, shift-invert with refusal of a shift at an eigenvalue, buckling pencil with stated load convention | `prereg/L6e_eigen.md`, `EIGEN_RELIABILITY.md` |
| `fem.mesh.constraints` | general linear constraints (fix, tie, MPC, periodic with macro jump) by elimination, Lagrange or penalty; contradictory/redundant sets refused; reactions and multipliers | `prereg/F34_assembly.md`, `ASSEMBLY_CONSTRAINTS.md` |
| `fem.mesh.homogenization` | periodic homogenisation of a cell given as a general (skew) mesh, elasticity and conduction, with self-adjoint design sensitivities | `prereg/MH_mesh_homogenization.md` |
| `optimization.cell_topology` | inverse homogenisation on a periodic mesh: periodic density filter, tanh projection with β continuation, SIMP, MMA; bulk modulus (0.99 of the Hashin–Shtrikman bound) and auxetic objectives (compliance-based ν12 with E1, E2, G12 bounded: ν12 = −2.34); move limit per β stage, warning when the returned cell misses a bound | `prereg/IH_inverse_homogenization.md`, `IP_projection.md`, `IA_auxetic_cell.md`, `IAb_auxetic_compliance.md`, `IAc_auxetic_bounded.md` |
| `optimization.material_identification` | Prony / Norton identification, identifiability SVD, data records with units and validity box | `prereg/D_identification.md` |
| `optimization.viscoelastic_topology` | compliance at service times of a viscoelastic structure (temperature history via WLF/Arrhenius), min–max over times, robust over material samples, exact discrete history adjoint with optional checkpointing, KKT stop; YAML via `analysis: {type: history}` | `prereg/VO_viscoelastic_topology.md` |
| `optimization.creep_topology` | compliance at a service time under Norton creep (optionally with an Arrhenius temperature history), exact history adjoint | `prereg/CO_creep_topology.md`, `CO6_creep_topology.md` |
| `optimization.material_cards` | material cards (dict / YAML) with explicit units, provenance and validity box; synthetic examples in `examples/foundations/materials/`. Schema 2: every number carries its class (measured, literature, fitted, assumed, synthetic) and source, a field without a record is printed as NOT RECORDED; five examples in `materials2/`, three of real materials | `prereg/P05_material_cards.md`, `SB3_material_card_2.md`, `MATERIAL_CARDS.md` |
| `core.conformance` | one suite for every law: objectivity, tangent, energy balance, restart, limits; 23 planted faults are all found | `prereg/SB1_conformance.md` |
| `core.validity` | rotation, strain, stress and rate ranges, checked in the history solver; loss of ellipticity; a small-strain metal law warns beyond about 0.4° of rotation | `prereg/SB2_validity.md` |
| `core.update_derivative` | derivative of the state update by strain and old state for 21 laws, by the parameters for twelve of them, as products with vectors; a law without one says so | `prereg/SC1_update_derivative.md` |
| `core.regions` | several laws in one body | `prereg/SC2_history_adjoint.md` |
| `fem.mesh.mixed.MixedKG` | K-based u–p mixed elasticity (valid at ν = 0 and ν → 0.5, exact incompressibility) | `prereg/X_mixed.md` |
| `fem.mesh.adaptivity` | residual / ZZ error indicators, Dörfler marking, newest-vertex bisection of T3 meshes | `prereg/A_adaptivity.md` |
| `solvers.diagnostics` | backward / forward error report, inertia, Krylov solvers with structural checks, gauge solve, iterative refinement | `prereg/L_solver.md` |

| `core.johnson_cook` | flow stress with rate and temperature, adiabatic heating, ductile failure; constants of Ti-6Al-4V and 2024-T3 from DOT/FAA/AR-03/57 | `prereg/TMD_T9_materials.md` |
| `core.crystal` | slip systems, Schmid and Taylor factors of cubic crystals, textures, r-values and Hill48 coefficients from them; ⟨M⟩ = 3.0667 for a random fcc metal (literature 3.067) | `prereg/TMD_T9_materials.md` |
| `core.lattice`, `fem.homogenization_fft` | eleven lattices (gyroid, diamond, primitive, I-WP, struts) with homogenised stiffness laws; periodic homogenisation of 48³ voxels in about ten seconds, equal to the direct solver to 4e-15 | `prereg/TMD_T10_lattice.md` |

The parameters in these tests are synthetic, apart from the Johnson–Cook constants and the cards of 6061-T6 (handbook
minimum values), IM7/8552 and printed IN625 (published tests), whose numbers were copied from tables and not compared
with the printed page by a second person. Registered checks that fail are strict xfails in `docs/vv_kutugu.json`; those
that are closed stand in `docs/vv_kapanan.md` with the reason, and [`docs/degisen_varsayilanlar.md`](docs/degisen_varsayilanlar.md)
lists the defaults that changed with them. Live status: `docs/foundations/STATUS.md`.

## Physics

```yaml
material:
  E0: 40.0
  orthotropic: {E1: 40, E2: 9, E3: 9, G12: 4, G13: 4, G23: 3.2, nu12: 0.28, nu13: 0.28, nu23: 0.4,
                angle_field: fibre_angle.npy}          # degrees per element (2-D); axis_field in 3-D
  phases: [{name: soft, E: 10, density: 0.6, cost: 1}, {name: stiff, E: 40, density: 1.0, cost: 4}]
interpolation: multiphase_simp
physics: {type: nonlinear_elasticity, material: svk}   # or neo_hooke (isotropic)
objective: end_compliance
constraints:
  - {response: {type: phase_volume, phases: stiff}, upper: 0.2}
```

| Capability | Verified by | Record |
|:---|:---|:---|
| Orthotropic, rotated and plane-strain elasticity, also per element (`angle_field`, `axis_field`), in `Elasticity`, `Modal`, `LinearBuckling`, `FailureIndex` and the T10 re-analysis | isotropic case = closed forms to 1e-14; 2-D plane strain = 3-D slab with w = 0 to 1e-10; two-orientation strip in parallel / series = Voigt / Reuss to 1e-14; gradients ≤ 2e-7 | [`eleman_yonu.md`](docs/olcumler/eleman_yonu.md) |
| Several solid phases + void sharing one unit D (`material.phases`, `multiphase_simp`); `phase_volume`, `mass`, `cost`; `phase_report` | one phase = SIMP bit for bit; two-material bar in series / parallel to 1e-14; gradients ≤ 1.6e-7; no published compliance to compare with (NOT VERIFIED) | [`cok_malzeme.md`](docs/olcumler/cok_malzeme.md) |
| Density optimisation on a general mesh (`optimization.mesh_topology`; in `Study` through `MeshDomain`; YAML `domain.type: mesh` with Q4 / T3 / H8 / T4, load cases, combinations, per-case supports, VTU output; compliance, volume, stress, buckling and lowest frequency as objective or limit, MMA or GCMMA: [`SC7`](docs/foundations/prereg/SC7_mesh_yaml.md)) | equals the grid path on `Mesh.from_domain` (filter ≤ 1e-14, compliance 2.7e-14); gradient on distorted Q4 / T3 meshes ≤ 2e-8 | [`ag_topoloji_onkayit.md`](docs/olcumler/ag_topoloji_onkayit.md) |
| Flat-facet shell (`fem.shell`: rectangular facets in 3-D, 6 DOFs per node, membrane + Mindlin bending + drilling penalty; YAML `domain.type: shell` on a cylinder or rectangle, same keys as the mesh path) | six rigid modes on a curved segment; pressurised tube equals its exact faceted solution (≤ 6e-10); pinched ring and Navier plate converge at second order; gradient 1.8e-11; bending patch 7.5e-14, at a thousandth of the length in thickness 1.1e-12 (rounding); the artificial drilling stiffness changes the compliance of curved shells by 0.6 to 21 % between 1e-4 and 1e-2: use `LaminatedShell` for them (0.009 % at most) | [`kabuk_onkayit.md`](docs/olcumler/kabuk_onkayit.md) |
| Mindlin–Reissner plate (`fem.plate`: Q4, bending 2 × 2, shear 1 point) | Navier series of the hard simply supported plate: centre deflection 2.2e-4 (a/t = 10) and 3.1e-4 (a/t = 100) at 32 × 32, second order; thin limit 3.1e-4; full shear integration locks; design gradient 8.8e-7 | [`plaka_onkayit.md`](docs/olcumler/plaka_onkayit.md) |
| Thermoelastic compliance (`physics: thermoelastic`: uniform temperature rise, design-dependent thermal load) | ΔT = 0 equals elasticity to 6e-14; value equals the direct solve exactly; design gradient 4.5e-8 (2-D) / 1.2e-9 (3-D) | [`termoelastik_study_onkayit.md`](docs/olcumler/termoelastik_study_onkayit.md) |
| Geometrically non-linear statics (`physics: nonlinear_elasticity`: Total Lagrangian, Q4 / H8, St. Venant–Kirchhoff with any D or compressible neo-Hooke; energy interpolation for void) and `end_compliance` | uniaxial tension closed form 2e-14; cantilever elastica −0.13 %; tangent 1.9e-10; design gradient 1.2e-9; quadratic error contraction | [`geometrik_dogrusal_olmama.md`](docs/olcumler/geometrik_dogrusal_olmama.md) |
| 2-D incompatible-mode element `Q4IM` (Wilson's Q6), also in the geometric stiffness | pure bending exact (Q4 −11 %); Ferrari & Sigmund 2019 column: Q4 20 × 2 gives their published error 0.119 | [`malzeme_modelleri.md`](docs/olcumler/malzeme_modelleri.md) |
| Heat conduction, modal analysis (eigenfrequencies with KS aggregation of repeated eigenvalues) | conduction second order on three grids; first bending frequency 0.997–1.001 of Euler–Bernoulli (H8IM) | `test_fem_mms_extended.py`, `test_modal.py` |
| Follower pressure (`fem.follower`, `NonlinearElasticity(follower=...)`) | at u = 0 = the dead face pressure to 1e-14; load stiffness = central differences 3.7e-10 (2-D), 5.2e-10 (3-D); rotates with a rigid rotation; closed surface: zero net force, symmetric stiffness (open face: not symmetric); stretched strip and bar = semi-analytical stretch to 1e-10 (1.1530 against 1.1597 under a dead load); design gradient 7.2e-10 at a load that Newton's method reaches (not at the registered one, which would bend the beam by 2.7 times its length in the linear solution) | [`takipci_yuk_onkayit.md`](docs/olcumler/takipci_yuk_onkayit.md) |
| Newton and path following (`solvers.newton`, `solvers.continuation`: load control, displacement control, Crisfield arc length), failure codes, line search with residual or energy merit | shallow truss snap-through against its closed form; FE arch: arc length = displacement control to 7.3e-15 | [`nonlineer_cozucu.md`](docs/olcumler/nonlineer_cozucu.md) |
| Critical points on the path (`solvers.continuation`: `find_critical`, `locate_critical`, limit / bifurcation classification by tangent inertia, `switch_branch`) | symmetric and asymmetric bifurcation and limit point against closed forms; FE column and the arch: its bifurcation is found and the secondary branch followed; the critical load itself is certain to about 1e-9 | [`catallanma_onkayit.md`](docs/olcumler/catallanma_onkayit.md) |
| Imperfection sensitivity (`solvers.imperfection`: mode-shaped load imperfection, imperfect path, first limit point, Southwell) | asymmetric two-DOF model: limit loads = closed form to ≤ 6.5e-12 at a = −1e-4, −1e-3, −1e-2, exponent 0.476; 4 × 80 column: no limit point to 1.005 λ_lin, Southwell λ_lin − 5.1e-4, a − 8.3e-4; the linear answer to the imperfection has a backward error of 5.9e-17 | [`burkulma_kusur_onkayit.md`](docs/olcumler/burkulma_kusur_onkayit.md) |
| Design sensitivities of J2 plasticity (`NonlinearElasticity.solve` with a stateful model: discrete path adjoint over the load increments; response `PlasticDissipation`, Python API) | against central differences: linear hardening 1.9e-8, Voce 3.0e-8, H8 9.8e-8; elastic path = `Elasticity` to 6e-13; the last-tangent shortcut is off by 1–2 % (PS6), so it is not used | [`plastik_duyarlilik_onkayit.md`](docs/olcumler/plastik_duyarlilik_onkayit.md) |
| General-mesh FEM (`fem.mesh`: Q4, Q9, T3, T6, H8, T4, T10; signed-Jacobian check, tags, boundary facets, nonzero Dirichlet, consistent tractions, reactions, rigid-mode rank check); Taylor–Hood u-p (T6-T3, Q9-Q4, T10-T4) | `Mesh.from_domain` = grid path (K ≤ 8.9e-16, u ≤ 1.3e-13); scikit-fem on seven elements (K ≤ 7.1e-16); optimal MMS rates on distorted meshes; Taylor–Hood removes the volumetric locking that Q4/T3/H8/T4 show at ν = 0.4999 | [`fem_genel.md`](docs/olcumler/fem_genel.md) |
| Periodic homogenisation (`fem.homogenization`): effective stiffness and conductivity, element sensitivities, kinematic (KUBC) and static (SUBC) bounds, post step `homogenize` | homogeneous cell = D to 1e-12; two-phase laminates = Backus closed form (2-D, 3-D) to 1e-10; Hill–Mandel; Voigt/Reuss and SUBC ≤ PBC ≤ KUBC; tiling invariance; gradients ≤ 1e-6; Study responses `effective_stiffness` / `effective_poisson`: value exact, gradient 2.9e-9 | [`homojenlestirme_onkayit.md`](docs/olcumler/homojenlestirme_onkayit.md) |
| One-way thermoelasticity (`fem.thermoelastic`), differentiable in modulus, conductivity and thermal load | free and constrained expansion (plane stress, plane strain, 3-D), rotated orthotropic α, layered conduction to 1e-12; design gradient to central differences; cutting either coupling chain is detected | [`termoelastisite_onkayit.md`](docs/olcumler/termoelastisite_onkayit.md) |
| Transient heat (`fem.transient_heat`, θ-method) and Newmark structural dynamics (`fem.dynamics_newmark`, Rayleigh damping), both differentiable through time; `Study` physics `transient_heat` and `dynamics_newmark` with `transient_thermal_compliance` and `dynamic_compliance` | backward Euler order 1.00, Crank–Nicolson 2.00, conservation to 1e-12; Newmark energy conserved to 1e-12, damping decay to 1.3e-4, order 2 against the modal solution; in `Study`: value = direct run (≤ 7.4e-16), design gradient 6.1e-11 – 3.7e-10 | [`gecici_isi_onkayit.md`](docs/olcumler/gecici_isi_onkayit.md), [`newmark_onkayit.md`](docs/olcumler/newmark_onkayit.md), [`gecici_study_onkayit.md`](docs/olcumler/gecici_study_onkayit.md) |
| Memory-bounded transient adjoint (physics option `checkpoint_every`: the response is summed during the march, segments run again in the backward pass) | default path bit-identical to the code before the change; value ≤ 1.9e-16 and gradient ≤ 3.0e-15 from the default for m = 1 … N + 5; held autograd memory at N = 64, m = 8: 1.3 % (heat) and 0.8 % (Newmark) of the default, solves 2 × | [`gecici_checkpoint_onkayit.md`](docs/olcumler/gecici_checkpoint_onkayit.md) |
| STEP output (`post.write_step`, `export` step `formats: [step]`) | STL/PLY/OBJ export bit for bit unchanged; written points = the mesh vertices bit for bit; face areas and divergence volume = the triangle mesh to 5.7e-14; every loop edge once in each direction; OpenCASCADE (gmsh 4.15.2, separate interpreter) reads one solid per body with the written face count and the mesh volume to 1e-9, and scales cm / m by 1e3 / 1e9; a holed voxel block becomes 10 faces, two with a hole | [`step_cikti_onkayit.md`](docs/olcumler/step_cikti_onkayit.md) |
| 3-D fibre direction (`angle` block in 3-D, `OrientationTensorFilter`, `stiffness_along`) | 2-D angle path bit for bit unchanged; Spencer form = rotated tensor 1.0e-15; off-axis modulus = closed form 1.0e-15; homogeneous off-axis bar compliance 5.1e-14 (after a float32 fix in the test's reference); design gradient 3.0e-8 – 6.6e-8, also at a uniform aligned start (1.1e-8); a direction-only cantilever ends 17 % below fibres along x; its fibres follow the largest principal stress (0.989, weighted by energy) and not the axis of the beam, as had been expected | [`aci3d_onkayit.md`](docs/olcumler/aci3d_onkayit.md) |
| Several phases with their own tensors and one fibre-angle field (`tensor_phases` + `angle` block) | one phase or no rotation = the earlier paths bit for bit; design gradient ≤ 4.4e-7 in 11 of 12 cases, in the twelfth 6.1e-9 by Richardson's differences (plain ones are rounding there) | [`faz_aci_onkayit.md`](docs/olcumler/faz_aci_onkayit.md) |
| Mass properties (`core.mass_properties`): mass, centre, inertia tensor, differentiable | closed forms, parallel-axis theorem, superposition to 1e-12 | [`kutle_ozellikleri_onkayit.md`](docs/olcumler/kutle_ozellikleri_onkayit.md) |

A small example of inverse homogenisation: a 30 × 30 periodic cell designed for a negative Poisson ratio has
ν12 = −1.01 after thresholding ([`auxetic_hucre_onkayit.md`](docs/olcumler/auxetic_hucre_onkayit.md); a
demonstration on a coarse grid, not a metamaterial claim).

## Heat, flow and design for service

Added on 22 December 2026, preregistered like the rest; overview, open points and the defects found on the way:
[`THERMAL_MATERIALS_DESIGN_STATUS.md`](docs/foundations/THERMAL_MATERIALS_DESIGN_STATUS.md), literature:
[`literatur_2026-12-22.md`](docs/literatur_2026-12-22.md). None of it has been compared with an experiment.

| Capability | Verified by | Record |
|:---|:---|:---|
| Steady heat (`heat_conduction`): conduction, convection and radiation, films on surfaces that move with the design; `thermal_compliance`, `mean_temperature`, `peak_temperature` | scikit-fem with convection and radiation; the 99-line heat code to 6e-13; design gradients | [`TMD_T1`](docs/foundations/prereg/TMD_T1_steady_heat.md) |
| Laminar flow and conjugate heat transfer (`flow`, `conjugate_heat`), 2-D and 3-D, stabilised Q1–Q1 | residual = scikit-fem 1e-15; Kovasznay flow second order; six published optimal designs (Alexandersen 2022) to every printed digit and iteration count; Nusselt numbers 0.1 and 0.6 %; with the exponent lowered in steps (`interpolation_continuation`) `Study` finds the merged double pipe, −1.4 % from the published loop | [`TMD_T3`](docs/foundations/prereg/TMD_T3_flow.md), [`T3b`](docs/foundations/prereg/TMD_T3b_continuation.md) |
| Thermoelasticity with the temperature of the design (`thermomechanical`); stress without the thermal strain | the coupled problem in scikit-fem ≤ 4.1e-14; clamped plate EαΔT/(1−ν); gradients ≤ 1.5e-8 | [`TMD_T4`](docs/foundations/prereg/TMD_T4_thermomechanical.md) |
| Fail-safe design (`fail_safe_compliance`) and damage map (`damage_check`) | dense solve with an element written in the test 4.8e-14; springs in series; gradients ≤ 1.6e-10 | [`TMD_T5`](docs/foundations/prereg/TMD_T5_fail_safe.md) |
| Harmonic response (`harmonic_compliance`, `harmonic_displacement`, moving base) and random vibration (`random_vibration`: RMS von Mises, fatigue) | damped bar in closed form, second order; moving base = prescribed motion 1.9e-15; beam theory −0.5 % in the root stress; Dirlik within 9 % of rainflow counts | [`TMD_T6`](docs/foundations/prereg/TMD_T6_vibration.md) |
| Bolted joints after NASA-STD-5020B (`core.bolted_joint`, `bolt_check` on the reactions of the finished design) | springs with contact 2.2e-16; pattern = rigid body on springs 3e-15; equilibrium of the reactions | [`TMD_T7`](docs/foundations/prereg/TMD_T7_bolted_joint.md) |
| Numbers for thermal boundary conditions (`core.heat_transfer`: view factors, grey enclosures, fins, convection, contact, melting) | contour and area integrals 1e-12, similarity solutions 2 %, plastic contact model 1.5 % | [`TMD_T8`](docs/foundations/prereg/TMD_T8_heat_transfer.md) |
| Lattice infill (interpolation `lattice`, `lattice_infill` → STL) | homogeniser = direct solver; bulk modulus below the Hashin–Shtrikman bound; exported density = design density per cell | [`TMD_T10`](docs/foundations/prereg/TMD_T10_lattice.md) |
| Least-volume trusses and Michell's number (`optimization.truss_layout`, `michell_reference`) | optimum proven by its dual in every run (gap ≤ 1.8e-16); Michell's cantilever approached with second order | [`TMD_T11`](docs/foundations/prereg/TMD_T11_truss_layout.md) |

## Structural dynamics

Added on 25 December 2026 after a program of seventeen packages; its state, item by item, is in
[`docs/structural_dynamics/`](docs/structural_dynamics/README.md), with a report for each part of the work (in Turkish).
Nothing here has been compared with a measurement; a blind prediction for a published impact test is registered and
not yet evaluated ([`EXPERIMENTAL_DATA_CATALOG.md`](docs/structural_dynamics/EXPERIMENTAL_DATA_CATALOG.md)).

| Capability | Verified by | Record |
|:---|:---|:---|
| Mass, centre, inertia, principal axes and how well they are known, balance in two planes (`core.mass_properties`; responses `centre_of_mass`, `inertia`, `spin_stability`, `axis_tilt`; step `mass_properties`) | polyhedra 1.1e-15; a body a million sizes from the origin 1.3e-11; seven elements against their boundary 3.9e-15 | [`DY1`](docs/foundations/prereg/DY1_mass_distribution.md) |
| Rotation of a rigid body: closed form, integrators that keep the momentum, stability of a spin, gravity gradient (`core.rigid_motion`) | DOP853 4.3e-10; Montgomery's angle 5e-15; momentum after 20 000 steps 4.9e-14 | [`DY2`](docs/foundations/prereg/DY2_rigid_motion.md) |
| Momentum of flexible bodies, and bodies without supports (`fem.body_motion`; `physics: free_body`) | momentum in large motion 1.6e-14; bordered system 8.6e-14; free beam −0.095 % | [`DY3`](docs/foundations/prereg/DY3_body_motion.md) |
| Modes with a count and bounds, effective masses in six directions, preload (`solvers.eigen_count`, `fem.modal_analysis`; step `modal_report`) | 730 counts without an error; NAFEMS FV32 0.007 % with Q9; 1080 eigenvalues inside their bounds | [`DY4`](docs/foundations/prereg/DY4_eigen_count.md), [`DY8`](docs/foundations/prereg/DY8_modal_analysis.md) |
| Damping of any form, gyroscopic terms, viscoelastic materials (`solvers.polynomial_eigen`, `core.damping`) | the published bicycle benchmark 8.6e-13; 24 of 24 viscoelastic poles 2.1e-14 | [`DY5`](docs/foundations/prereg/DY5_quadratic_eigen.md), [`DY10`](docs/foundations/prereg/DY10_damping.md) |
| Derivatives of modes; one motion followed through crossings (`solvers.eigen_derivatives`, `solvers.mode_identity`; response `tracked_frequency`) | differences 3.6e-9; all six crossings of a family of curves; the study by number swings by 63 %, by motion 0.2 % | [`DY6`](docs/foundations/prereg/DY6_eigen_derivatives.md), [`DY9`](docs/foundations/prereg/DY9_mode_identity.md) |
| Frequency response with an error bound; the largest value of a band between two bounds (`fem.frequency_response`, `fem.resonance`, `solvers.reduced_response`; step `frequency_response`) | 40 closed forms inside an enclosure 9.8e-7 wide; a sweep of 100 frequencies sees 68 % of the same peak, one of 10 000 sees 97 % | [`DY11`](docs/foundations/prereg/DY11_frequency_response.md), [`DY12`](docs/foundations/prereg/DY12_resonance.md), [`DY13`](docs/foundations/prereg/DY13_reduced_response.md) |
| Design for a band: `band_peak`, `band_rms`, `band_stress`, `excluded_band` | derivatives 1.5e-9; on one cantilever the tip accelerates 200 times less than with the highest first frequency | [`DY14`](docs/foundations/prereg/DY14_band_design.md) |
| Time integration on grids, meshes and shells (`fem.transient`) | one step 3.3e-15; wave in a bar 1.9e-15; energy 7.7e-15 | [`DY15`](docs/foundations/prereg/DY15_transient.md) |
| Random loads on several axes at once, supports that move apart, largest von Mises stress of a duration (`fem.multi_axis_random`; step `multi_axis_random`) | Lyapunov equation 1.1e-7; crossings counted in time within 1.1 standard errors | [`DY16`](docs/foundations/prereg/DY16_multi_axis_random.md) |
| Rotating structures: whirl, critical speeds, unround rotors, losses, a flexible body in space (`fem.rotating`; step `campbell`) | rotor with two degrees of freedom 4.5e-7; blade 5.5e-5; no whirl missed at 39 places | [`DY17`](docs/foundations/prereg/DY17_rotating.md) |
| Large amplitudes: folds, stability, sudden loads, thin parts on few shapes (`solvers.periodic`, `fem.cubic_model`) | elliptic integral 3.9e-12; shooting 7.9e-12; beam between walls 9e-9 | [`DY18`](docs/foundations/prereg/DY18_nonlinear_vibration.md) |
| Fatigue: critical planes, damage of random stresses, design for a number of cycles (`core.critical_plane`, `core.spectral_fatigue`; response `fatigue`; steps `fatigue_check`, `multi_axis_random`) | four criteria 4e-16; derivative 2.0e-11; an L-bracket lasts 5.7 times as long at the same volume, on one mesh | [`DY19`](docs/foundations/prereg/DY19_fatigue.md) |
| Waves in periodic structures: bands, decay, effective mass, cells designed for a gap (`fem.bloch`; response `band_gap`; step `band_structure`) | plane waves 2.7e-15; layers 4.4e-13; a gap that the usual picture shows as 15 % is at most 1.24 % wide | [`DY20`](docs/foundations/prereg/DY20_periodic_waves.md) |
| Band gaps of the medium itself, not of its mesh, for all waves (`fem.pixel_medium`, `solvers.phase_cover`; option `medium` of `band_structure`); cells designed at the waves where their gap is narrowest (options `phases: critical`, `bounds` of `band_gap`) | layers and plane waves inside the bounds, fourth order for smooth waves; the example of 2009: 99 % of the computed gap proven with 124 solutions; 150 times fewer solutions than with the slope of the bands alone | [`RB1`](docs/foundations/prereg/RB1_medium_bands.md), [`RB2`](docs/foundations/prereg/RB2_critical_phases.md) |
| The largest response of a part in a band, mesh error included; bands proven free of its natural frequencies; a modulus that scatters (`fem.pixel_structure`, `fem.pixel_response`; option `part` of `frequency_response` and `modal_report`) | exact peaks of a rod enclosed within 2 % at loss factors of 0.02 and 0.002 alike; 52 of 52 free bands found, none wrong; on a beam of 16 x 4 elements the mesh says 8298.5 to 8298.7, the part has 8510 to 8602 | [`RB3`](docs/foundations/prereg/RB3_finite_parts.md), [`RB4`](docs/foundations/prereg/RB4_part_response.md), [`RB5`](docs/foundations/prereg/RB5_parts_in_studies.md) |
| Imperfections: behaviour after buckling, worst, random and measured shapes, the largest load and its derivatives (`fem.koiter`, `fem.imperfect`) | elastica 9.4e-7 and 3.8e-5; triangular frame 1.00003 of beam theory; derivatives 9.2e-9; an arch designed for the linear critical load promises 13 % more and carries 0.8 % more with the worst deviation, one designed for the load it carries 8.1 % | [`DY21`](docs/foundations/prereg/DY21_imperfections.md) |

Limits that were written down before the first run and not met stand in the records as missed; those that concern users
are repeated under [Known limitations](#known-limitations).

Three research questions that grow out of this part, with proofs, protocols written before the experiments, and results
(refuted expectations included), are kept in [`research/`](research/README.md).

## Stress

**Stress fields.** `optimization.stress` provides the solid von Mises stress, with qp or polynomial relaxation. It
can be used as one aggregated constraint or as local constraints through an augmented Lagrangian.
`optimization.stress_regions` splits it into regional constraints (stress-level groups re-formed every iteration,
or fixed k-means regions: `regions: 4, clustering: stress_level | spatial`) and evaluates it on the robust
realisations (`realisations: [eroded, intermediate, dilated]`, one state solve each). On the L-bracket the robust
stress takes the 0/1 centroid peak from 1.04 to 0.65 × σ_lim, and regions + robust to 0.84 at 17 % less volume
than the plain constraint ([`gerilme_bolgesel_onkayit.md`](docs/olcumler/gerilme_bolgesel_onkayit.md); the
gradients agree with Richardson's differences to 3.5e-8; plain ones at h = 1e-6 are rounding).
`FailureIndex` applies any criterion of `optimization.strength` (von Mises, Tresca, Drucker–Prager, Raghava,
Tsai–Wu) with any elasticity, also per element. Tsai–Wu is positive semidefinite in its normal-stress block only for
−1/2 ≤ f12 < 1 when all three normal stresses act; a stress for which the quadratic form is negative raises
instead of returning a negative index ([`tsai_wu_kabul_onkayit.md`](docs/olcumler/tsai_wu_kabul_onkayit.md)).

**At zero density.** For exponents 0 < q < 1 the one-sided derivative of x̄^q at x̄ = 0 is +∞, and the library
sets it to 0 there. With p-norm aggregation (q·P > 1) this is the true derivative of the aggregate. With KS or a
local constraint it is a convention. Values do not change: Z1–Z5, `test_stress_zero_density.py`.

**Output types (`optimization.stress_recovery`).** A displacement solution has no single stress field, so each
reading is its own type and none is called *the* stress:

- integration points;
- element centroid;
- integration-point maximum;
- corner extrapolation;
- nodal average (never averaged across a material interface);
- patch recovery on the regular grid.

Its pre-registered checks on analytic tension and bending pass ([`gerilme.md`](docs/olcumler/gerilme.md) §1).

**Singularity diagnosis (`optimization.stress_singularity`).** `assess_peak` reads a mesh-refinement sequence. It
returns `singular — max stress not converged` when the peak keeps growing, as at a point load, a re-entrant corner
or a clamped edge. Such a peak must not be compared with an allowable.

**The L-bracket examples** (`examples/research/stress_*lbracket2d.yaml`) minimise volume under a stress limit.

- **The load pad.** The pad under the load is kept solid, and the support is joined to it by the one-body
  protection. Without both, a volume objective drops the load into void, where the relaxed stress vanishes, and
  still meets its constraints.
- **With them:**
  - the load is carried by solid material, with 0/1 compliance 2.5 × (aggregated) and 4.3 × (augmented Lagrangian)
    that of the full bracket;
  - neither 0/1 design meets the stress limit: the peak stress is 1.02–1.10 × σ_lim at the centroid;
  - the re-entrant corner is singular on refinement, so the peak has no mesh limit;
  - the aggregated run reports the violated constraint, and the augmented-Lagrangian run fails the one-body gate on
    two floating 8-cell islands; both exit with code 1.

  Record: [`gerilme.md`](docs/olcumler/gerilme.md) §3.5–3.6.

## Buckling

- **Linear buckling** (`fem.buckling`, `optimization.buckling`). The sensitivity comes by autograd through a
  Rayleigh quotient. It supports a preload (held load case), a warning when an eigenvalue cluster is cut, the share
  of the mode energy in low-density elements, and a localisation measure. `exclude` removes the stress stiffness at
  singular points.
- **Verified.** The Euler column converges with refinement (2-D 1.125 → 1.0015; 3-D H8IM 0.9975). A preload c on
  the same pattern lowers λ by exactly c (1e-8). Gradients are below 1e-8.
- **A localised mode.** The published wall's λ1 does not converge (2.85 → 1.20 from 40² to 320²), because its mode
  sits at a singular stress. The localisation measure flags this; excluding the clamp end only moves the mode to
  the next singular corner.
- **Reliability record.** Every buckling evaluation carries one (`BucklingKS.last_reliability`): a cut eigenvalue
  cluster, a mode living in grey or void material, or no buckling make it unreliable; localisation is reported.
  The modes are tracked between iterations by MAC and subspace angle (`optimization.mode_tracking`). Mesh series
  give a verdict: the Euler column and a column embedded in a void design domain converge (order 2), the wall
  with a singular clamp end does not.
- **Imperfection and post-buckling path** (`solvers.imperfection`, analysis only). A load imperfection in the shape
  of the buckling mode, (a/λ_cr) K₀ φ̂, whose linear response at λ_cr is a; the imperfect path is followed by arc
  length on the geometrically non-linear model, with the mode amplitude, the first limit point (knockdown λ/λ_cr)
  and the Southwell estimate of λ_cr. A sign change of the mode amplitude is taken as a jump to the complementary
  path and the step is refined. Verified: the limit loads of an asymmetric two-DOF model equal the closed form to
  ≤ 6.5e-12 (knockdown exponent 0.476 over a = 1e-4 … 1e-2; Koiter's ½ is the limit); on the 4 × 80 column the
  path passes 1.005 λ_lin without a limit point and Southwell gives λ_lin to −5.1e-4.

**Geometry transfer.** `post.chain.record_chain` records every step from density to surface (volume, bodies and
voids, local thickness, overshoot of the CAD envelope, watertightness) as PASS / FAIL / MEASURED / UNVERIFIED /
NOT VERIFIED, with the geometric and the structural verdict kept apart. `post.reanalysis` re-analyses the finished
shape on a staircase voxel mesh with toporlogy's H8 and, independently, scikit-fem (agreement 1.5e-12); it does not
replace the T10 re-analysis. Correcting the volume alone does not fix stress or buckling: at equal volume λ1 moved
by 10 % and the peak von Mises stress by 21 %.

Records: [`malzeme_modelleri.md`](docs/olcumler/malzeme_modelleri.md),
[`burkulma_geometri.md`](docs/olcumler/burkulma_geometri.md),
[`burkulma_kusur_onkayit.md`](docs/olcumler/burkulma_kusur_onkayit.md), `test_buckling*.py`,
`test_independent_buckling.py`, `test_imperfection.py`.

## Load histories on general meshes

A part that yields, creeps or relaxes remembers its loads, so its response needs the whole path.
`fem.mesh.history.HistoryProblem` steps any physical law through a path of loads and prescribed displacements, and
`optimization.history_adjoint` differentiates any scalar of what comes out: displacements, reactions, state and stress
of any step, by the design, the material parameters, the loads and the initial state.

```python
from toporlogy.core.constitutive import TimeStep
from toporlogy.fem.mesh.history import HistoryProblem
from toporlogy.optimization.history_adjoint import HistoryStep, SolvedHistory, external_work

problem = HistoryProblem(mesh, law)                                  # any mesh, any physical law; rubber: dilatation="projected"
path = [HistoryStep(TimeStep(n, 1.0), f, (fixed, zeros)) for n, f in enumerate(loads)]
run = SolvedHistory(problem, path, scale)                            # scale: one factor per cell, the design
values, gradients = run.gradients([external_work, lambda h: h.u[-1, tip]])     # one reverse pass for all responses
gradients[0].scale, gradients[0].parameters
```

<img src="docs/assets/overload_bracket.png" width="680" alt="Two brackets of equal volume, coloured by plastic strain. The left one, laid out for stiffness, yields in its thin upper left leg. The right one, laid out for the overload, has a thicker leg there and hardly yields.">

[`overload_bracket.py`](examples/foundations/overload_bracket.py) lays out a bracket for an overload beyond yielding. The
picture shows the meshes of the design, whose grey cells flatter the result. Cut out as solid parts and computed again on
a finer mesh, the right one still moves 7 % less at the full load and keeps 22 % of the permanent sag, with 1 % more
material; below yielding it is 0.9 % softer ([record](docs/foundations/prereg/SC6_overload_bracket.md)).

| Capability | Verified by | Record |
|:---|:---|:---|
| Gradient of a load history for the 14 small-strain laws whose update has a derivative (J2, Perzyna, Chaboche, Drucker–Prager, Hill 1948, creep, viscoelasticity, damage and others); states kept at every step or found again at every k-th | three older adjoints of the library to 1e-12, 2e-14 and 3e-13; differences ≤ 3e-9 for parameters, loads, supports and initial state; forgetting the history or the transpose is off by 130 % and 30 % | [`SC2`](docs/foundations/prereg/SC2_history_adjoint.md) |
| Stress of any criterion, linear buckling with preload, natural frequencies, and histories inside `Study` (`optimization.mesh_responses`; all but the histories also from YAML) | the grid code on a grid ≤ 4.3e-13; Taylor test on seven elements; column and cantilever against beam theory ≤ 0.2 % | [`SC3`](docs/foundations/prereg/SC3_mesh_responses.md), [`SC7`](docs/foundations/prereg/SC7_mesh_yaml.md) |
| Responses without a derivative (`optimization.events`): kinks give both sides, jumps raise `DerivativeRefused` | contact, yielding, softening, crossing eigenvalues, limit point; the sudden load drop of a bar found at 0.0195–0.0203 of its step (exact 0.0196) | [`SC4`](docs/foundations/prereg/SC4_events.md) |
| Newton with a start from the last step or the tangent, line search, step control, validity warnings, rounding-level stop; releases and nearly empty cells included | seven laws on five meshes; energy balance; a torn bar; releases of sixteen beams in 92 iterations instead of 297; seven laws against 40-digit solutions up to strains of 1e4 | [`SE3`](docs/foundations/prereg/SE3_history_newton.md), [`SE8`](docs/foundations/prereg/SE8_rounding_level.md), [`SE10`](docs/foundations/prereg/SE10_release.md), [`SE11`](docs/foundations/prereg/SE11_local_rounding.md) |
| Nine laws against NEML 1.5.4, 47 histories | stress ≤ 4.3e-13, tangent ≤ 1.1e-12 | [`SB4`](docs/foundations/prereg/SB4_neml.md) |

**Speed** (one thread, 6 GiB, bar with J2 plasticity in two steps, H8): 38 475 degrees of freedom in 14.3 s instead of
431 s; 107 163 in 68 s and 2.2 to 2.5 GB; 256 368 in 280 s and 6.1 GB. Records: [`SE1`](docs/foundations/prereg/SE1_element_products.md) to
[`SE6`](docs/foundations/prereg/SE6_finite_kernel.md), `BENCHMARKS.md`.

**Limits.** Gradients for small strains only (finite-strain laws are solved, not differentiated). In 2-D plane strain
only. No contact in a history. No derivative through a jump. YAML offers viscoelastic and creep histories on the grid;
histories on a mesh are Python.

## Laminated and sandwich shells

`fem.laminated_shell` is a layered four-node shell (MITC4, one director per node) for flat and curved surfaces: static
and thermal loads, frequencies with point masses, linear buckling, large deflections, supports that move. Stresses come
back ply by ply, between the plies and in the core. Every requirement below is a limit of the design, with an exact
derivative by the thicknesses and angles of the plies.

```yaml
domain: {type: laminate, surface: rectangle, size: [800, 500], n: [12, 8]}
variables: {t45: [0.05, 0.8, 0.3], core: [6, 40, 26]}                       # lower, upper, start
layup: {symmetric: true, layers: [[ply, 45, t45], [ply, -45, t45]], middle: [honeycomb, 0, core]}
load_cases:
  - {name: launch, loads: [{set: top, force: [0, -120000, 0], distribute: traction}], gravity: [0, 0, -196133]}
objective: mass
constraints:
  - {type: frequency, f_min: 60}
  - {type: buckling, load_factor: 1.5}
  - {type: strength, criterion: hashin, factor: 1.5}
  - {type: sandwich, factor: 1.5, knockdown: {wrinkling: 0.5, dimpling: 0.5}}
  - {type: delamination, G: 0.2774, factor: 1.5}
post:
  - {type: plies, thickness: 0.131, core_step: 1, outer: [45, -45]}            # whole plies that can be laid
  - {type: imperfect, amplitude: 0.5, of: plies}                               # the same panel, 0.5 mm out of flat
```

The complete file, with materials, supports and a box of 12 kg, is
[`laminate_panel.yaml`](examples/research/laminate_panel.yaml). The optimiser ends with plies of 0.106 mm, which nobody
can lay. The step `plies` finds the lightest stack of whole plies and millimetres of core for the same limits, 9.8 %
heavier, and excludes every lighter combination. The step `imperfect` loads that stack, slightly bent, with large
deflections: the buckling factor is 3.1, but the first limit is reached at 1.7 times the load.

<img src="docs/assets/composite_panel.png" width="680" alt="Bars of the capacity over the requirement for each way in which a satellite panel of 1.04 kg can fail. The lowest frequency, at 1.03, decides. The panel that is half a millimetre out of flat comes next: growth of a delamination at 1.07, dimpling at 1.14, shear of the core at 1.27, first ply at 1.29. Random vibration has 1.32.">

[`composite_panel.py`](examples/foundations/composite_panel.py) takes the same panel on a finer mesh to 1.038 kg and then
looks at each way to fail on its own: ply, core, wrinkling and dimpling of the faces, buckling, an imperfect panel with
large deflections, a hole, delaminations, random vibration and shock. The strengths of the ply are measured ones; the data
of the honeycomb and the loads are assumed, and the file says which. It is a demonstration and not a design for use
([record](docs/foundations/prereg/SD7b_composite_panel.md)).

| Capability | Verified by | Record |
|:---|:---|:---|
| Layered shell: membrane, bending, transverse shear, heat, interlaminar stresses | plates 0.08 % at 32 × 32, second order; Scordelis–Lo roof −0.19 %, pinched hemisphere −0.10 %, twisted beam −0.14 to −0.19 %; NAFEMS strip 1.055 mm (1.06) and 682 MPa (683.9), sandwich plate 0.1222 in (0.123); pyfe3d: frequencies 0.02 %, buckling 0.03 % | [`SD1`](docs/foundations/prereg/SD1_laminated_shell.md) |
| Design by thickness and angle, zone by zone; limits on displacement, frequency, buckling, every ply and every interface | best [±θ]₄ for the frequency 44.9993°; strength design within 1e-8 of SLSQP | [`SD2`](docs/foundations/prereg/SD2_laminate_study.md) |
| From thicknesses to whole plies and core sheets, all limits of the study at once, checked on a second mesh | the lightest of 252 laminates that were computed one by one; four lighter combinations excluded, their best sequences below the bounds | [`SD10`](docs/foundations/prereg/SD10_whole_plies.md) |
| Stacking sequences with the rules of manufacture, by an integer program with a bound; steered fibres with a smallest radius | 64 plies: the best of all 43 046 721 sequences; 24 plies found and 22 excluded; of the 64 % that steering promises on one panel, 16 % are left at a radius of 635 mm | [`SD6`](docs/foundations/prereg/SD6_laminate_optimization.md) |
| Sandwich: core shear, wrinkling, dimpling, crimping | wrinkling 0.1 to 2.5 % above a bifurcation in three dimensions; plate within 0.5 % of Allen's formula | [`SD5`](docs/foundations/prereg/SD5_sandwich.md) |
| Progressive damage of the plies around a hole (`core.ply_damage`, `fem.mesh.laminate_damage`) | nine published tests, nothing fitted to a hole: −1.1 to +7.9 % on the second laminate, blind; −0.3 to +14.5 % on the first, where the limit of 10 % was missed at 2 and 8 mm | [`SD3`](docs/foundations/prereg/SD3_ply_damage.md) |
| The same in compression, between grips (`NotchedLaminate(compression=True)`) | four published tests, blind: +1.9, −0.5, +9.8 and +13.9 % for holes of 3.2 to 25.4 mm; the last missed the limit of 10 %, and the plies of the model take twice the energy that slit tests give for the laminate | [`L03`](docs/foundations/prereg/FD_L03_compression.md) |
| Layers that crack and come loose from each other in one calculation (`fem.mesh.laminate_layers`): one membrane per layer, faces that carry shear | force at which a face comes loose from a ply crack 0.2 % from the closed form; ten cracks in the places and the order of an exact solution; loss of stiffness between cracks within 5 % of plane elasticity, 14 % where both layers are equally thick (limit 10 %, missed). No opening of a face, no measured laminate | [`L03`](docs/foundations/prereg/FD_L03_layers.md) |
| Life of plies under repeated loads from measured curves (`core.ply_fatigue`): constant life diagram, strength and stiffness that are left, loads that move to other plies | two-level loads 1e-12 from the closed form, a cross-ply 1.2e-5 from SciPy. Every result says that no measured coupon stands behind it | [`L05`](docs/foundations/prereg/FD_L05_ply_fatigue.md) |
| Sandwich beams in three- and four-point bending (`core.sandwich_beam`), cores by their measured curves, map of the first failure | stiffness 0.2 to 3.9 % from solid elements, with a core that yields 4.8 %; 8.5 % for a short beam with a core drawn cell by cell (limit 5 %, missed) | [`L04`](docs/foundations/prereg/FD_L04_sandwich_beam.md) |
| Delamination when the mode ratio changes on the way (`CohesiveLaw(history="current")`), crack closure | mixed-mode bending: load of propagation −1.1 to +3.9 % from fracture mechanics at four mode ratios, three of them blind; the older rule, still the default, was 54 % off | [`SD4`](docs/foundations/prereg/SD4_cohesive_mode_history.md) |
| Delaminations under compression (`core.sublaminate`): the size that opens, a bound of the energy that one of any size and shape releases, a growth limit from it | circle and ellipse 7e-12 from exact solutions; ellipses with large deflections release 0.50 to 0.66 of the bound at 20 times their buckling load; the growth limit is exact for straight blisters and an estimate for others | [`SD7b`](docs/foundations/prereg/SD7b_composite_panel.md) |
| Large deflections, limit points, imperfections (`fem.shell_nonlinear`) | strip 0.02 %, limit loads of an arch 0.34 %, buckling load from Southwell's line −0.30 % | [`SD7a`](docs/foundations/prereg/SD7a_nonlinear_shell.md) |
| All limits of a study on a panel that is not flat (`optimization.imperfect_panel`) | crooked columns within 0.4 % of the formula of Perry and Robertson; an arch that tips over at 0.989 of the closed form, which the first version missed | [`SD11`](docs/foundations/prereg/SD11_imperfect_panel.md) |
| Cylinders in axial compression | bifurcation of laminated ones within 0.73 % of the closed form; loss by Koiter's axisymmetric imperfection within 1.7 %: 41 % of the load for a tenth of the wall. The rule of NASA SP-8007 is asked from the package Uncertis and written beside | [`SD12`](docs/foundations/prereg/SD12_cylinder.md) |
| Moving supports: harmonic, random, shock (`fem.base_motion`, `core.shock`) | half sine and rectangle 0.08 % from closed forms; eight modes and the rest against all modes: random 0.3 %, shocks 0.02 % | [`SD9`](docs/foundations/prereg/SD9_base_motion.md) |
| The same from a file | value and derivative have the bits of the Python study; 34 faulty files refused at the right key | [`SD8`](docs/foundations/prereg/SD8_laminate_yaml.md) |

**Limits.** The plies of the shell stay elastic: damage is computed on a plane mesh of the notched laminate. A buckling
factor is not a collapse load. The instabilities of the faces were compared with theory and not with tests, whose scatter
is about a factor of two, so the knock-down factors are the user's. The delamination limit is for one loading, not for
repeated ones. No debonding of a face from its core, no inserts or joints; a pressed strip with a hole stays flat. On
strongly distorted meshes the interlaminar stresses are 4 to 7 % off. Steering, damage and moving supports are Python.
The optima are local; only the search over sequences has a bound.

## Keeping the part in one body

A compliance optimum often splits into separate load paths. They are joined by nothing, or by a grey film that
disappears at thresholding. A stress-constrained volume optimum can also drop its load into void.

`connectivity: {ties: 1, constraint: conduction, gate: true}` (Python: `optimization.connectivity.one_body()`)
stacks three defences:

- frozen minimal ties between the interfaces (supports and loads by default);
- a virtual-conduction constraint on the eroded field;
- a geometric gate after the run. It re-checks the result at several thresholds and after erosion, with an
  optional bridge repair, and its FAIL ends the run with exit code 1.

**On 14 pre-registered scenarios, plain optimisation kept none in one body; the default plan kept all 14**
([`docs/olcumler/robustness.md`](docs/olcumler/robustness.md)). Read this result for what it is: the ties are frozen
solid and the gate does not erode frozen cells, so a plan with ties passes almost by construction. It shows that the
ties connect every interface, not that the freely designed material would survive the erosion.

| Method | PASS | FRAGILE | FAIL | Median compliance vs plain |
|:---|---:|---:|---:|---:|
| `one_body()` default | 14 | 0 | 0 | 1.30 |
| Frozen ties only | 14 | 0 | 0 | 1.25 |
| Conduction constraint only | 0 | 13 | 1 | 1.65 |
| Plain compliance | 0 | 2 | 12 | 1.00 |

PASS means one body holding every interface at thresholds 0.3, 0.5 and 0.7, and after a one-element erosion.

- **Compliance penalty:** four scenarios carry a large one (26–53×) that has not been analysed.
- **Repair:** the bridge repair adds material without re-optimising; repaired designs measured 1.07–2.61 × the
  volume bound. The gate fails a repair that breaks a constraint, and also one whose constraints cannot all be
  evaluated.
- **Symmetric problems:** the ties can be mirrored (`connectivity.symmetry`). An exactly symmetric design needs
  `SymmetryTying` ([`simetrik_baglar.md`](docs/olcumler/simetrik_baglar.md)).

## Solvers

- **Direct (default).** Sparse Cholesky / LU via PARDISO, or SuperLU when PARDISO is absent. On SPD grid systems
  SuperLU uses a nested-dissection elimination order. This order is used by elasticity, heat conduction, modal
  analysis with σ ≤ 0, the preloaded buckling matrix and the multigrid direct coarse solve. It cuts the fill by
  26–33 % on the larger grids. Factorisation is 2.1× faster at 53 k DOF (3-D) and 2.5–2.8× faster at 90–241 k DOF
  (2-D). Modal analysis is 2.6× faster at 53 k DOF, the preloaded buckling solve 1.3–1.5× faster.
- **Accuracy of the direct solve.** The backward error is at most 5e-17. One step of iterative refinement changes the
  compliance by at most 1e-12. The condition number is 1e8–1e11 with Emin = 1e-6 … 1e-9 and drops to 1e6 under
  Jacobi scaling, so it reflects scale, not instability.
- **Multigrid (`ElasticityGMG`).** Matrix-free geometric multigrid PCG on CUDA or CPU, for 3-D H8/H8IM only. It is
  7.2× faster than PARDISO at 163 k DOF and solves 10⁶ elements to 1e-8.
- **Optimisation loop.** `Study.run` runs torch on one thread (`Study(torch_threads=1)`; `None` leaves torch
  alone). On a loaded machine large OC runs became 5–11× faster per iteration (mbb2d 300 × 100: 13.2 → 1.15 s;
  cantilever3d 40 × 20 × 10: 24.8 → 5.27 s); the gain depends on the load and was not measured on an idle machine.
  The SuperLU input is built from a cached index map (same arrays, 10–13× faster set-up). The seven examples stay
  bit for bit the same.
- **Supernodal Cholesky (opt-in).** `physics.solver: {type: direct, method: cholesky}` factorises 3-D systems
  2.3–3.1× faster than SuperLU (to 2e-11 of its solution), also with oblique supports; it is not faster in 2-D.
- **Implicit differentiation (`optimization.implicit`).** Any residual R(y, x) = 0 is solved by Newton and
  differentiated by the transposed factorisation of R_y, shared between responses.

Records: [`hizlandirma.md`](docs/olcumler/hizlandirma.md), [`cozucu_siralama.md`](docs/olcumler/cozucu_siralama.md),
[`dogrulama_turu.md`](docs/olcumler/dogrulama_turu.md), [`A2.md`](docs/olcumler/A2.md).

## Verification and validation

Three categories are kept apart, as in 08 of the research plan:

- **code verification:** the equations and their implementation;
- **solution verification:** discretisation and convergence;
- **validation:** against physical experiment. There are three comparisons with published tests, and none makes the
  library validated. The strength of open-hole laminates of IM7/8552 was predicted without a fitted number: three of
  four holes of the second laminate lie inside the band of the tests, the smallest is 9.5 % too high
  ([`SB5`](docs/foundations/prereg/SB5_measured_data.md)). With the damage of the single plies the four strengths come out
  between −1.1 and +7.9 %, but two of five holes of the first laminate miss the limit of 10 %
  ([`SD3`](docs/foundations/prereg/SD3_ply_damage.md)). Hill's yield criterion for printed IN625, calibrated at 0, 45
  and 90 degrees, failed a blind test at 30 and 60 degrees: its mean error is larger than that of the isotropic
  criterion and of a straight line between the tests ([`SB5b`](docs/foundations/prereg/SB5b_in625_orientation.md)).

| Tool | What it does | Where |
|:---|:---|:---|
| Pre-registration | thresholds, references and failure criteria committed with a timestamp before the first run; post-hoc checks labelled | `docs/olcumler/*onkayit*.md`, test docstrings |
| Ledger of strict xfails, skips and closed records | every expected failure with its reason, model, risk and resolution condition, and every record that was closed: what was asked for, what was measured, why, and the tests that stand there today. Both are checked against the collected suite, so an unexpected pass or a missing test fails the run | [`docs/vv_kutugu.md`](docs/vv_kutugu.md), [`docs/vv_kapanan.md`](docs/vv_kapanan.md), `test_catalog_ledger.py` |
| Risk coverage matrix | test layers (unit, material point, element, assembly, analytic/MMS, independent solver, gradient/KKT, end-to-end, compatibility, performance) × library areas, generated from the test sources; a map, not a score | [`docs/vv_risk_kapsam.md`](docs/vv_risk_kapsam.md) |
| Catalogs and compatibility matrix | elements, physics, solvers, benchmarks and physics × response states SUPPORTED / EXPERIMENTAL / UNSUPPORTED / NOT VERIFIED from one versioned schema over the registry; unsupported combinations are refused at build | [`docs/vv_katalog.md`](docs/vv_katalog.md), `test_catalog.py`, `test_compatibility.py` |
| Fault injection | NaN/Inf, non-SPD material, inverted element, singular supports, wrong shapes and units, malformed YAML must stop with a named error | [`docs/vv_fault_injection.md`](docs/vv_fault_injection.md) |
| Baseline record | environment, BLAS and threads, and objective, constraints, KKT, residual, time and peak memory of the twelve examples | [`baseline_ornekler.md`](docs/olcumler/baseline_ornekler.md) |
| Usability: `converged` with feasibility, physics state in checkpoints, parallel exploration, several constraints in OC / SiMPL, thickness check | an infeasible `design_change` stop is not converged; resumed non-linear run (4 model changes) = uninterrupted bit for bit, without the physics state off by 0.34; `--workers 2` = serial rows, sources and stats; two region volumes: worst g 0, OC 1.003 × MMA, SiMPL 1.002 ×, 2–3 cycles; KU5c passed after a fix to the test's design chain (recorded) | [`kullanilabilirlik_onkayit.md`](docs/olcumler/kullanilabilirlik_onkayit.md) |
| Resumable sweeps | `sweep_manifest.json` (request hash, environment, seconds and peak memory per run) written atomically before the first solve and after every run; `run ... --sweep ... --out DIR --resume` continues an interrupted sweep without re-running finished runs | [`tarama_surdurme_onkayit.md`](docs/olcumler/tarama_surdurme_onkayit.md) |

| Check | Reference | Result | Source |
|:---|:---|:---|:---|
| Compliance problems against published codes | NumPy transcriptions of Top88 (`mbb2d.yaml`) and Top3D (24 × 8 × 4) | objective and gradient ≤ 2.1e-11; histories ≤ 1e-11; same iteration count to convergence | `test_independent_vv.py` |
| Another team's FE code | scikit-fem 12: same grid with its own mesh, elements, forms and quadrature; the general-mesh package on seven element types; the voxel re-analysis of finished shapes | grid: stiffness, mass, conduction ≤ 5.8e-16, cantilever ≤ 7e-15; general mesh: K ≤ 7.1e-16, u ≤ 1.7e-14; re-analysis 1.5e-12 | `test_skfem_crosscheck.py`, `test_mesh_verification.py`, `test_buckling_geometry.py` |
| Matrices, stresses, failure indices, buckling | separately written dense implementation in the tests (same author) | matrices ≤ 4.6e-16, stresses ≤ 1.1e-15, eigenvalues ≤ 3.2e-14, load factors ≤ 4e-13 | `test_independent_matrices.py`, `test_independent_stress.py`, `test_independent_buckling.py` |
| Tensor algebra and elastic family | exact roundtrips, energy equivalence, 3-D elimination, central differences | ≤ 1e-12 (plane stress / strain), derivatives ≤ 1e-6 | `test_tensor.py`, `test_linear_elastic.py`, `test_anisotropy.py` |
| Manufactured solutions | isotropic Q4 / H8 / H8IM; Q4IM; varying orthotropic axes; heat conduction; SVK and neo-Hooke | second order on three grids (1.97–2.05); wrong constants stall | `test_fem_mms.py`, `test_fem_mms_extended.py` |
| Cantilever closed form | Timoshenko–Goodier, parabolic end shear | tip deflection 1.8e-4 (Q4), 2.3e-6 (Q4IM); RMS and mid-span rates 2.00–2.14 | `test_timoshenko_cantilever.py` |
| Stress output types and singularity | uniform tension, pure bending, L corner, point load, clamped edge | pre-registered checks pass (singular cases diagnosed as singular, the smooth control as converged) | `test_stress_recovery.py`, `test_stress_singularity.py` |
| Gradients | central differences for every link and response; Taylor remainder for eleven responses | ≤ 1e-6 relative; remainder order 2.00 and a 1 % wrong gradient detected | `test_gradients.py`, `test_taylor_remainder.py` |
| First-order optimality of the result | closed-form constrained problem; MBB with MMA, OC, GCMMA, SiMPL | 1.4e-16 at the closed-form solution; falls by 46–27 600× at convergence | `test_kkt_estimate.py` |
| Frame invariance and objectivity | 90° rotation and mirror with orientation fields; rigid rotation of large deformations | ≤ 7e-15 | `test_frame_invariance.py` |
| T10 mesh convergence | three-grid order, Richardson value, GCI | box cantilever: CONVERGED (order 1.47, GCI 0.07 %) on the fine sequence | `test_t10_convergence.py` |
| Material point and path-dependent laws | J2 plasticity closed forms (uniaxial, cyclic, shear), consistent tangent by central differences, AD oracle of the hyperelastic laws | ≤ 1e-14 σ_y; tangent 1.4e-10; oracle ≤ 1.3e-14 | `test_constitutive.py`, `test_nonlinear_solvers.py` |
| Another team's constitutive code | NEML 1.5.4 (Argonne): J2, Voce, Chaboche, Perzyna, creep; 47 histories with load reversals and holds | stress ≤ 4.3e-13, tangent ≤ 1.1e-12, plastic strain ≤ 1.7e-13; the tangent only where it has one value | `test_neml_crosscheck.py` (Python 3.11) |
| Published tests: open holes | IM7/8552 with holes of 3.2 to 25.4 mm (Wisnom et al. 2010, one lay-up); no fitted number | −1.2 to +0.6 % for three holes, +9.5 % for the smallest, outside of the scatter | `test_open_hole.py` |
| Published tests: open holes, ply by ply | the same four and five of Camanho et al. 2007 (2 to 10 mm) | −1.1 to +7.9 % (blind); +14.5, +1.1, −0.3, +10.2, +5.2 % (the limit was 10 %) | `test_ply_damage.py` |
| Published tests: open holes in compression | IM7/8552 with holes of 3.2 to 25.4 mm (Lee and Soutis 2008, quoted by Xu et al. 2020), ply by ply, no fitted number | +1.9, −0.5, +9.8 % (blind) and +13.9 % (the limit was 10 %) | `test_ply_damage_compression.py` |
| Published dynamics | bicycle benchmark (Meijaard et al. 2007): 44 eigenvalues; NAFEMS FV32: six frequencies, values taken from another program's manual | 8.6e-13; 0.007 % with Q9, 1.06 % with Q4 | `test_polynomial_eigen.py`, `test_modal_analysis.py` |
| Parts from a file | NAFEMS LE1, LE10, LE11, T4 and FV32 (targets as other programs publish them) and NGSolve with cells of order 5 to 10 | 0.05 %, 1.8 %, 0.4 %, 0.01 % and at most 0.1 % from the converged values | `test_fe_benchmarks.py` |
| Supports, ties, loads, heat, frequencies | CalculiX 2.21 on the same mesh | to the digits of its files; up to 2e-3 where it integrates more coarsely | `test_mesh_model.py`, `test_fe_benchmarks.py` |
| Parts that yield, stretch, buckle | CalculiX 2.21 on the same mesh: metal and rubber with large displacements, autofrettage, buckling factors also with a held load, an arch at and beyond its limit load | 3e-7 to 3e-5, except where that program calculates something else (its plane cell of four nodes in buckling, pressures that turn) | `test_part_history.py`, `test_stability.py`, `test_beyond.py` |
| Numbers of a material from its tests | invented data: closed forms, the χ² distribution of the errors over 60 to 120 draws, normal equations and MINPACK on the same tables, a part that uses the card | numbers and error bars equal to 1e-4 of a bar; the force in the part to 1e-7 | `test_calibration.py` |
| Limit loads, buckling, paths beyond them | closed forms: tubes, a sphere and a notched strip of an ideal metal; columns, a plate, rings, a narrow beam; a flat arch, a bar that necks, a rubber balloon | 0.998 to 1.042; at most 1.1 %; at most 1.1 % | `test_limit_loads.py`, `test_stability.py`, `test_beyond.py` |
| Another team's shell | pyfe3d 0.12.3, quadrilateral with the same transverse shear stiffness | frequencies 0.02 %, buckling 0.03 % | `test_shell_crosscheck.py` |
| Published tests: printed IN625 | yield stress at 30° and 60° from 0°, 45°, 90° with Hill 1948, blind (Moser et al. 2024) | failed: mean error 23.4 MPa, the isotropic criterion has 10.2 MPa | `test_in625_orientation.py` |
| Laminates, sampling, reduced models | single ply and symmetric / balanced laminates in closed form; ABD by a second integration path; seeded MC / LHS / Sobol convergence; POD with an error bound | see the record (four registered checks failed; what became of them stands there) | `test_laminate.py`, `test_uq.py`, `test_rom.py`, [`laminat_uq.md`](docs/olcumler/laminat_uq.md) |
| Surrogates and exploration | Branin, Borehole (8-D) and Forrester test functions; closed-form leave-one-out against n refits; log-EI against its asymptotic series; hypervolume against grid counting; run cache and the `explore` command on `mbb2d.yaml` | held-out Q² 0.9997 / 0.9992; co-Kriging RMSE 26× below the expensive-only GP; EGO median gap 0.0048 against 1.017 for LHS; five registered checks failed: a nugget that was too large, repaired since; limits that hung on a budget; leave-one-out, which is no measure of the model's error. Robustness: 100 % branch coverage of the six modules, 24/24 hand-made mutants killed, log-EI and the misclassification tail against mpmath at 50 digits, property tests, fault injection; five more registered checks failed on rounding or a flat optimum of the likelihood and were asked again where the numbers can answer. Every cited source checked against its Crossref or arXiv record | `test_surrogate.py`, `test_acquisition.py`, `test_exploration.py`, `test_exploration_runs.py`, `test_design_space.py`, `test_history_matching.py`, `test_kesif_kaynakca.py`, [`kesif.md`](docs/olcumler/kesif.md), [`kesif_saglamlik.md`](docs/olcumler/kesif_saglamlik.md) |
| Reproducibility | stored baseline of the seven examples | bitwise in the reference environment; elsewhere scalars to 1e-6 | `test_baseline.py` |

## Known limitations

- **Geometry of the analysis.** The full optimisation runs on the regular grid (undistorted square/cube elements).
  On a general mesh (`domain.type: mesh`) a config can ask for compliance, volume, stress, fatigue, buckling and the
  lowest frequency, with a density filter, a projection, a robust set and their continuation; connectivity,
  manufacturing ties, other responses and other post steps are refused. A flat-facet shell (`shell`) takes compliance
  with a volume constraint and a density filter only, so its designs stay grey, and that filter measures a straight 3-D
  distance, not a distance on the surface. Laminated shells (`laminate`) are
  designed by thickness and angle, not by density. Load histories as responses
  of a mesh are Python only. Incompatible
  modes do not remove volumetric locking in 3-D on the tested mesh (H8IM error 0.72 at ν = 0.4999); use the
  Taylor–Hood elements or the general mesh there.
- **Analysis of a part** ([details](docs/foundations/PART_ANALYSIS.md)). Contact in `analyse` is that of elastic parts
  that turn little; not with a `history`, vibration or buckling. Parts in motion are elastic, too. Their dry friction and
  the law of an impact are models, and no measured contact, impact or bolted joint was compared.
  Lives come from a curve that you bring: none is in the library, no measured life was compared, and a part that goes on
  yielding with every cycle has none. Heat acts on faces that do not change in time. A stiffness that depends on the
  temperature is that of one state in one analysis, and not for histories. Large displacements not for bodies of
  revolution, bolts, rigid faces and spin. Cracks and growth are for linear elastic materials; a crack in space does not
  grow.
  Buckling starts from a linear solution; a path beyond the limit load does not follow a branch. The estimated
  error is no bound; in a history it says nothing about the time steps. Without gmsh free solids have cells of one
  size, and walls thinner than a cell get holes. No STEP file of another CAD program was tried. A bond that ends inside
  cells is known to one facet. Near ν = 0.5 the cells T3 and T4 miss most of the displacement; they are named and not
  replaced. No measured part and no measured rubber was compared, and `calibrate` and `modal_test` have seen invented
  tests only.
- **Independent references.** The second implementation in the tests has the same author, so it is not another
  team's code; scikit-fem, CalculiX and NGSolve (elements, supports, heat), pyfe3d (shells) and NEML (nine inelastic
  laws) are. The largest error of the Timoshenko–Goodier beam sits at a loaded corner and falls like h² ln(1/h) and
  not like h²; away from the corners the order is two.
- **T10 convergence of finished parts.** The finest mesh of a converging sequence on `cantilever3d` (about 750 000
  T10 elements) does not fit in 16 GB. The R-01 experiment that needs it is pre-registered but not run
  ([`r01_onkayit.md`](docs/olcumler/r01_onkayit.md)). Without gmsh, the T10 re-analysis is NOT VERIFIED.
- **Preliminary design exploration.**
  - Scope: one or two objectives, continuous or integer variables, no more than about 15 of them.
  - The waves run one after another; within a wave the runs execute in parallel only with `--workers N`, and a
    custom Python `runner` runs serially.
  - The co-Kriging variance leaves out the uncertainty of ρ.
  - With a small budget, an unreachable requirement may not be proven unreachable (N2). The boundary of analyses
    that fail can be probed more than once (C6).
  - Any change to the source tree invalidates the cache unless you pass `--reuse-any-code`.
  - Details: [`kesif.md`](docs/olcumler/kesif.md).
- **`Result.converged`** means "design change below `tol`, continuation finished and every constraint within its
  bound". It does not include optimality: check `stationarity` in `summary.json`.
- **Literature.** Several methods were implemented from records, abstracts or textbook knowledge: stress relaxation,
  SiMPL, the augmented Lagrangian, energy interpolation, Hashin–Shtrikman, the unbounded Poisson ratio of Ting and
  Chen, radial return, the cylindrical arc length, Taylor–Hood, the Hashin criterion and the Sobol estimators.
  Every docstring and record says what was read; those implementations are not verified reproductions of the
  papers.
- **Stress.**
  - Centroid stress of a voxel model is inaccurate at jagged boundaries and under-reported in grey elements.
  - There is no body-fitted stress check in the loop.
  - On the L-bracket, only the runs with the robust (eroded / intermediate / dilated) stress meet the limit on
    their 0/1 design at the element centroid (0.65 and 0.84 × σ_lim). Even these stop at the iteration cap with
    the optimiser's constraint slightly violated (1.008–1.029), and with the integration-point maximum the regional
    + robust run exceeds the limit (1.28). One mesh, one problem, singular corner.
- **Buckling.**
  - The buckling response of a config is linear bifurcation only. The load at which a part with a crooked shape gives
    way is a response in Python (`optimization.collapse`): elastic parts, dead loads, the first maximum of the path.
    Yielding on the way is compared with a limit on the strain, not calculated.
  - A 2-D plane model cannot buckle out of its plane.
  - Plain elasticity and thermal stress (`thermoelastic`, `thermomechanical`; the factor multiplies the loads and the
    temperature difference together).
  - No regularisation against localised modes: `exclude` moves a singular localisation rather than removing it.
  - The number of aggregated modes is fixed by the user; a cut cluster now marks the result unreliable.
- **Materials.**
  - In 3-D the designed fibre direction serves phases transversely isotropic about their axis 1: the frame about
    the fibre is not designed (rule `angle_3d_symmetry`), and the direction field is not written to the result
    files.
  - With several phases, one angle field turns every rotating phase together (no angle per phase), and
    `density: false` is refused (rule `angle_phases_no_density`).
  - Laminated shells stay elastic; damage after the first ply failure is computed for laminates in their plane only
    ([limits](#laminated-and-sandwich-shells)).
  - The Tsai–Wu interaction f12 = −0.5 is a common choice, not a measured value.
  - The multigrid solver takes one D only.
  - The material data catalog holds elastic constants of 6061-T6 and Ti-6Al-4V only; strengths exist for these two,
    and most other materials have a thermal conductivity up to 300 K and nothing else. No fatigue or fracture data.
  - Lattices: stiffness only (isotropic average, ν = 0.3); no strength, wall buckling, conductivity or print rules.
- **Several phases (`multiphase_simp`).** The phases share ν and the material axes (one unit D scaled by E); use
  `tensor_phases` for phases with their own tensors. Stress, buckling, modal, robust, connectivity, manufacturing
  ties and the geometry post steps refuse several phases.
- **Non-linearity.**
  - No contact in `Study`; it exists as an analysis on general meshes (`ElasticModel.contact`, `fem.mesh.contact`). Follower loads are one pressure on finite-strain hyperelastic models with one load case; they
    are not in path following (`continuation_problem` refuses them) and not with J2.
  - Branch switching follows one vector at a multiple critical point (multiple branches are not tested) and is refused
    for path-dependent models.
  - Path-dependent sensitivities exist for J2 only (`evaluate_vjp`). They hold the set of yielding points fixed (a
    one-sided derivative) and treat the accepted load-step sequence as independent of the design;
    `PlasticDissipation` has no YAML entry.
  - The adaptive energy-interpolation cutoff can make the objective jump between designs (7 model changes on 21
    points of a design line); a monotone policy exists (`cutoff_policy: monotone`).
  - The neo-Hooke plane-stress tangent condenses σzz only, which is right for the isotropic model it serves.
- **Heat, flow and service.**
  - No comparison with an experiment.
  - The `Study` heat physics take constant conductivities (k(T) exists in `analyse` and `fem.mesh.nonlinear_heat`).
    Radiation goes to one environment; the part's own faces do not see each other. Cooled inclined faces count with
    their staircase length.
  - Flow is laminar, steady and without buoyancy; the largest optimised cases are two-dimensional.
  - `core.heat_transfer`, Dirlik's density and the bolt stiffness were written from memory and checked mathematically,
    not against the original papers.
  - Bolts: no thread stripping, prying or fatigue. The steps `random_vibration` and the shock analysis take one axis at a
    time with all supports moving alike; `multi_axis_random` takes several.
  - Fail-safe design removes square patches one at a time; no crack and no load redistribution with plasticity.
  - The Michell reference is not a strict bound for a plane sheet at a finite volume fraction.
  - The continuation of the exponent is a heuristic: it finds the merged double pipe and makes the half MBB beam 3.7 %
    worse.
- **Structural dynamics.**
  - No measured vibration, fatigue life, rotor or band gap was compared.
  - Fatigue: the usual formulas for wide-band stresses give too little damage for two peaks far apart (0.76 to 0.98 of a
    count); two registered limits were missed for this reason. The damage is that of element centres and knows no
    notch, no scatter and no order of the loads.
  - A structure is linear in every band, random, rotating and wave calculation. Large amplitudes are an analysis of
    solids in Python, without contact, plasticity, shells or a design response.
  - Rotating shells are refused; no fluid, no blades that turn at another rate than the shaft.
  - Imperfections: elastic solids and dead loads, in Python only. The largest load is the first maximum of one path and
    the worst deviation a stationary one, neither proven to be the lowest; both depend on the size and the smoothness
    that are assumed for the deviation. `analyse` has thin cells, stresses from a weld and measured shapes for this.
  - Proofs for the medium or the part (options `medium`, `bounds`, `part`) hold for pixels and voxels, linear and with
    the same damping for all modes; at corners the two bounds close slowly. The inequalities are proven, the arithmetic
    is double precision with margins, not interval arithmetic. In space a gap takes 200 to 700 solutions, a quarter of
    an hour to an hour for 6 x 6 x 6 voxels.
  - Wings: thin, in air without viscosity and shocks, in Python only; a gust only where all strips of the wing meet it
    at once. No measured flutter speed was compared but that of AGARD 445.6, from extracts.
  - Not started: vibration with contact in a band of frequencies
    ([list](docs/structural_dynamics/DEVELOPMENT_ROADMAP.md)); parts in contact move in time only.
- **Coupled and transient physics.** Thermoelasticity is one-way (temperature → displacement). Transient heat and
  Newmark dynamics keep the whole time history in the autograd graph by default; `checkpoint_every: m` keeps only
  every m-th state (one more forward march; the backward peak of a segment is not measured).
  The `Study` physics `thermoelastic` takes a uniform temperature rise (`thermomechanical` computes the field), and
  `dynamics_newmark` takes exactly one load case. The homogenisation is a post step and the `Study` responses
  `effective_stiffness` / `effective_poisson`; the mass properties are `Study` responses (`centre_of_mass`, `inertia`).
- **Checkpoints** hold a physics' own state only when the physics provides `checkpoint_state()`; only
  `NonlinearElasticity` does. A checkpoint with a physics state refuses to load into a physics without one.
- **Optimisers.**
  - MMA has no global convergence guarantee: a variable with an interior optimum and no active constraint can end
    in a two-cycle (seen on the fibre angle); GCMMA removes it at the cost of extra solves.
  - OC and SiMPL take volume-like constraints (∂g/∂x ≥ 0) that need no state solve. With several, the multipliers
    are found one coordinate at a time (non-linear Gauss–Seidel): no convergence proof, and exhausted cycles are
    counted in `n_unconverged`. Tested on two region volumes of one MBB mesh.
- **Not provided:** design with contact or damage, design beyond the largest load,
  de-homogenisation of rank-n laminates (graded lattices are exported), IGES or a
  STEP of smooth (NURBS) surfaces. The STEP output is a faceted B-rep (coplanar triangles merge into one flat face; a
  curved region stays one face per triangle, about 330 bytes per triangle) and refuses a part with an inner cavity; it
  was read back with OpenCASCADE only.

The research plan and its status are in [`docs/gelistirme_plani.md`](docs/gelistirme_plani.md) and
[`docs/yol_haritasi_2026-11-18.md`](docs/yol_haritasi_2026-11-18.md). The method decisions are in
[`docs/mimari_plan.md`](docs/mimari_plan.md), the literature survey in
[`docs/literatur_2026-11-21.md`](docs/literatur_2026-11-21.md) and
[`docs/literatur_2026-12-22.md`](docs/literatur_2026-12-22.md), and the module dependencies in
[`docs/vv_bagimlilik.md`](docs/vv_bagimlilik.md). All measurements are in [`docs/olcumler/`](docs/olcumler/).

## Development

```bash
python -m pytest tests/toporlogy -m "not slow" -n auto --dist loadfile   # main suite, one process per core (as in CI)
python -m pytest tests/toporlogy/test_baseline.py -m baseline   # bitwise baseline of the examples (~3.5 min)
python -m pytest tests/toporlogy -m slow                        # pre-registered sweeps and full example runs (weekly in CI)
```

The main suite takes about an hour on two cores: 6785 tests pass, 137 are recorded failures (NumPy 2.5, 26 Dec 2026). Set
`OMP_NUM_THREADS=1` when several processes run.

Guard rails for refactoring (`tests/toporlogy`):

| Test | Fails when |
|:---|:---|
| `test_baseline.py` | any example's objective, constraints, design or exported surface changes by one bit (in the recorded reference environment; elsewhere a scalar changes by more than 1e-6 relative) |
| `test_api_surface.py` | a public name disappears or points to another object; `toporlogy list` output changes |
| `test_architecture.py` | an import crosses the layer rules, or importing toporlogy loads torch before PARDISO |
| `test_catalog_ledger.py` | an xfail is not strict or not in the ledger, a ledger entry has no test, a closed record names a test that is gone or expected to fail, a test file is not in the risk map |
| `test_catalog.py` | a catalog entry names a component, reference or test that does not exist, or a generated catalog file is stale |

After an intended change, rewrite the snapshot and say why in the commit:

- `python tests/toporlogy/test_baseline.py --write`
- `python tests/toporlogy/test_api_surface.py --write`
- `python tests/toporlogy/test_catalog_ledger.py --write` (after editing `docs/vv_kutugu.json`)
- `python tests/toporlogy/_vv_layers.py --write`
- `python -m toporlogy.configuration.catalog --write docs`
- `python tests/toporlogy/test_units.py --write` (resolved configs of the examples)

Other notes:

- `tests/toporlogy/topo_oracles/` holds frozen copies of earlier drivers, used only as regression oracles.
- Optional native packages outside site-packages are found through `TOPORLOGY_PYLIB` (folders separated by the
  path separator), and the MKL DLLs through `TOPORLOGY_MKL_BIN`.
- Under heavy CPU load, multithreaded MKL and torch can be 10–25× slower than single-threaded; `Study.run` sets one
  torch thread for its loop.
- Static checks: `ruff check .` (the whole repository) and `mypy src/toporlogy`, both clean and both run by CI
  (`.github/workflows/tests.yml`). CI also holds the preliminary-design modules to McCabe complexity ≤ 10 and a
  docstring on every public class, function and method (`ruff --select C901,D1`). PARDISO, gmsh/T10 and the Linux baseline run in `backends.yml`. A test that needs
  a missing backend reports it as NOT VERIFIED, never as passed.

## Licence

Copyright © 2026 Ayberk. All rights reserved. This is proprietary software: no permission is granted to use, copy,
modify or distribute it without prior written permission. See [LICENSE](LICENSE).
