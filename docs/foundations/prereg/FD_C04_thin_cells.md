# FD_C04 — H8 cells that bend like plates and shells

Task C04 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G2). Base commit `abbea3f`. Limits below were written before the first run of the tests.

**Need.** The library has a four-node shell with six unknowns per node (`fem/laminated_shell.py`) for parametric surfaces, and solids of T10 cells. A thin wall in a general part, with loads and supports on its two faces, with bolts, ties and other solids beside it, had only T10 cells: 6 times the unknowns, and cells that must not be much wider than thick. Ordinary H8 cells give 0.1 to 13 % of the deflection there. The plan asks for a solid-shell and for one table of thickness sweeps.

**Method.** `fem/mesh/solid_shell.py`: transverse shear from the middles of the edges, thickness strain from the corners of the middle plane, eight added strains that are eliminated in every cell. The elimination is written as one strain matrix B = B̃ − M H⁻¹ L, so that stiffness, stresses at any point, smooth stresses, estimated errors, buckling, vibration, thermal stresses and the next terms of large displacements ([FD_V01b](FD_V01b_assumptions_and_sources.md)) use the cells without knowing them. Faces and unknowns are those of H8. In Python `ElasticModel(…, thin=True)`, in a file `mesh: {thin: true}`. Smooth stresses take eight points of a thin cell instead of its middle. A model with ordinary H8 cells more than five times as wide as thick is warned about them.

**Considered and not used:** reduced integration with stabilisation (a number to choose, and motions without energy to watch); a new shell of the general mesh with rotations (needs its own loads, supports and connections); hybrid stresses (the same quality for elastic plates, more to store).

**Sources.** Dvorkin and Bathe 1984 (abstract), Simo and Rifai 1990, Betsch and Stein 1995 (not read): whose ideas these are. The formulas were written down here. Reference values of the shells as in `test_laminated_shell.py` (MacNeal and Harder 1985 and later corrections there).

**Known before this commit.** While the element was written: single cells have six motions without energy and hold constant strains to 1e-14; supported plates with 16 cells along half a side 0.9921, 0.9996, 0.9996 of the series at 1/10, 1/100, 1/1000; clamped 1.0009 and 0.9993; roof 0.997, hemisphere 0.998, cylinder 0.988 with 32 cells per side; twisted beam 0.995 to 0.999 with four cells across; stress in the middle of a plate 0.995; frequencies within 1.7 %; a plate under edge loads buckles like one of T10 cells; a temperature across the wall exact; first terms of large displacements within 2 % of T10 cells. None of the tests below had been run; TC1 (tapered cells), TC4, TC5 (true error), the strip in its own plane and the files had not been tried.

| ID | Check | Limit | Reason |
|---|---|---|---|
| TC1 | 20 crooked, turned cells of ratio 1/50, any anisotropic material, thickness along each of the three directions: motions without energy, constant strains, work of a constant stress | exactly six; 1e-11; 1e-12 | exact for parallel faces |
| TC1 | constant strain on the rim of a warped and tapered shell, 4, 8, 16 cells | 0.5 % with 16; at most 0.6 of the error with half the cells | not exact there; it has to vanish at least in the first order |
| TC2 | supported square plate, 1/10, 1/30, 1/100, 1/300, 1/1000, straight and crooked cells, against the series with shear | 3 % everywhere; from 1/100 on no more than 0.2 % between them; ordinary H8 below 5 % at 1/1000 | the 3 % of the plan; locking is a trend with the thickness |
| TC2 | clamped plate, 1/30 to 1/1000, against 0.00126532 | 1 %; 0.6 % between them from 1/100 on | as above; 16 cells |
| TC2 | cantilever of ten cells, 1/10 to 1/1000, force across, force in the plane, moment, straight and crooked | 1 %; crooked 10 % | closed forms; crooked long cells lose accuracy in their plane, how much is to be measured |
| TC3 | roof, hemisphere, twisted beam (two thicknesses, two loads) | 1 % | published values are rounded to three or four digits |
| TC3 | pinched cylinder | 3 % | a point force on a solid has no finite answer in the end; the plan's 3 % |
| TC4 | panel with a hole, 200 × 120 × 2, bent and twisted, against CalculiX with C3D10 cells: displacements of three places | 2 % | two discretisations |
| TC5 | stress in the middle of a plate; estimated over true error of the stresses, 8 and 16 cells | 1 %; 0.75 to 1.25 | as GA5 for solids |
| TC6 | four frequencies of a supported plate; buckling of a clamped strip; 1/30 and 1/1000 | 2.5 %; 1 % | 20 cells: the fourth shape has two half waves each way, (π/20)²/… ≈ 2 % |
| TC6 | temperature that changes across the wall, free and held, at the points and at the faces | 1e-9 of E α ΔT times the ratio | exact; rounding grows with the ratio |
| TC7 | first terms of large displacements of a clamped strip and a strut, against T10 | 3 % | two discretisations |
| TC8 | thin cells beside ordinary ones, constant stress; a clamped panel from a file against a series; the same with ordinary cells is warned about; refusals | 1e-9; 2 % | — ° |
| TC9 | plate of 1/10, one, two and three layers | 0.985 to 0.995 with one; nearer to one with three | constant shear in a cell |

° A constant stress is exact with parallel faces; the series coefficient has three digits.

**Falsifiers.** A seventh motion without energy, or a negative one. A trend with the thickness in TC2. TC4 beyond 5 %.

**What the tests can show.** Closed forms, published values, one other program. Not a measurement.

**Not here.** Histories with thin cells (yielding, large displacements): the added strains need an answer of the law there. Shells that meet at an angle share an edge of solid cells, as in T10. Layers of different materials come with [L02].
