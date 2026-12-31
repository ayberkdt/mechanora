# GP_G9a — A shell cell with three nodes

## Need

Models of other programs, and nearly every shell mesh with a hole in it, have triangles among their quadrilaterals. The library had none, although the table of cells of GP_G7a said "shell: yes" for T3. **That entry was wrong**: nothing stood behind it, and no test asked. This record makes it true and adds the test that was missing.

## Method

`TriangleShell`: the sections, ply axes, directors and unknowns of `LaminatedShell`, so that both kinds of cells share nodes. Transverse shear by MITC3+ (bubble of the rotations, eliminated in the cell); MITC3 stays as a control.

## Sources

Lee and Bathe 2004; Lee, Lee and Bathe 2014: from memory, neither was read for this. The interpolation is checked here by what it has to do. Limits of the roof and of the hemisphere: Krysl 2022 (read earlier, LS9).

## Known before this commit

Trials with a square plate of 8, 16, 32 cells: MITC3 with all diagonals in one way gives 2 %, 24 % and 82 % of the deflection of a clamped plate of slenderness 1000; MITC3+ 92 %, 98 %, 99.6 %. This is why the default is MITC3+.

## Checks

| ID | Check | Limit | Reason |
|---|---|---|---|
| TS1 | rigid motions of a warped surface with a section without symmetry and with offset; all of `check_structure` | 1e-10 of the largest eigenvalue; every finding fine | no strain, no energy |
| TS2 | patch: constant membrane strains and curvatures, on triangles alone and together with quadrilaterals, section without symmetry | 1e-7 of nodal values, 1e-6 of resultants | both cells hold these fields |
| TS3 | square plate, clamped and simply supported, slenderness 100, 1000, 10⁴, diagonals one way, crossed and by lot, 16 and 32 cells | 1 % at 32, order at least 1.7 | closed forms of thin plates; the thick ones deflect more by a known part, which is added |
| TS4 | the same with MITC3, diagonals one way, slenderness 1000, 16 cells: a control | error above 50 % | the test has to see locking |
| TS5 | cylinder roof and pinched hemisphere, 64 cells along a side | 1 % and 2 % | the constant membrane strain is a poorer field than that of LS9, where the limit is 0.5 % |
| TS6 | mass, centre and inertia; first frequency of the simply supported plate | 1e-12; 1 % at 24 cells, order at least 1.7 | exact integrals; closed form |
| TS7 | a plate and a half cylinder, one part in triangles and the other in quadrilaterals, joined by their nodes: deflection between those of the two pure meshes, or within 0.5 % of one | as said | the joint adds nothing |
| TS8 | `cell_support()` says "shell" for the cells that a shell class accepts, and for no other | all kinds of cells tried | the table was not tested before |

## Falsifiers

A thin plate with some pattern of diagonals that locks. A zero-energy motion that is not rigid.

## What the tests can show

That thin and thick plates and two curved shells are right. Not that the cell is as good as the best ones, and not how it behaves for large rotations or buckling: it has no stress stiffness.

## After the first run

`docs/olcumler/GP_G9a_ilk_kosu.txt`: 26 passed, 1 failed.

- **TS1** found a mistake that is older than this cell: a shell with an **offset** on a **curved** surface resisted a rigid rotation by 1e-6 to 1e-5 of its stiffness. The drilling term compared the rotation with the spin of the middle of the wall, u + offset φ, measured on the surface of reference instead of on the middle surface. `LaminatedShell` had it since offsets were added in this programme (G6.2); flat walls and walls without an offset were never touched by it. Both cells have the missing part now, N_i offset ½ (d,x × e₂ − d,y × e₁), and the motions are free to 1e-16. A test for the quadrilateral was added (`test_laminated_shell.py`, LS1).

## Cells that were added afterwards

Reading the files of other programs (GP_G9b) asked for more: shells of six nodes, bending of a wall in its own plane, plane parts of mixed cells, solids with directions, temperature, rotation and incompatible modes. Written while the reader was made, with trials that were seen: `SixNodeShell` 0.46 % and 0.52 % from the thin plate at 16 cells, 1.6 % in the bent wall; the enhanced membrane 1.3 % with one cell over the height, 33 % without. The checks below were written down after those trials and before the first run of their tests.

| ID | Check | Limit | Reason |
|---|---|---|---|
| TS9 | `LaminatedShell(membrane="enhanced")`: a wall bent in its plane, one rectangle over the height; the plain membrane as a control | 2 %; the control more than 25 % off | linear strain over the height is in the added modes |
| TS10 | `SixNodeShell`: rigid motions of a warped surface with an offset; patch with constant strains and curvatures, middle nodes moved; mass, centre and inertia | 1e-10; 1e-7 and 1e-6; 1e-12 | as TS1, TS2, TS6 |
| TS11 | the plates of TS3 with 8 and 16 cells of six nodes | 1 % at 16, order at least 1.7 | as many nodes as TS3 |
| TS12 | the bent wall of TS9 with triangles of six nodes, one layer | 3 % | the seen error, twice |
| TS13 | `FlatModel`: patch on T3 with Q4 and on T6 with Q8 and with Q9, plane stress, plane strain; the same matrices as `ElasticModel` where that has the cells | 1e-10; 1e-12 | constant strain is in every cell; the same integrals |
| TS14 | a thick tube under pressure and a turning disc, plane "axisymmetric" with Q8, 8 cells through the wall | 1e-4 of the displacements | Lame and the disc of constant thickness, closed forms |
| TS15 | `BlockModel.pressure` against `traction` along the normals; free warmth of a body with turned directions leaves no stress; a held bar has -E alpha dT; rotation as an acceleration field gives m omega^2 r | 1e-10 | exact fields |
| TS16 | `stress_stiffness`: K_s (W x) = W f for a spin W and the inner forces f of the same stress | 1e-10 | an identity of the integrals |
| TS17 | incompatible modes: rectangular bricks, one over the height, in pure bending without Poisson's ratio; patch on distorted bricks | 1e-9 | the parabola is in the added modes; Taylor, Beresford and Wilson's correction |

### Their first run

66 tests, 3 failed; its output was not kept, `docs/olcumler/GP_G9a_ucuncu_kosu.txt` is the run after the corrections (77 passed).

- **TS10** found a mistake in `SixNodeShell`: with middle nodes beside the middle of their edges a constant strain was no longer in balance (single displacements up to 39 % off). The strains of the quadratic cell were summed with the areas of the four flat pieces. One constant for each cell now makes the sum that of the curved cell. Cells with their nodes in the middle, all plates above, are as before to the last digit.
- **TS13** (the same matrices as `ElasticModel`) failed for bodies of revolution: `FlatModel` had points of its own, 1e-4 apart where 1/r is integrated. It asks the same function for its points now.
- **TS14**: the limit in the table is that of the tube (seen 1.9e-5). The disc is 6.4e-4 from the formula of plane stress, because it is 4 mm thick at a radius of 50 mm; the test allows for that, (4/50)² ν, which was written into it before the run but not into the table.

## Result

**Second and third run (`docs/olcumler/GP_G9a_ikinci_kosu.txt`, `GP_G9a_ucuncu_kosu.txt`): 27 and 77 passed.**

| cell | plates, slenderness 100 to 10⁴, three patterns | other |
|---|---|---|
| `TriangleShell` | -0.26 to -0.51 % at 32 cells, order 2.0 to 2.3 | roof -0.40 %, hemisphere -0.22 %, first frequency +0.43 % at 24 cells |
| `SixNodeShell` | -0.26 to -0.50 % at 16 cells, order 1.9 to 2.2 | wall bent in its plane -1.6 % |
| `LaminatedShell(membrane="enhanced")` | as before | the same wall -1.3 %, the plain one -33 % |
| MITC3, the control | more than half of the deflection is missing | |

`FlatModel`, tube: 1.9e-5. Spin of a stressed body: 1e-14. Incompatible modes: pure bending exact to 1e-12.

**Not shown**: large rotations, buckling and derivatives of these cells; they are linear.
