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
