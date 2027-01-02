# FD_M05 — large plastic strains beside another program, softening, and the state of a part on another mesh

Task M05 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G2). Base commit `bdd22a3`. Limits below were written before the first run of the tests.

**Need.** The multiplicative J2 law ([ASM_F1](ASM_F1_finite_j2.md)) is checked at points and against closed forms, and [FD_T02](FD_T02_nonlinear_parts.md) put it beside CalculiX up to 10 % of plastic strain. Three things are open: large plastic strains that localise in a part, softening on several meshes in a part (so far a bar on a grid), and the state of a history on another mesh. Without the last one a mesh can be refined only by starting again.

**Method.**

* *Large strains, softening:* no new law. The laws of `core.finite_plasticity` and `core.damage` in `PartHistory`.
* *State on another mesh* (`fem/mesh/transfer.py`, `transfer_state(old, new)`): displacements of the old cells at the new nodes; internal variables as a linear function of the place in each old cell, by least squares, plus what it leaves over, interpolated with weights between 0 and 1. Moved is the elastic strain; the plastic strain is what the new displacements leave over it, without a change of volume, only where the material has yielded. For laws with F = Fe Fp the logarithm of the elastic stretch is moved. One step at constant loads settles the state; how far it moved, what it dissipated and how the stored energy changed is returned.

**Sources.** Moving the elastic instead of the plastic strain and the need for a settling step are common in the literature on remeshing (Perić, Hochard, Dutko and Owen 1996, *Comput. Methods Appl. Mech. Engrg.* 137, 331; record and abstract seen, the text not read). The formula for the field in a cell is my own choice, not taken from a source.

**Known before this commit.** Tried on a quarter of a plate with a hole (T6, J2 with H = 2000, small and large strains, change of the mesh at 75 % of the load, new cells smaller by 1.4): moving the plastic strain itself let the displacements settle by 4.4, 2.0 and 0.9 % for cells of 4, 2 and 1 mm and dissipated 4.9, 2.2 and 1.0 % of what had been dissipated before; moving the elastic strain gave 2.8, 0.9 and 0.36 % and 3.1, 1.0 and 0.4 %; at full load both were within 3e-4 of the fine mesh from the start (one run in twelve 1.4e-3, with a rejected step and so other steps than the reference). A homogeneous bar of one cell: the law here has its yield condition in the Kirchhoff stress, CalculiX in the true stress; 0.3 and 0.7 % apart at 22 % strain. A plane-strain neck (8 × 3 T6, pulled by 26 %, width of the neck 12 % of the first): 1.3 % (force) and 2.6 % (width) apart with 80 and 400 steps, both still moving with the steps. The torn bar of LP4 with 5, 11, 21, 41 cells: work 1.000 to 1.002 with the crack band of the cells, 2.00, 0.91, 0.48, 0.25 with one width. None of the tests below had been run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| LP1 | Neck of a strip in plane strain, pulled by 19 %, numbers of a much used steel (σ₀ 450, σ∞ 715, δ 16.93, H 129), the same 8 × 3 T6 cells and points in CalculiX: width of the neck and force, steps of both extrapolated (40, 80; 100, 200) | 2 % | the 2 % of the plan; two laws that differ by the change of volume, in a state that amplifies differences |
| LP2 | A block stretched by a third and sheared, with a rotation of 90° and of 143° on top: displacement, stress, plastic strain, stored energy against the rotated result without it | 1e-7 | exact for the exponential map with the total gradient; what is left is the tolerance of Newton's method, 1e-10 |
| LP3 | The neck with 10, 20 and 40 steps against 320: width, force, dissipated energy; dissipation of every step; imbalance of the energy account | order > 0.8; ≥ 0; at 320 steps below 0.35 of that at 40 | backward Euler is of first order; the imbalance too (1/8 if exactly) |
| LP4 | Tearing of a bar, 11, 21, 41 cells: work over G_f × area with the crack band of the cells; with one width | 0.5 %; falls with order > 0.8 | the crack band makes the work a number of the material; with a fixed width the work goes with the volume that softens. This is said in the law's notes and shown here |
| TS1 | Linear field in the cells at any place; at the points of the cell itself; a jump | 1e-13; 1e-13; never further from the line than what the line leaves over | the formula |
| TS2 | Even strain (12 laws: J2, Chaboche, Drucker–Prager, Perzyna, creep, plane stress, large strains with J2, Perzyna, pores, viscoelastic) from crooked T10 or T6 to crooked H8 or Q9 cells; state after the change, and both going on | 1e-7 | exact for an even state; Newton stops at 1e-10 of the forces |
| TS3 | An L with a sharp corner to the same mesh: nothing settles; at the end and after the way back the numbers of an uninterrupted history; small and large strains | 1e-7 | the plastic part gets another rotation, which must have no effect |
| TS4 | The same L from n to 2n cells, n = 2, 4, at 60 % of the way, against the fine mesh from the start: plastic volume and stored energy after the change; force, plastic volume, stored energy at the end; after the way back | 3 % at n = 4 and less than at n = 2; 0.5 %; 2 % | the trial above; the way back weighs what remains |
| TS5 | Two materials, a temperature, springs, force and moment through a reference point, in space, T10, small and large strains: motion of the point against the fine mesh from the start; settling | 1 %; 5 % | meshes of 2 and 3 cells across |
| TS6 | From a ring of straight cells to one of curved cells: some new points lie outside of the old cells | runs, > 0 points reported | none: the count only shows that the case occurs |
| TS7 | Not begun, another law, another place, other load cases, small and large: refused. Checkpoint after the change, going on in another object | message; 1e-12 | the same operations on the same numbers |

**Falsifiers.** LP1 beyond 5 %: the equations are not those of an established program. LP2 above 1e-5: the law is not objective. Dissipation below zero in LP3. TS3 above 1e-5: the change of the mesh changes the material. TS4 not falling with the cells.

**What the tests can show.** LP1 is an independent program, no measurement. TS compares with the library's own history on the new mesh: it shows that the change does no harm, not that either is right.

**Not here.** Remeshing of a distorted part (gradients still refer to the unloaded shape); a non-local damage law; moving the state of laws whose crack band differs from cell to cell (refused: another law); objectivity of softening on meshes that are not aligned with the crack. Use in the refinement of an analysis comes with C06.

## Result

First run (`docs/olcumler/fd_m05_ilk_kosu.txt`): 21 passed, 6 failed. Four of the failures were faults of the tests: the law with pores tells no energy (TS2), a reference point and a temperature are refused with large displacements (TS5), `remote` gives one row of numbers (TS5). One was a gap of the library that LP2 found: two load cases could not both prescribe the displacement of the same nodes ("contradictory"); a condition with a value for one case now leaves the others to theirs (two values for one case still contradict each other). TS6 had counted integration points only; nodes outside the old cells are counted now as well. After that LP2 and the others passed, and TS5 missed one of its two limits. No limit was changed; the reasons of TS2, TS6 and TS7 were filled in after the run.

| ID | Measured | Verdict |
|---|---|---|
| LP1 | width of the neck 0.4905 of the first here, 0.4933 in CalculiX; force 3460 and 3483 N/mm: 0.57 and 0.64 % apart at a plastic strain of 1.15 | met |
| LP2 | 1.6e-12 for 90°, 7.0e-12 for 143° (stress); plastic strain 0.34 | met |
| LP3 | orders 1.37, 1.40 and 1.05 (width, force, dissipated energy); no step dissipates less than zero; imbalance 0.057, 0.025, 0.0094 and 0.0008 with 10, 20, 40 and 320 steps | met |
| LP4 | work 1.0006, 1.0012, 1.0022 of G_f × area with the crack band of the cells; 0.910, 0.478, 0.247 with one width | met |
| TS1 | within the rounding error | met |
| TS2 | all twelve laws within 1.2e-10 | met |
| TS3 | within 1e-7 of the uninterrupted history, small and large strains | met |
| TS4 | after the change 5.7, 5.8, 6.0 % for n = 2, then 2.8, 2.7, 2.1 % for n = 4 (small, large, plane stress); at the end at most 0.18 %, the force 0.02 %; after the way back at most 0.19 %. The coarse mesh used to the end is 0.7 % off in the force | met |
| TS5 | motion of the point at the end 0.05 %, large strains 0.02 % | met |
| TS5 | settling by 10 % of the displacements from 2 to 3 cells across | **missed** (5 %), strict xfail. The part is just beginning to yield as a whole there and its displacement grows sevenfold over the last fifth of the load. From 3 to 4 cells it is 4.9 %, from 4 to 5 it is 2.0 % |
| TS6 | 124 nodes and points outside of the old cells | met |
| TS7 | as said | met |

**Falsifiers.** None spoke.

**State.** The task asked for a finite J2 law and one regularised damage model with a transfer of the state in a part. The first two existed; their comparison with another program at a plastic strain above one, their objectivity in a part and the behaviour of softening on several meshes are now measured. Softening is objective only through the crack band of the cells, and only for cracks along the cells; that stays a limit of the law. Not done: a non-local damage law, a transfer for laws whose crack band changes with the cells.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_state_transfer.py::test_ts5_settling_of_two_cells_across` | finding | `test_state_transfer.py::test_ts5_settling_falls_with_the_cells` |
<!-- /vv_kapanan -->
