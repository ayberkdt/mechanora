# SD10 — from the thicknesses of a study to whole plies and core sheets (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/composite-structures`. Continues SD6 and SD7b (WP03-T8). Production code: `optimization/whole_plies.py`; post step `plies` of `configuration/laminate_build.py`; `optimization/stacking.py:shell_check(strict=)`; `optimization/laminate_responses.py:BucklingRatio.membrane_forces`. The panel of `examples/foundations/composite_panel.py` now uses the module; before, the search was written out in the example. Tests: `tests/toporlogy/test_whole_plies.py`; PN3 and PN7 of SD7b keep checking the panel.

## Why

The continuous optimum of the panel weighs 0.964 kg with plies of 0.108 mm and a core of 19.79 mm. Nobody can lay that, and SD7b showed that ten of the twelve sequences with the right shares fail. From a file, the way to whole plies did not exist at all (risk S30).

## Method

Combinations of plies and core sheets, lightest first; for each one the search of SD6 with **all** constraints of the study. Frequency and buckling give cuts and so a bound. The others are computed, exactly and not through their smooth aggregates. A combination ends as taken, excluded (bound below 1, or every sequence computed) or open (limit reached). A design is called proven only when no lighter combination is open.

**Change against SD7b.** There a sequence that passed on the coarse mesh and failed on the finer one raised the requirement by the loss, which assumes that every sequence loses the same. Now the modes of the finer mesh are cuts too, and the bound knows both meshes.

**Considered and not used:** rounding the thicknesses to the next ply (no statement about the order, and ten of twelve orders fail); a genetic algorithm (no bound); more than one zone and plies that end inside the part (needs rules for the drops; open).

**Limits:** symmetric lay-ups of one ply material, the same everywhere, an even number of plies without a core; the membrane forces and the transverse shear stiffness in a cut are those of the sequence that gave it.

## Known before this commit

Pilots: the panel of SD7b on the coarse mesh gives the same result as before (4 plies, core 19 mm, 1.038 kg), 18 combinations excluded, 31 sequences computed, 18 s; the file `laminate_panel.yaml` on 12 × 8 facets gives the same lay-up, 9.8 % heavier than its continuous design, in 20 s. The loads and the frequency of WP2 were chosen in four pilots so that a lay-up passes on the coarse and fails on the finer mesh and so that several requirements compete; the search was run on them, the brute-force comparison with the final frequency was not. **Not run before this commit:** all tests, WP3, WP5 as written, the brute force on both meshes.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| WP1 | uniform compression of a plate: margins against first ply failure of laminate theory, against the lowest eigenvalues and the mass by hand; **control:** the smooth value of the buckling constraint | 1e-9; control more than 0.1 % off | constant strains are exact; the same matrices |
| WP2 | three cores, one to three plies per half, no rules: all 252 laminates on two meshes against the search; for excluded combinations the best sequence against the bound | same combination, a passing sequence; best ≤ bound within 1e-6 | the claim of the search; the membrane forces of this plate do not depend on the lay-up |
| WP3 | strength alone, no eigenvalue: combinations excluded by computing all 4ⁿ sequences, best factor against laminate theory; with a limit of three sequences | 1e-9; left open and not proven | the word "proven" |
| WP4 | **control:** the same search without the finer mesh | takes a laminate that fails on the finer mesh | shows that the second mesh matters |
| WP5 | the example file on 6 × 4 facets, optimisation and step; the finished lay-up written into a file of its own; all twelve sequences with the next lighter core; a stock that is too small | 1e-9; none passes; the run fails | the same model; the claim |
| WP6 | faulty options and studies | refused at the right key | — |
