# FD_S06 — from a thousand to a million unknowns, all steps equally exact

Task S06 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G3). Limits below were written before the first run of the tests and of the ladder.

**Need.** `toporlogy bench` had parts of an analysis and one elastic-plastic bar. A comparison of sizes and solvers at equal accuracy was missing, with set-up and solution apart, a second load, memory, and a word for what does not fit.

**Method.** `execution/ladder.py`, module notes: one problem for all sizes, a block with sixteen cubes that are 1000 times as stiff; the number asked for is the work of the load, right to 1e-8 for its mesh; every step in a process of its own. `fem/mesh/iterative.py`: the multigrid cycle is a thing of its own now (`MeshMultigrid`), set up once and used for many loads, also from a start.

**Sources.** Nothing new was read. Knyazev's method for frequencies is known from its paper's abstract and SciPy's code.

**Known before this commit.** Trials with small steps while other work was running on the machine. They showed that the iterative solver for natural frequencies did not settle on this block: SciPy's LOBPCG stopped at relative errors of the eigenvalues from 1e-7 (3888 unknowns) to 2.4e-4 (90 000), with and without the cubes, while the tests of [GA6](GA6_multigrid.md) pass. It was replaced by a block Davidson method, which gave six frequencies to 6e-10 and in 8 s where the direct one took 22 s. No registered test was run.

| ID | Check | Limit | Reason |
|---|---|---|---|
| LD1 | every step up to 1e5 unknowns: work of the load, iterative against direct, H8 and T10 | 1e-7 | the accuracy asked for, twice, and rounding with a contrast of 1000 |
| LD2 | the work checked in the process of each step | 1e-8 | asked for |
| LD3 | iterations at 1e6 unknowns over those at 1e4 | 2 | multigrid: a number that hardly grows |
| LD4 | 1e6 unknowns, iterative, both cells: finished within 7 GB and 1200 s | finished | the plan: a fixed budget |
| LD5 | 1e6 unknowns, direct: blocked by 6.5 GB, and it says so | blocked | the factors of 1e5 take gigabytes |
| LD6 | a second load from the first solution, that differs by 1 %: iterations over those of a cold start | 0.8 | the error starts at 1 %, two of about four digits |
| LD7 | six natural frequencies of blocks with and without the cubes, iterative against direct, up to 1e4 unknowns | 1e-8 | error estimate 1e-9 of the eigenvalue |
| LD8 | a free block (six rigid motions) and a cluster of equal frequencies | 1e-7 | shift; double frequencies of a square section |
| LD9 | file with a small memory: status blocked; time: status no result; JSON and CSV; wrong input | as said | the plan: explicit status |

**Falsifiers.** LD3 above 5. LD1 above 1e-5.

**What the tests can show.** One machine with two virtual cores and 8 GB, one thread, double precision. Costs on it are no costs elsewhere; ratios and counts are.

**Not here.** Several machines or a graphics card (CUDA is NOT VERIFIED on this machine); indefinite and non-linear problems, which `toporlogy bench --bar` measures.

## Result

First run of the ladder and of the tests: `docs/olcumler/fd_s06_ilk_kosu.txt`; the record that the tests read is `docs/olcumler/fd_s06_ladder.json` (`.csv`). No limit was changed.

**Missed in the first run: LD4 for H8.** 1 091 664 unknowns with linear cells did not fit into 7 GB. Four copies of the matrix were in the memory at the same time: of the problem, of the model, of the unknowns, and of the multigrid cycle. They are given back as soon as the next one is there (`ElasticModel.forget`, `MeshMultigrid`); the second run needed 6.07 GB. T10 needs no matrix on its finest level and took 1.72 GB in both runs.

| ID | Measured | Verdict |
|---|---|---|
| LD1 | at most 3.6e-10 (T10, 3888 unknowns) | met |
| LD2 | at most 2.2e-11 | met |
| LD3 | 11 iterations for 7 (H8) and for 9 (T10) | met |
| LD4 | T10: 26 s, 1.72 GB; H8: 45 s, 6.07 GB | T10 met; H8 **missed in the first run**, met after the repair |
| LD5 | both blocked, and they say so | met |
| LD6 | 4 for 9, 4 for 7, 4 for 8 iterations | met |
| LD7 | at most 5.6e-10 | met |
| LD8 | at most 4.5e-10; the six motions are 0 | met |
| LD9 | as said | met |

| Cell, unknowns | Method | Set up | Load | Memory |
|---|---|---|---|---|
| H8, 90 000 | iterative; direct | 2.1 s; 5.3 s | 0.62 s; 0.27 s | 1.7 GB; 2.9 GB |
| T10, 90 000 | iterative; direct | 1.0 s; 5.3 s | 0.50 s; 0.23 s | 1.6 GB; 3.0 GB |
| H8, 1 091 664 | iterative; direct | 30 s; blocked | 9.2 s; – | 6.1 GB; over 6.5 GB |
| T10, 1 091 664 | iterative; direct | 14 s; blocked | 8.7 s; – | 1.7 GB; over 6.5 GB |

One thread, float64, the work of the load right to 1e-8; about 0.6 GB of the memory is Python with its libraries. With several loads the direct way is the cheaper one as long as its factors fit.

**Older result that moved.** With the block Davidson method the natural frequencies of MG7 ([GA6](GA6_multigrid.md)) differ from the direct ones by 8.8e-11 (held) and 7.4e-10 (free), where LOBPCG gave 2e-11; the limit there is 1e-7.

**Falsifiers.** None spoke.
