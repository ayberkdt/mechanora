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
