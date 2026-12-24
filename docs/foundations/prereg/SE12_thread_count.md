# SE12 — the number of threads after a surface step (preregistration)

Preregistered 2026-12-25 (commit time of this file), branch `feat/composite-structures`. A fault that the complete suite of Sprint D brought up in the environment with PARDISO (Python 3.12.3, NumPy 2.2.6,
SciPy 1.14.1, torch 2.5.1; `docs/olcumler/sd_tam_takim_1.txt`, at `64a0a9c`: 5 failed, 6 038 passed, 75 skipped, 136 xfailed, 2 xpassed). Production code: `post/sdf.py`. Tests: the last two of
`tests/toporlogy/test_cli_threads.py`.

## Finding

The signed distance of a surface is computed by two loops that numba runs in parallel. Its first parallel call in a process starts a pool of threads and, on Linux, sets OpenMP to one thread per core. That
setting belongs to the whole process: torch and PARDISO take it too, whatever the user had chosen (`OMP_NUM_THREADS`, `TOPORLOGY_TORCH_THREADS`, one thread by default for a command). Seen with numba 0.68.1
in all three environments here: torch has 1 thread before the call and 2 after it, on two cores.

So every solve after the first surface of a process ran with all cores: the later runs of a sweep, and in a session everything after the first post-processing.

- **Speed.** On a busy machine that is 10 to 25 times slower (README, "Other notes"). WP2 takes 99 s alone; in the suite it had not finished after 900 s, behind a file that makes surfaces and beside two other programs.
- **Digits.** PARDISO with another number of threads rounds differently, and with more than one thread not always in the same way. RR1 demands equal bits from two equal solves and failed once; alone it passes
  150 times out of 150.

Three of the five failures are this one: RR1, RR2 and WP2. The other two are faults of tests:

| Failure | Cause | What is done |
|---|---|---|
| RR2, unexpected pass, and DL0 at t = 0.01, unexpected pass | the registered failures are rounding: RR2 is a difference quotient in the round-off region (5.3e-6 when it was registered; 2.4e-6 here with one thread, 8.0e-7 with two), DL0 a difference of two solves (1.2e-9 with two threads, 6.0e-11 with one; limit 1e-10) | marker `rounding_level`; limits unchanged. The same for the expected failures of the same kind that lie within a factor of 25 of their limits: RS3 (both), AY2, SX1 for the rectangle, U8 |
| YL4 | its difference quotient has the step 1e-4, inside the round-off region: 6.2e-7, 1.4e-6 and 2.6e-6 in the three environments. Over the steps the difference is smallest at 3e-3: 1.9e-8, 4.9e-8 and 3.2e-8. The derivative is right | step 3e-3; the limit of 1e-6 is unchanged |

## Change

`redistance` reads torch's number of threads before the two loops and sets it again afterwards if it has changed. numba itself still uses all cores for these loops; their result does not depend on it.

**Known before this commit:** everything above; also that setting the number back once is enough, two more parallel calls leave it alone. The new code has not run but for ruff and mypy.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| TC1 | a new process with one torch thread computes the signed distance of a sphere; number of threads afterwards | 1 | the caller chose it |
| TC2 | control: one of the two loops alone, without the guard | more than 1 where numba and torch share one OpenMP, else skipped | this is the fault; on Windows the two have separate ones |
| TC3 | the complete fast suite again in the same environment, with a plugin that compares the number of threads before and after every test | no failure; no test leaves another number | the finding came from there |
