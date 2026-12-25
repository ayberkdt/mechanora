# SD8 — laminated shells from a configuration file (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Production code: `configuration/laminate_build.py`; the shell parts of `configuration/mesh_build.py` were cut into functions that both paths use; `optimization/laminate_design.py` (`gravity`), `fem/laminated_shell.py` (`acceleration_load` with the point masses), `execution/runner.py` and `execution/cli.py`. Example: `examples/research/laminate_panel.yaml`. Tests: `tests/toporlogy/test_laminate_yaml.py`.

## What it does

`domain: {type: laminate}` builds the study of SD2 from a file: materials of the layers, named variables, lay-ups with zones, masses, load cases with forces, a gravity field and a temperature, and the responses of SD2, SD5 and SD7b with the requirement as a parameter. The command line does the rest as for every other study: `validate`, `run`, `--resume`, `--set`, `--sweep`, `show`, `compare`, `report`.

**Gravity.** The load ρ t g follows the design, so it is computed from the present thicknesses and has a part in every derivative. A load that is computed once and held is the usual shortcut; YL4 shows what it costs.

**Not from a file:** whole plies and sequences, large deflections, progressive damage, steered fibres, supports of single load cases, combinations, values with units.

## Known before this commit

Three trial runs of the example from the command line (0.9454 kg on 12 × 8 facets, 19 iterations) and one of the load of gravity against the mass matrix (2e-16). **Not run before this commit:** all tests as they are committed.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| YL1 | the example against the same study written in Python: 24 values and their derivatives at two designs | 1e-12 | the same functions, other order of a few sums |
| YL2 | resolving a resolved configuration, defaults | equal | definition |
| YL3 | validate, run, show, compare, report; the design file against the result; a higher frequency costs mass | 1e-9 to 1e-12 | written with all digits |
| YL4 | load of gravity on a curved shell with two zones and a point mass against the mass matrix; derivatives; **control:** the load held | 1e-13; 1e-6; at least 10 % off | rounding; difference quotient |
| YL5 | cantilever strip under its own weight, two thicknesses, against bending with shear | 0.2 % | 40 elements |
| YL6 | zones, loads on a box, every response and objective; mass by hand | 1e-9 | the mass is a sum of products: exact but for rounding |
| YL7 | 34 faulty files: refused at the right key, with a message that names the path | — | — |
| YL8 | a run stopped after four steps and resumed | 1e-12 | the state is stored in full |

## Result

Added after the runs; everything above is as committed before the first one. Logs: `docs/olcumler/sd8_ilk_kosu.txt`, `docs/olcumler/sd8_son_kosu.txt`.

| ID | Run 1 | Last run |
|---|---|---|
| YL1 | passed | the same bits |
| YL2 | passed | equal |
| YL3 | passed | 6 × 4 facets: 0.997 kg for 60 Hz, 1.069 kg for 70 Hz |
| YL4 | passed | load 2e-16; derivatives 6e-7; with the load held 14 % off |
| YL5 | passed | 1e-9 |
| YL6 | **failed**: areas of two zones exchanged in the hand calculation | passed |
| YL7 | 33 of 34; **failed**: the file without a core was refused for another reason | 34 of 34 |
| YL8 | passed | the same bits |

The last case of YL7 showed a fault of the code: `sandwich` for a lay-up without a core gave no constraint and no message, and `interlaminar` for the core was refused only at the first evaluation. Both are refused while the file is read now. The message for an impossible Poisson ratio was not checked in the first run (an empty pattern), now it is.
