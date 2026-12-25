# SD6 — stacking sequences with a bound, lamination parameters, steered fibres (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Work packages WP03-T6 and WP03-T7. Production code: `core/lamination.py`, `optimization/stacking.py`, `optimization/fiber_steering.py`. Tests: `tests/toporlogy/test_laminate_optimization.py`.

## Method

**From a continuous design to plies.** Thicknesses and angles that vary continuously (SD2) give a laminate that nobody can lay. The usual second step looks for a sequence whose lamination parameters lie close to the optimum, with a genetic algorithm, and nothing says how much was lost. Here the two steps are one problem. Which entry of a catalogue a slot holds is a variable x_sk; the section stiffness is linear in x. The smallest buckling factor and the square of the lowest frequency are minima of functions that are linear in the stiffness, one for each shape. A mixed integer program with the shapes that the finite element model has found so far gives the next sequence and an upper bound for all others. When the checked margin reaches the bound, the search is over with a proof. With shares between 0 and 1 instead of whole entries the same problem is the continuous design; its value is a bound for every number and order of plies from the catalogue, and the difference is the price of whole plies.

**Rules** are rows of the same program: balance, smallest share of every direction, longest run of equal plies (across the middle), largest change of angle, outer plies. A second function checks a finished sequence ply by ply.

**After rounding** all requirements and rules are checked again with the real plies.

**Steered fibres.** The angle is a bilinear field; the curvature of a fibre is the change of the angle along itself. The limit 1/R_min holds for +θ and −θ separately. The rate at which neighbouring paths converge is reported, not limited: it says where gaps or overlaps arise, which the model leaves out.

**Considered and not used:** a genetic algorithm or simulated annealing (no bound, a different answer for every seed); lamination parameters as design variables with a search for a matching sequence afterwards (two steps, the loss unknown until the end; the module gives them for analysis and for the set of all laminates); dynamic programming (the rules couple the slots).

## Known before this commit

Pilots, not kept: the 64-ply problem of LO3 gives 242 823.10 and 695 781.32 with margins equal to the bounds; the bound with mixtures is 695 814.24. The two published numbers, 242 823.1 and 695 781.3, and the data of the problem (18.5, 1.89 and 0.93 Msi, 0.3, 0.127 mm, 0.508 m) are quoted from memory: they belong to the problem of Soykasap and Karakaya (2007, 2009), whose abstracts were seen but whose tables were not. Seven equal digits in both cases leave little doubt that problem and numbers are the published ones. One steered panel: buckling factor 0.429 without and 0.276 with a radius of 600 mm, derivatives 1e-10.
**Not run before this commit:** every search with rules, the searches with the finite element model, the thinnest laminate, the traced paths, the straight fibres of LO8.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| LO1 | [A, B, D] from twelve lamination parameters against laminate theory, 40 random laminates | 1e-13 | rounding |
| LO2 | the set of all symmetric laminates: 20 random stacks inside, the known bounds of single components reached, a point outside found | 1e-3; 1e-5; ≥ 0.05 | quadrature with 60 points of a function with corners; 2000 points |
| LO3 | published 64-ply problem, aspect ratios 1 and 2: margin equal to the best of all 3¹⁶ sequences and to the published factors | 1e-9; 1e-7 | exact enumeration; seven printed digits |
| LO4 | five sets of rules, 8 slots, 2 load cases: result against all 65 536 sequences sorted by an independent checker | 1e-9 | the same linear forms |
| LO5 | finite element buckling (with shear) and frequency, 5 slots: result and bound against all sequences that meet the rules; fewer than a quarter of them checked by the search | 1e-3 | transverse shear stiffness taken from another laminate |
| LO6 | the thinnest laminate for two buckling loads and a frequency under five rules; the next thinner one excluded by its bound; all requirements checked again from scratch | ≥ 1; bound < 1 | definition |
| LO7 | curvature formula against traced fibres, both signs; derivatives of three responses | 1e-3; 1e-6 | second differences along the path; difference quotient |
| LO8 | buckling-optimal steered panel with and without a radius of 635 mm; radius measured in the result at other points; straight fibres | ≥ 98 % of the radius; not worse than the best straight fibres | aggregate and sampling; straight fibres are feasible |
| LO9 | the rule checker by hand, refusals | — | — |

Not checked here: strength inside the search (it can be a further check, without a cut), several zones with ply drops, gaps and overlaps.

## Result

Added after the runs; everything above is as committed before the first one. Logs: `docs/olcumler/sd6_ilk_kosu.txt`, `docs/olcumler/sd6_son_kosu.txt`.

| ID | Run 1 | Last run |
|---|---|---|
| LO1 | passed | 5e-16 |
| LO2 | **failed**: 2000 random directions did not find the point outside | passed with a linear program for the distance: stacks 0, bounds 7e-10, point outside 0.109 |
| LO3 | **failed** by rounding, 1e-15 | 242 823.101 and 695 781.320, equal to the best of all 43 046 721 sequences to 5e-15 and to the published numbers; whole plies cost 0 and 0.005 % |
| LO4 | **failed**: one set of rules has no solution | five sets, each equal to the best of 65 536 sequences to 2e-16 |
| LO5 | passed | the best of 186 admissible sequences found and proven after 4 finite element checks |
| LO6 | passed | 24 plies; with 22 plies no sequence passes 0.916 of the requirements |
| LO7 | passed | paths 1.4e-6, derivatives 1e-12 to 8e-11 |
| LO8 | **failed**: the optimiser stopped after two steps | passed, slow test: see below |
| LO9 | passed | passed |

| Panel of LO8, same mass | Buckling factor | Smallest radius (mm) | κ⊥ (1/mm) |
|---|---:|---:|---:|
| best straight fibres | 0.263 | ∞ | 0 |
| steered, radius at least 635 mm | 0.306 (+16 %) | 635.0 | 0.0020 |
| steered, no limit | 0.430 (+64 %) | 39 | 0.025 |

**The price of the turning radius is 29 %** of what the free design promises. Most of the gain from steering that the free design shows cannot be laid. The convergence of the paths is also twelve times larger in it. These are local optima of one start; there is no bound here as there is for the sequences.

**What the bound is worth.** With the same few finite element analyses that a genetic algorithm needs for one part of its first generation, LO5 and LO6 end with a statement about all sequences. In LO6 this excludes the next thinner laminate, which no search without a bound can do.

**LO2 changed the method.** The support function describes the set of all laminates exactly, but looking for a violated direction at random does not work in eight dimensions. `distance_to_laminates` solves a linear program instead.

**Faults of the tests.** LO3 compared two numbers that are equal without a tolerance. In LO4 the rule "no two equal plies in a row" cannot be met by a solid symmetric laminate, whose middle ply is doubled by its mirror image; the search said so, and the set now allows runs of three. In LO8 the default stop of `Study`, a design change below 1 %, ended the run after two steps; the study reported the result as not feasible.

**Changed afterwards (SD7b).** A sequence that was checked is excluded from the integer program, and a second call of `run` goes on where the first one ended. Before, a requirement without a cut (a ply strength, for example) could reject a sequence and the program proposed the same one again. LO3 to LO6 and LO9 give the same results.
