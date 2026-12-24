# SD7b — a spacecraft panel from the loads to the plies, and delaminations under its outer plies (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Last part of Sprint D (WP03; demonstrator A of the programme). Production code: `core/sublaminate.py`, `optimization/laminate_responses.py:DelaminationIndex`, `fem/laminated_shell.py:LaminatedShell.effective_masses`, `optimization/stacking.py` (sequences that were checked are excluded, a second call goes on). Example: `examples/foundations/composite_panel.py`. Tests: `tests/toporlogy/test_sublaminate.py`, `tests/toporlogy/test_composite_panel.py`.

## The panel

800 × 500 mm, faces of IM7/8552 plies, honeycomb core, a box of 12 kg in the middle, edges on frames. Three load cases (compression with 20 g, shear with −20 g, cooling with a gradient), a lowest frequency, a bifurcation factor and a factor of 1.5 on every strength. Steps: continuous thicknesses → whole plies, sequences and core sheets, lightest first → all requirements on a finer mesh → large deflections of an imperfect panel → damage around a hole → delaminations. Every way to fail gets its own number.

Stiffness, strength and toughness of the plies are measured values (`measured/im7_8552_ply_camanho_2007`). Core, density, expansion and the third direction of the ply are **assumed** round numbers, listed in the example. The loads are invented; they were raised from 60 to 150 N/mm and the frequency lowered from 80 to 60 Hz after the first pilots, in which the frequency alone decided, so that dimpling, delamination and the frequency compete.

## Delaminations under the outer plies

So far the repository had the start of a delamination (interlaminar index) and its growth in a mesh of cohesive elements. Missing was the question that a designer of a compressed laminate asks first: how large may a flaw under the outer plies be before it opens, and can it grow then?

**Size.** Clamped elliptic plate under the membrane forces of the separated plies, Ritz with (1 − r²)² times polynomials, reduced bending stiffness D − B A⁻¹ B. For unsymmetric plies this is on the safe side.

**Energy.** The slopes of the buckled plies add a positive semidefinite mean strain E. The most that can be released per area is R = max over E ⪰ 0 of (−N : E − ½ E : A : E). By convexity (Jensen) this holds for a delamination of any shape and size. The maximum has a closed form: the whole membrane energy when the plies are shortened in all directions, one direction otherwise.

**Growth.** For a straight blister the energy release rate at the front follows from the energy that its width releases, G = (n − n_c)(n + 3 n_c)/(2a) ≤ (4/3) n²/(2a). So a straight delamination cannot grow while (4/3) R < G_c. For other shapes (4/3) R is an estimate; for the circle it is compared with a solution of the plate equations.

**Considered and not used:** thin-film formulas for isotropic circles only (they fail far beyond buckling, DG5); a cohesive layer in the shell model of the panel (needs the place and size of the flaw, and minutes for one design); the total membrane energy as the bound in every state (safe, but in shear several times too large).

**Limits:** a rigid base, one loading, linear elastic plies, no contact, no growth in shear under plies that stay flat, no fatigue.

## Known before this commit

Pilots of both parts were run and are not kept. Delaminations: circle 14.68197 = j²₁,₁; shell on a disc with 12 divisions 0.2 to 3 % above the plate without coupling, for [45/0/90] and [45/90/−45] 5 to 27 % above the reduced stiffness and 1.5 to 2.6 times below D alone; straight blister 0.02 to 0.2 %; energy of heated ellipses 0.02 to 0.83 of the bound; circle: share of R from 0.05 to 0.95 between 1.05 and 1000 times the buckling load. **The first version of the module used one direction only, (4/3) n²/(2a), for all states. The circle showed that this is no bound (1.87 instead of 1.33 at ν = 0); the maximum over E ⪰ 0 replaced it.** Panel, coarse mesh: four plies per face [±45/0/90], core 19 mm, 1.038 kg, governed by the frequency; two of twelve sequences pass, none with 18 mm; polynomial solution 0.001 % (frequency), 0.27 and 0.76 % (bifurcation), 0.18 % (deflection) from the shell; without core shear 9.7 % off; amplified deflection within 5.3 %; hole 404 MPa against 375.7 MPa measured.
**Not run before this commit:** DG4, DG7, the rotated and mapped ellipses of DG1, PN1, PN4, the default mesh of the example (PN7).

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| DG1 | circle against j²₁,₁; an orthotropic ellipse that maps to an isotropic circle; ellipse, plies and forces turned together; four times the force, half the size; long ellipse against the strip | 1e-8; 1e-8; 1e-10; 1e-12; between 1 and 1.02 | polynomials of degree 8 converge to 1e-10; exact mappings; the strip is the limit |
| DG2 | bifurcation of the laminated shell on a clamped disc, four sublaminates, four states of N; **control:** D without the reduction | within 2 % without coupling, never above +1 %; control at least 40 % off | mesh of 20 divisions |
| DG3 | energy release rate of a heated strip from two nonlinear shell solutions against the formula, maximum 4/3 at n = 3 n_c | 0.5 % | second differences of the energy, 80 elements |
| DG4 | R against a direct maximisation over E = L Lᵀ, 24 random laminates and states; **control:** one direction alone | 1e-6; at least 5 % too small somewhere | optimiser |
| DG5 | round blister far beyond buckling (Chebyshev collocation of von Kármán's equations): share of R below 1 and rising up to 1000 times the buckling load; near buckling the known approximation of Hutchinson and Suo (quoted from memory) | < 1; > 0.9 at the end; 1 % | the bound; the approximation belongs to small overloads |
| DG6 | heated oblique ellipses of four sublaminates, nonlinear shell up to 20 times the buckling load: released energy over R × area | between 0 and 1, rising | the theorem |
| DG7 | index of the design against the section by section value; derivatives | 1e-8; 1e-5 | same formula, other code; difference quotient |
| DG8 | refusals | — | — |
| PN1 | effective masses: simply supported plate 64/(π⁴m²n²), cantilever 0.6131, 0.1883, 0.0647; all modes together against the mass that the free nodes see | 2 %; 1e-6 | mesh; exact |
| PN2 | final panel against a Ritz solution with polynomials written for this test: frequency with the box, two bifurcation factors, deflection | 1 % | mesh of 48 × 30 |
| PN3 | all twelve admissible sequences by the complete model on the finer mesh: none passes with one millimetre less core, the result passes | — | the claim of the search |
| PN4 | continuous design against SLSQP from another start | 0.2 % of the mass | stop of both |
| PN5 | deflection of the imperfect panel against (λw + aλ/λ_c)/(1 − λ/λ_c) up to half the bifurcation load; first ply failure below that of the linear analysis and above 1.5 | 8 % | one mode only |
| PN6 | hole against the measured strength; rows of the delaminations against the index | 12 %; 1e-6 | the model was 10.2 % high for this hole in SD3 (PD9) |
| PN7 | the example with its default mesh: all requirements met, same design as the coarse search, frequency and bifurcation from 24 to 48 elements | ≥ 1; 3 % | second order, point masses |
| PN8 | **control:** the polynomial solution without core shear | at least 2 % off | twice the limit of PN2 |

The exclusion of the lighter combinations uses the coarser mesh and assumes that the finer one does not raise a frequency; PN3 checks it for the neighbours.

## Result

Added after the runs; everything above is as committed before the first one. Logs: `docs/olcumler/sd7b_ilk_kosu.txt`, `docs/olcumler/sd7b_son_kosu.txt`, output of the example `docs/olcumler/sd7b_panel.txt`.

| ID | Run 1 | Last run |
|---|---|---|
| DG1 | passed | circle and mapped ellipse 7e-12; turned 9e-16; long ellipse 1.012 of the strip |
| DG2 | passed | without coupling −0.5 to +0.7 %; [45/0/90] −7 to −21 %, [45/90/−45] −4 to −9 % (safe side); D alone 58 to 164 % too high |
| DG3 | passed | 0.01 to 0.22 %; largest value 1.3329 at n = 3 n_c |
| DG4 | **failed** by its control: one direction alone was at least 4.1 % too small instead of 5 % | R 2.5e-9 from the direct maximum; control with a known answer, equal compression of an isotropic ply: 0.65 = (1 + ν)/2 |
| DG5 | passed | share of R rising from 0.05 to 0.93–0.96 at 1000 times the buckling load; Hutchinson and Suo at 1.05 times: 0.2 to 0.4 % |
| DG6 | passed | 0.015–0.027 at 1.3 times to 0.50–0.66 at 20 times the buckling load |
| DG7 | **failed**: 6e-5 instead of 1e-8 | 5e-15; derivatives 3.5e-6 |
| DG8 | **failed**: the refusal came from another function | passed |
| PN1 | **failed**: the plate of the test could turn about its edge | plate and cantilever 0.02 to 0.4 %; all modes 1e-15 |
| PN2 | passed | frequency −0.009 %, bifurcation +0.28 and +0.76 %, deflection −0.13 % |
| PN3 | passed | with 18 mm none of the twelve, with 19 mm two: [±45/0/90] and its mirror image |
| PN4 | **failed**: SLSQP did not report convergence | mass 1e-6 from SLSQP; slow test |
| PN5 | passed | −0.3 to −5.3 %; first ply at 1.98 times the load, linear analysis 2.56 |
| PN6 | passed | +7.7 %; 2e-9 |
| PN7 | passed, not run before | see the table below |
| PN8 | passed | 9.7 % |

**The panel** (default mesh, checks on 48 × 30 elements): 1.038 kg, faces [−45/45/0/90], core 19 mm.

| Requirement | Capacity over requirement |
|---|---:|
| lowest frequency 60.9 Hz (square of the ratio) | 1.03 |
| first ply, 0.5 mm imperfection and large deflections | 1.29 |
| growth of a delamination under 3, 2, 1 plies | 1.36, 1.42, 1.72 |
| dimpling with half of its theoretical load | 1.53 |
| fibre compression, linear | 1.66 |
| bifurcation under the first launch case | 2.03 |
| wrinkling with half of its theoretical load, linear and with large deflections | 2.14, 1.49 |
| matrix tension (cooling), shear of the core, hole of 8 mm in tension | 2.49, 2.50, 2.59 |
| the others | above 3.5 |

First mode: 95.9 % of the mass normal to the panel.

**Corrected by SD11 (2026-12-25).** The row "first ply, 0.5 mm imperfection and large deflections, 1.29" is right, but this analysis had looked only at the plies and at wrinkling. With all limits of the study the growth of a delamination under three plies comes first, at 1.60 times the load: **1.07** and not 1.29 is what the imperfect panel has left over the required 1.5. Dimpling follows with 1.14 and core shear with 1.27.

**What the steps contribute.** The continuous design weighs 0.964 kg; whole plies and core sheets cost 7.7 %. In every sequence the shares of the plies are the same, but ten of the twelve fail, by dimpling or by the growth of a delamination under three plies: a design by thickness alone would have missed it. The linear analysis puts the first ply failure at 2.5 times the load. With an imperfection of 0.5 mm on the side to which the load bends the panel, and with large deflections, it comes at 1.94.

**Why the growth criterion and not the size.** At 1.5 times the loads a delamination of 5 mm under the outer ply already opens. A rule that no delamination may open would ask for flaws below the size that an inspection finds. The energy says that none of them grows, whatever its size, in one loading.

**Faults of the tests.** DG4: a threshold guessed for random states; the formula itself was right. DG7: the index has 1e-12 below its root, so that its derivative exists at zero; the comparison is now one of the squares. DG8: two checks of a missing expansion could never be reached and were removed from `core/sandwich.py` and `core/sublaminate.py`; the laminate itself refuses. PN1: supports. PN4: the aggregated constraints adapt their factor from call to call, so SLSQP finds the optimum after 16 steps and then wanders within 1e-5; the test now asks for the mass and for feasibility.

**Not shown:** strength of the hole in compression (no measured value in the repository), debonding of the face from the core (critical energy not known), growth of delaminations in shear and under repeated loads, inserts, random vibration. The optimum of the continuous step is a local one; two starts and two optimisers give the same.
