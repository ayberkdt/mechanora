# SD4 — cohesive law whose toughness follows the mode mix (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Work packages WP03-T4 and WP03-T10. Production code: `history="current"` in `core/cohesive.py`, general factorisation in `fem/mesh/interface.py`, `fem/mesh/crack_closure.py`. Tests: `tests/toporlogy/test_cohesive_mode_history.py`. The default stays `history="frozen"`; its code is not touched.

## The open finding

ASM_Z12 failed check EM03: in mixed-mode bending the load for crack growth lies 54 % above linear fracture mechanics. The diagnosis there: the interface ahead of the tip is first compressed and sheared, damage starts in pure shear, and the law freezes the toughness of pure shear (900 J/m²) for a point that later opens at a mix where 445 J/m² would be right.

## Law

λ₀ and λ_f follow the separation at hand, λ₀ = 1/(K‖c/strength‖), λ_f = 2G_c(B)/(Kλ₀), and

    d = max over the history of min(1, r) ,   r(δ) = λ_f(λ − λ₀)/(λ(λ_f − λ₀)) .

**Proportional path.** B is constant, r grows with λ, so d is that of the old law.

**Any path.** ḋ ≥ 0 by definition and D = ½Kλ² ḋ ≥ 0.

**Energy.** On the curve of a fixed B the separation at the damage d is λ(d) = λ₀λ_f/(λ_f − d(λ_f − λ₀)). Integrating ½Kλ(d)² from 0 to d gives G_c(B) ω with

    ω(d, ρ) = d ρ/(1 − d(1 − ρ)) ,   ρ = λ₀/λ_f = Kλ₀²/(2G_c) .

If ρ is the same for every B, ω depends on d alone and a full separation takes ∫₀¹ G_c(B(ω)) dω: a mean of the toughness over the mixes on the way. For equal penalties this asks for S/N = √(G_IIc/G_Ic). Otherwise the weights differ a little between the mixes.

**Tangent.** ∂d/∂δ has a part from λ and a part from the direction of δ, through λ₀ and B. The first gives a symmetric tangent, the second does not. The problem is factorised as a general matrix.

**Considered and not used:** ω instead of d as the history variable. It makes the energy exact for any strengths, but then d can fall when ρ grows, which the second law forbids.

## Crack closure

G_I and G_II from ½ΣF·Δu over the last element, on the linear reference solutions of the DCB, ENF and MMB specimens. The bonded part is tied by springs a thousand times stiffer than an element; with the penalty of the law (3.6 element stiffnesses on the fine mesh) linear elements lose 2 to 8 %.

## Known before this commit

Pilots, scripts not kept in the repository:

- proportional paths: traction 1e-13, damage 4e-16, energy 1e-13; tangent 2e-8 at random non-proportional paths;
- compression and shear, then opening: 900 J/m² with the frozen rule, 515 with the current one (final mix 360);
- **MMB at α = 0.45, medium mesh** (200 × 8 elements): the load over the window of EM03 is 1.0 to 1.8 % below fracture mechanics, crack growth 9.75 mm, one switch to separation control; with S/N = √3 instead of 2, 3.1 to 4.3 % below. The frozen law gives +54 % in the same run, as recorded;
- crack closure over compliance 0.9995 to 0.9998 on two meshes and two elements; J over closure 1.0014 and 1.0002 with Q9; B 0.5297 against 0.5321 from the interaction integral.

**Not run before this commit:** any other mode ratio, the coarse and the fine mesh. CM7 and CM8 are predictions.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| CM1 | proportional paths with unloading, 400 directions: traction, damage and energy against the frozen law | 1e-10 | the same function; acceptance criterion of WP03-T4 |
| CM2 | tangent against central differences on random paths, points whose loading state does not change within the difference; it is not symmetric | 1e-5; asymmetry above 1e-3 of K | rounding of a difference with steps of 1e-13 m |
| CM3 | random paths: damage never falls, every energy increment ≥ 0, damage ≤ 1 | exact | second law |
| CM4 | energy balance ∫t·dδ = Δψ + D on a smooth non-proportional path, 2 000 and 4 000 steps | 2e-3, halved with the step | the mix is taken at the end of the step |
| CM5 | energy of a full separation against ∫G_c(B) dω for S/N = √(G_IIc/G_Ic), three paths; within [G_Ic, G_IIc]; control: the frozen law gives G_IIc on the path that starts in shear | 1 %; exact; 1e-9 | same discretisation |
| CM6 | MMB at α = 0.45 on the coarse mesh (fast suite): load against fracture mechanics over the window, growth, energy balance | 5 %; 5 mm; 1 % | acceptance criterion of WP03-T4 |
| CM7 (slow) | the same on the medium and the fine mesh; peak load of the two | 5 %; 1 % apart | as EM03 and EM07 |
| CM8 (slow) | **blind:** MMB at α = 0.35, 0.60 and 0.80 (mode II shares near 0.80, 0.28 and 0.13) on the medium mesh | 5 % | same criterion for ratios never tried |
| CM9 | crack closure against dC/da on DCB, ENF and MMB; against J on DCB and MMB; mode mix against the interaction integral | 1 % each | acceptance criterion of WP03-T10 |
| CM10 | refusals: unknown rule, wrong specimen, tip inside an element | — | — |

The window of a mode ratio: lever displacements of the fracture mechanics curve from a = 38 to 46 mm, as in EM03; B from crack closure on a mesh of 400 × 16 elements.

## Result

Added after the runs; everything above is as committed before the first one. Logs: `docs/olcumler/sd4_ilk_kosu.txt` (fast checks), `docs/olcumler/sd4_uzun_kosu.txt` (CM7, CM8 and the runs added after them).

| ID | Run 1 | Last run |
|---|---|---|
| CM1 to CM4 | passed | the same |
| CM5 | **failed**: 1.72 % | the same, kept as a strict expected failure |
| CM5b, added after run 1 | not there | energy of a full separation against a quadrature: 485.13 / 485.18, 702.63 / 702.65, 687.27 / 687.26 J/m² |
| CM6 | passed: load −4.0 to +0.4 % on the coarse mesh | the same |
| CM7 | **failed** by the energy balance of the fine mesh, 2.4 %; loads −1.5 to −0.6 % (medium) and −1.1 to −0.8 % (fine), peak loads 0.02 % apart | the same, kept as a strict expected failure |
| CM7b, added after run 1 | not there | balance 4.4e-3 on both meshes, peak loads equal to five digits, loads as before |
| CM8, α = 0.60 and 0.80, blind | passed: +2.2 to +3.4 % and +1.8 to +3.0 % | the same |
| CM8, α = 0.35, blind | **failed** by the energy balance, 1.09 %; loads +1.6 to +3.7 % | the same, kept as a strict expected failure |
| CM8b, added after run 1 | not there | steps half as long: balance 2.8e-3, loads +1.6 to +3.9 % |
| CM9, CM10 | passed | closure against compliance ≤ 5e-4, J against closure ≤ 3.5e-4, mode mix 0.5298 against 0.5321 |

**The 54 % are gone.** The propagation load of the MMB test follows fracture mechanics within 4 % at four mode ratios, three of them never tried before the commit. The cause was not the element and not the mesh. The points ahead of the crack are first sheared under compression by the loading lever, and the frozen rule kept the toughness of pure shear for them. Refining the mesh therefore never helped.

**CM7 and CM8 at 0.35 failed by the balance and not by the load.** Both are faults of the path and not of the law: on the fine mesh the lever displacement passes a small snap-back, which a displacement-controlled path jumps over, and the work of the steps is a trapezoidal sum. With a path that follows the crack, or with shorter steps, the same limit holds.

**CM5.** The registered formula took λ₀/λ_f as the same number for every mode ratio. It changes by up to 6 % between the pure modes here, so a path through several ratios dissipates 1.7 % more or less than that formula. The energy itself is what the quadrature of the law gives. The text of the module says so now.

**Default unchanged.** `history="frozen"` stays the default of `CohesiveLaw`, because recorded results depend on it. For a mode ratio that changes along the path `history="current"` is the right choice; `mode_mix_drift` says when that is.

<!-- vv_kapanan: generated -->
## What became of the misses (2026-12-31)

Registered checks of this page that did not hold, and how they were closed. The reasons: [`docs/vv_kapanan.md`](../../vv_kapanan.md).

| Check | Closed as | What holds now |
|:---|:---|:---|
| `test_cohesive_mode_history.py::test_cm5_energy_of_a_full_separation` | check corrected | `test_cohesive_mode_history.py::test_cm5b_energy_of_a_full_separation_by_quadrature` |
| `test_cohesive_mode_history.py::test_cm7_finer_meshes` | check corrected | `test_cohesive_mode_history.py::test_cm7b_finer_meshes_with_a_path_that_follows_the_crack` |
| `test_cohesive_mode_history.py::test_cm8_other_mode_ratios[0.35]` | check corrected | `test_cohesive_mode_history.py::test_cm8b_the_first_ratio_with_steps_half_as_long` |
<!-- /vv_kapanan -->
