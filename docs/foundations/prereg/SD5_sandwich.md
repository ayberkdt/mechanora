# SD5 — local failure of sandwich faces and cores (preregistration)

Preregistered 2026-12-24 (commit time of this file), branch `feat/composite-structures`. Work package WP03-T8. Production code: `core/sandwich.py`, `bifurcation_factor` and `layer_stiffness` in `core/laminate_elasticity.py`, `optimization/sandwich_responses.py`, `LayUp.middle` and `PlyMaterial.core` in `optimization/laminate_design.py`, `InterlaminarIndex(part=...)`. Tests: `tests/toporlogy/test_sandwich.py`.

## Method

The stiffness of a sandwich needs nothing new: the energy model of SD1 gives its transverse shear stiffness. New are the bifurcations that a shell theory cannot see.

**Wrinkling.** The handbooks offer one formula for thin honeycomb cores, σ = 0.816 √(E_f E_c t_f/t_c), one for thick solid cores, σ = 0.794 (E_f E_c G_c)^{1/3}, and extra rules for combined loads. Both come from the same picture: the face is a plate in bending on an elastic support. Here the support is not guessed but computed: the stiffness K(k, θ) of an orthotropic layer in three dimensions between its two surfaces, from the state equations that SD1 already uses for bending. The surfaces follow the turning faces, so the same equation contains shear crimping as its limit for long waves. Both faces are in one 2 × 2 eigenproblem, so a panel in bending, with one face in tension, is not treated as if both were compressed. The smallest load over all wavelengths and directions replaces the rules for combined loads.

**Three-dimensional reference.** `bifurcation_factor` adds the initial stresses to the state equations of every ply, faces included, and counts the bifurcation loads that a given load has passed (Wittrick and Williams), so none can be missed. It has no plate theory in it. Its assumptions: linear elastic plies with a constant initial stress, small strains before the bifurcation.

**Dimpling** and **crimping** follow NASA CR-1457, sections 2.1 and 2.3, which were read by an automatic reader from a scan with garbled equations; the coefficient 2.0 for dimpling and the sum of the ratios are quoted there from tests by Norris. For laminated faces the bending stiffness along the wave takes the place of the isotropic one. That is an extension of this repository without a source.

**Real sandwiches carry less.** The faces are never flat. NASA/CR-1999-208994 collects tests with 0.33 to 0.6 in place of 0.82 for honeycomb and 0.5 to 0.63 in place of 0.79 for solid cores. `knockdown` takes such a share; its default is 1, and every document says that this is the theory of a perfect panel.

**Considered and not used:** a table of formulas for the cases (thin core, thick core, one face, two faces, biaxial): it would need rules for what lies between them; the three-dimensional solution as the design response: 0.1 s for every wave, against 10⁻⁶ s; wrinkling by a finite element model with solid elements in every design: far too large for a panel; yielding or crushing of the core as a consequence of an initial waviness: needs a measured waviness and flatwise strength, so it stays in `knockdown`.

## Known before this commit

Pilots, not kept: handbook limits 1.0001 (honeycomb) and 1 + 2e-8 (solid) with the face held at its middle plane; five sandwiches of SW3 under four loads: 0.2 to 0.7 % (foam) and 1.2 to 2.5 % (honeycomb) above three dimensions, and 2.4 % in the crimping range; derivatives of one design 4e-7 or better; Allen's strip −0.65 %; thin plate and bifurcation 1e-4 at L/h = 100.
**Not run before this commit:** laminated faces, a turned core, loads in all directions (SW3b), the energy solution of SW4, the design of SW9, the checks of SW6 with turned laminates.

## Checks

| ID | Check | Limit | Reason for the limit |
|---|---|---|---|
| SW1 | support of the core: 2E_c/t_c for a honeycomb, ½G_c k² t_c when both faces move together, half-space for a thick core | 1e-4; 1e-3; 1e-5 | terms of order E_plane/E_z = 1e-6 times 25, and ξ² = 0.01 times E/G ratios; tables |
| SW2 | the two handbook formulas, face held at its middle plane | 1e-3; 1e-4 | plane stiffness of the honeycomb left at 1e-6; tables |
| SW3 | wrinkling of five sandwiches (two honeycombs, three foams) in compression, bending, one face, shear against three dimensions | 3 % | thin faces: the terms left out are of order (k t_f)² E/G/10, 1 to 2 % here |
| SW3b | **blind:** unsymmetric carbon faces, core turned by 30°, six random loads | 3 % | the same |
| SW4 | the reference itself: thin plate against first-order theory; plies cut in half; energy solution with quadratic elements | 5e-4; 1e-7; −1e-7 to +1e-4 | (h/L)²; tolerance of the bisection; the energy solution lies above |
| SW5 | crimping: closed forms; long waves of the wrinkling equation against A_s; three dimensions at five core thicknesses | 1e-14; 1 %; 3 % | rounding; both are the same limit, the longest wave has 0.3 % bending; overall bending of the plate |
| SW6 | dimpling: closed form, biaxial sum, shear; laminate and load turned together | 1e-12; 1e-6 | closed form; search of the direction |
| SW7 | Allen's strip under pressure: deflection, force in the faces, shear stress in the core | 1 % | acceptance criterion of WP03-T8 |
| SW8 | derivatives of the four indices at two designs, five variables, two load cases with temperature | 1e-5 | search of the wave (1e-7) over a step of 1e-4, and kinks of the maximum over faces |
| SW9 | lightest sandwich plate against SLSQP on closed forms, and the same active limits | mass 0.5 %, indices ≤ 1.01 | buckling factor of the shell at 24 × 24 elements 0.3 to 0.5 % high |
| SW10 | negative controls: core turned by 90° doubles the crimping index; the formula for two equal faces is at least 15 % low in bending | 1 %; −15 % | G ratio 2; pilot 22 % |
| SW11 | lay-ups with a core, refusals | — | — |

Not checked here: any comparison with a test; it needs measured waviness, cell size and core properties of one panel. **NOT VERIFIED** against experiments.
