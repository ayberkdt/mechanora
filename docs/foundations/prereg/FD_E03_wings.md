# FD_E03 — wings: lift along the span, divergence, flutter

Tasks E03, E04 and E05 of the [foundation plan](../../foundation_plan/AUDIT.md) (gate G4). Limits below were written before the first run of the tests.

**Need.** FD_E01 has an airfoil. A wing has ends, sweep and taper, and it bends and twists along the span.

**Method.** `fem/lifting_surface.py` (vortex lattice; doublet lattice with the steady part from the horseshoes), `fem/flexible_wing.py` (structure and air on their own meshes, work kept by the transpose), `Aeroelastic` of FD_E01 for flutter and gusts. `Frame.carries` and the map `section` of `fem/interface_map.py` are new: points that move with the cross-sections of a frame. Two things differ from the usual doublet lattice. The integral along a line of doublets goes through eight points with exact finite parts, not through a parabola. The function in the kernel is a sum of 34 exponentials fitted here.

**Sources.** The kernel, the finite parts and the small eigenproblem of divergence are derived in the module notes. Albano and Rodden (1969), Goland (1945) and Voss (2020): from memory, not read. PanelAero (DLR, BSD-3) is run as the other program. The references in `tests/toporlogy/_aero_references.py`: Prandtl's line as a series, the integral of the kernel by quadrature, the swept wing with polynomials along the spar, and Goland's wing by the exponential of its differential equations with the forces of the integral equation of FD_E01.

**Known before this commit.** Nothing of the new modules was run but the import, apart from the error of the fitted exponentials (2e-6). The references alone were run: divergence of the swept wing at 649, 3142 (closed form 3141.6) and 6709 Pa for −0.35, 0 and 0.05 rad; Goland's wing at 136.95 m/s and 70.02 rad/s, where later papers give 137.2 and 70.7 (memory).

| ID | Check | Limit | Reason |
|---|---|---|---|
| WS1 | ellipses of the aspect ratio 8, 20, 100: share of the least induced drag; lift against 2π/(1 + 2/Λ) | 1 %; 5, 2, 1 % | the plan's 3 to 5 %; a line of vortices is the limit of a long wing |
| WS2 | rectangles 10, 20, 40 against Prandtl's line: lift, drag over the square of the lift | 3 and 1 %; 1 % | the same |
| WS3 | endless wing at M = 0 and 0.6, place of the lift; slender delta πΛ/2; swept wing of Bertin and Smith, 3.443 per rad | 1e-3; 3 %; 0.5 % | closed forms; a printed number from memory |
| WS4 | half a wing with its mirror image against the whole one, steady and swinging, both symmetries | 1e-9 | the same equations |
| WS5 | the same lattice in PanelAero, swept and tapered, M = 0 and 0.7: steady pressures; forces on three motions at three frequencies | 1e-6; 1 % | another team's code; its integration along the line is a quartic |
| WS6 | integral of the kernel against quadrature; the kernel against the numerical derivative of the potential of a moving doublet | 1e-5 | error of the exponentials |
| WS7 | endless wing that swings, k = 0.1, 0.4, 1, against Theodorsen with 20 panels along the chord, and the trend | 2 % | the plan's 3 % |
| WS8 | slow swinging goes to the steady wing | 1e-3 at k = 1e-4 | limit |
| WE1 | force, moment, work, rigid motion across the two meshes for a swept wing and spar | 1e-12 | identity |
| WE2 | straight wing in strips that only twists: divergence, twist along the span, angle for a given lift; derivative of the divergence | 1e-3, 2e-3, 1e-9; 1e-6 | closed form, the plan's 3 % |
| WE3 | swept wings, −0.35, 0, 0.05 rad, against the polynomials | 1 % | the plan's 3 % |
| WE4 | lattice instead of strips for Λ = 6, 12, 24: later divergence, less so for long wings; refinement | trend; 3 % between two meshes | no closed form |
| WF1 | Goland's wing in strips against the exact equations; against the printed numbers | 0.5 %; 3 % | the plan's 3 % |
| WF2 | the same with the doublet lattice: two meshes; above the strips; residual; error of the fit | 2 %; sign; 1e-10; 2 % | convergence |
| WF3 | the same with the matrices of PanelAero and an own search over the reduced frequency | 1 % | another team's code |
| WF4 | stiff wing on springs at its root against the airfoil of FD_E01 | 1e-5 | the same equations |
| WG1 | strips in a single gust, below flutter: time against frequencies | 1 % | the plan's 3 % |
| WR1 | refusals; a plate of shell elements with the lattice: divergence, flutter, given lift | as said | no silent answers |

**Falsifiers.** WS5: a sign or a factor. WE1: any loss above rounding. WF1: a flutter speed that agrees with the printed one but not with the exact equations, or the other way round.

**What the tests can show.** That the linear equations are solved. No wind-tunnel test is compared here; the wing AGARD 445.6 needs its data from a source that is read (see the result).

**Not here.** Dihedral, winglets and tails out of the plane, bodies, thickness, control surfaces, transonic flow, a wing whose modes change under load, analysis files.

## Added after the first run, before its own first run

The limit 1.12 for Λ = 24 that the test of WE4 contained is not in the table and was a guess. In its place:

| ID | Check | Limit | Reason |
|---|---|---|---|
| WE5 | divergence of a wing that only twists, lattice against Prandtl's line for the angles of the twist, Λ = 12, 24, 48 | 5, 3, 2 % | the difference of the two theories that WS2 shows, twice in the shape |

After the second run (WF2 is 2.1 % between its two lattices), two more, before their first run:

| ID | Check | Limit | Reason |
|---|---|---|---|
| WF6 | Goland's wing with 6 × 16 and 9 × 28 panels | 2 % | the limit of WF2 for the next pair |
| WF5 | the wing AGARD 445.6, weakened model 3, as a plate of one orthotropic wood along the quarter chord, M = 0.499, 0.4277 kg/m³: four natural frequencies; flutter speed and frequency | 5 %; 10 % | a published plate model is 1.5 to 3.6 % off in the frequencies; an experiment with a real profile |

Sources of WF5, found on 28 December 2026 by a search and read as extracts only: size, moduli, density of the wood and of the gas from a verification page of Altair (OS-V: 1300), the measured frequencies 9.60, 38.17, 48.35 and 91.54 Hz from there and from a paper on ResearchGate, the flutter frequency 20.39 Hz from arXiv 2511.05389 ("highest flutter frequency"). **From memory, not read:** the flutter speed 172.5 m/s (it is M times the speed of sound at 24 °C) and the thickness of NACA 65A006, of which two thirds are taken. Yates's report itself was not read.
