# Integrated demonstrators

Each is a staged research demonstration, not a certified flight/industrial design. Geometry may be synthetic and clearly labeled. The initial geometry, load envelopes and source data are frozen before comparisons; no arbitrary material allowables or invented operational loads. Use the same part model and stable region IDs for all analysis stages. For each stage emit units, solver residual, result hash, mesh/time convergence, source/uncertainty and limitations. Full-size and reduced reproducible case. If experimental material is inaccessible, provide numerical evidence and mark real validity NOT_VERIFIED.

## DEMO A — Satellite equipment support
**Aim:** a structural support under static loads, base excitation and fatigue. Prereqs T01,T04,D01,D02,D03,T07,O04,O05,V05.
1. Geometry: synthetic equipment bracket/frame and payload mass/inertia; inputs explicit. Bolt/tie interfaces and six-axis reference DOFs.
2. Load cases: gravity-like acceleration, multi-axis harmonic/PSD synthetic profiles, shock history. State source: preload → stiffness → modes.
3. Static: displacements, reactions, stress/section and failure margin only with valid allowables.
4. Dynamics: first N counted modes in specified band, six-axis effective modal mass, FRF for sensor/payload, PSD/RMS/SRS and direct/reduced comparison.
5. Fatigue: stress time series or applicable PSD fatigue with labeled S–N curve. Report model and data limits.
6. Optimization: equal mass stiffness baseline vs mass reduction with static + band maximum/RMS constraints. Body-fitted re-analysis and modal mode identity.
7. Acceptance: full vs CMS within preregistered band tolerance; loads and responses same accepted design; independent reference at static and modal QoIs. Uncertain limit → UNVERIFIED.

## DEMO B — Composite aeroelastic wing
**Aim:** integrate laminate stiffness, beam/shell and verified subsonic aeroelastic models. Prereqs L02,L06,E01–E07,T05,O02.
1. Benchmark geometry: typical section first; then rectangular/swept synthetic wing with documented chord/span/twist and layups. Separate AGARD 445.6 comparison only from real report.
2. Compute sectional stiffness/mass, elastic axis, static deformation under reference aerodynamic loads, linear buckling of selected panel.
3. Calculate steady aerodynamic forces, load mapping and work balance; simple divergence.
4. Unsteady flutter speed/frequency and tracked mode; sweep V, grid and k, report crossing brackets and stability convention. Gust response with validated model.
5. Tailor laminate angles/thickness under mass, stiffness, buckling and flutter constraints; compare conventional symmetric baseline and tailored design on frozen mesh/conditions.
6. Acceptance: typical section independent reference; wing grid/element convergence; retained flutter branch identity and independent post-check. No flight clearance, stall/transonic or certified envelope claim.

## DEMO C — Sandwich panel (space structure style)
**Aim:** common sandwich mechanical, thermal, vibration and acoustic model. Prereqs L02–L05,H01,H02,D01,A04,A05.
1. Synthetic face/core panel or public measured coupons; orthotropic faces, oriented core. Data cards identify quality and measured properties.
2. Bending, panel/core shear, face wrinkling screening, compression, thermal gradient, delamination model where validated.
3. Natural modes and base excitation with physically consistent distributed mass and attachments; thermal prestress import.
4. Coupled acoustic cavity/panel transmission; power balance and pressure/velocity FRF; material-specific damping only if identified.
5. Compare homogenized sandwich with resolved core/solid model for stiffness and select modal QoIs. Experiment holdout for bending and modal loss if accessible.
6. Acceptance: compare matched geometries; no inference of strength from effective stiffness; report failure mode and source validity.

## DEMO D — Thermomechanical rotating component
**Aim:** evaluate rotor/beam mechanics, temperature and cyclic material law rather than a real operational engine design. Prereqs D05,M04,H02,H04,F03.
1. Simple supported rotating shaft or beam with synthetic thermal profile, mass and supports; no real critical hardware operating recommendations.
2. Heat conduction; temperature-dependent E, expansion, centrifugal prestress, modal Campbell chart and whirl identity.
3. Selected stress history, creep/viscoplastic hold and thermal cycles using calibrated material if available; phase state and energy.
4. Compare with Jeffcott rotor and analytic thermal bar limitations; independent prestressed mode calculation.
5. Acceptance: temperature/energy/balance/mode convergence, supported rotor regime and limits. If no actual creep data, synthetic demonstration only.

## DEMO E — Preloaded bolted connection
**Aim:** verify mechanics of assembly contact, attachments and fatigue. Prereqs T03,T04,M02,F01,F03,D01.
1. Two plates, bolt/connector or explicit solid model. Reference preload specified as synthetic force; torque-to-preload only with calibrated friction/geometry.
2. Preload equilibrium → load/unload → sliding/separation → stress recovery and reactions; friction coefficient uncertainty.
3. Compare against simplified joint stiffness and independent contact code with same geometry; quantify penalty/AL convergence, mesh and load increments.
4. Track contact pressure, slip, bolt force, bearing and stress concentration. Fatigue screening only with appropriate connector/bolt S–N data.
5. Acceptance: contact complementarity, equilibrium, state rollback, load path and independent code comparison. No thread stripping or real fatigue prediction without evidence.

## DEMO F — General-mesh optimized bracket
**Aim:** manufacturing-aware structural optimization with multiple engineering constraints. Prereqs C05,C06,T01,F02,O03,O04,O07.
1. Body-fitted hole/flange shape with non-design regions, physical member size, multiple load cases.
2. Optimize compliance/mass against same-volume baseline, then stress/displacement and buckling or dynamic response as supported; show infeasible attempts.
3. Robust erosion/intermediate/dilation recheck, min feature as physical dimension, connectivity and grey fraction. Export geometry with source hash.
4. Independent remesh of returned design; re-evaluate mass, boundary conditions, reactions, finite-radius stress/QoI, optional collapse path.
5. Acceptance: optimization KKT/primal status independent of design-change; manufacturing checks; remeshed response meets declared limit under uncertainty policy. Report tradeoffs and failure if returned geometry violates.

## Shared deliverables per demonstrator
- Frozen YAML/JSON/inputs and independent reference setup or documented blockage.
- Model hash, load/material provenance, expected QoI targets before run.
- Mesh/time/spectrum convergence, residual, energy/power, performance.
- Table: baseline vs enhanced vs independently checked; numerical vs experimental separate.
- All relevant capability flags and unanswered assumptions; no unsupported PASS.
