# Benchmark catalogue — recommended, not executed

The numerical examples below are proposed synthetic reference cases unless explicitly described as published/reference. When published reference geometry or values are not included, read the primary source and construct the benchmark from it; do not invent reference values. SI units. Each benchmark must be preregistered with input file, reference, target and independence. Compare only within the model's assumptions.

## A. Reproducible closed-form anchors
| ID / tasks | Setup | Expected QoI / reference | Important checks |
|---|---|---|---|
| B01 C02,T01,S01 | Uniaxial bar L=1 m, A=1e-4 m², E=200 GPa, F=1000 N, axial motion only. | u=FL/(EA)=5e-5 m; σ=10 MPa; elastic energy=0.025 J. | Exact reactions, axial element, unit conversion meter/mm. |
| B02 C03,D01 | Euler–Bernoulli cantilever: L=1 m, rectangle b=0.02 m, h=0.01 m (bending about strong/weak as defined), E=70 GPa, density=2700 kg/m³, small transverse tip F=1 N bending across h. | I=bh³/12; u=FL³/(3EI); f1=(1.875104²/(2πL²))√(EI/(ρA)); compare slender beam. | Sign, local coordinate, shear contribution in Timoshenko separate. |
| B03 T05 | Pinned-pinned straight symmetric Euler column using B02 section; L=1 m. | Pcr=π²EI/L²; compare first flexural direction. | Geometric stiffness, load sign, rigid constraints, repeated weak/strong modes. |
| B04 F01,F02 | Kirsch infinite plate: circular hole radius a, uniform remote uniaxial tensile stress σ0. Finite domain sequence W/a increasing. | Circumferential stress at hole peak=3σ0 in infinite plate. | Finite domain truncation, mesh curvature, no singular crack. |
| B05 H01,H02 | Slab L=0.1 m, k=10 W/(m K), left 300 K, right 400 K; adiabatic lateral. Uniaxial bar constrained along length for uniform ΔT=50 K, E=70 GPa, α=23e-6/K. | Linear T; q_x=−10000 W/m². Axially constrained bar σ=−EαΔT=−80.5 MPa, lateral free. | Stress-free free expansion; reference temperature, sign and dimensions. |
| B06 M04 | Maxwell spring E and viscosity η in series; step strain ε0, constant thereafter. Kelvin–Voigt step stress separate. | Maxwell σ=E ε0 exp(−tE/η); Kelvin–Voigt strain σ0/E(1−exp(−tE/η)). | Time origin, finite ramp vs instantaneous assumption, dissipation. |
| B07 M02 | Small-strain uniaxial ideal J2 plasticity, E and σy explicitly set; prescribed tension followed by unloading. | Elastic slope E, yield at σy/E; ideal uniaxial plastic plateau; unload elastically. | Lateral constraints free; plastic tensor consistency and accumulated state. |
| B08 D01,D03 | SDOF m=2 kg, k=800 N/m, c=4 Ns/m, harmonic F=1 N. | ωn=20 rad/s, ζ=0.05; H=1/(k−mω²+i cω). Displacement peak at ωn√(1−2ζ²). | Hz/rad/s, phase, undamped singular point refusal, resonances of acceleration differ. |
| B09 D03 | SDOF with stationary Gaussian force, two-sided angular white-noise PSD convention explicitly fixed; compare Lyapunov covariance vs quadrature using same convention. | Covariance solved from A P+P Aᵀ+B Q Bᵀ=0 (white noise intensity convention). | PSD per Hz vs rad/s, one/two-sided factors, covariance PSD. |
| B10 A01 | Rigid rectangular acoustic cavity Lx=1 Ly=0.8 Lz=0.6 m, c=343 m/s synthetic constant; Neumann walls. | f=(c/2)√((nx/Lx)²+(ny/Ly)²+(nz/Lz)²) with integers ≥0, constant zero mode. | Multiplicities and Neumann nullspace; mesh dispersion with wavelength. |
| B11 A02 | Plane wave tube with normalized termination impedance Z/(ρc)=2 real, normal incidence. | R=(Z−ρc)/(Z+ρc)=1/3; absorption 1−abs(R)²=8/9 with no transmitted channel. | Convention and passive power, p_rms vs amplitude. |
| B12 A03 | Homogeneous 3D spherical harmonic monopole outside source ball; pressure outgoing ~exp(−ikr)/r for exp(iωt). | r p exp(ikr) constant radial in lossless case. | PML thickness/domain mesh; near singular source excluded. |
| B13 E01 | 2DOF typical section, qbar=0, diagonal M and K, no damping. Choose positive 2×2 matrices; no assumed aerodynamic derivatives. | Eigenvalues of M⁻¹K. With scalar torsion stiffness kt and steady aero derivative a (units verified), divergence qbar=kt/a if a>0 and compatible normalization. | Decoupled limit; onset and units, nonpositive a has no positive divergence in this scalar model. |
| B14 F03 | Constant amplitude S–N with Nf=1e6 cycles at chosen range; apply n=2e5 cycles. | Miner D=0.2 under its empirical assumptions. | Cycle count, stress amplitude not range, no data interpretation as real alloy. |
| B15 F06 | Paris law with synthetic geometry and constant ΔK within Paris regime. Set C,m, a0, aend; physical dimensions from exponent. | N=(aend−a0)/(C(ΔK)^m). | Integration refinement, stop events, no growth outside declared valid law. |
| B16 O01,O07 | min x²+y² subject to x+y≥1, x,y≥0; convex. | x=y=0.5, J=0.5, active constraint multiplier 1 for g=1−x−y. | KKT, constraint scaling, signs, infeasible stop tests. |
| B17 V06 | y=aᵀx with x Gaussian mean μ covariance Σ; known synthetic matrix. | E[y]=aᵀμ, Var[y]=aᵀΣa. | Correlated sampling, confidence intervals, independent seeds. |
| B18 C07,A04,E03 | Nonmatching interface discretization with transfer T, force mapping Tᵀ. | fᵀT u=(Tᵀf)ᵀu; rigid translation/rotation exact where mapping is physically consistent. | Virtual work, force/moment, mesh-label stability. |

## B. Independent verification and experimental candidates
| ID | Candidate / tasks | Required inputs and outcomes | Reference level |
|---|---|---|---|
| R01 | NAFEMS existing LE1/LE10/LE11, FV32; C02,T01,D01 | Reuse repo source conditions/known failures; geometry, element, stress averaging, compare converged values; no undocumented modification. | Independent numerical / known benchmark, actual licenses checked. |
| R02 | Cook's membrane; C02,C04,S02 | Locking sensitivity vs element type/ν, mesh and load; source geometry and converged displacement definition. DOLFINx mixed formulation example possible reference. | Independent numerical. |
| R03 | Scordelis–Lo roof and pinched cylinder; C04,T05 | Exact support, load, material, geometry and reference point from source; mesh/thickness sweep; compare shell baselines. | Published benchmark; retrieve exact definition. |
| R04 | Hertz frictionless elastic contact; T03 | Elastic sphere/half-space assumptions; normal force vs indentation, contact radius and peak pressure convergence; finite domain check. | Analytic and independent CCX/Code_Aster. |
| R05 | Shallow arch snap-through; T06,S04 | Exact arch dimensions/material/imperfection and load control in source; compare full force-displacement path incl limit points. | Independent numerical; measured geometry if accessible. |
| R06 | NEML material point histories; M02,M04,M05 | Same law parameters, sign, rates, initial state; 47-history base reference preserve and extend. | Independent code. |
| R07 | IM7/8552 open-hole and ply damage; L03 | Existing Wisnom/Camanho source/holdout conditions, hole diameter, layup, fixtures, calibration; preserve prior failed cases. | Experimental if source data and method documented. |
| R08 | Composite DCB/ENF; L03,F05 | Coupon thickness, layup, interfaces, load/displacement, G_Ic/G_IIc and measurement uncertainty; pre-crack. | Experiment only when data available. |
| R09 | Free plate modal impact; D06 | Existing repo candidate Zenodo DOI 10.5281/zenodo.7758683, source data not yet downloaded in baz report; first verify record, units, dimensions, supports, sensor locations, sampling and measured FRFs. | Candidate, NOT VERIFIED until obtained. |
| R10 | Acoustic cavity and baffled piston; A03,A04,A05 | Analytic or independent FEM/BEM, pressure/velocity convention, fluid density, front/back radiation, acoustic power normalization. | Independent numerical/analytic. |
| R11 | AGARD Wing 445.6; E05 | NASA-TM-100492 geometry, elastic data, test conditions, flutter observations. Select model-compatible subsonic points, compare uncertainty and transonic limitations. | Published experimental candidate; source primary report must be read. |
| R12 | Sandwich 3/4-point bending, core shear; L04,L05 | Obtain measured layup, face/core properties, load fixture, displacement/force and failure mode; calibration heldout. | Dataset acquisition required. |
| R13 | Real cyclic metal and crack growth; M07,F04,F06 | Lawful public coupon and da/dN vs ΔK, material state, R ratio, environment, frequency, sample distribution; heldout curves. | Dataset acquisition required. |
| R14 | Coupled thermoelastic / FSI pilot; H04,H05 | Small manufactured block or established independent FSI benchmark; interface work and numerical tolerance. | Analytic/independent numerical. |

## C. Performance matrix
For each well-defined family (elastic SPD, near-incompressible u-p, prestressed modes, acoustic indefinite, nonlinear static): define 3–4 DOF scales, material contrast, BC, mesh file hash, RHS, precision, target QoI error. Compare same models in same environment. Report actual failures, setup/iteration/time/memory. First scale one physics; do not claim full multiphysics 1M DOF from elasticity alone.

## D. Data handling
Use dataset manifest: source URL/DOI, access date, license, geometry/material/process/orientation, units, sample rate, sensor calibration, measurement uncertainty, raw file hash, train/validation/holdout split, digitization method and allowed distribution. Data missing → blocked. Never build a fictitious measurement curve to pass a test.
