# Research directions

Written from `research_registry.json` by `python tests/toporlogy/test_geometry_program.py --write`.

Research directions R1 to R6 of the geometry programme. Nothing here is claimed as new. The search for literature was short: nine queries and five texts looked into on 29 and 30 December 2026; every source says how far it was read.

How far a source was read: *summary*: what a program wrote about the text when it was asked about it; not the text itself; *search*: title and excerpt in the answer of a search engine; *list*: named in the list of references of another text; *memory*: known from memory, not looked up.

| | Direction | Hypotheses |
|:---|:---|:---|
| R1 | Error-controlled choice of solid, shell and beam | R1-H1 held; R1-H2 held for beams, falsified for shells; R1-H3 held for beams, falsified for shells |
| R2 | Reconstruction that keeps the mechanics | R2-H1 falsified; R2-H2 falsified |
| R3 | Simplifying geometry for a goal | R3-H1 held |
| R4 | Robust optimization of CAD parts | R4-H1 held |
| R5 | Derivatives through new meshes and new topology | R5-H1 held |
| R6 | Choice of models for large assemblies | R6-H1 falsified; R6-H2 falsified; R6-H3 held |

## R1: Error-controlled choice of solid, shell and beam

**Open problem.** A part is calculated as a beam or a shell because it is slender or thin. How far the answer is from that of the solid is known afterwards, if somebody calculates the solid.

**What others have.**

* Oden, Prudhomme (2002), *Estimation of modeling error in computational mechanics*, J. Comput. Phys. 182, 496-515, doi:10.1006/jcph.2002.7183: errors of quantities of interest between a base model and a coarser one of a hierarchy, from residuals and a second solution [search]
* Li, Zheng, Martin (2012), *Quantitative control of idealized analysis models of thin designs*, Computers & Structures 106-107, 144-153; https://orca.cardiff.ac.uk/36107/1/idz_error.pdf: a goal-oriented upper bound for dimension reduction and defeaturing together, for thin flat plates with a hole in steady heat conduction, 1.0 to 2.7 times the error; joints between models of different dimension are left out [summary]
* Bonney et al. (2021), *Goal oriented error estimation in multi-scale shell element finite element problems*, Adv. Model. and Simul. in Eng. Sci. 8:3, doi:10.1186/s40323-021-00189-2: error of a shell model of the whole handed on to a solid model of a detail [search]
* Stein, Rust, Ohnimus (1992), *h- and d-adaptive FE methods for two dimensional structural problems including post-buckling of shells*, Comput. Methods Appl. Mech. Eng. 101, 315-354: the dimension of the model changes where an indicator asks for it [list]
* Bathe et al. (1990), *On the use of hierarchical models in engineering analysis*, MIT, https://web.mit.edu/kjb/www/Publications_Prior_to_1998/On_the_Use_of_Hierarchical_Models_in_Engineering_Analysis.pdf: a hierarchy of mathematical models as the way to one that is good enough for the question [search]
* (Politecnico di Milano and Emory University, title not shown in the result) (2013), *MOX report 21/2013 on hierarchical model reduction*, https://www.mate.polimi.it/biblioteca/add/qmox/21-2013.pdf: the number of transverse modes along a slender domain and the mesh are chosen place by place for a goal, with an error analysis of the model; not elasticity of thin walls [search]
* Palwankar (year from memory) (2022), *Automation and expert system framework for coupled shell-solid finite element modeling of complex structures*, dissertation, Virginia Tech, https://vtechworks.lib.vt.edu/handle/10919/109446: an expert system decides where a stiffened thin structure is shell and where it is solid; full solids, full shells and mixed models compared [search]

**What is here.** `workflow.idealize`: the doubt of a beam or shell answer is a weighted sum of the shares of its strain energy where such models are known to fail; `simplest` takes the first model whose doubt is within the tolerance. The weights are a fit to 40 parts and no theory. Records: [GP_G6d_idealization](../foundations/prereg/GP_G6d_idealization.md).

**Is there a gap?** Not settled. Estimators with proofs exist for plates and for hierarchies of theories, and rules of experts for shells beside solids. In this short search no estimate was found that chooses between beam, shell and solid for whole elastic parts with deflections and frequencies as goals, from the cheap model alone; that does not mean that there is none. Calibrating an indicator on examples is a known way.

**Question.** For which families of parts and supports does a doubt that is read off the cheap model contain its error with a stated frequency, and does it beat the rule of slenderness that everybody uses?

**What it could add.** Possible: a measured statement where such a doubt transfers to parts and supports that no weight has seen, with the data. No method is claimed as new.

**R1-H1: held.** On new parts of known and of other families with one held end the range holds at least 88 % of the answers, and of those accepted within 5 % at most one in twenty is wrong. *Falsified if* coverage below 88 %, or more than 5 % wrong, for beams or for shells. *Evidence:* 28 parts: 95 % of the beam answers and 94 % of the shell answers lie inside; accepted within 5 %: 108 of 169 beams that are that good and 196 of 196 shells, none wrong. Two earlier rounds had missed limits; this is the fourth, after beams have learned to warp (GP_G6d).

**R1-H2: held for beams, falsified for shells.** The doubt accepts more answers than the rule of slenderness with fewer wrong ones. *Falsified if* for beams or for shells the rule of 10 or of 5 does as well. *Evidence:* Beams within 5 %: length over section from 10 on accepts 28 answers, 0 wrong, the worst 0.9 % off; from 5 on 119, 5 wrong, worst 36 %; the doubt 108, 0 wrong, worst 3.4 %. Shells: the rule of 5 accepts 182 with 0 wrong, the doubt 196 with 0: nothing is gained.

**R1-H3: held for beams, falsified for shells.** The same weights keep the promise of H1 when both ends are held, a support that they have never seen. *Falsified if* as for H1: coverage below 88 %, or more than 5 % wrong. *Evidence:* Beams: 112 answers, 91 % inside, 26 accepted within 5 %, 0 wrong, worst 1.7 %. Shells: 108 answers, only 83 % inside, 102 accepted within 5 %, 0 wrong, worst 3.4 % (frequencies only). The solid is 1 to 3 % stiffer than the shell when both ends are clamped, and the doubt has no reason for that: the ranges are 0.1 to 1.3 % too narrow. In the third round the shells were further off and had wider ranges, 94 % inside.

**Compared with:** slenderness: a beam from length over section 10 (or 5) on, a shell from width over wall 10 (or 5) on; the solid itself, converged.

**Protocol:** parts by lot from families that the fit has seen and from others, seeds named before the run; every answer against solids on two meshes; count: answers inside of their range, accepted answers that are wrong, worst of them; the same count for the rule of slenderness.

**Counterexamples.** Crosses and boxes of two cells: 5.9 % off under a pull, more than the doubt said, because walls that cross are counted twice (second run of GP_G6d; the weight was then reasoned and not fitted). Tubes: the solids that were to be the truth were 8 % too stiff with one cell through a curved wall; the shell was right.

**Cost.** A beam takes about a second, a shell a few seconds, the solids for comparison half a minute to some minutes on one core.

**Data:** [GP_G6d_training.json](../../docs/olcumler/GP_G6d_training.json), [GP_G6d_held_back.json](../../docs/olcumler/GP_G6d_held_back.json), [GP_G6d_unseen.json](../../docs/olcumler/GP_G6d_unseen.json), [research_r1_both_ends.json](../../docs/geometry_program/research_r1_both_ends.json), [research_r1_both_ends_others.json](../../docs/geometry_program/research_r1_both_ends_others.json).

**Limits.** No holes, no curved axes, no stresses. Fourteen families of prismatic and conical parts are not the parts of industry.

**Tried and given up.** Solids of T10 cells with one layer through curved walls as the truth. A fitted weight of 0.33 for walls that cross: by reasoning it cannot be below 1.

## R2: Reconstruction that keeps the mechanics

**Open problem.** A finished density becomes a CAD part. What the part loses against the design, in stiffness, frequency, buckling and strength, is seldom said, and by a second program still more seldom.

**What others have.**

* Tang, Li, Xiang, Luo, Zhou, Yao (2026), *Explicit reconstruction and shape optimization of topology optimization results with mechanical performance preservation*, Computer Modeling in Engineering & Sciences 147(1), doi:10.32604/cmes.2026.079578: NURBS curves in the plane, then an optimization of their control points; compliance up to 25.6 % worse before it, 0.5 to 2.6 % after it; two dimensions only, topology by covering of holes; no word of a second program on the CAD part [summary]
* Subedi, Verma, Suresh (2020), *A review of methods for the geometric post-processing of topology optimized models*, J. Comput. Inf. Sci. Eng.; https://ersl.wisc.edu/publications/2020/JCISE-TOSurvey.pdf: review of smoothing, NURBS, T-splines and others; editable parts are named as unsolved [search]
* Amroune, Cuilliere, Francois (2022), *Automated lofting-based reconstruction of CAD models from 3D topology optimization results*, Computer-Aided Design 145, 103183: beams with lofted sections along a skeleton [search]
* Feng, Li, Gao, Zhou (2025), *Automatic reconstruction of 3D topology optimization to editable CAD model with rotation minimizing frames*, J. Comput. Design Eng. 12(9), 162-183: editable swept members for designs that look like frames [search]
* (authors not shown in the result) (2019), *synthesis of a structurally sound parametric CAD model from topology optimised finite element models*, arXiv 1906.07631: voxels to a space frame to solids by Boolean operations; sections and layout of the frame are optimized again [search]
* Mayer et al. (2023), *Reconstruction of topology optimized geometry with casting constraints in a feature-based approach*, Proceedings of the Design Society (ICED23): medial axis and features; the CAD models are evaluated for their stiffness [search]

**What is here.** `post.dual_surface`, `cad.patches`, `cad.reconstruct`, `workflow.rebuild`: smooth patches with the exact faces of the drawing, one valid solid with the volume of the design. `workflow.reshape`: the free surface moves by the energy density at equal volume, and every step is judged on a new mesh. Records: [GP_G10a_dual_surface](../foundations/prereg/GP_G10a_dual_surface.md), [GP_G10b_smooth_surfaces](../foundations/prereg/GP_G10b_smooth_surfaces.md), [GP_G10c_solid_of_patches](../foundations/prereg/GP_G10c_solid_of_patches.md), [GP_G10d_judged_by_mechanics](../foundations/prereg/GP_G10d_judged_by_mechanics.md).

**Is there a gap?** Narrow. Patches, dual contouring and shape optimization by the energy density are known, and so is the wish to keep the performance. In this short search the loss in space, with functional faces kept exactly and judged by a second mesher and solver, was not found as numbers.

**Question.** How much compliance does a solid of patches of the size h lose at equal volume, and how much of it does a correction of the free surface give back that leaves the drawing's faces alone?

**What it could add.** Possible: numbers for five designs with the files, seen by two programs. The steps are known methods put together.

**R2-H1: falsified.** Patches of one and a half voxels lose at most 2 % of the compliance against patches of one voxel at equal volume. *Falsified if* one design loses more. *Evidence:* bracket +21.6 %, bridge -0.1 %, cantilever -0.4 %, crank +1.1 %, stool -0.2 %; against the triangles of the field: bracket +47.5 %, bridge +0.7 %, cantilever -0.1 %, crank +1.0 %, stool -0.5 %. The bracket was held along the whole of its bolt holes there, which it was not made for; held in its bosses it is -0.1 %, and +1.6 % against its triangles.

**R2-H2: falsified.** The correction lowers the compliance of every design by at least 1 %, and a second mesher and solver see the same quotient within 0.3 %. *Falsified if* one design gains less, or the programs differ. *Evidence:* bracket -74.8 %, bridge -9.2 %, cantilever -15.0 %, crank -12.3 %, stool -19.5 %; the other programs: bracket -75.0 %, bridge -9.5 %, cantilever -15.0 %, crank -12.3 %, stool -19.4 %. The quotients of the two sides differ by 0.77 % (bracket), 0.27 % (bridge) and less for the others, so that only the bracket, whose load goes through a thin ring, breaks the statement.

**Compared with:** triangles of the finished density on the same grid; the same solid without the correction.

**Protocol:** five designs of the suite of GP_G10, patches of one and a half voxels; compliance, first frequency, buckling and stress of each solid by this library and by Netgen with NGSolve from its STEP file; patches of 4, 3 and 2 mm on two designs.

**Counterexamples.** A ring as thin as a patch that carries the whole load (the bracket held along its holes): 22 % lost, although volume, topology and distance are right.

**Cost.** 11 to 31 minutes for a design with five rounds on one core, most of it for meshes and solutions.

**Data:** [GP_G10d_tasarimlar.json](../../docs/olcumler/GP_G10d_tasarimlar.json), [GP_G10d_braket_mesnedi.json](../../docs/olcumler/GP_G10d_braket_mesnedi.json).

**Limits.** Five small designs on coarse grids. Compliance as the goal; strength at a corner depends on the mesh. Patches are no features: nobody can change a radius of the free surface in the CAD program. All programs were given one wrong support and agreed; a lower bound of the compliance by a formula showed it.

**Tried and given up.** Moving the free surface away from planes that it nearly touches folded the patches. Drawing the outline of a pad on the finished solid gave four solids that overlapped.

## R3: Simplifying geometry for a goal

**Open problem.** Holes, roundings and bosses are left out of a model because they are small. What that does to a deflection, a frequency or a buckling factor depends on where they are, and nobody says it before the full model is calculated.

**What others have.**

* Buffa, Chanon, Vazquez (2021), *Analysis-aware defeaturing: problem setting and a posteriori estimation*, arXiv 2007.11525: a proven estimator of the energy error of one left out feature for the Poisson equation, holes 1.8, bosses 2.9 to 3.2, fillets 4.9 to 6.1 times the error; not for a goal, not for elasticity [summary]
* Buffa, Chanon, Vazquez (2023), *Analysis-aware defeaturing of complex geometries with Neumann features*, arXiv 2212.03141: any number of features; Poisson, linear elasticity and Stokes; which features have to come back is decided by the estimator [search]
* Weder, Buffa (2025), *A certified goal-oriented a posteriori defeaturing error estimator for elliptic PDEs*, arXiv 2512.20124: estimators with proofs for quantities of interest, for the Poisson equation, linear elasticity and Stokes flow [search]
* (authors not shown in the result) (2012), *goal-oriented error of removed features for a semilinear elliptic equation (year from memory)*, Cardiff University, https://orca.cardiff.ac.uk/42169/1/SemiError.pdf: estimates for goals by a dual solution, without a proof [search]
* Buffa, Chanon, Vazquez (2022), *Adaptive analysis-aware defeaturing*, arXiv 2212.05183: features are added and the mesh is refined by one estimator, several features, Poisson as the model problem [search]
* Chanon (2022), *Adaptive analysis-aware defeaturing (doctoral thesis)*, EPFL, https://infoscience.epfl.ch/record/296745: the same with truncated hierarchical splines [search]
* Rahimi, Kerfriden, Langbein, Martin (names partly from memory) (2016), *CAD model simplification error estimation for electrostatics problems*, arXiv 1606.02223: upper and lower bounds of a quantity of interest for a simplified geometry, from a residual and a second solution [search]
* Li, Zheng, Martin (2012), *Quantitative control of idealized analysis models of thin designs*, Computers & Structures 106-107, 144-153: defeaturing and dimension reduction in one bound (see R1) [summary]
* Gendre, Allix, Gosselet, Comte (2009), *Non-intrusive and exact global/local techniques for structural problems with local plasticity*, Comput. Mech.: exchange of forces and displacements between a coarse whole and a fine piece [memory]

**What is here.** `workflow.details`: a small mesh of a block with the detail and one without it exchange forces with the solution of the part without the detail until they agree; changes of deflections, frequencies and buckling factors, the stress at the detail, and a doubt. For the work of the loads a one-sided statement is proved in the record. Records: [GP_G5b_details](../foundations/prereg/GP_G5b_details.md).

**Is there a gap?** Mostly closed by others: estimators with proofs exist for the energy error and, since December 2025, for quantities of interest of linear elasticity (Weder and Buffa). What is implemented here has no such proof but for the work of the loads. For frequencies and buckling factors none was found in this short search. Global/local exchange itself is known.

**Question.** Does an estimate for the goal decide better than the size of a detail which details may go, and what does it cost against calculating the detailed part?

**What it could add.** Possible: frequencies and buckling factors as goals, and numbers against the rule of size on parts with resolved models. No method is claimed as new.

**R3-H1: held.** For no share of the diagonal does the rule of size decide as well as the estimate. *Falsified if* for half of the limits or more the best share does as well. *Evidence:* limit 0.2 %: 4 of 44 decisions wrong by the best share in hindsight, 4 by 5 % of the diagonal, 1 by the estimate; limit 0.5 %: 9 of 44 decisions wrong by the best share in hindsight, 11 by 5 % of the diagonal, 2 by the estimate; limit 1 %: 8 of 44 decisions wrong by the best share in hindsight, 30 by 5 % of the diagonal, 1 by the estimate; limit 2 %: 7 of 44 decisions wrong by the best share in hindsight, 33 by 5 % of the diagonal, 0 by the estimate; limit 5 %: 5 of 44 decisions wrong by the best share in hindsight, 39 by 5 % of the diagonal, 0 by the estimate. Rank correlation with the truth: size 0.34, estimate 1.00.

**Compared with:** leave out what is smaller than a share of the diagonal, with the best share that hindsight can give; a resolved model of the part with the detail.

**Protocol:** eleven details of six parts, four goals each, limits of 0.2 to 5 percent; truth from resolved models on two meshes; count wrong decisions of both rules; rank correlation with the truth.

**Counterexamples.** The fillet in the loaded corner of the angle: small, and it changes the deflection by 4.3 %; the estimate gives 3.6 %, because the mesh of the bare part misses 1.4 % at the sharp corner.

**Cost.** 8 to 50 s for a detail and four goals on two cores, 60 to 160 s for one resolved model of the part (record GP_G5b).

**Data:** [GP_G5b_resolved.json](../../docs/olcumler/GP_G5b_resolved.json), [research_r3.json](../../docs/geometry_program/research_r3.json).

**Limits.** Eleven details. Details where loads act, contact and plasticity are outside. The stress at a detail with a sharp inner edge has no limit value.

**Tried and given up.** Tractions integrated over the faces of the detail (the form of the topological derivative): off by factors of two to three for a boss and a fillet, because they are not known at sharp corners. One exchange instead of many: up to 24 % off for a pocket.

## R4: Robust optimization of CAD parts

**Open problem.** An optimum lies on its limits, and every tolerance pushes half of the parts over them. Margins are chosen by habit.

**What others have.**

* Chen, Chen, Lee (2010), *Level set based robust shape and topology optimization under random field uncertainties*, Struct. Multidiscip. Optim., doi:10.1007/s00158-009-0449-2: random fields by Karhunen and Loeve for loads and material, mean and variance of the performance [search]
* Jansen et al. (names from memory) (2013), *Robust topology optimization accounting for geometric imperfections*, KU Leuven, https://lirias.kuleuven.be/bitstream/123456789/333645/2/postprint.pdf: a random field for the error of manufacture, Monte Carlo with 100 samples in the optimization and 10 000 for the check [search]
* Altintas, Yucel (2026), *An adaptive framework for robust structural shape optimization under uncertainty*, arXiv 2602.05054: shape optimization of an expected value with an adaptive number of samples; loads and material [search]
* (authors not shown in the result) (2023), *generative model for free-form geometric uncertainty from manufacturing*, https://par.nsf.gov/servlets/purl/10471604: learned distributions of real deviations for robust design [search]

**What is here.** `workflow.tolerances` and the margins of `workflow.part_study`: dimensions within their tolerances, parts drawn and calculated one by one, first-order sums from derivatives by dimensions, a share of every limit kept free. Records: [GP_G12a_tolerances](../foundations/prereg/GP_G12a_tolerances.md), [GP_G12b_surface_fields](../foundations/prereg/GP_G12b_surface_fields.md), [GP_G12c_makeable](../foundations/prereg/GP_G12c_makeable.md).

**Is there a gap?** No gap seen for the method: moments of the first order, random fields and sampling are textbook matter, and robust shape optimization has a large literature. A small question is open for us: how far a first-order margin can be trusted for the largest stress of a part.

**Question.** Does the first-order spread of the largest stress of a part with a hole say which share of the parts misses the limit?

**What it could add.** None of method. Numbers for one part.

**R4-H1: held.** The share of parts beyond the limit by the first-order mean and spread lies in the 95 % interval of 48 parts that were drawn and calculated. *Falsified if* it lies outside. *Evidence:* nominal optimum: 6 of 48 drawn parts beyond the limit (95 % interval 5 to 25 %), 20 % by the first order; with the margin: 0 of 48, largest use 0.968 of the limit, mass +2.4 %

**Compared with:** 48 parts drawn within the tolerances and calculated one by one; the next standard sizes instead of a margin.

**Protocol:** nominal optimum and optimum with a margin of three standard deviations; 48 fresh parts of each; share beyond the limit against the first-order number, with the exact interval for 48 draws.

**Counterexamples.** A column with a random bow: Perry's formula with one amplitude is up to 8.3 % on the unsafe side (GP_G12b).

**Cost.** 76 minutes for the two optima and 96 drawn parts on one core; the first order needs one adjoint.

**Data:** [GP_G12c_saglam.json](../../docs/olcumler/GP_G12c_saglam.json).

**Limits.** Distributions are assumed, not measured. Four dimensions of one part.

## R5: Derivatives through new meshes and new topology

**Open problem.** A derivative by a dimension exists as long as the faces of the part stay the same. A hole that closes, a rib that runs into another one, a fillet that eats its face: there the optimizer is blind.

**What others have.**

* Banovic, Mykhaskiv, Auriemma, Walther, Legrand, Mueller (2018), *Algorithmic differentiation of the Open CASCADE Technology CAD kernel and its coupling with an adjoint CFD solver*, Optimization Methods and Software, doi:10.1080/10556788.2018.1431235: the whole kernel differentiated by operator overloading; shape derivatives of parametric models [search]
* Banovic (2019), *Efficient algorithmic differentiation of CAD frameworks (dissertation)*, Paderborn, https://digital.ub.uni-paderborn.de/hs/download/pdf/3296051: the same in depth, several CAD systems [search]
* Mykhaskiv et al. (2018), *NURBS-based and parametric-based shape optimisation with differentiated CAD kernel*, Computer-Aided Design and Applications, doi:10.1080/16864360.2018.1462881: parameters of the drawing and poles of its surfaces as variables [search]
* Banovic et al. (2025), *AD-enabled pythonOCC for CAD-based shape optimization*, talk, CERN, December 2025: the differentiated kernel from Python [search]
* Allaire, de Gournay, Jouve, Toader (2005), *Structural optimization using topological and shape sensitivity via a level set method*, Control and Cybernetics: topological derivatives open holes where shape derivatives cannot [memory]
* Schmidt, Clausen, Pedersen, Hebrard (2023), *Semi-analytical gradient-based optimization of exact CAD models using intermediate field representations*, Struct. Multidiscip. Optim. 66:138, doi:10.1007/s00158-023-03595-9: the dimensions of a CAD feature tree as variables in nearly any kernel, through a signed distance field and a density; adjoints for the physics, differences for the geometry; the abstract does not say what happens when a hole closes [summary]
* Teixeira, Krenn, Gangl, Marussig (2025), *Isogeometric topology optimization based on topological derivatives*, arXiv 2509.09236: topological derivatives with splines and immersed boundaries, no mesh to be made again [search]

**What is here.** `workflow.cad_motion`: differences of surfaces of two drawings give every node its speed, exact derivatives of the discrete response follow; a change of the faces is an error that names the dimension. No differentiated kernel is used and none is claimed. Records: [GP_G11b_derivatives_by_dimensions](../foundations/prereg/GP_G11b_derivatives_by_dimensions.md).

**Is there a gap?** Within one topology the problem is solved by others, more generally than here. A field between drawing and physics (Schmidt et al.) does not see faces and may carry the dimensions of a CAD part over a change of its topology, too; that was not said where it was read. For a mesh that follows the exact faces nothing was found in this short search. Topological derivatives do it for free shapes.

**Question.** Can the estimate of a finite change (R3) tell an optimizer over dimensions that a hole should close, where its derivative cannot?

**What it could add.** Possible: a step over a change of topology by an estimate with a doubt instead of a derivative. Not built into an optimizer here.

**R5-H1: held.** Extrapolating the derivative by the radius to a closed hole misses the change of the compliance by more than 25 %, the estimate of the finite change by less than 10 %. *Falsified if* either is not so for more than one of the ten pairs. *Evidence:* radii of 2 to 6 mm in a plate of 30 mm: extrapolated 1.91 to 2.40 times the true change, estimated 0.983 to 0.998 times. That a small hole counts with its area, so that the extrapolation gives twice the change, is plain; the estimate is what an optimizer could use.

**Compared with:** extrapolation of the derivative by the radius to zero; calculation of the part with and without the hole.

**Protocol:** a plate with a bore of five radii under two loads; change of the compliance when the bore is gone, against both predictions.

**Counterexamples.** The rib of a bracket: five meshes of T10 cells scatter as much as the rib changes the answer; a difference over new meshes is no reference there. With cells of the third degree of another program it is one, and the derivative agrees within 1.3 % (CM4b of GP_G11b).

**Cost.** An estimate takes as long as two small meshes; a derivative one adjoint and two drawings.

**Data:** [research_r5.json](../../docs/geometry_program/research_r5.json).

**Limits.** One plate, one hole at a time. The estimate needs a block without loads and supports around the hole.

**Tried and given up.** Finite differences over parts that are meshed again: their noise is of the size of small derivatives.

## R6: Choice of models for large assemblies

**Open problem.** Which parts of an assembly may be rigid, beams, shells or reduced models for a given answer is decided by experience. The errors of single parts are not the error of the answer.

**What others have.**

* Janssen, Besselink, Fey, van de Wouw (2023), *Translating assembly accuracy requirements to cut-off frequencies for component mode synthesis*, arXiv 2304.05021: requirements of the assembly become requirements of its components by robust control; 35 modes instead of 51 on a plane example of three components; mode truncation only, no choice between solid, shell and beam [summary]
* (authors not shown in the result) (2025), *An online-adaptive hyperreduced reduced basis element method for parameterized component-based nonlinear systems using hierarchical error estimation*, Comput. Methods Appl. Mech. Eng.; https://www.research.autodesk.com/?p=7247: a library of components of several fidelities, chosen online by hierarchical indicators; up to 225 components of thermal fins [search]
* Li, Zheng, Martin (2012), *Quantitative control of idealized analysis models of thin designs*, Computers & Structures 106-107, 144-153: names the coupling error of models of mixed dimension as left out [summary]
* Palwankar (year from memory) (2022), *Automation and expert system framework for coupled shell-solid finite element modeling of complex structures*, dissertation, Virginia Tech, https://vtechworks.lib.vt.edu/handle/10919/109446: rules of an expert system for shells beside solids (see R1) [search]

**What is here.** `workflow.mixed` joins solids, shells and beams of one part, `workflow.touching_parts` parts of an assembly with contacts and bolts, `fem.component_modes` reduces parts one by one. The choice for each part is made by the user; `workflow.idealize` helps for a single part. Records: [GP_G6c_joined](../foundations/prereg/GP_G6c_joined.md), [GP_G17c_touching_parts](../foundations/prereg/GP_G17c_touching_parts.md).

**Is there a gap?** Not settled. For modes of components and for reduced bases there are methods with error estimates. For the choice between beam, shell and solid in an assembly rules of experts were found, and no estimate of the error, in this short search.

**Question.** Is the error of an answer of the assembly the sum of the errors of its parts, each weighted with its share of the energy that belongs to this answer?

**What it could add.** Possible: numbers for a rule that is close at hand, since the works of the parts of a statically determinate frame add up. It turns the doubt of single parts (R1) into one for the assembly without a solid model of the whole. No method is claimed as new.

**R6-H1: falsified.** The error of a deflection or frequency of an assembly is within a factor of two of the sum of the errors of its parts, each weighted with its share of the strain energy (of the cheap model). *Falsified if* more than one in twenty answers with an error of 1 % or more lie outside. *Evidence:* Frames 0 to 9, true errors up to 125 %: of 31 answers with an error of 1 % or more 7 outside, predicted over true error 0.02 to 5.27, middle 1.13. A member that is far too soft as a beam has taken nearly all of the energy there; and a member that swings between two blocks that stand is not seen.

**R6-H2: falsified.** As H1, with the flexibilities of the members added up under the section forces of the cheap model instead. *Falsified if* as H1, on ten more frames. *Evidence:* Frames 10 to 19: of 23 answers with an error of 1 % or more 2 outside, predicted over true error 0.01 to 1.20, middle 1.04. (On frames 0 to 9, which led to this rule: of 31 answers with an error of 1 % or more 5 outside, predicted over true error 0.02 to 1.30, middle 1.12.)

**R6-H3: held.** As H2, with the inertia of the members in the motions. *Falsified if* as H1, on the frames that had not been seen. *Evidence:* Frames 10 to 19: of 23 answers with an error of 1 % or more 0 outside, predicted over true error 0.62 to 1.26, middle 1.08. May the members be beams within 5 %? Wrong answers of 50: 0 by this rule, 39 by a slenderness of ten, 31 by one of five.

**Compared with:** every part as a solid; every part by the rule of slenderness.

**Protocol:** twice ten frames by lot, two or three members with sections of thin walls and solid blocks at the corners, half of them held at both ends; the second ten for the rules that the first ten led to; members as beams against solids throughout: the work of three loads, the squares of two frequencies; each member alone, as a solid and as a beam, under the section forces that it has in the cheap model; the errors weighted with the shares of the elastic energy and summed, against the true error.

**Counterexamples.** A part that is nearly rigid as a solid can carry the whole error if its joint is modelled wrongly: a beam that ended in a shell of an I section lost its warping, 11.8 % of the second frequency, until beams had an unknown for it (GP_G6c). A wing that is reduced to its six lowest motions flutters at 60 m/s; with 24 motions its skin behind the spars flutters at a third of that speed (demonstrator D2, GP_G17). A cut-off by frequency says nothing about an answer that depends on the coupling of high motions.

**Cost.** Twenty frames as solids 1473 s, with beams 670 s (most of it for the solid blocks), their members alone 177 s, one core.

**Data:** [research_r6.json](../../docs/geometry_program/research_r6.json), [research_r6_second.json](../../docs/geometry_program/research_r6_second.json), [GP_G6b_joint_zones.json](../../docs/olcumler/GP_G6b_joint_zones.json).

**Limits.** Ten small frames with solid blocks at their corners; no bolts, no contact. Measured on 30 December 2026 with beams that did not warp. Members of open section are much closer to their solids since then, so the errors would be smaller today; the frames were not calculated again. Only beams in the place of solids; shells were part of the plan and were left out. The members need the forces of a model of the whole; where that model is far off, so are they.

**Tried and given up.** All choices of beam, shell and solid for frames of three to five parts, as first planned: too many solids for this machine.
