"""Bibliography: ."""
from toporlogy.references import Reference

REFERENCES: tuple[Reference, ...] = (
    Reference("higham_tisseur_2000", "N. J. Higham, F. Tisseur", 2000,
              "A block algorithm for matrix 1-norm estimation, with an application to 1-norm pseudospectra",
              "SIAM J. Matrix Anal. Appl. 21(4):1185-1201", doi="10.1137/S0895479899356080"),
    # --- cracks --------------------------------------------------------------------------------
    Reference("rice_1968", "J. R. Rice", 1968, "A Path Independent Integral and the Approximate Analysis of Strain "
              "Concentration by Notches and Cracks", "J. Appl. Mech. 35(2):379-386", doi="10.1115/1.3601206",
              note="the J-integral; from memory, the text not read", read="not read"),
    Reference("shih_1986", "C. F. Shih, B. Moran, T. Nakamura", 1986, "Energy release rate along a three-dimensional "
              "crack front in a thermally stressed body", "International Journal of Fracture 30(2):79-102",
              doi="10.1007/BF00034019", note="the J-integral over a volume along a front; only the abstract was read, "
              "the form with a virtual growth and the term for a curved front are derived in fem.mesh.crack_front",
              read="abstract only"),
    Reference("he_hutchinson_2000", "M. Y. He, J. W. Hutchinson", 2000, "Surface crack subject to mixed mode loading",
              "Engineering Fracture Mechanics 65:1-14",
              url="https://groups.seas.harvard.edu/hutchinson/papers/he_surface_crack.pdf",
              note="quotes the exact factors of an elliptic crack under shear; only the lines of a search result were "
                   "seen, and the circular crack is their limit (4/(2 - nu) and 4 (1 - nu)/(2 - nu))",
              read="parts read"),
    # --- element formulations -------------------------------------------------------------------
    Reference("hughes_1980", "T. J. R. Hughes", 1980, "Generalization of selective integration procedures to "
              "anisotropic and nonlinear media", "International Journal for Numerical Methods in Engineering "
              "15(9):1413-1418", doi="10.1002/nme.1620150914",
              note="strain matrices with a mean change of volume; from memory, not looked up, the text not read",
              read="not read"),
    Reference("simo_taylor_pister_1985", "J. C. Simo, R. L. Taylor, K. S. Pister", 1985, "Variational and projection "
              "methods for the volume constraint in finite deformation elasto-plasticity", "Computer Methods in "
              "Applied Mechanics and Engineering 51:177-208", doi="10.1016/0045-7825(85)90033-7",
              note="the change of volume of a cell as a field of its own at large strains; from memory, not looked up, "
                   "the text not read; the equations are derived in fem.mesh.history", read="not read"),
    Reference("przemieniecki_1968", "J. S. Przemieniecki", 1968, "Theory of Matrix Structural Analysis",
              "McGraw-Hill, New York", note="bar, plane and space frame stiffness and consistent mass matrices"),
    Reference("cowper_1966", "G. R. Cowper", 1966, "The Shear Coefficient in Timoshenko's Beam Theory",
              "J. Appl. Mech. 33(2):335-340", doi="10.1115/1.3625046",
              note="shear factors of sections; only the abstract was read, the formulas are from memory and are "
                   "checked for a Poisson ratio of zero against a solution of the shear stresses (test_frame.py)",
              read="abstract only"),
    Reference("friedman_kosmatka_1993", "Z. Friedman, J. B. Kosmatka", 1993,
              "An improved two-node Timoshenko beam finite element", "Computers & Structures 47(3):473-481",
              doi="10.1016/0045-7949(93)90243-7",
              note="mass and loads from the displacements that belong to the exact stiffness; only the abstract was "
                   "read, fem.frame derives them from the section forces", read="abstract only"),
    Reference("bathe_dvorkin_1985", "K.-J. Bathe, E. N. Dvorkin", 1985,
              "A four-node plate bending element based on Mindlin/Reissner plate theory and a mixed interpolation",
              "Int. J. Numer. Methods Eng. 21(2):367-383", doi="10.1002/nme.1620210213",
              note="MITC4 assumed covariant transverse shear strains"),
    Reference("dvorkin_bathe_1984", "E. N. Dvorkin, K.-J. Bathe", 1984, "A continuum mechanics based four-node shell "
              "element for general non-linear analysis", "Engineering Computations 1(1):77-88", doi="10.1108/eb023562",
              note="transverse shear strains from the middles of the edges", read="abstract only"),
    Reference("simo_miehe_1992", "J. C. Simo, C. Miehe", 1992,
              "Associative coupled thermoplasticity at finite strains: Formulation, numerical analysis and "
              "implementation", "Computer Methods in Applied Mechanics and Engineering 98(1):41-104",
              doi="10.1016/0045-7825(92)90170-O",
              note="plastic work and thermal strain coupled both ways, solved in turns and together; memory, not "
                   "confirmed", read="not read"),
    Reference("simo_rifai_1990", "J. C. Simo, M. S. Rifai", 1990, "A class of mixed assumed strain methods and the "
              "method of incompatible modes", "International Journal for Numerical Methods in Engineering "
              "29(8):1595-1638", doi="10.1002/nme.1620290802",
              note="strains that no displacement makes, eliminated in every cell; from memory, seen in the lists of "
                   "other papers, the text not read", read="not read"),
    Reference("duchon_1977", "J. Duchon", 1977, "Splines minimizing rotation-invariant semi-norms in Sobolev spaces",
              "Constructive Theory of Functions of Several Variables, Lecture Notes in Mathematics 571, Springer, "
              "85-100", doi="10.1007/BFb0086566",
              note="functions through scattered values that bend as little as they can; from memory, the text not read",
              read="not read"),
    Reference("magisano_2017", "D. Magisano, L. Leonetti, G. Garcea", 2017, "How to improve efficiency and robustness "
              "of the Newton method in geometrically non-linear structural problem discretized via displacement-based "
              "finite elements", "Computer Methods in Applied Mechanics and Engineering 313:986-1005",
              doi="10.1016/j.cma.2016.10.023",
              note="the stresses at the integration points as unknowns of the iteration, gone from the equations; from "
                   "memory, the text not read", read="not read"),
    Reference("sze_2004", "K. Y. Sze, X. H. Liu, S. H. Lo", 2004, "Popular benchmark problems for geometric nonlinear "
              "analysis of shells", "Finite Elements in Analysis and Design 40(11):1551-1569",
              doi="10.1016/j.finel.2003.11.001",
              note="tables of loads and displacements of a cantilever, a slit ring plate, a hemisphere and hinged "
                   "roofs, calculated with a shell element of four nodes; problem definitions and single rows read, "
                   "not the whole text", read="parts read"),
    Reference("betsch_stein_1995", "P. Betsch, E. Stein", 1995, "An assumed strain approach avoiding artificial "
              "thickness straining for a non-linear 4-node shell element", "Communications in Numerical Methods in "
              "Engineering 11(11):899-909", doi="10.1002/cnm.1640111104",
              note="thickness strain from the corners of the middle plane; from memory, title seen in the lists of "
                   "other papers, the text not read", read="not read"),
    Reference("ko_lee_bathe_2017", "Y. Ko, P.-S. Lee, K.-J. Bathe", 2017, "A new MITC4+ shell element",
              "Computers & Structures 182:404-418", doi="10.1016/j.compstruc.2016.11.004",
              note="assumed membrane strains against the membrane locking of distorted meshes; only the abstract was "
                   "read, the field used in fem.laminated_shell is derived there", read="abstract only"),
    Reference("lee_bathe_2004", "P.-S. Lee, K.-J. Bathe", 2004,
              "Development of MITC isotropic triangular shell finite elements",
              "Computers & Structures 82(11-12):945-962", doi="10.1016/j.compstruc.2004.02.004",
              note="transverse shear strains of the three-node triangle from the middles of its edges; from memory, "
                   "derived again in fem.shell_triangles", read="not read"),
    Reference("lee_lee_bathe_2014", "Y. Lee, P.-S. Lee, K.-J. Bathe", 2014,
              "The MITC3+ shell element and its performance", "Computers & Structures 138:12-23",
              doi="10.1016/j.compstruc.2014.02.005",
              note="triangle with a bubble for the rotations and transverse shear strains from inner points; "
                   "from memory, tried on clamped plates here", read="not read"),
    Reference("krysl_2022", "P. Krysl", 2022, "Benchmarking computational shell models",
              "Arch. Computat. Methods Eng.", doi="10.1007/s11831-022-09798-5",
              note="limits of the classic shell problems for shear-flexible and shear-rigid theories (read)",
              read="read"),
    Reference("taylor_beresford_wilson_1976", "R. L. Taylor, P. J. Beresford, E. L. Wilson", 1976,
              "A non-conforming element for stress analysis", "Int. J. Numer. Methods Eng. 10(6):1211-1219",
              doi="10.1002/nme.1620100602", note="QM6 incompatible modes that pass the patch test"),
    Reference("wilson_1973", "E. L. Wilson, R. L. Taylor, W. P. Doherty, J. Ghaboussi", 1973,
              "Incompatible displacement models", "in Numerical and Computer Methods in Structural Mechanics, "
              "Academic Press", note="the Q6 element; cited as 'Wilson et al, 1973' by Ferrari & Sigmund 2019 "
              "(arXiv:1809.05300, read); title and venue from memory, not checked", read="not read"),
    Reference("george_1973", "A. George", 1973, "Nested dissection of a regular finite element mesh",
              "SIAM J. Numer. Anal. 10(2):345-363", doi="10.1137/0710032",
              note="geometric nested dissection on grids (solvers.ordering); details from memory, not checked",
              read="not read"),
    Reference("hinton_rock_zienkiewicz_1976", "E. Hinton, T. Rock, O. C. Zienkiewicz", 1976,
              "A note on mass lumping and related processes in the finite element method",
              "Earthquake Eng. Struct. Dyn. 4(3):245-249", doi="10.1002/eqe.4290040305",
              note="HRZ diagonal scaling lumped mass"),
    # --- benchmarks -----------------------------------------------------------------------------
    Reference("macneal_harder_1985", "R. H. MacNeal, R. L. Harder", 1985,
              "A proposed standard set of problems to test finite element accuracy",
              "Finite Elem. Anal. Des. 1(1):3-20", doi="10.1016/0168-874X(85)90003-4",
              note="membrane patch test geometry and exact constant-strain field"),
    Reference("bergan_felippa_1985", "P. G. Bergan, C. A. Felippa", 1985,
              "A triangular membrane element with rotational degrees of freedom",
              "Comput. Methods Appl. Mech. Eng. 50(1):25-69", doi="10.1016/0045-7825(85)90113-6",
              note="Cook's membrane reference tip deflection 23.9"),
    Reference("nafems_1990", "NAFEMS", 1990, "The Standard NAFEMS Benchmarks (TNSB), Rev. 3",
              "NAFEMS, Glasgow", note="LE1 elliptic membrane, target σyy(D) = 92.7 MPa"),
    # --- numerical integration ------------------------------------------------------------------
    Reference("strang_fix_1973", "G. Strang, G. J. Fix", 1973, "An Analysis of the Finite Element Method",
              "Prentice-Hall, Englewood Cliffs NJ", note="triangle quadrature rules"),
    Reference("dunavant_1985", "D. A. Dunavant", 1985,
              "High degree efficient symmetrical Gaussian quadrature rules for the triangle",
              "Int. J. Numer. Methods Eng. 21(6):1129-1148", doi="10.1002/nme.1620210612"),
    Reference("kronbichler_2012", "M. Kronbichler, K. Kormann", 2012, "A generic interface for parallel cell-based "
              "finite element operator application", "Computers & Fluids 63:135-147",
              note="products with the matrix of a mesh worked out cell by cell; from memory, not looked up, the text "
                   "not read", read="not read"),
    Reference("walkington_2000", "N. J. Walkington", 2000, "Quadrature on simplices of arbitrary dimension",
              "Technical Report 00-CNA-023, Carnegie Mellon University",
              note="14 points of degree 5 with positive weights on the tetrahedron; from memory, not looked up",
              read="not read"),
    Reference("crouzeix_raviart_1973", "M. Crouzeix, P.-A. Raviart", 1973, "Conforming and nonconforming finite "
              "element methods for solving the stationary Stokes equations I", "RAIRO Analyse Numerique 7(R3):33-75",
              note="quadratic displacements with a bubble and a linear pressure in each cell; from memory, not looked "
                   "up, the text not read", read="not read"),
    Reference("keast_1986", "P. Keast", 1986, "Moderate-degree tetrahedral quadrature formulas",
              "Comput. Methods Appl. Mech. Eng. 55(3):339-348", doi="10.1016/0045-7825(86)90059-9"),
    Reference("duffy_1982", "M. G. Duffy", 1982,
              "Quadrature over a pyramid or cube of integrands with a singularity at a vertex",
              "SIAM J. Numer. Anal. 19(6):1260-1262", doi="10.1137/0719090",
              note="collapsed-cube (Duffy) mapping used for tetrahedron Gauss rules"),
    # --- error estimation -----------------------------------------------------------------------
    Reference("zienkiewicz_zhu_1987", "O. C. Zienkiewicz, J. Z. Zhu", 1987,
              "A simple error estimator and adaptive procedure for practical engineering analysis",
              "Int. J. Numer. Methods Eng. 24(2):337-357", doi="10.1002/nme.1620240206",
              note="ZZ recovery-based energy-norm error estimator", read="not read"),
    Reference("zienkiewicz_zhu_1992", "O. C. Zienkiewicz, J. Z. Zhu", 1992,
              "The superconvergent patch recovery and a posteriori error estimates. Part 1: The recovery technique",
              "Int. J. Numer. Methods Eng. 33(7):1331-1364", doi="10.1002/nme.1620330702",
              note="superconvergent patch recovery (SPR)", read="not read"),
    # --- heat transfer and thermal stress -------------------------------------------------------
    Reference("incropera_2007", "F. P. Incropera, D. P. DeWitt, T. L. Bergman, A. S. Lavine", 2007,
              "Fundamentals of Heat and Mass Transfer", "Wiley, Hoboken NJ", "6th ed.",
              note="plane wall conduction, convective fin solution"),
    Reference("lewis_2004", "R. W. Lewis, P. Nithiarasu, K. N. Seetharamu", 2004,
              "Fundamentals of the Finite Element Method for Heat and Fluid Flow", "Wiley, Chichester",
              note="Galerkin conduction and convection boundary matrices"),
    Reference("boley_weiner_1960", "B. A. Boley, J. H. Weiner", 1960, "Theory of Thermal Stresses",
              "Wiley, New York", note="thermal initial strain α ΔT; plane-strain (1+ν) factor"),
    # --- smooth curves in drawings (docs/foundations/prereg/GA8_curves.md)
    Reference("bolton_1975", "K. M. Bolton", 1975, "Biarc curves", "Computer-Aided Design 7(2), 89-92",
              doi="10.1016/0010-4485(75)90086-X",
              note="two arcs with a common tangent between two points with given directions; record seen in a list of "
                   "references, text not read, DOI from memory", read="not read"),
    Reference("meek_walton_1995", "D. S. Meek, D. J. Walton", 1995,
              "Approximating smooth planar curves by arc splines",
              "Journal of Computational and Applied Mathematics 59(2), 221-231", doi="10.1016/0377-0427(94)00029-Z",
              note="chains of arcs arbitrarily close to a smooth curve; bibliographic record and abstract seen, text "
                   "not read; the order of the distance is measured here (GA8)", read="abstract only"),
    # --- meshes from drawings and shapes (docs/foundations/prereg/GA2_planar_mesher.md, GA3_solid_meshes.md)
    Reference("ruppert_1995", "J. Ruppert", 1995,
              "A Delaunay refinement algorithm for quality 2-dimensional mesh generation",
              "Journal of Algorithms 18(3), 548-585", doi="10.1006/jagm.1995.1021",
              note="halving encroached segments, circumcentres of thin triangles; bibliographic record seen, text not "
                   "read, DOI from memory", read="not read"),
    Reference("shewchuk_2002", "J. R. Shewchuk", 2002, "Delaunay refinement algorithms for triangular mesh generation",
              "Computational Geometry 22(1-3), 21-74", doi="10.1016/S0925-7721(01)00047-5",
              note="proofs, bound of 20.7 degrees, treatment of small angles in the input; record seen, text not read "
                   "for this work", read="not read"),
    Reference("spielman_teng_ungor_2007", "D. A. Spielman, S.-H. Teng, A. Ungor", 2007,
              "Parallel Delaunay refinement: algorithms and analyses",
              "International Journal of Computational Geometry & Applications 17(1), 1-30",
              doi="10.1142/S0218195907002227",
              note="insertion of independent sets of circumcentres; abstract read (arXiv cs/0207063), proofs not",
              read="abstract only"),
    Reference("chen_holst_2011", "L. Chen, M. Holst", 2011,
              "Efficient mesh optimization schemes based on optimal Delaunay triangulations",
              "Computer Methods in Applied Mechanics and Engineering 200(9-12), 967-984",
              doi="10.1016/j.cma.2010.11.007",
              note="moving a point to the weighted centroid of its patch (CPT smoothing); abstract read",
              read="abstract only"),
    Reference("labelle_shewchuk_2007", "F. Labelle, J. R. Shewchuk", 2007,
              "Isosurface stuffing: fast tetrahedral meshes with good dihedral angles",
              "ACM Transactions on Graphics 26(3), 57", doi="10.1145/1276377.1276448",
              note="body-centred cubic lattice, snapping thresholds, parity rule; a machine-made extract of the text "
                   "was read, the stencils were derived here, DOI from memory", read="parts read"),
    Reference("dompierre_1999", "J. Dompierre, P. Labbe, M.-G. Vallet, R. Camarero", 1999,
              "How to subdivide pyramids, prisms, and hexahedra into tetrahedra",
              "Proceedings of the 8th International Meshing Roundtable, Sandia National Laboratories, 195-204",
              note="diagonals from the smallest node number make neighbouring prisms fit; from memory, not looked up",
              read="not read"),
    Reference("doran_2013", "C. Doran, A. Chang, R. Bridson", 2013,
              "Isosurface stuffing improved: acute lattices and feature matching",
              "ACM SIGGRAPH 2013 Talks", doi="10.1145/2504459.2504507",
              note="edges and corners by moving boundary nodes after the stuffing, then optimization; abstract seen, "
                   "DOI from memory", read="abstract only"),
    Reference("wohlmuth_2000", "B. I. Wohlmuth", 2000,
              "A mortar finite element method using dual spaces for the Lagrange multiplier",
              "SIAM Journal on Numerical Analysis 38(3), 989-1012", doi="10.1137/S0036142999350929",
              note="multiplier functions that are biorthogonal to the traces; from memory, not looked up",
              read="not read"),
    Reference("popp_2012", "A. Popp, B. I. Wohlmuth, M. W. Gee, W. A. Wall", 2012,
              "Dual quadratic mortar finite element methods for 3D finite deformation contact",
              "SIAM Journal on Scientific Computing 34(4), B421-B446", doi="10.1137/110848190",
              note="change of basis for quadratic triangles, whose corner functions have the integral zero; from "
                   "memory, not looked up; the value 1/5 of the parameter is the usual one there", read="not read"),
    Reference("alart_curnier_1991", "P. Alart, A. Curnier", 1991,
              "A mixed formulation for frictional contact problems prone to Newton like solution methods",
              "Computer Methods in Applied Mechanics and Engineering 92(3), 353-375",
              doi="10.1016/0045-7825(91)90022-X",
              note="contact and friction as one equation of an augmented force; from memory", read="not read"),
    Reference("lions_mercier_1979", "P. L. Lions, B. Mercier", 1979,
              "Splitting algorithms for the sum of two nonlinear operators",
              "SIAM Journal on Numerical Analysis 16(6), 964-979", doi="10.1137/0716071",
              note="averaged reflections between two sets of conditions, each solved alone; from memory",
              read="not read"),
    Reference("timoshenko_1925", "S. Timoshenko", 1925, "Analysis of bi-metal thermostats",
              "Journal of the Optical Society of America 11(3), 233-255", doi="10.1364/JOSA.11.000233",
              note="curvature of a strip of two metals; formula from memory", read="not read"),
    Reference("li_bettess_1997", "L.-Y. Li, P. Bettess", 1997, "Adaptive finite element methods: a review",
              "Applied Mechanics Reviews 50(10), 581-591", doi="10.1115/1.3101670",
              note="optimal mesh criteria: fewest elements for a given error; from memory, not looked up; the formula "
                   "in use is derived in the code from h^p", read="not read"),
    Reference("vanek_1996", "P. Vaněk, J. Mandel, M. Brezina", 1996, "Algebraic multigrid by smoothed aggregation for "
              "second and fourth order elliptic problems", "Computing 56(3), 179-196", doi="10.1007/BF02238511",
              note="tentative functions from the modes without energy, one damped Jacobi step; bibliographic data and "
                   "abstract looked up 2026-12, the paper itself not re-read", read="abstract only"),
    Reference("bell_2012", "N. Bell, S. Dalton, L. N. Olson", 2012, "Exposing fine-grained parallelism in algebraic "
              "multigrid methods", "SIAM Journal on Scientific Computing 34(4), C123-C152", doi="10.1137/110838844",
              note="aggregates grown from a maximal independent set of distance two that is found in parallel; data "
                   "looked up 2026-12 (the DOI is from memory), the paper itself not re-read", read="not read"),
    Reference("adams_2003", "M. Adams, M. Brezina, J. Hu, R. Tuminaro", 2003, "Parallel multigrid smoothing: "
              "polynomial versus Gauss-Seidel", "Journal of Computational Physics 188, 593-610",
              doi="10.1016/S0021-9991(03)00194-3",
              note="Chebyshev polynomials as smoothers; from memory, not looked up", read="not read"),
    Reference("knyazev_2001", "A. V. Knyazev", 2001, "Toward the optimal preconditioned eigensolver: locally optimal "
              "block preconditioned conjugate gradient method", "SIAM Journal on Scientific Computing 23(2), 517-541",
              doi="10.1137/S1064827500366124", note="the method behind scipy.sparse.linalg.lobpcg; from memory, not "
              "looked up", read="not read"),
)
