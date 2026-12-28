"""Bibliography: ."""
from toporlogy.references import Reference

REFERENCES: tuple[Reference, ...] = (
    # Bibliographic details as printed on PDF pages 1-2 and in the running header of
    # references/materials/ncamp-ncp-rp-2013-015/cmh17-generic-basis-8552-im7-revA.pdf.
    Reference("ncamp_2013_8552_im7", "E. Clarkson", 2013,
              "A Comparison of Equivalence Criteria and Basis Values for HEXCEL 8552 IM7 Unidirectional Tape "
              "computed from the NCAMP shared database",
              "National Center for Advanced Materials Performance (NCAMP), National Institute for Aviation "
              "Research, Wichita State University, Wichita KS",
              "NCAMP Report NCP-RP-2013-015 Rev A, Oct 31, 2013",
              note="IM7/8552 generic, pooled and qualification B-/A-basis strengths (generic values not approved "
                   "by CMH-17)"),
    Reference("uiuc_me598_2020_selection", "University of Illinois Urbana-Champaign, ME 598", 2020,
              "Materials properties and selection (lecture 4)", "Grainger College of Engineering",
              "Spring 2020 slides, after M. Ashby, Materials Selection in Mechanical Design",
              url="https://courses.grainger.illinois.edu/me598dm/sp2020/4.selection.pdf",
              note="read 2026-11-01 (PDF text): strong tie m = SLFρ/σ_YS (p. 16), stiff tie m = SFL²ρ/(δE) (p. 22), "
                   "strong cantilever m ∝ ρ/σ_YS^(2/3) (p. 26), E^(1/2)/cost (p. 31)", read="parts read"),
    Reference("useful_numbers_env", "Polybags Ltd (compiler)", 2017, "Useful numbers for environmental studies",
              "polybags.co.uk", "12 pages; tables cite M. F. Ashby, Materials and the Environment, 2nd ed., "
              "Butterworth-Heinemann 2013, with page numbers",
              url="https://polybags.co.uk/environmentally-friendly/useful-numbers-for-environmental-studies.pdf",
              note="read 2026-11-01 (PDF text, pp. 1-11): family embodied energy / CO2 / recycle fraction; shaping "
                   "energies (Ashby p. 133). Secondary reproduction: Ashby 2013 itself was not read",
              read="parts read"),
    # Details as shown on the publisher's article page (academic.oup.com, read 2026-11-26); full text paywalled.
    Reference("ting_chen_2005", "T. C. T. Ting, T. Chen", 2005,
              "Poisson's ratio for anisotropic elastic materials can have no bounds",
              "The Quarterly Journal of Mechanics and Applied Mathematics 58(1):73-82", doi="10.1093/qjmamj/hbh021",
              note="abstract read 2026-11-26: with positive definite strain energy the anisotropic Poisson ratio can "
                   "be arbitrarily large positive or negative (physically realistic for cubic materials, strains "
                   "bounded); the conditions on the constants and the directions are in the text, NOT read",
              read="abstract only"),
    # --- rate, temperature, failure -----------------------------------------------------------
    Reference("johnson_cook_1983", "G. R. Johnson, W. H. Cook", 1983,
              "A constitutive model and data for metals subjected to large strains, high strain rates and high "
              "temperatures", "Proceedings of the 7th International Symposium on Ballistics, The Hague, 541-547",
              note="strength law, as restated in kay_2003; text not read", read="not read"),
    Reference("johnson_cook_1985", "G. R. Johnson, W. H. Cook", 1985,
              "Fracture characteristics of three metals subjected to various strains, strain rates, temperatures and "
              "pressures", "Engineering Fracture Mechanics 21(1):31-48",
              note="failure strain, as restated in kay_2003; text not read", read="not read"),
    Reference("kay_2003", "G. Kay", 2003,
              "Failure modeling of titanium 6Al-4V and aluminum 2024-T3 with the Johnson-Cook material model",
              "DOT/FAA/AR-03/57, Federal Aviation Administration, Washington DC",
              note="strength and failure constants of both alloys; report read, US Government work", read="read"),
    # --- large elastic strains ------------------------------------------------------------------
    Reference("hartmann_neff_2003", "S. Hartmann, P. Neff", 2003,
              "Polyconvexity of generalized polynomial-type hyperelastic strain energy functions for "
              "near-incompressibility", "International Journal of Solids and Structures 40(11):2767-2791",
              doi="10.1016/S0020-7683(03)00086-6", note="which isochoric invariants are polyconvex (Lemmas 2.2 and "
              "2.4), volumetric energies (Table 4); these passages read", read="parts read"),
    Reference("ball_1977", "J. M. Ball", 1977, "Convexity conditions and existence theorems in nonlinear elasticity",
              "Archive for Rational Mechanics and Analysis 63(4):337-403",
              note="polyconvexity, exponents of an incompressible Ogden energy; as cited in arXiv 2612.12827, text not "
              "read", read="not read"),
    # --- crystal plasticity -------------------------------------------------------------------
    Reference("taylor_quinney_1934", "G. I. Taylor, H. Quinney", 1934,
              "The latent energy remaining in a metal after cold working",
              "Proceedings of the Royal Society of London A 143(849):307-326", doi="10.1098/rspa.1934.0004",
              note="part of the plastic work that becomes heat; memory, not confirmed", read="not read"),
    Reference("taylor_1938", "G. I. Taylor", 1938, "Plastic strain in metals",
              "Journal of the Institute of Metals 62:307-324",
              note="least slip, M = 3.06 for random fcc in tension; memory, not confirmed", read="not read"),
    Reference("bishop_hill_1951", "J. F. W. Bishop, R. Hill", 1951,
              "A theoretical derivation of the plastic properties of a polycrystalline face-centred metal",
              "Philosophical Magazine 42(334):1298-1307", note="largest work principle; memory, not confirmed",
              read="not read"),
    # --- architected materials ----------------------------------------------------------------
    Reference("ladecky_2023", "M. Ladecky, R. J. Leute, A. Falsafi, I. Pultarova, L. Pastewka, T. Junge, J. Zeman",
              2023, "An optimal preconditioned FFT-accelerated finite element solver for homogenization",
              "Applied Mathematics and Computation 446:127835",
              note="uniform material as preconditioner of periodic finite elements; memory, not confirmed",
              read="not read"),
    Reference("yeoh_1993", "O. H. Yeoh", 1993, "Some forms of the strain energy function for rubber",
              "Rubber Chemistry and Technology 66(5):754-771", doi="10.5254/1.3538343",
              note="a cubic polynomial of the first invariant; from memory, not looked up, the text not read",
              read="not read"),
    Reference("schoen_1970", "A. H. Schoen", 1970, "Infinite periodic minimal surfaces without self-intersections",
              "NASA TN D-5541", note="gyroid and other surfaces; memory, not confirmed", read="not read"),
    Reference("gibson_ashby_1997", "L. J. Gibson, M. F. Ashby", 1997, "Cellular Solids: Structure and Properties",
              "Cambridge University Press", "2nd ed.", note="power laws of relative density; memory, not confirmed",
              read="not read"),
    # --- plasticity, damage and interfaces: whom the forms belong to; every equation in use is derived here ---------
    Reference("armstrong_frederick_1966", "P. J. Armstrong, C. O. Frederick", 1966, "A mathematical representation of "
              "the multiaxial Bauschinger effect", "CEGB Report RD/B/N731, Berkeley Nuclear Laboratories",
              note="backstress with a recovery term; from memory, not looked up, the text not read", read="not read"),
    Reference("chaboche_1989", "J.-L. Chaboche", 1989, "Constitutive equations for cyclic plasticity and cyclic "
              "viscoplasticity", "International Journal of Plasticity 5(3):247-302",
              note="several backstresses added up; from memory, not looked up, the text not read", read="not read"),
    Reference("simo_1992", "J. C. Simo", 1992, "Algorithms for static and dynamic multiplicative plasticity that "
              "preserve the classical return mapping schemes of the infinitesimal theory",
              "Computer Methods in Applied Mechanics and Engineering 99(1):61-112",
              note="logarithmic strain and exponential update; from memory, not looked up, the text not read; the "
                   "update is derived in core.finite_plasticity", read="not read"),
    Reference("miehe_2010", "C. Miehe, F. Welschinger, M. Hofacker", 2010, "Thermodynamically consistent phase-field "
              "models of fracture: Variational principles and multi-field FE implementations",
              "International Journal for Numerical Methods in Engineering 83(10):1273-1311",
              note="split of the energy by principal strains, damage that never heals; from memory, not looked up, the "
                   "text not read", read="not read"),
    Reference("wu_2017", "J.-Y. Wu", 2017, "A unified phase-field theory for the mechanics of damage and "
              "quasi-brittle failure", "Journal of the Mechanics and Physics of Solids 103:72-99",
              note="density 2d - d^2 and the degradation that gives a crack a strength and a softening line; from "
              "memory, not looked up, the text not read", read="not read"),
    Reference("alfano_crisfield_2001", "G. Alfano, M. A. Crisfield", 2001, "Finite element interface models for the "
              "delamination analysis of laminated composites: mechanical and computational issues",
              "International Journal for Numerical Methods in Engineering 50(7):1701-1736",
              note="cohesive layers with two straight branches; from memory, not looked up, the text not read",
              read="not read"),
    Reference("doerfler_1996", "W. Dörfler", 1996, "A convergent adaptive algorithm for Poisson's equation",
              "SIAM Journal on Numerical Analysis 33(3):1106-1124", doi="10.1137/0733054",
              note="refine the cells that hold a fixed part of the squared error; from memory, not looked up",
              read="not read"),
    Reference("becker_rannacher_2001", "R. Becker, R. Rannacher", 2001, "An optimal control approach to a posteriori "
              "error estimation in finite element methods", "Acta Numerica 10:1-102", doi="10.1017/S0962492901000010",
              note="a second solution for the wanted number weighs the errors of the cells", read="abstract only"),
    Reference("peric_1996", "D. Perić, C. Hochard, M. Dutko, D. R. J. Owen", 1996, "Transfer operators for evolving "
              "meshes in small strain elasto-placticity",
              "Computer Methods in Applied Mechanics and Engineering 137(3-4):331-344",
              doi="10.1016/S0045-7825(96)01070-5",
              note="that a transfer has to respect equilibrium and the law; the formulas in fem.mesh.transfer are not "
                   "taken from it", read="abstract only"),
)
