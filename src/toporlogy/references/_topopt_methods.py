"""Bibliography: methods added on 21 Nov 2026 (stress, buckling, GCMMA, SiMPL, PDE filter, aggregation, benchmarking).

Status of every entry (docs/literatur_2026-11-21.md): the network policy of the session that added them blocked
publisher and arXiv pages, so NO full text was read. "record" in a note means that title, authors, venue and DOI /
arXiv number were confirmed from search results of the publisher, arXiv or an institutional repository; "memory" means
the entry was written from memory and not confirmed. Formulas in the code that cite these entries say where they
come from (first principles, public reference code, or memory).
"""
from toporlogy.references import Reference

REFERENCES: tuple[Reference, ...] = (
    # --- aggregation ------------------------------------------------------------------------
    Reference("kreisselmeier_steinhauser_1979", "G. Kreisselmeier, R. Steinhauser", 1979,
              "Systematic control design by optimizing a vector performance index",
              "IFAC Proceedings Volumes 12(7):113-117", note="KS function; memory, not confirmed", read="not read"),
    Reference("kennedy_hicken_2015", "G. J. Kennedy, J. E. Hicken", 2015, "Improved constraint-aggregation methods",
              "Computer Methods in Applied Mechanics and Engineering 289:332-354", doi="10.1016/j.cma.2015.02.017",
              note="induced aggregates; record (venue, pages, DOI), title from memory", read="not read"),
    Reference("le_2010", "C. Le, J. Norato, T. Bruns, C. Ha, D. Tortorelli", 2010,
              "Stress-based topology optimization for continua",
              "Structural and Multidisciplinary Optimization 41(4):605-620", doi="10.1007/s00158-009-0440-y",
              note="qp relaxed stress, regional P-norm, adaptive constraint scaling, geometry of the L-bracket; record "
                   "seen, paper not read here", read="not read"),
    # --- stress -----------------------------------------------------------------------------
    Reference("bruggi_2008", "M. Bruggi", 2008,
              "On an alternative approach to stress constraints relaxation in topology optimization",
              "Structural and Multidisciplinary Optimization 36(2):125-141",
              note="qp relaxation; memory, not confirmed", read="not read"),
    Reference("senhora_2020", "F. V. Senhora, O. Giraldo-Londoño, I. F. M. Menezes, G. H. Paulino", 2020,
              "Topology optimization with local stress constraints: a stress aggregation-free approach",
              "Structural and Multidisciplinary Optimization 62(4):1639-1668", doi="10.1007/s00158-020-02573-9",
              note="augmented Lagrangian for local stress constraints; record", read="not read"),
    Reference("giraldo_londono_paulino_2021", "O. Giraldo-Londoño, G. H. Paulino", 2021,
              "PolyStress: a Matlab implementation for local stress-constrained topology optimization using the "
              "augmented Lagrangian method", "Structural and Multidisciplinary Optimization 63(4)",
              doi="10.1007/s00158-020-02760-8",
              note="polynomial vanishing constraint m_E Λ (Λ² + 1); record, form seen through a citing paper",
              read="not read"),
    Reference("da_silva_2021", "G. A. da Silva, N. Aage, A. T. Beck, O. Sigmund", 2021,
              "Local versus global stress constraint strategies in topology optimization: a comparative study",
              "Int. J. Numerical Methods in Engineering 122(21):6003-6036", doi="10.1002/nme.6781",
              note="comparison of aggregated and augmented-Lagrangian strategies; record", read="not read"),
    Reference("da_silva_2019", "G. A. da Silva, A. T. Beck, O. Sigmund", 2019,
              "Stress-constrained topology optimization considering uniform manufacturing uncertainties",
              "Computer Methods in Applied Mechanics and Engineering 344:512-537", doi="10.1016/j.cma.2018.10.020",
              note="stress of eroded, intermediate and dilated designs; Crossref record checked 2026-12-02, text "
                   "not read", read="not read"),
    Reference("bertsekas_1999", "D. P. Bertsekas", 1999, "Nonlinear Programming", "Athena Scientific", edition="2nd",
              note="augmented Lagrangian for inequality constraints; memory", read="not read"),
    # --- material interpolation bounds --------------------------------------------------------
    Reference("hashin_shtrikman_1963", "Z. Hashin, S. Shtrikman", 1963,
              "A variational approach to the theory of the elastic behaviour of multiphase materials",
              "Journal of the Mechanics and Physics of Solids 11(2):127-140",
              note="bounds on effective bulk and shear moduli; bibliographic details from memory, not checked; text "
                   "not read (the bounds used are checked against exact solutions in test_material.py)",
              read="not read"),
    Reference("bendsoe_sigmund_1999", "M. P. Bendsøe, O. Sigmund", 1999,
              "Material interpolation schemes in topology optimization", "Archive of Applied Mechanics 69:635-654",
              note="SIMP admissibility p >= p*(nu) w.r.t. the HS bounds; bibliographic details from memory, not "
                   "checked; text not read", read="not read"),
    # --- buckling ---------------------------------------------------------------------------
    Reference("ferrari_sigmund_2019", "F. Ferrari, O. Sigmund", 2019,
              "Revisiting topology optimization with buckling constraints",
              "Structural and Multidisciplinary Optimization 59(5):1401-1415", doi="10.1007/s00158-019-02253-3",
              note="consistent buckling sensitivities (adjoint term), aggregation; record", read="not read"),
    Reference("ferrari_sigmund_guest_2021", "F. Ferrari, O. Sigmund, J. K. Guest", 2021,
              "Topology optimization with linearized buckling criteria in 250 lines of Matlab",
              "Structural and Multidisciplinary Optimization 63(6):3045-3066", doi="10.1007/s00158-021-02854-x",
              note="topBuck250: separate stress-stiffness interpolation, KS of μ = 1/λ; record", read="not read"),
    # --- optimizers -------------------------------------------------------------------------
    Reference("svanberg_2002", "K. Svanberg", 2002,
              "A class of globally convergent optimization methods based on conservative convex separable "
              "approximations", "SIAM Journal on Optimization 12(2):555-573",
              note="GCMMA / CCSA; memory, not confirmed", read="not read"),
    Reference("svanberg_2007", "K. Svanberg", 2007, "MMA and GCMMA - two methods for nonlinear optimization",
              "KTH Royal Institute of Technology, technical note", url="https://people.kth.se/~krille/mmagcmma.pdf",
              note="GCMMA approximations and inner iterations; record of the URL, text not read", read="not read"),
    Reference("kim_2025", "D. Kim, B. S. Lazarov, T. M. Surowiec, B. Keith", 2025,
              "A simple introduction to the SiMPL method for density-based topology optimization",
              "Structural and Multidisciplinary Optimization; arXiv:2411.19421", url="https://arxiv.org/abs/2411.19421",
              note="sigmoidal mirror descent with a projected latent variable; record of the arXiv entry",
              read="not read"),
    Reference("keith_2025", "B. Keith, D. Kim, B. S. Lazarov, T. M. Surowiec", 2025,
              "Analysis of the SiMPL method for density-based topology optimization",
              "SIAM Journal on Optimization; arXiv:2409.19341", url="https://arxiv.org/abs/2409.19341",
              note="convergence analysis, Armijo and Bregman backtracking; record of the arXiv entry",
              read="not read"),
    # --- multi-material ---------------------------------------------------------------------
    Reference("gangl_2026", "P. Gangl, B. Keith, D. Kim, B. S. Lazarov, T. M. Surowiec", 2026,
              "The SiMPL method for density-based multi-material topology optimization", "arXiv:2605.11994",
              url="https://arxiv.org/abs/2605.11994",
              note="recursive multi-phase SIMP E^(j) = E^(j-1)[1 - (eta_j/S_j)^p] + E_j (eta_j/S_j)^p (Sec. 6.1); "
                   "HTML v2 read by a sub-agent on 25 Nov 2026 (docs/olcumler/cok_malzeme.md)", read="parts read"),
    # --- filters ----------------------------------------------------------------------------
    Reference("lazarov_sigmund_2011", "B. S. Lazarov, O. Sigmund", 2011,
              "Filters in topology optimization based on Helmholtz-type differential equations",
              "Int. J. Numerical Methods in Engineering 86(6):765-781", doi="10.1002/nme.3072",
              note="PDE filter −r²Δx̃ + x̃ = x; record (DOI from a reference list); r = R/(2√3) from memory",
              read="not read"),
    # --- fail-safe design -------------------------------------------------------------------
    Reference("jansen_2014", "M. Jansen, G. Lombaert, M. Schevenels, O. Sigmund", 2014,
              "Topology optimization of fail-safe structures using a simplified local damage model",
              "Structural and Multidisciplinary Optimization 49(4):657-666", doi="10.1007/s00158-013-1001-y",
              note="a patch of material removed at every position, worst compliance minimised; record and abstract",
              read="abstract only"),
    Reference("zhou_fleury_2016", "M. Zhou, R. Fleury", 2016, "Fail-safe topology optimization",
              "Structural and Multidisciplinary Optimization 54(5):1225-1243", doi="10.1007/s00158-016-1507-1",
              note="damage zones without overlap, far fewer cases; record and abstract", read="abstract only"),
    # --- forced vibration -------------------------------------------------------------------
    Reference("ma_1993", "Z.-D. Ma, N. Kikuchi, I. Hagiwara", 1993,
              "Structural topology and shape optimization for a frequency response problem",
              "Computational Mechanics 13:157-174", note="dynamic compliance objective; memory, not confirmed",
              read="not read"),
    Reference("olhoff_du_2016", "N. Olhoff, J. Du", 2016,
              "Generalized incremental frequency method for topological design of continuum structures for minimum "
              "dynamic compliance subject to forced vibration at a prescribed low or high value of the excitation "
              "frequency", "Structural and Multidisciplinary Optimization 54:1113-1141",
              note="statically weak designs above the first resonance; memory, not confirmed", read="not read"),
    Reference("silva_2019", "O. M. Silva, M. M. Neves, A. Lenzi", 2019,
              "A critical analysis of using the dynamic compliance as objective function in topology optimization of "
              "one-material structures considering steady-state forced vibration problems",
              "Journal of Sound and Vibration 444:1-20",
              note="limits of the dynamic compliance; memory, not confirmed", read="not read"),
    # --- layout optimisation ----------------------------------------------------------------
    Reference("michell_1904", "A. G. M. Michell", 1904, "The limits of economy of material in frame-structures",
              "Philosophical Magazine 8(47):589-597", note="least-volume frames; memory, not confirmed",
              read="not read"),
    Reference("dorn_1964", "W. S. Dorn, R. E. Gomory, H. J. Greenberg", 1964, "Automatic design of optimal structures",
              "Journal de Mecanique 3(1):25-52", note="ground structure as a linear program; memory, not confirmed",
              read="not read"),
    Reference("gilbert_tyas_2003", "M. Gilbert, A. Tyas", 2003,
              "Layout optimization of large-scale pin-jointed frames", "Engineering Computations 20(8):1044-1064",
              note="member adding; memory, not confirmed", read="not read"),
    # --- practice ---------------------------------------------------------------------------
    Reference("sigmund_2022", "O. Sigmund", 2022, "On benchmarking and good scientific practise in topology "
              "optimization", "Structural and Multidisciplinary Optimization 65:315",
              doi="10.1007/s00158-022-03427-2", note="compare thresholded (0/1) designs at equal resolution; record",
              read="not read"),
)
