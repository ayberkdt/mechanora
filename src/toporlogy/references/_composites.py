"""Bibliography: ."""
from toporlogy.references import Reference

REFERENCES: tuple[Reference, ...] = (
    # --- laminate theory, micromechanics ----------------------------------------------------
    Reference("reddy_2004", "J. N. Reddy", 2004, "Mechanics of Laminated Composite Plates and Shells: Theory and "
              "Analysis", "CRC Press, Boca Raton", "2nd ed.", note="classical lamination theory (CLT), ABD matrices"),
    Reference("pagano_1970", "N. J. Pagano", 1970, "Exact solutions for rectangular bidirectional composites and "
              "sandwich plates", "J. Composite Materials 4(1):20-34", doi="10.1177/002199837000400102",
              note="three-dimensional solution of simply supported cross-ply plates; record and DOI checked, the paper "
                   "itself not read; values quoted by others are compared in tests/toporlogy/test_laminated_shell.py",
              read="not read"),
    Reference("tsai_pagano_1968", "S. W. Tsai, N. J. Pagano", 1968, "Invariant properties of composite materials",
              "in S. W. Tsai, J. C. Halpin, N. J. Pagano (eds.), Composite Materials Workshop, Technomic, "
              "Stamford CT", note="material invariants U1..U5"),
    Reference("halpin_kardos_1976", "J. C. Halpin, J. L. Kardos", 1976, "The Halpin-Tsai equations: a review",
              "Polymer Engineering & Science 16(5):344-352", doi="10.1002/pen.760160512",
              note="Halpin-Tsai interpolation for E2 and G12"),
    Reference("schapery_1968", "R. A. Schapery", 1968,
              "Thermal expansion coefficients of composite materials based on energy principles",
              "J. Composite Materials 2(3):380-404", doi="10.1177/002199836800200308",
              note="longitudinal and transverse CTE of a UD ply"),
    # --- effective stiffness bounds (per-element orientation tests) -------------------------
    Reference("voigt_1889", "W. Voigt", 1889, "Über die Beziehung zwischen den beiden Elasticitätsconstanten "
              "isotroper Körper", "Annalen der Physik 274(12):573-587", doi="10.1002/andp.18892741206",
              note="uniform-strain (parallel) average; entered from memory, not read; the closed form used in "
                   "tests/toporlogy/test_element_orientation.py is derived there from the exact layered solution",
              read="not read"),
    Reference("reuss_1929", "A. Reuss", 1929, "Berechnung der Fließgrenze von Mischkristallen auf Grund der "
              "Plastizitätsbedingung für Einkristalle", "Z. Angew. Math. Mech. 9(1):49-58",
              doi="10.1002/zamm.19290090104",
              note="uniform-stress (series) average; entered from memory, not read; closed form derived in the test",
              read="not read"),
    # --- failure criteria -------------------------------------------------------------------
    Reference("hill_1948", "R. Hill", 1948, "A theory of the yielding and plastic flow of anisotropic metals",
              "Proc. Royal Society of London A 193(1033):281-297", doi="10.1098/rspa.1948.0045",
              note="anisotropic quadratic yield function underlying Tsai-Hill"),
    Reference("azzi_tsai_1965", "V. D. Azzi, S. W. Tsai", 1965, "Anisotropic strength of composites",
              "Experimental Mechanics 5(9):283-288", doi="10.1007/BF02326292", note="Tsai-Hill criterion"),
    Reference("hoffman_1967", "O. Hoffman", 1967, "The brittle strength of orthotropic materials",
              "J. Composite Materials 1(2):200-206", doi="10.1177/002199836700100210", note="Hoffman criterion"),
    Reference("tsai_wu_1971", "S. W. Tsai, E. M. Wu", 1971, "A general theory of strength for anisotropic materials",
              "J. Composite Materials 5(1):58-80", doi="10.1177/002199837100500106", note="Tsai-Wu tensor criterion"),
    Reference("broutman_sahu_1972", "L. J. Broutman, S. Sahu", 1972,
              "A new theory to predict cumulative fatigue damage in fiberglass reinforced plastics",
              "Composite Materials: Testing and Design (Second Conference), ASTM STP 497, 170-188", read="not read",
              note="strength that falls evenly with the cycles; from memory, not looked up"),
    Reference("hashin_rotem_1973", "Z. Hashin, A. Rotem", 1973,
              "A fatigue failure criterion for fiber reinforced materials",
              "J. Composite Materials 7(4):448-464", doi="10.1177/002199837300700404",
              note="1973 form of the Hashin matrix criteria (not read in this repository)", read="not read"),
    Reference("hashin_1980", "Z. Hashin", 1980, "Failure criteria for unidirectional fiber composites",
              "J. Applied Mechanics 47(2):329-334", doi="10.1115/1.3153664",
              note="plane-stress forms taken from davila_camanho_2003, Table 1 (original not read)", read="not read"),
    Reference("puck_schurmann_2002", "A. Puck, H. Schürmann", 2002,
              "Failure analysis of FRP laminates by means of physically based phenomenological models",
              "Composites Science and Technology 62(12-13):1633-1662", doi="10.1016/S0266-3538(01)00208-1",
              note="Puck action-plane criterion, IFF modes A/B/C (original not read)", read="not read"),
    Reference("puck_kopp_2002", "A. Puck, J. Kopp, M. Knops", 2002,
              "Guidelines for the determination of the parameters in Puck's action plane strength criterion",
              "Composites Science and Technology 62(3):371-378", doi="10.1016/S0266-3538(01)00202-0",
              note="recommended inclination parameters p⊥∥(±) (quoted via gu_chen_2019; original not read)",
              read="not read"),
    Reference("gu_chen_2019", "J. Gu, P. Chen", 2019, "(open-access article on Puck criterion parameters; "
              "title not recorded)", "Materials 12:3292",
              note="Puck parameter recommendations (citing Puck, Kopp & Knops 2002), Eqs. 26 and 28 for p⊥⊥ and R⊥⊥A"),
    Reference("davila_camanho_2003", "C. G. Dávila, P. P. Camanho", 2003,
              "Failure Criteria for FRP Laminates in Plane Stress", "NASA/TM-2003-212663",
              note="LaRC03 criteria #1-#6 and their parameters; Table 1 plane-stress Hashin forms"),
    Reference("davila_camanho_2005", "C. G. Dávila, P. P. Camanho, C. A. Rose", 2005, "Failure criteria for FRP "
              "laminates", "J. Composite Materials 39(4):323-345", doi="10.1177/0021998305046452",
              note="archival journal version of LaRC03 (implementation follows the 2003 NASA TM)"),
    Reference("pinho_davila_2005", "S. T. Pinho, C. G. Dávila, P. P. Camanho, L. Iannucci, P. Robinson", 2005,
              "Failure Models and Criteria for FRP Under In-Plane or Three-Dimensional Stress States Including Shear "
              "Non-Linearity", "NASA/TM-2005-213530",
              note="LaRC04: Secs. 3.1-4.2 and Appendix (Table 6, Eqs. 132-166) read; linear-shear form implemented",
              read="parts read"),
    # --- plates, sandwich -------------------------------------------------------------------
    # --- laminates with a hole ----------------------------------------------------------------
    Reference("whitney_nuismer_1974", "J. M. Whitney, R. J. Nuismer", 1974,
              "Stress fracture criteria for laminated composites containing stress concentrations",
              "Journal of Composite Materials 8:253-265", note="point-stress criterion; memory, not confirmed",
              read="not read"),
    Reference("waddoups_1971", "M. E. Waddoups, J. R. Eisenmann, B. E. Kaminski", 1971,
              "Macroscopic fracture mechanics of advanced composite materials",
              "Journal of Composite Materials 5:446-454", note="inherent flaw at a hole; memory, not confirmed",
              read="not read"),
    Reference("camanho_2007", "P. P. Camanho, P. Maimí, C. G. Dávila", 2007,
              "Prediction of size effects in notched laminates using continuum damage mechanics",
              "Composites Science and Technology 67(13):2715-2727",
              url="https://ntrs.nasa.gov/citations/20070035071",
              note="ply properties and open-hole strengths of IM7/8552; Tables 1, 2, 3, 5, 7, 8 and Section 2.2 of the "
              "manuscript read by an automatic reader", read="parts read"),
    # --- delamination -----------------------------------------------------------------------
    Reference("krueger_2004", "R. Krueger", 2004, "Virtual crack closure technique: history, approach, and "
              "applications", "Applied Mechanics Reviews 57(2):109-143", note="also NASA/CR-2002-211628; record and "
              "abstract seen, text not read; closure formulas of linear and quadratic elements",
              read="abstract only"),
    Reference("turon_2006", "A. Turon, P. P. Camanho, J. Costa, C. G. Davila", 2006, "A damage model for the "
              "simulation of delamination in advanced composites under variable-mode loading",
              "Mechanics of Materials 38(11)",
              note="NTRS 20080014292; record and abstract seen, text not read; damage from the largest value of a "
                   "threshold function of the present separation and mode mix", read="abstract only"),
    Reference("wisnom_2010", "M. R. Wisnom, S. R. Hallett and others", 2010, "Scaling effects in notched composites",
              "Journal of Composite Materials, preprint",
              url="https://research-information.bris.ac.uk/ws/files/22917156/"
              "Wisnom_JCM_2010_Notched_scaling_overview_preprint.pdf",
              note="open-hole strengths of IM7/8552 against size; one row of Table 1 and the description of the tests "
              "read by an automatic reader", read="parts read"),
    Reference("lee_soutis_2008", "J. Lee, C. Soutis", 2008, "Measuring the notched compressive strength of composite "
              "laminates: Specimen size effects", "Composites Science and Technology 68(12):2359-2366",
              note="open-hole compression strengths of IM7/8552, quoted via xu_2020; original not read",
              read="not read"),
    Reference("xu_2020", "X. Xu, A. Paul, X. Sun, M. R. Wisnom", 2020, "An experimental study of scaling effects in "
              "notched quasi-isotropic carbon/epoxy laminates under compressive loads",
              "Composites Part A 137:106029", doi="10.1016/j.compositesa.2020.106029",
              url="https://research-information.bris.ac.uk/ws/portalfiles/portal/241493465/"
              "CNC_Scaling_CompA_Manuscript_AuthorsVersion.pdf",
              note="Tables 1 and 2 and the description of the tests, read by an automatic reader; quotes the strengths "
              "of lee_soutis_2008", read="parts read"),
    Reference("mil_hdbk_17_3f_2002", "U.S. Department of Defense", 2002,
              "MIL-HDBK-17-3F: Composite Materials Handbook, Volume 3 — Polymer Matrix Composites: Materials Usage, "
              "Design, and Analysis", "DoD, Washington DC", note="§5.7.1 orthotropic plate buckling"),
    Reference("allen_1969", "H. G. Allen", 1969, "Analysis and Design of Structural Sandwich Panels",
              "Pergamon Press, Oxford", note="thin-face sandwich approximations (not read in this repository)",
              read="not read"),
    Reference("zenkert_1995", "D. Zenkert", 1995, "An Introduction to Sandwich Construction",
              "Engineering Materials Advisory Services (EMAS)", note="sandwich beam stiffness and stresses"),
    Reference("ley_lin_1999", "R. P. Ley, W. Lin, U. Mbanefo", 1999, "Facesheet Wrinkling in Sandwich Structures",
              "NASA/CR-1999-208994", note="Table 3 and Eqs. 7-8: wrinkling coefficients k1, k2"),
    Reference("sullins_1969", "R. T. Sullins, G. W. Smith, E. E. Spier", 1969, "Manual for structural stability "
              "analysis of sandwich plates and shells", "NASA CR-1457", note="intracellular buckling, wrinkling, shear "
              "crimping; section 2 read by an automatic reader from a scan with garbled equations",
              read="parts read"),
    Reference("hoff_mautner_1945", "N. J. Hoff, S. E. Mautner", 1945, "The buckling of sandwich-type panels",
              "J. Aeronautical Sciences 12(3):285-297",
              note="wrinkling design coefficient 0.5 (quoted via ley_lin_1999; original not read)", read="not read"),
)
