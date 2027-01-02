"""Bibliography: heat transfer, fluid flow and the data behind the engineering materials."""
from toporlogy.references import Reference

REFERENCES: tuple[Reference, ...] = (
    Reference("alexandersen_2022", "J. Alexandersen", 2022,
              "A detailed introduction to density-based topology optimisation of fluid flow problems with "
              "implementation in MATLAB",
              "Structural and Multidisciplinary Optimization (2022), arXiv:2207.13695",
              doi="10.1007/s00158-022-03420-9",
              note="Q1-Q1 SUPG/PSPG weak form, stabilisation parameter, Brinkman interpolation, continuation and the "
                   "published objective values; preprint text and the MATLAB code (BSD-3) read on 2026-12-22",
              read="read"),
    Reference("borrvall_petersson_2003", "T. Borrvall, J. Petersson", 2003,
              "Topology optimization of fluids in Stokes flow",
              "Int. J. Numerical Methods in Fluids 41(1):77-107", doi="10.1002/fld.426",
              note="Brinkman design model and the dissipation functional, as described in alexandersen_2022; record "
                   "only, text not read", read="not read"),
    Reference("gersborg_hansen_2005", "A. Gersborg-Hansen, O. Sigmund, R. B. Haber", 2005,
              "Topology optimization of channel flow problems",
              "Structural and Multidisciplinary Optimization 30(3):181-192", doi="10.1007/s00158-004-0508-7",
              note="Navier-Stokes extension, as cited in alexandersen_2022; record only, text not read",
              read="not read"),
    Reference("franca_frey_1992", "L. P. Franca, S. L. Frey", 1992,
              "Stabilized finite element methods: II. The incompressible Navier-Stokes equations",
              "Computer Methods in Applied Mechanics and Engineering 99(2-3):209-233",
              note="stability parameter with m_k = 1/3 for linear elements, h^2/(24 nu) in the diffusive limit; from "
                   "memory, its effect measured in a plane channel (test NF1c)", read="not read"),
    Reference("kovasznay_1948", "L. I. G. Kovasznay", 1948, "Laminar flow behind a two-dimensional grid",
              "Mathematical Proceedings of the Cambridge Philosophical Society 44(1):58-62",
              note="exact solution of the Navier-Stokes equations used as a convergence test; checked here by "
                   "substitution (test NF3), text not read", read="not read"),
    # --- thermal design ----------------------------------------------------------------------
    Reference("howell_2010", "J. R. Howell, R. Siegel, M. P. Menguc", 2010, "Thermal Radiation Heat Transfer",
              "CRC Press, Boca Raton FL", "5th ed.", note="view factors, grey enclosures; memory, not confirmed",
              read="not read"),
    Reference("yovanovich_2005", "M. M. Yovanovich", 2005,
              "Four decades of research on thermal contact, gap, and joint resistance in microelectronics",
              "IEEE Transactions on Components and Packaging Technologies 28(2):182-206",
              note="plastic contact conductance 1.25 k m/sigma (P/H)^0.95; memory, not confirmed", read="not read"),
    Reference("bar_cohen_rohsenow_1984", "A. Bar-Cohen, W. M. Rohsenow", 1984,
              "Thermally optimum spacing of vertical, natural convection cooled, parallel plates",
              "Journal of Heat Transfer 106(1):116-123", note="memory, not confirmed", read="not read"),
    Reference("carslaw_jaeger_1959", "H. S. Carslaw, J. C. Jaeger", 1959, "Conduction of Heat in Solids",
              "Oxford University Press", "2nd ed.", note="Neumann solution of the melting problem; memory",
              read="not read"),
)
