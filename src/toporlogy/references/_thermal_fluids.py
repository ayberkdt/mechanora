"""Bibliography: heat transfer, fluid flow and the data behind the engineering materials."""
from toporlogy.references import Reference

REFERENCES: tuple[Reference, ...] = (
    Reference("alexandersen_2022", "J. Alexandersen", 2022,
              "A detailed introduction to density-based topology optimisation of fluid flow problems with "
              "implementation in MATLAB",
              "Structural and Multidisciplinary Optimization (2022), arXiv:2207.13695",
              doi="10.1007/s00158-022-03420-9",
              note="Q1-Q1 SUPG/PSPG weak form, stabilisation parameter, Brinkman interpolation, continuation and the "
                   "published objective values; preprint text and the MATLAB code (BSD-3) read on 2026-12-22"),
    Reference("borrvall_petersson_2003", "T. Borrvall, J. Petersson", 2003,
              "Topology optimization of fluids in Stokes flow",
              "Int. J. Numerical Methods in Fluids 41(1):77-107", doi="10.1002/fld.426",
              note="Brinkman design model and the dissipation functional, as described in alexandersen_2022; record "
                   "only, text not read"),
    Reference("gersborg_hansen_2005", "A. Gersborg-Hansen, O. Sigmund, R. B. Haber", 2005,
              "Topology optimization of channel flow problems",
              "Structural and Multidisciplinary Optimization 30(3):181-192", doi="10.1007/s00158-004-0508-7",
              note="Navier-Stokes extension, as cited in alexandersen_2022; record only, text not read"),
    Reference("kovasznay_1948", "L. I. G. Kovasznay", 1948, "Laminar flow behind a two-dimensional grid",
              "Mathematical Proceedings of the Cambridge Philosophical Society 44(1):58-62",
              note="exact solution of the Navier-Stokes equations used as a convergence test; checked here by "
                   "substitution (test NF3), text not read"),
)
