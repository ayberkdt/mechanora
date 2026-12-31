"""Bibliography: ."""
from toporlogy.references import Reference

REFERENCES: tuple[Reference, ...] = (
    # --- polyhedral mass properties -----------------------------------------------------------
    Reference("mirtich_1996", "B. Mirtich", 1996, "Fast and accurate computation of polyhedral mass properties",
              "Journal of Graphics Tools 1(2):31-50", doi="10.1080/10867651.1996.10487458",
              note="divergence-theorem reduction of volume integrals to face integrals"),
    Reference("eberly_2002", "D. Eberly", 2002, "Polyhedral Mass Properties (Revisited)",
              "Geometric Tools technical note",
              url="https://www.geometrictools.com/Documentation/PolyhedralMassProperties.pdf",
              note="vectorised subexpressions of the mass-property integrals (section 5 pseudocode)"),
    # --- inside/outside, solid angle ----------------------------------------------------------
    Reference("vanoosterom_strackee_1983", "A. van Oosterom, J. Strackee", 1983, "The solid angle of a plane triangle",
              "IEEE Transactions on Biomedical Engineering BME-30(2):125-126", doi="10.1109/TBME.1983.325207",
              note="closed-form tan(Omega/2) of the solid angle subtended by a triangle"),
    Reference("jacobson_kavan_2013", "A. Jacobson, L. Kavan, O. Sorkine-Hornung", 2013,
              "Robust inside-outside segmentation using generalized winding numbers",
              "ACM Transactions on Graphics 32(4) (Proc. SIGGRAPH 2013)", doi="10.1145/2461912.2461916",
              note="generalized winding number w(p) = sum of solid angles / 4 pi"),
    Reference("hormann_agathos_2001", "K. Hormann, A. Agathos", 2001,
              "The point in polygon problem for arbitrary polygons", "Computational Geometry 20(3):131-144",
              doi="10.1016/S0925-7721(01)00012-8", note="even-odd (crossing) rule"),
    # --- mesh processing, rasterisation, polygon moments --------------------------------------
    Reference("botsch_kobbelt_2010", "M. Botsch, L. Kobbelt, M. Pauly, P. Alliez, B. Lévy", 2010,
              "Polygon Mesh Processing", "A K Peters, Natick MA",
              note="half-edge topology, manifoldness, consistent orientation, mesh repair"),
    Reference("pineda_1988", "J. Pineda", 1988, "A parallel algorithm for polygon rasterization",
              "Computer Graphics (Proc. SIGGRAPH '88) 22(4):17-20",
              note="edge-function inside test for triangle rasterisation"),
    Reference("steger_1996", "C. Steger", 1996, "On the calculation of arbitrary moments of polygons",
              "Technical Report FGBV-96-05, Technische Universität München",
              note="closed-form polygon area moments via Green's theorem"),
    Reference("wadell_1935", "H. Wadell", 1935, "Volume, shape, and roundness of quartz particles",
              "Journal of Geology 43(3):250-280", doi="10.1086/624298", note="sphericity definition"),
    # --- file formats -------------------------------------------------------------------------
    Reference("3dsystems_1989", "3D Systems, Inc.", 1989, "StereoLithography Interface Specification",
              "3D Systems, Inc.",
              note="STL: ASCII 'solid' grammar; binary 80-byte header + uint32 count + 50 bytes per facet"),
    Reference("turk_1994", "G. Turk", 1994, "The PLY polygon file format", "Stanford University",
              note="PLY header grammar, ASCII and binary (little/big-endian) bodies"),
    Reference("autodesk_2011", "Autodesk, Inc.", 2011, "AutoCAD 2012 DXF Reference", "Autodesk, Inc., San Rafael CA",
              note="group-code/value pairs; LINE, LWPOLYLINE, POLYLINE, CIRCLE, ARC, SPLINE entities; "
                   "bulge = tan(theta/4)"),
    Reference("baerentzen_aanaes_2005", "J. A. Baerentzen, H. Aanaes", 2005,
              "Signed distance computation using the angle weighted pseudonormal",
              "IEEE Transactions on Visualization and Computer Graphics 11(3), 243-253", doi="10.1109/TVCG.2005.49",
              note="inside or outside at edges and corners of a triangle surface; from memory, not looked up",
              read="not read"),
    Reference("iso_10303_21", "ISO", 2016, "Industrial automation systems and integration, product data representation "
              "and exchange, part 21: clear text encoding of the exchange structure",
              "International Organization for Standardization, ISO 10303-21:2016",
              note="layout of a STEP file: header, data, instances of several types, strings with escapes; from memory "
                   "and from files",
              read="not read"),
    Reference("3mf_core_2015", "3MF Consortium", 2015, "3D Manufacturing Format, core specification", "3MF Consortium",
              note="package, unit, objects, components, build items; from memory", read="not read"),
    Reference("iso_286_1", "ISO", 2010, "Geometrical product specifications, ISO code system for tolerances on linear "
              "sizes, part 1: basis of tolerances, deviations and fits",
              "International Organization for Standardization, ISO 286-1:2010",
              note="widths of the grades IT5 to IT14 up to 250 mm; from memory, held to the formula of the tolerance "
                   "unit", read="not read"),
    Reference("iso_273", "ISO", 1979, "Fasteners, clearance holes for bolts and screws",
              "International Organization for Standardization, ISO 273:1979",
              note="diameters of the fine, medium and coarse series from M3 to M24; from memory", read="not read"),
    # --- surfaces through points --------------------------------------------------------------
    Reference("ghanem_spanos_1991", "R. G. Ghanem, P. D. Spanos", 1991,
              "Stochastic finite elements: a spectral approach",
              "Springer", doi="10.1007/978-1-4612-3094-6",
              note="expansion of a random field in the eigenvectors of its covariance, closed form for an exponential "
                   "one on a line; from memory, the eigenvalues derived again in the test", read="not read"),
    Reference("pottmann_randrup_1998", "H. Pottmann, T. Randrup", 1998, "Rotational and helical surface approximation "
              "for reverse engineering", "Computing 60(4):307-322", doi="10.1007/BF02684378",
              note="the normals of a surface of revolution meet its axis: a linear problem in line coordinates; from "
                   "memory, derived in cad/fitting.py and checked on planted surfaces",
              read="not read"),
    # --- solids by their boundary -------------------------------------------------------------
    Reference("mantyla_1988", "M. Mäntylä", 1988, "An Introduction to Solid Modeling",
              "Computer Science Press, Rockville MD",
              note="the formula of Euler and Poincaré with loops, shells and handles; from memory, checked on parts "
                   "of known genus",
              read="not read"),
    Reference("deboor_1978", "C. de Boor", 1978, "A Practical Guide to Splines", "Springer, New York",
              note="recursion of B-spline basis functions and of their derivatives; from memory, checked against the "
                   "kernel and against differences",
              read="not read"),
    # --- surfaces of designs --------------------------------------------------------------------
    Reference("ju_2002", "T. Ju, F. Losasso, S. Schaefer, J. Warren", 2002, "Dual contouring of Hermite data",
              "ACM Transactions on Graphics 21(3):339-346", doi="10.1145/566654.566586",
              note="one point per cell by least squares of tangent planes; from memory, checked on boxes and balls",
              read="not read"),
    Reference("wenger_2013", "R. Wenger", 2013, "Isosurfaces: geometry, topology, and algorithms",
              "A K Peters/CRC Press",
              note="dual surfaces without edges of four quadrilaterals: an undecided face is decided "
                   "the other way; from memory, checked by counting",
              read="not read"),
    Reference("nielson_hamann_1991", "G. M. Nielson, B. Hamann", 1991, "The asymptotic decider: resolving the "
              "ambiguity in marching cubes", "Proceedings of IEEE Visualization '91, 83-91",
              doi="10.1109/VISUAL.1991.175782",
              note="the value at the saddle of the bilinear field on an undecided face; from memory, both cells beside "
                   "a face decide alike, which the closed surfaces show",
              read="not read"),
    Reference("catmull_clark_1978", "E. Catmull, J. Clark", 1978, "Recursively generated B-spline surfaces on "
              "arbitrary topological meshes", "Computer-Aided Design 10(6):350-355", doi="10.1016/0010-4485(78)90110-0",
              note="limit of a point with n neighbours, (n^2 v + 4 sum e + sum f) / (n (n + 5)); from memory, checked "
                   "against subdivision",
              read="not read"),
    Reference("loop_schaefer_ni_castano_2009", "C. Loop, S. Schaefer, T. Ni, I. Castaño", 2009, "Approximating "
              "subdivision surfaces with Gregory patches for hardware tessellation",
              "ACM Transactions on Graphics 28(5)",
              doi="10.1145/1618452.1618497",
              note="the poles beside a corner from the tangents of the limit surface; from memory, checked against the "
                   "uniform B-spline and by the angle between the tangent planes of a corner",
              read="not read"),
    Reference("loop_schaefer_2008", "C. Loop, S. Schaefer", 2008, "Approximating Catmull-Clark subdivision surfaces "
              "with bicubic patches", "ACM Transactions on Graphics 27(1):8", doi="10.1145/1330511.1330519",
              note="one bicubic patch for each quadrilateral, exact where four meet; from memory, derived again in "
                   "cad/reconstruct.py and checked against the uniform B-spline",
              read="not read"),
    # --- cells ----------------------------------------------------------------------------------
    Reference("bergot_cohen_durufle_2010", "M. Bergot, G. Cohen, M. Duruflé", 2010, "Higher-order finite elements for "
              "hybrid meshes using new nodal pyramidal elements", "Journal of Scientific Computing 42(3):345-381",
              doi="10.1007/s10915-009-9334-9",
              note="the space P_r + sum (xy/(1-z))^(r-k) P_k(x, y) on pyramids; from memory, checked against the "
                   "functions of gmsh and by patches on affine cells",
              read="not read"),
    Reference("loseille_alauzet_2011", "A. Loseille, F. Alauzet", 2011, "Continuous mesh framework part I: well-posed "
              "continuous interpolation error", "SIAM Journal on Numerical Analysis 49(1):38-60",
              doi="10.1137/090754078",
              note="the metric (det|H|)^(-1/(2p+d)) |H| that is best for the interpolation error in L^p; from memory, "
                   "derived again in GP_G7d and checked by the errors",
              read="not read"),
    # --- parts and calculations ---------------------------------------------------------------
    Reference("gendre_2009", "L. Gendre, O. Allix, P. Gosselet, F. Comte", 2009, "Non-intrusive and exact global/local "
              "techniques for structural problems with local plasticity", "Computational Mechanics 44(2):233-245",
              doi="10.1007/s00466-009-0372-9",
              note="a coarse model of the whole and a fine one of a piece that exchange displacements and the forces "
                   "that are left over; from memory, the one step that is used is derived in workflow/details.py",
              read="not read"),
)
