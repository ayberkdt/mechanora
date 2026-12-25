"""Bibliography: FEM dynamics and non-linear analysis.

Only bibliographic details the author was confident of are recorded; DOIs and page ranges that
could not be checked are left out. Works shared with other sub-packages (Bathe 2014, Hughes 2000,
Cook et al. 2002, Golub & Van Loan 2013) live in :mod:`toporlogy.references._core`.
"""
from toporlogy.references import Reference

REFERENCES: tuple[Reference, ...] = (
    # --- structural dynamics ---------------------------------------------------------------------
    Reference("newmark_1959", "N. M. Newmark", 1959, "A method of computation for structural dynamics",
              "Journal of the Engineering Mechanics Division (ASCE) 85(EM3):67-94",
              note="Newmark-beta family; average acceleration beta = 1/4, gamma = 1/2"),
    Reference("hilber_hughes_taylor_1977", "H. M. Hilber, T. J. R. Hughes, R. L. Taylor", 1977,
              "Improved numerical dissipation for time integration algorithms in structural dynamics",
              "Earthquake Engineering and Structural Dynamics 5(3):283-292",
              note="HHT-alpha method, alpha in [-1/3, 0]"),
    Reference("craig_kurdila_2006", "R. R. Craig, A. J. Kurdila", 2006, "Fundamentals of Structural Dynamics",
              "John Wiley & Sons, Hoboken NJ", "2nd ed.",
              note="mode superposition, mode-acceleration method; memory, not confirmed"),
    # --- mass distribution and rotation ----------------------------------------------------------
    Reference("wensing_2018", "P. M. Wensing, S. Kim, J.-J. E. Slotine", 2018,
              "Linear matrix inequalities for physically consistent inertial parameter identification: a statistical "
              "perspective on the mass distribution", "IEEE Robotics and Automation Letters 3(1):60-67",
              doi="10.1109/LRA.2017.2729659", url="https://arxiv.org/abs/1701.04395",
              note="pseudo-inertia matrix; read in arXiv 1701.04395: Definition 7 and Sigma = tr(I)/2 1 - I"),
    Reference("davis_kahan_1970", "C. Davis, W. M. Kahan", 1970, "The rotation of eigenvectors by a perturbation. III",
              "SIAM Journal on Numerical Analysis 7(1):1-46",
              note="bound of the angle between eigenvectors by perturbation over gap; memory, not confirmed; tested"),
    Reference("parlett_1998", "B. N. Parlett", 1998, "The Symmetric Eigenvalue Problem", "SIAM, Philadelphia",
              "Classics in Applied Mathematics 20",
              note="spectrum slicing by inertia, residual bounds of Ritz values; memory, not confirmed; tested"),
    Reference("mathias_1998", "R. Mathias", 1998, "Quadratic residual bounds for the Hermitian eigenvalue problem",
              "SIAM Journal on Matrix Analysis and Applications 19(2):541-550",
              note="error of Ritz values at most residual squared over gap; memory, not confirmed; tested"),
    Reference("tisseur_meerbergen_2001", "F. Tisseur, K. Meerbergen", 2001, "The quadratic eigenvalue problem",
              "SIAM Review 43(2):235-286",
              note="linearisations, spectral properties of gyroscopic and damped systems; memory, not confirmed"),
    Reference("tisseur_2000", "F. Tisseur", 2000, "Backward error and condition of polynomial eigenvalue problems",
              "Linear Algebra and its Applications 309(1-3):339-361",
              note="backward error and condition number of an eigenvalue; memory, not confirmed; tested"),
    Reference("hammarling_munro_tisseur_2013", "S. Hammarling, C. J. Munro, F. Tisseur", 2013,
              "An algorithm for the complete solution of quadratic eigenvalue problems",
              "ACM Transactions on Mathematical Software 39(3):18",
              note="quadeig; read as MIMS EPrint 2011.86: scaling, second companion form, deflation by QR with column "
                   "pivoting"),
    Reference("meijaard_2007", "J. P. Meijaard, J. M. Papadopoulos, A. Ruina, A. L. Schwab", 2007,
              "Linearized dynamics equations for the balance and steer of a bicycle: a benchmark and review",
              "Proceedings of the Royal Society A 463(2084):1955-1982", doi="10.1098/rspa.2007.1857",
              note="matrices and table of eigenvalues read in the author's copy"),
    Reference("landau_lifshitz_1976", "L. D. Landau, E. M. Lifshitz", 1976, "Mechanics",
              "Butterworth-Heinemann, Oxford", "3rd ed.",
              note="section 37: free rotation of an asymmetrical top in Jacobi elliptic functions; memory, not "
                   "confirmed; checked against Euler's equations"),
    Reference("montgomery_1991", "R. Montgomery", 1991,
              "How much does the rigid body rotate? A Berry's phase from the 18th century",
              "American Journal of Physics 59(5):394-398",
              note="turn about the angular momentum after one polhode period, 2ET/H minus a solid angle; memory, not "
                   "confirmed; checked numerically"),
    Reference("eckart_1935", "C. Eckart", 1935, "Some studies concerning rotating axes and polyatomic molecules",
              "Physical Review 47(7):552-558",
              note="axes that turn with a vibrating body, sum of m (Q X) x x = 0; memory, not confirmed; the "
                   "condition is tested"),
    Reference("yoshida_1990", "H. Yoshida", 1990, "Construction of higher order symplectic integrators",
              "Physics Letters A 150(5-7):262-268",
              note="symmetric compositions of orders 4 and 6; coefficients from memory, the orders are measured"),
    Reference("hughes_1986", "P. C. Hughes", 1986, "Spacecraft Attitude Dynamics", "John Wiley & Sons, New York",
              note="gravity gradient torque, libration on a circular orbit, spin with internal losses; memory, not "
                   "confirmed; checked against simulation"),
    # --- random vibration ------------------------------------------------------------------------
    Reference("miles_1954", "J. W. Miles", 1954, "On structural fatigue under random loading",
              "Journal of the Aeronautical Sciences 21(11):753-762",
              note="RMS response of a lightly damped oscillator to white noise; memory, not confirmed"),
    Reference("segalman_2000", "D. J. Segalman, C. W. G. Fulcher, G. M. Reese, R. V. Field", 2000,
              "An efficient method for calculating RMS von Mises stress in a random vibration environment",
              "Journal of Sound and Vibration 230(2):393-410",
              note="RMS von Mises stress from modal stresses; memory, not confirmed; the formula is derived in "
                   "core.random_vibration"),
    Reference("preumont_1994", "A. Preumont, V. Piefort", 1994,
              "Predicting random high-cycle fatigue life with finite elements",
              "Journal of Vibration and Acoustics 116(2):245-248",
              note="equivalent von Mises stress spectrum; memory, not confirmed"),
    Reference("dirlik_1985", "T. Dirlik", 1985, "Application of computers in fatigue analysis",
              "PhD thesis, University of Warwick",
              note="empirical density of rainflow ranges; memory, checked against simulated histories"),
    Reference("chopra_2012", "A. K. Chopra", 2012,
              "Dynamics of Structures: Theory and Applications to Earthquake Engineering",
              "Prentice Hall, Upper Saddle River NJ", "4th ed.",
              note="SDOF closed forms, piecewise-exact recurrence, Rayleigh damping, modal analysis"),
    Reference("clough_penzien_1993", "R. W. Clough, J. Penzien", 1993, "Dynamics of Structures",
              "McGraw-Hill, New York", "2nd ed.", note="harmonic response, hysteretic damping"),
    # --- non-linear statics and path following ---------------------------------------------------
    Reference("crisfield_1981", "M. A. Crisfield", 1981,
              "A fast incremental/iterative solution procedure that handles \"snap-through\"",
              "Computers & Structures 13(1-3):55-62",
              note="cylindrical arc-length constraint and its root-selection rule"),
    Reference("crisfield_1991", "M. A. Crisfield", 1991,
              "Non-linear Finite Element Analysis of Solids and Structures, Vol. 1: Essentials",
              "Wiley, Chichester", note="shallow two-bar truss, total-Lagrangian truss, arc-length methods"),
    Reference("riks_1979", "E. Riks", 1979, "An incremental approach to the solution of snapping and buckling problems",
              "International Journal of Solids and Structures 15(7):529-551", note="arc-length path following"),
    Reference("simo_hughes_1998", "J. C. Simo, T. J. R. Hughes", 1998, "Computational Inelasticity",
              "Springer, New York", note="radial return and consistent algorithmic tangent of J2 plasticity with "
                                         "isotropic hardening; not read in this session (the update and tangent are "
                                         "derived in core.constitutive)"),
    Reference("bazant_cedolin_1991", "Z. P. Bažant, L. Cedolin", 1991,
              "Stability of Structures: Elastic, Inelastic, Fracture and Damage Theories",
              "Oxford University Press, New York", note="von Mises truss snap-through"),
)
