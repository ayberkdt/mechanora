"""What the methods of the library take for granted, once each, under a name.

A claim (:mod:`toporlogy.configuration.claims`) names the assumptions that it rests on, the report of an analysis names
those of its calculation and says which of them it looked at (:mod:`toporlogy.execution.assumed`), the theories in
``science/theories`` name those of a derivation, and YKN gets them as conditions ``A.<name>``. The same assumption has
the same name everywhere, so one question has one answer: *what falls if this does not hold?* ::

    toporlogy assumptions                          # the list
    toporlogy assumptions small_displacements      # what it says, what happens without it, what rests on it
    ykn impact A.small_displacements               # the same through every function, claim and theory

An assumption is not an error of the library and not a fault of a model. It is a statement about the part, the loads or
the material that nobody has shown by using the method. ``basis`` says why it is made:

* ``idealization``: known not to hold exactly;
* ``condition``: the case that the method is for;
* ``truncation``: a small term is left out;
* ``hypothesis``: nobody knows how far it holds;
* ``law``: a law of nature or of a material that was tested elsewhere.

``otherwise`` says what happens when it does not hold, ``shown`` names the tests of this repository that measured it.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType

__all__ = ["ASSUMPTIONS", "BASIS", "CALCULATED", "OF_AN_ANALYSIS", "Assumption", "assumption_text"]

BASIS = ("idealization", "condition", "truncation", "hypothesis", "law")
T = "tests/toporlogy/"


@dataclass(frozen=True)
class Assumption:
    """One assumption (module notes)."""

    id: str
    says: str
    basis: str
    otherwise: str
    shown: tuple[str, ...] = ()


def assumption_text(name: str) -> str:
    """The sentence of an assumption; a text that is no name of the register is its own sentence (the claims of another
    project)."""
    return ASSUMPTIONS[name].says if name in ASSUMPTIONS else name


def _register(*rows: tuple[str, ...], **shown: tuple[str, ...]) -> Mapping[str, Assumption]:
    out: dict[str, Assumption] = {}
    for name, says, basis, otherwise in rows:
        if name in out:
            raise ValueError(f"two assumptions have the name {name!r}")
        if basis not in BASIS:
            raise ValueError(f"{name}: basis {basis!r} is none of {', '.join(BASIS)}")
        out[name] = Assumption(name, says, basis, otherwise, shown.pop(name, ()))
    if shown:
        raise ValueError(f"tests for unknown assumptions: {', '.join(shown)}")
    return MappingProxyType(out)


ASSUMPTIONS: Mapping[str, Assumption] = _register(
    # ---------------------------------------------------------------- how the part moves
    ("small_displacements",
     "The part moves so little that equilibrium can be written for its shape as drawn.", "idealization",
     "A strut that is bent as well moves further, a strip between two walls less far: with a deflection of half its "
     "thickness a clamped strip is 12 % stiffer than the linear solution says, after a way of 1 % of its length."),
    ("meshes_of_the_unloaded_shape",
     "Both meshes are drawn on the unloaded shape of the same part.", "condition",
     "A part whose cells are strongly distorted needs a mesh of its present shape, and laws that start from there."),
    ("first_three_terms",
     "The answer of a part is a series in the size of its loads, and its first three terms tell enough.", "truncation",
     "Close to a buckling load, or with a deflection as large as the thickness, the next terms are as large. The "
     "numbers then say no more than that the linear solution does not hold."),
    ("small_strains",
     "Strains are small against one, so their elastic, plastic, thermal and creep parts add up.", "idealization",
     "The parts multiply instead; the shape of the cells changes the stress. Laws for large strains are needed."),
    ("moderate_rotations",
     "Rotations stay below about ten degrees.", "truncation",
     "The equations of the shell lose terms of the third order in the rotation; the path beyond the first limit drifts "
     "away from the true one."),
    ("large_rotations_small_strains",
     "Rotations may be large, strains are small (material of St. Venant and Kirchhoff).", "idealization",
     "Pressed to 1/sqrt(3) of its length this material has no stiffness left; it is not for rubber or crushed parts."),
    ("rigid_body",
     "The body does not deform.", "idealization",
     "A body that deforms loses energy when it tumbles: rotation about the axis of its smallest moment of inertia, "
     "stable for a rigid body, no longer is."),
    ("small_motion",
     "The motion about the steady state is small.", "truncation",
     "Frequencies depend on the amplitude, and stability in the small does not say how far a disturbance may go."),
    ("quasi_static",
     "The loads grow so slowly that inertia does not matter.", "idealization",
     "A load that comes at once moves a part with one mode twice as far; one that grows during the time t_r exceeds "
     "the static answer by at most 1/(pi f t_r) of it, f being the natural frequency."),
    ("at_rest_on_the_path",
     "The part is at rest at every point of its path.", "idealization",
     "Beyond its largest load a part under a dead load does not follow the path, it jumps."),
    ("linear_vibration",
     "The motion is so small, and the damping such, that the response is proportional to the load.", "idealization",
     "Peaks bend over, frequencies depend on the amplitude, and responses to several loads do not add up."),
    ("small_displacements_in_motion",
     "While it moves the part turns so little that forces and stiffness do not change their directions.",
     "idealization",
     "A part that tumbles, or that is bent far by a blow, is calculated wrong; how far it is carried without turning "
     "does not matter."),
    ("impact_law_of_the_nodes",
     "A node that meets another face keeps the given share of its speed (Newton's law of impact).", "hypothesis",
     "The number belongs to the nodes and not to the part. What a real impact loses in heat, noise and small dents is "
     "not in it."),
    ("layers_that_only_slide",
     "The layers of a laminate stay flat and in contact, each moves as one through its thickness, and only shear acts "
     "between them.", "idealization",
     "Faces that open, peel at an edge or carry bending come loose earlier; how stress comes back beside a crack is "
     "right to some per cent."),
    ("strip_stays_flat",
     "A strip that is pressed together stays flat, and so do its plies.", "condition",
     "A thin strip without a guide buckles, and plies that have come loose buckle: both carry less."),
    ("air_follows_the_surface",
     "The air follows a thin surface at small angles and leaves it at the rear edge only; the wake stays flat and "
     "moves with the stream.", "idealization",
     "At larger angles the flow separates: less lift, and flutter in the stall. Thickness shifts the place of the "
     "lift and with it divergence and flutter."),
    ("no_shock_waves",
     "The stream is slow enough that no shock wave stands on the wing.", "condition",
     "Near the speed of sound the flutter speed dips below what linear theory says."),
    ("modes_without_load",
     "The natural modes of the wing without load carry its motion in the stream.", "truncation",
     "A wing that bends far under its lift has other frequencies and another flutter speed; too few modes miss "
     "motions."),
    ("sound_is_small",
     "The pressure of a sound is small beside the pressure at rest, and what moves in it moves little beside a wave "
     "length.", "truncation",
     "Loud sound makes overtones and steep fronts, and a strong wave tears a liquid: neither is seen."),
    ("fluid_at_rest",
     "The fluid rests before the sound comes, and friction and heat conduction take nothing from it but the loss "
     "factor that is given.", "idealization",
     "A flow carries sound along and can make a wall flutter; in narrow gaps and holes friction takes much of it."),
    ("lining_answers_on_the_spot",
     "A lining answers at every point to the pressure at that point only, with the impedance that is given.",
     "idealization",
     "Sound that runs along inside a thick lining comes out elsewhere; the absorption then depends on the angle."),
    ("ways_of_failing_alone",
     "Each way in which a sandwich fails begins as if the others were not there, and the core under a load feels the "
     "mean pressure of the pad.", "idealization",
     "A core that crushes under a roller bends the face and helps it to wrinkle; the real load is then lower."),
    ("fibres_and_matrix_wear_alone",
     "Under repeated loads the fibres and the matrix of a ply wear each by its own stresses, and the matrix by those "
     "across and along the fibres together.", "hypothesis",
     "Cracks in the matrix can start breaks of fibres and delaminations; a life that such a chain decides is shorter."),
    ("strength_left_law",
     "The strength that is left falls with a power of the used cycles, and what counts of the past is that strength "
     "alone.", "hypothesis",
     "The order of high and low loads is only as right as this law; tests with blocks of loads can tell."),
    ("uncoupled_damping",
     "Damping does not couple the modes: every point of a mode moves in phase with the others or against them.",
     "idealization",
     "Then the shapes of a test have no scale that can be compared with calculated ones; dampers in one place, joints "
     "and close modes couple."),
    ("one_damping_for_all_modes",
     "Every mode has the same damping ratio or loss factor.", "hypothesis",
     "The height of a peak is inversely proportional to the damping of its mode, so an error there goes through in "
     "full."),
    ("supports_move_alike",
     "All supports have the same motion.", "condition",
     "Supports that move differently also strain the part statically; that needs an analysis with several supports."),
    ("constant_rate",
     "The structure turns at a constant rate.", "condition",
     "A changing rate adds the force of its angular acceleration and passes through critical speeds in a short time."),
    ("periodic_loads",
     "The loads repeat with one period, and the response does so, too.", "condition",
     "A response that does not repeat (transient, quasi-periodic, chaotic) is not found."),
    ("gaussian_and_stationary",
     "The random loads are Gaussian and stationary.", "hypothesis",
     "Peaks, crossings and fatigue lives depend on the tails; loads with more peaks than a Gaussian one do more "
     "damage."),
    ("torque_known",
     "No torque acts on the body, or one that is a known function of time and attitude.", "condition",
     "Energy and angular momentum are no longer checks of the calculation."),
    ("elastic_in_the_axes_of_the_body",
     "The body is linear elastic in axes that move with it.", "idealization",
     "Large deformation changes the moments of inertia and the stiffness in ways that are not in the equations."),
    # ---------------------------------------------------------------- loads and supports
    ("dead_loads",
     "Loads keep their size and direction while the part moves.", "idealization",
     "Pressures turn with their faces: a ring in water buckles at 3 E I/R^3 and not at 4."),
    ("pressure_of_its_place",
     "A pressure keeps the value of the place where its face was drawn.", "truncation",
     "Where the pressure changes with the place (a tank that tilts) a part of its change is missing."),
    ("one_load_factor",
     "The load that is looked for grows as a whole, by one factor.", "condition",
     "Loads that grow one after the other can lead to another path and to another limit."),
    ("loaded_once",
     "The part is loaded once and not unloaded.", "condition",
     "What happens in unloading and in the next load depends on rules that are not shown here."),
    ("rigid_supports",
     "Supports do not give way, and what is held is held all over its face.", "idealization",
     "A real fixture gives way: the part moves further, its frequencies are lower, and the stress beside the support "
     "is another one."),
    ("stress_free_start",
     "The part is free of stress before it is loaded.", "idealization",
     "Stresses from casting, welding, printing or rolling add to those of the loads; yielding, buckling and fatigue "
     "begin earlier or later."),
    ("no_new_contact",
     "Faces that do not touch at the start do not touch later, and what is tied stays together.", "condition",
     "A gap that closes carries load, a joint that opens does not; the linear solution knows neither."),
    # ---------------------------------------------------------------- shape
    ("coulomb_friction",
     "Friction has one coefficient, the same at rest and in motion, and does not wear.", "hypothesis",
     "Coefficients scatter by tens of percent with the finish, the grease and the number of cycles; what holds by "
     "friction holds as well as the coefficient is known."),
    ("torque_makes_the_force",
     "The force in a bolt is its torque over the nut factor and the diameter.", "hypothesis",
     "With the same torque the force scatters by a quarter to a third; a joint that must stay closed, or a bolt near "
     "its yield load, needs both ends of that range."),
    ("perfect_shape",
     "The part has exactly the shape of the drawing, and the loads act exactly where the file puts them.",
     "idealization",
     "Thin parts that are a little crooked move further and carry less than the first buckling load."),
    ("straight_before_it_buckles",
     "The part is linear elastic, and moves little, before it buckles.", "idealization",
     "A shallow arch or a thin shell softens on the way; its largest load is below the first factor."),
    ("one_shape_of_imperfection",
     "The imperfection has the shape of one mode, and its size is given.", "hypothesis",
     "Another shape of the same size can be worse; the size is a matter of how the part was made."),
    ("stress_free_deviation",
     "The deviation of the shape was there before any stress.", "idealization",
     "A part that was bent into shape has stresses that this calculation does not know."),
    ("plane_state",
     "The model lies in a plane: nothing changes, or nothing is held, across it.", "idealization",
     "Near a hole or a crack a plate is stretched across its thickness as well; the stress inside lies above that of "
     "plane stress."),
    ("constant_density",
     "Every cell or body has one density.", "condition",
     "The centre of mass and the moments of inertia change with where the mass is."),
    ("closed_flat_surface",
     "The body has a closed surface of flat faces.", "condition",
     "An open surface has no volume; the check of its edges says so."),
    # ---------------------------------------------------------------- material
    ("linear_elastic",
     "The material is linear elastic.", "idealization",
     "Above its yield stress a metal flows: the displacements get larger, and the largest stress smaller, than the "
     "linear solution says."),
    ("isotropic_stiffness",
     "The stiffness is the same in all directions.", "idealization",
     "Rolled, printed, cast and fibrous materials are stiffer in one direction than in another."),
    ("isotropic_hardening",
     "Hardening forgets its direction: the yield surface grows and does not move.", "idealization",
     "After a turn of the load a real metal yields earlier (Bauschinger effect), and the loop of a cycle is too wide."),
    ("textbook_hardening",
     "The rules of hardening have the form that textbooks give.", "law",
     "Another form of the recovery term gives another ratcheting rate."),
    ("constant_temperature",
     "The temperature does not change.", "condition",
     "Yield stress, creep rate and recovery depend on the temperature, and thermal strains are missing."),
    ("hencky_energy",
     "The elastic energy is the quadratic, isotropic function of the logarithmic strain.", "idealization",
     "Good for metals, whose elastic strains are small; for rubber at large strains it is wrong."),
    ("no_plastic_spin",
     "Plastic flow has no spin of its own.", "hypothesis",
     "It matters for materials with a direction only; the law here has none."),
    ("consistent_tangent",
     "The law of the material returns the derivative of its own update.", "condition",
     "Newton's method converges slowly or not at all, and gradients are wrong; a check of the tangent finds it."),
    ("smooth_energy",
     "The energy of the material is smooth.", "condition",
     "At a kink the second derivative says nothing about what happens beside it."),
    ("seven_deformations",
     "Seven families of deformation with one parameter stand for all.", "truncation",
     "Ellipticity can be lost in a deformation that is none of them."),
    ("secondary_creep",
     "Creep is in its second stage: its rate depends on stress and temperature only.", "idealization",
     "The first hours creep faster, and the third stage ends in rupture; neither is in the law."),
    ("density_scales_creep",
     "Density scales the stiffness and the creep rate as the module says.", "hypothesis",
     "The creep of intermediate densities means nothing physical; only designs of solid and void can be compared."),
    ("spectral_split",
     "Only the tensile part of the energy, split by principal strains, drives the damage.", "hypothesis",
     "Under shear and pressure another split gives another crack."),
    ("no_healing",
     "Damage never heals.", "law",
     "Closed cracks that grow together again are not in the model."),
    ("isotropic_or_volume_keeping",
     "The law is isotropic, or keeps its volume while it flows.", "condition",
     "The projection of the change of volume then also changes stresses that have nothing to do with it."),
    ("the_law_is_right",
     "The law is the right one for the material, and the scatter of the tests is the one that was stated.",
     "hypothesis",
     "The parameters still fit, but their error bars are too small and mean little outside the tests."),
    ("independent_scatter",
     "The points of a test scatter independently of each other.", "hypothesis",
     "Neighbouring points that deviate together count as many although they are few: error bars get too small, unless "
     "the length of the correlation is given."),
    ("even_specimens",
     "Stress and strain are the same everywhere in a specimen.", "idealization",
     "After the neck begins, or between plates that hold the ends, the curve is one of the specimen and not of the "
     "material."),
    # ---------------------------------------------------------------- strength and fatigue
    ("free_faces_at_the_corner",
     "The faces at a corner are free, or a plane of symmetry lies beside it.", "condition",
     "Loads or contact on these faces change the order of the singular stress, and with it the mean value."),
    ("one_material_within_the_distance",
     "One material fills the distance over which the stress is averaged.", "condition",
     "A mean over two materials is the strength of neither."),
    ("elastic_cycles",
     "The stresses of the cycles are elastic: fatigue of many cycles.", "condition",
     "Where the notch yields in every cycle the life follows from strains, and is shorter than the stress curve "
     "says."),
    ("miner",
     "Damages add up, and the order of the loads does not count (Miner's rule).", "hypothesis",
     "A few large loads before many small ones, or the other way round, change the life; measured sums of damage at "
     "failure lie well below and above one."),
    ("plane_of_the_material",
     "The normal stress, or twice the shear stress, of a plane of the material counts against a curve from bars in "
     "tension.", "hypothesis",
     "Brittle and ductile metals weigh the two differently; under several loads out of phase the worst plane can be "
     "missed by either."),
    ("programme_repeats",
     "The programme of loads comes again without end.", "condition",
     "A life in programmes means nothing for loads that come once."),
    ("proportional_blocks",
     "In a block of loads all stresses grow together.", "condition",
     "Stresses out of phase turn the principal axes and need a criterion that searches the planes."),
    # ---------------------------------------------------------------- cracks and laminates
    ("small_scale_yielding",
     "The metal yields only in a zone around the tip of the crack that is small against the crack and the material "
     "around it.", "condition",
     "Then K decides whether the crack runs. In a tough or thin part it yields far around the tip first, and a limit "
     "on K says nothing."),
    ("closed_faces_are_free",
     "The faces of the crack do not press on each other.", "condition",
     "A crack under pressure closes; its faces carry the load, and K_I < 0 of a calculation without contact has no "
     "meaning."),
    ("crack_is_long",
     "The crack is long beside the grains of the metal, as those were with which its law was measured.", "condition",
     "Short cracks grow faster than the law says, and also below its threshold."),
    ("law_of_this_sheet",
     "The law of crack growth was measured on this metal, with this thickness, temperature and environment.",
     "condition",
     "Growth differs by a factor of two between tests of one plate, and by more between thicknesses, batches, and dry "
     "and wet air."),
    ("cycles_grow_alone",
     "Every cycle grows the crack as if the ones before it had not been there.", "hypothesis",
     "An overload slows the crack for a while, a compression after it takes that away. Without an entry "
     "`retardation` neither is calculated."),
    ("overload_slows_in_its_zone",
     "An overload slows the crack inside its plastic zone, by the ratio of the zones to a power (Wheeler).",
     "hypothesis",
     "The power belongs to one metal and one kind of programme; compressions after the overload are not in it."),
    ("straight_softening",
     "A crack that opens carries less and less, along a straight line, until it has taken its energy.", "hypothesis",
     "Concrete loses much of its strength at a small opening and the rest slowly; what a small part carries depends on "
     "the first part of that curve."),
    ("one_strength",
     "The strength is the same everywhere in the part.", "condition",
     "Brittle materials break at their weakest flaw: large parts are weaker than small ones, and two parts alike break "
     "at different loads."),
    ("cracked_stays_soft",
     "Material that was cracked is soft under pressure, too.", "idealization",
     "A crack that closes again would carry the pressure; a part whose crack is pressed together on the way is stiffer "
     "than the answer says."),
    ("pure_opening",
     "The crack opens and does not slide.", "condition",
     "With sliding the energy that the crack needs is another one, usually larger."),
    ("plane_strain",
     "Nothing moves across the plane of the model (plane strain).", "idealization",
     "At the free edges of a specimen the state is between plane strain and plane stress."),
    ("crack_in_its_layer",
     "The crack stays in its layer.", "condition",
     "Fibres that bridge it, or a jump into the next layer, change the energy it needs."),
    ("bilinear_law",
     "The interface pulls with a force that grows and falls along two straight lines.", "hypothesis",
     "The energy decides the load of a long crack; the shape of the law matters for short ones and for thick "
     "adhesives."),
    ("one_flat_crack",
     "The laminate fails along one flat crack; plies neither separate nor split.", "idealization",
     "Thick groups of equal plies separate and split first, and carry more or less than this says."),
    ("strength_of_the_same_laminate",
     "The strength without a hole was measured on the same laminate.", "condition",
     "A strength calculated from plies brings its own error."),
    ("energy_by_the_cosine",
     "An inclined ply takes the energy of its fibres times the cosine of its angle.", "hypothesis",
     "This is an argument of the author and not a measurement."),
    ("plies_stay_together",
     "Plies stay together, and are thin.", "idealization",
     "Thick groups of equal plies separate; the prediction is too high or too low then."),
    ("crack_along_the_cells",
     "The crack of the laminate runs along a row of cells.", "truncation",
     "A crack at an angle to the cells is too tough."),
    ("height_of_the_band",
     "The height of the damaged band is a property of the plies, not of the mesh.", "hypothesis",
     "It was estimated from shear lag here; the strength follows it."),
    ("known_distributions",
     "The random numbers have the distributions that they were given.", "condition",
     "A chance of one in a thousand is decided by the tail of a distribution, and a few specimens do not show a tail."),
    ("convex_problem",
     "The objective and the constraints are convex in the design.", "condition",
     "Tangents are no bounds then, and a stationary point is one optimum of many."),
    ("straight_normals",
     "Straight lines across the thickness stay straight.", "idealization",
     "Thick laminates and soft cores bend these lines into zigzags; deflections come out too small."),
    ("equal_plies",
     "The angles come from a finite list, and all plies have one thickness.", "condition",
     "A better stack with other angles is not found."),
    ("lowest_eigenvalue_decides",
     "The requirement is one on the lowest eigenvalue.", "condition",
     "Strength, damage and joints are not looked at."),
    ("rigid_base",
     "The base below the delamination is rigid.", "idealization",
     "A thin base bends as well, and the crack gets less energy or more."),
    ("transversely_isotropic_ply",
     "Across its fibres a ply is the same in all directions.", "idealization",
     "Woven plies and plies with stitches are not."),
    ("linear_shear",
     "A ply is linear in shear.", "idealization",
     "Real plies soften in shear long before they fail; stresses in the others are higher then."),
    # ---------------------------------------------------------------- heat
    ("steady_flow",
     "The flow does not change with time.", "condition",
     "From some speed on a wake swings, and there may be no steady flow, or one that no real flow keeps to."),
    ("steady_heat",
     "The temperatures do not change with time any more.", "condition",
     "While a part heats up or cools down the differences of temperature, and the stresses, can be larger than in the "
     "end."),
    ("constant_heat_properties",
     "Conductivity, heat transfer and expansion do not depend on the temperature.", "idealization",
     "The conductivity of carbon steel falls with the temperature, that of stainless steel grows, and the film of "
     "free air follows the difference of temperature. An analysis file can have a table for the conductivity."),
    ("fixed_share_of_the_work",
     "A fixed part of the plastic work becomes heat.", "law",
     "The part grows with the strain and depends on the metal and on the rate; values from about 0.4 to 1 were "
     "measured. The rise of the temperature follows it in proportion."),
    ("work_warms_nothing",
     "The work of the history does not warm the part.", "idealization",
     "Fast plastic flow keeps its heat: 10 % strain at 500 MPa warms steel by about 13 degrees. history.heating "
     "calculates it."),
    ("grey_diffuse_faces",
     "Faces send and reflect heat evenly in all directions, and their emissivity is one number.", "idealization",
     "Polished metal reflects like a mirror. White paint and glass take in sunlight and send out heat with very "
     "different emissivities, so one number is wrong for one of the two."),
    ("clear_between_faces",
     "What is between faces that see each other lets the heat through and sends none.", "condition",
     "Water vapour, carbon dioxide and soot take part; the walls of a furnace get more heat then."),
    ("joint_conducts_evenly",
     "Heat passes a joint with one conductance everywhere, whatever the pressure.", "idealization",
     "Near a bolt the faces are pressed together and conduct better; where they open, only the gas between them is "
     "left."),
    ("boundaries_from_the_start",
     "Boundaries act from the first moment on and do not change.", "condition",
     "A film that comes later or gets weaker moves the largest difference of temperature."),
    ("constant_heat_capacity_of_mass",
     "The density does not change with the temperature.", "idealization",
     "It changes by three times the thermal expansion, a few percent up to the melting point."),
    ("no_latent_heat",
     "Nothing melts, freezes or boils.", "condition",
     "Latent heat holds the temperature at the place where it is set free."),
    ("constant_poisson",
     "Poisson's ratio does not depend on the temperature.", "idealization",
     "Where a part is held on all sides its thermal stress goes with 1/(1 - 2 nu), and there a change of nu counts."),
    ("grey_is_made_up",
     "A cell that is neither empty nor full has a stiffness made up for the search.", "idealization",
     "The numbers of a design with grey cells are not those of a part that can be made: draw its surface and "
     "calculate that."),
    ("one_stiffness_per_cell",
     "A cell has one stiffness, the mean of the modulus over its points.", "truncation",
     "The error falls with the size of the cells."),
    ("stiffness_of_one_state",
     "One state of temperature gives the stiffness for all load cases.", "condition",
     "A cold and a hot case need an analysis each."),
    ("constant_properties",
     "Stiffness, expansion and strength are the same at all temperatures that occur.", "idealization",
     "Metals lose stiffness and strength when they get hot. An analysis file can have tables by temperature."),
    # ---------------------------------------------------------------- waves and frequencies
    ("no_losses",
     "Waves lose no energy.", "idealization",
     "With damping the edges of a gap are no longer sharp, and waves inside it decay faster."),
    ("discrete_cell",
     "The statement is about the cell with its mesh.", "condition",
     "The continuous cell has lower frequencies; two-sided bounds are a claim of their own."),
    ("constant_in_every_pixel",
     "The material is constant in every pixel or voxel, or there is a hole.", "condition",
     "A curved boundary is another cell."),
    ("extrema_seen_by_the_grid",
     "The extrema of the bands are those that the grid of 8 x 8 phases leads to.", "hypothesis",
     "An extremum between the points can be missed; the certificate for the whole zone is a claim of its own."),
    ("whole_sides_of_pixels",
     "Supports and loads cover whole sides of pixels.", "condition",
     "A load on part of a side is spread over all of it."),
    ("modes_counted",
     "All modes below a limit are known, and were counted.", "condition",
     "A mode that is missed can hide a peak; the count finds that."),
    ("peak_exists",
     "The peak that is followed stays a peak.", "condition",
     "Two peaks that merge, or one that leaves the band, have no derivative there."),
    # ---------------------------------------------------------------- numbers
    ("nearly_regular_cells",
     "The cells have straight edges and corners moved by at most a fifth of their size.", "condition",
     "Flat and folded cells lose accuracy; the check of the mesh names them."),
    ("slightly_curved_cells",
     "The cells are straight or slightly curved.", "condition",
     "Strongly curved cells can lose an order of convergence."),
    ("not_the_plain_triangles",
     "The cells are none of T3, T4, T6 and T10; an analysis file takes T7 and T11 in the place of the last two.",
     "condition",
     "These cells cannot keep their volume at so many points and are far too stiff."),
    ("exact_boundary",
     "The mesh has the exact boundary, or curved cells on it.", "condition",
     "The missing sliver of a curved edge is an error that the estimate does not see."),
    ("symmetric_positive",
     "The stiffness is symmetric and positive definite after the supports are taken out, the mass at least "
     "semidefinite.", "condition",
     "Pressures that come from no energy, friction and negative stiffness need other methods."),
    ("pattern_of_a_mesh",
     "The matrix has the pattern of a mesh.", "condition",
     "The order of elimination is then no longer a good one; the answer stays right."),
    ("pivots_inside_a_block",
     "Exchanges of rows inside a block are enough.", "condition",
     "Otherwise another program for the factors takes over."),
    ("shift_beside_the_spectrum",
     "The shift of the count is no eigenvalue.", "condition",
     "The count is undecided there; the shift moves."),
    ("whole_clusters",
     "Eigenvalues that lie together are taken together.", "condition",
     "One of two equal eigenvalues has no derivative; their sum has."),
    ("away_from_switches",
     "No point of the path lies at a switch between two branches of the law; the points next to one are counted.",
     "condition",
     "At a switch there is no derivative, only one on each side."),
    ("jump_large_enough",
     "A jump carries at least a quarter of the change of strain of the points that soften.", "condition",
     "Smaller jumps are not reported as events."),
    ("consistent_mass",
     "The mass matrix is the consistent one.", "condition",
     "A lumped mass changes the moments of inertia of the cells."),
    ("constant_step",
     "The time step is constant where an order is stated.", "condition",
     "The order was not measured with steps that change."),
    ("corners_of_60_degrees",
     "The corners of the drawing have 60 degrees or more; sharper ones keep their own angle.", "condition",
     "Cells in a sharper corner have an angle as small as that corner."),
    ("walls_of_one_cell",
     "Walls are at least one cell thick.", "condition",
     "Thinner walls get holes or disappear."),
    ("sound_geometry",
     "The geometry of the CAD file is sound.", "condition",
     "Gaps, overlaps and faces that cross each other give no mesh or a wrong one."),
    ("kernel_of_gmsh",
     "gmsh with its OpenCASCADE kernel is installed.", "condition",
     "Without it a CAD file is refused."),
    ("statements_at_second_hand",
     "The benchmarks are stated as other programs publish them; the document of NAFEMS was not available.",
     "condition",
     "A mistake in all of these copies would not be noticed."),
    ("kernel_of_opencascade",
     "OpenCASCADE's kernel is installed, and its surfaces are those of the file within its tolerance.", "condition",
     "Without it no exact geometry is read; the rest of the library works."),
    ("faces_known_by_form_and_place",
     "A face is known by its form, its place, its size and its neighbours.", "hypothesis",
     "Two faces that fit equally well are refused, and somebody has to name one."),
    ("thin_walls_and_long_bars",
     "Walls that are thin carry as shells do, and pieces that are long as beams do.", "idealization",
     "The range that comes with the answer grows; a solid answers without this assumption."),
    ("faces_stay_the_same",
     "The faces of the drawing stay the same while a dimension changes.", "condition",
     "Where a face comes or goes there is no derivative, and the error names the dimension."),
    ("code_seen_by_its_text",
     "A step depends on its inputs and on the code that it imports, and on nothing else.", "condition",
     "A step that reads the clock, the environment or a file by itself can be called true when it is not."),
    small_displacements=(T + "test_assumptions.py::test_as3_what_it_says_beforehand",
                         T + "test_assumptions.py::test_as7_small_displacements_are_calculated"),
    first_three_terms=(T + "test_assumptions.py::test_as3_what_it_says_beforehand",),
    quasi_static=(T + "test_assumptions.py::test_as10_a_load_that_comes_slowly",),
    dead_loads=(T + "test_assumptions.py::test_as5_a_ring_in_water",),
    small_scale_yielding=(T + "test_crack_front.py::test_cf8_units_and_refusals",),
    closed_faces_are_free=(T + "test_crack_front.py::test_cf7_a_buried_flaw_from_a_file",),
    overload_slows_in_its_zone=(T + "test_crack_growth.py::test_cg13_overloads_do_not_pass_a_limit",),
    cracked_stays_soft=(T + "test_breaking.py::test_br8_a_support_that_breaks_out",),
)

OF_AN_ANALYSIS = ("small_displacements", "linear_elastic", "dead_loads", "quasi_static", "linear_vibration",
                  "small_displacements_in_motion", "impact_law_of_the_nodes",
                  "uncoupled_damping", "one_damping_for_all_modes", "supports_move_alike", "coulomb_friction",
                  "torque_makes_the_force", "rigid_supports",
                  "stress_free_start", "no_new_contact", "plane_state", "perfect_shape", "straight_before_it_buckles",
                  "isotropic_stiffness", "constant_properties", "free_faces_at_the_corner",
                  "one_material_within_the_distance", "isotropic_hardening", "small_strains", "steady_heat",
                  "boundaries_from_the_start", "no_latent_heat", "constant_heat_properties", "fixed_share_of_the_work",
                  "work_warms_nothing", "grey_diffuse_faces",
                  "clear_between_faces", "joint_conducts_evenly", "elastic_cycles", "miner",
                  "plane_of_the_material", "programme_repeats", "small_scale_yielding", "closed_faces_are_free",
                  "crack_is_long", "law_of_this_sheet", "cycles_grow_alone", "overload_slows_in_its_zone",
                  "straight_softening", "one_strength", "cracked_stays_soft")
"""Those that an analysis file can bring with it; its section ``assumptions`` may give a reason for each."""

CALCULATED = ("small_displacements", "linear_elastic", "dead_loads", "small_strains", "elastic_cycles",
              "straight_before_it_buckles", "small_scale_yielding", "closed_faces_are_free", "uncoupled_damping",
              "small_displacements_in_motion", "work_warms_nothing")
"""Those of them that the program looks at itself, as far as the file gives what it needs."""
