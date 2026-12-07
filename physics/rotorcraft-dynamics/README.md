# The dynamics of a rotorcraft

Consider choosing the material thickness along a rotor blade. Reducing
its mass also changes its resistance to deformation and its capacity
to carry load. We need its motion and the stresses it experiences
whilst in motion before we can choose thicknesses of least mass under
a stress bound. The program computes these quantities, their rates of
change with the strip thicknesses, and a design for one scenario or
for three together.

We use the rotor of the TACS case of `komahanb/rotorcraft-optimization`
(dissertation, section 5.4). With rigid blades it has 26 bodies and
35 joints: TACS's 34 and the rotating scissors, which turns the upper
swashplate with the hub. The hub turns at 109.12 rad/s by default, and
three push rods drive the swashplates. The bodies begin at the velocities the
drivers require. At setup we choose the model of each of the four
blades: a rigid body with the plate's mass and inertia, or a beam, a
plate or a solid fixed at its root to its cap, in any combination.
Each flexible blade is discretized by its own method, the finite
element or the isogeometric, and of its own degree.

A flexible blade's motion varies with time and with the place in the
blade, so each flexible blade lies on a manifold of its own: the time
of the revolutions x its region, the span of a beam, the span x the
chord of a plate, or the span x the chord x the thickness of a solid,
with design coordinates added for the strip thicknesses. The time of
the revolutions alone bears the table's bodies, the rigid blades and
the joints. `rigid_link` joins each rigid blade to its cap through
`cap_blade_<deg>`, as in the all-rigid rotor. A flexible blade reads
its cap by the pullbacks of the cap's coordinates, velocities and
accelerations, unknowns of time alone on the blade's manifold, and
adds its reactions in the rows of its cap's motion. Each manifold is
discretized on its own points along the same instants, and the
statement solved is the join of the discretizations, in which each
pullback is the cap's own unknown. The reported `mass` integrates each
flexible blade's mass over its region and the revolutions, on its own
manifold, in kg s, and sums the blades'; a rigid blade's constant mass
is not counted.

| program | what it does |
|---|---|
| `rotorcraft_dynamics` | the rotor; its setup declared entry by entry (`telemetry_link`) and read from `name=value` arguments or a file of such lines |
| `triple_pendulum` | the triple pendulum of the dissertation, section 5.1 |
| `triple_pendulum_sensitivity` | the pendulum's dJ/ds by the adjoint and by the expansion |
| `blade_on_hub` | one blade on a driven hub, as a beam or as a rigid plate |

`rotor_bodies.txt` is the table of the rigid bodies, read by
`rotorcraft_dynamics`; the header of each program states what it
computes and what it was measured to give.

## Building and running

From this directory,

    make                              # the library, if its sources changed, and the four programs
    ./rotorcraft_dynamics setup.txt   # or name=value arguments; --describe writes the entries
    ./triple_pendulum 201             # the instant count (default 201)
    ./triple_pendulum_sensitivity 1 1 1   # the two design values and the order of the expansion
    ./blade_on_hub beam 36 5 70e9     # beam [steps] [span points] [E], or: rigid [steps]

`./run.sh` builds the library from the repository's root and runs the
four programs with their defaults. On several images, build with
`make COARRAY=lib` and run with `mpiexec.mpich -np 2 ./rotorcraft_dynamics`.
The rotor's march
gives the same digits on 1 and 2 images, the pendulum's on 1, 2 and 4.

To run a setup of your own, copy `rotor_bodies.txt` into a directory
and run the program there with a setup file or `name=value`
arguments: each run writes its drawing and its records into the
directory it runs in.

Each program prints on image 1 the convergence of every solve, as
`van_der_pol` does: for each block of the march its Newton steps - the
residual, the step and its factor, the jacobian, the linear solve -
and where there is an adjoint, its blocks in reverse; to optimize,
each design iteration's objective, conditions and stationarity. The
rotor names each scenario before its march, and the scenarios before
the design's iteration, whose every iterate marches them in turn; the
results follow the iterations. The title names the models in azimuth
order when they differ, for example `rigid, beam, beam, beam blades`.
The motion report gives the rigid bodies' energy, the hub's angle and,
with flexible blades, the tip of the first flexible blade with its
azimuth printed: u, v, w and phi at a beam's tip, or u, v and w at the
corner of a plate's or a solid's tip, at the leading edge and the
lower face.

## The setup

The program declares each entry of its setup once, with its group on
the page, its kind, its default, its bounds or choices and its meaning
(`telemetry/telemetry_link.f90`). `--describe` writes the entries as
one JSON object; the page draws its panel from them, and the service
checks the page's values against them. A run reads `name=value`
arguments, or a file of such lines, each value checked against its
entry; an entry no argument names takes its default.

    ./rotorcraft_dynamics --describe
    ./rotorcraft_dynamics blade_0=beam blade_90=beam blade_180=beam blade_270=beam 'intervals=bdf 2 1 144' span_points=5
    ./rotorcraft_dynamics setup.txt

where `setup.txt` states the same setup, an entry a line,

    blade_0 = beam
    blade_90 = beam
    blade_180 = beam
    blade_270 = beam
    steps = 144
    span_points = 5

| group | name | meaning | default |
|---|---|---|---|
| blades | `blade_0`, `blade_90`, `blade_180`, `blade_270` | the model of the blade at each azimuth, `rigid`, `beam`, `plate` or `solid`, in any combination | `rigid` |
| blades | `method_<deg>` | the mesh of a flexible blade, `finite_element` or `isogeometric` | `finite_element` |
| blades | `degree_<deg>` | of its shape functions; 0, 3 for a beam and a plate and 2 for a solid | 0 |
| blades | `span_points` | of a flexible blade along its span; by `isogeometric`, `span_points - 1` spans | 9 |
| blades | `chord_cells` | of a plate's or a solid's chord | 2 |
| blades | `thickness_cells` | of a solid's thickness | 1 |
| blades | `thickness` | a list of thicknesses, each above zero: the first for a rigid blade and a solid; the k-th begins strip k of every beam and plate, a strip beyond the list at 2 cm | 2 cm |
| blades | `root`, `tip` | the radii of the blades' root, where each flexible blade is clamped to its cap, and of their tip, in m; `root = 0` clamps each blade at the shaft, as the rotating beams of the benchmarks | 0.44, 2.0 (HART-II) |
| scenarios | `speed` | the hub's rate of turning, in rad/s; the bodies the table turns with the shaft start at it | 109.12 |
| scenarios | `rod_rate` | the rate of the push rods' sine over the hub's | 0.25 |
| scenarios | `collective`, `longitudinal`, `lateral`, `custom` | `yes` marches the scenario, each on manifolds of its own, in this order; the first states the mass to optimize; one at least | `yes`, `no`, `no`, `no` |
| scenarios | `rod_amplitude` | with `custom`, the push rods' three amplitudes at 90, 180 and 270 degrees, in m | 0.05 each |
| scenarios | `gravity` | the acceleration of gravity along -z, in m/s^2; 0 for the turning blades alone | 9.81 |
| march | `intervals` | the intervals of the march in turn, a row each, as many as the march has: its scheme (`bdf`, `adams` or `dirk`), the scheme's order (bdf and adams 1 to 6, dirk 2 to 4), its revolutions of the hub and its steps a revolution, each after the one before it; on a command line `intervals=bdf 2 1 12, dirk 3 1 24` | `bdf 2 1 360` |
| march | `start` | the instants near t = 0 whose history is shorter than their scheme reads: `dirk`, a DIRK of the scheme's order, at least two, so that the first rates hold the scheme's order; `lower_orders`, the scheme at the order the history admits, bdf(1) then bdf(2) for bdf(2) | `dirk` |
| march | `blocks` | `steps`, each step a block solved alone; `revolutions`, each revolution a block, its instants divided among the images where there are several and the blades are rigid | `steps` |
| march | `kick` | the rate given the flexible blades at the first instant, in m/s: `kick (x/L)^2` along each axis of a blade and `(kick/c)(x/L)^2` in rad/s of a beam's twist, x from the root, L the span and c the root's chord; 0, each blade starts at rest at its equilibrium in the turning cap; above 0 the blades vibrate freely about it and the run writes `rotorcraft_free_vibration.jsonl` | 0 |
| material | `density`, `modulus`, `poisson` | of the blades, in kg/m^3 and Pa; a rigid blade's mass reads the density | 2500, 70e9, 0.3 |
| solver | `newton_tolerance`, `newton_chord`, `newton_order` | Newton's tolerance on each block, its chord method, and the order of its corrections (1, Newton's method; 2, Chebyshev's), above one refused with the chord method | 1e-13, `yes`, 1 |
| solver | `continued`, `equilibrated`, `singular_tolerance`, `block_triangular` | with blocks of steps: a block started from the history's Taylor extrapolation; the dense LU's rows and columns scaled (`flexible`, where a blade is flexible, `yes` or `no`), its least pivot and its block triangular form | `yes`, `flexible`, spacing(1.0), `no` |
| solver | `newton_explicit`, `gmres_restart`, `gmres_tolerance` | with blocks of revolutions: the jacobian stored as a matrix, and GMRES's restart and tolerance | `yes`, 60, 1e-10 |
| functions | `yield` | the yield stress, in Pa | 350e6 |
| functions | `ks_bound` | the bound of the von Mises ratio: the failure index, the ratio's square over its square, has its smooth maximum at most one | 0.25 |
| functions | `ks_weight` | the weight of the smooth maximum of the failure index | 100 |
| design | `strips` | of each beam's and plate's span, the thickness of each a design coordinate; 1, the uniform blade | 1 |
| design | `each_blade` | with strips: `no`, shared thicknesses; `yes`, each beam's and plate's own thicknesses and each flexible blade's reported `blade_ks`, the optimization bounding each `blade_ks` separately | `no` |
| design | `study` | what is attached to the laws: `physics`, the laws alone, each strip's thickness pinned at its value; `sensitivity`, the pins kept and the functions attached, each pin's multiplier the derivative along its thickness; `optimization`, the pins removed and the mass the objective, with the stress, thickness and smoothness bounds. `sensitivity` and `optimization` read the strips of a beam or a plate | `physics` |
| design | `least_thickness`, `greatest_thickness` | to optimize, the bounds of the thickness of every strip | 1 cm, 2 cm |
| design | `smoothness` | to optimize, the largest difference of adjacent strips of the same blade | 1 mm |
| output | `monitors` | the monitored quantities of each scenario: the shaft's torque, power and force, the airframe's force, the drivers' power, the defects of the principle of virtual work, and each pitch link's and servo's force, each with its least and greatest over the instants and its mean | `yes` |
| output | `lagrangian` | the statement of each scenario, its Lagrangian L or its residual R on each manifold in turn, written as a formula, one equation a line, to `rotor_lagrangian.txt` | `no` |
| output | `stiffness_fractions` | with `kick` above 0, each beam's and solid's free-vibration record also writes the second variation of each term of its Lagrangian, its kinetic, potential and gravitational energies, at the nodes of the first instant, and its jet at those nodes at every instant, from which the stiffness of each mode divides among the terms; about 24 MB more a blade and a scenario at 33 span points and 641 instants | `no` |
| output | `meshes` | the directory of the bodies' surface meshes; none, no drawing | none |
| output | `every` | the stride of the instants drawn | 10 |

`method_<deg>` and `degree_<deg>` apply where the blade at that
azimuth is flexible. A name the program does not declare, a value of
another kind, a value past a bound and a word that is not a choice
stop the program with the reason, before anything is computed.

## The records, `rotorcraft_dynamics.jsonl`

Image 1 writes what the report prints as records as well, one JSON
object a line, flushed as each is written, so that the page reads
them through the service while the run proceeds. The first is the
setup received. Each report then writes, with the name of its
scenario and, where designs are compared, `initial` or `optimized`:

| record | its contents |
|---|---|
| `march` | the models; at every instant the hub's angle in degrees, the rigid bodies' energy and the hub's defect; with rigid blades the drivers' work, the energy less its first value and that work, and the joints' forces; with flexible blades the azimuth of the first flexible blade and its tip, `u`, `v`, `w` and with a beam `phi`, at every instant |
| `functions` | with flexible blades, the mass, `ks` and the largest failure index at the nodes; with `each_blade`, each blade's azimuth, `blade_ks` and largest index |
| `sensitivity` | one a design coordinate: its name, the mass's derivative, the derivative of `ks` by the expansion and by the reverse sweep and, with `each_blade`, each `blade_ks`'s |
| `design` | the design found: each coordinate's name and thickness, and `mu_ks` |
| `monitor` | one a monitored quantity: its name and unit, its least and the hub's angle there, its mean, its greatest and its angle, and its value at every instant |
| `scene` | once, before the first report: each body's name, its centre in the reference configuration, its mass and the mesh of its surface in `rotor_bodies.txt`, none for a blade; each blade's azimuth and model and the eight corners of its box at the first `thickness`, corner i at the tip where bit 0 of i is set, at the chord's far edge for bit 1 and at the far face for bit 2; each elastic part's body, root and axes, span, chord and thickness; each joint's two bodies and the kind of each condition, `p` on a point, its reaction a force, or `d` on a direction or a rotation, its reaction a moment; and the root and the tip of each blade, each on the body that bears it, the blade or, where flexible, its cap |
| `body` | one a body: at every instant the displacement `u` of its centre, its velocity `v` and its acceleration `a`, in the ground's axes; its Euler parameters `e`, eta then eps; its angular velocity `w` and its rate `dw`, in its own axes; its kinetic and potential energies `T` and `V`; where the solution is a Lagrangian's, `motion_multiplier`, the multiplier of each of its motion's seven rows, its adjoint; and where the design is expanded, `u_along_<d>` and `e_along_<d>` along each design coordinate |
| `joint` | one a joint: at every instant its force `f` on its first body, in the ground's axes, its rate of work `P`, -lambda dc/dt summed over its conditions that read time explicitly, and the reaction `l` of each condition |
| `field` | one a flexible blade: its azimuth, model, method and degree, the body it is fixed to, its root and its axes; the coordinates of its region and the positions of its points and of the nodes of the quadrature at one instant; `stored`, `coefficients` by splines and `values` by finite elements; for each field `u`, `v`, `w` and, of a beam, `phi`, at every instant, its values at the nodes, `nodes_<f>`, and what its method stores at the points, `points_<f>`; where the design is expanded, both along each design coordinate, `nodes_<f>_along_<d>` and `points_<f>_along_<d>`; and where the solution is a Lagrangian's, `points_deformation_<f>`, the multiplier of the rows of each field at the points, its adjoint, stored as the fields are |
| `pitch` | each cap's pitch in degrees over the instants, the arcsine of the rise of its chord axis out of the plane of the hub, at a stride that writes at most 721 instants, with the hub's angle |
| `loads` | with `aerodynamics = blade_element`, one a flexible beam: at the nodes of the quadrature of one instant, in order from the root, the radius and the pitch, the angle of attack and the inflow angle in degrees, the lift on the flap, the drag and the load on the lag in N/m, each the least, the mean and the greatest over the instants |
| `stress` | one a flexible blade: at the nodes of one instant, von Mises' stress at each point of the section where its failure index is formed (a beam's six, a plate's two), the greatest and the mean over the instants and every value at the instant of the greatest, with that instant's angle and the points' places across the chord and through the thickness |

With `kick` above zero the run also writes `rotorcraft_free_vibration.jsonl`,
one record a flexible blade and a scenario: the setup's geometry and
material, the instants, the positions of the points, and for each field
`u`, `v`, `w` and, of a beam, `phi`, what its method stores at the
points at every instant, with its first and second rates, `<f>_t` and
`<f>_tt`, at every digit. At each instant after the first the blade's
law of motion relates the three, so that a least-squares fit of
the accelerations on the stored values and their rates gives the law
about the equilibrium, and its eigenvalues the natural frequencies,
whatever the step of the march: the fan plot of the benchmarks.

With `stiffness_fractions = yes` the record also writes the second variation of
each term of the blade's Lagrangian, L = T - V - V_g, at the nodes of
the first instant (multibody_dynamics, `second_variation`): the rows
of the jet the terms read, named by their field and orders (`w_xt` the
rate of `w_x`), the nodes' places and weights, the pairs of rows in
which some node's Hessian is not zero, each term's Hessian in them at the
equilibrium and at rest, and the blade's jet at those nodes in each
row of its places at every instant. A mode is a sum of the centred
instants, so that its jet at the nodes is the same sum of theirs, and
its stiffness divides among the terms, signed, the kinetic energy's
fraction the softening of the spin and the moment of the propeller
(fan_reference/term_stiffness_fractions_checks.txt, the fractions as recorded;
records before 2026-12-06 name the entry `stiffness_fractions`). A
plate is refused: its strain energy reads w_xy, its derivative along
the span and the chord, which its solution does not store at the
nodes, so that the twisting term would be lost from its stiffness
(fan_reference/term_stiffness_fractions_checks.txt).

The design's iterates and the solver's lines remain in the program's
log. From the records of the scene, the bodies, the joints and the
fields, the rotor's page draws each instant of a run observed from
the ground, from any body or from a point of a rigid blade, and each
field of a flexible blade, its tangents and its adjoint, over the
march and the span; the frame of observation changes what is drawn,
never the solution.

With `strips`, we can vary the thicknesses of the beams and the plates
together or separately. By default, `each_blade = no` gives every
beam and plate the same coordinates `h1` through `h<strips>`; a
solid's thickness is its region's, the first `thickness`. Each flexible blade
has the smooth maximum of its failure index, the von Mises function
over `ks_bound^2` as TACS states it, at the corners and the middles of
the long sides of a beam's sections, at a plate's two faces or at a
solid's points, taken over its region and the revolutions as a mean of
the exponentials over them: it is at most the largest index, tends to
it as `ks_weight` grows, and is the same in any unit of time and
length. `ks` is the union of the blades' smooth maxima, of the weight
w over the P flexible blades,

    ks = (1/w) log((exp(w ks_1) + ... + exp(w ks_P)) / P),

which over blades of one kind is the smooth maximum over the union of
their regions. The report prints the largest index at the nodes beside
it. With `study = optimization` and shared strips, the blades' bounds are the
pieces of one bound, `ks <= 1`, with one multiplier `mu_ks`.

Set `each_blade = yes` to give each beam and plate its own strips.
The function `strip` names the coordinates `h<deg>_<k>`: for example,
`h90_1` through `h270_8` for eight strips on the blades at 90, 180 and
270 degrees. Each blade's strip k begins at the k-th `thickness`. Each
flexible blade's own smooth maximum, `blade_ks`, is reported; with
`study = optimization`, each `blade_ks <= 1` has a component of `mu_ks`. The
bounds `least_thickness` and `greatest_thickness` apply to every
strip, and `smoothness` compares
adjacent strips within the same blade. The optimized report prints
every thickness and every component of `mu_ks`, ordered by blade
azimuth.

For sensitivities, `ks` is the one objective, its derivative
pi_1 dks_1 + ... + pi_P dks_P, pi_s the fraction exp(w ks_s) / sum_t exp(w ks_t),
so that the reverse sweep of each blade's manifold begins from
its fraction. The expansion and the reverse sweep give its derivatives
along every design coordinate. With `each_blade`, the derivative table
names that coordinate in the first column, then gives the mass
derivative, the two derivatives of `ks`, and the expansion derivative
of each `blade_ks` in blade azimuth order. This lets us read both the
change in the combined stress measure and the change in each blade's
measure.

## Setups, and how long they take

The following measurements give the four blades one model and
`each_blade` its default, on one image of this workstation, four
setups running at once:

- **The rigid rotor over a revolution**, by default, 360 steps of
  bdf(2): about 4 min. Printed: the energy and the hub's
  angle every 30 degrees.
- **The blades as beams**, `blade_0`, `blade_90`, `blade_180` and
  `blade_270` each `beam`, `steps = 144` and `span_points = 5`: about
  3.5 min. Printed also: the motion of the tip of the blade
  at zero degrees, the blades' mass, and the smooth maximum of their
  failure index beside its largest.
- **The derivatives along the thickness of 8 strips**, adding
  `strips = 8` and `study = sensitivity`, each strip 2 cm: about 3.7 hours, the expansion
  along every strip. Printed for each strip: the mass's derivative, and the
  smooth maximum's by the expansion and by the reverse sweep.
- **The least mass, one scenario**, adding `study = optimization`: 2
  design iterations, about 15 min.
- **The least mass, three scenarios**, adding `longitudinal = yes`
  and `lateral = yes`: 2 design iterations, about 46 min.
  Printed for each scenario, at the design found: its motion, mass and
  smooth maximum, the thickness of each strip and the multiplier of its
  bound.

The times of the setups with beams were measured with the blades on
one manifold, before the join. On coarse marches the join takes less:
38 s against 52 s with the second blade a beam at 24 steps, 40 s
against 161 s for the sensitivities of that beam with two strips at 6
steps and 3 span points, and 130 s against 244 s for those of four
beams.

At 144 steps of bdf(2) the blades' stress is the centrifugal stress of
the turning blade, rho w^2 (R^2 - r^2)/2, 0.162 of the yield at the
root at uniform thickness, a failure index of 0.42 at `ks_bound =
0.25`. The blades begin in their equilibrium in the turning hub,
stretched and sagging under gravity, and the march reports a largest
index of 0.442 and `ks` 0.401 at 2 cm, the same at 72, 144 and 288
steps to 1e-7; begun unstretched, they vibrated freely, and the largest index was
0.700. At 2 and 1 cm `ks` is 0.401 and 0.396, below one, so that the least
mass is every strip at its least thickness, 1.0868897164435392 kg s,
found in two iterations. A thinner root strip under the outer
strips' load raises the stress: on 6 steps, 3 span points and two
strips, each beam on a manifold of its own, the derivative of `ks`
along the root strip is -25.341, the reverse sweep agreeing with the
expansion to 1.9e-14 of it and central differences extrapolated to
5.0e-12. At 36 steps of bdf(1) without the rotating scissors the upper
swashplate lagged the hub by 64 degrees and the stress was 1.29 times
the yield; the costs of the case as TACS states it in
`doc/rotorcraft-optimization.md` were measured on that march.

To check the model and thickness choices together, consider a rigid
blade at zero degrees and beams at the other three azimuths, each with
its own strips:

    blade_0 = rigid
    blade_90 = beam
    blade_180 = beam
    blade_270 = beam
    each_blade = yes
    steps = 12
    span_points = 5
    strips = 8
    study = sensitivity

These measurements use coarse marches of bdf(2) from one step of
bdf(1). Their loads are those of the motion: every level of the joints'
conditions is met from the first step.

- **Three beams with separate strips**, at 6 steps, 3 span points and
  two strips: six design coordinates. The beams' mass is
  1.6303345746653497 kg s, three quarters of the four beams'. `ks` over
  the three beams is 0.39535 and each `blade_ks` 0.39530 to 0.39539:
  the smooth maximum of three like blades is that of one. The
  derivatives of `ks` by expansion and reverse sweep agree to 1.6e-13
  relative along all six strips, and each `blade_ks` moves by at most
  3.5e-12 along another blade's strips: the driven hub decouples them.
  The three beams on one manifold, as before the join, give the same
  table to 5.9e-14 of the largest entry of each of its rows.
- **The same rotor with `study = optimization`**, at 12 steps, 5 span
  points and eight strips: at `ks_bound = 0.25` two iterations put every
  strip at its bound of 1 cm, mass 8.1516728733267496e-1 kg s, each
  stress bound inactive. At `ks_bound = 0.16` all three are active:
  after five iterations each `blade_ks` is one within 1.2e-13, the root
  strips 1.0089 cm and the mass 8.1607037779041636e-1 kg s; the
  largest index is 1.043, the gap of the mean at `ks_weight = 100`.
  With `each_blade` omitted the three bounds are one, `ks <= 1` with one
  multiplier: after five iterations `ks` is one within 1.2e-13, every
  root strip 1.0089 cm and the mass 8.1607038107549301e-1 kg s.
  The blades on one manifold, as before the join, give the same
  iterates to 5.3e-14 in these three optimizations, in 2.2, 2.2 and
  1.4 times the join's time.
- **Blades of several kinds and methods**, `blade_90 = beam`,
  `blade_180 = plate` and `blade_270 = beam`, with `method_90` and
  `method_180` each `isogeometric` and `each_blade = yes`, at 6
  steps, 3 span points and one cell across the chord: the beam by
  splines at 90 degrees, the plate by splines at 180 and the beam by
  Hermite cubics at 270 each lie on a manifold of their own, and each
  moves as it moves alone at its azimuth. `blade_ks` is 0.39414,
  0.34312 and 0.39535, those of the blades alone to 6.5e-15, 2.1e-12
  and 7.0e-16 of them; `ks`, 0.39074, is their union to 1.4e-16, and
  the mass, 1.6303345746653493 kg s, the sum of the blades' alone to
  1.4e-16. At these coarse marches the blades at different azimuths
  differ by up to 2.1e-4 in their smooth maxima.
- **Plates and solids** converge slowly in the first Newton steps of
  each block, by finite elements, and a solid by splines too: beside
  three rigid blades at 24 steps, a plate takes 40 to 88 Newton steps a
  block and a solid about 100, where on one manifold, before the join,
  they took 24 to 45 and 20 to 29.

## Drawing the motion in ParaView

Set `meshes` to the TACS case's surface meshes,

    meshes = /home/komahan/_git/rotorcraft-optimization/deterministic-optimization/data/mesh

and `every` to the stride of the instants drawn. The table's rigid
bodies are drawn with their meshes, moved with the bodies to each
instant. A rigid blade and a solid are drawn as boxes at the first
`thickness`, a beam and a plate as boxes with the thickness of each
strip. The points of a beam by Hermite cubics, the method
`finite_element`, move with their beam sections. A beam by splines,
a plate and a solid move with their caps, their deflection not drawn:
the solution of a beam by splines stores the coefficients of its
basis, not the slopes of its fields along the span. Initially the
strips have the setup thicknesses; at the design found, each beam and
plate uses its own strips with `each_blade`, or the shared strips
otherwise. The run writes:

| setup | files |
|---|---|
| one scenario | `rotor_<instant>.vtu`, `rotor.pvd` |
| several scenarios | `rotor_<scenario>_<instant>.vtu`, `rotor_<scenario>.pvd` |
| to optimize | the initial design marched first: `rotor_initial.pvd` and `rotor_optimized.pvd`, or `rotor_<scenario>_initial.pvd` and `rotor_<scenario>_optimized.pvd` |

The least mass of one scenario, drawn at the initial design and at
the design found, every twelfth of the 145 instants, about 19 min:

    blade_0 = beam
    blade_90 = beam
    blade_180 = beam
    blade_270 = beam
    steps = 144
    span_points = 5
    strips = 8
    study = optimization
    every = 12
    meshes = /home/komahan/_git/rotorcraft-optimization/deterministic-optimization/data/mesh

writes `rotor_initial.pvd` and `rotor_optimized.pvd`, 13 instants each:
the blades 2 cm thick in the first and 1 cm in the second.

The mixed run with `meshes`, `each_blade` and `optimize` also writes
`rotor_initial_*` and `rotor_optimized_*`: each contains the rigid
blade's box and the three beam boxes, with each beam drawn at its own
strip thicknesses. At 6 steps, 3 span points and two strips, each
beam's box is 2.07 cm high at the first instant of the initial design
and 1.07 cm at the design found, every strip at 1 cm and the chord
pitched.

Each `.vtu` has `body`, the number of the body of each cell, and
with flexible blades `deflection`, the deflection of a beam by Hermite
cubics at each point in the fixed axes, zero on the rigid bodies and on
the blades drawn without their deflection. In ParaView:

1. File, Open, the `.pvd`; Apply. The time slider runs through the
   instants drawn; Play animates the revolution.
2. Colour by `body` to tell the bodies apart.
3. With beams by Hermite cubics, Filters, Warp By Vector, the vector
   `deflection`, a scale factor of 100 or more to see the blades bend,
   their tips by some 2 mm; colour by `deflection` to see its
   magnitude.
4. To compare the initial and the optimized design, open both `.pvd`
   files, split the view, show one in each and link the cameras
   (right-click in a view, Link Camera); the time slider moves both.

Without the window, `pvpython` draws an instant into a picture; on
this workstation it needs the system's Python path,

    PYTHONPATH=/usr/lib/python3/dist-packages pvpython --force-offscreen-rendering draw.py

with `draw.py`:

    from paraview.simple import *
    rotor = PVDReader(FileName='rotor_optimized.pvd')
    warped = WarpByVector(Input=rotor, Vectors=['POINTS', 'deflection'], ScaleFactor=50.0)
    view = GetActiveViewOrCreate('RenderView')
    display = Show(warped, view)
    ColorBy(display, ('CELLS', 'body'))
    view.ViewTime = rotor.TimestepValues[-1]
    view.ResetCamera()
    SaveScreenshot('rotor_optimized.png', view, ImageResolution=[1200, 900])
