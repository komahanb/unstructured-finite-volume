!=====================================================================!
! RIGID BODIES AND THEIR JOINTS, stated as fields of time, from which
! a program forms the Lagrangian of a mechanism (dissertation, section
! 4.1.4), the sum of the Lagrangians of its bodies, its elastic parts
! and its joints: the motion of the bodies, and every condition of the
! joints stated at each of its three levels, each level paired with a
! multiplier of its own.
!
! A BODY is its centre of mass r0 in the reference configuration, its
! mass m and its inertia J about the centre of mass in the reference
! axes. Its coordinates q, unknowns of time, are the displacement u of
! the centre of mass and the Euler parameters (eta, eps) of its
! rotation; C = I - 2 eta eps^x + 2 eps^x eps^x takes the reference
! axes to the body's, so that the point x of the reference
! configuration is at r0 + u + C^T (x - r0) and a direction e of the
! body is C^T e. The velocity v and the acceleration w of each
! coordinate are unknowns of time too, equal to q_t and v_t on every
! compatible motion. The angular velocity in the body's axes is
!
!      omega = 2 (eta v_eps - v_eta eps - eps x v_eps),
!
! and the action is the kinetic energy m v_u.v_u/2 + omega.J omega/2
! less the potential energy - m g.u in the gravity g. The norm of the
! Euler parameters, eta^2 + eps.eps - 1 = 0, is a condition.
!
! IN A PLANET'S GRAVITY (central_gravity) in place of a uniform one,
! the planet's centre the ground's origin and its pole along z, the
! potential energy of a body whose centre is at x = r0 + u, r = |x|,
! is that of its mass at its centre in the field of the oblate planet
! and of its spread about that centre (MacCullagh),
!
!      V = - mu m / r + mu m J2 R^2 (3 x_3^2 - r^2) / (2 r^5)
!          - mu (tr J r^2 - 3 p.J p) / (2 r^5),
!
! mu the planet's gravitational parameter, R its equatorial radius, J2
! its second zonal harmonic, p = C x the place of the centre in the
! body's axes, and J the inertia of the spread of its mass, its inertia
! unless stated apart: an equivalent body, whose inertia of motion is
! another's, as a reaction wheel of a larger axial moment and a lesser
! spin, is attracted as the body it stands for. The last term is the potential of the gravity
! gradient: its derivatives in the Euler parameters are the torque by
! which a long body points along the vertical, stated nowhere apart.
! It is the second order of the expansion of - mu int dm / |x + s| in
! the spread s of the mass; the coupling of J2 with the spread, of
! the order J2 (R/r)^2 beside it, is left out.
!
! A JOINT is a list of conditions on the coordinates of the bodies it
! joins, each stated at its three levels with three multipliers,
! unknowns of time (THE MECHANISM, below):
!
!      spherical(a, x, b)          the point x of a and of b coincide;
!                                  of a and the fixed point x when b
!                                  is absent
!      revolute(a, x, e, b)        spherical, and the direction e of a
!                                  normal to the two directions of b
!                                  normal to e: a hinge about e
!      cylindrical(a, x, e)        the point x of a on the fixed line
!                                  through x along e, and the direction
!                                  e of a along that line
!      fixed(a)                    a neither moves nor turns
!      rigid_link(a, b)            b moves and turns with a
!      revolute_driver(a, e, w, t) a turns about e at the rate w, its
!                                  centre fixed
!      motion_driver(a, d, w, t)   the centre of a moves by d sin(w t)
!      travel_driver(a, d, s, s', s'')
!                                  the centre of a moves by d s(t), s a
!                                  profile of time stated with its rate
!                                  and its acceleration
!      scissors(a, e, b)           b turns with a about the direction e
!                                  of a: the component along e of the
!                                  rotation between them zero, the
!                                  rotating scissors of a swashplate
!      hinge_driver(a, e, b, d, d', d'')
!                                  b turned from a about the direction e
!                                  of a by the angle d, a field of time
!                                  stated with its rate and acceleration:
!                                  the component along e of the
!                                  rotation between them sin(d/2), a
!                                  servo turning a control surface to
!                                  its deflection; the hinge moment
!                                  lambda cos(d/2)/2 of its multiplier
!                                  lambda, its power -lambda dc/dt the
!                                  servo's
!
! The two directions normal to e are those of TACS: with i the axis of
! the least component of e, e2 = e x i and e1 = e2 x e. Two rotations
! agree where the vector part of the rotation between them vanishes,
! eta_a eps_b - eta_b eps_a - eps_a x eps_b for the Euler parameters
! of a and b, in the axes of a: three conditions independent at every
! orientation, which equal parameters eps_a = eps_b are not where
! eta = 0. Its component along e alone is the scissors: exact where b
! turns about e alone, as under the collective; where b tilts as well,
! the turn about e to first order in the tilt.
!
! Each joint states, beside its conditions, the rate of each at the
! first instant, where every body is in the reference configuration:
! the rate of the point x of a body is v + w x (x - r0), of its
! direction e, w x e, and of its Euler parameters eps, w/2, for the
! velocity v of its centre and its angular velocity w; a driver adds
! the rate of its explicit dependence on time.
!
! THE MECHANISM collects the bodies and the joints: the Lagrangian of
! each body, elastic part and joint, formed in the call that declares
! its unknowns; every condition, the bodies' norms and the joints'
! conditions; the unknowns in the order declared; and the initial
! data, each body in the reference configuration moving at the
! velocity v and turning at the angular velocity w, and every
! condition's mu and nu zero, as on every compatible motion,
!
!      u = 0,  eta = 1,  eps = 0,  v_u = v,  v_eta = 0,  v_eps = w/2,
!      mu = 0,  nu = 0,
!
! the velocities nearest those stated - v + w x r0 and w, of a body
! turning at w about the origin - in the kinetic energy, sum over the
! bodies of m |v - v_s|^2 + (w - w_s).J (w - w_s), whose rate of every
! condition is zero: the velocities just after the conditions act on
! the stated ones as impulses. Velocities stated with every rate zero
! are kept, to every digit; the drivers' rates at the first instant
! are met where none is stated.
!
! ITS LAGRANGIAN (lagrangian) is the sum of those of its bodies, its
! elastic parts and its joints in the order declared, each a type of
! its own. A body's (rigid_body_lagrangian) pairs the rows of its
! coordinates, of their velocities, of their accelerations and of its
! norm's levels with its multipliers kinematics, rates, motion and
! levels. A joint's (joint_lagrangian) pairs the levels of each of its
! conditions with a multiplier of its own, and its reactions with the
! multipliers of the bodies it joins; an elastic part's below. Two
! pairings on one multiplier are the pairing of the sum of their laws,
! lambda r_1 + lambda r_2 = lambda (r_1 + r_2), so that the laws of
! the Lagrangian, its stationarity in its multipliers
! (continuous_residual(L)), are each the row of its unknown and state
! every condition c at each of its levels, with G = dc/dq and W the
! weight of a body's kinematic laws (body):
!
!      q        W (q_t - v) + G^T mu = 0                  kinematics
!      v        W (v_t - w) + G^T nu = 0
!      w        dL/dq - D(dL/dv) + G^T lambda = 0         motion
!      mu       c = 0                                     positions
!      nu       Dc = G v + dc/dt = 0                      velocities
!      lambda   D^2 c = 0                                 accelerations
!
! L the bodies' kinetic energy less their potential energy and D the
! rate along the motion, q_t and v_t read as v and w (rate_of). A term
! l added to the action is a Lagrangian of its own (action), its rows
! dl/dq - D(dl/dv) paired with the multipliers of motion of the bodies
! it reads. Every level is stated at every moment of every family, the
! first instant aside, where the initial data state c and Dc and take
! the rows of mu and nu: a family algebraizes the
! derivatives and changes no row. On a compatible motion mu and nu
! vanish; the reaction lambda, of the accelerations, is the load.
! Its estimate is each body continuing its initial motion, every
! multiplier zero; its energy the bodies' kinetic and potential
! energies summed. Its power is the work per unit time of the
! reactions on the motion: the principle of virtual work, its virtual
! motion the velocity v, gives each condition c the power lambda G v
! = -lambda dc/dt, dc/dt the partial in t, its explicit occurrence:
! zero but for a condition that reads time explicitly, a driver's.
! With the equations of motion it is the rate of the bodies' energy,
!
!      dE/dt  =  -lambda_1 dc_1/dt - lambda_2 dc_2/dt - ...,
!
! so that the energy changes by the drivers' work alone.
!
! The joints are an incidence of the bodies, as the faces of a mesh
! are of its cells: a joint of two bodies is an interior face, a
! joint to the frame a boundary face. A joint's force on a body is
! lambda dc/du, the reaction through the rate of its conditions in
! that body's displacement. Taken with the translation of every body
! by the same vector as the virtual motion, a joint of two bodies does
! no work, its conditions unchanged by it: its forces on its two
! bodies are equal and opposite (pairs, zero). The bodies' equations
! of motion along a direction, summed, are then the frame's force,
!
!      momentum  =  m_1 (w_1 - g) + m_2 (w_2 - g) + ...
!                =  frame + pairs,   pairs = 0,
!
!      body 1 --- joint --- body 2 --- joint --- frame
!             +F       -F        +G       (-G, the frame's)
!
! the joints' forces cancelling between the bodies, as the fluxes of
! a mesh's interior faces cancel between its cells.
!
! Each joint is stored with its name, its conditions, their reactions
! and its bodies, so that what it carries can be monitored: its force
! on one of its bodies (force), lambda dc/du summed over its
! conditions, and the work per unit time it does on the motion
! (rate_of_work), -lambda dc/dt summed, a driver's alone not zero.
! The mechanism's power is the sum of its joints' rates of work.
!
! The principle of virtual work certifies these loads (defect). The
! laws hold every level at every moment, so that the reactions do no
! work on the velocities but the drivers' power, Jourdain's form of
! the principle, and none on the accelerations, Gauss's. What a family
! leaves is the difference between the computed rates q_t and v_t and
! the velocities and accelerations, which mu and nu correct; the
! defect of each is the reactions' work on it,
!
!      lambda_1 G_1 (q_t - v) + lambda_2 G_2 (q_t - v) + ...   (W)
!      lambda_1 G_1 (v_t - w) + lambda_2 G_2 (v_t - w) + ...   (W/s)
!
! summed over the joints' conditions and each body's norm, zero for
! an exact motion and of the family's order for a computed one.
!
! AN ELASTIC PART (elastic), a blade as a beam, a plate or a solid of
! operation_elasticity, is a deformation, fields of time and of its
! region, the span x, the chord y and the thickness z as its kind
! reads them, in the axes of the body it is fixed to: on a manifold of
! time and of the region, the bodies' coordinates and the multipliers
! are unknowns of time alone. The part's density is a density over
! its region, in the body's velocities. Its Lagrangian
! (elastic_body_lagrangian) pairs the laws of its deformation with a
! multiplier of its own, and the integral over the region of
! dL/dq - D(dL/dv) in each coordinate of the body it reads with the
! body's multiplier of motion, so that the body's law of that
! coordinate's acceleration gains it; the laws of the part's deformation are the
! stationarity of that density along the region's coordinates and along
! the motion (stationarity_of), the outer derivatives read by the basis as fluxes. At the first instant it is at rest in the
! body's axes and not accelerated there: its data are its fields'
! rates and accelerations, and its law of motion gives its fields,
! the blade's equilibrium in the turning body, stretched and bent by
! the turning and by gravity, so that the march begins from it and no
! vibration of a blade let go unstretched is started. It is fixed to
! the body at its root at each level, its displacements and slopes
! there, their rates and their accelerations zero: at the first
! instant, where no relation of the family joins the levels, the
! acceleration's level takes the row of the law at the root, so that
! the root's reaction loads the body from the first instant on. The
! thickness of a beam or a plate is a field of the span and of the
! design; its stress (stress, operation_elasticity) the von Mises
! function of each kind.
!
! THE SECOND VARIATION of an elastic part (second_variation): the
! terms of its density, L = T - V - V_g, its kinetic energy, the
! body's potential energy and its potential energy in gravity, are
! formed apart beside L, and at nodes of any solution the Hessian of
! each in the rows of the part's jet, its places and their rates, at
! the equilibrium and at rest. Contracted with a mode's jet at the
! nodes, the block of the places in -L gives the mode's stiffness
! divided among the terms; the block of the rates, its kinetic energy.
! A term that reads a component the solution does not store at the
! nodes, as a plate's strain energy reads w_xy, is refused rather than
! lost from the Hessian.
!
! A TABLE OF BODIES is read from a file of one body a line, a line
! that begins with # aside: the name, the name of a surface mesh, the
! mass, the centre of mass, the inertia about it in the order xx xy xz
! yy yz zz, and the rate at which the body turns about z at the first
! instant.
!
! THE DRAWING. A body is drawn with a surface, its points in the
! reference configuration and its cells; on a solution, every surface
! moved with its body to an instant, x = r0 + u + C^T (X - r0), is
! one paraview file of that instant, the cells marked by their body,
! and the files of the instants a time series. A blade as a beam is
! drawn with a surface of the blade, each point moved with its
! section of the beam and then with the body the blade is fixed to,
! its deflection a vector at the point.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module multibody_dynamics

  use util_precision      , only : dp
  use util_string         , only : string
  use token_identity      , only : token
  use relation_binary     , only : ragged
  use operation_manifold  , only : continuous_manifold, discrete_manifold, interval
  use operation_placement , only : placement
  use operation_field     , only : continuous_field, discrete_field, tuple_evaluation, integral, sin, cos, sqrt, &
       &                           operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_expression, only : expression, jet_form, FIRST_COORDINATE
  use view_paraview_writer, only : paraview_writer, time_series
  use util_factorisation  , only : dense_factorisation
  use operation_elasticity, only : elastic_body, BODY_BEAM, BODY_PLATE, BODY_SOLID
  use operation_lagrangian, only : continuous_residual, continuous_lagrangian, operator(+), operator(*), sum

  implicit none

  private
  public :: rigid_body, mechanism, body_table, surface, joint_conditions, central_gravity
  public :: rigid_body_lagrangian, elastic_body_lagrangian, joint_lagrangian
  public :: spherical, revolute, cylindrical, fixed, rigid_link, revolute_driver, motion_driver, scissors
  public :: hinge_driver, travel_driver
  public :: term_variation

  ! a body, and its number among the bodies of its mechanism: its
  ! coordinates, their velocities and accelerations in the order u1 u2
  ! u3 eta eps1 eps2 eps3, and the multipliers of its norm's three
  ! levels, the reaction and mu and nu
  type :: rigid_body
     character(len=:), allocatable :: name
     integer  :: number       = 0
     real(dp) :: centre(3)    = 0.0_dp
     real(dp) :: mass         = 0.0_dp
     real(dp) :: inertia(3,3) = 0.0_dp
     ! the inertia of the spread of its mass in a planet's gravity
     real(dp) :: spread(3,3)  = 0.0_dp
     type(continuous_field) :: u(3), eta, eps(3), velocity(7), acceleration(7), norm, norm_mu, norm_nu
     ! homogeneous: its rotation and angular velocity of degree zero in
     ! the Euler parameters, those of q / |q|, so that |q| is a gauge
     logical :: homogeneous = .false.
   contains
     procedure :: position
     procedure :: norm_squared
     procedure :: moved
     procedure :: direction
     procedure :: angular_velocity
     procedure :: angular_acceleration
     procedure :: kinetic_energy
     procedure :: pulled_back
     procedure :: placed
     procedure, private :: uniform_potential_energy
     procedure, private :: central_potential_energy
     generic :: potential_energy => uniform_potential_energy, central_potential_energy
  end type rigid_body

  ! the gravity of a planet about its centre, the ground's origin, its
  ! pole along z: its gravitational parameter mu, in m^3/s^2, its
  ! equatorial radius R, in m, and its second zonal harmonic J2; the
  ! Earth's by default (EGM2008)
  type :: central_gravity
     real(dp) :: gravitational_parameter = 3.986004418e14_dp
     real(dp) :: equatorial_radius       = 6378137.0_dp
     real(dp) :: j2                      = 1.08262668e-3_dp
  end type central_gravity

  ! an elastic part fixed to a body: the elastic body, its root and its
  ! axes - span, chord, thickness - in that body's reference axes, and
  ! the body; the time of its manifold; the terms of its Lagrangian
  ! L = T - V - V_g, each a density on that manifold: its kinetic
  ! energy T, the body's potential energy V (body % energy, its strain
  ! energy less the work of the loads stated on it) and its potential
  ! energy in gravity V_g; and L, the density its rows are the
  ! stationarity of, formed as before and not from the terms
  type :: elastic_part
     type(elastic_body) :: body
     real(dp) :: root(3) = 0.0_dp, axes(3,3) = 0.0_dp
     type(rigid_body) :: base
     type(continuous_field) :: t
     type(continuous_field) :: kinetic, gravitational, lagrangian
  end type elastic_part

  ! THE SECOND VARIATION of the terms of an elastic part's Lagrangian at
  ! nodes of a solution (mechanism, second_variation): the terms' names;
  ! the rows of the jet at the nodes that the terms read of the part's
  ! unknowns, their places and their rates, each with its unknown's
  ! number among the part's and its orders, in time first and then along
  ! each of the body's coordinates; each term's Hessian in those rows at
  ! each node, at the equilibrium and at rest; and the defect of the
  ! split, the greatest |L - (T - V - V_g)| at the nodes over the
  ! greatest |L|
  type :: term_variation
     character(len=16), allocatable :: terms(:)
     integer          , allocatable :: rows(:), unknowns(:), orders(:,:)
     real(dp)         , allocatable :: at_equilibrium(:,:,:,:), at_rest(:,:,:,:)
     real(dp)                       :: defect = 0.0_dp
  end type term_variation

  ! THE LAGRANGIAN OF A RIGID BODY: the rows of its coordinates, of
  ! their velocities, of their accelerations and of its norm's three
  ! levels, each group paired with a multiplier of its own, with which
  ! the joints and the elastic parts fixed to the body pair their
  ! reactions
  type, extends(continuous_lagrangian) :: rigid_body_lagrangian
     type(continuous_field) :: kinematics, rates, motion, levels
  end type rigid_body_lagrangian

  ! THE LAGRANGIAN OF AN ELASTIC PART, a beam, a plate or a solid, the
  ! kind its elastic body's: the rows of its deformation, paired with a
  ! multiplier of its own, and the reactions of its density on the body
  ! it is fixed to, paired with that body's multiplier of motion
  type, extends(continuous_lagrangian) :: elastic_body_lagrangian
     type(continuous_field) :: deformation
  end type elastic_body_lagrangian

  ! THE LAGRANGIAN OF A JOINT: the three levels of each of its
  ! conditions, paired with a multiplier of its own, and its reactions
  ! on the bodies it joins, paired with their multipliers
  type, extends(continuous_lagrangian) :: joint_lagrangian
     type(continuous_field), allocatable :: levels(:)
  end type joint_lagrangian

  ! the points of a surface in the reference configuration, and its
  ! cells: their points, padded to four, their counts and their gmsh
  ! numbers
  type :: surface
     real(dp), allocatable :: points(:,:)
     integer , allocatable :: corners(:,:), count(:), kinds(:)
  end type surface

  ! the conditions of a joint, and the rate of each at the first
  ! instant: rate(:, k) times the velocities v_a, w_a, v_b, w_b of the
  ! bodies numbered in body, plus explicit(k), the rate of the
  ! condition's explicit dependence on time; the number of an absent
  ! second body zero. A driver whose time is read through a command
  ! with steps, as a pulse windowed in time, states the partials of its
  ! conditions in t and their partials in t, time_rate and
  ! time_acceleration, which the mechanism reads in place of
  ! differentiating a step, whose derivative is a measure
  type :: joint_conditions
     type(continuous_field), allocatable :: field(:)
     integer :: body(2) = 0
     real(dp), allocatable :: rate(:,:), explicit(:)
     type(continuous_field), allocatable :: time_rate(:), time_acceleration(:)
  end type joint_conditions

  ! a joint of a mechanism as stated: its name, its conditions, the
  ! reaction paired with each and the numbers of its bodies, that of an
  ! absent second body zero
  type :: stated_joint
     character(len=:), allocatable :: name
     type(continuous_field), allocatable :: condition(:), reaction(:)
     integer :: body(2) = 0
     type(continuous_field), allocatable :: time_rate(:)
  end type stated_joint

  ! the owners of the Lagrangians of a mechanism: a body, an elastic
  ! part and a joint
  integer, parameter :: OWNER_BODY = 1, OWNER_PART = 2, OWNER_JOINT = 3

  type :: mechanism
     type(continuous_field) :: t
     real(dp) :: gravity(3) = [0.0_dp, 0.0_dp, -9.81_dp]
     ! a planet's gravity, in place of the uniform gravity where stated
     type(central_gravity), allocatable :: planet
     ! the law of each body's norm: levels, its three levels D^2 c, c
     ! and Dc each with a multiplier, which keeps c and Dc at every
     ! moment and marches at the second order under DIRK(4); or
     ! acceleration, D^2 c alone with its multiplier, the law of index
     ! one, which keeps the family's order and lets c drift at it
     character(len=12) :: norm_law = 'levels'
     type(continuous_field) :: energy, power
     ! along each direction: the bodies' momentum's rate less gravity,
     ! the forces of the joints of two bodies, summed, and of the
     ! joints to the frame; and the moment of the joints to the frame
     ! about the ground's origin, in the ground's axes
     type(continuous_field) :: momentum(3), pairs(3), frame(3), frame_moment(3)
     type(continuous_field), allocatable :: initial(:)
     type(continuous_field), allocatable :: guess(:)
     ! the bodies, the velocities stated of each - of its centre and its
     ! angular velocity - the row of its velocity in the initial data,
     ! and whether the joints corrected it; the velocity and the angular
     ! velocity each body's estimate continues; the rates of the joints'
     ! conditions at the first instant, and the bodies each reads
     type(rigid_body), allocatable :: bodies(:)
     real(dp), allocatable :: stated_velocity(:,:)
     integer , allocatable :: velocity_row(:)
     ! the first of each body's fields in the guess
     integer , allocatable :: guess_row(:)
     logical , allocatable :: corrected(:)
     real(dp), allocatable :: estimated_velocity(:,:)
     real(dp), allocatable :: rate(:,:), explicit(:)
     integer , allocatable :: rate_bodies(:,:)
     ! the joints, in the order stated
     type(stated_joint), allocatable :: joints(:)
     ! every coordinate of the bodies, its velocity and its
     ! acceleration, the n-th body's seven from 7 (n - 1) + 1; every
     ! condition, of the bodies' norms and of the joints, with the
     ! reaction of its second rate; and the fields of the elastic
     ! parts' deformation
     type(continuous_field), allocatable :: coordinate(:), velocity(:), acceleration(:)
     type(continuous_field), allocatable :: condition(:), reaction(:)
     type(continuous_field), allocatable :: deformation(:)
     ! the elastic parts, and the conditions at their roots
     type(elastic_part)    , allocatable :: parts(:)
     type(continuous_field), allocatable :: root(:)
     ! the Lagrangian of each body, of each elastic part and of each
     ! joint, the n-th of each kind its n-th declared, the joints' beyond
     ! the number declared unset, and the owner of each in the order
     ! declared, its kind and its number, and the manifold it is stated
     ! on
     type(rigid_body_lagrangian)  , allocatable :: body_lagrangians(:)
     type(elastic_body_lagrangian), allocatable :: part_lagrangians(:)
     type(joint_lagrangian)       , allocatable :: joint_lagrangians(:)
     integer                      , allocatable :: declared(:,:)
     type(token)                  , allocatable :: declared_on(:)
     ! the bodies drawn, and the surface of each; the elastic parts
     ! drawn, by their numbers, and the surface of each
     type(rigid_body), allocatable :: drawn(:)
     type(surface)   , allocatable :: surfaces(:)
     integer         , allocatable :: drawn_parts(:)
     type(surface)   , allocatable :: part_surfaces(:)
   contains
     procedure :: body
     procedure :: elastic
     procedure :: joint
     procedure :: force
     procedure :: rate_of_work
     procedure :: defect
     procedure :: lagrangian
     procedure :: action
     procedure :: virtual_work
     procedure :: orient
     procedure, private :: resume_stated, resume_designed
     generic :: resume => resume_stated, resume_designed
     procedure :: rate_of
     procedure :: part_frame
     procedure :: stationarity_of
     procedure :: estimate
     procedure :: initial_data
     procedure :: root_conditions
     procedure, private :: time_unknown
     procedure, private :: potential_of
     procedure :: draw_with
     procedure :: draw_elastic_with
     procedure :: draw
     procedure :: second_variation
     procedure, private, non_overridable :: joint_number
     procedure, private, non_overridable :: restate_velocities
     procedure, private, non_overridable :: record_owner
  end type mechanism

  interface mechanism
     module procedure create_mechanism
  end interface mechanism

  ! the table of bodies: each one's name, mesh, mass, centre, inertia
  ! and rate, and the turn of its reference configuration from the
  ! file's, X' = turn X + shift, which places its mesh
  type :: body_table
     character(len=32), allocatable :: name(:), mesh(:)
     real(dp), allocatable :: mass(:), centre(:,:), inertia(:,:,:), rate(:), turn(:,:,:), shift(:,:)
   contains
     procedure :: row
     procedure :: settle
     procedure :: placed_points
  end type body_table

  interface body_table
     module procedure read_table
  end interface body_table

contains

  function create_mechanism(t, gravity, planet, norm_law) result(this)

    type(continuous_field), intent(in) :: t
    real(dp)              , intent(in), optional :: gravity(3)
    type(central_gravity) , intent(in), optional :: planet
    character(len=*)      , intent(in), optional :: norm_law
    type(mechanism) :: this

    this % t = t
    if (present(norm_law)) then
       if (norm_law /= 'levels' .and. norm_law /= 'acceleration' .and. norm_law /= 'homogeneous') &
            & error stop 'multibody_dynamics: the law of a body''s norm is levels, acceleration or homogeneous'
       this % norm_law = norm_law
    end if
    if (present(gravity)) this % gravity = gravity
    if (present(planet))  this % planet  = planet
    ! the power and the forces, zero before a body or a joint adds to
    ! them
    this % power    = 0.0_dp * t
    this % momentum = 0.0_dp * t
    this % pairs    = 0.0_dp * t
    this % frame    = 0.0_dp * t
    this % frame_moment = 0.0_dp * t
    allocate(this % initial(0), this % guess(0), this % drawn(0), this % surfaces(0))
    allocate(this % root(0), this % parts(0), this % drawn_parts(0), this % part_surfaces(0))
    allocate(this % bodies(0), this % stated_velocity(6, 0), this % velocity_row(0), this % guess_row(0), &
         & this % corrected(0), &
         & this % estimated_velocity(6, 0), this % rate(12, 0), this % explicit(0), this % rate_bodies(2, 0), &
         & this % joints(0))
    allocate(this % coordinate(0), this % velocity(0), this % acceleration(0), this % condition(0), &
         & this % reaction(0), this % deformation(0))
    allocate(this % body_lagrangians(0), this % part_lagrangians(0), this % joint_lagrangians(0), &
         & this % declared(2, 0), this % declared_on(0))

  end function create_mechanism

  !===================================================================!
  ! The estimate of a rigid body's coordinates, their velocities and
  ! their accelerations on a manifold of its time t: the initial motion
  ! continued, the rotation by the angle |w| t about the axis a = w/|w|
  ! through the origin of its axes and the translation v t,
  !
  !      u(t)   = v t + (cos(|w| t) - 1) r + sin(|w| t) a x c
  !      eta(t) = cos(|w| t / 2),     eps(t) = a sin(|w| t / 2)
  !
  ! c its centre and r = c - a (a.c) the centre's distance from the
  ! axis; the seven coordinates, then their velocities, then their
  ! accelerations. Where w is zero, the translation alone.
  !===================================================================!

  function continued_motion(omega, t, centre, v, w) result(guessed)

    type(continuous_manifold), intent(in) :: omega
    type(continuous_field)   , intent(in) :: t
    real(dp)                 , intent(in) :: centre(3), v(3), w(3)
    type(continuous_field)                :: guessed(21)

    type(continuous_field) :: zero, unit, theta
    real(dp) :: speed, axis(3), turned(3), radial(3)
    integer  :: k

    zero  = continuous_field(omega, [0.0_dp])
    unit  = continuous_field(omega, [1.0_dp])
    speed = norm2(w)
    if (speed > 0.0_dp) then
       axis   = w / speed
       turned = cross_product(axis, centre)
       radial = centre - axis * dot_product(axis, centre)
       theta  = speed * t
       do k = 1, 3
          guessed(k)      = v(k) * t + (cos(theta) - 1.0_dp) * radial(k) + turned(k) * sin(theta)
          guessed(7 + k)  = v(k) + speed * (turned(k) * cos(theta) - radial(k) * sin(theta))
          guessed(14 + k) = -speed**2 * (radial(k) * cos(theta) + turned(k) * sin(theta))
          guessed(4 + k)  = axis(k) * sin(theta / 2.0_dp)
          guessed(11 + k) = (speed / 2.0_dp) * axis(k) * cos(theta / 2.0_dp)
          guessed(18 + k) = -(speed**2 / 4.0_dp) * axis(k) * sin(theta / 2.0_dp)
       end do
       guessed(4)  = cos(theta / 2.0_dp)
       guessed(11) = -(speed / 2.0_dp) * sin(theta / 2.0_dp)
       guessed(18) = -(speed**2 / 4.0_dp) * cos(theta / 2.0_dp)
    else
       guessed = zero
       do k = 1, 3
          guessed(k)     = v(k) * t
          guessed(7 + k) = v(k) * unit
       end do
       guessed(4) = unit
    end if

  end function continued_motion

  !===================================================================!
  ! A BODY of the mechanism: its coordinates, their velocities and
  ! accelerations, and the multipliers of their norm's three levels
  ! declared on the manifold under the body's name; its Lagrangian, its
  ! norm to the conditions, its initial data and its estimate. Its
  ! Lagrangian pairs the rows of its unknowns, in their order, with
  ! four multipliers of its own, named after the body: of its density
  ! L, its kinetic energy less its potential energy, and of its norm c,
  ! G = dc/dq,
  !
  !      q                W (q_t - v) + G^T mu             kinematics
  !      v                W (v_t - w) + G^T nu             rates
  !      w                dL/dq - D(dL/dv) + G^T lambda    motion
  !      lambda, mu, nu   D^2 c, c, Dc                     norm_levels
  !
  ! Under the norm law acceleration, mu and nu are not declared and
  ! lambda pairs with D^2 c alone, the law of index one.
  !
  ! The weight W of its kinematic laws is its mass for the displacement
  ! and 4 J for the Euler parameters, J the mean of its principal
  ! moments, so that the multipliers of the rates pair with them as
  ! work: nu Dc a power, the reaction's D^2 c a power per unit time.
  !===================================================================!

  subroutine body(this, omega, b, name, centre, mass, inertia, velocity, angular_velocity, spread)

    class(mechanism)         , intent(inout) :: this
    type(continuous_manifold), intent(inout) :: omega
    type(rigid_body)         , intent(out)   :: b
    character(len=*)         , intent(in)    :: name
    real(dp)                 , intent(in)    :: centre(3), mass, inertia(3,3)
    real(dp)                 , intent(in), optional :: velocity(3), angular_velocity(3), spread(3,3)

    type(continuous_field) :: zero, coordinates(7), guessed(21)
    type(continuous_field) :: density, c, rate, slope(7), kinematics(7), rates(7), motion(7)
    type(continuous_residual) :: law(4)
    type(rigid_body_lagrangian) :: L
    type(expression) :: form
    real(dp) :: v(3), w(3), start(3), weight(7)
    character(len=32) :: names(7)
    character(len=1), parameter :: digit(3) = ['1', '2', '3']
    logical :: reads(7), begun
    integer :: k

    v = 0.0_dp
    w = 0.0_dp
    if (present(velocity))         v = velocity
    if (present(angular_velocity)) w = angular_velocity
    b % name    = name
    b % number  = size(this % bodies) + 1
    b % homogeneous = this % norm_law == 'homogeneous'
    b % centre  = centre
    b % mass    = mass
    b % inertia = inertia
    b % spread  = inertia
    if (present(spread)) b % spread = spread
    do k = 1, 3
       b % u(k) = this % time_unknown(omega, name // '_u' // digit(k))
    end do
    b % eta = this % time_unknown(omega, name // '_eta')
    do k = 1, 3
       b % eps(k) = this % time_unknown(omega, name // '_eps' // digit(k))
    end do
    names = coordinate_names(name)
    do k = 1, 7
       b % velocity(k) = this % time_unknown(omega, trim(names(k)) // '_velocity')
    end do
    do k = 1, 7
       b % acceleration(k) = this % time_unknown(omega, trim(names(k)) // '_acceleration')
    end do
    b % norm    = this % time_unknown(omega, name // '_norm')
    if (this % norm_law == 'levels') then
       b % norm_mu = this % time_unknown(omega, name // '_norm_mu')
       b % norm_nu = this % time_unknown(omega, name // '_norm_nu')
    end if
    coordinates = [b % u, b % eta, b % eps]
    this % coordinate   = [this % coordinate, coordinates]
    this % velocity     = [this % velocity, b % velocity]
    this % acceleration = [this % acceleration, b % acceleration]
    this % condition    = [this % condition, normalized(b)]
    this % reaction     = [this % reaction, b % norm]
    if (allocated(this % energy % component)) then
       this % energy = this % energy + b % kinetic_energy() + this % potential_of(b)
    else
       this % energy = b % kinetic_energy() + this % potential_of(b)
    end if
    if (allocated(this % planet)) then
       c = this % potential_of(b)
       do k = 1, 3
          this % momentum(k) = this % momentum(k) + b % mass * b % acceleration(k) + c % partial(b % u(k))
       end do
    else
       do k = 1, 3
          this % momentum(k) = this % momentum(k) + b % mass * (b % acceleration(k) - this % gravity(k))
       end do
    end if

    ! its Lagrangian: the rows G of its norm, the norm's rate Dc, and
    ! the rows of its unknowns, each group paired with its multiplier
    weight  = [(mass, k = 1, 3), (4.0_dp * (inertia(1, 1) + inertia(2, 2) + inertia(3, 3)) / 3.0_dp, k = 1, 4)]
    density = b % kinetic_energy() - this % potential_of(b)
    c       = normalized(b)
    form    = jet_form(c % component(1))
    begun   = .false.
    do k = 1, 7
       reads(k) = form % highest_order_read(coordinates(k) % index(1)) >= 0
       if (.not. reads(k)) cycle
       slope(k) = c % partial(coordinates(k))
       call accumulate(rate, slope(k) * b % velocity(k), begun)
    end do
    do k = 1, 7
       kinematics(k) = weight(k) * (coordinates(k) % derivative([this % t]) - b % velocity(k))
       rates(k)      = weight(k) * (b % velocity(k) % derivative([this % t]) - b % acceleration(k))
       motion(k)     = density % partial(coordinates(k)) - this % rate_of(density % partial(b % velocity(k)))
       if (.not. reads(k)) cycle
       if (this % norm_law == 'levels') then
          kinematics(k) = kinematics(k) + slope(k) * b % norm_mu
          rates(k)      = rates(k) + slope(k) * b % norm_nu
       end if
       motion(k)     = motion(k) + b % norm * slope(k)
    end do
    law(1) = continuous_residual(omega, kinematics)
    law(2) = continuous_residual(omega, rates)
    law(3) = continuous_residual(omega, motion)
    if (this % norm_law == 'levels') then
       law(4) = continuous_residual(omega, [this % rate_of(rate), c, rate])
    else
       law(4) = continuous_residual(omega, [this % rate_of(rate)])
    end if
    L % kinematics = law(1) % multiplier(multiplier_name(name, 'kinematics'))
    L % rates      = law(2) % multiplier(multiplier_name(name, 'rates'))
    L % motion     = law(3) % multiplier(multiplier_name(name, 'motion'))
    L % levels     = law(4) % multiplier(multiplier_name(name, 'norm_levels'))
    L % continuous_lagrangian = L % kinematics * law(1) + L % rates * law(2) + L % motion * law(3) &
         &                    + L % levels * law(4)
    this % body_lagrangians = [this % body_lagrangians, L]
    call this % record_owner(OWNER_BODY, b % number, omega)

    ! the initial data: at rest in the reference configuration but for a
    ! rigid motion, velocity the velocity of the body's point at the
    ! ground's origin and angular_velocity the rate of the rotation about
    ! it, so that the centre starts at v + w x c, as bodies turning about
    ! an axis through the origin do; stated until the joints' conditions
    ! restate them; the norm's mu and nu zero, as on every compatible
    ! motion
    start = v + cross_product(w, centre)
    this % velocity_row    = [this % velocity_row, size(this % initial) + 8]
    this % corrected       = [this % corrected, .false.]
    this % stated_velocity = reshape([this % stated_velocity, start, w], [6, b % number])
    this % initial = [this % initial, (b % u(k), k = 1, 3), b % eta - 1.0_dp, (b % eps(k), k = 1, 3), &
         & (b % velocity(k) - start(k), k = 1, 3), b % velocity(4), &
         & (b % velocity(4 + k) - w(k) / 2.0_dp, k = 1, 3)]
    if (this % norm_law == 'levels') this % initial = [this % initial, b % norm_mu, b % norm_nu]

    ! the estimate: the initial motion continued, with its velocities
    ! and accelerations
    this % estimated_velocity = reshape([this % estimated_velocity, v, w], [6, b % number])
    zero    = continuous_field(omega, [0.0_dp])
    guessed = continued_motion(omega, this % t, centre, v, w)
    this % guess_row = [this % guess_row, size(this % guess) + 1]
    this % guess = [this % guess, guessed, zero]
    if (this % norm_law == 'levels') this % guess = [this % guess, zero, zero]
    this % bodies = [this % bodies, b]

  end subroutine body

  !===================================================================!
  ! A JOINT of the mechanism: for each condition the multipliers of its
  ! three levels declared under the joint's name, the reaction of D^2 c
  ! by the condition's number and mu of c and nu of Dc after it, the
  ! condition added to the conditions with them and mu and nu zero at
  ! the first instant; its Lagrangian; of a condition that reads time
  ! explicitly, the reaction's power -reaction dc/dt to the power; the
  ! rates of its conditions at the first instant added to those of the
  ! joints before it, and the initial velocities restated to meet them
  ! all. Its Lagrangian pairs the three levels of each condition c,
  ! G = dc/dq in the coordinates q it reads,
  !
  !      lambda, mu, nu   D^2 c, c, Dc = G v + dc/dt          <joint>_<k>_levels
  !
  ! with a multiplier of its own, and adds G^T mu, G^T nu and G^T lambda
  ! to the kinematics, the rates and the motion of each body it joins,
  ! paired with that body's multipliers, an exact zero in the row of a
  ! coordinate it does not read: two pairings on one multiplier are the
  ! pairing of the sum of their laws, so that each body's rows bear the
  ! reactions of every joint which touches it. Invalid input: a joint
  ! of a body not of this mechanism, or of no condition.
  !===================================================================!

  subroutine joint(this, omega, name, conditions)

    class(mechanism)         , intent(inout) :: this
    type(continuous_manifold), intent(inout) :: omega
    character(len=*)         , intent(in)    :: name
    type(joint_conditions)   , intent(in)    :: conditions

    type(continuous_field) :: reaction, mu, nu, force, c, rate, zero, kinematics(7), rates(7), motion(7)
    type(continuous_field) :: arm(3), force_moment(3), turning(3)
    type(continuous_field), allocatable :: slope(:), guessed(:), reactions(:), initial(:)
    type(joint_lagrangian), allocatable :: grown(:)
    type(continuous_residual) :: levels
    type(continuous_lagrangian), allocatable :: terms(:)
    type(joint_lagrangian) :: L
    type(stated_joint) :: added
    type(expression) :: form
    character(len=8) :: label
    logical, allocatable :: reads(:)
    logical :: begun
    integer :: k, n, d, s, i, j, nq, m

    do k = 1, 2
       if (conditions % body(k) < 0 .or. conditions % body(k) > size(this % bodies) .or. &
            & (k == 1 .and. conditions % body(k) == 0)) then
          error stop 'multibody_dynamics: a joint is of bodies of its mechanism'
       end if
    end do
    if (size(conditions % field) == 0) error stop 'multibody_dynamics: a joint states a condition'
    added % name      = name
    added % condition = conditions % field
    added % body      = conditions % body
    if (allocated(conditions % time_rate)) added % time_rate = conditions % time_rate
    allocate(L % levels(0))
    nq   = size(this % coordinate)
    allocate(slope(nq), reads(nq))
    zero = continuous_field(omega, [0.0_dp])
    ! the reactions, the guesses and the initial data of the conditions,
    ! gathered here and added to the mechanism's once, after them all:
    ! each addition copies every field before it
    allocate(reactions(size(conditions % field)), initial(2 * size(conditions % field)))
    ! the terms of the joint's Lagrangian, at most seven a condition: its
    ! levels and three of each body it joins, summed once after them all
    allocate(terms(7 * size(conditions % field)))
    m = 0
    guessed = [(zero, k = 1, 3 * size(conditions % field))]
    do k = 1, size(conditions % field)
       write(label, '(i0)') k
       reaction = this % time_unknown(omega, name // '_' // trim(label))
       mu       = this % time_unknown(omega, name // '_' // trim(label) // '_mu')
       nu       = this % time_unknown(omega, name // '_' // trim(label) // '_nu')
       reactions(k)       = reaction
       initial(2 * k - 1) = mu
       initial(2 * k)     = nu

       ! its Lagrangian: the rows G of the condition, its rate Dc and
       ! its levels, and its reactions in the rows of each body it joins,
       ! the n-th body's coordinates the seven from 7 (n - 1) + 1
       c     = conditions % field(k)
       form  = jet_form(c % component(1))
       begun = .false.
       do j = 1, nq
          reads(j) = form % highest_order_read(this % coordinate(j) % index(1)) >= 0
          if (.not. reads(j)) cycle
          slope(j) = c % partial(this % coordinate(j))
          call accumulate(rate, slope(j) * this % velocity(j), begun)
       end do
       if (allocated(conditions % time_rate)) then
          ! a driver's partials in t as it states them
          levels = continuous_residual(omega, [this % rate_of(rate) + conditions % time_acceleration(k), c, &
               &                               rate + conditions % time_rate(k)])
       else
          if (c % component(1) % num_position_coordinates() > 0) call accumulate(rate, c % partial(this % t), begun)
          levels = continuous_residual(omega, [this % rate_of(rate), c, rate])
       end if
       L % levels = [L % levels, levels % multiplier(multiplier_name(name // '_' // trim(label), 'levels'))]
       m        = m + 1
       terms(m) = L % levels(k) * levels
       do s = 1, 2
          n = conditions % body(s)
          if (n == 0) cycle
          do i = 1, 7
             j = 7 * (n - 1) + i
             kinematics(i) = zero
             rates(i)      = zero
             motion(i)     = zero
             if (.not. reads(j)) cycle
             kinematics(i) = slope(j) * mu
             rates(i)      = slope(j) * nu
             motion(i)     = reaction * slope(j)
          end do
          associate (owner => this % body_lagrangians(n))
            terms(m + 1) = owner % kinematics * continuous_residual(omega, kinematics)
            terms(m + 2) = owner % rates * continuous_residual(omega, rates)
            terms(m + 3) = owner % motion * continuous_residual(omega, motion)
          end associate
          m = m + 3
       end do
       ! the forces of the reaction on the bodies along each direction,
       ! reaction dc/du: a joint of two bodies' to pairs, a joint to the
       ! frame's to frame
       do d = 1, 3
          force = reaction * conditions % field(k) % partial(this % bodies(conditions % body(1)) % u(d))
          if (conditions % body(2) > 0) then
             this % pairs(d) = this % pairs(d) + force &
                  & + reaction * conditions % field(k) % partial(this % bodies(conditions % body(2)) % u(d))
          else
             this % frame(d) = this % frame(d) + force
          end if
       end do
       ! the moment of a joint to the frame about the ground's origin, in
       ! the ground's axes: about the body's centre E Q / 2, Q the
       ! reaction's generalized force on the Euler parameters and E =
       ! [-eps, eta I + eps^x], so that a rotation delta pi does the work
       ! Q . delta p = (E Q / 2) . delta pi; and the moment of the force at
       ! the centre, (centre + u) x F. The generalized forces on the body
       ! are those of its motion above, the frame's joint's last body
       if (conditions % body(2) == 0) then
          associate (b => this % bodies(conditions % body(1)))
            turning      = cross(b % eps, motion(5:7))
            arm          = [(b % centre(d) + b % u(d), d = 1, 3)]
            force_moment = cross(arm, motion(1:3))
            do d = 1, 3
               this % frame_moment(d) = this % frame_moment(d) + 0.5_dp * ((-1.0_dp) * b % eps(d) * motion(4) &
                    &                 + b % eta * motion(4 + d) + turning(d)) + force_moment(d)
            end do
          end associate
       end if
       ! the power of the reaction, -reaction dc/dt, of a condition
       ! that reads time explicitly
       if (allocated(conditions % time_rate)) then
          this % power = this % power - reaction * conditions % time_rate(k)
          cycle
       end if
       if (conditions % field(k) % component(1) % num_position_coordinates() == 0) cycle
       this % power = this % power - reaction * conditions % field(k) % partial(this % t)
    end do
    L % continuous_lagrangian = sum(terms(:m))
    added % reaction = reactions
    this % guess     = [this % guess, guessed]
    this % condition = [this % condition, conditions % field]
    this % reaction  = [this % reaction, reactions]
    this % initial   = [this % initial, initial]
    this % joints    = [this % joints, added]
    ! the joint's Lagrangian at the joint's number, the capacity doubled
    ! where it is full, so that a Lagrangian is copied a bounded number
    ! of times however many joints follow it
    n = size(this % joints)
    if (n > size(this % joint_lagrangians)) then
       allocate(grown(2 * n))
       grown(:n - 1) = this % joint_lagrangians(:n - 1)
       call move_alloc(grown, this % joint_lagrangians)
    end if
    this % joint_lagrangians(n) = L
    call this % record_owner(OWNER_JOINT, n, omega)
    n = size(this % explicit) + size(conditions % explicit)
    this % rate        = reshape([this % rate, conditions % rate], [12, n])
    this % explicit    = [this % explicit, conditions % explicit]
    this % rate_bodies = reshape([this % rate_bodies, (conditions % body, k = 1, size(conditions % explicit))], [2, n])
    call this % restate_velocities()

  end subroutine joint

  !===================================================================!
  ! THE FORCE OF A JOINT on one of its bodies along each direction,
  ! lambda dc/du summed over its conditions, u the body's displacement:
  ! a field of time. Invalid input: a joint not of the mechanism, or a
  ! body the joint does not join.
  !===================================================================!

  function force(this, joint, body) result(f)

    class(mechanism), intent(in) :: this
    character(len=*), intent(in) :: joint, body
    type(continuous_field) :: f(3)

    integer :: j, b, k, d

    j = this % joint_number(joint)
    b = 0
    do k = 1, 2
       if (this % joints(j) % body(k) == 0) cycle
       if (this % bodies(this % joints(j) % body(k)) % name == body) b = this % joints(j) % body(k)
    end do
    if (b == 0) error stop 'multibody_dynamics: a joint''s force is on a body it joins'
    associate (g => this % joints(j))
      do d = 1, 3
         f(d) = g % reaction(1) * g % condition(1) % partial(this % bodies(b) % u(d))
         do k = 2, size(g % condition)
            f(d) = f(d) + g % reaction(k) * g % condition(k) % partial(this % bodies(b) % u(d))
         end do
      end do
    end associate

  end function force

  !===================================================================!
  ! THE RATE OF WORK OF A JOINT on the motion, -lambda dc/dt summed
  ! over its conditions that read time explicitly, zero where none
  ! does: a driver's power. Invalid input: a joint not of the
  ! mechanism.
  !===================================================================!

  function rate_of_work(this, joint) result(p)

    class(mechanism), intent(in) :: this
    character(len=*), intent(in) :: joint
    type(continuous_field) :: p

    integer :: j, k

    j = this % joint_number(joint)
    p = 0.0_dp * this % t
    associate (g => this % joints(j))
      do k = 1, size(g % condition)
         if (allocated(g % time_rate)) then
            p = p - g % reaction(k) * g % time_rate(k)
            cycle
         end if
         if (g % condition(k) % component(1) % num_position_coordinates() == 0) cycle
         p = p - g % reaction(k) * g % condition(k) % partial(this % t)
      end do
    end associate

  end function rate_of_work

  !===================================================================!
  ! THE DEFECT OF THE PRINCIPLE OF VIRTUAL WORK, of order 1 or 2: the
  ! reactions' work on the part of the computed rate of the coordinates,
  ! or of the velocities, that differs from the velocities, or the
  ! accelerations, the motion's laws state,
  !
  !      order 1   lambda dc/dq (q_t - v)   a power
  !      order 2   lambda dc/dq (v_t - w)   a power per unit time
  !
  ! summed over the joints' conditions and each body's norm: zero for
  ! an exact motion, on which mu and nu vanish, and for a computed one
  ! the reactions' work on what the conditions' multipliers mu and nu
  ! correct, W (q_t - v) = -dc/dq mu and W (v_t - w) = -dc/dq nu.
  !===================================================================!

  function defect(this, order) result(f)

    class(mechanism), intent(in) :: this
    integer         , intent(in) :: order
    type(continuous_field) :: f

    type(continuous_field) :: slope
    type(continuous_field), allocatable :: parts(:)
    type(expression) :: form
    integer :: i, j, n

    if (order < 1 .or. order > 2) error stop 'multibody_dynamics: a defect is of order 1 or 2'
    allocate(parts(size(this % condition) * size(this % coordinate)))
    n = 0
    do i = 1, size(this % condition)
       form = jet_form(this % condition(i) % component(1))
       do j = 1, size(this % coordinate)
          if (form % highest_order_read(this % coordinate(j) % index(1)) < 0) cycle
          slope = this % condition(i) % partial(this % coordinate(j))
          n     = n + 1
          if (order == 1) then
             parts(n) = this % reaction(i) * slope * (this % coordinate(j) % derivative([this % t]) - this % velocity(j))
          else
             parts(n) = this % reaction(i) * slope * (this % velocity(j) % derivative([this % t]) - this % acceleration(j))
          end if
       end do
    end do
    if (n == 0) then
       f = 0.0_dp * this % t
    else
       f = balanced_sum(parts(:n))
    end if

  end function defect

  ! the norm of a body's Euler parameters less one, its condition
  function normalized(b) result(c)
    type(rigid_body), intent(in) :: b
    type(continuous_field) :: c
    c = b % eta * b % eta + b % eps(1) * b % eps(1) + b % eps(2) * b % eps(2) + b % eps(3) * b % eps(3) - 1.0_dp
  end function normalized

  ! the number of a joint among the mechanism's, by its name
  integer function joint_number(this, joint)
    class(mechanism), intent(in) :: this
    character(len=*), intent(in) :: joint
    integer :: j
    joint_number = 0
    do j = 1, size(this % joints)
       if (this % joints(j) % name == joint) joint_number = j
    end do
    if (joint_number == 0) error stop 'multibody_dynamics: no joint of the mechanism is named ' // joint
  end function joint_number

  !===================================================================!
  ! THE INITIAL VELOCITIES restated: of every body, the velocity v of
  ! its centre and its angular velocity w nearest those stated in the
  ! kinetic energy whose rate of every condition is zero. The
  ! correction d from the stated x_s solves
  !
  !      [ M  A^T ] [ d  ]   [      0       ]
  !      [ A   0  ] [ mu ] = [ -(A x_s + c) ],
  !
  ! M the bodies' masses and inertias, A the rates' rows and c their
  ! explicit parts, so that stated velocities whose every rate is zero
  ! have the correction zero, to every digit. A body's rows of the
  ! initial data are formed again where its correction is not zero, or
  ! was not after an earlier joint. Invalid input: conditions whose
  ! rates are dependent, which the factorisation finds singular.
  !===================================================================!

  subroutine restate_velocities(this)

    class(mechanism), intent(inout) :: this

    type(dense_factorisation) :: factors
    real(dp), allocatable :: system(:,:), right(:), solution(:)
    real(dp) :: x(6)
    integer  :: nb, nr, b, r, j, i, column, row

    nb = size(this % bodies)
    nr = size(this % explicit)
    allocate(system(6 * nb + nr, 6 * nb + nr), right(6 * nb + nr), source=0.0_dp)
    do b = 1, nb
       column = 6 * (b - 1)
       do i = 1, 3
          system(column + i, column + i) = this % bodies(b) % mass
       end do
       system(column + 4:column + 6, column + 4:column + 6) = this % bodies(b) % inertia
    end do
    do r = 1, nr
       row = 6 * nb + r
       right(row) = -this % explicit(r)
       do j = 1, 2
          b = this % rate_bodies(j, r)
          if (b == 0) cycle
          column = 6 * (b - 1)
          system(row, column + 1:column + 6) = system(row, column + 1:column + 6) + this % rate(6 * j - 5:6 * j, r)
          system(column + 1:column + 6, row) = system(row, column + 1:column + 6)
          right(row) = right(row) - dot_product(this % rate(6 * j - 5:6 * j, r), this % stated_velocity(:, b))
       end do
    end do
    if (all(right == 0.0_dp)) then
       allocate(solution(6 * nb + nr), source=0.0_dp)
    else
       call factors % factorise(system, epsilon(1.0_dp), equilibrated=.true.)
       if (factors % singular()) then
          error stop 'multibody_dynamics: the rates of the joints'' conditions at the first instant are dependent'
       end if
       call factors % substitute(right, solution, transposed=.false.)
    end if

    ! the rows of the velocity of each body corrected, now or after an
    ! earlier joint
    do b = 1, nb
       if (all(solution(6 * b - 5:6 * b) == 0.0_dp) .and. .not. this % corrected(b)) cycle
       this % corrected(b) = any(solution(6 * b - 5:6 * b) /= 0.0_dp)
       x = this % stated_velocity(:, b) + solution(6 * b - 5:6 * b)
       associate (body => this % bodies(b), first => this % velocity_row(b))
         do i = 1, 3
            this % initial(first + i - 1) = body % velocity(i) - x(i)
            this % initial(first + 3 + i) = body % velocity(4 + i) - x(3 + i) / 2.0_dp
         end do
       end associate
    end do

  end subroutine restate_velocities

  !===================================================================!
  ! AN ELASTIC PART fixed to a body: an elastic body (operation_
  ! elasticity), a beam, a plate or a solid, its fields of time and of
  ! the space of its manifold, in the axes of the body it is fixed to,
  ! its point X + d at root + (X + d)_s e_s + (X + d)_c e_c + (X + d)_f
  ! e_f in the body's reference axes, which the body moves. Its density
  ! over its space is its kinetic energy less its strain energy W and
  ! its potential energy.
  !
  ! Generated from a placement (elastic_hypotheses, passed as
  ! generated), the kinetic energy and the weight are generated as its
  ! strain energy was: every material point X of the placement, at its
  ! place x(X) in the body's reference axes, moved by the body to p, its
  ! kinetic energy at its rate Dp along the motion (rate_of) and its
  ! potential energy, integrated against the mass over the coordinates
  ! the part's space does not resolve, the integral of its strain
  ! energy (operation_placement, integrate),
  !
  !      int (|Dp|^2/2 + g.p) dm - W.
  !
  ! The rates are the mechanism's, its velocities in place of the time
  ! derivatives of the body's coordinates, as for a rigid body; so the
  ! body's own kinetic_energy (material_body), the time derivative of
  ! the placement, is not the one read here. The section's moments,
  ! their turning by the twist and the slopes, the propeller moment, the
  ! rotary inertia of the bending and the gyroscopic coupling of flap
  ! and twist follow from the placement and its turn to the second
  ! order, and their laws from the one stationarity along the region
  ! and the motion (stationarity_of); none is written.
  !
  ! Written by hand (operation_elasticity), the kinetic energy is that
  ! of its point at the rate Dp and of its turning, at the body's
  ! angular velocity and the rate of its own rotation, with the moments
  ! of inertia its space does not resolve turned by that rotation,
  !
  !      m |Dp|^2/2 + w.R J0 R^T w/2 - W + m g.p,
  !
  ! m its mass per unit of its measure, J0 its moments about its own
  ! axes, R the rotation of its section about the axis it turns about
  ! (a beam's twist, a plate's slope across the span) and W its strain
  ! energy. The moments turn with the section, so that a section whose
  ! moments differ, turning at an angle to the body's angular velocity,
  ! meets the moment that pulls it toward the plane of the turning (the
  ! propeller moment). Its
  ! Lagrangian pairs the rows of its deformation f, the stationarity of
  ! its density L along its region and along the motion
  ! (stationarity_of), the outer derivatives read by the basis as
  ! fluxes, with a multiplier of its own, named after the part, and
  ! adds the integral over its region of dL/dq - D(dL/dv) to the
  ! motion of the body, paired with that body's
  ! multiplier of motion, an exact zero in the row of a coordinate its
  ! density does not read,
  !
  !      f   E_f(L) along the region and time       <part>_deformation
  !      w   integral of dL/dq - D(dL/dv)           the body's motion
  !
  ! A LOAD on the part, passed as load, is a force l per unit of its
  ! measure along its axes e_s, e_c and e_f, at the point X + d of its
  ! reference line (of its reference surface for a plate) and not where
  ! a stated section's offset moves it, so that a beam's load acts on
  ! its elastic axis: a field of the part's manifold, such as the lift
  ! and the drag of the air. It turns with the body and not with the
  ! part's slopes; in the ground's axes, C the body's rotation,
  !
  !      F  =  C^T (l_s e_s + l_c e_c + l_f e_f),
  !
  ! a follower force, which no potential gives. By the principle of
  ! Lagrange and d'Alembert its work on a virtual motion of the point
  ! p where the body moves it, F . dp with the force fixed, joins the
  ! variation (virtual_work). Its generalized force in the k-th
  ! coordinate of the body is F . dp/dq_k, and in the deformation, C
  ! a rotation so that F . C^T e = l . e on each axis, l . d(X + d)/df,
  !
  !      f   E_f(L) + l . d(X + d)/df                   <part>_deformation
  !      w   integral of dL/dq - D(dL/dv) + F . dp/dq   the body's motion
  !
  ! so that the body, and the joints and the frame beyond it, bear the
  ! load with the part. Its force and its power join neither the
  ! frame's force nor the mechanism's power, which remain those of the
  ! joints to the frame and of the drivers (rotorcraft_monitors).
  !
  ! On a beam the load may have a fourth component, a moment m per unit
  ! length about the axis e_s, such as the air's moment about the
  ! elastic axis. It does the work m delta phi on a virtual twist of the
  ! section, and its moment m C^T e_s the work on a virtual turn of the
  ! body, whose generalized force in the k-th coordinate is m e_s .
  ! dw/dv_k, w the body's angular velocity in its axes (virtual_work):
  !
  !      f   ... + m dphi/df
  !      w   ... + integral of m e_s . dw/dv
  !
  ! At the root, where the program states its conditions, the part's
  ! clamp is zero at each level, its fields, their rates and their
  ! accelerations; it begins at rest in the body's axes, or with the
  ! rates of its fields a caller passes as initial_rates, one for each
  ! unknown in its order, each zero with its clamp at the root, and
  ! its estimate is zero.
  !
  ! On a manifold of its own, of the body's time, the part reads the
  ! body by pullbacks of its coordinates, their velocities and their
  ! accelerations, whose laws are the body's own manifold's: its
  ! Lagrangian adds nothing in the rows of the coordinates and the
  ! velocities and its reactions in the rows of the accelerations, each
  ! paired with a multiplier of its manifold named as the body's, and
  ! the join of the images of the two manifolds adds them into the
  ! body's rows (joined_residual),
  !
  !      q, v    0                                      <body>_kinematics, _rates
  !      w       integral of dL/dq - D(dL/dv)           <body>_motion
  !
  ! A caller whose own laws on the part's manifold read the body's
  ! motion pulls the body back first (rigid_body, pulled_back) and
  ! passes it as host_pullback, so that the part reads the same pullbacks
  ! and each unknown is pulled back once.
  !===================================================================!

  subroutine elastic(this, omega, body, b, root, axes, host_pullback, initial_rates, generated, load)

    class(mechanism)         , intent(inout)        :: this
    type(continuous_manifold), intent(inout)        :: omega
    type(elastic_body)       , intent(in)           :: body
    type(rigid_body)         , intent(in)           :: b
    real(dp)                 , intent(in)           :: root(3), axes(3,3)
    type(rigid_body)         , intent(in), optional :: host_pullback
    type(continuous_field)   , intent(in), optional :: initial_rates(:)
    class(placement)         , intent(in), optional :: generated
    type(continuous_field)   , intent(in), optional :: load(:)

    type(elastic_part) :: part
    type(mechanism) :: frame
    type(rigid_body) :: carrier
    type(continuous_field) :: position(3), centre(3), p(3), rate, turning(3), body_rate(3), own(3), energy, kinetic
    type(continuous_field) :: zero, inertia, coordinates(7), reactions(7), kinematics, rates, motion
    type(continuous_field) :: section(3,3), cosine, sine
    type(continuous_field) :: place(3), coordinate
    type(continuous_field) :: reference(3), placed(3), loaded(3), force(3), moved_axis(3), integrand
    type(continuous_field) :: turning_rate(3)
    type(expression) :: twist_form
    type(continuous_field), allocatable :: rows(:), unresolved(:)
    type(continuous_residual) :: law(3)
    type(elastic_body_lagrangian) :: L
    type(expression) :: form, forms(3)
    logical :: stated, pulled, known(3,3), begun
    real(dp) :: axis(3)
    integer :: k, i, j, n, ia, ib, ic, ka, kb

    part % body = body
    part % root = root
    part % axes = axes
    part % base = b
    n = size(body % unknowns)
    this % deformation = [this % deformation, body % unknowns]

    ! the body as the part reads it, and the mechanism on the part's
    ! manifold that forms the rates there: on the body's manifold, the
    ! body and the mechanism's own unknowns; on a manifold of its own,
    ! the pullbacks of the body's unknowns and the part's deformation
    if (allocated(this % planet)) error stop 'multibody_dynamics: an elastic part in a planet''s gravity is not stated'
    pulled  = .not. b % u(1) % on % matches(omega % identity)
    carrier = b
    if (pulled) then
       if (present(host_pullback)) then
          carrier = host_pullback
       else
          carrier = b % pulled_back(omega)
       end if
       frame = this % part_frame(omega, carrier, body % unknowns)
    else
       frame = mechanism(this % t, this % gravity)
       frame % coordinate   = this % coordinate
       frame % velocity     = this % velocity
       frame % acceleration = this % acceleration
       frame % deformation  = this % deformation
    end if

    if (present(generated)) then
       ! generated: the place x(X) of every material point of the
       ! placement in the body's reference axes, moved by the body to p;
       ! the kinetic energy of the point and its potential energy,
       ! integrated against the mass over the coordinates the part's
       ! space does not resolve, the integral of its strain energy
       do k = 1, 3
          axis     = 0.0_dp
          axis(k)  = 1.0_dp
          place(k) = generated % dot(continuous_field(generated % material, axis))
       end do
       do k = 1, 3
          centre(k) = root(k) + axes(k, 1) * place(1) + axes(k, 2) * place(2) + axes(k, 3) * place(3)
       end do
       p      = carrier % moved(centre)
       energy = combination(this % gravity, p)
       do k = 1, 3
          rate   = frame % rate_of(p(k))
          energy = energy + 0.5_dp * (rate * rate)
          if (k == 1) then
             kinetic = 0.5_dp * (rate * rate)
          else
             kinetic = kinetic + 0.5_dp * (rate * rate)
          end if
       end do
       allocate(unresolved(0))
       do k = 2, size(generated % region)
          coordinate = generated % material_coordinate(k)
          if (any([(body % coordinate(j) % coordinate == coordinate % coordinate, j = 1, size(body % coordinate))])) cycle
          unresolved = [unresolved, coordinate]
       end do
       ! the terms, each integrated alone; the rows read energy
       part % kinetic       = generated % integrate(kinetic, along=unresolved)
       part % gravitational = generated % integrate(combination(-this % gravity, p), along=unresolved)
       energy = generated % integrate(energy, along=unresolved) - body % energy
    else
       ! its point and where the body moves it; the kinetic energy of the
       ! point and that of the turning
       position = body % position()
       do k = 1, 3
          centre(k) = root(k) + axes(k, 1) * position(1) + axes(k, 2) * position(2) + axes(k, 3) * position(3)
       end do
       p = carrier % moved(centre)
       rate   = frame % rate_of(p(1))
       energy = rate * rate
       do k = 2, 3
          rate   = frame % rate_of(p(k))
          energy = energy + rate * rate
       end do
       energy    = (body % mass / 2.0_dp) * energy
       body_rate = carrier % angular_velocity()
       do j = 1, 3
          if (body % turning(j)) own(j) = body % rotation(j) % derivative([frame % t])
       end do
       do k = 1, 3
          turning(k) = body_rate(k)
          do j = 1, 3
             if (body % turning(j) .and. axes(k, j) /= 0.0_dp) turning(k) = turning(k) + axes(k, j) * own(j)
          end do
       end do
       ! the moments of inertia of the section in its own axes, J0 those
       ! about the axes it states as rotary, turned by the rotation of the
       ! section about the one axis a it turns about: R J0 R^T, the axes
       ! b and c following a in the order 1, 2, 3,
       !
       !      J_bb = J0_b cos^2 + J0_c sin^2,   J_cc = J0_b sin^2 + J0_c cos^2,
       !      J_bc = (J0_b - J0_c) sin cos,
       !
       ! and in the body's reference axes J_ij, the sum of a_ik J_kl a_jl
       known = .false.
       do k = 1, 3
          if (.not. body % rotary(k)) cycle
          section(k, k) = body % moments(k)
          known(k, k)   = .true.
       end do
       if (count(body % turning) > 1) error stop 'multibody_dynamics: an elastic part whose section turns &
            &about two axes is not stated'
       do ia = 1, 3
          if (.not. body % turning(ia)) cycle
          ib = modulo(ia, 3) + 1
          ic = modulo(ib, 3) + 1
          if (.not. (body % rotary(ib) .or. body % rotary(ic))) cycle
          cosine = cos(body % rotation(ia))
          sine   = sin(body % rotation(ia))
          if (body % rotary(ib) .and. body % rotary(ic)) then
             section(ib, ib) = body % moments(ib) * cosine * cosine + body % moments(ic) * sine * sine
             section(ic, ic) = body % moments(ib) * sine * sine + body % moments(ic) * cosine * cosine
             section(ib, ic) = (body % moments(ib) - body % moments(ic)) * sine * cosine
          else if (body % rotary(ib)) then
             section(ib, ib) = body % moments(ib) * cosine * cosine
             section(ic, ic) = body % moments(ib) * sine * sine
             section(ib, ic) = body % moments(ib) * sine * cosine
          else
             section(ib, ib) = body % moments(ic) * sine * sine
             section(ic, ic) = body % moments(ic) * cosine * cosine
             section(ib, ic) = body % moments(ic) * sine * cosine * (-1.0_dp)
          end if
          section(ic, ib) = section(ib, ic)
          known(ib, ib) = .true.
          known(ic, ic) = .true.
          known(ib, ic) = .true.
          known(ic, ib) = .true.
       end do
       do i = 1, 3
          do j = i, 3
             stated = .false.
             do ka = 1, 3
                do kb = 1, 3
                   if (.not. known(ka, kb)) cycle
                   if (axes(i, ka) * axes(j, kb) == 0.0_dp) cycle
                   if (stated) then
                      inertia = inertia + section(ka, kb) * (axes(i, ka) * axes(j, kb))
                   else
                      inertia = section(ka, kb) * (axes(i, ka) * axes(j, kb))
                      stated  = .true.
                   end if
                end do
             end do
             if (.not. stated) cycle
             if (i == j) then
                energy = energy + (inertia / 2.0_dp) * turning(i) * turning(i)
             else
                energy = energy + inertia * turning(i) * turning(j)
             end if
          end do
       end do

       ! less the strain energy, and the potential energy in gravity
       part % kinetic       = energy
       part % gravitational = body % mass * combination(-this % gravity, p)
       energy = energy - body % energy + body % mass * combination(this % gravity, p)
    end if

    part % t          = frame % t
    part % lagrangian = energy
    this % parts = [this % parts, part]

    ! its Lagrangian: the rows of its deformation, and its reactions in
    ! the body's rows of motion
    allocate(rows(n))
    do k = 1, n
       rows(k) = frame % stationarity_of(energy, body % unknowns(k), along=body % coordinate)
    end do
    zero        = continuous_field(omega, [0.0_dp])
    coordinates = [carrier % u, carrier % eta, carrier % eps]
    if (present(load)) then
       if (size(load) /= 3 .and. .not. (size(load) == 4 .and. body % kind == BODY_BEAM)) error stop &
            & 'multibody_dynamics: a load on an elastic part is a force along its three axes, and on a beam &
            &also a moment about its span'
       ! the load's point X + d on the reference line, in the part's
       ! axes, in the body's reference axes, and where the body moves it
       reference = [body % coordinate(1) + body % u, body % v, body % w]
       if (body % kind >= BODY_PLATE) reference(2) = body % coordinate(2) + body % v
       if (body % kind == BODY_SOLID) reference(3) = body % coordinate(3) + body % w
       do k = 1, 3
          placed(k) = root(k) + axes(k, 1) * reference(1) + axes(k, 2) * reference(2) + axes(k, 3) * reference(3)
       end do
       loaded = carrier % moved(placed)
       ! the force in the ground's axes, C^T (l_s e_s + l_c e_c + l_f e_f)
       do j = 1, 3
          moved_axis = carrier % direction(axes(:, j))
          do k = 1, 3
             if (j == 1) then
                force(k) = load(1) * moved_axis(k)
             else
                force(k) = force(k) + load(j) * moved_axis(k)
             end if
          end do
       end do
       ! its generalized force in the deformation, l . d(X + d)/df
       do j = 1, 3
          forms(j) = jet_form(reference(j) % component(1))
       end do
       do k = 1, n
          do j = 1, 3
             if (forms(j) % highest_order_read(body % unknowns(k) % index(1)) < 0) cycle
             rows(k) = rows(k) + load(j) * reference(j) % partial(body % unknowns(k))
          end do
       end do
       ! a beam's moment about its span, m dphi/df in the twist's row
       if (size(load) == 4) then
          twist_form = jet_form(body % phi % component(1))
          do k = 1, n
             if (twist_form % highest_order_read(body % unknowns(k) % index(1)) < 0) cycle
             rows(k) = rows(k) + load(4) * body % phi % partial(body % unknowns(k))
          end do
          turning_rate = carrier % angular_velocity()
       end if
       do j = 1, 3
          forms(j) = jet_form(loaded(j) % component(1))
       end do
    end if
    form = jet_form(energy % component(1))
    do k = 1, 7
       ! the density's reaction where it reads the coordinate or its
       ! velocity, and the load's generalized force F . dp/dq_k
       begun = .false.
       if (form % highest_order_read(coordinates(k) % index(1)) >= 0 .or. &
            & form % highest_order_read(carrier % velocity(k) % index(1)) >= 0) then
          call accumulate(integrand, energy % partial(coordinates(k)) &
               &                    - frame % rate_of(energy % partial(carrier % velocity(k))), begun)
       end if
       if (present(load)) then
          do j = 1, 3
             if (forms(j) % highest_order_read(coordinates(k) % index(1)) < 0) cycle
             call accumulate(integrand, force(j) * loaded(j) % partial(coordinates(k)), begun)
          end do
          ! the moment about the span on the body's turn, m e_s . dw/dv_k
          if (size(load) == 4 .and. k >= 4) then
             do j = 1, 3
                if (axes(j, 1) == 0.0_dp) cycle
                call accumulate(integrand, (axes(j, 1) * load(4)) * turning_rate(j) % partial(carrier % velocity(k)), &
                     & begun)
             end do
          end if
       end if
       reactions(k) = zero
       if (begun) reactions(k) = integral(integrand, over=omega % space())
    end do
    law(1) = continuous_residual(omega, rows)
    law(2) = continuous_residual(omega, reactions)
    L % deformation = law(1) % multiplier(multiplier_name(body % name, 'deformation'))
    if (pulled) then
       law(3)     = continuous_residual(omega, [(zero, k = 1, 7)])
       kinematics = law(3) % multiplier(multiplier_name(b % name, 'kinematics'))
       rates      = law(3) % multiplier(multiplier_name(b % name, 'rates'))
       motion     = law(2) % multiplier(multiplier_name(b % name, 'motion'))
       L % continuous_lagrangian = L % deformation * law(1) + kinematics * law(3) + rates * law(3) + motion * law(2)
    else
       L % continuous_lagrangian = L % deformation * law(1) + this % body_lagrangians(b % number) % motion * law(2)
    end if
    this % part_lagrangians = [this % part_lagrangians, L]
    call this % record_owner(OWNER_PART, size(this % part_lagrangians), omega)

    ! at the first instant at rest in the body's axes and not
    ! accelerated there, so that its law of motion gives its
    ! equilibrium in the turning body, stretched and bent by the
    ! turning and by gravity, or with initial_rates, moving at them and
    ! not accelerated, so that it vibrates freely about that equilibrium; its clamp
    ! zero at the root at each level, the fields, their rates and their
    ! accelerations; the estimate zero, and that of each pullback the
    ! body's estimate on the time of the part's manifold, at every
    ! point of its space as at the first, where the pullback is the
    ! body's unknown
    if (present(initial_rates)) then
       if (size(initial_rates) /= n) error stop 'multibody_dynamics: an elastic part''s initial rates are one &
            &for each unknown'
       do k = 1, n
          this % initial = [this % initial, body % unknowns(k) % derivative([frame % t]) - initial_rates(k)]
       end do
    else
       do k = 1, n
          this % initial = [this % initial, body % unknowns(k) % derivative([frame % t])]
       end do
    end if
    do k = 1, n
       this % initial = [this % initial, body % unknowns(k) % derivative([frame % t, frame % t])]
    end do
    do k = 1, size(body % clamp)
       this % root = [this % root, body % clamp(k)]
    end do
    do k = 1, size(body % clamp)
       this % root = [this % root, body % clamp(k) % derivative([frame % t])]
    end do
    do k = 1, size(body % clamp)
       this % root = [this % root, body % clamp(k) % derivative([frame % t, frame % t])]
    end do
    zero = continuous_field(omega, [0.0_dp])
    do k = 1, n
       this % guess = [this % guess, zero]
    end do
    if (pulled) then
       this % guess = [this % guess, continued_motion(omega, frame % t, b % centre, &
            & this % estimated_velocity(1:3, b % number), this % estimated_velocity(4:6, b % number))]
    end if

  end subroutine elastic

  !===================================================================!
  ! THE SECOND VARIATION of the terms of the n-th elastic part's
  ! Lagrangian L = T - V - V_g (elastic_part) at nodes of a solution.
  ! At each node, the Hessian of each term's density in the rows of the
  ! solution's jet there that the terms read of the part's unknowns,
  ! their places and their rates: at the equilibrium, the jet with the
  ! part's rates and accelerations zero and its places as solved, and
  ! at rest, every row of the part's jet zero. The rows of the other
  ! unknowns, those of the body the part is fixed to or their
  ! pullbacks, are as solved at both. The two Hessians differ by the
  ! deformation; in the potential energy that difference is the
  ! geometric stiffness of the prestress. Each row of a Hessian is the
  ! gradient of the term's partial in one jet, read on the tuple as the
  ! library reads a field there (prepared_on), so that a term's second
  ! variation along a motion of the part, its jet z at the nodes, is
  ! the sum over the nodes of the weight times z^T H z, and the
  ! stiffness of a mode is the block of the places in -L, the kinetic
  ! energy's with its sign reversed,
  !
  !      v = rotor % second_variation(n, at=solution, nodes=node_of(:, 1))
  !      v % at_equilibrium(term, m, a, b)   the term's Hessian at nodes(m)
  !                                          in the rows v % rows(a), (b)
  !
  ! Invalid input: a part the mechanism does not have, a solution that
  ! does not store its jet at the nodes, a part whose unknowns are
  ! differentiated along a coordinate its body does not have, a rule
  ! that stores a component of a part's unknown the rows do not name,
  ! or a term that reads a component the rule at the nodes does not
  ! store: a derivative along several coordinates, as a plate's strain
  ! energy reads w_xy, whose part of the Hessian would be lost.
  !===================================================================!

  function second_variation(this, n, at, nodes) result(v)

    class(mechanism)    , intent(in) :: this
    integer             , intent(in) :: n
    type(discrete_field), intent(in) :: at
    integer             , intent(in) :: nodes(:)
    type(term_variation)             :: v

    integer, parameter :: num_terms = 3
    type(expression)                    :: rule
    type(continuous_field)              :: terms(num_terms), jet, partial
    type(continuous_field), allocatable :: along(:)
    type(tuple_evaluation)              :: whole(0:num_terms), leaf
    type(tuple_evaluation), allocatable :: first(:,:)
    logical , allocatable :: read(:,:), chosen(:)
    integer , allocatable :: rows(:), unknowns(:), orders(:,:), components(:), coordinates(:), at_row(:)
    integer , allocatable :: row_orders(:)
    real(dp), allocatable :: design(:), position(:), tuple(:), equilibrium(:), rest(:), derivatives(:)
    real(dp)              :: value, terms_sum, largest
    integer               :: k, f, d, c, a, o, i, j, m, nh, nb, states, width

    if (n < 1 .or. n > size(this % parts)) error stop 'multibody_dynamics: the second variation is of a part the &
         &mechanism has'
    if (.not. allocated(at % node_jet)) error stop 'multibody_dynamics: the second variation is read at the nodes &
         &of a solution that stores its jet there'
    associate (part => this % parts(n), body => this % parts(n) % body)
      if (allocated(at % node_rule)) then
         rule = at % node_rule
      else
         rule = at % rule
      end if
      design      = at % on % expansion % values()
      terms       = [part % kinetic, body % energy, part % gravitational]
      v % terms   = [character(len=16) :: 'kinetic', 'potential', 'gravitational']
      nb          = size(body % coordinate)
      coordinates = [(body % coordinate(j) % coordinate, j = 1, nb)]

      ! the rows of the part's unknowns in the rule, as the library lays
      ! them out (jet_slots): of each unknown its value and its rates,
      ! then its derivatives along each later coordinate at each order
      ! in time they are mixed with; orders(1, :) in time, orders(1 + j,
      ! :) along the body's j-th coordinate. Every component the rule
      ! stores of a part's unknown is a row.
      allocate(rows(0), unknowns(0), orders(1 + nb, 0), row_orders(1 + nb))
      states = rule % num_fields() - rule % num_multipliers()
      do k = 1, size(body % unknowns)
         f = body % unknowns(k) % index(1)
         do d = 0, rule % degree_of_field(f)
            row_orders = 0
            row_orders(1) = d
            call add_row(rule % offset_of_field(f) + d + 1, k, row_orders)
         end do
         do c = FIRST_COORDINATE + 1, rule % num_coordinates()
            j = findloc(coordinates, c, 1)
            if (j == 0) error stop 'multibody_dynamics: a part''s unknown is differentiated along a coordinate its &
                 &body does not have'
            do a = 0, rule % mixed_degree(f)
               do o = 1, rule % degree_along(c)
                  row_orders = 0
                  row_orders([1, 1 + j]) = [a, o]
                  call add_row(rule % component_at(c, o, f, a) + 1, k, row_orders)
               end do
            end do
         end do
         if (f < states) then
            width = rule % offset_of_field(f + 1) - rule % offset_of_field(f)
         else
            width = rule % num_components() - rule % offset_of_field(f)
         end if
         if (count(unknowns == k) /= width) error stop 'multibody_dynamics: a part''s unknown stores a component the &
              &second variation does not name'
      end do

      ! each term prepared on the rule, and the rows of places and rates
      ! of the part that it reads; L beside them, for the split. A term
      ! that reads a component the rule does not lay out, a derivative
      ! along several coordinates such as a plate's w_xy, which jet_slots
      ! leaves without a slot, would lose that component's part of its
      ! Hessian without a sign, and is refused.
      allocate(read(num_terms, size(rows)), source=.false.)
      do i = 0, num_terms
         if (i == 0) then
            whole(i) = part % lagrangian % prepared_on(rule)
         else
            whole(i) = terms(i) % prepared_on(rule)
         end if
         call whole(i) % form % read_components(components)
         if (any(whole(i) % slot(components) < 1)) error stop 'multibody_dynamics: a term of the part''s &
              &Lagrangian reads a component its solution does not store at the nodes, a derivative along several &
              &coordinates such as a plate''s w_xy; its second variation would lose that component''s part'
         if (i == 0) cycle
         do m = 1, size(components)
            a = findloc(rows, whole(i) % slot(components(m)), 1)
            if (a > 0) read(i, a) = orders(1, a) <= 1
         end do
      end do
      chosen       = any(read, dim=1)
      at_row       = pack([(a, a = 1, size(rows))], chosen)
      v % rows     = rows(at_row)
      v % unknowns = unknowns(at_row)
      v % orders   = orders(:, at_row)
      nh           = size(at_row)

      ! the partial of each term in the jet of each row it reads,
      ! prepared on the rule; the jet at the row the layout gives it
      allocate(first(num_terms, nh))
      do a = 1, nh
         allocate(along(0))
         do o = 1, v % orders(1, a)
            along = [along, part % t]
         end do
         do j = 1, nb
            do o = 1, v % orders(1 + j, a)
               along = [along, body % coordinate(j)]
            end do
         end do
         if (size(along) == 0) then
            jet = body % unknowns(v % unknowns(a))
         else
            jet = body % unknowns(v % unknowns(a)) % derivative(along)
         end if
         deallocate(along)
         leaf = jet % prepared_on(rule)
         call leaf % form % read_components(components)
         if (size(components) /= 1) error stop 'multibody_dynamics: a jet of a part reads one component'
         if (leaf % slot(components(1)) /= v % rows(a)) error stop 'multibody_dynamics: a jet of a part is not at &
              &the row the layout of the rule gives it'
         do i = 1, num_terms
            if (.not. read(i, at_row(a))) cycle
            partial    = terms(i) % partial(jet)
            first(i, a) = partial % prepared_on(rule)
         end do
      end do

      ! at each node the Hessians at the equilibrium and at rest, and
      ! the split on the jet as solved
      allocate(v % at_equilibrium(num_terms, size(nodes), nh, nh), v % at_rest(num_terms, size(nodes), nh, nh), &
           & source=0.0_dp)
      largest    = 0.0_dp
      v % defect = 0.0_dp
      do m = 1, size(nodes)
         tuple       = at % node_jet(:, nodes(m), 1)
         position    = at % node_position(:, nodes(m))
         equilibrium = tuple
         rest        = tuple
         do a = 1, size(rows)
            if (orders(1, a) >= 1) equilibrium(rows(a)) = 0.0_dp
            rest(rows(a)) = 0.0_dp
         end do
         value     = whole(0) % value(tuple, position, design)
         terms_sum = whole(1) % value(tuple, position, design) - whole(2) % value(tuple, position, design) &
              &      - whole(3) % value(tuple, position, design)
         largest    = max(largest, abs(value))
         v % defect = max(v % defect, abs(value - terms_sum))
         do i = 1, num_terms
            do a = 1, nh
               if (.not. read(i, at_row(a))) cycle
               value = first(i, a) % value(equilibrium, position, design, derivatives)
               call scattered(first(i, a), derivatives, v % at_equilibrium(i, m, a, :))
               value = first(i, a) % value(rest, position, design, derivatives)
               call scattered(first(i, a), derivatives, v % at_rest(i, m, a, :))
            end do
         end do
      end do
      if (largest > 0.0_dp) v % defect = v % defect / largest
    end associate

  contains

    ! appends a row of the part's jet, its unknown and its orders, in
    ! time first and then along each of the body's coordinates
    subroutine add_row(row, unknown, orders_of_row)
      integer, intent(in) :: row, unknown, orders_of_row(:)
      rows     = [rows, row]
      unknowns = [unknowns, unknown]
      orders   = reshape([orders, orders_of_row], [1 + nb, size(rows)])
    end subroutine add_row

    ! the derivatives of a prepared partial, each in its row of the
    ! tuple, set where that row is a row of the Hessian
    subroutine scattered(prepared, derivatives, hessian_row)
      type(tuple_evaluation), intent(in)    :: prepared
      real(dp)              , intent(in)    :: derivatives(:)
      real(dp)              , intent(inout) :: hessian_row(:)
      integer :: kk, b
      do kk = 1, size(derivatives)
         b = findloc(v % rows, prepared % slot(kk - 1), 1)
         if (b > 0) hessian_row(b) = derivatives(kk)
      end do
    end subroutine scattered

  end function second_variation

  ! records the owner of the latest Lagrangian of a mechanism, its kind
  ! and its number among the owners of its kind, and the manifold the
  ! Lagrangian is stated on
  subroutine record_owner(this, kind, number, omega)
    class(mechanism)          , intent(inout) :: this
    integer                  , intent(in)    :: kind, number
    type(continuous_manifold), intent(in)    :: omega
    this % declared    = reshape([this % declared, kind, number], [2, size(this % declared, 2) + 1])
    this % declared_on = [this % declared_on, omega % identity]
  end subroutine record_owner

  ! the name of a multiplier of a mechanism, its owner's name and the
  ! rows it pairs with, of at most 32 characters, the length of the
  ! name of a multiplier's column in a solution. Invalid input: a
  ! longer name, which would share its column with another.
  function multiplier_name(owner, rows) result(name)
    character(len=*), intent(in)  :: owner, rows
    character(len=:), allocatable :: name
    name = owner // '_' // rows
    if (len(name) > 32) error stop 'multibody_dynamics: the name of a multiplier is of at most 32 characters: ' // name
  end function multiplier_name

  !===================================================================!
  ! THE LAGRANGIAN of the mechanism: the sum of the Lagrangians of its
  ! bodies, its elastic parts and its joints in the order declared, so
  ! that each multiplier first appears in the order of the unknowns
  ! whose rows it pairs with, and the stationarity in the i-th row's
  ! multiplier is the row of the i-th unknown. Its laws are
  ! continuous_residual(L), the stationarity in its multipliers; with
  ! the initial data and the conditions at the roots paired, it is the
  ! Lagrangian of the motion's sensitivities. The terms are summed at
  ! once, each pairing copied once. Given a manifold, the sum of those
  ! stated on it, the Lagrangian of a mechanism whose bodies and parts
  ! lie on several manifolds of one time being one on each,
  ! discretized each by its own method and joined (joined_residual).
  ! Invalid input: a mechanism of no body, or no Lagrangian stated on
  ! the manifold given.
  !===================================================================!

  function lagrangian(this, omega) result(L)

    class(mechanism)         , intent(in)           :: this
    type(continuous_manifold), intent(in), optional :: omega
    type(continuous_lagrangian) :: L

    type(continuous_lagrangian), allocatable :: terms(:)
    integer, allocatable :: chosen(:)
    integer :: k

    if (size(this % declared, 2) == 0) error stop 'multibody_dynamics: a mechanism has a body'
    chosen = [(k, k = 1, size(this % declared, 2))]
    if (present(omega)) then
       chosen = pack(chosen, [(this % declared_on(k) % matches(omega % identity), k = 1, size(chosen))])
       if (size(chosen) == 0) error stop 'multibody_dynamics: the mechanism states no Lagrangian on the manifold'
    end if
    allocate(terms(size(chosen)))
    do k = 1, size(chosen)
       associate (n => this % declared(2, chosen(k)))
         select case (this % declared(1, chosen(k)))
         case (OWNER_BODY)
            terms(k) = this % body_lagrangians(n) % continuous_lagrangian
         case (OWNER_PART)
            terms(k) = this % part_lagrangians(n) % continuous_lagrangian
         case default
            terms(k) = this % joint_lagrangians(n) % continuous_lagrangian
         end select
       end associate
    end do
    L = sum(terms)

  end function lagrangian

  !===================================================================!
  ! THE LAGRANGIAN OF A TERM OF THE ACTION, a density l of time added
  ! to the bodies' kinetic energy less their potential energy: its rows
  ! dl/dq - D(dl/dv) in the coordinates of each body it reads, an exact
  ! zero in the row of a coordinate it does not read, paired with that
  ! body's multiplier of motion, so that the motion of the mechanism
  ! with the term is the stationarity of the sum
  !
  !      L  =  this % lagrangian() + this % action(omega, l).
  !
  ! Invalid input: a term that reads no body's coordinate or velocity,
  ! or one that reads the deformation of an elastic part, whose density
  ! over its region is that part's own.
  !===================================================================!

  function action(this, omega, term) result(L)

    class(mechanism)         , intent(in) :: this
    type(continuous_manifold), intent(in) :: omega
    type(continuous_field)   , intent(in) :: term
    type(continuous_lagrangian) :: L

    type(continuous_field) :: zero, coordinates(7), rows(7)
    type(expression) :: form
    logical :: reads(7), begun
    integer :: n, k

    form = jet_form(term % component(1))
    do k = 1, size(this % deformation)
       if (.not. this % deformation(k) % on % matches(term % on)) cycle
       if (form % highest_order_read(this % deformation(k) % index(1)) >= 0) then
          error stop 'multibody_dynamics: a term of the action reads the coordinates of the bodies, not an elastic &
               &part''s deformation, whose density is the part''s own'
       end if
    end do
    zero  = continuous_field(omega, [0.0_dp])
    begun = .false.
    do n = 1, size(this % bodies)
       associate (b => this % bodies(n))
         coordinates = [b % u, b % eta, b % eps]
         do k = 1, 7
            reads(k) = form % highest_order_read(coordinates(k) % index(1)) >= 0 .or. &
                 &     form % highest_order_read(b % velocity(k) % index(1)) >= 0
         end do
         if (.not. any(reads)) cycle
         do k = 1, 7
            rows(k) = zero
            if (reads(k)) rows(k) = term % partial(coordinates(k)) - this % rate_of(term % partial(b % velocity(k)))
         end do
       end associate
       if (begun) then
          L = L + this % body_lagrangians(n) % motion * continuous_residual(omega, rows)
       else
          L = this % body_lagrangians(n) % motion * continuous_residual(omega, rows)
          begun = .true.
       end if
    end do
    if (.not. begun) error stop 'multibody_dynamics: a term of the action reads a coordinate or a velocity of a body'

  end function action

  !===================================================================!
  ! THE VIRTUAL WORK OF A LOAD on a body, a force F at its centre in
  ! the ground's axes and a moment M about its centre in the body's
  ! axes, fields of time that may read the body's coordinates and
  ! velocities: the thrust of an engine, the lift and the drag of the
  ! air. No potential gives such a load, so it is no term of the
  ! action; by the principle of Lagrange and d'Alembert its work on a
  ! virtual motion is added to the action's variation. Its power on the
  ! motion, the load held fixed, is
  !
  !      P  =  F . v_u  +  M . omega,
  !
  ! linear in the velocities, and its generalized force in the k-th
  ! coordinate is Q_k = dP/dv_k at fixed F and M: F in the
  ! displacement, 2 E^T M in the Euler parameters, omega = 2 E v_q.
  ! The row Q_k is paired with the body's multiplier of motion, so that
  ! its law becomes dL/dq - D(dL/dv) + Q + G^T lambda = 0, and
  !
  !      L  =  this % lagrangian() + this % virtual_work(omega, b, F, M).
  !
  ! The load's power joins the mechanism's power, so that the energy
  ! changes by the work of the drivers and of the loads, and its force
  ! joins the frame's, every force from outside the bodies, so that the
  ! momentum's rate is still the frame's force.
  !===================================================================!

  function virtual_work(this, omega, b, force, moment) result(L)

    class(mechanism)         , intent(inout) :: this
    type(continuous_manifold), intent(in)    :: omega
    type(rigid_body)         , intent(in)    :: b
    type(continuous_field)   , intent(in)    :: force(3), moment(3)
    type(continuous_lagrangian) :: L

    type(continuous_field) :: w(3), rows(7), s(3), r(3), arm(3), force_moment(3)
    integer :: i, k

    ! the force in the rows of the displacement
    rows(1:3) = force

    ! the moment in the rows of the Euler parameters, M . d(omega)/dv_k
    w = b % angular_velocity()
    do k = 4, 7
       rows(k) = moment(1) * w(1) % partial(b % velocity(k))
       do i = 2, 3
          rows(k) = rows(k) + moment(i) * w(i) % partial(b % velocity(k))
       end do
    end do
    L = this % body_lagrangians(b % number) % motion * continuous_residual(omega, rows)

    ! its power on the motion, and its force among those from outside;
    ! its moment among them about the ground's origin, the moment turned
    ! from the body's axes, C^T M = M + 2 eta eps x M + 2 eps x (eps x
    ! M), and the moment of the force at the centre
    s            = cross(b % eps, moment)
    r            = cross(b % eps, s)
    arm          = [(b % centre(i) + b % u(i), i = 1, 3)]
    force_moment = cross(arm, force)
    do i = 1, 3
       this % power    = this % power + force(i) * b % velocity(i) + moment(i) * w(i)
       this % frame(i) = this % frame(i) + force(i)
       if (b % homogeneous) then
          this % frame_moment(i) = this % frame_moment(i) + moment(i) + 2.0_dp * (b % eta * s(i) + r(i)) &
               &                 / b % norm_squared() + force_moment(i)
       else
          this % frame_moment(i) = this % frame_moment(i) + moment(i) + 2.0_dp * (b % eta * s(i) + r(i)) + force_moment(i)
       end if
    end do

  end function virtual_work

  !===================================================================!
  ! ORIENT a body at the start: its Euler parameters at t = 0 the
  ! fields eta and eps in the place of the reference configuration's
  ! eta = 1 and eps = 0, so that the start may read a design, a pitch
  ! of the start or any attitude. The body's rows of the initial data
  ! are, in turn, its displacement, eta, eps, its velocities and its
  ! norm's mu and nu, velocity_row the first of its velocities; the
  ! fields keep the norm, eta^2 + eps . eps = 1, which the norm's laws
  ! state at the start too.
  !===================================================================!

  subroutine orient(this, b, eta, eps)
    class(mechanism)      , intent(inout) :: this
    type(rigid_body)      , intent(in)    :: b
    type(continuous_field), intent(in)    :: eta, eps(3)
    integer :: first, k
    first = this % velocity_row(b % number) - 4
    this % initial(first) = b % eta - eta
    do k = 1, 3
       this % initial(first + k) = b % eps(k) - eps(k)
    end do
  end subroutine orient

  !===================================================================!
  ! RESUME a body at the first instant of its manifold, the time at,
  ! from a motion stated in its coordinates: its displacement and Euler
  ! parameters, and their velocities, in the order of its coordinates,
  ! in the place of the reference configuration and the velocities of
  ! body. A march in phases begins each phase so, where the phase
  ! before it ended. The body's guess is then that motion continued
  ! from at: its centre at its velocity, its rotation at its angular
  ! velocity omega in its axes, q(t) = q_0 (cos(phi/2), a sin(phi/2)),
  ! phi = |omega| (t - at), a = omega / |omega|, in the product of
  ! Euler parameters, whose rotation is the product of theirs.
  !===================================================================!

  subroutine resume_stated(this, b, coordinates, velocities, at)
    class(mechanism), intent(inout) :: this
    type(rigid_body), intent(in)    :: b
    real(dp)        , intent(in)    :: coordinates(7), velocities(7), at
    type(continuous_field) :: q(7)
    integer :: first, k
    first = this % velocity_row(b % number)
    q = [b % u, b % eta, b % eps]
    do k = 1, 7
       this % initial(first - 8 + k) = q(k) - coordinates(k)
       this % initial(first - 1 + k) = b % velocity(k) - velocities(k)
    end do
    first = this % guess_row(b % number)
    this % guess(first:first + 20) = resumed_motion(this % t, at, coordinates, velocities)
  end subroutine resume_stated

  ! a body resumed from a motion that a design states, its coordinates
  ! and their velocities fields of the design, as orient states its
  ! attitude: the initial data alone, the guess the motion resumed
  ! before it
  subroutine resume_designed(this, b, coordinates, velocities)
    class(mechanism)      , intent(inout) :: this
    type(rigid_body)      , intent(in)    :: b
    type(continuous_field), intent(in)    :: coordinates(7), velocities(7)
    type(continuous_field) :: q(7)
    integer :: first, k
    first = this % velocity_row(b % number)
    q = [b % u, b % eta, b % eps]
    do k = 1, 7
       this % initial(first - 8 + k) = q(k) - coordinates(k)
       this % initial(first - 1 + k) = b % velocity(k) - velocities(k)
    end do
  end subroutine resume_designed

  ! the motion of a body continued from the time at, from its
  ! coordinates and their velocities there: the seven coordinates, then
  ! their velocities, then their accelerations
  function resumed_motion(t, at, coordinates, velocities) result(guessed)
    type(continuous_field), intent(in) :: t
    real(dp)              , intent(in) :: at, coordinates(7), velocities(7)
    type(continuous_field) :: guessed(21)
    type(continuous_field) :: c, s, dc, ds, ddc, dds
    real(dp) :: w(3), speed, axis(3), eta, eps(3), turned(3)
    integer  :: k
    eta = coordinates(4)
    eps = coordinates(5:7)
    w = 2.0_dp * (eta * velocities(5:7) - velocities(4) * eps - cross_product(eps, velocities(5:7)))
    speed = norm2(w)
    do k = 1, 3
       guessed(k)      = coordinates(k) + velocities(k) * (t - at)
       guessed(7 + k)  = 0.0_dp * t + velocities(k)
       guessed(14 + k) = 0.0_dp * t
    end do
    if (speed == 0.0_dp) then
       do k = 4, 7
          guessed(k)      = 0.0_dp * t + coordinates(k)
          guessed(7 + k)  = 0.0_dp * t
          guessed(14 + k) = 0.0_dp * t
       end do
       return
    end if
    ! the turn by phi about a, its cosine and sine of phi/2 and their
    ! first and second rates
    axis   = w / speed
    turned = cross_product(eps, axis)
    c   = cos((speed / 2.0_dp) * (t - at))
    s   = sin((speed / 2.0_dp) * (t - at))
    dc  = (-speed / 2.0_dp) * s
    ds  = (speed / 2.0_dp) * c
    ddc = (-speed**2 / 4.0_dp) * c
    dds = (-speed**2 / 4.0_dp) * s
    guessed(4)  = eta * c - dot_product(eps, axis) * s
    guessed(11) = eta * dc - dot_product(eps, axis) * ds
    guessed(18) = eta * ddc - dot_product(eps, axis) * dds
    do k = 1, 3
       guessed(4 + k)  = eps(k) * c + (eta * axis(k) + turned(k)) * s
       guessed(11 + k) = eps(k) * dc + (eta * axis(k) + turned(k)) * ds
       guessed(18 + k) = eps(k) * ddc + (eta * axis(k) + turned(k)) * dds
    end do
  end function resumed_motion

  !===================================================================!
  ! THE RATE OF A FIELD along the motion the laws state: its partial in
  ! time, and its partials in the coordinates times their velocities,
  ! in the velocities times their accelerations, and in the fields of
  ! the deformation and their derivatives times the rates of those,
  !
  !      De = de/dt + de/dq v + de/dv w + de/df f_t + de/df_t f_tt + ...
  !
  ! the total derivative along time with q_t and v_t read as v and w,
  ! which they equal on every compatible motion: one differentiation of
  ! the field (total_derivative), the rates named by the indices of the
  ! unknowns of the field's manifold.
  !===================================================================!

  function rate_of(this, e) result(d)

    class(mechanism)      , intent(in) :: this
    type(continuous_field), intent(in) :: e
    type(continuous_field) :: d

    integer, allocatable :: rate_field(:), rate_order(:)
    integer :: j, n, f

    ! the rates by the unknowns' indices: q's rate v, v's rate w, and a
    ! deformation's rate its own derivative
    n = 0
    do j = 1, size(this % coordinate)
       if (.not. this % coordinate(j) % on % matches(e % on)) cycle
       n = max(n, this % coordinate(j) % index(1), this % velocity(j) % index(1))
    end do
    do j = 1, size(this % deformation)
       if (this % deformation(j) % on % matches(e % on)) n = max(n, this % deformation(j) % index(1))
    end do
    allocate(rate_field(n), rate_order(n), source=0)
    do j = 1, size(this % coordinate)
       if (.not. this % coordinate(j) % on % matches(e % on)) cycle
       rate_field(this % coordinate(j) % index(1)) = this % velocity(j) % index(1)
       rate_field(this % velocity(j) % index(1))   = this % acceleration(j) % index(1)
    end do
    do j = 1, size(this % deformation)
       if (.not. this % deformation(j) % on % matches(e % on)) cycle
       f             = this % deformation(j) % index(1)
       rate_field(f) = f
       rate_order(f) = 1
    end do
    d = e % total_derivative(this % t, rate_field, rate_order)

  end function rate_of

  !===================================================================!
  ! THE FRAME OF A PART on a manifold of its own, carried by a body
  ! pulled back onto that manifold: the mechanism there whose
  ! coordinates, velocities and accelerations are the carrier's and
  ! whose deformation is the part's fields, so that its rate_of forms
  ! the rate along the motion of any field of the part's manifold.
  ! elastic forms the rates of the part's placement in it, and a caller
  ! the rates of the fields it states on the part with the same frame,
  ! such as the velocity of a blade's section that the air meets.
  !===================================================================!

  function part_frame(this, omega, carrier, deformation) result(frame)

    class(mechanism)         , intent(in) :: this
    type(continuous_manifold), intent(in) :: omega
    type(rigid_body)         , intent(in) :: carrier
    type(continuous_field)   , intent(in) :: deformation(:)
    type(mechanism) :: frame

    frame = mechanism(omega % coordinate('t'), this % gravity)
    frame % coordinate   = [carrier % u, carrier % eta, carrier % eps]
    frame % velocity     = carrier % velocity
    frame % acceleration = carrier % acceleration
    frame % deformation  = deformation

  end function part_frame

  !===================================================================!
  ! THE STATIONARITY OF A DENSITY in a field along the coordinates of
  ! its region and along the motion: for each multi-index at which the
  ! density reads the field, alpha = (beta, m) of orders beta along the
  ! region and m along time, (-1)^(|beta| + m) times the derivative of
  ! alpha of the partial in that component. The derivative along time
  ! is the rate along the motion (rate_of), which reads q_t and v_t as
  ! v and w; those along the region are the field's, outermost, read by
  ! the basis as fluxes,
  !
  !      E_f(L) = sum over alpha of (-1)^(|beta| + m) D_x^beta D^m (dL/df_alpha).
  !
  ! The terms are those the density reads, whatever the Lagrangian:
  ! the stationarity along the region (m = 0), -D(dL/df_t), and
  ! D_x D(dL/df_xt) for a density that reads the rate of a slope, as a
  ! section turning with its slope does. Invalid input: a density that
  ! reads an acceleration of the field, beyond the rates of the motion,
  ! or reads it along a coordinate neither of the region nor of time.
  !===================================================================!

  function stationarity_of(this, density, in, along) result(d)

    class(mechanism)      , intent(in) :: this
    type(continuous_field), intent(in) :: density, in, along(:)
    type(continuous_field) :: d

    type(continuous_field)              :: term
    type(continuous_field), allocatable :: entries(:)
    type(expression)                    :: form
    integer, allocatable                :: indices(:,:)
    integer                             :: j, c, time_coordinate

    ! along the region, the library's stationarity
    d = density % stationarity(in, along)
    ! along time, each component the density reads at a rate
    form            = jet_form(density % component(1))
    indices         = form % read_indices(in % index(1))
    time_coordinate = this % t % coordinate
    if (time_coordinate > size(indices, 1)) return
    do j = 1, size(indices, 2)
       if (indices(time_coordinate, j) == 0) cycle
       if (indices(time_coordinate, j) > 1) then
          error stop 'multibody_dynamics: a density reads the rates of a field, not its accelerations'
       end if
       allocate(entries(0))
       do c = 1, size(along)
          entries = [entries, spread(along(c), 1, indices(along(c) % coordinate, j))]
       end do
       if (size(entries) + 1 /= sum(indices(:, j))) then
          error stop 'multibody_dynamics: a density reads a field along the coordinates of its region and time'
       end if
       term = this % rate_of(density % partial(in % derivative([entries, this % t])))
       if (size(entries) > 0) term = term % derivative(entries)
       if (mod(size(entries), 2) == 0) then
          d = d - term
       else
          d = d + term
       end if
       deallocate(entries)
    end do

  end function stationarity_of

  ! the sum of the terms as a balanced tree, each half summed apart, so
  ! that its depth is the logarithm of their number and not their number
  recursive function balanced_sum(terms) result(total)
    type(continuous_field), intent(in) :: terms(:)
    type(continuous_field) :: total
    integer :: half
    if (size(terms) == 1) then
       total = terms(1)
       return
    end if
    half  = size(terms) / 2
    total = balanced_sum(terms(:half)) + balanced_sum(terms(half + 1:))
  end function balanced_sum

  ! adds a term to a sum, the first term its start
  subroutine accumulate(sum, term, begun)
    type(continuous_field), intent(inout) :: sum
    type(continuous_field), intent(in)    :: term
    logical               , intent(inout) :: begun
    if (begun) then
       sum = sum + term
    else
       sum   = term
       begun = .true.
    end if
  end subroutine accumulate

  ! an unknown of the bodies and the joints: of time alone on a
  ! manifold of time and space, and of the design when the manifold
  ! has one
  function time_unknown(this, omega, name) result(u)
    class(mechanism)         , intent(in)    :: this
    type(continuous_manifold), intent(inout) :: omega
    character(len=*)         , intent(in)    :: name
    type(continuous_field) :: u
    type(continuous_field), allocatable :: arguments(:)
    integer :: k
    if (.not. omega % with_space) then
       u = omega % unknown(name)
       return
    end if
    allocate(arguments(1))
    arguments(1) = this % t
    if (omega % with_design) then
       do k = 1, size(omega % design_parameter)
          arguments = [arguments, omega % coordinate(trim(omega % design_parameter(k) % name))]
       end do
    end if
    u = omega % unknown(name, arguments)
  end function time_unknown

  ! the estimate on a manifold: the tuple of the estimates of its
  ! unknowns
  function estimate(this, omega) result(tuple)
    class(mechanism)         , intent(in) :: this
    type(continuous_manifold), intent(in) :: omega
    type(continuous_field) :: tuple
    tuple = continuous_field(omega, on_manifold(this % guess, omega))
  end function estimate

  ! the initial data stated on a manifold, of its bodies, its joints and
  ! its elastic parts
  function initial_data(this, omega) result(fields)
    class(mechanism)         , intent(in) :: this
    type(continuous_manifold), intent(in) :: omega
    type(continuous_field), allocatable :: fields(:)
    fields = on_manifold(this % initial, omega)
  end function initial_data

  ! the conditions at the roots of the elastic parts on a manifold
  function root_conditions(this, omega) result(fields)
    class(mechanism)         , intent(in) :: this
    type(continuous_manifold), intent(in) :: omega
    type(continuous_field), allocatable :: fields(:)
    fields = on_manifold(this % root, omega)
  end function root_conditions

  ! the fields of a list that are stated on a manifold, in their order
  function on_manifold(fields, omega) result(chosen)
    type(continuous_field)   , intent(in) :: fields(:)
    type(continuous_manifold), intent(in) :: omega
    type(continuous_field), allocatable :: chosen(:)
    logical :: stated(size(fields))
    integer :: k, n
    stated = [(fields(k) % on % matches(omega % identity), k = 1, size(fields))]
    allocate(chosen(count(stated)))
    n = 0
    do k = 1, size(fields)
       if (.not. stated(k)) cycle
       n         = n + 1
       chosen(n) = fields(k)
    end do
  end function on_manifold

  !===================================================================!
  ! THE DRAWING: a body drawn with a surface, and a blade as a beam
  ! with a surface of its blade - a box, or a mesh - in the reference
  ! configuration; and on the solutions of its manifolds, at every
  ! instant of the stride given, the surfaces moved,
  ! <name>_<instant>.vtu, with <name>.pvd the time series, each body
  ! read from the solution on its manifold and each part, with the body
  ! it is fixed to, from the solution on the part's. A body's surface
  ! moves with it; a point X of a beam's surface, at the span
  ! s = (X - root).e_s and the offsets c and f along the chord and the
  ! thickness, moves with its section,
  !
  !      X + u e_s + v e_c + w e_f + phi e_s x (c e_c + f e_f)
  !        - (c v_x + f w_x) e_s,
  !
  ! the fields and their slopes read from the hermite cubics at s, and
  ! then with the body the beam is fixed to. A plate, a solid, and a
  ! beam by splines, whose solution stores the coefficients of its basis
  ! and not the slopes of its fields along the span, move with the body
  ! they are fixed to, their deflection not drawn. Each cell is marked
  ! by its body, and at each point is the deflection of the beam, in the
  ! fixed axes, zero on a rigid body.
  !===================================================================!

  subroutine draw_with(this, b, s)
    class(mechanism), intent(inout) :: this
    type(rigid_body), intent(in)    :: b
    type(surface)   , intent(in)    :: s
    this % drawn    = [this % drawn, b]
    this % surfaces = [this % surfaces, s]
  end subroutine draw_with

  ! draws the elastic part of the body's name with the surface s, in
  ! the reference axes of the body it is fixed to
  subroutine draw_elastic_with(this, body, s)
    class(mechanism)  , intent(inout) :: this
    type(elastic_body), intent(in)    :: body
    type(surface)     , intent(in)    :: s
    integer :: m
    do m = 1, size(this % parts)
       if (this % parts(m) % body % name /= body % name) cycle
       this % drawn_parts   = [this % drawn_parts, m]
       this % part_surfaces = [this % part_surfaces, s]
    end do
  end subroutine draw_elastic_with

  subroutine draw(this, solutions, name, every)

    class(mechanism)    , intent(in) :: this
    type(discrete_field), intent(in) :: solutions(:)
    character(len=*)    , intent(in) :: name
    integer             , intent(in) :: every

    type(discrete_field), allocatable :: coordinates(:), bodies(:)
    type(discrete_field) :: values, slopes
    type(paraview_writer) :: writer
    ! the name of the drawn field: a variable, since gfortran 15
    ! finalizes a string written inside an array constructor
    type(string) :: body_name(1)
    character(len=256), allocatable :: files(:)
    character(len=32), allocatable :: names(:)
    real(dp), allocatable :: points(:,:), body(:,:), times(:), moved(:,:), deflection(:,:), node(:,:)
    real(dp), allocatable :: field(:,:,:), slope(:,:,:)
    integer , allocatable :: corners(:,:), count(:), kinds(:), cells(:), body_on(:), part_on(:)
    logical , allocatable :: deflected(:)
    real(dp) :: c(3,3), u(3), eta, eps(3), local(4), rate(4), along, chord, across, offset(3), p(3), h, xi
    character(len=4), parameter :: suffix(4) = ['_u  ', '_v  ', '_w  ', '_phi']
    character(len=256) :: file
    integer :: b, k, j, i, np, nc, p0, c0, ns, m, first, nb, nr, f, q

    if (this_image() /= 1) return
    nr = size(this % drawn)
    nb = size(this % drawn_parts)
    ! the points of an instant on the manifold of each solution
    allocate(cells(size(solutions)))
    do q = 1, size(solutions)
       select type (on => solutions(q) % on)
       type is (discrete_manifold)
          cells(q) = on % num_cells()
       class default
          error stop 'multibody_dynamics: a mechanism is drawn on solutions of its manifolds'
       end select
    end do
    ! the coordinates of each body drawn, from the solution of its
    ! manifold, and those of the body each part drawn is fixed to, from
    ! the solution of the part's manifold, where the body's unknowns are
    ! its own or their pullbacks, of the body's names
    allocate(coordinates(nr), bodies(nb), body_on(nr), part_on(nb))
    do b = 1, nr
       body_on(b)     = solution_on(this % drawn(b) % u(1) % on)
       names          = coordinate_names(this % drawn(b) % name)
       coordinates(b) = solutions(body_on(b)) % fields(names)
    end do
    do b = 1, nb
       associate (part => this % parts(this % drawn_parts(b)))
         part_on(b) = solution_on(part % body % unknowns(1) % on)
         names      = coordinate_names(part % base % name)
         bodies(b)  = solutions(part_on(b)) % fields(names)
       end associate
    end do
    np = sum([(size(this % surfaces(b) % points, 2), b = 1, nr)]) &
         & + sum([(size(this % part_surfaces(b) % points, 2), b = 1, nb)])
    nc = sum([(size(this % surfaces(b) % count), b = 1, nr)]) + sum([(size(this % part_surfaces(b) % count), b = 1, nb)])
    allocate(points(3, np), deflection(3, np), corners(4, nc), count(nc), kinds(nc), body(nc, 1))
    allocate(files(0), times(0))
    select type (on => solutions(1) % on)
    type is (discrete_manifold)
       ! the span coordinate of each point of an instant of a beam's
       ! manifold, and the fields of the beam and their slopes along its
       ! span at every point
       allocate(node(maxval(cells), nb), source=0.0_dp)
       allocate(field(4, maxval(cells) * on % num_instants(), nb), slope(4, maxval(cells) * on % num_instants(), nb), &
            & source=0.0_dp)
       allocate(deflected(nb), source=.false.)
       do b = 1, nb
          associate (part => this % parts(this % drawn_parts(b)))
            if (part % body % kind /= BODY_BEAM) cycle
            ! the deflection of a beam whose solution stores the slopes
            ! of its fields along the span, the vertex jets of hermite's
            ! cubics; by splines the solution stores the coefficients of
            ! the basis alone
            deallocate(names)
            allocate(names(1))
            names(1)     = part % body % name // trim(suffix(1))
            values       = solutions(part_on(b)) % fields(names)
            deflected(b) = slopes_stored(values, part % body % coordinate(1) % coordinate)
            if (.not. deflected(b)) cycle
            select type (beam_on => solutions(part_on(b)) % on)
            type is (discrete_manifold)
               do j = 1, cells(part_on(b))
                  associate (x => beam_on % position(beam_on % point_of(1, j)))
                    node(j, b) = x(size(x))
                  end associate
               end do
            end select
            do f = 1, 4
               ! the name in an array of its own first: a constructor
               ! with a type spec passed straight as an argument
               ! corrupts the memory under the compiler in use
               deallocate(names)
               allocate(names(1))
               names(1) = part % body % name // trim(suffix(f))
               values = solutions(part_on(b)) % fields(names)
               slopes = values % derivative([part % body % coordinate(1)])
               field(f, 1:size(values % value, 1), b) = values % value(:, 1)
               slope(f, 1:size(slopes % value, 1), b) = slopes % value(:, 1)
            end do
          end associate
       end do
       do k = 1, on % num_instants(), every
          deflection = 0.0_dp
          p0 = 0
          c0 = 0
          do b = 1, nr
             first = (k - 1) * cells(body_on(b)) + 1
             call body_at(coordinates(b), 1, first, u, eta, eps)
             c = rotation(eta, eps)
             associate (s => this % surfaces(b), r0 => this % drawn(b) % centre)
               moved = s % points
               do i = 1, size(moved, 2)
                  moved(:, i) = r0 + u + matmul(transpose(c), s % points(:, i) - r0)
               end do
               call placed(s, moved, real(b, dp))
             end associate
          end do
          do b = 1, nb
             ns    = cells(part_on(b))
             first = (k - 1) * ns + 1
             call body_at(bodies(b), 1, first, u, eta, eps)
             c = rotation(eta, eps)
             associate (s => this % part_surfaces(b), blade => this % parts(this % drawn_parts(b)), &
                  &     r0 => this % parts(this % drawn_parts(b)) % base % centre)
               moved = s % points
               ! a plate, a solid or a beam by splines moved with its
               ! body alone: its deflection is not drawn
               if (.not. deflected(b)) then
                  do i = 1, size(moved, 2)
                     moved(:, i) = r0 + u + matmul(transpose(c), s % points(:, i) - r0)
                  end do
               end if
               do i = 1, size(moved, 2)
                  if (.not. deflected(b)) exit
                  ! the section through the point, and the point's offsets
                  along  = min(max(dot_product(s % points(:, i) - blade % root, blade % axes(:, 1)), node(1, b)), &
                       &       node(ns, b))
                  chord  = dot_product(s % points(:, i) - blade % root, blade % axes(:, 2))
                  across = dot_product(s % points(:, i) - blade % root, blade % axes(:, 3))
                  m = 1
                  do j = 1, ns - 1
                     if (along >= node(j, b)) m = j
                  end do
                  h  = node(m + 1, b) - node(m, b)
                  xi = (along - node(m, b)) / h
                  ! the fields and their slopes by the hermite cubics
                  do f = 1, 4
                     associate (v0 => field(f, first + m - 1, b), v1 => field(f, first + m, b), &
                          &     s0 => slope(f, first + m - 1, b), s1 => slope(f, first + m, b))
                       local(f) = (1.0_dp - 3.0_dp * xi**2 + 2.0_dp * xi**3) * v0 + h * (xi - 2.0_dp * xi**2 + xi**3) * s0 &
                            & + (3.0_dp * xi**2 - 2.0_dp * xi**3) * v1 + h * (xi**3 - xi**2) * s1
                       rate(f)  = (6.0_dp * xi**2 - 6.0_dp * xi) / h * v0 + (1.0_dp - 4.0_dp * xi + 3.0_dp * xi**2) * s0 &
                            & + (6.0_dp * xi - 6.0_dp * xi**2) / h * v1 + (3.0_dp * xi**2 - 2.0_dp * xi) * s1
                     end associate
                  end do
                  offset = chord * blade % axes(:, 2) + across * blade % axes(:, 3)
                  p = local(1) * blade % axes(:, 1) + local(2) * blade % axes(:, 2) + local(3) * blade % axes(:, 3) &
                       & + local(4) * cross_product(blade % axes(:, 1), offset) &
                       & - (chord * rate(2) + across * rate(3)) * blade % axes(:, 1)
                  moved(:, i) = r0 + u + matmul(transpose(c), s % points(:, i) + p - r0)
                  deflection(:, p0 + i) = matmul(transpose(c), p)
               end do
               call placed(s, moved, real(nr + b, dp))
             end associate
          end do
          write(file, '(a, a, i4.4, a)') trim(name), '_', k, '.vtu'
          writer = paraview_writer(points, ragged(corners, count), kinds)
          body_name(1) = string('body')
          if (nb > 0) then
             call writer % write_binary(trim(file), body, body_name, deflection, 'deflection')
          else
             call writer % write_binary(trim(file), body, body_name)
          end if
          files = [character(len=256) :: files, file]
          times = [times, on % instant(k)]
       end do
    end select
    call time_series(trim(name) // '.pvd', files, times)

  contains

    ! the solution on the manifold of the token given
    integer function solution_on(manifold)
      type(token), intent(in) :: manifold
      do solution_on = 1, size(solutions)
         if (manifold % matches(solutions(solution_on) % on % identity)) return
      end do
      error stop 'multibody_dynamics: a mechanism is drawn on the solutions of every manifold of its bodies drawn'
    end function solution_on

    ! whether a solution stores the slope of its field along a
    ! coordinate of its space, a component of its jet
    logical function slopes_stored(values, coordinate)
      type(discrete_field), intent(in) :: values
      integer             , intent(in) :: coordinate
      slopes_stored = .false.
      if (.not. allocated(values % rule)) return
      if (coordinate > values % rule % num_coordinates()) return
      slopes_stored = values % rule % degree_along(coordinate) >= 1
    end function slopes_stored

    ! a surface's moved points and its cells, marked by the body
    subroutine placed(s, moved, mark)
      type(surface), intent(in) :: s
      real(dp)     , intent(in) :: moved(:,:), mark
      points(:, p0 + 1:p0 + size(moved, 2)) = moved
      corners(:, c0 + 1:c0 + size(s % count)) = s % corners + p0
      where (corners(:, c0 + 1:c0 + size(s % count)) == p0) corners(:, c0 + 1:c0 + size(s % count)) = 0
      count(c0 + 1:c0 + size(s % count)) = s % count
      kinds(c0 + 1:c0 + size(s % count)) = s % kinds
      body(c0 + 1:c0 + size(s % count), 1) = mark
      p0 = p0 + size(moved, 2)
      c0 = c0 + size(s % count)
    end subroutine placed

  end subroutine draw

  ! the names of a body's coordinates, as the body declares them
  function coordinate_names(n) result(names)
    character(len=*), intent(in) :: n
    character(len=32) :: names(7)
    names = [character(len=32) :: n // '_u1', n // '_u2', n // '_u3', n // '_eta', n // '_eps1', n // '_eps2', &
         & n // '_eps3']
  end function coordinate_names

  ! the coordinates of the b-th body of a field of bodies' coordinates
  ! at a point
  subroutine body_at(coordinates, b, point, u, eta, eps)
    type(discrete_field), intent(in)  :: coordinates
    integer             , intent(in)  :: b, point
    real(dp)            , intent(out) :: u(3), eta, eps(3)
    integer :: j, i
    j   = 7 * (b - 1)
    u   = [(coordinates % value(point, j + i), i = 1, 3)]
    eta = coordinates % value(point, j + 4)
    eps = [(coordinates % value(point, j + 4 + i), i = 1, 3)]
  end subroutine body_at

  ! the rotation matrix of the Euler parameters, C = I - 2 eta eps^x +
  ! 2 eps^x eps^x
  pure function rotation(eta, eps) result(c)
    real(dp), intent(in) :: eta, eps(3)
    real(dp) :: c(3,3)
    c(1, :) = [1.0_dp - 2.0_dp * (eps(2)**2 + eps(3)**2), 2.0_dp * (eps(1) * eps(2) + eta * eps(3)), &
         & 2.0_dp * (eps(1) * eps(3) - eta * eps(2))]
    c(2, :) = [2.0_dp * (eps(2) * eps(1) - eta * eps(3)), 1.0_dp - 2.0_dp * (eps(1)**2 + eps(3)**2), &
         & 2.0_dp * (eps(2) * eps(3) + eta * eps(1))]
    c(3, :) = [2.0_dp * (eps(3) * eps(1) + eta * eps(2)), 2.0_dp * (eps(3) * eps(2) - eta * eps(1)), &
         & 1.0_dp - 2.0_dp * (eps(1)**2 + eps(2)**2)]
  end function rotation

  !===================================================================!
  ! THE TABLE OF BODIES read from a file, and the row of a name.
  !===================================================================!

  function read_table(file) result(table)

    character(len=*), intent(in) :: file
    type(body_table) :: table

    character(len=512) :: line
    character(len=32)  :: name, mesh
    real(dp) :: mass, centre(3), j(6), rate
    integer :: unit, status, n

    open(newunit=unit, file=file, status='old', action='read')
    allocate(table % name(0), table % mesh(0), table % mass(0), table % centre(3, 0), &
         & table % inertia(3, 3, 0), table % rate(0), table % turn(3, 3, 0), table % shift(3, 0))
    n = 0
    do
       read(unit, '(a)', iostat=status) line
       if (status /= 0) exit
       if (len_trim(line) == 0 .or. adjustl(line(1:1)) == '#') cycle
       read(line, *) name, mesh, mass, centre, j, rate
       n = n + 1
       table % name   = [table % name, name]
       table % mesh   = [table % mesh, mesh]
       table % mass   = [table % mass, mass]
       table % rate   = [table % rate, rate]
       table % centre = reshape([table % centre, centre], [3, n])
       table % inertia = reshape([table % inertia, j(1), j(2), j(3), j(2), j(4), j(5), j(3), j(5), j(6)], [3, 3, n])
       table % turn    = reshape([table % turn, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
            & 1.0_dp], [3, 3, n])
       table % shift   = reshape([table % shift, 0.0_dp, 0.0_dp, 0.0_dp], [3, n])
    end do
    close(unit)

  end function read_table

  integer function row(this, name)
    class(body_table), intent(in) :: this
    character(len=*) , intent(in) :: name
    do row = 1, size(this % name)
       if (trim(this % name(row)) == trim(name)) return
    end do
    error stop 'multibody_dynamics: the table names no such body'
  end function row

  ! SETTLES the body of a row about the line through two of its points,
  ! the first and the second, about which it is free to turn, as a link
  ! between two spherical joints: its reference configuration turned
  ! about that line to the least of its potential in the frame turning
  ! at the rate given about z, under gravity g,
  !
  !      V(theta) = - m g.r(theta) - (rate^2 / 2) (m |z x r(theta)|^2
  !                 + z.J(theta) z),
  !
  ! r its centre and J its inertia about it, both turned by theta, so
  ! that it turns with the frame at rest relative to it, where the
  ! joints' forces on that line exert no moment about it. The turn
  ! moves neither point, so that no condition of a joint there changes.
  ! With a the line's direction, p the first point, d = r - p and
  ! d_n = d - a (a.d) its part normal to a, z_n likewise of z, and
  ! r(theta) = p + a (a.d) + cos(theta) d_n + sin(theta) a x d_n,
  ! z.J(theta) z read as the inertia's on z turned by -theta, V is
  !
  !      A1 cos(theta) + B1 sin(theta) + A2 cos(2 theta)
  !        + B2 sin(2 theta) + its mean,
  !
  ! whose least is found by Newton's method on V' from eight angles
  ! an eighth of a turn apart, four in each period of the second harmonic,
  ! the least of the minima reached. A body whose V is constant, its
  ! centre on the line and its inertia even about it, is a coordinate
  ! no law holds and keeps its configuration. angle is the turn.
  subroutine settle(this, row, first, second, rate, gravity, angle)
    class(body_table), intent(inout) :: this
    integer , intent(in) :: row
    real(dp), intent(in) :: first(3), second(3), rate, gravity(3)
    real(dp), intent(out), optional :: angle
    integer , parameter :: starts = 8, iterations = 64
    real(dp), parameter :: z(3) = [0.0_dp, 0.0_dp, 1.0_dp]
    real(dp) :: a(3), d(3), normal(3), across(3), along(3), z_normal(3), z_across(3), z_along(3)
    real(dp) :: m, j(3,3), k, q, c(4), theta, least, step, slope, curvature, value, turn(3,3)
    integer  :: i, n
    logical  :: reached

    a        = (second - first) / norm2(second - first)
    d        = this % centre(:, row) - first
    normal   = d - a * dot_product(a, d)
    across   = cross_product(a, normal)
    along    = first + a * dot_product(a, d)
    z_normal = z - a * dot_product(a, z)
    z_across = cross_product(a, z_normal)
    z_along  = a * dot_product(a, z)
    m        = this % mass(row)
    j        = this % inertia(:, :, row)
    k        = 0.5_dp * m * rate**2
    q        = 0.5_dp * rate**2

    ! A1, B1, A2, B2, with x.P y = x1 y1 + x2 y2 the product normal to z
    c(1) = -m * dot_product(gravity, normal) - 2.0_dp * k * normal_product(along, normal) &
         & - 2.0_dp * q * dot_product(z_along, matmul(j, z_normal))
    c(2) = -m * dot_product(gravity, across) - 2.0_dp * k * normal_product(along, across) &
         & + 2.0_dp * q * dot_product(z_along, matmul(j, z_across))
    c(3) = -0.5_dp * k * (normal_product(normal, normal) - normal_product(across, across)) &
         & - 0.5_dp * q * (dot_product(z_normal, matmul(j, z_normal)) - dot_product(z_across, matmul(j, z_across)))
    c(4) = -k * normal_product(normal, across) + q * dot_product(z_normal, matmul(j, z_across))

    theta = 0.0_dp
    least  = huge(1.0_dp)
    if (any(c /= 0.0_dp)) then
       do i = 0, starts - 1
          value   = 2.0_dp * acos(-1.0_dp) * real(i, dp) / real(starts, dp)
          reached = .false.
          do n = 1, iterations
             slope     = -c(1) * sin(value) + c(2) * cos(value) - 2.0_dp * c(3) * sin(2.0_dp * value) &
                  &      + 2.0_dp * c(4) * cos(2.0_dp * value)
             curvature = -c(1) * cos(value) - c(2) * sin(value) - 4.0_dp * c(3) * cos(2.0_dp * value) &
                  &      - 4.0_dp * c(4) * sin(2.0_dp * value)
             if (curvature <= 0.0_dp) exit
             step  = slope / curvature
             value = value - step
             if (abs(step) <= 4.0_dp * epsilon(1.0_dp) * max(1.0_dp, abs(value))) then
                reached = .true.
                exit
             end if
          end do
          if (.not. reached) cycle
          if (potential(value) < least) then
             least  = potential(value)
             theta = modulo(value, 2.0_dp * acos(-1.0_dp))
          end if
       end do
    end if
    if (present(angle)) angle = theta

    ! R = cos I + sin [a]x + (1 - cos) a a^T, the centre p + R d, the
    ! inertia R J R^T, and the turn of the reference composed with it
    turn = (1.0_dp - cos(theta)) * spread(a, 2, 3) * spread(a, 1, 3)
    do i = 1, 3
       turn(i, i) = turn(i, i) + cos(theta)
    end do
    turn(1, 2) = turn(1, 2) - sin(theta) * a(3)
    turn(1, 3) = turn(1, 3) + sin(theta) * a(2)
    turn(2, 1) = turn(2, 1) + sin(theta) * a(3)
    turn(2, 3) = turn(2, 3) - sin(theta) * a(1)
    turn(3, 1) = turn(3, 1) - sin(theta) * a(2)
    turn(3, 2) = turn(3, 2) + sin(theta) * a(1)
    this % centre(:, row)     = first + matmul(turn, d)
    this % inertia(:, :, row) = matmul(turn, matmul(j, transpose(turn)))
    this % turn(:, :, row)    = matmul(turn, this % turn(:, :, row))
    this % shift(:, row)      = first + matmul(turn, this % shift(:, row) - first)

  contains

    pure real(dp) function potential(angle_of)
      real(dp), intent(in) :: angle_of
      potential = c(1) * cos(angle_of) + c(2) * sin(angle_of) + c(3) * cos(2.0_dp * angle_of) &
           &      + c(4) * sin(2.0_dp * angle_of)
    end function potential

    pure real(dp) function normal_product(x, y)
      real(dp), intent(in) :: x(3), y(3)
      normal_product = x(1) * y(1) + x(2) * y(2)
    end function normal_product

  end subroutine settle

  ! the points of the file's reference configuration of a row's body,
  ! such as its mesh's, placed in its own: turn X + shift
  function placed_points(this, row, points) result(at)
    class(body_table), intent(in) :: this
    integer , intent(in) :: row
    real(dp), intent(in) :: points(:,:)
    real(dp) :: at(3, size(points, 2))
    at = matmul(this % turn(:, :, row), points) + spread(this % shift(:, row), 2, size(points, 2))
  end function placed_points

  !===================================================================!
  ! THE BODY PULLED BACK onto a material manifold of the same time: the
  ! body whose coordinates, velocities and accelerations are their
  ! pullbacks, of the same declarations, so that a placement on that
  ! material reads the body's own unknowns. Every unknown a placement
  ! reads is pulled back before the first placement on the material,
  ! which reads its unknowns when it is created.
  !===================================================================!

  function pulled_back(b, onto) result(on)

    class(rigid_body)        , intent(in)    :: b
    type(continuous_manifold), intent(inout) :: onto
    type(rigid_body)                         :: on

    integer :: k

    on = b
    do k = 1, 3
       on % u(k) = onto % pullback(b % u(k))
    end do
    on % eta = onto % pullback(b % eta)
    do k = 1, 3
       on % eps(k) = onto % pullback(b % eps(k))
    end do
    do k = 1, 7
       on % velocity(k) = onto % pullback(b % velocity(k))
    end do
    do k = 1, 7
       on % acceleration(k) = onto % pullback(b % acceleration(k))
    end do

  end function pulled_back

  !===================================================================!
  ! THE PLACEMENT OF A BODY pulled back onto a material: the rigid
  ! placement of its position, the place of the point X of the
  ! reference configuration,
  !
  !      x = r0 + u + C(q) (X - r0)
  !
  ! its coordinates u and q, rated by its velocities and accelerations;
  ! over its own cube, of its mass and polar moment about r0, its side
  ! a^2 = 6 J / m, J the mean of its principal moments, the weight of
  ! its kinematic laws, of uniform density; or over the material of the
  ! placement over, with that measure, the coarse body's image of a
  ! part. Between rigid tiers the section is exact and the projection
  ! reads the measure by its mass and centre alone, so that an
  ! equivalent body whose moments bound no box is placed as well.
  !===================================================================!

  function placed(b, on, over) result(p)

    class(rigid_body)        , intent(in)           :: b
    type(continuous_manifold), intent(in)           :: on
    type(placement)          , intent(in), optional :: over
    type(placement)                                 :: p

    type(interval)         :: box(3)
    type(continuous_field) :: centre(3), density, n
    real(dp)               :: side
    integer                :: k

    do k = 1, 3
       centre(k) = b % u(k) + b % centre(k)
    end do
    if (present(over)) then
       p = placement(on, over % region, centre, density=over % density, at=b % centre, in=b % u)
    else
       side = sqrt(2.0_dp * (b % inertia(1, 1) + b % inertia(2, 2) + b % inertia(3, 3)) / b % mass)
       do k = 1, 3
          box(k) = interval(b % centre(k) - 0.5_dp * side, b % centre(k) + 0.5_dp * side)
       end do
       density = continuous_field(on, [b % mass / side**3])
       p = placement(on, box, centre, density=density, at=b % centre, in=b % u)
    end if
    if (b % homogeneous) then
       ! the unit Euler parameters q / |q|, the rotation the chart reads
       n = sqrt(b % norm_squared())
       p = p % rotate(by=[b % eta / n, b % eps(1) / n, b % eps(2) / n, b % eps(3) / n])
    else
       p = p % rotate(by=[b % eta, b % eps])
    end if
    p = p % rated(by=b % velocity, then=b % acceleration)

  end function placed

  !===================================================================!
  ! THE KINEMATICS OF A BODY: the point x of the reference
  ! configuration, r0 + u + C^T (x - r0); the direction e of the body,
  ! C^T e = e + 2 eta eps x e + 2 eps x (eps x e); the angular velocity
  ! in the body's axes, and its rate.
  !===================================================================!

  function position(b, x) result(p)
    class(rigid_body), intent(in) :: b
    real(dp)         , intent(in) :: x(3)
    type(continuous_field) :: p(3)
    integer :: k
    if (all(x == b % centre)) then
       do k = 1, 3
          p(k) = b % u(k) + b % centre(k)
       end do
       return
    end if
    p = b % direction(x - b % centre)
    do k = 1, 3
       p(k) = p(k) + b % u(k) + b % centre(k)
    end do
  end function position

  ! the point given as fields of the reference configuration,
  ! r0 + u + C^T (x - r0)
  function moved(b, x) result(p)
    class(rigid_body)     , intent(in) :: b
    type(continuous_field), intent(in) :: x(3)
    type(continuous_field) :: p(3)
    type(continuous_field) :: d(3), s(3), r(3)
    integer :: k
    do k = 1, 3
       d(k) = x(k) - b % centre(k)
    end do
    s = cross(b % eps, d)
    r = cross(b % eps, s)
    do k = 1, 3
       if (b % homogeneous) then
          p(k) = d(k) + 2.0_dp * (b % eta * s(k) + r(k)) / b % norm_squared() + b % u(k) + b % centre(k)
       else
          p(k) = d(k) + 2.0_dp * (b % eta * s(k) + r(k)) + b % u(k) + b % centre(k)
       end if
    end do
  end function moved

  function direction(b, e) result(d)
    class(rigid_body), intent(in) :: b
    real(dp)         , intent(in) :: e(3)
    type(continuous_field) :: d(3)
    type(continuous_field) :: s(3), r(3)
    integer :: k
    s = crossed(b % eps, e)
    r = cross(b % eps, s)
    do k = 1, 3
       d(k) = 2.0_dp * (b % eta * s(k) + r(k))
       if (b % homogeneous) d(k) = d(k) / b % norm_squared()
       if (e(k) /= 0.0_dp) d(k) = d(k) + e(k)
    end do
  end function direction

  ! eta^2 + eps . eps, one on the bodies whose norm is a law
  function norm_squared(b) result(n)
    class(rigid_body), intent(in) :: b
    type(continuous_field) :: n
    n = b % eta * b % eta + b % eps(1) * b % eps(1) + b % eps(2) * b % eps(2) + b % eps(3) * b % eps(3)
  end function norm_squared

  ! in the velocities of the Euler parameters
  function angular_velocity(b) result(w)
    class(rigid_body), intent(in) :: b
    type(continuous_field) :: w(3)
    type(continuous_field) :: rate(3), c(3)
    integer :: k
    rate = b % velocity(5:7)
    c = cross(b % eps, rate)
    do k = 1, 3
       w(k) = 2.0_dp * (b % eta * rate(k) - b % velocity(4) * b % eps(k) - c(k))
       if (b % homogeneous) w(k) = w(k) / b % norm_squared()
    end do
  end function angular_velocity

  ! in the accelerations of the Euler parameters, the rate of the
  ! angular velocity in the body's axes: the products of the
  ! velocities in that rate cancel,
  !
  !      d/dt (eta eps' - eta' eps - eps x eps')
  !           = eta eps'' - eta'' eps - eps x eps''
  function angular_acceleration(b) result(a)
    class(rigid_body), intent(in) :: b
    type(continuous_field) :: a(3)
    type(continuous_field) :: rate(3), c(3), w(3), n, growth
    integer :: k
    rate = b % acceleration(5:7)
    c = cross(b % eps, rate)
    do k = 1, 3
       a(k) = 2.0_dp * (b % eta * rate(k) - b % acceleration(4) * b % eps(k) - c(k))
    end do
    if (.not. b % homogeneous) return
    ! of omega = W / n, n = |q|^2: W_t / n - omega n_t / n, n_t = 2 q . q_t
    n      = b % norm_squared()
    growth = 2.0_dp * (b % eta * b % velocity(4) + b % eps(1) * b % velocity(5) + b % eps(2) * b % velocity(6) &
         &           + b % eps(3) * b % velocity(7))
    w      = b % angular_velocity()
    do k = 1, 3
       a(k) = (a(k) - w(k) * growth) / n
    end do
  end function angular_acceleration

  ! m v.v/2 + omega.J omega/2, in the velocities
  function kinetic_energy(b) result(energy)
    class(rigid_body), intent(in) :: b
    type(continuous_field) :: energy
    type(continuous_field) :: w(3)
    integer :: i, j
    energy = b % velocity(1) * b % velocity(1)
    do i = 2, 3
       energy = energy + b % velocity(i) * b % velocity(i)
    end do
    energy = (b % mass / 2.0_dp) * energy
    w = b % angular_velocity()
    do i = 1, 3
       if (b % inertia(i, i) /= 0.0_dp) energy = energy + (b % inertia(i, i) / 2.0_dp) * w(i) * w(i)
       do j = i + 1, 3
          if (b % inertia(i, j) /= 0.0_dp) energy = energy + b % inertia(i, j) * w(i) * w(j)
       end do
    end do
  end function kinetic_energy

  ! - m g.u
  function uniform_potential_energy(b, gravity) result(energy)
    class(rigid_body), intent(in) :: b
    real(dp)         , intent(in) :: gravity(3)
    type(continuous_field) :: energy
    energy = combination(-b % mass * gravity, b % u)
  end function uniform_potential_energy

  ! in a planet's gravity, of the body's centre x = r0 + u at r = |x|:
  ! - mu m / r + mu m J2 R^2 (3 x_3^2 - r^2) / (2 r^5), and the gravity
  ! gradient's - mu (tr J r^2 - 3 p.J p) / (2 r^5), p = C x the place in
  ! the body's axes and J the inertia of its spread, absent for a body
  ! of no spread
  function central_potential_energy(b, planet) result(energy)
    class(rigid_body)    , intent(in) :: b
    type(central_gravity), intent(in) :: planet
    type(continuous_field) :: energy
    type(continuous_field) :: x(3), r2, r, p(3), axis(3), spread
    real(dp) :: mu, unit(3, 3), trace
    integer  :: i, j
    mu = planet % gravitational_parameter
    do i = 1, 3
       x(i) = b % u(i) + b % centre(i)
    end do
    r2 = x(1) * x(1) + x(2) * x(2) + x(3) * x(3)
    r  = sqrt(r2)
    energy = (-mu * b % mass) * r / r2 &
         & + (mu * b % mass * planet % j2 * planet % equatorial_radius**2 / 2.0_dp) &
         &   * (3.0_dp * x(3) * x(3) - r2) / (r2 * r2 * r)
    trace = b % spread(1, 1) + b % spread(2, 2) + b % spread(3, 3)
    if (trace == 0.0_dp) return
    unit = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
    do i = 1, 3
       axis = b % direction(unit(:, i))
       p(i) = axis(1) * x(1) + axis(2) * x(2) + axis(3) * x(3)
    end do
    spread = trace * r2
    do i = 1, 3
       do j = 1, 3
          if (b % spread(i, j) /= 0.0_dp) spread = spread - (3.0_dp * b % spread(i, j)) * p(i) * p(j)
       end do
    end do
    energy = energy + (-mu / 2.0_dp) * spread / (r2 * r2 * r)
  end function central_potential_energy

  ! the potential energy of a body of the mechanism, in the planet's
  ! gravity where one is stated, else in the uniform gravity
  function potential_of(this, b) result(energy)
    class(mechanism), intent(in) :: this
    class(rigid_body), intent(in) :: b
    type(continuous_field) :: energy
    if (allocated(this % planet)) then
       energy = b % potential_energy(this % planet)
    else
       energy = b % potential_energy(this % gravity)
    end if
  end function potential_of

  !===================================================================!
  ! THE JOINTS, each the list of its conditions and the rate of each
  ! at the first instant.
  !===================================================================!

  function spherical(a, x, b) result(g)
    type(rigid_body), intent(in) :: a
    real(dp)        , intent(in) :: x(3)
    type(rigid_body), intent(in), optional :: b
    type(joint_conditions) :: g
    type(continuous_field) :: pa(3), pb(3)
    integer :: k
    pa = a % position(x)
    if (present(b)) then
       pb = b % position(x)
       g  = joint_of([(pa(k) - pb(k), k = 1, 3)], a, b)
       g % rate(7:12, :) = -point_rate(b % centre, x)
    else
       g = joint_of([(pa(k) - x(k), k = 1, 3)], a)
    end if
    g % rate(1:6, :) = point_rate(a % centre, x)
  end function spherical

  function revolute(a, x, e, b) result(g)
    type(rigid_body), intent(in) :: a, b
    real(dp)        , intent(in) :: x(3), e(3)
    type(joint_conditions) :: g
    type(joint_conditions) :: s
    type(continuous_field) :: ea(3)
    real(dp) :: e1(3), e2(3)
    call normals(e, e1, e2)
    ea = a % direction(e)
    s  = spherical(a, x, b)
    g  = joint_of([s % field, dot(ea, b % direction(e1)), dot(ea, b % direction(e2))], a, b)
    g % rate(:, 1:3)  = s % rate
    g % rate(4:6, 4)  = cross_product(e, e1)
    g % rate(10:12, 4) = -cross_product(e, e1)
    g % rate(4:6, 5)  = cross_product(e, e2)
    g % rate(10:12, 5) = -cross_product(e, e2)
  end function revolute

  function cylindrical(a, x, e) result(g)
    type(rigid_body), intent(in) :: a
    real(dp)        , intent(in) :: x(3), e(3)
    type(joint_conditions) :: g
    type(continuous_field) :: d(3), ea(3)
    real(dp) :: e1(3), e2(3)
    integer :: k
    call normals(e, e1, e2)
    d  = a % position(x)
    d  = [(d(k) - x(k), k = 1, 3)]
    ea = a % direction(e)
    g  = joint_of([dotted(d, e1), dotted(d, e2), dotted(ea, e1), dotted(ea, e2)], a)
    g % rate(1:6, 1) = matmul(point_rate(a % centre, x), e1)
    g % rate(1:6, 2) = matmul(point_rate(a % centre, x), e2)
    g % rate(4:6, 3) = cross_product(e, e1)
    g % rate(4:6, 4) = cross_product(e, e2)
  end function cylindrical

  function fixed(a) result(g)
    type(rigid_body), intent(in) :: a
    type(joint_conditions) :: g
    integer :: k
    g = joint_of([a % u, a % eps], a)
    do k = 1, 3
       g % rate(k, k)         = 1.0_dp
       g % rate(3 + k, 3 + k) = 0.5_dp
    end do
  end function fixed

  function rigid_link(a, b) result(g)
    type(rigid_body), intent(in) :: a, b
    type(joint_conditions) :: g
    type(continuous_field) :: pa(3)
    integer :: k
    pa = a % position(b % centre)
    g  = joint_of([(pa(k) - b % u(k) - b % centre(k), k = 1, 3), relative_rotation(a, b)], a, b)
    g % rate(1:6, 1:3) = point_rate(a % centre, b % centre)
    do k = 1, 3
       g % rate(6 + k, k)     = -1.0_dp
       g % rate(3 + k, 3 + k) = -0.5_dp
       g % rate(9 + k, 3 + k) = 0.5_dp
    end do
  end function rigid_link

  ! the rotation by the angle w t about e: eta = cos(w t/2) and eps =
  ! e sin(w t/2)
  function revolute_driver(a, e, rate, t) result(g)
    type(rigid_body)      , intent(in) :: a
    real(dp)              , intent(in) :: e(3), rate
    type(continuous_field), intent(in) :: t
    type(joint_conditions) :: g
    type(continuous_field) :: s, c, turned(3), f(6)
    real(dp) :: axis(3)
    integer :: k
    axis   = e / norm2(e)
    s      = sin((rate / 2.0_dp) * t)
    c      = cos((rate / 2.0_dp) * t)
    turned = crossed(a % eps, axis)
    do k = 1, 3
       f(k)     = a % u(k)
       f(3 + k) = c * a % eps(k) + s * turned(k)
       if (axis(k) /= 0.0_dp) f(3 + k) = f(3 + k) - axis(k) * s * a % eta
    end do
    g = joint_of(f, a)
    do k = 1, 3
       g % rate(k, k)         = 1.0_dp
       g % rate(3 + k, 3 + k) = 0.5_dp
       g % explicit(3 + k)    = -axis(k) * rate / 2.0_dp
    end do
  end function revolute_driver

  function motion_driver(a, d, rate, t) result(g)
    type(rigid_body)      , intent(in) :: a
    real(dp)              , intent(in) :: d(3), rate
    type(continuous_field), intent(in) :: t
    type(joint_conditions) :: g
    type(continuous_field) :: s
    integer :: k
    s = sin(rate * t)
    g = joint_of([(a % u(k) - d(k) * s, k = 1, 3)], a)
    do k = 1, 3
       g % rate(k, k)  = 1.0_dp
       g % explicit(k) = -d(k) * rate
    end do
  end function motion_driver

  ! the centre of a moved by d s(t), s a profile of time with its rate
  ! s' and its acceleration s'' as fields, as a pulse states them: the
  ! conditions u - d s; their partials in t, -d s' and -d s''; and the
  ! rate of their explicit dependence on time at the first instant,
  ! -d s'_0, zero for a profile that rises from rest
  function travel_driver(a, d, profile, rate, acceleration, rate_at_start) result(g)
    type(rigid_body)      , intent(in) :: a
    real(dp)              , intent(in) :: d(3)
    type(continuous_field), intent(in) :: profile, rate, acceleration
    real(dp)              , intent(in), optional :: rate_at_start
    type(joint_conditions) :: g
    real(dp) :: rate0
    integer  :: k
    rate0 = 0.0_dp
    if (present(rate_at_start)) rate0 = rate_at_start
    g = joint_of([(a % u(k) - d(k) * profile, k = 1, 3)], a)
    do k = 1, 3
       g % rate(k, k)  = 1.0_dp
       g % explicit(k) = -d(k) * rate0
    end do
    g % time_rate         = [((-d(k)) * rate, k = 1, 3)]
    g % time_acceleration = [((-d(k)) * acceleration, k = 1, 3)]
  end function travel_driver

  function scissors(a, e, b) result(g)
    type(rigid_body), intent(in) :: a, b
    real(dp)        , intent(in) :: e(3)
    type(joint_conditions) :: g
    g = joint_of([dotted(relative_rotation(a, b), e)], a, b)
    g % rate(4:6, 1)   = -e / 2.0_dp
    g % rate(10:12, 1) = e / 2.0_dp
  end function scissors

  ! b turned from a about e by the angle d, a field of time with its
  ! rate d' and its acceleration d'' as fields, as a pulse states them:
  ! the scissors' condition less sin(d/2); its partials in t,
  ! -cos(d/2) d'/2 and sin(d/2) d'^2/4 - cos(d/2) d''/2, stated; and the
  ! rate of its explicit dependence on time at the first instant,
  ! -cos(d_0/2) d'_0/2, of the angle and its rate there
  function hinge_driver(a, e, b, angle, rate, acceleration, angle_at_start, rate_at_start) result(g)
    type(rigid_body)      , intent(in) :: a, b
    real(dp)              , intent(in) :: e(3)
    type(continuous_field), intent(in) :: angle, rate, acceleration
    real(dp)              , intent(in), optional :: angle_at_start, rate_at_start
    type(joint_conditions) :: g
    real(dp) :: d0, rate0
    d0 = 0.0_dp
    rate0 = 0.0_dp
    if (present(angle_at_start)) d0 = angle_at_start
    if (present(rate_at_start)) rate0 = rate_at_start
    g = joint_of([dotted(relative_rotation(a, b), e) - sin(0.5_dp * angle)], a, b)
    g % rate(4:6, 1)   = -e / 2.0_dp
    g % rate(10:12, 1) = e / 2.0_dp
    g % explicit(1)    = -0.5_dp * cos(0.5_dp * d0) * rate0
    g % time_rate         = [(-0.5_dp) * cos(0.5_dp * angle) * rate]
    g % time_acceleration = [0.25_dp * sin(0.5_dp * angle) * rate * rate - 0.5_dp * cos(0.5_dp * angle) * acceleration]
  end function hinge_driver

  ! the conditions of a joint of a, and of b where present, their
  ! rates zero until the joint states them
  function joint_of(field, a, b) result(g)
    type(continuous_field), intent(in) :: field(:)
    type(rigid_body)      , intent(in) :: a
    type(rigid_body)      , intent(in), optional :: b
    type(joint_conditions) :: g
    g % field   = field
    g % body(1) = a % number
    if (present(b)) g % body(2) = b % number
    allocate(g % rate(12, size(field)), g % explicit(size(field)), source=0.0_dp)
  end function joint_of

  ! the rate at the first instant of the point x of a body of the
  ! centre r0: column k the coefficients of v and w in its component
  ! k, e_k and (x - r0) x e_k
  pure function point_rate(centre, x) result(r)
    real(dp), intent(in) :: centre(3), x(3)
    real(dp) :: r(6, 3), e(3)
    integer  :: k
    do k = 1, 3
       e        = 0.0_dp
       e(k)     = 1.0_dp
       r(1:3, k) = e
       r(4:6, k) = cross_product(x - centre, e)
    end do
  end function point_rate

  ! the vector part of the rotation between those of a and b, in the
  ! axes of a: eta_a eps_b - eta_b eps_a - eps_a x eps_b
  function relative_rotation(a, b) result(r)
    type(rigid_body), intent(in) :: a, b
    type(continuous_field) :: r(3)
    type(continuous_field) :: c(3)
    integer :: k
    c = cross(a % eps, b % eps)
    do k = 1, 3
       r(k) = a % eta * b % eps(k) - b % eta * a % eps(k) - c(k)
    end do
  end function relative_rotation

  !===================================================================!
  ! THE ALGEBRA OF DIRECTIONS: fields and real vectors, a zero
  ! coefficient omitted from each sum.
  !===================================================================!

  ! the two directions normal to e, as TACS takes them
  subroutine normals(e, e1, e2)
    real(dp), intent(in)  :: e(3)
    real(dp), intent(out) :: e1(3), e2(3)
    real(dp) :: i(3)
    i = 0.0_dp
    i(minloc(abs(e), 1)) = 1.0_dp
    e2 = cross_product(e, i)
    e1 = cross_product(e2, e)
  end subroutine normals

  pure function cross_product(a, b) result(c)
    real(dp), intent(in) :: a(3), b(3)
    real(dp) :: c(3)
    c = [a(2) * b(3) - a(3) * b(2), a(3) * b(1) - a(1) * b(3), a(1) * b(2) - a(2) * b(1)]
  end function cross_product

  ! the field e x x for the fields e and the real vector x
  function crossed(e, x) result(c)
    type(continuous_field), intent(in) :: e(3)
    real(dp)              , intent(in) :: x(3)
    type(continuous_field) :: c(3)
    c(1) = combination([x(3), -x(2)], [e(2), e(3)])
    c(2) = combination([x(1), -x(3)], [e(3), e(1)])
    c(3) = combination([x(2), -x(1)], [e(1), e(2)])
  end function crossed

  ! the field a x b for the fields a and b
  function cross(a, b) result(c)
    type(continuous_field), intent(in) :: a(3), b(3)
    type(continuous_field) :: c(3)
    c(1) = a(2) * b(3) - a(3) * b(2)
    c(2) = a(3) * b(1) - a(1) * b(3)
    c(3) = a(1) * b(2) - a(2) * b(1)
  end function cross

  function dot(a, b) result(d)
    type(continuous_field), intent(in) :: a(3), b(3)
    type(continuous_field) :: d
    d = a(1) * b(1) + a(2) * b(2) + a(3) * b(3)
  end function dot

  function dotted(a, x) result(d)
    type(continuous_field), intent(in) :: a(3)
    real(dp)              , intent(in) :: x(3)
    type(continuous_field) :: d
    d = combination(x, a)
  end function dotted

  ! the sum of c(k) f(k) over the nonzero coefficients; a field of
  ! value zero when every coefficient is zero
  function combination(c, f) result(s)
    real(dp)              , intent(in) :: c(:)
    type(continuous_field), intent(in) :: f(:)
    type(continuous_field) :: s
    logical :: begun
    integer :: k
    begun = .false.
    do k = 1, size(c)
       if (c(k) == 0.0_dp) cycle
       if (begun) then
          s = s + c(k) * f(k)
       else
          s = c(k) * f(k)
          begun = .true.
       end if
    end do
    if (.not. begun) s = 0.0_dp * f(1)
  end function combination

end module multibody_dynamics
