!=====================================================================!
! RIGID BODIES AND THEIR JOINTS, stated as fields of time, from which
! a program forms the laws of a mechanism (dissertation, section
! 4.1.4): the motion of the bodies, and every condition of the joints
! stated at each of its three levels, each level paired with a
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
!      scissors(a, e, b)           b turns with a about the direction e
!                                  of a: the component along e of the
!                                  rotation between them zero, the
!                                  rotating scissors of a swashplate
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
! THE MECHANISM collects the bodies and the joints: the density, the
! sum of the bodies' actions; every condition, the bodies' norms and
! the joints' conditions; the unknowns in the order declared; and the
! initial data, each body in the reference configuration moving at the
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
! Its laws (laws), each the row of its unknown, state every condition
! c at each of its levels, with G = dc/dq and W the weight of a body's
! kinematic laws (body):
!
!      q        W (q_t - v) + G^T mu = 0                  kinematics
!      v        W (v_t - w) + G^T nu = 0
!      w        dL/dq - D(dL/dv) + G^T lambda = 0         motion
!      mu       c = 0                                     positions
!      nu       Dc = G v + dc/dt = 0                      velocities
!      lambda   D^2 c = 0                                 accelerations
!
! L the density and D the rate along the motion, q_t and v_t read as
! v and w (rate_of). Every level holds at every moment of every
! family, the first instant aside, where the initial data hold c and
! Dc and take the rows of mu and nu: a family algebraizes the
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
! its region, in the body's velocities, and the law of a coordinate's
! acceleration it reads gains the integral over the region of
! dL/dq - D(dL/dv) there; the laws of the part's deformation are the
! stationarity of that density along the region's coordinates less
! D(dL/df_t), the outer derivatives read by the basis as fluxes. At the first instant it is at rest in the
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
  use relation_binary     , only : ragged
  use operation_manifold  , only : continuous_manifold, discrete_manifold
  use operation_field     , only : continuous_field, discrete_field, integral, sin, cos, &
       &                           operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_expression, only : expression, jet_form
  use view_paraview_writer, only : paraview_writer, time_series
  use util_factorisation  , only : dense_factorisation
  use token_identity      , only : token
  use operation_elasticity, only : elastic_body, BODY_BEAM

  implicit none

  private
  public :: rigid_body, mechanism, body_table, surface, joint_conditions
  public :: spherical, revolute, cylindrical, fixed, rigid_link, revolute_driver, motion_driver, scissors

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
     type(continuous_field) :: u(3), eta, eps(3), velocity(7), acceleration(7), norm, norm_mu, norm_nu
   contains
     procedure :: position
     procedure :: moved
     procedure :: direction
     procedure :: angular_velocity
     procedure :: kinetic_energy
     procedure :: potential_energy
  end type rigid_body

  ! an elastic part fixed to a body: the elastic body, its root and its
  ! axes - span, chord, thickness - in that body's reference axes, the
  ! body, and the number of the density over its space it adds to
  type :: elastic_part
     type(elastic_body) :: body
     real(dp) :: root(3) = 0.0_dp, axes(3,3) = 0.0_dp
     type(rigid_body) :: base
     integer :: group = 0
  end type elastic_part

  ! the density over the space of one manifold, summed over the elastic
  ! parts on it: the manifold, the density, the coordinates of the
  ! space and the space factor
  type :: distributed_density
     type(token) :: on
     type(continuous_field) :: density
     type(continuous_field), allocatable :: coordinate(:)
     type(continuous_manifold) :: space
  end type distributed_density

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
  ! second body zero
  type :: joint_conditions
     type(continuous_field), allocatable :: field(:)
     integer :: body(2) = 0
     real(dp), allocatable :: rate(:,:), explicit(:)
  end type joint_conditions

  ! a joint of a mechanism as stated: its name, its conditions, the
  ! reaction paired with each and the numbers of its bodies, that of an
  ! absent second body zero
  type :: stated_joint
     character(len=:), allocatable :: name
     type(continuous_field), allocatable :: condition(:), reaction(:)
     integer :: body(2) = 0
  end type stated_joint

  ! the roles of an unknown's law: of a coordinate, its velocity and
  ! its acceleration; of a condition's three multipliers, the condition
  ! c, its rate Dc and its second rate D^2 c; of a field of the
  ! deformation of an elastic part
  integer, parameter :: ROLE_COORDINATE = 1, ROLE_VELOCITY = 2, ROLE_ACCELERATION = 3
  integer, parameter :: ROLE_CONDITION = 4, ROLE_RATE = 5, ROLE_SECOND_RATE = 6, ROLE_DEFORMATION = 7

  type :: mechanism
     type(continuous_field) :: t
     real(dp) :: gravity(3) = [0.0_dp, 0.0_dp, -9.81_dp]
     type(continuous_field) :: density, energy, power
     ! along each direction: the bodies' momentum's rate less gravity,
     ! the forces of the joints of two bodies, summed, and of the
     ! joints to the frame
     type(continuous_field) :: momentum(3), pairs(3), frame(3)
     logical :: stated = .false.
     type(continuous_field), allocatable :: unknowns(:)
     type(continuous_field), allocatable :: initial(:)
     type(continuous_field), allocatable :: guess(:)
     ! the bodies, the velocities stated of each - of its centre and its
     ! angular velocity - the row of its velocity in the initial data,
     ! and whether the joints corrected it; the rates of the joints'
     ! conditions at the first instant, and the bodies each reads
     type(rigid_body), allocatable :: bodies(:)
     real(dp), allocatable :: stated_velocity(:,:)
     integer , allocatable :: velocity_row(:)
     logical , allocatable :: corrected(:)
     real(dp), allocatable :: rate(:,:), explicit(:)
     integer , allocatable :: rate_bodies(:,:)
     ! the joints, in the order stated
     type(stated_joint), allocatable :: joints(:)
     ! every coordinate of the bodies, its velocity, its acceleration
     ! and the weight of its kinematic laws; every condition, of the
     ! bodies' norms and of the joints, with the multipliers of its
     ! three levels, mu of c, nu of Dc and the reaction of D^2 c; the
     ! fields of the elastic parts' deformation, with the part of each;
     ! and the role of each unknown's law with its place among those of
     ! its role
     type(continuous_field), allocatable :: coordinate(:), velocity(:), acceleration(:)
     real(dp)              , allocatable :: weight(:)
     type(continuous_field), allocatable :: condition(:), condition_mu(:), condition_nu(:), reaction(:)
     type(continuous_field), allocatable :: deformation(:)
     integer               , allocatable :: deformed_part(:)
     integer               , allocatable :: role(:), place(:)
     ! the elastic parts, the densities over the spaces of their
     ! manifolds, which of the unknowns are of space, and the
     ! conditions at the roots
     type(elastic_part)       , allocatable :: parts(:)
     type(distributed_density), allocatable :: densities(:)
     logical, allocatable :: of_space(:)
     type(continuous_field), allocatable :: root(:)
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
     procedure :: laws
     procedure :: rate_of
     procedure :: estimate
     procedure, private :: time_unknown
     procedure :: draw_with
     procedure :: draw_elastic_with
     procedure :: draw
  end type mechanism

  interface mechanism
     module procedure create_mechanism
  end interface mechanism

  type :: body_table
     character(len=32), allocatable :: name(:), mesh(:)
     real(dp), allocatable :: mass(:), centre(:,:), inertia(:,:,:), rate(:)
   contains
     procedure :: row
  end type body_table

  interface body_table
     module procedure read_table
  end interface body_table

contains

  function create_mechanism(t, gravity) result(this)

    type(continuous_field), intent(in) :: t
    real(dp)              , intent(in), optional :: gravity(3)
    type(mechanism) :: this

    this % t = t
    if (present(gravity)) this % gravity = gravity
    ! the power and the forces, zero before a body or a joint adds to
    ! them
    this % power    = 0.0_dp * t
    this % momentum = 0.0_dp * t
    this % pairs    = 0.0_dp * t
    this % frame    = 0.0_dp * t
    allocate(this % unknowns(0), this % initial(0), this % guess(0), this % drawn(0), this % surfaces(0))
    allocate(this % of_space(0), this % root(0), this % parts(0), this % densities(0), this % drawn_parts(0), &
         & this % part_surfaces(0))
    allocate(this % bodies(0), this % stated_velocity(6, 0), this % velocity_row(0), this % corrected(0), &
         & this % rate(12, 0), this % explicit(0), this % rate_bodies(2, 0), this % joints(0))
    allocate(this % coordinate(0), this % velocity(0), this % acceleration(0), this % weight(0), &
         & this % condition(0), this % condition_mu(0), this % condition_nu(0), this % reaction(0), &
         & this % deformation(0), this % deformed_part(0), this % role(0), this % place(0))

  end function create_mechanism

  !===================================================================!
  ! A BODY of the mechanism: its coordinates, their velocities and
  ! accelerations, and the multipliers of their norm's three levels
  ! declared on the manifold under the body's name; its action, in the
  ! velocities, added to the density, its norm to the conditions, its
  ! initial data and its estimate. The weight of its kinematic laws is
  ! its mass for the displacement and 4 J for the Euler parameters, J
  ! the mean of its principal moments, so that the multipliers of the
  ! rates pair with them as work: nu Dc a power, the reaction's D^2 c a
  ! power per unit time.
  !===================================================================!

  subroutine body(this, omega, b, name, centre, mass, inertia, velocity, angular_velocity)

    class(mechanism)         , intent(inout) :: this
    type(continuous_manifold), intent(inout) :: omega
    type(rigid_body)         , intent(out)   :: b
    character(len=*)         , intent(in)    :: name
    real(dp)                 , intent(in)    :: centre(3), mass, inertia(3,3)
    real(dp)                 , intent(in), optional :: velocity(3), angular_velocity(3)

    type(continuous_field) :: zero, unit, theta, coordinates(7), guessed(21)
    real(dp) :: v(3), w(3), rate, axis(3), start(3), turned(3), radial(3)
    character(len=32) :: names(7)
    character(len=1), parameter :: digit(3) = ['1', '2', '3']
    integer :: k, n0, c0

    v = 0.0_dp
    w = 0.0_dp
    if (present(velocity))         v = velocity
    if (present(angular_velocity)) w = angular_velocity
    b % name    = name
    b % number  = size(this % bodies) + 1
    b % centre  = centre
    b % mass    = mass
    b % inertia = inertia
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
    b % norm_mu = this % time_unknown(omega, name // '_norm_mu')
    b % norm_nu = this % time_unknown(omega, name // '_norm_nu')
    coordinates = [b % u, b % eta, b % eps]
    this % unknowns = [this % unknowns, coordinates, b % velocity, b % acceleration, b % norm, b % norm_mu, b % norm_nu]
    this % of_space = [this % of_space, (.false., k = 1, 24)]
    n0 = size(this % coordinate)
    c0 = size(this % condition)
    this % coordinate   = [this % coordinate, coordinates]
    this % velocity     = [this % velocity, b % velocity]
    this % acceleration = [this % acceleration, b % acceleration]
    this % weight       = [this % weight, (mass, k = 1, 3), &
         & (4.0_dp * (inertia(1, 1) + inertia(2, 2) + inertia(3, 3)) / 3.0_dp, k = 1, 4)]
    this % role  = [this % role, (ROLE_COORDINATE, k = 1, 7), (ROLE_VELOCITY, k = 1, 7), &
         & (ROLE_ACCELERATION, k = 1, 7), ROLE_SECOND_RATE, ROLE_CONDITION, ROLE_RATE]
    this % place = [this % place, (n0 + k, k = 1, 7), (n0 + k, k = 1, 7), (n0 + k, k = 1, 7), &
         & c0 + 1, c0 + 1, c0 + 1]
    this % condition    = [this % condition, normalized(b)]
    this % reaction     = [this % reaction, b % norm]
    this % condition_mu = [this % condition_mu, b % norm_mu]
    this % condition_nu = [this % condition_nu, b % norm_nu]

    call add(this, b % kinetic_energy() - b % potential_energy(this % gravity))
    if (allocated(this % energy % component)) then
       this % energy = this % energy + b % kinetic_energy() + b % potential_energy(this % gravity)
    else
       this % energy = b % kinetic_energy() + b % potential_energy(this % gravity)
    end if
    do k = 1, 3
       this % momentum(k) = this % momentum(k) + b % mass * (b % acceleration(k) - this % gravity(k))
    end do

    ! the initial data: at rest in the reference configuration but for
    ! the velocity of the centre and the rate of the rotation, stated
    ! until the joints' conditions restate them; the norm's mu and nu
    ! zero, as on every compatible motion
    start = v + cross_product(w, centre)
    this % velocity_row    = [this % velocity_row, size(this % initial) + 8]
    this % corrected       = [this % corrected, .false.]
    this % stated_velocity = reshape([this % stated_velocity, start, w], [6, b % number])
    this % initial = [this % initial, (b % u(k), k = 1, 3), b % eta - 1.0_dp, (b % eps(k), k = 1, 3), &
         & (b % velocity(k) - start(k), k = 1, 3), b % velocity(4), &
         & (b % velocity(4 + k) - w(k) / 2.0_dp, k = 1, 3), b % norm_mu, b % norm_nu]

    ! the estimate: the initial motion continued, the rotation by the
    ! angle |w| t about w and the translation v t, with its velocities
    ! and accelerations
    zero = continuous_field(omega, [0.0_dp])
    unit = continuous_field(omega, [1.0_dp])
    rate = norm2(w)
    if (rate > 0.0_dp) then
       axis   = w / rate
       turned = cross_product(axis, centre)
       radial = centre - axis * dot_product(axis, centre)
       theta  = rate * this % t
       do k = 1, 3
          guessed(k)      = v(k) * this % t + (cos(theta) - 1.0_dp) * radial(k) + turned(k) * sin(theta)
          guessed(7 + k)  = v(k) + rate * (turned(k) * cos(theta) - radial(k) * sin(theta))
          guessed(14 + k) = -rate**2 * (radial(k) * cos(theta) + turned(k) * sin(theta))
          guessed(4 + k)  = axis(k) * sin(theta / 2.0_dp)
          guessed(11 + k) = (rate / 2.0_dp) * axis(k) * cos(theta / 2.0_dp)
          guessed(18 + k) = -(rate**2 / 4.0_dp) * axis(k) * sin(theta / 2.0_dp)
       end do
       guessed(4)  = cos(theta / 2.0_dp)
       guessed(11) = -(rate / 2.0_dp) * sin(theta / 2.0_dp)
       guessed(18) = -(rate**2 / 4.0_dp) * cos(theta / 2.0_dp)
    else
       guessed = zero
       do k = 1, 3
          guessed(k)     = v(k) * this % t
          guessed(7 + k) = v(k) * unit
       end do
       guessed(4) = unit
    end if
    this % guess = [this % guess, guessed, zero, zero, zero]
    this % bodies = [this % bodies, b]

  end subroutine body

  !===================================================================!
  ! A JOINT of the mechanism: for each condition the multipliers of its
  ! three levels declared under the joint's name, the reaction of D^2 c
  ! by the condition's number and mu of c and nu of Dc after it, the
  ! condition added to the conditions with them and mu and nu zero at
  ! the first instant; of a condition that reads time explicitly, the
  ! reaction's power -reaction dc/dt to the power; the rates of its
  ! conditions at the first instant added to those of the joints before
  ! it, and the initial velocities restated to meet them all. Invalid
  ! input: a joint of a body not of this mechanism.
  !===================================================================!

  subroutine joint(this, omega, name, conditions)

    class(mechanism)         , intent(inout) :: this
    type(continuous_manifold), intent(inout) :: omega
    character(len=*)         , intent(in)    :: name
    type(joint_conditions)   , intent(in)    :: conditions

    type(continuous_field) :: reaction, mu, nu, force
    type(stated_joint) :: added
    character(len=8) :: label
    integer :: k, n, d

    do k = 1, 2
       if (conditions % body(k) < 0 .or. conditions % body(k) > size(this % bodies) .or. &
            & (k == 1 .and. conditions % body(k) == 0)) then
          error stop 'multibody_dynamics: a joint is of bodies of its mechanism'
       end if
    end do
    added % name      = name
    added % condition = conditions % field
    added % body      = conditions % body
    allocate(added % reaction(0))
    do k = 1, size(conditions % field)
       write(label, '(i0)') k
       reaction = this % time_unknown(omega, name // '_' // trim(label))
       mu       = this % time_unknown(omega, name // '_' // trim(label) // '_mu')
       nu       = this % time_unknown(omega, name // '_' // trim(label) // '_nu')
       added % reaction = [added % reaction, reaction]
       this % unknowns = [this % unknowns, reaction, mu, nu]
       this % of_space = [this % of_space, .false., .false., .false.]
       this % guess    = [this % guess, (continuous_field(omega, [0.0_dp]), d = 1, 3)]
       this % role     = [this % role, ROLE_SECOND_RATE, ROLE_CONDITION, ROLE_RATE]
       this % place    = [this % place, (size(this % condition) + 1, d = 1, 3)]
       this % condition    = [this % condition, conditions % field(k)]
       this % reaction     = [this % reaction, reaction]
       this % condition_mu = [this % condition_mu, mu]
       this % condition_nu = [this % condition_nu, nu]
       this % initial      = [this % initial, mu, nu]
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
       ! the power of the reaction, -reaction dc/dt, of a condition
       ! that reads time explicitly
       if (conditions % field(k) % component(1) % num_position_coordinates() == 0) cycle
       this % power = this % power - reaction * conditions % field(k) % partial(this % t)
    end do
    this % joints = [this % joints, added]
    n = size(this % explicit) + size(conditions % explicit)
    this % rate        = reshape([this % rate, conditions % rate], [12, n])
    this % explicit    = [this % explicit, conditions % explicit]
    this % rate_bodies = reshape([this % rate_bodies, (conditions % body, k = 1, size(conditions % explicit))], [2, n])
    call restate_velocities(this)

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

    j = joint_number(this, joint)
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

    j = joint_number(this, joint)
    p = 0.0_dp * this % t
    associate (g => this % joints(j))
      do k = 1, size(g % condition)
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

    type(continuous_field) :: slope, part
    type(expression) :: form
    logical :: begun
    integer :: i, j

    if (order < 1 .or. order > 2) error stop 'multibody_dynamics: a defect is of order 1 or 2'
    begun = .false.
    do i = 1, size(this % condition)
       form = jet_form(this % condition(i) % component(1))
       do j = 1, size(this % coordinate)
          if (form % highest_order_read(this % coordinate(j) % index(1)) < 0) cycle
          slope = this % condition(i) % partial(this % coordinate(j))
          if (order == 1) then
             part = this % reaction(i) * slope * (this % coordinate(j) % derivative([this % t]) - this % velocity(j))
          else
             part = this % reaction(i) * slope * (this % velocity(j) % derivative([this % t]) - this % acceleration(j))
          end if
          call accumulate(f, part, begun)
       end do
    end do
    if (.not. begun) f = 0.0_dp * this % t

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
  ! over its space is the kinetic energy of its point at the rate Dp
  ! along the motion (rate_of), and of its turning, at the body's
  ! angular velocity and the rate of its own rotation, with the moments
  ! of inertia its space does not resolve, less its strain energy and
  ! its potential energy,
  !
  !      m |Dp|^2/2 + w.J w/2 - W + m g.p,
  !
  ! m its mass per unit of its measure and W its strain energy. The
  ! densities of the parts on one manifold are summed, one density over
  ! that manifold's space. At the root, where the program states its
  ! conditions, the part's clamp is zero at each level, its fields, their
  ! rates and their accelerations; it begins at rest in the body's axes,
  ! and its estimate is zero.
  !===================================================================!

  subroutine elastic(this, omega, body, b, root, axes)

    class(mechanism)         , intent(inout) :: this
    type(continuous_manifold), intent(inout) :: omega
    type(elastic_body)       , intent(in)    :: body
    type(rigid_body)         , intent(in)    :: b
    real(dp)                 , intent(in)    :: root(3), axes(3,3)

    type(elastic_part) :: part
    type(continuous_field) :: position(3), centre(3), p(3), rate, turning(3), body_rate(3), own(3), energy
    type(continuous_field) :: zero, inertia
    logical :: stated
    integer :: k, i, j, n, g

    part % body = body
    part % root = root
    part % axes = axes
    part % base = b
    n = size(body % unknowns)
    do k = 1, n
       this % unknowns   = [this % unknowns, body % unknowns(k)]
       this % of_space   = [this % of_space, .true.]
       this % role       = [this % role, ROLE_DEFORMATION]
       this % place      = [this % place, size(this % deformation) + 1]
       this % deformation = [this % deformation, body % unknowns(k)]
       this % deformed_part  = [this % deformed_part, size(this % parts) + 1]
    end do

    ! its point and where the body moves it; the kinetic energy of the
    ! point and that of the turning
    position = body % position()
    do k = 1, 3
       centre(k) = root(k) + axes(k, 1) * position(1) + axes(k, 2) * position(2) + axes(k, 3) * position(3)
    end do
    p = b % moved(centre)
    rate   = this % rate_of(p(1))
    energy = rate * rate
    do k = 2, 3
       rate   = this % rate_of(p(k))
       energy = energy + rate * rate
    end do
    energy    = (body % mass / 2.0_dp) * energy
    body_rate = b % angular_velocity()
    do j = 1, 3
       if (body % turning(j)) own(j) = body % rotation(j) % derivative([this % t])
    end do
    do k = 1, 3
       turning(k) = body_rate(k)
       do j = 1, 3
          if (body % turning(j) .and. axes(k, j) /= 0.0_dp) turning(k) = turning(k) + axes(k, j) * own(j)
       end do
    end do
    ! the moments of inertia in the body's reference axes, J_ij the sum
    ! of the moments about the axes k with a_ik a_jk nonzero
    do i = 1, 3
       do j = i, 3
          stated = .false.
          do k = 1, 3
             if (.not. body % rotary(k)) cycle
             if (axes(i, k) * axes(j, k) == 0.0_dp) cycle
             if (stated) then
                inertia = inertia + body % moments(k) * (axes(i, k) * axes(j, k))
             else
                inertia = body % moments(k) * (axes(i, k) * axes(j, k))
                stated  = .true.
             end if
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
    energy = energy - body % energy + body % mass * combination(this % gravity, p)

    ! summed with the densities of the parts on its manifold
    g = 0
    do k = 1, size(this % densities)
       if (this % densities(k) % on % matches(body % u % on)) g = k
    end do
    if (g == 0) then
       this % densities = [this % densities, distributed_density(body % u % on, energy, body % coordinate, omega % space())]
       g = size(this % densities)
    else
       this % densities(g) % density = this % densities(g) % density + energy
    end if
    part % group = g
    this % parts = [this % parts, part]

    ! at the first instant at rest in the body's axes and not
    ! accelerated there, so that its law of motion gives its
    ! equilibrium in the turning body, stretched and bent by the
    ! turning and by gravity; its clamp zero at the root at each level,
    ! the fields, their rates and their accelerations; the estimate
    ! zero
    do k = 1, n
       this % initial = [this % initial, body % unknowns(k) % derivative([this % t])]
    end do
    do k = 1, n
       this % initial = [this % initial, body % unknowns(k) % derivative([this % t, this % t])]
    end do
    do k = 1, size(body % clamp)
       this % root = [this % root, body % clamp(k)]
    end do
    do k = 1, size(body % clamp)
       this % root = [this % root, body % clamp(k) % derivative([this % t])]
    end do
    do k = 1, size(body % clamp)
       this % root = [this % root, body % clamp(k) % derivative([this % t, this % t])]
    end do
    zero = continuous_field(omega, [0.0_dp])
    do k = 1, n
       this % guess = [this % guess, zero]
    end do

  end subroutine elastic

  subroutine add(this, term)
    type(mechanism)       , intent(inout) :: this
    type(continuous_field), intent(in)    :: term
    if (this % stated) then
       this % density = this % density + term
    else
       this % density = term
       this % stated  = .true.
    end if
  end subroutine add

  !===================================================================!
  ! THE LAWS, in the order the unknowns are declared, each the row of
  ! its unknown. Of a coordinate q, its velocity v and its acceleration
  ! w, with the weight W, and of a condition c with the multipliers mu,
  ! nu and the reaction lambda of its levels, G = dc/dq:
  !
  !      q     W (q_t - v) + G^T mu = 0                     kinematics
  !      v     W (v_t - w) + G^T nu = 0
  !      w     dL/dq - D(dL/dv) + G^T lambda = 0            motion
  !      mu    c = 0
  !      nu    Dc = G v + dc/dt = 0
  !      lambda  D^2 c = D(Dc) = 0
  !
  ! summed over the conditions, L the density, the bodies' kinetic
  ! energy in the velocities less their potential energy, and D the
  ! rate along the motion the laws state (rate_of). Of an unknown of
  ! time alone the density over a region reads, the integral over the
  ! region of dL/dq - D(dL/dv) of that density is added; of a field f
  ! of the deformation of an elastic part, the stationarity of the
  ! density over its region along the region's coordinates less
  ! D(dL/df_t), the outer derivatives read by the basis as fluxes.
  !===================================================================!

  function laws(this) result(equations)

    class(mechanism), intent(in) :: this
    type(continuous_field), allocatable :: equations(:)

    type(continuous_field), allocatable :: slope(:,:), rate(:)
    type(continuous_field) :: law, term, f
    type(expression) :: form
    type(expression), allocatable :: spread_form(:)
    logical, allocatable :: reads(:,:)
    logical :: begun
    integer :: i, j, k, g, nc, nq

    ! the rows G of the conditions, and their rates Dc
    nc = size(this % condition)
    nq = size(this % coordinate)
    allocate(slope(nc, nq), reads(nc, nq), rate(nc))
    do i = 1, nc
       form  = jet_form(this % condition(i) % component(1))
       begun = .false.
       do j = 1, nq
          reads(i, j) = form % highest_order_read(this % coordinate(j) % index(1)) >= 0
          if (.not. reads(i, j)) cycle
          slope(i, j) = this % condition(i) % partial(this % coordinate(j))
          call accumulate(rate(i), slope(i, j) * this % velocity(j), begun)
       end do
       if (this % condition(i) % component(1) % num_position_coordinates() > 0) then
          call accumulate(rate(i), this % condition(i) % partial(this % t), begun)
       end if
    end do
    allocate(spread_form(size(this % densities)))
    do g = 1, size(this % densities)
       spread_form(g) = jet_form(this % densities(g) % density % component(1))
    end do

    allocate(equations(size(this % unknowns)))
    do k = 1, size(this % unknowns)
       i = this % place(k)
       select case (this % role(k))
       case (ROLE_CONDITION)
          equations(k) = this % condition(i)
       case (ROLE_RATE)
          equations(k) = rate(i)
       case (ROLE_SECOND_RATE)
          equations(k) = this % rate_of(rate(i))
       case (ROLE_COORDINATE)
          law = this % weight(i) * (this % coordinate(i) % derivative([this % t]) - this % velocity(i))
          do j = 1, nc
             if (reads(j, i)) law = law + slope(j, i) * this % condition_mu(j)
          end do
          equations(k) = law
       case (ROLE_VELOCITY)
          law = this % weight(i) * (this % velocity(i) % derivative([this % t]) - this % acceleration(i))
          do j = 1, nc
             if (reads(j, i)) law = law + slope(j, i) * this % condition_nu(j)
          end do
          equations(k) = law
       case (ROLE_ACCELERATION)
          law = this % density % partial(this % coordinate(i)) &
               & - this % rate_of(this % density % partial(this % velocity(i)))
          do j = 1, nc
             if (reads(j, i)) law = law + this % reaction(j) * slope(j, i)
          end do
          do g = 1, size(this % densities)
             associate (density => this % densities(g) % density)
               if (spread_form(g) % highest_order_read(this % coordinate(i) % index(1)) >= 0 .or. &
                    & spread_form(g) % highest_order_read(this % velocity(i) % index(1)) >= 0) then
                  term = density % partial(this % coordinate(i)) - this % rate_of(density % partial(this % velocity(i)))
                  law  = law + integral(term, over=this % densities(g) % space)
               end if
             end associate
          end do
          equations(k) = law
       case (ROLE_DEFORMATION)
          f = this % deformation(i)
          g = this % parts(this % deformed_part(i)) % group
          associate (density => this % densities(g) % density)
            equations(k) = density % stationarity(f, this % densities(g) % coordinate) &
                 & - this % rate_of(density % partial(f % derivative([this % t])))
          end associate
       end select
    end do

  end function laws

  !===================================================================!
  ! THE RATE OF A FIELD along the motion the laws state: its partial in
  ! time, and its partials in the coordinates times their velocities,
  ! in the velocities times their accelerations, and in the fields of
  ! the deformation and their rates times the rates of those,
  !
  !      De = de/dt + de/dq v + de/dv w + de/df f_t + de/df_t f_tt,
  !
  ! the total derivative along time with q_t and v_t read as v and w,
  ! which they equal on every compatible motion. Each partial is formed
  ! only in an unknown the field reads.
  !===================================================================!

  function rate_of(this, e) result(d)

    class(mechanism)      , intent(in) :: this
    type(continuous_field), intent(in) :: e
    type(continuous_field) :: d

    type(expression) :: form
    logical :: begun
    integer :: j, o

    form  = jet_form(e % component(1))
    begun = .false.
    if (e % component(1) % num_position_coordinates() > 0) call accumulate(d, e % partial(this % t), begun)
    do j = 1, size(this % coordinate)
       if (form % highest_order_read(this % coordinate(j) % index(1)) >= 0) then
          call accumulate(d, e % partial(this % coordinate(j)) * this % velocity(j), begun)
       end if
       if (form % highest_order_read(this % velocity(j) % index(1)) >= 0) then
          call accumulate(d, e % partial(this % velocity(j)) * this % acceleration(j), begun)
       end if
    end do
    do j = 1, size(this % deformation)
       o = form % highest_order_read(this % deformation(j) % index(1))
       associate (f => this % deformation(j))
         if (o >= 0) call accumulate(d, e % partial(f) * f % derivative([this % t]), begun)
         if (o >= 1) call accumulate(d, e % partial(f % derivative([this % t])) * f % derivative([this % t, this % t]), &
              & begun)
       end associate
    end do
    if (.not. begun) d = 0.0_dp * this % t

  end function rate_of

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

  ! the estimate: the tuple of the unknowns' estimates
  function estimate(this, omega) result(tuple)
    class(mechanism)         , intent(in) :: this
    type(continuous_manifold), intent(in) :: omega
    type(continuous_field) :: tuple
    tuple = continuous_field(omega, this % guess)
  end function estimate

  !===================================================================!
  ! THE DRAWING: a body drawn with a surface, and a blade as a beam
  ! with a surface of its blade - a box, or a mesh - in the reference
  ! configuration; and on a solution, at every instant of the stride
  ! given, the surfaces moved, <name>_<instant>.vtu, with <name>.pvd
  ! the time series. A body's surface moves with it; a point X of a
  ! beam's surface, at the span s = (X - root).e_s and the offsets
  ! c and f along the chord and the thickness, moves with its section,
  !
  !      X + u e_s + v e_c + w e_f + phi e_s x (c e_c + f e_f)
  !        - (c v_x + f w_x) e_s,
  !
  ! the fields and their slopes read from the hermite cubics at s, and
  ! then with the body the beam is fixed to. Each cell is marked by its
  ! body, and at each point is the deflection of the beam, in the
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

  subroutine draw(this, solution, name, every)

    class(mechanism)    , intent(in) :: this
    type(discrete_field), intent(in) :: solution
    character(len=*)    , intent(in) :: name
    integer             , intent(in) :: every

    type(discrete_field) :: coordinates, bodies, values, slopes
    type(paraview_writer) :: writer
    ! the name of the drawn field: a variable, since gfortran 15
    ! finalizes a string written inside an array constructor
    type(string) :: body_name(1)
    character(len=256), allocatable :: files(:)
    character(len=32), allocatable :: names(:)
    real(dp), allocatable :: points(:,:), body(:,:), times(:), moved(:,:), deflection(:,:), node(:)
    real(dp), allocatable :: field(:,:,:), slope(:,:,:)
    integer , allocatable :: corners(:,:), count(:), kinds(:)
    real(dp) :: c(3,3), u(3), eta, eps(3), local(4), rate(4), along, chord, across, offset(3), p(3), h, xi
    character(len=4), parameter :: suffix(4) = ['_u  ', '_v  ', '_w  ', '_phi']
    character(len=256) :: file
    integer :: b, k, j, i, np, nc, p0, c0, ns, m, first, nb, nr, f

    if (this_image() /= 1) return
    nr = size(this % drawn)
    nb = size(this % drawn_parts)
    ! the coordinates of the bodies drawn, and of the bodies the beams
    ! are fixed to
    allocate(names(0))
    do b = 1, nr
       names = [character(len=32) :: names, coordinate_names(this % drawn(b) % name)]
    end do
    if (nr > 0) coordinates = solution % fields(names)
    deallocate(names)
    allocate(names(0))
    do b = 1, nb
       names = [character(len=32) :: names, coordinate_names(this % parts(this % drawn_parts(b)) % base % name)]
    end do
    if (nb > 0) bodies = solution % fields(names)
    np = sum([(size(this % surfaces(b) % points, 2), b = 1, nr)]) &
         & + sum([(size(this % part_surfaces(b) % points, 2), b = 1, nb)])
    nc = sum([(size(this % surfaces(b) % count), b = 1, nr)]) + sum([(size(this % part_surfaces(b) % count), b = 1, nb)])
    allocate(points(3, np), deflection(3, np), corners(4, nc), count(nc), kinds(nc), body(nc, 1))
    allocate(files(0), times(0))
    select type (on => solution % on)
    type is (discrete_manifold)
       ! the points of an instant, along the span when the drawn parts
       ! are beams, and the span coordinate of each
       ns = on % num_cells()
       allocate(node(ns), source=0.0_dp)
       if (any([(this % parts(this % drawn_parts(b)) % body % kind == BODY_BEAM, b = 1, nb)])) then
          do j = 1, ns
             associate (x => on % position(on % point_of(1, j)))
               node(j) = x(size(x))
             end associate
          end do
       end if
       allocate(field(4, ns * on % num_instants(), nb), slope(4, ns * on % num_instants(), nb), source=0.0_dp)
       do b = 1, nb
          associate (part => this % parts(this % drawn_parts(b)))
            if (part % body % kind /= BODY_BEAM) cycle
             do f = 1, 4
                ! the name in an array of its own first: a constructor
                ! with a type spec passed straight as an argument
                ! corrupts the memory under the compiler in use
                deallocate(names)
                allocate(names(1))
                names(1) = part % body % name // trim(suffix(f))
                values = solution % fields(names)
                slopes = values % derivative([part % body % coordinate(1)])
                field(f, :, b) = values % value(:, 1)
                slope(f, :, b) = slopes % value(:, 1)
             end do
          end associate
       end do
       do k = 1, on % num_instants(), every
          first = (k - 1) * ns + 1
          deflection = 0.0_dp
          p0 = 0
          c0 = 0
          do b = 1, nr
             call body_at(coordinates, b, first, u, eta, eps)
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
             call body_at(bodies, b, first, u, eta, eps)
             c = rotation(eta, eps)
             associate (s => this % part_surfaces(b), blade => this % parts(this % drawn_parts(b)), &
                  &     r0 => this % parts(this % drawn_parts(b)) % base % centre)
               moved = s % points
               ! a plate or a solid moved with its body alone: its
               ! deflection is not drawn
               if (blade % body % kind /= BODY_BEAM) then
                  do i = 1, size(moved, 2)
                     moved(:, i) = r0 + u + matmul(transpose(c), s % points(:, i) - r0)
                  end do
               end if
               do i = 1, size(moved, 2)
                  if (blade % body % kind /= BODY_BEAM) exit
                  ! the section through the point, and the point's offsets
                  along  = min(max(dot_product(s % points(:, i) - blade % root, blade % axes(:, 1)), node(1)), node(ns))
                  chord  = dot_product(s % points(:, i) - blade % root, blade % axes(:, 2))
                  across = dot_product(s % points(:, i) - blade % root, blade % axes(:, 3))
                  m = 1
                  do j = 1, ns - 1
                     if (along >= node(j)) m = j
                  end do
                  h  = node(m + 1) - node(m)
                  xi = (along - node(m)) / h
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
    class default
       error stop 'multibody_dynamics: a mechanism is drawn on a solution of its manifold'
    end select
    call time_series(trim(name) // '.pvd', files, times)

  contains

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
         & table % inertia(3, 3, 0), table % rate(0))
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

  !===================================================================!
  ! THE KINEMATICS OF A BODY: the point x of the reference
  ! configuration, r0 + u + C^T (x - r0); the direction e of the body,
  ! C^T e = e + 2 eta eps x e + 2 eps x (eps x e); the angular velocity
  ! in the body's axes.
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
       p(k) = d(k) + 2.0_dp * (b % eta * s(k) + r(k)) + b % u(k) + b % centre(k)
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
       if (e(k) /= 0.0_dp) d(k) = d(k) + e(k)
    end do
  end function direction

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
    end do
  end function angular_velocity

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
  function potential_energy(b, gravity) result(energy)
    class(rigid_body), intent(in) :: b
    real(dp)         , intent(in) :: gravity(3)
    type(continuous_field) :: energy
    energy = combination(-b % mass * gravity, b % u)
  end function potential_energy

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

  function scissors(a, e, b) result(g)
    type(rigid_body), intent(in) :: a, b
    real(dp)        , intent(in) :: e(3)
    type(joint_conditions) :: g
    g = joint_of([dotted(relative_rotation(a, b), e)], a, b)
    g % rate(4:6, 1)   = -e / 2.0_dp
    g % rate(10:12, 1) = e / 2.0_dp
  end function scissors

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
