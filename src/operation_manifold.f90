!=====================================================================!
! Module that states the manifold, continuous and discrete.
!
! A continuous manifold is a product of coordinates with their
! extents: a time interval, a region of space, either, or neither, in
! which case the manifold is a point. Its coordinate functions and its
! unknown functions are fields on it; a part of it (the face at one
! instant, the time factor, the space factor) is a manifold of its own
! that records its parent.
!
!                    t = T, a face
!            +---------------------+
!            |                     |
!       t    |   [0, T] x Omega    |   the whole
!            |                     |
!            +---------------------+
!                    t = 0, a face
!                       x
!
!      time factor   [0, T]      space factor   Omega
!      design factor { nu_0 }
!
! Its discrete image is the product of the points chosen along each
! coordinate: the instants of the interval, the cells of a mesh of the
! region. Nothing else: the approximation of a derivative is a property
! of the residual placed on the points, not of the points. The image
! states which coordinates it has by what it stores (its instants, its
! cells, the expansion of its design) and repeats no declaration of the
! manifold it is the image of.
!
!      coordinate index   1 the time, then the space axes in order
!      point index        instant outer, cell inner
!      position(p)        the instant and the cell centre
!      measure(p)         the instant's share of the interval times the cell's volume
!
!      point p      1   2   3 | 4   5   6 | 7   8   9       three cells
!      instant k    1         | 2         | 3
!      cell c       1   2   3 | 1   2   3 | 1   2   3
!
! The points are a graph, the product of the instants and the cells:
! the instants a chain, each joined to the next, the cells joined by
! their faces, so that the edges of the points are the time's incidence
! at every cell beside the space's at every instant, C_T x I and I x C_S.
! The point of an instant and a cell, and the instant and the cell of a
! point, are queries of the graph. The graph is formed with the
! manifold and formed again whenever its instants are set
! (set_instants), the one way the instants change.
!
!      instants   1 --> 2 --> 3          cells   1 -- 2 -- 3
!
!      points     1 -- 2 -- 3            instant 1
!                 |    |    |
!                 4 -- 5 -- 6            instant 2
!                 |    |    |
!                 7 -- 8 -- 9            instant 3
!
! The design. The design coordinate nu is a point of the design space,
! fixed at a value nu_0; its discrete image is the expansion of an
! order at that value, which operation_expansion states, so that the
! discrete manifold is the instants (and cells) times the orders of
! the expansion.
!
! The chart. A region read from a geometry file may name the
! parameters of the chart its patch maps, region('ring', parameters=
! ['r    ', 'theta']). Each parameter is a coordinate of the manifold,
! numbered after the three of space, that names faces alone: the face
! where it takes the value of an end knot is the patch's face there,
! its points those of the patch's net at that end (chart_face,
! operation_derivative_approximation). No derivative is along it, and
! no unknown of the region is a function of it.
!
!      r     = omega % coordinate('r')
!      inner = omega % submanifold([r], [0.0_dp])    the curve r = 0
!
! The normal. A face of space has an outward unit normal, one field
! of the region for each coordinate of space, numbered after the
! chart's parameters (normal). A natural condition on the face reads it, a force stated
! as the law's fluxes along the normal: its value at each site of the
! face's quadrature is the normal there (natural_load,
! operation_lagrangian). No derivative is along it, and no unknown is
! a function of it.
!
!      n    = inner % normal()
!      r_in = continuous_residual(inner, [s_xx*n(1) + s_xy*n(2) + p*n(1), &
!                                         s_xy*n(1) + s_yy*n(2) + p*n(2)])
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_manifold

  use util_precision     , only : dp
  use token_identity     , only : token, next_token
  use operation_expansion, only : expansion
  use operation_field    , only : continuous_support, discrete_support, continuous_field
  use operation_field    , only : unknown_field, coordinate_field
  use operation_field    , only : WHOLE, TIME_FACE, TIME_FACTOR, SPACE_FACTOR, DESIGN_FACTOR, SPACE_FACE
  use view_mesh          , only : mesh, values_of
  use view_mesh_builder  , only : mesh_from_gmsh, mesh_from_points, mesh_of_corners, mesh_of_nodes, mesh_of_patch, &
       &                         mesh_of_patches, mesh_of_lattice
  use operation_spline   , only : spline_patch
  use view_directed_stored , only : stored_directed_graph
  use view_directed_product, only : product_graph, FIRST_FACTOR, SECOND_FACTOR
  use operation_expression , only : expression, constant, operator(+), operator(*)
  use operation_reference_element, only : quadrature_rule, CELL_SEGMENT

  implicit none

  private

  public :: continuous_manifold, discrete_manifold
  public :: interval, region, points, mesh, corners, nodes, control_points, parameter

  ! The longest name of an unknown or a design coordinate
  integer, parameter :: MAX_NAME = 32

  !-------------------------------------------------------------------!
  ! Type that models an interval [a, b] of time or of one space
  ! coordinate
  !-------------------------------------------------------------------!

  type :: interval
     real(dp) :: a = 0.0_dp, b = 0.0_dp
  end type interval

  interface interval
     module procedure create_interval
  end interface interval

  !-------------------------------------------------------------------!
  ! Type that models the region of space: as a gmsh geometry file
  ! describes it, or the interval of one space coordinate
  !-------------------------------------------------------------------!

  type :: region
     character(len=:), allocatable :: geometry
     type(interval)  , allocatable :: extent
     ! the names of the parameters of the chart, none where none is named
     character(len=8), allocatable :: parameters(:)
  end type region

  interface region
     module procedure create_region
     module procedure create_region_of_interval
  end interface region

  !-------------------------------------------------------------------!
  ! Type that models the points of an interval of time or of a space
  ! coordinate: n equally spaced, or the list given, ascending from one
  ! end of the interval to the other
  !-------------------------------------------------------------------!

  type :: points
     integer               :: n = 0
     real(dp), allocatable :: position(:)
     ! where the points are functions of the design, affine in it:
     ! point k at the design s is design_offset(k) + sum over i of
     ! design_rate(k, i) s_i at every design, the one the manifold
     ! states included, design_offset the points at design zero
     real(dp), allocatable :: design_rate(:,:), design_offset(:)
     ! the degree of the lattice values on the segments between the
     ! points, nodes(points(n), degree): one, the points themselves
     integer               :: degree = 1
  end type points

  interface points
     module procedure create_points
     module procedure create_points_at
  end interface points

  interface mesh
     module procedure mesh_from_file
     module procedure mesh_of_box
  end interface mesh

  ! The corners of a mesh as the points of a region, the mesh's cells
  ! the elements of their corners
  interface corners
     module procedure corners_of
  end interface corners

  ! The nodes of the lattice values of a degree on the cells of a mesh,
  ! or on the segments between the points of an interval, as the points
  ! of a region, the cells the elements of their nodes
  interface nodes
     module procedure nodes_of
     module procedure nodes_of_points
  end interface nodes

  ! The control points of a spline patch, or of patches joined along the
  ! faces they share, C^0 or of a smoothness given, as the points of a
  ! region, the spans its cells
  interface control_points
     module procedure control_points_of
     module procedure control_points_of_patches
  end interface control_points

  !-------------------------------------------------------------------!
  ! Type that models the design: a coordinate fixed at a value, a point
  ! of the design space; its discrete image is the expansion of an
  ! order at that value, so that the discrete solution stores its
  ! derivatives along the design to the order
  !-------------------------------------------------------------------!

  type :: parameter
     character(len=MAX_NAME) :: name = ''
     real(dp)                :: value = 0.0_dp
  end type parameter

  interface parameter
     module procedure create_parameter
  end interface parameter

  !-------------------------------------------------------------------!
  ! Type that models the continuous manifold: which coordinates it has,
  ! their extents, and the unknowns declared on it
  !-------------------------------------------------------------------!

  type, extends(continuous_support) :: continuous_manifold

     ! The coordinates and their extents
     logical                      :: with_time   = .false.
     logical                      :: with_space  = .false.
     logical                      :: with_design = .false.
     type(interval)               :: span
     type(region)                 :: geometry
     type(parameter), allocatable :: design_parameter(:)

     ! The unknowns, one name per component
     integer                              :: num_unknowns = 0
     character(len=MAX_NAME), allocatable :: unknown_name(:)

     ! The declaration of each unknown, one token for the components of
     ! one declaration, and whether the unknown is the pullback of an
     ! unknown of another manifold, whose declaration it shares
     type(token)            , allocatable :: unknown_token(:)
     logical                , allocatable :: pulled_back(:)

     ! The face of space across which a pullback of a field of space
     ! meets the unknown it pulls back: the coordinate, zero for every
     ! other unknown, and its value there
     integer                , allocatable :: across_axis(:)
     real(dp)               , allocatable :: across_value(:)

     ! An unknown of a manifold of space that is a function of no
     ! coordinate of space: of time alone, or of the design alone
     logical, allocatable :: of_time_alone(:)

     ! The manifold a part of a partition is cut from (manifold_
     ! partition); undeclared for a manifold that is no such part
     type(token) :: cut_from

   contains

     procedure :: unknown         => manifold_unknown
     procedure :: pullback        => manifold_pullback
     procedure :: descent         => manifold_descent
     procedure :: lift            => manifold_lift
     procedure, private :: read_from
     procedure :: partition       => manifold_partition
     procedure :: coordinate      => manifold_coordinate
     procedure :: integrate       => manifold_integrate
     procedure :: boundary        => manifold_boundary
     procedure :: submanifold     => manifold_submanifold
     procedure :: chart_parameter
     procedure :: on_chart
     procedure :: normal          => manifold_normal
     procedure :: normal_coordinate
     procedure :: time            => manifold_time
     procedure :: space           => manifold_space
     procedure :: design          => manifold_design
     procedure :: direction       => manifold_direction
     procedure :: discretize      => manifold_discretize
     procedure :: num_coordinates => manifold_num_coordinates
     procedure :: is_point
     procedure :: is_time_face
     procedure :: is_space_face
     procedure :: is_time_factor
     procedure :: is_space_factor
     procedure :: is_design_factor
     procedure :: across_face

     procedure, private, non_overridable :: default_arguments
     procedure, private, non_overridable :: part_of
  end type continuous_manifold

  interface continuous_manifold
     module procedure create_manifold
     module procedure create_manifold_of_designs
  end interface continuous_manifold

  !-------------------------------------------------------------------!
  ! Type that models the discrete manifold: the instants, the cells and
  ! their centres and volumes, and the expansion of the design the
  ! support stores
  !-------------------------------------------------------------------!

  type, extends(discrete_support) :: discrete_manifold

     real(dp), allocatable :: instant(:)
     type(mesh)            :: cells
     integer               :: dimension = 0
     real(dp), allocatable :: centre(:)
     real(dp), allocatable :: volume(:)
     ! The points, the product of the instants and the cells
     type(product_graph)   :: graph
     ! Where the instants are functions of the design, affine in it:
     ! instant(k) = instant_design_offset(k) + sum over i of
     ! instant_design_rate(k, i) s_i, s the
     ! design the expansion states (instants_at_design)
     real(dp), allocatable :: instant_design_rate(:,:), instant_design_offset(:)
     ! The points that discretize the region of an interval, where
     ! points discretize it, of the degree of their nodes
     type(points), allocatable :: spaced

   contains

     procedure :: num_points      => discrete_num_points
     procedure :: partition       => discrete_partition
     procedure :: num_coordinates => discrete_num_coordinates
     procedure :: position        => discrete_position
     procedure :: measure         => discrete_measure
     procedure :: design_factor   => discrete_design_factor
     procedure :: measure_on_face => discrete_measure_on_face
     procedure :: num_instants
     procedure :: num_cells
     procedure :: step
     procedure :: point_of
     procedure :: instant_of
     procedure :: cell_of
     procedure :: cell_ends => discrete_cell_ends
     procedure :: set_instants
     procedure :: instants_at_design
     procedure :: step_seeds
     procedure, private :: points_formed

  end type discrete_manifold

contains

  !===================================================================!
  ! Creates an interval [a, b]; b at or below a stops the program
  !===================================================================!

  function create_interval(a, b) result(this)

    real(dp), intent(in) :: a, b
    type(interval)       :: this

    character(len=250) :: message

    if (b <= a) then
       write(message,'(a,es12.5,a,es12.5)') 'operation_manifold: an interval requires b > a; a = ', &
            & a, ', b = ', b
       error stop trim(message)
    end if
    this % a = a
    this % b = b

  end function create_interval

  !===================================================================!
  ! Creates the region a gmsh geometry file describes, and the names of
  ! the parameters of its chart where given. Invalid input: a name of
  ! no character or of more than 8, one of t, x, y and z, or one
  ! repeated.
  !===================================================================!

  function create_region(geometry, parameters) result(this)

    character(len=*), intent(in)           :: geometry
    character(len=*), intent(in), optional :: parameters(:)
    type(region)                           :: this

    integer :: k

    this % geometry = geometry
    if (.not. present(parameters)) return
    do k = 1, size(parameters)
       if (len_trim(parameters(k)) < 1 .or. len_trim(parameters(k)) > 8) then
          error stop 'operation_manifold: a parameter of the chart is named by one to 8 characters'
       end if
       if (any(trim(parameters(k)) == ['t', 'x', 'y', 'z'])) then
          error stop 'operation_manifold: a parameter of the chart is named other than t, x, y and z'
       end if
       if (any(parameters(1:k - 1) == parameters(k))) then
          error stop 'operation_manifold: a parameter of the chart is named once; the name repeated is ' &
               & // trim(parameters(k))
       end if
    end do
    allocate(this % parameters(size(parameters)))
    this % parameters = parameters

  end function create_region

  !===================================================================!
  ! Creates the region of one space coordinate, an interval
  !===================================================================!

  function create_region_of_interval(extent) result(this)

    type(interval), intent(in) :: extent
    type(region)               :: this

    this % extent = extent

  end function create_region_of_interval

  !===================================================================!
  ! Creates n equally spaced points; fewer than two stop the program
  !===================================================================!

  function create_points(n) result(this)

    integer, intent(in) :: n
    type(points)        :: this

    character(len=250) :: message

    if (n < 2) then
       write(message,'(a,i0)') 'operation_manifold: an interval is discretized by two points at &
            &least; n = ', n
       error stop trim(message)
    end if
    this % n = n

  end function create_points

  !===================================================================!
  ! Creates the points listed; fewer than two, or a list that does not
  ! ascend, stop the program
  !===================================================================!

  function create_points_at(position, design_rate, design_offset) result(this)

    real(dp), intent(in)           :: position(:)
    real(dp), intent(in), optional :: design_rate(:,:), design_offset(:)
    type(points)                   :: this

    integer            :: k
    character(len=250) :: message

    if (size(position) < 2) then
       write(message,'(a,i0)') 'operation_manifold: an interval is discretized by two points at &
            &least; size(position) = ', size(position)
       error stop trim(message)
    end if
    do k = 2, size(position)
       if (position(k) <= position(k - 1)) then
          write(message,'(a,i0)') 'operation_manifold: the points ascend; point ', k
          error stop trim(message) // ' does not follow the one before it'
       end if
    end do
    this % n        = size(position)
    this % position = position
    if (present(design_rate) .neqv. present(design_offset)) then
       error stop 'operation_manifold: points that follow the design name their offset and their rate'
    end if
    if (present(design_rate)) then
       if (size(design_rate, 1) /= size(position) .or. size(design_offset) /= size(position)) then
          error stop 'operation_manifold: points that follow the design name the offset and the rate of each point'
       end if
       this % design_rate   = design_rate
       this % design_offset = design_offset
    end if

  end function create_points_at

  !===================================================================!
  ! Returns the mesh a gmsh file states
  !===================================================================!

  function mesh_from_file(filename) result(cells)

    character(len=*), intent(in) :: filename
    type(mesh)                   :: cells

    cells = mesh_from_gmsh(filename)

  end function mesh_from_file

  !===================================================================!
  ! Returns the mesh of the box [lower, upper] cut into divisions(a)
  ! equal cells along each axis a (mesh_of_lattice)
  !===================================================================!

  function mesh_of_box(lower, upper, divisions) result(cells)

    real(dp), intent(in) :: lower(:), upper(:)
    integer , intent(in) :: divisions(:)
    type(mesh)           :: cells

    cells = mesh_of_lattice(lower, upper, divisions)

  end function mesh_of_box

  !===================================================================!
  ! Returns the mesh of the corners of a mesh, its cells the elements
  ! of their corners
  !===================================================================!

  function corners_of(cells) result(points)

    type(mesh), intent(in) :: cells
    type(mesh)             :: points

    points = mesh_of_corners(cells)

  end function corners_of

  !===================================================================!
  ! Returns the nodes of the lattice values of a degree on the cells of
  ! a mesh as its points (mesh_of_nodes)
  !===================================================================!

  function nodes_of(cells, degree) result(points)

    type(mesh), intent(in) :: cells
    integer   , intent(in) :: degree
    type(mesh)             :: points

    points = mesh_of_nodes(cells, degree)

  end function nodes_of

  !===================================================================!
  ! Returns the points of an interval with the nodes of the lattice
  ! values of a degree on the segments between them, which the
  ! discrete image forms (mesh_of_nodes)
  !===================================================================!

  function nodes_of_points(line, degree) result(with_nodes)

    type(points), intent(in) :: line
    integer     , intent(in) :: degree
    type(points)             :: with_nodes

    character(len=250) :: message

    if (degree < 1) then
       write(message,'(a,i0)') 'operation_manifold: the lattice values are of degree one at least; degree = ', degree
       error stop trim(message)
    end if
    with_nodes        = line
    with_nodes % degree = degree

  end function nodes_of_points

  !===================================================================!
  ! Returns the control points of a patch as the points of a region
  ! (mesh_of_patch)
  !===================================================================!

  function control_points_of(patch) result(points)

    type(spline_patch), intent(in) :: patch
    type(mesh)                     :: points

    points = mesh_of_patch(patch)

  end function control_points_of

  !===================================================================!
  ! Returns the control points of patches joined along the faces they
  ! share as the points of a region (mesh_of_patches): joined C^0, or
  ! C^s where the smoothness s is given, the points the coefficients
  ! of the smooth join (smooth_points, operation_spline)
  !===================================================================!

  function control_points_of_patches(patches, smoothness) result(points)

    type(spline_patch), intent(in)           :: patches(:)
    integer           , intent(in), optional :: smoothness
    type(mesh)                               :: points

    points = mesh_of_patches(patches, smoothness)

  end function control_points_of_patches

  !===================================================================!
  ! Creates a design parameter, named as a coordinate is, other than t,
  ! x, y, z, by one to 32 characters
  !===================================================================!

  function create_parameter(name, value) result(this)

    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: value
    type(parameter)              :: this

    select case (trim(name))
    case ('t', 'x', 'y', 'z')
       error stop 'operation_manifold: the design coordinate is named other than t, x, y, z; the name given is ' &
            & // trim(name)
    end select
    if (len_trim(name) < 1 .or. len_trim(name) > MAX_NAME) then
       error stop 'operation_manifold: the design coordinate is named by one to 32 characters'
    end if
    this % name  = name
    this % value = value

  end function create_parameter

  !===================================================================!
  ! Creates a manifold of the coordinates given: a time interval, a
  ! region of space, a design parameter, any of them, or none for a
  ! point
  !===================================================================!

  function create_manifold(time, space, design) result(this)

    type(interval) , intent(in), optional :: time
    type(region)   , intent(in), optional :: space
    type(parameter), intent(in), optional :: design
    type(continuous_manifold)             :: this

    this % identity = next_token()
    if (present(time)) then
       this % with_time = .true.
       this % span      = time
    end if
    if (present(space)) then
       this % with_space = .true.
       this % geometry   = space
    end if
    if (present(design)) then
       this % with_design = .true.
       this % design_parameter = [design]
    end if
    allocate(this % unknown_name(0), this % unknown_token(0), this % pulled_back(0), this % of_time_alone(0))
    allocate(this % across_axis(0), this % across_value(0))

  end function create_manifold

  !===================================================================!
  ! Creates the same with several design coordinates, each named once
  !===================================================================!

  function create_manifold_of_designs(time, space, design) result(this)

    type(interval) , intent(in), optional :: time
    type(region)   , intent(in), optional :: space
    type(parameter), intent(in)           :: design(:)
    type(continuous_manifold)             :: this

    integer :: i, j

    this = create_manifold(time, space)
    if (size(design) < 1) then
       error stop 'operation_manifold: a manifold of designs names one design coordinate at least'
    end if
    do i = 2, size(design)
       do j = 1, i - 1
          if (trim(design(i) % name) == trim(design(j) % name)) then
             error stop 'operation_manifold: a design coordinate is named once; the name repeated is ' &
                  & // trim(design(i) % name)
          end if
       end do
    end do
    this % with_design = .true.
    this % design_parameter = design

  end function create_manifold_of_designs

  !===================================================================!
  ! Returns whether the manifold is a point: of neither time nor space
  !===================================================================!

  pure logical function is_point(this)
    class(continuous_manifold), intent(in) :: this
    is_point = .not. (this % with_time .or. this % with_space)
  end function is_point

  !===================================================================!
  ! Returns whether the manifold is a face at an instant
  !===================================================================!

  pure logical function is_time_face(this)
    class(continuous_manifold), intent(in) :: this
    is_time_face = this % part == TIME_FACE
  end function is_time_face

  !===================================================================!
  ! Returns whether the manifold is a face of space
  !===================================================================!

  pure logical function is_space_face(this)
    class(continuous_manifold), intent(in) :: this
    is_space_face = this % part == SPACE_FACE
  end function is_space_face

  !===================================================================!
  ! Returns whether the manifold is the time factor of its parent
  !===================================================================!

  pure logical function is_time_factor(this)
    class(continuous_manifold), intent(in) :: this
    is_time_factor = this % part == TIME_FACTOR
  end function is_time_factor

  !===================================================================!
  ! Returns whether the manifold is the space factor of its parent
  !===================================================================!

  pure logical function is_space_factor(this)
    class(continuous_manifold), intent(in) :: this
    is_space_factor = this % part == SPACE_FACTOR
  end function is_space_factor

  !===================================================================!
  ! Returns whether the manifold is the design factor of its parent
  !===================================================================!

  pure logical function is_design_factor(this)
    class(continuous_manifold), intent(in) :: this
    is_design_factor = this % part == DESIGN_FACTOR
  end function is_design_factor

  !===================================================================!
  ! Returns the number of coordinates: the time first when present,
  ! then the space axes, one for an interval and three for a region
  ! read from a file. Their number is known once the space is
  ! discretized; before that a name is enough to number them.
  !===================================================================!

  pure integer function manifold_num_coordinates(this)
    class(continuous_manifold), intent(in) :: this
    manifold_num_coordinates = merge(1, 0, this % with_time)
    if (this % with_space) manifold_num_coordinates = manifold_num_coordinates &
         & + merge(1, 3, allocated(this % geometry % extent))
  end function manifold_num_coordinates

  !===================================================================!
  ! Returns an unknown function of the manifold, numbered after those
  ! already declared, one field per component, a function of the
  ! coordinates given as its arguments: a function of every coordinate
  ! of the manifold when none are given, of those alone otherwise, so
  ! that its derivative along any other coordinate is zero. An argument
  ! may be a coordinate of the manifold or of its parent, since the
  ! equations on a part are written in the parent's coordinates. Each
  ! declaration is a token of its own, which the unknown, every copy of
  ! it and every pullback of it share.
  ! Invalid input: a name already declared, an argument that is not a
  ! coordinate function, one of another manifold, or one repeated.
  !===================================================================!

  function manifold_unknown(this, name, arguments, components) result(u)

    class(continuous_manifold), intent(inout)        :: this
    character(len=*)          , intent(in)           :: name
    type(continuous_field)    , intent(in), optional :: arguments(:)
    integer                   , intent(in), optional :: components
    type(continuous_field)                           :: u

    integer                       :: k, n
    character(len=MAX_NAME)       :: padded
    character(len=8), allocatable :: names(:)
    character(len=250)            :: message

    n = 1
    if (present(components)) n = components
    do k = 1, size(this % unknown_name)
       if (trim(this % unknown_name(k)) == trim(name)) then
          error stop 'operation_manifold: an unknown named ' // trim(name) // ' is already declared'
       end if
    end do

    if (present(arguments)) then
       allocate(names(size(arguments)))
       do k = 1, size(arguments)
          if ((arguments(k) % coordinate < 1 .and. .not. arguments(k) % design_coordinate) &
               & .or. allocated(arguments(k) % direction)) then
             write(message,'(a,i0,a,a,a)') 'operation_manifold: argument ', k, ' of the unknown ', trim(name), &
                  & ' is not a coordinate function'
             error stop trim(message)
          end if
          if (.not. (arguments(k) % on % matches(this % identity) .or. arguments(k) % on % matches(this % parent))) then
             write(message,'(a,i0,a,a,a)') 'operation_manifold: argument ', k, ' of the unknown ', trim(name), &
                  & ' is a coordinate of neither the manifold nor its parent'
             error stop trim(message)
          end if
          if (any(names(1:k - 1) == arguments(k) % name)) then
             write(message,'(a,i0,a,a,a)') 'operation_manifold: argument ', k, ' of the unknown ', trim(name), &
                  & ' repeats a coordinate'
             error stop trim(message)
          end if
          ! a function of a parameter of the chart is a function of the
          ! coordinates of space, which a face alone does not have
          if (arguments(k) % chart_coordinate .and. this % with_space) then
             write(message,'(a,i0,a,a,a)') 'operation_manifold: argument ', k, ' of the unknown ', trim(name), &
                  & ' is a parameter of the chart; an unknown of the region is a function of t, x, y and z'
             error stop trim(message)
          end if
          ! a component of a face's normal is data of the geometry
          if (arguments(k) % normal_component) then
             write(message,'(a,i0,a,a,a)') 'operation_manifold: argument ', k, ' of the unknown ', trim(name), &
                  & ' is a component of the normal of a face; an unknown is a function of coordinates'
             error stop trim(message)
          end if
          names(k) = arguments(k) % name
       end do
    else
       names = this % default_arguments()
    end if

    u = unknown_field(this, name, this % num_unknowns + 1, n, names)
    u % declaration = next_token()
    padded = name
    this % unknown_name  = [this % unknown_name, (padded, k = 1, n)]
    this % unknown_token = [this % unknown_token, (u % declaration, k = 1, n)]
    this % pulled_back   = [this % pulled_back, (.false., k = 1, n)]
    this % across_axis   = [this % across_axis, (0, k = 1, n)]
    this % across_value  = [this % across_value, (0.0_dp, k = 1, n)]
    this % of_time_alone = [this % of_time_alone, (this % with_space .and. .not. any(names == 'x' .or. names == 'y' &
         & .or. names == 'z'), k = 1, n)]
    this % num_unknowns  = this % num_unknowns + n

  end function manifold_unknown

  !===================================================================!
  ! Returns the pullback of an unknown of another manifold of the same
  ! time: an unknown of this manifold of the same name, components and
  ! arguments, which shares the unknown's declaration, so that a join
  ! of the images of the two manifolds reads the two as one unknown.
  ! Its law is the other manifold's: a law of this manifold adds its
  ! share to it, paired with a multiplier in the pullback's rows. Of an
  ! unknown of time alone, or of time and the design, it is the unknown
  ! at every point of this manifold.
  !
  !      q on T,  B = T x D:      (pi* q)(t, x) = q(t)
  !
  ! Of a field of space, the pullback is across a face of this manifold
  ! where the other manifold meets it, the two parts of a partition of
  ! a region: the unknown of this manifold whose trace on the face is
  ! the other's, the continuity of the field across the face. Its law
  ! is this manifold's law of the field, which a join adds at the face
  ! to the other manifold's, the balance of the field's flux across it;
  ! the face's points are the other manifold's points there.
  !
  !      u on A,  F a face of B on A:   (pi* u)|F = u|F
  !
  ! Invalid input: a field that is not an unknown, an unknown of this
  ! manifold, or one of a coordinate this manifold does not have; one
  ! of a coordinate of space without a face, or one of time alone with
  ! one; a face of time, of another manifold, or where two faces meet;
  ! or a name this manifold declares.
  !===================================================================!

  !===================================================================!
  ! Returns the names of the arguments of an unknown declared without
  ! them: t, x, y and z where the manifold has them, and the design
  ! coordinates
  !===================================================================!

  function default_arguments(this) result(names)

    class(continuous_manifold), intent(in) :: this
    character(len=8), allocatable          :: names(:)

    integer :: k

    allocate(names(0))
    if (this % with_time)   names = [character(len=8) :: names, 't']
    if (this % with_space)  names = [character(len=8) :: names, 'x', 'y', 'z']
    if (this % with_design) then
       do k = 1, size(this % design_parameter)
          names = [character(len=8) :: names, this % design_parameter(k) % name(1:8)]
       end do
    end if

  end function default_arguments

  function manifold_pullback(this, q, across) result(u)

    class(continuous_manifold), intent(inout)        :: this
    type(continuous_field)    , intent(in)           :: q
    type(continuous_manifold) , intent(in), optional :: across
    type(continuous_field)                           :: u

    type(continuous_field), allocatable :: arguments(:)
    character(len=8)      , allocatable :: defaults(:)
    logical :: of_space
    integer :: k, n

    if (.not. q % declaration % declared() .or. .not. allocated(q % index)) then
       error stop 'operation_manifold: a pullback is of an unknown'
    end if
    if (any(q % index < 1)) error stop 'operation_manifold: a pullback is of an unknown'
    if (q % on % matches(this % identity)) then
       error stop 'operation_manifold: a pullback is of an unknown of another manifold'
    end if
    of_space = .false.
    do k = 1, size(q % argument)
       if (any(q % argument(k) == ['x', 'y', 'z'])) of_space = .true.
    end do
    if (of_space .neqv. present(across)) then
       error stop 'operation_manifold: a pullback of a field of space is across a face of this manifold, and &
            &one of an unknown of time alone across none'
    end if
    if (present(across)) then
       if (across % part /= SPACE_FACE .or. .not. across % parent % matches(this % identity)) then
          error stop 'operation_manifold: a pullback is across a face of space of this manifold'
       end if
       if (allocated(across % meets_axis)) then
          if (size(across % meets_axis) > 0) then
             error stop 'operation_manifold: a pullback is across a face, not where two faces meet'
          end if
       end if
    end if
    ! a field of the default arguments, those of this manifold
    n = size(q % index)
    defaults = this % default_arguments()
    if (size(defaults) == size(q % argument)) then
       if (all(defaults == q % argument)) then
          u = this % unknown(q % name, components=n)
       end if
    end if
    if (.not. allocated(u % index)) then
       allocate(arguments(size(q % argument)))
       do k = 1, size(q % argument)
          arguments(k) = this % coordinate(trim(q % argument(k)))
       end do
       u = this % unknown(q % name, arguments, components=n)
    end if
    u % declaration = q % declaration
    this % unknown_token(this % num_unknowns - n + 1:this % num_unknowns) = q % declaration
    this % pulled_back(this % num_unknowns - n + 1:this % num_unknowns)   = .true.
    if (present(across)) then
       this % across_axis(this % num_unknowns - n + 1:this % num_unknowns)  = across % face_axis
       this % across_value(this % num_unknowns - n + 1:this % num_unknowns) = across % face_value
    end if

  end function manifold_pullback

  !===================================================================!
  ! Returns the descent of a field from a manifold this one is the base
  ! of, the mirror of the pullback: a field of the other manifold that
  ! reads no coordinate beyond time, nor any unknown but those pulled
  ! back from this one, is the pullback of a field of this manifold,
  ! and the descent is that field. Each unknown it reads is this
  ! manifold's of the same declaration, component for component.
  !
  !      q on T,  B = T x D:      descent(pi* q) = q,
  !                               descent(c + C(q) r) = c + C(q) r
  !
  ! A coarse tier's prolongation, formed on the fine tier's material
  ! manifold, descends to the manifold of time the march states the
  ! fine tier on. A field of this manifold descends to itself. Invalid
  ! input: a field of another manifold than from; one that reads a
  ! coordinate of space or a derivative along one; one that reads an
  ! unknown this manifold does not declare.
  !===================================================================!

  function manifold_descent(this, of, from) result(f)

    class(continuous_manifold), intent(in) :: this
    type(continuous_field)    , intent(in) :: of
    class(continuous_manifold), intent(in) :: from
    type(continuous_field)                 :: f

    if (.not. of % on % matches(from % identity)) then
       error stop 'operation_manifold: a descent is of a field of the manifold over this one'
    end if
    f = this % read_from(of, from)

  end function manifold_descent

  !===================================================================!
  ! Returns the lift of a field of a manifold this one is over, the
  ! mirror of the descent: the same field read on this manifold, each
  ! unknown it reads this manifold's pullback of it, of the same
  ! declaration, component for component. The pullback of an unknown
  ! declares it here; the lift of a field of unknowns already pulled
  ! back reads them, so that a rate a coarse statement names by its
  ! unknowns is a field of the material its placements are on.
  !
  !      q on T,  B = T x D:      lift(q_t - w(q)) = (pi* q)_t - w(pi* q)
  !
  ! Invalid input: a field of another manifold than from; one that
  ! reads a coordinate of space; one that reads an unknown not pulled
  ! back to this manifold.
  !===================================================================!

  function manifold_lift(this, of, from) result(f)

    class(continuous_manifold), intent(in) :: this
    type(continuous_field)    , intent(in) :: of
    class(continuous_manifold), intent(in) :: from
    type(continuous_field)                 :: f

    if (.not. of % on % matches(from % identity)) then
       error stop 'operation_manifold: a lift is of a field of the manifold under this one'
    end if
    f = this % read_from(of, from)

  end function manifold_lift

  !===================================================================!
  ! Returns a field of another manifold of the same time read on this
  ! one, the descent's and the lift's: each unknown it reads numbered
  ! by this manifold's of its declaration, component for component, a
  ! field of this manifold itself. Invalid input: a field that reads a
  ! coordinate of space or a derivative along one; one that reads an
  ! unknown this manifold does not declare.
  !===================================================================!

  function read_from(this, of, from) result(f)

    class(continuous_manifold), intent(in) :: this
    type(continuous_field)    , intent(in) :: of
    class(continuous_manifold), intent(in) :: from
    type(continuous_field)                 :: f

    integer, allocatable :: fields(:)
    integer              :: i, j, k, first_from, first_here

    f = of
    if (of % on % matches(this % identity)) return

    ! each unknown of the other manifold numbered by this one's of its
    ! declaration, at the same component
    allocate(fields(from % num_unknowns), source=0)
    do i = 1, from % num_unknowns
       first_from = findloc([(from % unknown_token(k) % matches(from % unknown_token(i)), k = 1, i)], .true., dim=1)
       do j = 1, this % num_unknowns
          if (.not. this % unknown_token(j) % matches(from % unknown_token(i))) cycle
          first_here = j
          if (first_here + i - first_from <= this % num_unknowns) fields(i) = first_here + i - first_from
          exit
       end do
    end do

    f % on = this % identity
    do k = 1, size(f % component)
       if (f % component(k) % reads_beyond(1)) then
          error stop 'operation_manifold: a field read on another manifold of the same time reads no coordinate &
               &of space'
       end if
       f % component(k) = f % component(k) % renumbered(fields)
    end do
    if (allocated(f % index)) then
       do k = 1, size(f % index)
          if (f % index(k) >= 1) f % index(k) = fields(f % index(k))
       end do
    end if

  end function read_from

  !===================================================================!
  ! Returns the parts of a partition of the region along its coordinate
  ! of space at the cuts given: each the manifold of the region between
  ! two successive cuts, of the time, the design and the unknowns of
  ! this one in its order, so that an equation on this manifold reads
  ! them on each part as it reads them here. The unknowns of the first
  ! part are this manifold's, of the same declarations; those of each
  ! later part are their pullbacks, a field of space across the face at
  ! the cut before it, the field continuous there, and an unknown of
  ! time alone or of the design at every point. The laws of a residual
  ! on this manifold are each part's (residual_partition), and the join
  ! of the parts' images adds their rows at each cut, the flux balanced
  ! there.
  !
  !      B = B_1 u ... u B_P,   B_p = {x : c_(p-1) <= x <= c_p}
  !
  ! Invalid input: a manifold whose region is not an interval or that
  ! is a part of another, a field that is not its coordinate of space,
  ! or cuts that do not ascend strictly inside the interval.
  !===================================================================!

  function manifold_partition(this, along, at) result(parts)

    class(continuous_manifold), intent(in)  :: this
    type(continuous_field)    , intent(in)  :: along
    real(dp)                  , intent(in)  :: at(:)
    type(continuous_manifold) , allocatable :: parts(:)

    type(continuous_field) :: x
    real(dp), allocatable  :: cuts(:)
    integer                :: p, f

    if (.not. this % with_space .or. this % part /= WHOLE) then
       error stop 'operation_manifold: a partition cuts the region of a whole manifold'
    end if
    if (.not. allocated(this % geometry % extent)) then
       error stop 'operation_manifold: a partition cuts the region of an interval'
    end if
    x = this % coordinate('x')
    if (.not. along % on % matches(this % identity) .or. along % coordinate /= x % coordinate) then
       error stop 'operation_manifold: a partition cuts the region along its coordinate of space'
    end if
    cuts = [this % geometry % extent % a, at, this % geometry % extent % b]
    if (any(cuts(2:) <= cuts(:size(cuts) - 1))) then
       error stop 'operation_manifold: the cuts of a partition ascend strictly inside the interval'
    end if
    allocate(parts(size(cuts) - 1))
    do p = 1, size(parts)
       parts(p) = this
       parts(p) % identity = next_token()
       parts(p) % cut_from = this % identity
       parts(p) % geometry % extent = interval(cuts(p), cuts(p + 1))
       if (p == 1) cycle
       do f = 1, this % num_unknowns
          parts(p) % pulled_back(f) = .true.
          if (this % of_time_alone(f)) cycle
          parts(p) % across_axis(f)  = x % coordinate
          parts(p) % across_value(f) = cuts(p)
       end do
    end do

  end function manifold_partition

  !===================================================================!
  ! Returns the coordinate function named t, x, y or z, or the design
  ! coordinate by its name. A name the manifold has no coordinate for
  ! stops the program.
  !
  !      name      t     x              y              z
  !      index     1     with_time + 1  with_time + 2  with_time + 3
  !===================================================================!

  function manifold_coordinate(this, name) result(c)

    class(continuous_manifold), intent(in) :: this
    character(len=*)          , intent(in) :: name
    type(continuous_field)                 :: c

    integer :: axis, at, k

    ! a parameter of the region's chart, numbered after the three
    ! coordinates of space
    k = 0
    if (this % with_space .and. allocated(this % geometry % parameters)) then
       k = findloc(this % geometry % parameters, name, dim=1)
    end if
    if (this % with_design) then
       do at = 1, size(this % design_parameter)
          if (trim(name) == trim(this % design_parameter(at) % name)) then
             if (k > 0) then
                error stop 'operation_manifold: a design coordinate and a parameter of the chart are named &
                     &alike; the name is ' // trim(name)
             end if
             c = coordinate_field(this, name, at, of_design=.true.)
             return
          end if
       end do
    end if
    if (k > 0) then
       c = coordinate_field(this, name, merge(1, 0, this % with_time) + 3 + k, of_chart=.true.)
       return
    end if
    axis = 0
    select case (trim(name))
    case ('t')
       if (this % with_time) axis = 1
       at = 1
    case ('x')
       at = 1
    case ('y')
       at = 2
    case ('z')
       at = 3
    case default
       error stop 'operation_manifold: a coordinate is named t, x, y or z; the name given is ' // trim(name)
    end select
    if (trim(name) /= 't' .and. this % with_space) then
       if (allocated(this % geometry % extent) .and. at > 1) then
          error stop 'operation_manifold: the region of an interval has the one coordinate x; the name &
               &given is ' // trim(name)
       end if
       axis = merge(1, 0, this % with_time) + at
    end if
    if (axis == 0) then
       error stop 'operation_manifold: the manifold has no coordinate named ' // trim(name)
    end if
    c = coordinate_field(this, name, axis)

  end function manifold_coordinate

  !===================================================================!
  ! Returns the integral of a field along one coordinate of the
  ! manifold over an interval of it, that coordinate integrated out: a
  ! field on the same manifold that reads the coordinate no more, on
  ! which a stationarity, a partial and a derivative act as on any
  ! field. Each component is integrated by the Gauss-Legendre rule of
  ! the fewest points exact for its degree in the coordinate, n points
  ! for a degree of 2 n - 1 or less, on each piece between the jumps of
  ! its steps (expression % steps): the integral of a polynomial, or of
  ! a polynomial on each piece such as a spline, to the arithmetic. The
  ! unknowns the field reads are functions of the other coordinates.
  !
  !      integral over y in [-h/2, h/2] of rho (w_t - y w_xt)**2 / 2
  !         =  rho h w_t**2 / 2  +  rho h**3 w_xt**2 / 24
  !
  ! Invalid input: a field of another manifold, an argument along that
  ! is not a coordinate of this manifold, or a component that is no
  ! polynomial in it.
  !===================================================================!

  function manifold_integrate(this, f, along, over) result(integrated)

    class(continuous_manifold), intent(in) :: this
    type(continuous_field)    , intent(in) :: f, along
    type(interval)            , intent(in) :: over
    type(continuous_field)                 :: integrated

    type(quadrature_rule) :: rule
    type(token)           :: none
    real(dp), allocatable :: jumps(:), ends(:)
    real(dp)              :: low, high
    integer               :: k, l, p, degree

    ! the field and the coordinate, both of this manifold
    if (.not. f % on % matches(this % identity)) then
       error stop 'operation_manifold: an integral along a coordinate is of a field of the manifold'
    end if
    if (.not. along % is_coordinate() .or. .not. along % on % matches(this % identity)) then
       error stop 'operation_manifold: an integral is along a coordinate of the manifold'
    end if

    ! each component by the rule exact for its degree in the coordinate
    integrated = f
    integrated % declaration = none
    integrated % index       = [(0, k = 1, size(f % component))]
    do k = 1, size(f % component)
       degree = f % component(k) % polynomial_degree(along % coordinate)
       if (degree < 0) then
          error stop 'operation_manifold: an integral along a coordinate is of a polynomial in it'
       end if
       rule = quadrature_rule(CELL_SEGMENT, degree / 2 + 1)

       ! the pieces: the ends of the interval and the jumps within it,
       ! in order
       jumps = f % component(k) % steps(along % coordinate)
       jumps = pack(jumps, jumps > over % a .and. jumps < over % b)
       ends  = [over % a]
       do while (size(jumps) > 0)
          ends  = [ends, minval(jumps)]
          jumps = pack(jumps, jumps > minval(jumps))
       end do
       ends = [ends, over % b]

       ! the rule on each piece
       integrated % component(k) = constant(0.0_dp)
       do p = 1, size(ends) - 1
          low  = ends(p)
          high = ends(p + 1)
          do l = 1, size(rule % weight)
             integrated % component(k) = integrated % component(k) &
                  & + constant((high - low) * rule % weight(l)) &
                  & * f % component(k) % trace(along % coordinate, low + (high - low) * rule % point(1, l))
          end do
       end do
    end do

  end function manifold_integrate

  !===================================================================!
  ! Returns a face: where one coordinate takes a value, a manifold of
  ! the other coordinates that records its parent, the coordinate and
  ! the value. A face of time is at an end of the interval of time; a
  ! face of space is at any value of its interval, an end or a value
  ! within, since a face within the region is a submanifold as valid
  ! as its boundary: a law there, a condition at an interior point,
  ! reads the field at the points of the discretization that lie
  ! there. Each part (a face, the time
  ! factor, the space factor) is a manifold with unknowns of its own.
  ! On a region read from a geometry file a face of space is where the
  ! coordinate takes the value, its points those of the discretization
  ! that lie there. Invalid input: a field that is not a coordinate of
  ! this manifold, a design coordinate, an instant at neither end of
  ! the interval of time, or a value of space outside its interval.
  !
  !      along t, at 0 or T     a manifold of space, at that instant
  !      along x, at a value    a manifold of time, on that face
  !
  ! Of a face of space, along another coordinate of space of the region,
  ! the intersection of the two faces: the corner of a square where its
  ! edges meet, the edge of a cube, a manifold of time on it.
  !
  !      omega % boundary(x, 1) % boundary(y, 1)   the corner (1, 1)
  !===================================================================!

  function manifold_boundary(this, along, value) result(face)

    class(continuous_manifold), intent(in) :: this
    type(continuous_field)    , intent(in) :: along
    real(dp)                  , intent(in) :: value
    type(continuous_manifold)              :: face

    type(interval)     :: span
    logical            :: of_time
    character(len=250) :: message

    ! the intersection of a face of space and another face of the region
    if (this % part == SPACE_FACE .and. .not. along % design_coordinate .and. along % coordinate >= 1) then
       if (along % on % matches(this % parent)) then
          if (along % coordinate == this % face_axis .or. (this % with_time .and. along % coordinate == 1)) then
             error stop 'operation_manifold: a face of space meets another face of space of the region, along &
                  &another coordinate of space'
          end if
          if (allocated(this % meets_axis)) then
             if (any(this % meets_axis == along % coordinate)) then
                error stop 'operation_manifold: a face of space meets another face of space of the region, along &
                     &another coordinate of space'
             end if
          end if
          face = this
          face % identity = next_token()
          if (.not. allocated(face % meets_axis)) allocate(face % meets_axis(0), face % meets_value(0))
          face % meets_axis  = [face % meets_axis, along % coordinate]
          face % meets_value = [face % meets_value, value]
          return
       end if
    end if
    if (along % coordinate < 1 .or. along % design_coordinate .or. along % normal_component .or. &
         & .not. along % on % matches(this % identity)) then
       error stop 'operation_manifold: a face is taken along a time or space coordinate of this manifold'
    end if
    of_time = this % with_time .and. along % coordinate == 1
    if (of_time) then
       span = this % span
    else if (allocated(this % geometry % extent)) then
       span = this % geometry % extent
    else
       span % a = value
       span % b = value
    end if
    ! a face of time at an end of its interval, one of space at any value of its own
    if ((of_time .and. value /= span % a .and. value /= span % b) .or. value < span % a .or. value > span % b) then
       write(message,'(a,es12.5,a,es12.5,a,es12.5)') 'operation_manifold: a face of time is at an end of &
            &its interval, and one of space within its interval; value = ', value, ', interval = [', &
            & span % a, ', ', span % b
       error stop trim(message)
    end if
    face = this % part_of(merge(TIME_FACE, SPACE_FACE, of_time))
    face % with_time  = this % with_time .and. .not. of_time
    if (face % with_time) face % span = this % span
    face % with_space = this % with_space .and. of_time
    face % geometry   = this % geometry
    face % face_axis  = along % coordinate
    face % face_value = value

  end function manifold_boundary

  !===================================================================!
  ! Returns the part of the manifold where each coordinate given takes
  ! its value: the face of one coordinate (boundary), and of several
  ! the intersection of their faces. Invalid input: no coordinate, or
  ! a value missing or in excess.
  !
  !      omega % submanifold([x, y], [1.0_dp, 1.0_dp])   the corner (1, 1)
  !      omega % submanifold([r], [0.0_dp])               the curve r = 0
  !===================================================================!

  function manifold_submanifold(this, along, values) result(part)

    class(continuous_manifold), intent(in) :: this
    type(continuous_field)    , intent(in) :: along(:)
    real(dp)                  , intent(in) :: values(:)
    type(continuous_manifold)              :: part

    integer :: k

    if (size(along) < 1 .or. size(along) /= size(values)) then
       error stop 'operation_manifold: a submanifold takes one coordinate at least, and one value for each'
    end if
    part = this % boundary(along(1), values(1))
    do k = 2, size(along)
       part = part % boundary(along(k), values(k))
    end do

  end function manifold_submanifold

  !===================================================================!
  ! Returns the parameter of the region's chart that the coordinate
  ! axis is, by its number among the chart's, and zero where the axis
  ! is a coordinate of time or space: of a face, its face_axis or one
  ! of its meets_axis
  !===================================================================!

  pure integer function chart_parameter(this, axis) result(k)
    class(continuous_manifold), intent(in) :: this
    integer                   , intent(in) :: axis
    k = 0
    if (.not. allocated(this % geometry % parameters)) return
    k = max(axis - merge(1, 0, this % with_time) - 3, 0)
  end function chart_parameter

  !===================================================================!
  ! Returns whether the manifold is a face of space where a parameter of
  ! the chart takes a value, or an intersection of faces one of which
  ! is
  !===================================================================!

  pure logical function on_chart(this)
    class(continuous_manifold), intent(in) :: this
    integer :: q
    on_chart = .false.
    if (this % part /= SPACE_FACE) return
    on_chart = this % chart_parameter(this % face_axis) > 0
    if (.not. allocated(this % meets_axis)) return
    do q = 1, size(this % meets_axis)
       if (this % chart_parameter(this % meets_axis(q)) > 0) on_chart = .true.
    end do
  end function on_chart

  !===================================================================!
  ! Returns the outward unit normal of a face of space: its components
  ! along x, y and z, each numbered after the parameters of the chart,
  ! data of a natural condition on the face. Each is a field of the
  ! region the face is a part of, as the fields a condition reads are.
  ! A component along a coordinate the region does not have is zero at
  ! every site. Invalid input: a manifold that is no face of space, or
  ! an intersection of faces.
  !
  !      inner = omega % submanifold([r], [0.0_dp])
  !      n     = inner % normal()
  !===================================================================!

  function manifold_normal(this) result(n)

    class(continuous_manifold), intent(in) :: this
    type(continuous_field)                 :: n(3)

    character(len=2), parameter :: names(3) = ['nx', 'ny', 'nz']
    integer :: a

    if (this % part /= SPACE_FACE) then
       error stop 'operation_manifold: the normal is of a face of space'
    end if
    if (allocated(this % meets_axis)) then
       error stop 'operation_manifold: the normal is of a face of space, not of an intersection of faces'
    end if
    do a = 1, 3
       n(a)      = coordinate_field(this, names(a), this % normal_coordinate(a), of_normal=.true.)
       n(a) % on = this % parent
    end do

  end function manifold_normal

  !===================================================================!
  ! Returns the coordinate of the component a of the normal of a face
  ! of space: after time, the three axes of space and the parameters
  ! of the chart. An expression reads the normal where it reads a
  ! coordinate from normal_coordinate(1) on.
  !===================================================================!

  pure integer function normal_coordinate(this, a)

    class(continuous_manifold), intent(in) :: this
    integer                   , intent(in) :: a

    normal_coordinate = merge(1, 0, this % with_time) + 3 + a
    if (allocated(this % geometry % parameters)) then
       normal_coordinate = normal_coordinate + size(this % geometry % parameters)
    end if

  end function normal_coordinate

  !===================================================================!
  ! Returns a part of a manifold: a manifold of its own that records
  ! its parent and which part of it it is, with the design coordinates
  ! of the parent and no unknown yet; the part taken states the
  ! coordinates of time and space it retains
  !===================================================================!

  function part_of(this, part) result(sub)

    class(continuous_manifold), intent(in) :: this
    integer                   , intent(in) :: part
    type(continuous_manifold)              :: sub

    sub % identity    = next_token()
    sub % with_design = this % with_design
    if (allocated(this % design_parameter)) sub % design_parameter = this % design_parameter
    sub % part        = part
    sub % parent      = this % identity
    allocate(sub % unknown_name(0), sub % unknown_token(0), sub % pulled_back(0), sub % of_time_alone(0))
    allocate(sub % across_axis(0), sub % across_value(0))

  end function part_of

  !===================================================================!
  ! Returns the time factor: the interval of the parent, a manifold of
  ! time alone
  !===================================================================!

  function manifold_time(this) result(factor)

    class(continuous_manifold), intent(in) :: this
    type(continuous_manifold)              :: factor

    if (.not. this % with_time) then
       error stop 'operation_manifold: the time factor requires a manifold with a time coordinate'
    end if
    factor = this % part_of(TIME_FACTOR)
    factor % with_time = .true.
    factor % span      = this % span

  end function manifold_time

  !===================================================================!
  ! Returns the space factor: the region of the parent, a manifold of
  ! space alone
  !===================================================================!

  function manifold_space(this) result(factor)

    class(continuous_manifold), intent(in) :: this
    type(continuous_manifold)              :: factor

    if (.not. this % with_space) then
       error stop 'operation_manifold: the space factor requires a manifold with a region'
    end if
    factor = this % part_of(SPACE_FACTOR)
    factor % with_space = .true.
    factor % geometry   = this % geometry

  end function manifold_space

  !===================================================================!
  ! Returns a direction in the design: a vector over the design
  ! coordinates, as a field of the manifold, so that the derivative of
  ! a discrete field along it (the expansion having been stated along
  ! it) is read as along a coordinate: derivative([w]). A vector of
  ! another length than the design coordinates, or zero, is invalid
  ! input.
  !===================================================================!

  function manifold_direction(this, along) result(w)

    class(continuous_manifold), intent(in) :: this
    real(dp)                  , intent(in) :: along(:)
    type(continuous_field)                 :: w

    if (.not. this % with_design) then
       error stop 'operation_manifold: a direction in the design requires a manifold with a design coordinate'
    end if
    if (size(along) /= size(this % design_parameter)) then
       error stop 'operation_manifold: a direction in the design has one entry per design coordinate'
    end if
    if (all(along == 0.0_dp)) then
       error stop 'operation_manifold: a direction in the design is a nonzero vector'
    end if
    w = coordinate_field(this, 'direction', 0, of_design=.true.)
    w % direction = along

  end function manifold_direction

  !===================================================================!
  ! Returns the design factor: the point {nu} of the design space, a
  ! manifold of the design coordinate alone, on which the condition
  ! fixing the design is stated and paired with its multiplier, the
  ! sensitivity of the objective to the design.
  !===================================================================!

  function manifold_design(this) result(factor)

    class(continuous_manifold), intent(in) :: this
    type(continuous_manifold)              :: factor

    if (.not. this % with_design) then
       error stop 'operation_manifold: the design factor requires a manifold with a design coordinate'
    end if
    factor = this % part_of(DESIGN_FACTOR)

  end function manifold_design

  !===================================================================!
  ! Returns the discrete image: the instants of the interval, equally
  ! spaced or as listed, the cells of the mesh or of the points of an
  ! interval of space, and the expansion of an order along the design,
  ! along each design coordinate in turn when no direction is given.
  ! A coordinate present without its points, or points given for a
  ! coordinate absent, stops the program.
  !===================================================================!

  function manifold_discretize(this, time, space, design) result(image)

    class(continuous_manifold), intent(in)           :: this
    type(points)              , intent(in), optional :: time
    class(*)                  , intent(in), optional :: space
    type(expansion)           , intent(in), optional :: design
    type(discrete_manifold)                          :: image

    integer :: k

    if (this % with_time .neqv. present(time)) then
       error stop 'operation_manifold: the time coordinate is discretized by its points, and only it'
    end if
    if (this % with_space .neqv. present(space)) then
       error stop 'operation_manifold: the region is discretized by a mesh or by points, and only it'
    end if
    if (this % with_design .neqv. present(design)) then
       error stop 'operation_manifold: the design coordinate is discretized by an expansion of an order, &
            &and only it'
    end if
    image % identity = this % identity
    if (present(design)) then
       image % expansion = design
       image % expansion % at   = [(this % design_parameter(k) % value, k = 1, size(this % design_parameter))]
       image % expansion % name = [(this % design_parameter(k) % name, k = 1, size(this % design_parameter))]
       if (allocated(design % along)) then
          if (size(design % along, 1) /= size(this % design_parameter)) then
             error stop 'operation_manifold: a direction of the expansion has one entry per design coordinate'
          end if
       else
          allocate(image % expansion % along(size(this % design_parameter), size(this % design_parameter)), source=0.0_dp)
          do k = 1, size(this % design_parameter)
             image % expansion % along(k, k) = 1.0_dp
          end do
       end if
    end if
    if (present(time)) image % instant = positions_on(time, this % span)
    ! An expansion that moves the instants names the derivative of each,
    ! the ends of the interval fixed
    if (present(design)) then
       if (allocated(design % instants)) then
          if (.not. present(time) .or. present(space)) then
             error stop 'operation_manifold: an expansion moves the instants of a manifold of time alone'
          end if
          if (size(design % instants, 1) /= size(image % instant)) then
             error stop 'operation_manifold: an expansion that moves the instants names the derivative of each'
          end if
          if (any(design % instants(1, :) /= 0.0_dp) .or. any(design % instants(size(image % instant), :) /= 0.0_dp)) &
               & then
             error stop 'operation_manifold: the ends of the interval are fixed; an expansion moves the instants &
                  &between them'
          end if
       end if
    end if
    ! Instants that are functions of the design: their rate in each
    ! design coordinate, the ends of the interval fixed, and the
    ! instants and the design at which they are stated; an expansion
    ! moves them along each of its directions by the rate times it
    if (present(time)) then
       if (allocated(time % design_rate)) then
          if (.not. present(design) .or. present(space)) then
             error stop 'operation_manifold: instants that follow the design are of a manifold of time and design'
          end if
          if (size(time % design_rate, 2) /= size(this % design_parameter)) then
             error stop 'operation_manifold: instants that follow the design name their rate in each design coordinate'
          end if
          if (any(time % design_rate(1, :) /= 0.0_dp) .or. any(time % design_rate(time % n, :) /= 0.0_dp)) then
             error stop 'operation_manifold: the ends of the interval are fixed; the instants between them follow &
                  &the design'
          end if
          if (allocated(design % instants)) then
             error stop 'operation_manifold: instants that follow the design move along the expansion by their rate'
          end if
          ! the instants at the design stated by the same sum that places
          ! them at every other design, so that a march begun at a design
          ! and one moved to it place the same instants
          if (time % design_offset(1) /= image % instant(1) .or. time % design_offset(time % n) /= image % instant(time % n)) then
             error stop 'operation_manifold: the offset of the instants that follow the design keeps the ends of the &
                  &interval'
          end if
          image % instant_design_rate   = time % design_rate
          image % instant_design_offset = time % design_offset
          image % instant = instants_at(image % instant_design_offset, image % instant_design_rate, &
               & image % expansion % values())
          if (design % order > 0) image % expansion % instants = matmul(time % design_rate, image % expansion % along)
       end if
    end if
    if (present(space)) then
       select type (space)
       type is (mesh)
          image % cells = space
       type is (points)
          if (.not. allocated(this % geometry % extent)) then
             error stop 'operation_manifold: points discretize the region of an interval; a region &
                  &read from a geometry file is discretized by a mesh'
          end if
          image % cells = mesh_from_points(positions_on(space, this % geometry % extent))
          if (space % degree > 1) image % cells = mesh_of_nodes(image % cells, space % degree)
          image % spaced = create_points_at(positions_on(space, this % geometry % extent))
          image % spaced % degree = space % degree
       class default
          error stop 'operation_manifold: a region is discretized by a mesh or by points'
       end select
       image % dimension  = image % cells % dimension
       call values_of(image % cells % cell_centre(), image % centre)
       call values_of(image % cells % cell_volume(), image % volume)
    end if
    call image % points_formed()

  end function manifold_discretize

  !===================================================================!
  ! Returns the images of the parts of a partition of this image's
  ! manifold (manifold_partition): the instants and the expansion of
  ! this image, and of the points that discretize its region those on
  ! each part, the cuts among them, of the degree of their nodes, so
  ! that the parts' points are this image's, each cut a point of both
  ! parts it divides.
  ! Invalid input: an image whose region is not discretized by points,
  ! a part not cut from this image's manifold, or a cut at no point.
  !===================================================================!

  function discrete_partition(this, parts) result(images)

    class(discrete_manifold) , intent(in)  :: this
    type(continuous_manifold), intent(in)  :: parts(:)
    type(discrete_manifold)  , allocatable :: images(:)

    type(points)          :: spaced
    real(dp), allocatable :: at(:)
    real(dp)              :: tolerance
    integer               :: p

    if (.not. allocated(this % spaced)) then
       error stop 'operation_manifold: a partition of an image cuts the points that discretize the region of an &
            &interval'
    end if
    tolerance = 4.0_dp * epsilon(1.0_dp) * maxval(abs(this % spaced % position))
    allocate(images(size(parts)))
    do p = 1, size(parts)
       if (.not. parts(p) % cut_from % matches(this % identity)) then
          error stop 'operation_manifold: a part of a partition of an image is cut from the image''s manifold'
       end if
       associate (x => this % spaced % position, e => parts(p) % geometry % extent)
         at = pack(x, x >= e % a - tolerance .and. x <= e % b + tolerance)
         if (size(at) < 2) error stop 'operation_manifold: a partition of an image cuts its region at its points'
         if (abs(at(1) - e % a) > tolerance .or. abs(at(size(at)) - e % b) > tolerance) then
            error stop 'operation_manifold: a partition of an image cuts its region at its points'
         end if
         at(1)        = e % a
         at(size(at)) = e % b
       end associate
       spaced        = create_points_at(at)
       spaced % degree = this % spaced % degree
       if (parts(p) % with_time .and. parts(p) % with_design) then
          images(p) = parts(p) % discretize(time=create_points_at(this % instant), space=spaced, &
               & design=this % expansion)
       else if (parts(p) % with_time) then
          images(p) = parts(p) % discretize(time=create_points_at(this % instant), space=spaced)
       else if (parts(p) % with_design) then
          images(p) = parts(p) % discretize(space=spaced, design=this % expansion)
       else
          images(p) = parts(p) % discretize(space=spaced)
       end if
    end do

  end function discrete_partition

  !===================================================================!
  ! Returns the positions of points on an interval: those listed, which
  ! run from one end to the other, or n equally spaced from end to end
  !===================================================================!

  function positions_on(given, span) result(position)

    type(points)  , intent(in) :: given
    type(interval), intent(in) :: span
    real(dp), allocatable      :: position(:)

    integer :: k

    if (allocated(given % position)) then
       if (abs(given % position(1) - span % a) > 1.0e-12_dp * max(1.0_dp, abs(span % a)) .or. &
            & abs(given % position(given % n) - span % b) > 1.0e-12_dp * max(1.0_dp, abs(span % b))) then
          error stop 'operation_manifold: the points listed run from one end of the interval to the other'
       end if
       position = given % position
    else
       position = [(span % a + (span % b - span % a) * real(k - 1, dp) / real(given % n - 1, dp), k = 1, given % n)]
    end if

  end function positions_on

  !===================================================================!
  ! Returns the number of instants, one without a time coordinate
  !===================================================================!

  pure integer function num_instants(this)
    class(discrete_manifold), intent(in) :: this
    num_instants = 1
    if (allocated(this % instant)) num_instants = size(this % instant)
  end function num_instants

  !===================================================================!
  ! Returns the number of cells, one without a region
  !===================================================================!

  pure integer function num_cells(this)
    class(discrete_manifold), intent(in) :: this
    num_cells = 1
    if (allocated(this % volume)) num_cells = size(this % volume)
  end function num_cells

  !===================================================================!
  ! Returns the number of points: the instants times the cells
  !===================================================================!

  pure integer function discrete_num_points(this)
    class(discrete_manifold), intent(in) :: this
    discrete_num_points = this % num_instants() * this % num_cells()
  end function discrete_num_points

  !===================================================================!
  ! Returns the number of coordinates: the time, when there are
  ! instants, and the dimension of the mesh
  !===================================================================!

  pure integer function discrete_num_coordinates(this)
    class(discrete_manifold), intent(in) :: this
    discrete_num_coordinates = merge(1, 0, allocated(this % instant)) + this % dimension
  end function discrete_num_coordinates

  !===================================================================!
  ! Returns the discretization of the design factor: the one point of
  ! measure one, on which a functional of the solution takes its value
  ! and its derivatives along the design to the order of the
  ! expansion.
  !===================================================================!

  function discrete_design_factor(this) result(factor)
    class(discrete_manifold), intent(in)  :: this
    class(discrete_support) , allocatable :: factor
    type(discrete_manifold)               :: point
    point % identity  = next_token()
    point % expansion = this % expansion
    call point % points_formed()
    allocate(factor, source=point)
  end function discrete_design_factor

  !===================================================================!
  ! Returns the measure of a point within the face at an instant: the
  ! cell's volume for a point at that instant, one without a region,
  ! zero for a point at another instant
  !===================================================================!

  pure real(dp) function discrete_measure_on_face(this, p, time)
    class(discrete_manifold), intent(in) :: this
    integer                 , intent(in) :: p
    real(dp)                , intent(in) :: time
    integer                              :: k, c
    discrete_measure_on_face = 0.0_dp
    if (.not. allocated(this % instant)) return
    k = this % instant_of(p)
    c = this % cell_of(p)
    if (abs(this % instant(k) - time) > 1.0e-12_dp * max(1.0_dp, abs(time))) return
    discrete_measure_on_face = 1.0_dp
    if (allocated(this % volume)) discrete_measure_on_face = this % volume(c)
  end function discrete_measure_on_face

  !===================================================================!
  ! Returns the point of instant k and cell c, the vertex of the pair
  !===================================================================!

  pure integer function point_of(this, k, c)
    class(discrete_manifold), intent(in) :: this
    integer                 , intent(in) :: k, c
    point_of = this % graph % vertex_of(k, c)
  end function point_of

  !===================================================================!
  ! Returns the instant of point p, its member of the instants
  !===================================================================!

  pure integer function instant_of(this, p)
    class(discrete_manifold), intent(in) :: this
    integer                 , intent(in) :: p
    instant_of = this % graph % member(FIRST_FACTOR, p)
  end function instant_of

  !===================================================================!
  ! Returns the ends of the cells along the one dimension of space,
  ! ascending, one more than the cells: each cell's centre less half
  ! its volume, and the last cell's centre and half its volume; none
  ! on a manifold without cells of one dimension
  !===================================================================!

  pure function discrete_cell_ends(this) result(ends)

    class(discrete_manifold), intent(in) :: this
    real(dp), allocatable                :: ends(:)

    integer :: n

    if (this % dimension /= 1 .or. .not. allocated(this % volume)) then
       allocate(ends(0))
       return
    end if
    n    = size(this % volume)
    ends = [this % centre(1:n) - this % volume / 2.0_dp, this % centre(n) + this % volume(n) / 2.0_dp]

  end function discrete_cell_ends

  !===================================================================!
  ! Returns the cell of point p, its member of the cells
  !===================================================================!

  pure integer function cell_of(this, p)
    class(discrete_manifold), intent(in) :: this
    integer                 , intent(in) :: p
    cell_of = this % graph % member(SECOND_FACTOR, p)
  end function cell_of

  !===================================================================!
  ! Sets the instants, and forms the points again on them
  !===================================================================!

  subroutine set_instants(this, instant)
    class(discrete_manifold), intent(inout) :: this
    real(dp)                , intent(in)    :: instant(:)
    this % instant = instant
    call this % points_formed()
  end subroutine set_instants

  !===================================================================!
  ! Places the instants at the design the expansion states, where they
  ! are functions of it (instants_at); otherwise leaves them
  !===================================================================!

  subroutine instants_at_design(this)

    class(discrete_manifold), intent(inout) :: this

    if (.not. allocated(this % instant_design_rate)) return
    call this % set_instants(instants_at(this % instant_design_offset, this % instant_design_rate, &
         & this % expansion % values()))

  end subroutine instants_at_design

  !===================================================================!
  ! Returns the instants at the design s from their offset and rate,
  ! the ends fixed and every step positive, else the program stops
  ! naming the step
  !
  !      t_k = offset_k + sum over i of rate(k, i) s_i
  !===================================================================!

  function instants_at(offset, rate, s) result(t)

    real(dp), intent(in)  :: offset(:), rate(:,:), s(:)
    real(dp), allocatable :: t(:)

    integer            :: k
    character(len=300) :: message

    t = offset + matmul(rate, s)
    do k = 2, size(t)
       if (t(k) > t(k - 1)) cycle
       write(message, '(a, i0, a, es24.16, a, es24.16, a, *(es24.16))') 'operation_manifold: at the design the &
            &instants follow, step ', k, ' is not positive: from ', t(k - 1), ' to ', t(k), '; the design ', s
       error stop trim(message)
    end do

  end function instants_at

  !===================================================================!
  ! Forms the points, the product of the instants, a chain, and the
  ! cells, one without a region
  !===================================================================!

  subroutine points_formed(this)
    class(discrete_manifold), intent(inout) :: this
    type(stored_directed_graph)             :: instants
    integer                                 :: k, nk
    nk       = this % num_instants()
    instants = stored_directed_graph(nk, tails=[(k, k = 1, nk - 1)], heads=[(k, k = 2, nk)])
    if (allocated(this % volume)) then
       this % graph = product_graph(instants, this % cells)
    else
       this % graph = product_graph(instants, stored_directed_graph(1, tails=[integer ::], heads=[integer ::]))
    end if
  end subroutine points_formed

  !===================================================================!
  ! Returns the step ending at instant k; the first instant has none
  !===================================================================!

  pure real(dp) function step(this, k)
    class(discrete_manifold), intent(in) :: this
    integer                 , intent(in) :: k
    step = 0.0_dp
    if (k > 1) step = this % instant(k) - this % instant(k - 1)
  end function step

  !===================================================================!
  ! Returns the position of a point: its instant, then its cell's
  ! centre
  !===================================================================!

  pure function discrete_position(this, p) result(x)

    class(discrete_manifold), intent(in) :: this
    integer                 , intent(in) :: p
    real(dp), allocatable                :: x(:)

    integer :: k, c, d

    k = this % instant_of(p)
    c = this % cell_of(p)
    d = this % dimension
    allocate(x(this % num_coordinates()))
    if (allocated(this % instant)) x(1) = this % instant(k)
    if (allocated(this % volume)) then
       x(this % num_coordinates() - d + 1:) = this % centre(d * (c - 1) + 1:d * c)
    end if

  end function discrete_position

  !===================================================================!
  ! Returns the measure at a point: the trapezoidal share of the
  ! interval at the instant times the cell's volume; one at a point
  ! manifold.
  !
  !      instants     t_1         t_2              t_3     ...     t_n
  !                    |-----------|----------------|-- ... --|-----|
  !      share        h_2/2    (h_2 + h_3)/2                       h_n/2
  !===================================================================!

  pure real(dp) function discrete_measure(this, p)

    class(discrete_manifold), intent(in) :: this
    integer                 , intent(in) :: p

    integer :: k, c, n

    k = this % instant_of(p)
    c = this % cell_of(p)
    discrete_measure = 1.0_dp
    if (allocated(this % instant)) then
       n = size(this % instant)
       if (k == 1) then
          discrete_measure = 0.5_dp * this % step(2)
       else if (k == n) then
          discrete_measure = 0.5_dp * this % step(n)
       else
          discrete_measure = 0.5_dp * (this % step(k) + this % step(k + 1))
       end if
    end if
    if (allocated(this % volume)) discrete_measure = discrete_measure * this % volume(c)

  end function discrete_measure

  !===================================================================!
  ! Returns whether the unknown f of a manifold is a pullback of a field
  ! of space, across a face
  !===================================================================!

  pure logical function across_face(this, f)

    class(continuous_manifold), intent(in) :: this
    integer                   , intent(in) :: f

    across_face = .false.
    if (allocated(this % across_axis)) across_face = this % across_axis(f) > 0

  end function across_face

  !===================================================================!
  ! Returns the derivative of every step along the expansion d: the
  ! difference of the derivatives of the instants it joins, zero at
  ! the first instant, which no step ends at
  !
  !      motion(k) = t_k' - t_(k-1)',   motion(1) = 0
  !===================================================================!

  pure function step_seeds(this, d) result(motion)

    class(discrete_manifold), intent(in) :: this
    integer                 , intent(in) :: d
    real(dp), allocatable                :: motion(:)

    real(dp), allocatable :: v(:)
    integer               :: k

    v = this % expansion % instant_seed(d, this % num_instants())
    allocate(motion(size(v)), source=0.0_dp)
    do k = 2, size(v)
       motion(k) = v(k) - v(k - 1)
    end do

  end function step_seeds

end module operation_manifold
