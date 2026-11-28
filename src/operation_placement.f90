!=====================================================================!
! THE PLACEMENT of a measured manifold: a family of maps x(X; xi) of
! the material manifold into space, a field whose value at the point
! X is a place, x = (x_1, ..., x_n) in two or three dimensions, the
! field of position among the material fields, with the measure of
! the manifold, dmu = rho dV, and the coordinates xi of its tier. A
! tier is the placement before it with one coordinate more, the same
! field extended:
!
!      x = c                       the centre c          (create)
!      x = c + C(q) X              the attitude q        (rotate)
!      x = c + C(q) (X + u(X))     the displacement u    (deform)
!
! so that the tiers are nested sets of maps. The attitude is an angle
! in two dimensions, or in any dimension the matrix of the axes C with
! the coordinates it reads, the parameters of Euler of a mechanism's
! rigid body among them. The calculus of a tier is the field's own:
! the prolongation of a change of a coordinate is the partial of the
! placement in it, P = dx/dxi (partial), and the velocity its
! derivative along time (derivative). The measure induces an inner
! product of velocity fields, and its pullback through P is the metric
! of the tier,
!
!      M_ij = int P_i . P_j dmu                                (metric)
!      p_i  = int P_i . v dmu,   M (R v) = p           (inner_products)
!
! with R v the orthogonal projection of a velocity v onto the tier in
! that metric, R P = I: a velocity of the tier projects to itself, and
! one outside it loses the part orthogonal to the tier. The metric the
! placement induces on the material manifold is its strain, Green's,
!
!      E_ij = (dx/dX_i . dx/dX_j - delta_ij) / 2        (green_strain)
!
! free of the attitude. The body occupies a box of the material
! coordinates, the interval region(k) of each scaled by the field
! scale(k) of the coordinates before it, X_k in scale(k) region(k):
! a section of a thickness and a chord that vary along the span, a
! design. Every integral over the box is exact (integrate), for a
! density and a placement that are polynomials or splines, along all
! the material coordinates or along the ones a hypothesis does not
! resolve: the section of a beam, the thickness of a plate.
!
! A placement names no physics. Where the measure is mass, the metric
! is the mass matrix, its half the kinetic energy, and p the
! generalized momentum: the body of physics/ extends the placement.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_placement

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold, interval
  use operation_field     , only : continuous_field, operator(+), operator(-), operator(*), operator(/), sin, cos
  use operation_expression, only : expression, expression_vertex, jet_form, FIRST_COORDINATE, VERTEX_LEAF, &
       &                          ARGUMENT_STATE, ARGUMENT_DESIGN, ARGUMENT_MULTIPLIER

  implicit none

  private

  public :: placement

  !-------------------------------------------------------------------!
  ! Type that models a placement of a measured manifold: the field of
  ! position, with the manifold, its box, its measure, the frame of
  ! the tier and its coordinates
  !
  !      rest  = placement(material, [span, section], centre, axes)
  !      rigid = rest % rotate(by=q)
  !      M     = rigid % metric()
  !-------------------------------------------------------------------!

  type, extends(continuous_field) :: placement
     type(continuous_manifold)           :: material
     type(continuous_field)              :: t, x, y, z
     type(interval)        , allocatable :: region(:)
     type(continuous_field), allocatable :: scale(:)
     type(continuous_field)              :: density
     type(continuous_field), allocatable :: centre(:)
     type(continuous_field), allocatable :: axes(:,:)
     type(continuous_field), allocatable :: deformation(:)
     type(continuous_field), allocatable :: coordinates(:)
     ! the material point the centre places, X_0, the origin where it
     ! is not given: x = c + C (X - X_0 + u)
     real(dp)              , allocatable :: origin(:)
     ! the turns by parameters of Euler, each column one, the attitude
     ! their product, C = C(q_1) C(q_2) ...
     type(continuous_field), allocatable :: turns(:,:)
     ! of a statement of the first order, the field each coordinate's
     ! rate is, and its acceleration, in the order of the coordinates
     type(continuous_field), allocatable :: rates(:), accelerations(:)
   contains
     ! the tiers
     procedure :: rotate_by_angle
     procedure :: rotate_by_axes
     procedure :: rotate_by_attitude
     generic   :: rotate => rotate_by_angle, rotate_by_axes, rotate_by_attitude
     procedure :: deform
     procedure :: rated
     procedure :: attitude

     ! the measure and the metric
     procedure :: integrate
     procedure :: integrate_volume
     procedure :: metric
     procedure :: inner_products
     procedure :: projection
     procedure :: velocity
     procedure :: acceleration

     ! the strain of the displacement, small, and Green's
     procedure :: strain
     procedure :: green_strain

     ! the material coordinates, and the value of a field at one point
     ! of its jet
     procedure :: material_coordinate
     procedure :: sampled

     ! the place of the frame and of the displacement
     procedure, private, non_overridable :: placed
     procedure, private, non_overridable :: places
  end type placement

  interface placement
     module procedure create_placement
  end interface placement


contains

  !===================================================================!
  ! Creates the placement of a frame: x = c, the tier of a point, or
  ! x = c + A X where the axes A are given, a frame that does not turn
  ! (A the identity: the reference shape); its box the regions, each
  ! scaled by its scale where they are given; its measure dmu = rho dV,
  ! the density rho 1 where it is not given; the material point at
  ! the centre places, x = c + A (X - X_0), the origin where it is not
  ! given; its coordinates the unknowns in that the centre reads, the
  ! centre's components that are unknowns where they are not given.
  ! The dimension is the number of regions, two or three. Invalid
  ! input: a dimension other than two or three, or a centre, axes,
  ! scales or a point of another.
  !===================================================================!

  function create_placement(material, region, centre, axes, density, scale, at, in) result(this)

    type(continuous_manifold), intent(in)           :: material
    type(interval)           , intent(in)           :: region(:)
    type(continuous_field)   , intent(in)           :: centre(:)
    type(continuous_field)   , intent(in), optional :: axes(:,:)
    type(continuous_field)   , intent(in), optional :: density
    type(continuous_field)   , intent(in), optional :: scale(:)
    real(dp)                 , intent(in), optional :: at(:)
    type(continuous_field)   , intent(in), optional :: in(:)
    type(placement)                                 :: this

    integer :: k, n

    n = size(region)
    if (n < 2 .or. n > 3) then
       error stop 'operation_placement: a placement is of two or three material coordinates'
    end if
    if (size(centre) /= n) then
       error stop 'operation_placement: the centre has a component for each material coordinate'
    end if

    ! the manifold, its coordinates, its box and its measure
    this % material = material
    this % t        = this % material % coordinate('t')
    this % x        = this % material % coordinate('x')
    this % y        = this % material % coordinate('y')
    if (n == 3) this % z = this % material % coordinate('z')
    this % region   = region
    if (present(scale)) then
       if (size(scale) /= n) then
          error stop 'operation_placement: the box has a scale for each material coordinate'
       end if
       this % scale = scale
    end if
    this % centre   = centre
    this % density  = continuous_field(this % material, [1.0_dp])
    if (present(density)) this % density = density
    allocate(this % origin(n), source=0.0_dp)
    if (present(at)) then
       if (size(at) /= n) error stop 'operation_placement: the point the centre places is of the dimension'
       this % origin = at
    end if

    ! the place: the centre, and the reference point in the axes
    if (present(axes)) then
       if (size(axes, 1) /= n .or. size(axes, 2) /= n) then
          error stop 'operation_placement: the axes are a square of the dimension'
       end if
       this % axes = axes
    end if
    call this % placed()

    ! the coordinates: the unknowns the centre reads, the centre's own
    ! where they are not given
    if (present(in)) then
       this % coordinates = in
    else
       allocate(this % coordinates(0))
       do k = 1, n
          if (centre(k) % is_unknown()) this % coordinates = [this % coordinates, centre(k)]
       end do
    end if

  end function create_placement

  !===================================================================!
  ! Returns the next tier in two dimensions: the frame turned by the
  ! attitude q, the axes C(q), and the place c + C(q) X, with q a
  ! coordinate more. Invalid input: a placement of three dimensions.
  !===================================================================!

  function rotate_by_angle(this, by) result(rigid)

    class(placement)      , intent(in) :: this
    type(continuous_field), intent(in) :: by
    type(placement)                    :: rigid

    if (size(this % region) /= 2) then
       error stop 'operation_placement: an attitude of one angle is of two dimensions; in three, the axes'
    end if
    rigid = this
    if (allocated(rigid % axes)) deallocate(rigid % axes)
    allocate(rigid % axes(2, 2))
    rigid % axes(1, 1) = cos(by)
    rigid % axes(1, 2) = -1.0_dp * sin(by)
    rigid % axes(2, 1) = sin(by)
    rigid % axes(2, 2) = cos(by)
    call rigid % placed()
    rigid % coordinates = [this % coordinates, by]

  end function rotate_by_angle

  !===================================================================!
  ! Returns the next tier in any dimension: the frame turned to the
  ! axes C, each column an axis, and the place c + C X, with the
  ! unknowns in that C reads coordinates more: the parameters of
  ! Euler (eta, eps) of a rigid body of a mechanism, or an angle.
  ! Invalid input: axes of another dimension.
  !===================================================================!

  function rotate_by_axes(this, by, in) result(rigid)

    class(placement)      , intent(in) :: this
    type(continuous_field), intent(in) :: by(:,:)
    type(continuous_field), intent(in) :: in(:)
    type(placement)                    :: rigid

    if (size(by, 1) /= size(this % region) .or. size(by, 2) /= size(this % region)) then
       error stop 'operation_placement: the axes are a square of the dimension'
    end if
    rigid = this
    rigid % axes = by
    call rigid % placed()
    rigid % coordinates = [this % coordinates, in]

  end function rotate_by_axes

  !===================================================================!
  ! Returns the next tier: the reference point displaced by u in the
  ! frame's axes, the place c + C (X + u), with the unknowns u reads
  ! coordinates more. Invalid input: a frame without axes, or a
  ! displacement of another dimension.
  !===================================================================!

  function deform(this, by, in) result(elastic)

    class(placement)      , intent(in) :: this
    type(continuous_field), intent(in) :: by(:)
    type(continuous_field), intent(in) :: in(:)
    type(placement)                    :: elastic

    if (.not. allocated(this % axes)) then
       error stop 'operation_placement: a displacement is of a frame with axes, a rigid tier or the reference shape'
    end if
    if (size(by) /= size(this % region)) then
       error stop 'operation_placement: a displacement has a component for each material coordinate'
    end if
    elastic = this
    elastic % deformation = by
    call elastic % placed()
    elastic % coordinates = [this % coordinates, in]

  end function deform

  !===================================================================!
  ! Returns the frame turned by the parameters of Euler q = (eta, eps)
  ! about the material point about, its own centre's where it is not
  ! given: the turn after the turns before it, the axes C C(q) and
  ! the attitude their product, the centre the place of about before
  ! the turn, and about the point the centre places,
  !
  !      x = c + C (X - X_0)  ->  x = c + C (about - X_0) + C C(q) (X - about)
  !      C(q) = (eta^2 - eps . eps) I + 2 eps eps^T + 2 eta [eps x]
  !
  ! with the unknowns among q coordinates more. C(q) is a homogeneous
  ! form of q, so that C(q_1) C(q_2) = C(q_1 q_2) for any parameters,
  ! and the rotation for parameters of unit length. Invalid input: a
  ! placement of two dimensions, parameters other than four, a frame
  ! whose axes were given or turned by an angle, or a displaced one.
  !===================================================================!

  function rotate_by_attitude(this, by, about) result(rigid)

    class(placement)      , intent(in)           :: this
    type(continuous_field), intent(in)           :: by(:)
    real(dp)              , intent(in), optional :: about(:)
    type(placement)                              :: rigid

    type(continuous_field), allocatable :: turned(:,:), place(:)
    integer                             :: i, j, k, n

    n = size(this % region)
    if (n /= 3 .or. size(by) /= 4) then
       error stop 'operation_placement: a turn by parameters of Euler is of three dimensions and four parameters'
    end if
    if (allocated(this % axes) .and. .not. allocated(this % turns)) then
       error stop 'operation_placement: a turn by parameters of Euler follows none, or turns by parameters'
    end if
    if (allocated(this % deformation)) then
       error stop 'operation_placement: a turn by parameters of Euler is of a frame not displaced'
    end if
    rigid = this

    ! the centre moved to the place of about
    if (present(about)) then
       if (size(about) /= n) error stop 'operation_placement: a turn is about a point of the dimension'
       place = rigid % centre
       if (allocated(rigid % axes)) then
          do i = 1, n
             do j = 1, n
                if (about(j) /= rigid % origin(j)) place(i) = place(i) + (about(j) - rigid % origin(j)) * rigid % axes(i, j)
             end do
          end do
       else
          error stop 'operation_placement: a turn about a point is of a frame with axes'
       end if
       rigid % centre = place
       rigid % origin = about
    end if

    ! the turn after the turns before it
    if (allocated(this % turns)) then
       allocate(turned(4, size(this % turns, 2) + 1))
       do k = 1, size(this % turns, 2)
          do i = 1, 4
             turned(i, k) = this % turns(i, k)
          end do
       end do
       do i = 1, 4
          turned(i, size(turned, 2)) = by(i)
       end do
    else
       allocate(turned(4, 1))
       do i = 1, 4
          turned(i, 1) = by(i)
       end do
    end if
    rigid % turns = turned
    rigid % axes  = axes_of(rigid % attitude())
    call rigid % placed()
    do k = 1, 4
       if (by(k) % is_unknown()) rigid % coordinates = [rigid % coordinates, by(k)]
    end do

  end function rotate_by_attitude

  !===================================================================!
  ! Returns the attitude, the product of the turns, q_1 q_2 ...
  ! Invalid input: a placement not turned by parameters of Euler.
  !===================================================================!

  function attitude(this) result(q)

    class(placement), intent(in)        :: this
    type(continuous_field), allocatable :: q(:)

    integer :: k

    if (.not. allocated(this % turns)) then
       error stop 'operation_placement: an attitude is of a frame turned by parameters of Euler'
    end if
    q = this % turns(:, 1)
    do k = 2, size(this % turns, 2)
       q = product_of(q, this % turns(:, k))
    end do

  end function attitude

  !===================================================================!
  ! Returns the placement of a statement of the first order: the field
  ! each coordinate's rate is, and its acceleration, in the order of
  ! the coordinates, unknowns of the statement or fields of them
  !
  !      rigid % rated(by=velocity, then=acceleration)
  !
  ! Invalid input: rates or accelerations other than one a coordinate.
  !===================================================================!

  function rated(this, by, then) result(first_order)

    class(placement)      , intent(in)           :: this
    type(continuous_field), intent(in)           :: by(:)
    type(continuous_field), intent(in), optional :: then(:)
    type(placement)                              :: first_order

    if (size(by) /= size(this % coordinates)) then
       error stop 'operation_placement: a rate for each coordinate'
    end if
    first_order = this
    first_order % rates = by
    if (present(then)) then
       if (size(then) /= size(this % coordinates)) then
          error stop 'operation_placement: an acceleration for each coordinate'
       end if
       first_order % accelerations = then
    end if

  end function rated

  !===================================================================!
  ! Sets the place of the tier: c, or c + C (X - X_0), or
  ! c + C (X - X_0 + u), with X the material coordinates and X_0 the
  ! point the centre places
  !===================================================================!

  subroutine placed(this)

    class(placement), intent(inout) :: this

    this % continuous_field = continuous_field(this % material, this % places())

  end subroutine placed

  !===================================================================!
  ! Returns the components of the place, each a scalar field: c, or
  ! c + C (X - X_0), or c + C (X - X_0 + u)
  !===================================================================!

  function places(this) result(place)

    class(placement), intent(in)        :: this
    type(continuous_field), allocatable :: place(:)

    type(continuous_field), allocatable :: point(:)
    integer                             :: i, j, n

    n = size(this % region)
    if (.not. allocated(this % axes)) then
       place = this % centre
       return
    end if
    allocate(point(n), place(n))
    do j = 1, n
       point(j) = this % material_coordinate(j)
       if (allocated(this % origin)) then
          if (this % origin(j) /= 0.0_dp) point(j) = point(j) - this % origin(j)
       end if
       if (allocated(this % deformation)) point(j) = point(j) + this % deformation(j)
    end do
    do i = 1, n
       place(i) = this % centre(i)
       do j = 1, n
          place(i) = place(i) + this % axes(i, j) * point(j)
       end do
    end do

  end function places

  !===================================================================!
  ! Returns the material coordinate k, x, y or z
  !===================================================================!

  function material_coordinate(this, k) result(c)

    class(placement), intent(in) :: this
    integer         , intent(in) :: k
    type(continuous_field)       :: c

    select case (k)
    case (1)
       c = this % x
    case (2)
       c = this % y
    case default
       c = this % z
    end select

  end function material_coordinate

  !===================================================================!
  ! Returns the integral of a scalar field against the measure,
  ! int f dmu = int f rho dV, along the material coordinates given,
  ! every one where none is given (integrate_volume)
  !===================================================================!

  function integrate(this, f, along) result(integrated)

    class(placement)      , intent(in)           :: this
    type(continuous_field), intent(in)           :: f
    type(continuous_field), intent(in), optional :: along(:)
    type(continuous_field)                       :: integrated

    integrated = this % integrate_volume(this % density * f, along)

  end function integrate

  !===================================================================!
  ! Returns the integral of a scalar field against the volume dV of
  ! the box along the material coordinates given, every one where none
  ! is given, exact: the last coordinate first, so that a scale may
  ! read the coordinates before it. Along a scaled coordinate X_k the
  ! integral over scale(k) region(k) is that over region(k) of the
  ! field restricted to X_k = scale(k) X_k, times scale(k). The field's
  ! unknowns are functions of the other coordinates.
  !
  !      int over z in [-h/2, h/2] of z**2 = h int over [-1/2, 1/2] of h**2 z**2 = h**3 / 12
  !===================================================================!

  function integrate_volume(this, f, along) result(integrated)

    class(placement)      , intent(in)           :: this
    type(continuous_field), intent(in)           :: f
    type(continuous_field), intent(in), optional :: along(:)
    type(continuous_field)                       :: integrated

    type(continuous_field) :: coordinate, level
    integer                :: k, c, j

    integrated = f
    do k = size(this % region), 1, -1
       coordinate = this % material_coordinate(k)

       ! the coordinates given alone
       if (present(along)) then
          if (.not. any([(along(j) % coordinate == coordinate % coordinate, j = 1, size(along))])) cycle
       end if

       ! the scaled coordinate, its field restricted and its scale
       if (allocated(this % scale)) then
          level      = this % scale(k) * coordinate
          integrated = this % scale(k) * integrated
          do c = 1, size(integrated % component)
             integrated % component(c) = integrated % component(c) % restricted(coordinate % coordinate, &
                  &                                                            level % component(1))
          end do
       end if
       integrated = this % material % integrate(integrated, along=coordinate, over=this % region(k))
    end do

  end function integrate_volume

  !===================================================================!
  ! Returns the metric of the tier, M_ij = int P_i . P_j dmu, the
  ! partials of the placement in its coordinates paired against the
  ! measure, its own or that of the placement over, a part of the body
  ! the tier places. Invalid input: a tier with a coordinate of space.
  !===================================================================!

  function metric(this, over) result(M)

    class(placement), intent(in)           :: this
    class(placement), intent(in), optional :: over
    type(continuous_field), allocatable    :: M(:,:)

    type(continuous_field) :: Pi, Pj
    integer                :: i, j

    if (any([(any(this % coordinates(i) % argument /= 't'), i = 1, size(this % coordinates))])) then
       error stop 'operation_placement: a metric is of a tier whose coordinates are of time alone'
    end if
    allocate(M(size(this % coordinates), size(this % coordinates)))
    do i = 1, size(this % coordinates)
       Pi = this % partial(in=this % coordinates(i))
       do j = 1, size(this % coordinates)
          Pj = this % partial(in=this % coordinates(j))
          if (present(over)) then
             M(i, j) = over % integrate(Pi % dot(Pj))
          else
             M(i, j) = this % integrate(Pi % dot(Pj))
          end if
       end do
    end do

  end function metric

  !===================================================================!
  ! Returns the inner products of the partials of the placement with a
  ! field, p_i = int P_i . v dmu, against its own measure or that of
  ! the placement over: the projection of v onto the tier up to the
  ! metric, M (R v) = p
  !===================================================================!

  function inner_products(this, with, over) result(p)

    class(placement)      , intent(in)           :: this
    type(continuous_field), intent(in)           :: with
    class(placement)      , intent(in), optional :: over
    type(continuous_field), allocatable          :: p(:)

    type(continuous_field) :: Pi
    integer                :: i

    allocate(p(size(this % coordinates)))
    do i = 1, size(this % coordinates)
       Pi = this % partial(in=this % coordinates(i))
       if (present(over)) then
          p(i) = over % integrate(Pi % dot(with))
       else
          p(i) = this % integrate(Pi % dot(with))
       end if
    end do

  end function inner_products

  !===================================================================!
  ! Returns the projection of fields onto the tier, its coordinates
  !
  !      xi = R v = M^-1 sum_k int P^T v_k dmu_k
  !
  ! each field v_k against the measure of the placement over(k), its
  ! own where none is given, the metric M summed over the same measures,
  ! the system solved by elimination. A metric that reads no unknown, no
  ! design and no coordinate - the measures' masses and moments, as of
  ! an affine tier - is a matrix of numbers, inverted as numbers, so
  ! that each coordinate is a combination of the inner products and not
  ! a field of the pivots. Of a velocity, the tier's rates,
  ! exact where the velocity is of the tier; of a place, the values of
  ! coordinates the tier is affine in, exact where its rest is centred,
  ! int P^T x|xi=0 dmu = 0, the conditions of the mean axes. Invalid
  ! input: fields and measures of different numbers.
  !===================================================================!

  function projection(this, of, over) result(xi)

    class(placement)      , intent(in)           :: this
    type(continuous_field), intent(in)           :: of(:)
    class(placement)      , intent(in), optional :: over(:)
    type(continuous_field), allocatable          :: xi(:)

    type(continuous_field), allocatable :: M(:,:), p(:), Mk(:,:), pk(:)
    type(continuous_field)              :: factor
    type(placement)                     :: measure
    real(dp)              , allocatable :: numbers(:,:), inverse(:,:)
    logical                             :: begun
    integer                             :: i, j, k, n

    if (present(over)) then
       if (size(over) /= size(of)) error stop 'operation_placement: a measure for each field projected'
    else if (size(of) /= 1) then
       error stop 'operation_placement: fields projected against the tier''s own measure are one'
    end if

    ! the metric and the inner products summed over the measures
    do k = 1, size(of)
       if (present(over)) then
          measure = over(k)
          Mk      = this % metric(over=measure)
          pk      = this % inner_products(with=of(k), over=measure)
       else
          Mk = this % metric()
          pk = this % inner_products(with=of(k))
       end if
       if (k == 1) then
          M = Mk
          p = pk
       else
          do i = 1, size(p)
             p(i) = p(i) + pk(i)
             do j = 1, size(p)
                M(i, j) = M(i, j) + Mk(i, j)
             end do
          end do
       end if
    end do

    ! a metric of numbers: xi = M^-1 p
    n = size(p)
    if (all([((reads_nothing(M(i, j)), i = 1, n), j = 1, n)])) then
       allocate(numbers(n, n))
       do j = 1, n
          do i = 1, n
             numbers(i, j) = M(i, j) % component(1) % value_at([0.0_dp])
          end do
       end do
       inverse = inverse_of_matrix(numbers)
       allocate(xi(n))
       do i = 1, n
          begun = .false.
          do j = 1, n
             if (inverse(i, j) == 0.0_dp) cycle
             if (begun) then
                xi(i) = xi(i) + inverse(i, j) * p(j)
             else
                xi(i) = inverse(i, j) * p(j)
                begun = .true.
             end if
          end do
          if (.not. begun) xi(i) = 0.0_dp * p(i)
       end do
       return
    end if

    ! else M xi = p by elimination, then substitution back
    do k = 1, n - 1
       do i = k + 1, n
          factor = M(i, k) / M(k, k)
          do j = k + 1, n
             M(i, j) = M(i, j) - factor * M(k, j)
          end do
          p(i) = p(i) - factor * p(k)
       end do
    end do
    allocate(xi(n))
    do i = n, 1, -1
       xi(i) = p(i)
       do j = i + 1, n
          xi(i) = xi(i) - M(i, j) * xi(j)
       end do
       xi(i) = xi(i) / M(i, i)
    end do

  end function projection

  !===================================================================!
  ! Returns whether a field reads no unknown, no multiplier, no design
  ! and no coordinate: a number, its value at any position
  !===================================================================!

  logical function reads_nothing(f)

    type(continuous_field), intent(in) :: f

    type(expression_vertex), allocatable :: v(:)
    integer                              :: c, i

    reads_nothing = .false.
    do c = 1, size(f % component)
       if (f % component(c) % num_position_coordinates() > 0) return
       v = f % component(c) % vertices()
       do i = 1, size(v)
          if (v(i) % kind /= VERTEX_LEAF) cycle
          if (any(v(i) % position == [ARGUMENT_STATE, ARGUMENT_DESIGN, ARGUMENT_MULTIPLIER])) return
       end do
    end do
    reads_nothing = .true.

  end function reads_nothing

  !===================================================================!
  ! Returns the inverse of a matrix of numbers, by elimination with the
  ! largest pivot of each column. Invalid input: a singular matrix.
  !===================================================================!

  pure function inverse_of_matrix(a) result(inverse)

    real(dp), intent(in)  :: a(:,:)
    real(dp), allocatable :: inverse(:,:)

    real(dp), allocatable :: work(:,:), row(:)
    integer               :: i, k, n, pivot

    n    = size(a, 1)
    work = a
    allocate(inverse(n, n), source=0.0_dp)
    do i = 1, n
       inverse(i, i) = 1.0_dp
    end do
    do k = 1, n
       pivot = k - 1 + maxloc(abs(work(k:, k)), dim=1)
       if (work(pivot, k) == 0.0_dp) error stop 'operation_placement: the metric is singular'
       row = work(k, :)
       work(k, :) = work(pivot, :)
       work(pivot, :) = row
       row = inverse(k, :)
       inverse(k, :) = inverse(pivot, :)
       inverse(pivot, :) = row
       inverse(k, :) = inverse(k, :) / work(k, k)
       work(k, :)    = work(k, :) / work(k, k)
       do i = 1, n
          if (i == k) cycle
          inverse(i, :) = inverse(i, :) - work(i, k) * inverse(k, :)
          work(i, :)    = work(i, :) - work(i, k) * work(k, :)
       end do
    end do

  end function inverse_of_matrix

  !===================================================================!
  ! Returns the velocity of the tier, P xi_t = sum_i P_i r_i, each
  ! coordinate's rate r_i the field the tier is rated by. Invalid
  ! input: a tier not rated.
  !===================================================================!

  function velocity(this) result(v)

    class(placement), intent(in) :: this
    type(continuous_field)       :: v

    type(continuous_field), allocatable :: place(:), component(:)
    integer                             :: i, c

    if (.not. allocated(this % rates)) error stop 'operation_placement: a velocity is of a tier rated'
    place = this % places()
    allocate(component(size(place)))
    do c = 1, size(place)
       component(c) = place(c) % partial(in=this % coordinates(1)) * this % rates(1)
       do i = 2, size(this % coordinates)
          component(c) = component(c) + place(c) % partial(in=this % coordinates(i)) * this % rates(i)
       end do
    end do
    v = continuous_field(this % material, component)

  end function velocity

  !===================================================================!
  ! Returns the acceleration of the tier, the derivative of its
  ! velocity along time,
  !
  !      a = sum_i P_i a_i + sum_ij d^2 x / dxi_i dxi_j r_i r_j
  !
  ! each coordinate's rate r_i and acceleration a_i the fields the tier
  ! is rated by. Invalid input: a tier not rated by accelerations.
  !===================================================================!

  function acceleration(this) result(a)

    class(placement), intent(in) :: this
    type(continuous_field)       :: a

    type(continuous_field), allocatable :: place(:), component(:)
    type(continuous_field)              :: Pi
    integer                             :: i, j, c

    if (.not. allocated(this % accelerations)) then
       error stop 'operation_placement: an acceleration is of a tier rated by accelerations'
    end if
    place = this % places()
    allocate(component(size(place)))
    do c = 1, size(place)
       do i = 1, size(this % coordinates)
          Pi = place(c) % partial(in=this % coordinates(i))
          if (i == 1) then
             component(c) = Pi * this % accelerations(i)
          else
             component(c) = component(c) + Pi * this % accelerations(i)
          end if
          do j = 1, size(this % coordinates)
             component(c) = component(c) + Pi % partial(in=this % coordinates(j)) * this % rates(i) * this % rates(j)
          end do
       end do
    end do
    a = continuous_field(this % material, component)

  end function acceleration

  !===================================================================!
  ! Returns the small strain of the displacement in the frame's axes,
  ! the stretches and the shears: (u1_x, u2_y, u1_y + u2_x) in two
  ! dimensions, (u1_x, u2_y, u3_z, u2_z + u3_y, u1_z + u3_x,
  ! u1_y + u2_x) in three, the part of Green's strain of the first
  ! order. Invalid input: a tier without a displacement.
  !===================================================================!

  function strain(this) result(e)

    class(placement), intent(in)        :: this
    type(continuous_field), allocatable :: e(:)

    if (.not. allocated(this % deformation)) then
       error stop 'operation_placement: a strain is of a displacement, the tier of an elastic body'
    end if
    associate (u => this % deformation)
      if (size(this % region) == 2) then
         allocate(e(3))
         e(1) = u(1) % derivative([this % x])
         e(2) = u(2) % derivative([this % y])
         e(3) = u(1) % derivative([this % y]) + u(2) % derivative([this % x])
      else
         allocate(e(6))
         e(1) = u(1) % derivative([this % x])
         e(2) = u(2) % derivative([this % y])
         e(3) = u(3) % derivative([this % z])
         e(4) = u(2) % derivative([this % z]) + u(3) % derivative([this % y])
         e(5) = u(1) % derivative([this % z]) + u(3) % derivative([this % x])
         e(6) = u(1) % derivative([this % y]) + u(2) % derivative([this % x])
      end if
    end associate

  end function strain

  !===================================================================!
  ! Returns Green's strain of the placement, the metric it induces on
  ! the material manifold less the reference's, E_ij = (F_i . F_j -
  ! delta_ij) / 2 with F_i = dx/dX_i the columns of the gradient of
  ! the deformation: of x = c + C (X + u), (I + grad u)^T (I + grad u)
  ! for C orthogonal, so that a rigid turn strains nothing
  !===================================================================!

  function green_strain(this) result(e)

    class(placement), intent(in)        :: this
    type(continuous_field), allocatable :: e(:,:)

    type(continuous_field), allocatable :: column(:)
    type(continuous_field)              :: one
    integer                             :: i, j, n

    n   = size(this % region)
    one = continuous_field(this % material, [1.0_dp])
    allocate(column(n), e(n, n))
    do i = 1, n
       column(i) = this % derivative([this % material_coordinate(i)])
    end do
    do i = 1, n
       do j = i, n
          if (i == j) then
             e(i, j) = 0.5_dp * (column(i) % dot(column(j)) - one)
          else
             e(i, j) = 0.5_dp * column(i) % dot(column(j))
          end if
          e(j, i) = e(i, j)
       end do
    end do

  end function green_strain

  !===================================================================!
  ! Returns the value of a scalar field at one point of its jet and of
  ! the material manifold, each component of the jet and each
  ! coordinate a value of its own, the same for every field; the value
  ! of each unknown fixing names at the values at, and each coordinate
  ! placing names at the values to
  !===================================================================!

  real(dp) function sampled(this, f, fixing, at, placing, to)

    class(placement)      , intent(in)           :: this
    type(continuous_field), intent(in)           :: f
    type(continuous_field), intent(in), optional :: fixing(:), placing(:)
    real(dp)              , intent(in), optional :: at(:), to(:)

    type(expression)      :: g
    real(dp), allocatable :: q(:), gradient(:), position(:)
    integer               :: k

    g = jet_form(f % component(1))
    q = [(sin(real(k + 1, dp)), k = 0, g % num_components() - 1)]

    ! an unknown beyond the fields the expression reads is not read
    if (present(fixing)) then
       do k = 1, size(fixing)
          if (fixing(k) % index(1) > g % num_fields()) cycle
          q(g % component_at(FIRST_COORDINATE, 0, field=fixing(k) % index(1)) + 1) = at(k)
       end do
    end if

    ! the point of the manifold, each coordinate placing names moved
    allocate(gradient(0:size(q) - 1))
    position = [(0.3_dp + 0.1_dp * real(k, dp), k = 1, max(3, g % num_position_coordinates()))]
    if (present(placing)) then
       do k = 1, size(placing)
          position(placing(k) % coordinate) = to(k)
       end do
    end if
    call g % gradient_at(q, [0.0_dp], sampled, gradient, position)

  end function sampled

  !===================================================================!
  ! Returns the product of two turns, of parameters of Euler,
  ! (a0, a)(b0, b) = (a0 b0 - a . b, a0 b + b0 a + a x b)
  !===================================================================!

  function product_of(a, b) result(c)

    type(continuous_field), intent(in) :: a(:), b(:)
    type(continuous_field)             :: c(4)

    c(1) = a(1) * b(1) - (a(2) * b(2) + a(3) * b(3) + a(4) * b(4))
    c(2) = a(1) * b(2) + b(1) * a(2) + (a(3) * b(4) - a(4) * b(3))
    c(3) = a(1) * b(3) + b(1) * a(3) + (a(4) * b(2) - a(2) * b(4))
    c(4) = a(1) * b(4) + b(1) * a(4) + (a(2) * b(3) - a(3) * b(2))

  end function product_of

  !===================================================================!
  ! Returns the inverse of a turn, its conjugate over its square,
  ! (q0, -q) / |q|^2, the conjugate for parameters of unit length
  !===================================================================!

  function inverse_of(q) result(r)

    type(continuous_field), intent(in) :: q(:)
    type(continuous_field)             :: r(4)

    type(continuous_field) :: square
    integer                :: i

    square = q(1) * q(1) + q(2) * q(2) + q(3) * q(3) + q(4) * q(4)
    r(1)   = q(1) / square
    do i = 2, 4
       r(i) = (-1.0_dp) * q(i) / square
    end do

  end function inverse_of

  !===================================================================!
  ! Returns the axes of a turn, each column one, the homogeneous form
  ! C(q) = (q0^2 - q . q) I + 2 q q^T + 2 q0 [q x], entry by entry
  !===================================================================!

  function axes_of(q) result(C)

    type(continuous_field), intent(in)  :: q(:)
    type(continuous_field), allocatable :: C(:,:)

    type(continuous_field) :: s

    allocate(C(3, 3))
    s = q(1) * q(1) - (q(2) * q(2) + q(3) * q(3) + q(4) * q(4))
    C(1, 1) = s + 2.0_dp * (q(2) * q(2))
    C(2, 2) = s + 2.0_dp * (q(3) * q(3))
    C(3, 3) = s + 2.0_dp * (q(4) * q(4))
    C(1, 2) = 2.0_dp * (q(2) * q(3) - q(1) * q(4))
    C(2, 1) = 2.0_dp * (q(2) * q(3) + q(1) * q(4))
    C(1, 3) = 2.0_dp * (q(2) * q(4) + q(1) * q(3))
    C(3, 1) = 2.0_dp * (q(2) * q(4) - q(1) * q(3))
    C(2, 3) = 2.0_dp * (q(3) * q(4) - q(1) * q(2))
    C(3, 2) = 2.0_dp * (q(3) * q(4) + q(1) * q(2))

  end function axes_of

end module operation_placement
