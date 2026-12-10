!=====================================================================!
! Module that states the pairing of a law with its multiplier: the
! work of a force on a motion.
!
! Law. One condition of a residual: equations on a manifold, each a
! scalar field, equalities or, on the design factor, inequalities
! (residual_term). A law declares its multiplier, a field on its
! manifold with one component per equation, and is unchanged by the
! declaration.
!
! Pairing. A multiplier and a law, lambda . r. Pointwise it is a
! density of work on the law's manifold (pointwise_pairing). Integrated
! over that manifold it is work, a scalar, a term of a Lagrangian
! (integrated_pairing), which contains its integrand. A pairing
! requires dL/dlambda = r alone: the law does not read its own
! multiplier, which may be an unknown of another law.
!
! Virtual work. The rate C = dr/dq of the law maps a virtual motion
! z = delta q to the side of the multiplier, and the stationarity of
! the pairing in q maps the multiplier back: C^T lambda, the
! reaction, the one force whose work on every z is that of lambda on
! C z. Pointwise the two differ by the divergence of the boundary
! terms b, so that
!
!      <C^T lambda, z> - <lambda, C z> + D(b . z) = 0.
!
!                        C, the rate of the law
!             z  ---------------------------------->  C z
!             .                                        .
!             .    <C^T lambda, z> = <lambda, C z>     .
!             .                                        .
!      C^T lambda  <------------------------------  lambda
!                    C^T, the stationarity in q
!
! The virtual motion is not written q_t or qdot, which denote the
! time jet of q.
!
! The stationarity of a pairing forms the reaction, the adjoint of
! its law, which no procedure writes by hand; its virtual work
! evaluates the identity, zero to rounding, a certificate of the law.
!
! Stated term. A law as a discretization reads it, from a residual
! unpaired or from a Lagrangian paired with its multiplier, and with
! the chain that discretizes it along time (stated_term). The terms of
! the physics, those on the whole manifold, unite into one, two terms
! on one multiplier the pairing of the sum of their laws (united_terms).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_pairing

  use util_precision      , only : dp
  use token_identity      , only : token
  use operation_expression, only : expression, represented_component
  use operation_manifold  , only : continuous_manifold
  use operation_field     , only : continuous_field, operator(+), operator(-), operator(*), WHOLE
  use operation_field     , only : TIME_FACE, TIME_FACTOR, SPACE_FACTOR, DESIGN_FACTOR, SPACE_FACE
  use operation_family    , only : chain

  implicit none

  private

  public :: residual_term, pointwise_pairing, integrated_pairing
  public :: stated_term, stated_laws, stated_pairs, united_terms, read_unknowns, declared_unknowns

  !-------------------------------------------------------------------!
  ! Type that models a law: one condition of a residual, equations on
  ! a manifold, each a scalar field. On the design factor the
  ! equations may be inequalities, each at most zero. The equations of
  ! a law on a part of a manifold read the unknowns of the parent.
  !-------------------------------------------------------------------!

  type :: residual_term

     type(continuous_manifold)           :: manifold
     type(continuous_field), allocatable :: equation(:)
     logical                             :: inequality = .false.

   contains

     procedure :: multiplier => law_multiplier
     procedure :: restricted => term_restricted

  end type residual_term

  !-------------------------------------------------------------------!
  ! Type that models the pointwise pairing of a multiplier with a law:
  ! at each point of the law's manifold the density of work
  !
  !      lambda . r  =  lambda(1) r(1) + lambda(2) r(2) + ...
  !
  ! Its stationarity in the multiplier is the law, in a state the
  ! reaction C^T lambda; its virtual work evaluates the identity that
  ! relates the two.
  !-------------------------------------------------------------------!

  type :: pointwise_pairing

     type(residual_term)    :: law
     type(continuous_field) :: multiplier

   contains

     procedure :: density        => pairing_density
     procedure :: stationarity   => pairing_stationarity
     procedure :: boundary_terms => pairing_boundary_terms
     procedure :: virtual_work   => pairing_virtual_work

  end type pointwise_pairing

  interface pointwise_pairing
     module procedure create_pointwise
  end interface pointwise_pairing

  !-------------------------------------------------------------------!
  ! Type that models the integrated pairing: the integral over the
  ! law's manifold of a pointwise pairing, work, a scalar, a term of a
  ! Lagrangian.
  !
  !      lambda * r  =  integral over M of lambda . r
  !-------------------------------------------------------------------!

  type :: integrated_pairing

     type(pointwise_pairing) :: integrand

  end type integrated_pairing

  interface integrated_pairing
     module procedure create_integrated
  end interface integrated_pairing

  !-------------------------------------------------------------------!
  ! Type that models a condition as the discretization reads it: the
  ! equations of a law on a manifold, each a scalar field, its
  ! multiplier and whether it is paired, a law of a Lagrangian, and
  ! whether it is an inequality, each equation on the design factor at
  ! most zero, its multiplier nonnegative and zero where the equation
  ! is below zero. Formed from the laws of a residual, unpaired, or
  ! from the pairings of a Lagrangian. A law of the physics is
  ! discretized along time by its own chain.
  !-------------------------------------------------------------------!

  type :: stated_term

     type(continuous_manifold)              :: manifold
     type(continuous_field)   , allocatable :: equation(:)
     type(continuous_field)                 :: multiplier
     logical                                :: paired = .false.
     logical                                :: inequality = .false.
     type(chain)              , allocatable :: time

   contains

     procedure :: constrains_design
     procedure :: represents

  end type stated_term

contains

  !===================================================================!
  ! Returns the multiplier of a law: a field on the law's manifold with
  ! one component per equation (the initial data of an equation of
  ! order n are n conditions, and their multiplier has n components),
  ! a function of the coordinates given as its arguments. It is
  ! numbered after the law's unknowns on a copy of the manifold, and is
  ! an unknown of the Lagrangian the law is paired in, not of the law:
  ! the law is unchanged. Each multiplier is a declaration of its own,
  ! as every unknown is, a token which every copy of it shares, so that
  ! two multipliers of one name declared by two laws remain two
  ! unknowns.
  !
  !      lambda = r % multiplier('adjoint')    r: unknowns u
  !      lambda * r                            L: unknowns u, adjoint
  !      r + g                                 R: unknowns u
  !
  ! Invalid input: the name of one of the law's unknowns.
  !===================================================================!

  function law_multiplier(this, name, arguments) result(lambda)

    class(residual_term)  , intent(in)           :: this
    character(len=*)      , intent(in)           :: name
    type(continuous_field), intent(in), optional :: arguments(:)
    type(continuous_field)                       :: lambda

    type(continuous_manifold) :: manifold

    manifold = this % manifold
    lambda   = manifold % unknown(name, arguments, components=size(this % equation))

  end function law_multiplier

  !===================================================================!
  ! Returns the restriction of a term to a part of a partition of its
  ! manifold, and whether the part states it: a law on the whole
  ! manifold is a law on the part; a condition on a face of time, or on
  ! a face of the region along another coordinate than the cuts', is on
  ! that face of the part, and one on a face along the cuts' coordinate
  ! on that face of the part whose end it is; a law on the region's
  ! factor is on the part's region; a condition on the time factor, or
  ! an inequality on the design, is the first part's, stated once; and a
  ! pin of the design is every part's, as each body of a join pins the
  ! design it reads, so that each part's multiplier balances its own
  ! part of the design's stationarity and the whole's multiplier is the
  ! sum of the parts', kappa = sum over p of kappa_p. The part declares
  ! the unknowns of the manifold in its order, so that each equation
  ! reads them on the part as it read them on the whole, the equation
  ! itself unchanged but for its support.
  ! Invalid input: a part not cut from the term's manifold; an equation
  ! that integrates over a factor, whose sum over the parts is not
  ! stated; a condition where faces of the region meet.
  !===================================================================!

  subroutine term_restricted(this, part, first, t, on_part)

    class(residual_term)     , intent(in)  :: this
    type(continuous_manifold), intent(in)  :: part
    logical                  , intent(in)  :: first
    type(residual_term)      , intent(out) :: t
    logical                  , intent(out) :: on_part

    character(len=1), parameter :: names(4) = ['t', 'x', 'y', 'z']
    type(continuous_field) :: x
    type(token)            :: uncut
    real(dp)               :: tolerance
    integer                :: i, axis

    associate (m => this % manifold)
      uncut = m % identity
      if (m % part /= WHOLE) uncut = m % parent
      if (.not. part % cut_from % matches(uncut)) then
         error stop 'operation_pairing: a partition cuts the manifold of each of its terms'
      end if
      t       = this
      on_part = .true.
      select case (m % part)
      case (WHOLE)
         t % manifold = part
      case (TIME_FACE)
         t % manifold = part % boundary(part % coordinate('t'), m % face_value)
      case (SPACE_FACE)
         if (allocated(m % meets_axis)) then
            if (size(m % meets_axis) > 0) then
               error stop 'operation_pairing: a partition cuts no condition where faces of the region meet'
            end if
         end if
         axis = m % face_axis + merge(0, 1, m % with_time)
         x    = part % coordinate('x')
         if (m % face_axis == x % coordinate) then
            associate (e => part % geometry % extent)
              tolerance = 4.0_dp * epsilon(1.0_dp) * max(abs(e % a), abs(e % b))
              on_part   = abs(m % face_value - e % a) <= tolerance .or. abs(m % face_value - e % b) <= tolerance
            end associate
         end if
         if (on_part) t % manifold = part % boundary(part % coordinate(names(axis)), m % face_value)
      case (TIME_FACTOR)
         on_part = first
         if (on_part) t % manifold = part % time()
      case (SPACE_FACTOR)
         t % manifold = part % space()
      case (DESIGN_FACTOR)
         on_part = first .or. .not. (this % inequality .or. this % equation(1) % is_integral())
         if (on_part) t % manifold = part % design()
      case default
         error stop 'operation_pairing: a partition restricts laws on a manifold, its faces and its factors'
      end select
      if (.not. on_part) return
      ! each equation read on the part: a field of the whole on the part,
      ! a field of the face on the part's face
      do i = 1, size(t % equation)
         if (t % equation(i) % is_integral() .or. allocated(t % equation(i) % integrand)) then
            error stop 'operation_pairing: a partition of an equation that integrates over a factor, the sum of &
                 &its parts, is not stated'
         end if
         if (t % equation(i) % on % matches(uncut)) then
            t % equation(i) % on = part % identity
         else if (t % equation(i) % on % matches(m % identity)) then
            t % equation(i) % on = t % manifold % identity
         else
            error stop 'operation_pairing: a partition restricts equations on the manifold of their term'
         end if
      end do
    end associate

  end subroutine term_restricted

  !===================================================================!
  ! Creates the pointwise pairing of a multiplier with a law. The
  ! multiplier is an unknown function on the law's manifold with one
  ! component per equation, and it may be an unknown of another law, as
  ! the adjoint residual's lambda is. The law does not read it, so that
  ! the stationarity in the multiplier is the law, dL/dlambda = r.
  ! Invalid input: a multiplier that is not an unknown, one on another
  ! manifold, one the law reads, or a component count other than the
  ! equation count.
  !===================================================================!

  function create_pointwise(multiplier, law) result(this)

    type(continuous_field), intent(in) :: multiplier
    type(residual_term)   , intent(in) :: law
    type(pointwise_pairing)            :: this

    type(expression)   :: form
    integer            :: f, i
    character(len=250) :: message

    if (.not. multiplier % is_unknown()) then
       error stop 'operation_pairing: a multiplier is an unknown function on the law''s manifold'
    end if
    if (.not. law % manifold % same_support(multiplier % on)) then
       error stop 'operation_pairing: the multiplier is a field on another manifold than the law''s'
    end if
    ! dL/dlambda = r: the law does not read its multiplier, which may
    ! be an unknown of its manifold, and of another law
    do f = 1, law % manifold % num_unknowns
       if (law % manifold % unknown_name(f) /= multiplier % name) cycle
       do i = 1, size(law % equation)
          form = law % equation(i) % graph(1)
          if (form % highest_order_read(f) >= 0) then
             error stop 'operation_pairing: the law reads its multiplier; a pairing requires dL/dlambda = r, &
                  &a law that does not read it'
          end if
       end do
    end do
    if (multiplier % num_components() /= size(law % equation)) then
       write(message,'(a,i0,a,i0)') 'operation_pairing: a multiplier has one component per equation; &
            &components = ', multiplier % num_components(), ', equations = ', size(law % equation)
       error stop trim(message)
    end if
    this % law        = law
    this % multiplier = multiplier

  end function create_pointwise

  !===================================================================!
  ! Creates the integrated pairing of a multiplier with a law, the
  ! integral of their pointwise pairing over the law's manifold.
  ! Invalid input as for the pointwise pairing.
  !===================================================================!

  function create_integrated(multiplier, law) result(this)

    type(continuous_field), intent(in) :: multiplier
    type(residual_term)   , intent(in) :: law
    type(integrated_pairing)           :: this

    this % integrand = pointwise_pairing(multiplier, law)

  end function create_integrated

  !===================================================================!
  ! Returns the density of work of a pointwise pairing: the scalar
  ! field lambda(1) r(1) + lambda(2) r(2) + ... on the law's manifold
  !===================================================================!

  function pairing_density(this) result(work)

    class(pointwise_pairing), intent(in) :: this
    type(continuous_field)               :: work

    integer :: i

    work = scalar_component(this % multiplier, 1) * this % law % equation(1)
    do i = 2, size(this % law % equation)
       work = work + scalar_component(this % multiplier, i) * this % law % equation(i)
    end do

  end function pairing_density

  !===================================================================!
  ! Returns the stationarity of the density of work in a scalar unknown
  ! along a coordinate: in a multiplier of one component the law, in a
  ! state the reaction C^T lambda, the Euler-Lagrange derivative of the
  ! density, the boundary terms aside. Invalid input as for the
  ! stationarity of a field.
  !===================================================================!

  function pairing_stationarity(this, in, along) result(d)

    class(pointwise_pairing), intent(in) :: this
    type(continuous_field)  , intent(in) :: in, along
    type(continuous_field)               :: d

    type(continuous_field) :: work

    work = this % density()
    d    = work % stationarity(in, along)

  end function pairing_stationarity

  !===================================================================!
  ! Returns the boundary terms of the density of work in a scalar
  ! unknown along a coordinate: b(k + 1), the coefficient of the
  ! variation of the k-th derivative at the ends of the coordinate,
  ! one per order of the unknown below the highest the law reads
  !===================================================================!

  function pairing_boundary_terms(this, in, along) result(terms)

    class(pointwise_pairing), intent(in)  :: this
    type(continuous_field)  , intent(in)  :: in, along
    type(continuous_field)  , allocatable :: terms(:)

    type(continuous_field) :: work

    work  = this % density()
    terms = work % boundary_terms(in, along)

  end function pairing_boundary_terms

  !===================================================================!
  ! Returns the virtual work of the pairing on a virtual motion z =
  ! delta q of a scalar unknown q along a coordinate: the work of the
  ! reaction less the work of the multiplier on the law's rate, plus
  ! the divergence of the boundary terms,
  !
  !      z . C^T lambda  -  lambda . C z  +  D(b . z),
  !
  !      lambda . C z  =  d(lambda . r)/dq    z
  !                    +  d(lambda . r)/dq_t  z_t  +  ...
  !      b . z         =  b(1) z  +  b(2) z_t  +  ...
  !
  ! a field zero at every point, to rounding, where the library's
  ! partials, its stationarity and its boundary terms agree: a
  ! certificate of the law. Along one coordinate, as the stationarity:
  ! a law that also reads derivatives of q along another coordinate
  ! leaves their part in the result. Invalid input as for the
  ! stationarity of a field.
  !===================================================================!

  function pairing_virtual_work(this, in, variation, along) result(defect)

    class(pointwise_pairing), intent(in) :: this
    type(continuous_field)  , intent(in) :: in, variation, along
    type(continuous_field)               :: defect

    type(continuous_field)              :: work, rate, flux
    type(continuous_field), allocatable :: ends(:)
    integer                             :: k, j

    work = this % density()
    ends = work % boundary_terms(in, along)
    ! the work of the multiplier on the law's rate, to the highest
    ! order the law reads, one more than the count of the boundary
    ! terms
    rate = work % partial(in) * variation
    do k = 1, size(ends)
       rate = rate + work % partial(in % derivative([(along, j = 1, k)])) &
            &      * variation % derivative([(along, j = 1, k)])
    end do
    defect = variation * work % stationarity(in, along) - rate
    if (size(ends) == 0) return
    flux = ends(1) * variation
    do k = 2, size(ends)
       flux = flux + ends(k) * variation % derivative([(along, j = 1, k - 1)])
    end do
    defect = defect + flux % derivative([along])

  end function pairing_virtual_work

  !===================================================================!
  ! Returns component i of a field as a scalar field
  !===================================================================!

  function scalar_component(field, i) result(scalar)

    type(continuous_field), intent(in) :: field
    integer               , intent(in) :: i
    type(continuous_field)             :: scalar

    scalar             = field
    scalar % component = [field % component(i)]
    scalar % index     = [field % index(i)]

  end function scalar_component

  !===================================================================!
  ! Returns the laws of a residual as the discretization reads them,
  ! unpaired, each discretized along time by the chain given
  !===================================================================!

  function stated_laws(term, time) result(stated)

    type(residual_term), intent(in)           :: term(:)
    type(chain)        , intent(in), optional :: time
    type(stated_term)                         :: stated(size(term))

    integer :: k

    do k = 1, size(term)
       stated(k) % manifold   = term(k) % manifold
       stated(k) % equation   = term(k) % equation
       stated(k) % inequality = term(k) % inequality
       if (present(time)) stated(k) % time = time
    end do

  end function stated_laws

  !===================================================================!
  ! Returns the pairings of a Lagrangian as the discretization reads
  ! them: each law with its multiplier, paired, each discretized along
  ! time by the chain given
  !===================================================================!

  function stated_pairs(pair, time) result(stated)

    type(integrated_pairing), intent(in)           :: pair(:)
    type(chain)             , intent(in), optional :: time
    type(stated_term)                              :: stated(size(pair))

    integer :: k

    do k = 1, size(pair)
       associate (p => pair(k) % integrand)
         stated(k) % manifold   = p % law % manifold
         stated(k) % equation   = p % law % equation
         stated(k) % inequality = p % law % inequality
         stated(k) % multiplier = p % multiplier
         stated(k) % paired     = .true.
       end associate
       if (present(time)) stated(k) % time = time
    end do

  end function stated_pairs

  !===================================================================!
  ! Returns whether a term is a representation law: on the whole
  ! manifold, every equation of the form D^b u - u_(b)
  !===================================================================!

  logical function represents(this)

    class(stated_term), intent(in) :: this

    integer :: i

    represents = .false.
    if (this % manifold % part /= WHOLE) return
    represents = all([(represented_component(this % equation(i) % graph(1)) /= 0, i = 1, size(this % equation))])

  end function represents

  !===================================================================!
  ! Returns whether a condition constrains the design iteration: an
  ! inequality, or an equality on the design factor whose equations are
  ! functionals of the state, whose multiplier the iteration finds as
  ! it finds an inequality's, of either sign. An equality on the design
  ! that reads no state is a pin.
  !===================================================================!

  pure logical function constrains_design(this)

    class(stated_term), intent(in) :: this

    integer :: i

    constrains_design = this % inequality
    if (constrains_design .or. .not. allocated(this % equation)) return
    if (size(this % equation) == 0) return
    constrains_design = this % manifold % is_design_factor() .and. &
         & any([(this % equation(i) % is_integral(), i = 1, size(this % equation))])

  end function constrains_design

  !===================================================================!
  ! Returns the terms with the terms of the physics united into one.
  ! The terms of the physics are those on the whole manifold that are
  ! not representation laws. The united term takes the place of the
  ! first of them, at index physics, or physics is 0 where none is
  ! stated. Its equations are those of each term in the order stated,
  ! and the i-th equation is the row of the i-th unknown. names(i) is
  ! the multiplier the i-th equation is paired with, blank where
  ! unpaired, and of_term(i) the term it is stated in. Its manifold is
  ! the latest copy among the terms', the one that declares the most
  ! unknowns. Every other term keeps its order.
  !
  ! Two terms paired with one multiplier, of one declaration, are the
  ! pairing of the sum of their equations: the equations of the later
  ! term are added to those of the earlier, in its place, so that a
  ! Lagrangian of several pairings on one multiplier has the rows of
  ! the multiplier's law once. An equation of a later term that is the
  ! constant zero adds nothing, lambda r + lambda 0 = lambda r.
  !
  !      L = lambda r_1 + lambda r_2  =  lambda (r_1 + r_2)
  !
  ! Invalid input: terms of the physics on two manifolds; two terms on
  ! one multiplier of different counts of equations, or discretized
  ! along time by different chains.
  !
  !      L = lambda_1 r_1 + lambda_2 r_2 + lambda_c r_c + mu r_ic
  !      united    r_1  r_2  r_c     names  lambda_1  lambda_2  lambda_c
  !      then      r_ic, a condition
  !===================================================================!

  subroutine united_terms(stated, term, physics, names, of_term)

    type(stated_term), intent(in)                         :: stated(:)
    type(stated_term), intent(out), allocatable           :: term(:)
    integer          , intent(out)                        :: physics
    character(len=32), intent(out), allocatable           :: names(:)
    integer          , intent(out), allocatable, optional :: of_term(:)

    type(continuous_field), allocatable :: equation(:)
    logical               , allocatable :: of_physics(:)
    integer               , allocatable :: first(:), offset(:)
    type(stated_term)                   :: united
    integer                             :: k, i, j, m, n, latest

    allocate(of_physics(size(stated)), first(size(stated)), offset(size(stated)))
    do k = 1, size(stated)
       of_physics(k) = stated(k) % manifold % part == WHOLE .and. .not. stated(k) % represents()
    end do
    physics = 0
    allocate(names(0))
    if (present(of_term)) allocate(of_term(0))
    if (.not. any(of_physics)) then
       term = stated
       return
    end if
    physics = findloc(of_physics, .true., dim=1)
    latest  = physics
    n = 0
    do k = 1, size(stated)
       if (.not. of_physics(k)) cycle
       if (.not. stated(k) % manifold % identity % matches(stated(physics) % manifold % identity)) then
          error stop 'operation_pairing: the terms of the physics lie on one manifold'
       end if
       if (stated(k) % manifold % num_unknowns > stated(latest) % manifold % num_unknowns) latest = k
       ! the first term paired with the multiplier of this one, whose
       ! place its equations take
       first(k) = k
       do m = 1, k - 1
          if (.not. of_physics(m)) cycle
          if (.not. (stated(m) % paired .and. stated(k) % paired)) cycle
          if (.not. stated(m) % multiplier % declaration % matches(stated(k) % multiplier % declaration)) cycle
          if (size(stated(m) % equation) /= size(stated(k) % equation)) then
             error stop 'operation_pairing: the terms paired with one multiplier state one equation for each of &
                  &its components'
          end if
          if (allocated(stated(m) % time) .neqv. allocated(stated(k) % time)) then
             error stop 'operation_pairing: the terms paired with one multiplier are discretized along time by &
                  &one chain'
          end if
          if (allocated(stated(m) % time)) then
             if (.not. (stated(m) % time == stated(k) % time)) then
                error stop 'operation_pairing: the terms paired with one multiplier are discretized along time by &
                     &one chain'
             end if
          end if
          first(k) = m
          exit
       end do
       if (first(k) /= k) cycle
       offset(k) = n
       n = n + size(stated(k) % equation)
    end do
    deallocate(names)
    allocate(equation(n), names(n))
    do k = 1, size(stated)
       if (.not. of_physics(k)) cycle
       do i = 1, size(stated(k) % equation)
          j = offset(first(k)) + i
          if (first(k) /= k) then
             if (.not. stated(k) % equation(i) % constant_zero()) equation(j) = equation(j) + stated(k) % equation(i)
             cycle
          end if
          equation(j) = stated(k) % equation(i)
          names(j)    = ''
          if (stated(k) % paired) names(j) = stated(k) % multiplier % name
          if (present(of_term)) of_term = [of_term, k]
       end do
    end do
    united            = stated(physics)
    united % manifold = stated(latest) % manifold
    united % equation = equation
    united % paired   = all(pack(stated % paired, of_physics))
    allocate(term(size(stated) - count(of_physics) + 1))
    i = 0
    do k = 1, size(stated)
       if (of_physics(k) .and. k /= physics) cycle
       i = i + 1
       if (k == physics) then
          term(i) = united
       else
          term(i) = stated(k)
       end if
    end do

  end subroutine united_terms

  !===================================================================!
  ! Marks the unknowns the laws read, and the objective where present,
  ! among those the manifold of the physics, term physics, declares:
  ! reads(f) where the f-th is read, nf the highest read, within reads
  ! or past it. A pullback is read whether or not a law reads it: its
  ! value is that of the unknown it pulls back, and its row is the
  ! row of that unknown, to which the law paired with the pullback
  ! here adds, a zero where the physics of this manifold adds none.
  !===================================================================!

  subroutine read_unknowns(term, physics, reads, nf, objective)

    type(stated_term)     , intent(in)              :: term(:)
    integer               , intent(in)              :: physics
    logical, allocatable  , intent(out)             :: reads(:)
    integer               , intent(out)             :: nf
    type(continuous_field), intent(in)   , optional :: objective

    integer :: k, i, f

    allocate(reads(term(physics) % manifold % num_unknowns), source=.false.)
    nf = 0
    do k = 1, size(term)
       do i = 1, size(term(k) % equation)
          call term(k) % equation(i) % mark_reads(reads, nf)
       end do
    end do
    if (present(objective)) call objective % mark_reads(reads, nf)
    associate (m => term(physics) % manifold)
      if (allocated(m % pulled_back)) then
         do f = 1, min(size(reads), size(m % pulled_back))
            if (.not. m % pulled_back(f)) cycle
            reads(f) = .true.
            nf       = max(nf, f)
         end do
      end if
    end associate

  end subroutine read_unknowns

  !===================================================================!
  ! Returns the unknowns the manifold of the physics declares, each
  ! name once, in the order declared: read, those the laws read, the
  ! state minimizing returns; not read, those no law reads, an unknown
  ! of another residual or of the Lagrangian alone, or a state whose
  ! law is missing. The physics is the terms on the whole manifold
  ! that are not representation laws, united into one (united_terms);
  ! without one, none.
  !
  !      declared   u  theta  lambda      laws read  u  theta
  !      read       u  theta              not read   lambda
  !===================================================================!

  function declared_unknowns(stated, read, objective) result(names)

    type(stated_term)     , intent(in)           :: stated(:)
    logical               , intent(in)           :: read
    type(continuous_field), intent(in), optional :: objective
    character(len=32)     , allocatable          :: names(:)

    type(stated_term)     , allocatable :: term(:)
    character(len=32)     , allocatable :: paired_with(:)
    logical               , allocatable :: reads(:)
    integer                             :: physics, nf, f

    allocate(names(0))
    call united_terms(stated, term, physics, paired_with)
    if (physics == 0) return
    call read_unknowns(term, physics, reads, nf, objective)
    associate (declared => term(physics) % manifold % unknown_name)
      do f = 1, size(reads)
         if (reads(f) .neqv. read) cycle
         if (any(names == declared(f))) cycle
         names = [names, declared(f)]
      end do
    end associate

  end function declared_unknowns

end module operation_pairing
