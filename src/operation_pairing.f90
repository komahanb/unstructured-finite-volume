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
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_pairing

  use token_identity      , only : next_token
  use operation_expression, only : expression
  use operation_manifold  , only : continuous_manifold
  use operation_field     , only : continuous_field, operator(+), operator(-), operator(*)

  implicit none

  private

  public :: residual_term, pointwise_pairing, integrated_pairing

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

contains

  !===================================================================!
  ! Returns the multiplier of a law: a field on the law's manifold with
  ! one component per equation (the initial data of an equation of
  ! order n are n conditions, and their multiplier has n components),
  ! a function of the coordinates given as its arguments. It is
  ! numbered after the law's unknowns on a copy of the manifold, and is
  ! an unknown of the Lagrangian the law is paired in, not of the law:
  ! the law is unchanged. Each multiplier is a declaration of its own,
  ! a token which every copy of it shares, so that two multipliers of
  ! one name declared by two laws remain two unknowns.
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
    lambda % declaration = next_token()

  end function law_multiplier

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

end module operation_pairing
