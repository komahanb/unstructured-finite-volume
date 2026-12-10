!=====================================================================!
! Module that states the residual and the Lagrangian, continuous and
! discrete.
!
! Residual. Equations on a manifold, one entry per equation: a vector.
! The sum of two residuals is their conditions in the order summed.
!
! Lagrangian. A scalar: the objective J and each residual paired with
! its multiplier, a field on the residual's manifold with one
! component per equation, by the integral over that manifold, an
! integrated pairing (operation_pairing). The multiplier is an
! unknown of the Lagrangian, not of the residual.
! Pairing and stationarity are inverse in the multiplier; stationarity
! in the state is the adjoint residual, in the design the design
! condition.
!
!                   lambda * r, the integral over r's manifold
!    residual  ---------------------------------------->  Lagrangian
!        ^                                                    |
!        +-----------------------  grad  <--------------------+
!      dL/dlambda = r,  dL/dq = the adjoint residual,
!      dL/ds = the design condition
!
! A residual and a Lagrangian are not added: a vector and a scalar.
!
! Closure. Analysis closes on the cycle residual -> Lagrangian ->
! residual. The stationarity of a Lagrangian is residuals again, whose
! unknowns include its multipliers: the adjoint residual reads lambda,
! and the reaction of a joint is an unknown of the Euler-Lagrange
! residual of the bodies. These residuals pair again: a second-order
! adjoint is eta * grad L. So a multiplier may be an unknown of
! another residual, and a pairing requires dL/dlambda = r alone: the
! residual does not read its own multiplier.
!
! Discrete. Either, discretized on the points of a discrete manifold
! (the families of a chain along time, the derivative approximations
! along space), is the discrete residual or the discrete Lagrangian:
! the rows of each block of the chain (operation_residual_operator),
! the sources of every order of the expansion and, for a Lagrangian,
! of the adjoint, the data of its minimization, a minimand
! (operation_minimization). The two are one discretization
! (operation_discretization), on one manifold or joined of parts
! (operation_join), with one march (operation_discrete_minimand);
! neither is the other. The discrete residual is solved at the design
! its pins fix. The discrete Lagrangian is minimized over the design
! its pins leave free, over the instants its placement moves and over
! the families of its pool: the iterations on them are stated here,
! and read the discrete minimand through its public bindings.
!
!      continuous_residual R            continuous_lagrangian L
!            |  discretize                    |  discretize
!            v                                v
!      discrete_residual R_h            discrete_lagrangian L_h
!            |  minimize                      |  minimize
!            v                                v
!      its unknowns and their jets      the states and their jets, the
!                                       multipliers, the design and
!                                       its jet
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_lagrangian

  use util_precision                    , only : dp
  use graph_fractal                     , only : graph
  use field_calculus                    , only : field
  use operation_stencil                 , only : stencil
  use operation_expression              , only : multiplier, represented_component
  use operation_expression              , only : paired
  use operation_expression              , only : operator(+), operator(-), operator(*)
  use operation_expression              , only : FIRST_COORDINATE
  use operation_expression              , only : coordinate
  use util_derivative_terms             , only : value
  use util_derivative_terms             , only : operator(*)
  use token_identity                    , only : token
  use operation_field                   , only : continuous_field, discrete_field, WHOLE, TIME_FACE
  use operation_field                   , only : restriction, prolongation
  use operation_field                   , only : operator(+), union_shares
  use operation_manifold                , only : continuous_manifold, discrete_manifold, points
  use operation_pairing                 , only : residual_term, integrated_pairing
  use operation_pairing                 , only : stated_term, stated_laws, stated_pairs, united_terms
  use operation_pairing                 , only : read_unknowns, declared_unknowns
  use operation_expansion               , only : expansion
  use operation_family                  , only : family, chain, refinement
  use operation_family_pool             , only : family_pool, curvature_expansion
  use operation_discretization          , only : discretized
  use operation_discrete_minimand       , only : discrete_minimand
  use operation_derivative_approximation, only : derivative_approximation
  use util_verbosity                    , only : verbosity, set_verbosity
  use operation_minimization            , only : minimand, discrete_minimizer
  use operation_minimization            , only : REFUSAL_BY_SHIFT
  use operation_minimization            , only : quadratic_step, positive_definite, bfgs_update, shifted, linear_solution
  use operation_minimization            , only : merit_penalty, refusal
  use relation_correspondence           , only : identity

  implicit none

  private
  public :: continuous_residual, discrete_residual, continuous_lagrangian, discrete_lagrangian
  public :: minimize_together, joined_lagrangian, joined_residual
  public :: equidistribution

  interface joined_residual
     module procedure joined_discrete
     module procedure joined_pieces
  end interface joined_residual

  interface joined_lagrangian
     module procedure joined_discrete_lagrangians
     module procedure joined_lagrangian_pieces
  end interface joined_lagrangian
  public :: operator(+), operator(*), sum

  !-------------------------------------------------------------------!
  ! Type that models the continuous residual: one or more conditions,
  ! each a list of equations, each a scalar field, on one manifold. A
  ! vector, one entry per equation. The sum of two residuals is the
  ! residual of their conditions in the order summed. The equations of
  ! a condition on a part of a manifold (a face at an instant, the
  ! time factor) read the unknowns of the parent. A condition declares
  ! its multiplier, a field on its manifold with one component per
  ! equation (multiplier), an unknown of the Lagrangian it is paired
  ! in and not of the residual it multiplies; it may be an unknown of
  ! another residual (closure, above). The unknowns of a residual are
  ! those its laws read, numbered as its manifold declares them; an
  ! unknown declared after them that no law reads is not its own.
  ! unknowns(read) names them, and those no law reads (not read), so
  ! that its printed formula shows the state it solves for and a state
  ! whose law is missing. Minimizing a residual returns its unknowns
  ! and their jets, whatever they denote, and no multiplier.
  !-------------------------------------------------------------------!

  type :: continuous_residual

     type(residual_term), allocatable :: term(:)
     ! the coarser tier this residual composes, the restrictions of
     ! the coarser's fields this one does not name, and the
     ! prolongations of this one's fields the coarser does not name
     ! (a continuous residual, stated unlimited, as the minimand's)
     class(*)                 , allocatable :: coarser
     type(restriction)        , allocatable :: restrictions(:)
     type(prolongation)       , allocatable :: prolongations(:)

   contains

     procedure :: discretize => residual_discretize
     procedure :: partition  => residual_partition
     procedure :: multiplier => residual_multiplier
     procedure :: unknowns   => residual_unknowns

  end type continuous_residual

  ! The residual of a finer tier composes its coarser tier through its
  ! constructor, and the coarser tier may compose its own:
  !
  !      lumped = continuous_residual(of=lumped_laws, coarser=centre_laws, prolongations=[...])
  !      parts  = continuous_residual(of=parts_laws, coarser=lumped, restrictions=[...])
  !
  ! The discrete image of the finer tier is the image of each tier on
  ! the finer tier's instants and chain, so that every march of it is
  ! predicted along the graded chain of its tiers
  interface continuous_residual
     module procedure create_continuous
     module procedure lagrangian_laws
     module procedure residual_composing_continuous
  end interface continuous_residual

  !-------------------------------------------------------------------!
  ! Type that models the continuous Lagrangian: a scalar, the objective
  ! J and the integrated pairings, each a residual of one condition
  ! paired with its multiplier by the integral over the condition's
  ! manifold: the total virtual work. Its stationarity in a multiplier
  ! is that condition, in the state the adjoint equation, and the
  ! multipliers are the sensitivities of J to their equalities.
  !
  !      L  =  J          +  lambda_r * r  +  lambda * g  +  ...
  !            objective     pairing          pairing
  !
  ! Every condition of a Lagrangian is paired, and a residual and a
  ! Lagrangian are not added. Two pairings on one multiplier are the
  ! pairing of the sum of their laws, lambda r_1 + lambda r_2 =
  ! lambda (r_1 + r_2), so that a law stated in parts by several
  ! Lagrangians, a part reading unknowns declared after the
  ! multiplier, has its rows once. Minimizing a Lagrangian returns the
  ! states and their jets, each multiplier under its name, and the
  ! design and its jet.
  !-------------------------------------------------------------------!

  type :: continuous_lagrangian

     type(integrated_pairing), allocatable :: pair(:)
     type(continuous_field)  , allocatable :: objective

   contains

     procedure :: discretize => lagrangian_discretize
     procedure :: partition  => lagrangian_partition
     procedure :: unknowns   => lagrangian_unknowns

  end type continuous_lagrangian

  ! The sums and the pairing read their arguments by class: an
  ! extension of a Lagrangian, a residual or a discrete Lagrangian
  ! enters as its parent does, and the result is of the parent's type.
  interface operator(+)
     module procedure residual_sum
     module procedure lagrangian_sum
     module procedure objective_sum
     module procedure discrete_sum
  end interface operator(+)

  interface operator(*)
     module procedure paired_term
  end interface operator(*)

  ! The sum of many Lagrangians at once, each pairing copied once
  interface sum
     module procedure lagrangian_sum_of
  end interface sum

  !-------------------------------------------------------------------!
  ! Type that models the equidistribution, a placement of the instants
  ! of a discrete image of L in place of their positions: the count of
  ! the instants of the manifold's image, the instants moved by
  ! minimize until the estimate of the error of the objective is the
  ! same over every step of the chain, the step density proportional to
  ! the local error density to the power 1/(p + 1), p the order of the
  ! step's family.
  !
  !      e(t)       ___/\_______/\___
  !      instants   |  |||  |  |||  |      denser where e(t) is
  !                                         larger
  !
  ! With a tolerance the count is free: the instants are as many as
  ! place the estimate within the tolerance, relative to the size of
  ! the objective, or of the design when the design is free, unless
  ! absolute. With a pool of families, each step's family is chosen
  ! from the pool with the instants (pool_iteration), to the least work
  ! within a tolerance, or to the least error at a work, a number of
  ! solves.
  !-------------------------------------------------------------------!

  type :: equidistribution
     real(dp)                  :: tolerance = 0.0_dp
     logical                   :: absolute  = .false.
     type(family), allocatable :: pool(:)
     integer                   :: work      = 0
     ! the decay rate sigma of the fastest mode, an expression of the
     ! state: with it, a family of the pool is chosen at a step only at
     ! a step length h with h max(sigma, 0) within its interval of
     ! absolute stability, so that n_f >= max(sigma, 0) / s_f
     type(continuous_field), allocatable :: stiffness
     ! the measure by which a family is chosen at a step: lagrangian, the
     ! stationary value of the pool's Lagrangian per unit time,
     ! w_f n_f + lambda a_f n_f^(-p_f), at the steps per unit time n_f
     ! after the stability bound; or accuracy, (1 + 1/p_f) w_f n_f, which
     ! equals it where the accuracy sets n_f and exceeds it by less than
     ! the factor 1 + 1/p_f where the stability does
     character(len=12) :: ranking = 'lagrangian'
  end type equidistribution

  !-------------------------------------------------------------------!
  ! Type that models the discrete residual: a residual discretized,
  ! whose minimization returns its unknowns and their jets, solved at
  ! the design its pins fix, as the discrete minimand is minimized
  !-------------------------------------------------------------------!

  type, extends(discrete_minimand) :: discrete_residual
  end type discrete_residual

  ! The discrete residual of a finer tier, composing its coarser tier
  ! and the maps between them:
  !
  !      R_II = discrete_residual(of=R_h, coarser=P_h, restrictions=[...], prolongations=[...])
  !
  ! and a coarser tier composed of its own, R_III of R_II of R_I, the
  ! graded chain each march of R_III predicts its blocks along
  interface discrete_residual
     module procedure residual_composing
  end interface discrete_residual

  !-------------------------------------------------------------------!
  ! Type that models the discrete Lagrangian: a Lagrangian discretized,
  ! whose minimization returns the states and their jets, the
  ! multipliers, and the design and its jet, minimized over the design
  ! its pins leave free, the instants its placement moves and the
  ! families of its pool; its disagreement with another discretization
  ! estimates the error of the objective
  !-------------------------------------------------------------------!

  type, extends(discrete_minimand) :: discrete_lagrangian
     ! the terms as stated, each with its chain: the sum of two
     ! discrete Lagrangians is the image of all their terms
     type(stated_term)     , allocatable :: stated(:)
     ! the placement of the instants, an equidistribution, minimize
     ! moving them; unallocated, the instants are the image's
     type(equidistribution), allocatable :: placement
   contains
     procedure :: disagreement
     procedure, private :: image_of
     ! The minimization over the instants the placement moves, the
     ! families of its pool and the design the pins leave free
     procedure :: minimize_on_points => lagrangian_minimize_on_points
     procedure :: minimize_on_parts  => lagrangian_minimize_on_parts
     procedure, private :: placement_iteration
     procedure, private :: pool_iteration
  end type discrete_lagrangian

  ! The discrete Lagrangian of a finer tier, composing its coarser tier
  ! and the maps between them, as the discrete residual composes its
  interface discrete_lagrangian
     module procedure lagrangian_composing
  end interface discrete_lagrangian

  !-------------------------------------------------------------------!
  ! Type that models a member of an iteration on a design: a discrete
  ! Lagrangian on one manifold, an iterate of its own or a part of the
  ! join an iterate is, and the iterate whose march solves it
  !-------------------------------------------------------------------!

  type :: design_member
     class(discrete_minimand), pointer :: one     => null()
     integer                           :: iterate = 0
  end type design_member

contains

  !===================================================================!
  ! Creates a term: the equations on a manifold; with inequality, on
  ! the design factor, each equation at most zero. Invalid input: an
  ! equation that is not a scalar field, or one on neither the
  ! manifold nor its parent; an inequality on another part.
  !===================================================================!

  function create_continuous(manifold, equations, inequality) result(this)

    class(continuous_manifold), intent(in)           :: manifold
    type(continuous_field)    , intent(in)           :: equations(:)
    logical                   , intent(in), optional :: inequality
    type(continuous_residual)                        :: this

    integer            :: k
    character(len=250) :: message

    allocate(this % term(1))
    this % term(1) % manifold = manifold
    this % term(1) % equation = equations
    if (present(inequality)) this % term(1) % inequality = inequality
    if (this % term(1) % inequality .and. .not. manifold % is_design_factor()) then
       error stop 'operation_lagrangian: an inequality is a condition on the design factor'
    end if
    do k = 1, size(equations)
       ! a smooth maximum of several components is a scalar
       if (equations(k) % num_components() /= 1 .and. .not. equations(k) % weight > 0.0_dp) then
          write(message,'(a,i0,a,i0)') 'operation_lagrangian: an equation is a scalar field; equation ', &
               & k, ' has components = ', equations(k) % num_components()
          error stop trim(message)
       end if
       if (.not. (manifold % same_support(equations(k) % on) .or. manifold % parent % matches(equations(k) % on))) then
          write(message,'(a,i0,a)') 'operation_lagrangian: equation ', k, ' is a field on neither the &
               &manifold given nor its parent'
          error stop trim(message)
       end if
    end do

  end function create_continuous

  !===================================================================!
  ! Creates the laws of a Lagrangian, its stationarity in its
  ! multipliers: the law of each pairing unpaired, in the order of the
  ! pairings, the laws paired with one multiplier summed in the place
  ! of the first (united_terms), so that the i-th equation of the
  ! physics is the row of the i-th unknown, as in the Lagrangian.
  ! Minimizing them returns the state that minimizing the Lagrangian
  ! returns, without the multipliers and without the adjoint's sweep.
  ! The objective, a function of the state, enters no law.
  !
  !      L = J + lambda r_1 + mu g + lambda r_2  ->  R = [r_1 + r_2, g]
  !===================================================================!

  function lagrangian_laws(L) result(this)

    class(continuous_lagrangian), intent(in) :: L
    type(continuous_residual)                :: this

    type(stated_term), allocatable :: united(:)
    character(len=32), allocatable :: names(:)
    integer                        :: physics, k

    call united_terms(stated_pairs(L % pair), united, physics, names)
    allocate(this % term(size(united)))
    do k = 1, size(united)
       this % term(k) % manifold   = united(k) % manifold
       this % term(k) % equation   = united(k) % equation
       this % term(k) % inequality = united(k) % inequality
    end do

  end function lagrangian_laws

  !===================================================================!
  ! Returns the sum of two residuals: the conditions of both in the
  ! order summed
  !===================================================================!

  function residual_sum(a, b) result(this)

    class(continuous_residual), intent(in) :: a, b
    type(continuous_residual)              :: this

    this % term = [a % term, b % term]

  end function residual_sum

  !===================================================================!
  ! Returns the sum of two Lagrangians: the pairings of both in the
  ! order summed, and the objective of either; two objectives stop the
  ! program
  !===================================================================!

  function lagrangian_sum(a, b) result(this)

    class(continuous_lagrangian), intent(in) :: a, b
    type(continuous_lagrangian)              :: this

    this % pair = [a % pair, b % pair]
    if (allocated(a % objective) .and. allocated(b % objective)) then
       error stop 'operation_lagrangian: one objective enters the Lagrangian'
    end if
    if (allocated(a % objective)) this % objective = a % objective
    if (allocated(b % objective)) this % objective = b % objective

  end function lagrangian_sum

  !===================================================================!
  ! Returns the sum of Lagrangians: the pairings of all in the order
  ! summed, each copied once, and the objective of one of them; two
  ! objectives stop the program. A sum taken a term at a time copies
  ! the pairings before each term again, so that n terms copy the
  ! first n times.
  !
  !      sum([L_1, L_2, L_3])   =   (L_1 + L_2) + L_3
  !===================================================================!

  function lagrangian_sum_of(terms) result(this)

    class(continuous_lagrangian), intent(in) :: terms(:)
    type(continuous_lagrangian)              :: this

    integer :: k, n

    n = 0
    do k = 1, size(terms)
       if (allocated(terms(k) % pair)) n = n + size(terms(k) % pair)
    end do
    allocate(this % pair(n))
    n = 0
    do k = 1, size(terms)
       if (allocated(terms(k) % pair)) then
          this % pair(n + 1:n + size(terms(k) % pair)) = terms(k) % pair
          n = n + size(terms(k) % pair)
       end if
       if (.not. allocated(terms(k) % objective)) cycle
       if (allocated(this % objective)) error stop 'operation_lagrangian: one objective enters the Lagrangian'
       this % objective = terms(k) % objective
    end do

  end function lagrangian_sum_of

  !===================================================================!
  ! Returns the objective added to a Lagrangian, J + lambda * r: a
  ! scalar field, the integral of a function of the state over the
  ! manifold, or the smooth maximum of several. Invalid input: a field
  ! that is neither, or a Lagrangian with an objective already.
  !===================================================================!

  function objective_sum(objective, lagrangian) result(this)

    type(continuous_field)      , intent(in) :: objective
    class(continuous_lagrangian), intent(in) :: lagrangian
    type(continuous_lagrangian)              :: this

    if (.not. objective % is_integral()) then
       error stop 'operation_lagrangian: the objective is the integral of a field over the manifold, or its &
            &smooth maximum'
    end if
    if (objective % num_components() /= 1 .and. .not. objective % weight > 0.0_dp) then
       error stop 'operation_lagrangian: the objective is the integral of a scalar field'
    end if
    if (allocated(lagrangian % objective)) then
       error stop 'operation_lagrangian: one objective enters the Lagrangian'
    end if
    this = lagrangian
    this % objective = objective

  end function objective_sum

  !===================================================================!
  ! Returns the multiplier of a residual of one condition, declared by
  ! its law (operation_pairing): a field on the law's manifold with one
  ! component per equation, an unknown of the Lagrangian it is paired
  ! in, not of the residual, which is unchanged. Invalid input: a
  ! residual of several terms, or the name of one of the law's
  ! unknowns.
  !===================================================================!

  function residual_multiplier(this, name, arguments) result(lambda)

    class(continuous_residual), intent(in)           :: this
    character(len=*)          , intent(in)           :: name
    type(continuous_field)    , intent(in), optional :: arguments(:)
    type(continuous_field)                           :: lambda

    if (size(this % term) /= 1) then
       error stop 'operation_lagrangian: a multiplier is declared by one term; declare it before summing'
    end if
    lambda = this % term(1) % multiplier(name, arguments)

  end function residual_multiplier

  !===================================================================!
  ! Returns the pairing lambda * g, a Lagrangian of one integrated
  ! pairing (operation_pairing): the integral over the residual's
  ! manifold of the multiplier times the equations. The multiplier
  ! joins the unknowns of the Lagrangian; the residual's are unchanged,
  ! and it may be an unknown of another residual, as the adjoint
  ! residual's lambda is. Invalid input: a residual of several terms,
  ! or a pair the integrated pairing refuses.
  !===================================================================!

  function paired_term(lambda, g) result(this)

    type(continuous_field)     , intent(in) :: lambda
    class(continuous_residual) , intent(in) :: g
    type(continuous_lagrangian)             :: this

    if (size(g % term) /= 1) then
       error stop 'operation_lagrangian: a multiplier pairs with one term; pair each term before summing'
    end if
    this % pair = [integrated_pairing(lambda, g % term(1))]

  end function paired_term

  !===================================================================!
  ! Returns the discrete residual: the residual discretized on the
  ! points, the derivatives along time by a chain of families and
  ! along space by a derivative approximation
  !===================================================================!

  recursive function residual_discretize(this, points, time, space) result(image)

    class(continuous_residual)     , intent(in)           :: this
    type(discrete_manifold)        , intent(in)           :: points
    type(chain)                    , intent(in), optional :: time
    class(derivative_approximation), intent(in), optional :: space
    type(discrete_residual)                               :: image

    call discretized(image, stated_laws(this % term, time), points, space)
    ! the coarser tier on the same instants and the same chain, and the
    ! maps between the two
    if (allocated(this % coarser)) then
       select type (coarser => this % coarser)
       type is (continuous_residual)
          allocate(image % coarser, source=coarser % discretize(instants_matched(coarser, points), time))
       class default
          error stop 'operation_lagrangian: the coarser tier of a continuous residual is a continuous residual'
       end select
       image % restrictions  = this % restrictions
       image % prolongations = this % prolongations
    end if

  end function residual_discretize

  !===================================================================!
  ! Returns a residual composing its coarser tier: the laws of, with
  ! the coarser residual whose solution at each block begins its own,
  ! the restrictions of the coarser's fields it does not name, and the
  ! prolongations of its fields the coarser does not name, none where
  ! absent. The coarser tier is discretized with it, on its instants
  ! and its chain; a coarser tier of a region or a design is stated
  ! with its own points, at the discrete level (residual_composing).
  !===================================================================!

  function residual_composing_continuous(of, coarser, restrictions, prolongations) result(this)

    class(continuous_residual), intent(in)           :: of
    class(continuous_residual), intent(in)           :: coarser
    type(restriction)         , intent(in), optional :: restrictions(:)
    type(prolongation)        , intent(in), optional :: prolongations(:)
    type(continuous_residual)                        :: this

    this % term = of % term
    allocate(this % coarser, source=coarser)
    if (present(restrictions)) then
       this % restrictions = restrictions
    else
       allocate(this % restrictions(0))
    end if
    if (present(prolongations)) then
       this % prolongations = prolongations
    else
       allocate(this % prolongations(0))
    end if

  end function residual_composing_continuous

  !===================================================================!
  ! Returns the points of a coarser tier's manifold at the instants of
  ! the finer tier's points: its whole manifold, of time alone,
  ! discretized at as many instants, and those instants set to the
  ! finer's. Invalid input: a coarser tier whose manifold has a region
  ! or a design, whose points the finer's do not imply.
  !===================================================================!

  function instants_matched(coarser, finer) result(image)

    class(continuous_residual), intent(in) :: coarser
    type(discrete_manifold)   , intent(in) :: finer
    type(discrete_manifold)                :: image

    integer :: k

    do k = 1, size(coarser % term)
       if (coarser % term(k) % manifold % part == WHOLE) exit
    end do
    if (k > size(coarser % term)) error stop 'operation_lagrangian: no term states the coarser tier''s equations &
         &on its whole manifold'
    associate (whole => coarser % term(k) % manifold)
      if (whole % with_space .or. whole % with_design .or. .not. whole % with_time) then
         error stop 'operation_lagrangian: a coarser tier of a region or a design is discretized by its own points; &
              &compose it at the discrete level'
      end if
      image = whole % discretize(time=points(finer % num_instants()))
    end associate
    call image % set_instants(finer % instant)

  end function instants_matched

  !===================================================================!
  ! Returns a discrete residual composing its coarser tier: the
  ! residual of, with the coarser minimand whose solution at each block
  ! begins its own, the restrictions of the coarser's fields it does not
  ! name, and the prolongations of its fields the coarser does not name,
  ! none where absent. A march of the result is predicted by the
  ! coarser tier, and by that tier's own coarser one, with no predictor
  ! stated to its minimizer. Invalid input: a residual of an extension
  ! of the discrete residual, whose components the result would drop.
  !===================================================================!

  function residual_composing(of, coarser, restrictions, prolongations) result(image)

    class(discrete_residual), intent(in)           :: of
    class(minimand)         , intent(in)           :: coarser
    type(restriction)       , intent(in), optional :: restrictions(:)
    type(prolongation)      , intent(in), optional :: prolongations(:)
    type(discrete_residual)                        :: image

    select type (of)
    type is (discrete_residual)
       image = of
    class default
       error stop 'operation_lagrangian: a discrete residual composes its coarser tier as a discrete residual'
    end select
    if (allocated(image % coarser)) deallocate(image % coarser)
    allocate(image % coarser, source=coarser)
    if (present(restrictions)) then
       image % restrictions = restrictions
    else
       allocate(image % restrictions(0))
    end if
    if (present(prolongations)) then
       image % prolongations = prolongations
    else
       allocate(image % prolongations(0))
    end if

  end function residual_composing

  !===================================================================!
  ! Returns a discrete Lagrangian composing its coarser tier, as
  ! residual_composing composes a residual's. Invalid input: a
  ! Lagrangian of an extension of the discrete Lagrangian.
  !===================================================================!

  function lagrangian_composing(of, coarser, restrictions, prolongations) result(image)

    class(discrete_lagrangian), intent(in)           :: of
    class(minimand)           , intent(in)           :: coarser
    type(restriction)         , intent(in), optional :: restrictions(:)
    type(prolongation)        , intent(in), optional :: prolongations(:)
    type(discrete_lagrangian)                        :: image

    select type (of)
    type is (discrete_lagrangian)
       image = of
    class default
       error stop 'operation_lagrangian: a discrete Lagrangian composes its coarser tier as a discrete Lagrangian'
    end select
    if (allocated(image % coarser)) deallocate(image % coarser)
    allocate(image % coarser, source=coarser)
    if (present(restrictions)) then
       image % restrictions = restrictions
    else
       allocate(image % restrictions(0))
    end if
    if (present(prolongations)) then
       image % prolongations = prolongations
    else
       allocate(image % prolongations(0))
    end if

  end function lagrangian_composing

  !===================================================================!
  ! Returns the residual on each part of a partition of its manifold
  ! (manifold_partition), the restriction of each term: a law on the
  ! whole manifold is a law on each part; a condition on a face of time,
  ! or on a face of the region along another coordinate than the cuts',
  ! is on that face of each part, and one on a face along the cuts'
  ! coordinate on that face of the part whose end it is; a law on the
  ! region's factor is on each part's region, a condition on the time
  ! factor or an inequality on the design the first part's, stated once,
  ! and a pin of the design every part's (term_restricted). The parts
  ! declare the unknowns of the manifold in its order, so that each
  ! equation reads them on a part as it read them on the whole, the
  ! equation itself unchanged. At each cut the pullback of the later
  ! part makes the field continuous, and the join of the parts' images
  ! balances its flux there (joined_pieces): the parts' rows add to the
  ! whole's.
  !
  !      R on B  ->  R_p on B_p,    sum over p of R_p = R
  !
  ! Invalid input: parts not cut from the manifold of every term; an
  ! equation that integrates over a factor, whose sum over the parts is
  ! not stated; a condition where faces of the region meet.
  !===================================================================!

  function residual_partition(this, parts) result(pieces)

    class(continuous_residual), intent(in)  :: this
    type(continuous_manifold) , intent(in)  :: parts(:)
    type(continuous_residual) , allocatable :: pieces(:)

    type(residual_term), allocatable :: taken(:)
    type(residual_term)              :: t
    integer                          :: p, k
    logical                          :: on_part

    if (size(parts) < 1) error stop 'operation_lagrangian: a partition has one part at least'
    allocate(pieces(size(parts)))
    do p = 1, size(parts)
       allocate(taken(0))
       do k = 1, size(this % term)
          call this % term(k) % restricted(parts(p), p == 1, t, on_part)
          if (on_part) taken = [taken, t]
       end do
       pieces(p) % term = taken
       deallocate(taken)
    end do

  end function residual_partition

  !===================================================================!
  ! Returns the Lagrangian on each part of a partition of its manifold
  ! (manifold_partition): each pairing's law restricted to the part as
  ! a residual's term is (term_restricted), paired with its multiplier
  ! on the part's manifold of the law, of the same declaration, so that
  ! the pairings on one multiplier pair the sum of their laws on each
  ! part as on the whole; and the objective's integral over the part
  ! (objective_restricted). The join of the parts' images adds their
  ! rows at each cut, and its objective is the sum of its parts', the
  ! pieces of one smooth maximum their union's value (joined_objective):
  !
  !      L on B  ->  L_p on B_p,    J = sum over p of J_p
  !===================================================================!

  function lagrangian_partition(this, parts) result(pieces)

    class(continuous_lagrangian), intent(in)  :: this
    type(continuous_manifold)   , intent(in)  :: parts(:)
    type(continuous_lagrangian) , allocatable :: pieces(:)

    type(integrated_pairing), allocatable :: taken(:)
    type(residual_term)                   :: t
    type(continuous_field)                :: lambda
    integer                               :: p, k
    logical                               :: on_part

    if (size(parts) < 1) error stop 'operation_lagrangian: a partition has one part at least'
    allocate(pieces(size(parts)))
    do p = 1, size(parts)
       allocate(taken(0))
       do k = 1, size(this % pair)
          call this % pair(k) % integrand % law % restricted(parts(p), p == 1, t, on_part)
          if (.not. on_part) cycle
          lambda      = this % pair(k) % integrand % multiplier
          lambda % on = t % manifold % identity
          taken = [taken, integrated_pairing(lambda, t)]
       end do
       pieces(p) % pair = taken
       deallocate(taken)
       if (allocated(this % objective)) pieces(p) % objective = objective_restricted(this % objective, parts(p))
    end do

  end function lagrangian_partition

  !===================================================================!
  ! Returns the restriction of an objective to a part of a partition of
  ! its manifold: its integral over the part, or over the part's face
  ! at its instant, the integrand unchanged, so that the parts'
  ! integrals sum to the whole's.
  ! Invalid input: an objective integrated over a factor of a product,
  ! which a part of the region does not cover.
  !===================================================================!

  function objective_restricted(objective, part) result(piece)

    type(continuous_field)   , intent(in) :: objective
    type(continuous_manifold), intent(in) :: part
    type(continuous_field)                :: piece

    type(continuous_manifold) :: face

    piece = objective
    select case (objective % integrated_part)
    case (WHOLE)
       if (.not. objective % integrated_over % matches(part % cut_from)) then
          error stop 'operation_lagrangian: a partition restricts an objective on the manifold it cuts'
       end if
       if (piece % on % matches(part % cut_from)) piece % on = part % identity
       piece % integrated_over = part % identity
    case (TIME_FACE)
       if (.not. objective % integrated_parent % matches(part % cut_from)) then
          error stop 'operation_lagrangian: a partition restricts an objective on the manifold it cuts'
       end if
       face = part % boundary(part % coordinate('t'), objective % integrated_time)
       if (piece % on % matches(part % cut_from)) then
          piece % on = part % identity
       else if (piece % on % matches(objective % integrated_over)) then
          piece % on = face % identity
       end if
       piece % integrated_over   = face % identity
       piece % integrated_parent = part % identity
    case default
       error stop 'operation_lagrangian: a partition restricts an objective integrated over the whole manifold or &
            &over its face at an instant'
    end select

  end function objective_restricted

  !===================================================================!
  ! Returns the unknowns of the residual, read, the state it solves
  ! for, or those its manifold declares that no law reads, not read
  ! (declared_unknowns)
  !===================================================================!

  function residual_unknowns(this, read) result(names)

    class(continuous_residual), intent(in)  :: this
    logical                   , intent(in)  :: read
    character(len=32)         , allocatable :: names(:)

    names = declared_unknowns(stated_laws(this % term), read)

  end function residual_unknowns

  !===================================================================!
  ! Returns the discrete Lagrangian: the Lagrangian discretized on the
  ! points as a residual is, its objective with it, and with placement
  ! its instants placed by the error of the objective (image_of)
  !===================================================================!

  function lagrangian_discretize(this, points, time, space, placement) result(image)

    class(continuous_lagrangian)   , intent(in)           :: this
    type(discrete_manifold)        , intent(in)           :: points
    type(chain)                    , intent(in), optional :: time
    class(derivative_approximation), intent(in), optional :: space
    type(equidistribution)         , intent(in), optional :: placement
    type(discrete_lagrangian)                             :: image

    image % stated = stated_pairs(this % pair, time)
    if (allocated(this % objective)) image % objective = this % objective
    call image % image_of(points, space, placement)

  end function lagrangian_discretize

  !===================================================================!
  ! Returns the sum of two discrete Lagrangians on one manifold: the
  ! image of the terms of both in the order summed, each law with its
  ! own chain, the i-th law of the physics the row of the i-th unknown
  ! (united_terms). The points, the approximation along space and the
  ! placement are those of the first; the second shares them, and at
  ! most one states the objective. On the points of two manifolds, or
  ! where either is a join, the sum is their join (joined_lagrangian).
  !
  !      L1_h + L2_h + Lc_h       the laws of u1, u2 and f in that order
  !      L_T,h + L_B,h            the join of the parts on T_h and B_h
  !===================================================================!

  recursive function discrete_sum(a, b) result(this)

    class(discrete_lagrangian), intent(in) :: a, b
    type(discrete_lagrangian)              :: this

    integer :: k

    if (allocated(a % parts) .or. allocated(b % parts) .or. .not. a % points % identity % matches(b % points % identity)) then
       call part_added(this, a)
       call part_added(this, b)
       call this % joined_checked()
       return
    end if
    if (a % points % num_instants() /= b % points % num_instants()) then
       error stop 'operation_lagrangian: discrete Lagrangians are summed on the points of one manifold'
    end if
    if (any([(a % points % instant(k) /= b % points % instant(k), k = 1, a % points % num_instants())]) .or. &
         & (allocated(a % differences) .neqv. allocated(b % differences)) .or. allocated(b % placement)) then
       error stop 'operation_lagrangian: discrete Lagrangians are summed at the instants and with the approximation &
            &along space and the placement of the first'
    end if
    if (allocated(a % objective) .and. allocated(b % objective)) then
       error stop 'operation_lagrangian: one objective enters the Lagrangian'
    end if
    this % stated = [a % stated, b % stated]
    if (allocated(a % objective)) this % objective = a % objective
    if (allocated(b % objective)) this % objective = b % objective
    if (allocated(a % placement)) then
       call this % image_of(a % points, a % differences, a % placement)
    else
       call this % image_of(a % points, a % differences)
    end if

  end function discrete_sum

  !===================================================================!
  ! Returns the join of discrete Lagrangians on manifolds of one time,
  ! in the order of the terms: the terms on the points of one manifold
  ! summed into one part, a join entering by its parts. Of one term,
  ! the join of that term alone. Every part is at the instants and on
  ! the chain of blocks of the first, and reads its design.
  !
  !      [L_T,h, L_B,h]    the join of the parts on T_h and on B_h
  !===================================================================!

  function joined_discrete_lagrangians(terms) result(this)

    class(discrete_lagrangian), intent(in) :: terms(:)
    type(discrete_lagrangian)              :: this

    integer :: k

    if (size(terms) == 0) error stop 'operation_lagrangian: a join has one part at least'
    do k = 1, size(terms)
       call part_added(this, terms(k))
    end do
    call this % joined_checked()

  end function joined_discrete_lagrangians

  !===================================================================!
  ! Returns the join of the pieces of a Lagrangian on the parts of a
  ! partition (lagrangian_partition), each discretized on the image of
  ! its part (discrete_partition) by the chain and the method given:
  ! the assembly of the parts, whose rows the join adds at each cut and
  ! whose objectives it sums
  !
  !      L_h = [L_1,h, ..., L_P,h],   L_p,h = L_p % discretize(B_p,h)
  !===================================================================!

  function joined_lagrangian_pieces(pieces, images, time, space) result(this)

    type(continuous_lagrangian)    , intent(in)           :: pieces(:)
    type(discrete_manifold)        , intent(in)           :: images(:)
    type(chain)                    , intent(in), optional :: time
    class(derivative_approximation), intent(in), optional :: space
    type(discrete_lagrangian)                             :: this

    type(discrete_lagrangian), allocatable :: parts(:)
    integer                                :: p

    if (size(pieces) /= size(images)) then
       error stop 'operation_lagrangian: the pieces of a partition are discretized on one image each'
    end if
    allocate(parts(size(pieces)))
    do p = 1, size(pieces)
       parts(p) = pieces(p) % discretize(images(p), time, space)
    end do
    this = joined_discrete_lagrangians(parts)

  end function joined_lagrangian_pieces

  !===================================================================!
  ! Returns the join of discrete residuals on manifolds of one time, in
  ! the order of the terms, one on the points of each manifold, a join
  ! entering by its parts
  !
  !      [R_T,h, R_B,h]    the join of the parts on T_h and on B_h
  !===================================================================!

  function joined_discrete(terms) result(this)

    class(discrete_residual), intent(in) :: terms(:)
    type(discrete_residual)              :: this

    integer :: k

    if (size(terms) == 0) error stop 'operation_lagrangian: a join has one part at least'
    do k = 1, size(terms)
       call part_added(this, terms(k))
    end do
    call this % joined_checked()

  end function joined_discrete

  !===================================================================!
  ! Returns the join of the pieces of a residual on the parts of a
  ! partition (residual_partition), each discretized on the image of
  ! its part (discrete_partition) by the chain and the method given:
  ! the assembly of the parts, whose rows the join adds at each cut
  !
  !      R_h = [R_1,h, ..., R_P,h],   R_p,h = R_p % discretize(B_p,h)
  !===================================================================!

  function joined_pieces(pieces, images, time, space) result(this)

    type(continuous_residual)      , intent(in)           :: pieces(:)
    type(discrete_manifold)        , intent(in)           :: images(:)
    type(chain)                    , intent(in), optional :: time
    class(derivative_approximation), intent(in), optional :: space
    type(discrete_residual)                               :: this

    type(discrete_residual), allocatable :: parts(:)
    integer                              :: p

    if (size(pieces) /= size(images)) then
       error stop 'operation_lagrangian: the pieces of a partition are discretized on one image each'
    end if
    allocate(parts(size(pieces)))
    do p = 1, size(pieces)
       parts(p) = pieces(p) % discretize(images(p), time, space)
    end do
    this = joined_discrete(parts)

  end function joined_pieces

  !===================================================================!
  ! Adds a discretization to a join: a part of its own after the
  ! others, or, a discrete Lagrangian on the points of a part's
  ! manifold, summed into that part by their terms as stated; a join
  ! enters by its parts. Each part is stored as a discrete Lagrangian,
  ! its terms as stated those of a discrete Lagrangian added, none
  ! those of a discrete residual, whose march in the join is the
  ! discretization's either way.
  !===================================================================!

  recursive subroutine part_added(join, term)

    class(discrete_minimand)  , intent(inout) :: join
    class(discrete_minimand)  , intent(in)    :: term

    class(minimand), allocatable :: previous(:)
    type(discrete_lagrangian)    :: one
    integer                      :: p, n

    if (allocated(term % parts)) then
       select type (inner => term % parts)
       type is (discrete_lagrangian)
          do p = 1, size(inner)
             call part_added(join, inner(p))
          end do
       end select
       return
    end if
    ! the term's discretization, and its terms as stated where it is a
    ! discrete Lagrangian
    one % discrete_minimand = term
    select type (term)
    class is (discrete_lagrangian)
       if (allocated(term % stated)) one % stated = term % stated
    end select
    n = 0
    if (allocated(join % parts)) n = size(join % parts)
    ! on the points of a part's manifold, summed into that part
    if (n > 0) then
       select type (old => join % parts)
       type is (discrete_lagrangian)
          do p = 1, n
             if (.not. old(p) % points % identity % matches(one % points % identity)) cycle
             if (.not. (allocated(old(p) % stated) .and. allocated(one % stated))) then
                error stop 'operation_lagrangian: a join has one discrete residual on the points of each manifold'
             end if
             old(p) = discrete_sum(old(p), one)
             return
          end do
       end select
    end if
    ! otherwise a part of its own after the others
    call move_alloc(join % parts, previous)
    allocate(discrete_lagrangian :: join % parts(n + 1))
    select type (grown => join % parts)
    type is (discrete_lagrangian)
       if (n > 0) then
          select type (previous)
          type is (discrete_lagrangian)
             grown(1:n) = previous
          end select
       end if
       grown(n + 1) = one
    end select

  end subroutine part_added

  !===================================================================!
  ! Sets the image of the terms stated on the points: discretized where
  ! the laws state a law for every unknown they read, one equation per
  ! unknown read; otherwise the points, the approximation along space
  ! and the placement alone, the laws formed in a sum that states the
  ! others. Invalid input: a placement of the instants of laws of
  ! several chains, on a manifold without time, or of a Lagrangian
  ! without an objective.
  !===================================================================!

  subroutine image_of(this, points, space, placement)

    class(discrete_lagrangian)     , intent(inout)        :: this
    type(discrete_manifold)        , intent(in)           :: points
    class(derivative_approximation), intent(in), optional :: space
    type(equidistribution)         , intent(in), optional :: placement

    type(stated_term)     , allocatable :: stated(:), term(:)
    type(continuous_field), allocatable :: objective
    character(len=32)     , allocatable :: names(:)
    logical               , allocatable :: reads(:)
    integer                             :: physics, nf

    stated = this % stated
    if (allocated(this % objective)) objective = this % objective
    call united_terms(stated, term, physics, names)
    if (physics > 0) then
       call read_unknowns(term, physics, reads, nf, objective)
       if (nf <= size(reads) .and. size(term(physics) % equation) < nf) then
          this % points = points
          if (present(space)) allocate(this % differences, source=space)
          if (present(placement)) this % placement = placement
          this % over_images = identity(1, everywhere=.true.)
          return
       end if
    end if
    call discretized(this, stated, points, space, objective)

    ! the placement, of the instants of laws of one chain, by the error
    ! of the objective
    if (present(placement)) then
       if (allocated(this % unknown_schemes)) then
          error stop 'operation_lagrangian: an equidistribution places the instants of laws of one chain'
       end if
       if (.not. this % with_chain) then
          error stop 'operation_lagrangian: an equidistribution places instants; the manifold has no time'
       end if
       if (.not. allocated(this % objective)) then
          error stop 'operation_lagrangian: an equidistribution places the instants by the error of the objective; &
               &the Lagrangian has none'
       end if
       this % placement = placement
    end if

  end subroutine image_of

  !===================================================================!
  ! Returns the unknowns of the state of the Lagrangian, read, those
  ! its laws and its objective read, or those its manifold declares
  ! that none reads, not read (declared_unknowns); its multipliers and
  ! its design are its unknowns as well, written in its formula
  !===================================================================!

  function lagrangian_unknowns(this, read) result(names)

    class(continuous_lagrangian), intent(in)  :: this
    logical                     , intent(in)  :: read
    character(len=32)           , allocatable :: names(:)

    if (allocated(this % objective)) then
       names = declared_unknowns(stated_pairs(this % pair), read, this % objective)
    else
       names = declared_unknowns(stated_pairs(this % pair), read)
    end if

  end function lagrangian_unknowns

  !===================================================================!
  ! Minimizes the discrete Lagrangian on the points of its manifold,
  ! the march as stated: over the instants its placement moves, and
  ! over the design its pins leave free, at the design where dJ/ds = 0
  ! along the free coordinates, the stationarity of L_h in the design
  ! once the pins that would fix them are removed.
  !
  !      a placement         placement_iteration
  !      every coordinate    zero_at_design
  !        pinned
  !      a free coordinate   design_iteration, Newton's iteration on s
  !        or an inequality
  !
  ! Free design. The design is found by Newton's iteration on s from
  ! the value the manifold states, each iterate the zero with the
  ! design prescribed there, the gradient -kappa and the hessian
  ! -dkappa/ds from the expansion of order one along each design
  ! coordinate: the reduced-space method.
  !
  !      s_(n+1) = s_n - H^(-1) g,    g = dJ/ds = -kappa,
  !                                   H = -dkappa/ds
  !
  ! The iteration ends where |dJ/ds| is below the tolerance of the
  ! design times the larger of one and its first value, and the
  ! solution is the zero at that design. A free design requires an
  ! objective, the equations paired with their multiplier, and the
  ! expansion of order one along each design coordinate.
  !
  ! The stop. The discrete minimizer by states the tolerance of the
  ! design and the most iterates, 1e-10 and 50 where by is absent or
  ! does not state them. An iteration that reaches the most iterates
  ! unconverged stops the program, or, with converged present, returns
  ! it false with the last design accepted: the solution is the zero at
  ! that design, and the multipliers are those of the design there, by
  ! least squares on the inequalities active in its step. They are not
  ! the rates of J, which the multipliers are at a stationary point
  ! alone. The conditions reached are printed with the iteration.
  !
  !      reached           converged present   converged absent
  !      the tolerance     true                the solution
  !      the most          false, the last     the program stops
  !        iterates          design accepted
  !
  ! Under inequalities c(s) <= 0 on the design factor, each step is the
  ! minimizer of the quadratic model of J under the inequalities
  ! linearized at the iterate, c + A d <= 0, with their multipliers mu,
  ! nonnegative and zero where an inequality is not active. The
  ! multipliers are returned under the inequality's name, those of the
  ! design returned: the stationarity of L = J + mu . c in the design
  ! there, by least squares on the inequalities active in the step.
  ! The iteration ends where the conditions of Karush, Kuhn and Tucker
  ! are met at the design and the multipliers it returns:
  !
  !      stationarity      |dJ/ds + A^T mu| below the same tolerance
  !      feasibility       no inequality above 1e-12 of its scale
  !      sign              every mu_k |A_k| above minus that tolerance
  !      complementarity   every |mu_k c_k| below the tolerance of J
  !
  ! A product mu_k c_k is a part of L - J, so that it is a quantity of
  ! J. Its tolerance is the tolerance of the design times the larger
  ! of one and |J| at the first iterate, as the tolerance of the
  ! stationarity is that times the larger of one and its first value.
  ! mu_k |A_k| is the part of the stationarity the multiplier makes, so
  ! that a negative multiplier smaller than the stationarity's
  ! tolerance in it is zero to the precision of the stationarity.
  !
  ! Pins. An equality on the design pins design coordinates at the
  ! values the manifold states, nu_k - nu_k0 = 0. The step is along
  ! the free coordinates alone: a pinned one has a zero gradient, the
  ! unit row and column in the hessian, and a zero column in A. The
  ! multiplier of each pin is returned under its name, the stationarity
  ! of L in its coordinate, minus the rate of the least J along nu_k0,
  ! the free coordinates found again at each value:
  !
  !      lambda_k = -(dJ/dnu_k + (A^T mu)_k)
  !
  ! With every coordinate pinned the iteration ends at its first
  ! iterate, where each inequality is met with mu = 0.
  !
  ! An inequality on a functional of the state (an integral or a smooth
  ! maximum over the manifold) has its value and its gradient from the
  ! expansion of the state, and enters the reverse sweep times its
  ! multiplier of the step before: the hessian of the model is that of
  ! the Lagrangian J + mu . c. The merit of an iterate is J plus each
  ! violation times its penalty, at least twice the inequality's own
  ! multiplier, the mean of its last value and twice the multiplier
  ! (the minimizer's design_penalty, PENALTY_AVERAGED, Powell's), so
  ! that a multiplier inflated by a shifted step leaves no penalty
  ! whose curvature of the inequality the model omits, zero while it
  ! has not been active (the next step's linearization then restores
  ! it): the inequalities are of their own units, and one penalty of
  ! the largest multiplier weighed the rotor's smooth maximum of the
  ! stress, of multiplier 0.04, by the 34.6 of its bounds on the
  ! thickness.
  !
  !      merit = J + p_1 max(0, c_1) + p_2 max(0, c_2) + ...,
  !              p_j >= 2 mu_j
  !
  ! A step that does not decrease the merit by a tenth of the decrease
  ! its model predicts is taken again from the design before it, at
  ! most half as long (the minimizer's design_refusal,
  ! REFUSAL_BY_RADIUS; by REFUSAL_BY_SHIFT, the hessian also shifted by
  ! sigma times the identity, sigma raised fourfold from at least
  ! |dJ/ds| / (0.1 max(1, |s|))), and with each violated inequality
  ! linearized to remove a quarter of the fraction of its violation the
  ! step before removed, c + A d <= (1 - theta) c; the shift does not
  ! shorten a step its active inequalities fix. A hessian that is not
  ! positive definite is shifted from that value too, and the shift
  ! falls and theta rises fourfold, to one, after a step that decreases
  ! the merit by more than three quarters of its prediction. A positive
  ! definite hessian whose steps all decrease the merit is never
  ! shifted, and theta is one. Where no step meets the inequalities
  ! linearized, theta is quartered for that step, three times, and then
  ! zero: each violated inequality is then required only not to grow,
  ! which the null step meets.
  !===================================================================!

  recursive subroutine lagrangian_minimize_on_points(this, estimate, solution, checkpoint, snapshots, by, converged)

    class(discrete_lagrangian), intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimate
    type(discrete_field)      , intent(out)           :: solution
    integer                   , intent(in) , optional :: checkpoint, snapshots
    type(discrete_minimizer)  , intent(in) , optional :: by
    logical                   , intent(out), optional :: converged

    type(discrete_minimand) :: iterate(1)
    type(discrete_field)    :: estimates(1), solutions(1)

    if (present(converged)) converged = .true.
    if (allocated(this % placement)) then
       call this % placement_iteration(estimate, solution, checkpoint, snapshots, by=by)
       return
    end if
    if (.not. this % seeks_design()) then
       call this % zero_at_design(estimate, solution, checkpoint, snapshots, converged=converged, by=by)
       return
    end if
    if (.not. (this % with_adjoint .and. (allocated(this % objective) .or. this % constrained_design()))) then
       error stop 'operation_lagrangian: a design coordinate that no pin fixes is free, and is found where &
            &dJ/ds = 0, which requires an objective or a law on the design, and the equations paired with &
            &their multiplier'
    end if
    iterate(1) = this % discrete_minimand
    ! the estimate in an array of its own: a constructor passed straight
    ! as an argument is a temporary the compiler in use mishandles
    estimates(1) = estimate
    call design_iteration(iterate, estimates, solutions, checkpoint, snapshots, by=by, converged=converged)
    solution = solutions(1)

  end subroutine lagrangian_minimize_on_points

  !===================================================================!
  ! Minimizes a join of discrete Lagrangians on the points of its
  ! parts, the march as stated: where a design coordinate is fixed by
  ! the pin of no part, or a part states a law that constrains the
  ! design, the design is found by the iteration on it, each part a
  ! member (design_iteration); otherwise the join is solved at the
  ! design its pins state, the image's own minimization. Invalid input:
  ! a part with a placement, which would move its instants.
  !===================================================================!

  recursive subroutine lagrangian_minimize_on_parts(this, estimates, solutions, by, converged)

    class(discrete_lagrangian), intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimates(:)
    type(discrete_field)      , intent(out)           :: solutions(:)
    type(discrete_minimizer)  , intent(in) , optional :: by
    logical                   , intent(out), optional :: converged

    type(discrete_minimand) :: iterates(1)
    integer                 :: p

    select type (parts => this % parts)
    type is (discrete_lagrangian)
       do p = 1, size(parts)
          if (allocated(parts(p) % placement)) then
             error stop 'operation_lagrangian: a join is solved at the instants of its parts, which no placement moves'
          end if
       end do
    end select
    if (.not. this % seeks_design()) then
       call this % discrete_minimand % minimize_on_parts(estimates, solutions, by, converged)
       return
    end if

    ! a design coordinate that a pin of no part fixes, or a law on the
    ! design: the iteration on the design, each part a member of it
    iterates(1) = this % discrete_minimand
    call design_iteration(iterates, estimates, solutions, by=by, converged=converged)

  end subroutine lagrangian_minimize_on_parts

  !===================================================================!
  ! Minimizes by the rounds of an equidistribution. Each round solves
  ! the Lagrangian on the instants as they stand (the design free, from
  ! the design the round before found) and estimates the error of the
  ! objective step by step, eta_k, by the disagreement along time.
  ! A = |eta_1| + |eta_2| + ... is the measure the placement lowers;
  ! the uncertainty of the estimate is the difference of
  ! eta_1 + eta_2 + ... from J+(Q+) - J(Q), Q+ the solution of the
  ! enrichment on the same instants. With the design free, the measure
  ! is that of the error of the design found, its part of each step and
  ! its uncertainty by design_disagreement, in place of eta_k.
  !
  !      solve on the instants --> eta_k --> A --> place the instants
  !        ^                                            |
  !        +--------------------------------------------+
  !
  ! At a count of instants the rounds place them again
  ! (placement_instants), each solving from the solution's values at
  ! the same points, until a round does not lower A (rejected, the
  ! round before taken) or lowers it by less than the uncertainty
  ! (taken): the placement at that count is then settled.
  !
  ! To a tolerance the settled placement is returned, met, where its A
  ! is within the tolerance times the scale: the sum of |w f| over the
  ! nodes for the objective, |J| on a face, the norm of the design for
  ! the design, one when absolute. Otherwise the count of steps is
  ! raised to the one at which A, falling as the steps to the power -r,
  ! would meet the tolerance, at least by one, r the lowest order of
  ! the chain's families until two counts observe the order themselves;
  !
  !      steps' = max(steps + 1, ceil(steps (A / (tol scale))^(1/r)))
  !
  ! the chain is extended to it (chain % extension), the instants
  ! placed at that count, and the next round solves from the solution's
  ! values interpolated along time. A settled A that does not fall
  ! below that of the count before returns the count before, and one
  ! within the uncertainty of the estimate is returned: the outcome is
  ! unmet, the refinement no longer resolved by the estimate.
  !
  ! A density zero over every step returns the placement. No stop is a
  ! chosen number. Invalid input: a checkpoint or snapshot schedule,
  ! under which the stages of the steps are not retained.
  !===================================================================!

  recursive subroutine placement_iteration(this, estimate, solution, checkpoint, snapshots, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discrete_lagrangian), intent(in)           :: this
    type(discrete_field)      , intent(in)           :: estimate
    type(discrete_field)      , intent(out)          :: solution
    integer                   , intent(in), optional :: checkpoint, snapshots

    type(discrete_lagrangian)      :: iterate
    type(discrete_minimand)        :: plus
    type(discrete_field)           :: start, trial, enriched, at_points, settled, objective_field
    type(equidistribution)         :: placement
    real(dp), allocatable          :: eta(:), goal(:), accepted_goal(:), position(:), total(:), total_plus(:)
    real(dp), allocatable          :: gradient(:,:,:), partial(:,:), slope(:), slope_plus(:), shift(:), density(:)
    character(len=32), allocatable :: names(:)
    real(dp)                       :: measure, measure_before, accepted, uncertainty, accepted_uncertainty, scale, accepted_scale
    real(dp)                       :: settled_measure, signed, rate
    integer                        :: round, rounds, nf, i, nd, b, count, settled_count
    logical                        :: free, taken

    if (present(checkpoint) .or. present(snapshots)) then
       error stop 'operation_lagrangian: an equidistribution reads the stages of every step, which a checkpoint or &
            &snapshot schedule does not retain'
    end if
    iterate = this
    placement = iterate % placement
    deallocate(iterate % placement)
    if (allocated(placement % pool)) then
       call iterate % pool_iteration(placement, estimate, solution, by=by)
       return
    end if
    if (placement % work > 0) then
       error stop 'operation_lagrangian: the least error at a work is chosen with a pool of families'
    end if
    free  = iterate % free_design()
    nf    = iterate % manifold % num_unknowns
    allocate(names(nf))
    names = iterate % manifold % unknown_name(1:nf)
    ! the order A falls at with the count of steps until two counts
    ! observe one: the lowest of the chain's families
    rate = real(huge(1), dp)
    do b = 1, iterate % schemes % num_blocks()
       rate = min(rate, real(iterate % schemes % scheme(b) % accuracy(), dp))
    end do
    start = estimate
    settled_count = 0
    round  = 0
    rounds = 0
    measure_before = huge(1.0_dp)
    do
       round  = round + 1
       rounds = rounds + 1
       count  = iterate % points % num_instants()
       call iterate % minimize(start, trial, by=by)
       eta    = iterate % time_disagreement(trial, by=by)
       signed = sum(eta)
       ! the enrichment solved on the same instants, at the design found
       plus = iterate % discrete_minimand
       select type (on => trial % on)
       type is (discrete_manifold)
          plus % points = on
       end select
       plus % schemes      = iterate % chain_of_enrichment()
       plus % with_adjoint = .false.
       at_points = discrete_field(plus % points, trial % value(:, 1:nf), names)
       call plus % zero_at_design(at_points, enriched, by=by)
       objective_field = iterate % objective % at(trial)
       total           = objective_field % value(1, :)
       objective_field = plus % objective % at(enriched)
       total_plus      = objective_field % value(1, :)
       if (free) then
          nd = size(plus % points % expansion % at)
          slope      = [(total(1 + plus % points % expansion % column(i, 1)), i = 1, nd)]
          slope_plus = [(total_plus(1 + plus % points % expansion % column(i, 1)), i = 1, nd)]
          call iterate % design_disagreement(trial, slope, slope_plus, goal, uncertainty, shift, by=by)
          if (verbosity >= 1) print '(a, i0, a, *(es12.4))', 'placement round ', rounds, &
               & ': nu* - nu_h estimated ', shift
          scale = norm2(plus % points % expansion % at)
       else
          goal = abs(eta)
          uncertainty = abs(signed - (total_plus(1) - total(1)))
          if (iterate % objective % integrated_part == TIME_FACE .or. iterate % objective % weight > 0.0_dp) then
             scale = abs(total(1))
          else
             call iterate % objective % differential(trial, gradient, partial, density)
             scale = stepwise_scale(trial % node_weight, density, trial % node_position, plus % points % instant)
          end if
       end if
       if (placement % absolute) scale = 1.0_dp
       measure = sum(goal)
       if (verbosity >= 1) print '(a, i0, a, i0, a, es12.4, a, es12.4, a, es12.4, a, es10.2)', 'placement round ', &
            & rounds, ': instants ', count, '  measure ', measure, '  sum eta ', signed, '  J+(Q+) - J ', &
            & total_plus(1) - total(1), '  uncertainty ', uncertainty

       ! at the count: the round taken, or the round before
       taken = round == 1 .or. measure < measure_before
       if (taken) then
          solution = trial
          accepted = measure
          accepted_goal = goal
          accepted_uncertainty = uncertainty
          accepted_scale = scale
       end if
       if (taken .and. .not. (round > 1 .and. measure_before - measure < accepted_uncertainty)) then
          measure_before = measure
          position = iterate % placement_instants(solution, accepted_goal, count)
          if (size(position) == 0) then
             if (verbosity >= 1) print '(a)', 'placement: the estimate is zero over every step'
             exit
          end if
          call place(position)
          cycle
       end if

       ! the placement at the count settled
       if (placement % tolerance <= 0.0_dp) exit
       if (settled_count > 0) then
          if (accepted >= settled_measure) then
             solution = settled
             if (verbosity >= 1) print '(a)', 'placement unmet: the refinement does not lower the measure; the &
                  &count before returned'
             exit
          end if
          rate = log(settled_measure / accepted) / log(real(count - 1, dp) / real(settled_count - 1, dp))
       end if
       if (accepted <= placement % tolerance * accepted_scale) then
          if (verbosity >= 1) print '(a)', 'placement met: the measure is within the tolerance'
          exit
       end if
       if (accepted <= accepted_uncertainty) then
          if (verbosity >= 1) print '(a)', 'placement unmet: the measure is within the uncertainty of the estimate'
          exit
       end if
       settled         = solution
       settled_measure = accepted
       settled_count   = count
       count = 1 + max(count, ceiling(real(count - 1, dp) * (accepted / (placement % tolerance * accepted_scale)) &
            & **(1.0_dp / rate)))
       position = iterate % placement_instants(solution, accepted_goal, count)
       if (size(position) == 0) then
          if (verbosity >= 1) print '(a)', 'placement: the estimate is zero over every step'
          exit
       end if
       call place(position)
       round = 0
       measure_before = huge(1.0_dp)
    end do

  contains

    !-----------------------------------------------------------------!
    ! Sets the instants placed at their count, the chain extended to
    ! it, and the next estimate the solution's values along time there
    !-----------------------------------------------------------------!

    subroutine place(t)

      real(dp), intent(in) :: t(:)

      select type (on => solution % on)
      type is (discrete_manifold)
         iterate % points = on
      end select
      if (size(t) /= iterate % points % num_instants()) iterate % schemes = iterate % schemes % extension(size(t))
      call iterate % points % set_instants(t)
      start = discrete_field(iterate % points, values_along(solution, iterate % points), names)

    end subroutine place

    !-----------------------------------------------------------------!
    ! Returns the unknowns of a field on the points of another manifold
    ! of the same cells, at its instants t, linear along time between
    ! the field's instants s
    !
    !      v(t_j) = (1 - w) field(s_k) + w field(s_(k+1)),
    !      w = (t_j - s_k) / (s_(k+1) - s_k)
    !-----------------------------------------------------------------!

    function values_along(field, to) result(v)

      type(discrete_field)   , intent(in) :: field
      type(discrete_manifold), intent(in) :: to
      real(dp), allocatable               :: v(:,:)

      real(dp), allocatable :: s(:), t(:)
      integer , allocatable :: point(:,:)
      real(dp)              :: w
      integer               :: j, k, c, ncells

      ! the field's point of each cell at each instant
      select type (on => field % on)
      type is (discrete_manifold)
         s = on % instant
         ncells = on % num_cells()
         point = reshape([((on % point_of(k, c), c = 1, ncells), k = 1, size(s))], [ncells, size(s)])
      end select
      t = to % instant
      allocate(v(to % num_points(), nf))
      k = 1
      do j = 1, size(t)
         do while (k < size(s) - 1 .and. s(k + 1) < t(j))
            k = k + 1
         end do
         w = (t(j) - s(k)) / (s(k + 1) - s(k))
         do c = 1, ncells
            v(to % point_of(j, c), :) = (1.0_dp - w) * field % value(point(c, k), 1:nf) &
                 & + w * field % value(point(c, k + 1), 1:nf)
         end do
      end do

    end function values_along

  end subroutine placement_iteration

  !===================================================================!
  ! Minimizes by the choice of each step's family from a pool, with
  ! the instants.
  !
  ! The design and the stationarity. The design of the discrete image
  ! along time is s = (t_2 .. t_(N-1), c_(k,f)), the instants and at
  ! each step the weight of each family of the pool; its Lagrangian L_s
  ! is the work with the error of J within the tolerance, or the error
  ! with the work within a work, and its stationarity places the
  ! instants and chooses the family of each step at a multiplier lambda
  ! (family_pool).
  !
  ! The error of every family at every step. J does not depend on s,
  ! so every derivative of J_h along s is minus that of J - J_h, and
  ! the error of a design s is E(s0) - (J_h(s) - J_h(s0)) from any base
  ! s0. The base family (of one step, of the highest order in the pool)
  ! is solved on the instants, pinned, and the derivatives of the pins'
  ! multipliers along three colours give the curvature of J_h, and with
  ! it the error of each of its steps (curvature_errors), and its
  ! uncertainty, the residual of the curvature's sum over the steps.
  ! The change of J_h were step k's family that of a chain of f, the
  ! disagreement with that chain, is the derivative along c_(k,f) to
  ! first order, so that e_k(f) = e_k(base) less it. The errors of a
  ! family reach as far below the base family's as the curvature
  ! resolves the base family's own.
  !
  ! The rounds. Each round solves the base family on the instants as
  ! they stand, measures the error and the work of the present design,
  ! and places the instants and chooses the families by the conditions
  ! above.
  !
  !      solve the base family, pinned --> e_k(f) of every family
  !        ^                                        |
  !        |                                        v
  !      place the instants and the   <-- measure the design, then
  !      families at lambda               lambda by pool_choice
  !
  ! The step control is that of the design's own iteration: the merit
  ! of a design is its work plus its error beyond the tolerance times
  ! the penalty, at least twice the multiplier lambda; a design whose
  ! merit falls by less than a tenth of the fall the model of the
  ! design accepted before it predicted (its error density over each
  ! step times the step to the power p + 1), or on which the base
  ! family does not converge, is refused, and the design halfway to it
  ! in the logarithm of the step density is measured in its place.
  !
  ! The end. The rounds end where a design placed is one measured
  ! before, where the design meets the tolerance and the placement does
  ! not lower its work, where a design solved fails the tolerance after
  ! one that met it, or where the design halfway has the count of the
  ! design accepted. The design returned is, of those measured, the one
  ! of least work that met the tolerance, or of least error where none
  ! did, solved with its own families from the base family's values,
  ! the user's expansion along the design restored; its error is
  ! E(base) - (J_h - J_h(base)). Invalid input: a free design, a pool
  ! without a family of one step, a chain of other than one block per
  ! instant, fewer than four instants.
  !===================================================================!

  subroutine pool_iteration(this, placement, estimate, solution, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discrete_lagrangian), intent(in)           :: this
    type(equidistribution)    , intent(in)           :: placement
    type(discrete_field)      , intent(in)           :: estimate
    type(discrete_field)      , intent(out)          :: solution

    ! a design of the rounds: its instants and chain, its solves, and
    ! its error by the errors of the round that measured it
    type :: design_record
       real(dp)   , allocatable :: instants(:)
       type(chain)              :: schemes
       integer                  :: work = 0
       real(dp)                 :: error = 0.0_dp
       logical                  :: met = .false.
       real(dp)                 :: tolerance = 0.0_dp
    end type design_record

    type(discrete_minimand)          :: iterate, base_residual
    type(discrete_field)             :: start, base_solution, objective_field, accepted_solution
    type(design_record), allocatable :: designs(:)
    type(family_pool)                :: measured
    type(expansion)                  :: original
    type(family)                     :: base
    type(chain)                      :: proposed_schemes

    real(dp), allocatable          :: e_base(:), eta(:), gradient(:,:,:), partial(:,:), density(:)
    type(discrete_field)           :: sigma_field
    real(dp), allocatable          :: proposed(:), accepted_t(:), accepted_e(:,:)
    integer , allocatable          :: proposed_family(:)
    character(len=32), allocatable :: names(:)
    real(dp)                       :: scale, tol, error_current, j_base, j_final, uncertainty, lambda, penalty, predicted, decrease
    integer                        :: nf, top, g, n, k, round, returned, level, accepted
    logical                        :: converged, refused, at_work

    if (this % free_design()) then
       error stop 'operation_lagrangian: a pool of families is chosen for a design fixed by an equality'
    end if
    if ((placement % tolerance > 0.0_dp) .eqv. (placement % work > 0)) then
       error stop 'operation_lagrangian: a pool of families is chosen to a tolerance on the error of J or at a work, &
            &a number of solves, one of the two'
    end if
    at_work = placement % work > 0
    if (.not. allocated(this % objective)) then
       error stop 'operation_lagrangian: a pool of families is chosen by the error of the objective; the residual &
            &has none'
    end if
    if (.not. this % with_adjoint) then
       error stop 'operation_lagrangian: a pool of families reads the multipliers of the pins of the instants; the &
            &equations are paired with their multiplier'
    end if
    iterate = this % discrete_minimand
    nf   = iterate % manifold % num_unknowns
    top  = iterate % rule % top_degree(nf)
    allocate(names(nf))
    names = iterate % manifold % unknown_name(1:nf)
    ! the pool, and its base family: of one step, the highest order, the
    ! fewest stages
    measured = family_pool(placement % pool, top, placement % ranking, placement % work)
    base     = measured % member(measured % base)
    original = iterate % points % expansion
    if (iterate % schemes % num_blocks() /= iterate % points % num_instants()) then
       error stop 'operation_lagrangian: a pool of families chooses the family of each step, a chain of one block &
            &per instant'
    end if

    ! the rounds print their own lines, their solves none
    level = verbosity
    call set_verbosity(0)
    start = estimate
    round = 0
    accepted = 0
    penalty = 0.0_dp
    predicted = 0.0_dp
    allocate(designs(0))
    do
       round = round + 1
       measured % instant = iterate % points % instant
       n = size(measured % instant)
       if (n < 4) then
          error stop 'operation_lagrangian: the curvature of J_h gives the error of each step from four instants'
       end if
       call solve_base(converged)
       if (converged) then
          ! the decay rate of the fastest mode at each instant, where stated
          if (allocated(placement % stiffness)) then
             sigma_field = placement % stiffness % at(base_solution)
             measured % decay = [(max(sigma_field % value(k, 1), 0.0_dp), k = 1, n)]
          end if
          ! the error of each family at each step, and of the present design
          if (allocated(measured % error)) deallocate(measured % error)
          allocate(measured % error(n, size(measured % member)))
          do g = 1, size(measured % member)
             eta = base_residual % time_disagreement(base_solution, chain([(base, k = 1, min(measured % depth(g), n)), &
                  & (measured % member(g), k = measured % depth(g) + 1, n)], from=[(k, k = 1, n)]), by=by)
             measured % error(:, g) = e_base - eta
          end do
          eta = base_residual % time_disagreement(base_solution, iterate % schemes, by=by)
          error_current = sum(abs(e_base(2:n) - eta(2:n)))

          ! the tolerance, relative to the sum over the steps of |w f|
          ! over the base family's nodes of the step, unless absolute
          scale = 1.0_dp
          if (.not. placement % absolute) then
             if (iterate % objective % integrated_part == TIME_FACE) then
                scale = abs(j_base)
             else
                call base_residual % objective % differential(base_solution, gradient, partial, density)
                scale = stepwise_scale(base_solution % node_weight, density, base_solution % node_position, &
                     & measured % instant)
             end if
          end if
          tol = placement % tolerance * scale
          designs = [designs, design_record(measured % instant, iterate % schemes, iterate % schemes % work(), &
               & error_current, error_current <= tol, tol)]
          if (at_work) designs(round) % met = designs(round) % work <= placement % work
          if (level >= 1 .and. at_work) then
             print '(a, i0, a, i0, a, es12.4, a, es10.2, a, i0, a, i0)', 'pool round ', round, ': instants ', n, &
                  & '  error ', error_current, '  uncertainty ', uncertainty, '  work ', placement % work, &
                  & '  solves ', designs(round) % work
          else if (level >= 1) then
             print '(a, i0, a, i0, a, es12.4, a, es10.2, a, es12.4, a, i0)', 'pool round ', round, ': instants ', n, &
                  & '  error ', error_current, '  uncertainty ', uncertainty, '  tolerance ', tol, '  solves ', &
                  & designs(round) % work
          end if
       else
          ! a design on which the base family does not converge fails the
          ! tolerance, no error measured
          if (accepted == 0) then
             error stop 'operation_lagrangian: the base family of the pool does not converge on the instants given'
          end if
          designs = [designs, design_record(measured % instant, iterate % schemes, iterate % schemes % work(), &
               & huge(1.0_dp), .false., huge(1.0_dp))]
          if (level >= 1) print '(a, i0, a, i0, a)', 'pool round ', round, ': instants ', n, &
               & '  the base family does not converge'
       end if

       ! a design solved that fails the tolerance after one that met it
       ! ends the rounds; one not solved is refused, as before any met
       if (converged .and. .not. designs(round) % met .and. any(designs(1:round - 1) % met)) exit
       ! the step control, as of the design's own iteration: a design
       ! that does not converge, or whose merit falls by less than a
       ! tenth of the fall the model of the design accepted predicted,
       ! is refused, and the design halfway from that one to it measured
       ! in its place
       if (accepted > 0) then
          refused = .not. converged
          if (converged) then
             decrease = merit(designs(accepted)) - merit(designs(round))
             refused  = refusal(decrease, predicted, merit(designs(accepted)))
             if (refused .and. level >= 1) print '(a, i0, a, es12.4, a, es12.4)', 'pool round ', round, &
                  & ': refused, the merit fell by ', decrease, ' where the model predicted ', predicted
          end if
          if (refused) then
             measured % instant = accepted_t
             n = size(accepted_t)
             measured % error = accepted_e
             call measured % place_halfway(proposed, proposed_family)
             ! the step shortened to the count of the design accepted, or
             ! to a design measured, ends the rounds
             if (size(proposed) == n) exit
             if (any([(same_design(designs(k)), k = 1, size(designs))])) exit
             proposed_schemes = chain([(measured % member(proposed_family(k)), k = 1, size(proposed))], &
                  & from=[(k, k = 1, size(proposed))])
             if (level >= 1) then
                print '(a, i0, a, i0, a, i0, a, a)', 'pool round ', round, ': halfway ', size(proposed), &
                     & '  solves ', proposed_schemes % work(), '  steps', proposed_schemes % family_runs()
             end if
             predicted = merit(designs(accepted)) - modelled_merit(proposed, proposed_family)
             call iterate % points % set_instants(proposed)
             iterate % schemes = proposed_schemes
             start = discrete_field(iterate % points, values_at(accepted_solution, accepted_t, proposed, nf), names)
             cycle
          end if
       end if
       accepted          = round
       accepted_solution = base_solution
       accepted_t        = measured % instant
       accepted_e        = measured % error
       if (all(measured % error == 0.0_dp)) then
          if (level >= 1) print '(a)', 'pool: the error is zero at every step'
          exit
       end if

       ! the placement and the families by the stationarity of L_s, each
       ! penalty of the merit at least twice the multiplier of the error
       call measured % choose_design(tol, proposed, proposed_family, lambda)
       ! the multiplier of the work, where the work is given, is 1/lambda
       if (at_work) then
          penalty = merit_penalty(penalty, 1.0_dp / lambda)
       else
          penalty = merit_penalty(penalty, lambda)
       end if
       proposed_schemes = chain([(measured % member(proposed_family(k)), k = 1, size(proposed))], &
            & from=[(k, k = 1, size(proposed))])
       if (level >= 1) then
          print '(a, i0, a, i0, a, i0, a, a)', 'pool round ', round, ': placed ', size(proposed), &
               & '  solves ', proposed_schemes % work(), '  steps', proposed_schemes % family_runs()
       end if
       if (any([(same_design(designs(k)), k = 1, size(designs))])) exit
       if (designs(round) % met .and. at_work) then
          if (measured % modelled_error(proposed, proposed_family) >= designs(round) % error) exit
       else if (designs(round) % met) then
          if (proposed_schemes % work() >= designs(round) % work) exit
       end if
       predicted = merit(designs(accepted)) - modelled_merit(proposed, proposed_family)
       call iterate % points % set_instants(proposed)
       iterate % schemes = proposed_schemes
       start = discrete_field(iterate % points, values_at(base_solution, measured % instant, proposed, nf), names)
    end do

    ! the design returned: of the designs measured, the one of least
    ! work that met the tolerance, the latest of equal work, or the one
    ! of least error where none met it; at a work, the one of least
    ! error within it, or of least work where none is
    returned = size(designs)
    if (any(designs % met)) then
       do k = size(designs), 1, -1
          if (.not. designs(k) % met) cycle
          if (.not. designs(returned) % met) then
             returned = k
          else if (at_work) then
             if (designs(k) % error < designs(returned) % error) returned = k
          else if (designs(k) % work < designs(returned) % work) then
             returned = k
          end if
       end do
    else if (at_work) then
       returned = minloc(designs % work, dim=1)
    else
       returned = minloc(designs % error, dim=1)
    end if
    if (returned /= size(designs)) then
       call iterate % points % set_instants(designs(returned) % instants)
       iterate % schemes = designs(returned) % schemes
       start = discrete_field(iterate % points, values_at(accepted_solution, accepted_t, designs(returned) % instants, &
            & nf), names)
       measured % instant = iterate % points % instant
       n = size(measured % instant)
       call solve_base(converged)
       if (.not. converged) then
          error stop 'operation_lagrangian: the base family of the pool does not converge again on a design it converged on'
       end if
    end if
    start = discrete_field(iterate % points, values_at(base_solution, measured % instant, measured % instant, nf), names)
    iterate % points % expansion = original
    call set_verbosity(level)
    call iterate % zero_at_design(start, solution, by=by)
    objective_field = iterate % objective % at(solution)
    j_final = objective_field % value(1, 1)
    if (level >= 1) then
       print '(a, i0, a, i0, a, a)', 'pool: instants ', iterate % points % num_instants(), &
            & '  solves ', iterate % schemes % work(), '  steps', iterate % schemes % family_runs()
       if (at_work) then
          print '(a, es12.4, a, es10.2, a, i0)', 'pool: the error of J estimated ', sum(e_base) - (j_final - j_base), &
               & '  uncertainty ', uncertainty, '  work ', placement % work
       else
          print '(a, es12.4, a, es10.2, a, es12.4)', 'pool: the error of J estimated ', sum(e_base) - (j_final - j_base), &
               & '  uncertainty ', uncertainty, '  tolerance ', tol
       end if
    end if

  contains

    !-----------------------------------------------------------------!
    ! Solves the base family on the instants t, by the curvature
    ! expansion: its solution, the error of each of its steps and its
    ! J_h, or converged false
    !-----------------------------------------------------------------!

    subroutine solve_base(converged)

      logical, intent(out) :: converged

      base_residual = iterate
      base_residual % schemes      = chain([(base, k = 1, n)], from=[(k, k = 1, n)])
      ! the instants pinned, the curvature their multipliers' derivatives
      base_residual % instant_multiplier = 'pin of the instants'
      base_residual % points % expansion = curvature_expansion(original, n)
      call base_residual % zero_at_design(start, base_solution, converged=converged, by=by)
      if (.not. converged) return
      e_base = base_residual % curvature_errors(base_solution, base % accuracy(), uncertainty)
      objective_field = base_residual % objective % at(base_solution)
      j_base = objective_field % value(1, 1)

    end subroutine solve_base

    !-----------------------------------------------------------------!
    ! Returns whether the design placed is the design recorded: its
    ! families, and its instants to the rounding
    !-----------------------------------------------------------------!

    logical function same_design(record)

      type(design_record), intent(in) :: record

      same_design = same_families(record)
      if (.not. same_design) return
      same_design = all(abs(record % instants - proposed) <= 4.0_dp * epsilon(1.0_dp) * maxval(abs(proposed)))

    end function same_design

    !-----------------------------------------------------------------!
    ! Returns whether the steps placed are as many as recorded, each
    ! of the family recorded
    !-----------------------------------------------------------------!

    logical function same_families(record)

      type(design_record), intent(in) :: record

      integer :: k

      same_families = size(record % instants) == size(proposed)
      if (.not. same_families) return
      do k = 2, size(proposed)
         same_families = same_families .and. trim(record % schemes % scheme(k) % name()) &
              & == trim(measured % member(proposed_family(k)) % name()) .and. record % schemes % scheme(k) % accuracy() &
              & == measured % member(proposed_family(k)) % accuracy()
      end do

    end function same_families

    !-----------------------------------------------------------------!
    ! Returns the merit of a design measured: its work, and its error
    ! beyond the tolerance at the penalty; at a work, its error, and
    ! its work beyond the work at the penalty
    !
    !      to a tolerance   work + penalty max(error - tolerance, 0)
    !      at a work        error + penalty max(work - W, 0)
    !-----------------------------------------------------------------!

    real(dp) function merit(record)

      type(design_record), intent(in) :: record

      if (at_work) then
         merit = record % error + penalty * max(real(record % work - placement % work, dp), 0.0_dp)
      else
         merit = real(record % work, dp) + penalty * max(record % error - record % tolerance, 0.0_dp)
      end if

    end function merit

    !-----------------------------------------------------------------!
    ! Returns the merit of a design placed, its error by the model of
    ! the design accepted
    !-----------------------------------------------------------------!

    real(dp) function modelled_merit(placed, families)

      real(dp), intent(in) :: placed(:)
      integer , intent(in) :: families(:)

      integer :: work, j

      work = sum([(measured % member(families(j)) % num_stages(), j = 2, size(placed))])
      if (at_work) then
         modelled_merit = measured % modelled_error(placed, families) &
              & + penalty * max(real(work - placement % work, dp), 0.0_dp)
      else
         modelled_merit = real(work, dp) + penalty * max(measured % modelled_error(placed, families) &
              & - designs(accepted) % tolerance, 0.0_dp)
      end if

    end function modelled_merit

  end subroutine pool_iteration

  !===================================================================!
  ! Returns the values of a solution's first nf components, its
  ! unknowns, at the instants placed, linear along time between the
  ! instants t it is solved at
  !
  !      v(placed_j) = (1 - w) field(t_k) + w field(t_(k+1)),
  !      w = (placed_j - t_k) / (t_(k+1) - t_k)
  !===================================================================!

  function values_at(field, t, placed, nf) result(v)

    type(discrete_field), intent(in) :: field
    real(dp)            , intent(in) :: t(:), placed(:)
    integer             , intent(in) :: nf
    real(dp), allocatable            :: v(:,:)

    real(dp) :: w
    integer  :: j, k

    allocate(v(size(placed), nf))
    k = 1
    do j = 1, size(placed)
       do while (k < size(t) - 1 .and. t(k + 1) < placed(j))
          k = k + 1
       end do
       w = (placed(j) - t(k)) / (t(k + 1) - t(k))
       v(j, :) = (1.0_dp - w) * field % value(k, 1:nf) + w * field % value(k + 1, 1:nf)
    end do

  end function values_at

  !===================================================================!
  ! Minimizes several Lagrangians on one design, on manifolds of the
  ! same design coordinates, each with its own estimate and solution:
  ! the scenarios of one design. The
  ! design is found where the sum of the Lagrangians is stationary in
  ! it: the sum of their objectives, any of which may have none, least
  ! under the inequalities of all, by the iteration of minimize, every
  ! Lagrangian's forward and reverse sweeps at each iterate and its
  ! multipliers returned with its solution. A coordinate a pin of any
  ! of them fixes does not move. Where one Lagrangian pins it, the
  ! pin's multiplier is the stationarity of the sum in the coordinate,
  ! minus the rate of the least sum of the objectives along its value.
  ! Where several pin it, each pin's multiplier is its own Lagrangian's
  ! share, and their sum is that rate. The stop is minimize's, by the
  ! discrete minimizer by, with converged as minimize returns it. A
  ! Lagrangian may be a join: its parts are members of the design as
  ! the Lagrangians on one manifold are, marched together, and the
  ! estimates and the solutions are one on the manifold of each member,
  ! each Lagrangian on one manifold and each part of a join in turn.
  !
  !      L = L_1 + L_2 + ... on one design s,    dL/ds = 0
  !
  ! Invalid input: not one estimate and one solution for each member;
  ! members of different design coordinates, or none with an
  ! objective (design_iteration).
  !===================================================================!

  subroutine minimize_together(lagrangians, estimates, solutions, checkpoint, snapshots, continued, by, converged, start, &
       & start_of_space)
    type(discrete_minimizer) , intent(in) , optional :: by
    logical                  , intent(out), optional :: converged

    type(discrete_lagrangian), intent(in)            :: lagrangians(:)
    type(discrete_field)     , intent(in)            :: estimates(:)
    type(discrete_field)     , intent(out)           :: solutions(:)
    integer                  , intent(in) , optional :: checkpoint, snapshots
    logical                  , intent(in) , optional :: continued
    integer                  , intent(in) , optional :: start, start_of_space

    type(discrete_minimand)  , allocatable :: iterates(:)
    integer                                :: k

    iterates = lagrangians % discrete_minimand
    do k = 1, size(iterates)
       call iterates(k) % validate()
       call iterates(k) % continues(continued, start, start_of_space)
    end do
    call design_iteration(iterates, estimates, solutions, checkpoint, snapshots, by=by, converged=converged)

  end subroutine minimize_together

  !===================================================================!
  ! Iterates on the free design of one residual or of several on one
  ! design, as minimize states it: the gradient and the hessian the
  ! sums of every member's, the inequalities those of all, the merit
  ! the sum of the objectives plus each violation times its penalty.
  ! The members are the iterates on one manifold and the parts of each
  ! iterate that is a join, the estimates and the solutions one on the
  ! manifold of each member in that order: an iterate is marched as a
  ! whole, the parts of a join together (joined_zero_at_design), and
  ! each member reads its multipliers of the design, its inequalities
  ! and its objective on its own solution. The smooth maxima of one
  ! union on the parts of a join (united) are one functional: the
  ! pieces of an objective their union's value (joined_objective), and
  ! the pieces of inequalities one inequality, the union of their
  ! values, whose gradient is the sum of the pieces' each times its
  ! share, and whose multiplier weighs every piece in the reverse
  ! sweep, which applies the shares (lagrangian_differential).
  !
  !      at each iterate s
  !        every member     zero_at_design: kappa, and its
  !                         inequalities c and their gradients A
  !        a union          c = U(c_q), A = sum_q pi_q A_q
  !        gradient         -(kappa_1 + kappa_2 + ...), less each
  !                         functional's gradient times its multiplier
  !        hessian          the expansion's, or the BFGS update's from
  !                         the minimizer's bfgs_start
  !        penalty          each at least twice its multiplier, by the
  !                         minimizer's design_penalty
  !        pins             a pinned coordinate's gradient zero, its
  !                         hessian the unit's, its column of A zero
  !        refused          back to the design accepted, the step at
  !                         most half as long, by REFUSAL_BY_SHIFT the
  !                         shift raised
  !        the step         quadratic_step under the inequalities
  !                         c + A d <= (1 - theta) max(c, 0)
  !        its length       at most the trust radius: a quarter of the
  !                         design's length at first, half a step
  !                         refused, twice a step whose merit fell by
  !                         three quarters of the model's; the step
  !                         scaled, the inequalities still met
  !        the end          |dJ/ds + A^T mu| < tolerance, every c <= 0,
  !                         and at the multipliers of the design every
  !                         mu_k |A_k| > -tolerance and every |mu_k c_k|
  !                         below the tolerance of J;
  !                         each pin's multiplier -(dJ/dnu_k + (A^T mu)_k),
  !                         of the sum where one member pins nu_k
  !        the most         at an iterate accepted, the stop of
  !          iterates       minimize: converged false and that design,
  !                         or the program stopped
  !
  ! Invalid input: not one estimate and one solution for each member; a
  ! part of a join that is not a discretization; members of different
  ! design coordinates or designs, or with their equations not paired
  ! with their multipliers; no member with an objective; the pieces of
  ! one union on different iterates.
  !===================================================================!

  subroutine design_iteration(iterates, estimates, solutions, checkpoint, snapshots, by, converged)
    type(discrete_minimizer) , intent(in) , optional :: by
    logical                  , intent(out), optional :: converged

    type(discrete_minimand)  , intent(inout), target :: iterates(:)
    type(discrete_field)     , intent(in)            :: estimates(:)
    type(discrete_field)     , intent(out)           :: solutions(:)
    integer                  , intent(in) , optional :: checkpoint, snapshots

    type(discrete_minimizer)         :: defaults
    type(design_member), allocatable :: members(:)
    real(dp), allocatable :: kappa(:,:,:), gradient(:), hessian(:,:), c(:), a(:,:), step(:), mu(:), weight(:)
    real(dp), allocatable :: accepted(:), accepted_gradient(:), accepted_hessian(:,:), accepted_c(:), accepted_a(:,:)
    real(dp), allocatable :: ck(:), ak(:,:), functional_kappa(:,:,:), quasi_hessian(:,:), penalty(:)
    real(dp), allocatable :: own(:,:), lambda(:), mu_design(:), cq(:), aq(:,:), shared_a(:,:), rho(:)
    integer , allocatable :: active(:), first(:), pin(:), pins(:), entered(:), group(:)
    logical , allocatable :: of_state(:), equal(:)
    real(dp)              :: tolerance, stationarity, objective, accepted_objective, shift, reach, predicted, decrease
    real(dp)              :: reduction, radius, theta, relative, objective_tolerance, complementarity, least_mu
    real(dp)              :: law_tolerance
    integer               :: n, j, k, i, p, iteration, quartering, most, penalty_rule, refusal_rule, start_rule
    logical               :: with_accepted, refused, quasi, solvable, met, forward_alone
    character(len=700)    :: message

    ! the stop of the design, the discrete minimizer's or the defaults of
    ! one that states none
    if (present(converged)) converged = .true.
    most         = defaults % design_iterations
    relative     = defaults % design_tolerance
    penalty_rule = defaults % design_penalty
    refusal_rule = defaults % design_refusal
    start_rule   = defaults % bfgs_start
    if (present(by)) then
       most         = by % design_iterations
       relative     = by % design_tolerance
       penalty_rule = by % design_penalty
       refusal_rule = by % design_refusal
       start_rule   = by % bfgs_start
    end if

    ! the members, each iterate on one manifold and each part of a join
    ! in turn, entered(k) the first of the k-th iterate's
    allocate(entered(size(iterates) + 1))
    entered(1) = 1
    do k = 1, size(iterates)
       entered(k + 1) = entered(k) + 1
       if (allocated(iterates(k) % parts)) entered(k + 1) = entered(k) + size(iterates(k) % parts)
    end do
    allocate(members(entered(size(iterates) + 1) - 1))
    do k = 1, size(iterates)
       members(entered(k):entered(k + 1) - 1) % iterate = k
       if (.not. allocated(iterates(k) % parts)) then
          members(entered(k)) % one => iterates(k)
          cycle
       end if
       ! each member's pointer assigned alone: a member formed by its
       ! constructor in an array constructor stops the compiler in use
       select type (parts => iterates(k) % parts)
       class is (discrete_minimand)
          do p = 1, size(parts)
             members(entered(k) + p - 1) % one => parts(p)
          end do
       end select
    end do
    if (size(estimates) /= size(members) .or. size(solutions) /= size(members)) then
       error stop 'operation_lagrangian: a design iteration reads one estimate on the manifold of each member, each &
            &Lagrangian on one manifold and each part of a join in turn, and forms one solution on each'
    end if
    do i = 1, size(members)
       if (.not. associated(members(i) % one)) then
          error stop 'operation_lagrangian: the parts of a join on a design are discretizations'
       end if
       associate (one => members(i) % one)
         if (.not. one % with_adjoint) then
            error stop 'operation_lagrangian: Lagrangians on one design have their equations paired with their &
                 &multiplier'
         end if
         if (one % points % expansion % num_designs() /= members(1) % one % points % expansion % num_designs()) then
            error stop 'operation_lagrangian: Lagrangians on one design have the same design coordinates'
         end if
         if (any(one % points % expansion % values() /= members(1) % one % points % expansion % values())) then
            error stop 'operation_lagrangian: Lagrangians on one design begin at the same design'
         end if
       end associate
    end do
    if (.not. any([(allocated(members(i) % one % objective) .or. members(i) % one % constrained_design(), &
         & i = 1, size(members))])) then
       error stop 'operation_lagrangian: Lagrangians on one design have an objective, one at least, or a law on the design'
    end if

    ! the hessian of the model: the expansion's of order one along each
    ! design coordinate, or, of order zero, the damped BFGS update's of
    ! the Lagrangian's gradient, each functional's by its own reverse
    ! sweep
    quasi = all([(members(i) % one % points % expansion % order == 0, i = 1, size(members))])
    do i = 1, size(members)
       if (.not. quasi .and. (members(i) % one % points % expansion % order < 1 .or. &
            & .not. members(i) % one % points % expansion % along_each_coordinate())) then
          error stop 'operation_lagrangian: a free design is found by Newton''s iteration, whose hessian is the &
               &expansion of order one along each design coordinate, or, of order zero, its BFGS update'
       end if
    end do
    ! with no objective and the hessian by the expansion, the march goes
    ! forward alone: the law's jacobian A is the expansion's, and the
    ! reverse sweep's source, dJ/dq + mu dc/dq, is zero, for dJ/dq is
    ! and the multipliers mu of the laws are too, A^T mu = -H s - dJ/ds
    ! with H = sum of mu_k times c_k's hessian zero from the start
    forward_alone = .not. quasi .and. .not. any([(allocated(members(i) % one % objective), i = 1, size(members))])
    do i = 1, size(members)
       members(i) % one % forward_alone = forward_alone
    end do
    if (forward_alone .and. verbosity >= 1) print '(a)', '(design) no objective: each march forward alone, its &
         &reverse sweep of no source'
    n = members(1) % one % points % expansion % num_designs()
    allocate(gradient(n), hessian(n, n), quasi_hessian(n, n), own(n, size(members)), source=0.0_dp)
    ! the coordinates a pin of any member fixes, pins(j) the number of
    ! members that pin the coordinate j
    allocate(pins(n), source=0)
    do i = 1, size(members)
       pin = members(i) % one % pinned_coordinates()
       pins(pin) = pins(pin) + 1
    end do
    pin = pack([(j, j = 1, n)], pins > 0)
    tolerance = 0.0_dp
    ! the inequalities of every member in turn, first(i) the first of
    ! the i-th member's, and the inequality of the iteration each is
    ! (grouped)
    allocate(of_state(0), first(size(members) + 1))
    first(1) = 1
    do i = 1, size(members)
       of_state = [of_state, members(i) % one % functional_laws()]
       first(i + 1) = size(of_state) + 1
    end do
    call grouped()
    allocate(weight(size(of_state)), penalty(size(rho)), source=0.0_dp)
    shift     = 0.0_dp
    reduction = 1.0_dp
    predicted = 0.0_dp
    radius    = huge(1.0_dp)
    with_accepted = .false.
    ! the iterates are counted to the most, and the iteration ends at the
    ! first accepted from there: a refused iterate is not a design
    iteration = 0
    do
       iteration = iteration + 1
       gradient  = 0.0_dp
       hessian   = 0.0_dp
       objective = 0.0_dp
       allocate(cq(0), aq(0, n))
       do k = 1, size(iterates)
          ! the elements of each member at the design, where the points
          ! move with it, and the weights of its functionals
          do i = entered(k), entered(k + 1) - 1
             call members(i) % one % elements_at_design()
             call members(i) % one % points % instants_at_design()
             if (.not. quasi .and. any(of_state(first(i):first(i + 1) - 1))) &
                  & members(i) % one % functional_weight = weight(first(i):first(i + 1) - 1)
          end do
          call marched(k)
          do i = entered(k), entered(k + 1) - 1
             p = i - entered(k) + 1
             if (quasi) then
                call members(i) % one % design_laws_at(solutions(i), ck, ak, -functional_kappa(:, :, p))
             else
                call members(i) % one % design_laws_at(solutions(i), ck, ak)
             end if
             cq = [cq, ck]
             aq = reshape([transpose(aq), transpose(ak)], [size(cq), n], order=[2, 1])
             ! each member's gradient of J: the Lagrangian's less the
             ! functionals' times the multipliers the reverse sweep read;
             ! forward alone, zero, and no term of the hessian
             own(:, i) = 0.0_dp
             if (forward_alone) cycle
             own(:, i) = -kappa(:, 0, p)
             if (.not. quasi) then
                do j = 1, n
                   hessian(:, j) = hessian(:, j) - kappa(:, members(i) % one % points % expansion % column(j, 1), p)
                end do
             end if
          end do
          if (size(of_state) > 0 .or. quasi) objective = objective + objective_of(k)
       end do
       call united_inequalities()
       ! J evaluated only under inequalities or bfgs: without them the
       ! line below states the iterate by |dJ/ds| and s
       if (verbosity >= 1 .and. (size(of_state) > 0 .or. quasi)) &
            & print '(a, i0, a, es24.16, a, *(es24.16))', 'design iterate ', iteration, '  J = ', objective, &
            & '  c = ', c
       if (any(of_state) .and. .not. (quasi .or. forward_alone)) then
          do i = 1, size(members)
             own(:, i) = own(:, i) - matmul(weight(first(i):first(i + 1) - 1), shared_a(first(i):first(i + 1) - 1, :))
          end do
       end if
       gradient = sum(own, dim=2)
       if (quasi) hessian = quasi_hessian
       ! a pinned coordinate does not move: its gradient zero, its row and
       ! column of the hessian the unit's, its column of A zero
       gradient(pin) = 0.0_dp
       hessian(pin, :) = 0.0_dp
       hessian(:, pin) = 0.0_dp
       do j = 1, size(pin)
          hessian(pin(j), pin(j)) = 1.0_dp
       end do
       a(:, pin) = 0.0_dp
       if (all(pins > 0) .and. size(c) > 0) then
          if (maxval(violation(c)) > 1.0e-12_dp * max(1.0_dp, maxval(abs(c)))) then
             error stop 'operation_lagrangian: every design coordinate is pinned and a law on the design is &
                  &not met: no free coordinate can meet it'
          end if
       end if
       if (iteration == 1) then
          tolerance           = relative * max(1.0_dp, norm2(gradient))
          objective_tolerance = relative * max(1.0_dp, abs(objective))
          law_tolerance       = 1.0e-12_dp
          if (any(equal)) law_tolerance = relative * max(1.0_dp, maxval(abs(c), mask=equal))
       end if
       complementarity = 0.0_dp
       least_mu        = 0.0_dp
       if (size(c) == 0 .and. .not. quasi) then
          if (verbosity >= 1) print '(a, i0, a, es12.4, a, *(es24.16))', 'design iteration ', iteration, &
               & '  |dJ/ds| = ', norm2(gradient), '  s = ', members(1) % one % points % expansion % at
          met = norm2(gradient) < tolerance
          if (met .or. iteration >= most) then
             call stop_note(norm2(gradient), 0.0_dp)
             mu = [real(dp) ::]
             call place_multipliers()
             return
          end if
          step = -linear_solution(hessian, gradient)
          do i = 1, size(members)
             members(i) % one % points % expansion % at = members(i) % one % points % expansion % at + step
          end do
          deallocate(cq, aq, c, a, shared_a)
          cycle
       end if

       ! the iterate against the design before it: refused, the step is
       ! taken again from there, shorter
       refused = .false.
       if (with_accepted) then
          decrease = accepted_objective + dot_product(penalty, violation(accepted_c)) &
               & - (objective + dot_product(penalty, violation(c)))
          refused  = refusal(decrease, predicted, abs(accepted_objective) + dot_product(penalty, violation(accepted_c)))
          if (refused) then
             if (verbosity >= 1) print '(a, es12.4, a, es12.4)', 'refused: the merit decreased by ', decrease, &
                  & ' where the model predicted ', predicted
             radius = norm2(step) / 2.0_dp
             do i = 1, size(members)
                members(i) % one % points % expansion % at = accepted
             end do
             gradient  = accepted_gradient
             hessian   = accepted_hessian
             c         = accepted_c
             a         = accepted_a
             objective = accepted_objective
             if (refusal_rule == REFUSAL_BY_SHIFT) shift = max(4.0_dp * shift, reach)
             reduction = reduction / 4.0_dp
          else if (decrease > 0.75_dp * predicted) then
             shift = shift / 4.0_dp
             if (shift < 1.0e-3_dp * reach) shift = 0.0_dp
             reduction = min(1.0_dp, 4.0_dp * reduction)
             radius    = max(radius, 2.0_dp * norm2(step))
          end if
       end if
       if (.not. refused) then
          ! the update of the Lagrangian's hessian by the step accepted and
          ! the change of its gradient, at the multipliers of that step
          if (quasi .and. with_accepted) then
             call bfgs_update(quasi_hessian, members(1) % one % points % expansion % at - accepted, &
                  & gradient + matmul(transpose(a), mu) - accepted_gradient - matmul(transpose(accepted_a), mu), start_rule)
             hessian = quasi_hessian
          end if
          accepted           = members(1) % one % points % expansion % at
          accepted_gradient  = gradient
          accepted_hessian   = hessian
          accepted_c         = c
          accepted_a         = a
          accepted_objective = objective
          ! the trust region of the first step a quarter of the design's
          ! length, unbounded at a design of zero
          if (.not. with_accepted .and. norm2(accepted) > 0.0_dp) radius = norm2(accepted) / 4.0_dp
          with_accepted      = .true.
       end if

       ! the step: the hessian shifted while it is not positive definite;
       ! at a zero gradient, as at a start where J is stationary and a
       ! condition is not met, the curvature of J's own scale, J / s^2,
       ! and the least positive shift where J is zero, so that the
       ! doubling ends
       reach = norm2(gradient) / (0.1_dp * max(1.0_dp, maxval(abs(accepted))))
       if (.not. reach > 0.0_dp) reach = abs(objective) / max(1.0_dp, maxval(abs(accepted)))**2
       if (.not. positive_definite(hessian, shift)) shift = max(shift, reach, tiny(1.0_dp))
       do while (.not. positive_definite(hessian, shift))
          shift = 2.0_dp * shift
       end do
       ! where no step meets the inequalities linearized, each violated
       ! one is required to remove a quarter of its fraction, three
       ! times, and then only not to grow, which the null step meets
       theta = reduction
       do quartering = 0, 4
          call quadratic_step(shifted(hessian, shift), gradient, c - (1.0_dp - theta) * merge(c, max(c, 0.0_dp), equal), &
               & a, step, mu, solvable, equal)
          if (solvable) exit
          theta = merge(0.0_dp, theta / 4.0_dp, quartering == 3)
       end do
       if (.not. solvable) then
          error stop 'operation_lagrangian: no step meets the inequalities on the design, not even the null step'
       end if
       if (norm2(step) > radius) step = step * (radius / norm2(step))
       stationarity = norm2(gradient + matmul(transpose(a), mu))
       if (verbosity >= 1) then
          write(message, '(a, i0, a)') '(a, i0, a, es12.4, a, es12.4, a, ', n, 'es24.16, a, *(es24.16))'
          print trim(message), 'design iteration ', iteration, '  |dJ/ds + A^T mu| = ', stationarity, &
               & '  shift = ', shift, '  s = ', members(1) % one % points % expansion % at, '  mu = ', mu
       end if
       met = stationarity < tolerance
       if (any(.not. equal)) met = met .and. maxval(c, mask=.not. equal) <= 1.0e-12_dp * max(1.0_dp, maxval(abs(c)))
       if (any(equal))       met = met .and. maxval(abs(c), mask=equal) <= law_tolerance
       if (.not. refused .and. (met .or. iteration >= most)) then
          ! the multipliers of the design returned, not of the step:
          ! dJ/ds + A^T mu = 0 by least squares on the active inequalities
          mu_design = mu
          active = pack([(j, j = 1, size(c))], mu > 0.0_dp .or. equal)
          if (size(active) > 0) mu_design(active) = linear_solution(matmul(a(active, :), transpose(a(active, :))), &
               & -matmul(a(active, :), gradient))
          ! the sign and the complementarity of the multipliers returned
          if (any(.not. equal)) then
             least_mu        = minval(mu_design * norm2(a, dim=2), mask=.not. equal)
             complementarity = maxval(abs(mu_design * c), mask=.not. equal)
          end if
          met = met .and. least_mu > -tolerance .and. complementarity < objective_tolerance
          if (met .or. iteration >= most) then
             call stop_note(stationarity, maxval(violation(c)))
             mu = mu_design
             call place_multipliers()
             return
          end if
       end if
       ! each penalty at least twice its multiplier, and the decrease of
       ! the merit the model predicts for the step
       penalty   = merit_penalty(penalty, abs(mu), penalty_rule)
       predicted = -(dot_product(gradient, step) + dot_product(step, matmul(hessian, step)) / 2.0_dp) &
            & + dot_product(penalty, violation(c) - violation(c + matmul(a, step)))
       ! the weight of each functional in the next reverse sweep, its
       ! inequality's multiplier
       weight = merge(mu(group), 0.0_dp, of_state)
       do i = 1, size(members)
          members(i) % one % points % expansion % at = accepted + step
       end do
       deallocate(cq, aq, c, a, shared_a)
    end do

  contains

    !-----------------------------------------------------------------!
    ! Returns the violation of each law on the design at its values:
    ! an inequality's positive part, an equality's magnitude
    !-----------------------------------------------------------------!

    function violation(value) result(v)

      real(dp), intent(in) :: value(:)
      real(dp)             :: v(size(value))

      v = merge(abs(value), max(value, 0.0_dp), equal)

    end function violation

    !-----------------------------------------------------------------!
    ! States the stop with the conditions reached, at verbosity 1. Met:
    ! the iterate that met them. At the most iterates short of them:
    ! the program stopped, or, with converged present, converged false.
    !-----------------------------------------------------------------!

    subroutine stop_note(reached, largest)

      real(dp), intent(in)          :: reached, largest
      character(len=:), allocatable :: conditions
      character(len=200)            :: line

      write(line, '(2(a, es10.3))') '|dJ/ds + A^T mu| is ', reached, ' against the tolerance ', tolerance
      conditions = trim(line)
      if (size(c) > 0) then
         write(line, '(4(a, es10.3))') ', the largest violation ', largest, ', the least mu_k |A_k| ', least_mu, &
              & ', the largest |mu_k c_k| ', complementarity, ' against the tolerance of J ', objective_tolerance
         conditions = conditions // trim(line)
      end if
      if (met) then
         if (verbosity >= 1) print '(a, i0, a)', 'operation_lagrangian: the design iteration met the conditions of &
              &Karush, Kuhn and Tucker at its iterate ', iteration, ': ' // conditions
         return
      end if
      write(message, '(a, i0, a)') 'operation_lagrangian: the design iteration ended at its most iterates, ', most, &
           & ', short of its tolerance:'
      message = trim(message) // ' ' // conditions // '. The design returned is the last it accepted. Its &
           &multipliers are those of that iterate, not the rates of J, which they are at a stationary point alone'
      if (.not. present(converged)) error stop trim(message)
      converged = .false.
      if (verbosity >= 1) print '(a)', trim(message)

    end subroutine stop_note

    !-----------------------------------------------------------------!
    ! Writes each member's multipliers of the design into its solution:
    ! the inequalities' mu, a piece of a union its union's, and each
    ! pin's, the stationarity of L in its coordinate,
    ! lambda_k = -(dJ/dnu_k + (A^T mu)_k). lambda_k is the sum's where
    ! one member pins nu_k, and each member's own share where several
    ! do, a piece's share of A^T mu its own.
    !-----------------------------------------------------------------!

    subroutine place_multipliers()

      real(dp), allocatable :: mu_q(:)

      mu_q = mu(group)
      do i = 1, size(members)
         own(:, i) = own(:, i) + matmul(mu_q(first(i):first(i + 1) - 1), shared_a(first(i):first(i + 1) - 1, :))
      end do
      do i = 1, size(members)
         lambda = -merge(sum(own, dim=2), own(:, i), pins == 1)
         call members(i) % one % place_design_multipliers(mu_q(first(i):first(i + 1) - 1), lambda, solutions(i))
      end do

    end subroutine place_multipliers

    !-----------------------------------------------------------------!
    ! Marches the k-th iterate at the design: kappa(:, :, p), the
    ! multipliers of the design of its p-th member, and, by BFGS,
    ! functional_kappa(:, m, p), -dc_m/ds of the m-th functional of an
    ! inequality of its p-th member
    !-----------------------------------------------------------------!

    subroutine marched(k)

      integer, intent(in)   :: k
      real(dp), allocatable :: one_kappa(:,:), one_functional(:,:)

      if (allocated(kappa)) deallocate(kappa)
      if (allocated(functional_kappa)) deallocate(functional_kappa)
      if (allocated(iterates(k) % parts)) then
         if (present(checkpoint) .or. present(snapshots)) then
            error stop 'operation_lagrangian: a join is solved without a schedule of checkpoints or snapshots'
         end if
         if (quasi) then
            call iterates(k) % joined_zero_at_design(estimates(entered(k):entered(k + 1) - 1), &
                 & solutions(entered(k):entered(k + 1) - 1), kappa, functional_kappa, by)
         else
            call iterates(k) % joined_zero_at_design(estimates(entered(k):entered(k + 1) - 1), &
                 & solutions(entered(k):entered(k + 1) - 1), kappa, by=by)
         end if
         return
      end if
      if (quasi) then
         call iterates(k) % zero_at_design(estimates(entered(k)), solutions(entered(k)), checkpoint, snapshots, &
              & one_kappa, one_functional, by=by)
         allocate(functional_kappa(size(one_functional, 1), size(one_functional, 2), 1))
         functional_kappa(:, :, 1) = one_functional
      else
         call iterates(k) % zero_at_design(estimates(entered(k)), solutions(entered(k)), checkpoint, snapshots, &
              & one_kappa, by=by)
      end if
      ! forward alone, no multipliers of the design
      if (.not. allocated(one_kappa)) return
      allocate(kappa(size(one_kappa, 1), 0:ubound(one_kappa, 2), 1))
      kappa(:, :, 1) = one_kappa

    end subroutine marched

    !-----------------------------------------------------------------!
    ! Returns the objective of the k-th iterate at its solutions: of
    ! one on one manifold, its objective's value, zero without one; of
    ! a join, the sum of its parts' (joined_objective)
    !-----------------------------------------------------------------!

    real(dp) function objective_of(k)

      integer, intent(in)  :: k
      type(discrete_field) :: functional

      if (allocated(iterates(k) % parts)) then
         objective_of = iterates(k) % joined_objective(solutions(entered(k):entered(k + 1) - 1))
         return
      end if
      objective_of = 0.0_dp
      if (.not. allocated(iterates(k) % objective)) return
      functional   = iterates(k) % objective % at(solutions(entered(k)))
      objective_of = functional % value(1, 1)

    end function objective_of

    !-----------------------------------------------------------------!
    ! Forms the laws of the iteration from the members' own, cq and aq:
    ! each its own, or the union of the pieces of one, the sum of
    ! integrals or the smooth maximum of the weight rho(g), c_g = U(c_q) and A_g the sum of shared_a over the
    ! pieces, shared_a(q, :) = pi_q A_q, the share of each piece in the
    ! union's gradient. By BFGS a piece's gradient is its own reverse
    ! sweep's, in which the shares are applied, and shared_a is it.
    !-----------------------------------------------------------------!

    subroutine united_inequalities()

      real(dp), allocatable :: value(:,:), union(:), share(:,:)
      integer , allocatable :: pieces(:)
      integer               :: g, q

      allocate(c(size(rho)), a(size(rho), n))
      shared_a = aq
      do g = 1, size(rho)
         pieces = pack([(q, q = 1, size(cq))], group == g)
         if (.not. rho(g) > 0.0_dp .and. size(pieces) == 1) then
            c(g)    = cq(pieces(1))
            a(g, :) = aq(pieces(1), :)
            cycle
         end if
         allocate(value(size(pieces), 1))
         value(:, 1) = cq(pieces)
         call union_shares(rho(g), value, union, share)
         deallocate(value)
         c(g) = union(1)
         if (.not. quasi) then
            do q = 1, size(pieces)
               shared_a(pieces(q), :) = share(q, 1) * aq(pieces(q), :)
            end do
         end if
         a(g, :) = sum(shared_a(pieces, :), dim=1)
      end do

    end subroutine united_inequalities

    !-----------------------------------------------------------------!
    ! Groups the members' inequalities into the iteration's: group(q)
    ! the law the q-th is, its own or the union of the functionals of
    ! its declaration (united), rho(g) the weight of the g-th where it
    ! is a union of smooth maxima, zero where it is a union of integrals
    ! or a law of its own
    !-----------------------------------------------------------------!

    subroutine grouped()

      type(token), allocatable :: declared(:)
      integer    , allocatable :: iterate_of(:)
      integer                  :: q, g, e, m

      allocate(group(size(of_state)), rho(0), declared(0), iterate_of(0), equal(0))
      q = 0
      do i = 1, size(members)
         associate (one => members(i) % one)
           do j = 1, size(one % condition)
              if (.not. one % condition(j) % constrains_design()) cycle
              do e = 1, size(one % condition(j) % equation)
                 q = q + 1
                 associate (piece => one % condition(j) % equation(e))
                   g = 0
                   if (piece % declaration % declared()) then
                      do m = 1, size(declared)
                         if (declared(m) % matches(piece % declaration)) g = m
                      end do
                   end if
                   if (g == 0) then
                      declared   = [declared, piece % declaration]
                      iterate_of = [iterate_of, members(i) % iterate]
                      rho        = [rho, 0.0_dp]
                      equal      = [equal, .not. one % condition(j) % inequality]
                      g          = size(declared)
                      if (piece % declaration % declared()) rho(g) = piece % weight
                   else if (iterate_of(g) /= members(i) % iterate) then
                      error stop 'operation_lagrangian: the pieces of a union are on the parts of one join'
                   end if
                   group(q) = g
                 end associate
              end do
           end do
         end associate
      end do

    end subroutine grouped

  end subroutine design_iteration

  !===================================================================!
  ! Returns the scale of a tolerance on an integral over time, the sum
  ! over the steps of the magnitude of each step's quadrature, the
  ! nodes of a step those within it: a tableau whose weights change
  ! sign within a step (Hairer and Wanner's five stages, whose weights
  ! sum to 17 in magnitude) then scales as a tableau of positive
  ! weights, for which the sum is that of |w f| over the nodes. A node
  ! at an instant belongs to the step that ends there.
  !===================================================================!

  pure function stepwise_scale(weight, density, position, t) result(scale)

    real(dp), intent(in) :: weight(:), density(:), position(:,:), t(:)
    real(dp)             :: scale

    real(dp), allocatable :: term(:)
    integer               :: nn, k

    allocate(term(size(t)), source=0.0_dp)
    do nn = 1, size(weight)
       k = 1
       do while (k < size(t))
          if (position(1, nn) - t(k) <= 64.0_dp * epsilon(1.0_dp) * max(abs(t(k)), abs(t(k + 1) - t(k)))) exit
          k = k + 1
       end do
       term(k) = term(k) + weight(nn) * density(nn)
    end do
    scale = sum(abs(term))

  end function stepwise_scale

  !===================================================================!
  ! Returns the disagreement of another representation with a solution:
  ! for each law of a stated representation along space, d^k w - w_(k)
  ! = 0 in the row of the component w_(k), the other concretion's
  ! derivative of the solution's values less the solution's component
  ! at every point of every instant, times the law's multiplier there,
  ! negated. The solution satisfies its own representation; were the
  ! other one exact, the solution's rows would be perturbed by these
  ! mismatches, and the work of a row, its multiplier times its measure
  ! m (represented_measure), is -dJ/d(its datum), so the contributions,
  ! one per point, sum to an estimate of J(other) - J(solution).
  !
  !      contribution(p) = -m(p) lambda(p) (D^k w(p) - w_(k)(p))
  !      contribution(1) + contribution(2) + ...
  !                      ~ J(other) - J(solution)
  !
  ! On an open line the row of a law is the method's relation of a
  ! segment (segment_relations), and its mismatch is that relation
  ! evaluated on the other concretion's jet of the solution's values,
  ! at the segment's head; at the first instant the rows are the closed ones. Invalid
  ! input: a solution without the multipliers of a representation along
  ! space. Without other, the disagreement along time with the
  ! enrichment of the residual's chain, or with the chain of families
  ! given (time_disagreement), and with derivatives its derivative in
  ! each column of the expansion above zero, of order one along each;
  ! with by, the blocks of the enrichment are solved by the minimizer
  ! of by.
  !===================================================================!

  function disagreement(this, solution, other, schemes, derivatives, by) result(contribution)

    class(discrete_lagrangian)     , intent(in)            :: this
    type(discrete_field)           , intent(in)            :: solution
    class(derivative_approximation), intent(in), optional  :: other
    type(chain)                    , intent(in), optional  :: schemes
    real(dp), allocatable          , intent(out), optional :: derivatives(:,:)
    type(discrete_minimizer)       , intent(in), optional  :: by
    real(dp), allocatable                                  :: contribution(:)

    type(stencil)         :: rows, lower_rows
    type(discrete_field)  :: multipliers
    real(dp), allocatable :: values(:), derivative(:), lower(:), measure(:,:,:), lower_weight(:,:), upper_weight(:,:)
    integer , allocatable :: tail(:), head(:)
    integer               :: ncells, ninst, j, i, k, c, f, law(3), point, axis
    logical               :: stated, open_line

    if (.not. present(other)) then
       contribution = this % time_disagreement(solution, schemes, derivatives, by=by)
       return
    end if

    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    allocate(contribution(this % points % num_points()), source=0.0_dp)
    open_line = this % open_line()
    if (open_line) call this % differences % segment_relations(this % points % cells, tail, head, lower_weight, &
         & upper_weight)
    stated = .false.
    if (allocated(this % representation)) then
       do j = 1, size(this % representation)
          law = represented_component(this % representation(j) % equation(1) % graph(1))
          if (this % manifold % with_time .and. law(3) == FIRST_COORDINATE) cycle
          stated = .true.
          multipliers = solution % fields([this % representation(j) % multiplier % name])
          do i = 1, size(this % representation(j) % equation)
             law  = represented_component(this % representation(j) % equation(i) % graph(1))
             f    = law(1)
             axis = law(3) - merge(1, 0, this % manifold % with_time)
             ! the multiplier is the field: its row's work, mu, is the
             ! field times the row's measure
             if (.not. allocated(measure)) allocate(measure(ninst, ncells, 0:this % points % expansion % num_columns() - 1))
             measure = this % represented_measure(law)
             rows = other % derivative_rows(this % points % cells, axis, law(2))
             if (law(2) > 1) lower_rows = other % derivative_rows(this % points % cells, axis, law(2) - 1)
             allocate(values(ncells), derivative(ncells), lower(ncells))
             do k = 1, ninst
                values = solution % jet(this % rule % offset_of_field(f) + 1, [(this % points % point_of(k, c), c = 1, ncells)], 1)
                call rows % row_product([(c, c = 1, ncells)], values, derivative)
                if (open_line .and. k > 1) then
                   ! the other jet's order law(2) - 1, the values at order
                   ! zero, in the method's relation of each segment
                   lower = values
                   if (law(2) > 1) call lower_rows % row_product([(c, c = 1, ncells)], values, lower)
                   do c = 1, size(tail)
                      point = this % points % point_of(k, head(c))
                      contribution(point) = contribution(point) - multipliers % value(point, i) &
                           & * measure(k, head(c), 0) * (lower_weight(1, c) * lower(head(c)) &
                           & + lower_weight(2, c) * lower(tail(c)) + upper_weight(1, c) * derivative(head(c)) &
                           & + upper_weight(2, c) * derivative(tail(c)))
                   end do
                   cycle
                end if
                do c = 1, ncells
                   point = this % points % point_of(k, c)
                   contribution(point) = contribution(point) - multipliers % value(point, i) * measure(k, c, 0) &
                        & * (derivative(c) - solution % jet(this % rule % component_at(law(3), law(2), f) + 1, point, 1))
                end do
             end do
             deallocate(values, derivative, lower)
          end do
       end do
    end if
    if (.not. stated) then
       error stop 'operation_lagrangian: the disagreement reads the multipliers of a representation along space, &
            &stated as a residual and paired'
    end if

  end function disagreement
end module operation_lagrangian
