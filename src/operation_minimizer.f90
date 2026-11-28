!=====================================================================!
! Module that states level 7 of the new tower, the minimization.
!
! The first level with an objective, stated once: given a residual map
! R : U -> Y, vary the values on the unknown domain U to drive the
! values on the residual domain Y toward zero. U and Y are set graph
! identities, never assumed to be the vertices of any graph; the graph
! argument remains only as the legacy operation host the compatibility
! apply() signature still requires.
!
!          x  in U  --------- R ---------->  R(x)  in Y
!          ^                                   |
!          |        the minimizer varies x     |
!          +------- until |R(x)| is small -----+
!
! This module stores the minimizer base: one family for one purpose,
! state a statement, drive its residual to zero. Linear solvers,
! newton, and every other operation that minimizes a residual are its
! concretions; their differences are governance inside the family,
! never a second taxonomy. The solver vocabulary is defined here as
! thin delegations to engine entries, so the engine defines no solver
! term and the solver never calls apply or measure directly:
!
!      matvec ········· the operation applied, minus its constant
!      inner_product ·· a sum reduction with the second field as
!                       the measure
!      norm ··········· the norm reduction
!      sweep_order ···· the colouring traversal
!      block_diagonal · matvec evaluated by colour: applied to the
!                       indicator of one colour, the result at a
!                       member is that member's block column, because
!                       no two coupled blocks share a colour
!
! A concrete solver works in plain arrays (read once, updated, written
! back once, as the field banner specifies) and defines only its
! iteration. Everything else is inherited from here.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_minimizer

  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use iso_fortran_env    , only : int64
  use util_precision     , only : dp, half_digits
  use util_norm          , only : euclidean_norm
  use operation_action   , only : operation, contract
  use operation_action   , only : binding, bound_value
  use operation_action   , only : emit
  use view_directed      , only : directed_graph
  use field_calculus     , only : field, FIELD_REAL
  use graph_fractal      , only : graph
  use field_calculus     , only : functional
  use field_stored       , only : stored_field, typed_field_domain
  use operation_reduction, only : reduction, REDUCE_SUM, REDUCE_NORM
  use operation_traversal, only : traversal, TRAVERSAL_COLOURING
  use operation_stencil  , only : stencil
  use operation_exchange , only : exchange, replicated
  use util_tally         , only : tally
  use relation_correspondence, only : many_to_many, compose

  implicit none

  private

  !-------------------------------------------------------------------!
  ! What a tolerance is measured against, where an iteration that has
  ! not converged stops, and why an iteration ended
  !-------------------------------------------------------------------!

  integer, parameter, public :: relative = 1
  integer, parameter, public :: absolute = 2
  integer, parameter, public :: balanced = 3

  integer, parameter, public :: by_count = 1
  integer, parameter, public :: by_rate  = 2

  integer, parameter, public :: SOLVE_NOT_STARTED = -1, SOLVE_CONTINUE = 0
  integer, parameter, public :: SOLVE_CONVERGED = 1, SOLVE_EXHAUSTED = 2
  integer, parameter, public :: SOLVE_STAGNATED = 3, SOLVE_NONFINITE = 4
  integer, parameter, public :: SOLVE_DIVERGED = 5, SOLVE_SINGULAR = 6
  integer, parameter, public :: SOLVE_BREAKDOWN = 7, SOLVE_INNER_FAILED = 8
  integer, parameter, public :: SOLVE_EVALUATED = 9
  integer, parameter, public :: SOLVE_STORAGE_EXCEEDED = 10

  !-------------------------------------------------------------------!
  ! Type that models the result of a solve: the residual it reached,
  ! the one it began at, the iterations completed, and the reason it
  ! ended
  !-------------------------------------------------------------------!

  type, public :: solve_result
     real(dp) :: residual = 0.0_dp, initial_residual = 0.0_dp
     integer  :: iterations = 0, reason = SOLVE_NOT_STARTED
   contains
     procedure :: converged   => result_converged
     procedure :: failed      => result_failed
     procedure :: description => result_description
  end type solve_result

  ! How many of the last imbalances a rate is fitted over. Three would
  ! leave one degree of freedom for the scatter and no more, so five is
  ! the smallest window that gives the slope a usable standard error.
  integer, parameter :: window = 5

  !-------------------------------------------------------------------!
  ! Type that models the descent of an imbalance over an iteration: the
  ! imbalance it began at, the last window of those recorded, from
  ! which a rate is fitted, and whether any window has yet fallen
  ! significantly. Every iteration that stops by rate keeps one: the
  ! minimizer of its residual, and the design iteration of its
  ! stationarity.
  !
  !      record(r)       the first r is the initial; each shifts the window
  !      initial()       the imbalance the iteration began at
  !      samples()       the number recorded
  !      fit(...)        the slope of log r over the window and its error
  !      flattened()     fallen once, and the slope now inside its error
  !-------------------------------------------------------------------!

  type, public :: descent
     real(dp), private :: began_at = 0.0_dp
     real(dp), private :: last(window) = 0.0_dp
     integer , private :: recorded = 0
     logical , private :: fallen = .false.
   contains
     procedure :: record
     procedure :: initial
     procedure :: samples
     procedure :: fit
     procedure :: flattened
  end type descent

  !-------------------------------------------------------------------!
  ! Type that models a coarse space of a system's unknowns: the
  ! incidence of the system's unknowns on the coarse unknowns, a
  ! correspondence of pairs, each pair a row and a column, weighted. The
  ! prolongation of a correction splits each coarse value onto the rows
  ! of its pairs by their weights, P e; the restriction of a residual is
  ! the transpose traversal of the same pairs, each row's value split
  ! onto the columns of its pairs by the same weights, P^T r. A coarse correction solves P^T A P e = P^T r and adds P e.
  ! The aggregates of a two-grid multigrid are the coarse space of one
  ! unit weight a row; a predictor's solution, prolonged onto a block,
  ! spans the coarse space of the derivatives of its prolongation.
  !
  !      e (coarse)  --P-->    P e  (the system's unknowns)
  !      r           --P^T-->  P^T r (the coarse unknowns)
  !
  ! Coarse spaces compose: the space of tier III's unknowns on tier
  ! II's, then of tier II's on tier I's, is the space of tier III's on
  ! tier I's, a pair for each path, weighted by the product of its two
  ! pairs' weights,
  !
  !      P_31 = P_32 P_21
  !
  ! Its columns are compact: every coarse unknown is read by a row.
  !-------------------------------------------------------------------!

  type, public :: coarse_space
     integer               :: num_coarse = 0
     ! the pairs, from the system's unknowns to the coarse unknowns,
     ! and the same pairs from the coarse unknowns to the system's,
     ! each pair at the same place in both
     type(many_to_many)    :: pairs, transposed
     integer , allocatable :: rows(:), columns(:)
     real(dp), allocatable :: weights(:)
     ! the coarse unknown, as stated, of each compact column
     integer , allocatable :: stated(:)
   contains
     procedure :: prolonged  => coarse_space_prolonged
     procedure :: restricted => coarse_space_restricted
     procedure :: retained   => coarse_space_retained
     procedure :: composed   => coarse_space_composed
     procedure, private :: paired => coarse_space_paired
  end type coarse_space

  ! A coarse space of the entries of P, its columns made compact
  interface coarse_space
     module procedure coarse_space_of
  end interface coarse_space

  !-------------------------------------------------------------------!
  ! THE MEASURE OF A RESIDUAL. A minimizer compares its tolerance with
  ! the length of its residual, the Euclidean length of the rows by
  ! default. A measure weighs the rows before the length is taken,
  !
  !      |r|_W = | W r |,    W = diag(w)
  !
  ! and the minimizer's own norm takes the length, over the images.
  ! Newton's step descends any measure, d/dt |W F(x + t dq)|^2 =
  ! -2 |W F|^2, so that its line search remains valid. Newton alone
  ! reads a measure; it is an option, and none is the default.
  !
  !      weighted_measure(w)   rows weighed as stated: a program's
  !                            scales of its fields
  !      diagonal_measure()    w_i = 1 / sqrt(|J_ii|): where row i is
  !                            the stationarity of the unknown i, its
  !                            terms r_i q_i and J_ii q_i^2 are energies,
  !                            and the rows are measured in the units of
  !                            the square root of an energy, a rotation
  !                            through a translation by the radius of
  !                            gyration. Other rows, such as a scheme's
  !                            quadrature relations and the unit norm of
  !                            Euler parameters, keep the units of their
  !                            unknown. A row whose diagonal is zero, the
  !                            condition of a joint, is weighed by its
  !                            largest entry instead. Its weights are
  !                            taken from the first jacobian of each size
  !                            it is informed of; Newton forms that
  !                            jacobian at its start.
  !
  ! On the satellite neither group of its unknowns was found
  ! unconverged by the Euclidean length: measured in metres through the
  ! radius of gyration, its attitude's errors are a tenth to a twentieth
  ! of its place's, and the diagonal measure at 1e-7 (8.6 s, attitude to
  ! 1.9e-2) was less accurate than the Euclidean length at 1e-8 (8.8 s,
  ! 1.3e-4) in the same elapsed time.
  ! An extension states its own weights (weighted) and, where it reads
  ! the jacobian, its readiness (informed) and its reading (linearized).
  !-------------------------------------------------------------------!

  !-------------------------------------------------------------------!
  ! THE OBSERVER OF AN ITERATION. A minimizer with an observer
  ! passes it each iterate, the start as iteration 0 and each step's
  ! result after it, so that a quantity of the iterate, such as the
  ! power a scheme gives a march's block, is followed as the iteration
  ! converges, though the minimizer is not told what it is. Newton reads
  ! it; none is the default.
  !-------------------------------------------------------------------!

  type, abstract, public :: iterate_observer
   contains
     procedure(iterate_observed), deferred :: observed
  end type iterate_observer

  abstract interface
     subroutine iterate_observed(this, x, iteration)
       import :: iterate_observer, dp
       class(iterate_observer), intent(inout) :: this
       real(dp)               , intent(in)    :: x(:)
       integer                , intent(in)    :: iteration
     end subroutine iterate_observed
  end interface

  type, abstract, public :: residual_measure
   contains
     procedure(measure_weighted), deferred :: weighted
     procedure :: informed   => measure_informed
     procedure :: linearized => measure_linearized
  end type residual_measure

  abstract interface
     pure function measure_weighted(this, residual) result(w_r)
       import :: residual_measure, dp
       class(residual_measure), intent(in) :: this
       real(dp)               , intent(in) :: residual(:)
       real(dp), allocatable               :: w_r(:)
     end function measure_weighted
  end interface

  type, extends(residual_measure), public :: weighted_measure
     real(dp), allocatable :: weights(:)
   contains
     procedure :: weighted => weighted_measure_weighted
  end type weighted_measure

  type, extends(residual_measure), public :: diagonal_measure
     real(dp), allocatable :: weights(:)
   contains
     procedure :: weighted   => diagonal_measure_weighted
     procedure :: informed   => diagonal_measure_informed
     procedure :: linearized => diagonal_measure_linearized
  end type diagonal_measure

  public :: minimizer
  public :: state
  public :: restrict
  public :: state_tuple
  public :: saturated_sum

  !-------------------------------------------------------------------!
  ! Type that models the base: a stated operation, the graph it reads,
  ! and the tolerances every iteration honours
  !
  !      action, graph            the statement and its execution context
  !      coupling                 which unknowns depend on which
  !      unknown_domain U         the domain of the solution
  !      residual_domain Y        the codomain of the action
  !      affine                   R(0), the constant part
  !      stored                   the inputs fixed during the solve
  !      tolerance, criterion,    when the iteration stops
  !      limit_kind
  !-------------------------------------------------------------------!

  type, abstract, extends(operation) :: minimizer

     class(operation), allocatable :: action

     ! The execution context. The graph passed to the action when the
     ! action is applied, and nothing more. The graph is whatever the
     ! action needs to compute with (a mesh, a compatibility host, an
     ! interface) and the graph determines nothing of the solver's own
     ! structure.
     class(directed_graph), allocatable :: graph

     ! The dependent-variable coupling. Which unknowns depend on which:
     ! the stencil the structural algorithms need, and the only graph
     ! sweep_order is permitted to colour.
     !
     ! The coupling is optional when stated and has no fallback. A
     ! structure-free minimizer (gmres, conjugate gradient, newton) never
     ! reads the coupling and need never supply one. A structured
     ! minimizer (jacobi, gauss-seidel) receives the coupling from a
     ! caller that records which object owns the dependent axis, and
     ! stops the program if the coupling was not supplied.
     !
     ! coupling := graph is the error this component exists to prevent:
     ! the graph an action executes over does not determine which
     ! unknowns are coupled. Where the two are the same graph, the
     ! caller states so, at its own call site.
     class(directed_graph), allocatable :: coupling

     ! The unknown domain U: the domain of the solution, explicit when
     ! stated, identity preserved, never inferred from the host
     type(graph) :: unknown_domain
     integer     :: num_unknowns = 0

     ! The residual domain Y: the codomain of the action, read from the
     ! action itself when stated
     type(graph) :: residual_domain
     integer     :: num_residuals = 0

     ! How wide an entry is. One number per cell is the common case and
     ! the default; a state with several numbers per cell (a complex
     ! plane point, a species vector, a whole spatial field at one
     ! instant) declares the width when stated, and every procedure
     ! below then measures the entire vector instead of its first
     ! component.
     integer :: num_components = 1

     ! The block width. Unknowns that come in consecutive blocks of this
     ! width (a point's components, for example) and are coupled within
     ! the block far more strongly than across it, are smoothed one
     ! block at a time: the coupling stated is then over blocks, one
     ! vertex each, and the indicator reads a block's square submatrix.
     ! One is the default case, each unknown its own block.
     integer :: block_width = 1

     ! The reactions of an integral over the region, whose rows read
     ! every point of their moment and not their own unknown: a
     ! relaxation by blocks takes them out of their blocks. In the
     ! numbering of the rows, the same on every image
     integer, allocatable :: unrelaxed(:)

     real(dp), allocatable :: affine(:)

     ! The fixed inputs. Inputs fixed during this solve (a scheme's
     ! history, an action's parameters) applied after the unknown on
     ! every evaluation. Solve-context data: the solver varies the
     ! unknown and nothing else.
     type(stored_field), allocatable :: stored(:)

     integer  :: max_iterations = 1000
     real(dp) :: tolerance      = half_digits

     ! What the tolerance is measured against. relative divides the
     ! imbalance by the imbalance the iteration began with, which is
     ! the criterion whenever the target is a reduction. absolute
     ! compares the imbalance itself, which is the criterion only when
     ! the number has a meaning of its own: a functional driven under a
     ! stated value, and nothing else. balanced measures it against the
     ! two together, the imbalance begun at and the scale of the terms
     ! the imbalance sums, so that neither a far start nor a near one
     ! decides alone what the tolerance means:
     !
     !      relative     r <= tol r_0
     !      absolute     r <= tol
     !      balanced     r <= tol (r_0 + s)
     integer :: criterion = relative

     ! The scale of the terms the imbalance sums, s = || |J| |x| + |b| ||
     ! of a residual J x - b, which a balanced tolerance adds to the
     ! imbalance begun at; zero where the minimizer has not measured it
     real(dp) :: scale = 0.0_dp

     ! The residual a relative tolerance is measured against, where the
     ! iteration begins from a start better than its own: a block of a
     ! march begun from a predictor's solution, whose own start, the
     ! one its history gives, has this residual. The tolerance then
     ! means what it means without the predictor, rather than a
     ! reduction of a start already near the solution, which may lie
     ! below the rounding of the residual. Stored as the residual, so
     ! that it is measured as the iteration's own residuals are.
     ! Unallocated, the imbalance the iteration began at.
     real(dp), allocatable :: reference(:)

     ! How a residual is measured before the tolerance is compared:
     ! unallocated, by its Euclidean length (residual_measure)
     class(residual_measure), allocatable :: measure

     ! What follows each iterate: unallocated, nothing (iterate_observer)
     class(iterate_observer), allocatable :: observer

     ! Where the iteration stops when it has not converged. by_count
     ! stops at max_iterations. by_rate also stops where the imbalance
     ! has flattened, which is where the slope of its logarithm over the
     ! last few iterations is no longer distinguishable from zero
     ! against its own scatter.
     integer :: limit_kind = by_count

     ! The descent of the residual: the imbalance the iteration began
     ! at, and the last few recorded. Updated only by the
     ! residual-history procedures.
     type(descent), private :: residuals

     ! False whenever the operator is stated: a cached block diagonal is
     ! valid only for the operator it was evaluated from
     logical :: diagonal_valid = .false.

     type(solve_result), private :: final_result

     ! The account. The tally of the execution whose solve this is,
     ! bound by the caller for the duration of one solve and null
     ! between solves, so a stored minimizer copied with an execution
     ! references no other execution's tally.
     type(tally), pointer :: account => null()

     ! The distribution of the unknowns over the images: the part the
     ! caller states, or the whole on this image (replicated), and
     ! before any statement this image alone. Products of an explicit
     ! operator are formed on the owned rows after a halo update, and
     ! every inner product and norm is reduced over the images; on the
     ! whole, the products of the whole on one image
     type(exchange) :: distribution

   contains

     ! The account
     procedure :: bind_account
     procedure :: record_event

     ! The residual history and the stopping rules
     procedure :: initialize_residual_history
     procedure :: record_residual_norm
     procedure :: converged
     procedure :: stagnated
     procedure :: diverging
     procedure :: initial_residual_norm
     procedure :: terminated
     procedure :: record_result
     procedure :: result => minimizer_result

     ! The statement and the solver vocabulary
     procedure :: state
     procedure :: restrict
     procedure :: spanned
     procedure :: storage_entries
     procedure :: evaluate
     procedure :: matvec
     procedure :: imbalance
     procedure :: reads_products
     procedure :: inner_product
     procedure :: norm
     procedure :: measured
     procedure :: sweep_order
     procedure :: block_diagonal
     procedure :: reaction_places

     ! The operation interface: a solver is an operation, the one that
     ! solves its own stated action. apply solves from zero, so a solver
     ! composes wherever operations compose; a preconditioner is exactly
     ! this interface of an inner solver.
     procedure :: domain => solver_domain
     procedure :: apply  => solver_apply

     procedure(solve_interface), deferred :: solve

  end type minimizer

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the solve: drive || rhs - matvec(x) || under the
     ! tolerance, within the iteration limit. The achieved norm is
     ! reported whether or not the tolerance was met.
     !----------------------------------------------------------------!

     subroutine solve_interface(this, rhs, x, achieved)
       import :: minimizer, dp
       class(minimizer), intent(inout) :: this
       real(dp)        , intent(in)    :: rhs(:)
       real(dp)        , intent(inout) :: x(:)
       real(dp)        , intent(out)   :: achieved
     end subroutine solve_interface

  end interface

contains

  !===================================================================!
  ! Returns the coarse space of the entries (rows, columns, weights) of
  ! a prolongation, its entries of weight zero dropped and its columns
  ! made compact in order of first appearance: a coarse unknown no row
  ! reads, which would leave the coarse operator singular, has no
  ! column. Invalid input: entries of unequal counts, or an index below
  ! one.
  !===================================================================!

  pure function coarse_space_of(rows, columns, weights, compact) result(space)

    integer , intent(in)           :: rows(:), columns(:)
    real(dp), intent(in)           :: weights(:)
    logical , intent(in), optional :: compact
    type(coarse_space)             :: space

    integer, allocatable :: label(:)
    logical, allocatable :: nonzero(:)
    integer              :: e

    if (size(columns) /= size(rows) .or. size(weights) /= size(rows)) then
       error stop 'minimizer: a coarse space has a row, a column and a weight an entry'
    end if
    ! an entry of weight zero reads no coarse unknown
    nonzero = weights /= 0.0_dp
    space % rows    = pack(rows, nonzero)
    space % weights = pack(weights, nonzero)
    space % columns = pack(columns, nonzero)
    space % num_coarse = 0
    if (size(space % columns) == 0) then
       space % pairs      = many_to_many(reshape([integer ::], [2, 0]), 0, 0)
       space % transposed = space % pairs
       allocate(space % stated(0))
       return
    end if
    if (minval(space % rows) < 1 .or. minval(space % columns) < 1) then
       error stop 'minimizer: a coarse space''s indices begin at one'
    end if
    if (present(compact)) then
       if (.not. compact) then
          ! the columns' own numbering, compact as stated
          space % num_coarse = maxval(space % columns)
          space % stated = [(e, e = 1, space % num_coarse)]
          call space % paired()
          return
       end if
    end if
    allocate(label(maxval(space % columns)), source=0)
    allocate(space % stated(size(space % columns)))
    do e = 1, size(space % columns)
       if (label(space % columns(e)) == 0) then
          space % num_coarse = space % num_coarse + 1
          label(space % columns(e)) = space % num_coarse
          space % stated(space % num_coarse) = space % columns(e)
       end if
       space % columns(e) = label(space % columns(e))
    end do
    space % stated = space % stated(1:space % num_coarse)
    call space % paired()

  end function coarse_space_of

  !===================================================================!
  ! Forms the pairs of a coarse space, in both directions, from its
  ! rows and its compact columns
  !===================================================================!

  pure subroutine coarse_space_paired(this)

    class(coarse_space), intent(inout) :: this

    integer :: n

    n = size(this % rows)
    this % pairs      = many_to_many(reshape([this % rows, this % columns], [2, n], order=[2, 1]), &
         & maxval(this % rows), this % num_coarse)
    this % transposed = many_to_many(reshape([this % columns, this % rows], [2, n], order=[2, 1]), &
         & this % num_coarse, maxval(this % rows))

  end subroutine coarse_space_paired

  !===================================================================!
  ! Returns a correction on the coarse unknowns prolonged onto the n
  ! unknowns of the system, P e
  !===================================================================!

  pure function coarse_space_prolonged(this, e, n) result(x)

    class(coarse_space), intent(in) :: this
    real(dp)           , intent(in) :: e(:)
    integer            , intent(in) :: n
    real(dp), allocatable           :: x(:)

    allocate(x(n), source=0.0_dp)
    if (size(this % rows) == 0) return
    x(1:this % pairs % num_sources()) = this % pairs % split(e, this % weights)

  end function coarse_space_prolonged

  !===================================================================!
  ! Returns a residual of the system restricted onto the coarse
  ! unknowns, P^T r
  !===================================================================!

  pure function coarse_space_restricted(this, r) result(rc)

    class(coarse_space), intent(in) :: this
    real(dp)           , intent(in) :: r(:)
    real(dp), allocatable           :: rc(:)

    allocate(rc(this % num_coarse), source=0.0_dp)
    if (size(this % rows) == 0) return
    rc = this % transposed % split(r(1:this % pairs % num_sources()), this % weights)

  end function coarse_space_restricted

  !===================================================================!
  ! Returns this coarse space composed with the next one down, whose
  ! system's unknowns are this one's coarse unknowns as stated: a pair
  ! for each path from this space's rows to the next one's columns,
  ! weighted by the product of the weights of the two pairs it takes.
  ! The two meet in the stated numbering of the middle unknowns, not in
  ! this space's compact columns; a middle unknown the next space does
  ! not prolong ends its paths. The composed space reads the next one's
  ! coarse unknowns, in its columns.
  !
  !      P_31 = P_32 P_21:  composed(P_32, then=P_21) e = P_32 (P_21 e)
  !===================================================================!

  function coarse_space_composed(this, then) result(space)

    class(coarse_space), intent(in) :: this
    class(coarse_space), intent(in) :: then
    type(coarse_space)              :: space

    type(many_to_many)   :: first, second, paths
    integer, allocatable :: first_pair(:), second_pair(:), middle(:)
    integer              :: n

    if (size(this % rows) == 0 .or. size(then % rows) == 0) then
       space = coarse_space_of([integer ::], [integer ::], [real(dp) ::])
       return
    end if
    ! the middle unknowns as stated, on both sides
    middle = this % stated(this % columns)
    n = max(maxval(middle), maxval(then % rows))
    first  = many_to_many(reshape([this % rows, middle], [2, size(middle)], order=[2, 1]), maxval(this % rows), n)
    second = many_to_many(reshape([then % rows, then % columns], [2, size(then % rows)], order=[2, 1]), n, &
         & then % num_coarse)
    call compose(first, second, paths, first_pair, second_pair)
    if (paths % count() == 0) then
       space = coarse_space_of([integer ::], [integer ::], [real(dp) ::])
       return
    end if
    space = coarse_space_of(paths % pair_sources(), paths % pair_targets(), &
         & this % weights(first_pair) * then % weights(second_pair), compact=.false.)
    ! the next space's coarse unknowns, every one of them
    space % num_coarse = then % num_coarse
    space % stated     = then % stated
    call space % paired()

  end function coarse_space_composed

  !===================================================================!
  ! Returns the coarse space of the unknowns a minimizer retains, at(i)
  ! the unknown of the system it reads i-th: each row renumbered by its
  ! place in at, a row not retained dropped, and the columns made
  ! compact again
  !
  !      at = 3 5 6     row 5 -> 2, row 4 dropped
  !===================================================================!

  pure function coarse_space_retained(this, at) result(space)

    class(coarse_space), intent(in) :: this
    integer            , intent(in) :: at(:)
    type(coarse_space)              :: space

    integer, allocatable :: place(:)
    logical, allocatable :: retained_row(:)
    integer              :: i, k

    allocate(place(0), source=0)
    if (size(this % rows) > 0) place = [place, spread(0, 1, maxval(this % rows))]
    if (size(at) > 0) then
       if (maxval(at) > size(place)) place = [place, spread(0, 1, maxval(at) - size(place))]
    end if
    do i = 1, size(at)
       place(at(i)) = i
    end do
    allocate(retained_row(size(this % rows)))
    do k = 1, size(this % rows)
       retained_row(k) = place(this % rows(k)) > 0
    end do
    space = coarse_space_of(place(pack(this % rows, retained_row)), pack(this % columns, retained_row), &
         & pack(this % weights, retained_row))
    ! the stated coarse unknown of each column through both compactions
    space % stated = this % stated(space % stated)

  end function coarse_space_retained

  !===================================================================!
  ! States the coarse space a coarse correction corrects along. A
  ! minimizer without a coarse correction has no use for one; a
  ! minimizer with children passes it to the one that solves its
  ! linear systems.
  !===================================================================!

  subroutine spanned(this, by)

    class(minimizer)  , intent(inout) :: this
    type(coarse_space), intent(in)    :: by

    ! Names the arguments, which a minimizer without a coarse
    ! correction does not read, to keep the compiler from warning
    associate (u1 => this, u2 => by); end associate

  end subroutine spanned

  !===================================================================!
  ! Binds the tally the solves that follow record into, or null. A
  ! minimizer with children binds theirs as well.
  !===================================================================!

  subroutine bind_account(this, account)

    class(minimizer)    , intent(inout) :: this
    type(tally), pointer, intent(in)    :: account

    this % account => account

  end subroutine bind_account

  !===================================================================!
  ! Records one event into the bound tally; nothing when unbound
  !===================================================================!

  subroutine record_event(this, event)

    class(minimizer), intent(in) :: this
    integer         , intent(in) :: event

    if (associated(this % account)) call this % account % record(event)

  end subroutine record_event

  !===================================================================!
  ! Initializes the residual history: the imbalance an iteration begins
  ! at, against which a relative tolerance is measured, and the last
  ! few recorded, from which a rate is fitted. Initialization clears the
  ! history, and the first recorded residual defines the relative
  ! tolerance.
  !===================================================================!

  subroutine initialize_residual_history(this)

    class(minimizer), intent(inout) :: this

    this % residuals    = descent()
    this % final_result = solve_result()

  end subroutine initialize_residual_history

  !===================================================================!
  ! Records an imbalance: the first is the initial residual; each one
  ! shifts the window of the last five, and a window whose fitted slope
  ! is significantly below zero records that the residual has
  ! decreased
  !===================================================================!

  subroutine record_residual_norm(this, imbalance)

    class(minimizer), intent(inout) :: this
    real(dp)        , intent(in)    :: imbalance

    call this % residuals % record(imbalance)

  end subroutine record_residual_norm

  !===================================================================!
  ! Records an imbalance in a descent: the first is the initial; each
  ! one shifts the window of the last five, and a window whose fitted
  ! slope is significantly below zero records that the imbalance has
  ! fallen
  !===================================================================!

  subroutine record(this, imbalance)

    class(descent), intent(inout) :: this
    real(dp)      , intent(in)    :: imbalance

    real(dp) :: slope, error
    logical  :: regression_defined
    integer  :: i

    if (this % recorded == 0) then
       this % began_at = imbalance
    end if

    do i = 1, window - 1
       this % last(i) = this % last(i + 1)
    end do
    this % last(window) = imbalance

    this % recorded = this % recorded + 1

    if (.not. all(ieee_is_finite(this % last))) return
    call this % fit(slope, error, regression_defined)
    if (regression_defined .and. slope < -error) this % fallen = .true.

  end subroutine record

  !===================================================================!
  ! Returns the imbalance a descent began at, and the number recorded
  !===================================================================!

  pure real(dp) function initial(this) result(imbalance)

    class(descent), intent(in) :: this

    imbalance = this % began_at

  end function initial

  pure integer function samples(this) result(count)

    class(descent), intent(in) :: this

    count = this % recorded

  end function samples

  !===================================================================!
  ! Returns whether the imbalance meets the tolerance. Relative divides
  ! by the imbalance the iteration began at, or by the reference where
  ! one is stated; absolute does not divide at all; balanced divides by
  ! the imbalance begun at and the scale of the terms together. A
  ! criterion that is none of these stops the program.
  !
  ! The relative test is taken on the exponents and the fractions, so
  ! that no product underflows and no ratio overflows:
  !
  !      r = f_r 2^(e_r),  tol = f_t 2^(e_t),  r_0 = f_0 2^(e_0),  f in [1/2, 1)
  !      r <= tol r_0   iff   f_r 2^d <= f_t f_0,   d = e_r - e_t - e_0
  !
  !      d <= -2      true, f_r 2^d < 1/4 <= f_t f_0
  !      d = -1, 0    the fractions compared
  !      d >= 1       false, f_r 2^d >= 1 > f_t f_0
  !===================================================================!

  logical function converged(this, imbalance) result(criterion_met)

    class(minimizer), intent(in) :: this
    real(dp)        , intent(in) :: imbalance
    integer                      :: relative_exponent
    real(dp)                     :: began_at
    character(len=250)           :: message

    criterion_met = .false.
    began_at = this % residuals % initial()
    if (allocated(this % reference)) then
       if (this % measured(this % reference) > 0.0_dp) began_at = this % measured(this % reference)
    end if
    if (.not. ieee_is_finite(imbalance) .or. .not. ieee_is_finite(began_at)) return
    if (imbalance < 0.0_dp) return
    if (.not. ieee_is_finite(this % tolerance)) return
    if (this % tolerance < 0.0_dp) return
    select case (this % criterion)
    case (relative)
       if (imbalance == 0.0_dp) then
          criterion_met = .true.
          return
       end if
       if (began_at <= 0.0_dp .or. this % tolerance == 0.0_dp) return
       ! Compare r <= tolerance*r0 without an underflowing product or an
       ! overflowing ratio. The fractions lie in [1/2, 1).
       relative_exponent = exponent(imbalance) - exponent(this % tolerance) - exponent(began_at)
       if (relative_exponent <= -2) then
          criterion_met = .true.
       else if (relative_exponent <= 0) then
          criterion_met = scale(fraction(imbalance), relative_exponent) <= &
               & fraction(this % tolerance) * fraction(began_at)
       end if
    case (absolute)
       criterion_met = imbalance <= this % tolerance
    case (balanced)
       criterion_met = imbalance <= this % tolerance * (began_at + this % scale)
    case default
       write(message,'(a,i0)') 'minimizer: a tolerance must be measured relative, absolute or balanced; &
            &this % criterion = ', this % criterion
       error stop trim(message)
    end select

  end function converged

  !===================================================================!
  ! Returns whether the imbalance has stopped falling: the slope of its
  ! logarithm over the last window against the standard error of that
  ! slope. A descent still under way has a slope far outside its own
  ! error; scatter about a lower bound has a slope inside it. No
  ! constant is chosen here except the width of the window, and no scale
  ! enters, the slope of a logarithm being dimensionless.
  !
  !      log |r|
  !        | *
  !        |    *                     |slope| > error: descending
  !        |       *
  !        |          * * * * *       |slope| < error: flattened
  !        +--------------------- iteration
  !                  |<-window->|
  !===================================================================!

  logical function stagnated(this) result(is_stagnating)

    class(minimizer), intent(in) :: this

    is_stagnating = this % residuals % flattened()

  end function stagnated

  logical function flattened(this) result(is_flat)

    class(descent), intent(in) :: this

    real(dp) :: slope, error
    logical  :: regression_defined

    call this % fit(slope, error, regression_defined)
    is_flat = regression_defined .and. this % fallen .and. abs(slope) < error

  end function flattened

  !===================================================================!
  ! Returns the slope of the logarithm of the last window of
  ! imbalances, by least squares, and the standard error of that slope,
  ! sqrt(scatter / (window - 2) / sxx). Not usable until the window is
  ! full, and not usable where an imbalance has reached zero, there
  ! being no logarithm of it.
  !===================================================================!

  subroutine fit(this, slope, error, regression_defined)

    class(descent), intent(in)  :: this
    real(dp)      , intent(out) :: slope, error
    logical       , intent(out) :: regression_defined

    real(dp) :: x(window), y(window), mx, my, sxx, sxy, scatter
    integer  :: i

    slope  = 0.0_dp
    error  = 0.0_dp
    regression_defined = .false.

    if (this % recorded < window) return
    if (.not. all(ieee_is_finite(this % last))) return

    do i = 1, window
       if (this % last(i) <= 0.0_dp) return
       x(i) = real(i, dp)
       y(i) = log(this % last(i))
    end do

    mx  = sum(x) / real(window, dp)
    my  = sum(y) / real(window, dp)
    sxx = sum((x - mx) ** 2)
    sxy = sum((x - mx) * (y - my))

    slope   = sxy / sxx
    scatter = sum((y - (my + slope * (x - mx))) ** 2)
    error   = sqrt(scatter / real(window - 2, dp) / sxx)

    regression_defined = .true.

  end subroutine fit

  !===================================================================!
  ! Returns whether the imbalance is diverging: above the imbalance the
  ! iteration began at, growing, and at the least rate consistent with
  ! the window (the slope less its error) projected to exceed the
  ! largest representable number before the iteration limit is reached,
  !
  !      log r + (slope - error) (iterations remaining) > log(huge)
  !
  ! An early rise that later descends is not divergence: its projection
  ! over the remaining iterations stays finite. The one limit named is
  ! the arithmetic's own.
  !===================================================================!

  logical function diverging(this, imbalance) result(satisfied)

    class(minimizer), intent(in) :: this
    real(dp)        , intent(in) :: imbalance

    real(dp) :: slope, error, remaining
    logical  :: regression_defined

    satisfied = .false.
    if (.not. ieee_is_finite(imbalance) .or. .not. ieee_is_finite(this % residuals % initial())) return
    if (imbalance <= this % residuals % initial() .or. imbalance <= 0.0_dp) return

    call this % residuals % fit(slope, error, regression_defined)
    if (.not. regression_defined .or. slope <= error) return

    remaining = real(max(this % max_iterations - this % residuals % samples(), 0), dp)
    satisfied = log(imbalance) + (slope - error) * remaining > log(huge(1.0_dp))

  end function diverging

  !===================================================================!
  ! Returns the imbalance the iteration began at
  !===================================================================!

  pure real(dp) function initial_residual_norm(this) result(imbalance)

    class(minimizer), intent(in) :: this

    imbalance = this % residuals % initial()

  end function initial_residual_norm

  !===================================================================!
  ! Returns whether an iteration stops at this imbalance: recorded,
  ! then tested, converged; or not a number; or above the largest
  ! representable number; or diverging; or the iteration limit reached.
  ! Every iteration in the hierarchy evaluates this one predicate on the
  ! imbalance just measured, and the loop around it belongs to the
  ! member.
  !===================================================================!

  logical function terminated(this, imbalance, iteration) result(is_terminated)

    class(minimizer), intent(inout) :: this
    real(dp)        , intent(in)    :: imbalance
    integer         , intent(in)    :: iteration

    call this % record_residual_norm(imbalance)
    call this % record_result(imbalance, iteration)
    is_terminated = this % final_result % reason /= SOLVE_CONTINUE

  end function terminated

  !===================================================================!
  ! Records a result: the true residual and the number of completed
  ! iterations, and the reason, the one given or the first that
  ! applies, in this order. Recording it does not add a second
  ! convergence sample.
  !
  !      the test                        the reason
  !      a reason given                  that reason
  !      not finite                      SOLVE_NONFINITE
  !      converged                       SOLVE_CONVERGED
  !      above huge / 2, or diverging    SOLVE_DIVERGED
  !      the iterations exhausted        SOLVE_EXHAUSTED
  !      by_rate, and stagnated          SOLVE_STAGNATED
  !      otherwise                       SOLVE_CONTINUE
  !===================================================================!

  subroutine record_result(this, imbalance, iteration, reason)
    class(minimizer), intent(inout)        :: this
    real(dp)        , intent(in)           :: imbalance
    integer         , intent(in)           :: iteration
    integer         , intent(in), optional :: reason
    character(len=250)                     :: message
    this % final_result % residual = imbalance
    this % final_result % initial_residual = this % residuals % initial()
    this % final_result % iterations = iteration
    if (present(reason)) then
       this % final_result % reason = reason
    else if (.not. ieee_is_finite(imbalance)) then
       this % final_result % reason = SOLVE_NONFINITE
    else if (this % converged(imbalance)) then
       this % final_result % reason = SOLVE_CONVERGED
    else if (imbalance > huge(1.0_dp) / 2.0_dp) then
       this % final_result % reason = SOLVE_DIVERGED
    else if (this % diverging(imbalance)) then
       this % final_result % reason = SOLVE_DIVERGED
    else if (iteration >= this % max_iterations) then
       this % final_result % reason = SOLVE_EXHAUSTED
    else if (this % limit_kind == by_rate .and. this % stagnated()) then
       this % final_result % reason = SOLVE_STAGNATED
    else
       this % final_result % reason = SOLVE_CONTINUE
    end if
    if (this % limit_kind /= by_count .and. this % limit_kind /= by_rate) then
       write(message,'(a,i0)') 'minimizer: an iteration limit must be counted or taken from the &
            &rate; this % limit_kind = ', this % limit_kind
       error stop trim(message)
    end if
  end subroutine record_result

  !===================================================================!
  ! Returns the result of the last solve
  !===================================================================!

  pure function minimizer_result(this) result(outcome)
    class(minimizer), intent(in) :: this
    type(solve_result)           :: outcome
    outcome = this % final_result
  end function minimizer_result

  !===================================================================!
  ! Returns whether the solve converged
  !===================================================================!

  pure logical function result_converged(this) result(satisfied)
    class(solve_result), intent(in) :: this
    satisfied = this % reason == SOLVE_CONVERGED
  end function result_converged

  !===================================================================!
  ! Returns whether the solve failed. Exhaustion and stagnation can
  ! supply an approximate correction. These reasons instead report a
  ! numerical failure of that correction (nonfinite, diverged,
  ! singular, breakdown, inner failed), or a construction refused within
  ! its storage limit, which supplies no correction at all.
  !===================================================================!

  pure logical function result_failed(this) result(satisfied)
    class(solve_result), intent(in) :: this
    satisfied = (this % reason >= SOLVE_NONFINITE .and. this % reason <= SOLVE_INNER_FAILED) &
         & .or. this % reason == SOLVE_STORAGE_EXCEEDED
  end function result_failed

  !===================================================================!
  ! Returns the reason in words
  !===================================================================!

  pure function result_description(this) result(description)
    class(solve_result), intent(in)  :: this
    character(len=:)   , allocatable :: description
    select case (this % reason)
    case (SOLVE_NOT_STARTED); description = 'not started'
    case (SOLVE_CONTINUE); description = 'iteration in progress'
    case (SOLVE_CONVERGED); description = 'converged'
    case (SOLVE_EXHAUSTED); description = 'iteration limit reached'
    case (SOLVE_STAGNATED); description = 'residual stagnated'
    case (SOLVE_NONFINITE); description = 'nonfinite residual'
    case (SOLVE_DIVERGED); description = 'residual diverged'
    case (SOLVE_SINGULAR); description = 'singular matrix'
    case (SOLVE_BREAKDOWN); description = 'linear iteration breakdown'
    case (SOLVE_INNER_FAILED); description = 'inner solve failed'
    case (SOLVE_EVALUATED); description = 'schedule evaluated'
    case (SOLVE_STORAGE_EXCEEDED); description = 'storage limit exceeded'
    case default; description = 'invalid solve result'
    end select
  end function result_description

  !===================================================================!
  ! States the operation and the graph it reads. The affine part is
  ! evaluated here, once, for a minimizer that reads products of its
  ! statement: the operation applied to the zero state is the
  ! contribution of its boundary values and sources alone.
  !===================================================================!

  subroutine state(this, action, context, unknown_domain, num_unknowns, &
       & num_components, coupling, stored_inputs)

    class(minimizer)     , intent(inout)        :: this
    class(operation)     , intent(in)           :: action
    class(directed_graph), intent(in)           :: context
    type(graph)          , intent(in)           :: unknown_domain
    integer              , intent(in)           :: num_unknowns
    integer              , intent(in), optional :: num_components
    class(directed_graph), intent(in), optional :: coupling
    type(stored_field)   , intent(in), optional :: stored_inputs(:)

    real(dp), allocatable :: zero(:)
    integer               :: n
    character(len=250)    :: message

    call this % initialize_residual_history()
    if (allocated(this % action)) deallocate(this % action)
    allocate(this % action, source=action)
    if (allocated(this % graph)) deallocate(this % graph)
    allocate(this % graph, source=context)

    ! The inputs fixed during this solve follow the unknown in every
    ! evaluation, the affine part's included
    if (allocated(this % stored)) deallocate(this % stored)
    if (present(stored_inputs)) allocate(this % stored, source=stored_inputs)

    ! The dependent-variable coupling arrives explicit or not at all. No
    ! fallback to the execution context: a solver that needs structure
    ! and was given none stops the program when it reads the coupling,
    ! rather than colouring the execution context.
    if (allocated(this % coupling)) deallocate(this % coupling)
    if (present(coupling)) allocate(this % coupling, source=coupling)

    this % num_components = 1
    if (present(num_components)) this % num_components = max(num_components, 1)

    ! The solver reads one right-hand side with the configured width
    call this % declare_arguments(1, [contract(FIELD_REAL, this % num_components)])

    ! The unknown domain arrives explicit and identity-preserving. No
    ! hidden fallback to the host's vertices: a caller that means
    ! vertices passes them at its own call site.
    this % unknown_domain = unknown_domain
    this % num_unknowns   = num_unknowns

    ! The residual domain is the action's own codomain
    call action % domain(context, this % residual_domain, this % num_residuals)

    n = this % num_unknowns

    ! The distribution: the part the caller states, or the whole of
    ! this statement on this image, formed again at each statement
    if (this % distribution % identity .or. .not. allocated(this % distribution % whole_index)) then
       this % distribution = replicated(n * this % num_components)
    end if

    ! The constant part is the statement at the zero state. A(0) is the
    ! contribution of boundary values and sources alone when
    ! A(x) = A(0) + L x, and matvec and the operations built on it, the
    ! operations of a linear solve, are its only readers. A statement
    ! whose domain excludes the zero state, as the radial oscillator's
    ! nu / q**3 does, is not evaluated there and declares no constant
    ! part; nor is the statement of a minimizer that reads no product
    ! of it, Newton's, which evaluates its residual and solves the
    ! jacobian's system by its inner minimizer.
    if (allocated(this % affine)) deallocate(this % affine)
    if (this % reads_products() .and. action % defined_at_zero()) then
       allocate(zero(n * this % num_components))
       zero = 0.0_dp
       call evaluate(this, zero, this % affine)

       ! Classification is not admissibility: U and Y stay distinct
       ! identities, but this solver family is square, the scalar
       ! dimensions must agree. A rectangular least-squares family may
       ! support R^n -> R^m later; none exists yet.
       if (size(this % affine) /= n * this % num_components) then
          write(message,'(a,i0,a,i0)') 'minimization: the current solver family requires equal &
               &unknown and residual value dimensions; size(affine) = ', size(this % affine), &
               & ', n * num_components = ', n * this % num_components
          error stop trim(message)
       end if
    else
       allocate(this % affine(0))
    end if

    this % diagonal_valid = .false.

  end subroutine state

  !===================================================================!
  ! Returns whether the minimizer reads products of its statement, the
  ! matrix-vector product A x = R(x) - R(0) that subtracts the statement
  ! at the zero state: a linear solve does, and its statement's affine
  ! part is evaluated where it is stated
  !===================================================================!

  logical function reads_products(this)
    class(minimizer), intent(in) :: this
    associate (unused => this)
    end associate
    reads_products = .true.
  end function reads_products

  !===================================================================!
  ! Restricts the minimizer to a selected domain. selected(i) is the
  ! whole index of the i-th unknown of the selected domain: an injective
  ! map of the selected domain into the whole. The family is square, so
  ! the selected residual rows are the rows of the same indices.
  !
  ! The base restricts what every minimizer owns. The block layout is
  ! preserved: a selection is whole blocks of the stated width, aligned
  ! as the whole numbers them, in block order,
  !
  !      block_width 2     selected 3 4 7 8     valid
  !                        selected 3 5         invalid, splits blocks
  !                        selected 2 3         invalid, misaligned
  !
  ! Every quantity evaluated on the whole domain (the statement, its
  ! affine part, the coupling, the stored inputs, the block diagonal,
  ! the residual history) is invalid on the selected domain and is
  ! discarded. The operator on the selected domain, the whole
  ! constrained to the selection with its exterior fixed, is stated
  ! afterwards; its affine part R_s(0) is then the exterior
  ! contribution. Stopping rules, the block width and the component
  ! width are the same on the selection.
  !
  ! A minimizer owning metadata indexed by the whole, or children over
  ! domains derived from it, overrides this: it calls this base, maps
  ! its metadata through the selection, and restricts each child by the
  ! selection induced on the child's domain.
  !
  ! Invalid input: an empty selection, an index below one or beyond the
  ! stated unknowns, a repeated index, or a selection that splits or
  ! misaligns a block.
  !===================================================================!

  subroutine restrict(this, selected)

    class(minimizer), intent(inout) :: this
    integer         , intent(in)    :: selected(:)

    logical, allocatable :: chosen(:)
    integer              :: i, b, w, nb
    character(len=250)   :: message

    if (size(selected) < 1) then
       error stop 'minimization: a restriction must select an unknown at least; selected is empty'
    end if
    if (any(selected < 1)) then
       write(message,'(a,i0)') 'minimization: every selected index must belong to the whole &
            &domain; minval(selected) = ', minval(selected)
       error stop trim(message)
    end if
    if (this % num_unknowns > 0) then
       if (any(selected > this % num_unknowns)) then
          write(message,'(a,i0,a,i0)') 'minimization: every selected index must belong to the &
               &whole domain; maxval(selected) = ', maxval(selected), ', num_unknowns = ', &
               & this % num_unknowns
          error stop trim(message)
       end if
    end if
    allocate(chosen(maxval(selected)), source=.false.)
    do i = 1, size(selected)
       if (chosen(selected(i))) then
          write(message,'(a,i0,a,i0)') 'minimization: a restriction must select each unknown &
               &once; selected(', i, ') repeats the index ', selected(i)
          error stop trim(message)
       end if
       chosen(selected(i)) = .true.
    end do

    w = this % block_width
    if (w > 1) then
       nb = size(selected) / w
       if (nb * w /= size(selected)) then
          write(message,'(a,i0,a,i0)') 'minimization: a restriction must select whole blocks; &
               &size(selected) = ', size(selected), ' is not a multiple of block_width = ', w
          error stop trim(message)
       end if
       do b = 1, nb
          if (mod(selected((b - 1) * w + 1) - 1, w) /= 0) then
             write(message,'(a,i0,a,i0)') 'minimization: a restriction must select whole blocks; &
                  &block ', b, ' starts at unaligned index ', selected((b - 1) * w + 1)
             error stop trim(message)
          end if
          do i = 2, w
             if (selected((b - 1) * w + i) /= selected((b - 1) * w + 1) + i - 1) then
                write(message,'(a,i0,a,i0,a,i0)') 'minimization: a restriction must select whole &
                     &blocks; block ', b, ' entry ', i, ' is not contiguous with the block''s &
                     &first index ', selected((b - 1) * w + 1)
                error stop trim(message)
             end if
          end do
       end do
    end if

    if (allocated(this % action))   deallocate(this % action)
    if (allocated(this % graph))    deallocate(this % graph)
    if (allocated(this % coupling)) deallocate(this % coupling)
    if (allocated(this % stored))   deallocate(this % stored)
    if (allocated(this % affine))   deallocate(this % affine)
    this % num_unknowns   = 0
    this % num_residuals  = 0
    this % diagonal_valid = .false.
    call this % initialize_residual_history()

  end subroutine restrict

  !===================================================================!
  ! Returns the entries a minimizer retains for a statement over
  ! num_unknowns unknowns beyond a fixed number of vectors over them: a
  ! factorisation, a Krylov basis, a block diagonal, a complement, and
  ! its children's. An enclosing minimizer with a storage limit reads
  ! this before stating its inner minimizer, so a requirement beyond
  ! the limit is refused before the allocation. The base retains none.
  !===================================================================!

  pure integer(int64) function storage_entries(this, num_unknowns) result(entries)

    class(minimizer), intent(in) :: this
    integer         , intent(in) :: num_unknowns

    associate (u1 => this, u2 => num_unknowns); end associate
    entries = 0_int64

  end function storage_entries

  !===================================================================!
  ! Returns a + b in 64-bit integers, the largest representable value
  ! where the sum exceeds it: a storage requirement beyond every limit
  ! is reported as such, never as a wrapped count
  !===================================================================!

  pure integer(int64) function saturated_sum(a, b) result(total)

    integer(int64), intent(in) :: a, b

    if (a < 0_int64 .or. b < 0_int64) then
       error stop 'minimization: a storage requirement must be a nonnegative count, but a &
            &negative term was passed to saturated_sum'
    end if
    if (a > huge(a) - b) then
       total = huge(a)
    else
       total = a + b
    end if

  end function saturated_sum

  !===================================================================!
  ! Returns the inputs a statement is evaluated on at the state x: x
  ! stored on the unknown domain, n members of the given width, then
  ! the fixed inputs where given. The residual and every tangent taken
  ! of it are built on this one tuple, so they linearize the same
  ! function.
  !
  !      inputs  =  [ x on U,  stored(1),  stored(2),  ... ]
  !===================================================================!

  function state_tuple(domain, n, components, x, stored) result(inputs)

    type(graph)       , intent(in)           :: domain
    integer           , intent(in)           :: n, components
    real(dp)          , intent(in)           :: x(:)
    type(stored_field), intent(in), optional :: stored(:)
    type(stored_field), allocatable          :: inputs(:)

    type(stored_field)       :: state
    type(typed_field_domain) :: unknowns

    unknowns = typed_field_domain(domain, n, components)
    state    = unknowns % state(x)

    if (present(stored)) then
       inputs = [state, stored]
    else
       inputs = [state]
    end if

  end function state_tuple

  !===================================================================!
  ! Evaluates the operation unmodified, affine part included. The input
  ! tuple the operation was applied on is returned when requested, so
  ! that a jacobian frozen on that tuple linearizes the function that
  ! was evaluated.
  !===================================================================!

  subroutine evaluate(this, x, y, inputs)

    class(minimizer)               , intent(in)            :: this
    real(dp)                       , intent(in)            :: x(:)
    real(dp), allocatable          , intent(out)           :: y(:)
    type(stored_field), allocatable, intent(out), optional :: inputs(:)

    type(stored_field), allocatable :: tuple(:)
    class(field)      , allocatable :: image
    character(len=250)              :: message

    if (.not. allocated(this % action)) then
       error stop 'minimization: evaluate was called before the operator was stated on the &
            &solver domain; this % action is not allocated'
    end if
    tuple = state_tuple(this % unknown_domain, this % num_unknowns, this % num_components, x, this % stored)
    call this % action % apply(this % graph, this % action % bind(tuple), image)

    if (.not. image % defined_on(this % residual_domain)) then
       error stop 'minimization: the action returned a field that is not defined on the &
            &statement''s residual domain'
    end if

    call image % real_vector(y)

    ! A statement with no constant part was not evaluated when it was
    ! stated, so the family's squareness is checked here instead
    if (size(this % affine) == 0 .and. this % num_unknowns > 0) then
       if (size(y) /= this % num_unknowns * this % num_components) then
          write(message,'(a,i0,a,i0)') 'minimization: the current solver family requires equal &
               &unknown and residual value dimensions; size(y) = ', size(y), ', num_unknowns * &
               &num_components = ', this % num_unknowns * this % num_components
          error stop trim(message)
       end if
    end if

    if (present(inputs)) call move_alloc(tuple, inputs)

  end subroutine evaluate

  !===================================================================!
  ! Returns the matrix-vector product A x = R(x) - R(0), the first of
  ! the solver's operations, each a delegation. An explicit operator
  ! forms its owned rows from the state with its halo updated.
  !===================================================================!

  subroutine matvec(this, x, y)

    class(minimizer)     , intent(in)  :: this
    real(dp)             , intent(in)  :: x(:)
    real(dp), allocatable, intent(out) :: y(:)
    character(len=250)                 :: message

    real(dp), allocatable :: xh(:)

    ! An explicit operator: the owned rows of A x from the state with
    ! its halo updated, zero elsewhere
    select type (a => this % action)
    type is (stencil)
       xh = x
       call this % distribution % gather(xh)
       allocate(y(size(x)), source=0.0_dp)
       call a % row_product(this % distribution % owned, xh, y)
       call this % distribution % add_summed_rows(xh, y)
       return
    end select

    call evaluate(this, x, y)

    ! A x is the statement less its value at the zero state, which a
    ! statement whose domain excludes that state does not have
    if (size(this % affine) /= size(y)) then
       write(message,'(a,i0,a,i0)') 'minimization: a matrix-vector product subtracts the &
            &statement at the zero state, which lies outside this statement''s domain; &
            &size(affine) = ', size(this % affine), ', size(y) = ', size(y)
       error stop trim(message)
    end if

    y = y - this % affine

  end subroutine matvec

  !===================================================================!
  ! Returns the linear solver imbalance: rhs - A x, where A is the
  ! action with its affine part removed by matvec. Iterative solvers
  ! call this one procedure instead of each assembling the residual.
  !===================================================================!

  subroutine imbalance(this, rhs, x, r)

    class(minimizer)     , intent(in)  :: this
    real(dp)             , intent(in)  :: rhs(:), x(:)
    real(dp), allocatable, intent(out) :: r(:)

    call this % matvec(x, r)
    r = rhs - r

  end subroutine imbalance

  !===================================================================!
  ! Returns the inner product sum u v: the sum of the owned products,
  ! reduced over the images
  !===================================================================!

  real(dp) function inner_product(this, u, v) result(prod)

    class(minimizer), intent(in) :: this
    real(dp)        , intent(in) :: u(:), v(:)

    integer :: owned

    ! A sum reduction of u weighted by v is the sum of the products,
    ! taken here without a field allocated to store one number
    owned = this % distribution % num_owned(size(u))
    prod  = this % distribution % total(sum(u(:owned) * v(:owned)))

  end function inner_product

  !===================================================================!
  ! Returns the Euclidean norm: each image's norm of its owned entries
  ! combined as largest * sqrt(sum (own/largest)^2)
  !===================================================================!

  real(dp) function norm(this, u) result(length)

    class(minimizer), intent(in) :: this
    real(dp)        , intent(in) :: u(:)

    real(dp) :: own, largest

    ! Each image's norm of its owned entries, then the norm of those,
    ! scaled by the largest so that the squares neither overflow nor
    ! underflow; on one image the norm itself
    own     = euclidean_norm(u(:this % distribution % num_owned(size(u))))
    largest = this % distribution % maximum(own)
    length  = largest
    if (largest == 0.0_dp .or. .not. ieee_is_finite(largest)) return
    length  = largest * sqrt(this % distribution % total((own / largest) ** 2))

  end function norm

  !===================================================================!
  ! Returns a residual measured: the length of the residual weighed by
  ! the measure, its Euclidean length where none is stated
  !===================================================================!

  real(dp) function measured(this, residual) result(length)

    class(minimizer), intent(in) :: this
    real(dp)        , intent(in) :: residual(:)

    if (allocated(this % measure)) then
       length = this % norm(this % measure % weighted(residual))
    else
       length = this % norm(residual)
    end if

  end function measured

  !===================================================================!
  ! A measure that reads no jacobian is informed from the start, and
  ! its reading of one does nothing
  !===================================================================!

  pure logical function measure_informed(this, num_rows) result(ready)
    class(residual_measure), intent(in) :: this
    integer                , intent(in) :: num_rows
    ready = .true.
  end function measure_informed

  subroutine measure_linearized(this, rows, columns, weights, num_rows)
    class(residual_measure), intent(inout) :: this
    integer                , intent(in)    :: rows(:), columns(:)
    real(dp)               , intent(in)    :: weights(:)
    integer                , intent(in)    :: num_rows
  end subroutine measure_linearized

  !===================================================================!
  ! Returns the rows weighed as stated. Invalid input: a residual of
  ! another number of rows than the weights.
  !===================================================================!

  pure function weighted_measure_weighted(this, residual) result(w_r)

    class(weighted_measure), intent(in) :: this
    real(dp)               , intent(in) :: residual(:)
    real(dp), allocatable               :: w_r(:)

    if (.not. allocated(this % weights)) error stop 'operation_minimizer: a weighted measure without weights'
    if (size(this % weights) /= size(residual)) &
         & error stop 'operation_minimizer: a weighted measure weighs as many rows as it has weights'
    w_r = this % weights * residual

  end function weighted_measure_weighted

  !===================================================================!
  ! Returns the rows weighed by the jacobian's diagonal, or as they are
  ! before the measure is informed of a jacobian of their number
  !===================================================================!

  pure function diagonal_measure_weighted(this, residual) result(w_r)

    class(diagonal_measure), intent(in) :: this
    real(dp)               , intent(in) :: residual(:)
    real(dp), allocatable               :: w_r(:)

    if (this % informed(size(residual))) then
       w_r = this % weights * residual
    else
       w_r = residual
    end if

  end function diagonal_measure_weighted

  pure logical function diagonal_measure_informed(this, num_rows) result(ready)
    class(diagonal_measure), intent(in) :: this
    integer                , intent(in) :: num_rows
    ready = .false.
    if (allocated(this % weights)) ready = size(this % weights) == num_rows
  end function diagonal_measure_informed

  !===================================================================!
  ! Takes the weights from the entries of a jacobian of num_rows rows,
  ! w_i = 1 / sqrt(|J_ii|), or by the row's largest entry where its
  ! diagonal is zero, one where the row is empty; once for each number
  ! of rows, so that a measure compares the residuals of an iteration
  ! by one set of weights
  !===================================================================!

  subroutine diagonal_measure_linearized(this, rows, columns, weights, num_rows)

    class(diagonal_measure), intent(inout) :: this
    integer                , intent(in)    :: rows(:), columns(:)
    real(dp)               , intent(in)    :: weights(:)
    integer                , intent(in)    :: num_rows

    real(dp), allocatable :: diagonal(:), largest(:)
    integer               :: k

    if (this % informed(num_rows)) return
    allocate(diagonal(num_rows), largest(num_rows), source=0.0_dp)
    do k = 1, size(rows)
       if (rows(k) < 1 .or. rows(k) > num_rows) &
            & error stop 'operation_minimizer: a diagonal measure informed of a row beyond its number of rows'
       if (columns(k) == rows(k)) diagonal(rows(k)) = diagonal(rows(k)) + weights(k)
       largest(rows(k)) = max(largest(rows(k)), abs(weights(k)))
    end do
    diagonal = abs(diagonal)
    where (diagonal == 0.0_dp) diagonal = largest
    where (diagonal == 0.0_dp) diagonal = 1.0_dp
    this % weights = 1.0_dp / sqrt(diagonal)

  end subroutine diagonal_measure_linearized

  !===================================================================!
  ! Returns the colours of the unknowns' coupling, the order a sweep
  ! visits them in. The coupling must be stated.
  !===================================================================!

  subroutine sweep_order(this, colours)

    class(minimizer)    , intent(in)  :: this
    integer, allocatable, intent(out) :: colours(:)

    type(traversal)           :: colouring
    class(field), allocatable :: image

    ! The colouring is of the unknowns' coupling, never of the execution
    ! context. Two unknowns may share a colour only when nothing couples
    ! them, and the graph an action executes over does not record that.
    if (.not. allocated(this % coupling)) then
       error stop 'minimization: sweep_order requires the dependent-variable coupling, but this &
            &% coupling is not allocated - state it with coupling='
    end if

    colouring = traversal(TRAVERSAL_COLOURING)
    call colouring % apply(this % coupling, output=image)
    call image % integer_vector(colours)

  end subroutine sweep_order

  !===================================================================!
  ! Returns the block diagonal by coloured indicators. The coupling
  ! stated is over the blocks; blocks of one colour do not couple, so
  ! an indicator of one on the k-th component of every block of a
  ! colour, applied through the matvec, returns the k-th column of every
  ! one of those blocks' square submatrices at once. width indicators
  ! per colour read the whole block diagonal, and with a width of one
  ! this is the diagonal.
  !
  !      blocks        1     2     3     4         colours  1  2  1  2
  !      indicator     e_k   0     e_k   0         colour 1, component k
  !      A indicator   column k of the diagonal blocks of 1 and 3
  !
  ! An explicit operator states its diagonal blocks on its edges.
  !===================================================================!

  subroutine block_diagonal(this, d)

    class(minimizer)     , intent(in)  :: this
    real(dp), allocatable, intent(out) :: d(:,:,:)

    integer , allocatable :: colours(:)
    real(dp), allocatable :: indicator(:), y(:)
    integer               :: n, w, nb, col, b, k
    character(len=250)    :: message

    if (this % num_components > 1) then
       write(message,'(a,i0)') 'diagonal: the coloured indicator must evaluate one number per cell; &
            &num_components = ', this % num_components
       error stop trim(message)
    end if

    n  = this % num_unknowns * this % num_components
    w  = this % block_width
    nb = n / w
    if (nb * w /= n) then
       write(message,'(a,i0,a,i0)') 'diagonal: the unknowns must come in whole blocks; n = ', n, &
            & ', block_width = ', w
       error stop trim(message)
    end if

    ! An explicit operator states its diagonal blocks on its edges; any
    ! other is read by coloured indicator products
    select type (a => this % action)
    type is (stencil)
       call a % diagonal_blocks(w, d)
       return
    end select

    allocate(d(w, w, nb), indicator(n))
    d = 0.0_dp

    call this % sweep_order(colours)
    if (size(colours) /= nb) then
       write(message,'(a,i0,a,i0)') 'diagonal: the coupling must be stated over the blocks, one &
            &colour each; size(colours) = ', size(colours), ', nb = ', nb
       error stop trim(message)
    end if

    ! Each colour's blocks tested at component k of every block at
    ! once, and each block's column k read from its rows of the product
    do col = 1, maxval(colours)
       do k = 1, w
          indicator = 0.0_dp
          indicator((pack([(b, b = 1, nb)], colours == col) - 1) * w + k) = 1.0_dp
          call this % matvec(indicator, y)
          do b = 1, nb
             if (colours(b) == col) d(:, k, b) = y((b - 1) * w + 1:b * w)
          end do
       end do
    end do

  end subroutine block_diagonal

  !===================================================================!
  ! Returns the domain of the operation interface: the solution is on U
  !===================================================================!

  subroutine solver_domain(this, input_graph, domain, num_entries)

    class(minimizer)     , intent(in)  :: this
    class(directed_graph), intent(in)  :: input_graph
    type(graph)          , intent(out) :: domain
    integer              , intent(out) :: num_entries

    associate (u1 => input_graph); end associate

    ! The solver's output is a solution on U
    domain      = this % unknown_domain
    num_entries = this % num_unknowns

  end subroutine solver_domain

  !===================================================================!
  ! Applies the operation interface: the bound right-hand side solved
  ! from zero, on a copy of this minimizer, the solution returned on U;
  ! zero where no right-hand side is bound
  !===================================================================!

  subroutine solver_apply(this, input_graph, inputs, output)

    class(minimizer)         , intent(in)           :: this
    class(directed_graph)    , intent(in)           :: input_graph
    type(binding)            , intent(in), optional :: inputs(:)
    class(field), allocatable, intent(inout)        :: output

    class(minimizer), allocatable :: copy
    class(field)    , allocatable :: right_hand_side
    type(stored_field)            :: out
    type(typed_field_domain)      :: unknowns
    real(dp)        , allocatable :: rhs(:), x(:)
    real(dp)                      :: achieved

    associate (u1 => input_graph); end associate

    ! x is a state on the unknown domain, allocated at that extent
    allocate(x(this % num_unknowns * this % num_components))
    x = 0.0_dp

    if (present(inputs)) then
       call bound_value(inputs, this % argument(1), right_hand_side)
       if (.not. right_hand_side % defined_on(this % residual_domain)) then
          error stop 'minimization: the bound right-hand side is not defined on the stated &
               &residual domain'
       end if
       call right_hand_side % real_vector(rhs)
       allocate(copy, source=this)
       call copy % solve(rhs, x, achieved)
    end if

    unknowns = typed_field_domain(this % unknown_domain, this % num_unknowns, this % num_components)
    out      = unknowns % solution(x)

    call emit(out, output)

  end subroutine solver_apply

  !===================================================================!
  ! Returns each reaction's entry in this image's vectors, its whole
  ! unknown found in the part, zero where the part does not have it
  !===================================================================!

  pure function reaction_places(this) result(place)

    class(minimizer), intent(in) :: this
    integer         , allocatable :: place(:)

    integer :: j

    allocate(place(0))
    if (.not. allocated(this % unrelaxed)) return
    place = [(findloc(this % distribution % whole_index, this % unrelaxed(j), dim=1), j = 1, size(this % unrelaxed))]

  end function reaction_places

end module operation_minimizer
