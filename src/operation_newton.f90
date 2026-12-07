!=====================================================================!
! Module that states Newton's iteration: a minimizer like every other.
!
! One family, one protocol: state a statement, drive its residual to
! zero. The linear members reach the solution in the statement's own
! space; newton reaches it by linearising at the current iterate,
!
!      J(q) dq = rhs - action(q)          q <- q + dq
!
! and it is not a different kind of object for that: it extends the
! same base, implements the same operation interface, and implements
! the same solve(rhs, x, achieved). A network's training loop would
! join the family the same way, as another concrete type of the one
! interface.
!
! Newton contains no derivative mathematics. The jacobian is a level-1
! member, the linearisation operator, and newton only controls the
! iteration: freeze the linearisation at the current iterate, pass the
! linear system to the inner minimizer, step.
!
!      q --> F(q) = action(q) - rhs --> freeze J(q) --> inner solve
!      ^                                                 J dq = -F
!      |                                                     |
!      +---- q + factor dq <---- halve factor until the -----+
!                                residual decreases (Armijo)
!
! The linearisation is determined by the statement's type: a
! differentiable statement linearises itself exactly, any other is
! differenced. That is the contract the family declares, implemented
! by one dispatch, and the iteration control below it never changes.
!
! The Halley-Chebyshev family. A statement that reports max_degree
! above one can return more than its jacobian, and
! higher_order_jacobian_product is the order a run requests. Above the
! plain Newton step delta_1, solving J delta_1 = -R, each further order
! s = 2, ..., p adds
!
!      J delta_s  =  - B^(s) / s! ,
!
! B^(s) the s-th total derivative of R composed with the path whose
! k-th derivative is k! delta_k for k < s: the chain rule's own
! composition, assembled by operation_chain_rule, with delta_s left
! unoccupied, so the one term that would need it is not assembled. That
! missing term is exactly the J delta_s being solved for. The step
! taken is delta_1 + delta_2 + ... + delta_p.
!
!      J delta_1  =  -R              +-----------------------------+
!      J delta_2  =  -B^(2) / 2!     |  one jacobian, frozen, and  |
!         ...                        |  where the inner minimizer  |
!      J delta_p  =  -B^(p) / p!     |  factors, factored once     |
!                                    +-----------------------------+
!
! p = 1 is Newton unchanged; p = 2 is Halley's method, cubically
! convergent; each further p adds one more derivative of R and one
! more solve against the same jacobian. The higher orders are
! additional right hand sides against one linear system, not a second
! one.
!
! The expansion is asymptotic: it is valid only where delta_1 is
! already an accurate local model of the root, and far from there a
! higher-order term can be larger than the one before it rather than
! smaller, which is the expansion leaving the regime it describes
! rather than refining within it. Each delta_s is retained only while
! its norm is no larger than that of delta_(s-1); the first that is not
! ends the correction there, so the step taken is never longer than
! the Newton step this extends, and the check is on the correction's
! own decrease, not a magnitude chosen from outside it.
!
! When the iteration diverges. A statement need not have a solution
! near the initial iterate, and one that does not moves the iterate
! away from any root rather than toward one. Left to run, that reaches
! a jacobian the inner minimizer cannot factor, and a direct one stops
! the program there, so a caller loses the whole run to one statement
! that has no solution.
!
! So a residual that grows far past the residual of the initial
! iterate, or that is not a number, is classified by the family's
! termination test as a diverging statement, and the iteration returns
! with that residual rather than continuing. The caller then receives
! what it would have received from any other failure to converge,
! which is a residual above tolerance, and may report so and continue.
!
! The factor is large by design. Newton's first steps on a difficult
! statement often increase the residual before it decreases, and this
! is not a line search; it is only the difference between reporting a
! failure and stopping the program.
!
! The chord method. With chord, the jacobian formed at the first step,
! and under a direct inner minimizer its factorisation, serves the
! steps after it, J_0 dq = -F(q), each a residual and a substitution
! where Newton forms and factorises the jacobian of every iterate. The
! rate is linear, ||I - J_0^-1 J(q)||, where Newton's is quadratic. A
! step the line search shortens is one along which J_0 no longer gives
! a decrease of the residual, and the jacobian of the step after it is
! formed again:
!
!      step          1      2      3      4      5
!      jacobian      J_0    J_0    J_0    J_3    J_3
!      factor        1      1      1/2    1      1
!                                   |      ^
!                                   +------+  shortened, so formed again
!
! The Halley correction is of the jacobian at the iterate, and is not
! taken with it.
!
! The tolerance is balanced, neither relative nor absolute: measured
! against the residual the iteration began at and the scale of the
! terms the residual sums together,
!
!      |F| <= tol (|F_0| + || |J| |x| + |rhs| ||)
!
! A start far from the solution is reduced by the tolerance; a start
! near it, the solution at the instant before in a march or a coarse
! tier's prolonged, is resolved to the tolerance's digits of its own
! terms, rather than reduced from a residual already small. The scale
! is of the jacobian the step solved against, explicit and of one
! component at each unknown, and zero otherwise, where the tolerance
! is relative.
!
! At the rounding of the residual. A relative tolerance alone, or a
! tolerance below the digits of the terms, lies below the rounding of
! the residual's own evaluation where the iterate begins near the
! solution, and no step reaches it.
!
!      |F|
!       | *
!       |    *  *  *  *  *      the rounding of F's evaluation
!       |
!       |- - - - - - - - - -    tolerance x |F_0|: no step reaches it
!       +--------------------- step
!
! There no halving of the step decreases the residual, and the full
! step is below half the digits of the iterate: the iterate is the
! solution to the rounding, and the iteration ends converged at it.
!
! The step's length does not mark that rounding where the jacobian is
! ill conditioned: the rounding of F, of the order epsilon times the
! magnitude of its terms, solved through J^-1, gives steps of the order
! kappa epsilon |x|, above half the digits of the iterate where kappa
! exceeds 1 / sqrt(epsilon). On the C2 triangles of the order four at
! 8 cells a side, one block took 59 steps at |F| = 65 and did not end,
! its full steps near 1e-3. The residual marks it instead: each row of
! F sums terms whose magnitudes sum to (|J| |x| + |rhs|)_i, and a
! residual below epsilon times the norm of those magnitudes is of the
! size of the rounding of its own terms; there the floor was 0.005 of
! that level at 4 cells a side and 0.05 at 8. Where no halving of the
! step decreases the residual, a residual within that level marks the
! rounding as a full step below half the digits does, the jacobian
! explicit and of one component at each unknown:
!
!      |F|
!       | *
!       |    *
!       |- - - - - - - - - -    epsilon || |J| |x| + |rhs| ||
!       |       *  *  o         the rounding of F's evaluation; at o
!       |                       no halving decreases |F|: ends there
!       |- - - - - - - - - -    tolerance x |F_0|: no step reaches it
!       +--------------------- step
!
! A residual within the level that a step still decreases is not yet
! at the rounding, which lies below the level, and the iteration goes
! on to the digits its steps still gain. An iteration that ended
! before ends at the same step; one that a step longer than half the
! digits did not end ends at the first step no halving decreases.
!
! An inner minimizer that iterates ends at its limit of cycles, or
! where its residual has flattened, with a step that is only near the
! step of the linear system. Along it the residual need not decrease,
! and the iteration then ends at no root. Where the jacobian is a
! matrix and the solve is on one image, that step is solved again by a
! direct inner minimizer, and so is each later step of the block: the
! inner minimizer becomes dense_direct(equilibrated, block_triangular).
! It factorises the jacobian from the stencil's entries, permuted to
! its block triangular form: each diagonal block is factorised dense,
! the entries below the blocks are stored by rows, and no array of the
! order of the system squared is formed (util_factorisation). The
! storage is the sum of the squares of the blocks' orders, so that a
! block coupling every unknown of a stage stores that stage's order
! squared. The minimizer of each block is a copy of the one stated, so
! that the next block starts again from the iterative minimizer. The
! program prints once in a run that a step was solved again, with the
! iterative minimizer's name, its cycles and the reduction of its
! residual. At verbosity one the row of each step names the jacobian
! of its solve, dense after the change; where the rows are cut over
! the images, the parts' direct solve, substructured (direct_over).
! Where the jacobian is a matrix-vector product alone, the step is the
! iteration's, and the program prints so once.
!
!      the inner minimizer    a matrix                  a product alone
!      converged              the step                  the step
!      at its limit           solved again directly,    the step, printed
!                             and the block's later
!                             steps directly, printed
!      flattened              the same                  the step, printed
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_newton

  use iso_fortran_env        , only : int64
  use util_precision         , only : dp, half_digits
  use operation_minimizer    , only : minimizer, restrict, solve_result, SOLVE_INNER_FAILED, SOLVE_CONVERGED
  use operation_minimizer    , only : coarse_space
  use operation_minimizer    , only : SOLVE_EXHAUSTED, SOLVE_STAGNATED, balanced
  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use operation_stencil      , only : stencil
  use relation_correspondence, only : many_to_one
  use util_tally             , only : newton_solves, primal_loops, tally
  use util_verbosity         , only : verbosity
  use operation_dense_direct , only : dense_direct
  use operation_elimination  , only : elimination
  use operation_substructured, only : substructured, direct_over
  use field_stored           , only : stored_field
  use field_calculus         , only : field
  use operation_linearization, only : linearization, jacobian_of
  use operation_chain_rule   , only : total_derivative, derivative_of, argument_path

  implicit none

  private

  public :: newton

  ! How many halvings of a Newton step the line search tries before it
  ! takes the last trial
  integer, parameter :: max_halvings = 8

  ! The jacobians the chord method forms, numbered from one: a direct
  ! inner minimizer retains a factorisation for the jacobian of its own
  ! number alone, and factorises one of number zero at every solve
  integer, save :: jacobians_formed = 0

  ! Whether the program has printed that an iterative inner minimizer
  ! ended short of its tolerance
  logical, save :: short_printed = .false.

  !-------------------------------------------------------------------!
  ! Type that models Newton's iteration: one component beyond the
  ! family, the minimizer it controls one level down, passed one linear
  ! system per step
  !
  !      newton            the iteration: linearise, step, damp
  !        `-- inner       the minimizer of each step's linear system
  !-------------------------------------------------------------------!

  type, extends(minimizer) :: newton

     ! Whether the jacobian is taken explicit where the statement
     ! provides it. When false, the linearization is stated, a
     ! matrix-vector product with no stored matrix, and the inner
     ! minimizer must iterate.
     logical :: explicit = .true.

     ! The order of the Halley-Chebyshev family taken: one is Newton
     ! unchanged, and the statement's own max_degree is the upper bound
     ! on this order
     integer :: higher_order_jacobian_product = 1

     ! The jacobian the inner minimizer was last stated with, by its
     ! entries, and whether the next solve begins against it: a solve
     ! of rows of as many unknowns as the solve before it, one step of
     ! a march later, whose first step solves against the factors of
     ! its inner minimizer rather than forming them again (reused)
     logical               :: jacobian_reused = .false.
     integer , allocatable :: jacobian_rows(:), jacobian_columns(:)
     real(dp), allocatable :: jacobian_weights(:)
     ! The chord method: the jacobian of the first step for the steps
     ! after it, formed again after a step the line search shortens;
     ! across blocks, the jacobian last formed by the solve of the block
     ! before for the first step of the next, of as many unknowns, by
     ! default where it measured fastest, the march of the rotor of four
     ! beams by splines in 12 steps 2.8 s where it took 3.2 s
     logical :: chord = .false.
     logical :: chord_across_blocks = .true.
     ! With the chord method, its jacobian formed again after a step
     ! against it that does not halve the residual, at any residual
     ! (solve, slowed), by default as the safeguard of the reuse across
     ! blocks: a block whose rows the reused jacobian does not contract
     ! forms its own at its second step. On the march of the rotor of
     ! four beams by splines in 12 steps, both by default 2.8 s; across
     ! blocks without it 3.5 s, 244 Newton steps where it took 138;
     ! within each block alone 3.2 s with it or without, 163 steps
     ! against 194
     logical :: chord_halving = .true.
     ! With the chord method across blocks, the expansions of a march
     ! along the design solved against the factors of the chord's
     ! jacobian, refined by the exact jacobian's products to the
     ! tolerance, in place of factors of their own
     ! (operation_minimization, chord_substituted)
     logical :: chord_tangents = .false.

     ! The minimizer of each step's linear system
     class(minimizer), allocatable :: inner

   contains

     procedure :: name            => newton_name
     procedure :: restrict        => newton_restrict
     procedure :: spanned         => newton_spanned
     procedure :: bind_account    => newton_bind_account
     procedure :: storage_entries => newton_storage_entries
     procedure :: reads_products  => newton_reads_products
     procedure :: solve

     procedure, private, non_overridable :: print_short
     procedure, private, non_overridable :: reported
     procedure, private, non_overridable :: scale_of_terms
     procedure, private, non_overridable :: halley_correction
  end type newton

  ! A newton stated by its inner minimizer and its options
  interface newton
     module procedure newton_of
  end interface newton

contains

  !===================================================================!
  ! Returns the name of this minimizer
  !===================================================================!

  pure function newton_name(this) result(name)

    class(newton)   , intent(in)  :: this
    character(len=:), allocatable :: name

    associate (u1 => this); end associate

    name = 'newton'

  end function newton_name

  !===================================================================!
  ! Restricts the minimizer to the selected unknowns. The linear system
  ! of every step is over the same unknowns as the statement, so the
  ! inner minimizer is restricted by the selection itself.
  !===================================================================!

  subroutine newton_restrict(this, selected)

    class(newton), intent(inout) :: this
    integer      , intent(in)    :: selected(:)

    call restrict(this, selected)
    if (allocated(this % inner)) call this % inner % restrict(selected)

  end subroutine newton_restrict

  !===================================================================!
  ! States the coarse space of the unknowns on the inner minimizer,
  ! which solves the linear system of every step over the same unknowns
  !===================================================================!

  subroutine newton_spanned(this, by)

    class(newton)     , intent(inout) :: this
    type(coarse_space), intent(in)    :: by

    if (allocated(this % inner)) call this % inner % spanned(by)

  end subroutine newton_spanned

  !===================================================================!
  ! Returns the inner minimizer's stored entries over the same unknowns
  !===================================================================!

  pure integer(int64) function newton_storage_entries(this, num_unknowns) result(entries)

    class(newton), intent(in) :: this
    integer      , intent(in) :: num_unknowns

    entries = 0_int64
    if (allocated(this % inner)) entries = this % inner % storage_entries(num_unknowns)

  end function newton_storage_entries

  ! Newton reads no product of its statement: it evaluates the residual
  ! and passes the jacobian's system to its inner minimizer
  logical function newton_reads_products(this)
    class(newton), intent(in) :: this
    associate (unused => this)
    end associate
    newton_reads_products = .false.
  end function newton_reads_products

  !===================================================================!
  ! Drives action(q) toward rhs from the given q: Newton's iteration,
  ! each step's linear system passed to the inner minimizer, the step
  ! damped by halving, until the family's termination test is met
  !===================================================================!

  subroutine solve(this, rhs, x, achieved)

    class(newton), intent(inout) :: this
    real(dp)     , intent(in)    :: rhs(:)
    real(dp)     , intent(inout) :: x(:)
    real(dp)     , intent(out)   :: achieved

    type(linearization)             :: linearized
    type(stencil)                   :: jacobian
    type(stored_field), allocatable :: inputs(:)
    integer           , allocatable :: rows(:), columns(:)
    real(dp)          , allocatable :: weights(:)
    logical                         :: jacobian_defined, failed, decreased, forming, at_rounding, formed_at_start
    logical                         :: at_iterate, slowed, reused
    real(dp)          , allocatable :: residual(:), y(:), dq(:)
    real(dp)                        :: linear_achieved, initial, factor, previous, step_norm, full_step, level
    integer                         :: nonzeros
    real(dp)          , allocatable :: trial(:)
    integer                         :: it, halving
    type(solve_result)              :: outcome

    call this % record_event(newton_solves)

    if (this % chord .and. this % higher_order_jacobian_product > 1) then
       error stop 'operation_newton: the chord method solves against the jacobian of an earlier step; the &
            &Halley correction is formed with the jacobian at the step'
    end if

    allocate(dq(size(x)))

    call this % initialize_residual_history()

    call this % evaluate(x, y, inputs)
    residual = y - rhs
    ! A measure that reads the jacobian is informed of it at the start,
    ! so that every residual of the iteration is measured alike; the
    ! jacobian so formed is the first step's, at the same iterate
    formed_at_start = .false.
    linearized = jacobian_of(this % action, this % action % argument(1))
    jacobian_defined = .false.
    nonzeros = 0
    ! a reused jacobian: its entries, for the scale of the terms, and
    ! its factors in the inner minimizer, for the first step
    reused = this % chord .and. this % jacobian_reused .and. allocated(this % jacobian_weights)
    this % jacobian_reused = .false.
    if (reused) then
       rows             = this % jacobian_rows
       columns          = this % jacobian_columns
       weights          = this % jacobian_weights
       jacobian_defined = .true.
       nonzeros         = size(rows)
    end if
    if (allocated(this % measure)) then
       if (.not. this % measure % informed(size(residual))) then
          call jacobian_formed()
          formed_at_start = .true.
       end if
    end if
    achieved = this % measured(residual)
    initial  = achieved
    ! the scale of the terms, unmeasured before a jacobian of this solve
    this % scale = 0.0_dp
    if (verbosity >= 1) then
       print '(a)', ' step          |F|     |F|/|F0|          |dq|   factor    rows  nonzeros  jacobian' // &
            & '  factorised  halley   cycles          |r|     |r|/|r0|  linear solve'
       print '(i5,es13.4)', 0, achieved
    end if
    if (allocated(this % observer)) call this % observer % observed(x, 0)
    if (this % terminated(achieved, 0)) return

    factor   = 1.0_dp
    slowed   = .false.

    do it = 1, this % max_iterations

       call this % record_event(primal_loops)

       ! The jacobian is formed at this step: at every step, and under
       ! the chord method at the first, unless the solve reuses the
       ! jacobian of the solve before it, and after a step the line
       ! search shortened, or after a step that slowed; otherwise the
       ! inner minimizer solves the system it was stated with. The
       ! jacobian is at the iterate where formed at this step's own iterate
       forming = .not. this % chord .or. it == 1 .or. factor < 1.0_dp .or. slowed
       if (it == 1 .and. formed_at_start) forming = .false.
       if (it == 1 .and. reused) forming = .false.
       at_iterate = forming .or. (it == 1 .and. .not. reused)

       if (forming) call jacobian_formed()
       dq = 0.0_dp
       call this % inner % solve(-residual, dq, linear_achieved)
       ! The step is owned in parts: every image gathers the whole before
       ! the residual is evaluated
       call this % distribution % gather(dq)

       ! An inner minimizer that encountered a singular jacobian reports
       ! a residual no completed solve produces, and one that overflowed
       ! reports a value that is not a number. Neither yields a step.
       outcome = this % inner % result()
       ! An iterative inner minimizer at its limit or flattened: with the
       ! jacobian a matrix, this step and each after it are solved
       ! directly, over the parts where the rows are cut (direct_over)
       if (iterates(this % inner) .and. (outcome % reason == SOLVE_EXHAUSTED .or. &
            & outcome % reason == SOLVE_STAGNATED)) then
          if (jacobian_defined) then
             call this % print_short(outcome, directly=.true.)
             this % inner = direct_over(dense_direct(equilibrated=.true., block_triangular=.true.), &
                  & this % distribution)
             this % inner % distribution = this % distribution
             if (allocated(this % coupling)) then
                call this % inner % state(jacobian, jacobian % pattern, this % unknown_domain, &
                     & this % num_unknowns, num_components = this % num_components, &
                     & coupling = this % coupling)
             else
                call this % inner % state(jacobian, jacobian % pattern, this % unknown_domain, &
                     & this % num_unknowns, num_components = this % num_components, &
                     & coupling = jacobian % pattern)
             end if
             dq = 0.0_dp
             call this % inner % solve(-residual, dq, linear_achieved)
             outcome = this % inner % result()
          else
             call this % print_short(outcome, directly=.false.)
          end if
       end if
       failed = outcome % failed() .or. .not. ieee_is_finite(linear_achieved) .or. &
            & linear_achieved > huge(1.0_dp) / 2.0_dp
       if (.not. failed .and. this % higher_order_jacobian_product > 1) then
          call this % halley_correction(inputs, dq, linear_achieved)
          outcome = this % inner % result()
          failed = outcome % failed() .or. .not. ieee_is_finite(linear_achieved) .or. &
               & linear_achieved > huge(1.0_dp) / 2.0_dp
       end if
       if (failed) then
          call this % record_result(achieved, it - 1, SOLVE_INNER_FAILED)
          return
       end if

       ! The step is damped where the full step does not decrease the
       ! residual: the factor is halved until |F(x + factor dq)| is
       ! below (1 - 1e-4 factor) |F(x)|, the Armijo condition, or the
       ! halvings are exhausted, after which the last trial is taken
       ! where the step was solved against the jacobian at its iterate.
       ! A step solved against a jacobian of another iterate, the
       ! chord's or one reused from the solve before, of another block
       ! and perhaps another family, that no halving decreases reads
       ! that jacobian alone: it is withdrawn, the residual evaluated
       ! again at the iterate, and the next step, its factor below one,
       ! forms the jacobian there. The reported residual and the next
       ! jacobian use the same updated state. The count is the number
       ! of completed steps.
       !
       !      factor    1     1/2     1/4    ...    1/2^8
       !      trial     x + factor dq, until the residual decreases
       !      none decreases, jacobian not at the iterate: x unchanged
       previous  = achieved
       factor    = 1.0_dp
       full_step = this % norm(dq)
       do halving = 0, max_halvings
          trial = x + factor * dq
          call this % evaluate(trial, y, inputs)
          residual  = y - rhs
          achieved  = this % measured(residual)
          decreased = achieved <= (1.0_dp - 1.0e-4_dp * factor) * previous
          if (decreased) exit
          if (halving == max_halvings) exit
          factor = 0.5_dp * factor
       end do
       if (.not. decreased .and. .not. at_iterate) then
          trial = x
          call this % evaluate(trial, y, inputs)
          residual = y - rhs
          achieved = previous
          dq       = 0.0_dp
       end if
       x  = trial
       dq = factor * dq
       ! The norm of the step is a reduction over the images, taken by
       ! every image whether or not it prints
       step_norm = this % norm(dq)
       if (verbosity >= 1) call this % reported(it, achieved, initial, step_norm, factor, jacobian_defined, nonzeros, &
            & forming, outcome)
       if (allocated(this % observer)) call this % observer % observed(x, it)
       ! At the rounding of the residual: no halving of the step
       ! decreases the residual, and the full step is below half the
       ! digits of the iterate, or the residual before it is within the
       ! rounding of its terms, where the jacobian is explicit, the
       ! jacobian of this step or under the chord method the one it
       ! solves against, its stencil numbering one unknown at each of
       ! its points; the step's length is no measure of the rounding
       ! where the jacobian is ill conditioned. The residual is the
       ! rounding of its own evaluation, which no step reduces, and the
       ! iterate before the step is the solution: converged, whatever
       ! the residual the iteration began at. Every image takes the same
       ! decision, each norm a reduction over the images taken by all
       ! At the rounding of the residual where a step slows: a residual
       ! already below half the digits of the first, which the step does
       ! not halve. Newton's step from a jacobian formed at its own
       ! iterate, explicit and solved directly, gains digits
       ! quadratically there; a step an iterative inner minimizer solves
       ! to its own tolerance may contract by less above the rounding,
       ! and goes on. One exact step that gains less than half reads the
       ! rounding of the residual's evaluation rather than its error:
       ! converged, at the better of the iterates before and after the
       ! step. A step under the chord method that
       ! slows is solved again against the jacobian formed at its
       ! iterate before the iteration ends: a chord step that slows may
       ! still move the iterate by more than its rounding
       !
       !      |F_k| <= sqrt(eps) |F_0|  and  |F_k+1| > |F_k| / 2
       !      jacobian at iterate  converged
       !      chord jacobian       the next step forms the jacobian
       !
       ! Where chord_halving, a step against a jacobian of an earlier
       ! iterate, the chord's or a reused one, that does not halve the
       ! residual slows at any residual: its jacobian no longer contracts
       ! the residual as a jacobian at the iterate would, and the next
       ! step forms one
       !
       !      |F_k+1| > |F_k| / 2, jacobian not of this step's iterate
       !                           the next step forms the jacobian
       slowed = achieved > 0.5_dp * previous .and. (previous <= half_digits * initial .or. &
            & (this % chord_halving .and. .not. at_iterate))
       if (slowed .and. at_iterate .and. jacobian_defined .and. .not. iterates(this % inner)) then
          if (.not. decreased) then
             x        = x - dq
             achieved = previous
          end if
          call this % record_result(achieved, it, SOLVE_CONVERGED)
          return
       end if
       ! The scale of the terms the residual sums, against which and the
       ! residual begun at the tolerance is balanced, measured with the
       ! jacobian the step solved against
       this % scale = 0.0_dp
       if (jacobian_defined .and. this % num_components == 1) then
          this % scale = this % scale_of_terms(rows, columns, weights, x, rhs)
       end if
       if (.not. decreased) then
          at_rounding = full_step <= half_digits * this % norm(x)
          if (jacobian_defined .and. this % num_components == 1) then
             level       = epsilon(1.0_dp) * this % scale
             at_rounding = at_rounding .or. previous <= level
          end if
          if (at_rounding) then
             x        = x - dq
             achieved = previous
             call this % record_result(achieved, it, SOLVE_CONVERGED)
             return
          end if
       end if
       if (this % terminated(achieved, it)) return

    end do

  contains

    !-----------------------------------------------------------------!
    ! Forms the jacobian in the unknown's argument at the iterate the
    ! residual was evaluated at, informs the measure of it, and states
    ! the inner minimizer with it. Which mode it uses is determined by
    ! the statement, and no dispatch is defined here.
    !-----------------------------------------------------------------!

    subroutine jacobian_formed()

      ! The linear system at this iterate, solved by the inner
      ! minimizer: the jacobian is frozen at the same input tuple the
      ! residual was evaluated on, stored inputs included
      call linearized % freeze(inputs, base=y)

      ! A statement whose jacobian is explicit passes the inner
      ! minimizer a stencil. The coupling a structured minimizer
      ! sweeps by is the one this solver was stated with, when one
      ! was, and the stencil's pattern otherwise: a row that reads
      ! every unknown, the integral of a field over the region, lies
      ! in the pattern but couples no two points, and a colouring
      ! taken from the pattern gives its block a colour of its own
      ! and the others one colour fewer, under which the sweep
      ! converges at half the rate (255 against 117 preconditioner
      ! applications on the 16 x 16 vortex). Any other statement is
      ! passed the linearization, a matrix-vector product.
      jacobian_defined = .false.
      if (this % explicit) then
         call this % action % explicit_jacobian(this % graph, this % action % bind(inputs), &
              & 1, rows, columns, &
              & weights, jacobian_defined)
      end if
      nonzeros = 0
      if (jacobian_defined) nonzeros = size(rows)
      if (jacobian_defined) then
         jacobian = stencil(rows, columns, weights, &
              & spread(0.0_dp, 1, this % num_unknowns), 'explicit jacobian')
         if (this % chord) then
            jacobians_formed = jacobians_formed + 1
            call jacobian % versioned(jacobians_formed)
         else
            call jacobian % versioned(this % action % version(), this % action % transpose_version())
         end if
         this % inner % distribution = this % distribution
         if (allocated(this % coupling)) then
            call this % inner % state(jacobian, jacobian % pattern, this % unknown_domain, &
                 & this % num_unknowns, num_components = this % num_components, &
                 & coupling = this % coupling)
         else
            call this % inner % state(jacobian, jacobian % pattern, this % unknown_domain, &
                 & this % num_unknowns, num_components = this % num_components, &
                 & coupling = jacobian % pattern)
         end if
      else
         call this % inner % state(linearized, this % graph, this % unknown_domain, &
              & this % num_unknowns, num_components = this % num_components)
      end if
      if (jacobian_defined .and. allocated(this % measure)) &
           & call this % measure % linearized(rows, columns, weights, size(residual))
      if (jacobian_defined .and. this % chord) then
         this % jacobian_rows    = rows
         this % jacobian_columns = columns
         this % jacobian_weights = weights
      end if

    end subroutine jacobian_formed

  end subroutine solve

  !===================================================================!
  ! Returns whether a minimizer iterates toward its tolerance: a direct
  ! one does not, nor an elimination or a substructured solve by a
  ! direct one
  !===================================================================!

  recursive pure logical function iterates(m) result(iterative)

    class(minimizer), intent(in) :: m

    select type (m)
    type is (dense_direct)
       iterative = .false.
    type is (elimination)
       iterative = .true.
       if (allocated(m % inner)) iterative = iterates(m % inner)
    type is (substructured)
       iterative = .true.
       if (allocated(m % inner)) iterative = iterates(m % inner)
    class default
       iterative = .true.
    end select

  end function iterates

  !===================================================================!
  ! Prints once in a run, on the first image, that the iterative inner
  ! minimizer ended short of its tolerance: its name, its cycles, the
  ! reduction of its residual and why it ended, and whether the step is
  ! solved again directly
  !===================================================================!

  subroutine print_short(this, outcome, directly)

    class(newton)     , intent(in)    :: this
    type(solve_result), intent(in)    :: outcome
    logical           , intent(in)    :: directly

    character(len=400) :: line
    real(dp)           :: reduction

    if (short_printed) return
    short_printed = .true.
    if (this_image() /= 1) return
    reduction = outcome % residual
    if (outcome % initial_residual > 0.0_dp) reduction = outcome % residual / outcome % initial_residual
    write(line, '(a, i0, a, es10.3, a)') 'newton: the inner minimizer ' // this % inner % name() // ' ended at ', &
         & outcome % iterations, ' cycles, |r|/|r0| = ', reduction, ', ' // outcome % description()
    if (directly) then
       print '(a)', trim(line) // '; the step is solved again by dense_direct(equilibrated, block_triangular), and &
            &so is each later step of its block; printed once'
    else
       print '(a)', trim(line) // '; the jacobian is no matrix on one image, so that the step is the iteration''s; &
            &printed once'
    end if

  end subroutine print_short

  !===================================================================!
  ! Prints one row per Newton step at verbosity one, under a header
  ! printed with step zero:
  !
  !      step             the step, zero for the initial residual
  !      |F|, |F|/|F0|    the residual after the step, absolute and
  !                       relative to the first
  !      |dq|, factor     the step's norm, and the factor the line
  !                       search took it by
  !      rows             the jacobian's order, one row per unknown
  !                       component
  !      nonzeros         its entries
  !      jacobian         sparse   the explicit stencil formed at this
  !                                step
  !                       dense    that stencil compiled to a full
  !                                matrix by a direct inner minimizer
  !                       free     no matrix: the directional
  !                                derivatives of the linearization
  !      factorised       yes      formed at this step, and by a direct
  !                                inner minimizer factorised
  !                       no       solved against the jacobian of an
  !                                earlier step (the chord method)
  !      halley           the Halley correction's order, or none
  !      cycles, |r|,     the inner solve's restart cycles, residual
  !      |r|/|r0|,        absolute and relative to its own first, and
  !      linear solve     outcome
  !===================================================================!

  subroutine reported(this, it, achieved, initial, step_norm, factor, jacobian_defined, nonzeros, formed, outcome)

    class(newton)     , intent(in) :: this
    integer           , intent(in) :: it
    real(dp)          , intent(in) :: achieved, initial, step_norm, factor
    logical           , intent(in) :: jacobian_defined, formed
    integer           , intent(in) :: nonzeros
    type(solve_result), intent(in) :: outcome

    character(len=12) :: jacobian, halley, factorised
    real(dp)          :: relative, linear_relative

    jacobian = 'free'
    if (jacobian_defined) then
       jacobian = 'sparse'
       select type (inner => this % inner)
       type is (dense_direct)
          jacobian = 'dense'
       end select
    end if
    factorised = merge('yes', 'no ', formed)
    halley = 'none'
    if (this % higher_order_jacobian_product > 1) then
       write(halley,'(a,i0)') 'order ', this % higher_order_jacobian_product
    end if
    relative = 0.0_dp
    if (initial > 0.0_dp) relative = achieved / initial
    linear_relative = 0.0_dp
    if (outcome % initial_residual > 0.0_dp) linear_relative = outcome % residual / outcome % initial_residual
    print '(i5,3es13.4,f9.4,i8,i10,2x,a8,2x,a10,2x,a6,i7,2es13.4,2x,a)', it, achieved, relative, step_norm, factor, &
         & this % num_unknowns * this % num_components, nonzeros, jacobian, factorised, halley, outcome % iterations, &
         & outcome % residual, linear_relative, trim(outcome % description())

  end subroutine reported

  !===================================================================!
  ! Returns the norm of the magnitudes of the terms each row of
  ! F = J x + c - rhs sums, (|J| |x| + |rhs|)_i, the jacobian by its
  ! entries (rows(k), columns(k), weights(k)); a constant c of the
  ! action, which J does not read, is left out, so that the scale is
  ! that of the terms J reads and no higher. The norm is the
  ! minimizer's, over the images the norm of each image's own rows.
  ! Epsilon times it is the rounding of the residual; the tolerance
  ! times it the part of a balanced tolerance the start does not set.
  !
  !      row i    J_i1 x_1  +  J_i2 x_2  +  ...  -  rhs_i  =  F_i
  !      terms   |J_i1 x_1| + |J_i2 x_2| +  ...  + |rhs_i|
  !      scale    || terms ||
  !===================================================================!

  real(dp) function scale_of_terms(this, rows, columns, weights, x, rhs) result(magnitude)

    class(newton), intent(in) :: this
    integer      , intent(in) :: rows(:), columns(:)
    real(dp)     , intent(in) :: weights(:), x(:), rhs(:)

    real(dp), allocatable :: terms(:)
    type(many_to_one)     :: by_column, by_row

    ! |rhs|, and |J| |x| added by the transfer along J's pairs
    terms     = abs(rhs)
    by_column = many_to_one(of=columns, from=size(columns), to=size(x))
    by_row    = many_to_one(of=rows, from=size(rows), to=size(rhs))
    call by_row % product(along=by_column, weights=abs(weights), x=abs(x), into=terms, adding=.true.)
    magnitude = this % measured(terms)

  end function scale_of_terms

  !===================================================================!
  ! Adds delta_2, ..., delta_p to the Newton step delta already solved,
  ! each against the same frozen jacobian this % inner is already
  ! stated with. achieved is the maximum over the additional solves,
  ! checked by the same guard condition the caller applies to the
  ! Newton solve.
  !
  !      s       path seeded                  right hand side
  !      2       1! delta_1                   -B^(2) / 2!
  !      3       1! delta_1, 2! delta_2       -B^(3) / 3!
  !      ...
  !===================================================================!

  subroutine halley_correction(this, inputs, delta, achieved)

    class(newton)     , intent(inout) :: this
    type(stored_field), intent(in)    :: inputs(:)
    real(dp)          , intent(inout) :: delta(:)
    real(dp)          , intent(out)   :: achieved

    type(total_derivative)    :: total
    type(argument_path)       :: path
    class(field), allocatable :: out
    type(stored_field)        :: seeded
    real(dp)    , allocatable :: b(:), correction(:), individual(:,:)
    real(dp)                  :: fact, one_achieved
    integer                   :: s, p
    type(solve_result)        :: outcome

    p = this % higher_order_jacobian_product
    achieved = 0.0_dp

    allocate(individual(size(delta), p))
    individual(:, 1) = delta

    allocate(correction(size(delta)))
    path = argument_path(this % action % argument(1), p - 1)
    fact = 1.0_dp

    do s = 2, p

       ! derivative(m) stores m! delta_m; fact stores (s-1)! when
       ! derivative(s-1) is set, so this line and no other requires a
       ! factorial's value
       fact = fact * real(s - 1, dp)
       seeded = stored_field('correction', this % unknown_domain, size(delta))
       call seeded % set_real_vector(fact * individual(:, s - 1))
       path % derivative(s - 1) % occupied  = .true.
       path % derivative(s - 1) % direction = seeded

       ! The derivative of the statement, of this order, along this
       ! path: an operation, applied like any other
       total = derivative_of(this % action, s, [path])
       call total % apply(this % graph, total % bind(inputs), out)
       call out % real_vector(b)

       correction = 0.0_dp
       call this % inner % solve(-b / (fact * real(s, dp)), correction, one_achieved)
       outcome = this % inner % result()
       achieved = max(achieved, one_achieved)
       if (outcome % failed()) return
       if (one_achieved /= one_achieved) return
       if (one_achieved > huge(1.0_dp) / 2.0_dp) return

       ! The series is valid only while it is decreasing: a correction
       ! no smaller than the one before it indicates the local model has
       ! left the regime a truncated expansion describes, and adding it
       ! would perturb rather than refine. What was already accumulated
       ! is retained; at s = 2 that is delta_1, Newton's own step, so
       ! this is never larger than Newton. The norm is the family's,
       ! reduced over the images, so every image takes the same
       ! decision.
       if (this % norm(correction) >= this % norm(individual(:, s - 1))) return

       individual(:, s) = correction
       delta = delta + correction

    end do

  end subroutine halley_correction

  !===================================================================!
  ! Binds the account of this minimizer and of its children
  !===================================================================!

  subroutine newton_bind_account(this, account)

    class(newton)       , intent(inout) :: this
    type(tally), pointer, intent(in)    :: account

    this % account => account
    if (allocated(this % inner)) call this % inner % bind_account(account)

  end subroutine newton_bind_account

  !===================================================================!
  ! Creates a newton over its inner minimizer, to the tolerance, by the
  ! chord method where chord, its jacobian formed again after a step
  ! that does not halve the residual where chord_halving, and across
  ! the blocks of a march where chord_across_blocks, both by default,
  ! and the expansions along the design against the chord's factors
  ! where chord_tangents;
  ! its tolerance balanced, measured
  ! against the residual begun at and the scale of the residual's terms
  ! together, neither the start alone nor the residual alone
  !===================================================================!

  function newton_of(inner, tolerance, chord, chord_across_blocks, chord_halving, chord_tangents) result(this)

    class(minimizer), intent(in)           :: inner
    real(dp)        , intent(in), optional :: tolerance
    logical         , intent(in), optional :: chord, chord_across_blocks, chord_halving, chord_tangents
    type(newton)                           :: this

    allocate(this % inner, source=inner)
    this % criterion = balanced
    if (present(tolerance))           this % tolerance           = tolerance
    if (present(chord))               this % chord               = chord
    if (present(chord_across_blocks)) this % chord_across_blocks = chord_across_blocks
    if (present(chord_halving))       this % chord_halving       = chord_halving
    if (present(chord_tangents))      this % chord_tangents      = chord_tangents

  end function newton_of

end module operation_newton
