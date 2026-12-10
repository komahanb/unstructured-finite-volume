!=====================================================================!
! Module that states the discrete minimand: a discretization, on one
! manifold or joined of parts, completed by its march. The march is
! what a minimization (operation_minimization) reads of a minimand,
! block by block.
!
!      forward   block 1 --> block 2 --> ... --> block B     the unknowns
!                                                            and their
!                                                            expansions
!      reverse   block 1 <-- block 2 <-- ... <-- block B     the
!                                                            multipliers
!
! Forward, each block begins from an estimate, its rows are formed at
! its state from the image (operation_discretization), and its
! solution is written for the blocks after it. In reverse, with the
! equations paired, each block's jacobian at its solution, transposed,
! determines the multipliers of its rows. Where the discretization has
! parts, each reading is the join's (operation_join).
!
! The minimization at a design is stated here: on the points, at the
! design the pins fix. No iteration on the design, on the instants or
! on the families of a pool is stated here; a type that extends the
! discrete minimand states the minimization on the points again, and
! reads the marches at a design, the design with the laws on it, and
! the disagreements, the estimates of the error of the objective.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_discrete_minimand

  use util_precision                    , only : dp
  use graph_fractal                     , only : graph
  use view_directed_stored              , only : stored_directed_graph
  use field_calculus                    , only : field
  use field_stored                      , only : stored_field, typed_field_domain
  use operation_stencil                 , only : stencil
  use operation_expression              , only : expression, multiplier, represented_component
  use operation_expression              , only : paired
  use operation_expression              , only : operator(+), operator(-), operator(*), unknown
  use operation_expression              , only : FIRST_COORDINATE
  use operation_expression              , only : coordinate
  use util_derivative_terms             , only : mixed_partial, coefficient, symmetric_terms
  use util_derivative_terms             , only : product_derivative
  use util_derivative_terms             , only : value
  use util_derivative_terms             , only : operator(*)
  use operation_field                   , only : continuous_field, discrete_field, TIME_FACE
  use operation_field                   , only : restriction, prolongation, monitor
  use operation_field                   , only : tuple_evaluation
  use operation_field                   , only : operator(+)
  use view_expression                   , only : expression_view
  use operation_manifold                , only : discrete_manifold, points
  use operation_expansion               , only : expansion
  use operation_family                  , only : family, chain, enrichment
  use operation_family_pool             , only : quantiles, colour_of
  use operation_weight                  , only : scheme_weight
  use operation_coupling                , only : weights_of, weights_terms
  use view_directed_connectivity        , only : connectivity_graph
  use view_read_write                   , only : bipartite_digraph, FIRST_PART, SECOND_PART
  use view_directed_product            , only : product_graph, FIRST_FACTOR, SECOND_FACTOR
  use operation_scheme_stencil          , only : derived_constraints
  use util_verbosity                    , only : verbosity
  use transform_partitioner             , only : linear_partitioner
  use operation_minimizer               , only : minimizer, coarse_space, iterate_observer
  use operation_minimization            , only : minimand, march_state, block_facts, discrete_minimizer, minimizer_of
  use operation_minimization            , only : system_solution, rows_evaluated
  use operation_expansion_source        , only : time_source, point_time_rates, time_products
  use operation_expansion_source        , only : design_source, adjoint_source, design_products
  use operation_expansion_source        , only : stated_derivative, stated_partial_jet
  use operation_minimization            , only : linear_solution
  use operation_minimization            , only : reversal_schedule, ACTION_RESTORE, ACTION_ADVANCE, ACTION_STORE, ACTION_REVERSE
  use util_tally                        , only : resident_kilobytes
  use operation_residual_operator       , only : residual_operator, projection, chain_block, lower_bounds
  use operation_residual_operator       , only : origin, HISTORY_MOMENTS, OWN_MOMENTS, EVERY_MOMENT
  use relation_correspondence           , only : many_to_one, one_to_one, identity
  use operation_discretization          , only : discretization, block_loads, chain_state, single_axis
  use operation_discretization          , only : moment_kind, loads_formed, loads_recorded, loads_copied
  use operation_discretization          , only : START_HISTORY, START_TAYLOR, START_TAYLOR_TOP, START_COPY
  use operation_join                    , only : joined_discretization, joined_state, design_at_points

  implicit none

  private
  public :: discrete_minimand

  !-------------------------------------------------------------------!
  ! Type that models the discrete minimand: a discretization, on one
  ! manifold or joined of parts, with its march. minimize assembles one
  ! residual_operator per block of the chain over the block's instants,
  ! its stages and the cells, and solves the blocks in order.
  !
  ! The adjoint. Of a Lagrangian, its equations paired, minimize
  ! follows the forward sweep over the blocks by a reverse sweep: each
  ! block's jacobian at its solution, transposed, determines the
  ! multipliers of the block's rows from the differential of the
  ! objective and the multipliers the later blocks pass back through
  ! the block's history instants.
  !
  !      forward   block 1 --> block 2 --> ... --> block B
  !      reverse   block 1 <-- block 2 <-- ... <-- block B
  !                each block: its jacobian, transposed, against dJ and
  !                what the later blocks pass back
  !
  ! The multiplier of each equation at each instant is returned under
  ! the name the term declared; the multiplier of each face condition,
  ! the reaction, under its own name at the face's points; the
  ! multiplier of each condition on the time factor under its name at
  ! every cell of the instant; and the multiplier of the design
  ! condition under its name at every point. The reverse sweep forms
  ! the multiplier of each discrete row, the sensitivity of the
  ! objective to a unit perturbation of that row, its work; returned,
  ! it is over the measure of its law's manifold at the row
  ! (multipliers_assembled), the field of the pairing: the multiplier
  ! of an equation is the continuous adjoint at the instant, for a
  ! family marching by stages at the stages of the step into the
  ! instant, and the multiplier of a datum's row is the sensitivity to
  ! the datum itself. A design field is an unknown with a paired equation
  ! f - f_0 = 0 among the equations of the manifold: the multiplier of
  ! that equation at each instant is the sensitivity of the objective
  ! to the datum there, the functional derivative.
  !-------------------------------------------------------------------!

  type, extends(joined_discretization) :: discrete_minimand

     ! the march of a design iteration with no objective and its
     ! hessian by the expansion: forward alone, the reverse sweep's
     ! source being zero (design_iteration)
     logical                                      :: forward_alone = .false.
     ! two images divide a checkpointed reverse sweep: image 2 solves
     ! the segments again, image 1 forms their multipliers; every
     ! image then owns every expansion
     logical                                      :: overlapped = .false.
     ! The multipliers of the inequalities on functionals of the state,
     ! one per inequality in the order stated, zero for one on the
     ! design alone: the reverse sweep adds each functional's
     ! differential times its multiplier to the objective's, the
     ! Lagrangian's, so that the multipliers of the design and their
     ! expansion are its gradient and its hessian in the design
     real(dp)                       , allocatable :: functional_weight(:)

   contains

     ! The minimization: one estimate, or one on each part of a join; a
     ! march stated again, a copy that continues as stated; then on the
     ! points, at the design the pins fix. A type that finds a design
     ! states the minimization on the points again.
     procedure, private :: minimize_field
     procedure, private :: minimize_fields
     generic :: minimize => minimize_field, minimize_fields
     procedure, private, non_overridable :: joined_march
     procedure, private :: restates_march
     procedure :: minimize_on_points
     procedure :: minimize_on_parts

     ! What an iteration on the design, on the instants or on the
     ! families reads of the march: the marches at a design, the
     ! multipliers of the design, and the disagreements, the estimates
     ! of the error of the objective
     procedure :: continues
     procedure :: place_design_multipliers
     procedure :: zero_at_design
     procedure, non_overridable :: joined_zero_at_design
     procedure :: time_disagreement
     procedure :: design_disagreement
     procedure :: curvature_errors
     procedure :: chain_of_enrichment
     procedure :: placement_instants

     ! The march at a design
     procedure, private :: field_named
     procedure, private :: minimizer_paired
     procedure, private :: field_width
     procedure, private :: space_rows
     procedure, private :: lagrangian_differential
     procedure, private :: design_multipliers_of
     procedure, private :: extrapolated
     procedure, private :: continues_history
     procedure, private :: num_represented
     procedure, private :: block_positions

     ! The blocks, their rows and their adjoint
     procedure, private :: adjoint_block
     procedure, private :: adjoint_order
     procedure, private :: adjoint_rows
     procedure, private :: allocate_multipliers
     procedure, private :: block_inputs
     procedure, private :: block_rows
     procedure, private :: completed_estimate
     procedure, private :: alone_in_time
     procedure, private :: shares_expansions
     procedure, private :: divides_instants
     procedure, private :: expansion_order
     procedure, private :: expansion_source
     procedure, private :: expansion_owned
     procedure, private :: estimated_rates
     procedure, private :: gauged_unknowns
     procedure, private :: multipliers_of_order
     procedure, private :: owners_of_unknowns
     procedure, private :: pipelined
     procedure, private :: point_owners
     procedure, private :: point_rows
     procedure, private :: scheduled_sweeps
     procedure, private :: shared_expansions_summed
     procedure, private :: solve_block
     procedure, private :: solve_rows
     procedure, private :: solved
     procedure, private :: wavefront_adjoint
     procedure, private :: wavefront_expansion
     ! The minimand, what the minimization reads
     procedure :: validate
     ! The laws and the unknowns they read, along the fields and along a
     ! block's points
     procedure :: law_incidence
     procedure :: jacobian_pattern
     procedure :: block_linearization
     procedure, private :: unknown_of_column
     procedure :: history_of           => block_history
     procedure :: block_label
     procedure :: facts                => blocks_facts
     procedure :: unknown_owners       => owners_of_unknowns
     procedure :: begun                => march_begun
     procedure :: block_system         => march_block_system
     procedure :: written              => block_written
     procedure :: expansion_columns    => march_columns
     procedure :: expansion_right_side => march_expansion_side
     procedure :: march_solution       => march_solved
     procedure :: equation_pairing     => pairing_of_equations
     procedure :: adjoint_begun        => march_adjoint_begun
     procedure :: adjoint_right_side   => march_adjoint_side
     procedure :: adjoint_received     => march_adjoint_received
     procedure :: adjoint_placed       => march_adjoint_placed
     procedure :: adjoint_solution     => march_adjoint_solution
     procedure :: matched              => predictor_matched_to
     procedure :: restricted_estimates => march_estimates_restricted
     procedure :: restricted           => march_history_restricted
     procedure :: prolonged            => march_solution_prolonged
     procedure :: spanning             => march_coarse_space
     procedure :: monitoring           => march_monitoring
     procedure, private :: blocks_checked
     procedure, private :: rows_design
     procedure, private :: solution_columns
     procedure, private :: multipliers_assembled
     procedure, private :: scheduled_march
     procedure, private :: wavefront_march
     procedure, private :: adjoint_right_side_of
     procedure, private, non_overridable :: solution_completed
  end type discrete_minimand

  !-------------------------------------------------------------------!
  ! Type that models the observer of a block's iterates that follows
  ! the rate of each monitor over the block: each monitor's field at
  ! the block's last instant, from the iterate, against its value at
  ! the last instant of the history, over the time between them
  !
  !      rate = (phi(t_b; x) - phi(t_a)) / (t_b - t_a)
  !
  ! phi summed over the cells of the instant
  !-------------------------------------------------------------------!

  type, extends(iterate_observer) :: block_monitor
     character(len=64)     , allocatable :: names(:)
     type(tuple_evaluation), allocatable :: jets(:)
     ! the value of each monitor at the history's last instant
     real(dp)              , allocatable :: before(:)
     ! the offset of each cell's tuple in the block's unknowns at its
     ! last instant, and the tuple's width
     integer               , allocatable :: base(:)
     integer                             :: stride = 0
     ! each cell's position at the last instant, and the design
     real(dp)              , allocatable :: positions(:,:), design(:)
     real(dp)                            :: t_a = 0.0_dp, t_b = 0.0_dp
   contains
     procedure :: observed => block_monitor_observed
  end type block_monitor

contains

  !===================================================================!
  ! Returns the count of the equations of the representation laws
  ! paired with a multiplier
  !===================================================================!

  pure integer function num_represented(this)

    class(discrete_minimand)  , intent(in) :: this

    integer :: r

    num_represented = 0
    if (.not. allocated(this % representation)) return
    do r = 1, size(this % representation)
       num_represented = num_represented + size(this % representation(r) % equation)
    end do

  end function num_represented

  !===================================================================!
  ! Minimizes the discretization from one estimate: on the points of
  ! its manifold, its march as stated (minimize_on_points), a discrete
  ! residual at the design its pins fix and a discrete Lagrangian over
  ! the design they leave free.
  !
  !      a join              the estimate restricted to each part, the
  !                          fields minimized, the solutions assembled
  !      continued differs   minimize a copy with continued set
  !      otherwise           minimize_on_points
  !
  ! Continued. Each block of the chain after the first starts Newton's
  ! iteration from the solution at the last instant before it,
  ! extrapolated to the block's last instant by the start stated
  ! (extrapolated), at its instants and the stages of its steps, rather than
  ! from the estimate, which then gives the first block alone, its
  ! derivatives along time those of the estimate: the march of a
  ! motion the estimate does not follow.
  !
  ! Without a design to find, converged present, a block whose Newton
  ! iteration does not converge ends the march with converged false
  ! (zero_at_design), so that a caller may march the same statement
  ! again on finer instants.
  !===================================================================!

  recursive subroutine minimize_field(this, estimate, solution, checkpoint, snapshots, continued, by, converged, start, &
       & start_of_space)

    class(discrete_minimand)  , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimate
    type(discrete_field)      , intent(out)           :: solution
    integer                   , intent(in) , optional :: checkpoint, snapshots
    logical                   , intent(in) , optional :: continued
    type(discrete_minimizer)  , intent(in) , optional :: by
    logical                   , intent(out), optional :: converged
    integer                   , intent(in) , optional :: start, start_of_space

    class(discrete_minimand), allocatable :: iterate
    type(discrete_manifold) , allocatable :: images(:)
    type(discrete_field)    , allocatable :: part_estimates(:), part_solutions(:)
    integer                               :: p

    ! a join of the parts of a partition of the manifold the estimate is
    ! on: the estimate restricted to each part, the join solved, and the
    ! parts' solutions assembled on the whole (joined_solution)
    if (allocated(this % parts)) then
       allocate(images(size(this % parts)), part_solutions(size(this % parts)))
       do p = 1, size(this % parts)
          select type (part => this % parts(p))
          class is (discrete_minimand)
             if (.not. (part % manifold % cut_from % declared() .and. &
                  & part % manifold % cut_from % matches(estimate % on % identity))) then
                error stop 'operation_lagrangian: a join reads one estimate on the manifold of each of its parts, &
                     &or one on the whole they are cut from'
             end if
             images(p) = part % points
          end select
       end do
       part_estimates = estimate % partition(images)
       call this % minimize(part_estimates, part_solutions, checkpoint, snapshots, continued, by, converged, start, &
            & start_of_space)
       solution = this % joined_solution(part_solutions, estimate % on)
       return
    end if
    call this % validate()
    if (present(converged)) converged = .true.

    ! a march stated again: a copy of the same type, which continues as
    ! stated
    if (this % restates_march(continued, start, start_of_space)) then
       allocate(iterate, source=this)
       call iterate % continues(continued, start, start_of_space)
       call iterate % minimize(estimate, solution, checkpoint, snapshots, by=by, converged=converged)
       return
    end if
    call this % minimize_on_points(estimate, solution, checkpoint, snapshots, by, converged)

  end subroutine minimize_field

  !===================================================================!
  ! Minimizes on the manifolds of a join: the estimates and the
  ! solutions one field on the points of each part's manifold, in the
  ! order of the parts; on one manifold, the one field of each
  !
  !      L_h % minimize(estimates, solutions)    [q_T, q_B] on [T_h, B_h]
  !===================================================================!

  recursive subroutine minimize_fields(this, estimates, solutions, checkpoint, snapshots, continued, by, converged, start, &
       & start_of_space)

    class(discrete_minimand)  , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimates(:)
    type(discrete_field)      , intent(out)           :: solutions(:)
    integer                   , intent(in) , optional :: checkpoint, snapshots
    logical                   , intent(in) , optional :: continued
    type(discrete_minimizer)  , intent(in) , optional :: by
    logical                   , intent(out), optional :: converged
    integer                   , intent(in) , optional :: start, start_of_space

    if (.not. allocated(this % parts)) then
       if (size(estimates) /= 1 .or. size(solutions) /= 1) then
          error stop 'operation_lagrangian: a discretization on one manifold reads one estimate and forms one solution'
       end if
       call this % minimize(estimates(1), solutions(1), checkpoint, snapshots, continued, by, converged, start, &
            & start_of_space)
       return
    end if
    call this % joined_march(estimates, solutions, checkpoint, snapshots, continued, by, converged, start, start_of_space)

  end subroutine minimize_fields

  !===================================================================!
  ! States the march's continuation, each choice given: whether each
  ! block after the first starts from the history, and the start of
  ! its unknowns of time alone and of its fields of space; on a join,
  ! on each of its parts alike. Invalid input: a start that is none of
  ! the values START_HISTORY, START_TAYLOR, START_TAYLOR_TOP and
  ! START_COPY.
  !===================================================================!

  recursive subroutine continues(this, continued, start, start_of_space)

    class(discrete_minimand), intent(inout)        :: this
    logical                 , intent(in), optional :: continued
    integer                 , intent(in), optional :: start, start_of_space

    integer :: p

    if (present(continued)) this % continued = continued
    if (present(start)) then
       if (start < START_HISTORY .or. start > START_COPY) error stop 'operation_lagrangian: a start is one of &
            &START_HISTORY, START_TAYLOR, START_TAYLOR_TOP and START_COPY'
       this % start = start
    end if
    if (present(start_of_space)) then
       if (start_of_space < START_HISTORY .or. start_of_space > START_COPY) error stop 'operation_lagrangian: &
            &a start is one of START_HISTORY, START_TAYLOR, START_TAYLOR_TOP and START_COPY'
       this % start_of_space = start_of_space
    end if
    if (.not. allocated(this % parts)) return
    select type (parts => this % parts)
    class is (discrete_minimand)
       do p = 1, size(parts)
          call parts(p) % continues(continued, start, start_of_space)
       end do
    end select

  end subroutine continues

  !===================================================================!
  ! Returns whether a choice given of the march's continuation differs
  ! from the one this discretization states (continues)
  !===================================================================!

  logical function restates_march(this, continued, start, start_of_space) result(differs)

    class(discrete_minimand), intent(in)           :: this
    logical                 , intent(in), optional :: continued
    integer                 , intent(in), optional :: start, start_of_space

    differs = .false.
    if (present(continued)) differs = differs .or. (continued .neqv. this % continued)
    if (present(start)) differs = differs .or. start /= this % start
    if (present(start_of_space)) differs = differs .or. start_of_space /= this % start_of_space

  end function restates_march

  !===================================================================!
  ! Minimizes a join from an estimate on the manifold of each part: the
  ! march of its blocks, block b the rows of every part's block b on
  ! one set of unknowns, forward with the expansions along the design
  ! and, the equations paired, in reverse for the multipliers, each
  ! part's solution on the points of its own manifold. A join is solved
  ! on any count of images, each image's part of a block the part its
  ! exchange gives it (owners_of_unknowns), at the instants of its
  ! parts, without a schedule of checkpoints or snapshots. A march
  ! stated again is a copy's, each part continuing as stated; then on
  ! the points of the parts (minimize_on_parts).
  !===================================================================!

  recursive subroutine joined_march(this, estimates, solutions, checkpoint, snapshots, continued, by, converged, start, &
       & start_of_space)

    class(discrete_minimand)  , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimates(:)
    type(discrete_field)      , intent(out)           :: solutions(:)
    integer                   , intent(in) , optional :: checkpoint, snapshots
    logical                   , intent(in) , optional :: continued
    type(discrete_minimizer)  , intent(in) , optional :: by
    logical                   , intent(out), optional :: converged
    integer                   , intent(in) , optional :: start, start_of_space

    class(discrete_minimand), allocatable :: iterate

    call this % validate()
    if (size(estimates) /= size(this % parts) .or. size(solutions) /= size(this % parts)) then
       error stop 'operation_lagrangian: a join reads one estimate on the manifold of each of its parts, and forms one &
            &solution on each'
    end if
    if (present(checkpoint) .or. present(snapshots)) then
       error stop 'operation_lagrangian: a join is solved without a schedule of checkpoints or snapshots'
    end if

    ! continued, each part continues its march
    if (this % restates_march(continued, start, start_of_space)) then
       allocate(iterate, source=this)
       call iterate % continues(continued, start, start_of_space)
       call iterate % joined_march(estimates, solutions, by=by, converged=converged)
       return
    end if
    call this % minimize_on_parts(estimates, solutions, by, converged)

  end subroutine joined_march

  !===================================================================!
  ! Minimizes on the points of one manifold, the march as stated: the
  ! zero at the design the pins fix (zero_at_design). A type that finds
  ! a design states this again. Invalid input: a design coordinate that
  ! no pin fixes, or a law that constrains the design.
  !===================================================================!

  subroutine minimize_on_points(this, estimate, solution, checkpoint, snapshots, by, converged)

    class(discrete_minimand)  , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimate
    type(discrete_field)      , intent(out)           :: solution
    integer                   , intent(in) , optional :: checkpoint, snapshots
    type(discrete_minimizer)  , intent(in) , optional :: by
    logical                   , intent(out), optional :: converged

    if (this % seeks_design()) then
       error stop 'operation_lagrangian: a design coordinate that no pin fixes is free, and is found where &
            &dJ/ds = 0, which requires an objective or a law on the design, and the equations paired with &
            &their multiplier'
    end if
    call this % zero_at_design(estimate, solution, checkpoint, snapshots, converged=converged, by=by)

  end subroutine minimize_on_points

  !===================================================================!
  ! Minimizes a join on the points of its parts, the march as stated:
  ! solved at the design the pins of its parts state. A type that finds
  ! a design states this again. Invalid input: a design coordinate that
  ! a pin of no part fixes, or a law of a part that constrains the
  ! design.
  !===================================================================!

  subroutine minimize_on_parts(this, estimates, solutions, by, converged)

    class(discrete_minimand)  , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimates(:)
    type(discrete_field)      , intent(out)           :: solutions(:)
    type(discrete_minimizer)  , intent(in) , optional :: by
    logical                   , intent(out), optional :: converged

    type(discrete_minimizer) :: M_h
    integer(8)               :: tick, tock, rate

    if (this % seeks_design()) then
       error stop 'operation_lagrangian: Lagrangians on one design have their equations paired with their &
            &multiplier'
    end if

    call system_clock(tick, rate)
    M_h = this % minimizer_paired(by)
    if (verbosity >= 2) print '(a)', M_h % tree()
    call M_h % minimize(this, estimates, solutions, converged)
    if (present(converged)) then
       if (.not. converged) return
    end if
    call system_clock(tock)
    if (verbosity >= 1) print '(a,f10.3,a,i0,a)', 'the march with its expansions and its adjoint took ', &
         & real(tock - tick, dp) / real(rate, dp), ' s; resident memory ', resident_kilobytes() / 1024, ' MB'

  end subroutine minimize_on_parts

  !===================================================================!
  ! Returns the error of each step from the curvature of J_h in the
  ! instants, on a solution of a chain of one-step families of order p
  ! by the curvature expansion, the instants pinned: e_k, the error of
  ! J the step into instant k contributes, homogeneous of degree
  ! m = p + 1 in its step, so that with D_a = d^2 J_h / dt_a^2 and
  ! M_a = d^2 J_h / dt_a dt_(a+1), minus the derivatives of the pins'
  ! multipliers along the colours of a and of a + 1,
  !
  !    e_(a+1) = h_(a+1)^2 M_a / (m (m - 1)),   a = 2 .. n - 2,
  !
  ! and at the two steps with an end of the interval, fixed, by the
  ! diagonal at their free instant, D_a = -(M_(a-1) + M_a) the steps'
  ! parts:
  !
  !    e_2 = h_2^2 (-D_2 - M_2) / (m (m - 1))
  !    e_n = h_n^2 (-D_(n-1) - M_(n-2)) / (m (m - 1))
  !
  ! e_1 = 0, no step reaching the first instant. Where the error is the
  ! sum of its steps' parts, D_a + M_(a-1) + M_a = 0 at every instant
  ! a = 3 .. n - 2; its residual there, times the square of the mean of
  ! the two steps over m (m - 1), summed over those instants, is the
  ! uncertainty of the steps' errors.
  !===================================================================!

  function curvature_errors(this, solution, p, uncertainty) result(e)

    class(discrete_minimand)  , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: solution
    integer                   , intent(in)            :: p
    real(dp)                  , intent(out), optional :: uncertainty
    real(dp), allocatable                             :: e(:)

    type(discrete_field)  :: pins
    real(dp), allocatable :: diagonal(:), mixed(:), t(:)
    real(dp)              :: m
    integer               :: n, a

    t = this % points % instant
    n = size(t)
    m = real(p + 1, dp)
    pins = solution % fields([this % instant_multiplier])
    allocate(diagonal(n), mixed(n), e(n), source=0.0_dp)
    do a = 2, n - 1
       diagonal(a) = -pins % jet(pins % slot(1), this % points % point_of(a, 1), &
            & 1 + this % points % expansion % column(colour_of(a), 1))
    end do
    do a = 2, n - 2
       mixed(a) = -pins % jet(pins % slot(1), this % points % point_of(a, 1), &
            & 1 + this % points % expansion % column(colour_of(a + 1), 1))
       e(a + 1) = (t(a + 1) - t(a))**2 * mixed(a) / (m * (m - 1.0_dp))
    end do
    e(2) = (t(2) - t(1))**2 * (-diagonal(2) - mixed(2)) / (m * (m - 1.0_dp))
    e(n) = (t(n) - t(n - 1))**2 * (-diagonal(n - 1) - mixed(n - 2)) / (m * (m - 1.0_dp))
    if (present(uncertainty)) then
       uncertainty = 0.0_dp
       do a = 3, n - 2
          uncertainty = uncertainty + (0.5_dp * (t(a + 1) - t(a - 1)))**2 &
               & * abs(diagonal(a) + mixed(a - 1) + mixed(a)) / (m * (m - 1.0_dp))
       end do
    end if

  end function curvature_errors

  !===================================================================!
  ! Returns the disagreement in the design found, the design free: the
  ! error of nu* follows that of the gradient,
  !
  !      nu* - nu_h ~ -H^(-1) E'(nu_h),    E = J - J_h,
  !
  ! and each point's part of E' is the derivative of its eta along each
  ! design coordinate, by the disagreement expanded along it; H the
  ! derivative of the gradient, minus that of the design multipliers
  ! along each coordinate, by the reverse sweep's expansion, one solve
  ! at nu_h.
  !
  !      contribution(p)   |H^(-1) d eta(p) / dnu|
  !      shift             -H^(-1) times the sum over the points of
  !                        d eta / dnu, the estimate of nu* - nu_h
  !      uncertainty       its distance from -H^(-1) (slope_plus -
  !                        slope), the gradients of J+ at Q+ and of
  !                        J_h at Q
  !
  ! Invalid input: an expansion along other than each design
  ! coordinate. A singular H stops the program.
  !===================================================================!

  subroutine design_disagreement(this, solution, slope, slope_plus, contribution, uncertainty, shift, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discrete_minimand)  , intent(in)           :: this
    type(discrete_field)      , intent(in)           :: solution
    real(dp)                  , intent(in)           :: slope(:), slope_plus(:)
    real(dp), allocatable     , intent(out)          :: contribution(:), shift(:)
    real(dp)                  , intent(out)          :: uncertainty

    type(discrete_minimand)        :: pinned
    type(discrete_field)           :: start, side
    real(dp), allocatable          :: values(:), derivative(:,:), hessian(:,:), eta(:), kappa(:,:), eta_derivative(:,:)
    character(len=32), allocatable :: names(:)
    integer                        :: nd, nf, npts, i, p

    pinned = this
    select type (on => solution % on)
    type is (discrete_manifold)
       pinned % points = on
    end select
    if (.not. pinned % points % expansion % along_each_coordinate()) then
       error stop 'operation_lagrangian: the error of the design found is read along each design coordinate'
    end if
    ! the derivatives of order one, read whatever the order of the
    ! image's expansion
    pinned % points % expansion % order = max(1, pinned % points % expansion % order)
    values = pinned % points % expansion % at
    nd     = size(values)
    nf     = pinned % manifold % num_unknowns
    npts   = pinned % points % num_points()
    allocate(names(nf))
    names = pinned % manifold % unknown_name(1:nf)
    start = discrete_field(pinned % points, solution % value(:, 1:nf), names)
    call pinned % zero_at_design(start, side, kappa=kappa, by=by)
    eta = pinned % time_disagreement(side, derivative=eta_derivative, by=by)
    allocate(derivative(npts, nd), hessian(nd, nd))
    do i = 1, nd
       derivative(:, i) = eta_derivative(:, pinned % points % expansion % column(i, 1))
       hessian(:, i)    = -kappa(:, pinned % points % expansion % column(i, 1))
    end do
    allocate(contribution(npts))
    do p = 1, npts
       contribution(p) = norm2(linear_solution(hessian, derivative(p, :)))
    end do
    shift       = -linear_solution(hessian, sum(derivative, dim=1))
    uncertainty = norm2(shift + linear_solution(hessian, slope_plus - slope))

  end subroutine design_disagreement

  !===================================================================!
  ! Returns the instants of the next placement, count of them. On each
  ! step of a solution's instants, the step into instant k of length
  ! h_k, the step density is e_k^(1/(p_k + 1)) / h_k, e_k the sum over
  ! the cells of |eta| at instant k and p_k the order of the step's
  ! family: the density a_k^(1/(p_k + 1)) of the local error density
  ! a_k = e_k / h_k^(p_k + 1), the stationary point of the error at a
  ! count of steps. The instants are its quantiles, the first and the
  ! last the interval's ends.
  !
  !      mass(k) = mass(k - 1) + e_k^(1/(p_k + 1))
  !      t'_j    where mass = mass(t_N) (j - 1) / (count - 1)
  !
  ! Each step is then limited to the bound the chain's families state
  ! on its ratio to the step before it, from the first step forward
  ! and from the last back, every step only shortened, and the steps
  ! scaled to the interval, which keeps their ratios.
  !
  !      h_k <= bound h_(k-1)    forward from the first step
  !      h_k <= bound h_(k+1)    back from the last
  !      h   scaled to t_N - t_1
  !
  ! A density zero over every step returns no instant.
  !===================================================================!

  function placement_instants(this, solution, eta, count) result(position)

    class(discrete_minimand)  , intent(in) :: this
    type(discrete_field)      , intent(in) :: solution
    real(dp)                  , intent(in) :: eta(:)
    integer                   , intent(in) :: count
    real(dp), allocatable                  :: position(:)

    real(dp), allocatable :: t(:), mass(:), h(:)
    integer , allocatable :: accuracy(:)
    real(dp)              :: bound
    integer               :: ninst, ncells, nb, b, first, last, depth, k, c

    select type (on => solution % on)
    type is (discrete_manifold)
       t = on % instant
    class default
       error stop 'operation_lagrangian: an equidistribution places the instants of a manifold'
    end select
    ninst  = size(t)
    ncells = this % points % num_cells()
    nb     = this % schemes % num_blocks()
    allocate(accuracy(ninst), source=1)
    bound = huge(1.0_dp)
    do b = 1, nb
       call this % block_extent(b, first, last, depth)
       accuracy(first + depth:last) = this % schemes % scheme(b) % accuracy()
       bound = min(bound, this % schemes % scheme(b) % step_ratio_bound())
    end do

    ! the step density times the step, the mass of each step, and their
    ! sums from the first instant
    allocate(mass(ninst), source=0.0_dp)
    do k = 2, ninst
       mass(k) = mass(k - 1) + sum([(abs(eta(this % points % point_of(k, c))), c = 1, ncells)]) &
            & ** (1.0_dp / real(accuracy(k) + 1, dp))
    end do
    if (mass(ninst) == 0.0_dp) then
       allocate(position(0))
       return
    end if

    ! the quantiles: instant j of the count at the fraction (j - 1) /
    ! (count - 1) of the mass
    position = quantiles(t, mass, count)

    ! the bound on the ratio of a step to the step before it
    if (bound < huge(1.0_dp)) then
       h = position(2:) - position(:count - 1)
       do k = 2, size(h)
          h(k) = min(h(k), bound * h(k - 1))
       end do
       do k = size(h) - 1, 1, -1
          h(k) = min(h(k), bound * h(k + 1))
       end do
       h = h * (t(ninst) - t(1)) / sum(h)
       do k = 2, count - 1
          position(k) = position(k - 1) + h(k - 1)
       end do
       position(count) = t(ninst)
    end if

  end function placement_instants

  !===================================================================!
  ! Writes the multipliers of the conditions on the design into the
  ! solution, each a function on the design: its value at every point.
  ! mu is the inequalities' multipliers in the order stated.
  ! lambda is the pins' multipliers by the coordinate each fixes.
  !===================================================================!

  subroutine place_design_multipliers(this, mu, lambda, solution)

    class(discrete_minimand)  , intent(in)    :: this
    real(dp)                  , intent(in)    :: mu(:), lambda(:)
    type(discrete_field)      , intent(inout) :: solution

    integer, allocatable :: pin(:)
    real(dp)             :: multiplier
    integer              :: j, i, m, p, column, first

    pin = this % pinned_coordinates()
    m = 0
    p = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_design_factor()) cycle
       first = 1
       do i = 1, size(this % condition(j) % equation)
          if (this % condition(j) % constrains_design()) then
             m = m + 1
             multiplier = mu(m)
          else
             p = p + 1
             multiplier = lambda(pin(p))
          end if
          if (.not. this % condition(j) % paired) cycle
          ! the i-th column of the multiplier's name; of a march forward
          ! alone, which forms no multipliers, a column of its own after
          ! the state's, of no slot in the jet
          do column = first, size(solution % name)
             if (trim(solution % name(column)) == trim(this % condition(j) % multiplier % name)) exit
          end do
          if (column > size(solution % name)) then
             solution % name  = [character(len=32) :: solution % name, this % condition(j) % multiplier % name]
             solution % value = reshape([solution % value, spread(0.0_dp, 1, size(solution % value, 1))], &
                  & [size(solution % value, 1), column])
          end if
          first = column + 1
          solution % value(:, column) = multiplier
          if (allocated(solution % jet) .and. allocated(solution % slot)) then
             if (column <= size(solution % slot)) solution % jet(solution % slot(column), :, 1) = multiplier
          end if
       end do
    end do

  end subroutine place_design_multipliers

  !===================================================================!
  ! Returns the multipliers of the design's pins, -dJ/ds in every
  ! column, from the multipliers of the reverse sweep's design rows,
  ! the instants' pins after the design's: where the instants follow
  ! the design, the instants' multipliers, -dJ_h/dt_k, times their
  ! rates are added, the derivative of J_h through the instants
  !
  !      kappa = kappa_s + (dt/ds)^T pi
  !===================================================================!

  subroutine design_multipliers_of(this, multiplier, kappa)

    class(discrete_minimand), intent(in)  :: this
    real(dp)                , intent(in)  :: multiplier(:,0:)
    real(dp)   , allocatable, intent(out) :: kappa(:,:)

    integer :: nc, ninst

    nc = size(multiplier, 1)
    ninst = 0
    if (allocated(this % instant_multiplier)) ninst = this % points % num_instants()
    nc = nc - ninst
    allocate(kappa(nc, 0:ubound(multiplier, 2)))
    kappa = multiplier(1:nc, :)
    if (allocated(this % points % instant_design_rate) .and. ninst > 0) then
       kappa = kappa + matmul(transpose(this % points % instant_design_rate), multiplier(nc + 1:nc + ninst, :))
    end if

  end subroutine design_multipliers_of

  !===================================================================!
  ! Returns the zero at the design the image states, from an estimate:
  ! the minimization of the residual (operation_minimization), one
  ! block of the chain after another, each a residual_operator over the
  ! block's moments (its instants, and the stages of a one-step family)
  ! and the cells. The rows of every block are solved by the minimizer
  ! of by, or by the default their rows choose, and the adjoint in
  ! reverse. The solution is a discrete field of the manifold's
  ! unknowns at the instants.
  !
  !      a schedule, two images, time alone   halves, overlapped
  !      a schedule                           scheduled_march
  !      pipelined over the images            wavefront_march
  !      otherwise                            M_h % minimize
  !
  ! Schedules. With checkpoint = k or snapshots = s the state is not
  ! stored over the chain. Both sweeps run over a window of instants,
  ! the blocks being solved with the history they read; the state at
  ! the first instant of a block (the history instants before it) is
  ! stored as a snapshot where the schedule places one, and the reverse
  ! sweep solves blocks again from the snapshots, from the same
  ! estimate and through the same iterates, to form their multipliers.
  ! With checkpoint = k, a snapshot every k blocks and each segment of
  ! k blocks solved once more, its stages retained over the segment;
  !
  !      checkpoint = 3   blocks     1 2 3 | 4 5 6 | 7 8 9 | ...
  !                       snapshot   ^       ^       ^
  !
  ! with snapshots = s, the binomial schedule of Griewank, which
  ! reverses n blocks with s snapshots in the least number of block
  ! solves, t n - C(s + t + 1, t - 1) + n for the least t with
  ! C(s + 1 + t, t) >= n, the stages retained over one block. The
  ! solution stores the unknowns and the multipliers at every point,
  ! and the objective's value in place of the quadrature nodes, so that
  ! it integrates the objective alone. A chain pipelined over the
  ! images retains every stage and takes no schedule; two images on a
  ! manifold of time alone divide a scheduled reverse sweep instead.
  !
  ! With kappa present, the multipliers of the design, -dJ/ds in every
  ! column of the expansion, are returned in it. With converged
  ! present, a block whose Newton iteration does not converge ends the
  ! march, converged false and no solution formed, where it stops the
  ! program otherwise; under a schedule or a pipelined chain it stops
  ! the program either way.
  !===================================================================!

  recursive subroutine zero_at_design(this, estimate, solution, checkpoint, snapshots, kappa, functional_kappa, &
       & converged, by)

    class(discrete_minimand)  , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimate
    type(discrete_field)      , intent(out)           :: solution
    integer                   , intent(in), optional  :: checkpoint, snapshots
    real(dp), allocatable     , intent(out), optional :: kappa(:,:), functional_kappa(:,:)
    logical                   , intent(out), optional :: converged
    type(discrete_minimizer)  , intent(in), optional  :: by

    type(discrete_minimizer)        :: M_h
    class(march_state), allocatable :: state
    type(discrete_minimand)         :: halves
    type(discrete_field)            :: estimates(1), solutions(1)
    integer                         :: ninst, segment, shots, nc, k
    logical                         :: wavefront, scheduled
    integer(8)                      :: tick, tock, rate

    ninst = this % points % num_instants()
    if (present(converged)) converged = .true.
    segment = 0
    shots   = 0
    if (present(checkpoint)) segment = checkpoint
    if (present(snapshots))  shots   = snapshots
    if (segment < 0) error stop 'operation_lagrangian: checkpoint is a number of blocks, at least one'
    if (shots < 0)   error stop 'operation_lagrangian: snapshots is a number of stored states, at least one'
    if (segment > 0 .and. shots > 0) then
       error stop 'operation_lagrangian: the states are stored every checkpoint blocks, or at snapshots placed by the &
            &binomial schedule; one of the two is given'
    end if
    scheduled = segment > 0 .or. shots > 0
    if (scheduled .and. allocated(this % functional_weight)) then
       if (any(this % functional_weight /= 0.0_dp)) then
          error stop 'operation_lagrangian: an inequality on a functional of the state is solved without a checkpoint &
               &or snapshot schedule, which integrates the objective alone'
       end if
    end if
    if (scheduled .and. allocated(this % elements)) then
       error stop 'operation_lagrangian: a law projected on the cells is not solved under a checkpoint or snapshot &
            &schedule'
    end if
    if (scheduled .and. .not. this % with_chain) then
       error stop 'operation_lagrangian: checkpoints and snapshots divide a chain of blocks; the discretization has none'
    end if
    if (present(functional_kappa) .and. scheduled) then
       error stop 'operation_lagrangian: the derivatives of the functionals of the inequalities are formed &
            &without a checkpoint or snapshot schedule'
    end if
    ! with a schedule the wavefront, which retains every stage, is not
    ! formed; two images on a manifold of time alone divide the reverse
    ! sweep instead, image 2 solving the blocks again while image 1
    ! forms the multipliers of the blocks after them
    wavefront = this % pipelined() .and. .not. scheduled
    if (scheduled .and. num_images() == 2 .and. this % alone_in_time() .and. .not. this % overlapped) then
       halves = this
       halves % overlapped = .true.
       call halves % zero_at_design(estimate, solution, checkpoint, snapshots, kappa, by=by)
       return
    end if
    if (present(by)) then
       if (allocated(by % predictor) .and. (scheduled .or. wavefront)) then
          error stop 'operation_lagrangian: a predictor begins the blocks of a march solved block after block, &
               &without a checkpoint or snapshot schedule and not pipelined over the images'
       end if
    end if
    if (scheduled) then
       call this % scheduled_march(estimate, segment, shots, solution, kappa, by=by)
       return
    end if

    ! the discrete minimizer M_h of this Lagrangian: the minimizer of by
    ! paired with the blocks of this one, which may differ from the
    ! blocks by was paired with. Without by, the default of each block.
    ! Across the images, the wavefront over the blocks and the orders.
    call system_clock(tick, rate)
    M_h = this % minimizer_paired(by)
    if (verbosity >= 2) print '(a)', M_h % tree()
    ! the estimate and the solution, the one field of this manifold, in
    ! arrays of their own: a constructor passed straight as an argument
    ! is a temporary the compiler in use mishandles
    estimates(1) = estimate
    if (wavefront) then
       call this % wavefront_march(estimates, solutions, state, by=by)
    else
       call M_h % minimize(this, estimates, solutions, converged, state)
       if (present(converged)) then
          if (.not. converged) return
       end if
    end if
    call system_clock(tock)
    if (verbosity >= 1) print '(a,f10.3,a,i0,a)', 'the march with its expansions and its adjoint took ', &
         & real(tock - tick, dp) / real(rate, dp), ' s; resident memory ', resident_kilobytes() / 1024, ' MB'

    select type (state)
    type is (chain_state)
       ! the design's own multipliers, the instants' pins' after them left
       if (present(kappa) .and. allocated(state % design_multiplier)) then
          call this % design_multipliers_of(state % design_multiplier, kappa)
       end if
    end select

    ! the multipliers of the design of each functional of the state an
    ! inequality states, by a reverse sweep of its own on the same
    ! forward sweep, the functional alone the objective: -dc/ds in
    ! column m, the m-th inequality's, zero for one on the design alone
    if (present(functional_kappa)) then
       separate: block
         type(discrete_minimand)   :: alone
         logical , allocatable     :: of_state(:)
         real(dp), allocatable     :: of_design(:,:)
         integer                   :: m
         alone = this
         if (allocated(alone % objective)) deallocate(alone % objective)
         of_state = this % functional_laws()
         allocate(functional_kappa(size(this % points % expansion % values()), size(of_state)), source=0.0_dp)
         do m = 1, size(of_state)
            if (.not. of_state(m)) cycle
            alone % functional_weight    = [(0.0_dp, k = 1, size(of_state))]
            alone % functional_weight(m) = 1.0_dp
            call M_h % reversed(alone, solutions, state)
            select type (state)
            type is (chain_state)
               call this % design_multipliers_of(state % design_multiplier(:, 0:0), of_design)
               functional_kappa(:, m) = of_design(:, 0)
            end select
         end do
       end block separate
    end if
    solution = solutions(1)

  end subroutine zero_at_design

  !===================================================================!
  ! Returns the zero of a join at the design its parts state, from an
  ! estimate on the manifold of each part, a solution on each, and the
  ! multipliers of the design of each part: kappa(:, :, p) the p-th
  ! part's, -dJ/ds in every column of the expansion where the parts'
  ! are summed, as the design iteration sums them over its members.
  ! With functional_kappa present, functional_kappa(:, m, p) is -dc/ds
  ! of the m-th inequality of the p-th part, a functional of the state,
  ! by a reverse sweep of the join of its own on the same forward
  ! sweep, every part's objective removed and the functional the
  ! objective alone, the parts' multipliers summed: a functional of one
  ! part reads the others through the unknowns they share. Zero for an
  ! inequality on the design alone.
  !===================================================================!

  subroutine joined_zero_at_design(this, estimates, solutions, kappa, functional_kappa, by)

    class(discrete_minimand), intent(in)            :: this
    type(discrete_field)    , intent(in)            :: estimates(:)
    type(discrete_field)    , intent(out)           :: solutions(:)
    real(dp), allocatable   , intent(out)           :: kappa(:,:,:)
    real(dp), allocatable   , intent(out), optional :: functional_kappa(:,:,:)
    type(discrete_minimizer), intent(in) , optional :: by

    type(discrete_minimizer)        :: M_h
    class(march_state), allocatable :: state
    type(discrete_minimand)         :: alone
    logical           , allocatable :: of_state(:)
    integer                         :: p, q, m, nc, counted
    integer(8)                      :: tick, tock, rate

    call system_clock(tick, rate)
    M_h = this % minimizer_paired(by)
    if (verbosity >= 2) print '(a)', M_h % tree()
    call M_h % minimize(this, estimates, solutions, state=state)
    call system_clock(tock)
    if (verbosity >= 1) print '(a,f10.3,a,i0,a)', 'the march with its expansions and its adjoint took ', &
         & real(tock - tick, dp) / real(rate, dp), ' s; resident memory ', resident_kilobytes() / 1024, ' MB'

    ! each part's multipliers of the design, the instants' pins' after
    ! them left; forward alone, none
    if (.not. this % equation_pairing()) return
    select type (state)
    type is (joined_state)
       do p = 1, size(state % part)
          select type (part => this % parts(p))
          class is (discrete_minimand)
             if (.not. allocated(state % part(p) % design_multiplier)) then
                error stop 'operation_lagrangian: each part of a join on a design forms the multipliers of the design'
             end if
             nc = size(state % part(p) % design_multiplier, 1)
             if (allocated(part % instant_multiplier)) nc = nc - part % points % num_instants()
             if (p == 1) allocate(kappa(nc, 0:ubound(state % part(p) % design_multiplier, 2), size(state % part)))
             kappa(:, :, p) = state % part(p) % design_multiplier(1:nc, :)
          end select
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select
    if (.not. present(functional_kappa)) return

    ! the reverse sweep of each functional alone, every objective
    ! removed and the functional's weight one, every other weight zero
    alone = this
    counted = 0
    select type (parts => alone % parts)
    class is (discrete_minimand)
       do p = 1, size(parts)
          if (allocated(parts(p) % objective)) deallocate(parts(p) % objective)
          of_state = parts(p) % functional_laws()
          parts(p) % functional_weight = [(0.0_dp, m = 1, size(of_state))]
          counted = max(counted, size(of_state))
       end do
       allocate(functional_kappa(size(kappa, 1), counted, size(parts)), source=0.0_dp)
       do p = 1, size(parts)
          of_state = parts(p) % functional_laws()
          do m = 1, size(of_state)
             if (.not. of_state(m)) cycle
             parts(p) % functional_weight(m) = 1.0_dp
             call M_h % reversed(alone, solutions, state)
             parts(p) % functional_weight(m) = 0.0_dp
             select type (state)
             type is (joined_state)
                do q = 1, size(state % part)
                   functional_kappa(:, m, p) = functional_kappa(:, m, p) + &
                        & state % part(q) % design_multiplier(1:size(kappa, 1), 0)
                end do
             end select
          end do
       end do
    end select

  end subroutine joined_zero_at_design

  !===================================================================!
  ! Marches by a schedule: both sweeps by the schedule, the state in a
  ! window, and the solution of the unknowns alone at every point, the
  ! objective's value stored and the nodes not
  !===================================================================!

  subroutine scheduled_march(this, estimate, segment, shots, solution, kappa, by)
    type(discrete_minimizer)  , intent(in), optional  :: by

    class(discrete_minimand)  , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimate
    integer                   , intent(in)            :: segment, shots
    type(discrete_field)      , intent(out)           :: solution
    real(dp), allocatable     , intent(out), optional :: kappa(:,:)

    real(dp), allocatable          :: value(:,:), jet(:,:,:), adjoint(:,:,:,:), reaction(:,:,:), gauge(:,:,:)
    real(dp), allocatable          :: design_multiplier(:,:), objective_value(:), field_value(:,:,:,:)
    integer , allocatable          :: slot(:)
    character(len=32), allocatable :: names(:)
    type(stencil), allocatable     :: rows_along(:,:)
    type(expression_view)          :: view
    integer                        :: nf, ncells, ninst, c, k, nc, nm

    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    call this % blocks_checked()
    rows_along = this % space_rows()
    call this % scheduled_sweeps(estimate, rows_along, segment, shots, field_value, objective_value, &
         & adjoint, reaction, gauge, design_multiplier, by=by)

    call this % solution_columns(nf, value, names, jet, slot, nm)
    do k = 1, ninst
       do c = 1, ncells
          value(this % points % point_of(k, c), 1:nf) = field_value(:, c, k, 0)
          jet(1:nf, this % points % point_of(k, c), :) = field_value(:, c, k, :)
       end do
    end do
    do k = 1, nf
       slot(k) = k
    end do
    if (this % with_adjoint) call this % multipliers_assembled(nf, adjoint, reaction, gauge, design_multiplier, &
         & names, jet, value, slot)
    solution = discrete_field(this % points, value, names)
    solution % jet  = jet
    solution % slot = slot
    solution % rule = this % rule
    solution % objective_value   = objective_value
    solution % objective_formula = ''
    if (allocated(this % objective)) then
       view = expression_view(this % objective % component(1))
       solution % objective_formula = view % formula()
    end if
    if (present(kappa) .and. allocated(design_multiplier)) then
       nc = size(design_multiplier, 1)
       if (allocated(this % instant_multiplier)) nc = nc - ninst
       allocate(kappa(nc, 0:ubound(design_multiplier, 2)))
       kappa = design_multiplier(1:nc, :)
    end if

  end subroutine scheduled_march

  !===================================================================!
  ! Marches by the wavefront across the images, when they number the
  ! orders plus one on a manifold of time alone with one expansion:
  ! image o + 1 forms order o of every block, one block behind image o,
  ! forward and in reverse, each image's multipliers of its own order
  ! summed over the images at the end
  !
  !      wave       1    2    3    4    ...
  !      image 1    b1   b2   b3   b4         order 0
  !      image 2         b1   b2   b3         order 1
  !      image 3              b1   b2         order 2
  !===================================================================!

  subroutine wavefront_march(this, estimates, solutions, state, by)
    type(discrete_minimizer)       , intent(in), optional :: by

    class(discrete_minimand)       , intent(in)           :: this
    type(discrete_field)           , intent(in)           :: estimates(:)
    type(discrete_field)           , intent(out)          :: solutions(:)
    class(march_state), allocatable, intent(out)          :: state

    real(dp), allocatable :: sums(:)

    call this % begun(estimates, state)
    select type (state)
    type is (chain_state)
       call this % wavefront_expansion(state % rows_along, state % tuple, state % stages, by=by, &
            & given_stages=state % stages_given)
    end select
    call this % march_solution(state, solutions)
    if (.not. this % with_adjoint) return
    call this % adjoint_begun(solutions, state)
    select type (state)
    type is (chain_state)
       state % design_multiplier = 0.0_dp
       state % design_multiplier(:, this_image() - 1) = -state % partial(:, this_image() - 1)
       call this % wavefront_adjoint(state % rows_along, state % tuple, state % stages, state % gradient, &
            & state % stage_node, state % adjoint, state % incoming, state % reaction, state % gauge, &
            & state % design_multiplier, by=by)
       sums = [state % adjoint]
       call this % over_images % co_sum([state % adjoint], into=sums, proportions=[1.0_dp])
       state % adjoint = reshape(sums, shape(state % adjoint))
       sums = [state % reaction]
       call this % over_images % co_sum([state % reaction], into=sums, proportions=[1.0_dp])
       state % reaction = reshape(sums, shape(state % reaction))
       sums = [state % gauge]
       call this % over_images % co_sum([state % gauge], into=sums, proportions=[1.0_dp])
       state % gauge = reshape(sums, shape(state % gauge))
       sums = [state % design_multiplier]
       call this % over_images % co_sum([state % design_multiplier], into=sums, proportions=[1.0_dp])
       state % design_multiplier = reshape(sums, shape(state % design_multiplier))
    end select
    call this % adjoint_solution(state, solutions)

  end subroutine wavefront_march

  !===================================================================!
  ! Stops the program where the laws leave an unknown they read without
  ! a law: a discrete Lagrangian of some of the laws of a sum, formed
  ! once summed with the discrete Lagrangians that state the others.
  ! Each unknown is paired with a law that reads it, no law paired
  ! twice; laws as many as the unknowns may still leave one without a
  ! law of its own, and stop the program.
  !
  !      r1(u), r2(u), r3(u, v, w)    three laws, three unknowns:
  !                                   v and w share r3 alone
  !
  ! In a join the unknowns are the join's and so are their laws: each
  ! part's own unknowns after those of the parts before it, the i-th
  ! law of a part the row of its i-th unknown, and a pullback the
  ! unknown it pulls back, its law added into that unknown's. A
  ! pullback that no law of its part reads is paired as that unknown
  ! is.
  !
  !      part 1   q          law r1(q)
  !      part 2   f, q*      laws r2(f, q*), r3(f)     q* = q
  !      join     q, f       laws r1(q) + r3(f), r2(f, q)
  !===================================================================!

  recursive subroutine validate(this)

    class(discrete_minimand)  , intent(in) :: this

    type(bipartite_digraph)         :: joined
    integer           , allocatable :: paired(:)
    character(len=32) , allocatable :: names(:)
    integer                         :: f, p
    character(len=250)              :: message

    if (allocated(this % parts)) then
       select type (parts => this % parts)
       class is (discrete_minimand)
          do p = 1, size(parts)
             if (.not. parts(p) % formed) then
                error stop 'operation_lagrangian: the laws of the discrete Lagrangian leave an unknown they read &
                     &without a law; sum it with the discrete Lagrangians that state the others'
             end if
          end do
          call this % law_incidence(joined, names)
          paired = joined % pairing(SECOND_PART)
          f      = findloc(paired, 0, 1)
          if (f > 0) then
             write(message,'(a)') 'operation_lagrangian: the laws leave the unknown ' // trim(names(f)) // &
                  & ' without a law of its own; each law that reads it is the law of another unknown'
             error stop trim(message)
          end if
       class default
          error stop 'operation_lagrangian: the parts of a join are discrete Lagrangians'
       end select
       return
    end if
    if (.not. this % formed) then
       error stop 'operation_lagrangian: the laws of the discrete Lagrangian leave an unknown they read without a &
            &law; sum it with the discrete Lagrangians that state the others'
    end if
    paired = this % connectivity % pairing(SECOND_PART)
    f      = findloc(paired, 0, 1)
    if (f > 0) then
       write(message,'(a)') 'operation_lagrangian: the laws leave the unknown ' // &
            & trim(this % manifold % unknown_name(f)) // ' without a law of its own; each law that reads it is &
            &the law of another unknown'
       error stop trim(message)
    end if

  end subroutine validate

  !===================================================================!
  ! Returns the incidence of the laws and the unknowns they read, along
  ! the fields: an arc from an unknown into each law that reads it, the
  ! i-th law the row of the i-th unknown, with the name of each
  ! unknown. In a join the unknowns are the join's: each part's own
  ! unknowns after those of the parts before it, a pullback the unknown
  ! it pulls back, its law added into that unknown's (validate). The
  ! transpose, the unknowns each law reads, is its dual view.
  !
  !      part 1   q          law r1(q)
  !      part 2   f, q*      laws r2(f, q*), r3(f)     q* = q
  !      join     q, f       arcs q -> 1, f -> 2, q -> 2, f -> 2
  !===================================================================!

  recursive subroutine law_incidence(this, laws, names)

    class(discrete_minimand)       , intent(in)  :: this
    type(bipartite_digraph)        , intent(out) :: laws
    character(len=32), allocatable , intent(out) :: names(:)

    integer, allocatable :: first(:), whole(:), tails(:), heads(:), near(:)
    integer              :: f, p, q, g, i, n, m

    if (.not. allocated(this % parts)) then
       laws  = this % connectivity
       names = this % manifold % unknown_name(1:this % connectivity % order_of_part(SECOND_PART))
       return
    end if
    select type (parts => this % parts)
    class is (discrete_minimand)
       ! the join's number of each unknown of each part, a pullback's
       ! that of the unknown it pulls back
       allocate(first(size(parts) + 1))
       first(1) = 0
       do p = 1, size(parts)
          first(p + 1) = first(p) + parts(p) % connectivity % order_of_part(SECOND_PART)
       end do
       allocate(whole(first(size(parts) + 1)), source=0)
       allocate(names(first(size(parts) + 1)))
       n = 0
       do p = 1, size(parts)
          do f = 1, first(p + 1) - first(p)
             if (pulled(parts(p), f)) cycle
             n = n + 1
             whole(first(p) + f) = n
             names(n) = parts(p) % manifold % unknown_name(f)
          end do
       end do
       names = names(:n)
       do p = 1, size(parts)
          do f = 1, first(p + 1) - first(p)
             if (.not. pulled(parts(p), f)) cycle
             call this % declaration_of(p, f, q, g)
             whole(first(p) + f) = whole(first(q) + g)
          end do
       end do
       ! the arcs of each part, from an unknown into a law that reads it,
       ! in the join's numbers: counted, then written in the same order
       m = 0
       do p = 1, size(parts)
          do i = 1, first(p + 1) - first(p)
             call parts(p) % connectivity % in_neighbourhood(FIRST_PART, i, near)
             m = m + size(near)
          end do
       end do
       allocate(tails(m), heads(m))
       m = 0
       do p = 1, size(parts)
          do i = 1, first(p + 1) - first(p)
             call parts(p) % connectivity % in_neighbourhood(FIRST_PART, i, near)
             tails(m + 1:m + size(near)) = whole(first(p) + near)
             heads(m + 1:m + size(near)) = whole(first(p) + i)
             m = m + size(near)
          end do
       end do
       laws = bipartite_digraph(n, n, spread(SECOND_PART, 1, size(tails)), tails, &
            & spread(FIRST_PART, 1, size(heads)), heads)
    end select

  contains

    ! whether the f-th unknown of a part is a pullback
    logical function pulled(part, f)
      class(discrete_minimand), intent(in) :: part
      integer                 , intent(in) :: f
      pulled = .false.
      if (allocated(part % manifold % pulled_back)) pulled = part % manifold % pulled_back(f)
    end function pulled

  end subroutine law_incidence

  !===================================================================!
  ! Returns the pattern of the jacobian of block b at the estimates, the
  ! matrix the march linearizes there: the row and the column of each
  ! entry, and of each column the unknown, its name as its manifold
  ! declares it, and the part of a join whose own unknown it is (one
  ! without a join), as block_linearization gives them without the
  ! entries' values.
  !
  !      rows(e), columns(e)   the e-th entry
  !      names(c), parts(c)    the unknown of column c and its part
  !===================================================================!

  recursive subroutine jacobian_pattern(this, b, estimates, rows, columns, names, parts)

    class(discrete_minimand)       , intent(in)  :: this
    integer                        , intent(in)  :: b
    type(discrete_field)           , intent(in)  :: estimates(:)
    integer          , allocatable , intent(out) :: rows(:), columns(:)
    character(len=32), allocatable , intent(out) :: names(:)
    integer          , allocatable , intent(out) :: parts(:)

    real(dp), allocatable :: weights(:)

    call this % block_linearization(b, estimates, rows, columns, weights, names, parts)

  end subroutine jacobian_pattern

  !===================================================================!
  ! Returns the jacobian of block b at the fields given, the matrix the
  ! march linearizes there: the row, the column and the value of each
  ! entry, and of each column the unknown, its name as its manifold
  ! declares it, and the part of a join whose own unknown it is (one
  ! without a join). The columns run as the block's points do, moment
  ! outer and cell inner, each point's unknowns in the order declared.
  ! At a solution it is the linearization of the solved instants, the
  ! rows of the history's moments fixed.
  !
  !      rows(e), columns(e), weights(e)   the e-th entry
  !      names(c), parts(c)                the unknown of column c and
  !                                        its part
  !===================================================================!

  recursive subroutine block_linearization(this, b, estimates, rows, columns, weights, names, parts)

    class(discrete_minimand)       , intent(in)  :: this
    integer                        , intent(in)  :: b
    type(discrete_field)           , intent(in)  :: estimates(:)
    integer          , allocatable , intent(out) :: rows(:), columns(:)
    real(dp)         , allocatable , intent(out) :: weights(:)
    character(len=32), allocatable , intent(out) :: names(:)
    integer          , allocatable , intent(out) :: parts(:)

    class(march_state), allocatable :: state
    type(chain_block)               :: blk
    type(stored_field), allocatable :: inputs(:)
    real(dp)          , allocatable :: y(:)
    logical                         :: defined
    integer                         :: p, j, c

    call this % begun(estimates, state)
    call this % block_system(b, state, .false., blk)
    call rows_evaluated(blk % rows, blk % design, blk % q, y, inputs)
    call blk % rows % explicit_jacobian(blk % rows % unknown_graph(), blk % rows % bind(inputs), 1, rows, columns, &
         & weights, defined)
    if (.not. defined .or. .not. allocated(rows)) then
       rows    = [integer ::]
       columns = [integer ::]
       weights = [real(dp) ::]
    end if

    ! the unknown of each column: of a join, that of the part whose own
    ! it is, through the map of the part's columns into the join's
    allocate(names(size(blk % q)), parts(size(blk % q)))
    names = ''
    parts = 1
    select type (state)
    type is (joined_state)
       select type (each => this % parts)
       class is (discrete_minimand)
          do p = 1, size(each)
             do j = 1, size(state % maps(p) % joined)
                if (.not. state % maps(p) % own(j)) cycle
                c = state % maps(p) % joined(j)
                names(c) = each(p) % unknown_of_column(j)
                parts(c) = p
             end do
          end do
       end select
    class default
       do c = 1, size(names)
          names(c) = this % unknown_of_column(c)
       end do
    end select

  end subroutine block_linearization

  !===================================================================!
  ! Returns the name of the unknown of the c-th column of a block: its
  ! component at its point, and the field whose components hold it
  !===================================================================!

  function unknown_of_column(this, c) result(name)

    class(discrete_minimand), intent(in) :: this
    integer                 , intent(in) :: c
    character(len=32)                    :: name

    integer :: component, f, nf

    nf        = min(this % rule % num_fields(), this % manifold % num_unknowns)
    component = mod(c - 1, this % rule % num_components()) + 1
    name      = this % manifold % unknown_name(nf)
    do f = 1, nf
       if (this % rule % offset_of_field(f) >= component) exit
       name = this % manifold % unknown_name(f)
    end do

  end function unknown_of_column

  !===================================================================!
  ! Returns the blocks that solve the instants of block b's history,
  ! each once: a block c before b whose own instants cf + cd .. cl hold
  ! one of b's first depth instants
  !===================================================================!

  recursive function block_history(this, b) result(read)

    class(discrete_minimand)  , intent(in) :: this
    integer                   , intent(in) :: b
    integer, allocatable                   :: read(:)

    integer :: first, last, depth, k, c, cf, cl, cd

    if (allocated(this % parts)) then
       read = this % parts(1) % history_of(b)
       return
    end if
    allocate(read(0))
    if (.not. this % with_chain) return
    call this % block_extent(b, first, last, depth)
    do k = first, first + depth - 1
       do c = 1, b - 1
          call this % block_extent(c, cf, cl, cd)
          if (k < cf + cd .or. k > cl) cycle
          if (.not. any(read == c)) read = [read, c]
       end do
    end do

  end function block_history

  !===================================================================!
  ! Returns the line a block is announced by: its family, its
  ! instants, their times and its history
  !===================================================================!

  recursive function block_label(this, b) result(line)

    class(discrete_minimand)  , intent(in) :: this
    integer                   , intent(in) :: b
    character(len=:), allocatable          :: line

    character(len=250) :: text
    integer            :: first, last, depth

    if (allocated(this % parts)) then
       line = this % parts(1) % block_label(b)
       return
    end if
    line = ''
    if (.not. this % with_chain) return
    call this % block_extent(b, first, last, depth)
    write(text, '(a,a,a,i0,a,i0,a,es12.4,a,es12.4,a,i0,a)') 'block  ', trim(this % schemes % scheme(b) % name()), &
         & '  instants ', first, '..', last, '  t = ', this % points % instant(first), ' .. ', &
         & this % points % instant(last), '  history ', depth, ' instants'
    line = trim(text)

  end function block_label

  !===================================================================!
  ! Returns the facts a block's default minimizer is chosen from
  !===================================================================!

  recursive function blocks_facts(this) result(facts)

    class(discrete_minimand)  , intent(in) :: this
    type(block_facts)                      :: facts

    type(block_facts) :: one
    integer           :: p

    ! of a join, the first part's, with space and tying rows where a
    ! part has them, and a block the whole line where every part's is
    if (allocated(this % parts)) then
       facts = this % parts(1) % facts()
       do p = 2, size(this % parts)
          one = this % parts(p) % facts()
          facts % with_space = facts % with_space .or. one % with_space
          facts % whole_line = facts % whole_line .and. one % whole_line
          facts % tying      = facts % tying .or. one % tying
       end do
       return
    end if
    facts % with_space = this % manifold % with_space
    facts % whole_line = this % whole_line()
    facts % continued  = this % continued
    ! the rows of a block without space, and those of unknowns of time
    ! alone, state tying rows (block_rows)
    facts % tying      = .not. this % manifold % with_space .or. &
         & any(this % manifold % of_time_alone(1:this % manifold % num_unknowns))
    facts % cells      = this % points % num_cells()
    facts % width      = this % rule % num_components()

  end function blocks_facts

  !===================================================================!
  ! Checks every block's history lies within the manifold
  !===================================================================!

  subroutine blocks_checked(this)

    class(discrete_minimand)  , intent(in) :: this

    integer            :: b, first, last, depth
    character(len=250) :: message

    if (.not. this % with_chain) return
    do b = 1, this % schemes % num_blocks()
       call this % block_extent(b, first, last, depth)
       if (first < 1) then
          write(message,'(a,i0,a,i0,a,i0)') 'operation_lagrangian: block ', b, ' reads ', depth, &
               & ' instants of history before instant ', first + depth
          error stop trim(message)
       end if
    end do

  end subroutine blocks_checked

  !===================================================================!
  ! Returns the design at every point of rows, their stored input
  !===================================================================!

  function rows_design(this, rows) result(design)

    class(discrete_minimand)  , intent(in) :: this
    type(residual_operator)   , intent(in) :: rows
    type(stored_field)                     :: design

    type(typed_field_domain) :: designs

    designs = rows % design_fields()
    design  = designs % design(design_at_points(this % points % expansion % values(), rows % designs, size(rows % at)))

  end function rows_design

  !===================================================================!
  ! Returns the state from the estimate, the one field of its manifold
  ! among the estimates: the tuples at every instant
  ! and cell, in every column of the expansion along the design, and
  ! the stages of the step into each instant, one set per family that
  ! marches by stages, retained for the adjoint
  !
  !      tuple(:, c, k, 0)       the estimate's values at cell c and
  !                              instant k, every derivative component
  !                              zero, its rates where the march
  !                              continues; the coefficients of a node
  !                              beyond its value each block completes
  !                              from its law (completed_estimate)
  !      tuple(:, c, k, 1:)      zero, in the columns above
  !      stages(:, c, i, k, :)   stage i of the step into instant k
  !===================================================================!

  recursive subroutine march_begun(this, estimates, state)

    class(discrete_minimand)       , intent(in)  :: this
    type(discrete_field)           , intent(in)  :: estimates(:)
    class(march_state), allocatable, intent(out) :: state

    type(chain_state), allocatable :: march
    integer                        :: stride, nf, ncells, ninst, ncol, top, b, k, c, f
    character(len=250)             :: message
    integer , allocatable          :: step_end(:), weighed(:), stage_of(:)
    real(dp), allocatable          :: measure(:), rate(:,:)
    integer                        :: nn, l, first, last, depth
    real(dp)                       :: h, t_stage

    if (allocated(this % parts)) then
       call this % joined_begun(estimates, state)
       return
    end if
    if (size(estimates) /= 1) then
       error stop 'operation_lagrangian: a discretization on one manifold reads one estimate'
    end if
    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    ncol   = this % points % expansion % num_columns()
    if (.not. estimates(1) % on % identity % matches(this % points % identity)) then
       error stop 'operation_lagrangian: the estimate is a field on another manifold than the residual''s'
    end if
    if (estimates(1) % num_components() /= nf) then
       write(message,'(a,i0,a,i0)') 'operation_lagrangian: the estimate has one component per unknown; &
            &components = ', estimates(1) % num_components(), ', unknowns = ', nf
       error stop trim(message)
    end if
    call this % blocks_checked()
    allocate(march)
    allocate(march % tuple(stride, ncells, ninst, 0:ncol - 1), source=0.0_dp)
    do k = 1, ninst
       do c = 1, ncells
          do f = 1, estimates(1) % num_components()
             march % tuple(this % rule % offset_of_field(f) + 1, c, k, 0) = &
                  & estimates(1) % value(this % points % point_of(k, c), f)
          end do
       end do
    end do
    if (this % continued) call this % estimated_rates(march % tuple(:, :, :, 0), 1)
    if (this % with_chain) then
       top = 1
       do b = 1, this % schemes % num_blocks()
          top = max(top, this % schemes % scheme(b) % num_stages())
       end do
       allocate(march % stages(stride, ncells, top, ninst, 0:ncol - 1), source=0.0_dp)
    else
       allocate(march % stages(stride, 1, 1, 1, 0:ncol - 1), source=0.0_dp)
    end if
    ! an estimate that gives the values at the nodes of the families'
    ! stages, in the order a solution of this discretization writes
    ! them (the points, then block by block each stage of each step at
    ! every cell), begins the stages' values from them; their other
    ! components the march begins as it does without them, at each
    ! block (block_rows)
    if (this % with_chain .and. allocated(estimates(1) % node_value)) then
       if (this % continued) error stop 'operation_lagrangian: the values an estimate gives at its nodes begin &
            &a march that is not continued; a continued march extrapolates its history in their place'
       if (allocated(this % elements)) then
          if (this % elements % num_coefficients() > 1) error stop 'operation_lagrangian: the values an &
               &estimate gives at its nodes begin a march of laws at the points; a law projected on the cells &
               &completes its estimate from the law (completed_estimate)'
       end if
       if (size(estimates(1) % node_value, 2) /= nf) error stop 'operation_lagrangian: the estimate gives &
            &the values at its nodes of one field per unknown'
       if (.not. allocated(estimates(1) % node_position)) error stop 'operation_lagrangian: the estimate &
            &gives the position of each node it gives a value at'
       if (size(estimates(1) % node_position, 2) /= size(estimates(1) % node_value, 1)) error stop &
            & 'operation_lagrangian: the estimate gives the position of each node it gives a value at'
       if (size(estimates(1) % node_value, 1) > ninst * ncells) then
          nn = ninst * ncells
          do b = 1, this % schemes % num_blocks()
             if (.not. this % schemes % scheme(b) % marches_by_stages(this % rule % top_degree(nf) + 1)) cycle
             call this % block_quadrature(b, step_end, weighed, stage_of, measure, rate)
             do l = 1, size(measure)
                h = this % points % step(step_end(l))
                t_stage = this % points % instant(step_end(l) - 1) &
                     &    + this % schemes % scheme(b) % stage_abscissa(stage_of(l)) * h
                do c = 1, ncells
                   nn = nn + 1
                   if (nn > size(estimates(1) % node_value, 1)) error stop 'operation_lagrangian: the estimate &
                        &gives fewer stage nodes than this discretization''s families have'
                   if (abs(estimates(1) % node_position(1, nn) - t_stage) > 1.0e-9_dp * max(1.0_dp, abs(h))) &
                        & error stop 'operation_lagrangian: the estimate''s stage nodes are not at this &
                        &discretization''s stages'
                   do f = 1, nf
                      march % stages(this % rule % offset_of_field(f) + 1, c, stage_of(l), step_end(l), 0) = &
                           & estimates(1) % node_value(nn, f)
                   end do
                end do
             end do
          end do
          march % stages_given = .true.
       end if
    end if
    march % rows_along = this % space_rows()
    call move_alloc(march, state)

  end subroutine march_begun

  !===================================================================!
  ! Returns the rows of block b at the state, column zero, with their
  ! design and the owner of every point.
  !
  ! Forward, the block's estimate is the state; a march continued from
  ! the instant before starts every moment after the history from the
  ! tuple of the last instant of the history, extrapolated to the
  ! block's last instant by the start stated (extrapolated).
  ! Reversed, the rows at the solution, the stages as solved, and the
  ! jets of the state along each expansion at every unknown of the
  ! block, from the columns of the expansion.
  !
  !      jets(:, 0, d)   the block's unknowns q
  !      jets(:, o, d)   their column of order o along the expansion d
  !===================================================================!

  recursive subroutine march_block_system(this, b, state, reversed, blk)

    class(discrete_minimand)  , intent(in)    :: this
    integer                   , intent(in)    :: b
    class(march_state)        , intent(inout) :: state
    logical                   , intent(in)    :: reversed
    type(chain_block)         , intent(out)   :: blk

    real(dp), allocatable :: predicted(:,:), completed(:)
    integer               :: first, last, depth, m, c, stride, order, nd, d, o, column, k, i, base
    logical               :: met
    integer               :: oldest

    if (allocated(this % parts)) then
       call this % joined_block_system(b, state, reversed, blk)
       return
    end if
    select type (state)
    type is (chain_state)
       if (this % with_chain) then
          call this % block_extent(b, first, last, depth)
          met = .false.
          if (.not. reversed .and. .not. this % continues_history(this % schemes % scheme(b), first, depth)) then
             call this % completed_estimate(this % schemes % scheme(b), first, last, depth, state % rows_along, &
                  & origin, state % tuple(:, :, :, 0), state % stages(:, :, :, :, 0), completed, met)
          end if
          if (.not. allocated(state % loads)) allocate(state % loads(this % schemes % num_blocks()))
          call this % block_rows(this % schemes % scheme(b), first, last, depth, state % rows_along, origin, &
               & state % tuple(:, :, :, 0), state % stages(:, :, :, :, 0), reversed, blk, loads=state % loads(b), &
               & given_stages=state % stages_given)
          if (met) blk % q = completed
          if (this % continues_history(this % schemes % scheme(b), first, depth) .and. .not. reversed) then
             stride    = this % rule % num_components()
             predicted = state % tuple(:, :, first + depth - 1, 0)
             oldest    = max(first, first + depth - 3, 2)
             call this % extrapolated(state % tuple(:, :, oldest:first + depth - 1, 0), &
                  & [(this % points % instant(k), k = oldest, first + depth - 1)], this % points % instant(last), &
                  & predicted)
             do m = blk % instant_moment(depth) + 1, blk % graph % num_factor_vertices(FIRST_FACTOR)
                do c = 1, blk % num_cells
                   blk % q(blk % tuple_at(m, c) + 1:blk % tuple_at(m, c) + stride) = predicted(:, c)
                end do
             end do
          end if
          ! a predictor's solution: the components it wrote, at the own
          ! instants and at the stages of the block's steps, in place of
          ! the estimate begun without it
          if (allocated(state % predicted_slots)) then
             if (.not. reversed) then
                do k = depth + 1, last - first + 1
                   do c = 1, blk % num_cells
                      base = blk % tuple_at(blk % instant_moment(k), c)
                      where (state % predicted_slots) blk % q(base + 1:base + size(state % predicted_slots)) = &
                           & state % tuple(:, c, first + k - 1, 0)
                   end do
                end do
                do k = max(1, depth), last - first
                   do i = 1, blk % num_stages
                      do c = 1, blk % num_cells
                         base = blk % tuple_at(blk % stage_moment(k, i), c)
                         where (state % predicted_slots) blk % q(base + 1:base + size(state % predicted_slots)) = &
                              & state % stages(:, c, i, first + k, 0)
                      end do
                   end do
                end do
             end if
             deallocate(state % predicted_slots)
          end if
       else
          call this % point_rows(state % tuple(:, :, :, 0), blk)
       end if
       blk % design = this % rows_design(blk % rows)
       blk % owner  = this % point_owners(blk)
       if (reversed) then
          order = this % points % expansion % order
          nd    = max(1, this % points % expansion % num_expansions())
          if (allocated(state % jets)) deallocate(state % jets, state % mu)
          allocate(state % jets(size(blk % q), 0:order, nd), state % mu(size(blk % q), 0:order, nd), source=0.0_dp)
          do d = 1, nd
             state % jets(:, 0, d) = blk % q
             do o = 1, order
                column = this % points % expansion % column(d, o)
                call blk % from_points(EVERY_MOMENT, origin, state % tuple(:, :, :, column), state % jets(:, o, d), &
                     & state % stages(:, :, :, :, column))
             end do
          end do
       end if
    end select

  end subroutine march_block_system

  !===================================================================!
  ! Writes a column of a block's unknowns into the state at the
  ! block's own instants and the stages of its steps
  !===================================================================!

  recursive subroutine block_written(this, blk, x, column, state)

    class(discrete_minimand)  , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    real(dp)                  , intent(in)    :: x(:)
    integer                   , intent(in)    :: column
    class(march_state)        , intent(inout) :: state

    if (allocated(this % parts)) then
       call this % joined_written(x, column, state)
       return
    end if
    select type (state)
    type is (chain_state)
       call blk % to_points(OWN_MOMENTS, origin, x, state % tuple(:, :, :, column), state % stages(:, :, :, :, column))
    end select

  end subroutine block_written

  !===================================================================!
  ! Returns the columns of the expansion this image forms, each as
  ! (d, m, column), the direction outer and the order inner
  !
  !      (1, 1, c11) (1, 2, c12) ... (2, 1, c21) (2, 2, c22) ...
  !===================================================================!

  recursive function march_columns(this) result(columns)

    class(discrete_minimand)  , intent(in) :: this
    integer, allocatable                   :: columns(:,:)

    integer :: d, m

    if (allocated(this % parts)) then
       columns = this % parts(1) % expansion_columns()
       return
    end if
    allocate(columns(3, 0))
    do d = 1, this % points % expansion % num_expansions()
       if (.not. this % expansion_owned(d)) cycle
       do m = 1, this % points % expansion % order
          columns = reshape([columns, d, m, this % points % expansion % column(d, m)], [3, size(columns, 2) + 1])
       end do
    end do

  end function march_columns

  !===================================================================!
  ! Returns the right side of the expansion of order m along d of a
  ! block
  !===================================================================!

  recursive subroutine march_expansion_side(this, blk, d, m, state, rhs)

    class(discrete_minimand)  , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: d, m
    class(march_state)        , intent(inout) :: state
    real(dp), allocatable     , intent(out)   :: rhs(:)

    if (allocated(this % parts)) then
       call this % joined_expansion_side(blk, d, m, state, rhs)
       return
    end if
    select type (state)
    type is (chain_state)
       call this % expansion_source(blk, origin, d, m, state % tuple, state % stages, rhs)
    end select

  end subroutine march_expansion_side

  !===================================================================!
  ! Returns the solution of the march: the state at every point, with
  ! the jet the rule lays out and the quadrature nodes; the expansions
  ! shared among the images summed once first, column zero being
  ! complete on every image. Where the images divide the instants of a
  ! block, every image forms every column, and nothing is summed.
  !===================================================================!

  recursive subroutine march_solved(this, state, solutions)

    class(discrete_minimand)  , intent(in)    :: this
    class(march_state)        , intent(inout) :: state
    type(discrete_field)      , intent(out)   :: solutions(:)

    integer               :: nf, ncells, ninst, stride, k, c, f

    if (allocated(this % parts)) then
       call this % joined_solved(state, solutions)
       return
    end if
    if (size(solutions) /= 1) then
       error stop 'operation_lagrangian: a discretization on one manifold forms one solution'
    end if
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    stride = this % rule % num_components()
    select type (state)
    type is (chain_state)
       ! with the instants divided every image has formed every column
       if (this % points % expansion % order > 0 .and. this % shares_expansions()) then
          call columns_above_summed(state % tuple, size(state % tuple), size(state % tuple, 4), over=this % over_images)
          call columns_above_summed(state % stages, size(state % stages), size(state % stages, 5), over=this % over_images)
       end if
       call this % solution_columns(stride, state % value, state % names, state % jet, state % slot, state % nm)
       do k = 1, ninst
          do c = 1, ncells
             do f = 1, nf
                state % value(this % points % point_of(k, c), f) = state % tuple(this % rule % offset_of_field(f) + 1, &
                     & c, k, 0)
             end do
             state % jet(1:stride, this % points % point_of(k, c), :) = state % tuple(:, c, k, :)
          end do
       end do
       solutions(1) = discrete_field(this % points, state % value(:, 1:nf), state % names(1:nf))
       solutions(1) % jet  = state % jet
       solutions(1) % slot = state % slot(1:nf)
       solutions(1) % rule = this % rule
       call this % quadrature_nodes(origin, state % tuple, state % stages, solutions(1), state % stage_node)
    end select

  end subroutine march_solved

  !===================================================================!
  ! Matches a predictor to this discretization, so that the predictor
  ! is solved on the same instants, by the same chain and on the same
  ! blocks, with the same history and the same continuation, and every
  ! field it names that this discretization also names has the same
  ! components. A field it names that this discretization does not is
  ! its own; without a restriction it is refused. A field of this
  ! discretization's that a prolongation states is not the
  ! predictor's, and is of time alone. A join, on either side, is
  ! refused.
  !
  !      the data       t1 t2 t3 | t4 t5 t6     its fields  q  r  lambda
  !      the predictor  t1 t2 t3 | t4 t5 t6     its fields  q  r
  !===================================================================!

  subroutine predictor_matched_to(this, predictor, by, prolonging)

    class(discrete_minimand)  , intent(in)    :: this
    class(minimand)           , intent(inout) :: predictor
    type(restriction)         , intent(in)    :: by(:)
    type(prolongation)        , intent(in)    :: prolonging(:)

    integer :: k, b, f, g, r, first, last, depth, pfirst, plast, pdepth, wp, wl

    select type (predictor)
    class is (discrete_minimand)
       if (allocated(this % parts) .or. allocated(predictor % parts)) then
          error stop 'operation_lagrangian: a predictor predicts a discretization on one manifold, and is one'
       end if
       if (.not. (this % with_chain .and. predictor % with_chain)) then
          error stop 'operation_lagrangian: a predictor begins the blocks of a march by a chain, and is marched by &
               &that chain'
       end if
       if (predictor % points % num_instants() /= this % points % num_instants()) then
          error stop 'operation_lagrangian: a predictor is solved on the instants of the discretization it predicts'
       end if
       do k = 1, this % points % num_instants()
          if (abs(predictor % points % instant(k) - this % points % instant(k)) > &
               & 1.0e-12_dp * max(1.0_dp, abs(this % points % instant(k)))) then
             error stop 'operation_lagrangian: a predictor is solved on the instants of the discretization it predicts'
          end if
       end do
       if (predictor % points % num_cells() /= this % points % num_cells()) then
          error stop 'operation_lagrangian: a predictor is solved on the cells of the discretization it predicts'
       end if
       if (this % with_chain) then
          if (.not. (predictor % schemes == this % schemes)) then
             error stop 'operation_lagrangian: a predictor is marched by the chain of the discretization it predicts, &
                  &on the same blocks and at the same stages'
          end if
          do b = 1, this % schemes % num_blocks()
             call this % block_extent(b, first, last, depth)
             call predictor % block_extent(b, pfirst, plast, pdepth)
             if (pfirst /= first .or. plast /= last .or. pdepth /= depth) then
                error stop 'operation_lagrangian: a predictor reads the history of each block that the discretization &
                     &it predicts reads'
             end if
          end do
       end if
       do r = 1, size(by)
          if (predictor % field_named(by(r) % name) == 0) then
             error stop 'operation_lagrangian: a restriction restricts ' // trim(by(r) % name) // ', which is not a &
                  &field of the predictor'
          end if
          if (this % field_named(by(r) % name) /= 0) then
             error stop 'operation_lagrangian: a restriction restricts ' // trim(by(r) % name) // ', a field of the &
                  &discretization predicted, which begins the predictor''s field of that name; one source a field'
          end if
          if (count(by % name == by(r) % name) > 1) then
             error stop 'operation_lagrangian: two restrictions restrict ' // trim(by(r) % name)
          end if
          if (.not. this % manifold % same_support(by(r) % field % on)) then
             error stop 'operation_lagrangian: the restriction of ' // trim(by(r) % name) // ' is from a field on &
                  &another manifold than the discretization predicted'
          end if
       end do
       do f = 1, predictor % manifold % num_unknowns
          g  = this % field_named(predictor % manifold % unknown_name(f))
          wp = predictor % field_width(f)
          if (g == 0) then
             if (.not. any(by % name == predictor % manifold % unknown_name(f))) then
                error stop 'operation_lagrangian: the predictor''s field ' // &
                     & trim(predictor % manifold % unknown_name(f)) // ' is not a field of the discretization it &
                     &predicts, and no restriction states it'
             end if
             if (wp /= predictor % rule % degree_of_field(f) + 1) then
                error stop 'operation_lagrangian: a restriction states a field of time alone, its value and its &
                     &derivatives along time; the field is ' // trim(predictor % manifold % unknown_name(f))
             end if
             cycle
          end if
          ! the same components, or the leading of a field of time alone:
          ! its value and its derivatives along time to a lower order
          wl = this % field_width(g)
          if (wp /= wl .and. .not. (wp < wl .and. wp == predictor % rule % degree_of_field(f) + 1 .and. &
               & wl == this % rule % degree_of_field(g) + 1)) then
             error stop 'operation_lagrangian: the predictor''s field ' // trim(predictor % manifold % unknown_name(f)) &
                  & // ' has other components than the field of that name of the discretization it predicts'
          end if
       end do
       do r = 1, size(prolonging)
          g = this % field_named(prolonging(r) % name)
          if (g == 0) then
             error stop 'operation_lagrangian: a prolongation prolongs ' // trim(prolonging(r) % name) // ', which is &
                  &not a field of the discretization predicted'
          end if
          if (predictor % field_named(prolonging(r) % name) /= 0) then
             error stop 'operation_lagrangian: a prolongation prolongs ' // trim(prolonging(r) % name) // ', a field &
                  &of the predictor, which begins the field of that name; one source a field'
          end if
          if (count(prolonging % name == prolonging(r) % name) > 1) then
             error stop 'operation_lagrangian: two prolongations prolong ' // trim(prolonging(r) % name)
          end if
          if (.not. predictor % manifold % same_support(prolonging(r) % field % on)) then
             error stop 'operation_lagrangian: the prolongation of ' // trim(prolonging(r) % name) // ' is from a &
                  &field on another manifold than the predictor''s'
          end if
          if (this % field_width(g) /= this % rule % degree_of_field(g) + 1) then
             error stop 'operation_lagrangian: a prolongation states a field of time alone, its value and its &
                  &derivatives along time; the field is ' // trim(prolonging(r) % name)
          end if
       end do
       predictor % continued      = this % continued
       predictor % start          = this % start
       predictor % start_of_space = this % start_of_space
    class default
       error stop 'operation_lagrangian: a predictor of a discretization is a discretization'
    end select

  end subroutine predictor_matched_to

  !===================================================================!
  ! Returns the estimates of a predictor restricted from this
  ! discretization's: each field the predictor names, the field of the
  ! same name, at every instant and cell
  !===================================================================!

  subroutine march_estimates_restricted(this, estimates, to, restricted, by)

    class(discrete_minimand)         , intent(in)  :: this
    type(discrete_field)             , intent(in)  :: estimates(:)
    class(minimand)                  , intent(in)  :: to
    type(discrete_field), allocatable, intent(out) :: restricted(:)
    type(restriction)                , intent(in)  :: by(:)

    real(dp)         , allocatable :: value(:,:), tuple(:), restricted_value(:)
    logical          , allocatable :: stored(:)
    character(len=32), allocatable :: names(:)
    integer                        :: k, c, f, g, r, p, u

    if (size(estimates) /= 1) error stop 'operation_lagrangian: a discretization on one manifold reads one estimate'
    select type (to)
    class is (discrete_minimand)
       allocate(value(size(estimates(1) % value, 1), to % manifold % num_unknowns), source=0.0_dp)
       names = to % manifold % unknown_name(1:to % manifold % num_unknowns)
       ! a tuple of the estimate's values alone, at this rule's offsets
       allocate(tuple(this % rule % num_components()), stored(this % rule % num_components()))
       stored = .false.
       do u = 1, this % manifold % num_unknowns
          stored(this % rule % offset_of_field(u) + 1) = .true.
       end do
       do f = 1, to % manifold % num_unknowns
          g = this % field_named(names(f))
          r = findloc(by % name, names(f), dim=1)
          do k = 1, this % points % num_instants()
             do c = 1, this % points % num_cells()
                p = this % points % point_of(k, c)
                if (g /= 0) then
                   value(to % points % point_of(k, c), f) = estimates(1) % value(p, g)
                else
                   tuple = 0.0_dp
                   do u = 1, this % manifold % num_unknowns
                      tuple(this % rule % offset_of_field(u) + 1) = estimates(1) % value(p, u)
                   end do
                   restricted_value = by(r) % field % on_tuple(tuple, this % rule, this % points % position(p), &
                        & this % points % expansion % values(), stored)
                   value(to % points % point_of(k, c), f) = restricted_value(1)
                end if
             end do
          end do
       end do
       allocate(restricted(1))
       restricted(1) = discrete_field(to % points, value, names)
    end select

  end subroutine march_estimates_restricted

  !===================================================================!
  ! Writes block b's history from this discretization's state into a
  ! predictor's: at each instant before the block's first own instant,
  ! each field the predictor names, from the field of the same name
  !
  !      this state   ... t_(a-1) t_a | own instants
  !                         |      |
  !      predictor    ... t_(a-1) t_a | own instants, its solve
  !===================================================================!

  subroutine march_history_restricted(this, b, state, to, onto, by)

    class(discrete_minimand)  , intent(in)    :: this
    integer                   , intent(in)    :: b
    class(march_state)        , intent(in)    :: state
    class(minimand)           , intent(in)    :: to
    class(march_state)        , intent(inout) :: onto
    type(restriction)         , intent(inout) :: by(:)

    type(continuous_field) :: t, jet
    integer :: first, last, depth, f, g, w, o, p, r, k, c, d

    if (.not. this % with_chain) return
    call this % block_extent(b, first, last, depth)
    if (depth == 0) return
    select type (to)
    class is (discrete_minimand)
       select type (state)
       type is (chain_state)
          select type (onto)
          type is (chain_state)
             do f = 1, to % manifold % num_unknowns
                g = this % field_named(to % manifold % unknown_name(f))
                w = to % field_width(f)
                p = to % rule % offset_of_field(f)
                if (g /= 0) then
                   o = this % rule % offset_of_field(g)
                   onto % tuple(p + 1:p + w, :, first:first + depth - 1, 0) = &
                        & state % tuple(o + 1:o + w, :, first:first + depth - 1, 0)
                   cycle
                end if
                ! the restriction and its derivatives along time, prepared
                ! on this tuple at the first block, at each instant of the
                ! history and each cell
                r = findloc(by % name, to % manifold % unknown_name(f), dim=1)
                if (.not. allocated(by(r) % jet)) then
                   t = this % manifold % coordinate('t')
                   allocate(by(r) % jet(w))
                   jet = by(r) % field
                   do d = 1, w
                      if (d > 1) jet = jet % derivative([t])
                      by(r) % jet(d) = jet % prepared_on(this % rule)
                   end do
                end if
                do k = first, first + depth - 1
                   do c = 1, size(state % tuple, 2)
                      do d = 1, w
                         onto % tuple(p + d, c, k, 0) = by(r) % jet(d) % value(state % tuple(:, c, k, 0), &
                              & this % points % position(this % points % point_of(k, c)), &
                              & this % points % expansion % values())
                      end do
                   end do
                end do
             end do
          end select
       end select
    end select

  end subroutine march_history_restricted

  !===================================================================!
  ! Writes this predictor's solution at block b into the state of the
  ! discretization it predicts: at each own instant of the block and
  ! each stage of its steps, each field the predictor names, into the
  ! field of the same name, and each field a prolongation states, its
  ! value and its derivatives along time evaluated on the predictor's
  ! components there. The components written are marked, so that the
  ! block's estimate is begun from them, and its other components as
  ! without a predictor (march_block_system).
  !
  !      predictor    t_a | own instants and stages: c, c'
  !                         |  by name, and x1 = c - d, x1' = c'
  !      this state   t_a | own instants and stages: x1, x1'
  !===================================================================!

  subroutine march_solution_prolonged(this, b, state, to, onto, by)

    class(discrete_minimand)  , intent(in)    :: this
    integer                   , intent(in)    :: b
    class(march_state)        , intent(in)    :: state
    class(minimand)           , intent(in)    :: to
    class(march_state)        , intent(inout) :: onto
    type(prolongation)        , intent(inout) :: by(:)

    type(continuous_field) :: t, jet
    real(dp), allocatable  :: position(:), derivatives(:)
    integer :: first, last, depth, f, g, w, o, p, ns, r, d, k, c, s, j

    select type (to)
    class is (discrete_minimand)
       select type (state)
       type is (chain_state)
          select type (onto)
          type is (chain_state)
             allocate(onto % predicted_slots(size(onto % tuple, 1)), source=.false.)
             onto % num_spanned = 0
             if (to % with_chain) then
                call to % block_extent(b, first, last, depth)
             else
                first = 1
                last  = to % points % num_instants()
                depth = 0
             end if
             ns = min(size(onto % stages, 3), size(state % stages, 3))
             do f = 1, this % manifold % num_unknowns
                g = to % field_named(this % manifold % unknown_name(f))
                if (g == 0) cycle
                w = this % field_width(f)
                p = this % rule % offset_of_field(f)
                o = to % rule % offset_of_field(g)
                onto % predicted_slots(o + 1:o + w) = .true.
                onto % tuple(o + 1:o + w, :, first + depth:last, 0) = state % tuple(p + 1:p + w, :, first + depth:last, 0)
                do k = first + depth, last
                   do c = 1, size(state % tuple, 2)
                      do d = 1, w
                         call spanned_entry(onto, [0, k, c, o + d, p + d], 1.0_dp)
                      end do
                   end do
                end do
                if (to % with_chain .and. last > first + max(1, depth) - 1) then
                   onto % stages(o + 1:o + w, :, 1:ns, first + max(1, depth):last, 0) = &
                        & state % stages(p + 1:p + w, :, 1:ns, first + max(1, depth):last, 0)
                   do k = first + max(1, depth), last
                      do s = 1, min(ns, this % schemes % scheme(b) % num_stages())
                         do c = 1, size(state % stages, 2)
                            do d = 1, w
                               call spanned_entry(onto, [s, k, c, o + d, p + d], 1.0_dp)
                            end do
                         end do
                      end do
                   end do
                end if
             end do
             ! each prolongation and its derivatives along time, at each
             ! own instant and stage and each cell
             if (size(by) > 0) t = this % manifold % coordinate('t')
             do r = 1, size(by)
                g = to % field_named(by(r) % name)
                w = to % field_width(g)
                o = to % rule % offset_of_field(g)
                onto % predicted_slots(o + 1:o + w) = .true.
                ! prepared on the predictor's tuple at the first block
                if (.not. allocated(by(r) % jet)) then
                   allocate(by(r) % jet(w))
                   jet = by(r) % field
                   do d = 1, w
                      if (d > 1) jet = jet % derivative([t])
                      by(r) % jet(d) = jet % prepared_on(this % rule)
                   end do
                end if
                do k = first + depth, last
                   do c = 1, size(state % tuple, 2)
                      do d = 1, w
                         onto % tuple(o + d, c, k, 0) = by(r) % jet(d) % value(state % tuple(:, c, k, 0), &
                              & this % points % position(this % points % point_of(k, c)), &
                              & this % points % expansion % values(), derivatives)
                         do j = 1, size(derivatives)
                            call spanned_entry(onto, [0, k, c, o + d, by(r) % jet(d) % slot(j - 1)], derivatives(j))
                         end do
                      end do
                   end do
                end do
                if (.not. (to % with_chain .and. last > first + max(1, depth) - 1)) cycle
                ! a stage at its own time, the step's start plus its
                ! abscissa times the step; a multistep family has none
                do k = first + max(1, depth), last
                   do s = 1, min(ns, this % schemes % scheme(b) % num_stages())
                      do c = 1, size(state % stages, 2)
                         position = this % points % position(this % points % point_of(k - 1, c))
                         position(1) = this % points % instant(k - 1) &
                              & + this % schemes % scheme(b) % stage_abscissa(s) * this % points % step(k)
                         do d = 1, w
                            onto % stages(o + d, c, s, k, 0) = by(r) % jet(d) % value(state % stages(:, c, s, k, 0), &
                                 & position, this % points % expansion % values(), derivatives)
                            do j = 1, size(derivatives)
                               call spanned_entry(onto, [s, k, c, o + d, by(r) % jet(d) % slot(j - 1)], derivatives(j))
                            end do
                         end do
                      end do
                   end do
                end do
             end do
          end select
       end select
    end select

  end subroutine march_solution_prolonged

  !===================================================================!
  ! Appends an entry of the coarse space a predictor's solution spans:
  ! at (stage, instant, cell, component written, predictor's component),
  ! the weight, the derivative of the one by the other
  !===================================================================!

  pure subroutine spanned_entry(onto, at, weight)

    type(chain_state), intent(inout) :: onto
    integer          , intent(in)    :: at(5)
    real(dp)         , intent(in)    :: weight

    integer , allocatable :: grown_at(:,:)
    real(dp), allocatable :: grown_weight(:)

    if (.not. allocated(onto % spanned_at)) allocate(onto % spanned_at(5, 64), onto % spanned_weight(64))
    if (onto % num_spanned == size(onto % spanned_weight)) then
       allocate(grown_at(5, 2 * size(onto % spanned_weight)), grown_weight(2 * size(onto % spanned_weight)))
       grown_at(:, 1:onto % num_spanned) = onto % spanned_at(:, 1:onto % num_spanned)
       grown_weight(1:onto % num_spanned) = onto % spanned_weight(1:onto % num_spanned)
       call move_alloc(grown_at, onto % spanned_at)
       call move_alloc(grown_weight, onto % spanned_weight)
    end if
    onto % num_spanned = onto % num_spanned + 1
    onto % spanned_at(:, onto % num_spanned) = at
    onto % spanned_weight(onto % num_spanned) = weight

  end subroutine spanned_entry

  !===================================================================!
  ! Returns the coarse space of block b's unknowns that the predictor's
  ! solution spans: the derivatives of the components it wrote, each a
  ! row of the block's unknowns, by the predictor's components, each a
  ! column of the unknowns of the predictor's block, from, at the same
  ! instant or stage and cell (march_solution_prolonged). Invalid
  ! input: a state the predictor's solution was not prolonged onto.
  !
  !      rows      blk  % tuple_at(moment, cell) + component written
  !      columns   from % tuple_at(moment, cell) + predictor's component
  !===================================================================!

  subroutine march_coarse_space(this, b, state, blk, from, space)

    class(discrete_minimand), intent(in)    :: this
    integer                 , intent(in)    :: b
    class(march_state)      , intent(inout) :: state
    type(chain_block)       , intent(in)    :: blk, from
    type(coarse_space)      , intent(out)   :: space

    integer, allocatable :: rows(:), columns(:)
    logical, allocatable :: entered(:)
    integer              :: first, last, depth, e, s, k, c, m, mp

    select type (state)
    type is (chain_state)
       if (this % with_chain) then
          call this % block_extent(b, first, last, depth)
       else
          first = 1
          last  = this % points % num_instants()
          depth = 0
       end if
       allocate(rows(state % num_spanned), columns(state % num_spanned), entered(state % num_spanned))
       do e = 1, state % num_spanned
          s = state % spanned_at(1, e)
          k = state % spanned_at(2, e)
          c = state % spanned_at(3, e)
          entered(e) = .true.
          if (s == 0) then
             m  = blk % instant_moment(k - first + 1)
             mp = from % instant_moment(k - first + 1)
          else
             m  = blk % stage_moment(k - first, s)
             mp = from % stage_moment(k - first, s)
             ! the last stage of a family whose last stage is the
             ! instant, one moment, entered once, at the instant
             entered(e) = m /= blk % instant_moment(k - first + 1)
          end if
          rows(e)    = blk % tuple_at(m, c) + state % spanned_at(4, e)
          columns(e) = from % tuple_at(mp, c) + state % spanned_at(5, e)
       end do
       space = coarse_space(pack(rows, entered), pack(columns, entered), &
            & pack(state % spanned_weight(1:state % num_spanned), entered))
       state % num_spanned = 0
    class default
       error stop 'operation_lagrangian: a coarse space is spanned on the state of a chain'
    end select

  end subroutine march_coarse_space

  !===================================================================!
  ! Forms the observer of block b's iterates for the monitors: their
  ! fields prepared on the rule's tuple at the first block, their values
  ! at the last instant of the block's history, and where each cell's
  ! tuple lies in the block's unknowns at its last instant. A block
  ! without history, the first, has no rate and no observer. Invalid
  ! input: monitors of a join.
  !===================================================================!

  subroutine march_monitoring(this, b, state, blk, monitors, observer)

    class(discrete_minimand)            , intent(in)    :: this
    integer                             , intent(in)    :: b
    class(march_state)                  , intent(in)    :: state
    type(chain_block)                   , intent(in)    :: blk
    type(monitor)                       , intent(inout) :: monitors(:)
    class(iterate_observer), allocatable, intent(out)   :: observer

    type(block_monitor)   :: watch
    real(dp), allocatable :: position(:)
    integer :: first, last, depth, i, c, ka

    if (allocated(this % parts)) error stop 'operation_lagrangian: the monitors of a joined march are not stated'
    if (.not. this % with_chain) return
    call this % block_extent(b, first, last, depth)
    if (depth == 0) return
    select type (state)
    type is (chain_state)
       ka = first + depth - 1
       allocate(watch % names(size(monitors)), watch % jets(size(monitors)), watch % before(size(monitors)))
       allocate(watch % base(blk % num_cells))
       watch % design = this % points % expansion % values()
       position   = this % points % position(this % points % point_of(ka, 1))
       watch % t_a = position(1)
       position   = this % points % position(this % points % point_of(last, 1))
       watch % t_b = position(1)
       allocate(watch % positions(size(position), blk % num_cells))
       watch % stride = blk % rows % stride()
       do c = 1, blk % num_cells
          watch % base(c) = blk % tuple_at(blk % instant_moment(last - first + 1), c)
          watch % positions(:, c) = this % points % position(this % points % point_of(last, c))
       end do
       do i = 1, size(monitors)
          if (.not. allocated(monitors(i) % jet)) &
               & allocate(monitors(i) % jet, source=monitors(i) % field % prepared_on(this % rule))
          watch % names(i) = monitors(i) % name
          watch % jets(i)  = monitors(i) % jet
          watch % before(i) = 0.0_dp
          do c = 1, blk % num_cells
             watch % before(i) = watch % before(i) + watch % jets(i) % value(state % tuple(:, c, ka, 0), &
                  & this % points % position(this % points % point_of(ka, c)), watch % design)
          end do
       end do
       allocate(observer, source=watch)
    end select

  end subroutine march_monitoring

  !===================================================================!
  ! Prints the rate of each monitor over the block at an iterate, its
  ! fields read from the iterate at the block's last instant
  !===================================================================!

  subroutine block_monitor_observed(this, x, iteration)

    class(block_monitor), intent(inout) :: this
    real(dp)            , intent(in)    :: x(:)
    integer             , intent(in)    :: iteration

    real(dp) :: after
    integer  :: i, c

    if (verbosity < 1) return
    do i = 1, size(this % jets)
       after = 0.0_dp
       do c = 1, size(this % base)
          after = after + this % jets(i) % value(x(this % base(c) + 1:this % base(c) + this % stride), &
               & this % positions(:, c), this % design)
       end do
       print '(i5,es24.15,2x,a)', iteration, (after - this % before(i)) / (this % t_b - this % t_a), &
            & trim(this % names(i))
    end do

  end subroutine block_monitor_observed

  !===================================================================!
  ! Returns the minimizer of this march paired with by: by's block
  ! minimizer, predictor and its minimizer, restrictions, prolongations
  ! and monitors on this march's blocks, which may differ from the
  ! blocks by was paired with; without by, the default of each block
  !===================================================================!

  function minimizer_paired(this, by) result(M_h)

    class(discrete_minimand), intent(in)           :: this
    type(discrete_minimizer), intent(in), optional :: by
    type(discrete_minimizer)                       :: M_h

    M_h = discrete_minimizer(this)
    if (.not. present(by)) return
    if (allocated(by % block)) M_h = discrete_minimizer(this, by % block)
    if (allocated(by % predictor)) allocate(M_h % predictor, source=by % predictor)
    if (allocated(by % predictor_minimizer)) allocate(M_h % predictor_minimizer, source=by % predictor_minimizer)
    if (allocated(by % restrictions)) M_h % restrictions = by % restrictions
    if (allocated(by % prolongations)) M_h % prolongations = by % prolongations
    if (allocated(by % monitors)) M_h % monitors = by % monitors

  end function minimizer_paired

  !===================================================================!
  ! Returns the unknown of a discretization named name, zero where it
  ! names none
  !===================================================================!

  pure integer function field_named(this, name) result(f)

    class(discrete_minimand), intent(in) :: this
    character(len=*)        , intent(in) :: name

    integer :: g

    f = 0
    do g = 1, this % manifold % num_unknowns
       if (trim(this % manifold % unknown_name(g)) == trim(name)) then
          f = g
          return
       end if
    end do

  end function field_named

  !===================================================================!
  ! Returns the components of unknown f in a discretization's tuple:
  ! from its offset to the next field's, or to the tuple's end
  !===================================================================!

  pure integer function field_width(this, f) result(w)

    class(discrete_minimand), intent(in) :: this
    integer                 , intent(in) :: f

    integer :: g, next

    next = this % rule % num_components()
    do g = 1, this % manifold % num_unknowns
       if (this % rule % offset_of_field(g) > this % rule % offset_of_field(f)) &
            & next = min(next, this % rule % offset_of_field(g))
    end do
    w = next - this % rule % offset_of_field(f)

  end function field_width

  !===================================================================!
  ! Returns whether the equations are paired with their multiplier and
  ! the march sweeps back for the multipliers: not where the march is
  ! forward alone (design_iteration)
  !===================================================================!

  recursive logical function pairing_of_equations(this)

    class(discrete_minimand)  , intent(in) :: this

    if (allocated(this % parts)) then
       pairing_of_equations = this % parts(1) % equation_pairing()
       return
    end if
    pairing_of_equations = this % with_adjoint .and. .not. this % forward_alone

  end function pairing_of_equations

  !===================================================================!
  ! Sets the adjoint's data from the solution: the Lagrangian's
  ! differential at the nodes, and the multipliers of every equality,
  ! zero
  !===================================================================!

  recursive subroutine march_adjoint_begun(this, solutions, state)

    class(discrete_minimand)  , intent(in)    :: this
    type(discrete_field)      , intent(in)    :: solutions(:)
    class(march_state)        , intent(inout) :: state

    if (allocated(this % parts)) then
       call this % joined_adjoint_begun(solutions, state)
       return
    end if
    if (size(solutions) /= 1) then
       error stop 'operation_lagrangian: a discretization on one manifold reads one solution'
    end if
    select type (state)
    type is (chain_state)
       call this % lagrangian_differential(solutions(1), state % gradient, state % partial, state % objective_share, &
            & state % functional_share)
       call this % allocate_multipliers(state % partial, this % points % num_instants(), state % adjoint, &
            & state % incoming, state % reaction, state % gauge, state % design_multiplier)
       state % gauged = this % gauged_unknowns()
    end select

  end subroutine march_adjoint_begun

  !===================================================================!
  ! Returns the right side of one order of the adjoint of a block, the
  ! o-th derivative along the expansion d: the objective's differential
  ! of order o at the block's nodes, the multipliers passed in from the
  ! block ahead at the block's own instants, and, above order zero, the
  ! derivatives of the transposed products with the multipliers of the
  ! orders below
  !===================================================================!

  recursive subroutine march_adjoint_side(this, blk, o, d, state, rhs)

    class(discrete_minimand)  , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    class(march_state)        , intent(inout) :: state
    real(dp), allocatable     , intent(out)   :: rhs(:)

    if (allocated(this % parts)) then
       call this % joined_adjoint_side(blk, o, d, state, rhs)
       return
    end if
    select type (state)
    type is (chain_state)
       call this % adjoint_right_side_of(origin, blk, o, d, state % jets(:, 0:o, d), &
            & state % mu(:, 0:max(o - 1, 0), d), state % gradient, state % stage_node, state % incoming, rhs)
    end select

  end subroutine march_adjoint_side

  !===================================================================!
  ! Receives the multipliers of order o along d: stored for the orders
  ! above, those at the block's history rows passed to the blocks that
  ! determine those instants
  !
  !      x at the history rows   -->   incoming, at the instants
  !                                    first .. first + depth - 1
  !      x                       -->   mu(:, o, d), every d at order
  !                                    zero
  !===================================================================!

  recursive subroutine march_adjoint_received(this, blk, o, d, x, state)

    class(discrete_minimand)  , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    real(dp)                  , intent(in)    :: x(:)
    class(march_state)        , intent(inout) :: state

    integer :: k, c, base, stride, column

    if (allocated(this % parts)) then
       call this % joined_adjoint_received(o, d, x, state)
       return
    end if
    stride = blk % rows % stride()
    column = this % points % expansion % column(d, o)
    select type (state)
    type is (chain_state)
       do k = 1, blk % depth
          do c = 1, blk % num_cells
             base = blk % tuple_at(blk % instant_moment(k), c)
             state % incoming(:, c, blk % first + k - 1, column) = state % incoming(:, c, blk % first + k - 1, column) &
                  & + x(base + 1:base + stride)
          end do
       end do
       if (o == 0) then
          state % mu(:, 0, :) = spread(x, 2, size(state % mu, 3))
       else
          state % mu(:, o, d) = x
       end if
    end select

  end subroutine march_adjoint_received

  !===================================================================!
  ! Places the multipliers of the block's equations, of the gauges, of
  ! the face conditions and of the design conditions, of every order
  !===================================================================!

  recursive subroutine march_adjoint_placed(this, blk, state)

    class(discrete_minimand)  , intent(in)    :: this
    type(chain_block)         , intent(inout) :: blk
    class(march_state)        , intent(inout) :: state

    integer :: d, o, order, nd

    if (allocated(this % parts)) then
       call this % joined_adjoint_placed(state)
       return
    end if
    order = this % points % expansion % order
    nd    = max(1, this % points % expansion % num_expansions())
    select type (state)
    type is (chain_state)
       do d = 1, nd
          do o = merge(1, 0, d > 1), order
             if (o > 0 .and. .not. this % expansion_owned(d)) cycle
             call this % multipliers_of_order(blk, o, d, state % gauged, state % jets(:, 0:o, d), &
                  & state % mu(:, 0:o, d), state % adjoint, state % gauge, state % reaction, state % design_multiplier)
          end do
       end do
    end select

  end subroutine march_adjoint_placed

  !===================================================================!
  ! Returns the solution with every multiplier, the expansions shared
  ! among the images summed once first
  !===================================================================!

  recursive subroutine march_adjoint_solution(this, state, solutions)

    class(discrete_minimand)  , intent(in)    :: this
    class(march_state)        , intent(inout) :: state
    type(discrete_field)      , intent(inout) :: solutions(:)

    if (allocated(this % parts)) then
       call this % joined_adjoint_solution(state, solutions)
       return
    end if
    if (size(solutions) /= 1) then
       error stop 'operation_lagrangian: a discretization on one manifold completes one solution'
    end if
    select type (state)
    type is (chain_state)
       if (.not. this % pipelined()) call this % shared_expansions_summed(state % adjoint, state % reaction, &
            & state % gauge, state % design_multiplier)
       call this % multipliers_assembled(this % rule % num_components(), state % adjoint, state % reaction, &
            & state % gauge, state % design_multiplier, state % names, state % jet, state % value, state % slot)
       call this % solution_completed(state % value, state % names, state % jet, state % slot, solutions(1))
    end select

  end subroutine march_adjoint_solution

  !===================================================================!
  ! Returns the columns of a solution: one per unknown and, with the
  ! equations paired, one per multiplier of every equality of L_h
  ! returned by the reverse sweep (each equation's under the name its
  ! term declared, each paired condition's under its multiplier's name
  ! at the points of its part, the pin's), with a jet of nrow rows of
  ! the state and one row per multiplier, in every column of the
  ! expansion.
  !
  !      columns   1 .. nf    nf + 1 .. 2 nf   conditions'  laws'  pin
  !                unknowns   equations'       as stated
  !
  !      jet rows   1 .. nrow, the state | nrow + 1 .. nrow + nm, the
  !                                        multipliers
  !===================================================================!

  subroutine solution_columns(this, nrow, value, names, jet, slot, nm)

    class(discrete_minimand)      , intent(in)  :: this
    integer                       , intent(in)  :: nrow
    real(dp), allocatable         , intent(out) :: value(:,:), jet(:,:,:)
    character(len=32), allocatable, intent(out) :: names(:)
    integer , allocatable         , intent(out) :: slot(:)
    integer                       , intent(out) :: nm

    integer :: nf, npts, nc, j, f

    nf   = this % manifold % num_unknowns
    npts = this % points % num_points()
    nc   = 0
    if (this % with_adjoint) then
       do j = 1, size(this % condition)
          associate (term => this % condition(j))
            if (term % paired .and. (term % manifold % is_time_face() .or. term % manifold % is_time_factor() &
                 & .or. term % manifold % is_space_face() .or. term % manifold % is_design_factor())) &
                 & nc = nc + size(term % equation)
          end associate
       end do
    end if
    ! the multiplier columns: the equations', then the conditions', then
    ! the pin's
    nm = merge(nf + nc + this % num_represented(), 0, this % with_adjoint)
    if (this % with_adjoint .and. allocated(this % instant_multiplier)) nm = nm + 1
    allocate(value(npts, nf + nm), source=0.0_dp)
    allocate(names(size(value, 2)), jet(nrow + nm, npts, this % points % expansion % num_columns()))
    allocate(slot(size(value, 2)), source=0)
    jet = 0.0_dp
    names(1:nf) = this % manifold % unknown_name(1:nf)
    do f = 1, nf
       slot(f) = this % rule % offset_of_field(f) + 1
    end do

  end subroutine solution_columns

  !===================================================================!
  ! Places the multipliers of a march after the unknowns of its
  ! solution, a column each, under the name its term declared. The
  ! reverse sweep forms the multiplier of each discrete row. Each is
  ! returned here over the measure of its law's manifold at the row
  ! (row_measure), so that the column is the field of the pairing.
  !
  !      the multiplier of               at                 over
  !      an equation                     every point        the measure of
  !                                                         the instant and
  !                                                         of the cell
  !      a condition on the time         every cell of      the measure of
  !        factor or on a face of        the instant        the instant
  !        the region
  !      a condition on a face of time   the cells of the   the measure of
  !                                      face's instant     the cell
  !      a pin of the design             every point        one
  !      a representation law            every point        its represented
  !                                                         measure
  !      the pin of the instants         every cell of      one
  !                                      each instant
  !===================================================================!

  subroutine multipliers_assembled(this, nrow, adjoint, reaction, gauge, design_multiplier, names, jet, value, slot)

    class(discrete_minimand)  , intent(in)    :: this
    integer                   , intent(in)    :: nrow
    real(dp)                  , intent(in)    :: adjoint(:,:,:,0:), reaction(:,:,0:), gauge(:,:,0:)
    real(dp)                  , intent(in)    :: design_multiplier(:,0:)
    character(len=32)         , intent(inout) :: names(:)
    real(dp)                  , intent(inout) :: jet(:,:,:), value(:,:)
    integer                   , intent(inout) :: slot(:)

    real(dp), allocatable :: at(:,:,:), whole(:,:,:), in_time(:,:,:), on_face(:,:,:), unit(:,:,:)
    integer , allocatable :: pin(:)
    integer               :: nf, ninst, ncells, nm, e, g, j, f, k, c, p, col, law(3)

    nf     = this % manifold % num_unknowns
    ninst  = this % points % num_instants()
    ncells = this % points % num_cells()
    nm     = size(value, 2) - nf
    allocate(at(ninst, ncells, 0:ubound(adjoint, 4)))
    ! the measures of the laws' manifolds at each row
    whole   = this % row_measure(.true., .true.)
    in_time = this % row_measure(.true., .false.)
    on_face = this % row_measure(.false., .true.)
    unit    = this % row_measure(.false., .false.)
    col = 0
    ! the equations', on the whole manifold, each under the multiplier
    ! of its own term
    do f = 1, nf
       do k = 1, ninst
          at(k, :, :) = adjoint(f, :, k, :)
       end do
       call placed(this % adjoint_names(f), whole)
    end do
    ! the conditions', each equation its column where it is paired;
    ! g counts the equations on the time factor and the faces of the
    ! region, e those on the faces of time, p the pins, the p-th of the
    ! coordinate pin(p)
    pin = this % pinned_coordinates()
    g = 0
    e = 0
    p = 0
    do j = 1, size(this % condition)
       associate (term => this % condition(j))
         do f = 1, size(term % equation)
            if (term % manifold % is_design_factor()) then
               if (.not. term % constrains_design()) p = p + 1
               if (.not. term % paired) cycle
               at = 0.0_dp
               if (.not. term % constrains_design()) then
                  do k = 1, ninst
                     do c = 1, ncells
                        at(k, c, :) = design_multiplier(pin(p), :)
                     end do
                  end do
               end if
               call placed(term % multiplier % name, unit)
            else if (term % manifold % is_time_factor() .or. term % manifold % is_space_face()) then
               g = g + 1
               if (.not. term % paired) cycle
               do c = 1, ncells
                  at(:, c, :) = gauge(:, g, :)
               end do
               call placed(term % multiplier % name, in_time)
            else if (term % manifold % is_time_face()) then
               e = e + 1
               if (.not. term % paired) cycle
               at = 0.0_dp
               at(this % face_instant(term % manifold % face_value), :, :) = reaction(:, e, :)
               call placed(term % multiplier % name, on_face)
            end if
         end do
       end associate
    end do
    ! the representation laws', on the whole manifold: equation e is
    ! entry nf + e of the adjoint (represented_measure)
    e = 0
    do j = 1, size(this % representation)
       do f = 1, size(this % representation(j) % equation)
          e = e + 1
          do k = 1, ninst
             at(k, :, :) = adjoint(nf + e, :, k, :)
          end do
          law = represented_component(this % representation(j) % equation(f) % graph(1))
          call placed(this % representation(j) % multiplier % name, this % represented_measure(law))
       end do
    end do
    ! the pin's, on the instants
    if (allocated(this % instant_multiplier)) then
       do k = 1, ninst
          do c = 1, ncells
             at(k, c, :) = design_multiplier(size(design_multiplier, 1) - ninst + k, :)
          end do
       end do
       call placed(this % instant_multiplier, unit)
    end if
    do col = 1, nm
       slot(nf + col)     = nrow + col
       value(:, nf + col) = jet(nrow + col, :, 1)
    end do

  contains

    !-----------------------------------------------------------------!
    ! Places at(k, c) over its measure m(k, c) at the point (k, c), as
    ! the next column, under the name of its multiplier: along each
    ! expansion, the derivatives of the quotient by Leibniz's rule,
    !
    !      lambda^(o) = (mu^(o) - C(o, 1) m^(1) lambda^(o-1) - ...
    !                           - C(o, o) m^(o) lambda) / m
    !-----------------------------------------------------------------!

    subroutine placed(name, m)

      character(len=*), intent(in) :: name
      real(dp)        , intent(in) :: m(:,:,0:)

      real(dp) :: q(0:size(m, 3) - 1)
      integer  :: instant, cell, d, o, i

      col = col + 1
      names(nf + col) = name
      associate (expanded => this % points % expansion)
        do instant = 1, ninst
           do cell = 1, ncells
              q(0) = at(instant, cell, 0) / m(instant, cell, 0)
              do d = 1, expanded % num_expansions()
                 do o = 1, expanded % order
                    q(expanded % column(d, o)) = at(instant, cell, expanded % column(d, o))
                    do i = 1, o
                       q(expanded % column(d, o)) = q(expanded % column(d, o)) - binomial(o, i) &
                            & * m(instant, cell, expanded % column(d, i)) * q(expanded % column(d, o - i))
                    end do
                    q(expanded % column(d, o)) = q(expanded % column(d, o)) / m(instant, cell, 0)
                 end do
              end do
              jet(nrow + col, this % points % point_of(instant, cell), :) = q
           end do
        end do
      end associate

    end subroutine placed

    !-----------------------------------------------------------------!
    ! Returns the binomial coefficient C(o, i)
    !-----------------------------------------------------------------!

    pure real(dp) function binomial(o, i)

      integer, intent(in) :: o, i

      integer :: l

      binomial = 1.0_dp
      do l = 1, i
         binomial = binomial * real(o - i + l, dp) / real(l, dp)
      end do

    end function binomial

  end subroutine multipliers_assembled

  !===================================================================!
  ! Returns the solution with its multipliers, the quadrature nodes of
  ! the solution of the state retained
  !===================================================================!

  subroutine solution_completed(this, value, names, jet, slot, solution)

    class(discrete_minimand)  , intent(in)    :: this
    real(dp)                  , intent(in)    :: value(:,:), jet(:,:,:)
    character(len=32)         , intent(in)    :: names(:)
    integer                   , intent(in)    :: slot(:)
    type(discrete_field)      , intent(inout) :: solution

    type(discrete_field) :: with_nodes

    with_nodes = solution
    solution = discrete_field(this % points, value, names)
    solution % jet  = jet
    solution % slot = slot
    solution % rule = this % rule
    solution % node_jet      = with_nodes % node_jet
    if (allocated(with_nodes % node_rule)) solution % node_rule = with_nodes % node_rule
    solution % node_weight   = with_nodes % node_weight
    if (allocated(with_nodes % node_weight_derivative)) then
       solution % node_weight_derivative = with_nodes % node_weight_derivative
    end if
    if (allocated(with_nodes % node_instant)) then
       solution % node_instant        = with_nodes % node_instant
       solution % node_instant_weight = with_nodes % node_instant_weight
       solution % pinned_instants     = with_nodes % pinned_instants
    end if
    if (allocated(with_nodes % node_time_instant)) then
       solution % node_time_instant = with_nodes % node_time_instant
       solution % node_time_share   = with_nodes % node_time_share
    end if
    if (allocated(with_nodes % node_time_rate)) solution % node_time_rate = with_nodes % node_time_rate
    if (allocated(with_nodes % node_weight_rate)) then
       solution % node_weight_rate   = with_nodes % node_weight_rate
       solution % node_position_rate = with_nodes % node_position_rate
    end if
    solution % node_position    = with_nodes % node_position
    solution % node_face_weight = with_nodes % node_face_weight
    solution % node_image       = with_nodes % node_image
    solution % nodes_divided    = with_nodes % nodes_divided
    solution % over_images      = with_nodes % over_images

  end subroutine solution_completed

  !===================================================================!
  ! Performs both sweeps by a schedule, the state in a window of
  ! instants. The window of the blocks b1..b2 runs from reach instants
  ! before the first own instant of b1, reach the deepest history of
  ! the chain, to the last instant of b2; a snapshot of the boundary m
  ! is the state at the reach instants before the first own instant of
  ! the block m.
  !
  !      from(b1) - reach ... from(b1) - 1 | from(b1) ... last of b2
  !      the history, from the state       | from the estimate
  !
  ! The forward sweep solves block after block, stores the unknowns at
  ! every point, sums the objective over each block's quadrature nodes
  ! and stores the snapshots the schedule places. The reverse sweep
  ! performs the schedule's actions: a snapshot restored, blocks solved
  ! again from it, a snapshot stored, and the blocks b1..b2 reversed:
  ! solved again with their stages, the objective's differential
  ! formed at their nodes, their multipliers formed from the last block
  ! to the first. The multipliers passed to earlier instants are stored
  ! over the same window. A multistep rule of a block weighs history
  ! instants, whose differential is passed back with the multipliers to
  ! the blocks that own them.
  !
  ! With this % overlapped, image 2 performs the solves and image 1 the
  ! reversals: image 2 writes the window of each reversal into the
  ! coarray half of its parity and meets image 1, which reads it, so
  ! that image 2 is one reversal ahead.
  !
  !      image 2   solve 1 -> half 2   solve 2 -> half 1   solve 3
  !      image 1                       reverse 1           reverse 2
  !===================================================================!

  subroutine scheduled_sweeps(this, estimate, rows_along, segment, shots, field_value, objective_value, &
       & adjoint, reaction, gauge, design_multiplier, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discrete_minimand)  , intent(in)           :: this
    type(discrete_field)      , intent(in)           :: estimate
    type(stencil)             , intent(in)           :: rows_along(:,:)
    integer                   , intent(in)           :: segment, shots
    real(dp), allocatable     , intent(out)          :: field_value(:,:,:,:), objective_value(:)
    real(dp), allocatable     , intent(out)          :: adjoint(:,:,:,:), reaction(:,:,:), gauge(:,:,:)
    real(dp), allocatable     , intent(out)          :: design_multiplier(:,:)

    real(dp), allocatable :: state(:,:,:,:), stages(:,:,:,:,:)
    real(dp), allocatable :: incoming(:,:,:,:), moved(:,:,:,:)
    real(dp), allocatable :: shot(:,:,:,:,:)
    real(dp), allocatable :: state_co(:,:,:,:,:)[:], stages_co(:,:,:,:,:,:)[:]
    real(dp), allocatable :: partial(:,:), part_value(:), part_partial(:,:), gradient(:,:,:)
    integer , allocatable :: taken(:), action(:,:), stage_node(:,:,:)
    type(discrete_field)  :: part
    type(lower_bounds)    :: lb
    integer               :: stride, nf, ncells, ninst, order, ncol, ni, nb, top, reach, b, first, last, depth, nslots, again
    integer               :: ia, k, c, f, b1, b2, wlo, whi, lo, width, half, reversals
    integer(8)            :: optimum, tick, tock, rate
    logical               :: solves, reverses
    real(dp), allocatable :: sums(:)

    if (allocated(estimate % node_value)) error stop 'operation_lagrangian: a march over checkpoints or &
         &snapshots begins from the estimate''s values at the points alone, not from values at its nodes'

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    order  = this % points % expansion % order
    ncol   = this % points % expansion % num_columns()
    ni     = size(this % points % expansion % values())
    nb     = this % schemes % num_blocks()
    solves   = .not. this % overlapped .or. this_image() == 2
    reverses = .not. this % overlapped .or. this_image() == 1

    top   = 1
    reach = 0
    do b = 1, nb
       top = max(top, this % schemes % scheme(b) % num_stages())
       call this % block_extent(b, first, last, depth)
       reach = max(reach, depth)
    end do

    ! the field of the nodes of a window: the manifold and the rule
    allocate(part % on, source=this % points)
    part % rule = this % rule

    call reversal_schedule(nb, segment, shots, taken, action, again, optimum)
    nslots = max(maxval(taken), 0)
    do ia = 1, size(action, 2)
       if (action(1, ia) == ACTION_STORE) nslots = max(nslots, action(4, ia))
    end do
    if (verbosity >= 1) then
       print '(a,i0,a,i0,a,i0,a,i0)', 'schedule: blocks ', nb, '  snapshots ', nslots, '  block solves forward ', nb, &
            & '  again ', again
       if (shots > 0) print '(a,i0)', 'schedule: the binomial count of block solves, the forward sweep among them, ', optimum
    end if
    allocate(shot(stride, ncells, reach, 0:ncol - 1, nslots), source=0.0_dp)

    ! the forward sweep
    call system_clock(tick, rate)
    allocate(field_value(nf, ncells, ninst, 0:ncol - 1), source=0.0_dp)
    allocate(objective_value(ncol), partial(ni, 0:ncol - 1), source=0.0_dp)
    allocate(state(stride, ncells, 1:0, 0:ncol - 1))
    do b = 1, nb
       if (taken(b) > 0) call stored(b, taken(b))
       call window_moved(b, b)
       call blocks_solved(b, b)
       call this % block_extent(b, first, last, depth)
       do k = first + depth, last
          do c = 1, ncells
             do f = 1, nf
                field_value(f, c, k, :) = state(this % rule % offset_of_field(f) + 1, c, k, :)
             end do
          end do
       end do
       if (allocated(this % objective)) then
          call this % quadrature_nodes(lb, state, stages, part, stage_node, [b, b])
          call this % objective % functional(part, part_value, gradient, part_partial)
          objective_value = objective_value + part_value
          partial         = partial + part_partial
       end if
       deallocate(stages)
    end do
    call system_clock(tock)
    if (verbosity >= 1) print '(a,f10.3,a,i0,a)', 'the forward sweep with its expansions took ', &
         & real(tock - tick, dp) / real(rate, dp), ' s; resident memory ', resident_kilobytes() / 1024, ' MB'
    if (.not. this % with_adjoint) return

    ! the reverse sweep
    tick = tock
    call this % allocate_multipliers(partial, 0, adjoint, incoming, reaction, gauge, design_multiplier)

    if (this % overlapped) then
       ! the widest window among the reversals, and the two halves
       width = 0
       do ia = 1, size(action, 2)
          if (action(1, ia) /= ACTION_REVERSE) cycle
          call this % block_extent(action(3, ia), first, last, depth)
          width = max(width, last - max(1, this % schemes % from(action(2, ia)) - reach) + 1)
       end do
       allocate(state_co(stride, ncells, width, 0:ncol - 1, 2)[*], stages_co(stride, ncells, top, width, 0:ncol - 1, 2)[*])
       state_co  = 0.0_dp
       stages_co = 0.0_dp
    end if

    reversals = 0
    do ia = 1, size(action, 2)
       select case (action(1, ia))
       case (ACTION_RESTORE)
          if (solves) call restored(action(2, ia), action(4, ia))
       case (ACTION_ADVANCE)
          if (solves) then
             do b = action(2, ia), action(3, ia) - 1
                call window_moved(b, b)
                call blocks_solved(b, b)
                deallocate(stages)
             end do
          end if
       case (ACTION_STORE)
          if (solves) call stored(action(2, ia), action(4, ia))
       case (ACTION_REVERSE)
          b1 = action(2, ia)
          b2 = action(3, ia)
          reversals = reversals + 1
          half = mod(reversals, 2) + 1
          if (solves) then
             call window_moved(b1, b2)
             call blocks_solved(b1, b2)
          end if
          if (this % overlapped) then
             call this % block_extent(b2, first, last, depth)
             whi = last
             wlo = max(1, this % schemes % from(b1) - reach)
             call this % block_extent(b1, first, last, depth)
             lo  = first + 1
             if (this_image() == 2) then
                state_co(:, :, 1:whi - wlo + 1, :, half) = state(:, :, wlo:whi, :)
                if (whi >= lo) stages_co(:, :, :, 1:whi - lo + 1, :, half) = stages(:, :, :, lo:whi, :)
                sync images(1)
                deallocate(stages)
                cycle
             end if
             sync images(2)
             if (allocated(state)) deallocate(state)
             allocate(state(stride, ncells, wlo:whi, 0:ncol - 1), source=0.0_dp)
             allocate(stages(stride, ncells, top, lo:whi, 0:ncol - 1), source=0.0_dp)
             ! sections on the left: an allocatable array assigned whole
             ! from another image may be allocated again
             state(:, :, wlo:whi, :) = state_co(:, :, 1:whi - wlo + 1, :, half)[2]
             if (whi >= lo) stages(:, :, :, lo:whi, :) = stages_co(:, :, :, 1:whi - lo + 1, :, half)[2]
             lb = lower_bounds(instant=wlo, stage=lo, node=this % points % point_of(wlo, 1))
          end if
          if (verbosity >= 1) print '(a,i0,a,i0,a,i0,a)', 'reversal of the blocks ', b1, '..', b2, &
               & '  resident memory ', resident_kilobytes() / 1024, ' MB'
          call reversed(b1, b2)
          deallocate(stages)
       end select
    end do
    if (this % overlapped) then
       ! the multipliers, formed by image 1, given to image 2: the mean
       ! onto a member every image names, of proportion one on image 1
       ! and zero on every other
       sync all
       sums = [adjoint]
       call this % over_images % co_average([adjoint], into=sums, proportions=[merge(1.0_dp, 0.0_dp, this_image() == 1)])
       adjoint = reshape(sums, shape(adjoint))
       sums = [reaction]
       call this % over_images % co_average([reaction], into=sums, proportions=[merge(1.0_dp, 0.0_dp, this_image() == 1)])
       reaction = reshape(sums, shape(reaction))
       sums = [gauge]
       call this % over_images % co_average([gauge], into=sums, proportions=[merge(1.0_dp, 0.0_dp, this_image() == 1)])
       gauge = reshape(sums, shape(gauge))
       sums = [design_multiplier]
       call this % over_images % co_average([design_multiplier], into=sums, proportions=[merge(1.0_dp, 0.0_dp, this_image() == 1)])
       design_multiplier = reshape(sums, shape(design_multiplier))
    end if
    call this % shared_expansions_summed(adjoint, reaction, gauge, design_multiplier)
    call system_clock(tock)
    if (verbosity >= 1) print '(a,f10.3,a,i0,a)', 'the reverse sweep with its expansions took ', &
         & real(tock - tick, dp) / real(rate, dp), ' s; resident memory ', resident_kilobytes() / 1024, ' MB'

  contains

    !-----------------------------------------------------------------!
    ! Moves the window to the blocks b1..b2: the history before b1
    ! from the state, the own instants from the estimate, their columns
    ! above zero
    !-----------------------------------------------------------------!

    subroutine window_moved(b1, b2)

      integer, intent(in) :: b1, b2

      real(dp), allocatable :: window(:,:,:,:)
      integer               :: own, first, last, depth, k, c, f

      own = this % schemes % from(b1)
      call this % block_extent(b2, first, last, depth)
      wlo = max(1, own - reach)
      whi = last
      allocate(window(stride, ncells, wlo:whi, 0:ncol - 1), source=0.0_dp)
      if (own > wlo) then
         if (lbound(state, 3) > wlo .or. ubound(state, 3) < own - 1) then
            error stop 'operation_lagrangian: the state before a block of the schedule is not in the window'
         end if
         window(:, :, wlo:own - 1, :) = state(:, :, wlo:own - 1, :)
      end if
      do k = own, whi
         do c = 1, ncells
            do f = 1, estimate % num_components()
               window(this % rule % offset_of_field(f) + 1, c, k, 0) = estimate % value(this % points % point_of(k, c), f)
            end do
         end do
      end do
      if (this % continued .and. whi - own >= 2) call this % estimated_rates(window(:, :, own:whi, 0), own)
      call move_alloc(window, state)

    end subroutine window_moved

    !-----------------------------------------------------------------!
    ! Solves the blocks b1..b2 in the window, their stages retained;
    ! the columns of expansions the images share summed once
    !-----------------------------------------------------------------!

    subroutine blocks_solved(b1, b2)

      integer, intent(in) :: b1, b2

      integer               :: b, first, last, depth, from

      call this % block_extent(b1, first, last, depth)
      lo = first + 1
      lb = lower_bounds(instant=wlo, stage=lo, node=this % points % point_of(wlo, 1))
      allocate(stages(stride, ncells, top, lo:whi, 0:ncol - 1), source=0.0_dp)
      do b = b1, b2
         call this % block_extent(b, first, last, depth)
         call this % solve_block(this % schemes % scheme(b), first, last, depth, rows_along, lb, state, stages, by=by)
      end do
      ! the columns are summed only where each expansion ran on one image:
      ! not with the instants divided, where every image formed them all
      if (order > 0 .and. this % shares_expansions()) then
         from = this % schemes % from(b1)
         call columns_above_summed(state(:, :, from:whi, :), size(state(:, :, from:whi, :)), ncol, over=this % over_images)
         call columns_above_summed(stages, size(stages), ncol, over=this % over_images)
      end if

    end subroutine blocks_solved

    !-----------------------------------------------------------------!
    ! Stores the snapshot of the boundary m at the place: the state at
    ! the reach instants before the first own instant of the block m
    !-----------------------------------------------------------------!

    subroutine stored(m, place)

      integer, intent(in) :: m, place

      integer :: own, from

      own  = this % schemes % from(m)
      from = max(1, own - reach)
      if (own == from) return
      shot(:, :, 1:own - from, :, place) = state(:, :, from:own - 1, :)

    end subroutine stored

    !-----------------------------------------------------------------!
    ! Restores the snapshot of the boundary m from the place: the state
    ! a window of those instants alone
    !-----------------------------------------------------------------!

    subroutine restored(m, place)

      integer, intent(in) :: m, place

      integer :: own, from

      own  = this % schemes % from(m)
      from = max(1, own - reach)
      if (allocated(state)) deallocate(state)
      allocate(state(stride, ncells, from:own - 1, 0:ncol - 1))
      if (own == from) return
      state = shot(:, :, 1:own - from, :, place)

    end subroutine restored

    !-----------------------------------------------------------------!
    ! Forms the multipliers of the blocks b1..b2, solved in the window
    ! with their stages: the objective's differential at their nodes,
    ! its part at the history instants passed back with the multipliers
    !-----------------------------------------------------------------!

    subroutine reversed(b1, b2)

      integer, intent(in) :: b1, b2

      integer :: b, first, last, depth, own, k, c, low, high, node

      own = this % schemes % from(b1)
      call this % quadrature_nodes(lb, state, stages, part, stage_node, [b1, b2])
      if (allocated(this % objective)) then
         call this % objective % functional(part, part_value, gradient, part_partial)
      else
         if (allocated(gradient)) deallocate(gradient)
         allocate(gradient(stride, size(part % node_weight), 0:ncol - 1), source=0.0_dp)
      end if
      ! the multipliers passed in, over the window
      allocate(moved(stride, ncells, lb % instant:ubound(state, 3), 0:ncol - 1), source=0.0_dp)
      low  = max(lbound(moved, 3), lbound(incoming, 3))
      high = min(ubound(moved, 3), ubound(incoming, 3))
      if (high >= low) moved(:, :, low:high, :) = incoming(:, :, low:high, :)
      call move_alloc(moved, incoming)
      do k = lb % instant, own - 1
         do c = 1, ncells
            node = this % points % point_of(k, c) - lb % node + 1
            incoming(:, c, k, :) = incoming(:, c, k, :) - gradient(:, node, :)
         end do
      end do
      do b = b2, b1, -1
         call this % block_extent(b, first, last, depth)
         call this % adjoint_block(this % schemes % scheme(b), first, last, depth, rows_along, lb, state, stages, &
              & gradient, stage_node, adjoint, incoming, reaction, gauge, design_multiplier, by=by)
      end do

    end subroutine reversed

  end subroutine scheduled_sweeps

  !===================================================================!
  ! Returns the differential of the Lagrangian's functionals on a
  ! solution: the objective's, zero without one, and each functional of
  ! the state an inequality states times its multiplier; the gradient
  ! in the jet at every node and the partial in each design coordinate,
  ! in every column of the expansion
  !
  !      dL = dJ + w_1 dc_1 + w_2 dc_2 + ...,   w_m the multiplier of
  !                                             the m-th inequality,
  !                                             zero on the design
  !                                             alone
  !
  ! Where a functional is a piece of a union over the parts of a join
  ! (united), of integrals or of smooth maxima, its differential is the piece's times its
  ! share, objective_share, or functional_share(:, m) of the m-th
  ! inequality, in every column (shared).
  !===================================================================!

  subroutine lagrangian_differential(this, solution, gradient, partial, objective_share, functional_share)

    class(discrete_minimand)  , intent(in)           :: this
    type(discrete_field)      , intent(in)           :: solution
    real(dp), allocatable     , intent(out)          :: gradient(:,:,:), partial(:,:)
    real(dp)                  , intent(in), optional :: objective_share(0:), functional_share(0:,:)

    real(dp), allocatable :: g(:,:,:), p(:,:)
    integer               :: ncol, ni, j, i, m

    ncol = this % points % expansion % num_columns()
    ni   = size(this % points % expansion % values())
    ! the instants' pins: one row more for each instant
    if (allocated(this % instant_multiplier)) ni = ni + this % points % num_instants()
    if (allocated(this % objective)) then
       call this % objective % differential(solution, gradient, partial)
       if (present(objective_share)) call shared(objective_share, gradient, partial)
    else
       allocate(gradient(size(solution % node_jet, 1), size(solution % node_weight), 0:ncol - 1), &
            & partial(ni, 0:ncol - 1), source=0.0_dp)
    end if
    if (.not. allocated(this % functional_weight)) return
    m = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % constrains_design()) cycle
       do i = 1, size(this % condition(j) % equation)
          m = m + 1
          if (this % functional_weight(m) == 0.0_dp) cycle
          call this % condition(j) % equation(i) % differential(solution, g, p)
          if (present(functional_share)) call shared(functional_share(:, m), g, p)
          gradient = gradient + this % functional_weight(m) * g
          partial  = partial  + this % functional_weight(m) * p
       end do
    end do

  contains

    ! the differential of a piece times its share, along each
    ! expansion to the first order: (pi dJ)' = pi (dJ)' + pi' dJ
    pure subroutine shared(share, gradient, partial)
      real(dp), intent(in)    :: share(0:)
      real(dp), intent(inout) :: gradient(:,:,0:), partial(:,0:)
      integer :: c
      do c = 1, ubound(gradient, 3)
         gradient(:, :, c) = share(0) * gradient(:, :, c) + share(c) * gradient(:, :, 0)
         partial(:, c)     = share(0) * partial(:, c) + share(c) * partial(:, 0)
      end do
      gradient(:, :, 0) = share(0) * gradient(:, :, 0)
      partial(:, 0)     = share(0) * partial(:, 0)
    end subroutine shared

  end subroutine lagrangian_differential

  !===================================================================!
  ! Returns the difference rows along each space axis and order, once:
  ! rows_along(c, o) the stencil of the derivative of order o along
  ! axis c, and past the axes rows_along(dimension + j, 1) that of the
  ! j-th multi-index along several axes (cross_indices); empty without
  ! differences
  !===================================================================!

  function space_rows(this) result(rows_along)

    class(discrete_minimand)  , intent(in) :: this
    type(stencil), allocatable             :: rows_along(:,:)

    integer, allocatable :: set(:,:), index(:)
    integer              :: top, c, o, j

    if (.not. this % with_differences) then
       allocate(rows_along(0, 0))
       return
    end if
    top = 0
    do c = 2, this % rule % num_coordinates()
       top = max(top, this % rule % degree_along(c))
    end do
    set = this % rule % cross_indices()
    allocate(rows_along(this % points % dimension + size(set, 2), top))
    do c = 1, this % points % dimension
       do o = 1, top
          if (c + 1 > this % rule % num_coordinates()) cycle
          if (o > this % rule % degree_along(c + 1)) cycle
          rows_along(c, o) = this % differences % derivative_rows(this % points % cells, c, o)
       end do
    end do
    do j = 1, size(set, 2)
       allocate(index(this % points % dimension), source=0)
       index(1:size(set, 1)) = set(:, j)
       rows_along(this % points % dimension + j, 1) = this % differences % index_rows(this % points % cells, index)
       deallocate(index)
    end do

  end function space_rows

  !===================================================================!
  ! Returns the multipliers of the reverse sweep, zero, in the columns
  ! of the partial given, with the incoming multipliers over ninst
  ! instants
  !
  !      adjoint(f, c, k, :)       equation f, then the representation
  !                                laws', at cell c and instant k
  !      incoming(:, c, k, :)      those passed in, over ninst instants
  !      reaction(c, e, :)         face condition equation e at cell c
  !      gauge(k, g, :)            time-factor or space-face equation g
  !      design_multiplier(i, :)   -partial(i, :), the rows' sums added
  !                                by the blocks
  !
  ! The multipliers of the design conditions nu_i - nu_i0 = 0 and their
  ! derivatives are the stationarity of L in nu_i:
  !
  !      kappa_i = -(dJ/dnu_i at fixed state + mu_1 dR_1/dnu_i
  !                  + mu_2 dR_2/dnu_i + ...) = -dJ/dnu_i,
  !
  ! the total derivative by the adjoint, each row's multiplier times
  ! the row's partial in nu_i; the partial in nu_i here, the rows' sums
  ! by the blocks. An expansion another image owns: its columns are
  ! left zero here, and summed over the images at the end.
  !===================================================================!

  subroutine allocate_multipliers(this, partial, ninst, adjoint, incoming, reaction, gauge, design_multiplier)

    class(discrete_minimand)  , intent(in)  :: this
    real(dp)                  , intent(in)  :: partial(:,0:)
    integer                   , intent(in)  :: ninst
    real(dp), allocatable     , intent(out) :: adjoint(:,:,:,:), incoming(:,:,:,:), reaction(:,:,:)
    real(dp), allocatable     , intent(out) :: gauge(:,:,:), design_multiplier(:,:)

    integer :: nf, ncells, top, nc, ng, j, d

    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    top    = ubound(partial, 2)
    nc = 0
    ng = 0
    do j = 1, size(this % condition)
       if (this % condition(j) % manifold % is_time_face())        nc = nc + size(this % condition(j) % equation)
       ! the multipliers that are functions of time alone: of the
       ! conditions on the time factor and on the faces of the region
       if (this % condition(j) % manifold % is_time_factor() .or. this % condition(j) % manifold % is_space_face()) &
            & ng = ng + size(this % condition(j) % equation)
    end do
    allocate(adjoint(nf + this % num_represented(), ncells, this % points % num_instants(), 0:top), source=0.0_dp)
    allocate(incoming(this % rule % num_components(), ncells, ninst, 0:top), source=0.0_dp)
    allocate(reaction(ncells, nc, 0:top), gauge(this % points % num_instants(), ng, 0:top), source=0.0_dp)
    allocate(design_multiplier(size(partial, 1), 0:top), source=0.0_dp)
    design_multiplier = -partial
    associate (expanded => this % points % expansion)
      do d = 1, expanded % num_expansions()
         if (.not. this % expansion_owned(d)) then
            design_multiplier(:, expanded % column(d, 1):expanded % column(d, expanded % order)) = 0.0_dp
         end if
      end do
    end associate

  end subroutine allocate_multipliers

  !===================================================================!
  ! Sums the columns of the expansions the images shared, once: column
  ! zero is complete on every image and is left alone
  !===================================================================!

  subroutine shared_expansions_summed(this, adjoint, reaction, gauge, design_multiplier)

    class(discrete_minimand)  , intent(in)    :: this
    real(dp)                  , intent(inout) :: adjoint(:,:,:,0:), reaction(:,:,0:), gauge(:,:,0:)
    real(dp)                  , intent(inout) :: design_multiplier(:,0:)

    if (ubound(adjoint, 4) < 1 .or. .not. this % shares_expansions()) return
    call columns_above_summed(adjoint, size(adjoint), size(adjoint, 4), over=this % over_images)
    call columns_above_summed(reaction, size(reaction), size(reaction, 3), over=this % over_images)
    call columns_above_summed(gauge, size(gauge), size(gauge, 3), over=this % over_images)
    call columns_above_summed(design_multiplier, size(design_multiplier), size(design_multiplier, 2), &
         & over=this % over_images)

  end subroutine shared_expansions_summed

  !===================================================================!
  ! Sums over the images the columns above zero of n values, the last
  ! dimension the column: each expansion's copies, proportion one on
  ! its own image and zero on the others (expansion_owned), assembled
  ! onto the whole every image has, along the identity over the images
  ! of the discretization (over). The caller decides whether to sum.
  !===================================================================!

  subroutine columns_above_summed(values, n, columns, over)

    integer         , intent(in)    :: n, columns
    real(dp)        , intent(inout) :: values(n / columns, 0:columns - 1)
    class(one_to_one), intent(in)   :: over

    real(dp), allocatable :: above(:)

    ! the columns above zero, summed over the images in place
    above = [values(:, 1:)]
    call over % co_sum([values(:, 1:)], into=above, proportions=[1.0_dp])
    values(:, 1:) = reshape(above, [n / columns, columns - 1])

  end subroutine columns_above_summed

  !===================================================================!
  ! Returns the position of every point of a block, moment outer and
  ! cell inner: the time of the moment, then the cell's centre
  !
  !      the moment of instant k         the instant's own position
  !      the moment of stage i of the    t_(k-1) + c_i h_k, at the
  !        step into instant k           cell's centre
  !
  ! The last stage of a family that ends on it is the instant k, at
  ! the instant's own position.
  !===================================================================!

  function block_positions(this, scheme, first, n, instant_moment, stage_moment, graph, time_instant, time_share) &
       & result(positions)

    class(discrete_minimand)  , intent(in) :: this
    type(family)              , intent(in) :: scheme
    integer                   , intent(in) :: first, n, instant_moment(:), stage_moment(:,:)
    type(product_graph)       , intent(in) :: graph
    ! the time of each point as its instants' shares, where present
    integer , allocatable, intent(out), optional :: time_instant(:,:)
    real(dp), allocatable, intent(out), optional :: time_share(:,:)
    real(dp), allocatable                  :: positions(:,:)

    integer  :: ncells, k, i, c, m, p
    real(dp) :: a

    ncells = this % points % num_cells()
    allocate(positions(this % points % num_coordinates(), maxval(instant_moment) * ncells))
    if (present(time_instant)) allocate(time_instant(2, size(positions, 2)), source=0)
    if (present(time_share)) allocate(time_share(2, size(positions, 2)), source=0.0_dp)
    do k = 1, n
       do c = 1, ncells
          p = graph % vertex_of(instant_moment(k), c)
          positions(:, p) = this % points % position(this % points % point_of(first + k - 1, c))
          if (present(time_instant)) time_instant(:, p) = [first + k - 1, 0]
          if (present(time_share)) time_share(:, p) = [1.0_dp, 0.0_dp]
       end do
       if (k == 1) cycle
       do i = 1, size(stage_moment, 2)
          m = stage_moment(k - 1, i)
          if (m == 0 .or. m == instant_moment(k)) cycle
          a = scheme % stage_abscissa(i)
          do c = 1, ncells
             p = graph % vertex_of(m, c)
             positions(:, p) = this % points % position(this % points % point_of(first + k - 2, c))
             positions(1, p) = this % points % instant(first + k - 2) + a * this % points % step(first + k - 1)
             if (present(time_instant)) time_instant(:, p) = [first + k - 2, first + k - 1]
             if (present(time_share)) time_share(:, p) = [1.0_dp - a, a]
          end do
       end do
    end do

  end function block_positions

  !===================================================================!
  ! Returns one block's rows: the block of the instants first..last,
  ! the first depth of them solved by the blocks before, with the
  ! stages between consecutive instants when the family marches by
  ! stages. Its rows are stated with at((m - 1) ncells + c) the offset
  ! of the tuple of moment m and cell c and primary(f) the row of
  ! equation f within a tuple, and its q is the estimate: each
  ! instant's tuple and, at a stage of the step into instant k + 1, the
  ! stage stored at stages(:, c, i, k + 1) when the block was solved
  ! before, the tuple of instant k otherwise.
  !
  !      moments    instant 1 | stages of the step into 2 | instant 2 |
  !      at         (m - 1) stride ncells + (c - 1) stride
  !
  ! The rows, in the order they are stated:
  !
  !      along time and space   the family's relations and the
  !                             differences, as triples
  !      fixed                  the history, and the values a face
  !                             condition states at the first or the
  !                             last instant
  !      prescribed             the gauge rows and the face rows
  !      tying                  the rows eliminated before a direct
  !                             solve
  !      projected              the law tested against the basis
  !===================================================================!

  subroutine block_rows(this, scheme, first, last, depth, rows_along, lb, tuple, stages, solved_stages, blk, supplied, &
       & num_supplied, loads, given_stages)

    class(discrete_minimand)  , intent(in)  :: this
    type(family)              , intent(in)  :: scheme
    integer                   , intent(in)  :: first, last, depth
    type(stencil)             , intent(in)  :: rows_along(:,:)
    type(lower_bounds)        , intent(in)  :: lb
    real(dp)                  , intent(in)  :: tuple(:,:,lb % instant:), stages(:,:,:,lb % stage:)
    logical                   , intent(in)  :: solved_stages
    type(chain_block)         , intent(out) :: blk
    logical                   , intent(in), optional :: supplied
    integer                   , intent(out), optional :: num_supplied
    type(block_loads)         , intent(inout), optional :: loads
    logical                   , intent(in), optional :: given_stages

    integer , allocatable         :: at(:), instant_moment(:), primary(:), cross(:,:), stated(:,:)
    real(dp), allocatable         :: design_values(:)
    type(stencil)                 :: relations, gauge
    type(connectivity_graph)      :: connectivity, moments
    type(product_graph)           :: block_graph, instances, unknowns_graph
    integer                       :: em, le, df, p
    integer , allocatable         :: stage_moment(:,:), fixed_rows(:)
    integer , allocatable         :: determined(:), source(:), gauge_rows(:), gauge_columns(:), face_rows(:), face_columns(:)
    integer , allocatable         :: summed(:), reaction_rows(:)
    real(dp), allocatable         :: weight(:), fixed(:), w(:), steps(:), gauge_weights(:), zeros(:), face_weights(:)
    real(dp), allocatable         :: face_constants(:), point_positions(:,:), space_weights(:)
    integer , allocatable         :: space_rows(:), space_columns(:)
    logical , allocatable         :: implicit_moment(:)
    logical                       :: open_line
    integer                       :: stride, nf, ncells, n, s, nm, m, k, i, f, c, e, count, nd, unknowns, npts
    integer                       :: comp, axis, o, j, ne, history_last, time_relations, a, chain, chains, cells
    integer , allocatable         :: rule_primary(:)
    type(projection)              :: projected
    type(expression)              :: rule
    logical                       :: staged
    integer                       :: nodes, factor
    integer , allocatable         :: related(:), added(:)
    type(many_to_one)             :: rows_of_entries
    logical , allocatable         :: tying(:), entries(:), replaced(:), occupied(:), estimate_row(:), taken(:)
    real(dp), allocatable         :: estimate_value(:)
    type(expression), allocatable :: laws(:)
    real(dp), allocatable         :: derivative(:,:,:), table(:,:,:), instant_derivative(:,:,:,:), itable(:,:,:,:)
    integer , allocatable         :: relating(:)
    logical                       :: moving, pinned
    ! the time of each point as its instants' shares, where the laws
    ! read the time and the instants move or are pinned
    integer , allocatable         :: point_time_instant(:,:)
    real(dp), allocatable         :: point_time_share(:,:)
    ! the relations of Hermite at the points of faces that state a
    ! derivative datum (datum_sites, datum_rows): of the field's
    ! derivative of order along axis, at the points at, reading the
    ! datum's order there with weight
    type :: datum_relation
       integer                :: field = 0, axis = 0, order = 0, datum = 0
       integer , allocatable  :: at(:)
       real(dp), allocatable  :: weight(:)
       type(stencil)          :: rows
    end type datum_relation
    type(datum_relation), allocatable :: hermite(:)
    type(datum_relation)              :: relation
    integer , allocatable             :: sites(:,:)
    logical , allocatable             :: at_site(:)
    integer                           :: hh, od
    ! the distinct families, the block's first, and the kind of each
    ! unknown, its family's index; each edge of the moments of the
    ! family kinds(edge_kind), its weight and the weight's derivatives
    ! along the expansion and in the instants; own the first step into
    ! an own instant
    type(family), allocatable         :: kinds(:)
    type(family)                      :: kind
    integer , allocatable             :: edge_kind(:), kind_of(:)
    real(dp), allocatable             :: edge_w(:), edge_d(:,:,:), edge_i(:,:,:,:), trace(:)
    integer                           :: own, q, nodes_f, row

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    n      = last - first + 1
    nd     = this % rule % top_degree(nf) + 1
    staged = scheme % marches_by_stages(nd)
    s      = 0
    if (staged) s = scheme % num_stages()
    own    = max(1, depth)
    ! the kind of each unknown, the index of its family among the
    ! block's, the block's own the first
    kinds   = [scheme]
    kind_of = spread(1, 1, nf)
    if (allocated(this % unknown_schemes)) then
       do f = 1, nf
          kind       = this % unknown_schemes(f) % family_at(last)
          kind_of(f) = findloc(kinds == kind, .true., 1)
          if (kind_of(f) > 0) cycle
          kinds      = [kinds, kind]
          kind_of(f) = size(kinds)
       end do
    end if
    moving = allocated(this % points % expansion % instants) .and. this % points % expansion % order > 0
    pinned = allocated(this % instant_multiplier)
    if ((moving .or. pinned) .and. size(kinds) > 1) then
       error stop 'operation_lagrangian: the instants move or are pinned under laws of one chain'
    end if
    if (size(kinds) > 1 .and. allocated(this % elements)) then
       error stop 'operation_lagrangian: a law projected on the cells is discretized along time by one chain'
    end if

    ! the moments: instant k of the block at instant_moment(k), and
    ! when staged, stage i of the step into instant k+1 at
    ! stage_moment(k, i), the last stage the instant k+1, one moment
    !
    !      moment    m_k | m_k + 1 ... m_k + s - 1 | m_k + s
    !                q_k   Q_1  ...  Q_(s-1)         Q_s = q_(k+1)
    allocate(instant_moment(n), stage_moment(max(n - 1, 1), max(s, 1)), source=0)
    nm = 0
    do k = 1, n
       if (k > own .and. staged) then
          do i = 1, s - 1
             nm = nm + 1
             stage_moment(k - 1, i) = nm
          end do
       end if
       nm = nm + 1
       instant_moment(k) = nm
       if (k > own .and. staged) stage_moment(k - 1, s) = nm
    end do

    ! the moments as a graph: the family's connectivity at the block's
    ! top degree, over the instants when the family marches by
    ! instants, over the stages of every step when it marches by
    ! stages, each step's vertices placed at its moments, with the step
    ! of each edge and its edge of the step; and the block as the
    ! product of the moments and the cells, so that a row along time is
    ! an edge of the family paired with a cell, and the tuple of a point
    ! is at the stride of its vertex, moment outer and cell inner
    call moments_of()
    if (this % manifold % with_space) then
       block_graph = product_graph(moments, this % points % cells)
    else
       block_graph = product_graph(moments, stored_directed_graph(1, tails=[integer ::], heads=[integer ::]))
    end if
    ! the unknowns as a graph too, the points times the components of
    ! a tuple: the tuple of a point begins at the vertex of its pair
    ! with the first component, less one
    unknowns_graph = product_graph(block_graph, stored_directed_graph(stride, tails=[integer ::], heads=[integer ::]))
    unknowns = unknowns_graph % num_vertices()
    npts     = block_graph % num_vertices()
    at = [(unknowns_graph % vertex_of(p, 1) - 1, p = 1, npts)]

    ! the rows along time and space, as triples: the component
    ! determined, the component it reads, the weight. Projected on the
    ! cells, every coefficient a node stores has a chain along time of
    ! its own, related by the family as the value's. An edge of the
    ! family relates a field whose degree reaches both its ends.
    chains = 1
    if (allocated(this % elements)) chains = this % elements % num_coefficients()
    count = 0
    do f = 1, nf
       do em = 1, moments % num_edges()
          if (reads_field(em, f)) count = count + ncells * chains
       end do
    end do
    if (this % with_differences) then
       cross = this % rule % cross_indices()
       do f = 1, nf
          do c = 2, this % rule % num_coordinates()
             do o = 1, this % rule % degree_along(c)
                count = count + rows_along(c - 1, o) % pattern % num_edges() * nm &
                     & * (1 + this % rule % mixed_degree(f))
             end do
          end do
          do j = 1, size(cross, 2)
             count = count + rows_along(this % points % dimension + j, 1) % pattern % num_edges() * nm &
                  & * (1 + this % rule % mixed_degree(f))
          end do
       end do
    end if
    ! the relations of Hermite: at the points of a face that states a
    ! derivative along an axis the method fits as a datum, the
    ! relation of each higher derivative along it reads the datum
    allocate(hermite(0))
    if (this % with_differences) then
       allocate(primary(nf))
       do f = 1, nf
          primary(f) = this % rule % offset_of_field(f) + kinds(kind_of(f)) % primary_degree(this % rule % degree_of_field(f))
       end do
       call this % datum_sites(primary, sites)
       deallocate(primary)
       do f = 1, nf
          do axis = 1, this % points % dimension
             relation % at = pack(sites(4, :), sites(1, :) == f .and. sites(2, :) == axis)
             if (size(relation % at) == 0) cycle
             od = minval(pack(sites(3, :), sites(1, :) == f .and. sites(2, :) == axis))
             if (any(pack(sites(3, :), sites(1, :) == f .and. sites(2, :) == axis) /= od)) then
                error stop 'operation_lagrangian: the conditions on the faces of the region state derivatives of one &
                     &order along an axis'
             end if
             if (axis + 1 > this % rule % num_coordinates()) cycle
             do o = od + 1, this % rule % degree_along(axis + 1)
                relation % field = f
                relation % axis  = axis
                relation % order = o
                relation % datum = od
                relation % rows  = this % differences % datum_rows(this % points % cells, axis, o, &
                     & single_axis(axis, od, this % points % dimension), relation % at, relation % weight)
                hermite = [hermite, relation]
                count   = count + (relation % rows % pattern % num_edges() + size(relation % at)) * nm &
                     & * (1 + this % rule % mixed_degree(f))
             end do
          end do
       end do
    end if
    allocate(at_site(ncells))

    allocate(determined(count), source(count), weight(count))
    e = 0

    ! an expansion that moves the instants: each time edge's weight
    ! differentiated along it, the steps moving as their instants
    if (moving) then
       ! laws that read the time are read at the moments' times, which
       ! move too: their partial in the time enters by the time of each
       ! point (point_time_instant, point_time_share)
       allocate(derivative(count, this % points % expansion % order, this % points % expansion % num_expansions()), &
            & source=0.0_dp)
    end if
    ! the instants pinned: each time edge's weight differentiated in
    ! each instant its steps join, first - 1 .. last
    if (pinned) then
       allocate(instant_derivative(count, n + 1, 0:this % points % expansion % order, &
            & max(1, this % points % expansion % num_expansions())), source=0.0_dp)
    end if

    ! the rows along time: each edge of the family a field reaches,
    ! paired with every cell, in the row of the component it determines
    do f = 1, nf
       do chain = 0, chains - 1
          do em = 1, moments % num_edges()
             if (.not. reads_field(em, f)) cycle
             do c = 1, ncells
                e  = e + 1
                le = block_graph % edge_of(FIRST_FACTOR, em, c)
                determined(e) = at(block_graph % edge_head(le)) &
                     & + this % coefficient_component(f, chain, moments % head_degree(em)) + 1
                source(e)     = at(block_graph % edge_tail(le)) &
                     & + this % coefficient_component(f, chain, moments % tail_degree(em)) + 1
                weight(e) = edge_w(em)
                if (moving) derivative(e, :, :) = edge_d(em, :, :)
                if (pinned) instant_derivative(e, :, :, :) = edge_i(em, :, :, :)
             end do
          end do
       end do
    end do

    time_relations = e

    ! the implicit moments: those at which a relation of the family
    ! determines a component from a component of the same moment; at
    ! any other moment the family's quadrature of the moments before
    ! determines the values
    allocate(implicit_moment(nm), source=.false.)
    do j = 1, time_relations
       m = moment_of_unknown(determined(j))
       if (m == moment_of_unknown(source(j))) implicit_moment(m) = .true.
    end do
    open_line = this % open_line()

    ! the mixed component of order a along time and o along space is
    ! the space derivative of order o of the time component of order
    ! a, the path along space chosen by the concretion; a = 0 is the
    ! pure space derivative of the values. stated(:, k) is a component,
    ! along one axis or along several, and the place of its rows in
    ! rows_along.
    if (this % with_differences) then
       do f = 1, nf
          do a = 0, this % rule % mixed_degree(f)
             allocate(stated(3, 0))
             do c = 2, this % rule % num_coordinates()
                do o = 1, this % rule % degree_along(c)
                   stated = reshape([stated, this % rule % component_at(c, o, f, a), c - 1, o], [3, size(stated, 2) + 1])
                end do
             end do
             do j = 1, size(cross, 2)
                stated = reshape([stated, this % rule % indexed_at([a, cross(:, j)], f), this % points % dimension + j, 1], &
                     & [3, size(stated, 2) + 1])
             end do
             do k = 1, size(stated, 2)
                comp = stated(1, k)
                ! the relation of Hermite of this derivative, where a
                ! face states a datum along its axis
                hh = 0
                do j = 1, size(hermite)
                   if (hermite(j) % field == f .and. hermite(j) % axis == stated(2, k) .and. &
                        & hermite(j) % order == stated(3, k)) hh = j
                end do
                at_site = .false.
                if (hh > 0) at_site(hermite(hh) % at) = .true.
                associate (op => rows_along(stated(2, k), stated(3, k)))
                  call op % weights % real_vector(w)
                  ne = op % pattern % num_edges()
                  do m = 1, nm
                     ! on an open line the segment relations state the
                     ! derivatives at the implicit moments
                     if (open_line .and. implicit_moment(m)) cycle
                     do j = 1, ne
                        if (at_site(op % pattern % edge_head(j))) cycle
                        e = e + 1
                        determined(e) = at(block_graph % vertex_of(m, op % pattern % edge_head(j))) + comp + 1
                        source(e)     = at(block_graph % vertex_of(m, op % pattern % edge_tail(j))) &
                             & + this % rule % offset_of_field(f) + a + 1
                        weight(e)     = w(j)
                     end do
                  end do
                end associate
                if (hh == 0) cycle
                associate (op => hermite(hh) % rows)
                  call op % weights % real_vector(w)
                  ne = op % pattern % num_edges()
                  do m = 1, nm
                     do j = 1, ne
                        e = e + 1
                        determined(e) = at(block_graph % vertex_of(m, op % pattern % edge_head(j))) + comp + 1
                        source(e)     = at(block_graph % vertex_of(m, op % pattern % edge_tail(j))) &
                             & + this % rule % offset_of_field(f) + a + 1
                        weight(e)     = w(j)
                     end do
                     ! the datum, the derivative of its order along the
                     ! axis at the point itself
                     do j = 1, size(hermite(hh) % at)
                        e = e + 1
                        determined(e) = at(block_graph % vertex_of(m, hermite(hh) % at(j))) + comp + 1
                        source(e)     = at(block_graph % vertex_of(m, hermite(hh) % at(j))) &
                             & + this % rule % component_at(stated(2, k) + 1, hermite(hh) % datum, f, a) + 1
                        weight(e)     = hermite(hh) % weight(j)
                     end do
                  end do
                end associate
             end do
             deallocate(stated)
          end do
       end do
    end if

    relations = derived_constraints(determined(1:e), source(1:e), weight(1:e), unknowns, &
         & 'rows along time and space')
    related = determined(1:e)

    ! the row of each equation within a point's tuple: the value row
    ! for a family that determines the derivatives, the top derivative
    ! row for one that determines the values
    allocate(primary(nf))
    do f = 1, nf
       primary(f) = this % rule % offset_of_field(f) &
            & + kinds(kind_of(f)) % primary_degree(this % rule % degree_of_field(f))
    end do

    ! the fixed rows: every component of the history instants, and the
    ! values a face condition states at the first or the last instant
    call this % fixed_rows_of(first, last, depth, instant_moment, block_graph, at, lb, tuple, fixed_rows, fixed)

    ! the prescribed rows: the gauge rows - at every moment after the
    ! history, the mean of the integrated unknown over the cells, in
    ! place of its own row at the first cell - and the face rows at
    ! the block's own instants, one stencil with the faces' constants
    history_last = 0
    if (depth > 0) history_last = instant_moment(depth)
    call this % gauge_rows_of(nm, history_last, block_graph, at, primary, gauge_rows, gauge_columns, gauge_weights)
    if ((moving .or. pinned) .and. this % rule % num_position_coordinates() > 0) then
       point_positions = this % block_positions(scheme, first, n, instant_moment, stage_moment, block_graph, &
            & point_time_instant, point_time_share)
    else
       point_positions = this % block_positions(scheme, first, n, instant_moment, stage_moment, block_graph)
    end if
    call this % face_rows_of(first, last, depth, nm, instant_moment, block_graph, at, primary, point_positions, rows_along, &
         & implicit_moment, face_rows, face_columns, face_weights, face_constants)
    if (open_line) then
       call this % segment_rows_of(nm, block_graph, at, implicit_moment, space_rows, space_columns, space_weights)
       face_rows      = [face_rows, space_rows]
       face_columns   = [face_columns, space_columns]
       face_weights   = [face_weights, space_weights]
       face_constants = [face_constants, spread(0.0_dp, 1, size(space_rows))]
    end if
    ! the trace of an unknown at the stages of a family not its own:
    ! each component the value there of its family's interpolant
    ! through the instants the block has, in place of the unknown's rows
    !
    !      u(t_k + c_i h) - sum over j of w_j u(t_(k+1-j+1)),   w = interpolant at c_i - 1
    do f = 1, nf
       if (.not. staged .or. kind_of(f) == 1) cycle
       do k = own, n - 1
          do i = 1, s
             m = stage_moment(k, i)
             if (m == instant_moment(k + 1)) cycle
             trace   = kinds(kind_of(f)) % interpolant([(this % points % step(first + j), j = 1, k)], &
                  & scheme % stage_abscissa(i) - 1.0_dp)
             nodes_f = size(trace)
             do c = 1, ncells
                do od = 0, this % rule % degree_of_field(f)
                   row = at(block_graph % vertex_of(m, c)) + this % rule % offset_of_field(f) + od + 1
                   face_rows      = [face_rows, spread(row, 1, nodes_f + 1)]
                   face_columns   = [face_columns, row, (at(block_graph % vertex_of(instant_moment(k + 2 - j), c)) &
                        & + this % rule % offset_of_field(f) + od + 1, j = 1, nodes_f)]
                   face_weights   = [face_weights, 1.0_dp, -trace]
                   face_constants = [face_constants, spread(0.0_dp, 1, nodes_f + 1)]
                end do
             end do
          end do
       end do
    end do
    factor = merge(1, 0, any(this % manifold % of_time_alone(1:nf)))
    if (factor > 0) then
       call this % time_alone_rows_of(depth, nm, instant_moment, block_graph, at, primary, fixed_rows, face_rows, &
            & face_columns, face_weights, face_constants, added)
    else
       allocate(added(0))
    end if
    ! where supplied, the components the estimate supplies fixed at
    ! their values: the value of every field of space at the block's
    ! own instants, at every cell, but where a row of the history, the
    ! gauge or a condition is or reads it; a condition's data fix what
    ! it reads, from the row it takes, the law's at its node, the
    ! rate's under a family that marches by stages. The law in the rows
    ! left determines the components the estimate does not supply
    ! (completed_estimate).
    if (present(num_supplied)) num_supplied = 0
    if (present(supplied)) then
       if (supplied) then
          allocate(occupied(unknowns), estimate_row(unknowns), source=.false.)
          allocate(estimate_value(unknowns), source=0.0_dp)
          occupied(fixed_rows)    = .true.
          occupied(gauge_rows)    = .true.
          occupied(face_rows)     = .true.
          occupied(gauge_columns) = .true.
          occupied(face_columns)  = .true.
          do k = depth + 1, n
             do c = 1, ncells
                do f = 1, nf
                   if (this % manifold % of_time_alone(f)) cycle
                   i = at(block_graph % vertex_of(instant_moment(k), c)) + this % rule % offset_of_field(f) + 1
                   if (occupied(i)) cycle
                   estimate_row(i)   = .true.
                   estimate_value(i) = tuple(this % rule % offset_of_field(f) + 1, c, first + k - 1)
                end do
             end do
          end do
          if (present(num_supplied)) num_supplied = size(pack(estimate_row, estimate_row))
          ! a pullback, the unknown of another part of a join read on
          ! this manifold, is that part's at the first point of each
          ! moment, where this part states no law of it: the component
          ! in whose row its law would be, the value under a family that
          ! determines the derivatives and the top derivative under one
          ! that determines the values, is the estimate's there, the
          ! tuple of the instant at an instant and of the instant before
          ! at a stage of the step into the next, but where a row of the
          ! history, the gauge or a condition takes its row. The family's
          ! relations determine its other components, and the rows of
          ! the unknowns of time alone its other points. Not counted in
          ! num_supplied, which counts the fields of space.
          if (allocated(this % manifold % pulled_back)) then
             allocate(taken(unknowns), source=.false.)
             taken(fixed_rows) = .true.
             taken(gauge_rows) = .true.
             taken(face_rows)  = .true.
             do f = 1, min(nf, size(this % manifold % pulled_back))
                if (.not. this % manifold % pulled_back(f) .or. this % manifold % across_face(f)) cycle
                do k = depth + 1, n
                   do i = 0, max(s, 1) - 1
                      if (i == 0) then
                         m = instant_moment(k)
                         e = first + k - 1
                      else
                         if (.not. staged .or. k <= own) exit
                         m = stage_moment(k - 1, i)
                         e = first + k - 2
                      end if
                      j = at(block_graph % vertex_of(m, 1)) + primary(f) + 1
                      if (taken(j)) cycle
                      estimate_row(j)   = .true.
                      estimate_value(j) = tuple(primary(f) + 1, 1, e)
                   end do
                end do
             end do
          end if
          fixed_rows = [fixed_rows, pack([(i, i = 1, unknowns)], estimate_row)]
          fixed      = [fixed, pack(estimate_value, estimate_row)]
       end if
    end if
    ! the tying rows, with unknowns of time alone or on a manifold
    ! without space: the history, the family's relations, the rows of
    ! the unknowns of time alone, and the prescribed rows of one entry
    ! on their own diagonal; a prescribed row of several entries is
    ! not, though it take the row of a relation
    if (factor > 0 .or. .not. this % manifold % with_space) then
       allocate(tying(unknowns), entries(unknowns), source=.false.)
       tying(fixed_rows) = .true.
       tying(related)    = .true.
       rows_of_entries = many_to_one(of=face_rows, from=size(face_rows), to=unknowns)
       do j = 1, size(face_rows)
          if (face_columns(j) == face_rows(j)) entries(face_rows(j)) = .true.
       end do
       do j = 1, size(face_rows)
          tying(face_rows(j)) = rows_of_entries % multiplicity(face_rows(j)) == 1 .and. entries(face_rows(j))
       end do
       tying(added) = .true.
    end if
    allocate(zeros(unknowns), source=0.0_dp)
    do e = 1, size(face_rows)
       zeros(face_rows(e)) = face_constants(e)
    end do
    ! projected on the cells: each element at each moment an instance,
    ! the law in flux form tested at its quadrature points against the
    ! basis, its rules each in the row of the value's coefficient of
    ! the equation it tests
    if (allocated(this % elements)) then
       cells = this % elements % num_cells()
       nodes = this % elements % num_nodes()
       ! the instances, every element at every moment: the product of
       ! the moments and the elements
       instances = product_graph(moments, stored_directed_graph(cells, tails=[integer ::], heads=[integer ::]))
       allocate(projected % element_point(nodes + factor, nm * cells), projected % element_cell(nm * cells))
       do m = 1, nm
          do e = 1, cells
             projected % element_point(1:nodes, instances % vertex_of(m, e)) = &
                  & [(block_graph % vertex_of(m, this % elements % node(i, e)), i = 1, nodes)]
             ! the first point of the moment, where the equations of the
             ! unknowns of time alone are stated
             if (factor > 0) projected % element_point(nodes + 1, instances % vertex_of(m, e)) = block_graph % vertex_of(m, 1)
             projected % element_cell(instances % vertex_of(m, e)) = e
          end do
       end do
       projected % elements = this % elements
       if (factor > 0) call projected % elements % with_first_point()
       projected % tested   = this % tested
       allocate(projected % coefficient_row(0:this % elements % num_coefficients() - 1, nf))
       do f = 1, nf
          do k = 0, this % elements % num_coefficients() - 1
             projected % coefficient_row(k, f) = this % coefficient_component(f, k, &
                  & kinds(kind_of(f)) % primary_degree(this % rule % degree_of_field(f)))
          end do
       end do
       call this % formed_components(projected % formed)
       ! the natural load, formed once at the design where the march
       ! records it
       if (present(loads)) then
          design_values = this % points % expansion % values()
          if (loads_formed(loads, first, last, depth, nm, instant_moment, implicit_moment, design_values)) then
             call loads_copied(loads % load, projected)
          else
             call this % natural_load(first, depth, nm, instant_moment, implicit_moment, block_graph, point_positions, &
                  & projected)
             call loads_recorded(loads, first, last, depth, nm, instant_moment, implicit_moment, design_values, projected)
          end if
       else
          call this % natural_load(first, depth, nm, instant_moment, implicit_moment, block_graph, point_positions, &
               & projected)
       end if
       rule_primary = [(primary(this % tested(1, j)), j = 1, size(this % tested, 2))]
       rule = this % flux
       laws = this % rule_laws
       if (size(gauge_rows) + size(face_rows) > 0) then
          ! the gauge rows, one per moment and gauged field, read every
          ! coefficient of the moment
          gauge = stencil([gauge_rows, face_rows], [gauge_columns, face_columns], [gauge_weights, face_weights], &
               & zeros, 'prescribed')
          summed = gauge_rows(1:size(gauge_rows):max(ncells * this % elements % num_coefficients(), 1))
          if (factor > 0) then
             blk % rows = residual_operator(relations, rule, at, unknowns, stride, rule_primary, fixed_rows, &
                  & fixed, prescribed=gauge, positions=point_positions, summed_rows=summed, projected=projected, &
                  & tying=tying, laws=laws, graph=block_graph % stored_directed_graph, &
                  & rule_execution=this % rule_execution, &
                  & rule_linearization=this % rule_linearization, rule_backend=this % rule_backend, &
                  & rule_partition=this % rule_partition)
          else
             blk % rows = residual_operator(relations, rule, at, unknowns, stride, rule_primary, fixed_rows, &
                  & fixed, prescribed=gauge, positions=point_positions, summed_rows=summed, projected=projected, &
                  & laws=laws, graph=block_graph % stored_directed_graph, &
                  & rule_execution=this % rule_execution, &
                  & rule_linearization=this % rule_linearization, rule_backend=this % rule_backend, &
                  & rule_partition=this % rule_partition)
          end if
       else
          blk % rows = residual_operator(relations, rule, at, unknowns, stride, rule_primary, fixed_rows, &
               & fixed, positions=point_positions, projected=projected, laws=laws, graph=block_graph % stored_directed_graph, &
                  & rule_execution=this % rule_execution, &
                  & rule_linearization=this % rule_linearization, rule_backend=this % rule_backend, &
                  & rule_partition=this % rule_partition)
       end if
    else
       rule = this % rule
       laws = this % rule_laws
       ! at the manifold's first instant a law that reads no component
       ! of top degree reads only components the initial data fix: a
       ! datum on its unknown takes its row
       if (first == 1 .and. depth == 0 .and. allocated(this % data_rows)) then
          do f = 1, nf
             if (.not. this % data_rows(f)) cycle
             do c = 1, ncells
                if (any(face_rows == at(block_graph % vertex_of(instant_moment(1), c)) + primary(f) + 1)) cycle
                error stop 'operation_lagrangian: at the first instant the law in the row of ' &
                     & // trim(this % manifold % unknown_name(f)) // ' reads only components the initial data &
                     &fix; a datum on ' // trim(this % manifold % unknown_name(f)) // ' takes its row'
             end do
          end do
       end if
       if (size(gauge_rows) + size(face_rows) > 0) then
          gauge = stencil([gauge_rows, face_rows], [gauge_columns, face_columns], [gauge_weights, face_weights], &
               & zeros, 'prescribed')
          ! the gauge rows, one per moment and gauged field, read every
          ! cell of the moment
          blk % rows = residual_operator(relations, rule, at, unknowns, stride, primary, fixed_rows, fixed, &
               & prescribed=gauge, positions=point_positions, summed_rows=gauge_rows(1:size(gauge_rows):ncells), &
               & tying=tying, laws=laws, graph=block_graph % stored_directed_graph, &
                  & rule_execution=this % rule_execution, &
                  & rule_linearization=this % rule_linearization, rule_backend=this % rule_backend, &
                  & rule_partition=this % rule_partition)
       else
          blk % rows = residual_operator(relations, rule, at, unknowns, stride, primary, fixed_rows, fixed, &
               & positions=point_positions, tying=tying, laws=laws, graph=block_graph % stored_directed_graph, &
                  & rule_execution=this % rule_execution, &
                  & rule_linearization=this % rule_linearization, rule_backend=this % rule_backend, &
                  & rule_partition=this % rule_partition)
       end if
    end if
    ! the rows of the reactions of a gauge, at the first point of every
    ! moment after the history: each reads every point of its moment
    ! and not its own unknown (operation_gauss_seidel)
    if (allocated(this % gauge_reaction)) then
       if (any(this % gauge_reaction)) then
          allocate(reaction_rows(0))
          do m = history_last + 1, nm
             do f = 1, nf
                if (.not. this % gauge_reaction(f)) cycle
                reaction_rows = [reaction_rows, at(block_graph % vertex_of(m, 1)) + primary(f) + 1]
             end do
          end do
          blk % rows % reaction_rows = reaction_rows
       end if
    end if
    blk % rows % divided = this % instances_divided()
    blk % first      = first
    blk % last       = last
    blk % depth      = depth
    blk % num_stages = s
    blk % num_cells  = ncells
    ! the time edges whose row a fixed, gauge or face row takes state
    ! no relation there, and move nothing
    if (moving .or. pinned) then
       allocate(replaced(unknowns), source=.false.)
       replaced(fixed_rows) = .true.
       replaced(gauge_rows) = .true.
       replaced(face_rows)  = .true.
       relating = pack([(j, j = 1, time_relations)], .not. replaced(determined(1:time_relations)))
       blk % time_row          = determined(relating)
       blk % time_column       = source(relating)
       if (moving) blk % weight_derivative = derivative(relating, :, :)
       if (pinned) then
          blk % instant_first  = first - 1
          ! the orders from zero: a section assigned would have them from one
          allocate(blk % instant_weight(size(relating), size(instant_derivative, 2), &
               & 0:ubound(instant_derivative, 3), size(instant_derivative, 4)))
          blk % instant_weight = instant_derivative(relating, :, :, :)
       end if
       if (allocated(point_time_instant)) then
          call move_alloc(point_time_instant, blk % point_time_instant)
          call move_alloc(point_time_share, blk % point_time_share)
       end if
    end if
    call move_alloc(instant_moment, blk % instant_moment)
    blk % implicit_moment = implicit_moment
    blk % graph        = block_graph
    blk % stage_moment = stage_moment

    ! the estimate: the tuple at each instant; at a stage of the step
    ! into instant k + 1, the stage solved before when solved_stages,
    ! the tuple of instant k otherwise, the last stage of a family that
    ! ends on it being the instant k + 1
    allocate(blk % q(unknowns))
    if (solved_stages) then
       call blk % from_points(EVERY_MOMENT, lb, tuple, blk % q, stages)
    else
       call blk % from_points(EVERY_MOMENT, lb, tuple, blk % q)
       do k = own, n - 1
          do i = 1, s
             if (stage_moment(k, i) == blk % instant_moment(k + 1)) cycle
             do c = 1, ncells
                p = block_graph % vertex_of(stage_moment(k, i), c)
                blk % q(at(p) + 1:at(p) + stride) = tuple(:, c, first + k - 1)
                ! the values the estimate gave at the stage
                if (present(given_stages)) then
                   if (given_stages) then
                      do f = 1, nf
                         blk % q(at(p) + this % rule % offset_of_field(f) + 1) = &
                              & stages(this % rule % offset_of_field(f) + 1, c, i, first + k)
                      end do
                   end if
                end if
             end do
          end do
       end do
    end if

  contains

    !-----------------------------------------------------------------!
    ! Forms the moments as a connectivity graph, family by family of the
    ! unknowns: each family's edges at the block's top degree, of each
    ! own step's stage connectivity placed at the step's moments for the
    ! family marching by stages, of the block's connectivity placed at
    ! the instants' moments otherwise, step outer and the step's edges
    ! inner, with each edge's family and its weight with the weight's
    ! derivatives along a moving or pinned expansion, on the steps of
    ! its vertices
    !-----------------------------------------------------------------!

    subroutine moments_of()

      integer, allocatable :: tails(:), heads(:), tail_degrees(:), head_degrees(:)
      integer              :: ne, kk, jj, ns

      allocate(tails(0), heads(0), tail_degrees(0), head_degrees(0), edge_kind(0), edge_w(0))
      do q = 1, size(kinds)
         kind = kinds(q)
         if (kind % marches_by_stages(nd)) then
            connectivity = kind % stage_connectivity(nd)
            ns = n - own
         else
            connectivity = kind % block_connectivity(nd, n)
            ns = 1
         end if
         ne = connectivity % num_edges()
         if (moving) allocate(edge_d(ne * ns, this % points % expansion % order, &
              & this % points % expansion % num_expansions()))
         if (pinned) allocate(edge_i(ne * ns, n + 1, 0:this % points % expansion % order, &
              & max(1, this % points % expansion % num_expansions())))
         do kk = own, own + ns - 1
            if (ns == 1 .and. .not. kind % marches_by_stages(nd)) then
               steps = [(this % points % step(first + k - 1), k = 1, n)]
               call weights_of(scheme_weight(kind), connectivity, steps, w)
               if (moving) call weight_table(steps, [(first + k - 1, k = 1, n)], table)
               if (pinned) call instant_table(steps, [(first + k - 1, k = 1, n)], itable)
               tails = [tails, instant_moment([(connectivity % edge_tail(jj), jj = 1, ne)])]
               heads = [heads, instant_moment([(connectivity % edge_head(jj), jj = 1, ne)])]
            else
               steps = spread(this % points % step(first + kk), 1, s + 1)
               call weights_of(scheme_weight(kind), connectivity, steps, w)
               if (moving) call weight_table(steps, spread(first + kk, 1, s + 1), table)
               if (pinned) call instant_table(steps, spread(first + kk, 1, s + 1), itable)
               tails = [tails, [(moment_of(connectivity % edge_tail(jj), kk), jj = 1, ne)]]
               heads = [heads, [(moment_of(connectivity % edge_head(jj), kk), jj = 1, ne)]]
            end if
            if (moving) edge_d((kk - own) * ne + 1:(kk - own + 1) * ne, :, :) = table
            if (pinned) edge_i((kk - own) * ne + 1:(kk - own + 1) * ne, :, :, :) = itable
            tail_degrees = [tail_degrees, [(connectivity % tail_degree(jj), jj = 1, ne)]]
            head_degrees = [head_degrees, [(connectivity % head_degree(jj), jj = 1, ne)]]
            edge_kind    = [edge_kind, spread(q, 1, ne)]
            edge_w       = [edge_w, w]
         end do
      end do
      moments = connectivity_graph(nm, tails, heads, tail_degrees, head_degrees)

    end subroutine moments_of

    !-----------------------------------------------------------------!
    ! Returns the moment of an unknown of the block: the moment of the
    ! point whose tuple it is a component of
    !-----------------------------------------------------------------!

    pure integer function moment_of_unknown(u)

      integer, intent(in) :: u

      moment_of_unknown = block_graph % member(FIRST_FACTOR, unknowns_graph % member(FIRST_FACTOR, u))

    end function moment_of_unknown

    !-----------------------------------------------------------------!
    ! Returns whether an edge of the moments relates a field: the
    ! field's degree reaches the degrees at both its ends, and the
    ! degree determined is not the field's primary degree, the law's
    ! row, so that a field of degree zero has no row of the family
    !-----------------------------------------------------------------!

    pure logical function reads_field(em, f)

      integer, intent(in) :: em, f

      reads_field = moments % head_degree(em) <= this % rule % degree_of_field(f) &
           & .and. moments % tail_degree(em) <= this % rule % degree_of_field(f) &
           & .and. moments % head_degree(em) /= kinds(kind_of(f)) % primary_degree(this % rule % degree_of_field(f)) &
           & .and. edge_kind(em) == kind_of(f)

    end function reads_field

    !-----------------------------------------------------------------!
    ! Returns the moment of vertex v of the stage connectivity of the
    ! step into instant k + 1
    !
    !      vertex   1                 2 .. s + 1
    !      moment   the instant       the stages, the last the
    !               behind            instant ahead
    !-----------------------------------------------------------------!

    pure integer function moment_of(v, k)

      integer, intent(in) :: v, k

      if (v == 1) then
         moment_of = instant_moment(k)
      else
         moment_of = stage_moment(k, v - 1)
      end if

    end function moment_of

    !-----------------------------------------------------------------!
    ! Returns table(j, o, d), the o-th derivative along the expansion d
    ! of the weight of edge j of the connectivity: the step at vertex
    ! v that ending at instant step_of(v), moving as the difference of
    ! its instants; the steps seeded on the singletons of the order's
    ! directions, so that the full subset of o of them is the o-th
    ! derivative
    !-----------------------------------------------------------------!

    subroutine weight_table(steps, step_of, table)

      real(dp)             , intent(in)  :: steps(:)
      integer              , intent(in)  :: step_of(:)
      real(dp), allocatable, intent(out) :: table(:,:,:)

      real(dp), allocatable :: seeds(:,:), terms(:,:), motion(:)
      integer               :: order, d, o, mask, v

      order = this % points % expansion % order
      allocate(table(connectivity % num_edges(), order, this % points % expansion % num_expansions()))
      allocate(seeds(size(steps), 2**order - 1))
      do d = 1, this % points % expansion % num_expansions()
         motion = this % points % step_seeds(d)
         seeds  = 0.0_dp
         do mask = 1, 2**order - 1
            if (popcnt(mask) /= 1) cycle
            do v = 1, size(steps)
               seeds(v, mask) = motion(step_of(v))
            end do
         end do
         call weights_terms(scheme_weight(kind), connectivity, steps, seeds, terms)
         do o = 1, order
            table(:, o, d) = terms(:, 2**o - 1)
         end do
      end do

    end subroutine weight_table

    !-----------------------------------------------------------------!
    ! Returns itable(j, a, k, d), the derivative in the instant
    ! first - 2 + a, a = 1 .. n + 1 the instants first - 1 .. last, of
    ! the k-th derivative along the expansion d of edge j's weight; the
    ! steps seeded on the singletons of the order's directions with
    ! their derivatives along d, and on one direction more with their
    ! derivative in the instant, one where the step ends at it, minus
    ! one where it begins there; the step ending at the first instant,
    ! zero, has none
    !
    !      the step   t_(a-1) --- t_a --- t_(a+1)
    !      d h / d t_a       +1         -1
    !-----------------------------------------------------------------!

    subroutine instant_table(steps, step_of, itable)

      real(dp)             , intent(in)  :: steps(:)
      integer              , intent(in)  :: step_of(:)
      real(dp), allocatable, intent(out) :: itable(:,:,:,:)

      real(dp), allocatable :: seeds(:,:), terms(:,:), motion(:)
      integer               :: order, d, a, k, mask, v, instant

      order = this % points % expansion % order
      allocate(itable(connectivity % num_edges(), n + 1, 0:order, &
           & max(1, this % points % expansion % num_expansions())), source=0.0_dp)
      allocate(seeds(size(steps), 2**(order + 1) - 1))
      do d = 1, size(itable, 4)
         motion = this % points % step_seeds(d)
         do a = 1, n + 1
            instant = first - 2 + a
            if (instant < 1) cycle
            seeds = 0.0_dp
            do mask = 1, 2**(order + 1) - 1
               if (popcnt(mask) /= 1) cycle
               do v = 1, size(steps)
                  if (step_of(v) < 2) cycle
                  if (mask == 2**order) then
                     seeds(v, mask) = merge(1.0_dp, 0.0_dp, step_of(v) == instant) &
                          & - merge(1.0_dp, 0.0_dp, step_of(v) == instant + 1)
                  else
                     seeds(v, mask) = motion(step_of(v))
                  end if
               end do
            end do
            call weights_terms(scheme_weight(kind), connectivity, steps, seeds, terms)
            do k = 0, order
               itable(:, a, k, d) = terms(:, 2**k - 1 + 2**order)
            end do
         end do
      end do

    end subroutine instant_table

  end subroutine block_rows

  !===================================================================!
  ! Sets the rows' inputs at the block's q, by which their jacobian is
  ! formed there, and the image of every point of the block
  !===================================================================!

  subroutine block_inputs(this, blk)

    class(discrete_minimand)  , intent(in)    :: this
    type(chain_block)         , intent(inout) :: blk

    real(dp), allocatable :: y(:)

    call rows_evaluated(blk % rows, this % rows_design(blk % rows), blk % q, y, blk % inputs)
    blk % owner = this % point_owners(blk)

  end subroutine block_inputs

  !===================================================================!
  ! Solves one block: its rows formed at the tuples of column zero, and
  ! solved as one system of rows
  !===================================================================!

  subroutine solve_block(this, scheme, first, last, depth, rows_along, lb, tuple, stages, expand, converged, by, &
       & given_stages)
    type(discrete_minimizer)  , intent(in), optional  :: by

    class(discrete_minimand)  , intent(in)            :: this
    type(family)              , intent(in)            :: scheme
    integer                   , intent(in)            :: first, last, depth
    type(stencil)             , intent(in)            :: rows_along(:,:)
    type(lower_bounds)        , intent(in)            :: lb
    real(dp)                  , intent(inout)         :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    logical                   , intent(in), optional  :: expand
    logical                   , intent(out), optional :: converged
    logical                   , intent(in), optional  :: given_stages

    type(chain_block)     :: blk
    real(dp), allocatable :: predicted(:,:), completed(:)
    integer               :: m, c, k, oldest
    logical               :: met

    if (verbosity >= 1) then
       print '(a,a,a,i0,a,i0,a,es12.4,a,es12.4,a,i0,a)', 'block  ', trim(scheme % name()), '  instants ', first, &
            & '..', last, '  t = ', this % points % instant(first), ' .. ', this % points % instant(last), &
            & '  history ', depth, ' instants'
    end if
    ! from the estimate, its components completed before the block's
    ! rows are formed, one block's rows at a time; continued, every
    ! moment after the history starts from the tuple of the last
    ! instant of the history, extrapolated to the block's last instant
    ! by the start stated (extrapolated), through the instants of the
    ! history after the first, where the block's family wrote them
    ! (continues_history)
    met = .false.
    if (.not. this % continues_history(scheme, first, depth)) then
       call this % completed_estimate(scheme, first, last, depth, rows_along, lb, tuple(:, :, :, 0), &
            & stages(:, :, :, :, 0), completed, met, by=by)
    end if
    call this % block_rows(scheme, first, last, depth, rows_along, lb, tuple(:, :, :, 0), stages(:, :, :, :, 0), &
         & .false., blk, given_stages=given_stages)
    if (met) blk % q = completed
    if (this % continues_history(scheme, first, depth)) then
       associate (stride => this % rule % num_components())
         predicted = tuple(:, :, first + depth - 1, 0)
         oldest    = max(first, first + depth - 3, 2)
         call this % extrapolated(tuple(:, :, oldest:first + depth - 1, 0), &
              & [(this % points % instant(k), k = oldest, first + depth - 1)], this % points % instant(last), predicted)
         do m = blk % instant_moment(depth) + 1, blk % graph % num_factor_vertices(FIRST_FACTOR)
            do c = 1, blk % num_cells
               blk % q(blk % tuple_at(m, c) + 1:blk % tuple_at(m, c) + stride) = predicted(:, c)
            end do
         end do
       end associate
    end if
    call this % solve_rows(blk, lb, tuple, stages, expand, converged, by=by)

  end subroutine solve_block

  !===================================================================!
  ! Completes the estimate of a block whose nodes store coefficients
  ! the estimate does not supply, the derivatives of the vertex jets,
  ! which it gives zero: the block's rows with the components it
  ! supplies fixed, the value of every field of space at the block's
  ! own instants (block_rows, supplied), solved by the minimizer of by
  ! or the rows' default, the law in the rows left determining every
  ! other component, as the initial data fix the values at the
  ! manifold's first instant and the law the rest of the jet. Its
  ! solution, completed, is the block's estimate, from which Newton
  ! begins near the solution and stops at its tolerance relative to a
  ! first residual of the scale of the error rather than of the law;
  ! met is false where the conditions take every component the
  ! estimate supplies, or the solve does not converge, and the
  ! estimate is then as it was. It is formed and solved before the
  ! block's own rows, so that the rows of one block are formed at a
  ! time.
  !
  !      fixed     u                          the estimate's, at each node
  !      solved    u_x, u_y, u_xx, ...        the law's
  !                and the rates
  !===================================================================!

  subroutine completed_estimate(this, scheme, first, last, depth, rows_along, lb, tuple, stages, completed, met, by)

    class(discrete_minimand)  , intent(in)           :: this
    type(family)              , intent(in)           :: scheme
    integer                   , intent(in)           :: first, last, depth
    type(stencil)             , intent(in)           :: rows_along(:,:)
    type(lower_bounds)        , intent(in)           :: lb
    real(dp)                  , intent(in)           :: tuple(:,:,lb % instant:), stages(:,:,:,lb % stage:)
    real(dp), allocatable     , intent(out)          :: completed(:)
    logical                   , intent(out)          :: met
    type(discrete_minimizer)  , intent(in), optional :: by

    type(chain_block) :: estimated
    integer           :: num_supplied

    met = .false.
    if (.not. allocated(this % elements)) return
    if (this % elements % num_coefficients() == 1) return
    call this % block_rows(scheme, first, last, depth, rows_along, lb, tuple, stages, .false., estimated, &
         & supplied=.true., num_supplied=num_supplied)
    ! the conditions take every row the estimate supplies
    if (num_supplied == 0) return
    if (verbosity >= 1) print '(a)', 'the estimate completed: its values fixed, the components they leave solved'
    completed = estimated % q
    call this % solved(estimated % rows, estimated, completed, met, by=by)

  end subroutine completed_estimate

  !===================================================================!
  ! Solves one system of rows, a block's or the point manifold's:
  ! Newton from the estimate, the block's own instants and the stages
  ! of its steps written to column zero, the stages retained for the
  ! adjoint, which linearizes the block at its solution; then every
  ! column above, expansion by expansion and order by order. With
  ! converged present, a Newton iteration that does not converge
  ! returns it false and forms no column.
  !
  !      Newton on the rows                --> column 0
  !      d = 1, 2, ...,  m = 1 .. order    --> column(d, m)
  !===================================================================!

  subroutine solve_rows(this, blk, lb, tuple, stages, expand, converged, by)
    type(discrete_minimizer)  , intent(in), optional  :: by

    class(discrete_minimand)  , intent(in)            :: this
    type(chain_block)         , intent(inout)         :: blk
    type(lower_bounds)        , intent(in)            :: lb
    real(dp)                  , intent(inout)         :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    logical                   , intent(in), optional  :: expand
    logical                   , intent(out), optional :: converged

    integer :: d, m

    call this % solved(blk % rows, blk, blk % q, converged, by=by)
    if (present(converged)) then
       if (.not. converged) return
    end if
    call blk % to_points(OWN_MOMENTS, lb, blk % q, tuple(:, :, :, 0), stages(:, :, :, :, 0))

    if (this % points % expansion % order == 0) return
    if (present(expand)) then
       if (.not. expand) return
    end if
    call this % block_inputs(blk)
    do d = 1, this % points % expansion % num_expansions()
       if (.not. this % expansion_owned(d)) cycle
       do m = 1, this % points % expansion % order
          if (verbosity >= 1) print '(a,i0,a,i0)', 'expansion ', d, ' along the design, order ', m
          call this % expansion_order(blk, lb, d, m, tuple, stages, by=by)
       end do
    end do

  end subroutine solve_rows

  !===================================================================!
  ! Solves one order of the expansion of a block: the m-th derivative
  ! of the block's unknowns along the expansion d is the solution of
  ! A x = b, A the block's jacobian at its solution and b the m-th
  ! derivative along d of the rows with the m-th derivative of the
  ! state left out, negated
  !
  !      d^m/dnu^m R(q(nu), nu) = 0   -->   A q^(m) = b
  !
  ! at the row of an equation, by the jet arithmetic on the derivatives
  ! of lower order and the design; at the fixed row of a history
  ! instant, the derivative solved before; at the fixed row of a face
  ! condition, the m-th derivative of the value it states; zero at the
  ! rows along time and space, which are linear in the state. The
  ! derivatives below m are read from their columns of the tuples and
  ! of the stages, the m-th at the history instants from its own, and
  ! the solution is written to that column at the block's own instants
  ! and at the stages of its steps.
  !===================================================================!

  subroutine expansion_order(this, blk, lb, d, m, tuple, stages, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discrete_minimand)  , intent(in)           :: this
    type(chain_block)         , intent(in)           :: blk
    type(lower_bounds)        , intent(in)           :: lb
    integer                   , intent(in)           :: d, m
    real(dp)                  , intent(inout)        :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)

    type(residual_operator) :: lin
    real(dp), allocatable   :: rhs(:), x(:)
    integer                 :: unknowns, column

    unknowns = size(blk % q)
    column   = this % points % expansion % column(d, m)
    call this % expansion_source(blk, lb, d, m, tuple, stages, rhs)
    lin = blk % rows % linearize(blk % rows % unknown_graph(), blk % rows % bind(blk % inputs), rhs, &
         & transposed=.false., version_number=blk % rows % version())
    allocate(x(unknowns), source=0.0_dp)
    call this % solved(lin, blk, x, by=by)
    call blk % to_points(OWN_MOMENTS, lb, x, tuple(:, :, :, column), stages(:, :, :, :, column))

  end subroutine expansion_order

  !===================================================================!
  ! Returns the right side b of one order of the expansion of a block,
  ! as expansion_order states it: on the block's rows at the tuple of
  ! column zero, the derivatives below m read from their columns of the
  ! tuples and of the stages, the m-th at the history instants from its
  ! own. At a state that is the rows' zero, A x = b gives the m-th
  ! derivative of the state; at any other, A x - b is the m-th
  ! derivative of the rows themselves, x the state's.
  !
  !      the rows of the equations   design_source and time_source
  !      the history rows            the m-th column there
  !      the face rows               the m-th derivative of the value
  !                                  stated, or projected, of the datum
  !===================================================================!

  subroutine expansion_source(this, blk, lb, d, m, tuple, stages, rhs)

    class(discrete_minimand)  , intent(in)  :: this
    type(chain_block)         , intent(in)  :: blk
    type(lower_bounds)        , intent(in)  :: lb
    integer                   , intent(in)  :: d, m
    real(dp)                  , intent(in)  :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    real(dp), allocatable     , intent(out) :: rhs(:)

    real(dp), allocatable :: jets(:,:), slopes(:), values(:), seed(:)
    integer , allocatable :: columns(:)
    real(dp)              :: given
    integer               :: unknowns, column, o, c, base, j, i, instant, row

    unknowns = size(blk % q)
    values   = this % points % expansion % values()
    seed     = this % points % expansion % seed(d)

    allocate(jets(unknowns, 0:m - 1), rhs(unknowns), source=0.0_dp)
    jets(:, 0) = blk % q
    do o = 1, m - 1
       column = this % points % expansion % column(d, o)
       call blk % from_points(EVERY_MOMENT, lb, tuple(:, :, :, column), jets(:, o), stages(:, :, :, :, column))
    end do
    column = this % points % expansion % column(d, m)
    call design_source(blk % rows, jets, m, values, seed, blk % owner, this % divides_points(), rhs, &
         & point_time_rates(blk, this % points, d))
    call time_source(blk, d, m, jets, rhs, transposed=.false.)
    call blk % from_points(HISTORY_MOMENTS, lb, tuple(:, :, :, column), rhs)
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_face()) cycle
       instant = this % face_instant(this % condition(j) % manifold % face_value)
       if (instant < blk % first + blk % depth .or. instant > blk % last) cycle
       if (allocated(this % elements)) then
          ! projected: the derivative of each row's datum is the
          ! integral of the derivative of the condition's against the
          ! row's basis function
          do i = 1, size(this % condition(j) % equation)
             call this % projected_datum(j, this % condition(j) % equation(i), instant, m, values, seed, blk, rhs)
          end do
          cycle
       end if
       do i = 1, size(this % condition(j) % equation)
          do c = 1, blk % num_cells
             call this % face_relation(this % condition(j) % equation(i), values, &
                  & this % points % position(this % points % point_of(instant, c)), columns, slopes, given, row)
             base = blk % tuple_at(this % face_row_moment(instant, blk % first, blk % last, blk % depth, &
                  & blk % instant_moment), c)
             rhs(base + row + 1) = stated_derivative( &
                  & this % condition(j) % equation(i), m, values, seed, &
                  & this % points % position(this % points % point_of(instant, c)))
          end do
       end do
    end do

  end subroutine expansion_source

  !===================================================================!
  ! Forms the wavefront over the blocks and the orders: on a manifold
  ! of time alone with one expansion, when the images number the orders
  ! plus one, image m + 1 forms order m of every block, one block
  ! behind image m. Order m of block b reads the state of block b and
  ! the orders below m, into their columns, from the images that formed
  ! them, and its own order m at the block's history instants, formed
  ! at the block before; each block ends with a rendezvous with the
  ! next image, so that every image works while the others do. The one
  ! expansion's column m is its order m. At the end every image has
  ! column zero and its own order's column, the others above zero set
  ! to zero, for the sum over the images that minimize takes.
  !
  !      wave       1    2    3    4    ...
  !      image 1    b1   b2   b3   b4         the state
  !      image 2         b1   b2   b3         order 1
  !      image 3              b1   b2         order 2
  !===================================================================!

  subroutine wavefront_expansion(this, rows_along, tuple, stages, by, given_stages)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discrete_minimand)  , intent(in)           :: this
    type(stencil)             , intent(in)           :: rows_along(:,:)
    real(dp)                  , intent(inout)        :: tuple(:,:,:,0:), stages(:,:,:,:,0:)
    logical                   , intent(in), optional :: given_stages

    real(dp), allocatable :: tuple_co(:,:,:,:)[:], stages_co(:,:,:,:,:)[:]
    type(chain_block)     :: blk
    integer               :: m, me, b, first, last, depth, o, s, order

    order = this % points % expansion % order
    me    = this_image()
    m     = me - 1

    allocate(tuple_co(size(tuple, 1), size(tuple, 2), size(tuple, 3), 0:order)[*])
    allocate(stages_co(size(stages, 1), size(stages, 2), size(stages, 3), size(stages, 4), 0:order)[*])
    tuple_co  = 0.0_dp
    stages_co = 0.0_dp

    do b = 1, this % schemes % num_blocks()
       call this % block_extent(b, first, last, depth)
       associate (scheme => this % schemes % scheme(b))
         s = 0
         if (scheme % marches_by_stages(this % rule % top_degree(this % manifold % num_unknowns) + 1)) then
            s = scheme % num_stages()
         end if
         if (m == 0) then
            ! the state, published to the image of order one
            call this % solve_block(scheme, first, last, depth, rows_along, origin, tuple, stages, expand=.false., by=by, &
                 & given_stages=given_stages)
         else
            sync images(me - 1)
            do o = 0, m - 1
               tuple(:, :, first:last, o) = tuple_co(:, :, first:last, o)[o + 1]
               if (s > 0) stages(:, :, 1:s, first + 1:last, o) = stages_co(:, :, 1:s, first + 1:last, o)[o + 1]
            end do
            if (verbosity >= 1) print '(a,i0,a,i0,a,i0)', 'wavefront: image ', me, ' forms order ', m, ' of block ', b
            call this % block_rows(scheme, first, last, depth, rows_along, origin, tuple(:, :, :, 0), &
                 & stages(:, :, :, :, 0), .true., blk)
            call this % block_inputs(blk)
            call this % expansion_order(blk, origin, 1, m, tuple, stages, by=by)
         end if
         tuple_co(:, :, first + depth:last, m) = tuple(:, :, first + depth:last, m)
         if (s > 0) stages_co(:, :, 1:s, first + 1:last, m) = stages(:, :, 1:s, first + 1:last, m)
         if (me < num_images()) sync images(me + 1)
       end associate
    end do
    ! the columns of the other orders, read from the other images, left
    ! to the sum
    do o = 1, order
       if (o == m) cycle
       tuple(:, :, :, o)     = 0.0_dp
       stages(:, :, :, :, o) = 0.0_dp
    end do
    sync all

  end subroutine wavefront_expansion

  !===================================================================!
  ! Returns whether the blocks and the orders are pipelined over the
  ! images: a chain on a manifold of time alone, one expansion, and as
  ! many images as orders plus one
  !===================================================================!

  function pipelined(this)

    class(discrete_minimand)  , intent(in) :: this
    logical                                :: pipelined

    integer :: order

    order = this % points % expansion % order
    pipelined = this % with_chain .and. this % alone_in_time() .and. order >= 1 &
         & .and. this % points % expansion % num_expansions() == 1 .and. num_images() == order + 1

  end function pipelined

  !===================================================================!
  ! Forms the wavefront in reverse over the blocks and the orders of
  ! the adjoint: image o + 1 forms order o of the multipliers of every
  ! block from the last, one block behind image o. Order o of block b
  ! reads the multipliers of the orders below o at block b from the
  ! images that formed them, and its own order at the block's history
  ! rows from block b + 1, formed before; the reactions of the orders
  ! below enter the design conditions' multipliers. Every image leaves
  ! the multipliers of the other orders zero, for the sum over the
  ! images the sweep takes.
  !
  !      wave       1    2    3    ...
  !      image 1    bB   bB-1 bB-2        order 0
  !      image 2         bB   bB-1        order 1
  !===================================================================!

  subroutine wavefront_adjoint(this, rows_along, tuple, stages, gradient, stage_node, &
       & adjoint, incoming, reaction, gauge, in_design, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discrete_minimand)  , intent(in)           :: this
    type(stencil)             , intent(in)           :: rows_along(:,:)
    real(dp)                  , intent(in)           :: tuple(:,:,:,0:), stages(:,:,:,:,0:)
    real(dp)                  , intent(in)           :: gradient(:,:,0:)
    integer                   , intent(in)           :: stage_node(:,:,:)
    real(dp)                  , intent(inout)        :: adjoint(:,:,:,0:), incoming(:,:,:,0:), reaction(:,:,0:)
    real(dp)                  , intent(inout)        :: gauge(:,:,0:), in_design(:,0:)

    real(dp), allocatable :: mu_co(:,:,:)[:], smu_co(:,:,:,:)[:], reaction_co(:,:,:)[:]
    real(dp), allocatable :: below(:,:,:), stages_below(:,:,:,:)
    type(chain_block)     :: blk
    real(dp), allocatable :: jets(:,:), mu(:,:), x(:)
    logical , allocatable :: gauged(:)
    integer               :: o, me, b, first, last, depth, j, s, stride, ncells, ninst, order, smax

    stride = this % rule % num_components()
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    order  = this % points % expansion % order
    smax   = size(stages, 3)
    me     = this_image()
    o      = me - 1
    gauged = this % gauged_unknowns()

    allocate(mu_co(stride, ncells, ninst)[*], smu_co(stride, ncells, smax, ninst)[*])
    allocate(reaction_co(ncells, size(reaction, 2), 0:order)[*])
    mu_co = 0.0_dp
    smu_co = 0.0_dp
    reaction_co = 0.0_dp
    allocate(below(stride, ncells, ninst), stages_below(stride, ncells, smax, ninst), source=0.0_dp)

    do b = this % schemes % num_blocks(), 1, -1
       call this % block_extent(b, first, last, depth)
       if (o > 0) sync images(me - 1)
       if (verbosity >= 1) print '(a,i0,a,i0,a,i0)', 'wavefront: image ', me, ' forms the adjoint of order ', o, &
            & ' of block ', b
       call this % block_rows(this % schemes % scheme(b), first, last, depth, rows_along, origin, tuple(:, :, :, 0), &
            & stages(:, :, :, :, 0), .true., blk)
       call this % block_inputs(blk)
       s = blk % num_stages
       ! the jets of the state to order o, and the multipliers of the
       ! orders below at the block's own moments, from the images that
       ! formed them
       allocate(jets(size(blk % q), 0:o), mu(size(blk % q), 0:o), source=0.0_dp)
       jets(:, 0) = blk % q
       do j = 1, o
          call blk % from_points(EVERY_MOMENT, origin, tuple(:, :, :, j), jets(:, j), stages(:, :, :, :, j))
          below(:, :, first + depth:last) = mu_co(:, :, first + depth:last)[j]
          if (s > 0) stages_below(:, :, 1:s, first + 1:last) = smu_co(:, :, 1:s, first + 1:last)[j]
          call blk % from_points(OWN_MOMENTS, origin, below, mu(:, j - 1), stages_below)
          reaction(:, :, j - 1) = reaction_co(:, :, j - 1)[j]
       end do
       call this % adjoint_order(origin, blk, o, 1, jets, mu(:, 0:max(o - 1, 0)), gradient, stage_node, incoming, x, by=by)
       mu(:, o) = x
       call blk % to_points(OWN_MOMENTS, origin, x, below, stages_below)
       mu_co(:, :, first + depth:last) = below(:, :, first + depth:last)
       if (s > 0) smu_co(:, :, 1:s, first + 1:last) = stages_below(:, :, 1:s, first + 1:last)
       call this % multipliers_of_order(blk, o, 1, gauged, jets, mu, adjoint, gauge, reaction, in_design)
       reaction_co(:, :, o) = reaction(:, :, o)
       deallocate(jets, mu, x)
       if (me < num_images()) sync images(me + 1)
    end do
    ! the reactions of the other orders, read from the other images,
    ! left to the sum
    do j = 0, order
       if (j /= o) reaction(:, :, j) = 0.0_dp
    end do
    sync all

  end subroutine wavefront_adjoint

  !===================================================================!
  ! Solves one block's adjoint, at order zero and then order by order
  ! along each expansion: the transposed linear system A^T mu = rhs at
  ! the block's solution, A the block's jacobian.
  !
  !      rhs at the block's    -dJ there (its o-th derivative along the
  !        own instants        expansion at order o), plus the
  !                            multipliers the later blocks passed to
  !                            the instant, less, above order zero, the
  !                            o-th derivative of the multipliers'
  !                            product with the equations' jacobian,
  !                            their o-th derivative left out
  !      rhs at the history    zero
  !        instants
  !
  !      mu at the row of an   the equation's multiplier at the instant
  !        equation
  !      mu at a history row   passed to the block that determines the
  !                            instant
  !      mu at the fixed row   the condition's multiplier, the reaction
  !        of a face condition
  !
  ! The block's rows' partial derivatives in each design coordinate,
  ! each times its multiplier and differentiated along the coordinate
  ! of the expansion, are subtracted from the design conditions'
  ! multipliers.
  !===================================================================!

  subroutine adjoint_block(this, scheme, first, last, depth, rows_along, lb, tuple, stages, gradient, &
       & stage_node, adjoint, incoming, reaction, gauge, in_design, by)
    type(discrete_minimizer), intent(in), optional :: by

    class(discrete_minimand)  , intent(in)    :: this
    type(family)              , intent(in)    :: scheme
    integer                   , intent(in)    :: first, last, depth
    type(stencil)             , intent(in)    :: rows_along(:,:)
    type(lower_bounds)        , intent(in)    :: lb
    real(dp)                  , intent(in)    :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    real(dp)                  , intent(in)    :: gradient(:,lb % node:,0:)
    integer                   , intent(in)    :: stage_node(lb % stage:,:,:)
    real(dp)                  , intent(inout) :: adjoint(:,:,:,0:), incoming(:,:,lb % instant:,0:), reaction(:,:,0:)
    real(dp)                  , intent(inout) :: gauge(:,:,0:), in_design(:,0:)

    type(chain_block) :: blk

    if (verbosity >= 1) then
       print '(a,a,a,i0,a,i0,a,es12.4,a,es12.4)', 'adjoint  ', trim(scheme % name()), '  instants ', &
            & first + depth, '..', last, '  t = ', this % points % instant(first + depth), ' .. ', &
            & this % points % instant(last)
    end if
    call this % block_rows(scheme, first, last, depth, rows_along, lb, tuple(:, :, :, 0), stages(:, :, :, :, 0), &
         & .true., blk)
    call this % adjoint_rows(blk, lb, tuple, stages, gradient, stage_node, adjoint, incoming, reaction, gauge, &
         & in_design, by=by)

  end subroutine adjoint_block

  !===================================================================!
  ! Solves the adjoint of one system of rows, a block's or the point
  ! manifold's, which has one moment, no history and no stages, as
  ! adjoint_block states it: column zero once, with the first
  ! expansion, then the columns above it expansion by expansion
  !
  !      expansion 1        orders 0, 1, ..., order
  !      expansion d > 1    orders 1, ..., order, column zero shared
  !===================================================================!

  subroutine adjoint_rows(this, blk, lb, tuple, stages, gradient, stage_node, adjoint, incoming, reaction, gauge, &
       & in_design, by)
    type(discrete_minimizer), intent(in), optional :: by

    class(discrete_minimand)  , intent(in)    :: this
    type(chain_block)         , intent(inout) :: blk
    type(lower_bounds)        , intent(in)    :: lb
    real(dp)                  , intent(in)    :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    real(dp)                  , intent(in)    :: gradient(:,lb % node:,0:)
    integer                   , intent(in)    :: stage_node(lb % stage:,:,:)
    real(dp)                  , intent(inout) :: adjoint(:,:,:,0:), incoming(:,:,lb % instant:,0:), reaction(:,:,0:)
    real(dp)                  , intent(inout) :: gauge(:,:,0:), in_design(:,0:)

    real(dp), allocatable :: mu(:,:,:), x(:), jets(:,:,:)
    logical , allocatable :: gauged(:)
    integer               :: o, order, d, nd, column

    order = this % points % expansion % order
    nd    = max(1, this % points % expansion % num_expansions())

    ! the jets of the state along each expansion at every unknown of
    ! the block: at the instants and at the stages, from the columns
    ! of the expansion
    allocate(jets(size(blk % q), 0:order, nd), mu(size(blk % q), 0:order, nd), source=0.0_dp)
    do d = 1, nd
       jets(:, 0, d) = blk % q
       do o = 1, order
          column = this % points % expansion % column(d, o)
          call blk % from_points(EVERY_MOMENT, lb, tuple(:, :, :, column), jets(:, o, d), stages(:, :, :, :, column))
       end do
    end do
    gauged = this % gauged_unknowns()
    call this % block_inputs(blk)

    ! column zero once, with the first expansion; the columns above it
    ! expansion by expansion
    do d = 1, nd
       do o = merge(1, 0, d > 1), order
          if (o > 0 .and. .not. this % expansion_owned(d)) cycle
          call this % adjoint_order(lb, blk, o, d, jets(:, 0:o, d), mu(:, 0:max(o - 1, 0), d), gradient, stage_node, &
               & incoming, x, by=by)
          if (o == 0) then
             mu(:, 0, :) = spread(x, 2, nd)
          else
             mu(:, o, d) = x
          end if
          deallocate(x)
       end do
    end do

    do d = 1, nd
       do o = merge(1, 0, d > 1), order
          if (o > 0 .and. .not. this % expansion_owned(d)) cycle
          call this % multipliers_of_order(blk, o, d, gauged, jets(:, 0:o, d), mu(:, 0:o, d), adjoint, gauge, &
               & reaction, in_design)
       end do
    end do

  end subroutine adjoint_rows

  !===================================================================!
  ! Returns the unknowns a gauge replaces the first cell's row of:
  ! those a condition on the time factor integrates
  !===================================================================!

  function gauged_unknowns(this) result(gauged)

    class(discrete_minimand)  , intent(in) :: this
    logical, allocatable                   :: gauged(:)

    integer :: i, j

    allocate(gauged(this % manifold % num_unknowns), source=.false.)
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_factor()) cycle
       do i = 1, size(this % condition(j) % equation)
          gauged(this % condition(j) % equation(i) % index(1)) = .true.
       end do
    end do

  end function gauged_unknowns

  !===================================================================!
  ! Returns the right side of one order of the adjoint of a block, the
  ! o-th derivative along the expansion d: the objective's differential
  ! of order o at the block's nodes, the multipliers passed in from the
  ! block ahead at the block's own instants, and, above order zero, the
  ! derivatives of the transposed products with the multipliers of the
  ! orders below
  !
  !      at instant k, cell c   -dJ/dq there, plus the multipliers
  !                             passed in
  !      at a stage             -dJ/dq at its quadrature node
  !      projected              the differential at the sites, returned
  !                             to the nodes by the transpose of the
  !                             basis that formed the sites' jets
  !===================================================================!

  subroutine adjoint_right_side_of(this, lb, blk, o, d, jets, mu, gradient, stage_node, incoming, rhs)

    class(discrete_minimand)  , intent(in)    :: this
    type(lower_bounds)        , intent(in)    :: lb
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    real(dp)                  , intent(in)    :: jets(:,0:), mu(:,0:), gradient(:,lb % node:,0:)
    integer                   , intent(in)    :: stage_node(lb % stage:,:,:)
    real(dp)                  , intent(in)    :: incoming(:,:,lb % instant:,0:)
    real(dp), allocatable     , intent(out)   :: rhs(:)

    integer              :: stride, n, k, c, i, base, unknowns, column, nsites, site
    integer, allocatable :: formed(:,:)

    stride   = blk % rows % stride()
    n        = blk % last - blk % first + 1
    unknowns = size(blk % q)
    column   = this % points % expansion % column(d, o)
    allocate(rhs(unknowns), source=0.0_dp)
    if (allocated(this % elements)) then
       ! projected: the differential at the sites, returned to the
       ! nodes by the transpose of the basis that formed the sites' jets
       nsites = this % elements % num_cells() * this % elements % num_quadrature_points()
       call this % formed_components(formed)
       do k = blk % depth + 1, n
          do c = 1, blk % num_cells
             base = blk % tuple_at(blk % instant_moment(k), c)
             rhs(base + 1:base + stride) = incoming(:, c, blk % first + k - 1, column)
          end do
          do site = 1, nsites
             call this % site_gradient(formed, site, gradient(:, (blk % first + k - 2) * nsites + site, column), &
                  & blk, blk % instant_moment(k), rhs)
          end do
       end do
       do k = max(1, blk % depth), n - 1
          do i = 1, blk % num_stages
             do site = 1, nsites
                call this % site_gradient(formed, site, gradient(:, stage_node(blk % first + k, i, site), column), &
                     & blk, blk % stage_moment(k, i), rhs)
             end do
          end do
       end do
    else
       do k = blk % depth + 1, n
          do c = 1, blk % num_cells
             base = blk % tuple_at(blk % instant_moment(k), c)
             rhs(base + 1:base + stride) = -gradient(1:stride, this % points % point_of(blk % first + k - 1, c), &
                  & column) + incoming(:, c, blk % first + k - 1, column)
          end do
       end do
       ! the objective's differential at the stages, the seeds of the
       ! stage quadrature, added to the instant's where the last stage
       ! is the instant ahead
       do k = max(1, blk % depth), n - 1
          do i = 1, blk % num_stages
             do c = 1, blk % num_cells
                base = blk % tuple_at(blk % stage_moment(k, i), c)
                rhs(base + 1:base + stride) = rhs(base + 1:base + stride) &
                     & - gradient(1:stride, stage_node(blk % first + k, i, c), column)
             end do
          end do
       end do
    end if
    if (o > 0) call adjoint_source(blk % rows, jets, mu(:, 0:o - 1), o, this % points % expansion % values(), &
         & this % points % expansion % seed(d), blk % owner, this % divides_points(), rhs, &
         & point_time_rates(blk, this % points, d))
    if (o > 0) call time_source(blk, d, o, mu(:, 0:o - 1), rhs, transposed=.true.)

  end subroutine adjoint_right_side_of

  !===================================================================!
  ! Solves one order of the adjoint of a block: the o-th derivative
  ! along the expansion d of the multipliers of the block's rows, x,
  ! the solution of the transposed system A^T x = rhs; the multipliers
  ! at the block's history rows are passed to the blocks that determine
  ! those instants
  !===================================================================!

  subroutine adjoint_order(this, lb, blk, o, d, jets, mu, gradient, stage_node, incoming, x, by)
    type(discrete_minimizer), intent(in), optional :: by

    class(discrete_minimand)  , intent(in)    :: this
    type(lower_bounds)        , intent(in)    :: lb
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    real(dp)                  , intent(in)    :: jets(:,0:), mu(:,0:), gradient(:,lb % node:,0:)
    integer                   , intent(in)    :: stage_node(lb % stage:,:,:)
    real(dp)                  , intent(inout) :: incoming(:,:,lb % instant:,0:)
    real(dp), allocatable     , intent(out)   :: x(:)

    type(residual_operator) :: lin
    real(dp), allocatable   :: rhs(:)
    integer                 :: stride, k, c, base, unknowns, column

    stride   = blk % rows % stride()
    unknowns = size(blk % q)
    column   = this % points % expansion % column(d, o)
    if (verbosity >= 1 .and. o > 0) print '(a,i0,a,i0)', 'adjoint expansion ', d, ' along the design, order ', o
    call this % adjoint_right_side_of(lb, blk, o, d, jets, mu, gradient, stage_node, incoming, rhs)
    lin = blk % rows % linearize(blk % rows % unknown_graph(), blk % rows % bind(blk % inputs), rhs, &
         & transposed=.true., version_number=blk % rows % version())
    allocate(x(unknowns), source=0.0_dp)
    call this % solved(lin, blk, x, by=by)
    do k = 1, blk % depth
       do c = 1, blk % num_cells
          base = blk % tuple_at(blk % instant_moment(k), c)
          incoming(:, c, blk % first + k - 1, column) = incoming(:, c, blk % first + k - 1, column) &
               & + x(base + 1:base + stride)
       end do
    end do

  end subroutine adjoint_order

  !===================================================================!
  ! Places the multipliers of order o along the expansion d at the
  ! block's own instants.
  !
  ! The equations'. The multiplier at the equation's row at the instant
  ! and, for a family marching by stages, at the stages of the step
  ! into it; a row the gauge of a time-factor condition replaces, the
  ! first cell's row of the integrated unknown, stores the gauge's
  ! multiplier instead, which is returned as the condition's; the
  ! multiplier at the fixed row of a face condition is the condition's,
  ! the reaction.
  !
  !      adjoint(f, c, k)   mu at f's row of cell c, summed over the
  !                         moments of the step into instant k
  !      gauge(k, g)        the same at the row a condition of time
  !                         alone takes
  !      reaction(c, e)     mu at the face condition's row
  !
  ! The design conditions'. Minus the o-th derivative along the
  ! expansion of the sum over the block's own rows of the multiplier
  ! times the row's partial in the coordinate i: at the equation rows
  ! the partial of the equation, at the fixed rows of the face
  ! conditions minus the derivative of the datum, from the reactions of
  ! the orders to o; the rows along time and space, and the history
  ! rows, which the block does not own, add nothing. The pins of the
  ! instants have their multipliers after the design's.
  !===================================================================!

  subroutine multipliers_of_order(this, blk, o, d, gauged, jets, mu, adjoint, gauge, reaction, in_design)

    class(discrete_minimand)  , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    logical                   , intent(in)    :: gauged(:)
    real(dp)                  , intent(in)    :: jets(:,0:), mu(:,0:)
    real(dp)                  , intent(inout) :: adjoint(:,:,:,0:), gauge(:,:,0:), reaction(:,:,0:)
    real(dp)                  , intent(inout) :: in_design(:,0:)

    ! the orders of a slope from zero: an allocatable assigned the
    ! function's result would have them from one
    real(dp)              :: slope(0:o)
    real(dp), allocatable :: products(:), slopes(:), values(:), seed(:)
    integer , allocatable :: columns(:), target(:,:), row_point(:,:), row_offset(:), field(:), determined(:,:)
    integer , allocatable :: moved(:), determined_degrees(:), face_point(:)
    integer , allocatable :: moments_of_step(:)
    logical , allocatable :: occupied(:)
    real(dp)              :: given
    integer               :: stride, nf, ncells, n, k, c, f, m, j, i, instant, degree, e, g, ni, row, mm, kp
    integer               :: law(3), law_row, q, column, lo, first, last, depth, s
    logical               :: along_time
    integer , allocatable :: equation_row(:), on_face(:)
    real(dp), allocatable :: position(:)
    logical , allocatable :: attributed(:)
    real(dp)              :: tau
    integer               :: node, el_cell, qp, i0, k0, row_field, row_order, kd, l, coefficient
    integer , allocatable :: row_node(:)
    logical , allocatable :: is_fixed(:), traced(:)
    ! the family of an unknown's own chain at the block's last instant
    type(family)          :: own

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    first  = blk % first
    last   = blk % last
    depth  = blk % depth
    s      = blk % num_stages
    n      = last - first + 1
    values = this % points % expansion % values()
    ! an unknown traced at the stages takes the multiplier of its own row, at the instant
    allocate(traced(nf), source=.false.)
    if (allocated(this % unknown_schemes) .and. s > 0) then
       do f = 1, nf
          own       = this % unknown_schemes(f) % family_at(last)
          traced(f) = .not. own % marches_by_stages(this % rule % top_degree(nf) + 1)
       end do
    end if
    ! the row of each equation within a point's tuple: projected, the
    ! row of its value's coefficient
    allocate(equation_row(nf))
    do f = 1, nf
       if (allocated(this % elements)) then
          equation_row(f) = blk % rows % projected % coefficient_row(0, f)
       else
          equation_row(f) = blk % rows % primary(f)
       end if
    end do
    seed   = this % points % expansion % seed(d)
    ni     = size(values)
    ! the column of the order o along the expansion d, and the first
    ! of the expansion's own
    column = this % points % expansion % column(d, o)
    lo     = this % points % expansion % column(d, 1)

    ! the rows the conditions on the faces of the region occupy, and the
    ! physics rows their difference relations moved to: none of their
    ! multipliers is the adjoint of the physics
    allocate(occupied(size(mu, 1)), source=.false.)
    allocate(moved(size(mu, 1)), source=0)
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_space_face()) cycle
       if (allocated(this % elements)) then
          ! projected: the rows of the coefficients the condition fixes at
          ! the nodes on the face
          do i = 1, size(this % condition(j) % equation)
             call this % condition_rows(j, i, row_node, coefficient, f)
             do m = 1, blk % graph % num_factor_vertices(FIRST_FACTOR)
                row = this % fixed_coefficient(j, i, f, coefficient, equation_row, moment_kind(m, blk % first, &
                     & blk % depth, blk % instant_moment, blk % implicit_moment))
                if (row < 0) cycle
                do node = 1, size(row_node)
                   q = blk % tuple_at(m, row_node(node)) + row + 1
                   if (blk % rows % prescribed_row(q)) occupied(q) = .true.
                end do
             end do
          end do
          cycle
       end if
       call this % space_face_placement(j, blk % rows % primary, face_point, target, row_point, row_offset, field, determined)
       do kp = 1, size(face_point)
          do i = 1, size(this % condition(j) % equation)
             if (row_point(i, kp) == 0) cycle
             do m = 1, blk % graph % num_factor_vertices(FIRST_FACTOR)
                row = blk % tuple_at(m, row_point(i, kp)) + row_offset(i) + 1
                if (.not. blk % rows % prescribed_row(row)) cycle
                occupied(row) = .true.
                if (target(i, kp) > 0) occupied(blk % tuple_at(m, target(i, kp)) + blk % rows % primary(field(i)) + 1) = .true.
                if (determined(2, i) > 0 .and. target(i, kp) > 0) moved(row) = blk % tuple_at(m, target(i, kp)) &
                     & + blk % rows % primary(field(i)) + 1
             end do
          end do
       end do
    end do

    do k = depth + 1, n
       do c = 1, ncells
          do f = 1, nf
             adjoint(f, c, first + k - 1, column) = 0.0_dp
             moments_of_step = blk % step_moments(k)
             do mm = 1, size(moments_of_step)
                m = moments_of_step(mm)
                if (c == 1 .and. gauged(f)) cycle
                if (traced(f) .and. mm < size(moments_of_step)) cycle
                row = blk % tuple_at(m, c) + equation_row(f) + 1
                if (occupied(row)) cycle
                adjoint(f, c, first + k - 1, column) = adjoint(f, c, first + k - 1, column) + mu(row, o)
             end do
          end do
       end do
    end do
    ! the multipliers of the representation laws, summed over the
    ! moments of the step into each instant: law k along time of a
    ! field, the family's row of the k-th component it determines, the
    ! initial instant aside, whose rows are the initial data's; law k
    ! along a space coordinate, the difference row of that component,
    ! or where a face condition took it, the row the difference moved to
    e = 0
    do j = 1, size(this % representation)
       do i = 1, size(this % representation(j) % equation)
          e   = e + 1
          law = represented_component(this % representation(j) % equation(i) % graph(1))
          f   = law(1)
          along_time = this % manifold % with_time .and. law(3) == FIRST_COORDINATE
          if (along_time) then
             determined_degrees = pack([(q, q = 0, this % rule % degree_of_field(f))], &
                  & [(q /= blk % rows % primary(f) - this % rule % offset_of_field(f), &
                  &   q = 0, this % rule % degree_of_field(f))])
             law_row = this % rule % offset_of_field(f) + determined_degrees(law(2))
          else
             law_row = this % rule % component_at(law(3), law(2), f)
          end if
          do k = depth + 1, n
             do c = 1, ncells
                adjoint(nf + e, c, first + k - 1, column) = 0.0_dp
                if (along_time .and. first + k - 1 == 1) cycle
                moments_of_step = blk % step_moments(k)
                do mm = 1, size(moments_of_step)
                   m = moments_of_step(mm)
                   row = blk % tuple_at(m, c) + law_row + 1
                   if (moved(row) > 0) row = moved(row)
                   if (occupied(row)) cycle
                   adjoint(nf + e, c, first + k - 1, column) = adjoint(nf + e, c, first + k - 1, column) + mu(row, o)
                end do
             end do
          end do
       end do
    end do
    ! the multipliers that are functions of time alone, summed over the
    ! moments of the step into each instant: of a condition on the time
    ! factor, at its row at the first cell; of a condition on a face of
    ! the region, at the row it occupies where it acts
    g = 0
    do j = 1, size(this % condition)
       if (this % condition(j) % manifold % is_time_factor()) then
          do i = 1, size(this % condition(j) % equation)
             g = g + 1
             f = this % condition(j) % equation(i) % index(1)
             do k = depth + 1, n
                moments_of_step = blk % step_moments(k)
                do mm = 1, size(moments_of_step)
                   m = moments_of_step(mm)
                   row = blk % tuple_at(m, 1) + blk % rows % primary(f) + 1
                   gauge(first + k - 1, g, column) = gauge(first + k - 1, g, column) + mu(row, o)
                end do
             end do
          end do
       else if (this % condition(j) % manifold % is_space_face() .and. allocated(this % elements)) then
          ! projected: the multiplier of the row the condition takes at
          ! the nodes on the face, summed over the nodes; a node on
          ! several faces belongs to the condition stated first. A
          ! natural condition takes no row: its multiplier is the sum
          ! over its loads of the multiplier of each load's row times
          ! the load's partial in the condition (natural_load), a row
          ! another condition takes aside, whose load has no effect.
          if (.not. allocated(attributed)) allocate(attributed(size(mu, 1)), source=.false.)
          do i = 1, size(this % condition(j) % equation)
             g = g + 1
             call this % condition_rows(j, i, row_node, coefficient, f)
             do k = depth + 1, n
                moments_of_step = blk % step_moments(k)
                do mm = 1, size(moments_of_step)
                   m = moments_of_step(mm)
                   if (coefficient < 0) then
                      associate (pr => blk % rows % projected)
                        if (allocated(pr % load_unit)) then
                           if (.not. allocated(is_fixed)) is_fixed = blk % rows % fixed_indicator()
                           do l = 1, size(pr % load_unit)
                              if (pr % load_condition(l) /= j .or. pr % load_equation(l) /= i .or. &
                                   & pr % load_moment(l) /= m) cycle
                              q = blk % rows % at(pr % load_point(l)) + pr % load_row(l) + 1
                              if (is_fixed(q)) cycle
                              gauge(first + k - 1, g, column) = gauge(first + k - 1, g, column) + mu(q, o) * pr % load_unit(l)
                           end do
                        end if
                      end associate
                      cycle
                   end if
                   row = this % fixed_coefficient(j, i, f, coefficient, equation_row, moment_kind(m, first, depth, &
                        & blk % instant_moment, blk % implicit_moment))
                   if (row < 0) cycle
                   do node = 1, size(row_node)
                      q = blk % tuple_at(m, row_node(node)) + row + 1
                      if (.not. blk % rows % prescribed_row(q) .or. attributed(q)) cycle
                      attributed(q) = .true.
                      gauge(first + k - 1, g, column) = gauge(first + k - 1, g, column) + mu(q, o)
                   end do
                end do
             end do
          end do
       else if (this % condition(j) % manifold % is_space_face()) then
          call this % space_face_placement(j, blk % rows % primary, face_point, target, row_point, row_offset, field, determined)
          do i = 1, size(this % condition(j) % equation)
             g = g + 1
             do k = depth + 1, n
                moments_of_step = blk % step_moments(k)
                do mm = 1, size(moments_of_step)
                   m = moments_of_step(mm)
                   do kp = 1, size(face_point)
                      if (row_point(i, kp) == 0) cycle
                      row = blk % tuple_at(m, row_point(i, kp)) + row_offset(i) + 1
                      if (.not. blk % rows % prescribed_row(row)) cycle
                      gauge(first + k - 1, g, column) = gauge(first + k - 1, g, column) + mu(row, o)
                   end do
                end do
             end do
          end do
       end if
    end do
    e = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_face()) cycle
       instant = this % face_instant(this % condition(j) % manifold % face_value)
       do i = 1, size(this % condition(j) % equation)
          e = e + 1
          if (instant < first + depth .or. instant > last) cycle
          m = this % face_row_moment(instant, first, last, depth, blk % instant_moment)
          do c = 1, ncells
             call this % face_relation(this % condition(j) % equation(i), values, &
                  & this % points % position(this % points % point_of(instant, c)), columns, slopes, given, row)
             ! the row the datum takes (placed_order)
             call this % stored_order(row, row_field, row_order)
             row = this % rule % offset_of_field(row_field) + this % placed_order(j, row_field, row_order, &
                  & moment_kind(m, first, depth, blk % instant_moment, blk % implicit_moment))
             reaction(c, e, column) = mu(blk % tuple_at(m, c) + row + 1, o)
          end do
       end do
    end do

    ! the pins of the instants: their multipliers after the design's,
    ! less the o-th derivative along d of the multiplier of each row
    ! along time times the row's partial in the instant, -(dw/dt_a)
    ! times the component it reads
    if (allocated(blk % instant_weight)) then
       ! the expansion's index taken first, outside the subscripts
       g = max(1, d)
       do e = 1, size(blk % time_row)
          do i = 1, size(blk % instant_weight, 2)
             instant = blk % instant_first + i - 1
             if (instant < 1) cycle
             row = size(in_design, 1) - this % points % num_instants() + instant
             slope(0:o) = blk % instant_weight(e, i, 0:o, g)
             in_design(row, column) = in_design(row, column) + mixed_partial( &
                  & symmetric_terms(mu(blk % time_row(e), 0), mu(blk % time_row(e), 1:o), o) &
                  & * symmetric_terms(slope(0), slope(1:o), o) &
                  & * symmetric_terms(jets(blk % time_column(e), 0), jets(blk % time_column(e), 1:o), o))
          end do
       end do
       ! the laws that read the time, at the points' times, which move
       ! with the instants: less the o-th derivative along d of the
       ! multiplier times the partial in the time times the instant's
       ! share of the point's time
       if (allocated(blk % point_time_instant)) then
          products = time_products(blk, jets, mu, o, values, seed, point_time_rates(blk, this % points, d), &
               & this % points % num_instants(), this % divides_points())
          row = size(in_design, 1) - this % points % num_instants()
          in_design(row + 1:, column) = in_design(row + 1:, column) - products
       end if
    end if

    if (.not. this % manifold % with_design) return
    products = design_products(blk % rows, jets, mu, o, values, seed, blk % owner, this % divides_points(), &
         & point_time_rates(blk, this % points, d))
    in_design(1:size(products), column) = in_design(1:size(products), column) - products
    e = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_face()) cycle
       instant = this % face_instant(this % condition(j) % manifold % face_value)
       do i = 1, size(this % condition(j) % equation)
          e = e + 1
          if (instant < first + depth .or. instant > last) cycle
          if (allocated(this % elements)) then
             ! projected: each row of the condition is its integral
             ! against a basis function, and so is the partial of its
             ! datum, weighted by the row's multiplier
             m = this % face_row_moment(instant, first, last, depth, blk % instant_moment)
             associate (el => this % elements)
               do el_cell = 1, el % num_cells()
                  do qp = 1, el % num_quadrature_points()
                     position = this % points % position(this % points % point_of(instant, el % node(1, el_cell)))
                     position(size(position) - el % dimension + 1:) = el % position(:, qp, el_cell)
                     call this % face_relation(this % condition(j) % equation(i), values, position, columns, slopes, &
                          & given, row)
                     call this % stored_order(row, row_field, row_order)
                     row_order = this % placed_order(j, row_field, row_order, &
                          & moment_kind(m, first, depth, blk % instant_moment, blk % implicit_moment))
                     do kd = 1, ni
                        slope = stated_partial_jet(this % condition(j) % equation(i), kd, seed, o, values, position)
                        do i0 = 1, el % num_nodes()
                           do k0 = 0, el % num_coefficients() - 1
                              tau = el % test(0, k0, i0, qp, el_cell)
                              q   = blk % tuple_at(m, el % node(i0, el_cell)) &
                                   & + this % coefficient_component(row_field, k0, row_order) + 1
                              in_design(kd, column) = in_design(kd, column) + product_derivative(mu(q, 0:o), tau * slope)
                           end do
                        end do
                     end do
                  end do
               end do
             end associate
             cycle
          end if
          do c = 1, ncells
             do k = 1, ni
                slope = stated_partial_jet(this % condition(j) % equation(i), k, seed, o, values, &
                     & this % points % position(this % points % point_of(instant, c)))
                ! the row x - h(nu): its partial in nu_k is -dh/dnu_k, and
                ! the product of the row's multiplier with it is
                ! subtracted, as the equation rows' products are
                in_design(k, column) = in_design(k, column) &
                     & + product_derivative([reaction(c, e, 0), reaction(c, e, lo:lo + o - 1)], slope)
             end do
          end do
       end do
    end do

  end subroutine multipliers_of_order

  !===================================================================!
  ! Returns the point manifold as a block: one moment, one cell, no
  ! rows along any coordinate; the equations alone
  !===================================================================!

  subroutine point_rows(this, tuple, blk)

    class(discrete_minimand)  , intent(in)  :: this
    real(dp)                  , intent(in)  :: tuple(:,:,:)
    type(chain_block)         , intent(out) :: blk

    type(stencil)         :: relations
    integer , allocatable :: primary(:)
    integer               :: stride, nf, f

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    allocate(primary(nf))
    do f = 1, nf
       primary(f) = this % rule % offset_of_field(f)
    end do
    relations = stencil([integer ::], [integer ::], [real(dp) ::], spread(0.0_dp, 1, stride), 'no relation')
    if (.not. allocated(this % elements)) then
       blk % rows = residual_operator(relations, this % rule, [0], stride, stride, primary, [integer ::], [real(dp) ::], &
            laws=this % rule_laws, rule_execution=this % rule_execution, rule_linearization=this % rule_linearization, &
            rule_backend=this % rule_backend, rule_partition=this % rule_partition)
    else
       ! The cached laws of an element discretization describe its flux.
       blk % rows = residual_operator(relations, this % rule, [0], stride, stride, primary, [integer ::], [real(dp) ::])
    end if
    blk % q    = tuple(:, 1, 1)
    blk % instant_moment = [1]
    blk % implicit_moment = [.false.]
    blk % graph = product_graph(stored_directed_graph(1, tails=[integer ::], heads=[integer ::]), &
         & stored_directed_graph(1, tails=[integer ::], heads=[integer ::]))

  end subroutine point_rows

  !===================================================================!
  ! Solves one residual_operator by Newton: a direct inner solve on a
  ! point manifold, GMRES preconditioned by block Gauss-Seidel over the
  ! tuples elsewhere. A solve that does not converge stops the program
  ! with the solver's description, or, with converged present, returns
  ! it false.
  !===================================================================!

  subroutine solved(this, rows, blk, q, converged, by)

    type(discrete_minimizer)  , intent(in), optional  :: by

    class(discrete_minimand)  , intent(in)            :: this
    type(residual_operator)   , intent(in)            :: rows
    type(chain_block)         , intent(in)            :: blk
    real(dp)                  , intent(inout)         :: q(:)
    logical                   , intent(out), optional :: converged

    class(minimizer), allocatable :: M_b
    logical                       :: met

    ! the rows solved by the minimizer of by, or by the default they
    ! choose (operation_minimization), on the part of the rows the
    ! owners of their unknowns give this image (owners_of_unknowns)
    call minimizer_of(rows, this % facts(), M_b, by)
    call system_solution(M_b, rows, this % facts(), this % rows_design(rows), q, met, &
         & owners=this % owners_of_unknowns(blk))
    if (present(converged)) then
       converged = met
       return
    end if
    if (.not. met) error stop 'operation_lagrangian: minimize did not converge'

  end subroutine solved

  !===================================================================!
  ! Returns whether the march is of one manifold of time alone, whose
  ! images share its expansions, divide its instants or pipeline its
  ! orders. A join is not: it has no manifold of its own, and the
  ! exchange of each of its blocks gives each image its part.
  !===================================================================!

  logical function alone_in_time(this)

    class(discrete_minimand)  , intent(in) :: this

    alone_in_time = .not. this % manifold % with_space .and. .not. allocated(this % parts)

  end function alone_in_time

  !===================================================================!
  ! Returns whether this image runs the expansion d. On a manifold with
  ! a region the images share the cells, and every expansion runs on
  ! every image over its owned points; so too on one image, and where
  ! two images overlap a scheduled sweep. On a manifold of time alone
  ! there are no cells to share, and the expansions are shared instead:
  ! expansion d runs on image mod(d - 1, images) + 1 alone, its jets
  ! and its multipliers' derivatives summed over the images once at the
  ! end, the other images having left them zero. The expansions never
  ! read each other, so nothing else is exchanged.
  !
  !      time alone, 3 images   expansion   1  2  3  4  5
  !                             image       1  2  3  1  2
  !===================================================================!

  logical function expansion_owned(this, d)

    class(discrete_minimand)  , intent(in) :: this
    integer                   , intent(in) :: d

    expansion_owned = .true.
    if (.not. this % shares_expansions()) return
    expansion_owned = mod(d - 1, num_images()) + 1 == this_image()

  end function expansion_owned

  !===================================================================!
  ! Returns whether the images share the expansions: on a manifold of
  ! time alone (alone_in_time) over several images, which have no cells
  ! to divide, unless two images overlap a scheduled sweep or divide the
  ! instants of a block. Each expansion then runs on one image
  ! (expansion_owned), and a column it forms is zero on the other images
  ! until summed over the images once.
  !===================================================================!

  logical function shares_expansions(this)

    class(discrete_minimand)  , intent(in) :: this

    shares_expansions = num_images() > 1 .and. this % alone_in_time() .and. .not. this % overlapped &
         & .and. .not. this % divides_instants()

  end function shares_expansions

  !===================================================================!
  ! Returns whether the images divide the instants of a block among
  ! them: on a manifold of time alone (alone_in_time) over several
  ! images, unless two images overlap a scheduled sweep or the images
  ! pipeline the orders of an expansion (pipelined), where a block has
  ! an own instant for every image at least. Each image then owns the
  ! rows of its own instants, and solves them where the block's
  ! minimizer solves a part (operation_minimization); every image solves
  ! every block together. A block of fewer instants every image solves
  ! whole. With blk, whether the images divide the instants of that
  ! block.
  !
  !      two images, blocks of 1, 1 and 35 own instants
  !                             the third block divided, 18 and 17
  !===================================================================!

  logical function divides_instants(this, blk)

    class(discrete_minimand)  , intent(in)           :: this
    type(chain_block)         , intent(in), optional :: blk

    integer :: b, first, last, depth

    divides_instants = num_images() > 1 .and. this % alone_in_time() .and. .not. this % overlapped &
         & .and. this % with_chain .and. .not. this % pipelined()
    if (.not. divides_instants) return
    if (present(blk)) then
       divides_instants = blk % last - blk % first + 1 - blk % depth >= num_images()
       return
    end if
    divides_instants = .false.
    do b = 1, this % schemes % num_blocks()
       call this % block_extent(b, first, last, depth)
       divides_instants = divides_instants .or. last - first + 1 - depth >= num_images()
    end do

  end function divides_instants

  !===================================================================!
  ! Returns the owner of every point of a block: its cell's, the cell
  ! of a point read off the block's graph
  !===================================================================!

  function point_owners(this, blk) result(owner)

    class(discrete_minimand)  , intent(in) :: this
    type(chain_block)         , intent(in) :: blk
    integer, allocatable                   :: owner(:)

    integer, allocatable :: cell_owner(:)
    integer              :: p

    cell_owner = this % cell_owners()
    allocate(owner(blk % graph % num_vertices()))
    do p = 1, size(owner)
       owner(p) = cell_owner(blk % graph % member(SECOND_FACTOR, p))
    end do

  end function point_owners

  !===================================================================!
  ! Returns the owner of every unknown of a block, the image whose part
  ! of the block's rows solves it, by its point read off the block's
  ! graph:
  !
  !      a region, over several   its cell's image, the cells divided
  !      images                   by the partitioner's breadth-first
  !                               rule on the mesh, each part connected
  !      instants divided         its moment's image, the block's own
  !      (divides_instants)       moments divided by the partitioner's
  !                               linear rule, each part consecutive,
  !                               the history with the first
  !      a join                   the image of the first of its parts
  !                               that adds a row into it (part_owners),
  !                               the parts divided among the images
  !      otherwise                this image: each image solves the
  !                               whole block
  !
  ! The line of an open line, and of a law projected on the cells of a
  ! line, is one block of the sweeps, which a cut would divide: its
  ! block every image solves whole. An unknown at no point stops the
  ! program.
  !===================================================================!

  function owners_of_unknowns(this, blk) result(owner)

    class(discrete_minimand)  , intent(in) :: this
    type(chain_block)         , intent(in) :: blk
    integer, allocatable                   :: owner(:)

    type(linear_partitioner) :: cut
    integer, allocatable :: point_owner(:), cell_owner(:), moment_owner(:), own_owner(:)
    integer              :: p, at, stride, history

    ! a join, by its parts
    if (allocated(this % parts)) then
       owner = blk % rows % part_owners()
       return
    end if
    allocate(point_owner(blk % graph % num_vertices()), source=this_image())
    if (num_images() > 1 .and. this % manifold % with_space .and. .not. this % whole_line()) then
       cell_owner = this % cell_owners()
       do p = 1, size(point_owner)
          point_owner(p) = cell_owner(blk % graph % member(SECOND_FACTOR, p))
       end do
    else if (this % divides_instants(blk)) then
       history = 0
       if (blk % depth > 0) history = blk % instant_moment(blk % depth)
       cut = linear_partitioner(num_images())
       call cut % assign_owners(stored_directed_graph(blk % graph % num_factor_vertices(FIRST_FACTOR) - history, &
            & tails=[integer ::], heads=[integer ::]), own_owner)
       moment_owner = [spread(1, 1, history), own_owner]
       do p = 1, size(point_owner)
          point_owner(p) = moment_owner(blk % graph % member(FIRST_FACTOR, p))
       end do
    end if
    stride = blk % rows % stride()
    allocate(owner(size(blk % q)), source=0)
    do p = 1, size(blk % rows % at)
       at = blk % rows % at(p)
       owner(at + 1:at + stride) = point_owner(p)
    end do
    if (any(owner == 0)) then
       error stop 'operation_lagrangian: an unknown of the block lies at no point of the manifold'
    end if

  end function owners_of_unknowns

  !===================================================================!
  ! Sets the estimate's derivatives along time at its instants, those
  ! of the parabola through its values at three instants about each:
  ! the first and the second derivative of every field, of its value's
  ! coefficient; above the second, none. A march begun from the instant
  ! before (continued) begins its first instant from them, where the
  ! initial data state the rates, rather than from zero rates, which a
  ! law quadratic in them reaches by a damped iteration. tuple(:, :, k)
  ! is the instant first + k - 1.
  !===================================================================!

  subroutine estimated_rates(this, tuple, first)

    class(discrete_minimand)  , intent(in)    :: this
    real(dp)                  , intent(inout) :: tuple(:,:,:)
    integer                   , intent(in)    :: first

    real(dp) :: s(3), w1(3), w2(3), tk
    integer  :: n, k, j, f, o, i

    n = size(tuple, 3)
    if (n < 3) return
    do k = 1, n
       j  = min(max(k - 1, 1), n - 2)
       s  = [(this % points % instant(first + j + i - 1), i = 0, 2)]
       tk = this % points % instant(first + k - 1)
       w1 = [((tk - s(2)) + (tk - s(3))) / ((s(1) - s(2)) * (s(1) - s(3))), &
            & ((tk - s(1)) + (tk - s(3))) / ((s(2) - s(1)) * (s(2) - s(3))), &
            & ((tk - s(1)) + (tk - s(2))) / ((s(3) - s(1)) * (s(3) - s(2)))]
       w2 = [2.0_dp / ((s(1) - s(2)) * (s(1) - s(3))), 2.0_dp / ((s(2) - s(1)) * (s(2) - s(3))), &
            & 2.0_dp / ((s(3) - s(1)) * (s(3) - s(2)))]
       do f = 1, this % manifold % num_unknowns
          o = this % rule % offset_of_field(f)
          if (this % rule % degree_of_field(f) >= 1) tuple(o + 2, :, k) = matmul(tuple(o + 1, :, j:j + 2), w1)
          if (this % rule % degree_of_field(f) >= 2) tuple(o + 3, :, k) = matmul(tuple(o + 1, :, j:j + 2), w2)
       end do
    end do

  end subroutine estimated_rates


  !===================================================================!
  ! Extrapolates a tuple, the last instant of the history, along time to
  ! the instant at, each unknown by the start the discretization states,
  ! start for an unknown of time alone and start_of_space for a field
  ! of space, of the field or of each coefficient of the basis of a
  ! projection:
  !
  !      START_HISTORY      every component, the value, each rate and a
  !                         reaction, the polynomial through its values
  !                         at the instants of the history given
  !                         x(at) = sum_j x(t_j) prod_{i /= j} (at - t_i) / (t_j - t_i)
  !      START_TAYLOR       of the second degree at least, the value and
  !                         each rate below the top the Taylor polynomial
  !                         at h = at - t_last of the derivatives above
  !                         it, the top not read
  !                         q^(j)(t + h) = q^(j) + h q^(j+1) + h^2/2 q^(j+2) + ...
  !      START_TAYLOR_TOP   the same, the top derivative read
  !      START_COPY         unchanged
  !
  ! The defaults are those measured fastest. Of the unknowns of time
  ! alone, the history: no component is read from another, and the
  ! scheme's relations between the rates begin at the history's own
  ! consistency, where Taylor left the rotor's velocities and
  ! accelerations, unknowns of the first degree each, as at the last
  ! instant; the rigid rotor of 360 steps took 1086 Newton steps where
  ! Taylor took 2347, and the march of the rotor of four beams by
  ! splines in 12 steps 3.3 s where it took 4.9 s, reading the top
  ! derivative or not alike. Of the fields of space, the copy: on that
  ! rotor the history, linear or quadratic, left the first residual of
  ! every block as the copy did to four digits, and its Newton steps
  ! the same; on the beam of case 8 on its hub, Taylor's stiff modes'
  ! rates times h and their stiffness began Newton at six times the
  ! residual of the copy, and Taylor reading the top derivative began
  ! it 1e4 times further from the solution than the copy, the top
  ! derivative at the instant ahead of a step the law's alone.
  !===================================================================!

  !===================================================================!
  ! Whether a block of a continued march starts from its history: a
  ! history beyond the first instant of the march. The first instant
  ! bears the initial data, which take the rows of some of its
  ! unknowns, the multipliers of a mechanism's positions and velocities
  ! there: its components solve those rows and not the laws of the
  ! moments after it, so that the history is read after it, and a
  ! block whose history is the first instant alone starts from the
  ! estimate. Begun from the first instant's copy, the rotor's dirk(2)
  ! start took 56 Newton steps at a factor of 1/64, its first step of
  ! 3.3e3 against a residual of 20; from the estimate 5 full steps.
  !
  ! A history written by another family starts the block from the
  ! estimate too. The multipliers that correct a mechanism's rates to
  ! its conditions on velocities and accelerations take up the error
  ! of the family in those rates, so that their values are its own:
  ! the rotor's norm_nu of a body was 1078 at the last instant of
  ! bdf(2) and -3718 at the next instant under dirk(2). Begun from the
  ! copy of bdf(2), the first step of dirk(2) took 22 to 39 Newton
  ! steps in the three maneuvers of the rotor and 168 in hover, its
  ! first step 1.8e5 along that multiplier against a residual of zero
  ! there; from the estimate 10 to 13, its functionals the same to ten
  ! digits.
  !
  !      history                          start
  !      none                             the estimate
  !      instant 1                        the estimate
  !      1 .. k, k > 1, another family    the estimate
  !      1 .. k, k > 1, the same family   instants 2 .. k, extrapolated
  !===================================================================!

  logical function continues_history(this, scheme, first, depth)

    class(discrete_minimand), intent(in) :: this
    type(family)            , intent(in) :: scheme
    integer                 , intent(in) :: first, depth

    continues_history = this % continued .and. depth > 0 .and. first + depth - 1 > 1
    if (continues_history) continues_history = this % schemes % family_at(first + depth - 1) == scheme

  end function continues_history

  subroutine extrapolated(this, history, times, at, tuple)

    class(discrete_minimand), intent(in)    :: this
    real(dp)                , intent(in)    :: history(:,:,:), times(:), at
    real(dp)                , intent(inout) :: tuple(:,:)

    real(dp)             :: w(size(times)), h
    integer, allocatable :: chain(:)
    integer              :: f, k, a, top, nk, j, i, rule

    do j = 1, size(times)
       w(j) = 1.0_dp
       do i = 1, size(times)
          if (i /= j) w(j) = w(j) * (at - times(i)) / (times(j) - times(i))
       end do
    end do
    h  = at - times(size(times))
    nk = 1
    if (allocated(this % elements)) nk = this % elements % num_coefficients()
    do f = 1, this % manifold % num_unknowns
       top  = this % rule % degree_of_field(f)
       rule = this % start
       if (this % manifold % with_space .and. .not. this % manifold % of_time_alone(f)) rule = this % start_of_space
       if (rule == START_COPY) cycle
       if (rule /= START_HISTORY .and. top < 2) cycle
       do k = 0, nk - 1
          if (allocated(this % elements)) then
             chain = [(this % coefficient_component(f, k, a) + 1, a = 0, top)]
          else
             chain = [(this % rule % offset_of_field(f) + a + 1, a = 0, top)]
          end if
          select case (rule)
          case (START_HISTORY)
             do a = 1, size(chain)
                tuple(chain(a), :) = matmul(history(chain(a), :, :), w)
             end do
          case (START_TAYLOR)
             call taylor(chain(1:top))
          case (START_TAYLOR_TOP)
             call taylor(chain)
          end select
       end do
    end do

  contains

    !-----------------------------------------------------------------!
    ! Sets the components of the chain, from the value up, each the
    ! sum of those above it times h^i / i!
    !
    !      q^(j) <- q^(j) + h q^(j+1) + h^2/2! q^(j+2) + ...
    !-----------------------------------------------------------------!

    subroutine taylor(chain)

      integer, intent(in) :: chain(0:)
      real(dp)            :: term(size(tuple, 2)), factor
      integer             :: j, i

      do j = 0, ubound(chain, 1) - 1
         term   = tuple(chain(j), :)
         factor = 1.0_dp
         do i = j + 1, ubound(chain, 1)
            factor = factor * h / real(i - j, dp)
            term   = term + factor * tuple(chain(i), :)
         end do
         tuple(chain(j), :) = term
      end do

    end subroutine taylor

  end subroutine extrapolated

  !===================================================================!
  ! Returns the chain of the enrichment: each family of the residual's
  ! chain one order higher (enrichment), except where the enriched
  ! family of a block would read history before the first instant
  ! (bdf(p + 1) from block p + 1), which keeps the residual's own
  ! family, the error of its steps not estimated. A family of one step
  ! of the higher order in its place, the tabulated DIRK, is singular
  ! on the rotor's joints, whose conditions it meets at its stages
  ! alone.
  !===================================================================!

  function chain_of_enrichment(this) result(schemes)

    class(discrete_minimand)  , intent(in) :: this
    type(chain)                            :: schemes

    type(discrete_minimand)   :: enriched
    integer                   :: b, first, last, depth

    schemes = enrichment(this % schemes)
    enriched = this
    enriched % schemes = schemes
    do b = 1, schemes % num_blocks()
       call enriched % block_extent(b, first, last, depth)
       if (first < 1) schemes % scheme(b) = this % schemes % scheme(b)
    end do

  end function chain_of_enrichment

  !===================================================================!
  ! Returns the disagreement along time of a solution Q with the
  ! enrichment of the residual's chain (the same Lagrangian on the
  ! solution's instants and design, its chain the chain of the
  ! enrichment, marked +): the estimate of the error of the objective,
  !
  !    J+(Q+) - J(Q) ~ eta = J+(P Q) - J(Q) + mu+ . R+(P Q),
  !
  ! to second order in the error, mu+ the reverse sweep of R+ at P Q,
  ! A^T mu+ = -dJ+, the convention L = J + mu . R of every sweep. P Q
  ! is the solution's tuple at every instant; a staged block of the
  ! enrichment takes the stages of its steps solved from the solution's
  ! instants behind it, so that its stage rows are met and R+ is, at
  ! the rows of its instants, the local error of a step from the
  ! solution.
  !
  !      a row's product mu+ R+       to the point of its moment
  !      a stage's product            to the instant its step reaches
  !      the objective over a step,   to the instant the step reaches
  !        the enrichment's rule at
  !        P Q less the step's own
  !        rule at Q
  !
  ! One contribution per point, summing to eta; under a projection on
  ! the cells, to the point of the first node of each element. For a
  ! smooth maximum S = m + log(I) / rho the parts of I by the two
  ! rules, each over rho I of its own, are scaled to the difference of
  ! the two values, S+ - S. A difference node by node would set against
  ! each other the weights two rules divide between neighbouring
  ! instants.
  !
  ! With a chain given in place of the enrichment, + is that chain on
  ! the same instants, and the contribution of a step is the change of
  ! J_h were that step's family replaced by the chain's there: J_h(+) -
  ! J_h, the first-order change in each step's family, and with it the
  ! error of the chain's family at the step, (J - J_h) less the
  ! contribution. Invalid input: a residual without a chain or an
  ! objective, an inequality on a functional of the state, a solution
  ! on another manifold or stored over checkpoints, a chain of other
  ! blocks or one whose block would read history before the first
  ! instant.
  !===================================================================!

  function time_disagreement(this, solution, schemes, derivative, by) result(contribution)

    type(discrete_minimizer)  , intent(in), optional  :: by

    class(discrete_minimand)  , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: solution
    type(chain)               , intent(in), optional  :: schemes
    real(dp), allocatable     , intent(out), optional :: derivative(:,:)
    real(dp), allocatable                             :: contribution(:)

    type(discrete_minimand)   :: base, plus
    type(discrete_field) :: state, replay, value_field, value_plus
    type(chain_block) :: blk
    type(stencil), allocatable :: rows_along(:,:)
    real(dp), allocatable :: coarse(:,:,:,:), tuple(:,:,:,:), stages(:,:,:,:,:), zeros(:,:,:,:,:)
    real(dp), allocatable :: value(:,:), total(:), gradient(:,:,:), partial(:,:), density(:), term(:), term_plus(:)
    real(dp), allocatable :: adjoint(:,:,:,:), incoming(:,:,:,:), reaction(:,:,:), gauge(:,:,:), in_design(:,:)
    real(dp), allocatable :: jets(:,:), mu(:,:), x(:), y(:), density_jet(:,:), term_column(:), x1(:), y1(:), b1(:)
    real(dp), allocatable :: jacobian_weight(:)
    integer , allocatable :: stage_node(:,:,:), base_node(:,:,:), jacobian_row(:), jacobian_column(:), row_point(:)
    type(many_to_one) :: points_of_rows, rows_of_entries
    character(len=32), allocatable :: names(:)
    integer :: stride, nf, ncells, ninst, npts, ncol, nd, nb, b, first, last, depth, k, c, f, top, r, m, width
    integer :: d, column
    logical :: face, expanding, jacobian_defined
    real(dp) :: growth
    character(len=250) :: message

    if (.not. (this % with_chain .and. allocated(this % objective))) then
       error stop 'operation_lagrangian: the disagreement along time compares a chain with its enrichment through &
            &the objective; the residual has no chain or no objective'
    end if
    ! its derivative along each expansion, of order one: the
    ! enrichment's stages solved with their derivatives, the objective's
    ! density's derivatives at the nodes, and the rows' products' by the
    ! product rule, the multipliers' derivative by the adjoint of order
    ! one and the rows' at P Q by A x - b, x the state's derivative and b
    ! the expansion's right side
    expanding = present(derivative)
    if (expanding) then
       if (this % points % expansion % order < 1) then
          error stop 'operation_lagrangian: the derivative of the disagreement is read along an expansion of order &
               &one at least'
       end if
       if (this % objective % weight > 0.0_dp) then
          error stop 'operation_lagrangian: the derivative of the disagreement is formed for an integral objective'
       end if
    end if
    if (allocated(this % functional_weight)) then
       if (any(this % functional_weight /= 0.0_dp)) then
          error stop 'operation_lagrangian: the disagreement along time reads the objective alone; an inequality on &
               &a functional of the state enters it'
       end if
    end if
    if (allocated(solution % objective_value)) then
       error stop 'operation_lagrangian: the disagreement along time reads the stages of the solution''s steps, &
            &which a solution stored over checkpoints does not retain'
    end if

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    base = this
    ! the instants and the design are the solution's
    select type (on => solution % on)
    type is (discrete_manifold)
       if (.not. on % identity % matches(this % points % identity)) then
          error stop 'operation_lagrangian: the solution is a field on another manifold than the residual''s'
       end if
       base % points = on
    class default
       error stop 'operation_lagrangian: the disagreement along time reads a solution at the points of a manifold'
    end select
    plus = base
    if (present(schemes)) then
       if (schemes % num_blocks() /= base % schemes % num_blocks()) then
          error stop 'operation_lagrangian: the chain the solution is compared with has the blocks of the residual''s'
       end if
       plus % schemes = schemes
    else
       plus % schemes = base % chain_of_enrichment()
    end if

    ncells = plus % points % num_cells()
    ninst  = plus % points % num_instants()
    npts   = plus % points % num_points()
    ncol   = plus % points % expansion % num_columns()
    nd     = plus % rule % top_degree(nf) + 1
    nb     = plus % schemes % num_blocks()
    width  = stride * ncells

    ! the solution's tuple at every instant and cell, in every column
    allocate(coarse(stride, ncells, ninst, 0:ncol - 1))
    do k = 1, ninst
       do c = 1, ncells
          coarse(:, c, k, :) = solution % jet(1:stride, plus % points % point_of(k, c), 1:ncol)
       end do
    end do
    rows_along = plus % space_rows()

    ! the stages of each staged block of the enrichment, solved from the
    ! solution's instants behind it, the block's own instants then
    ! returned to the solution's
    top = 1
    do b = 1, nb
       top = max(top, plus % schemes % scheme(b) % num_stages())
       call plus % block_extent(b, first, last, depth)
       if (first < 1) then
          write(message,'(a,i0,a,i0,a,i0)') 'operation_lagrangian: block ', b, ' of the enrichment reads ', depth, &
               & ' instants of history before instant ', first + depth
          error stop trim(message)
       end if
    end do
    allocate(stages(stride, ncells, top, ninst, 0:ncol - 1), source=0.0_dp)
    tuple = coarse
    do b = 1, nb
       if (.not. plus % schemes % scheme(b) % marches_by_stages(nd)) cycle
       call plus % block_extent(b, first, last, depth)
       call plus % solve_block(plus % schemes % scheme(b), first, last, depth, rows_along, origin, tuple, stages, &
            & expand=expanding, by=by)
       tuple(:, :, first + depth:last, :) = coarse(:, :, first + depth:last, :)
    end do
    ! the stages' columns of an expansion another image owns, left zero
    ! by the solves: summed over the images, every image has each
    if (expanding .and. plus % shares_expansions()) then
       call columns_above_summed(stages, size(stages), ncol, over=plus % over_images)
    end if

    ! P Q, its nodes by the enrichment's quadrature
    allocate(value(npts, nf))
    do k = 1, ninst
       do c = 1, ncells
          do f = 1, nf
             value(plus % points % point_of(k, c), f) = coarse(plus % rule % offset_of_field(f) + 1, c, k, 0)
          end do
       end do
    end do
    allocate(names(nf))
    names = plus % manifold % unknown_name(1:nf)
    state = discrete_field(plus % points, value, names)
    allocate(state % jet(stride, npts, ncol))
    do k = 1, ninst
       do c = 1, ncells
          state % jet(:, plus % points % point_of(k, c), :) = coarse(:, c, k, :)
       end do
    end do
    state % slot = [(plus % rule % offset_of_field(f) + 1, f = 1, nf)]
    state % rule = plus % rule
    replay = state
    call plus % quadrature_nodes(origin, coarse, stages, state, stage_node)

    ! the objective over each step: its integral by the enrichment's
    ! rule at P Q less that by the step's own rule at Q, the rules'
    ! weights at their nodes, the solution's nodes numbered again by its
    ! own chain; a functional on a face of time has no rule along time
    ! and the same value at P Q as at Q
    allocate(contribution(npts), source=0.0_dp)
    if (expanding) allocate(derivative(npts, ncol - 1), source=0.0_dp)
    face = this % objective % integrated_part == TIME_FACE
    if (expanding) then
       call this % objective % differential(solution, gradient, partial, density, density_jet)
    else
       call this % objective % differential(solution, gradient, partial, density)
    end if
    if (.not. face) then
       top = 1
       do b = 1, base % schemes % num_blocks()
          top = max(top, base % schemes % scheme(b) % num_stages())
       end do
       allocate(zeros(stride, ncells, top, ninst, 0:ncol - 1), source=0.0_dp)
       call base % quadrature_nodes(origin, coarse, zeros, replay, base_node, density=density, step_term=term)
       ! each column's step terms, the rule's weights the same
       if (expanding) then
          do column = 1, ncol - 1
             call base % quadrature_nodes(origin, coarse, zeros, replay, base_node, density=density_jet(:, column), &
                  & step_term=term_column)
             derivative(:, column) = derivative(:, column) - term_column
          end do
       end if
    end if
    if (expanding) then
       call plus % objective % differential(state, gradient, partial, density, density_jet)
    else
       call plus % objective % differential(state, gradient, partial, density)
    end if
    if (.not. face) then
       if (expanding) then
          do column = 1, ncol - 1
             call plus % quadrature_nodes(origin, coarse, stages, replay, base_node, density=density_jet(:, column), &
                  & step_term=term_column)
             derivative(:, column) = derivative(:, column) + term_column
          end do
       end if
       call plus % quadrature_nodes(origin, coarse, stages, replay, base_node, density=density, step_term=term_plus)
       if (this % objective % weight > 0.0_dp) then
          ! a smooth maximum, m + log(I) / rho: each step's part of I by
          ! its rule, over rho I of its own image, the enrichment's scaled
          ! by exp(rho (S+ - S)) to the solution's I, and the difference
          ! scaled to S+ - S, the difference of the two values
          value_field = this % objective % at(solution)
          value_plus  = plus % objective % at(state)
          growth = exp(this % objective % weight * (value_plus % value(1, 1) - value_field % value(1, 1)))
          if (growth /= 1.0_dp) then
             contribution = contribution + (value_plus % value(1, 1) - value_field % value(1, 1)) &
                  & * (growth * term_plus - term) * this % objective % weight / (growth - 1.0_dp)
          end if
       else
          contribution = contribution + term_plus - term
       end if
    end if

    ! the reverse sweep of the enrichment at P Q, block after block from
    ! the last, each row's multiplier times the row's residual there
    call plus % allocate_multipliers(partial, ninst, adjoint, incoming, reaction, gauge, in_design)
    do b = nb, 1, -1
       call plus % block_extent(b, first, last, depth)
       call plus % block_rows(plus % schemes % scheme(b), first, last, depth, rows_along, origin, coarse(:, :, :, 0), &
            & stages(:, :, :, :, 0), .true., blk)
       call plus % block_inputs(blk)
       allocate(jets(size(blk % q), 0:0), mu(size(blk % q), 0:0), source=0.0_dp)
       jets(:, 0) = blk % q
       call plus % adjoint_order(origin, blk, 0, 1, jets, mu, gradient, stage_node, incoming, x, by=by)
       call rows_evaluated(blk % rows, plus % rows_design(blk % rows), blk % q, y, blk % inputs)
       ! the point of each row, at its cell and its moment's first instant
       allocate(row_point(size(y)))
       do r = 1, size(y)
          m = (r - 1) / width + 1
          c = mod(r - 1, width) / stride + 1
          k = findloc(blk % instant_moment >= m, .true., dim=1)
          row_point(r) = plus % points % point_of(first + k - 1, c)
       end do
       points_of_rows = many_to_one(of=row_point, from=size(y), to=npts)
       ! each row's product summed into its point
       contribution = contribution + points_of_rows % sum(x * y)
       ! along each expansion: the multipliers' derivative x1 by the
       ! adjoint of order one, the rows' y1 = A x - b at P Q, and the
       ! product's derivative x1 y + x y1 at each row
       if (expanding) then
          mu(:, 0) = x
          call blk % rows % explicit_jacobian(blk % rows % unknown_graph(), blk % rows % bind(blk % inputs), 1, &
               & jacobian_row, jacobian_column, jacobian_weight, jacobian_defined)
          rows_of_entries = many_to_one(of=jacobian_row, from=size(jacobian_row), to=size(blk % q))
          deallocate(jets)
          allocate(jets(size(blk % q), 0:1), source=0.0_dp)
          jets(:, 0) = blk % q
          do d = 1, plus % points % expansion % num_expansions()
             column = plus % points % expansion % column(d, 1)
             call blk % from_points(EVERY_MOMENT, origin, coarse(:, :, :, column), jets(:, 1), &
                  & stages(:, :, :, :, column))
             call plus % adjoint_order(origin, blk, 1, d, jets, mu, gradient, stage_node, incoming, x1, by=by)
             call plus % expansion_source(blk, origin, d, 1, coarse, stages, b1)
             ! y1 = A x - b, the jacobian's entries summed into their rows
             y1 = -b1
             y1 = y1 + rows_of_entries % sum(jacobian_weight * jets(jacobian_column, 1))
             ! the product's derivative at each row summed into its point
             derivative(:, column) = derivative(:, column) + points_of_rows % sum(x1 * y + x * y1)
          end do
       end if
       deallocate(jets, mu, x, row_point)
    end do

  end function time_disagreement
end module operation_discrete_minimand
