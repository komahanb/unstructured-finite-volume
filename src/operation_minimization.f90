!=====================================================================!
! Module that states the discrete minimizer M_h of a discrete
! Lagrangian L_h.
!
! L_h is solved block by block along its chain of instants. M_h pairs
! the rows of every block with a minimizer. The pairing is like that of
! a condition with its multiplier in L. The minimizer of a block may
! contain inner minimizers. tree(M_h) prints the whole structure:
!
!      (march)            over the blocks, forward for the state,
!         |               in reverse for the multipliers
!      [R_b] - (newton)   the rows of block b
!                 |
!              [J_b] - (elimination)       the jacobian of the rows
!                         |
!                      [S_b] - (dense direct)   the rows that remain
!                                               after the elimination
!
! The pairing. The minimizer stated for M_h is copied to every block.
! Each copy reads from the block's rows what it needs. The elimination
! reads the tying rows: the rows that define a derivative from other
! unknowns, such as a velocity from the positions by the time scheme.
! Rows without tying rows are refused, and the reason is named. Where
! no minimizer is stated, the rows of each block choose the default
! (default_minimizer).
!
! The minimand is the data M_h reads from L_h. It is an abstract type,
! and the discrete Lagrangian extends it. It states the blocks, and the
! earlier blocks each one reads. It gives the rows of a block at the
! state. It gives the right sides of every order of the expansion and
! of the adjoint. It places the multipliers and assembles the solution.
! M_h reads nothing else of L_h. Its estimate and its solution are one
! field for each manifold of L_h, which M_h passes to it and reads
! nothing in.
!
! The factors of a block. The jacobian of the rows of a block at its
! solution is formed once. It serves every order of the expansion
! along every direction. Its transpose is formed once, and serves every
! order of the adjoint. A direct solve factorises each of them once.
! Every later right side is substituted against those factors. Over
! several images the rows of a block may be cut into parts. Each
! image then forms the jacobian of its part alone, the rows it owns at
! the solution, and its transpose, the pattern reversed once the terms
! of its own columns that the neighbours state are received. The
! block's exchange gives the part (block_exchange), the whole where one
! image forms the rows: the expansions and the adjoint are written once
! over it, for any number of images.
!
!      forward, block by block      R_b(q_b) = 0          by M_b
!                                   J_b x    = rhs(d, m)  every column
!      reverse, block by block      J_b^T x  = rhs(o, d)  every order
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_minimization

  use util_precision             , only : dp
  use util_verbosity             , only : verbosity, set_verbosity
  use operation_minimizer        , only : minimizer, solve_result, coarse_space, iterate_observer, balanced
  use operation_newton           , only : newton
  use operation_dense_direct     , only : dense_direct
  use operation_elimination      , only : elimination
  use operation_substructured    , only : substructured, direct_over
  use operation_gmres            , only : gmres
  use operation_gauss_seidel     , only : gauss_seidel
  use operation_spanning_tree    , only : spanning_tree
  use operation_stencil          , only : stencil
  use operation_exchange         , only : exchange, replicated
  use operation_residual_operator, only : residual_operator, chain_block
  use operation_field            , only : discrete_field, restriction, prolongation, monitor
  use field_stored               , only : stored_field, typed_field_domain
  use operation_driver           , only : driver
  use view_read_write            , only : bipartite_digraph, FIRST_PART, SECOND_PART

  implicit none

  private

  public :: minimand, march_state, block_facts, discrete_minimizer
  public :: default_minimizer, minimizer_of, system_solution, rows_evaluated

  !-------------------------------------------------------------------!
  ! The rules of the iteration on a free design, each a choice of the
  ! discrete minimizer, the first of each its default:
  !
  !      the penalty of the merit, at least twice its multiplier
  !        PENALTY_AVERAGED     the mean of its last value and twice
  !                             the multiplier (Powell's): it falls with
  !                             a multiplier that falls and settles
  !                             where the multipliers settle
  !        PENALTY_RISING       at least its last value: it never falls
  !      a refused step, taken again from the design accepted
  !        REFUSAL_BY_RADIUS    at most half as long
  !        REFUSAL_BY_SHIFT     at most half as long, the shift of the
  !                             hessian raised fourfold from at least
  !                             |dJ/ds| / (0.1 max(1, |s|))
  !      the first hessian of the BFGS update, the identity times
  !        BFGS_START_STEP      s.y / s.s, the curvature along the first
  !                             step
  !        BFGS_START_GRADIENT  y.y / s.y, the largest curvature the
  !                             first step reads
  !-------------------------------------------------------------------!

  integer, parameter, public :: PENALTY_AVERAGED = 1, PENALTY_RISING = 2
  integer, parameter, public :: REFUSAL_BY_RADIUS = 1, REFUSAL_BY_SHIFT = 2
  integer, parameter, public :: BFGS_START_STEP = 1, BFGS_START_GRADIENT = 2

  !-------------------------------------------------------------------!
  ! Type that models the state of a march: the data the blocks read and
  ! write (the tuples of every column at the instants and the stages,
  ! and the multipliers) as the minimand lays them out. The
  ! minimization passes it and reads nothing in it.
  !-------------------------------------------------------------------!

  type, abstract :: march_state
  end type march_state

  !-------------------------------------------------------------------!
  ! Type that models the facts a block's default minimizer is chosen
  ! from:
  !
  !      with_space    whether the manifold has space
  !      whole_line    whether a block is the whole line at one moment
  !      continued     whether the march continues from the instant
  !                    before each block
  !      tying         whether the rows have tying rows
  !      cells, width  the number of cells, and the components of a
  !                    point
  !-------------------------------------------------------------------!

  type :: block_facts
     logical :: with_space = .false.
     logical :: whole_line = .false.
     logical :: continued  = .false.
     logical :: tying      = .false.
     integer :: cells      = 1
     integer :: width      = 1
  end type block_facts

  !-------------------------------------------------------------------!
  ! Type that models the minimand, the data of a minimization. A
  ! minimand may compose a coarser tier: a minimand of the same instants
  ! and blocks, of fewer fields, whose solution at each block, prolonged
  ! to this one's fields, begins this one's iteration there; with the
  ! restrictions of the coarser's fields this one does not name, and the
  ! prolongations of this one's fields the coarser does not name. The
  ! coarser tier may compose its own, so that a graded chain of tiers,
  !
  !      tier III  composes  tier II  composes  tier I
  !
  ! is one statement repeated: each block is solved from the coarsest
  ! tier up, each tier's solution beginning the next finer one's.
  !-------------------------------------------------------------------!

  type, abstract :: minimand
     ! the coarser tier, a minimand; stated unlimited, since a type that
     ! names its own class in an allocatable component is not assigned
     ! or deallocated correctly by gfortran 15.2 (a program of thirty
     ! lines faults on its second assignment)
     class(*)          , allocatable :: coarser
     type(restriction) , allocatable :: restrictions(:)
     type(prolongation), allocatable :: prolongations(:)
   contains
     ! Stops the program where the data cannot be minimized
     procedure(validation)        , deferred :: validate
     ! The blocks of the march, the blocks whose instants block b reads
     ! as its history, and the line a block is announced by, empty for
     ! none
     procedure(count_of_blocks)   , deferred :: num_blocks
     procedure(blocks_read)       , deferred :: history_of
     procedure(announcement)      , deferred :: block_label
     ! The facts a default minimizer is chosen from, and the image
     ! owning each unknown of a block's rows
     procedure(facts_of_blocks)   , deferred :: facts
     procedure(owners_of_rows)    , deferred :: unknown_owners
     ! The state from the estimates; block b's rows at the state, its
     ! estimate, its design and its owners, at the solution, with the
     ! jets of every column, where reversed; a column of the block
     ! written into the state
     procedure(state_of_estimate) , deferred :: begun
     procedure(rows_at_state)     , deferred :: block_system
     procedure(column_written)    , deferred :: written
     ! The columns of the expansion, (d, m, column), and the right side
     ! of order m along d at a block, the lower orders read from the
     ! state
     procedure(columns_of_expansion), deferred :: expansion_columns
     procedure(expansion_side)    , deferred :: expansion_right_side
     ! The solutions of the march, the state at every point of each
     ! manifold
     procedure(solution_of_state) , deferred :: march_solution
     ! Whether the equations are paired with their multiplier, and the
     ! adjoint: its data from the solutions, the right side of order o
     ! along d at a block, the multiplier of that order received, the
     ! multipliers of the block placed, the solutions with them
     procedure(pairing_stated)    , deferred :: equation_pairing
     procedure(adjoint_of_solution), deferred :: adjoint_begun
     procedure(adjoint_side)      , deferred :: adjoint_right_side
     procedure(multiplier_received), deferred :: adjoint_received
     procedure(multipliers_placed), deferred :: adjoint_placed
     procedure(solution_with_multipliers), deferred :: adjoint_solution
     ! A predictor: matched to the data, its instants, blocks and
     ! continuation the data's, its own fields each restricted by one
     ! of the restrictions, and the data's fields it does not have
     ! prolonged by the prolongations; its estimates restricted from the
     ! data's; block b's history restricted from the data's state to the
     ! predictor's, and its solution at block b prolonged from the
     ! predictor's state to the data's, by name and by the prolongations
     procedure(predictor_matched) , deferred :: matched
     procedure(estimates_restricted), deferred :: restricted_estimates
     procedure(history_restricted), deferred :: restricted
     procedure(solution_prolonged), deferred :: prolonged
     ! the coarse space of block b's unknowns that the predictor's
     ! solution, prolonged onto the state, spans: the derivatives of
     ! what it wrote by the unknowns of the predictor's block
     procedure(space_spanned)     , deferred :: spanning
     ! The observer of a block's iterates that follows the rates of the
     ! monitors over the block
     procedure(block_monitored)   , deferred :: monitoring
  end type minimand

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the check that the data can be minimized
     !----------------------------------------------------------------!

     subroutine validation(this)
       import :: minimand
       class(minimand), intent(in) :: this
     end subroutine validation

     !----------------------------------------------------------------!
     ! Interface for the number of blocks
     !----------------------------------------------------------------!

     integer function count_of_blocks(this)
       import :: minimand
       class(minimand), intent(in) :: this
     end function count_of_blocks

     !----------------------------------------------------------------!
     ! Interface for the blocks block b reads as its history
     !----------------------------------------------------------------!

     function blocks_read(this, b) result(read)
       import :: minimand
       class(minimand), intent(in) :: this
       integer        , intent(in) :: b
       integer, allocatable        :: read(:)
     end function blocks_read

     !----------------------------------------------------------------!
     ! Interface for the line block b is announced by
     !----------------------------------------------------------------!

     function announcement(this, b) result(line)
       import :: minimand
       class(minimand) , intent(in)  :: this
       integer         , intent(in)  :: b
       character(len=:), allocatable :: line
     end function announcement

     !----------------------------------------------------------------!
     ! Interface for the facts a default minimizer is chosen from
     !----------------------------------------------------------------!

     function facts_of_blocks(this) result(facts)
       import :: minimand, block_facts
       class(minimand), intent(in) :: this
       type(block_facts)           :: facts
     end function facts_of_blocks

     !----------------------------------------------------------------!
     ! Interface for the image owning each unknown of a block's rows
     !----------------------------------------------------------------!

     function owners_of_rows(this, blk) result(owner)
       import :: minimand, chain_block
       class(minimand)  , intent(in) :: this
       type(chain_block), intent(in) :: blk
       integer, allocatable          :: owner(:)
     end function owners_of_rows

     !----------------------------------------------------------------!
     ! Interface for the state of the march from the estimates, one on
     ! each manifold
     !----------------------------------------------------------------!

     subroutine predictor_matched(this, predictor, by, prolonging)
       import :: minimand, restriction, prolongation
       class(minimand)   , intent(in)    :: this
       class(minimand)   , intent(inout) :: predictor
       type(restriction) , intent(in)    :: by(:)
       type(prolongation), intent(in)    :: prolonging(:)
     end subroutine predictor_matched

     subroutine estimates_restricted(this, estimates, to, restricted, by)
       import :: minimand, discrete_field, restriction
       class(minimand)                  , intent(in)  :: this
       type(discrete_field)             , intent(in)  :: estimates(:)
       class(minimand)                  , intent(in)  :: to
       type(discrete_field), allocatable, intent(out) :: restricted(:)
       type(restriction)                , intent(in)  :: by(:)
     end subroutine estimates_restricted

     subroutine history_restricted(this, b, state, to, onto, by)
       import :: minimand, march_state, restriction
       class(minimand)   , intent(in)    :: this
       integer           , intent(in)    :: b
       class(march_state), intent(in)    :: state
       class(minimand)   , intent(in)    :: to
       class(march_state), intent(inout) :: onto
       type(restriction) , intent(inout) :: by(:)
     end subroutine history_restricted

     subroutine space_spanned(this, b, state, blk, from, space)
       import :: minimand, march_state, chain_block, coarse_space
       class(minimand)   , intent(in)    :: this
       integer           , intent(in)    :: b
       class(march_state), intent(inout) :: state
       type(chain_block) , intent(in)    :: blk, from
       type(coarse_space), intent(out)   :: space
     end subroutine space_spanned

     subroutine block_monitored(this, b, state, blk, monitors, observer)
       import :: minimand, march_state, chain_block, monitor, iterate_observer
       class(minimand)                     , intent(in)    :: this
       integer                             , intent(in)    :: b
       class(march_state)                  , intent(in)    :: state
       type(chain_block)                   , intent(in)    :: blk
       type(monitor)                       , intent(inout) :: monitors(:)
       class(iterate_observer), allocatable, intent(out)   :: observer
     end subroutine block_monitored

     subroutine solution_prolonged(this, b, state, to, onto, by)
       import :: minimand, march_state, prolongation
       class(minimand)   , intent(in)    :: this
       integer           , intent(in)    :: b
       class(march_state), intent(in)    :: state
       class(minimand)   , intent(in)    :: to
       class(march_state), intent(inout) :: onto
       type(prolongation), intent(inout) :: by(:)
     end subroutine solution_prolonged

     !----------------------------------------------------------------!
     ! Interface for the state from the estimates
     !----------------------------------------------------------------!

     subroutine state_of_estimate(this, estimates, state)
       import :: minimand, march_state, discrete_field
       class(minimand)                , intent(in)  :: this
       type(discrete_field)           , intent(in)  :: estimates(:)
       class(march_state), allocatable, intent(out) :: state
     end subroutine state_of_estimate

     !----------------------------------------------------------------!
     ! Interface for block b's rows at the state
     !----------------------------------------------------------------!

     subroutine rows_at_state(this, b, state, reversed, blk)
       import :: minimand, march_state, chain_block
       class(minimand)   , intent(in)    :: this
       integer           , intent(in)    :: b
       class(march_state), intent(inout) :: state
       logical           , intent(in)    :: reversed
       type(chain_block) , intent(out)   :: blk
     end subroutine rows_at_state

     !----------------------------------------------------------------!
     ! Interface for a column of a block written into the state
     !----------------------------------------------------------------!

     subroutine column_written(this, blk, x, column, state)
       import :: minimand, march_state, chain_block, dp
       class(minimand)   , intent(in)    :: this
       type(chain_block) , intent(in)    :: blk
       real(dp)          , intent(in)    :: x(:)
       integer           , intent(in)    :: column
       class(march_state), intent(inout) :: state
     end subroutine column_written

     !----------------------------------------------------------------!
     ! Interface for the columns of the expansion, (d, m, column)
     !----------------------------------------------------------------!

     function columns_of_expansion(this) result(columns)
       import :: minimand
       class(minimand), intent(in) :: this
       integer, allocatable        :: columns(:,:)
     end function columns_of_expansion

     !----------------------------------------------------------------!
     ! Interface for the right side of order m along d at a block
     !----------------------------------------------------------------!

     subroutine expansion_side(this, blk, d, m, state, rhs)
       import :: minimand, march_state, chain_block, dp
       class(minimand)      , intent(in)    :: this
       type(chain_block)    , intent(in)    :: blk
       integer              , intent(in)    :: d, m
       class(march_state)   , intent(inout) :: state
       real(dp), allocatable, intent(out)   :: rhs(:)
     end subroutine expansion_side

     !----------------------------------------------------------------!
     ! Interface for the solutions of the march, one on each manifold
     !----------------------------------------------------------------!

     subroutine solution_of_state(this, state, solutions)
       import :: minimand, march_state, discrete_field
       class(minimand)     , intent(in)    :: this
       class(march_state)  , intent(inout) :: state
       type(discrete_field), intent(out)   :: solutions(:)
     end subroutine solution_of_state

     !----------------------------------------------------------------!
     ! Interface for whether the equations are paired with their
     ! multiplier
     !----------------------------------------------------------------!

     logical function pairing_stated(this)
       import :: minimand
       class(minimand), intent(in) :: this
     end function pairing_stated

     !----------------------------------------------------------------!
     ! Interface for the adjoint's data from the solutions
     !----------------------------------------------------------------!

     subroutine adjoint_of_solution(this, solutions, state)
       import :: minimand, march_state, discrete_field
       class(minimand)     , intent(in)    :: this
       type(discrete_field), intent(in)    :: solutions(:)
       class(march_state)  , intent(inout) :: state
     end subroutine adjoint_of_solution

     !----------------------------------------------------------------!
     ! Interface for the adjoint's right side of order o along d at a
     ! block
     !----------------------------------------------------------------!

     subroutine adjoint_side(this, blk, o, d, state, rhs)
       import :: minimand, march_state, chain_block, dp
       class(minimand)      , intent(in)    :: this
       type(chain_block)    , intent(in)    :: blk
       integer              , intent(in)    :: o, d
       class(march_state)   , intent(inout) :: state
       real(dp), allocatable, intent(out)   :: rhs(:)
     end subroutine adjoint_side

     !----------------------------------------------------------------!
     ! Interface for the multiplier of an order received
     !----------------------------------------------------------------!

     subroutine multiplier_received(this, blk, o, d, x, state)
       import :: minimand, march_state, chain_block, dp
       class(minimand)   , intent(in)    :: this
       type(chain_block) , intent(in)    :: blk
       integer           , intent(in)    :: o, d
       real(dp)          , intent(in)    :: x(:)
       class(march_state), intent(inout) :: state
     end subroutine multiplier_received

     !----------------------------------------------------------------!
     ! Interface for the multipliers of a block placed
     !----------------------------------------------------------------!

     subroutine multipliers_placed(this, blk, state)
       import :: minimand, march_state, chain_block
       class(minimand)   , intent(in)    :: this
       type(chain_block) , intent(inout) :: blk
       class(march_state), intent(inout) :: state
     end subroutine multipliers_placed

     !----------------------------------------------------------------!
     ! Interface for the solutions completed with the multipliers
     !----------------------------------------------------------------!

     subroutine solution_with_multipliers(this, state, solutions)
       import :: minimand, march_state, discrete_field
       class(minimand)     , intent(in)    :: this
       class(march_state)  , intent(inout) :: state
       type(discrete_field), intent(inout) :: solutions(:)
     end subroutine solution_with_multipliers

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the discrete minimizer: the minimizer stated for
  ! the rows of every block, or none, where the rows of each block
  ! choose the default. The march visits the blocks in the order of the
  ! digraph of the blocks and the data each one writes and reads.
  !
  ! A free design is found by an iteration above the march, each
  ! iterate one march at the design. Its stop is stated here as a
  ! block's minimizer states its own: at most design_iterations
  ! iterates, and the conditions of Karush, Kuhn and Tucker met, the
  ! stationarity below design_tolerance times the larger of one and
  ! its first value, and each product of a multiplier and its
  ! inequality below design_tolerance times the larger of one and the
  ! first |J|.
  !-------------------------------------------------------------------!

  type :: discrete_minimizer
     class(minimizer) , allocatable :: block
     type(driver)     , allocatable :: march
     ! The predictor: a minimand on the data's instants and blocks whose
     ! solution at each block, prolonged to the data's fields of the same
     ! names, begins the data's Newton iteration on that block
     class(minimand)  , allocatable :: predictor
     ! the minimizer of the predictor's blocks; unallocated, the
     ! minimizer of the data's
     class(minimizer) , allocatable :: predictor_minimizer
     ! the restriction of each field of the predictor's that the data
     ! does not have, from the data's fields
     type(restriction), allocatable :: restrictions(:)
     ! the prolongation of each field of the data's that the predictor
     ! does not have, from the predictor's fields
     type(prolongation), allocatable :: prolongations(:)
     ! the fields whose rate over each block the block's minimizer
     ! follows at each iterate
     type(monitor), allocatable :: monitors(:)
     type(block_facts)              :: facts
     integer                        :: blocks = 0
     integer                        :: design_iterations = 50
     real(dp)                       :: design_tolerance  = 1.0e-10_dp
     ! the rules of the iteration on a free design: the penalty of its
     ! merit, a refused step and the first hessian of the BFGS update
     integer                        :: design_penalty    = PENALTY_AVERAGED
     integer                        :: design_refusal    = REFUSAL_BY_RADIUS
     integer                        :: bfgs_start        = BFGS_START_STEP
     ! Whether the program stated the stop of the design, which the tree
     ! then prints
     logical                        :: design_stated = .false.
   contains
     procedure :: minimize => minimization_minimize
     procedure :: reversed => minimization_reversed
     procedure :: tree     => minimizer_tree
     procedure, private :: block_solved
     procedure, private :: start_residual
     procedure, private :: tiers_of
     procedure, private, non_overridable :: block_exchange
     procedure, private, non_overridable :: inputs_ensured
     procedure, private, non_overridable :: factorised
     procedure, private, non_overridable :: linearized_solution
  end type discrete_minimizer

  !-------------------------------------------------------------------!
  ! Type that models a tier of a predicted march: its minimand, its
  ! state, the maps from the next finer tier and onto it, the rows of
  ! its present block, the residual of that block at the start its
  ! history gives, and its minimizer
  !-------------------------------------------------------------------!

  type :: predicted_tier
     class(minimand)   , allocatable :: data
     class(march_state), allocatable :: state
     type(restriction) , allocatable :: restrictions(:)
     type(prolongation), allocatable :: prolongations(:)
     ! its estimates, restricted from the finer tier's
     type(discrete_field), allocatable :: estimates(:)
     type(chain_block)               :: blk
     real(dp)          , allocatable :: reference(:)
     type(discrete_minimizer)        :: minimizer
  end type predicted_tier

  interface discrete_minimizer
     module procedure discrete_minimizer_of
  end interface discrete_minimizer

  ! The systems stated for their factors to be retained, numbered from
  ! one: a direct minimizer retains a factorisation for the system of
  ! its own number alone
  integer, save :: systems_stated = 0

contains

  !===================================================================!
  ! Creates the discrete minimizer of a minimand, with the minimizer
  ! stated for the rows of every block, or with none for the default,
  ! and the stop of a free design, design_iterations and
  ! design_tolerance, and the rules of its iteration, design_penalty,
  ! design_refusal and bfgs_start, each at its default where absent:
  !
  !      discrete_minimizer(L_h, design_iterations=100, design_penalty=PENALTY_RISING)
  !
  ! With a
  ! predictor, a minimand on the same instants and blocks, each block
  ! begins from the predictor's solution of that block, the predictor
  ! begun at the block from the data's history and solved by
  ! predictor_minimizer, or by the data's minimizer where absent. A
  ! field of the predictor's that the data does not have is begun from
  ! its restriction, one in restrictions per such field, and a field
  ! of the data's that the predictor does not have may be begun from its
  ! prolongation, one in prolongations per such field:
  !
  !      discrete_minimizer(L_h, block, predictor=P_h, &
  !           & restrictions=[restriction(of=c, from=(x1 + x2) / 2.0_dp)], &
  !           & prolongations=[prolongation(of=x1, from=c - d), prolongation(of=x2, from=c + d)])
  !
  ! The rate of a field over each block, such as the power the scheme
  ! gives it, the rate of the defect of the work-energy theorem, is
  ! printed at each iterate of the block's minimizer, for each monitor:
  !
  !      discrete_minimizer(L_h, block, monitors=[monitor(of=E - W, named='power of the scheme')])
  !
  ! The march has
  ! one rule per block. Rule b writes the datum of block b. It reads the
  ! data of the blocks in the history of block b. For a chain, each
  ! block reading the one before it:
  !
  !      rule 1 --writes--> datum 1 --read by--> rule 2 --writes--> datum 2 --read by--> rule 3
  !===================================================================!

  function discrete_minimizer_of(data, block, design_iterations, design_tolerance, predictor, predictor_minimizer, &
       & restrictions, prolongations, monitors, design_penalty, design_refusal, bfgs_start) result(this)

    class(minimand) , intent(in)           :: data
    class(minimizer), intent(in), optional :: block
    integer         , intent(in), optional :: design_iterations
    real(dp)        , intent(in), optional :: design_tolerance
    class(minimand) , intent(in), optional :: predictor
    class(minimizer), intent(in), optional :: predictor_minimizer
    type(restriction), intent(in), optional :: restrictions(:)
    type(prolongation), intent(in), optional :: prolongations(:)
    type(monitor)   , intent(in), optional :: monitors(:)
    integer         , intent(in), optional :: design_penalty, design_refusal, bfgs_start
    type(discrete_minimizer)               :: this

    integer, allocatable    :: from_part(:), from_vertex(:), to_part(:), to_vertex(:), read(:)
    type(bipartite_digraph) :: over
    type(newton)            :: plain
    integer                 :: b

    if (present(block)) allocate(this % block, source=block)
    if (present(predictor)) allocate(this % predictor, source=predictor)
    if (present(predictor_minimizer)) then
       if (.not. present(predictor) .and. .not. allocated(data % coarser)) error stop &
            & 'operation_minimization: a minimizer of a predictor is stated with the predictor, or with data that &
            &composes a coarser tier'
       allocate(this % predictor_minimizer, source=predictor_minimizer)
    end if
    if (present(restrictions)) then
       if (.not. present(predictor)) error stop 'operation_minimization: restrictions are stated with the predictor &
            &whose fields they restrict'
       this % restrictions = restrictions
    else
       allocate(this % restrictions(0))
    end if
    if (present(prolongations)) then
       if (.not. present(predictor)) error stop 'operation_minimization: prolongations are stated with the predictor &
            &whose fields they are prolonged from'
       this % prolongations = prolongations
    else
       allocate(this % prolongations(0))
    end if
    if (present(monitors)) then
       this % monitors = monitors
    else
       allocate(this % monitors(0))
    end if
    if (present(design_iterations)) then
       if (design_iterations < 1) error stop 'operation_minimization: a design is found in one iterate at least'
       this % design_iterations = design_iterations
    end if
    if (present(design_tolerance)) then
       if (.not. (design_tolerance > 0.0_dp)) error stop 'operation_minimization: the tolerance of a design is positive'
       this % design_tolerance = design_tolerance
    end if
    if (present(design_penalty)) then
       if (design_penalty /= PENALTY_AVERAGED .and. design_penalty /= PENALTY_RISING) error stop &
            & 'operation_minimization: the penalty of a design''s merit is PENALTY_AVERAGED or PENALTY_RISING'
       this % design_penalty = design_penalty
    end if
    if (present(design_refusal)) then
       if (design_refusal /= REFUSAL_BY_RADIUS .and. design_refusal /= REFUSAL_BY_SHIFT) error stop &
            & 'operation_minimization: a refused step of a design is taken again by REFUSAL_BY_RADIUS or REFUSAL_BY_SHIFT'
       this % design_refusal = design_refusal
    end if
    if (present(bfgs_start)) then
       if (bfgs_start /= BFGS_START_STEP .and. bfgs_start /= BFGS_START_GRADIENT) error stop &
            & 'operation_minimization: the BFGS update starts by BFGS_START_STEP or BFGS_START_GRADIENT'
       this % bfgs_start = bfgs_start
    end if
    this % design_stated = present(design_iterations) .or. present(design_tolerance) .or. present(design_penalty) &
         & .or. present(design_refusal) .or. present(bfgs_start)
    this % facts  = data % facts()
    this % blocks = data % num_blocks()
    allocate(from_part(0), from_vertex(0), to_part(0), to_vertex(0))
    do b = 1, this % blocks
       read        = data % history_of(b)
       from_part   = [from_part, FIRST_PART, spread(SECOND_PART, 1, size(read))]
       from_vertex = [from_vertex, b, read]
       to_part     = [to_part, SECOND_PART, spread(FIRST_PART, 1, size(read))]
       to_vertex   = [to_vertex, b, spread(b, 1, size(read))]
    end do
    over = bipartite_digraph(this % blocks, this % blocks, from_part, from_vertex, to_part, to_vertex)
    if (allocated(this % block)) then
       this % march = driver(this % block, over)
    else
       plain % criterion = balanced
       this % march = driver(plain, over)
    end if

  end function discrete_minimizer_of

  !===================================================================!
  ! Minimizes: the march. Forward, each block's rows at the state solved
  ! by its minimizer, the solution written, and each column of the
  ! expansion solved against the factors of the jacobian at the
  ! solution; the solutions assembled, one on each manifold of the
  ! data; with the equations paired, the adjoint in reverse (reversed)
  ! and the solutions completed with the multipliers. converged
  ! present, a block whose rows do not converge returns it false at
  ! once; state present, the state of the march.
  !===================================================================!

  subroutine minimization_minimize(this, data, estimates, solutions, converged, state)

    class(discrete_minimizer)      , intent(in)            :: this
    class(minimand)                , intent(in)            :: data
    type(discrete_field)           , intent(in)            :: estimates(:)
    type(discrete_field)           , intent(out)           :: solutions(:)
    logical                        , intent(out), optional :: converged
    class(march_state), allocatable, intent(out), optional :: state

    class(march_state), allocatable :: march
    type(predicted_tier), allocatable :: tiers(:)
    type(chain_block)               :: blk
    class(minimizer)  , allocatable :: system
    ! the solver of the block before, with the factors of the last
    ! jacobian it formed
    class(minimizer)  , allocatable :: preceding
    type(exchange)                  :: part
    character(len=:)  , allocatable :: label
    integer           , allocatable :: order(:), columns(:,:)
    real(dp)          , allocatable :: rhs(:), x(:)
    logical                         :: met, chorded, refined
    real(dp)                        :: tolerance
    integer                         :: solves
    integer                         :: tick, tock, rate
    real(dp), allocatable           :: reference(:)
    type(coarse_space)              :: space
    type(monitor)     , allocatable :: monitors(:)
    class(iterate_observer), allocatable :: observer
    integer                         :: i, b, j, k, n

    call data % validate()
    if (allocated(this % monitors)) then
       monitors = this % monitors
    else
       allocate(monitors(0))
    end if
    if (present(converged)) converged = .true.
    call data % begun(estimates, march)
    columns = data % expansion_columns()
    ! the tiers of the prediction, the coarser the later: the predictor
    ! stated to the minimizer, or the data's own coarser tier, and each
    ! one's coarser after it; each matched to the next finer and begun
    ! from its estimates restricted to its fields
    tiers = this % tiers_of(data)
    n = size(tiers)
    do k = 1, n
       if (k == 1) then
          call tier_begun(data, estimates, tiers(1), this)
       else
          call tier_begun(tiers(k - 1) % data, tiers(k - 1) % estimates, tiers(k), this)
       end if
    end do

    order = this % march % visits()
    do i = 1, size(order)
       b = order(i)
       label = data % block_label(b)
       if (verbosity >= 1 .and. len(label) > 0) print '(a)', label
       ! the block solved on each tier from the coarsest up, each
       ! tier's solution prolonged to the next finer one's start, the
       ! finest the data's
       if (n > 0) then
          ! the imbalance at the start the history gives, against which
          ! the block's tolerance is measured, on the data and on every
          ! tier a coarser one begins
          call data % block_system(b, march, .false., blk)
          reference = this % start_residual(data, blk)
          call data % restricted(b, march, tiers(1) % data, tiers(1) % state, tiers(1) % restrictions)
          do k = 2, n
             call tiers(k - 1) % data % restricted(b, tiers(k - 1) % state, tiers(k) % data, tiers(k) % state, &
                  & tiers(k) % restrictions)
          end do
          do k = 1, n
             call tiers(k) % data % block_system(b, tiers(k) % state, .false., tiers(k) % blk)
             if (k < n) tiers(k) % reference = tiers(k) % minimizer % start_residual(tiers(k) % data, tiers(k) % blk)
          end do
          do k = n, 1, -1
             if (k == n) then
                call tiers(k) % minimizer % block_solved(tiers(k) % data, tiers(k) % blk, met)
             else
                call tiers(k) % data % block_system(b, tiers(k) % state, .false., tiers(k) % blk)
                call tiers(k) % data % spanning(b, tiers(k) % state, tiers(k) % blk, tiers(k + 1) % blk, space)
                call tiers(k) % minimizer % block_solved(tiers(k) % data, tiers(k) % blk, met, tiers(k) % reference, &
                     & space)
             end if
             if (.not. met) then
                if (present(converged)) then
                   converged = .false.
                   if (present(state)) call move_alloc(march, state)
                   return
                end if
                error stop 'operation_minimization: the predictor did not converge on the rows of a block'
             end if
             call tiers(k) % data % written(tiers(k) % blk, tiers(k) % blk % q, 0, tiers(k) % state)
             if (k == 1) then
                call tiers(1) % data % prolonged(b, tiers(1) % state, data, march, tiers(1) % prolongations)
             else
                call tiers(k) % data % prolonged(b, tiers(k) % state, tiers(k - 1) % data, tiers(k - 1) % state, &
                     & tiers(k) % prolongations)
             end if
          end do
       end if
       call data % block_system(b, march, .false., blk)
       ! the observer of the block's iterates, where monitors are stated
       if (size(monitors) > 0) then
          call data % monitoring(b, march, blk, monitors, observer)
       else if (allocated(observer)) then
          deallocate(observer)
       end if
       if (n > 0) then
          ! the block corrected along the space the predictor spans,
          ! where its minimizer corrects along one
          call data % spanning(b, march, blk, tiers(1) % blk, space)
          call this % block_solved(data, blk, met, reference, space, observer)
       else
          call this % block_solved(data, blk, met, observer=observer, preceding=preceding)
       end if
       if (.not. met) then
          if (present(converged)) then
             converged = .false.
             if (present(state)) call move_alloc(march, state)
             return
          end if
          error stop 'operation_minimization: minimize did not converge on the rows of a block'
       end if
       call data % written(blk, blk % q, 0, march)
       if (size(columns, 2) == 0) cycle
       part = this % block_exchange(data, blk)
       call this % factorised(data, blk, part, .false., system, tolerance)
       ! against the chord's factors where the block's newton states it
       ! and shares them with the whole
       chorded = chord_factors_shared(preceding, part)
       do j = 1, size(columns, 2)
          call system_clock(tick, rate)
          call data % expansion_right_side(blk, columns(1, j), columns(2, j), march, rhs)
          ! against the chord's factors, or, where they stall short of
          ! the tolerance, against the exact jacobian's own
          refined = .false.
          if (chorded) call chord_substituted(system, preceding, part, rhs, tolerance, x, solves, refined)
          if (.not. refined) call substituted(system, part, rhs, tolerance, x, solves)
          call system_clock(tock)
          if (verbosity >= 1) print '(a,i0,a,i0,a,i0,a,a,f9.3,a)', 'expansion ', columns(1, j), &
               & ' along the design, order ', columns(2, j), ': ', solves, ' solves', &
               & trim(merge(' against the chord''s factors', ' against its own factors    ', refined)), &
               & real(tock - tick, dp) / real(rate, dp), ' s'
          call data % written(blk, x, columns(3, j), march)
       end do
    end do
    call data % march_solution(march, solutions)

    if (data % equation_pairing()) then
       call this % reversed(data, solutions, march)
       call data % adjoint_solution(march, solutions)
    end if
    if (present(state)) call move_alloc(march, state)

  end subroutine minimization_minimize

  !===================================================================!
  ! Returns the tiers that predict a march of the data, the coarser the
  ! later: the predictor stated to this minimizer with its maps, or, if
  ! none is stated, the data's coarser tier with the data's maps; then
  ! the coarser tier of each, with its maps; none where neither is
  !===================================================================!

  function tiers_of(this, data) result(tiers)

    class(discrete_minimizer), intent(in) :: this
    class(minimand)          , intent(in) :: data
    type(predicted_tier), allocatable     :: tiers(:)

    integer :: k, n

    n = 0
    if (allocated(this % predictor)) then
       n = 1 + depth_of(this % predictor)
    else if (allocated(data % coarser)) then
       n = depth_of(data)
    end if
    allocate(tiers(n))
    if (n == 0) return
    if (allocated(this % predictor)) then
       allocate(tiers(1) % data, source=this % predictor)
       tiers(1) % restrictions  = maps_restricting(this % restrictions)
       tiers(1) % prolongations = maps_prolonging(this % prolongations)
    else
       call tier_data(data % coarser, tiers(1) % data)
       tiers(1) % restrictions  = maps_restricting(data % restrictions)
       tiers(1) % prolongations = maps_prolonging(data % prolongations)
    end if
    do k = 2, n
       call tier_data(tiers(k - 1) % data % coarser, tiers(k) % data)
       tiers(k) % restrictions  = maps_restricting(tiers(k - 1) % data % restrictions)
       tiers(k) % prolongations = maps_prolonging(tiers(k - 1) % data % prolongations)
    end do

  contains

    ! the number of coarser tiers beneath a minimand
    recursive integer function depth_of(tier) result(depth)
      class(minimand), intent(in) :: tier
      depth = 0
      if (.not. allocated(tier % coarser)) return
      select type (below => tier % coarser)
      class is (minimand)
         depth = 1 + depth_of(below)
      class default
         error stop 'operation_minimization: the coarser tier of a minimand is a minimand'
      end select
    end function depth_of

    ! a coarser tier, a minimand, as the data of a tier of the march
    subroutine tier_data(coarser, data)
      class(*)       , intent(in)               :: coarser
      class(minimand), intent(out), allocatable :: data
      select type (coarser)
      class is (minimand)
         allocate(data, source=coarser)
      class default
         error stop 'operation_minimization: the coarser tier of a minimand is a minimand'
      end select
    end subroutine tier_data

    pure function maps_restricting(by) result(maps)
      type(restriction), intent(in), allocatable :: by(:)
      type(restriction), allocatable             :: maps(:)
      if (allocated(by)) then
         maps = by
      else
         allocate(maps(0))
      end if
    end function maps_restricting

    pure function maps_prolonging(by) result(maps)
      type(prolongation), intent(in), allocatable :: by(:)
      type(prolongation), allocatable             :: maps(:)
      if (allocated(by)) then
         maps = by
      else
         allocate(maps(0))
      end if
    end function maps_prolonging

  end function tiers_of

  !===================================================================!
  ! Begins a tier of a predicted march from the next finer one: matched
  ! to it, validated, begun from the finer's estimates restricted to its
  ! fields, and given its minimizer, the predictor's minimizer stated,
  ! else the data's
  !===================================================================!

  subroutine tier_begun(finer, estimates, tier, by)

    class(minimand)          , intent(in)    :: finer
    type(discrete_field)     , intent(in)    :: estimates(:)
    type(predicted_tier)     , intent(inout) :: tier
    class(discrete_minimizer), intent(in)    :: by

    call finer % matched(tier % data, tier % restrictions, tier % prolongations)
    call tier % data % validate()
    call finer % restricted_estimates(estimates, tier % data, tier % estimates, tier % restrictions)
    call tier % data % begun(tier % estimates, tier % state)
    if (allocated(by % predictor_minimizer)) then
       tier % minimizer = discrete_minimizer(tier % data, by % predictor_minimizer)
    else if (allocated(by % block)) then
       tier % minimizer = discrete_minimizer(tier % data, by % block)
    else
       tier % minimizer = discrete_minimizer(tier % data)
    end if

  end subroutine tier_begun

  !===================================================================!
  ! Solves the adjoint of a march, on its state: in reverse, each
  ! block's transposed rows at the solution, every order of the adjoint
  ! along every direction the march expanded, column zero first, solved
  ! against their factors, the multipliers of each order received and
  ! the block's placed. A right side that is zero has the zero
  ! solution, which no factorisation forms: a block is factorised at
  ! its first right side not zero, so that the sweep of a functional
  ! that reads no unknown, whose right sides are all zero, factorises
  ! nothing. The right side is zero when it is zero on every image that
  ! forms the block's rows, the block's exchange deciding: one maximum
  ! over the images where the rows are cut, none where an image forms
  ! them whole, alone or with others. The transpose of rows that read
  ! every point is not formed in parts (factorised): each right side is
  ! then solved on the rows linearized at the solution.
  !
  !      orders(:, 1)    (1, 0, 0)     the multipliers of the solution
  !      orders(:, 2:)   the columns of the expansion, (d, m, column)
  !===================================================================!

  subroutine minimization_reversed(this, data, solutions, state)

    class(discrete_minimizer), intent(in)    :: this
    class(minimand)          , intent(in)    :: data
    type(discrete_field)     , intent(in)    :: solutions(:)
    class(march_state)       , intent(inout) :: state

    type(chain_block)             :: blk
    class(minimizer), allocatable :: system
    type(exchange)                :: part
    character(len=:), allocatable :: label
    integer         , allocatable :: order(:), columns(:,:), orders(:,:)
    real(dp)        , allocatable :: rhs(:), x(:)
    logical                       :: factors
    real(dp)                      :: tolerance, nonzero
    integer                       :: i, b, j

    columns = data % expansion_columns()
    allocate(orders(3, 1 + size(columns, 2)))
    orders(:, 1)  = [1, 0, 0]
    orders(:, 2:) = columns
    call data % adjoint_begun(solutions, state)
    order = this % march % visits()
    do i = size(order), 1, -1
       b = order(i)
       label = data % block_label(b)
       if (verbosity >= 1 .and. len(label) > 0) print '(a)', 'adjoint  ' // label
       call data % block_system(b, state, .true., blk)
       part    = this % block_exchange(data, blk)
       factors = .false.
       do j = 1, size(orders, 2)
          if (verbosity >= 1 .and. orders(2, j) > 0) print '(a,i0,a,i0)', 'adjoint expansion ', orders(1, j), &
               & ' along the design, order ', orders(2, j)
          call data % adjoint_right_side(blk, orders(2, j), orders(1, j), state, rhs)
          ! zero on every image that forms the rows, the same decision
          ! on each
          nonzero = part % maximum(merge(1.0_dp, 0.0_dp, any(rhs /= 0.0_dp)))
          if (nonzero == 0.0_dp) then
             x = spread(0.0_dp, 1, size(rhs))
          else
             if (.not. factors) call this % factorised(data, blk, part, .true., system, tolerance)
             factors = .true.
             if (allocated(system)) then
                call substituted(system, part, rhs, tolerance, x)
             else
                call this % linearized_solution(data, blk, .true., rhs, x)
             end if
          end if
          call data % adjoint_received(blk, orders(2, j), orders(1, j), x, state)
       end do
       call data % adjoint_placed(blk, state)
    end do

  end subroutine minimization_reversed

  !===================================================================!
  ! Solves the rows of a block by the minimizer of the block, from the
  ! estimate of the block. The minimizer is the one stated, or the
  ! default of the rows; preceding, the solver of the block before,
  ! reused where it solves as many unknowns (system_solution).
  !===================================================================!

  subroutine block_solved(this, data, blk, converged, reference, spanned, observer, preceding)

    class(discrete_minimizer), intent(in)           :: this
    class(minimand)          , intent(in)           :: data
    type(chain_block)        , intent(inout)        :: blk
    logical                  , intent(out)          :: converged
    real(dp)                 , intent(in), optional :: reference(:)
    type(coarse_space)       , intent(in), optional :: spanned
    class(iterate_observer)  , intent(in), optional, allocatable :: observer
    class(minimizer), allocatable, intent(inout), optional :: preceding

    class(minimizer), allocatable :: M_b

    call minimizer_of(blk % rows, data % facts(), M_b, this)
    if (present(reference)) M_b % reference = reference
    if (present(spanned)) call M_b % spanned(spanned)
    if (present(observer)) then
       if (allocated(observer)) allocate(M_b % observer, source=observer)
    end if
    call system_solution(M_b, blk % rows, data % facts(), blk % design, blk % q, converged, &
         & owners=data % unknown_owners(blk), preceding=preceding)

  end subroutine block_solved

  !===================================================================!
  ! Returns the residual of a block's rows at its start: the reference
  ! of a block begun from a predictor, taken at the start the march's
  ! history gives, which its minimizer measures as it measures its own
  !===================================================================!

  function start_residual(this, data, blk) result(residual)

    class(discrete_minimizer), intent(in) :: this
    class(minimand)          , intent(in) :: data
    type(chain_block)        , intent(in) :: blk

    real(dp), allocatable :: residual(:)

    class(minimizer), allocatable :: M_b
    type(stored_field), allocatable :: inputs(:)

    call minimizer_of(blk % rows, data % facts(), M_b, this)
    call stated(M_b, blk % rows, blk % design)
    call M_b % evaluate(blk % q, residual, inputs)

  end function start_residual

  !===================================================================!
  ! Returns the exchange of rows solved by M_b: the part of the rows
  ! this image forms, and the restriction and the assembly that pass a
  ! vector of the rows to the part and back. Where the owners of the
  ! unknowns are several, the cells of a region, the instants of a
  ! block or the parts of a join divided among the images, and M_b
  ! solves a part (distributed), the part the rows cut by those owners
  ! (cut): the partitioner's cut of the coupling of the rows' points,
  ! or of a join's unknowns; elsewhere the whole, which each image that
  ! forms the rows forms whole (replicated), its restriction and
  ! assembly the identity, reading no other image and of no width per
  ! point, since a join, whose parts store points of their own strides,
  ! has none. The same on every image.
  !===================================================================!

  function rows_exchange(M_b, rows, owners) result(part)
    class(minimizer)       , intent(in)           :: M_b
    type(residual_operator), intent(in)           :: rows
    integer                , intent(in), optional :: owners(:)
    type(exchange)                                :: part
    if (present(owners)) then
       if (minval(owners) /= maxval(owners) .and. distributed(M_b, rows % is_join())) then
          part = rows % cut(owners)
          return
       end if
    end if
    part = replicated(rows % num_unknowns())
  end function rows_exchange

  !===================================================================!
  ! Returns the exchange of a block (rows_exchange), its unknowns'
  ! owners the block's
  !===================================================================!

  function block_exchange(this, data, blk) result(part)
    class(discrete_minimizer), intent(in) :: this
    class(minimand)          , intent(in) :: data
    type(chain_block)        , intent(in) :: blk
    type(exchange)                        :: part
    class(minimizer), allocatable         :: M_b
    call minimizer_of(blk % rows, data % facts(), M_b, this)
    part = rows_exchange(M_b, blk % rows, data % unknown_owners(blk))
  end function block_exchange

  !===================================================================!
  ! Returns the minimizer of rows over the part of an exchange, the
  ! strategy of the solve chosen by the minimizer stated:
  !
  !      a minimizer that solves a part    itself, iterated over the
  !      (gmres, gauss-seidel)             parts, the halo exchanged at
  !                                        each product
  !      newton over a direct solve        the direct solve over the
  !                                        part (direct_over): itself
  !                                        on the whole, substructured
  !                                        where the rows are cut
  !      any other                         itself, the part the whole
  !
  ! The program states its method once, a direct solve or an iterated
  ! one, and the method solves the parts: no program states how its
  ! rows are cut.
  !===================================================================!

  function parted(M_b, part) result(P_b)
    class(minimizer), intent(in)  :: M_b
    type(exchange)  , intent(in)  :: part
    class(minimizer), allocatable :: P_b
    class(minimizer), allocatable :: direct
    allocate(P_b, source=M_b)
    select type (P_b)
    type is (newton)
       if (.not. allocated(P_b % inner)) return
       select type (inner => P_b % inner)
       type is (dense_direct)
          allocate(direct, source=direct_over(inner, part))
       end select
       if (allocated(direct)) call move_alloc(direct, P_b % inner)
    end select
  end function parted

  !===================================================================!
  ! Returns whether a minimizer solves its part of rows cut over the
  ! images, of a join where joined. Newton solves a part where its inner
  ! minimizer does, and over a direct solve, substructured (parted).
  ! GMRES solves a part where its preconditioner does, or without one.
  ! Gauss-Seidel solves a part where its blocks are the exchange's, the
  ! tuples of the points: not of a join, whose sweeps relax its moments,
  ! which no cut by its parts keeps whole (paired_with), as no cut keeps
  ! the line of an open line whole. A substructured solve solves a part.
  ! An elimination and a direct solve alone factorise whole rows only.
  !===================================================================!

  recursive logical function distributed(M_b, joined) result(parts)
    class(minimizer), intent(in) :: M_b
    logical         , intent(in) :: joined
    parts = .false.
    select type (M_b)
    type is (newton)
       if (.not. allocated(M_b % inner)) return
       parts = distributed(M_b % inner, joined)
       select type (inner => M_b % inner)
       type is (dense_direct)
          parts = .true.
       end select
    type is (gmres)
       parts = .true.
       if (allocated(M_b % preconditioner)) parts = distributed(M_b % preconditioner, joined)
    type is (gauss_seidel)
       parts = .not. joined
    type is (substructured)
       parts = .true.
    end select
  end function distributed

  !===================================================================!
  ! Returns the minimizer of rows: a copy of the minimizer of by,
  ! paired with the rows. Without by, or where by states no minimizer,
  ! the default the rows choose.
  !===================================================================!

  subroutine minimizer_of(rows, facts, M_b, by)

    type(residual_operator)      , intent(in)           :: rows
    type(block_facts)            , intent(in)           :: facts
    class(minimizer), allocatable, intent(out)          :: M_b
    type(discrete_minimizer)     , intent(in), optional :: by

    if (present(by)) then
       if (allocated(by % block)) then
          allocate(M_b, source=by % block)
          call paired_with(M_b, rows, facts)
          return
       end if
    end if
    call default_minimizer(facts, M_b, rows)

  end subroutine minimizer_of

  !===================================================================!
  ! Pairs a minimizer with rows: each minimizer in it reads from the
  ! rows what it needs.
  !
  !      newton          its inner minimizer, paired in turn
  !      elimination     the tying rows to remove; rows without them
  !                      are refused, and the reason is named
  !      gmres           its preconditioner, paired in turn
  !      gauss-seidel    the width of a block of the sweeps: the
  !                      components a point of the rows stores, the
  !                      primary law's and the connected law's (stride),
  !                      or the whole line at one moment where the rows
  !                      couple every point of a moment through the line;
  !                      of a join, the parts' unknowns of one moment
  !                      (moment_width); and the reactions of an integral
  !                      over the region, which no block relaxes
  !
  ! The sweeps and the exchange read one count of the components of a
  ! point: over several images the exchange's block is a point's tuple
  ! (system_solution), and the sweeps relax one block at a time, the
  ! block's owner and colour the exchange's,
  !
  !      unknowns   [ q_1  q'_1 | q_2  q'_2 | ... ]    stride 2
  !      exchange   [  block 1  |  block 2  | ... ]    width 2
  !      sweeps     [  block 1  |  block 2  | ... ]    block_width 2
  !
  ! so that a point whose primary law states fewer components than it
  ! stores is one block of both.
  !===================================================================!

  recursive subroutine paired_with(M_b, rows, facts)

    class(minimizer)       , intent(inout) :: M_b
    type(residual_operator), intent(in)    :: rows
    type(block_facts)      , intent(in)    :: facts

    select type (M_b)
    type is (newton)
       if (allocated(M_b % inner)) call paired_with(M_b % inner, rows, facts)
    type is (elimination)
       if (.not. allocated(rows % tying)) then
          error stop 'operation_minimization: an elimination removes the tying rows of the rows it is paired with, &
               &and these rows state none'
       end if
       M_b % eliminated = rows % tying
       if (allocated(M_b % inner)) call paired_with(M_b % inner, rows, facts)
    type is (gmres)
       if (allocated(M_b % preconditioner)) call paired_with(M_b % preconditioner, rows, facts)
    type is (gauss_seidel)
       M_b % block_width = width_of_a_block(rows, facts)
       ! the reactions of an integral over the region, whose rows read
       ! every point of their moment: out of their blocks
       if (allocated(rows % reaction_rows)) M_b % unrelaxed = rows % reaction_rows
    type is (spanning_tree)
       M_b % block_width = width_of_a_block(rows, facts)
       if (allocated(rows % reaction_rows)) M_b % unrelaxed = rows % reaction_rows
    end select

  end subroutine paired_with

  !===================================================================!
  ! Returns the width of a block a relaxation takes: the components of
  ! a moment where the rows state moments, else of a point, and of the
  ! whole line where the line is one block
  !===================================================================!

  pure integer function width_of_a_block(rows, facts) result(width)

    type(residual_operator), intent(in) :: rows
    type(block_facts)      , intent(in) :: facts

    if (rows % moment_width() > 0) then
       width = rows % moment_width()
    else
       width = rows % stride()
       if (facts % whole_line) width = rows % stride() * facts % cells
    end if

  end function width_of_a_block

  !===================================================================!
  ! Returns the default minimizer of the rows of a block.
  !
  !      space  tying  continued   the minimizer
  !      no     no                 newton(dense direct), 1e-13
  !      no     yes                newton(elimination(dense direct)), 1e-13
  !      yes    yes                newton(elimination(dense direct,
  !                                       equilibrated)), 1e-13
  !      yes    no     yes         newton(gmres(gauss-seidel(4), 60,
  !                                       1e-3)), 1e-13
  !      yes    no     no          newton(gmres(gauss-seidel(4), 60,
  !                                       1e-3)), newton's default
  !      a join, with space, no tying  newton(dense direct,
  !                                    equilibrated, block triangular),
  !                                    1e-13 continued, newton's default
  !                                    otherwise
  !
  ! Without space: Newton over a direct solve. Where the rows have tying
  ! rows, the elimination removes them first. Newton converges
  ! quadratically to round-off. The sensitivities read the converged
  ! state, so the tolerance is 1e-13.
  !
  ! With space: Newton over GMRES, restarted every 60 iterations. GMRES
  ! stops at a relative residual of 1e-3, the constant forcing term of
  ! Dembo, Eisenstat and Steihaug. GMRES is preconditioned by four block
  ! Gauss-Seidel sweeps. With two sweeps, GMRES(60) stagnates on the
  ! 32 x 32 box. Four sweeps solve that box in 26 s. A restart of 120
  ! with two sweeps takes 27 s, at twice the storage. A block of the
  ! sweeps is the components of one point. It is the whole line at one
  ! moment where the rows couple the points of a moment through the
  ! line: the conditions at one end of an open line, or a law projected
  ! on the cells of a line. A march continued from the instant before
  ! begins near the solution, so its first residual is not the scale of
  ! the law. Its tolerance is 1e-13, the rounding of the residual.
  !
  ! A join with space and without tying rows: Newton over a direct
  ! solve, the one Newton turns to where an iterative step stalls,
  ! factorised from the jacobian's entries by its block triangular form,
  ! the moments in the order they read each other, which over the
  ! join's parts on several images is the
  ! substructured solve (parted), each image's parts its interior and
  ! the points the cuts share its interface, the domain decomposition by
  ! the Schur complement. The sweeps of a join relax its moments, which
  ! no cut by its parts keeps whole (distributed).
  !
  ! With space and tying rows: the elimination, then a direct solve.
  ! These rows mix positions, rotations and reactions, of different
  ! units. The direct solve scales the rows, then the columns, to a
  ! largest entry of one before the LU factorisation (equilibrated).
  !
  ! Without rows, the default of the facts alone, not paired.
  !===================================================================!

  subroutine default_minimizer(facts, M_b, rows)

    type(block_facts)            , intent(in)           :: facts
    class(minimizer), allocatable, intent(out)          :: M_b
    type(residual_operator)      , intent(in), optional :: rows

    type(block_facts) :: own
    logical           :: joined

    own    = facts
    joined = .false.
    if (present(rows)) then
       own % tying = allocated(rows % tying)
       joined      = rows % is_join()
    end if
    if (own % with_space) then
       call require_images()
       if (own % tying) then
          M_b = newton(elimination(dense_direct(equilibrated=.true.)), tolerance=1.0e-13_dp)
       else if (joined .and. own % continued) then
          M_b = newton(dense_direct(equilibrated=.true., block_triangular=.true.), tolerance=1.0e-13_dp)
       else if (joined) then
          M_b = newton(dense_direct(equilibrated=.true., block_triangular=.true.))
       else if (own % continued) then
          M_b = newton(gmres(gauss_seidel(4), restart=60, tolerance=1.0e-3_dp), tolerance=1.0e-13_dp)
       else
          M_b = newton(gmres(gauss_seidel(4), restart=60, tolerance=1.0e-3_dp))
       end if
    else if (own % tying) then
       M_b = newton(elimination(dense_direct()), tolerance=1.0e-13_dp)
    else
       M_b = newton(dense_direct(), tolerance=1.0e-13_dp)
    end if
    if (present(rows)) call paired_with(M_b, rows, own)

  end subroutine default_minimizer

  !===================================================================!
  ! Solves a system by its minimizer M_b, from q, on the part of the
  ! rows' exchange (rows_exchange) with the owners of their unknowns:
  ! where they are several, each image solves its part of the rows, the
  ! partitioner's cut of the coupling of the rows' points, and the
  ! parts' owned entries are assembled whole; elsewhere, or without
  ! owners, the part is the whole. M_b, in its form over the part
  ! (parted), is paired with the part's rows, which it solves, from the
  ! facts of the block, and stated on them with their design as the
  ! stored input, its distribution the part. The state and the design,
  ! fields on the points, reach the part along the relation the cut
  ! wrote, and the state returns along it, the design of a join's part
  ! its parts' slices (part_design). inputs present, the rows' inputs
  ! at the solution, from which their jacobian there is formed.
  !
  !      q (whole) --restriction--> local --solve--> local --assembled--> q
  !      design    --restricted---> the part's design
  !
  ! preceding present, the solver of the system before, which this
  ! solver replaces on return: a chord Newton of M_b's kind, across
  ! blocks (operation_newton, chord_across_blocks), that solved
  ! as many unknowns whole, one step of a march before, solves this
  ! system from the factors of the jacobian it last formed, and forms
  ! another where a step against them does not halve the residual
  ! (operation_newton); otherwise M_b over the part, as above. The
  ! jacobian of a block changes by one step of the march from the
  ! block before, and its factors contract the rows of the next block
  ! as the chord method's contract the iterates of one block. Rows of
  ! another pattern or family of as many unknowns are solved against
  ! the factors too, and the halving re-forms the jacobian at their
  ! first step that does not contract.
  !===================================================================!

  subroutine system_solution(M_b, rows, facts, design, q, converged, owners, inputs, preceding)

    class(minimizer)               , intent(in)            :: M_b
    type(residual_operator)        , intent(in)            :: rows
    type(block_facts)              , intent(in)            :: facts
    type(stored_field)             , intent(in)            :: design
    real(dp)                       , intent(inout)         :: q(:)
    logical                        , intent(out)           :: converged
    integer                        , intent(in) , optional :: owners(:)
    type(stored_field), allocatable, intent(out), optional :: inputs(:)
    class(minimizer), allocatable, intent(inout), optional :: preceding

    class(minimizer), allocatable :: solver
    type(solve_result)            :: outcome
    type(exchange)                :: part
    type(residual_operator)       :: sub
    real(dp)        , allocatable :: local(:), y(:)
    real(dp)                      :: achieved

    part = rows_exchange(M_b, rows, owners)
    if (reuses(part)) then
       call move_alloc(preceding, solver)
       if (allocated(solver % observer)) deallocate(solver % observer)
       if (allocated(M_b % observer)) allocate(solver % observer, source=M_b % observer)
       select type (solver)
       type is (newton)
          solver % jacobian_reused = .true.
       end select
    else
       allocate(solver, source=parted(M_b, part))
    end if
    ! the rows themselves where the part is the whole, not a copy
    if (part % identity) then
       call stated_on(rows)
    else
       sub = rows % part_of(part)
       call stated_on(sub)
    end if
    local = part % restriction(q)
    call solver % solve(spread(0.0_dp, 1, size(local)), local, achieved)
    q = part % assembled(local)
    outcome   = solver % result()
    converged = outcome % converged()
    if (present(inputs) .and. converged) call rows_evaluated(rows, design, q, y, inputs)
    if (present(preceding)) call move_alloc(solver, preceding)

  contains

    ! whether the solver of the system before solves this one: a chord
    ! Newton of M_b's kind across blocks, of as many unknowns, the part
    ! the whole
    logical function reuses(whole)
      type(exchange), intent(in) :: whole
      reuses = .false.
      if (.not. present(preceding)) return
      if (.not. allocated(preceding)) return
      if (.not. whole % identity .or. .not. same_type_as(preceding, M_b)) return
      if (preceding % num_unknowns /= rows % num_unknowns()) return
      select type (preceding)
      type is (newton)
         reuses = preceding % chord .and. preceding % chord_across_blocks
      end select
    end function reuses

    ! the solver paired with the part's rows and stated on them, the
    ! part its distribution
    subroutine stated_on(part_rows)
      type(residual_operator), intent(in) :: part_rows
      call paired_with(solver, part_rows, facts)
      solver % distribution = part
      call stated(solver, part_rows, part_rows % part_design(part, design))
    end subroutine stated_on

  end subroutine system_solution

  !===================================================================!
  ! Returns the rows at q, y, and their inputs there, from which their
  ! jacobian at q is formed
  !===================================================================!

  subroutine rows_evaluated(rows, design, q, y, inputs)
    type(residual_operator)        , intent(in)  :: rows
    type(stored_field)             , intent(in)  :: design
    real(dp)                       , intent(in)  :: q(:)
    real(dp), allocatable          , intent(out) :: y(:)
    type(stored_field), allocatable, intent(out) :: inputs(:)
    type(newton)                                 :: solver
    call stated(solver, rows, design)
    call solver % evaluate(q, y, inputs)
  end subroutine rows_evaluated

  !===================================================================!
  ! States a minimizer on rows: their unknowns, their design the stored
  ! input, their coupling the sweeps' colouring; after an elimination a
  ! direct solve has no sweep
  !===================================================================!

  subroutine stated(solver, rows, design)
    class(minimizer)       , intent(inout) :: solver
    type(residual_operator), intent(in)    :: rows
    type(stored_field)     , intent(in)    :: design
    if (allocated(rows % tying)) then
       call solver % state(rows, rows % unknown_graph(), rows % unknown_domain(), rows % num_unknowns(), &
            & stored_inputs=[design])
    else
       call solver % state(rows, rows % unknown_graph(), rows % unknown_domain(), rows % num_unknowns(), &
            & stored_inputs=[design], coupling=rows % coupling())
    end if
  end subroutine stated

  !===================================================================!
  ! Ensures the rows' inputs at the block's unknowns, where the block
  ! has none
  !===================================================================!

  subroutine inputs_ensured(this, data, blk)
    class(discrete_minimizer), intent(in)    :: this
    class(minimand)          , intent(in)    :: data
    type(chain_block)        , intent(inout) :: blk
    real(dp), allocatable                    :: y(:)
    associate (u1 => this, u2 => data); end associate
    if (allocated(blk % inputs)) return
    call rows_evaluated(blk % rows, blk % design, blk % q, y, blk % inputs)
  end subroutine inputs_ensured

  !===================================================================!
  ! Returns the factors of a block: the jacobian of its rows at the
  ! solution on the part the block's exchange gives this image,
  ! transposed for the adjoint, stated on the inner minimizer of the
  ! block's newton. The part is the whole where an image forms the rows
  ! whole, and otherwise the rows it owns, formed from the part's
  ! inputs alone. The transpose reads the operator by its columns,
  ! which the terms the neighbours state in the rows of the halo
  ! complete (columns_completed): it is then the pattern reversed, on
  ! any number of images. The minimizer is its form over the part
  ! (parted), paired with the part's rows, its distribution the part.
  ! The jacobian is numbered, so that a direct
  ! minimizer keeps its factorisation for every right side substituted
  ! after. tolerance is the one of the block's newton; the solves are
  ! refined to it. The rows that read every point (summed rows) read
  ! beyond the halo once transposed: cut over the images, their
  ! transpose is not formed, and system is returned unallocated.
  !
  !      q (whole)  --restriction-->  local  --rows-->  J, owned rows
  !      J^T        J completed on the owned columns, reversed
  !===================================================================!

  subroutine factorised(this, data, blk, part, transposed, system, tolerance)

    class(discrete_minimizer)    , intent(in)    :: this
    class(minimand)              , intent(in)    :: data
    type(chain_block)            , intent(in)    :: blk
    type(exchange)               , intent(inout) :: part
    logical                      , intent(in)    :: transposed
    class(minimizer), allocatable, intent(out)   :: system
    real(dp)                     , intent(out)   :: tolerance

    class(minimizer)  , allocatable :: M_b, P_b
    type(residual_operator)         :: sub
    type(stencil)                   :: jacobian
    type(stored_field), allocatable :: inputs(:)
    integer           , allocatable :: rows(:), columns(:)
    real(dp)          , allocatable :: weights(:), local(:), y(:)
    logical                         :: defined

    call minimizer_of(blk % rows, data % facts(), M_b, this)
    tolerance = M_b % tolerance
    sub = blk % rows % part_of(part)
    if (transposed .and. allocated(part % summed_row)) then
       if (size(part % summed_row) > 0) return
    end if
    local = part % restriction(blk % q)
    call rows_evaluated(sub, sub % part_design(part, blk % design), local, y, inputs)
    call sub % explicit_jacobian(sub % unknown_graph(), sub % bind(inputs), 1, rows, columns, weights, defined)
    if (.not. defined) then
       error stop 'operation_minimization: the rows of a block state no explicit jacobian to factorise'
    end if
    if (transposed) call part % columns_completed(rows, columns, weights)
    jacobian = stencil(rows, columns, weights, spread(0.0_dp, 1, size(local)), 'explicit jacobian')
    if (transposed) call jacobian % reverse()
    systems_stated = systems_stated + 1
    call jacobian % versioned(systems_stated)
    allocate(P_b, source=parted(M_b, part))
    call move_alloc(P_b, M_b)
    call paired_with(M_b, sub, data % facts())
    select type (M_b)
    type is (newton)
       call move_alloc(M_b % inner, system)
    class default
       call move_alloc(M_b, system)
    end select
    system % distribution = part
    ! The coupling newton gives its inner minimizer: the rows' own, the
    ! jacobian's pattern after an elimination
    if (allocated(sub % tying)) then
       call system % state(jacobian, jacobian % pattern, sub % unknown_domain(), size(local), &
            & coupling=jacobian % pattern)
    else
       call system % state(jacobian, jacobian % pattern, sub % unknown_domain(), size(local), &
            & coupling=sub % coupling())
    end if

  end subroutine factorised

  !===================================================================!
  ! Returns the solution x of the system stated, J x = rhs, refined,
  ! x <- x + dx with J dx = rhs - J x by the system's own solve, until
  ! the imbalance is below the tolerance relative to the first, as
  ! newton drives a linear system: a direct system meets it at the
  ! first solve, an iterative one (GMRES to a relative residual of its
  ! own) in a few. A refinement that does not decrease the imbalance is
  ! at its rounding, and ends it. The system is stated on the block's
  ! part: it solves the part's entries of rhs, the restriction, and x
  ! is assembled whole from the parts' owned entries, both the identity
  ! where the part is the whole.
  !
  !      x = 0,  r = rhs - J x
  !      J dx = r,  x <- x + dx,  r = rhs - J x    until |r| <= tol |r_0|
  !                                                or |r| stops falling
  !===================================================================!

  subroutine substituted(system, part, rhs, tolerance, x, solves)

    class(minimizer)     , intent(inout)         :: system
    type(exchange)       , intent(in)            :: part
    real(dp)             , intent(in)            :: rhs(:), tolerance
    real(dp), allocatable, intent(out)           :: x(:)
    integer              , intent(out), optional :: solves

    type(solve_result)    :: outcome
    real(dp), allocatable :: b(:), r(:), dx(:), local(:)
    real(dp)              :: achieved, initial, imbalance, previous
    integer               :: it

    b = part % restriction(rhs)
    allocate(local(size(b)), dx(size(b)), source=0.0_dp)
    call system % imbalance(b, local, r)
    initial   = system % norm(r)
    imbalance = initial
    do it = 1, system % max_iterations
       if (imbalance <= tolerance * initial) exit
       dx = 0.0_dp
       call system % solve(r, dx, achieved)
       outcome = system % result()
       if (outcome % failed()) then
          error stop 'operation_minimization: a block''s linear system was not solved: ' // outcome % description()
       end if
       local = local + dx
       previous = imbalance
       call system % imbalance(b, local, r)
       imbalance = system % norm(r)
       if (imbalance >= previous) exit
    end do
    if (present(solves)) solves = it - 1
    x = part % assembled(local)

  end subroutine substituted

  !===================================================================!
  ! Returns whether the solver of the block, preceding, shares the
  ! chord's factors for the expansions along the design: a chord
  ! newton across blocks with chord_tangents, the part the whole
  !===================================================================!

  logical function chord_factors_shared(preceding, part)

    class(minimizer), allocatable, intent(in) :: preceding
    type(exchange)               , intent(in) :: part

    chord_factors_shared = .false.
    if (.not. allocated(preceding) .or. .not. part % identity) return
    select type (preceding)
    type is (newton)
       chord_factors_shared = preceding % chord .and. preceding % chord_across_blocks .and. preceding % chord_tangents .and. &
            & allocated(preceding % inner)
    end select

  end function chord_factors_shared

  !===================================================================!
  ! Returns the solution x of the system stated, J x = rhs, refined
  ! against the factors of the chord's jacobian J_c that the block's
  ! newton has formed, x <- x + dx with J_c dx = rhs - J x, J x the exact
  ! jacobian's product, until the imbalance is below the tolerance
  ! relative to the first, met, or stops falling short of it, not met:
  ! the exact solution to the tolerance, as substituted's, with no
  ! factors of J formed. The refinement contracts as the chord's steps
  ! contract the block.
  !
  !      x = 0,  r = rhs - J x
  !      J_c dx = r,  x <- x + dx,  r = rhs - J x  until |r| <= tol |r_0|
  !                                                or |r| stops falling
  !===================================================================!

  subroutine chord_substituted(system, chord, part, rhs, tolerance, x, solves, met)

    class(minimizer)             , intent(inout) :: system
    class(minimizer), allocatable, intent(inout) :: chord
    type(exchange)               , intent(in)    :: part
    real(dp)                     , intent(in)    :: rhs(:), tolerance
    real(dp), allocatable        , intent(out)   :: x(:)
    integer                      , intent(out)   :: solves
    logical                      , intent(out)   :: met

    type(solve_result)    :: outcome
    real(dp), allocatable :: b(:), r(:), dx(:), local(:)
    real(dp)              :: achieved, initial, imbalance, previous
    integer               :: it

    b = part % restriction(rhs)
    allocate(local(size(b)), dx(size(b)), source=0.0_dp)
    call system % imbalance(b, local, r)
    initial   = system % norm(r)
    imbalance = initial
    select type (chord)
    type is (newton)
       do it = 1, system % max_iterations
          if (imbalance <= tolerance * initial) exit
          dx = 0.0_dp
          call chord % inner % solve(r, dx, achieved)
          outcome = chord % inner % result()
          if (outcome % failed()) then
             error stop 'operation_minimization: an expansion was not solved against the chord''s factors: ' // &
                  & outcome % description()
          end if
          local = local + dx
          previous = imbalance
          call system % imbalance(b, local, r)
          imbalance = system % norm(r)
          if (imbalance >= previous) exit
       end do
    class default
       error stop 'operation_minimization: the chord''s factors are a newton''s'
    end select
    solves = it - 1
    met    = imbalance <= tolerance * initial
    x = part % assembled(local)

  end subroutine chord_substituted

  !===================================================================!
  ! Returns the solution x of J x = rhs, transposed for the adjoint, by
  ! the minimizer of the block on its rows linearized at the solution,
  ! part by part over the images: the transpose of rows that read every
  ! point, which no part forms alone. The linearized rows are a frozen
  ! matrix that reads no design: their stored input is the design their
  ! own declaration accepts, never the design of the rows they freeze,
  ! whose components per point the matrix does not declare.
  !===================================================================!

  subroutine linearized_solution(this, data, blk, transposed, rhs, x)
    class(discrete_minimizer), intent(in)    :: this
    class(minimand)          , intent(in)    :: data
    type(chain_block)        , intent(inout) :: blk
    logical                  , intent(in)    :: transposed
    real(dp)                 , intent(in)    :: rhs(:)
    real(dp), allocatable    , intent(out)   :: x(:)
    type(residual_operator)                  :: lin
    type(typed_field_domain)                 :: designs
    class(minimizer), allocatable            :: M_b
    logical                                  :: met
    integer                                  :: level
    call this % inputs_ensured(data, blk)
    lin = blk % rows % linearize(blk % rows % unknown_graph(), blk % rows % bind(blk % inputs), rhs, &
         & transposed=transposed, version_number=blk % rows % version())
    call minimizer_of(lin, data % facts(), M_b, this)
    allocate(x(size(rhs)), source=0.0_dp)
    designs = lin % design_fields()
    ! the solve prints no line, as a substitution against factors prints
    ! none
    level = verbosity
    call set_verbosity(0)
    call system_solution(M_b, lin, data % facts(), &
         & designs % design(spread(0.0_dp, 1, size(lin % at) * lin % designs)), x, met, owners=data % unknown_owners(blk))
    call set_verbosity(level)
    if (.not. met) error stop 'operation_minimization: a block''s linear system was not solved over its parts'
  end subroutine linearized_solution

  !===================================================================!
  ! Returns the tree of M_h: the march, then the minimizer of the rows
  ! of a block. Each inner minimizer is printed under the one it
  ! serves. The data each minimizer solves are printed in brackets
  ! above it.
  !===================================================================!

  function minimizer_tree(this) result(text)

    class(discrete_minimizer), intent(in)  :: this
    character(len=:)         , allocatable :: text

    class(minimizer), allocatable :: M_b
    character(len=24)             :: count

    text = ''
    if (this % design_stated) then
       write(count, '(i0)') this % design_iterations
       text = '(design) at most ' // trim(count) // ' iterates, each a march at the design, tolerance '
       write(count, '(es9.2)') this % design_tolerance
       text = text // trim(adjustl(count)) // ' of the first stationarity and of the first J; the penalty '
       text = text // trim(merge('averaged', 'rising  ', this % design_penalty == PENALTY_AVERAGED)) // ', a refusal by '
       text = text // trim(merge('the radius          ', 'the radius and shift', this % design_refusal == REFUSAL_BY_RADIUS))
       text = text // ', a BFGS update, where one, from the identity times '
       text = text // merge('s.y / s.s', 'y.y / s.y', this % bfgs_start == BFGS_START_STEP)
       text = text // new_line('a')
    end if
    write(count, '(i0)') this % blocks
    text = text // '(march) over ' // trim(count) // ' blocks, forward for the state, in reverse for the multipliers'
    if (allocated(this % block)) then
       text = text // minimizer_lines(this % block, 1, 'the rows of block b')
    else
       call default_minimizer(this % facts, M_b)
       text = text // minimizer_lines(M_b, 1, 'the rows of block b, the default minimizer')
    end if

  end function minimizer_tree

  !===================================================================!
  ! Returns the lines of M_b and of its inner minimizers, each line
  ! begun on a new line, indented three spaces a depth
  !===================================================================!

  recursive function minimizer_lines(M_b, depth, data) result(text)

    class(minimizer), intent(in)  :: M_b
    integer         , intent(in)  :: depth
    character(len=*), intent(in)  :: data
    character(len=:), allocatable :: text

    character(len=:), allocatable :: indent, line
    character(len=24)             :: number

    indent = new_line('a') // repeat('   ', depth)
    text   = indent // '[' // data // ']'
    write(number, '(es9.2)') M_b % tolerance
    select type (M_b)
    type is (newton)
       line = '(newton) tolerance ' // trim(adjustl(number))
       if (M_b % chord) line = line // ', the chord method'
       text = text // indent // line
       if (allocated(M_b % inner)) text = text // minimizer_lines(M_b % inner, depth + 1, 'the jacobian of the rows')
    type is (elimination)
       text = text // indent // '(elimination) of the tying rows'
       if (allocated(M_b % inner)) text = text // minimizer_lines(M_b % inner, depth + 1, 'the rows that remain')
    type is (gmres)
       write(number, '(i0)') M_b % restart
       text = text // indent // '(gmres) restarted every ' // trim(number)
       if (allocated(M_b % preconditioner)) then
          text = text // minimizer_lines(M_b % preconditioner, depth + 1, 'the linear system')
       end if
    type is (gauss_seidel)
       write(number, '(i0)') M_b % max_iterations
       text = text // indent // '(gauss-seidel) ' // trim(number) // ' sweeps'
    type is (dense_direct)
       if (M_b % equilibrated) then
          text = text // indent // '(dense direct) rows, then columns, scaled to a largest entry of one'
       else
          text = text // indent // '(dense direct)'
       end if
       if (M_b % block_triangular) text = text // ', the diagonal blocks of its block triangular form factorised'
    class default
       text = text // indent // '(' // M_b % name() // ')'
    end select

  end function minimizer_lines

  !===================================================================!
  ! Requires images: a build of one image under a launcher of several
  ! would run the whole problem once per process, and is refused. The
  ! launcher is read from OMPI_COMM_WORLD_SIZE or PMI_SIZE.
  !===================================================================!

  subroutine require_images()

    character(len=32) :: value
    integer           :: status, ranks

    if (num_images() > 1) return
    ranks = 1
    call get_environment_variable('OMPI_COMM_WORLD_SIZE', value, status=status)
    if (status /= 0) call get_environment_variable('PMI_SIZE', value, status=status)
    if (status == 0) read(value, *, iostat=status) ranks
    if (ranks > 1) then
       error stop 'operation_minimization: this program was built for one image, but the launcher &
            &started several processes; run it on one process, or build it with COARRAY=lib'
    end if

  end subroutine require_images

end module operation_minimization
