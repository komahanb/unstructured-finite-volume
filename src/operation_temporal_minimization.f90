!=====================================================================!
! Module that states a minimizer over an ordered dependency schedule.
!
! The base minimizer states one residual operator and solves one
! vector. A temporal solve is a different member of the same family: it
! owns a directed schedule of local rules, a data branch paired to that
! schedule, and a traversal that releases data once no later local
! rule depends on it. The local rule may itself contain a nonlinear
! minimizer; this type owns the schedule and the inner solver template,
! not the application object that constructs each local rule.
!
! What a solve is depends on what the minimizer was stated with:
!
!      stated with       solve is
!      a driver          the traversal of its schedule, no flat vector
!      a partition       a block Gauss-Seidel over the members in the
!                        order stated: each member solved by the inner
!                        minimizer with the others fixed, pass after
!                        pass until the residual meets the tolerance
!      neither           the inner minimizer's solve
!
! A partition labels each unknown with its member. With three instants
! of three unknowns each:
!
!      member_of       1 1 1 | 2 2 2 | 3 3 3
!      member_order    1 2 3
!
!      pass 1          solve 1 | seed 2 from 1, solve 2 | seed 3 from 2, solve 3
!      pass 2, ...     solve 1 | solve 2 | solve 3          until converged
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_temporal_minimization

  use iso_fortran_env            , only : int64
  use util_precision             , only : dp
  use graph_fractal              , only : graph
  use view_directed              , only : directed_graph
  use operation_action           , only : operation
  use operation_minimizer        , only : minimizer, state, restrict
  use relation_correspondence    , only : compact_labels
  use operation_minimizer        , only : solve_result, SOLVE_EVALUATED, SOLVE_STAGNATED, SOLVE_INNER_FAILED
  use operation_driver           , only : driver, pairing, vertex_rule
  use operation_residual_operator, only : residual_operator
  use field_calculus             , only : FIELD_REAL
  use field_stored               , only : stored_field
  use util_tally                 , only : tally
  use relation_correspondence    , only : correspondence, many_to_one, product, collapse, identity

  implicit none

  private

  public :: temporal_minimizer

  !-------------------------------------------------------------------!
  ! Type that models the temporal minimizer: the inner minimizer
  ! template, the partition of the unknowns into members and the order
  ! they are solved in, and the schedule when one is stated
  !-------------------------------------------------------------------!

  type, extends(minimizer) :: temporal_minimizer

     ! The minimizer of each member, or of the whole
     class(minimizer), allocatable :: inner

     ! The partition: each unknown's member, the members in the order
     ! solved, and whether a member is seeded from its predecessor
     integer, allocatable :: member_of(:)
     integer, allocatable :: member_order(:)
     logical              :: seed_from_previous = .false.

     ! The seed of a member from its predecessor as a linear transfer of
     ! every tuple, one matrix per member: the Taylor shift of the stored
     ! jet over the step between them; a plain copy when absent
     real(dp), allocatable :: seed_transfer(:,:,:)

     ! The schedule, when stated with a driver
     type(driver), private :: schedule
     logical     , private :: scheduled = .false.

   contains

     ! The minimizer's own procedures
     procedure :: name            => temporal_minimizer_name
     procedure :: state           => temporal_minimizer_state
     procedure :: restrict        => temporal_minimizer_restrict
     procedure :: bind_account    => temporal_minimizer_bind_account
     procedure :: storage_entries => temporal_minimizer_storage_entries

     ! The schedule, delegated to the driver, and the partition
     procedure :: pair_with
     procedure :: pairing_of
     procedure :: partition
     procedure :: visits
     procedure :: next_rule
     procedure :: complete
     procedure :: num_completed
     procedure :: advance
     procedure :: advance_with
     procedure :: set_rule
     procedure :: clear_rule
     procedure :: released_after
     procedure :: released_at
     procedure :: expired_at
     procedure :: live_after

     ! The solve: the schedule's traversal, the partition's sweeps, or
     ! the inner minimizer's
     procedure :: solve

     procedure, private, non_overridable :: partitioned_solve
     procedure, private, non_overridable :: local_stored
     procedure, private, non_overridable :: require_schedule
  end type temporal_minimizer

contains

  !===================================================================!
  ! Returns the name of this minimizer
  !===================================================================!

  pure function temporal_minimizer_name(this) result(name)

    class(temporal_minimizer), intent(in)  :: this
    character(len=:)         , allocatable :: name

    associate (u1 => this); end associate

    name = 'temporal minimizer'

  end function temporal_minimizer_name

  !===================================================================!
  ! States the minimizer. A temporal minimizer may be stated with an
  ! ordinary operation, in which case it delegates to its inner
  ! minimizer, or with a driver, in which case the driver is the
  ! schedule this object solves.
  !===================================================================!

  subroutine temporal_minimizer_state(this, action, context, unknown_domain, num_unknowns, &
       & num_components, coupling, stored_inputs)

    class(temporal_minimizer), intent(inout)        :: this
    class(operation)         , intent(in)           :: action
    class(directed_graph)    , intent(in)           :: context
    type(graph)              , intent(in)           :: unknown_domain
    integer                  , intent(in)           :: num_unknowns
    integer                  , intent(in), optional :: num_components
    class(directed_graph)    , intent(in), optional :: coupling
    type(stored_field)       , intent(in), optional :: stored_inputs(:)

    call this % initialize_residual_history()
    select type (scheduled_action => action)
    type is (driver)
       if (allocated(this % action)) deallocate(this % action)
       allocate(this % action, source=action)
       if (allocated(this % graph)) deallocate(this % graph)
       allocate(this % graph, source=context)
       if (allocated(this % coupling)) deallocate(this % coupling)
       if (present(coupling)) allocate(this % coupling, source=coupling)
       if (allocated(this % stored)) deallocate(this % stored)
       if (present(stored_inputs)) allocate(this % stored, source=stored_inputs)
       this % unknown_domain  = unknown_domain
       this % residual_domain = unknown_domain
       this % num_unknowns    = num_unknowns
       this % num_residuals   = num_unknowns
       this % num_components  = 1
       if (present(num_components)) this % num_components = max(num_components, 1)
       call this % declare_arguments(0)
       if (allocated(this % affine)) deallocate(this % affine)
       allocate(this % affine(0))
       this % schedule       = scheduled_action
       this % scheduled      = .true.
       this % diagonal_valid = .false.
    class default
       this % scheduled = .false.
       call state(this, action, context, unknown_domain, num_unknowns, &
            & num_components, coupling, stored_inputs)
    end select

  end subroutine temporal_minimizer_state

  !===================================================================!
  ! Pairs the schedule with a data branch, at a completed position
  ! where the branch stores the data live after that step
  !===================================================================!

  subroutine pair_with(this, connection, position)

    class(temporal_minimizer), intent(inout)        :: this
    type(pairing)            , intent(in)           :: connection
    integer                  , intent(in), optional :: position

    call this % require_schedule()
    call this % schedule % pair_with(connection, position)
    call this % initialize_residual_history()

  end subroutine pair_with

  !===================================================================!
  ! Returns the pairing the schedule is traversed with
  !===================================================================!

  function pairing_of(this) result(connection)

    class(temporal_minimizer), intent(in) :: this
    type(pairing)                         :: connection

    call this % require_schedule()
    connection = this % schedule % pairing_of()

  end function pairing_of

  !===================================================================!
  ! States the partition: each unknown's member, the order the members
  ! are solved in, whether a member is seeded from its predecessor,
  ! and the transfer of that seed, one square matrix over the tuple per
  ! member. Labels that are not positive, an order naming no member,
  ! or a transfer of another shape stop the program.
  !===================================================================!

  subroutine partition(this, member_of, member_order, seed_from_previous, seed_transfer)

    class(temporal_minimizer), intent(inout)        :: this
    integer                  , intent(in)           :: member_of(:), member_order(:)
    logical                  , intent(in), optional :: seed_from_previous
    real(dp)                 , intent(in), optional :: seed_transfer(:,:,:)

    integer            :: last_member
    character(len=250) :: message

    if (size(member_of) < 1) then
       error stop 'temporal_minimizer: a partition must label at least one unknown, but member_of is empty'
    end if
    if (size(member_order) < 1) then
       error stop 'temporal_minimizer: a partition must state at least one member, but member_order is empty'
    end if
    if (any(member_of < 1) .or. any(member_order < 1)) then
       write(message,'(a,i0,a,i0)') 'temporal_minimizer: partition labels must be positive; &
            &minval(member_of) = ', minval(member_of), ', minval(member_order) = ', minval(member_order)
       error stop trim(message)
    end if

    last_member = maxval(member_of)
    if (maxval(member_order) > last_member) then
       write(message,'(a,i0,a,i0)') 'temporal_minimizer: the member order must name a member of the &
            &partition; maxval(member_order) = ', maxval(member_order), ', last_member = ', last_member
       error stop trim(message)
    end if

    this % member_of          = member_of
    this % member_order       = member_order
    this % seed_from_previous = .false.
    if (present(seed_from_previous)) this % seed_from_previous = seed_from_previous
    if (allocated(this % seed_transfer)) deallocate(this % seed_transfer)
    if (present(seed_transfer)) then
       if (size(seed_transfer, 1) /= size(seed_transfer, 2)) then
          write(message,'(a,i0,a,i0)') 'temporal_minimizer: a seed transfer must be square over the &
               &tuple; size(seed_transfer,1) = ', size(seed_transfer, 1), &
               & ', size(seed_transfer,2) = ', size(seed_transfer, 2)
          error stop trim(message)
       end if
       if (size(seed_transfer, 3) /= last_member) then
          write(message,'(a,i0,a,i0)') 'temporal_minimizer: one seed transfer is required per member; &
               &size(seed_transfer,3) = ', size(seed_transfer, 3), ', last_member = ', last_member
          error stop trim(message)
       end if
       this % seed_transfer = seed_transfer
    end if

  end subroutine partition

  !===================================================================!
  ! Restricts the minimizer to the selected unknowns: their labels
  ! relabelled compactly in order of first appearance, the member order
  ! retaining the members the selection meets in their stated order,
  ! and the seed transfer of each retained member. The inner template
  ! is restricted by the selection itself. A schedule is over rules,
  ! not unknowns, and a scheduled minimizer refuses restriction.
  !
  !      member_of        1 1 2 2 3 3       selected 3 4 5 6
  !      restricted       1 1 2 2           members 2 and 3, now 1 and 2
  !===================================================================!

  subroutine temporal_minimizer_restrict(this, selected)

    class(temporal_minimizer), intent(inout) :: this
    integer                  , intent(in)    :: selected(:)

    integer, allocatable :: labels(:), members(:), order(:)
    integer              :: k, at, n
    character(len=250)   :: message

    if (this % scheduled) then
       error stop 'temporal_minimizer: a schedule is over rules, so restrict() does not apply to unknowns'
    end if
    call restrict(this, selected)
    if (allocated(this % member_of)) then
       if (any(selected > size(this % member_of))) then
          write(message,'(a,i0,a,i0)') 'temporal_minimizer: a restriction must select unknowns of &
               &the partition; maxval(selected) = ', maxval(selected), ', size(member_of) = ', &
               & size(this % member_of)
          error stop trim(message)
       end if
       call compact_labels(this % member_of(selected), labels, members)
       this % member_of = labels
       allocate(order(size(this % member_order)))
       n = 0
       do k = 1, size(this % member_order)
          at = findloc(members, this % member_order(k), dim=1)
          if (at == 0) cycle
          n = n + 1
          order(n) = at
       end do
       if (n < 1) then
          write(message,'(a,i0,a)') 'temporal_minimizer: the restriction meets none of the ', &
               & size(this % member_order), ' ordered members'
          error stop trim(message)
       end if
       this % member_order = order(1:n)
       if (allocated(this % seed_transfer)) this % seed_transfer = this % seed_transfer(:, :, members)
    end if
    if (allocated(this % inner)) call this % inner % restrict(selected)

  end subroutine temporal_minimizer_restrict

  !===================================================================!
  ! Returns the inner template's stored entries over the same unknowns
  !===================================================================!

  pure integer(int64) function temporal_minimizer_storage_entries(this, num_unknowns) result(entries)

    class(temporal_minimizer), intent(in) :: this
    integer                  , intent(in) :: num_unknowns

    entries = 0_int64
    if (allocated(this % inner)) entries = this % inner % storage_entries(num_unknowns)

  end function temporal_minimizer_storage_entries

  !===================================================================!
  ! Returns the order the schedule's rules are visited in
  !===================================================================!

  function visits(this) result(order)

    class(temporal_minimizer), intent(in) :: this
    integer, allocatable                  :: order(:)

    call this % require_schedule()
    order = this % schedule % visits()

  end function visits

  !===================================================================!
  ! Returns the vertex of the next rule to visit, zero once complete
  !===================================================================!

  integer function next_rule(this)
    class(temporal_minimizer), intent(in) :: this
    call this % require_schedule()
    next_rule = this % schedule % next_rule()
  end function next_rule

  !===================================================================!
  ! Returns whether every rule of the schedule has been visited
  !===================================================================!

  logical function complete(this)
    class(temporal_minimizer), intent(in) :: this
    call this % require_schedule()
    complete = this % schedule % complete()
  end function complete

  !===================================================================!
  ! Returns the number of steps of the schedule completed
  !===================================================================!

  integer function num_completed(this)
    class(temporal_minimizer), intent(in) :: this
    call this % require_schedule()
    num_completed = this % schedule % num_completed()
  end function num_completed

  !===================================================================!
  ! Advances the schedule by one step, its stored rule applied, and
  ! records the solve evaluated once the schedule is complete
  !===================================================================!

  subroutine advance(this, executed)
    class(temporal_minimizer), intent(inout)         :: this
    integer                  , intent(out), optional :: executed
    call this % require_schedule()
    call this % schedule % advance(this % graph, executed)
    if (this % schedule % complete()) then
       call this % initialize_residual_history()
       call this % record_result(0.0_dp, this % schedule % num_completed(), SOLVE_EVALUATED)
    end if
  end subroutine advance

  !===================================================================!
  ! Advances the schedule by one step with a rule given for it, not
  ! stored in the pairing, and records the solve evaluated once the
  ! schedule is complete
  !===================================================================!

  subroutine advance_with(this, rule, executed)
    class(temporal_minimizer), intent(inout)         :: this
    class(vertex_rule)       , intent(inout)         :: rule
    integer                  , intent(out), optional :: executed
    call this % require_schedule()
    call this % schedule % advance_with(this % graph, rule, executed)
    if (this % schedule % complete()) then
       call this % initialize_residual_history()
       call this % record_result(0.0_dp, this % schedule % num_completed(), SOLVE_EVALUATED)
    end if
  end subroutine advance_with

  !===================================================================!
  ! Stores the rule of a vertex of the schedule
  !===================================================================!

  subroutine set_rule(this, vertex, rule)
    class(temporal_minimizer), intent(inout) :: this
    integer                  , intent(in)    :: vertex
    class(operation)         , intent(in)    :: rule
    call this % require_schedule()
    call this % schedule % set_rule(vertex, rule)
  end subroutine set_rule

  !===================================================================!
  ! Removes the rule of a vertex of the schedule
  !===================================================================!

  subroutine clear_rule(this, vertex)
    class(temporal_minimizer), intent(inout) :: this
    integer                  , intent(in)    :: vertex
    call this % require_schedule()
    call this % schedule % clear_rule(vertex)
  end subroutine clear_rule

  !===================================================================!
  ! Returns the data releasable after one step, cumulatively: every
  ! datum whose last reader is this step or earlier
  !===================================================================!

  function released_after(this, step) result(vertices)

    class(temporal_minimizer), intent(in) :: this
    integer                  , intent(in) :: step
    integer, allocatable                  :: vertices(:)

    call this % require_schedule()
    vertices = this % schedule % released_after(step)

  end function released_after

  !===================================================================!
  ! Returns the data released at exactly one step
  !===================================================================!

  function released_at(this, step) result(vertices)
    class(temporal_minimizer), intent(in) :: this
    integer                  , intent(in) :: step
    integer, allocatable                  :: vertices(:)
    call this % require_schedule()
    vertices = this % schedule % released_at(step)
  end function released_at

  !===================================================================!
  ! Returns the data whose lifetime ends at one step: its final reads,
  ! then the data the step writes that no rule reads
  !===================================================================!

  function expired_at(this, step) result(vertices)
    class(temporal_minimizer), intent(in) :: this
    integer                  , intent(in) :: step
    integer, allocatable                  :: vertices(:)
    call this % require_schedule()
    vertices = this % schedule % expired_at(step)
  end function expired_at

  !===================================================================!
  ! Returns the data live after one step: written at that step or
  ! earlier and read by a later step, a restart state of the traversal
  !===================================================================!

  function live_after(this, step) result(vertices)
    class(temporal_minimizer), intent(in) :: this
    integer                  , intent(in) :: step
    integer, allocatable                  :: vertices(:)
    call this % require_schedule()
    vertices = this % schedule % live_after(step)
  end function live_after

  !===================================================================!
  ! Solves. Where a schedule is stated, solving is the traversal of
  ! that schedule; where a partition is, the block Gauss-Seidel over
  ! its members. Otherwise this object is a shell around its inner
  ! minimizer.
  !===================================================================!

  subroutine solve(this, rhs, x, achieved)

    class(temporal_minimizer), intent(inout) :: this
    real(dp)                 , intent(in)    :: rhs(:)
    real(dp)                 , intent(inout) :: x(:)
    real(dp)                 , intent(out)   :: achieved

    type(solve_result) :: outcome
    character(len=250) :: message

    if (this % scheduled) then
       if (size(rhs) /= 0 .or. size(x) /= 0) then
          write(message,'(a,i0,a,i0)') 'temporal_minimizer: a scheduled solve has no flat right &
               &side; size(rhs) = ', size(rhs), ', size(x) = ', size(x)
          error stop trim(message)
       end if
       call this % require_schedule()
       call this % schedule % evaluate(this % graph)
       achieved = 0.0_dp
       call this % initialize_residual_history()
       call this % record_result(achieved, size(this % schedule % visits()), SOLVE_EVALUATED)
       return
    end if

    if (allocated(this % member_of)) then
       call this % partitioned_solve(rhs, x, achieved)
       return
    end if

    if (.not. allocated(this % inner)) then
       error stop 'temporal_minimizer: solve() requires an inner minimizer, but this % inner is unallocated'
    end if

    if (allocated(this % coupling)) then
       if (allocated(this % stored)) then
          call this % inner % state(this % action, this % graph, this % unknown_domain, &
               & this % num_unknowns, num_components=this % num_components, &
               & coupling=this % coupling, stored_inputs=this % stored)
       else
          call this % inner % state(this % action, this % graph, this % unknown_domain, &
               & this % num_unknowns, num_components=this % num_components, &
               & coupling=this % coupling)
       end if
    else
       if (allocated(this % stored)) then
          call this % inner % state(this % action, this % graph, this % unknown_domain, &
               & this % num_unknowns, num_components=this % num_components, &
               & stored_inputs=this % stored)
       else
          call this % inner % state(this % action, this % graph, this % unknown_domain, &
               & this % num_unknowns, num_components=this % num_components)
       end if
    end if
    call this % initialize_residual_history()
    call this % inner % solve(rhs, x, achieved)
    outcome = this % inner % result()
    call this % record_residual_norm(this % inner % initial_residual_norm())
    call this % record_result(outcome % residual, outcome % iterations, outcome % reason)

  end subroutine solve

  !===================================================================!
  ! Solves by the block Gauss-Seidel over the members: in each pass,
  ! every member in the stated order is solved by a copy of the inner
  ! minimizer restricted to it, on the residual constrained to it with
  ! every other unknown fixed, its solution written into x before the
  ! next member is solved. The passes end when the residual meets the
  ! tolerance, when a pass leaves it unchanged (stagnated), or when an
  ! inner solve fails. The residual must be scalar in each unknown and
  ! its right hand side zero.
  !===================================================================!

  subroutine partitioned_solve(this, rhs, x, achieved)

    class(temporal_minimizer), intent(inout) :: this
    real(dp)                 , intent(in)    :: rhs(:)
    real(dp)                 , intent(inout) :: x(:)
    real(dp)                 , intent(out)   :: achieved

    type(residual_operator)         :: sub
    type(stored_field), allocatable :: inputs(:)
    class(minimizer)  , allocatable :: local
    real(dp)          , allocatable :: y(:), zeros(:), member_solution(:), previous_residual(:)
    integer           , allocatable :: member(:), previous(:)
    logical           , allocatable :: fixed(:)
    type(many_to_one)               :: unknowns_by_member
    integer                         :: pass, mm, m
    type(solve_result)              :: outcome
    character(len=250)              :: message

    if (.not. allocated(this % inner)) then
       error stop 'temporal_minimizer: partitioned_solve() requires an inner minimizer, but this % inner is unallocated'
    end if
    if (this % num_components /= 1) then
       write(message,'(a,i0)') 'temporal_minimizer: a partitioned residual must be scalar in each &
            &unknown; num_components = ', this % num_components
       error stop trim(message)
    end if
    if (size(x) /= this % num_unknowns .or. size(rhs) /= this % num_unknowns) then
       write(message,'(a,i0,a,i0,a,i0)') 'temporal_minimizer: a partitioned solve must be sized by &
            &its stated unknowns; size(x) = ', size(x), ', size(rhs) = ', size(rhs), &
            & ', num_unknowns = ', this % num_unknowns
       error stop trim(message)
    end if
    if (size(this % member_of) /= this % num_unknowns) then
       write(message,'(a,i0,a,i0)') 'temporal_minimizer: a partition must label every unknown; &
            &size(member_of) = ', size(this % member_of), ', num_unknowns = ', this % num_unknowns
       error stop trim(message)
    end if
    if (any(abs(rhs) > 0.0_dp)) then
       write(message,'(a,es12.5)') 'temporal_minimizer: a partitioned residual solve must have a &
            &zero right hand side; maxval(abs(rhs)) = ', maxval(abs(rhs))
       error stop trim(message)
    end if

    select type (residual => this % action)
    class is (residual_operator)
       fixed = residual % fixed_indicator()
       x(residual % fixed_unknowns()) = residual % fixed_values()
       unknowns_by_member = many_to_one(of=this % member_of, from=this % num_unknowns, to=maxval(this % member_of))

       call this % initialize_residual_history()
       call this % evaluate(x, y)
       achieved = this % norm(y - rhs)
       if (this % terminated(achieved, 0)) return

       do pass = 1, this % max_iterations
          previous_residual = y
          do mm = 1, size(this % member_order)
             m = this % member_order(mm)
             member = unknowns_by_member % preimage(m)
             if (size(member) < 1) cycle
             if (all(fixed(member))) cycle
             if (this % seed_from_previous .and. pass == 1 .and. mm > 1) then
                previous = unknowns_by_member % preimage(this % member_order(mm - 1))
                if (allocated(this % seed_transfer)) then
                   call seed_from_member(x, member, previous, this % seed_transfer(:, :, m))
                else
                   call seed_from_member(x, member, previous)
                end if
             end if
             sub = residual % constrain(member, x)
             if (residual % version() /= 0) then
                call sub % versioned(abs(residual % version()) * size(this % member_order) + m, &
                     & transposed=residual % transpose_version())
             end if
             call this % local_stored(residual, member, sub, inputs)
             ! The inner minimizer restricted to the member: each solver
             ! maps its own metadata and its children's
             allocate(local, source=this % inner)
             call local % restrict(member)
             if (allocated(inputs)) then
                call local % state(sub, sub % unknown_graph(), sub % unknown_domain(), sub % num_unknowns(), &
                     & stored_inputs=inputs)
             else
                call local % state(sub, sub % unknown_graph(), sub % unknown_domain(), sub % num_unknowns())
             end if
             allocate(zeros(sub % num_unknowns()), source=0.0_dp)
             member_solution = x(member)
             call local % solve(zeros, member_solution, achieved)
             outcome = local % result()
             if (outcome % failed()) then
                call this % evaluate(x, y)
                achieved = this % norm(y - rhs)
                call this % record_result(achieved, pass - 1, SOLVE_INNER_FAILED)
                return
             end if
             x(member) = member_solution
             deallocate(local)
             if (allocated(zeros)) deallocate(zeros)
             if (allocated(inputs)) deallocate(inputs)
          end do
          call this % evaluate(x, y)
          achieved = this % norm(y - rhs)
          if (this % terminated(achieved, pass)) exit
          if (all(y == previous_residual)) then
             call this % record_result(achieved, pass, SOLVE_STAGNATED)
             exit
          end if
       end do
    class default
       error stop 'temporal_minimizer: a partitioned solve requires this % action to be a &
            &residual_operator, but its dynamic type is not'
    end select

  end subroutine partitioned_solve

  !===================================================================!
  ! Returns the stored inputs restricted to a member. A stored input of
  ! a residual is a field on the residual's point domain P with one
  ! value per point; the constrained residual's points are the selected
  ! points, so the input restricted to the member is the field on the
  ! constrained residual's P' of the values at those points. Invalid
  ! input: a stored input that is not a real field on P with one value
  ! per point.
  !===================================================================!

  subroutine local_stored(this, residual, member, sub, inputs)

    class(temporal_minimizer)      , intent(in)  :: this
    class(residual_operator)       , intent(in)  :: residual
    integer                        , intent(in)  :: member(:)
    class(residual_operator)       , intent(in)  :: sub
    type(stored_field), allocatable, intent(out) :: inputs(:)

    real(dp), allocatable :: values(:)
    integer , allocatable :: points(:)
    type(graph)           :: whole, selected
    integer               :: i
    character(len=250)    :: message

    if (.not. allocated(this % stored)) return

    whole    = residual % design_domain()
    selected = sub % design_domain()
    points   = residual % selected_points(member)
    allocate(inputs(size(this % stored)))
    do i = 1, size(this % stored)
       if (this % stored(i) % value_kind() /= FIELD_REAL) then
          write(message,'(a,i0,a,i0)') 'temporal_minimizer: residual stored input ', i, &
               & ' must be a real field; value_kind() = ', this % stored(i) % value_kind()
          error stop trim(message)
       end if
       if (.not. this % stored(i) % defined_on(whole)) then
          write(message,'(a,i0,a)') 'temporal_minimizer: residual stored input ', i, &
               & ' is not defined on the residual''s point domain'
          error stop trim(message)
       end if
       if (this % stored(i) % num_components() /= 1 .or. &
            & this % stored(i) % num_entries() /= residual % num_points()) then
          write(message,'(a,i0,a,i0,a,i0,a,i0)') 'temporal_minimizer: residual stored input ', i, &
               & ' must have one value per point; num_components = ', &
               & this % stored(i) % num_components(), ', num_entries = ', &
               & this % stored(i) % num_entries(), ', num_points = ', residual % num_points()
          error stop trim(message)
       end if
       call this % stored(i) % real_vector(values)
       inputs(i) = stored_field(this % stored(i) % name(), selected, size(points))
       call inputs(i) % set_real_vector(values(points))
    end do

  end subroutine local_stored

  !===================================================================!
  ! Seeds a member's unknowns from its predecessor's:
  !
  !      given                          the member's seed
  !      a transfer T                   T times each tuple of the
  !                                     predecessor, tuple by tuple
  !      |member| = |previous|          x(previous)
  !      |member| = k |previous|        x(previous), repeated k times
  !      |previous| = k |member|        the last |member| of x(previous)
  !
  ! Any other pair of sizes stops the program.
  !===================================================================!

  subroutine seed_from_member(x, member, previous, transfer)

    real(dp), intent(inout)        :: x(:)
    integer , intent(in)           :: member(:), previous(:)
    real(dp), intent(in), optional :: transfer(:,:)

    integer                            :: pieces, i, width
    character(len=250)                 :: message
    class(correspondence), allocatable :: along

    if (size(previous) < 1) return

    ! Every tuple of the member is the transfer of the tuple at the
    ! same position of its predecessor
    if (present(transfer)) then
       width = size(transfer, 1)
       if (size(member) /= size(previous) .or. mod(size(member), width) /= 0) then
          write(message,'(a,i0,a,i0,a,i0)') 'temporal_minimizer: a seed transfer must map a &
               &predecessor of the same tuples; size(member) = ', size(member), &
               & ', size(previous) = ', size(previous), ', transfer width = ', width
          error stop trim(message)
       end if
       pieces = size(member) / width
       do i = 1, pieces
          x(member((i - 1) * width + 1:i * width)) = &
               & matmul(transfer, x(previous((i - 1) * width + 1:i * width)))
       end do
       return
    end if

    if (size(member) == size(previous)) then
       x(member) = x(previous)
    else if (mod(size(member), size(previous)) == 0) then
       ! every piece of the member a copy of the predecessor, along the
       ! pieces collapsed onto one, times the identity on a piece
       allocate(along, source=product(collapse(size(member) / size(previous)), identity(size(previous))))
       x(member) = along % copy(x(previous))
    else if (mod(size(previous), size(member)) == 0) then
       width = size(member)
       x(member) = x(previous(size(previous) - width + 1:))
    else
       write(message,'(a,i0,a,i0)') 'temporal_minimizer: a member must be seeded from a compatible &
            &predecessor; size(member) = ', size(member), ', size(previous) = ', size(previous)
       error stop trim(message)
    end if

  end subroutine seed_from_member

  !===================================================================!
  ! Requires a schedule: a call that reads one stops the program on a
  ! minimizer stated without a driver
  !===================================================================!

  subroutine require_schedule(this)

    class(temporal_minimizer), intent(in) :: this

    if (.not. this % scheduled) then
       error stop 'temporal_minimizer: this call requires a temporal schedule, but none is stated'
    end if

  end subroutine require_schedule

  !===================================================================!
  ! Binds the account of this minimizer and of its children
  !===================================================================!

  subroutine temporal_minimizer_bind_account(this, account)

    class(temporal_minimizer), intent(inout) :: this
    type(tally), pointer     , intent(in)    :: account

    this % account => account
    if (allocated(this % inner)) call this % inner % bind_account(account)

  end subroutine temporal_minimizer_bind_account

end module operation_temporal_minimization
