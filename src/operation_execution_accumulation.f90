!=====================================================================!
! A partition of the vertices of a prepared plan into a reverse side R
! and a forward side F for the accumulation of the partials of its
! outputs in its state inputs. Over the vertices the demanded outputs
! read (their live ancestry), with
!
!      in(v)     the state components the ancestry of v reads
!      u(v)      the demanded outputs whose ancestry contains v
!      rho_v = 1   v on the reverse side, beta_v = 1 v on R or its boundary
!
! the forward side computes, once, the sparse partials of each vertex
! in its inputs; the reverse side propagates, per output, the weights
! d(output)/d(vertex); a boundary vertex (in F, read by R or a root)
! combines the two. A path crosses from reverse to forward at most
! once; a path wholly on the reverse side ends at an input leaf, whose
! identity derivative is accumulated directly. This is the chain rule
! regrouped. The structural counts of edge visits and leaf
! accumulations, an upper bound of the work since zero weights are
! skipped at run time, are
!
!      C_f(v) = sum over operand slots of in(tail)
!      C_r(v) = (operand slots + [v a state leaf]) u(v)
!      C_b(v) = in(v) u(v)
!      G   = sum C_f(v) (1 - rho_v) + C_r(v) rho_v + C_b(v) (beta_v - rho_v)
!
!      rho_tail <= rho_head, beta_v >= rho_v, beta_tail >= rho_head, beta_root = 1
!
! Every constraint compares two variables, so the minimum of G is a
! weighted closure. Its Lagrangian is G plus one nonnegative multiplier
! times each inequality, a free multiplier times beta_root - 1, and
! the box-bound terms for rho and beta. The comparison constraints form
! a directed incidence matrix; their bounded relaxation is integral.
! Primal and dual optimality therefore have a minimum-cut/maximum-flow
! certificate, with no integer relaxation gap in this model. It is
! found exactly by a minimum cut; the flow value plus
! the constant of the reduction equals G at the cut (the certificate).
! B uses every output reaching v, so G bounds the boundary work; the
! exact recount uses the outputs reaching v through R alone. With every
! vertex on R, G is the work of the per-output reverse sweeps.
!
!      p = accumulation_partition(plan, selected, reverse_side)
!=====================================================================!
module operation_execution_accumulation
  use iso_fortran_env, only : int64
  use token_identity, only : token, next_token
  use util_maximum_flow, only : maximum_flow
  use operation_execution, only : execution_plan, execution_vertex, EXEC_VERTEX_LEAF, EXEC_ARGUMENT_STATE
  implicit none
  private
  public :: accumulation_partition, partition_costs

  ! Structural counts of a partition, and the certificate of a minimum
  type :: partition_costs
     integer(int64) :: all_reverse = 0, all_forward_bound = 0, cut_bound = 0, cut_exact = 0
     integer(int64) :: flow_value = 0, constant = 0
     integer :: reverse_vertices = 0, boundary_vertices = 0, forward_vertices = 0
     logical :: minimum = .false.
  end type

  ! Immutable data; a copy is the same partition and shares its identity
  type :: accumulation_partition
     private
     type(token) :: identity, plan
     integer :: vertices = 0, components = 0
     logical, allocatable :: demanded(:), reverse(:), boundary(:)
     ! the live forward vertices ascending; per vertex the state
     ! components of a forward vertex, input(input_start(v):input_start(v+1)-1)
     integer, allocatable :: forward(:), input_start(:), input(:)
     ! per output: the reverse and boundary vertices its root reaches
     ! through reverse vertices, operands first
     integer, allocatable :: path_start(:), path(:)
     type(partition_costs) :: report
   contains
     procedure :: identity_token => partition_identity
     procedure :: plan_identity, costs
     procedure :: num_vertices => partition_vertices
     procedure :: num_outputs => partition_outputs
     procedure :: reverse_side, boundary_side, demanded_outputs
     procedure :: forward_vertices, input_offsets, input_components, path_offsets, path_vertices
  end type

  interface accumulation_partition
     module procedure partitioned
  end interface

contains

  !===================================================================!
  ! The partition of a plan for its selected outputs (every output by
  ! default): the given reverse side, which must be closed under
  ! consumers, or the minimum of G
  !===================================================================!

  function partitioned(plan, selected, reverse_side) result(this)

    type(execution_plan), intent(in)           :: plan
    logical             , intent(in), optional :: selected(:), reverse_side(:)
    type(accumulation_partition)               :: this

    type(execution_vertex), allocatable :: node(:)
    integer(int64), allocatable :: inputs(:,:), reach(:,:), forward_cost(:), reverse_cost(:), boundary_cost(:)
    integer(int64), allocatable :: capacity(:)
    integer, allocatable :: in_count(:), root(:), compact(:), tail(:), head(:), mark(:), stack(:)
    logical, allocatable :: live(:), rho(:), beta(:), side(:), expanded(:)
    integer(int64) :: weight, infinite, flow, constant, boundary_work
    integer :: n, m, wi, wo, v, o, k, p, s, slots, filled, arcs, live_count, source, sink, top, a
    logical :: leaf

    n = plan % num_vertices(); m = plan % num_outputs()
    if (m == 0) error stop 'operation_execution_accumulation: a partition requires a prepared plan'
    node = plan % vertices()
    this % vertices = n; this % components = plan % num_components()
    allocate(this % demanded(m), source=.true.)
    if (present(selected)) then
       if (size(selected) /= m) error stop 'operation_execution_accumulation: one selection is required per output'
       this % demanded = selected
    end if
    allocate(root(m))
    do o = 1, m
       root(o) = plan % output(o)
       if (this % demanded(o) .and. plan % varied_multiplier(o) /= 0) &
            error stop 'operation_execution_accumulation: a demanded output varies no multiplier; lower it first'
    end do

    ! the live ancestry; operands precede their vertex
    allocate(live(n), source=.false.)
    do o = 1, m
       if (this % demanded(o)) live(root(o)) = .true.
    end do
    do v = n, 1, -1
       if (.not. live(v)) cycle
       if (node(v) % first > 0) live(node(v) % first) = .true.
       if (node(v) % second > 0) live(node(v) % second) = .true.
    end do

    ! in(v) and u(v), exactly, by bitsets
    wi = max(1, (this % components + 63)/64); wo = max(1, (m + 63)/64)
    allocate(inputs(wi, n), reach(wo, n), source=0_int64)
    allocate(in_count(n), source=0)
    do v = 1, n
       if (.not. live(v)) cycle
       if (state_leaf(node(v))) then
          k = node(v) % component
          inputs(k/64 + 1, v) = ibset(inputs(k/64 + 1, v), mod(k, 64))
       else
          if (node(v) % first > 0) inputs(:, v) = ior(inputs(:, v), inputs(:, node(v) % first))
          if (node(v) % second > 0) inputs(:, v) = ior(inputs(:, v), inputs(:, node(v) % second))
       end if
       in_count(v) = sum(popcnt(inputs(:, v)))
    end do
    call output_reach(.false.)

    ! the costs of each live vertex
    allocate(forward_cost(n), reverse_cost(n), boundary_cost(n), source=0_int64)
    do v = 1, n
       if (.not. live(v)) cycle
       slots = 0
       if (node(v) % first > 0) then
          slots = slots + 1; forward_cost(v) = forward_cost(v) + in_count(node(v) % first)
       end if
       if (node(v) % second > 0) then
          slots = slots + 1; forward_cost(v) = forward_cost(v) + in_count(node(v) % second)
       end if
       leaf = state_leaf(node(v))
       reverse_cost(v) = int(slots + merge(1, 0, leaf), int64) * use_of(v)
       boundary_cost(v) = int(in_count(v), int64) * use_of(v)
    end do
    this % report % all_reverse = sum(reverse_cost, mask=live)
    this % report % all_forward_bound = sum(forward_cost, mask=live)
    allocate(mark(n), source=0)
    do o = 1, m
       if (.not. this % demanded(o) .or. mark(root(o)) /= 0) cycle
       mark(root(o)) = 1
       this % report % all_forward_bound = this % report % all_forward_bound + boundary_cost(root(o))
    end do

    ! the cut: given, or the minimum by a maximum flow
    allocate(rho(n), beta(n), source=.false.)
    if (present(reverse_side)) then
       if (size(reverse_side) /= n) error stop 'operation_execution_accumulation: one side is required per vertex'
       rho = reverse_side .and. live
       do v = 1, n
          if (.not. live(v)) cycle
          do s = 1, 2
             p = operand(v, s)
             if (p == 0) cycle
             if (rho(p) .and. .not. rho(v)) &
                  error stop 'operation_execution_accumulation: the reverse side is closed under consumers'
          end do
       end do
       beta = rho
       do o = 1, m
          if (this % demanded(o)) beta(root(o)) = .true.
       end do
       do v = 1, n
          if (.not. rho(v)) cycle
          do s = 1, 2
             p = operand(v, s)
             if (p > 0) beta(p) = .true.
          end do
       end do
    else
       allocate(compact(n), source=0)
       live_count = 0
       do v = 1, n
          if (.not. live(v)) cycle
          live_count = live_count + 1; compact(v) = live_count
       end do
       source = 2*live_count + 1; sink = source + 1
       infinite = 1; constant = 0
       do v = 1, n
          if (.not. live(v)) cycle
          infinite = infinite + abs(reverse_cost(v) - forward_cost(v) - boundary_cost(v)) + boundary_cost(v)
          constant = constant + forward_cost(v)
       end do
       allocate(tail(7*live_count + m), head(7*live_count + m), capacity(7*live_count + m))
       arcs = 0
       do v = 1, n
          if (.not. live(v)) cycle
          k = compact(v)
          weight = reverse_cost(v) - forward_cost(v) - boundary_cost(v)
          if (weight < 0) then
             call arc(source, k, -weight); constant = constant + weight
          else if (weight > 0) then
             call arc(k, sink, weight)
          end if
          if (boundary_cost(v) > 0) call arc(live_count + k, sink, boundary_cost(v))
          call arc(k, live_count + k, infinite)
          do s = 1, 2
             p = operand(v, s)
             if (p == 0) cycle
             if (s == 2 .and. p == operand(v, 1)) cycle
             call arc(compact(p), k, infinite)
             call arc(k, live_count + compact(p), infinite)
          end do
       end do
       do o = 1, m
          if (this % demanded(o)) call arc(source, live_count + compact(root(o)), infinite)
       end do
       call maximum_flow(sink, tail(:arcs), head(:arcs), capacity(:arcs), source, sink, flow, side)
       do v = 1, n
          if (.not. live(v)) cycle
          rho(v) = side(compact(v)); beta(v) = side(live_count + compact(v))
       end do
       this % report % minimum = .true.
       this % report % flow_value = flow
       this % report % constant = constant
    end if
    this % reverse = rho
    this % boundary = beta .and. .not. rho .and. live

    ! G at the cut, and its exact recount
    this % report % cut_bound = sum(forward_cost, mask=live .and. .not. rho) + sum(reverse_cost, mask=rho) + &
         sum(boundary_cost, mask=this % boundary)
    if (this % report % minimum .and. this % report % flow_value + this % report % constant /= this % report % cut_bound) &
         error stop 'operation_execution_accumulation: the flow and the cut differ'
    call output_reach(.true.)
    boundary_work = 0
    do v = 1, n
       if (this % boundary(v)) boundary_work = boundary_work + int(in_count(v), int64) * use_of(v)
    end do
    this % report % cut_exact = sum(forward_cost, mask=live .and. .not. rho) + sum(reverse_cost, mask=rho) + boundary_work
    this % report % reverse_vertices = count(rho)
    this % report % boundary_vertices = count(this % boundary)
    this % report % forward_vertices = count(live .and. .not. rho)

    ! the forward vertices and their state components
    this % forward = pack([(v, v = 1, n)], live .and. .not. rho)
    allocate(this % input_start(n + 1), this % input(16))
    filled = 0
    do v = 1, n
       this % input_start(v) = filled + 1
       if (.not. live(v) .or. rho(v)) cycle
       do k = 1, wi
          weight = inputs(k, v)
          do while (weight /= 0)
             call push(this % input, filled, (k - 1)*64 + trailz(weight))
             weight = iand(weight, weight - 1)
          end do
       end do
    end do
    this % input_start(n + 1) = filled + 1
    this % input = this % input(:filled)

    ! the path of each demanded output, depth-first post-order through
    ! reverse vertices
    allocate(this % path_start(m + 1), this % path(16), stack(2*n + 2), expanded(2*n + 2))
    mark = 0; filled = 0
    do o = 1, m
       this % path_start(o) = filled + 1
       if (.not. this % demanded(o)) cycle
       top = 1; stack(1) = root(o); expanded(1) = .false.
       do while (top > 0)
          v = stack(top)
          if (expanded(top)) then
             top = top - 1
             call push(this % path, filled, v)
             cycle
          end if
          if (mark(v) == o) then
             top = top - 1
             cycle
          end if
          mark(v) = o; expanded(top) = .true.
          if (.not. rho(v)) cycle
          do s = 2, 1, -1
             a = operand(v, s)
             if (a == 0) cycle
             if (mark(a) == o) cycle
             top = top + 1; stack(top) = a; expanded(top) = .false.
          end do
       end do
    end do
    this % path_start(m + 1) = filled + 1
    this % path = this % path(:filled)
    this % plan = plan % identity_token()
    this % identity = next_token()

  contains

    integer function operand(v, s)
      integer, intent(in) :: v, s
      operand = node(v) % first
      if (s == 2) operand = node(v) % second
    end function

    integer(int64) function use_of(v)
      integer, intent(in) :: v
      use_of = sum(popcnt(reach(:, v)))
    end function

    ! the demanded outputs reaching each live vertex: through every
    ! consumer, or, restricted, through reverse vertices alone
    subroutine output_reach(restricted)
      logical, intent(in) :: restricted
      integer :: v, o, k
      reach = 0_int64
      do o = 1, m
         if (.not. this % demanded(o)) cycle
         k = o - 1
         reach(k/64 + 1, root(o)) = ibset(reach(k/64 + 1, root(o)), mod(k, 64))
      end do
      do v = n, 1, -1
         if (.not. live(v)) cycle
         if (restricted) then
            if (.not. rho(v)) cycle
         end if
         if (node(v) % first > 0) reach(:, node(v) % first) = ior(reach(:, node(v) % first), reach(:, v))
         if (node(v) % second > 0) reach(:, node(v) % second) = ior(reach(:, node(v) % second), reach(:, v))
      end do
    end subroutine

    subroutine arc(from, to, value)
      integer, intent(in) :: from, to
      integer(int64), intent(in) :: value
      arcs = arcs + 1
      tail(arcs) = from; head(arcs) = to; capacity(arcs) = value
    end subroutine

  end function partitioned

  pure logical function state_leaf(v)
    type(execution_vertex), intent(in) :: v
    state_leaf = v % kind == EXEC_VERTEX_LEAF .and. v % argument == EXEC_ARGUMENT_STATE
  end function

  pure subroutine push(array, count, value)
    integer, allocatable, intent(inout) :: array(:)
    integer, intent(inout) :: count
    integer, intent(in) :: value
    integer, allocatable :: grown(:)
    if (count == size(array)) then
       allocate(grown(2*size(array) + 16)); grown(:count) = array(:count)
       call move_alloc(grown, array)
    end if
    count = count + 1
    array(count) = value
  end subroutine

  !===================================================================!
  ! Queries; arrays are returned as copies
  !===================================================================!

  pure function partition_identity(this) result(identity)
    class(accumulation_partition), intent(in) :: this
    type(token) :: identity
    identity = this % identity
  end function

  ! The identity of the plan partitioned
  pure function plan_identity(this) result(identity)
    class(accumulation_partition), intent(in) :: this
    type(token) :: identity
    identity = this % plan
  end function

  pure function costs(this) result(report)
    class(accumulation_partition), intent(in) :: this
    type(partition_costs) :: report
    report = this % report
  end function

  pure integer function partition_vertices(this)
    class(accumulation_partition), intent(in) :: this
    partition_vertices = this % vertices
  end function

  pure integer function partition_outputs(this)
    class(accumulation_partition), intent(in) :: this
    partition_outputs = 0
    if (allocated(this % demanded)) partition_outputs = size(this % demanded)
  end function

  pure function reverse_side(this) result(side)
    class(accumulation_partition), intent(in) :: this
    logical, allocatable :: side(:)
    side = this % reverse
  end function

  pure function boundary_side(this) result(side)
    class(accumulation_partition), intent(in) :: this
    logical, allocatable :: side(:)
    side = this % boundary
  end function

  pure function demanded_outputs(this) result(demanded)
    class(accumulation_partition), intent(in) :: this
    logical, allocatable :: demanded(:)
    demanded = this % demanded
  end function

  pure function forward_vertices(this) result(vertices)
    class(accumulation_partition), intent(in) :: this
    integer, allocatable :: vertices(:)
    vertices = this % forward
  end function

  pure function input_offsets(this) result(offsets)
    class(accumulation_partition), intent(in) :: this
    integer, allocatable :: offsets(:)
    offsets = this % input_start
  end function

  pure function input_components(this) result(components)
    class(accumulation_partition), intent(in) :: this
    integer, allocatable :: components(:)
    components = this % input
  end function

  pure function path_offsets(this) result(offsets)
    class(accumulation_partition), intent(in) :: this
    integer, allocatable :: offsets(:)
    offsets = this % path_start
  end function

  pure function path_vertices(this) result(vertices)
    class(accumulation_partition), intent(in) :: this
    integer, allocatable :: vertices(:)
    vertices = this % path
  end function

end module operation_execution_accumulation
