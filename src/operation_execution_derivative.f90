!=====================================================================!
! The local derivatives of a prepared plan as an ordinary prepared
! plan. A linearization lowers each varied output to explicit tangent
! vertices, d(vertex)/d(lambda_k) at lambda = 0, by the forward rules
! of the CPU kernel, then lists for every lowered vertex its operand
! edges, first operand then second, each with a partial vertex formed
! from the existing instructions (or none for a unit partial) and a
! sign. Every vertex is interned by the criterion of execution_plan, so
! the extended plan numbers them as formed:
!
!      extended = original vertices | tangent vertices | partial vertices
!      output o = the lowered root of original output o, selector zero,
!                 or, where lowering is not supported, the original root
!                 and selector, evaluated and differentiated by the CPU
!                 backend on the original plan
!
! cpu_backend evaluates the extended plan and every derivative plan
! emitted from it; its Taylor terms differentiate them further. The
! reverse weights accumulated here are d(output)/d(vertex) of one
! evaluation, not constraint multipliers or discrete adjoints.
!
! Nomenclature, as operation_execution: q the state tuple of a point,
! z the designs, position the coordinates (x space, t time, y
! stochastic), lambda_k a varied constraint multiplier, R_j output j.
!
!      lin = execution_linearization(plan)
!      call lin % evaluate(work, q, z, values, position, selected)
!      call lin % gradient(work, j, value, dR_j/dq, dR_j/dz, dR_j/dx)
!      call lin % forward_action(work, dq, J dq, dz, dx)
!      call lin % transpose_action(work, w, J^T w ...)
!      call lin % emitted_jacobian(jacobian, output, argument, index)
!
! Structural rules only: a zero or a one formed by these rules is
! absorbed symbolically; no vertex is omitted for a numerical value.
! A unit step has a zero partial, as in the reverse kernel. A tangent
! through a step whose argument structurally reads lambda_k, or through
! an instruction without a rule, is not lowered: that output falls back
! to the CPU backend, which checks the step numerically.
!
! A partial whose domain excludes a value (a denominator, the base of a
! negative power, sqrt and log at zero) has a guard vertex. An evaluation
! forms the lowered values first; an output with a guard outside
! tiny <= |value| <= huge falls back to the CPU backend for that
! evaluation, so guarded edge partials are not formed at a zero,
! subnormal or non-finite guard value. The reverse kernel's skip of a
! zero weight decides, as before, whether a singular
! derivative is read. A finite partial whose value overflows is not
! guarded. The emitted Jacobian plan is an ordinary plan, not guarded.
!
! With an accumulation_partition of the extended plan, evaluate forms
! once the sparse tangents of the forward side the selected outputs
! reach, and partition_gradient accumulates each row in reverse over
! the reverse side only, combining the tangents at its boundary.
!=====================================================================!
module operation_execution_derivative
  use iso_fortran_env, only : int64
  use util_precision, only : dp
  use token_identity, only : token, next_token
  use operation_execution, only : execution_plan, execution_vertex, execution_workspace, execution_backend, cpu_backend
  use operation_execution, only : evaluate_vertices
  use operation_execution, only : EXEC_VERTEX_LEAF, EXEC_VERTEX_CONSTANT, EXEC_VERTEX_SUM, EXEC_VERTEX_DIFFERENCE
  use operation_execution, only : EXEC_VERTEX_PRODUCT, EXEC_VERTEX_QUOTIENT, EXEC_VERTEX_INTEGER_POWER
  use operation_execution, only : EXEC_VERTEX_REAL_POWER, EXEC_VERTEX_FUNCTION
  use operation_execution, only : EXEC_ARGUMENT_STATE, EXEC_ARGUMENT_DESIGN, EXEC_ARGUMENT_MULTIPLIER
  use operation_execution, only : EXEC_ARGUMENT_COORDINATE
  use operation_execution, only : EXEC_SINE, EXEC_COSINE, EXEC_EXPONENTIAL, EXEC_LOGARITHM, EXEC_SQUARE_ROOT
  use operation_execution, only : EXEC_UNIT_STEP, EXEC_POSITIVE_PART
  use operation_execution_accumulation, only : accumulation_partition
  implicit none
  private
  public :: execution_linearization, linearization_workspace

  ! Immutable data; a copy is the same linearization and shares its
  ! identity, as a copy of a plan does.
  type :: execution_linearization
     private
     type(execution_plan) :: original, extended
     integer :: lowered = 0
     ! per output: its root in the extended plan and whether it is lowered
     integer, allocatable :: root(:)
     logical, allocatable :: is_supported(:)
     ! per lowered vertex i: edges edge_start(i):edge_start(i+1)-1, each
     ! an operand (tail), a partial vertex (zero for one) and a sign
     integer, allocatable :: edge_start(:), edge_tail(:), edge_partial(:), edge_sign(:)
     ! per lowered vertex: the argument a leaf reads (zero otherwise) and
     ! its component (state) or field
     integer, allocatable :: leaf_argument(:), leaf_index(:)
     ! per output: its lowered ancestry, operands first, in the order of
     ! the plan's own ancestry; and its schedule, that ancestry followed
     ! by the partial vertices of its edges and their operands
     integer, allocatable :: seed_start(:), seed(:), schedule_start(:), schedule(:)
     ! per output: the vertices whose values the domains of its partial
     ! vertices require nonzero and finite (a denominator, the base of a
     ! negative power), and the state components its original ancestry
     ! reads, which a partial overwrites as gradient_of_output does
     integer, allocatable :: guard_start(:), guard(:), read_start(:), read(:)
     type(token) :: identity
   contains
     procedure :: num_outputs => linearization_outputs
     procedure :: num_edges, num_lowered, supported, accelerated, extended_plan, original_plan
     procedure :: evaluate, evaluation_vertices, gradient, forward_action, transpose_action, emitted_jacobian
     procedure :: partition_gradient
     procedure, private, non_overridable :: reverse, fallback_gradient, require_formed, require_epoch, require_evaluated
     procedure, private, non_overridable :: partition_tangents
  end type

  ! The mutable state of one execution context: the extended plan's
  ! forward values, the fallback's, reverse or forward weights, the
  ! linearization and outputs last evaluated, and the outputs of that
  ! evaluation whose partials the linearization forms (the others fall
  ! back to the CPU backend for that evaluation)
  type :: linearization_workspace
     private
     type(execution_workspace) :: execution, fallback
     real(dp), allocatable :: weights(:)
     integer, allocatable :: marks(:), order(:)
     integer :: mark = 0
     logical, allocatable :: evaluated(:), regular(:)
     type(token) :: frozen
     ! the structure of the partition last used, copied once per
     ! partition (structure); the partition of the last evaluation, the
     ! outputs whose tangents it formed, and the sparse tangents of the
     ! forward vertices, tangent(input_start(v):input_start(v+1)-1)
     type(token) :: structure, partitioned
     logical, allocatable :: reverse_node(:), boundary_node(:), partition_demanded(:), tangent_ready(:)
     integer, allocatable :: forward_order(:), input_start(:), input(:), path_start(:), path(:), needed(:)
     integer :: needed_mark = 0
     real(dp), allocatable :: tangent(:), accumulator(:)
  end type

  interface execution_linearization
     module procedure linearized
  end interface

contains

  !===================================================================!
  ! Forms the linearization of a prepared plan
  !===================================================================!

  function linearized(plan) result(this)

    type(execution_plan), intent(in) :: plan
    type(execution_linearization)    :: this

    type(execution_vertex), allocatable :: node(:)
    integer, allocatable :: table(:), visit(:), stack(:), list(:), tangent(:)
    integer, allocatable :: origin(:), selector(:), lowered_root(:), outputs(:), selectors(:)
    integer, allocatable :: seed_start(:), seed(:), schedule_start(:), schedule(:)
    integer, allocatable :: edge_start(:), edge_tail(:), edge_partial(:), edge_sign(:), edge_guard(:)
    integer, allocatable :: guard_start(:), guard(:), read_start(:), read(:), guard_mark(:), read_mark(:)
    logical, allocatable :: expanded(:), failed(:), done(:), in_seed(:), lowerable(:)
    integer :: n0, m, used, slots, version, length, one, zero, edges, lowered
    integer :: o, p, k, i, t, e, seeds, scheduled, f, s, partial, sense, pending_guard, guards, reads, components
    logical :: bad

    m = plan % num_outputs()
    if (m == 0) error stop 'operation_execution_derivative: a linearization requires a prepared plan'
    node = plan % vertices()
    n0 = size(node); used = n0; slots = 0
    allocate(table(0), visit(n0 + 64), stack(0), list(16), seed(16), schedule(16), source=0)
    allocate(expanded(0), edge_tail(16), edge_partial(16), edge_sign(16), edge_guard(16), guard(16), read(16))
    call rehash(4*n0 + 64)
    ! the constants zero and one are formed when first required
    version = 0; zero = 0; one = -1

    ! lowering: the tangents in each varied multiplier over the ancestry
    ! of the outputs it varies, operands first
    allocate(origin(m), selector(m), lowerable(m), done(m))
    do o = 1, m
       origin(o) = plan % output(o)
       selector(o) = plan % varied_multiplier(o)
    end do
    lowered_root = origin
    lowerable = .true.
    done = selector == 0
    allocate(tangent(n0), failed(n0))
    do o = 1, m
       if (done(o)) cycle
       k = selector(o)
       tangent = -1; failed = .false.
       do p = o, m
          if (selector(p) /= k) cycle
          call next_version(); length = 0
          call traverse(origin(p))
          do t = 1, length
             i = list(t)
             if (tangent(i) < 0) call tangent_of(i, k)
          end do
          done(p) = .true.
          if (failed(origin(p))) then
             lowerable(p) = .false.
          else
             lowered_root(p) = tangent(origin(p))
             if (lowered_root(p) == 0) lowered_root(p) = zero_node()
          end if
       end do
    end do
    lowered = used

    ! the lowered ancestry of each supported output
    allocate(seed_start(m + 1)); seeds = 0
    do o = 1, m
       seed_start(o) = seeds + 1
       if (.not. lowerable(o)) cycle
       call next_version(); length = 0
       call traverse(lowered_root(o))
       bad = .false.
       do t = 1, length
          if (.not. linearizable(node(list(t)))) bad = .true.
       end do
       if (bad) then
          lowerable(o) = .false.
          cycle
       end if
       do t = 1, length
          call push_int(seed, seeds, list(t))
       end do
    end do
    seed_start(m + 1) = seeds + 1

    ! the edges of every lowered vertex an ancestry reads, in operand
    ! order, the partials as the reverse kernel forms them
    allocate(in_seed(lowered), source=.false.)
    in_seed(seed(:seeds)) = .true.
    allocate(edge_start(lowered + 1)); edges = 0
    do i = 1, lowered
       edge_start(i) = edges + 1
       if (.not. in_seed(i)) cycle
       f = node(i) % first; s = node(i) % second
       ! the vertex a partial's domain requires nonzero and finite
       pending_guard = 0
       select case (node(i) % kind)
       case (EXEC_VERTEX_SUM)
          call push_edge(f, 0, 1); call push_edge(s, 0, 1)
       case (EXEC_VERTEX_DIFFERENCE)
          call push_edge(f, 0, 1); call push_edge(s, 0, -1)
       case (EXEC_VERTEX_PRODUCT)
          call push_edge(f, unit_or(s), 1); call push_edge(s, unit_or(f), 1)
       case (EXEC_VERTEX_QUOTIENT)
          ! 1/second, and -(value (1/second)) for the second operand
          pending_guard = s
          partial = one_node()
          partial = binary(EXEC_VERTEX_QUOTIENT, partial, s)
          call push_edge(f, partial, 1)
          partial = binary(EXEC_VERTEX_PRODUCT, i, partial)
          call push_edge(s, partial, -1)
       case (EXEC_VERTEX_INTEGER_POWER, EXEC_VERTEX_REAL_POWER)
          ! a negative exponent of the partial: its base
          if (node(i) % kind == EXEC_VERTEX_INTEGER_POWER) then
             if (nint(node(i) % coefficient) < 1) pending_guard = f
          else if (node(i) % coefficient < 1.0_dp) then
             pending_guard = f
          end if
          partial = power_partial(i)
          if (partial >= 0) call push_edge(f, partial, 1)
       case (EXEC_VERTEX_FUNCTION)
          ! (sqrt(first) 0.5)/first and 1/first
          if (node(i) % order == EXEC_SQUARE_ROOT .or. node(i) % order == EXEC_LOGARITHM) pending_guard = f
          call function_partial(i, partial, sense)
          if (sense /= 0) call push_edge(f, partial, sense)
       end select
    end do
    edge_start(lowered + 1) = edges + 1

    ! each schedule: the ancestry, then the closure of its partials
    allocate(schedule_start(m + 1)); scheduled = 0
    do o = 1, m
       schedule_start(o) = scheduled + 1
       if (.not. lowerable(o)) cycle
       call next_version(); length = 0
       call grow_visit()
       do t = seed_start(o), seed_start(o + 1) - 1
          i = seed(t)
          visit(i) = version
          call push_int(list, length, i)
       end do
       do t = seed_start(o), seed_start(o + 1) - 1
          i = seed(t)
          do e = edge_start(i), edge_start(i + 1) - 1
             p = edge_partial(e)
             if (p > 0) call traverse(p)
          end do
       end do
       do t = 1, length
          call push_int(schedule, scheduled, list(t))
       end do
    end do
    schedule_start(m + 1) = scheduled + 1

    ! the guards of each output's partials, each once
    allocate(guard_start(m + 1), guard_mark(lowered), source=0); guards = 0
    do o = 1, m
       guard_start(o) = guards + 1
       if (.not. lowerable(o)) cycle
       do t = seed_start(o), seed_start(o + 1) - 1
          i = seed(t)
          do e = edge_start(i), edge_start(i + 1) - 1
             p = edge_guard(e)
             if (p == 0) cycle
             if (guard_mark(p) == o) cycle
             guard_mark(p) = o
             call push_int(guard, guards, p)
          end do
       end do
    end do
    guard_start(m + 1) = guards + 1

    ! the state components each output's original ancestry reads
    components = plan % num_components()
    allocate(read_start(m + 1), read_mark(0:max(components, 1) - 1), source=0); reads = 0
    do o = 1, m
       read_start(o) = reads + 1
       if (.not. lowerable(o)) cycle
       call next_version(); length = 0
       call traverse(origin(o))
       do t = 1, length
          i = list(t)
          if (node(i) % kind /= EXEC_VERTEX_LEAF .or. node(i) % argument /= EXEC_ARGUMENT_STATE) cycle
          if (read_mark(node(i) % component) == o) cycle
          read_mark(node(i) % component) = o
          call push_int(read, reads, node(i) % component)
       end do
    end do
    read_start(m + 1) = reads + 1

    ! the extended plan; interning must leave the numbering unchanged
    allocate(outputs(m), selectors(m))
    do o = 1, m
       if (lowerable(o)) then
          outputs(o) = lowered_root(o); selectors(o) = 0
       else
          outputs(o) = origin(o); selectors(o) = selector(o)
       end if
    end do
    this % extended = execution_plan(node(:used), outputs, selectors, plan % num_designs(), plan % num_components())
    if (this % extended % num_vertices() /= used) &
         error stop 'operation_execution_derivative: interning renumbered the extended vertices'
    do o = 1, m
       if (this % extended % output(o) /= outputs(o)) &
            error stop 'operation_execution_derivative: interning moved an extended output'
    end do

    allocate(this % leaf_argument(lowered), this % leaf_index(lowered), source=0)
    do i = 1, lowered
       if (node(i) % kind /= EXEC_VERTEX_LEAF) cycle
       this % leaf_argument(i) = node(i) % argument
       this % leaf_index(i) = node(i) % field
       if (node(i) % argument == EXEC_ARGUMENT_STATE) this % leaf_index(i) = node(i) % component
    end do
    this % original = plan
    this % lowered = lowered
    this % root = outputs
    this % is_supported = lowerable
    this % edge_start = edge_start
    this % edge_tail = edge_tail(:edges); this % edge_partial = edge_partial(:edges); this % edge_sign = edge_sign(:edges)
    this % seed_start = seed_start; this % seed = seed(:seeds)
    this % schedule_start = schedule_start; this % schedule = schedule(:scheduled)
    this % guard_start = guard_start; this % guard = guard(:guards)
    this % read_start = read_start; this % read = read(:reads)
    this % identity = next_token()

  contains

    ! The tangent of original vertex i in lambda_k, by the forward rules
    ! of the CPU kernel; zero for none. Operands are formed first.
    subroutine tangent_of(i, k)
      integer, intent(in) :: i, k
      type(execution_vertex) :: v
      integer :: f, s, tf, ts, a, r, partial, sense
      v = node(i); f = v % first; s = v % second
      tf = 0; ts = 0; r = 0
      failed(i) = .false.
      if (f > 0) then
         tf = tangent(f); failed(i) = failed(f)
      end if
      if (s > 0) then
         ts = tangent(s); failed(i) = failed(i) .or. failed(s)
      end if
      select case (v % kind)
      case (EXEC_VERTEX_LEAF)
         if (v % argument == EXEC_ARGUMENT_MULTIPLIER .and. v % field == k) r = one_node()
      case (EXEC_VERTEX_CONSTANT)
         r = 0
      case (EXEC_VERTEX_SUM)
         r = add(tf, ts)
      case (EXEC_VERTEX_DIFFERENCE)
         r = subtract(tf, ts)
      case (EXEC_VERTEX_PRODUCT)
         ! tf second + first ts
         a = multiply(tf, s)
         r = multiply(f, ts)
         r = add(a, r)
      case (EXEC_VERTEX_QUOTIENT)
         ! (tf - value ts) / second
         a = multiply(i, ts)
         a = subtract(tf, a)
         r = divide(a, s)
      case (EXEC_VERTEX_INTEGER_POWER, EXEC_VERTEX_REAL_POWER)
         if (tf /= 0) then
            partial = power_partial(i)
            if (partial == 0) then
               r = tf
            else if (partial > 0) then
               r = multiply(partial, tf)
            end if
         end if
      case (EXEC_VERTEX_FUNCTION)
         if (v % order == EXEC_UNIT_STEP) then
            ! the kernel refuses a nonzero partial at run time; the
            ! structure cannot decide it, so the output falls back
            if (tf /= 0) failed(i) = .true.
         else if (.not. linearizable(v)) then
            failed(i) = .true.
         else if (tf /= 0) then
            call function_partial(i, partial, sense)
            a = multiply(partial, tf)
            r = signed(a, sense)
         end if
      case default
         failed(i) = .true.
      end select
      if (failed(i)) r = 0
      tangent(i) = r
    end subroutine

    ! The partial of a power in its operand: -1 for none (exponent zero),
    ! 0 for one (exponent one), else n first**(n-1) or p first**(p-1)
    integer function power_partial(i) result(partial)
      integer, intent(in) :: i
      integer :: n, c, f
      real(dp) :: exponent
      f = node(i) % first; exponent = node(i) % coefficient
      if (node(i) % kind == EXEC_VERTEX_INTEGER_POWER) then
         n = nint(exponent)
         if (n == 0) then
            partial = -1
            return
         else if (n == 1) then
            partial = 0
            return
         end if
         c = constant_node(real(n, dp))
         partial = unary(EXEC_VERTEX_INTEGER_POWER, f, 0, real(n - 1, dp))
      else
         c = constant_node(exponent)
         partial = unary(EXEC_VERTEX_REAL_POWER, f, 0, exponent - 1.0_dp)
      end if
      partial = multiply(c, partial)
    end function

    ! The first derivative of the function of vertex i, as
    ! derivative_table forms it, and its sign; sense zero for none
    subroutine function_partial(i, partial, sense)
      integer, intent(in) :: i
      integer, intent(out) :: partial, sense
      integer :: f, c
      f = node(i) % first; sense = 1; partial = 0
      select case (node(i) % order)
      case (EXEC_SINE)
         partial = unary(EXEC_VERTEX_FUNCTION, f, EXEC_COSINE, 0.0_dp)
      case (EXEC_COSINE)
         partial = unary(EXEC_VERTEX_FUNCTION, f, EXEC_SINE, 0.0_dp); sense = -1
      case (EXEC_EXPONENTIAL)
         partial = i
      case (EXEC_LOGARITHM)
         c = one_node()
         partial = binary(EXEC_VERTEX_QUOTIENT, c, f)
      case (EXEC_SQUARE_ROOT)
         ! (sqrt(first) 0.5) / first
         c = constant_node(0.5_dp)
         c = binary(EXEC_VERTEX_PRODUCT, i, c)
         partial = binary(EXEC_VERTEX_QUOTIENT, c, f)
      case (EXEC_POSITIVE_PART)
         partial = unary(EXEC_VERTEX_FUNCTION, f, EXEC_UNIT_STEP, 0.0_dp)
      case default
         sense = 0
      end select
    end subroutine

    integer function unit_or(a)
      integer, intent(in) :: a
      unit_or = a
      if (a == one) unit_or = 0
    end function

    integer function add(a, b) result(r)
      integer, value :: a, b
      if (a == 0) then
         r = b
      else if (b == 0) then
         r = a
      else
         r = binary(EXEC_VERTEX_SUM, a, b)
      end if
    end function

    integer function subtract(a, b) result(r)
      integer, value :: a, b
      integer :: z
      if (b == 0) then
         r = a
      else if (a == 0) then
         z = zero_node()
         r = binary(EXEC_VERTEX_DIFFERENCE, z, b)
      else
         r = binary(EXEC_VERTEX_DIFFERENCE, a, b)
      end if
    end function

    integer function multiply(a, b) result(r)
      integer, value :: a, b
      if (a == 0 .or. b == 0) then
         r = 0
      else if (a == one) then
         r = b
      else if (b == one) then
         r = a
      else
         r = binary(EXEC_VERTEX_PRODUCT, a, b)
      end if
    end function

    integer function divide(a, b) result(r)
      integer, value :: a, b
      r = 0
      if (a /= 0) r = binary(EXEC_VERTEX_QUOTIENT, a, b)
    end function

    integer function signed(a, sense) result(r)
      integer, value :: a, sense
      integer :: z
      r = a
      if (a == 0 .or. sense > 0) return
      z = zero_node()
      r = binary(EXEC_VERTEX_DIFFERENCE, z, a)
    end function

    integer function zero_node()
      if (zero == 0) zero = constant_node(0.0_dp)
      zero_node = zero
    end function

    integer function one_node()
      if (one < 0) one = constant_node(1.0_dp)
      one_node = one
    end function

    integer function constant_node(c)
      real(dp), value :: c
      constant_node = vertex_of(execution_vertex(EXEC_VERTEX_CONSTANT, 0, 0, 0, 0, 0, 0, c))
    end function

    integer function binary(kind, a, b)
      integer, value :: kind, a, b
      binary = vertex_of(execution_vertex(kind, a, b, 0, 0, 0, 0, 0.0_dp))
    end function

    integer function unary(kind, a, order, c)
      integer, value :: kind, a, order
      real(dp), value :: c
      unary = vertex_of(execution_vertex(kind, a, 0, 0, 0, order, 0, c))
    end function

    ! The interned vertex equal to v, appended if new
    integer function vertex_of(v) result(j)
      type(execution_vertex), intent(in) :: v
      type(execution_vertex), allocatable :: grown(:)
      integer :: slot
      slot = slot_of(v)
      j = table(slot)
      if (j /= 0) return
      if (used == size(node)) then
         allocate(grown(2*size(node) + 64)); grown(:used) = node(:used)
         call move_alloc(grown, node)
      end if
      used = used + 1; node(used) = v; table(slot) = used; j = used
      if (2*used > slots) call rehash(2*slots)
    end function

    integer function slot_of(v) result(slot)
      type(execution_vertex), intent(in) :: v
      integer :: j
      slot = int(modulo(iand(vertex_hash(v), huge(0_int64)), int(slots, int64))) + 1
      do
         j = table(slot)
         if (j == 0) exit
         if (same_vertex(node(j), v)) exit
         slot = modulo(slot, slots) + 1
      end do
    end function

    subroutine rehash(n)
      integer, intent(in) :: n
      integer :: j, slot
      slots = n
      deallocate(table); allocate(table(slots), source=0)
      do j = 1, used
         slot = slot_of(node(j))
         if (table(slot) == 0) table(slot) = j
      end do
    end subroutine

    subroutine push_edge(tail, partial, sense)
      integer, value :: tail, partial, sense
      integer :: count
      count = edges; call push_int(edge_tail, count, tail)
      count = edges; call push_int(edge_partial, count, partial)
      count = edges; call push_int(edge_sign, count, sense)
      count = edges; call push_int(edge_guard, count, pending_guard)
      edges = count
    end subroutine

    subroutine next_version()
      version = version + 1
    end subroutine

    subroutine grow_visit()
      integer, allocatable :: grown(:)
      if (size(visit) >= used) return
      allocate(grown(2*used + 64), source=0); grown(:size(visit)) = visit
      call move_alloc(grown, visit)
    end subroutine

    ! Appends to list the vertices reachable from start not yet visited
    ! under this version, in depth-first post-order, first operand first:
    ! the order of execution_plan's own ancestry
    subroutine traverse(start)
      integer, value :: start
      integer :: top, v, a
      call grow_visit()
      if (size(stack) < 2*used + 2) then
         deallocate(stack, expanded); allocate(stack(2*used + 2), expanded(2*used + 2))
      end if
      if (visit(start) == version) return
      top = 1; stack(1) = start; expanded(1) = .false.
      do while (top > 0)
         v = stack(top)
         if (expanded(top)) then
            top = top - 1
            call push_int(list, length, v)
            cycle
         end if
         if (visit(v) == version) then
            top = top - 1
            cycle
         end if
         visit(v) = version; expanded(top) = .true.
         a = node(v) % second
         if (a > 0) then
            if (visit(a) /= version) then
               top = top + 1; stack(top) = a; expanded(top) = .false.
            end if
         end if
         a = node(v) % first
         if (a > 0) then
            if (visit(a) /= version) then
               top = top + 1; stack(top) = a; expanded(top) = .false.
            end if
         end if
      end do
    end subroutine

  end function linearized

  !===================================================================!
  ! Queries
  !===================================================================!

  pure integer function linearization_outputs(this)
    class(execution_linearization), intent(in) :: this
    linearization_outputs = 0
    if (allocated(this % root)) linearization_outputs = size(this % root)
  end function

  pure integer function num_edges(this)
    class(execution_linearization), intent(in) :: this
    num_edges = 0
    if (allocated(this % edge_tail)) num_edges = size(this % edge_tail)
  end function

  ! The vertices of the lowered plan: original and tangent vertices
  pure integer function num_lowered(this)
    class(execution_linearization), intent(in) :: this
    num_lowered = this % lowered
  end function

  ! Whether output o is lowered and linearized, not a CPU fallback
  pure logical function supported(this, o)
    class(execution_linearization), intent(in) :: this
    integer, intent(in) :: o
    call require_formed(this)
    if (o < 1 .or. o > size(this % root)) error stop 'operation_execution_derivative: the plan has no such output'
    supported = this % is_supported(o)
  end function

  pure function extended_plan(this) result(plan)
    class(execution_linearization), intent(in) :: this
    type(execution_plan) :: plan
    plan = this % extended
  end function

  pure function original_plan(this) result(plan)
    class(execution_linearization), intent(in) :: this
    type(execution_plan) :: plan
    plan = this % original
  end function

  ! Whether the partials of output o at the point last evaluated are
  ! formed by the linearization; otherwise by the CPU backend
  pure logical function accelerated(this, work, o)
    class(execution_linearization), intent(in) :: this
    type(linearization_workspace) , intent(in) :: work
    integer, intent(in) :: o
    call require_evaluated(this, work, o)
    accelerated = work % regular(o)
  end function

  !===================================================================!
  ! The selected outputs (every output by default) at one point, in two
  ! forward passes of the extended plan:
  !
  !      1  the lowered ancestries of the selected linearized outputs
  !      2  the partial vertices of those outputs whose guards are
  !         regular, tiny <= |value| <= huge, and their operands
  !
  ! No vertex solely belonging to an unselected output is evaluated.
  ! Guarded edge partials at zero, subnormal or non-finite guard values
  ! are deferred to the CPU kernel. An output with a guard that is not
  ! regular, or without a linearization, falls back to the CPU backend on
  ! the original plan for this evaluation. With a backend both passes are
  ! offered to its evaluate_vertices, on the two parts of evaluation_vertices;
  ! a backend compiled for only one part falls back on the other. The
  ! second pass of an evaluation with such a fallback is a part of that
  ! schedule and is evaluated by the CPU function. An output not selected
  ! retains its entry. With a partition of the extended plan, the sparse
  ! tangents of the forward vertices its demanded regular outputs reach
  ! are formed once, for partition_gradient.
  !===================================================================!

  subroutine evaluate(this, work, q, z, values, position, selected, backend, partition)
    class(execution_linearization), intent(in)    :: this
    type(linearization_workspace) , intent(inout) :: work
    real(dp), intent(in)            :: q(0:), z(:)
    real(dp), intent(inout)         :: values(:)
    real(dp), intent(in), optional  :: position(:)
    logical , intent(in), optional  :: selected(:)
    class(execution_backend), intent(in), optional :: backend
    type(accumulation_partition), intent(in), optional :: partition
    type(cpu_backend) :: cpu
    type(token) :: undeclared
    logical, allocatable :: chosen(:)
    integer :: primal, count, o, t

    call require_formed(this)
    work % partitioned = undeclared
    if (size(values) /= size(this % root)) error stop 'operation_execution_derivative: one value is returned per output'
    allocate(chosen(size(this % root)), source=.true.)
    if (present(selected)) then
       if (size(selected) /= size(chosen)) error stop 'operation_execution_derivative: one selection is required per output'
       chosen = selected
    end if
    work % regular = chosen .and. this % is_supported
    count = 0
    call gather(work, this % seed_start, this % seed, work % regular, this % extended % num_vertices(), count, .false.)
    primal = count
    if (primal > 0) call forward_pass(1, primal, present(backend))
    do o = 1, size(chosen)
       if (.not. work % regular(o)) cycle
       do t = this % guard_start(o), this % guard_start(o + 1) - 1
          if (.not. regular_value(work % execution % vertex_value(this % guard(t)))) then
             work % regular(o) = .false.
             exit
          end if
       end do
    end do
    call gather(work, this % schedule_start, this % schedule, work % regular, this % extended % num_vertices(), count, &
         .true.)
    if (count > primal) &
         call forward_pass(primal + 1, count, present(backend) .and. all(work % regular .eqv. (chosen .and. this % is_supported)))
    do o = 1, size(chosen)
       if (work % regular(o)) values(o) = work % execution % vertex_value(this % root(o))
    end do
    if (any(chosen .and. .not. work % regular)) &
         call cpu % evaluate_outputs(this % original, q, z, work % fallback, values, position, &
         selected=chosen .and. .not. work % regular)
    work % frozen = this % identity
    work % evaluated = chosen
    if (present(partition)) call this % partition_tangents(work, partition)

  contains

    subroutine forward_pass(first, last, by_backend)
      integer, intent(in) :: first, last
      logical, intent(in) :: by_backend
      if (by_backend) then
         call backend % evaluate_vertices(this % extended, q, z, work % execution, work % order(first:last), position)
      else
         call evaluate_vertices(this % extended, q, z, work % execution, work % order(first:last), position)
      end if
    end subroutine

  end subroutine evaluate

  !===================================================================!
  ! The vertices of the extended plan evaluate forms for the selected
  ! outputs (every output by default) at a point where every guard is
  ! regular, in its order: the lowered ancestries, then the remaining
  ! partial closure; with primal, the ancestries alone. A caller may
  ! compile the two parts for a backend.
  !===================================================================!

  pure function evaluation_vertices(this, selected, primal) result(order)
    class(execution_linearization), intent(in) :: this
    logical, intent(in), optional :: selected(:), primal
    integer, allocatable :: order(:)
    type(linearization_workspace) :: scratch
    logical, allocatable :: chosen(:)
    integer :: count

    call require_formed(this)
    allocate(chosen(size(this % root)), source=.true.)
    if (present(selected)) then
       if (size(selected) /= size(chosen)) error stop 'operation_execution_derivative: one selection is required per output'
       chosen = selected
    end if
    chosen = chosen .and. this % is_supported
    count = 0
    call gather(scratch, this % seed_start, this % seed, chosen, this % extended % num_vertices(), count, .false.)
    if (present(primal)) then
       if (primal) then
          order = scratch % order(:count)
          return
       end if
    end if
    call gather(scratch, this % schedule_start, this % schedule, chosen, this % extended % num_vertices(), count, .true.)
    order = scratch % order(:count)
  end function

  !===================================================================!
  ! The partials of output o at the point last evaluated, as
  ! gradient_of_output: state_gradient(c) is overwritten for every state
  ! component the output's original ancestry reads and unchanged
  ! elsewhere; the partials in the design and the coordinates are
  ! written whole when requested. One reverse accumulation over the
  ! lowered ancestry, vertices in reverse order, edges in operand order.
  !===================================================================!

  pure subroutine gradient(this, work, output, value, state_gradient, design_gradient, position_gradient)
    class(execution_linearization), intent(in)    :: this
    type(linearization_workspace) , intent(inout) :: work
    integer , intent(in)            :: output
    real(dp), intent(out)           :: value
    real(dp), intent(inout)         :: state_gradient(0:)
    real(dp), intent(out), optional :: design_gradient(:), position_gradient(:)
    type(cpu_backend) :: cpu

    call require_evaluated(this, work, output)
    if (.not. work % regular(output)) then
       call cpu % gradient_of_output(this % original, output, work % fallback, value, state_gradient, &
            design_gradient, position_gradient)
       return
    end if
    if (size(state_gradient) < this % original % num_components()) &
         error stop 'operation_execution_derivative: the gradient is shorter than the tuple'
    value = work % execution % vertex_value(this % root(output))
    state_gradient(this % read(this % read_start(output):this % read_start(output + 1) - 1)) = 0.0_dp
    call reverse(this, work, this % seed(this % seed_start(output):this % seed_start(output + 1) - 1), &
         [this % root(output)], [1.0_dp], state_gradient, design_gradient, position_gradient)
  end subroutine

  !===================================================================!
  ! The sparse tangents, d(vertex)/d(state input), of the forward
  ! vertices that the boundary vertices of the evaluated regular outputs
  ! the partition demands read, each formed once, operands first, from
  ! the edge partials of this evaluation. A zero tangent entry is not
  ! propagated. The partition's structure is copied into the workspace
  ! once per partition.
  !===================================================================!

  subroutine partition_tangents(this, work, partition)
    class(execution_linearization), intent(in)    :: this
    type(linearization_workspace) , intent(inout) :: work
    type(accumulation_partition)  , intent(in)    :: partition
    type(token) :: identity, extended_identity
    integer :: o, t, v, e, k, tail
    real(dp) :: c

    identity = partition % plan_identity(); extended_identity = this % extended % identity_token()
    if (.not. identity % matches(extended_identity)) &
         error stop 'operation_execution_derivative: the partition is not of the extended plan'
    if (partition % num_outputs() /= size(this % root)) &
         error stop 'operation_execution_derivative: the partition has another number of outputs'
    identity = partition % identity_token()
    if (.not. work % structure % matches(identity)) then
       work % reverse_node = partition % reverse_side()
       work % boundary_node = partition % boundary_side()
       work % partition_demanded = partition % demanded_outputs()
       work % forward_order = partition % forward_vertices()
       work % input_start = partition % input_offsets()
       work % input = partition % input_components()
       work % path_start = partition % path_offsets()
       work % path = partition % path_vertices()
       if (allocated(work % tangent)) deallocate(work % tangent)
       if (allocated(work % needed)) deallocate(work % needed)
       allocate(work % tangent(size(work % input)), source=0.0_dp)
       allocate(work % needed(size(work % reverse_node)), source=0)
       work % needed_mark = 0
       work % structure = identity
    end if
    if (allocated(work % accumulator)) then
       if (size(work % accumulator) < this % original % num_components()) deallocate(work % accumulator)
    end if
    if (.not. allocated(work % accumulator)) &
         allocate(work % accumulator(0:max(this % original % num_components(), 1) - 1), source=0.0_dp)
    work % tangent_ready = work % evaluated .and. work % regular .and. work % partition_demanded

    ! the forward vertices required: the boundary of each path, then
    ! their operands, consumers first
    if (work % needed_mark == huge(0)) then
       work % needed = 0; work % needed_mark = 0
    end if
    work % needed_mark = work % needed_mark + 1
    associate(mark => work % needed_mark)
    do o = 1, size(this % root)
       if (.not. work % tangent_ready(o)) cycle
       do t = work % path_start(o), work % path_start(o + 1) - 1
          v = work % path(t)
          if (work % boundary_node(v)) work % needed(v) = mark
       end do
    end do
    do t = size(work % forward_order), 1, -1
       v = work % forward_order(t)
       if (work % needed(v) /= mark) cycle
       do e = this % edge_start(v), this % edge_start(v + 1) - 1
          work % needed(this % edge_tail(e)) = mark
       end do
    end do
    ! their tangents, operands first, scattered through the accumulator
    do t = 1, size(work % forward_order)
       v = work % forward_order(t)
       if (work % needed(v) /= mark) cycle
       if (this % leaf_argument(v) == EXEC_ARGUMENT_STATE) then
          work % tangent(work % input_start(v)) = 1.0_dp
          cycle
       end if
       do e = this % edge_start(v), this % edge_start(v + 1) - 1
          tail = this % edge_tail(e)
          do k = work % input_start(tail), work % input_start(tail + 1) - 1
             c = work % tangent(k)
             if (c == 0.0_dp) cycle
             if (this % edge_partial(e) > 0) c = work % execution % vertex_value(this % edge_partial(e)) * c
             if (this % edge_sign(e) > 0) then
                work % accumulator(work % input(k)) = work % accumulator(work % input(k)) + c
             else
                work % accumulator(work % input(k)) = work % accumulator(work % input(k)) - c
             end if
          end do
       end do
       do k = work % input_start(v), work % input_start(v + 1) - 1
          work % tangent(k) = work % accumulator(work % input(k))
          work % accumulator(work % input(k)) = 0.0_dp
       end do
    end do
    end associate
    work % partitioned = partition % identity_token()
  end subroutine

  !===================================================================!
  ! The partials of output o in the state at the point last evaluated
  ! with this partition, as gradient: the original read set zeroed, then
  ! one reverse sweep over the output's path, a zero weight skipped. A
  ! reverse vertex propagates through its edges; a boundary vertex adds
  ! its weight times its tangent and propagates nothing. An output that
  ! is not regular in this evaluation falls back to the CPU backend; one
  ! the partition does not demand is formed by gradient.
  !===================================================================!

  pure subroutine partition_gradient(this, work, partition, output, value, state_gradient)
    class(execution_linearization), intent(in)    :: this
    type(linearization_workspace) , intent(inout) :: work
    type(accumulation_partition)  , intent(in)    :: partition
    integer , intent(in)    :: output
    real(dp), intent(out)   :: value
    real(dp), intent(inout) :: state_gradient(0:)
    type(cpu_backend) :: cpu
    type(token) :: identity
    integer :: t, v, e, k, tail
    real(dp) :: w, c

    call require_evaluated(this, work, output)
    if (.not. work % regular(output)) then
       call cpu % gradient_of_output(this % original, output, work % fallback, value, state_gradient)
       return
    end if
    identity = partition % identity_token()
    if (.not. work % partitioned % matches(identity)) &
         error stop 'operation_execution_derivative: the workspace was not evaluated with this partition'
    if (.not. work % tangent_ready(output)) then
       call this % gradient(work, output, value, state_gradient)
       return
    end if
    if (size(state_gradient) < this % original % num_components()) &
         error stop 'operation_execution_derivative: the gradient is shorter than the tuple'
    value = work % execution % vertex_value(this % root(output))
    state_gradient(this % read(this % read_start(output):this % read_start(output + 1) - 1)) = 0.0_dp
    call reserve(work, this % lowered)
    do t = work % path_start(output), work % path_start(output + 1) - 1
       work % weights(work % path(t)) = 0.0_dp
    end do
    work % weights(this % root(output)) = 1.0_dp
    do t = work % path_start(output + 1) - 1, work % path_start(output), -1
       v = work % path(t); w = work % weights(v)
       if (w == 0.0_dp) cycle
       if (work % boundary_node(v)) then
          do k = work % input_start(v), work % input_start(v + 1) - 1
             state_gradient(work % input(k)) = state_gradient(work % input(k)) + w * work % tangent(k)
          end do
          cycle
       end if
       if (this % leaf_argument(v) == EXEC_ARGUMENT_STATE) &
            state_gradient(this % leaf_index(v)) = state_gradient(this % leaf_index(v)) + w
       do e = this % edge_start(v), this % edge_start(v + 1) - 1
          c = w
          if (this % edge_partial(e) > 0) c = w * work % execution % vertex_value(this % edge_partial(e))
          tail = this % edge_tail(e)
          if (this % edge_sign(e) > 0) then
             work % weights(tail) = work % weights(tail) + c
          else
             work % weights(tail) = work % weights(tail) - c
          end if
       end do
    end do
  end subroutine

  !===================================================================!
  ! J d over the outputs last evaluated: actions(o) = sum of the partials
  ! of output o times the directions, one forward accumulation over the
  ! union of their ancestries; other entries retained. A direction not
  ! given is zero.
  !===================================================================!

  pure subroutine forward_action(this, work, state_direction, actions, design_direction, position_direction)
    class(execution_linearization), intent(in)    :: this
    type(linearization_workspace) , intent(inout) :: work
    real(dp), intent(in)           :: state_direction(0:)
    real(dp), intent(inout)        :: actions(:)
    real(dp), intent(in), optional :: design_direction(:), position_direction(:)
    logical, allocatable :: chosen(:)
    integer, allocatable :: path(:)
    real(dp), allocatable :: g(:), dg(:), pg(:)
    integer :: count, t, i, e, o, n
    real(dp) :: v, c

    call require_epoch(this, work)
    if (size(state_direction) < this % original % num_components()) &
         error stop 'operation_execution_derivative: the direction is shorter than the tuple'
    if (size(actions) /= size(this % root)) error stop 'operation_execution_derivative: one action is returned per output'
    chosen = work % evaluated .and. work % regular
    count = 0
    call gather(work, this % seed_start, this % seed, chosen, this % extended % num_vertices(), count, .false.)
    path = work % order(:count)
    call reserve(work, this % lowered)
    do t = 1, count
       i = path(t); v = 0.0_dp
       select case (this % leaf_argument(i))
       case (EXEC_ARGUMENT_STATE)
          v = state_direction(this % leaf_index(i))
       case (EXEC_ARGUMENT_DESIGN)
          if (present(design_direction)) v = design_direction(this % leaf_index(i))
       case (EXEC_ARGUMENT_COORDINATE)
          if (present(position_direction)) v = position_direction(this % leaf_index(i))
       end select
       do e = this % edge_start(i), this % edge_start(i + 1) - 1
          c = work % weights(this % edge_tail(e))
          ! a zero tangent contributes nothing, its partial not read
          if (c == 0.0_dp) cycle
          if (this % edge_partial(e) > 0) c = work % execution % vertex_value(this % edge_partial(e)) * c
          if (this % edge_sign(e) > 0) then
             v = v + c
          else
             v = v - c
          end if
       end do
       work % weights(i) = v
    end do
    do o = 1, size(chosen)
       if (chosen(o)) actions(o) = work % weights(this % root(o))
    end do
    n = this % original % num_components()
    do o = 1, size(chosen)
       if (.not. work % evaluated(o) .or. work % regular(o)) cycle
       allocate(g(0:n - 1))
       if (present(design_direction)) allocate(dg(size(design_direction)))
       if (present(position_direction)) allocate(pg(size(position_direction)))
       call fallback_gradient(this, work, o, g, dg, pg)
       actions(o) = dot_product(g, state_direction(0:n - 1))
       if (allocated(dg)) actions(o) = actions(o) + dot_product(dg, design_direction)
       if (allocated(pg)) actions(o) = actions(o) + dot_product(pg, position_direction)
       deallocate(g)
       if (allocated(dg)) deallocate(dg)
       if (allocated(pg)) deallocate(pg)
    end do
  end subroutine

  !===================================================================!
  ! J^T w over the outputs last evaluated: one reverse accumulation over
  ! the union of their ancestries, each root weighted by its output's
  ! weight. The adjoints are written whole.
  !===================================================================!

  pure subroutine transpose_action(this, work, output_weights, state_adjoint, design_adjoint, position_adjoint)
    class(execution_linearization), intent(in)    :: this
    type(linearization_workspace) , intent(inout) :: work
    real(dp), intent(in)            :: output_weights(:)
    real(dp), intent(out)           :: state_adjoint(0:)
    real(dp), intent(out), optional :: design_adjoint(:), position_adjoint(:)
    logical, allocatable :: chosen(:)
    integer, allocatable :: path(:)
    real(dp), allocatable :: g(:), dg(:), pg(:)
    integer :: count, o, n

    call require_epoch(this, work)
    if (size(output_weights) /= size(this % root)) error stop 'operation_execution_derivative: one weight is required per output'
    n = this % original % num_components()
    if (size(state_adjoint) < n) error stop 'operation_execution_derivative: the adjoint is shorter than the tuple'
    state_adjoint = 0.0_dp
    chosen = work % evaluated .and. work % regular
    count = 0
    call gather(work, this % seed_start, this % seed, chosen, this % extended % num_vertices(), count, .false.)
    path = work % order(:count)
    call reverse(this, work, path, pack(this % root, chosen), pack(output_weights, chosen), state_adjoint, &
         design_adjoint, position_adjoint)
    do o = 1, size(chosen)
       if (.not. work % evaluated(o) .or. work % regular(o)) cycle
       allocate(g(0:n - 1))
       if (present(design_adjoint)) allocate(dg(size(design_adjoint)))
       if (present(position_adjoint)) allocate(pg(size(position_adjoint)))
       call fallback_gradient(this, work, o, g, dg, pg)
       state_adjoint(0:n - 1) = state_adjoint(0:n - 1) + output_weights(o) * g
       if (allocated(dg)) design_adjoint = design_adjoint + output_weights(o) * dg
       if (allocated(pg)) position_adjoint = position_adjoint + output_weights(o) * pg
       deallocate(g)
       if (allocated(dg)) deallocate(dg)
       if (allocated(pg)) deallocate(pg)
    end do
  end subroutine

  !===================================================================!
  ! The demanded sparse Jacobian of the selected supported outputs as
  ! an ordinary prepared plan, by emitted reverse accumulation over the
  ! extended plan: entry e is the partial of output entry_output(e) in
  ! the leaf entry_argument(e) (EXEC_ARGUMENT_STATE, _DESIGN or
  ! _COORDINATE) of component or field entry_index(e); per output the
  ! state, then designs, then coordinates, each ascending; one entry per
  ! leaf the lowered ancestry reads, a structurally zero one a zero
  ! constant. State partials by default. Its size grows with the
  ! ancestries of the selection, so callers bound the selection. Fallback
  ! outputs have no entries; with no entry the plan is not prepared.
  !===================================================================!

  subroutine emitted_jacobian(this, jacobian, entry_output, entry_argument, entry_index, selected, state, design, position)
    class(execution_linearization), intent(in)  :: this
    type(execution_plan)          , intent(out) :: jacobian
    integer, allocatable          , intent(out) :: entry_output(:), entry_argument(:), entry_index(:)
    logical, intent(in), optional :: selected(:), state, design, position
    type(execution_vertex), allocatable :: node(:)
    integer, allocatable :: adjoint(:), state_slot(:), design_slot(:), position_slot(:), entry_node(:), selectors(:)
    logical :: demanded(3)
    logical, allocatable :: chosen(:)
    integer :: used, one, zero, o, t, i, e, a, c, tail, entries, components, designs, coordinates, at

    call require_formed(this)
    allocate(chosen(size(this % root)), source=.true.)
    if (present(selected)) then
       if (size(selected) /= size(chosen)) error stop 'operation_execution_derivative: one selection is required per output'
       chosen = selected
    end if
    demanded = [.true., .false., .false.]
    if (present(state)) demanded(1) = state
    if (present(design)) demanded(2) = design
    if (present(position)) demanded(3) = position
    node = this % extended % vertices(); used = size(node)
    one = emit(EXEC_VERTEX_CONSTANT, 0, 0, 1.0_dp)
    zero = emit(EXEC_VERTEX_CONSTANT, 0, 0, 0.0_dp)
    components = this % original % num_components(); designs = this % original % num_designs()
    coordinates = 0
    do i = 1, this % lowered
       if (this % leaf_argument(i) == EXEC_ARGUMENT_COORDINATE) coordinates = max(coordinates, this % leaf_index(i))
       if (this % leaf_argument(i) == EXEC_ARGUMENT_DESIGN) designs = max(designs, this % leaf_index(i))
    end do
    allocate(adjoint(this % lowered), state_slot(0:max(components, 1) - 1), design_slot(max(designs, 1)), &
         position_slot(max(coordinates, 1)), source=0)
    allocate(entry_output(16), entry_argument(16), entry_index(16), entry_node(16))
    entries = 0
    do o = 1, size(chosen)
       if (.not. chosen(o) .or. .not. this % is_supported(o)) cycle
       associate(path => this % seed(this % seed_start(o):this % seed_start(o + 1) - 1))
         adjoint(path) = 0
         adjoint(this % root(o)) = one
         do t = size(path), 1, -1
            i = path(t); a = adjoint(i)
            if (a /= 0) then
               do e = this % edge_start(i), this % edge_start(i + 1) - 1
                  c = a
                  if (this % edge_partial(e) > 0) then
                     if (a == one) then
                        c = this % edge_partial(e)
                     else
                        c = emit(EXEC_VERTEX_PRODUCT, a, this % edge_partial(e), 0.0_dp)
                     end if
                  end if
                  tail = this % edge_tail(e)
                  if (adjoint(tail) == 0 .and. this % edge_sign(e) > 0) then
                     adjoint(tail) = c
                  else if (adjoint(tail) == 0) then
                     adjoint(tail) = emit(EXEC_VERTEX_DIFFERENCE, zero, c, 0.0_dp)
                  else if (this % edge_sign(e) > 0) then
                     adjoint(tail) = emit(EXEC_VERTEX_SUM, adjoint(tail), c, 0.0_dp)
                  else
                     adjoint(tail) = emit(EXEC_VERTEX_DIFFERENCE, adjoint(tail), c, 0.0_dp)
                  end if
               end do
            end if
            if (a == 0) a = zero
            at = this % leaf_index(i)
            select case (this % leaf_argument(i))
            case (EXEC_ARGUMENT_STATE)
               if (demanded(1)) call accumulate(state_slot(at), a)
            case (EXEC_ARGUMENT_DESIGN)
               if (demanded(2)) call accumulate(design_slot(at), a)
            case (EXEC_ARGUMENT_COORDINATE)
               if (demanded(3)) call accumulate(position_slot(at), a)
            end select
         end do
       end associate
       do at = 0, components - 1
          call place(state_slot(at), EXEC_ARGUMENT_STATE)
       end do
       do at = 1, designs
          call place(design_slot(at), EXEC_ARGUMENT_DESIGN)
       end do
       do at = 1, coordinates
          call place(position_slot(at), EXEC_ARGUMENT_COORDINATE)
       end do
    end do
    if (entries == 0) then
       entry_output = entry_output(:0); entry_argument = entry_argument(:0); entry_index = entry_index(:0)
       return
    end if
    allocate(selectors(entries), source=0)
    jacobian = execution_plan(node(:used), entry_node(:entries), selectors, this % original % num_designs(), components)
    entry_output = entry_output(:entries); entry_argument = entry_argument(:entries); entry_index = entry_index(:entries)

  contains

    integer function emit(kind, first, second, coefficient)
      integer, value :: kind, first, second
      real(dp), value :: coefficient
      type(execution_vertex), allocatable :: grown(:)
      if (used == size(node)) then
         allocate(grown(2*size(node) + 64)); grown(:used) = node(:used)
         call move_alloc(grown, node)
      end if
      used = used + 1
      node(used) = execution_vertex(kind, first, second, 0, 0, 0, 0, coefficient)
      emit = used
    end function

    ! the leaves of one entry summed in reverse order, as the numeric pass
    subroutine accumulate(slot, a)
      integer, intent(inout) :: slot
      integer, value :: a
      if (slot == 0) then
         slot = a
      else
         slot = emit(EXEC_VERTEX_SUM, slot, a, 0.0_dp)
      end if
    end subroutine

    subroutine place(slot, argument)
      integer, intent(inout) :: slot
      integer, value :: argument
      integer :: count
      if (slot == 0) return
      count = entries; call push_int(entry_output, count, o)
      count = entries; call push_int(entry_argument, count, argument)
      count = entries; call push_int(entry_index, count, at)
      count = entries; call push_int(entry_node, count, slot)
      entries = count; slot = 0
    end subroutine

  end subroutine emitted_jacobian

  !===================================================================!
  ! Kernels and checks
  !===================================================================!

  ! The reverse weights from the weighted roots over path in reverse,
  ! accumulated into the partials at the leaves; path is closed under
  ! operands and in an evaluation order. A zero weight is skipped, as in
  ! the reverse kernel; no edge or vertex is removed.
  pure subroutine reverse(this, work, path, roots, root_weights, state_gradient, design_gradient, position_gradient)
    class(execution_linearization), intent(in)    :: this
    type(linearization_workspace) , intent(inout) :: work
    integer , intent(in)            :: path(:), roots(:)
    real(dp), intent(in)            :: root_weights(:)
    real(dp), intent(inout)         :: state_gradient(0:)
    real(dp), intent(out), optional :: design_gradient(:), position_gradient(:)
    integer :: t, i, e, r, tail
    real(dp) :: w, c

    call reserve(work, this % lowered)
    do t = 1, size(path)
       i = path(t)
       work % weights(i) = 0.0_dp
       if (this % leaf_argument(i) == EXEC_ARGUMENT_STATE) state_gradient(this % leaf_index(i)) = 0.0_dp
    end do
    if (present(design_gradient)) design_gradient = 0.0_dp
    if (present(position_gradient)) position_gradient = 0.0_dp
    do r = 1, size(roots)
       work % weights(roots(r)) = work % weights(roots(r)) + root_weights(r)
    end do
    do t = size(path), 1, -1
       i = path(t); w = work % weights(i)
       ! as the reverse kernel: a vertex of zero weight contributes
       ! nothing and its partials are not read
       if (w == 0.0_dp) cycle
       select case (this % leaf_argument(i))
       case (EXEC_ARGUMENT_STATE)
          state_gradient(this % leaf_index(i)) = state_gradient(this % leaf_index(i)) + w
       case (EXEC_ARGUMENT_DESIGN)
          if (present(design_gradient)) design_gradient(this % leaf_index(i)) = design_gradient(this % leaf_index(i)) + w
       case (EXEC_ARGUMENT_COORDINATE)
          if (present(position_gradient)) &
               position_gradient(this % leaf_index(i)) = position_gradient(this % leaf_index(i)) + w
       end select
       do e = this % edge_start(i), this % edge_start(i + 1) - 1
          c = w
          if (this % edge_partial(e) > 0) c = w * work % execution % vertex_value(this % edge_partial(e))
          tail = this % edge_tail(e)
          if (this % edge_sign(e) > 0) then
             work % weights(tail) = work % weights(tail) + c
          else
             work % weights(tail) = work % weights(tail) - c
          end if
       end do
    end do
  end subroutine

  pure subroutine fallback_gradient(this, work, o, g, dg, pg)
    class(execution_linearization), intent(in)    :: this
    type(linearization_workspace) , intent(inout) :: work
    integer , intent(in)            :: o
    real(dp), intent(out)           :: g(0:)
    real(dp), intent(out), optional :: dg(:), pg(:)
    type(cpu_backend) :: cpu
    real(dp) :: value
    g = 0.0_dp
    call cpu % gradient_of_output(this % original, o, work % fallback, value, g, dg, pg)
  end subroutine

  ! The union of the lists of the chosen outputs into the workspace's
  ! order, each vertex at its first occurrence: an evaluation order,
  ! since each list is closed under operands and in an evaluation order.
  ! Extended, the union continues the last one, its vertices excluded.
  pure subroutine gather(work, start, list, chosen, n, count, extend)
    type(linearization_workspace), intent(inout) :: work
    integer, intent(in)    :: start(:), list(:), n
    logical, intent(in)    :: chosen(:), extend
    integer, intent(inout) :: count
    integer :: o, t, i
    if (.not. extend) then
       if (allocated(work % marks)) then
          if (size(work % marks) < n .or. work % mark == huge(0)) deallocate(work % marks, work % order)
       end if
       if (.not. allocated(work % marks)) then
          allocate(work % marks(n), work % order(n), source=0)
          work % mark = 0
       end if
       work % mark = work % mark + 1
       count = 0
    end if
    do o = 1, size(chosen)
       if (.not. chosen(o)) cycle
       do t = start(o), start(o + 1) - 1
          i = list(t)
          if (work % marks(i) == work % mark) cycle
          work % marks(i) = work % mark
          count = count + 1
          work % order(count) = i
       end do
    end do
  end subroutine

  ! A guard of a partial's domain: nonzero, not subnormal, finite
  pure logical function regular_value(v)
    real(dp), intent(in) :: v
    regular_value = abs(v) >= tiny(v) .and. abs(v) <= huge(v)
  end function

  pure subroutine reserve(work, n)
    type(linearization_workspace), intent(inout) :: work
    integer, intent(in) :: n
    if (allocated(work % weights)) then
       if (size(work % weights) < n) deallocate(work % weights)
    end if
    if (.not. allocated(work % weights)) allocate(work % weights(n))
  end subroutine

  pure subroutine require_formed(this)
    class(execution_linearization), intent(in) :: this
    if (.not. allocated(this % root)) error stop 'operation_execution_derivative: the linearization has not been formed'
  end subroutine

  pure subroutine require_epoch(this, work)
    class(execution_linearization), intent(in) :: this
    type(linearization_workspace) , intent(in) :: work
    call require_formed(this)
    if (.not. work % frozen % matches(this % identity)) &
         error stop 'operation_execution_derivative: the workspace was not last evaluated with this linearization'
  end subroutine

  pure subroutine require_evaluated(this, work, output)
    class(execution_linearization), intent(in) :: this
    type(linearization_workspace) , intent(in) :: work
    integer, intent(in) :: output
    call require_epoch(this, work)
    if (output < 1 .or. output > size(this % root)) error stop 'operation_execution_derivative: the plan has no such output'
    if (.not. work % evaluated(output)) error stop 'operation_execution_derivative: the output was not evaluated'
  end subroutine

  ! Whether a vertex has a linearization rule here
  pure logical function linearizable(v)
    type(execution_vertex), intent(in) :: v
    select case (v % kind)
    case (EXEC_VERTEX_LEAF, EXEC_VERTEX_CONSTANT, EXEC_VERTEX_SUM:EXEC_VERTEX_REAL_POWER)
       linearizable = .true.
    case (EXEC_VERTEX_FUNCTION)
       select case (v % order)
       case (EXEC_SINE, EXEC_COSINE, EXEC_EXPONENTIAL, EXEC_LOGARITHM, EXEC_SQUARE_ROOT, EXEC_UNIT_STEP, &
            EXEC_POSITIVE_PART)
          linearizable = .true.
       case default
          linearizable = .false.
       end select
    case default
       linearizable = .false.
    end select
  end function

  ! The interning criterion of execution_plan: every field, the operands
  ! by index, the coefficient by its bits
  pure logical function same_vertex(a, b)
    type(execution_vertex), intent(in) :: a, b
    integer(int64) :: bits(storage_size(0.0_dp)/64)
    same_vertex = a % kind == b % kind .and. a % first == b % first .and. a % second == b % second .and. &
         a % argument == b % argument .and. a % field == b % field .and. a % order == b % order .and. &
         a % component == b % component .and. &
         all(transfer(a % coefficient, bits) == transfer(b % coefficient, bits))
  end function

  pure integer(int64) function vertex_hash(v) result(hash)
    type(execution_vertex), intent(in) :: v
    integer(int64) :: bits(storage_size(0.0_dp)/64)
    integer :: k
    hash = int(v % kind, int64)
    hash = ieor(ishftc(hash, 7), int(v % first, int64))
    hash = ieor(ishftc(hash, 7), int(v % second, int64))
    hash = ieor(ishftc(hash, 7), int(v % argument, int64))
    hash = ieor(ishftc(hash, 7), int(v % field, int64))
    hash = ieor(ishftc(hash, 7), int(v % order, int64))
    hash = ieor(ishftc(hash, 7), int(v % component, int64))
    bits = transfer(v % coefficient, bits)
    do k = 1, size(bits)
       hash = ieor(ishftc(hash, 7), bits(k))
    end do
  end function

  pure subroutine push_int(array, count, value)
    integer, allocatable, intent(inout) :: array(:)
    integer, intent(inout) :: count
    integer, intent(in) :: value
    integer, allocatable :: grown(:)
    if (.not. allocated(array)) allocate(array(16))
    if (count == size(array)) then
       allocate(grown(2*size(array) + 16)); grown(:count) = array(:count)
       call move_alloc(grown, array)
    end if
    count = count + 1
    array(count) = value
  end subroutine

end module operation_execution_derivative
