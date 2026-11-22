!=====================================================================!
! The maximum flow of a directed network with integer capacities, by
! Dinic's method: a breadth-first level graph of the residual network,
! then a blocking flow along strictly increasing levels, repeated until
! the sink is not reachable. Each blocking flow is found iteratively,
! with a pointer to the current arc of every node, so the depth of the
! network never becomes a depth of recursion.
!
! The nodes reachable from the source in the residual network of the
! final flow are the source side of the minimum cut that is minimal by
! inclusion; it is the same for every maximum flow. Its capacity equals
! the flow (max-flow min-cut).
!
!      call maximum_flow(nodes, tail, head, capacity, source, sink,
!                        flow_value, source_side)
!=====================================================================!
module util_maximum_flow
  use iso_fortran_env, only : int64
  implicit none
  private
  public :: maximum_flow

contains

  pure subroutine maximum_flow(nodes, tail, head, capacity, source, sink, flow_value, source_side)

    integer       , intent(in)               :: nodes, tail(:), head(:), source, sink
    integer(int64), intent(in)               :: capacity(:)
    integer(int64), intent(out)              :: flow_value
    logical       , allocatable, intent(out) :: source_side(:)

    integer, allocatable        :: start(:), target(:), partner(:), level(:), current(:), queue(:), path(:), position(:)
    integer(int64), allocatable :: residual(:)
    integer        :: m, i, a, b, u, top, front, back, k, running, count
    integer(int64) :: bottleneck

    m = size(tail)
    if (size(head) /= m .or. size(capacity) /= m) error stop 'util_maximum_flow: one head and capacity per arc'
    if (source < 1 .or. source > nodes .or. sink < 1 .or. sink > nodes .or. source == sink) &
         error stop 'util_maximum_flow: the source and sink are distinct nodes'
    if (any(tail < 1) .or. any(tail > nodes) .or. any(head < 1) .or. any(head > nodes)) &
         error stop 'util_maximum_flow: an arc joins nodes of the network'
    if (any(capacity < 0)) error stop 'util_maximum_flow: capacities are not negative'

    ! the residual arcs by tail: each arc and its reverse, partners
    allocate(start(nodes + 1), source=0)
    do i = 1, m
       start(tail(i)) = start(tail(i)) + 1
       start(head(i)) = start(head(i)) + 1
    end do
    running = 1
    do u = 1, nodes
       count = start(u); start(u) = running; running = running + count
    end do
    start(nodes + 1) = running
    position = start(1:nodes)
    allocate(target(2*m), partner(2*m), residual(2*m))
    do i = 1, m
       a = position(tail(i)); position(tail(i)) = a + 1
       b = position(head(i)); position(head(i)) = b + 1
       target(a) = head(i); residual(a) = capacity(i); partner(a) = b
       target(b) = tail(i); residual(b) = 0;           partner(b) = a
    end do

    flow_value = 0
    allocate(level(nodes), current(nodes), queue(nodes), path(nodes))
    do
       ! the level graph
       level = -1; level(source) = 0
       queue(1) = source; front = 1; back = 1
       do while (front <= back)
          u = queue(front); front = front + 1
          do a = start(u), start(u + 1) - 1
             if (residual(a) > 0 .and. level(target(a)) < 0) then
                level(target(a)) = level(u) + 1
                back = back + 1; queue(back) = target(a)
             end if
          end do
       end do
       if (level(sink) < 0) exit

       ! a blocking flow: path(1:top) are the arcs from the source to u
       current = start(1:nodes)
       top = 0; u = source
       do
          if (u == sink) then
             bottleneck = minval(residual(path(1:top)))
             do k = 1, top
                residual(path(k)) = residual(path(k)) - bottleneck
                residual(partner(path(k))) = residual(partner(path(k))) + bottleneck
             end do
             flow_value = flow_value + bottleneck
             ! retreat to the tail of the first saturated arc
             do k = 1, top
                if (residual(path(k)) == 0) exit
             end do
             top = k - 1
             u = source
             if (top > 0) u = target(path(top))
             cycle
          end if
          do while (current(u) < start(u + 1))
             a = current(u)
             if (residual(a) > 0 .and. level(target(a)) == level(u) + 1) exit
             current(u) = a + 1
          end do
          if (current(u) < start(u + 1)) then
             top = top + 1; path(top) = current(u); u = target(current(u))
          else
             ! no admissible arc: u leaves the level graph
             if (u == source) exit
             level(u) = -1
             top = top - 1
             u = source
             if (top > 0) u = target(path(top))
          end if
       end do
    end do

    source_side = level >= 0

  end subroutine maximum_flow

end module util_maximum_flow
