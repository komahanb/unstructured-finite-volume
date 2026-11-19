!=====================================================================!
! The program's side of the distribution: what the software brings to
! the partition Lagrangian, as densities on the domain of the discrete
! Lagrangian partitioned.
!
! The partition Lagrangian pairs a demand with a supply. The demand
! comes from the program: the work of each degree of freedom, its
! memory, the values a cut exposes, and the bodies it prefers
! undivided; the work of a second phase is the solver's, and the
! distribution it ran on before the partition's own state in time
! (distribution_inputs).
! The supply comes from the machine (distribution_machine). The map
! of the partition matches the program's cumulative work to the
! machine's cumulative capacity, and every multiplier is the rate at
! which the machine's capacity is exchanged for the program's demand.
!
!      demand                       density on the domain        from
!      work                         w, degrees of freedom        the points of the bodies
!      memory                       m, per degree of freedom     the rows of a point's block
!      exchange                     values a cut exposes         the interface of the mesh
!      move                         b, bytes per degree of       the values a degree of freedom takes
!                                   freedom moved                to its new image, a value's storage
!
! The bodies lie in their order along the points, body b of counts(b)
! points with dofs(b) degrees of freedom each; a density per degree of
! freedom changes at the ends of the bodies.
!=====================================================================!

module distribution_program

  use util_precision, only : dp

  implicit none

  private
  public :: program_demand, beam_plate_solid

  !-------------------------------------------------------------------!
  ! The program's demand: its bodies, and each density per degree of
  ! freedom by body
  !-------------------------------------------------------------------!

  type :: program_demand
     integer , allocatable :: counts(:)           ! points of each body
     integer , allocatable :: dofs(:)             ! degrees of freedom of a point of each body
     real(dp), allocatable :: memory(:)           ! memory per degree of freedom, by body
     real(dp)              :: exposed = 1.0_dp    ! values a cut at s exposes per degree of freedom below it
     real(dp)              :: moved   = real(storage_size(0.0_dp) / 8, dp)  ! b, bytes a degree of freedom moves, its value
     integer , allocatable :: edges(:, :)         ! the points' graph, the ends of each edge; the chain where not given
   contains
     procedure :: degrees_of_freedom
     procedure :: body_ends
     procedure :: body_span
     procedure :: body_ends_in_points
     procedure :: point_count
     procedure :: degrees_of_freedom_below
     procedure :: point_edges
  end type program_demand

contains

  !===================================================================!
  ! Returns the program of the three bodies of this study, a beam, a
  ! plate and a solid of 10, 12 and 20 points with 6, 15 and 24 degrees
  ! of freedom, with memory per degree of freedom 1, 2, 4 unless it is
  ! given
  !===================================================================!

  function beam_plate_solid(memory) result(this)

    real(dp), intent(in), optional :: memory(:)
    type(program_demand)           :: this

    this % counts = [10, 12, 20]
    this % dofs   = [6, 15, 24]
    this % memory = [1.0_dp, 2.0_dp, 4.0_dp]
    if (present(memory)) this % memory = memory

  end function beam_plate_solid

  !===================================================================!
  ! Returns N, the degrees of freedom in all
  !===================================================================!

  pure real(dp) function degrees_of_freedom(this)
    class(program_demand), intent(in) :: this
    degrees_of_freedom = real(sum(this % counts * this % dofs), dp)
  end function degrees_of_freedom

  !===================================================================!
  ! Returns the ends of the bodies but the last, in degrees of freedom
  !===================================================================!

  pure function body_ends(this) result(e)
    class(program_demand), intent(in) :: this
    real(dp)                          :: e(size(this % counts) - 1)
    integer                           :: b
    e = [(real(sum(this % counts(1:b) * this % dofs(1:b)), dp), b = 1, size(this % counts) - 1)]
  end function body_ends

  !===================================================================!
  ! Returns the first and the last degree of freedom of body b
  !===================================================================!

  pure function body_span(this, b) result(span)
    class(program_demand), intent(in) :: this
    integer              , intent(in) :: b
    real(dp)                          :: span(2)
    span = [real(sum(this % counts(1:b - 1) * this % dofs(1:b - 1)), dp), &
         &  real(sum(this % counts(1:b) * this % dofs(1:b)), dp)]
  end function body_span

  !===================================================================!
  ! Returns the ends of the bodies but the last, in points, and the
  ! points in all: the axis xi of the field form
  !===================================================================!

  pure function body_ends_in_points(this) result(e)
    class(program_demand), intent(in) :: this
    real(dp)                          :: e(size(this % counts) - 1)
    integer                           :: b
    e = [(real(sum(this % counts(1:b)), dp), b = 1, size(this % counts) - 1)]
  end function body_ends_in_points

  pure integer function point_count(this)
    class(program_demand), intent(in) :: this
    point_count = sum(this % counts)
  end function point_count

  !===================================================================!
  ! Returns W(xi), the degrees of freedom on the first xi points
  !===================================================================!

  !===================================================================!
  ! Returns the edges of the points' graph, two ends each: those given,
  ! else the chain of the points in their order, (k, k + 1)
  !===================================================================!

  pure function point_edges(this) result(edges)
    class(program_demand), intent(in) :: this
    integer, allocatable              :: edges(:, :)
    integer                           :: k
    if (allocated(this % edges)) then
       edges = this % edges
    else
       edges = reshape([(k, k + 1, k = 1, this % point_count() - 1)], [2, this % point_count() - 1])
    end if
  end function point_edges

  pure real(dp) function degrees_of_freedom_below(this, xi) result(W)

    class(program_demand), intent(in) :: this
    real(dp)             , intent(in) :: xi

    real(dp) :: first
    integer  :: b

    ! each body's degrees of freedom on the part of [0, xi] it occupies
    W     = 0.0_dp
    first = 0.0_dp
    do b = 1, size(this % counts)
       W     = W + this % dofs(b) * max(0.0_dp, min(xi, first + this % counts(b)) - first)
       first = first + this % counts(b)
    end do

  end function degrees_of_freedom_below

end module distribution_program
