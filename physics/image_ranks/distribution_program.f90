!=====================================================================!
! The program's side of the distribution: what the software brings to
! the partition Lagrangian, as densities on the domain of the discrete
! Lagrangian partitioned.
!
! The partition Lagrangian pairs a demand with a supply. The demand
! comes from the program: the work of each degree of freedom, its
! memory, the work of a second phase, the values a cut exposes, the
! distribution it ran on before, and the bodies it prefers undivided.
! The supply comes from the machine (distribution_machine). The map
! of the partition matches the program's cumulative work to the
! machine's cumulative capacity, and every multiplier is the rate at
! which the machine's capacity is exchanged for the program's demand.
!
!      demand                       density on the domain        from
!      work                         w, degrees of freedom        the points of the bodies
!      memory                       m, per degree of freedom     the rows of a point's block
!      second-phase work            v, per degree of freedom     the second phase
!      exchange                     values a cut exposes         the interface of the mesh
!      migration                    the cuts it ran on before    its previous run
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
     real(dp), allocatable :: phase(:)            ! second-phase work per degree of freedom, by body
     real(dp), allocatable :: before(:)           ! the cuts of its previous run
     real(dp)              :: exposed = 1.0_dp    ! values a cut at s exposes per degree of freedom below it
   contains
     procedure :: degrees_of_freedom
     procedure :: body_ends
     procedure :: body_span
     procedure :: body_ends_in_points
     procedure :: point_count
     procedure :: degrees_of_freedom_below
  end type program_demand

contains

  !===================================================================!
  ! Returns the program of the three bodies of this study, a beam, a
  ! plate and a solid of 10, 12 and 20 points with 6, 15 and 24 degrees
  ! of freedom, with memory and second-phase work per degree of
  ! freedom 1, 2, 4 and 3, 1, 1 unless the memory is given, and the
  ! previous cuts where given
  !===================================================================!

  function beam_plate_solid(memory, before) result(this)

    real(dp), intent(in), optional :: memory(:), before(:)
    type(program_demand)           :: this

    this % counts = [10, 12, 20]
    this % dofs   = [6, 15, 24]
    this % memory = [1.0_dp, 2.0_dp, 4.0_dp]
    this % phase  = [3.0_dp, 1.0_dp, 1.0_dp]
    if (present(memory)) this % memory = memory
    if (present(before)) this % before = before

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
