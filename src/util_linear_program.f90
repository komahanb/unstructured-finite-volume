!=====================================================================!
! Sparse linear and mixed-integer programs: the least
!
!      objective . x + constant
!
! subject to lower <= A x <= upper, column_lower <= x <= column_upper,
! and x_j integral where integral(j). A is stated by triplets (row,
! column, entry); duplicate triplets are summed. A bound at or beyond
! -huge or +huge (or infinite) is absent; the columns are free by
! default.
!
! solve returns the optimum of the relaxation (integrality dropped) and
! its row multipliers in the convention
!
!      L = objective . x + constant + dual . (A x - b)
!
! b the active bound of each row: dual >= 0 at an upper bound, <= 0 at
! a lower, and objective + A^T dual = 0 at the optimum when every column
! is free, so the row multipliers are then every multiplier of the KKT
! conditions. It then solves the integer program by branch and bound
! from that relaxation: an incumbent, and a lower bound proved by the
! solver (equal to the incumbent's objective when optimal, to GLPK's
! relative objective tolerance). A time-limited search keeps its
! feasible incumbent and is never reported optimal.
!
! The solver is the GLPK C runtime, loaded at run time by
! util_linear_program.c; without it every status is
! LINEAR_PROGRAM_UNAVAILABLE and linear_program_available() is false.
! GLPK has 32-bit indices: rows, columns and entries are default
! integers here.
!=====================================================================!
module util_linear_program
  use iso_c_binding, only : c_int, c_double
  use util_precision, only : dp
  implicit none
  private
  public :: linear_program, linear_program_solution, linear_program_available

  integer, parameter, public :: LINEAR_PROGRAM_NOT_SOLVED = 0, LINEAR_PROGRAM_OPTIMAL = 1, &
       LINEAR_PROGRAM_INFEASIBLE = 2, LINEAR_PROGRAM_UNBOUNDED = 3, LINEAR_PROGRAM_TIME_LIMITED = 4, &
       LINEAR_PROGRAM_NO_INCUMBENT = 5, LINEAR_PROGRAM_UNAVAILABLE = 6, LINEAR_PROGRAM_FAILED = 7, &
       LINEAR_PROGRAM_INVALID = 8

  type :: linear_program
     integer :: rows = 0, columns = 0
     integer, allocatable :: row(:), column(:)
     real(dp), allocatable :: entry(:), lower(:), upper(:), column_lower(:), column_upper(:), objective(:)
     real(dp) :: constant = 0.0_dp
     logical, allocatable :: integral(:)
   contains
     procedure :: num_entries, activity, solve
  end type

  ! The relaxation optimum and its row multipliers when relaxation_status
  ! is optimal; the integer incumbent when integer_status is optimal or
  ! time limited. lower_bound bounds the integer program from below.
  type :: linear_program_solution
     integer :: relaxation_status = LINEAR_PROGRAM_NOT_SOLVED, integer_status = LINEAR_PROGRAM_NOT_SOLVED
     real(dp) :: relaxation_objective = huge(1.0_dp), integer_objective = huge(1.0_dp)
     real(dp) :: lower_bound = -huge(1.0_dp)
     real(dp), allocatable :: primal(:), dual(:), integer_primal(:)
   contains
     procedure :: gap
  end type

  interface linear_program
     module procedure stated
  end interface

  interface
     integer(c_int) function glpk_available() bind(C, name='util_linear_program_available')
       import :: c_int
     end function
     subroutine glpk_solve(rows, columns, entries, row, column, entry, row_lower, row_upper, column_lower, &
          column_upper, objective, constant, integral, milliseconds, relaxation_status, relaxation_objective, &
          primal, dual, integer_status, integer_objective, integer_primal, lower_bound) &
          bind(C, name='util_linear_program_glpk')
       import :: c_int, c_double
       integer(c_int), value :: rows, columns, entries, milliseconds
       integer(c_int), intent(in) :: row(*), column(*), integral(*)
       real(c_double), intent(in) :: entry(*), row_lower(*), row_upper(*), column_lower(*), column_upper(*)
       real(c_double), intent(in) :: objective(*)
       real(c_double), value :: constant
       integer(c_int), intent(out) :: relaxation_status, integer_status
       real(c_double), intent(out) :: relaxation_objective, integer_objective, lower_bound
       real(c_double), intent(inout) :: primal(*), dual(*), integer_primal(*)
     end subroutine
  end interface

contains

  function stated(rows, columns, row, column, entry, lower, upper, objective, constant, integral, &
       column_lower, column_upper) result(this)
    integer, intent(in) :: rows, columns, row(:), column(:)
    real(dp), intent(in) :: entry(:), lower(:), upper(:), objective(:), constant
    logical, intent(in), optional :: integral(:)
    real(dp), intent(in), optional :: column_lower(:), column_upper(:)
    type(linear_program) :: this
    this % rows = rows; this % columns = columns
    this % row = row; this % column = column; this % entry = entry
    this % lower = lower; this % upper = upper; this % objective = objective; this % constant = constant
    if (present(integral)) then
       this % integral = integral
    else
       allocate(this % integral(columns), source=.false.)
    end if
    if (present(column_lower)) then
       this % column_lower = column_lower
    else
       allocate(this % column_lower(columns), source=-huge(1.0_dp))
    end if
    if (present(column_upper)) then
       this % column_upper = column_upper
    else
       allocate(this % column_upper(columns), source=huge(1.0_dp))
    end if
  end function

  logical function linear_program_available()
    linear_program_available = glpk_available() /= 0
  end function

  pure integer function num_entries(this)
    class(linear_program), intent(in) :: this
    num_entries = 0
    if (allocated(this % entry)) num_entries = size(this % entry)
  end function

  ! A x
  pure function activity(this, x) result(ax)
    class(linear_program), intent(in) :: this
    real(dp), intent(in) :: x(:)
    real(dp) :: ax(this % rows)
    integer :: t
    ax = 0.0_dp
    do t = 1, this % num_entries()
       ax(this % row(t)) = ax(this % row(t)) + this % entry(t)*x(this % column(t))
    end do
  end function

  ! The integer objective less the proved lower bound; huge without an incumbent
  pure real(dp) function gap(this)
    class(linear_program_solution), intent(in) :: this
    gap = huge(1.0_dp)
    if (this % integer_status == LINEAR_PROGRAM_OPTIMAL .or. this % integer_status == LINEAR_PROGRAM_TIME_LIMITED) &
         gap = max(0.0_dp, this % integer_objective - this % lower_bound)
  end function

  !===================================================================!
  ! The relaxation, then the integer program when a column is integral.
  ! time_limit, in seconds, applies to each of the two solves (none when
  ! absent). Data that are not finite (bounds may be infinite, never
  ! NaN), mismatched sizes or indices outside the program are invalid
  ! and nothing is solved.
  !===================================================================!
  function solve(this, time_limit) result(solution)
    use, intrinsic :: ieee_arithmetic, only : ieee_is_finite, ieee_is_nan
    class(linear_program), intent(in) :: this
    real(dp), intent(in), optional :: time_limit
    type(linear_program_solution) :: solution
    real(c_double), allocatable :: primal(:), dual(:), integer_primal(:)
    real(c_double) :: relaxation_objective, integer_objective, lower_bound
    integer(c_int) :: relaxation_status, integer_status, milliseconds
    integer :: m, n, e

    m = this % rows; n = this % columns; e = this % num_entries()
    if (.not. valid()) then
       solution % relaxation_status = LINEAR_PROGRAM_INVALID
       solution % integer_status = LINEAR_PROGRAM_INVALID
       return
    end if
    milliseconds = huge(1_c_int)
    if (present(time_limit)) then
       if (time_limit < real(huge(1_c_int), dp)/1000.0_dp) milliseconds = int(max(1.0_dp, 1000.0_dp*time_limit), c_int)
    end if
    allocate(primal(max(n, 1)), integer_primal(max(n, 1)), dual(max(m, 1)), source=0.0_c_double)
    call glpk_solve(int(m, c_int), int(n, c_int), int(e, c_int), int(this % row(:e), c_int), &
         int(this % column(:e), c_int), real(this % entry(:e), c_double), bounded(this % lower), &
         bounded(this % upper), bounded(this % column_lower), bounded(this % column_upper), &
         real(this % objective, c_double), real(this % constant, c_double), &
         int(merge(1, 0, this % integral), c_int), milliseconds, relaxation_status, relaxation_objective, &
         primal, dual, integer_status, integer_objective, integer_primal, lower_bound)
    solution % relaxation_status = relaxation_status
    solution % integer_status = integer_status
    if (relaxation_status == LINEAR_PROGRAM_OPTIMAL) then
       solution % relaxation_objective = real(relaxation_objective, dp)
       solution % lower_bound = real(lower_bound, dp)
       solution % primal = real(primal(:n), dp)
       solution % dual = real(dual(:m), dp)
    end if
    if (integer_status == LINEAR_PROGRAM_OPTIMAL .or. integer_status == LINEAR_PROGRAM_TIME_LIMITED) then
       solution % integer_objective = real(integer_objective, dp)
       solution % integer_primal = real(integer_primal(:n), dp)
    end if
  contains
    logical function valid()
      valid = .false.
      if (m < 0 .or. n < 0) return
      if (.not. (allocated(this % row) .and. allocated(this % column) .and. allocated(this % entry) .and. &
           allocated(this % lower) .and. allocated(this % upper) .and. allocated(this % objective) .and. &
           allocated(this % integral) .and. allocated(this % column_lower) .and. allocated(this % column_upper))) return
      if (size(this % row) /= e .or. size(this % column) /= e .or. size(this % lower) /= m .or. &
           size(this % upper) /= m .or. size(this % objective) /= n .or. size(this % integral) /= n .or. &
           size(this % column_lower) /= n .or. size(this % column_upper) /= n) return
      if (any(this % row < 1) .or. any(this % row > m) .or. any(this % column < 1) .or. any(this % column > n)) return
      if (.not. (all(ieee_is_finite(this % entry)) .and. all(ieee_is_finite(this % objective)) .and. &
           ieee_is_finite(this % constant))) return
      if (any(ieee_is_nan(this % lower)) .or. any(ieee_is_nan(this % upper)) .or. &
           any(ieee_is_nan(this % column_lower)) .or. any(ieee_is_nan(this % column_upper))) return
      if (present(time_limit)) then
         if (ieee_is_nan(time_limit) .or. time_limit < 0.0_dp) return
      end if
      valid = .true.
    end function
  end function

  ! Bounds for the C runtime: beyond the largest double, absent
  pure function bounded(bound) result(c_bound)
    real(dp), intent(in) :: bound(:)
    real(c_double) :: c_bound(size(bound))
    real(dp), parameter :: largest = real(huge(1.0_c_double), dp)
    c_bound = real(max(-largest, min(largest, bound)), c_double)
  end function

end module util_linear_program
