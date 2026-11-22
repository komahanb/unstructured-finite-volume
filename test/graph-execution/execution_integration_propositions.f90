! A point residual keeps its prepared execution across repeated solves.
! Under LLVM, the count of native programs must not grow per block system.
module execution_integration_propositions
  use util_precision, only : dp
  use operation_manifold, only : continuous_manifold, discrete_manifold
  use operation_field, only : continuous_field, discrete_field, operator(*), operator(-)
  use operation_lagrangian, only : continuous_residual, discrete_residual
  use operation_execution_llvm, only : llvm_programs, llvm_available
  implicit none
  private
  public :: check_execution_integration
contains
  subroutine check_execution_integration(failures)
    integer, intent(inout) :: failures
    type(continuous_manifold) :: omega
    type(discrete_manifold) :: omega_h
    type(continuous_field) :: q, initial
    type(continuous_residual) :: R
    type(discrete_residual) :: R_h
    type(discrete_field) :: estimate, solution
    real(dp) :: values(1)
    integer :: before, prepared, k
    character(len=32) :: mode
    before = llvm_programs()
    omega = continuous_manifold()
    omega_h = omega % discretize()
    q = omega % unknown('q')
    R = continuous_residual(omega, [q*q - 4.0_dp])
    R_h = R % discretize(omega_h)
    prepared = llvm_programs()
    call get_environment_variable('UFVM_EXECUTION', mode)
    if (trim(mode) == 'llvm' .and. llvm_available() .and. prepared /= before + 1) then
       failures = failures + 1
       print *, 'FAIL: the point residual did not compile exactly once at preparation'
    end if
    initial = continuous_field(omega, [1.8_dp])
    estimate = initial % discretize(omega_h)
    do k = 1, 3
       call R_h % minimize(estimate, solution)
       call solution % values(values)
       if (abs(values(1) - 2.0_dp) > 1.e-10_dp .or. llvm_programs() /= prepared) then
          failures = failures + 1
          print *, 'FAIL: a point solve changed its root or recompiled its prepared execution'
       end if
    end do
    if (allocated(R_h % rule_backend)) call R_h % rule_backend % close()
    if (llvm_programs() /= before) then
       failures = failures + 1
       print *, 'FAIL: closing point execution left additional native programs'
    end if
  end subroutine
end module
