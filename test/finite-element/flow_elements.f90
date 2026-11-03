!=====================================================================!
! LAWS OF FLOW AND OF PERIODIC REGIONS BY THE FINITE ELEMENT METHOD:
! the laws the finite volumes and the finite differences solve in the
! physics programs, stated as those programs state them, solved with
! the finite element method in place of the others.
!
! The heat equation on the periodic square of side 2 pi and on the
! periodic cube, u_t - lap u = 0, u = sin x cos 2y e^(-5t) and
! sin x cos y cos z e^(-3t), its initial data alone: the corners and
! the nodes a periodic face identifies are one point (periodic_classes,
! view_mesh_builder), and each cell reads them at its own corners'
! places, a cell across the period at the master's place translated by
! the period (corner_positions, view_mesh).
!
! The Taylor-Green law of the vortex program, three fields and their
! nonlinear fluxes, the laplacians written as the physics program
! writes them, u_xx + u_yy, each split between the unknown and the
! multiplier by the flux form (flux_form, operation_expression),
!
!      u_t + u u_x + v u_y + p_x - nu (u_xx + u_yy) = 0
!      v_t + u v_x + v v_y + p_y - nu (v_xx + v_yy) = 0
!      p_xx + p_yy + u_x^2 + 2 u_y v_x + v_y^2     = 0,
!
! nu = 0.01, with the exact solution u* = sin x cos y e^(-2 nu t),
! v* = -cos x sin y e^(-2 nu t), p* = (cos 2x + cos 2y) e^(-4 nu t) / 4:
! on the unit square with the exact solution's values on its faces,
! and on the periodic square with its initial data and the mean of the
! pressure zero, the integral over the region of an unknown, a row of
! the basis's integrals in place of the pressure's row at the first
! node (gauge_rows_of, operation_lagrangian).
!
!      omega_h = omega % discretize(time=..., space=nodes(mesh(file), p))
!      R_h     = residual % discretize(omega_h, time=..., space=finite_element(degree=p))
!
! T = 1/4 at 6 instants of the DIRK of the third order, the error in L2
! of every field at T. The error falls at the order p + 1 as the cells
! are halved; the Taylor-Green law's at degree 2 above it on these
! cells, at 3.37 on the unit square from 8 to 16 cells a side and 3.54
! on the periodic square from 16 to 32, its pressure at 3.88, so that
! the law asserts the order p + 1 at least there.
!=====================================================================!

program flow_elements

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points, mesh, nodes
  use operation_field         , only : continuous_field, discrete_field, integral
  use operation_field         , only : sin, cos, exp, operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian    , only : continuous_residual, discrete_residual, operator(+)
  use operation_family        , only : dirk, chain
  use operation_finite_element, only : finite_element

  implicit none

  real(dp), parameter :: T_final = 0.25_dp, nu = 0.01_dp
  integer , parameter :: num_instants = 6
  integer :: nfail

  nfail = 0
  call converges('the heat equation on the periodic square, the values of degree 2', 'h', 2, [8, 16], nfail)
  call converges('the heat equation on the periodic cube, the values of degree 1', 'c', 1, [4, 8], nfail)
  call converges('the Taylor-Green law on the square, its values on the faces, degree 1', 's', 1, [4, 8], nfail)
  call converges('the Taylor-Green law on the square, its values on the faces, degree 2', 's', 2, [8, 16], nfail, &
       & least=.true.)
  call converges('the Taylor-Green vortex on the periodic square, its pressure''s mean zero, degree 1', 'p', 1, &
       & [16, 32], nfail)
  call converges('the Taylor-Green vortex on the periodic square, its pressure''s mean zero, degree 2', 'p', 2, &
       & [16, 32], nfail, least=.true.)
  if (nfail > 0) error stop 1

contains

  !===================================================================!
  ! Reports the rate of the error between two divisions against the
  ! order p + 1, within 0.3, or above it less 0.3 where least
  !===================================================================!

  subroutine converges(label, method, p, divisions, nfail, least)

    character(len=*), intent(in)           :: label, method
    integer         , intent(in)           :: p, divisions(2)
    integer         , intent(inout)        :: nfail
    logical         , intent(in), optional :: least

    real(dp) :: error(2), rate
    integer  :: k
    logical  :: passed

    do k = 1, 2
       if (method == 'h' .or. method == 'c') then
          error(k) = heat_error(method, p, divisions(k))
       else
          error(k) = vortex_error(method, p, divisions(k))
       end if
    end do
    rate   = log(error(1) / error(2)) / log(real(divisions(2), dp) / real(divisions(1), dp))
    passed = abs(rate - real(p + 1, dp)) < 0.3_dp
    if (present(least)) then
       if (least) passed = rate > real(p + 1, dp) - 0.3_dp
    end if
    if (passed) then
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'PASS : flow: ', label, ', errors ', error, ', rate ', rate, &
            & ', expected ', p + 1
    else
       write(*,'(1x,a,a,a,2es10.2,a,f5.2,a,i0)') 'FAIL : flow: ', label, ', errors ', error, ', rate ', rate, &
            & ', expected ', p + 1
       nfail = nfail + 1
    end if

  end subroutine converges

  !===================================================================!
  ! Returns the error in L2 at T of the heat equation on the periodic
  ! square ('h') or the periodic cube ('c') of n cells a side by the
  ! values of degree p
  !===================================================================!

  real(dp) function heat_error(method, p, n) result(error)

    character(len=*), intent(in) :: method
    integer         , intent(in) :: p, n

    type(continuous_manifold) :: omega
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, y, z, u, u_exact, exact, square, law
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(chain)               :: schemes
    real(dp)                  :: J(1)
    integer                   :: k
    character(len=32)         :: file

    if (method == 'h') then
       omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('periodic.geo'))
       write(file,'(a,i0,a)') 'periodic_', n, '.msh'
    else
       omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('box_3d.py'))
       write(file,'(a,i0,a)') 'box_3d_', n, '.msh'
    end if
    omega_h = omega % discretize(time=points(num_instants), space=nodes(mesh(trim(file)), p))
    t = omega % coordinate('t')
    x = omega % coordinate('x')
    y = omega % coordinate('y')
    u = omega % unknown('u')
    if (method == 'h') then
       u_exact = sin(x) * cos(2.0_dp * y) * exp(-5.0_dp * t)
       law     = u % derivative([t]) - u % derivative([x, x]) - u % derivative([y, y])
    else
       z       = omega % coordinate('z')
       u_exact = sin(x) * cos(y) * cos(z) * exp(-3.0_dp * t)
       law     = u % derivative([t]) - u % derivative([x, x]) - u % derivative([y, y]) - u % derivative([z, z])
    end if
    exact    = continuous_field(omega, [u_exact])
    residual = continuous_residual(omega, [law]) + continuous_residual(omega % boundary(t, 0.0_dp), [u - u_exact])
    square   = integral((u - u_exact)**2, over=omega % boundary(t, T_final))

    schemes  = chain([(dirk(3), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    R_h      = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(J(1))

  end function heat_error

  !===================================================================!
  ! Returns the error in L2 at T of the Taylor-Green law by the values
  ! of degree p on the unit square of n quadrangles a side, the exact
  ! solution's values on its faces ('s'), or on the periodic square of
  ! side 2 pi, the mean of the pressure zero ('p')
  !===================================================================!

  real(dp) function vortex_error(method, p, n) result(error)

    character(len=*), intent(in) :: method
    integer         , intent(in) :: p, n

    type(continuous_manifold) :: omega, initial
    type(discrete_manifold)   :: omega_h
    type(continuous_field)    :: t, x, y, u, v, pr, u_exact, v_exact, p_exact, exact, square
    type(continuous_field)    :: momentum_x, momentum_y, pressure
    type(continuous_residual) :: residual
    type(discrete_field)      :: estimate, solution, functional
    type(discrete_residual)   :: R_h
    type(chain)               :: schemes
    real(dp)                  :: J(1)
    integer                   :: k
    character(len=32)         :: file

    if (method == 's') then
       omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('square.geo'))
       write(file,'(a,i0,a)') 'square_q', n, '.msh'
    else
       omega = continuous_manifold(time=interval(0.0_dp, T_final), space=region('periodic.geo'))
       write(file,'(a,i0,a)') 'periodic_', n, '.msh'
    end if
    omega_h = omega % discretize(time=points(num_instants), space=nodes(mesh(trim(file)), p))
    t       = omega % coordinate('t')
    x       = omega % coordinate('x')
    y       = omega % coordinate('y')
    initial = omega % boundary(t, 0.0_dp)
    u_exact =  sin(x) * cos(y) * exp(-2.0_dp * nu * t)
    v_exact = -cos(x) * sin(y) * exp(-2.0_dp * nu * t)
    p_exact = (cos(2.0_dp * x) + cos(2.0_dp * y)) * exp(-4.0_dp * nu * t) / 4.0_dp
    exact   = continuous_field(omega, [u_exact, v_exact, p_exact])
    u  = omega % unknown('u', [t, x, y])
    v  = omega % unknown('v', [t, x, y])
    pr = omega % unknown('p', [t, x, y])

    ! the vortex program's three equations, as it writes them
    momentum_x = u % derivative([t]) + u*u % derivative([x]) + v*u % derivative([y]) + pr % derivative([x]) &
         &     - nu*(u % derivative([x, x]) + u % derivative([y, y]))
    momentum_y = v % derivative([t]) + u*v % derivative([x]) + v*v % derivative([y]) + pr % derivative([y]) &
         &     - nu*(v % derivative([x, x]) + v % derivative([y, y]))
    pressure   = pr % derivative([x, x]) + pr % derivative([y, y]) &
         &     + u % derivative([x])**2 + 2.0_dp*u % derivative([y])*v % derivative([x]) + v % derivative([y])**2
    residual = continuous_residual(omega, [momentum_x, momentum_y, pressure]) &
         &   + continuous_residual(initial, [u - u_exact, v - v_exact])
    if (method == 's') then
       residual = residual &
            &   + continuous_residual(omega % boundary(x, 0.0_dp), [u - u_exact, v - v_exact, pr - p_exact]) &
            &   + continuous_residual(omega % boundary(x, 1.0_dp), [u - u_exact, v - v_exact, pr - p_exact]) &
            &   + continuous_residual(omega % boundary(y, 0.0_dp), [u - u_exact, v - v_exact, pr - p_exact]) &
            &   + continuous_residual(omega % boundary(y, 1.0_dp), [u - u_exact, v - v_exact, pr - p_exact])
    else
       residual = residual + continuous_residual(omega % time(), [integral(pr, over=omega % space())])
    end if
    square = integral((u - u_exact)**2 + (v - v_exact)**2 + (pr - p_exact)**2, over=omega % boundary(t, T_final))

    schemes  = chain([(dirk(3), k = 1, num_instants)], from=[(k, k = 1, num_instants)])
    estimate = exact % discretize(omega_h)
    R_h      = residual % discretize(omega_h, time=schemes, space=finite_element(degree=p))
    call R_h % minimize(estimate, solution)
    functional = square % at(solution)
    call functional % values(J)
    error = sqrt(J(1))

  end function vortex_error

end program flow_elements
