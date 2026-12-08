!=====================================================================!
! THE VAN DER POL OSCILLATOR UNDER FOUR COMPOSITE SCHEMES
!
! One statement, the oscillator of van_der_pol.f90 with its energy
!
!      u_tt - nu (1 - u^2) u_t + u = 0,   u(0) = 2,  u_t(0) = 0,
!      J = integral over [0, 2] of (u^2 + u_t^2) / 2,
!
! the design pinned at nu_0 = 1 by r_s = nu - nu_0, marched by four
! composite schemes:
!
!      chained    dirk(2) over three instants, bdf(2) over the next
!                 four, adams(2) to the end, 101 equally spaced
!      blended    dirk(2) over three instants, then the blend of
!                 bdf(2) and bdf(3) cancelling the leading term of
!                 their dissipation, 101 equally spaced
!      windowed   dirk(4) at 0.025 to 0.5, bdf(4) at 0.025 to 1.25,
!                 adams(4) at 0.0125 to 2, the history carried across
!      adaptive   the instants and each step's family chosen from the
!                 pool of van_der_pol.f90 (g) for J within 1e-6 of
!                 sum |w f|, from 11 equally spaced instants
!
! Each is expanded along nu to order 4. For each the program writes
! schemes_<name>.csv, a row an instant: t, u, the multiplier of the
! motion law lambda_omega (the adjoint field) and du/dnu (the tangent
! field); and schemes_derivatives.csv, a row a scheme and an order k:
! d^k J / dnu^k by the expansion of the state (tangent) and by that of
! the reaction of the pin (adjoint), with the instants of the march.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol_schemes

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*), equidistribution
  use operation_family      , only : family, dirk, bdf, adams, chain, blend, DISSIPATION
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 2.0_dp, nu_0 = 1.0_dp, u_0 = 2.0_dp, u_t_0 = 0.0_dp
  integer , parameter :: order = 4
  real(dp), parameter :: eps(order) = [1.0e-5_dp, 1.0e-5_dp, 5.0e-4_dp, 5.0e-3_dp]
  character(len=8), parameter :: names(6) = [character(len=8) :: 'chained', 'blended', 'windowed', 'adaptive', 'blocks', &
       &                                       'frozen']
  integer , parameter :: counts(6) = [101, 101, 0, 11, 101, 0]
  real(dp) :: tangent(0:order), adjoint(order), up(0:order), down(0:order), unused(order), difference(order)
  integer :: out, s, k, n, q
  character(len=8), parameter :: primitives(9) = [character(len=8) :: 'dirk2', 'dirk3', 'dirk4', 'bdf2', 'bdf3', &
       &                                            'bdf4', 'adams2', 'adams3', 'adams4']
  logical :: rates
  character(len=16) :: arg, only

  call set_verbosity(0)
  ! rates: the velocity v and the acceleration a stated as unknowns, tied
  ! to u and v by laws paired with their own multipliers psi and phi,
  ! as the bodies of the rotor state them
  rates = .false.
  if (command_argument_count() >= 1) then
     call get_command_argument(1, arg)
     rates = trim(arg) == 'rates'
  end if
  ! a second argument marches only the scheme it names
  only = ''
  if (command_argument_count() >= 2) call get_command_argument(2, only)
  ! orders: each primitive family of orders two to four, started by
  ! the DIRK of its order, on 51, 101, 201 and 401 instants
  if (trim(arg) == 'orders') then
     open(newunit=out, file='orders_derivatives.csv', status='replace')
     write(out, '(a)') 'scheme,instants,k,adjoint,tangent'
     do s = 1, size(primitives)
        do k = 0, 3
           call march(trim(primitives(s)), 51 * 2**k - 2**k + 1, nu_0, .false., tangent, adjoint, n)
           write(out, '(a, ",", i0, ",0,", es24.16, ",", es24.16)') trim(primitives(s)), n, tangent(0), tangent(0)
           do q = 1, order
              write(out, '(a, ",", i0, ",", i0, 2(",", es24.16))') trim(primitives(s)), n, q, adjoint(q), tangent(q)
           end do
        end do
        print '(a, a)', trim(primitives(s)), ' done'
     end do
     close(out)
     stop
  end if
  if (rates) then
     open(newunit=out, file='rates_derivatives.csv', status='replace')
  else
     open(newunit=out, file='schemes_derivatives.csv', status='replace')
  end if
  write(out, '(a)') 'scheme,instants,k,adjoint,tangent,difference,adjoint_tangent,adjoint_difference'
  do s = 1, size(names)
     if (len_trim(only) > 0 .and. trim(only) /= trim(names(s))) cycle
     call march(trim(names(s)), counts(s), nu_0, .true., tangent, adjoint, n)
     do k = 1, order
        call march(trim(names(s)), counts(s), nu_0 + eps(k), .false., up, unused, n)
        call march(trim(names(s)), counts(s), nu_0 - eps(k), .false., down, unused, n)
        difference(k) = (up(k - 1) - down(k - 1)) / (2.0_dp * eps(k))
     end do
     call march(trim(names(s)), counts(s), nu_0, .false., tangent, adjoint, n)
     write(out, '(a, ",", i0, ",0,", es24.16, ",", es24.16, ",,,")') trim(names(s)), n, tangent(0), tangent(0)
     do k = 1, order
        write(out, '(a, ",", i0, ",", i0, 5(",", es24.16))') trim(names(s)), n, k, adjoint(k), tangent(k), &
             & difference(k), abs(adjoint(k) - tangent(k)) / abs(tangent(k)), &
             & abs(adjoint(k) - difference(k)) / abs(difference(k))
     end do
     print '(a, a, i6, a)', trim(names(s)), ': ', n, ' instants'
  end do
  close(out)

contains

  ! March the oscillator at the design nu_at by the scheme named,
  ! expanded along nu to order; return d^k J / dnu^k by the expansion of
  ! the state (tangent) and of the reaction of the pin (adjoint), and
  ! the number of instants; where recorded, write the fields
  subroutine march(name, n, nu_at, recorded, tangent, adjoint, instants)
    character(len=*), intent(in)  :: name
    integer         , intent(in)  :: n
    real(dp)        , intent(in)  :: nu_at
    logical         , intent(in)  :: recorded
    real(dp)        , intent(out) :: tangent(0:order), adjoint(order)
    integer         , intent(out) :: instants
    type(continuous_manifold)   :: manifold
    type(continuous_field)      :: t, nu, u, J, lambda_omega, lambda_ic, lambda_s, rest, rate, accel, v, a, psi, phi
    type(continuous_residual)   :: r_v, r_a
    type(discrete_field)        :: v_bar, a_bar, psi_bar, phi_bar, v_nu, a_nu
    type(continuous_residual)   :: r_omega, r_ic, r_s
    type(continuous_lagrangian) :: L
    type(discrete_manifold)   :: manifold_bar
    type(discrete_lagrangian) :: L_bar
    type(discrete_minimizer)  :: M_bar
    type(discrete_field)      :: estimate, solution, u_bar, lambda_bar, J_bar, lambda_s_bar, rate_bar, accel_bar, &
         &                       u_nu, rate_nu, accel_nu, check
    type(family), allocatable :: families(:), pool(:)
    integer     , allocatable :: firsts(:)
    real(dp)    , allocatable :: position(:)
    type(family) :: blended
    integer :: k, m, unit, p
    character(len=16) :: kind

    manifold = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('nu', nu_at))
    t        = manifold % coordinate('t')
    nu       = manifold % coordinate('nu')
    u        = manifold % unknown('u', [t, nu])
    r_s      = continuous_residual(manifold % design(), [nu - nu_at])
    lambda_s = r_s % multiplier('lambda_s')
    if (rates) then
       v       = manifold % unknown('v', [t, nu])
       a       = manifold % unknown('a', [t, nu])
       r_v     = continuous_residual(manifold, [u % derivative([t]) - v])
       r_a     = continuous_residual(manifold, [v % derivative([t]) - a])
       r_omega = continuous_residual(manifold, [a - nu*(1.0_dp - u*u)*v + u])
       r_ic    = continuous_residual(manifold % boundary(t, 0.0_dp), [u - u_0, v - u_t_0])
       J       = integral((u*u + v*v)/2.0_dp, over=manifold % time())
       psi     = r_v % multiplier('psi', [t, nu])
       phi     = r_a % multiplier('phi', [t, nu])
       lambda_omega = r_omega % multiplier('lambda_omega', [t, nu])
       lambda_ic    = r_ic % multiplier('lambda_ic', [nu])
       L       = J + psi*r_v + phi*r_a + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s
    else
       r_omega = continuous_residual(manifold, [u % derivative([t, t]) - nu*(1.0_dp - u*u)*u % derivative([t]) + u])
       r_ic    = continuous_residual(manifold % boundary(t, 0.0_dp), [u - u_0, u % derivative([t]) - u_t_0])
       J       = integral((u*u + u % derivative([t])**2)/2.0_dp, over=manifold % time())
       lambda_omega = r_omega % multiplier('lambda_omega', [t, nu])
       lambda_ic    = r_ic % multiplier('lambda_ic', [nu])
       L       = J + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s
    end if

    select case (name)
    case ('windowed')
       position = [(0.025_dp * k, k = 0, 20), (0.5_dp + 0.025_dp * k, k = 1, 30), (1.25_dp + 0.0125_dp * k, k = 1, 60)]
       m = size(position)
       families = [(dirk(4), k = 1, 21), (bdf(4), k = 22, 51), (adams(4), k = 52, m)]
       manifold_bar = manifold % discretize(time=points(position), design=expansion(order=order))
    case ('frozen')
       ! the instants and the family of each step that the adaptive
       ! march placed at nu = 1, read from frozen.txt and held fixed,
       ! the first family standing for the initial instant
       open(newunit=unit, file='frozen.txt', status='old')
       read(unit, *) m
       allocate(position(m), families(m))
       do k = 1, m
          read(unit, *) position(k), kind, p
          select case (trim(kind))
          case ('dirk')
             families(k) = dirk(p)
          case ('bdf')
             families(k) = bdf(p)
          case default
             families(k) = adams(p)
          end select
       end do
       close(unit)
       manifold_bar = manifold % discretize(time=points(position), design=expansion(order=order))
    case default
       m = n
       manifold_bar = manifold % discretize(time=points(m), design=expansion(order=order))
       select case (name)
       case ('blocks')
          ! the chained families, their instants solved together in
          ! windows: DIRK(2) over the first three instants, BDF(2) over
          ! the next four, AM(2) in windows of ten instants to the end
          firsts   = [1, 4, (8 + 10 * k, k = 0, (m - 8) / 10)]
          families = [dirk(2), bdf(2), (adams(2), k = 3, size(firsts))]
       case ('dirk2', 'dirk3', 'dirk4', 'bdf2', 'bdf3', 'bdf4', 'adams2', 'adams3', 'adams4')
          ! the family named, the steps before which fewer instants
          ! stand than it reads by the DIRK of its order
          read(name(len_trim(name):), *) p
          allocate(families(m))
          families(1) = dirk(p)
          do k = 2, m
             select case (name(1:1))
             case ('d')
                families(k) = dirk(p)
             case ('b')
                families(k) = bdf(p)
             case default
                families(k) = adams(p)
             end select
             if (families(k) % history_depth(1) > k - 1) families(k) = dirk(p)
          end do
       case ('blended')
          blended  = blend(of=[bdf(2), bdf(3)], cancelling=DISSIPATION)
          families = [(dirk(2), k = 1, 3), (blended, k = 4, m)]
       case default
          families = [(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, m)]
       end select
    end select

    if (name == 'adaptive') then
       pool  = [dirk(2), dirk(3), dirk(4), adams(2), adams(3), adams(4), bdf(2), bdf(3)]
       L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, m)]), &
            &                 placement=equidistribution(tolerance=1.0e-6_dp, pool=pool))
    else if (name == 'blocks') then
       L_bar = L % discretize(manifold_bar, time=chain(families, from=firsts))
    else
       L_bar = L % discretize(manifold_bar, time=chain(families, from=[(k, k = 1, m)]))
    end if
    rest     = continuous_field(manifold, [u_0])
    if (rates) rest = continuous_field(manifold, [u_0, u_t_0, 0.0_dp])
    estimate = rest % discretize(manifold_bar)
    M_bar    = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
    ! the adaptive march at nu = 1 prints the instants and families it places
    if (name == 'adaptive' .and. recorded) call set_verbosity(1)
    call L_bar % minimize(estimate, solution, by=M_bar)
    call set_verbosity(0)
    instants = solution % num_points()

    J_bar        = J % at(solution)
    lambda_s_bar = solution % fields(['lambda_s'])
    tangent(0)   = J_bar % value(1, 1)
    do k = 1, order
       if (k > 1) lambda_s_bar = lambda_s_bar % derivative([nu])
       tangent(k) = J_bar % value(1, 1 + k)
       adjoint(k) = -lambda_s_bar % value(1, 1)
    end do
    if (.not. recorded) return

    if (rates) then
       u_bar   = solution % fields(['u'])
       v_bar   = solution % fields(['v'])
       a_bar   = solution % fields(['a'])
       lambda_bar = solution % fields(['lambda_omega'])
       psi_bar = solution % fields(['psi'])
       phi_bar = solution % fields(['phi'])
       u_nu    = u_bar % derivative([nu])
       v_nu    = v_bar % derivative([nu])
       a_nu    = a_bar % derivative([nu])
       open(newunit=unit, file='rates_' // name // '.csv', status='replace')
       write(unit, '(a)') 't,u,v,a,lambda,psi,phi,u_nu,v_nu,a_nu'
       do k = 1, instants
          write(unit, '(es24.16, 9(",", es24.16))') u_bar % instant(k), u_bar % value(k, 1), v_bar % value(k, 1), &
               & a_bar % value(k, 1), lambda_bar % value(k, 1), psi_bar % value(k, 1), phi_bar % value(k, 1), &
               & u_nu % value(k, 1), v_nu % value(k, 1), a_nu % value(k, 1)
       end do
       close(unit)
       return
    end if

    ! the state, its two rates, the multiplier of the motion law and the
    ! derivatives of the three along nu, at the instants of the march
    u_bar      = solution % fields(['u'])
    rate       = u % derivative([t])
    accel      = u % derivative([t, t])
    rate_bar   = u_bar % derivative([t])
    accel_bar  = u_bar % derivative([t, t])
    lambda_bar = solution % fields(['lambda_omega'])
    u_nu       = u_bar % derivative([nu])
    rate_nu    = u_bar % derivative([t, nu])
    check      = rate % at(solution)
    accel_nu   = u_bar % derivative([t, t, nu])
    open(newunit=unit, file='schemes_' // name // '.csv', status='replace')
    write(unit, '(a)') 't,u,u_t,u_tt,lambda,u_nu,u_t_nu,u_tt_nu,u_t_check'
    do k = 1, instants
       write(unit, '(es24.16, 8(",", es24.16))') u_bar % instant(k), u_bar % value(k, 1), rate_bar % value(k, 1), &
            & accel_bar % value(k, 1), lambda_bar % value(k, 1), u_nu % value(k, 1), rate_nu % value(k, 1), &
            & accel_nu % value(k, 1), check % value(k, 1)
    end do
    close(unit)
  end subroutine march

end program van_der_pol_schemes
