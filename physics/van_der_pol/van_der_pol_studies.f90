!=====================================================================!
! THE STUDIES OF THE VAN DER POL OSCILLATOR IN THE PAPER ON GRAPH TIME
! INTEGRATORS
!
! The paper (doc/2026-boopathy-graph-time-integators-new.pdf, Sections
! IV and V) verifies the derivatives of a functional of the motion of
! the oscillator along its damping nu, and the order of accuracy of
! the motion and of those derivatives, first under one scheme and then
! under a march cut into windows, each window of a scheme and a step
! of its own. This program poses each of those studies from a setup,
! so that a reader may repeat them and vary them.
!
! The oscillator and the functional. The motion q(t, nu) satisfies
!
!      q_tt - nu (1 - q^2) q_t + q = 0,
!      q = q_0,  q_t = q_t_0  at t = 0,
!
! and the functional is the cumulative potential energy
!
!      F(nu) = integral over [0, T] of nu q^2 / 2,
!
! by default with nu_0 = 1, q_0 = 2, q_t_0 = 0 and T = 1. Its k-th
! derivative along nu at nu_0 is g_k, g_0 = F.
!
! The Lagrangian. Each law is paired with its multiplier, and the
! design is held at nu_0 by its pin r_s = nu - nu_0:
!
!      L = F + lambda_omega . r_omega + lambda_ic . r_ic
!            + lambda_s . r_s.
!
! Stationarity in the multipliers gives the motion, in q the adjoint
! equation, and in nu the reaction of the pin, lambda_s = -dF/dnu. The
! design is expanded at nu_0 to the order of the derivatives asked,
! so that one solve gives each g_k by two routes, as the paper's
! columns A and B: the expansion of the state, contracted in F (the
! tangent), and the expansion of -lambda_s, whose derivative of order
! k - 1 is g_k (the adjoint). The third route, column C, is central
! differences: g_1 from F at nu_0 +- eps, and g_k from g_(k-1) at
! nu_0 +- eps, each by a solve of its own at the shifted design. The
! paper's complex step at k = 1 is not available in real arithmetic.
!
! The march. Time is cut into one to four windows in turn, each of a
! scheme (dirk, bdf or adams), an order and a step that divides its
! span. A window's steps are blocks of its family; a multistep family
! reads the instants before it, those of the window before it among
! them. Near t = 0, where the instants before a step are fewer than
! its family reads, the step is a DIRK of its order (dirk, the
! default) or of the order those instants admit (lower_orders), whose
! first steps of order 1 set the error of the whole march: bdf(4) on
! primal_steps is of order 1.97 so, and 3.74 by dirk. The first instant
! takes no step and bears the initial data.
!
! The families are the library's, each stiffly accurate, its weights
! its last row: dirk(2) and dirk(3) Alexander's two and three stages,
! dirk(4) the five stages of Hairer and Wanner, the paper's SDIRK-4;
! bdf(p) the backward differences of order p; adams(p) the Adams-
! Moulton formula of order p, the converged corrector of the paper's
! predictor-corrector ABM-p. The paper's implicit midpoint rule and
! Crouzeix's tableaux of orders 3 and 4 are not stiffly accurate, and
! the library refuses them; their rows of the paper are not repeated.
!
! The studies (the entry study):
!
!   verification       Section IV.A: at the step h, g_k for k = 0 to
!                      derivatives, by the adjoint, the tangent and
!                      central differences, and their differences;
!   primal_order       Section IV.B: F at each step of primal_steps,
!                      and the order between three successive steps,
!                      log(|F_(j-1) - F_j| / |F_j - F_(j+1)|) /
!                      log(h_(j-1) / h_j);
!   derivative_order   Section IV.C: g_k by the adjoint at each step
!                      of derivative_steps and at reference_step, and the
!                      order between successive steps,
!                      log(e_j / e_(j+1)) / log(h_j / h_(j+1)), e the
!                      difference from the reference;
!   windows            Section V: the march of the windows, F summed
!                      over them and g_k by the three routes. The
!                      default is Section V.A's with SDIRK-4 in every
!                      window; scheme_2 = bdf and scheme_3 = adams, each
!                      of order 4, give Section V.B's;
!   optimization       the pin r_s removed and the energy
!                      J = integral over [0, T] of (q^2 + q_t^2) / 2
!                      attached in place of F, as the design problem (d)
!                      of van_der_pol.f90: L = J + lambda_omega . r_omega
!                      + lambda_ic . r_ic, whose stationarity in nu
!                      chooses nu where dJ/dnu = 0, Newton on the design
!                      reading the gradient and the Hessian from the
!                      expansion of order one. F has no such point:
!                      F = nu I(nu) with I > 0, and it falls without
!                      bound as nu decreases.
!
! The setup. Each entry is declared once with its group, its default,
! its bounds and its meaning (telemetry_link). Each argument is
! name=value, or a file of such lines; with --describe the program
! writes its entries as JSON and stops.
!
!      van_der_pol_studies study=primal_order order=3
!
! The records. The program writes van_der_pol_studies.jsonl, one JSON
! object a line: the setup received; with verification and windows,
! window, one a window (k, scheme, order, step, start, end, steps),
! derivative, one a k (k, adjoint, tangent, difference,
! difference_step, adjoint_tangent = |A - B| / |B| and
! adjoint_difference = |A - C| / |C|), and motion (t, q, q_t, lambda,
! the multiplier of the motion law, and q_nu, dq/dnu, at each
! instant); with optimization, design (nu_0, nu, energy_0, energy,
! gradient = dJ/dnu at nu) and motion at nu_0 and at nu, each with
! its nu; with primal_order, refinement, one a step (h, instants,
! F), and order (slopes); with derivative_order, reference (h, g),
! refinement, one a step (h, instants, g, error), and order, one a k
! (k, slopes).
!
! Measured. At h = 0.02 under dirk(4) the program gives the paper's
! SDIRK-4 row of Table 4: g_0 = 1.65210922, g_1 = 1.79778673,
! g_2 = 0.19984788 (0.19984789 in the paper), g_3 = -0.22348274 and
! g_4 = 0.22172798, the adjoint and the tangent within 1.8e-15.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program van_der_pol_studies

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*)
  use operation_family      , only : family, dirk, bdf, adams, chain
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer
  use telemetry_link        , only : command, downlink

  implicit none

  character(len=8), parameter :: suffix(4) = [character(len=8) :: '_1', '_2', '_3', '_4']

  type(command)  :: setup
  type(downlink) :: link

  ! the problem
  real(dp) :: nu_0, q_0, q_t_0, tolerance
  character(len=16) :: study

  ! the windows of the march: scheme, order, step and end of each, and
  ! how the steps near t = 0 are taken
  character(len=8) :: schemes(4), start, history
  integer  :: orders(4), num_windows
  real(dp) :: steps(4), ends(4)

  ! the derivatives asked and the steps of the studies
  integer :: derivatives
  real(dp), allocatable :: difference_steps(:,:), primal_steps(:,:), derivative_steps(:,:)
  real(dp) :: reference_step

  integer :: k

  !===================================================================!
  ! The setup
  !===================================================================!

  call setup % declare('study', 'study', 'verification', [character(len=16) :: 'verification', 'primal_order', &
       & 'derivative_order', 'windows', 'optimization'], 'what the run computes. verification (the paper''s Section IV.A): every &
       &design derivative at one time step, by three independent methods that must agree. primal_order (IV.B): &
       &$F$ at several time steps, to measure how fast it converges as the step shrinks. derivative_order (IV.C): &
       &the same for every design derivative. windows (V): one run whose time interval is cut into windows, each &
       &with its own time integrator and step. optimization: the pin of $\nu$ removed and the energy $J = \int_0^T &
       &(q^2 + \dot q^2)/2\,dt$ attached, so that stationarity chooses the $\nu$ where $dJ/d\nu = 0$; $F$ has no &
       &such point, as it falls without bound when $\nu$ decreases')
  call setup % declare('nu', 'problem', 1.0_dp, 'the damping parameter $\nu_0$ of the oscillator, the design &
       &variable: every derivative is taken with respect to $\nu$, at this value')
  call setup % declare('q_0', 'problem', 2.0_dp, 'the displacement $q$ at $t = 0$')
  call setup % declare('q_t_0', 'problem', 0.0_dp, 'the velocity $\dot q$ at $t = 0$')
  call setup % declare('final_time', 'problem', 1.0_dp, 'the end time $T$ of the simulation, and of the integral &
       &that defines $F$. In the windows study the last window''s end sets it instead', low=0.0_dp, open_low=.true., &
       & applies='study=verification|primal_order|derivative_order|optimization')
  call setup % declare('scheme', 'scheme', 'dirk', [character(len=8) :: 'dirk', 'bdf', 'adams'], 'the time &
       &integrator. dirk: a diagonally implicit Runge-Kutta method, one step at a time with several stages (order &
       &4 is the five-stage SDIRK-4 of Hairer and Wanner). bdf: backward differentiation, which reuses the last &
       &$p$ time points. adams: Adams-Moulton, which also reuses earlier points', &
       & applies='study=verification|primal_order|derivative_order|optimization')
  call setup % declare('order', 'scheme', 4, 'the order of accuracy $p$ of the integrator: halving the step &
       &divides its error by about $2^p$. dirk offers 2, 3 and 4', low=1, high=6, &
       & applies='study=verification|primal_order|derivative_order|optimization')
  call setup % declare('step', 'scheme', 0.02_dp, 'the time step $h$. $T / h$ must be a whole number, so that &
       &the last step lands exactly on $T$: with $T = 1$, $h = 0.02$ gives 50 steps, and $h = 0.03$ is refused', &
       & low=0.0_dp, open_low=.true., applies='study=verification|optimization')
  call setup % declare('primal_steps', 'scheme', reshape([0.04_dp, 0.02_dp, 0.01_dp, 0.005_dp], [1, 4]), &
       & 'the time steps at which $F$ is computed, coarse to fine, such as 0.04, 0.02, 0.01, 0.005. Each must &
       &divide $T$ exactly. At least three, because each estimate of the order compares three successive steps', &
       & low=[0.0_dp], high=[huge(1.0_dp)], least=3, most=8, applies='study=primal_order')
  call setup % declare('derivative_steps', 'scheme', reshape([0.1_dp, 0.05_dp, 0.025_dp], [1, 3]), &
       & 'the time steps at which every design derivative is computed, coarse to fine. Each is compared with the &
       &reference below, and the order is read from successive steps. Each must divide $T$; at least two', &
       & low=[0.0_dp], high=[huge(1.0_dp)], least=2, most=8, applies='study=derivative_order')
  call setup % declare('reference_step', 'scheme', 3.125e-3_dp, 'a much smaller time step $h_{\mathrm{ref}}$ &
       &whose derivatives stand in for the exact ones; it must divide $T$', &
       & low=0.0_dp, open_low=.true., applies='study=derivative_order')
  do k = 1, 4
     call window_entries(k)
  end do
  call setup % declare('start', 'march', 'dirk', [character(len=12) :: 'dirk', 'lower_orders'], 'how bdf and &
       &adams take their first steps, before enough earlier time points exist for them to reuse. dirk: those &
       &steps are taken by a Runge-Kutta method of the same order, so the full order is kept. lower_orders: the &
       &integrator starts at order 1 and raises its order as points accumulate, which limits the accuracy of the &
       &whole run (bdf of order 4 then measures about order 2)')
  call setup % declare('history', 'march', 'across', [character(len=8) :: 'across', 'within'], 'whether a bdf or &
       &adams window may reuse time points from the window before it. across: yes, it continues smoothly over the &
       &boundary. within: no, it restarts at the boundary as if at $t = 0$', applies='study=windows')
  call setup % declare('derivatives', 'derivatives', 4, 'the highest order $k$ of the design derivatives $g_k = &
       &d^k F / d\nu^k$ computed: 1 gives $dF/d\nu$ alone, 4 gives the first four', low=1, high=6, &
       & applies='study=verification|derivative_order|windows')
  call setup % declare('difference_steps', 'derivatives', reshape([1.0e-5_dp, 1.0e-5_dp, 5.0e-4_dp, 5.0e-3_dp], &
       & [1, 4]), 'the perturbations $\varepsilon$ of $\nu$ for the finite-difference check, one for each $k$ from &
       &1 on: $g_k$ is estimated from $g_{k-1}$ at $\nu_0 + \varepsilon$ and $\nu_0 - \varepsilon$. The last value &
       &is used for every higher $k$', &
       & low=[0.0_dp], high=[huge(1.0_dp)], least=1, most=6, applies='study=verification|windows')
  call setup % declare('newton_tolerance', 'solver', 1.0e-13_dp, 'the accuracy at which Newton''s method stops &
       &when it solves the nonlinear equations of each time step', low=0.0_dp, open_low=.true.)
  call setup % receive('van_der_pol_studies')

  study            = setup % word('study')
  nu_0             = setup % number('nu')
  q_0              = setup % number('q_0')
  q_t_0            = setup % number('q_t_0')
  start            = setup % word('start')
  history          = 'across'
  if (trim(study) == 'windows') history = setup % word('history')
  derivatives      = setup % whole('derivatives')
  difference_steps = setup % points('difference_steps')
  primal_steps     = setup % points('primal_steps')
  derivative_steps = setup % points('derivative_steps')
  reference_step   = setup % number('reference_step')
  tolerance        = setup % number('newton_tolerance')

  ! the windows: one, of the scheme, outside the study of windows
  if (trim(study) == 'windows') then
     call read_windows()
  else
     num_windows = 1
     schemes(1)  = setup % word('scheme')
     orders(1)   = setup % whole('order')
     ends(1)     = setup % number('final_time')
     steps(1)    = setup % number('step')
  end if
  call check_orders()

  if (this_image() == 1) then
     call set_verbosity(0)
     call link % open('van_der_pol_studies.jsonl')
     call setup % send(link)
  end if

  !===================================================================!
  ! The study
  !===================================================================!

  select case (trim(study))
  case ('verification', 'windows')
     call verify()
  case ('primal_order')
     call primal_order()
  case ('derivative_order')
     call derivative_order()
  case ('optimization')
     call optimize()
  end select

  if (this_image() == 1) call link % close()

contains

  ! Declare the scheme, order, step and end of window k, the first
  ! three by default Section V.A's: SDIRK-4 at 0.025 to 0.5, at 0.02
  ! to 1 and at 0.0125 to 1.5
  subroutine window_entries(k)
    integer, intent(in) :: k
    character(len=:), allocatable :: name, cut
    real(dp), parameter :: step_default(4) = [0.025_dp, 0.02_dp, 0.0125_dp, 0.01_dp]
    real(dp), parameter :: end_default(4) = [0.5_dp, 1.0_dp, 1.5_dp, 2.0_dp]
    name = achar(iachar('0') + k)
    cut  = 'scheme' // trim(suffix(k)) // '=dirk|bdf|adams'
    if (k == 1) then
       call setup % declare('scheme_1', 'windows', 'dirk', [character(len=8) :: 'dirk', 'bdf', 'adams'], 'the &
            &time integrator of window 1, which starts at $t = 0$', applies='study=windows')
       cut = 'study=windows'
    else if (k <= 3) then
       call setup % declare('scheme' // trim(suffix(k)), 'windows', 'dirk', [character(len=8) :: 'none', 'dirk', &
            & 'bdf', 'adams'], 'the time integrator of window ' // name // &
            & ', which starts where window ' // achar(iachar('0') + k - 1) // ' ends; none: no window ' // name, applies='study=windows')
    else
       call setup % declare('scheme' // trim(suffix(k)), 'windows', 'none', [character(len=8) :: 'none', 'dirk', &
            & 'bdf', 'adams'], 'the time integrator of window ' // name // &
            & ', which starts where window ' // achar(iachar('0') + k - 1) // ' ends; none: no window ' // name, applies='study=windows')
    end if
    call setup % declare('order' // trim(suffix(k)), 'windows', 4, 'the order of accuracy of window ' // name // &
         & '''s integrator; dirk offers 2, 3 and 4', &
         & low=1, high=6, applies=cut)
    call setup % declare('step' // trim(suffix(k)), 'windows', step_default(k), 'the time step of window ' // name // &
         & '; it must divide the window''s length exactly', low=0.0_dp, open_low=.true., applies=cut)
    call setup % declare('end' // trim(suffix(k)), 'windows', end_default(k), 'the time at which window ' // name // ' ends', &
         & low=0.0_dp, open_low=.true., applies=cut)
  end subroutine window_entries

  ! Read the windows, each up to the first of none, and refuse a
  ! window after a gap and ends that do not ascend
  subroutine read_windows()
    integer :: k
    character(len=8) :: word
    num_windows = 0
    do k = 1, 4
       word = setup % word('scheme' // trim(suffix(k)))
       if (trim(word) == 'none') cycle
       if (num_windows /= k - 1) error stop 'van_der_pol_studies: each window follows the one before it; &
            &a window after one of none is refused'
       num_windows = k
       schemes(k)  = word
       orders(k)   = setup % whole('order' // trim(suffix(k)))
       steps(k)    = setup % number('step' // trim(suffix(k)))
       ends(k)     = setup % number('end' // trim(suffix(k)))
       if (k > 1) then
          if (ends(k) <= ends(k - 1)) error stop 'van_der_pol_studies: each window ends after the one before it'
       end if
    end do
  end subroutine read_windows

  ! Refuse a DIRK of an order the library has no tableau of
  subroutine check_orders()
    integer :: k
    do k = 1, num_windows
       if (trim(schemes(k)) /= 'dirk') cycle
       if (orders(k) < 2 .or. orders(k) > 4) error stop 'van_der_pol_studies: a DIRK is of order 2, 3 or 4, &
            &each stiffly accurate'
    end do
  end subroutine check_orders

  ! The steps of window k, refused where its step does not divide its
  ! span
  integer function window_steps(k)
    integer, intent(in) :: k
    real(dp) :: span
    character(len=200) :: message
    span = ends(k)
    if (k > 1) span = ends(k) - ends(k - 1)
    window_steps = nint(span / steps(k))
    if (window_steps < 1 .or. abs(window_steps * steps(k) - span) > 1.0e-9_dp * span) then
       write(message, '(a, i0, a, es12.5, a, es12.5)') 'van_der_pol_studies: the step of window ', k, &
            & ' does not divide its span; h = ', steps(k), ', span = ', span
       error stop trim(message)
    end if
  end function window_steps

  ! The instants: 0, then the steps of each window in turn, each
  ! window's last instant at its end
  function instant_positions() result(position)
    real(dp), allocatable :: position(:)
    real(dp) :: from
    integer  :: k, j, n
    position = [0.0_dp]
    from = 0.0_dp
    do k = 1, num_windows
       n = window_steps(k)
       position = [position, (from + j * steps(k), j = 1, n - 1), ends(k)]
       from = ends(k)
    end do
  end function instant_positions

  ! The family of a scheme of an order
  function scheme_family(scheme, order) result(f)
    character(len=*), intent(in) :: scheme
    integer         , intent(in) :: order
    type(family) :: f
    select case (trim(scheme))
    case ('bdf')
       f = bdf(order)
    case ('adams')
       f = adams(order)
    case default
       f = dirk(order)
    end select
  end function scheme_family

  ! The family of the step to instant i, of window of: near t = 0,
  ! where the i - 1 instants before it are fewer than the family reads,
  ! at the order those instants admit (lower_orders) or a DIRK of its
  ! order (dirk)
  function step_family(i, of, first) result(f)
    integer, intent(in) :: i, of, first
    type(family) :: f
    integer :: p, before
    ! the instants the step may read: all before it, or its window's
    before = i - 1
    if (trim(history) == 'within') before = i - first
    f = scheme_family(schemes(of), orders(of))
    if (f % history_depth(1) <= before) return
    if (trim(start) == 'dirk') then
       f = dirk(min(4, max(2, orders(of))))
       return
    end if
    p = orders(of)
    do while (p > 1)
       p = p - 1
       f = scheme_family(schemes(of), p)
       if (f % history_depth(1) <= before) return
    end do
  end function step_family

  ! The chain of the march: the first instant alone, which takes no
  ! step and bears the initial data, by the first window's DIRK or by
  ! dirk(2) where the first window is multistep; then each step a block
  ! of the family of its window
  function marched_chain() result(march)
    type(chain) :: march
    type(family), allocatable :: families(:)
    integer, allocatable :: of(:), first(:)
    integer :: i, k, n
    ! of(i), the window of the step to instant i, and first(k), the
    ! first instant of window k, the last of the window before it
    allocate(of(1), first(num_windows))
    of(1) = 1
    do k = 1, num_windows
       first(k) = size(of)
       n  = window_steps(k)
       of = [of, (k, i = 1, n)]
    end do
    if (trim(schemes(1)) == 'dirk') then
       families = [dirk(orders(1))]
    else
       families = [dirk(2)]
    end if
    do i = 2, size(of)
       families = [families, step_family(i, of(i), first(of(i)))]
    end do
    march = chain(families, from=[(i, i = 1, size(of))])
  end function marched_chain

  ! Solve L at the design nu_at, expanded to order, and return the
  ! derivatives of its objective of orders 0 to order by the tangent
  ! and, from order 1, by the adjoint; where recorded, write the
  ! motion. attached names what the laws carry: by default the pin
  ! and F; energy, the pin and J; design, J alone, the pin removed,
  ! whose solve chooses nu, returned in found
  subroutine solve(nu_at, order, tangent, adjoint, recorded, attached, found)
    real(dp), intent(in)  :: nu_at
    integer , intent(in)  :: order
    real(dp), intent(out) :: tangent(0:order), adjoint(order)
    logical , intent(in)  :: recorded
    character(len=*), intent(in), optional :: attached
    real(dp), intent(out), optional :: found

    type(continuous_manifold)   :: manifold
    type(discrete_manifold)     :: manifold_bar
    type(continuous_field)      :: t, nu, q, F, lambda_omega, lambda_ic, lambda_s, rest, rate
    type(continuous_residual)   :: r_omega, r_ic, r_s
    type(continuous_lagrangian) :: L
    type(discrete_lagrangian)   :: L_bar
    type(discrete_minimizer)    :: M_bar
    type(discrete_field)        :: estimate, solution, F_bar, lambda_s_bar, q_bar, rate_bar, lambda_bar, q_nu_bar, nu_bar
    real(dp), allocatable       :: position(:)
    character(len=8)            :: what
    real(dp) :: nu_end
    integer :: k, n

    what = 'f'
    if (present(attached)) what = attached

    ! the domain, its coordinates and the unknown motion
    position = instant_positions()
    n        = size(position)
    manifold = continuous_manifold(time=interval(0.0_dp, ends(num_windows)), design=parameter('nu', nu_at))
    t        = manifold % coordinate('t')
    nu       = manifold % coordinate('nu')
    q        = manifold % unknown('q', [t, nu])

    ! the motion law, the initial data and the pin of the design
    r_omega = continuous_residual(manifold, [q % derivative([t, t]) - nu*(1.0_dp - q*q)*q % derivative([t]) + q])
    r_ic    = continuous_residual(manifold % boundary(t, 0.0_dp), [q - q_0, q % derivative([t]) - q_t_0])
    r_s     = continuous_residual(manifold % design(), [nu - nu_at])

    ! the objective, F or the energy J, and the pairings: the pin
    ! attached but in the design, where its removal frees nu
    F = integral(nu*q*q/2.0_dp, over=manifold % time())
    if (what /= 'f') F = integral((q*q + q % derivative([t])**2)/2.0_dp, over=manifold % time())
    lambda_omega = r_omega % multiplier('lambda_omega', [t, nu])
    lambda_ic    = r_ic % multiplier('lambda_ic', [nu])
    lambda_s     = r_s % multiplier('lambda_s')
    L            = F + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s
    if (what == 'design') L = F + lambda_omega*r_omega + lambda_ic*r_ic

    ! the instants of the windows and the expansion along nu
    if (num_windows == 1) then
       manifold_bar = manifold % discretize(time=points(n), design=expansion(order=order))
    else
       manifold_bar = manifold % discretize(time=points(position), design=expansion(order=order))
    end if
    L_bar    = L % discretize(manifold_bar, time=marched_chain())
    rest     = continuous_field(manifold, [q_0])
    estimate = rest % discretize(manifold_bar)

    ! Newton in each block, the tying rows eliminated, the rest by LU
    M_bar = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=tolerance))
    call L_bar % minimize(estimate, solution, by=M_bar)

    ! F and its derivatives by the expansion of the state
    F_bar = F % at(solution)
    do k = 0, order
       tangent(k) = F_bar % value(1, 1 + k)
    end do

    ! the same by the expansion of the reaction of the pin; the design
    ! has no pin, and its nu is the solution's
    nu_end = nu_at
    if (what == 'design') then
       nu_bar = solution % fields(['nu'])
       nu_end = nu_bar % value(1, 1)
       adjoint = tangent(1:order)
       if (present(found)) found = nu_end
    else
       lambda_s_bar = solution % fields(['lambda_s'])
       do k = 1, order
          if (k > 1) lambda_s_bar = lambda_s_bar % derivative([nu])
          adjoint(k) = -lambda_s_bar % value(1, 1)
       end do
    end if

    if (.not. recorded .or. this_image() /= 1) return

    ! the motion, its rate, the multiplier of the motion law and, with
    ! an expansion, dq/dnu at each instant
    q_bar      = solution % fields(['q'])
    rate       = q % derivative([t])
    rate_bar   = rate % at(solution)
    lambda_bar = solution % fields(['lambda_omega'])
    call link % begin('motion')
    call link % put('nu', nu_end)
    call link % put('t', position)
    call link % put('q', [(q_bar % value(k, 1), k = 1, n)])
    call link % put('q_t', [(rate_bar % value(k, 1), k = 1, n)])
    call link % put('lambda', [(lambda_bar % value(k, 1), k = 1, n)])
    if (order >= 1) then
       q_nu_bar = q_bar % derivative([nu])
       call link % put('q_nu', [(q_nu_bar % value(k, 1), k = 1, n)])
    end if
    call link % send()
  end subroutine solve

  ! The optimization: the energy at nu_0 with the pin, then the pin
  ! removed, whose stationarity chooses nu; the motion written at both
  subroutine optimize()
    real(dp) :: before(0:1), after(0:1), unused(1), nu_found

    call send_windows()
    call solve(nu_0, 1, before, unused, .true., attached='energy')
    call solve(nu_0, 1, after, unused, .true., attached='design', found=nu_found)
    print '(a, es24.16, a, es24.16)', 'nu_0 = ', nu_0, '   J = ', before(0)
    print '(a, es24.16, a, es24.16, a, es12.4)', 'nu   = ', nu_found, '   J = ', after(0), '   dJ/dnu = ', after(1)
    if (this_image() /= 1) return
    call link % begin('design')
    call link % put('nu_0', nu_0)
    call link % put('nu', nu_found)
    call link % put('energy_0', before(0))
    call link % put('energy', after(0))
    call link % put('gradient_0', before(1))
    call link % put('gradient', after(1))
    call link % send()
  end subroutine optimize

  ! Write the windows of the march
  subroutine send_windows()
    integer :: k
    real(dp) :: from
    if (this_image() /= 1) return
    from = 0.0_dp
    do k = 1, num_windows
       call link % begin('window')
       call link % put('k', k)
       call link % put('scheme', trim(schemes(k)))
       call link % put('order', orders(k))
       call link % put('step', steps(k))
       call link % put('start', from)
       call link % put('end', ends(k))
       call link % put('steps', window_steps(k))
       call link % send()
       from = ends(k)
    end do
  end subroutine send_windows

  ! eps of the central difference of g_k
  real(dp) function difference_step(k)
    integer, intent(in) :: k
    difference_step = difference_steps(1, min(k, size(difference_steps, 2)))
  end function difference_step

  ! Sections IV.A and V: g_k by the adjoint, the tangent and central
  ! differences of g_(k-1), each at nu_0 +- eps by a solve of order
  ! k - 1
  subroutine verify()
    real(dp) :: tangent(0:derivatives), adjoint(derivatives)
    real(dp), allocatable :: above(:), below(:), unused(:)
    real(dp) :: eps, difference
    integer  :: k

    call send_windows()
    call solve(nu_0, derivatives, tangent, adjoint, .true.)
    if (this_image() == 1) then
       call link % begin('derivative')
       call link % put('k', 0)
       call link % put('tangent', tangent(0))
       call link % send()
    end if
    print '(a, es24.16)', 'g_0 = F                  = ', tangent(0)
    print '(a)', '  k  adjoint                 tangent                 difference              |A-B|/|B|   |A-C|/|C|'

    do k = 1, derivatives
       eps = difference_step(k)
       allocate(above(0:k - 1), below(0:k - 1), unused(max(k - 1, 1)))
       call solve(nu_0 + eps, k - 1, above, unused(1:k - 1), .false.)
       call solve(nu_0 - eps, k - 1, below, unused(1:k - 1), .false.)
       difference = (above(k - 1) - below(k - 1)) / (2.0_dp * eps)
       deallocate(above, below, unused)
       print '(i3, 3es24.16, 2es12.2)', k, adjoint(k), tangent(k), difference, &
            & relative(adjoint(k), tangent(k)), relative(adjoint(k), difference)
       if (this_image() /= 1) cycle
       call link % begin('derivative')
       call link % put('k', k)
       call link % put('adjoint', adjoint(k))
       call link % put('tangent', tangent(k))
       call link % put('difference', difference)
       call link % put('difference_step', eps)
       call link % put('adjoint_tangent', relative(adjoint(k), tangent(k)))
       call link % put('adjoint_difference', relative(adjoint(k), difference))
       call link % send()
    end do
  end subroutine verify

  ! Section IV.B: F at each step, and the order of three successive
  ! steps by the differences of F, which no reference saturates
  subroutine primal_order()
    real(dp), allocatable :: values(:), slopes(:)
    real(dp) :: tangent(0:0), adjoint(0)
    integer  :: j, m

    m = size(primal_steps, 2)
    allocate(values(m))
    do j = 1, m
       steps(1) = primal_steps(1, j)
       call solve(nu_0, 0, tangent, adjoint, .false.)
       values(j) = tangent(0)
       print '(a, es12.5, a, es24.16)', 'h = ', steps(1), '   F = ', values(j)
       if (this_image() /= 1) cycle
       call link % begin('refinement')
       call link % put('h', steps(1))
       call link % put('instants', window_steps(1) + 1)
       call link % put('F', values(j))
       call link % send()
    end do

    allocate(slopes(m - 2))
    do j = 2, m - 1
       slopes(j - 1) = log(abs(values(j - 1) - values(j)) / abs(values(j) - values(j + 1))) / &
            & log(primal_steps(1, j - 1) / primal_steps(1, j))
    end do
    print '(a, 8f8.3)', 'observed order           = ', slopes
    if (this_image() /= 1) return
    call link % begin('order')
    call link % put('slopes', slopes)
    call link % send()
  end subroutine primal_order

  ! Section IV.C: g_k at each step and at the reference step, and the
  ! order of successive steps by the differences from the reference
  subroutine derivative_order()
    real(dp) :: reference(0:derivatives), tangent(0:derivatives), adjoint(derivatives)
    real(dp), allocatable :: error(:,:), slopes(:)
    integer  :: j, k, m

    m = size(derivative_steps, 2)
    allocate(error(0:derivatives, m))

    ! the reference, g_0 by F and each g_k by the adjoint, as at each
    ! step below
    steps(1) = reference_step
    call solve(nu_0, derivatives, reference, adjoint, .false.)
    reference(1:derivatives) = adjoint
    if (this_image() == 1) then
       call link % begin('reference')
       call link % put('h', reference_step)
       call link % put('g', reference)
       call link % send()
    end if
    print '(a, es12.5, a, 7es24.16)', 'h_ref = ', reference_step, '   g = ', reference

    ! each step, its g_k by the adjoint and their differences from the
    ! reference
    do j = 1, m
       steps(1) = derivative_steps(1, j)
       call solve(nu_0, derivatives, tangent, adjoint, .false.)
       tangent(1:derivatives) = adjoint
       error(:, j) = abs(tangent - reference)
       print '(a, es12.5, a, 7es12.4)', 'h = ', steps(1), '   |g - g_ref| = ', error(:, j)
       if (this_image() /= 1) cycle
       call link % begin('refinement')
       call link % put('h', steps(1))
       call link % put('instants', window_steps(1) + 1)
       call link % put('g', tangent)
       call link % put('error', error(:, j))
       call link % send()
    end do

    ! the order of each g_k between successive steps
    allocate(slopes(m - 1))
    do k = 0, derivatives
       do j = 1, m - 1
          slopes(j) = log(error(k, j) / error(k, j + 1)) / log(derivative_steps(1, j) / derivative_steps(1, j + 1))
       end do
       print '(a, i0, a, 7f8.3)', 'k = ', k, '   observed order = ', slopes
       if (this_image() /= 1) cycle
       call link % begin('order')
       call link % put('k', k)
       call link % put('slopes', slopes)
       call link % send()
    end do
  end subroutine derivative_order

  ! |a - b| / |b|, or |a - b| where b is zero
  real(dp) function relative(a, b)
    real(dp), intent(in) :: a, b
    relative = abs(a - b)
    if (b /= 0.0_dp) relative = relative / abs(b)
  end function relative

end program van_der_pol_studies
