!=====================================================================!
! TWO VAN DER POL OSCILLATORS JOINED BY A SPRING
!
! Consider two Van der Pol oscillators, u1 and u2, joined by a spring
! of stiffness k_s. Each oscillator has its own law and its own
! unknown. The spring pulls them towards each other with a force f,
! and f is the one unknown that both oscillators read:
!
!      u1_tt - nu (1 - u1^2) u1_t + u1 + f = 0,
!      u2_tt - nu (1 - u2^2) u2_t + u2 - f = 0,
!      f - k_s (u1 - u2) = 0,
!      u1 = u1_0, u1_t = 0 and u2 = u2_0, u2_t = 0 at t = 0.
!
! The third law is the spring's. It is the only law that reads both
! oscillators. Each oscillator's law reads its own unknown and f
! alone. We measure the motion of both by their quadratic energy,
!
!      J = integral over [0, T] of (u1^2 + u1_t^2 + u2^2 + u2_t^2) / 2.
!
! The domain is [0, T] x {k_s}, with the stiffness as the design
! coordinate, so that we can ask how the energy responds to the
! spring. A pin r_s = k_s - k_s_0 fixes the design, as in the single
! oscillator's program.
!
! Each law is a term of its own, with a multiplier of its own:
! lambda_1 of oscillator 1's law r_1, lambda_2 of oscillator 2's law
! r_2 and lambda_c of the spring's law r_c. The data of each
! oscillator are a condition of their own. The Lagrangian is the sum
! of three, each law with its data or with the pin:
!
!      L1 = lambda_1 r_1 + lambda_ic1 . r_ic1             oscillator 1
!      L2 = lambda_2 r_2 + lambda_ic2 . r_ic2             oscillator 2
!      Lc = J + lambda_c r_c + lambda_s . r_s             the spring
!
! Each is discretized along time by a chain of its own, and the
! discrete Lagrangian is the sum of the three images,
! L_h = L1_h + L2_h + Lc_h. L1 alone states the law of u1 and reads f;
! the sum states a law for each unknown in the order summed, r_1 in
! the row of u1, r_2 of u2 and r_c of f, the order in which the
! manifold declares them.
!
! The multiplier lambda_c(t) is the sensitivity of J to a source added
! to the spring's law at t, and lambda_s = -dJ/dk_s.
!
! With families 0 every law is marched by the chain of the single
! oscillator's program: dirk(2) over the first three instants, bdf(2)
! over the next four, and adams(2) to the end. With families 1,
! oscillator 1 and the spring take bdf(2) after the three instants of
! dirk(2), and oscillator 2 adams(2): the families share the instants.
! With families 2, oscillator 1 takes bdf(2) after the three instants
! of dirk(2), and oscillator 2 and the spring dirk(2) throughout: at
! the first stage of dirk(2), u1 is the trace of bdf(2), its
! interpolant through three instants. Families 3 is families 2 with
! adams(2) on oscillator 1, and families 4 families 2 with dirk(3) on
! oscillator 2 and the spring, of orders 2 and 3. Each is solved by
! Newton with elimination and a dense direct solve at tolerance
! 1e-13. Along k_s the discrete image is the expansion of the
! requested order at k_s_0.
!
! (a) DECOUPLING. With k_s = 0 the spring exerts no force, and each
! oscillator must move as it would alone. We solve the coupled
! Lagrangian at k_s = 0 and the single oscillator, with u1's data,
! on the same instants and chain, and report the largest difference
! between u1 and the single oscillator over the instants. A block now
! has three unknowns in place of one, and Newton iterates on all of
! them, so the two need agree only to the tolerance of Newton. At
! eleven instants the recorded difference is 0, and u1(T) =
! 0.28956442931103255 is the single oscillator's program's u(T) to
! every digit.
!
! (b) COUPLING. At k_s = k_s_0 the spring transfers energy between
! the oscillators. We report the motion of both, the force and
! lambda_c across tenths of the interval, and J. At eleven instants,
! k_s_0 = 0.5, u1_0 = 2 and u2_0 = 1, the recorded u1(T) =
! -0.35537332472525041, u2(T) = -0.27359607186459867 and
! J = 4.8842632164672288. The spring's force falls from 0.5 at t = 0
! to -0.041 at T, as the two motions approach each other.
!
! (c) SENSITIVITY TO THE SPRING. The same solve gives dJ/dk_s twice:
! from the multiplier of the pin, -lambda_s, and from the expansion of
! the state along k_s. At eleven instants and order one the recorded
! values are 0.19143536708051645 and 0.19143536708051387, a
! difference of 2.6e-15.
!
! With equal data, u1_0 = u2_0, the oscillators move together, the
! spring is never stretched, and f vanishes at every instant. At
! eleven instants and u2_0 = 2 the recorded max |f| and
! max |u1 - u2| are 0, and J = 6.2718938091301704, twice the single
! oscillator's J = 3.1359469045650852 to every digit.
!
! (d) THE SUM. With families 0, the three images summed are the
! image of the sum, (L1 + L2 + Lc)_h; we report the largest
! difference of u1, u2 and f over the instants, and of J.
!
! The program prints L as formulas and as a tree. The command line
! sets the instant count, k_s_0, u2_0, the expansion order and the
! families, with defaults 11, 0.5, 1, 1 and 0.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program coupled_van_der_pol

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, interval, points, parameter
  use operation_expansion   , only : expansion
  use operation_field       , only : continuous_field, discrete_field, integral, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, operator(+), &
       &                             operator(*)
  use operation_family      , only : family, dirk, bdf, adams, chain
  use view_residual         , only : formula, tree
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 2.0_dp, nu = 1.0_dp, u1_0 = 2.0_dp, u_t_0 = 0.0_dp
  real(dp) :: k_s_0, u2_0
  integer  :: num_instants, order, families

  type(continuous_manifold)   :: free, alone, manifold
  type(discrete_manifold)     :: free_bar, alone_bar, manifold_bar
  type(continuous_lagrangian) :: L, L1, L2, Lc
  type(continuous_field)      :: J, rest
  type(discrete_lagrangian)   :: L_bar
  type(discrete_field)        :: estimate, solution, single, whole, u1_bar, u2_bar, f_bar, u_bar, lambda_c_bar, &
       &                         lambda_s_bar, J_bar, J_whole
  integer                     :: k

  num_instants = nint(argument(1, 11.0_dp))
  k_s_0        = argument(2, 0.5_dp)
  u2_0         = argument(3, 1.0_dp)
  order        = nint(argument(4, 1.0_dp))
  families     = nint(argument(5, 0.0_dp))

  ! Let image 1 report convergence so we can follow each solve.
  if (this_image() == 1) call set_verbosity(1)

  !===================================================================!
  ! (a) DECOUPLING. Solve the coupled Lagrangian at k_s = 0 and the
  ! single oscillator with u1's data, on the same instants and chain.
  !===================================================================!

  free = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('k_s', 0.0_dp))
  call oscillators(free, 0.0_dp, L1, L2, Lc, J)
  free_bar = free % discretize(time=points(num_instants), design=expansion(order=order))
  rest     = continuous_field(free, [u1_0, u2_0, 0.0_dp])
  estimate = rest % discretize(free_bar)
  call solve(L1 % discretize(free_bar, time=march(0)) + L2 % discretize(free_bar, time=march(0)) &
       &     + Lc % discretize(free_bar, time=march(0)), estimate, solution)
  u1_bar = solution % fields(['u1'])

  alone = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('k_s', 0.0_dp))
  call oscillator(alone, L)
  alone_bar = alone % discretize(time=points(num_instants), design=expansion(order=order))
  rest      = continuous_field(alone, [u1_0])
  estimate  = rest % discretize(alone_bar)
  call solve(L % discretize(alone_bar, time=march(0)), estimate, single)
  u_bar = single % fields(['u'])

  print '(a)', '(a) decoupling: k_s = 0, against the single oscillator with the data of u1'
  print '(a, es24.16)', 'u1(T)                   = ', u1_bar % value(num_instants, 1)
  print '(a, es24.16)', 'u(T), single            = ', u_bar % value(num_instants, 1)
  print '(a, es24.16)', 'max |u1 - u|            = ', &
       & maxval([(abs(u1_bar % value(k, 1) - u_bar % value(k, 1)), k = 1, num_instants)])

  !===================================================================!
  ! (b) COUPLING and (c) SENSITIVITY TO THE SPRING. Add J at k_s_0.
  !===================================================================!

  manifold = continuous_manifold(time=interval(0.0_dp, T_final), design=parameter('k_s', k_s_0))
  call oscillators(manifold, k_s_0, L1, L2, Lc, J)
  manifold_bar = manifold % discretize(time=points(num_instants), design=expansion(order=order))
  Lc           = J + Lc
  L            = L1 + L2 + Lc

  ! Show the energy and the paired laws, first as formulas and then
  ! as a tree.
  print '(a)', 'the Lagrangian of (b) and (c):'
  print '(a)', formula(L)
  print '(a)', tree(L)

  rest     = continuous_field(manifold, [u1_0, u2_0, 0.0_dp])
  estimate = rest % discretize(manifold_bar)
  call solve(L1 % discretize(manifold_bar, time=march(1)) + L2 % discretize(manifold_bar, time=march(2)) &
       &     + Lc % discretize(manifold_bar, time=march(3)), estimate, solution)

  u1_bar           = solution % fields(['u1'])
  u2_bar           = solution % fields(['u2'])
  f_bar            = solution % fields(['f'])
  lambda_c_bar     = solution % fields(['lambda_c'])
  lambda_s_bar     = solution % fields(['lambda_s'])
  J_bar            = J % at(solution)

  print '(a, i0)', '(b) coupling: L_h = L1_h + L2_h + Lc_h, families ', families
  do k = 1, num_instants
     if (mod(k - 1, max(1, (num_instants - 1) / 10)) == 0) then
        print '(a, f8.4, a, es16.8, a, es16.8, a, es16.8, a, es16.8)', 't = ', manifold_bar % instant(k), &
             & '   u1 = ', u1_bar % value(k, 1), '   u2 = ', u2_bar % value(k, 1), '   f = ', f_bar % value(k, 1), &
             & '   lambda_c = ', lambda_c_bar % value(k, 1)
     end if
  end do
  print '(a, es24.16)', 'u1(T)                   = ', u1_bar % value(num_instants, 1)
  print '(a, es24.16)', 'u2(T)                   = ', u2_bar % value(num_instants, 1)
  print '(a, es24.16)', 'J                       = ', J_bar % value(1, 1)
  print '(a, es24.16)', 'max |f|                 = ', maxval([(abs(f_bar % value(k, 1)), k = 1, num_instants)])
  print '(a, es24.16)', 'max |u1 - u2|           = ', &
       & maxval([(abs(u1_bar % value(k, 1) - u2_bar % value(k, 1)), k = 1, num_instants)])

  ! (c) Read dJ/dk_s from the pin and from the expansion of the state.
  print '(a)', '(c) sensitivity to the spring: the same solve'
  print '(a, es24.16)', 'lambda_s = -dJ / dk_s    = ', lambda_s_bar % value(1, 1)
  if (order >= 1) then
     print '(a, es24.16)', 'dJ / dk_s, expansion     = ', J_bar % value(1, 2)
     print '(a, es24.16)', 'their difference         = ', J_bar % value(1, 2) + lambda_s_bar % value(1, 1)
  end if

  ! (d) The image of the sum against the sum of the images.
  if (families == 0) then
     call solve(L % discretize(manifold_bar, time=march(0)), estimate, whole)
     J_whole = J % at(whole)
     print '(a)', '(d) the sum: (L1 + L2 + Lc)_h against L1_h + L2_h + Lc_h'
     print '(a, 4es12.4)', 'max |difference| of u1, u2, f and J = ', difference('u1'), difference('u2'), &
          & difference('f'), abs(J_whole % value(1, 1) - J_bar % value(1, 1))
  end if

contains

  ! State the two oscillators, the spring and the energy on a manifold
  ! whose design coordinate k_s is pinned at k_s_value: each
  ! oscillator's law with its data, L1 and L2, and the spring's law
  ! with the pin, Lc. The manifold declares the unknowns u1, u2 and f
  ! in that order, the order of the laws r_1, r_2 and r_c in
  ! L1 + L2 + Lc.
  subroutine oscillators(manifold, k_s_value, L1, L2, Lc, J)
    type(continuous_manifold)  , intent(inout) :: manifold
    real(dp)                   , intent(in)    :: k_s_value
    type(continuous_lagrangian), intent(out)   :: L1, L2, Lc
    type(continuous_field)     , intent(out)   :: J
    type(continuous_field)    :: t, k_s, u1, u2, f
    type(continuous_residual) :: r_1, r_2, r_c, r_ic1, r_ic2, r_s
    t   = manifold % coordinate('t')
    k_s = manifold % coordinate('k_s')
    u1  = manifold % unknown('u1', [t, k_s])
    u2  = manifold % unknown('u2', [t, k_s])
    f   = manifold % unknown('f', [t, k_s])
    r_1   = continuous_residual(manifold, [u1 % derivative([t, t]) - nu*(1.0_dp - u1*u1)*u1 % derivative([t]) + u1 + f])
    r_2   = continuous_residual(manifold, [u2 % derivative([t, t]) - nu*(1.0_dp - u2*u2)*u2 % derivative([t]) + u2 - f])
    r_c   = continuous_residual(manifold, [f - k_s*(u1 - u2)])
    r_ic1 = continuous_residual(manifold % boundary(t, 0.0_dp), [u1 - u1_0, u1 % derivative([t]) - u_t_0])
    r_ic2 = continuous_residual(manifold % boundary(t, 0.0_dp), [u2 - u2_0, u2 % derivative([t]) - u_t_0])
    r_s   = continuous_residual(manifold % design(), [k_s - k_s_value])
    L1 = r_1 % multiplier('lambda_1', [t, k_s])*r_1 + r_ic1 % multiplier('lambda_ic1', [k_s])*r_ic1
    L2 = r_2 % multiplier('lambda_2', [t, k_s])*r_2 + r_ic2 % multiplier('lambda_ic2', [k_s])*r_ic2
    Lc = r_c % multiplier('lambda_c', [t, k_s])*r_c + r_s % multiplier('lambda_s')*r_s
    J = integral((u1*u1 + u1 % derivative([t])**2 + u2*u2 + u2 % derivative([t])**2)/2.0_dp, &
         &       over=manifold % time())
  end subroutine oscillators

  ! State the single oscillator with u1's data on a manifold of its
  ! own, its design pinned at zero, which its law does not read.
  subroutine oscillator(manifold, L)
    type(continuous_manifold)  , intent(inout) :: manifold
    type(continuous_lagrangian), intent(out)   :: L
    type(continuous_field)    :: t, k_s, u
    type(continuous_residual) :: r_omega, r_ic, r_s
    t       = manifold % coordinate('t')
    k_s     = manifold % coordinate('k_s')
    u       = manifold % unknown('u', [t, k_s])
    r_omega = continuous_residual(manifold, [u % derivative([t, t]) - nu*(1.0_dp - u*u)*u % derivative([t]) + u])
    r_ic    = continuous_residual(manifold % boundary(t, 0.0_dp), [u - u1_0, u % derivative([t]) - u_t_0])
    r_s     = continuous_residual(manifold % design(), [k_s - 0.0_dp])
    L = r_omega % multiplier('lambda_omega', [t, k_s])*r_omega + r_ic % multiplier('lambda_ic', [k_s])*r_ic &
         & + r_s % multiplier('lambda_s')*r_s
  end subroutine oscillator

  ! The chain of law 1, 2 or 3, oscillator 1, oscillator 2 or the
  ! spring, by the families chosen, one block per instant; law 0 the
  ! single oscillator's chain: dirk(2) over the first three instants,
  ! bdf(2) over the next four, and adams(2) to the end.
  function march(law) result(families_of)
    integer, intent(in) :: law
    type(chain)  :: families_of
    type(family) :: later
    integer      :: k
    if (law == 0 .or. families == 0) then
       families_of = chain([(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], &
            &              from=[(k, k = 1, num_instants)])
       return
    end if
    later = bdf(2)
    if (families == 1 .and. law == 2) later = adams(2)
    if (families >= 2 .and. law /= 1) later = dirk(2)
    if (families == 3 .and. law == 1) later = adams(2)
    if (families == 4 .and. law /= 1) later = dirk(3)
    families_of = chain([(dirk(2), k = 1, 3), (later, k = 4, num_instants)], from=[(k, k = 1, num_instants)])
  end function march

  ! Solve a discrete Lagrangian by Newton with elimination and a dense
  ! solve, from the estimate given.
  subroutine solve(L_h, estimate, solution)
    type(discrete_lagrangian), intent(in)  :: L_h
    type(discrete_field)     , intent(in)  :: estimate
    type(discrete_field)     , intent(out) :: solution
    type(discrete_minimizer) :: M_bar
    L_bar = L_h
    M_bar = discrete_minimizer(L_bar, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
    call L_bar % minimize(estimate, solution, by=M_bar)
  end subroutine solve

  ! The largest difference over the instants of the field of a name
  ! between the two solutions of (d).
  real(dp) function difference(name)
    character(len=*), intent(in) :: name
    type(discrete_field) :: a, b
    integer :: k
    a = whole % fields([name])
    b = solution % fields([name])
    difference = maxval([(abs(a % value(k, 1) - b % value(k, 1)), k = 1, num_instants)])
  end function difference

  ! Read the k-th command-line value, retaining its default if absent.
  real(dp) function argument(k, default)
    integer , intent(in) :: k
    real(dp), intent(in) :: default
    character(len=32) :: item
    argument = default
    if (command_argument_count() >= k) then
       call get_command_argument(k, item)
       read(item, *) argument
    end if
  end function argument

end program coupled_van_der_pol
