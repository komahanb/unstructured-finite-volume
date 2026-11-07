!=====================================================================!
! THE VAN DER POL OSCILLATOR WITH SCATTERED DAMPING: THE STATISTICS
! OF ITS ENERGY, THEIR SENSITIVITY AND A ROBUST DESIGN
!
! The damping of a manufactured oscillator scatters about its design
! value. Write nu for the design value and y for the scatter. The
! motion u then obeys
!
!      u_tt - (nu + y) (1 - u^2) u_t + u = 0,
!      u = u_0,  u_t = u_t_0  at t = 0,
!
! with u_0 = 2, u_t_0 = 0 and T = 2, the data of van_der_pol.f90. The
! energy over [0, T],
!
!      J(nu, y) = integral over [0, T] of (u^2 + u_t^2) / 2,
!
! depends on both nu and y. The value of y is not known. Its
! distribution is known: normal, of mean zero and standard deviation
! sigma. A design is therefore judged by the statistics of J over y.
! This program asks for the mean and the standard deviation of J at a
! given nu, how they change with nu, and the nu that keeps J small
! for every likely scatter. At y = 0 each question is a question of
! van_der_pol.f90, and its printed values check the answers here.
!
! COORDINATES. Each of t, nu and y is a coordinate. A coordinate has a
! name, an extent and a distribution. The distribution is uniform
! unless another is given.
!
!      t     [0, T]          uniform
!      nu    [0, 2]          uniform
!      y     the real line   normal(0, sigma)
!
! The extent of nu is the interval of designs considered. Its mean is
! the given design, nu_0 = 1. The manifold is the product of the three
! coordinates. The unknown u(t, nu, y) is a field on it. No coordinate
! is declared as time, as design or as random. The basis set of each
! coordinate determines how the coordinate is treated.
!
! MEASURES. A distribution gives its coordinate a measure. The uniform
! distribution on an interval measures length. The normal distribution
! measures probability, with density
!
!      rho(y) = exp(-y^2 / (2 sigma^2)) / (sigma sqrt(2 pi)).
!
! An integral over a coordinate integrates by its measure. An
! expectation divides that integral by the measure of the whole
! extent. The measure of the whole real line under rho is one. J
! integrates over t by length, as in van_der_pol.f90. The statistics
! of J over y are
!
!      E[J](nu) = integral over the real line of J(nu, y) rho(y) dy,
!      V[J](nu) = E[(J - E[J])^2],   S[J] = sqrt(V[J]).
!
! The motion has statistics of the same form, E[u](t, nu) and
! S[u](t, nu). The initial data do not scatter, so S[u] is zero at
! t = 0 for every nu. The square root of a field that is zero, with
! every derivative along nu, is zero with every such derivative.
!
! LAWS. Every law is stated on omega or on a face of omega. The motion
! equation gives r_omega on omega. The initial data give r_ic on the
! face t = 0. The pin r_s = nu - nu_0 fixes the design, and it is
! stated on omega too. Each law is paired with a multiplier. The
! multiplier names the coordinates it depends on: lambda_omega(t, nu, y),
! lambda_ic(nu, y) and lambda_s(nu). The pin reads nu alone, and its
! multiplier depends on nu alone, so one design serves every t and
! every y. Along a coordinate of omega that its multiplier omits, a law
! holds in the mean: its pairing takes the expectation of the law along
! that coordinate, by the coordinate's measure. A law paired with a
! multiplier on fewer coordinates is therefore the law
! expectation(r, over=[...]) paired with the same multiplier. The pin
! does not vary along t or y, so its mean over them is the pin itself.
! A multiplier on a coordinate its law does not vary along is fixed
! only up to that coordinate. The one constant along it, the least by
! the measure, is taken. No law stated on omega is refused.
!
! BASIS SETS. The discrete manifold is the product of one basis set of
! each coordinate. A basis set has basis functions, nodes and weights.
! Any of the three may be given, and the rest are derived:
!
!      given             derived
!      basis             the Gauss rule of the measure: the fewest
!                        nodes and their weights that integrate every
!                        inner product exactly
!      nodes             the Lagrange polynomials through the nodes,
!                        and the integrals of those polynomials by the
!                        measure as the weights
!      basis and nodes   the weights, as above
!
! Weights may also be given with the nodes. points(c, n) gives n nodes
! of the extent of c, the first and the last at its ends, with the
! nodes distributed uniformly by default, as a coordinate is. A count
! of nodes given to basis_set places them at the Gauss nodes of the
! measure: of all sets of n nodes, only these make the derived rule
! exact to degree 2n - 1. The basis given is one of
! two: the polynomials orthonormal under the measure, the default, or
! the Taylor monomials. A Taylor basis has one node, the mean of the
! distribution. Its functionals are the derivatives at that node, in
! place of weights. This program states three basis sets:
!
!      points(t, n)                   n nodes of [0, T], distributed
!                                     uniformly
!      basis_set(nu, degree=order,    the Taylor monomials
!                basis=TAYLOR)        (nu - nu_0)^m / m!, m = 0, ..., order
!      basis_set(y, degree=p)         the polynomials psi_0, ..., psi_p
!                                     orthonormal under rho: the Hermite
!                                     polynomials of y / sigma, normalized
!
! The manifold is expanded in the elements of each basis set. A field
! on the discrete manifold stores one coefficient per element, at each
! instant:
!
!      u(t, nu, y) = sum_j c_j(t, nu) psi_j(y).
!
! With several coordinates, a basis set holds the products of their
! polynomials, of tensor or of total degree.
!
! A law on the discrete manifold takes the shape of the basis sets.
! Its rows are its coefficients in each basis set. On the Taylor
! basis, the rows are the law and its derivatives along nu at nu_0. On
! a basis with weights, the rows are the inner products of the law
! with each basis function. On the orthonormal polynomials of y,
!
!      R_k = sum_q w_q r_omega(sum_j c_j psi_j(y_q); nu + y_q) psi_k(y_q),
!
! with Gauss-Hermite nodes y_q and weights w_q. The law is of degree 3
! in u and of degree 1 in y, so R_k has degree 4p + 1 in y, and the
! derived rule has 2p + 1 nodes. The expectation over y uses the same
! inner product: E[J] = <J, psi_0>. Expanding y in this basis set is
! the stochastic finite element method. finite_element and
! isogeometric expand a region of space in the same way, with shape
! functions and splines as their basis sets. The splines of
! isogeometric expand the geometry as well as the fields: a spectral
! expansion of the region of space, as basis_set(y, degree=p) is a
! spectral expansion of the real line.
!
! On the nodes of t, the chain of van_der_pol.f90 supplies the basis
! and the weights of each step: dirk(2) over the first three instants,
! bdf(2) over the next four and adams(2) to the end. Along each
! coordinate of its multiplier, a pairing is formed on the same rows.
! With weights, a pairing integrates by the measure of the coordinate.
! On the Taylor basis, a pairing is read at nu_0 with its derivatives.
! The Lagrangian, like E[J], is therefore a function of nu. A
! multiplier is a sensitivity per unit time along t and per unit
! probability along y.
!
! One discrete minimizer M_h solves every problem below. M_h applies
! Newton's method to each block of instants with tolerance 1e-13, by
! elimination and a dense solve, as in van_der_pol.f90. A block holds
! every coefficient of its instants. Every discrete manifold below
! keeps the instants and the chain, so every one has the same blocks.
! The initial estimate is u = u_0 at every instant and every y.
!
! (a) STATISTICS. Begin with the motion at the given design. The
! pairings alone form the Lagrangian:
!
!      L = lambda_omega . r_omega + lambda_ic . r_ic + lambda_s . r_s.
!
! The program solves L on the orthonormal polynomials of degree p. It
! prints E[u] and S[u] across tenths of [0, T], then E[J] and S[J]. At
! degree 0, E[u] is the motion of van_der_pol.f90 and S[u] is zero:
! E[u](T) = 0.28956442931103255 at eleven instants.
!
! (b) BASIS SETS OF y. L of (a) is kept, and only the basis set of y
! changes. For each degree k from 0 to p, the program prints E[J] on
! three basis sets of y:
!
!      basis_set(y, degree=k)               the basis given
!      basis_set(y, nodes=k + 1)            k + 1 Gauss nodes given
!      basis_set(y, degree=k, nodes=k + 1)  both given
!
! The last two span the same polynomials and use the same rule, so
! their E[J] must agree to rounding. With the nodes given, row q is
! w_q times the law at y_q alone. The rows of the nodes decouple, and
! the basis set gives stochastic collocation. The first basis set
! differs from the other two, because its rows are integrated exactly
! and theirs are not. The difference falls as k grows. At k = 0 all
! three have one node, y = 0, and the law reads nu_0 alone. Each E[J]
! is then the J of van_der_pol.f90, 3.1359469045650852 at eleven
! instants.
!
! The program then expands y in the Taylor monomials of degree 2 at
! its mean, zero. The expectation uses the moments of rho, E[y] = 0
! and E[y^2] = sigma^2:
!
!      E[J] = J + (sigma^2 / 2) d^2 J / dy^2   at y = 0.
!
! The law reads nu + y, so a derivative along y at y = 0 equals the
! derivative along nu at nu_0. At eleven instants and expansion order
! 2, van_der_pol.f90 prints J = 3.1359469045650852 and
! d^2 J / dnu^2 = 1.4635108714240204. At sigma = 0.1 this E[J] must
! therefore be 3.143264458922205 to rounding.
!
! (c) SENSITIVITY OF E[J]. Add E[J] to L of (a):
!
!      L = E[J] + lambda_omega . r_omega + lambda_ic . r_ic + lambda_s . r_s.
!
! Stationarity in u gives the adjoint lambda_omega(t, nu, y). At each
! y it is the adjoint of J for the damping nu + y, per unit
! probability. Stationarity in the pinned design gives
! lambda_s = -dE[J]/dnu. The Taylor basis of nu gives the same
! derivative through the state, and the two must agree to rounding.
! The initial data enter through r_ic alone, so
! E[lambda_ic] = -(dE[J]/du_0, dE[J]/du_t_0). At degree 0 these values
! are those of van_der_pol.f90 at the same instants. At eleven,
! lambda_s = 0.70925860482343994 and
! lambda_ic = (-1.3713603200629496, -0.10396244132847343). A pairing
! by the wrong measure along y would scale them. A pairing that
! integrated the pin over t, in place of taking its mean, would divide
! lambda_s by T. Before the solve, the
! program prints L as formulas and as a tree, and then the tree of M_h.
!
! (d) SENSITIVITY OF A ROBUST ENERGY. Add K S[J] to the objective of
! (c). J_K = E[J] + K S[J] is the energy K standard deviations above
! its mean. The pin's multiplier is now lambda_s = -dJ_K/dnu, with
!
!      dS[J]/dnu = E[(J - E[J]) dJ/dnu] / S[J].
!
! The Taylor basis of nu must again agree with lambda_s to rounding.
! The reverse sweep differentiates S[J] in the state. At degree 0,
! S[J] is zero for every nu, and the square root has no derivative at
! zero there. The program therefore poses (d) and (e) only at degree
! 1 and above.
!
! (e) ROBUST DESIGN. Remove lambda_s . r_s from L of (d). Stationarity
! in nu then determines the design where dJ_K/dnu = 0. As in (d) of
! van_der_pol.f90, each Newton iterate takes one forward and one
! reverse sweep. The reverse sweep gives dJ_K/dnu, and its derivative
! along nu on the Taylor basis of degree one gives d^2 J_K / dnu^2.
! The program prints the design found, with E[J], S[J] and J_K there.
! With K = 0 the design minimizes E[J]. As sigma falls, that design
! tends to the design of (d) of van_der_pol.f90.
!
! The command line sets the instant count, sigma, the degree p, the
! expansion order along nu and K, with defaults 11, 0.1, 3, 1 and 2.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program stochastic_van_der_pol

  use util_precision        , only : dp
  use util_verbosity        , only : set_verbosity
  use operation_manifold    , only : continuous_manifold, discrete_manifold, coordinate, interval, points, &
       &                             basis_set, TAYLOR
  use operation_distribution, only : normal
  use operation_field       , only : continuous_field, discrete_field, integral, expectation, sqrt, &
       &                             operator(+), operator(-), operator(*), operator(/), operator(**)
  use operation_lagrangian  , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                             operator(+), operator(*)
  use operation_family      , only : chain, dirk, bdf, adams
  use view_residual         , only : formula, tree
  use operation_newton      , only : newton
  use operation_elimination , only : elimination
  use operation_dense_direct, only : dense_direct
  use operation_minimization, only : discrete_minimizer

  implicit none

  real(dp), parameter :: T_final = 2.0_dp, nu_0 = 1.0_dp, u_0 = 2.0_dp, u_t_0 = 0.0_dp
  real(dp) :: sigma, K, E_basis, E_nodes, E_both
  integer  :: num_instants, degree, order, k

  type(continuous_field)      :: t, nu, y, u, J, E_J, S_J, J_K, E_u, S_u, E_lambda_ic, &
       &                         lambda_omega, lambda_ic, lambda_s, rest
  type(continuous_manifold)   :: omega
  type(discrete_manifold)     :: omega_h
  type(continuous_residual)   :: r_omega, r_ic, r_s
  type(continuous_lagrangian) :: L
  type(chain)                 :: march
  type(discrete_lagrangian)   :: L_h
  type(discrete_minimizer)    :: M_h
  type(discrete_field)        :: estimate, solution, E_u_h, S_u_h, E_J_h, S_J_h, J_K_h, &
       &                         E_lambda_ic_h, lambda_s_h, nu_h

  num_instants = nint(argument(1, 11.0_dp))
  sigma        = argument(2, 0.1_dp)
  degree       = nint(argument(3, 3.0_dp))
  order        = nint(argument(4, 1.0_dp))
  K            = argument(5, 2.0_dp)

  ! State each coordinate by its name and extent. The distribution is
  ! uniform unless given, so y alone states one.
  t  = coordinate('t' , interval(0.0_dp, T_final))
  nu = coordinate('nu', interval(0.0_dp, 2.0_dp))
  y  = coordinate('y' , normal(0.0_dp, sigma))

  ! The manifold is the product of the coordinates. The unknown u is a
  ! field on all three.
  omega = continuous_manifold([t, nu, y])
  u     = omega % unknown('u', [t, nu, y])

  ! State every law on omega. The motion equation reads the damping
  ! nu + y. The initial data hold on the face t = 0. The pin fixes the
  ! design.
  r_omega = continuous_residual(omega, [u % derivative([t, t]) - (nu + y)*(1.0_dp - u*u)*u % derivative([t]) + u])
  r_ic    = continuous_residual(omega % boundary(t, 0.0_dp), [u - u_0, u % derivative([t]) - u_t_0])
  r_s     = continuous_residual(omega, [nu - nu_0])

  ! Integrate the energy over t by length. Take its statistics over y
  ! by the distribution of y.
  J   = integral((u*u + u % derivative([t])**2)/2.0_dp, over=[t])
  E_J = expectation(J, over=[y])
  S_J = sqrt(expectation((J - E_J)**2, over=[y]))
  J_K = E_J + K*S_J

  ! Take the statistics of the motion itself over y.
  E_u = expectation(u, over=[y])
  S_u = sqrt(expectation((u - E_u)**2, over=[y]))

  ! Pair each law with a multiplier on the coordinates it depends on.
  ! One design serves every t and every y, so lambda_s depends on nu
  ! alone.
  lambda_omega = r_omega % multiplier('lambda_omega', [t, nu, y])
  lambda_ic    = r_ic % multiplier('lambda_ic', [nu, y])
  lambda_s     = r_s % multiplier('lambda_s', [nu])
  E_lambda_ic  = expectation(lambda_ic, over=[y])

  ! Give t its nodes, nu its Taylor basis and y its orthonormal basis.
  ! Place the chain of van_der_pol.f90 on the nodes of t.
  omega_h = omega % discretize([points(t, num_instants), basis_set(nu, degree=order, basis=TAYLOR), &
       &                        basis_set(y, degree=degree)])
  march   = chain(t, [(dirk(2), k = 1, 3), (bdf(2), k = 4, 7), (adams(2), k = 8, num_instants)], &
       &          from=[(k, k = 1, num_instants)])

  ! Start every problem from u = u_0 at every instant and every y.
  rest     = continuous_field(omega, [u_0])
  estimate = rest % discretize(omega_h)

  ! Let image 1 report convergence so we can follow each solve.
  if (this_image() == 1) call set_verbosity(1)

  !===================================================================!
  ! (a) STATISTICS. Determine the motion at the given design, and its
  ! statistics over y on the orthonormal polynomials of degree p.
  !===================================================================!

  L   = lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s
  L_h = L % discretize(omega_h, march)

  ! Use Newton with elimination and a dense solve for every block.
  ! Retain this M_h for the problems that follow.
  M_h = discrete_minimizer(L_h, newton(elimination(dense_direct()), tolerance=1.0e-13_dp))
  call L_h % minimize(estimate, solution, by=M_h)

  E_u_h = E_u % at(solution)
  S_u_h = S_u % at(solution)
  E_J_h = E_J % at(solution)
  S_J_h = S_J % at(solution)
  print '(a)', '(a) statistics: L = lambda_omega . r_omega + lambda_ic . r_ic + lambda_s . r_s'
  do k = 1, num_instants
     if (mod(k - 1, max(1, (num_instants - 1) / 10)) == 0) then
        print '(a, f8.4, a, es16.8, a, es16.8)', 't = ', omega_h % instant(k), '   E[u] = ', E_u_h % value(k, 1), &
             & '   S[u] = ', S_u_h % value(k, 1)
     end if
  end do
  print '(a, es24.16)', 'E[J]                         = ', E_J_h % value(1, 1)
  print '(a, es24.16)', 'S[J]                         = ', S_J_h % value(1, 1)

  !===================================================================!
  ! (b) BASIS SETS OF y. Keep L of (a). Give y its basis, its nodes or
  ! both at each degree, then its Taylor basis at the mean.
  !===================================================================!

  print '(a)', '(b) basis sets of y: k, E[J] with the basis given, with the nodes given, their difference, &
       &nodes given less both given'
  do k = 0, degree
     E_basis = expected_energy(L, basis_set(y, degree=k))
     E_nodes = expected_energy(L, basis_set(y, nodes=k + 1))
     E_both  = expected_energy(L, basis_set(y, degree=k, nodes=k + 1))
     print '(i3, 2es24.16, 2es12.2)', k, E_basis, E_nodes, E_basis - E_nodes, E_nodes - E_both
  end do
  print '(a, es24.16)', 'E[J] on the Taylor basis of y = ', expected_energy(L, basis_set(y, degree=2, basis=TAYLOR))

  !===================================================================!
  ! (c) SENSITIVITY OF E[J]. Add E[J] to ask how the mean energy
  ! responds to the design and to the initial data.
  !===================================================================!

  L   = E_J + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s
  L_h = L % discretize(omega_h, march)

  ! Show the objective and its paired laws before solving them, first
  ! as formulas and then as a tree. Show how M_h solves each block.
  print '(a)', 'the Lagrangian of (c):'
  print '(a)', formula(L)
  print '(a)', tree(L)
  print '(a)', 'the minimizer of (c):'
  print '(a)', tree(M_h)

  call L_h % minimize(estimate, solution, by=M_h)

  E_J_h         = E_J % at(solution)
  E_lambda_ic_h = E_lambda_ic % at(solution)
  lambda_s_h    = solution % fields(['lambda_s'])
  print '(a)', '(c) sensitivity of E[J]: L = E[J] + lambda_omega . r_omega + lambda_ic . r_ic + lambda_s . r_s'
  print '(a, es24.16)', 'E[J]                         = ', E_J_h % value(1, 1)
  print '(a, es24.16)', 'E[lambda_ic] = -dE[J]/du_0   = ', E_lambda_ic_h % value(1, 1)
  print '(a, es24.16)', 'E[lambda_ic] = -dE[J]/du_t_0 = ', E_lambda_ic_h % value(1, 2)
  print '(a, es24.16)', 'lambda_s = -dE[J]/dnu        = ', lambda_s_h % value(1, 1)
  if (order >= 1) then
     print '(a, es24.16)', 'dE[J]/dnu by the state       = ', E_J_h % value(1, 2)
     print '(a, es12.2)', 'their sum                    = ', E_J_h % value(1, 2) + lambda_s_h % value(1, 1)
  end if

  ! The reverse sweep differentiates S[J] in the state. At degree 0,
  ! S[J] is zero and the square root has no derivative there, so (d)
  ! and (e) need degree 1 or more.
  if (degree >= 1) then

     !================================================================!
     ! (d) SENSITIVITY OF A ROBUST ENERGY. Add K S[J] to the objective
     ! to ask how J_K = E[J] + K S[J] responds to the design.
     !================================================================!

     L   = J_K + lambda_omega*r_omega + lambda_ic*r_ic + lambda_s*r_s
     L_h = L % discretize(omega_h, march)
     call L_h % minimize(estimate, solution, by=M_h)

     J_K_h      = J_K % at(solution)
     lambda_s_h = solution % fields(['lambda_s'])
     print '(a)', '(d) sensitivity of J_K = E[J] + K S[J]: &
          &L = J_K + lambda_omega . r_omega + lambda_ic . r_ic + lambda_s . r_s'
     print '(a, es24.16)', 'J_K                          = ', J_K_h % value(1, 1)
     print '(a, es24.16)', 'lambda_s = -dJ_K/dnu         = ', lambda_s_h % value(1, 1)
     if (order >= 1) then
        print '(a, es24.16)', 'dJ_K/dnu by the state        = ', J_K_h % value(1, 2)
        print '(a, es12.2)', 'their sum                    = ', J_K_h % value(1, 2) + lambda_s_h % value(1, 1)
     end if

     !================================================================!
     ! (e) ROBUST DESIGN. Remove r_s so that dJ_K/dnu = 0 determines
     ! nu, with the data and the instants still fixed.
     !================================================================!

     L   = J_K + lambda_omega*r_omega + lambda_ic*r_ic
     L_h = L % discretize(omega_h, march)
     call L_h % minimize(estimate, solution, by=M_h)

     nu_h  = solution % fields(['nu'])
     E_J_h = E_J % at(solution)
     S_J_h = S_J % at(solution)
     J_K_h = J_K % at(solution)
     print '(a)', '(e) robust design: L = J_K + lambda_omega . r_omega + lambda_ic . r_ic'
     print '(a, es24.16)', 'nu found                     = ', nu_h % value(1, 1)
     print '(a, es24.16)', 'E[J]                         = ', E_J_h % value(1, 1)
     print '(a, es24.16)', 'S[J]                         = ', S_J_h % value(1, 1)
     print '(a, es24.16)', 'J_K                          = ', J_K_h % value(1, 1)
     if (order >= 1) print '(a, es24.16)', 'dJ_K/dnu                     = ', J_K_h % value(1, 2)

  end if

contains

  ! Solve L with the given basis set of y, and return E[J]. The nodes
  ! of t, the Taylor basis of nu and the chain are those of omega_h.
  real(dp) function expected_energy(L, y_h)
    type(continuous_lagrangian), intent(in) :: L
    type(discrete_manifold)    , intent(in) :: y_h
    type(discrete_manifold)   :: omega_y
    type(discrete_lagrangian) :: L_h
    type(discrete_field)      :: estimate_y, solution, E_J_h
    omega_y    = omega % discretize([points(t, num_instants), basis_set(nu, degree=order, basis=TAYLOR), y_h])
    estimate_y = rest % discretize(omega_y)
    L_h        = L % discretize(omega_y, march)
    call L_h % minimize(estimate_y, solution, by=M_h)
    E_J_h = E_J % at(solution)
    expected_energy = E_J_h % value(1, 1)
  end function expected_energy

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

end program stochastic_van_der_pol
