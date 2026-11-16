!=====================================================================!
! The distribution of the degrees of freedom over the images, as the
! stationary point of a Lagrangian.
!
! Euler, 1744: "nothing at all takes place in the universe in which
! some rule of maximum or minimum does not appear". The rule here is
! that the degrees of freedom lie uniformly along the axis of the
! image ranks.
!
! The points of a discretization, every body of a join alike, lie in
! their order along an axis xi in [0, 1]. The data w(xi) are the
! degrees of freedom per unit length of that axis: a beam, a plate
! and a solid, or a fine mesh beside a coarse one, differ only in w.
! There are N = int_0^1 w(xi) dxi of them in all. The unknown rho(xi)
! is the coordinate along the axis of the image ranks [0, P]; image r
! owns the points with rho in [r - 1, r), a point on a boundary rho = r
! the image above it.
!
! The distribution is the minimum of
!
!      E[rho] = int_0^1 rho_xi(xi)^2 / (2 w(xi)) dxi,
!
! under rho(0) = 0 and rho(1) = P. Its stationarity in rho is the law
! of the whole axis, each law paired with its multiplier:
!
!      law      -q_xi = 0,  q = rho_xi / w      lambda(xi)
!      left     rho(0) = 0                      nu_0
!      right    rho(1) - P = 0                  nu_1
!
!      L = E + lambda law + nu_0 left + nu_1 right
!
! The law says that q, the ranks per degree of freedom, is the same
! everywhere. Its inverse 1 / q = dN/drho is therefore uniform along
! the axis of the ranks, and the faces fix its value at P / N. The
! least value of E is P^2 / (2 N). The solution is the cumulative
! share of the work, rho(xi) = P W(xi) / N with W(xi) = int_0^xi w.
!
! The problem is static. It is stated on two instants, as the
! cantilever is, and the law reads no derivative along time.
!=====================================================================!

program rank_distribution

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points, nodes
  use operation_field         , only : continuous_field, discrete_field, integral, heaviside
  use operation_field         , only : operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian    , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                               operator(+), operator(*)
  use operation_family        , only : dirk, chain
  use operation_finite_element, only : finite_element

  implicit none

  ! a beam on [0, 1/4), a plate on [1/4, 1/2) and a solid on [1/2, 1],
  ! with 6, 15 and 24 degrees of freedom per unit length
  real(dp), parameter :: breaks(2) = [0.25_dp, 0.5_dp], densities(3) = [6.0_dp, 15.0_dp, 24.0_dp]
  integer , parameter :: num_cells = 40

  integer :: P

  do P = 2, 4
     call distributed(P)
  end do

contains

  !===================================================================!
  ! States the Lagrangian of the distribution over P images, minimizes
  ! it, and prints the owners, each image's degrees of freedom, the
  ! multipliers of the faces and the least value of E
  !===================================================================!

  subroutine distributed(P)

    integer, intent(in) :: P

    type(continuous_manifold)   :: omega
    type(discrete_manifold)     :: omega_h
    type(continuous_field)      :: t, xi, w, rho, q, energy, rest
    type(continuous_residual)   :: law, left, right
    type(continuous_lagrangian) :: L
    type(discrete_lagrangian)   :: L_h
    type(discrete_field)        :: estimate, solution, chosen, functional
    real(dp), allocatable       :: v(:), position(:), at(:), rank(:), work(:), share(:), E(:)
    real(dp)                    :: N, spaced(num_cells + 1), nu(2), largest, resolution
    integer , allocatable       :: owner(:)
    integer                     :: j, k

    spaced  = [(real(j, dp) / num_cells, j = 0, num_cells)]
    omega   = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region(interval(0.0_dp, 1.0_dp)))
    omega_h = omega % discretize(time=points(2), space=nodes(points(spaced), 1))
    t       = omega % coordinate('t')
    xi      = omega % coordinate('x')

    ! the data: the degrees of freedom per unit length of the axis
    w = densities(1) + (densities(2) - densities(1)) * heaviside(xi - breaks(1)) &
         &           + (densities(3) - densities(2)) * heaviside(xi - breaks(2))

    ! the unknown, the rank coordinate, and the ranks per degree of
    ! freedom
    rho = omega % unknown('rho')
    q   = rho % derivative([xi]) / w

    ! the laws, each with its multiplier, and Euler's scalar
    law    = continuous_residual(omega, [0.0_dp - q % derivative([xi])])
    left   = continuous_residual(omega % boundary(xi, 0.0_dp), [rho - 0.0_dp])
    right  = continuous_residual(omega % boundary(xi, 1.0_dp), [rho - real(P, dp)])
    energy = integral(q * q * w / 2.0_dp, over=omega)
    L      = energy + law % multiplier('lambda') * law + left % multiplier('nu_0') * left &
         & + right % multiplier('nu_1') * right

    ! the discrete counterparts, and the stationary point
    L_h      = L % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=1))
    rest     = continuous_field(omega, [real(P, dp) * xi])
    estimate = rest % discretize(omega_h)
    call L_h % minimize(estimate, solution)

    ! the rank coordinate at the points of the last instant
    chosen = solution % fields(['rho'])
    allocate(v(chosen % num_points()))
    call chosen % values(v)
    allocate(at(0), rank(0))
    do j = 1, size(v)
       position = chosen % on % position(j)
       if (abs(position(1) - 1.0_dp) > 1.0e-12_dp) cycle
       at   = [at, position(2)]
       rank = [rank, v(j)]
    end do

    ! image r owns the points with rho in [r - 1, r); each point
    ! carries the degrees of freedom of its half cells. The solve
    ! resolves rho to the arithmetic's epsilon times its scale P times
    ! the condition of its rows, n^2 w_max / w_min; a point within that
    ! of an integer r lies on the boundary of two images, which belongs
    ! to the image above it, so that rounding decides no owner
    N = densities(1) * breaks(1) + densities(2) * (breaks(2) - breaks(1)) + densities(3) * (1.0_dp - breaks(2))
    resolution = epsilon(1.0_dp) * real(P, dp) * real(num_cells, dp)**2 * maxval(densities) / minval(densities)
    call sorted(at, rank)
    allocate(owner(size(at)), source=0)
    allocate(work(size(at)), share(P), source=0.0_dp)
    do j = 1, size(at)
       owner(j) = min(P, int(rank(j) + resolution) + 1)
       work(j)  = mass(at, j)
    end do
    share = 0.0_dp
    do j = 1, size(at)
       share(owner(j)) = share(owner(j)) + work(j)
    end do

    ! the multipliers at the last instant: of the law, zero, the law
    ! being the stationarity of E itself; of the faces, the reactions
    ! -dE/drho at each end, dE/dP = -nu_1 = P / N
    chosen = solution % fields(['lambda'])
    deallocate(v)
    allocate(v(chosen % num_points()))
    call chosen % values(v)
    largest = maxval(abs(v))
    chosen = solution % fields(['nu_0'])
    nu(1)  = chosen % value(chosen % num_points(), 1)
    chosen = solution % fields(['nu_1'])
    nu(2)  = chosen % value(chosen % num_points(), 1)
    functional = energy % at(solution)
    allocate(E(functional % num_points()))
    call functional % values(E)

    write(*,'(a,i0,a)') ' P = ', P, ' images'
    write(*,'(a,es23.15)') '   |rho - P W / N| at the points  ', &
         & maxval([(abs(rank(j) - real(P, dp) * cumulative(at(j)) / N), j = 1, size(at))])
    write(*,'(a,*(i2))')   '   owners ', owner
    write(*,'(a,*(f9.4))') '   degrees of freedom per image ', share
    write(*,'(a,f9.4,a,f9.4)') '   N / P ', N / real(P, dp), ', largest point ', maxval(work)
    write(*,'(a,es23.15)')  '   |lambda|                       ', largest
    write(*,'(a,2es23.15)') '   nu_0, nu_1                     ', nu
    write(*,'(a,es23.15)')  '   P / N                          ', real(P, dp) / N
    write(*,'(a,2es23.15)') '   E and P^2 / (2 N)              ', E(1), real(P, dp)**2 / (2.0_dp * N)

  end subroutine distributed

  !===================================================================!
  ! Orders the points by their position along the axis
  !===================================================================!

  pure subroutine sorted(at, rank)
    real(dp), intent(inout) :: at(:), rank(:)
    integer                 :: i, j
    real(dp)                :: a, r
    do i = 2, size(at)
       a = at(i)
       r = rank(i)
       j = i - 1
       do while (j >= 1)
          if (at(j) <= a) exit
          at(j + 1)   = at(j)
          rank(j + 1) = rank(j)
          j = j - 1
       end do
       at(j + 1)   = a
       rank(j + 1) = r
    end do
  end subroutine sorted

  !===================================================================!
  ! Returns W(x), the degrees of freedom on [0, x]
  !===================================================================!

  pure real(dp) function cumulative(x)
    real(dp), intent(in) :: x
    cumulative = densities(1) * min(x, breaks(1)) &
         &     + densities(2) * max(0.0_dp, min(x, breaks(2)) - breaks(1)) &
         &     + densities(3) * max(0.0_dp, x - breaks(2))
  end function cumulative

  !===================================================================!
  ! Returns the degrees of freedom the j-th point carries: those of the
  ! half cells beside it
  !===================================================================!

  pure real(dp) function mass(at, j)
    real(dp), intent(in) :: at(:)
    integer , intent(in) :: j
    real(dp)             :: a, b
    a = at(j)
    b = at(j)
    if (j > 1)        a = 0.5_dp * (at(j - 1) + at(j))
    if (j < size(at)) b = 0.5_dp * (at(j) + at(j + 1))
    mass = cumulative(b) - cumulative(a)
  end function mass

end program rank_distribution
