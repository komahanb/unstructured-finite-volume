!=====================================================================!
! The partition as a field on the manifold of the points.
!
! The points of a discretization, a beam, a plate and a solid of 10,
! 12 and 20 points with 6, 15 and 24 degrees of freedom, lie along the
! axis xi in [0, 42], one unit a point, with w(xi) degrees of freedom
! per unit, N = 720 in all. The partition is the field rho(xi), the map
! from the points' manifold to the machine's: the axis of the ranks
! [0, C_P], cut at the cumulative capacities C_r = c_1 + ... + c_r, so
! that image r owns the points whose rho lies in [C_(r-1), C_r). The
! speeds are the metric of the machine's space; the cuts of
! rank_distribution are the level sets rho = C_r, counted in degrees
! of freedom, s_r = W(xi) where rho(xi) = C_r.
!
! The hierarchy: rho is the unknown of the partition Lagrangian and
! the design of the computation the physics runs on; its multipliers
! nu are read by the computation as the capacity per degree of
! freedom.
!
!      E[rho] = int_0^42 rho_xi^2 / (2 w) dxi
!      law      -(rho_xi / w)_xi = 0                       lambda(xi)
!      faces    rho(0) = 0, rho(42) = C_P                  nu_0, nu_1
!
! Its stationary point is rho = C_P W(xi) / N, so that each image's
! degrees of freedom are N c_r / C_P, the load of rank_distribution's
! speeds; nu_0 = -nu_1 = C_P / N; E = C_P^2 / (2 N). An absent image
! is an image of speed zero, whose interval has no length. A preference
! is the law rho(xi_k) = C_k on the face within the points' manifold at
! xi_k, its multiplier kappa = -dE/dC_k. The rank-axis
! density n(sigma) of rank_distribution is the derivative of the
! inverse of this map: the one Lagrangian pulled back.
!
! The partition is a function from the domain of the Lagrangian, every
! unknown it declares, to the image axis {1, ..., P}: an unknown z is
! assigned the image r whose interval [C_(r-1), C_r) holds rho on the
! support of z, the set where its law acts. The states and the
! multiplier of the law on the whole lie at the nodes; nu_0 and nu_1 at
! the faces xi = 0 and xi = 42; kappa on the level set at xi_k, which
! the half-open interval gives to the image above.
!=====================================================================!

program partition_field

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points, nodes
  use operation_field         , only : continuous_field, discrete_field, integral, heaviside
  use operation_field         , only : operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian    , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                               operator(+), operator(*)
  use operation_family        , only : dirk, chain
  use operation_finite_element, only : finite_element

  implicit none

  ! the bodies: their points and their degrees of freedom per point
  integer , parameter :: counts(3) = [10, 12, 20], dofs(3) = [6, 15, 24]
  real(dp), parameter :: ends(2)   = [10.0_dp, 22.0_dp], length = 42.0_dp

  integer :: P, k

  ! the uniform distribution on two, three and four images, against
  ! rank_distribution's cuts
  do P = 2, 4
     call partitioned([(1.0_dp, k = 1, P)], [(real(k, dp) * 720.0_dp / real(P, dp), k = 1, P - 1)])
  end do

  ! speeds 1, 2, 1, 1, the metric of the machine's space
  call partitioned([1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp], [144.0_dp, 432.0_dp, 576.0_dp])

  ! an absent image, of speed zero: its interval of the machine's space
  ! has no length, and it owns nothing
  call partitioned([1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp], [240.0_dp, 240.0_dp, 480.0_dp])

  ! the first cut pinned at the plate's end: rho(22) = C_1, a law on the
  ! face within the points' manifold
  call partitioned([(1.0_dp, k = 1, 4)], [240.0_dp, 400.0_dp, 560.0_dp], pinned=1)

contains

  !===================================================================!
  ! States the partition Lagrangian on the points' manifold for images
  ! of speeds c, minimizes it, and prints the level sets rho = C_r as
  ! cuts in degrees of freedom against rank_distribution's, the
  ! degrees of freedom each image owns, the multipliers and the energy
  !===================================================================!

  subroutine partitioned(c, expected, pinned)

    real(dp), intent(in)           :: c(:), expected(:)
    integer , intent(in), optional :: pinned   ! the level set pinned at the plate's end

    type(continuous_manifold)   :: omega
    type(discrete_manifold)     :: omega_h
    type(continuous_field)      :: xi, w, rho, q, energy, rest
    type(continuous_residual)   :: law, left, right, pin
    type(continuous_lagrangian) :: L
    type(discrete_lagrangian)   :: L_h
    type(discrete_field)        :: estimate, solution, chosen, functional
    real(dp), allocatable       :: v(:), position(:), E(:)
    real(dp)                    :: capacity(0:size(c)), at(0:42), rank(0:42), cuts(size(c) - 1), owned(size(c))
    real(dp)                    :: nu(2), N, middle, kappa, below, support, resolution
    integer                     :: P, j, r, b, owner, u
    integer , allocatable       :: unknowns(:,:)

    ! the machine's space: the cumulative capacities
    P = size(c)
    capacity(0) = 0.0_dp
    do r = 1, P
       capacity(r) = capacity(r - 1) + c(r)
    end do
    N = real(sum(counts * dofs), dp)

    ! the points' manifold, one node a point's end
    omega   = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region(interval(0.0_dp, length)))
    omega_h = omega % discretize(time=points(2), space=nodes(points([(real(j, dp), j = 0, 42)]), 1))
    xi      = omega % coordinate('x')

    ! the degrees of freedom per unit along the points
    w = real(dofs(1), dp) + real(dofs(2) - dofs(1), dp) * heaviside(xi - ends(1)) &
         &                + real(dofs(3) - dofs(2), dp) * heaviside(xi - ends(2))

    ! the partition field, its law and its faces
    rho   = omega % unknown('rho')
    q     = rho % derivative([xi]) / w
    law   = continuous_residual(omega, [0.0_dp - q % derivative([xi])])
    left  = continuous_residual(omega % boundary(xi, 0.0_dp), [rho - 0.0_dp])
    right = continuous_residual(omega % boundary(xi, length), [rho - capacity(P)])

    ! Euler's scalar and the Lagrangian
    energy = integral(q * q * w / 2.0_dp, over=omega)
    L      = energy + law % multiplier('lambda') * law + left % multiplier('nu_0') * left &
         & + right % multiplier('nu_1') * right

    ! a preference: the level set C_k pinned at the plate's end, its
    ! multiplier kappa = -dE/dC_k, the jump of rho_xi / w there
    if (present(pinned)) then
       pin = continuous_residual(omega % boundary(xi, ends(2)), [rho - capacity(pinned)])
       L   = L + pin % multiplier('kappa') * pin
    end if

    ! its discrete counterpart, from a linear estimate
    L_h      = L % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=1))
    rest     = continuous_field(omega, [capacity(P) * xi / length])
    estimate = rest % discretize(omega_h)
    call L_h % minimize(estimate, solution)

    ! the field at the last instant, by the position of its nodes
    chosen = solution % fields(['rho'])
    allocate(v(chosen % num_points()))
    call chosen % values(v)
    do j = 1, size(v)
       position = chosen % on % position(j)
       if (abs(position(1) - 1.0_dp) > 1.0e-12_dp) cycle
       k       = nint(position(2))
       at(k)   = position(2)
       rank(k) = v(j)
    end do

    ! the level sets rho = C_r, as cuts in degrees of freedom
    do r = 1, P - 1
       j       = count(rank(1:42) < capacity(r))
       middle  = at(j) + (capacity(r) - rank(j)) / (rank(j + 1) - rank(j))
       cuts(r) = cumulative(middle)
    end do

    ! the owner of each point, the field at its middle
    owned = 0.0_dp
    j = 0
    do b = 1, 3
       do k = 1, counts(b)
          j      = j + 1
          middle = (rank(j - 1) + rank(j)) / 2.0_dp
          owner  = 1 + count(capacity(1:P - 1) <= middle)
          owned(owner) = owned(owner) + real(dofs(b), dp)
       end do
    end do

    ! every unknown of the Lagrangian, by the image of rho on its
    ! support: at every node, or at the one node of its face. The solve
    ! resolves rho to the arithmetic's epsilon times its scale C_P times
    ! the condition of its rows, n^2 w_max / w_min; within that of a
    ! level set an unknown lies on it, and belongs to the image above
    resolution = epsilon(1.0_dp) * capacity(P) * 42.0_dp**2 * real(maxval(dofs), dp) / real(minval(dofs), dp)
    allocate(unknowns(size(solution % name), P), source=0)
    do u = 1, size(solution % name)
       support = support_of(solution % name(u))
       do k = 0, 42
          if (support >= 0.0_dp .and. k /= nint(support)) cycle
          owner = image_of(rank(k), capacity(1:P - 1), resolution)
          unknowns(u, owner) = unknowns(u, owner) + 1
       end do
    end do

    ! the multipliers of the faces, and the energy
    chosen = solution % fields(['nu_0'])
    nu(1)  = chosen % value(chosen % num_points(), 1)
    chosen = solution % fields(['nu_1'])
    nu(2)  = chosen % value(chosen % num_points(), 1)
    functional = energy % at(solution)
    allocate(E(functional % num_points()))
    call functional % values(E)

    write(*,'(a,i0,a,*(f6.2))') ' P = ', P, ', speeds ', c
    write(*,'(a,es10.3)')    '   |rho - C_P W / N|          ', &
         & maxval([(abs(rank(j) - capacity(P) * cumulative(at(j)) / N), j = 0, 42)])
    write(*,'(a,*(f10.4))')  '   level sets as cuts         ', cuts
    write(*,'(a,es10.3)')    '   |cuts - rank_distribution| ', maxval(abs(cuts - expected))
    write(*,'(a,*(f10.4))')  '   degrees of freedom owned   ', owned
    write(*,'(a,2es12.4,a,es12.4)') '   nu_0, nu_1 ', nu, ', C_P / N ', capacity(P) / N
    do u = 1, size(solution % name)
       write(*,'(a,a6,a,*(i4))') '   unknowns by image   ', trim(solution % name(u)), '  ', unknowns(u, :)
    end do
    if (present(pinned)) then
       chosen = solution % fields(['kappa'])
       kappa  = chosen % value(chosen % num_points(), 1)
       below  = cumulative(ends(2))
       write(*,'(a,es12.4,a,es12.4)') '   kappa ', kappa, ', its closed form -dE/dC_k ', &
            & -(capacity(pinned) / below - (capacity(P) - capacity(pinned)) / (N - below))
       write(*,'(a,2es12.4)')   '   E and its closed form      ', E(1), &
            & capacity(pinned)**2 / (2.0_dp * below) + (capacity(P) - capacity(pinned))**2 / (2.0_dp * (N - below))
    else
       write(*,'(a,2es12.4)')   '   E and C_P^2 / (2 N)        ', E(1), capacity(P)**2 / (2.0_dp * N)
    end if

  end subroutine partitioned

  !===================================================================!
  ! Returns the support of an unknown of the Lagrangian: the position
  ! of its face, or -1 for an unknown at every node
  !===================================================================!

  real(dp) function support_of(name)
    character(len=*), intent(in) :: name
    select case (trim(name))
    case ('nu_0')
       support_of = 0.0_dp
    case ('nu_1')
       support_of = length
    case ('kappa')
       support_of = ends(2)
    case default
       support_of = -1.0_dp
    end select
  end function support_of

  !===================================================================!
  ! Returns the image of a value y of rho: r where y lies in
  ! [C_(r-1), C_r), the levels C_1 .. C_(P-1); a level set, within the
  ! resolution of the solve, the image above; an image of no length
  ! never
  !===================================================================!

  pure integer function image_of(y, levels, resolution)
    real(dp), intent(in) :: y, levels(:), resolution
    image_of = 1 + count(levels <= y + resolution)
  end function image_of

  !===================================================================!
  ! Returns W(xi), the degrees of freedom on [0, xi]
  !===================================================================!

  pure real(dp) function cumulative(x)
    real(dp), intent(in) :: x
    cumulative = dofs(1) * min(x, ends(1)) + dofs(2) * max(0.0_dp, min(x, ends(2)) - ends(1)) &
         &     + dofs(3) * max(0.0_dp, x - ends(2))
  end function cumulative

end program partition_field
