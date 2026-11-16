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
! The partition Lagrangian pairs a program with a machine. The program
! supplies the measure w, the degrees of freedom per unit of the
! points' manifold (distribution_program); the machine supplies the
! metric, the capacity c_r of each image, zero where it is absent
! (distribution_machine). The map rho matches the program's cumulative
! demand W(xi) to the machine's cumulative capacity C_r: it is the
! monotone rearrangement of the one measure onto the other.
!
! The hierarchy: rho is the design of the partition Lagrangian and
! of the computation the physics runs on; its multipliers
! are read by the computation as exchange rates of time for capacity.
!
! The objective is rank_distribution's, pulled back to the points.
! There, E = sum over r of n_r^2 / (2 c_r) = int t^2 / 2 drho, t the
! degrees of freedom per unit of capacity, dW/drho, which on image r
! is its time n_r / c_r. On the points drho = rho_xi dxi and t = w /
! rho_xi, so that
!
!      E[rho] = int_0^42 w(xi)^2 / (2 rho_xi) dxi
!
! The partition is the design: rho(xi) = sum over k of c_k N_k(xi),
! the nodal functions of degree 1 on the points' ends, its
! coefficients c_0 .. c_42 the design variables, as the cantilever's
! density is the design of its material. The state is the time t,
! with its law, and the faces and the preference are conditions on
! the design:
!
!      law      t rho_xi - w = 0                           lambda(xi)
!      faces    c_0 = 0, c_42 = C_P                        nu_0, nu_1
!
! E reads rho, not t, so that lambda = 0, and t = w / rho_xi is the
! time each point takes, exact where it is constant and smeared by the
! nodal functions where it jumps. A law of the time along the points,
! -(w / rho_xi)_xi = 0, with its two faces is a complete problem and
! would fix rho whatever else the Lagrangian contains; as the design,
! rho is fixed by the stationarity of the whole objective, so that the
! entries of the catalogue may be added. The stationary point is
! rho = C_P W(xi) / N, each image's degrees of freedom N c_r / C_P;
! the time is t = N / C_P, the faces' multipliers are t^2 / 2 in
! magnitude, -dE/dC_P, and E = N^2 / (2 C_P), the oracle's value.
! Since t^2 / 2 is convex, rho is affine in W within each image at
! the stationary point of every case, and E there is the oracle's
! sum exactly: the two statements give the same cuts and the same
! multipliers. (The Dirichlet energy int rho_xi^2 / (2 w), of 3bd3ad7,
! is int 1 / (2 t) drho: it has the same uniform stationary point but
! decreases with time, so that it trades capacity against demand in
! the wrong sense, and its minimum C_P^2 / (2 N) grows with capacity.)
! An absent image is an image of speed zero, whose interval has no
! length. A preference is the condition c_k = C_k on the coefficient
! at xi_k, its multiplier kappa = -dE/dC_k, the jump of t^2 / 2 there.
!
! The frequencies f_r of the images, a design, multiply each image's
! capacity, C_P(f) = sum of c_r f_r, under the machine's power cap
! sum of k f_r^3 <= W, its multiplier mu_power. The field rho remains
! in the capacity of the measured machine, rho(42) = C_P, so that no
! condition reads the frequencies; the oracle's least E over the cuts at given
! frequencies is N^2 / (2 C_P(f)) for any f, and the field form states
! it exactly by the factor C_P / C_P(f) on its objective:
!
!      E[rho, f] = (C_P / C_P(f)) int_0^42 w^2 / (2 rho_xi) dxi
!
! This is exact while no entry acts on a single image, whose levels
! C_r(f) / C_P(f) the statement would then read.
!
! The design is found by the quasi-Newton iteration of minimize; its
! stop, 1e-13 of the rate t^2 / 2 of a coefficient, is the least it
! attains (1e-15 is under its rounding). In the uniform and pinned
! cases the start is the stationary point or its pairing, and rho is
! exact; with the frequencies it is found to 1.3e-11, above the
! arithmetic's resolution, so that the one node whose value lies on
! the level C_1 is counted with image 1 rather than image 2. The
! points' owners, read at their middles, are those of the oracle.
!
! The partition is a function from the domain of the Lagrangian, every
! unknown it declares, to the image axis {1, ..., P}: an unknown z is
! assigned the image r whose interval [C_(r-1), C_r) contains rho on the
! support of z, the set where its law acts. The states and the
! multiplier of the law on the whole lie at the nodes; nu_0 and nu_1 at
! the faces xi = 0 and xi = 42; kappa on the level set at xi_k, which
! the half-open interval gives to the image above.
!=====================================================================!

program partition_field

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points, nodes, &
       &                               parameter
  use operation_field         , only : continuous_field, discrete_field, integral, heaviside
  use operation_field         , only : operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian    , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                               operator(+), operator(*)
  use operation_family        , only : dirk, chain
  use operation_finite_element, only : finite_element
  use operation_expansion     , only : expansion
  use operation_newton        , only : newton
  use operation_dense_direct  , only : dense_direct
  use operation_minimization  , only : discrete_minimizer
  use operation_spline        , only : knot_vector
  use distribution_program    , only : program_demand, beam_plate_solid
  use distribution_machine    , only : machine_supply, uniform_machine

  implicit none

  type(program_demand) :: demand
  real(dp)             :: N
  integer              :: P, k

  ! the program: a beam, a plate and a solid
  demand = beam_plate_solid()
  N      = demand % degrees_of_freedom()

  ! the program on uniform machines of two, three and four images,
  ! against rank_distribution's cuts
  do P = 2, 4
     call find_stationary_partition(demand, uniform_machine(P), [(real(k, dp) * N / real(P, dp), k = 1, P - 1)])
  end do

  ! the machine's speeds 1, 2, 1, 1, the metric of its space
  call find_stationary_partition(demand, machine_supply(speed=[1.0_dp, 2.0_dp, 1.0_dp, 1.0_dp]), &
       &                         [144.0_dp, 432.0_dp, 576.0_dp])

  ! an image the machine reports without capacity: its interval of the
  ! machine's space has no length, and it owns nothing
  call find_stationary_partition(demand, machine_supply(speed=[(1.0_dp, k = 1, 4)], &
       &                                                absent=[.false., .true., .false., .false.]), &
       &                         [240.0_dp, 240.0_dp, 480.0_dp])

  ! the program's preference, the first level set at the plate's end:
  ! rho(22) = C_1, a law on the face within the points' manifold
  call find_stationary_partition(demand, uniform_machine(4), [240.0_dp, 400.0_dp, 560.0_dp], pinned=1)

  ! the machine's power under a cap of 32, k = 1: the frequencies a
  ! design, f_r = 2 and mu_power = N^2 c_r / (6 k f_r^2 C_P(f)^2) = 337.5
  call find_stationary_partition(demand, machine_supply(speed=[(1.0_dp, k = 1, 4)], power_scale=1.0_dp, &
       &                                                power_cap=32.0_dp), &
       &                         [180.0_dp, 360.0_dp, 540.0_dp])

contains

  !===================================================================!
  ! States the partition Lagrangian on the points' manifold for the
  ! program's measure and the machine's metric, finds its stationary
  ! point, and prints the level sets rho = C_r as cuts in degrees of
  ! freedom against rank_distribution's, the degrees of freedom each
  ! image owns, the image of every unknown, the multipliers and the
  ! energy
  !===================================================================!

  subroutine find_stationary_partition(program, machine, expected, pinned)

    type(program_demand), intent(in)           :: program
    type(machine_supply), intent(in)           :: machine
    real(dp)            , intent(in)           :: expected(:)
    integer             , intent(in), optional :: pinned   ! the level set pinned at the plate's end

    type(continuous_manifold)   :: omega
    type(discrete_manifold)     :: omega_h
    type(continuous_field)      :: xi, w, rho, slope, time, energy, rest, controlled_capacity
    type(continuous_field), allocatable :: coefficient(:)
    type(continuous_residual)   :: law, left, right, pin, power
    type(knot_vector)           :: nodal
    type(discrete_minimizer)    :: M_h
    type(continuous_lagrangian) :: L
    type(discrete_lagrangian)   :: L_h
    type(discrete_field)        :: estimate, solution, chosen, functional
    real(dp), allocatable       :: v(:), position(:), E(:), c(:), capacity(:), at(:), rank(:), cuts(:), owned(:)
    real(dp), allocatable       :: ends(:), oracle_cuts(:), time_found(:)
    real(dp)                    :: nu(2), N, length, middle, kappa, below, support, resolution, t, oracle, scale
    real(dp), allocatable       :: frequency(:)
    character(len=16), allocatable :: frequency_names(:), coefficient_names(:), design_names(:)
    real(dp)         , allocatable :: design_starts(:)
    integer                     :: P, point_count, j, k, r, b, owner, u
    integer , allocatable       :: unknowns(:,:)
    logical                     :: controlled

    ! the machine's space: each image's capacity, zero where it is
    ! absent, and the cumulative capacities
    c = machine % image_capacities()
    P = size(c)
    allocate(capacity(0:P), cuts(P - 1), owned(P))
    capacity(0) = 0.0_dp
    do r = 1, P
       capacity(r) = capacity(r - 1) + c(r)
    end do

    ! the program's points, its degrees of freedom and its bodies' ends
    point_count = program % point_count()
    N           = program % degrees_of_freedom()
    length      = real(point_count, dp)
    ends        = program % body_ends_in_points()
    allocate(at(0:point_count), rank(0:point_count))

    ! the frequencies, a design where the machine caps its power
    controlled = machine % power_cap > 0.0_dp
    allocate(frequency_names(P), frequency(P))
    do r = 1, P
       write(frequency_names(r), '(a,i0)') 'f', r
    end do
    frequency = 1.0_dp

    ! the design: the coefficients of rho at the points' ends, from the
    ! pairing, C_P W(xi_k) / N, then the frequencies where they vary
    allocate(coefficient_names(0:point_count))
    do k = 0, point_count
       write(coefficient_names(k), '(a,i0)') 'c', k
    end do
    design_names  = [coefficient_names]
    design_starts = [(capacity(P) * program % degrees_of_freedom_below(real(k, dp)) / N, k = 0, point_count)]

    ! with a preference, the pairing on either side of it: the demand
    ! below the plate's end onto [0, C_k], the rest onto [C_k, C_P], so
    ! that the pinned coefficient starts at the value its condition
    ! states
    if (present(pinned)) then
       below = program % degrees_of_freedom_below(ends(2))
       do k = 0, point_count
          design_starts(k + 1) = merge(capacity(pinned) * program % degrees_of_freedom_below(real(k, dp)) / below, &
               &                       capacity(pinned) + (capacity(P) - capacity(pinned)) &
               &                       * (program % degrees_of_freedom_below(real(k, dp)) - below) / (N - below), &
               &                       real(k, dp) <= ends(2))
       end do
    end if
    if (controlled) then
       design_names  = [design_names, frequency_names]
       design_starts = [design_starts, frequency]
    end if

    ! the points' manifold, one node a point's end, with its design
    omega   = continuous_manifold(time=interval(0.0_dp, 1.0_dp), space=region(interval(0.0_dp, length)), &
         &                        design=[(parameter(trim(design_names(k)), design_starts(k)), k = 1, size(design_names))])
    omega_h = omega % discretize(time=points(2), space=nodes(points([(real(j, dp), j = 0, point_count)]), 1), &
         &                       design=expansion(order=0))
    xi      = omega % coordinate('x')

    ! the program's measure: its degrees of freedom per unit along the
    ! points, changing at the ends of its bodies
    w = real(program % dofs(1), dp) + 0.0_dp * xi
    do b = 1, size(ends)
       w = w + real(program % dofs(b + 1) - program % dofs(b), dp) * heaviside(xi - ends(b))
    end do

    ! the partition, the design: rho = sum of c_k N_k, the nodal
    ! functions of degree 1 on the points' ends, and its slope rho_xi,
    ! the capacity per point, from the derivatives of the N_k
    nodal = knot_vector(1, [0.0_dp, [(real(k, dp) / length, k = 0, point_count)], 1.0_dp])
    allocate(coefficient(0:point_count))
    rho   = 0.0_dp * xi
    slope = 0.0_dp * xi
    do k = 0, point_count
       coefficient(k) = omega % coordinate(trim(coefficient_names(k)))
       rho            = rho + coefficient(k) * nodal % basis_field(xi / length, k)
       slope          = slope + (coefficient(k) / length) * nodal % basis_field(xi / length, k, order=1)
    end do

    ! the state, the time each point takes, and its law; the faces,
    ! conditions on the design
    time  = omega % unknown('t')
    law   = continuous_residual(omega, [time * slope - w])
    left  = continuous_residual(omega % design(), [coefficient(0) - 0.0_dp])
    right = continuous_residual(omega % design(), [coefficient(point_count) - capacity(P)])

    ! Euler's scalar, rank_distribution's objective on the points, and
    ! the Lagrangian
    energy = integral(w * w / (2.0_dp * slope), over=omega)
    if (controlled) then
       controlled_capacity = c(1) * omega % coordinate('f1')
       do r = 2, P
          controlled_capacity = controlled_capacity + c(r) * omega % coordinate(trim(frequency_names(r)))
       end do
       energy = integral(capacity(P) / controlled_capacity * w * w / (2.0_dp * slope), over=omega)
    end if
    L      = energy + law % multiplier('lambda') * law + left % multiplier('nu_0') * left &
         & + right % multiplier('nu_1') * right

    ! the machine's power at most its cap, a condition on the design
    if (controlled) then
       power = continuous_residual(omega % design(), &
            &                      [machine % power_scale * sum_of_cubes(omega, frequency_names) - machine % power_cap], &
            &                      inequality=.true.)
       L     = L + power % multiplier('mu_power') * power
    end if

    ! a preference: the level set C_k pinned at the plate's end, its
    ! multiplier kappa = -dE/dC_k, the jump of t^2 / 2 there
    if (present(pinned)) then
       pin = continuous_residual(omega % design(), [coefficient(nint(ends(2))) - capacity(pinned)])
       L   = L + pin % multiplier('kappa') * pin
    end if

    ! its discrete counterpart, from the time of the pairing without
    ! preference, N / C_P, and its minimization over the design by the
    ! quasi-Newton iteration (the expansion along each of the 43
    ! coefficients costs 43 marches an iterate); its stationarity in
    ! the unit of a coefficient's rate, the face multiplier t^2 / 2,
    ! since a start at the stationary point leaves the iteration's own
    ! first value no scale
    L_h      = L % discretize(omega_h, time=chain([dirk(2), dirk(2)], from=[1, 2]), space=finite_element(degree=1))
    rest     = continuous_field(omega, [N / capacity(P) + 0.0_dp * xi])
    estimate = rest % discretize(omega_h)
    M_h      = discrete_minimizer(L_h, newton(dense_direct()), design_iterations=200, &
         &                        design_tolerance=1.0e-13_dp * (N / capacity(P))**2 / 2.0_dp)
    call L_h % minimize(estimate, solution, by=M_h)

    ! the frequencies found, and the levels of the controlled machine in
    ! the measured machine's capacity, C_P C_r(f) / C_P(f)
    scale = 1.0_dp
    if (controlled) then
       chosen    = solution % fields(frequency_names)
       frequency = [(chosen % value(1, r), r = 1, P)]
       scale     = capacity(P) / sum(c * frequency)
       do r = 1, P
          capacity(r) = capacity(r - 1) + scale * c(r) * frequency(r)
       end do
    end if

    ! the partition at the points' ends, its coefficients found
    chosen = solution % fields(coefficient_names)
    do k = 0, point_count
       at(k)   = real(k, dp)
       rank(k) = chosen % value(1, k + 1)
    end do

    ! the time at the last instant, by the position of its nodes
    chosen = solution % fields(['t'])
    allocate(v(chosen % num_points()), time_found(0:point_count))
    call chosen % values(v)
    do j = 1, size(v)
       position = chosen % on % position(j)
       if (abs(position(1) - 1.0_dp) > 1.0e-12_dp) cycle
       time_found(nint(position(2))) = v(j)
    end do

    ! the level sets rho = C_r, as cuts in degrees of freedom
    do r = 1, P - 1
       j       = count(rank(1:point_count) < capacity(r))
       middle  = at(j) + (capacity(r) - rank(j)) / (rank(j + 1) - rank(j))
       cuts(r) = program % degrees_of_freedom_below(middle)
    end do


    ! the resolution of the solve: the arithmetic's epsilon times the
    ! scale C_P of rho times the condition of its rows, n^2 w_max /
    ! w_min; within it of a level set a value lies on the level set, and
    ! belongs to the image above
    resolution = epsilon(1.0_dp) * capacity(P) * length**2 * real(maxval(program % dofs), dp) &
         &     / real(minval(program % dofs), dp)

    ! the owner of each point, the image of the field at its middle
    owned = 0.0_dp
    j = 0
    do b = 1, size(program % counts)
       do k = 1, program % counts(b)
          j      = j + 1
          middle = (rank(j - 1) + rank(j)) / 2.0_dp
          owner  = owning_image(middle, capacity(1:P - 1), resolution)
          owned(owner) = owned(owner) + real(program % dofs(b), dp)
       end do
    end do

    ! every unknown of the Lagrangian, by the image of rho on its
    ! support: at every node, or at the one node of its face; and the
    ! design's coefficients, each at its node
    allocate(unknowns(size(solution % name) + 1, P), source=0)
    do k = 0, point_count
       owner = owning_image(rank(k), capacity(1:P - 1), resolution)
       unknowns(size(solution % name) + 1, owner) = unknowns(size(solution % name) + 1, owner) + 1
    end do
    do u = 1, size(solution % name)
       support = support_position(solution % name(u), length, ends(2))
       do k = 0, point_count
          if (support >= 0.0_dp .and. k /= nint(support)) cycle
          owner = owning_image(rank(k), capacity(1:P - 1), resolution)
          unknowns(u, owner) = unknowns(u, owner) + 1
       end do
    end do

    ! the multipliers of the faces, and the energy
    chosen = solution % fields(['nu_0'])
    nu(1)  = chosen % value(1, 1)
    chosen = solution % fields(['nu_1'])
    nu(2)  = chosen % value(1, 1)
    functional = energy % at(solution)
    allocate(E(functional % num_points() * functional % num_components()))
    call functional % values(E)

    write(*,'(a,i0,a,*(f6.2))') ' P = ', P, ', speeds ', c
    write(*,'(a,es10.3)')    '   |rho - C_P W / N|          ', &
         & maxval([(abs(rank(j) - capacity(P) * program % degrees_of_freedom_below(at(j)) / N), j = 0, point_count)])
    write(*,'(a,*(f10.4))')  '   level sets as cuts         ', cuts
    write(*,'(a,es10.3)')    '   |cuts - rank_distribution| ', maxval(abs(cuts - expected))
    write(*,'(a,*(f10.4))')  '   degrees of freedom owned   ', owned
    t = N / capacity(P)
    write(*,'(a,2es12.4,a,es12.4)') '   nu_0, nu_1 ', nu, ', t^2 / 2   ', scale * t**2 / 2.0_dp
    write(*,'(a,a8,a,*(i4))') '   unknowns by image ', 'c', '  ', unknowns(size(solution % name) + 1, :)
    do u = 1, size(solution % name)
       write(*,'(a,a8,a,*(i4))') '   unknowns by image ', trim(solution % name(u)), '  ', unknowns(u, :)
    end do
    chosen = solution % fields(['lambda'])
    deallocate(v)
    allocate(v(chosen % num_points()))
    call chosen % values(v)
    write(*,'(a,2es12.4)')   '   max |lambda|, |t - N / C_P| ', maxval(abs(v)), &
         & maxval(abs(time_found - N / capacity(P)))
    if (present(pinned)) then
       chosen = solution % fields(['kappa'])
       kappa  = chosen % value(1, 1)
       below  = program % degrees_of_freedom_below(ends(2))
       write(*,'(a,es12.4,a,es12.4)') '   kappa ', kappa, ', its closed form (t_1^2 - t_2^2) / 2 ', &
            & ((below / capacity(pinned))**2 - ((N - below) / (capacity(P) - capacity(pinned)))**2) / 2.0_dp
    end if

    ! the oracle's objective at its cuts, the sum of n_r^2 / (2 c_r)
    ! over the images of capacity
    oracle_cuts = [0.0_dp, expected, N]
    oracle      = 0.0_dp
    do r = 1, P
       if (c(r) > 0.0_dp) oracle = oracle + (oracle_cuts(r + 1) - oracle_cuts(r))**2 / (2.0_dp * c(r) * frequency(r))
    end do
    if (controlled) then
       chosen = solution % fields(['mu_power'])
       write(*,'(a,*(f10.4))')  '   frequency                  ', frequency
       write(*,'(a,f10.4,a,f10.4)') '   mu_power ', chosen % value(1, 1), ', its closed form N^2 c_1 / (6 k f_1^2 C_P(f)^2) ', &
            & N**2 * c(1) / (6.0_dp * machine % power_scale * frequency(1)**2 * sum(c * frequency)**2)
    end if
    write(*,'(a,2es12.4)')   '   E and the oracle''s E       ', E(1), oracle

  end subroutine find_stationary_partition

  !===================================================================!
  ! Returns the sum of the cubes of the frequencies, fields of the
  ! design of the manifold
  !===================================================================!

  function sum_of_cubes(omega, names) result(total)
    type(continuous_manifold), intent(in) :: omega
    character(len=*)         , intent(in) :: names(:)
    type(continuous_field)                :: total
    type(continuous_field)                :: f
    integer                               :: r
    f     = omega % coordinate(trim(names(1)))
    total = f * f * f
    do r = 2, size(names)
       f     = omega % coordinate(trim(names(r)))
       total = total + f * f * f
    end do
  end function sum_of_cubes

  !===================================================================!
  ! Returns the support of an unknown of the Lagrangian: the position
  ! of its face, the ends of the points' manifold or the plate's end
  ! where the preference acts, or -1 for an unknown at every node
  !===================================================================!

  real(dp) function support_position(name, length, plate_end) result(position)
    character(len=*), intent(in) :: name
    real(dp)        , intent(in) :: length, plate_end
    select case (trim(name))
    case ('nu_0')
       position = 0.0_dp
    case ('nu_1')
       position = length
    case ('kappa')
       position = plate_end
    case default
       position = -1.0_dp
    end select
  end function support_position

  !===================================================================!
  ! Returns the image of a value y of rho: r where y lies in
  ! [C_(r-1), C_r), the levels C_1 .. C_(P-1); a level set, within the
  ! resolution of the solve, the image above; an image of no length
  ! never
  !===================================================================!

  pure integer function owning_image(y, levels, resolution) result(image)
    real(dp), intent(in) :: y, levels(:), resolution
    image = 1 + count(levels <= y + resolution)
  end function owning_image

end program partition_field
