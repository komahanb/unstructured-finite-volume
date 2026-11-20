!=====================================================================!
! The partition Lagrangian: the coupling of three Lagrangians, the
! physics, the solver and the hardware (distribution_inputs), each
! with its own entries of the catalogue, and the entries that read two
! of them at once, added to the uniform distribution's. Its bindings find its stationary point,
! the Lagrangian of each image summed over the cuts, and state the
! closed forms it is verified against; rank_distribution states each
! partition Lagrangian of the catalogue once, dynamic_balance one at
! each instant the machine is measured; partition_incidence states it
! on the incidence of the points and the images.
!
! Its partition is a design of the catalogue, the cuts by default, the
! incidence of the points and the images where partition is
! incidence_share; the design states the cuts and the shares on each
! image, and the cuts it returns are their view, the cumulative loads.
!=====================================================================!

module distribution_lagrangian

  use util_precision          , only : dp
  use operation_manifold      , only : continuous_manifold, discrete_manifold, interval, region, points, nodes, &
       &                               parameter
  use operation_field         , only : continuous_field, discrete_field, integral
  use operation_field         , only : operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian    , only : continuous_residual, continuous_lagrangian, discrete_lagrangian, &
       &                               operator(+), operator(*), minimize_together
  use operation_expansion     , only : expansion
  use operation_family        , only : dirk, chain
  use operation_finite_element, only : finite_element
  use operation_newton        , only : newton
  use operation_dense_direct  , only : dense_direct
  use operation_minimization  , only : discrete_minimizer
  use distribution_inputs     , only : physics_lagrangian, solver_lagrangian, hardware_lagrangian
  use distribution_catalogue  , only : ranked_image, any_design, any_objective, any_constraint, &
       &                               cut_position, load_energy, density_law, share_bound, level_set_cuts, &
       &                               rounded_owners, point_weights

  implicit none

  private
  public :: partition_lagrangian

  !-------------------------------------------------------------------!
  ! The partition Lagrangian: the physics, the hardware and the solver
  ! it couples, and the design variables, the objectives and the
  ! constraints of the coupling, added to the uniform distribution's
  !-------------------------------------------------------------------!

  type :: partition_lagrangian
     character(len=24)                 :: name = ''
     type(physics_lagrangian)          :: physics
     type(hardware_lagrangian)         :: hardware
     type(solver_lagrangian)           :: solver
     type(any_design)    , allocatable :: designs(:)
     type(any_objective) , allocatable :: objectives(:)
     type(any_design)    , allocatable :: partition      ! the cuts, unless it is given
     type(any_constraint), allocatable :: constraints(:)
   contains
     procedure :: minimize
     procedure :: cuts_after_migration
     procedure :: cuts_by_capacity_share
  end type partition_lagrangian

contains

  !===================================================================!
  ! Minimizes the partition Lagrangian, the library's contract: states
  ! the Lagrangian of each image for the program on its machine, finds
  ! the stationary point of their sum over the cuts, returns the cuts,
  ! the degrees of freedom owned, the convergence and, where the
  ! incidence is the design, its shares, where asked, and
  ! prints, unless quiet, the cuts, their distance from the closed form
  ! they are minimized against, the loads, the time of each image, the
  ! multipliers, the values each entry states and the degrees of
  ! freedom each image owns
  !===================================================================!

  subroutine minimize(L_rho, cuts, owned, converged, against, quiet, shares)

    class(partition_lagrangian), intent(in)            :: L_rho
    real(dp)                   , intent(out), optional :: cuts(:)      ! the cuts found
    real(dp)                   , intent(out), optional :: owned(:)     ! the degrees of freedom each image owns
    logical                    , intent(out), optional :: converged    ! the stop of the design iteration met
    real(dp)                   , intent(in) , optional :: against(:)   ! the closed form, the distance printed
    logical                    , intent(in) , optional :: quiet        ! print nothing
    real(dp), allocatable      , intent(out), optional :: shares(:, :) ! the incidence found, f_kr, where it is the design

    type(continuous_manifold)   , allocatable :: omega(:)
    type(discrete_manifold)     , allocatable :: omega_h(:)
    type(continuous_lagrangian) , allocatable :: L(:)
    type(discrete_lagrangian)   , allocatable :: L_h(:)
    type(discrete_field)        , allocatable :: estimates(:), solutions(:)
    type(any_design)            , allocatable :: designs(:)
    type(any_objective)         , allocatable :: objectives(:)
    type(any_constraint)        , allocatable :: constraints(:)
    type(continuous_field)      :: integrand, rest
    type(continuous_residual)   :: c
    type(ranked_image)          :: image
    type(discrete_minimizer)    :: M_h
    type(discrete_field)        :: chosen
    character(len=16)           , allocatable :: coordinates(:), more(:)
    real(dp)                    , allocatable :: starts(:), added(:)
    character(len=16)           , allocatable :: names(:)
    real(dp)                    , allocatable :: start(:), found(:), cut(:), share(:), mu(:), time(:), view(:)
    real(dp)                    , allocatable :: partition_values(:), w(:), whole(:), relaxed_loads(:)
    integer                     , allocatable :: owners(:)
    character(len=16)           :: label
    real(dp)                    :: N
    integer                     :: P, owner, r, k, j, b, m, partition_count
    logical                     :: met, first, printing, balanced

    ! the machine's images and the program's degrees of freedom, and
    ! whether image 1 prints
    printing = this_image() == 1
    if (present(quiet)) printing = printing .and. .not. quiet
    P = L_rho % hardware % supply % image_count()
    N = L_rho % physics % demand % degrees_of_freedom()
    allocate(names(P - 1), start(P - 1), found(P - 1), cut(0:P), share(P), mu(P), time(P))

    ! the design space: the partition, the cuts unless it is given, then
    ! the design variables of the hardware, of the solver and of the
    ! coupling, each declaring its coordinates and their start
    designs = [any_design(cut_position())]
    if (allocated(L_rho % partition)) designs = [L_rho % partition]
    if (allocated(L_rho % hardware % designs)) designs = [designs, L_rho % hardware % designs]
    if (allocated(L_rho % solver % designs))   designs = [designs, L_rho % solver % designs]
    if (allocated(L_rho % designs))            designs = [designs, L_rho % designs]
    allocate(coordinates(0), starts(0))
    do m = 1, size(designs)
       call designs(m) % entry % declare_coordinates(L_rho % physics % demand, L_rho % hardware % supply, more, added)
       coordinates = [coordinates, more]
       starts      = [starts, added]
       if (m == 1) partition_count = size(more)
    end do

    ! the uniform distribution's constraint, then the objectives and
    ! constraints of the hardware, the solver, the physics and the
    ! coupling, and the uniform distribution's objective, the load
    ! energy, first, unless an objective stated measures the step itself
    allocate(objectives(0))
    constraints = [any_constraint(density_law())]
    if (allocated(L_rho % partition)) constraints = [constraints, any_constraint(share_bound())]
    if (allocated(L_rho % hardware % objectives))  objectives  = [objectives, L_rho % hardware % objectives]
    if (allocated(L_rho % solver % objectives))    objectives  = [objectives, L_rho % solver % objectives]
    if (allocated(L_rho % physics % objectives))   objectives  = [objectives, L_rho % physics % objectives]
    if (allocated(L_rho % objectives))             objectives  = [objectives, L_rho % objectives]
    balanced = .not. any([(objectives(m) % entry % measures_step(), m = 1, size(objectives))])
    if (balanced) objectives = [any_objective(load_energy()), objectives]
    if (allocated(L_rho % hardware % constraints)) constraints = [constraints, L_rho % hardware % constraints]
    if (allocated(L_rho % solver % constraints))   constraints = [constraints, L_rho % solver % constraints]
    if (allocated(L_rho % physics % constraints))  constraints = [constraints, L_rho % physics % constraints]
    if (allocated(L_rho % constraints))            constraints = [constraints, L_rho % constraints]
    do m = 1, size(constraints)
       call constraints(m) % entry % move_design_start(L_rho % physics % demand, coordinates, starts)
    end do

    ! the partition's coordinates, and the cuts at their start
    names = coordinates(1:partition_count)
    start = designs(1) % entry % cuts_of_values(starts(1:partition_count), L_rho % physics % demand, L_rho % hardware % supply)
    allocate(omega(P), omega_h(P), L(P), L_h(P), estimates(P), solutions(P))

    do r = 1, P

       ! image r, its manifold and its cuts
       omega(r)   = continuous_manifold(time=interval(0.0_dp, 1.0_dp), &
            &                           space=region(interval(real(r - 1, dp), real(r, dp))), &
            &                           design=[(parameter(trim(coordinates(k)), starts(k)), k = 1, size(starts))])
       omega_h(r) = omega(r) % discretize(time=points(2), &
            &                             space=nodes(points([real(r - 1, dp), r - 0.5_dp, real(r, dp)]), 1), &
            &                             design=expansion(order=designs(1) % entry % expansion_order()))

       ! the image: its density, declared on its manifold first, then
       ! the program and the machine it pairs, its manifold, its cuts and
       ! shares as the partition states them, and its rate
       rest  = omega(r) % unknown('n')
       image = ranked_image(r=r, P=P, program=L_rho % physics % demand, machine=L_rho % hardware % supply, omega=omega(r), &
            &               density=rest, rate=rest)
       call designs(1) % entry % state_partition(image)
       image % rate = L_rho % hardware % supply % speed(r) + 0.0_dp * image % s(1)

       ! the rate c_r, scaled by the design variables that vary it
       do m = 1, size(designs)
          call designs(m) % entry % scale_image_rate(image)
       end do

       ! each constraint that restricts the image, paired with its multiplier
       first = .true.
       do m = 1, size(constraints)
          if (.not. constraints(m) % entry % restricts_image(image)) cycle
          c = constraints(m) % entry % constraint_function(image)
          if (first) then
             L(r) = c % multiplier(constraints(m) % entry % multiplier_name(image)) * c
          else
             L(r) = L(r) + c % multiplier(constraints(m) % entry % multiplier_name(image)) * c
          end if
          first = .false.
       end do

       ! the objective, the integral of the objectives' integrands
       integrand = objectives(1) % entry % integrand(image)
       do m = 2, size(objectives)
          integrand = integrand + objectives(m) % entry % integrand(image)
       end do
       L(r) = integral(integrand, over=omega(r)) + L(r)

       ! the discrete counterparts, the estimate the load at the start
       L_h(r) = L(r) % discretize(omega_h(r), time=chain([dirk(2), dirk(2)], from=[1, 2]), &
            &                     space=finite_element(degree=1))
       cut(0) = 0.0_dp
       cut(P) = N
       cut(1:P - 1) = start
       rest = continuous_field(omega(r), [(cut(r) - cut(r - 1)) + 0.0_dp * omega(r) % coordinate('x')])
       estimates(r) = rest % discretize(omega_h(r))

    end do

    ! the stationary point of the sum over the images
    M_h = discrete_minimizer(L_h(1), newton(dense_direct()), design_iterations=100)
    call minimize_together(L_h, estimates, solutions, by=M_h, converged=met)

    ! the cuts, the loads, the memory, the time of each image and the
    ! multipliers of its laws
    chosen = solutions(1) % fields(names)
    partition_values = [(chosen % value(1, k), k = 1, partition_count)]
    found  = designs(1) % entry % cuts_of_values([(chosen % value(1, k), k = 1, partition_count)], &
         &                                       L_rho % physics % demand, L_rho % hardware % supply)
    cut(1:P - 1) = found
    mu = 0.0_dp
    do r = 1, P
       share(r) = cut(r) - cut(r - 1)
       write(label, '(a,i0)') 'lambda_', r
       chosen  = solutions(r) % fields([label])
       time(r) = -chosen % value(chosen % num_points(), 1)
       do k = 1, size(solutions(r) % name)
          ! a multiplier of several components is named once a component,
          ! and read once, all its components together
          if (index(solutions(r) % name(k), 'mu_') /= 1) cycle
          if (any(solutions(r) % name(1:k - 1) == solutions(r) % name(k))) cycle
          chosen = solutions(r) % fields([solutions(r) % name(k)])
          mu(r)  = mu(r) + sum(chosen % value(1, :))
       end do
    end do

    ! the load energy absent, its multiplier is no time: each image's
    ! load over its speed
    if (.not. balanced) time = share / L_rho % hardware % supply % speed(1:P)

    ! image 1 prints them
    if (printing) then
       write(*,'(a,a,a,i0,a,l1)') ' ', trim(L_rho % name), ', P = ', P, ', converged ', met
       do m = 1, size(designs)
          if (m == 1 .and. .not. allocated(L_rho % partition)) cycle
          write(*,'(a,a,a,a,a)') '   design variable           ', designs(m) % entry % description(), ' (', &
               &                 designs(m) % entry % classification_description(), ')'
       end do
       do m = merge(2, 1, balanced), size(objectives)
          write(*,'(a,a)')     '   objective                 ', &
               & objectives(m) % entry % description(L_rho % physics % demand, L_rho % hardware % supply)
       end do
       do m = 2, size(constraints)
          write(*,'(a,a)')     '   constraint                ', &
               & constraints(m) % entry % description(L_rho % physics % demand, L_rho % hardware % supply)
       end do
       write(*,'(a,*(f10.4))')  '   cuts                      ', found
       if (present(against)) write(*,'(a,es10.3)') '   |cuts - closed form|      ', maxval(abs(found - against))
       write(*,'(a,*(f10.4))')  '   loads                     ', share
       if (balanced) then
          write(*,'(a,*(es10.3))') '   time, -lambda             ', time
       else
          write(*,'(a,*(es10.3))') '   time, load / speed        ', time
       end if
       if (allocated(L_rho % partition)) then
          view = level_set_cuts(L_rho % physics % demand, shares_of(partition_values), time)
          write(*,'(a,*(f10.4))')  '   cuts by the field view     ', view
          write(*,'(a,es10.3)')    '   |field view - cuts|        ', maxval(abs(view - found))

          ! the relaxation rounded: each point's image, the loads, and
          ! the energy against the relaxed plan's, both of the loads over
          ! the capacities, n_r^2 / (2 c_r) summed over the images
          owners = rounded_owners(L_rho % physics % demand, shares_of(partition_values), time)
          w      = point_weights(L_rho % physics % demand)
          whole  = [(sum(w, mask=owners == r), r = 1, P)]
          relaxed_loads = cut(1:P) - cut(0:P - 1)
          write(*,'(a,*(i1))')     '   image of each point, rounded ', owners
          write(*,'(a,*(f10.4))')  '   loads, rounded             ', whole
          write(*,'(a,2f12.4)')    '   E rounded, E relaxed       ', energy_of(whole), energy_of(relaxed_loads)
       end if
       if (any(mu /= 0.0_dp)) write(*,'(a,*(f10.4))') '   mu by image               ', mu
       do m = 1, size(designs)
          call designs(m) % entry % print_stated_quantity(L_rho % physics % demand, P, solutions(1))
       end do
       do m = 1, size(objectives)
          call objectives(m) % entry % print_stated_quantity(cut, L_rho % physics % demand, L_rho % hardware % supply, solutions(1))
       end do
       do m = 1, size(constraints)
          call constraints(m) % entry % print_stated_quantity(cut, L_rho % physics % demand, L_rho % hardware % supply, solutions(1))
       end do
    end if

    ! the points to the images: of the incidence, its loads exactly,
    ! sum of w_k f_kr; of the cuts, a point's degrees of freedom about
    ! its middle, owned by the image whose interval contains the middle
    share = 0.0_dp
    j = 0
    associate (counts => L_rho % physics % demand % counts, dofs => L_rho % physics % demand % dofs)
      do b = 1, size(counts)
         do k = 1, counts(b)
            owner = 1 + count(cut(1:P - 1) <= real(j, dp) + 0.5_dp * dofs(b))
            share(owner) = share(owner) + real(dofs(b), dp)
            j = j + dofs(b)
         end do
      end do
    end associate
    if (allocated(L_rho % partition)) share = [cut(1), cut(2:P - 1) - cut(1:P - 2), N - cut(P - 1)]
    if (printing) write(*,'(a,*(f10.4))') '   degrees of freedom owned  ', share
    if (present(cuts))      cuts      = found
    if (present(converged)) converged = met
    if (present(owned))     owned     = share
    if (present(shares) .and. allocated(L_rho % partition)) shares = shares_of(partition_values)

  contains

    ! the energy of loads n over the machine's capacities, an image of
    ! no capacity and no load adding nothing
    real(dp) function energy_of(n)
      real(dp), intent(in) :: n(:)
      real(dp)             :: c(size(n))
      c         = L_rho % hardware % supply % image_capacities()
      energy_of = sum(n * n / (2.0_dp * c), mask=c > 0.0_dp)
    end function energy_of

    ! the shares f_kr of the design's values, image P's the rest
    function shares_of(values) result(f)
      real(dp), intent(in)  :: values(:)
      real(dp), allocatable :: f(:, :)
      integer               :: K
      K      = size(values) / (P - 1)
      allocate(f(K, P))
      f(:, 1:P - 1) = transpose(reshape(values, [P - 1, K]))
      f(:, P)       = 1.0_dp - sum(f(:, 1:P - 1), dim=2)
    end function shares_of

  end subroutine minimize

  !===================================================================!
  ! Returns the cuts that migration from the program's previous cuts
  ! s^0 makes stationary on the machine's capacities c, a the time of
  ! one degree of freedom moved: each cut's condition t_r - t_(r+1) +
  ! a (s_r - s_r^0) = 0, with t_r = (s_r - s_(r-1)) / c_r the time of
  ! image r, s_0 = 0 and s_P = N; the tridiagonal system, by elimination
  !===================================================================!

  pure function cuts_after_migration(L_rho, before) result(s)

    class(partition_lagrangian), intent(in) :: L_rho
    real(dp)                   , intent(in) :: before(:)   ! the cuts at the previous instant
    real(dp)                                :: s(L_rho % hardware % supply % image_count() - 1)
    real(dp), dimension(size(s))            :: diagonal, side, lower
    real(dp)                                :: c(size(s) + 1), a, N
    integer                                 :: k, m

    ! the machine's capacities and time of a move, the program's
    ! degrees of freedom
    c = L_rho % hardware % supply % image_capacities()
    a = L_rho % hardware % supply % time_to_move(L_rho % physics % demand % moved)
    N = L_rho % physics % demand % degrees_of_freedom()

    ! the system: the diagonal, the coupling of each cut to the one
    ! below through the image between them, and the right side
    m        = size(s)
    diagonal = [(1.0_dp / c(k) + 1.0_dp / c(k + 1) + a, k = 1, m)]
    lower    = [(1.0_dp / c(k), k = 1, m)]
    side     = a * before
    side(m)  = side(m) + N / c(m + 1)

    ! forward elimination, then back substitution
    do k = 2, m
       diagonal(k) = diagonal(k) - lower(k)**2 / diagonal(k - 1)
       side(k)     = side(k) + lower(k) * side(k - 1) / diagonal(k - 1)
    end do
    s(m) = side(m) / diagonal(m)
    do k = m - 1, 1, -1
       s(k) = (side(k) + lower(k + 1) * s(k + 1)) / diagonal(k)
    end do

  end function cuts_after_migration

  !===================================================================!
  ! Returns the cuts at which each image's load is its share of the
  ! machine's capacity, the stationary point where no other law acts
  !===================================================================!

  pure function cuts_by_capacity_share(L_rho) result(s)

    class(partition_lagrangian), intent(in) :: L_rho
    real(dp)                                :: s(L_rho % hardware % supply % image_count() - 1)
    real(dp)                                :: c(size(s) + 1)
    integer                                 :: k

    c = L_rho % hardware % supply % image_capacities()
    s = [(L_rho % physics % demand % degrees_of_freedom() * sum(c(1:k)) / sum(c), k = 1, size(s))]

  end function cuts_by_capacity_share

end module distribution_lagrangian
