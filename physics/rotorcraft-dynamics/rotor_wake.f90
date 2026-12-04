!=====================================================================!
! THE ROTOR'S WAKE: the vortices the blades trail into the air, fields
! of a manifold of time and age, and the inflow they induce at the
! blades, laws paired with multipliers.
!
! THE MANIFOLDS. Each blade's manifold B_k = [0, T] x [r_0, R] is the
! caller's, r the radius. The wake's sheet W = [0, T] x [0, 1] bears
! the wakes of all the blades, its coordinate s in [0, 1] and the age
! in radians
!
!   phi(s) = Phi (s + c s^2) / (1 + c),
!
! so that an element of the wake of age phi left its blade phi / Omega
! ago, Omega the rotor's speed. The grading c makes the sheet's
! elements near the blade 1 + 2c times shorter than at the oldest age.
! c = 0 spaces the ages equally. At eight panels of the HART-II
! flight, c = 3 raised the inflow's error against its exact integral
! from 1.9 to 2.7 per cent.
!
! THE UNKNOWNS. The lifting line from the root cut-out r_c to the tip R
! is cut into P panels, panel j between the boundaries r_(j-1) and
! r_j, and the inflow is read at N stations, the panels' middles. On
! blade k, of time alone:
!
!   gamma_kj(t)   the circulation of panel j, the bound circulation
!                 Gamma_k(t, r) weighed over the panel by its tent
!   nu_ki(t)      the inflow at station i, down the shaft over Omega R
!
! On the sheet W: the pullbacks of every gamma_kj and every nu_ki, the
! same unknowns read on W, and
!
!   G_kj(t, phi)  the circulation panel j of blade k left behind at the
!                 age phi
!
! THE LAWS.
!
!   on B_k    gamma_kj - integral over [r_c, R] of h_j(r) Gamma_k dr = 0
!             nu_ki                                + the share of W = 0
!   on W      0                                        gamma_kj's share
!             - sum over l /= k and j of B_ki,lj gamma_lj
!             - integral over [0, 1] of sum over l and j of
!                   (K_ki,lj - K_ki,l(j-1)) G_lj phi'(s) ds nu_ki's share
!             phi'(s) dG_kj/dt + Omega dG_kj/ds                    = 0
!   s = 0     G_kj - gamma_kj                                      = 0
!   t = 0     G_kj - gamma_kj                                      = 0
!
! The transport is dG/dt + Omega dG/dphi = 0 times phi'(s) = dphi/ds.
! h_j is the panel's tent, zero at its edges and of the height 2 / w_j
! at its middle m_j, w_j its width, so that its integral is one and
! the circulation it weighs is Gamma_k(t, m_j) when Gamma_k is linear
! over the panel; a tent is continuous, so that the elements of the
! blade integrate it with the order of their rule wherever the panel's
! edges fall, where a window, one over the width on the panel and
! zero off it, would step inside an element. The wake's
! circulation travels with the age at the rotor's speed, and the
! blade's panel feeds it at phi = 0. At each boundary b a vortex
! trails of the strength of the panel inside it less that of the
! panel outside it, G_lb - G_l(b+1), the root's and the tip's the
! panels' own, so that the bound and the trailed vortices close
! (Helmholtz); summed by parts, the boundaries' kernels enter as the
! difference of a panel's two edges. At t = 0 the wake is the panels'
! circulations of that instant at every age.
!
! A pullback's law is its owner's: the sheet's share adds to nu_ki's
! law, so that
!
!   nu_ki = sum of B_ki,lj gamma_lj + integral of sum of
!           (K_ki,lj - K_ki,l(j-1)) G_lj dphi.
!
! Every unknown reads the manifold's design coordinates too, when it
! has them, as the mechanism's unknowns of time alone do.
!
! THE KERNELS. K_ki,lb(t, phi) is the inflow at station i of blade k
! that a unit of circulation trailed from boundary b of blade l
! induces per radian of age, after Biot and Savart,
!
!   K = - (1 / (4 pi Omega R)) (l x rho)_z / |rho|^3
!                              h^2 / sqrt(r_c(phi)^4 + h^4),
!
! l = dE/dphi the vortex's tangent, rho = P - E from the vortex's point
! E(t, phi) to the station's point P(t), and h = |l x rho| / |l| the
! distance from the vortex's line: Vatistas's core of n = 2, whose
! speed about a straight vortex is Gamma h / (2 pi sqrt(r_c^4 + h^4)).
! The core's radius at release is the larger of 5 per cent of the
! chord and the spacing of the boundaries, the mean width of the
! panels beside it, and it grows with the age as Bhagwat and Leishman
! state it, r_c^2 = r_0c^2 + 4 alpha delta nu phi / Omega, alpha
! 1.25643, delta = 1 + a_1 Gamma_ref / nu, a_1 = 6.5e-5, nu the air's
! kinematic viscosity and Gamma_ref the circulation of the thrust
! spread evenly over the blades. B_ki,lj is the inflow a unit of
! circulation bound along panel j of blade l induces at station i of
! blade k, a straight vortex from r_(j-1) to r_j with a core of 5 per
! cent of the chord; a blade's own bound vortex induces nothing at its
! own lifting line.
!
! THE GEOMETRY, prescribed after Beddoes (1985; Leishman, Principles
! of Helicopter Aerodynamics, 2006, sec. 10.6). The blades turn at the
! azimuths psi_k(t) = Omega t + 2 pi (k - 1) / N_b on a cone of the
! precone beta, the station at P = (r_i cos beta cos psi_k, r_i cos beta
! sin psi_k, r_i sin beta). The vortex point of age phi left blade l at
! the azimuth psi_s = psi_l(t) - phi from the radius r_b,
!
!   E = (r_b cos beta cos psi_s + R mu_x phi, r_b cos beta sin psi_s,
!        r_b sin beta - R f(r_b cos beta / R, psi_s, phi)),
!
! x aft and z up the shaft, its fall f over R the integral of Beddoes's
! rate along its own path: lambda_0 (1 + E x - E |y|^3) - mu_z over the
! disc, and 2 lambda_0 (1 - E |y|^3) - mu_z once the point has left the
! disc behind, E = chi / 2, chi = arctan(mu_x / lambda) the wake's
! skew, lambda_0 Glauert's induced inflow of a thrust and lambda the
! net inflow.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!
module rotor_wake

  use util_precision    , only : dp
  use operation_manifold, only : continuous_manifold
  use operation_field   , only : continuous_field, integral, sqrt, sin, cos, max, &
       &                         operator(+), operator(-), operator(*), operator(/)

  implicit none

  private
  public :: prescribed_wake

  real(dp), parameter :: pi = acos(-1.0_dp)

  !-------------------------------------------------------------------!
  ! The prescribed wake of a rotor's blades: the panels and stations of
  ! the lifting lines, the flight that places the wake, the sheet W and
  ! the unknowns on the blades and on the sheet
  !-------------------------------------------------------------------!
  type :: prescribed_wake
     integer  :: blades = 4, panels = 0
     real(dp) :: cut = 0.0_dp, tip = 0.0_dp, speed = 0.0_dp, chord = 0.0_dp, precone = 0.0_dp
     real(dp) :: mu_x = 0.0_dp, mu_z = 0.0_dp, lambda_0 = 0.0_dp, skew = 0.0_dp, age = 0.0_dp
     real(dp) :: growth = 0.0_dp, grading = 0.0_dp
     real(dp), allocatable :: edges(:), middles(:), released(:)
     type(continuous_manifold) :: sheet
     type(continuous_field), allocatable :: circulation(:, :), inflow(:, :)
     type(continuous_field), allocatable :: pulled_circulation(:, :), pulled_inflow(:, :), strength(:, :)
   contains
     procedure :: place
     procedure :: declare_on
     procedure :: declare_sheet
     procedure :: blade_laws
     procedure :: sheet_laws
     procedure :: edge_laws
     procedure :: start_laws
     procedure :: inflow_along
     procedure :: trailed_kernel
     procedure :: trailed_value
     procedure :: bound_value
     procedure :: station
     procedure :: vortex_point
     procedure :: fall
     procedure :: age_of
     procedure :: stretch
  end type prescribed_wake

contains

  !===================================================================!
  ! Places the wake: the panels' boundaries from the cut-out to the tip
  ! (edges, P + 1), their middles, the cores at release, and the
  ! flight's inflow of a thrust by Glauert's momentum theory
  !===================================================================!

  subroutine place(this, edges, speed, chord, precone, advance_ratio, shaft_angle, thrust, density, age, &
       &           viscosity, grading)

    class(prescribed_wake), intent(inout) :: this
    real(dp)              , intent(in)    :: edges(:), speed, chord, precone, advance_ratio, shaft_angle
    real(dp)              , intent(in)    :: thrust, density, age, viscosity, grading

    real(dp), allocatable :: widths(:), spacing(:)
    real(dp) :: ct, lambda, reference, delta
    integer  :: n, j

    n = size(edges) - 1
    this % panels  = n
    this % edges   = edges
    this % middles = 0.5_dp * (edges(2:) + edges(:n))
    this % cut     = edges(1)
    this % tip     = edges(n + 1)
    this % speed   = speed
    this % chord   = chord
    this % precone = precone
    this % age     = age
    this % grading = grading

    ! the cores at release: the larger of 5 per cent of the chord and
    ! the mean width of the panels beside each boundary
    widths  = edges(2:) - edges(:n)
    spacing = [widths(1), 0.5_dp * (widths(2:) + widths(:n - 1)), widths(n)]
    this % released = max(0.05_dp * chord, spacing)

    ! Glauert's inflow of the thrust: lambda + mu_z = C_T / (2 sqrt(mu_x^2
    ! + lambda^2)), lambda_0 = C_T / (2 sqrt(mu_x^2 + lambda^2))
    this % mu_x = advance_ratio * cos(shaft_angle)
    this % mu_z = advance_ratio * sin(shaft_angle)
    ct     = thrust / (density * pi * this % tip**2 * (speed * this % tip)**2)
    lambda = sqrt(ct / 2.0_dp)
    do j = 1, 400
       lambda = 0.5_dp * lambda + 0.5_dp * (ct / (2.0_dp * sqrt(this % mu_x**2 + lambda**2)) - this % mu_z)
    end do
    this % lambda_0 = ct / (2.0_dp * sqrt(this % mu_x**2 + lambda**2))
    this % skew     = atan2(this % mu_x, lambda)

    ! the cores' growth per radian of age, of the circulation of the
    ! thrust spread evenly over the blades' span
    reference     = 2.0_dp * thrust / (this % blades * density * speed * (this % tip**2 - this % cut**2))
    delta         = 1.0_dp + 6.5e-5_dp * reference / viscosity
    this % growth = 4.0_dp * 1.25643_dp * delta * viscosity / speed

  end subroutine place

  !===================================================================!
  ! Declares blade k's unknowns of time alone on its manifold: the
  ! panels' circulations, then the stations' inflows, named after the
  ! blade
  !===================================================================!

  subroutine declare_on(this, omega, k, name)

    class(prescribed_wake)   , intent(inout) :: this
    type(continuous_manifold), intent(inout) :: omega
    integer                  , intent(in)    :: k
    character(len=*)         , intent(in)    :: name

    type(continuous_field), allocatable :: arguments(:)
    integer :: j

    if (.not. allocated(this % circulation)) then
       allocate(this % circulation(this % blades, this % panels), this % inflow(this % blades, this % panels))
    end if
    arguments = with_design(omega, [omega % coordinate('t')])
    do j = 1, this % panels
       this % circulation(k, j) = omega % unknown(name // '_circulation_' // numeral(j), arguments)
    end do
    do j = 1, this % panels
       this % inflow(k, j) = omega % unknown(name // '_inflow_' // numeral(j), arguments)
    end do

  end subroutine declare_on

  !===================================================================!
  ! Declares the sheet's unknowns on the manifold given, of the blades'
  ! time and of the space [0, 1]: the pullbacks of every panel's
  ! circulation, then of every station's inflow, then the wakes'
  ! circulations, after every blade's unknowns
  !===================================================================!

  subroutine declare_sheet(this, sheet, names)

    class(prescribed_wake)   , intent(inout) :: this
    type(continuous_manifold), intent(in)    :: sheet
    character(len=*)         , intent(in)    :: names(:)

    type(continuous_field), allocatable :: arguments(:)
    integer :: k, j

    this % sheet = sheet
    arguments = with_design(this % sheet, [this % sheet % coordinate('t'), this % sheet % coordinate('x')])
    allocate(this % pulled_circulation(this % blades, this % panels), this % pulled_inflow(this % blades, this % panels))
    allocate(this % strength(this % blades, this % panels))
    do k = 1, this % blades
       do j = 1, this % panels
          this % pulled_circulation(k, j) = this % sheet % pullback(this % circulation(k, j))
       end do
    end do
    do k = 1, this % blades
       do j = 1, this % panels
          this % pulled_inflow(k, j) = this % sheet % pullback(this % inflow(k, j))
       end do
    end do
    do k = 1, this % blades
       do j = 1, this % panels
          this % strength(k, j) = this % sheet % unknown(trim(names(k)) // '_wake_' // numeral(j), arguments)
       end do
    end do

  end subroutine declare_sheet

  !===================================================================!
  ! Returns blade k's laws of the wake, in the order of its unknowns:
  ! each panel's circulation less the bound circulation weighed by the
  ! panel's tent, then each station's inflow, whose law the sheet's
  ! share completes. radius is the radius as a field of the blade's
  ! manifold and bound the bound circulation Gamma_k(t, r)
  !===================================================================!

  function blade_laws(this, omega, k, radius, bound) result(laws)

    class(prescribed_wake)   , intent(in)    :: this
    type(continuous_manifold), intent(inout) :: omega
    integer                  , intent(in)    :: k
    type(continuous_field)   , intent(in)    :: radius, bound
    type(continuous_field), allocatable      :: laws(:)

    type(continuous_field) :: tent
    real(dp) :: half
    integer :: j

    allocate(laws(2 * this % panels))
    do j = 1, this % panels
       half    = 0.5_dp * (this % edges(j + 1) - this % edges(j))
       tent    = (1.0_dp / half**2) * max(0.0_dp, half - max(0.0_dp, radius - this % middles(j)) &
            &                                  - max(0.0_dp, this % middles(j) - radius))
       laws(j) = this % circulation(k, j) - integral(tent * bound, over=omega % space())
    end do
    do j = 1, this % panels
       laws(this % panels + j) = this % inflow(k, j)
    end do

  end function blade_laws

  !===================================================================!
  ! Returns the sheet's laws in the order of its unknowns: the zero
  ! shares of the panels' circulations, the shares of the stations'
  ! inflows, of the other blades' bound vortices and of the trailed
  ! vortices over the sheet, and the transport of each wake's
  ! circulation along the age
  !===================================================================!

  function sheet_laws(this) result(laws)

    class(prescribed_wake), intent(inout) :: this
    type(continuous_field), allocatable   :: laws(:)

    type(continuous_field) :: t, s, phi, slope, zero, terms, integrand, inner, outer
    integer :: k, i, l, j, p, n

    t     = this % sheet % coordinate('t')
    s     = this % sheet % coordinate('x')
    phi   = this % age_of(s)
    slope = this % stretch(s)
    zero  = continuous_field(this % sheet, [0.0_dp])
    p    = this % panels
    n    = this % blades * p
    allocate(laws(3 * n))

    ! the panels' circulations: their laws are the blades'
    do k = 1, n
       laws(k) = zero
    end do

    ! the stations' inflows: the other blades' bound vortices, terms of
    ! time, and the trailed vortices, an integral over the age
    do k = 1, this % blades
       do i = 1, p
          terms = zero
          do l = 1, this % blades
             if (l == k) cycle
             do j = 1, p
                terms = terms + this % bound_value(k, i, l, j) * this % pulled_circulation(l, j)
             end do
          end do
          integrand = zero
          do l = 1, this % blades
             inner = this % trailed_kernel(k, i, l, 0, t, phi)
             do j = 1, p
                outer     = this % trailed_kernel(k, i, l, j, t, phi)
                integrand = integrand + (outer - inner) * this % strength(l, j)
                inner     = outer
             end do
          end do
          laws(n + (k - 1) * p + i) = (-1.0_dp) * terms - integral(slope * integrand, over=this % sheet % space())
       end do
    end do

    ! the wakes' circulations travel with the age at the rotor's speed,
    ! the transport times phi'(s)
    do k = 1, this % blades
       do j = 1, p
          laws(2 * n + (k - 1) * p + j) = slope * this % strength(k, j) % derivative([t]) &
               & + this % speed * this % strength(k, j) % derivative([s])
       end do
    end do

  end function sheet_laws

  !===================================================================!
  ! Returns the conditions at the sheet's edge s = 0: each wake's
  ! circulation is its panel's
  !===================================================================!

  function edge_laws(this) result(laws)

    class(prescribed_wake), intent(in)  :: this
    type(continuous_field), allocatable :: laws(:)

    integer :: k, j

    allocate(laws(this % blades * this % panels))
    do k = 1, this % blades
       do j = 1, this % panels
          laws((k - 1) * this % panels + j) = this % strength(k, j) - this % pulled_circulation(k, j)
       end do
    end do

  end function edge_laws

  !===================================================================!
  ! Returns the conditions at t = 0: each wake's circulation is its
  ! panel's of that instant at every age
  !===================================================================!

  function start_laws(this) result(laws)

    class(prescribed_wake), intent(in)  :: this
    type(continuous_field), allocatable :: laws(:)

    laws = this % edge_laws()

  end function start_laws

  !===================================================================!
  ! Returns blade k's inflow along its span, a field of its manifold:
  ! the stations' inflows, linear in the radius between the stations
  ! and constant beyond the first and the last, as the positive parts
  ! of the radius less each station's
  !===================================================================!

  function inflow_along(this, k, radius) result(f)

    class(prescribed_wake), intent(in) :: this
    integer               , intent(in) :: k
    type(continuous_field), intent(in) :: radius
    type(continuous_field)             :: f

    type(continuous_field) :: slope, before
    integer :: i, p

    p = this % panels
    f = this % inflow(k, 1)
    if (p == 1) return
    before = (this % inflow(k, 2) - this % inflow(k, 1)) / (this % middles(2) - this % middles(1))
    f = f + before * max(0.0_dp, radius - this % middles(1))
    do i = 2, p
       if (i < p) then
          slope = (this % inflow(k, i + 1) - this % inflow(k, i)) / (this % middles(i + 1) - this % middles(i))
          f      = f + (slope - before) * max(0.0_dp, radius - this % middles(i))
          before = slope
       else
          f = f - before * max(0.0_dp, radius - this % middles(i))
       end if
    end do

  end function inflow_along

  !===================================================================!
  ! Returns the kernel K of the inflow at station i of blade k that a
  ! unit of circulation trailed from boundary b of blade l induces per
  ! radian of age, a field of the sheet's time t and age phi
  !===================================================================!

  function trailed_kernel(this, k, i, l, b, t, phi) result(f)

    class(prescribed_wake), intent(in) :: this
    integer               , intent(in) :: k, i, l, b
    type(continuous_field), intent(in) :: t, phi
    type(continuous_field)             :: f

    type(continuous_field) :: psi_k, psi_s, ex, ey, ez, lx, ly, lz, rx, ry, rz, cz, rr, ll, lr, hh, core
    real(dp) :: cb, sb, r_b, r_i, delta

    cb    = cos(this % precone)
    sb    = sin(this % precone)
    r_b   = this % edges(b + 1)
    r_i   = this % middles(i)
    delta = 1.0e-4_dp

    ! the station's point and the vortex's point and tangent
    psi_k = this % speed * t + 2.0_dp * pi * (k - 1) / this % blades
    psi_s = this % speed * t - phi + 2.0_dp * pi * (l - 1) / this % blades
    ex = (r_b * cb) * cos(psi_s) + (this % tip * this % mu_x) * phi
    ey = (r_b * cb) * sin(psi_s)
    ez = r_b * sb - this % tip * this % fall(r_b * cb / this % tip, psi_s, phi)
    lx = (r_b * cb) * sin(psi_s) + this % tip * this % mu_x
    ly = (-r_b * cb) * cos(psi_s)
    lz = (1.0_dp / (2.0_dp * delta)) * this % tip &
         & * (this % fall(r_b * cb / this % tip, psi_s + delta, phi - delta) &
         &  - this % fall(r_b * cb / this % tip, psi_s - delta, phi + delta))

    ! Biot and Savart's speed down the shaft, Vatistas's core
    rx = (r_i * cb) * cos(psi_k) - ex
    ry = (r_i * cb) * sin(psi_k) - ey
    rz = r_i * sb - ez
    cz = lx * ry - ly * rx
    rr = rx * rx + ry * ry + rz * rz
    ll = lx * lx + ly * ly + lz * lz
    lr = lx * rx + ly * ry + lz * rz
    hh = rr - lr * lr / ll
    core = this % released(b + 1)**2 + this % growth * phi
    f = (-1.0_dp / (4.0_dp * pi * this % speed * this % tip)) * cz * hh / (rr * sqrt(rr) * sqrt(core * core + hh * hh))

  end function trailed_kernel

  !===================================================================!
  ! Returns the age phi(s) = Phi (s + c s^2) / (1 + c) of the sheet's
  ! coordinate s, a field of the sheet
  !===================================================================!

  function age_of(this, s) result(phi)

    class(prescribed_wake), intent(in) :: this
    type(continuous_field), intent(in) :: s
    type(continuous_field)             :: phi

    phi = (this % age / (1.0_dp + this % grading)) * (s + this % grading * s * s)

  end function age_of

  !===================================================================!
  ! Returns phi'(s) = Phi (1 + 2 c s) / (1 + c), the age's derivative
  ! along the sheet's coordinate
  !===================================================================!

  function stretch(this, s) result(slope)

    class(prescribed_wake), intent(in) :: this
    type(continuous_field), intent(in) :: s
    type(continuous_field)             :: slope

    slope = (this % age / (1.0_dp + this % grading)) * (1.0_dp + (2.0_dp * this % grading) * s)

  end function stretch

  !===================================================================!
  ! Returns the arguments given, with the manifold's design coordinates
  ! after them when it has them
  !===================================================================!

  function with_design(omega, given) result(arguments)

    type(continuous_manifold), intent(in)  :: omega
    type(continuous_field)   , intent(in)  :: given(:)
    type(continuous_field), allocatable    :: arguments(:)

    integer :: k

    arguments = given
    if (omega % with_design) then
       do k = 1, size(omega % design_parameter)
          arguments = [arguments, omega % coordinate(trim(omega % design_parameter(k) % name))]
       end do
    end if

  end function with_design

  !===================================================================!
  ! Returns the fall over R of the vortex point of age phi released at
  ! the azimuth psi_s from the radius rho over R in the hub's plane:
  ! the integral over the age of Beddoes's rate along its own path, x
  ! = rho cos psi_s + mu_x phi and y = rho sin psi_s; over the disc the
  ! rate is linear in the age, and behind the disc, from the age at
  ! which x reaches sqrt(1 - y^2), constant
  !===================================================================!

  function fall(this, rho, psi_s, phi) result(f)

    class(prescribed_wake), intent(in) :: this
    real(dp)              , intent(in) :: rho
    type(continuous_field), intent(in) :: psi_s, phi
    type(continuous_field)             :: f

    type(continuous_field) :: x0, y0, y3, rate, exit_age, behind, inside
    real(dp) :: e

    e    = 0.5_dp * this % skew
    x0   = rho * cos(psi_s)
    y0   = max(0.0_dp, rho * sin(psi_s)) + max(0.0_dp, (-rho) * sin(psi_s))
    y3   = y0 * y0 * y0
    rate = this % lambda_0 * (1.0_dp + e * x0 - e * y3) - this % mu_z
    if (this % mu_x > 0.0_dp) then
       exit_age = (1.0_dp / this % mu_x) * (sqrt(max(1.0e-6_dp, 1.0_dp - y0 * y0)) - x0)
       behind   = max(0.0_dp, phi - exit_age)
       inside   = phi - behind
       f = rate * inside + (0.5_dp * this % lambda_0 * e * this % mu_x) * inside * inside &
            & + (2.0_dp * this % lambda_0 * (1.0_dp - e * y3) - this % mu_z) * behind
    else
       f = rate * phi
    end if

  end function fall

  !===================================================================!
  ! Returns the kernel's value at the time t and the age phi, the same
  ! statement in numbers, for checks
  !===================================================================!

  real(dp) function trailed_value(this, k, i, l, b, t, phi)

    class(prescribed_wake), intent(in) :: this
    integer               , intent(in) :: k, i, l, b
    real(dp)              , intent(in) :: t, phi

    real(dp) :: p(3), e(3), e_plus(3), e_minus(3), tangent(3), rho(3), c(3), hh, core, delta

    delta   = 1.0e-5_dp
    p       = this % station(k, i, t)
    e       = this % vortex_point(l, b, t, phi)
    e_plus  = this % vortex_point(l, b, t, phi + delta)
    e_minus = this % vortex_point(l, b, t, phi - delta)
    tangent = (e_plus - e_minus) / (2.0_dp * delta)
    rho     = p - e
    c       = [tangent(2) * rho(3) - tangent(3) * rho(2), tangent(3) * rho(1) - tangent(1) * rho(3), &
         &     tangent(1) * rho(2) - tangent(2) * rho(1)]
    hh      = dot_product(c, c) / dot_product(tangent, tangent)
    core    = this % released(b + 1)**2 + this % growth * phi
    trailed_value = -c(3) * hh / (4.0_dp * pi * this % speed * this % tip * norm2(rho)**3 * sqrt(core**2 + hh**2))

  end function trailed_value

  !===================================================================!
  ! Returns the inflow at station i of blade k that a unit of
  ! circulation bound along panel j of blade l induces, a straight
  ! vortex from r_(j-1) to r_j outward with a core of 5 per cent of the
  ! chord (Vatistas, n = 2); without flapping, a number
  !===================================================================!

  real(dp) function bound_value(this, k, i, l, j)

    class(prescribed_wake), intent(in) :: this
    integer               , intent(in) :: k, i, l, j

    real(dp) :: p(3), a(3), b(3), r0(3), r1(3), r2(3), c(3), along, hh, core, psi

    p   = this % station(k, i, 0.0_dp)
    psi = 2.0_dp * pi * (l - 1) / this % blades
    a   = this % edges(j) * [cos(this % precone) * cos(psi), cos(this % precone) * sin(psi), sin(this % precone)]
    b   = this % edges(j + 1) * [cos(this % precone) * cos(psi), cos(this % precone) * sin(psi), sin(this % precone)]
    r0  = b - a
    r1  = p - a
    r2  = p - b
    c   = [r1(2) * r2(3) - r1(3) * r2(2), r1(3) * r2(1) - r1(1) * r2(3), r1(1) * r2(2) - r1(2) * r2(1)]
    along = dot_product(r0, r1) / norm2(r1) - dot_product(r0, r2) / norm2(r2)
    hh    = dot_product(c, c) / dot_product(r0, r0)
    core  = (0.05_dp * this % chord)**2
    bound_value = -c(3) * along / (4.0_dp * pi * this % speed * this % tip * dot_product(r0, r0) &
         & * sqrt(core**2 + hh**2))

  end function bound_value

  !===================================================================!
  ! Returns station i of blade k at the time t, in numbers
  !===================================================================!

  function station(this, k, i, t) result(p)

    class(prescribed_wake), intent(in) :: this
    integer               , intent(in) :: k, i
    real(dp)              , intent(in) :: t
    real(dp)                           :: p(3)

    real(dp) :: psi

    psi = this % speed * t + 2.0_dp * pi * (k - 1) / this % blades
    p   = this % middles(i) * [cos(this % precone) * cos(psi), cos(this % precone) * sin(psi), sin(this % precone)]

  end function station

  !===================================================================!
  ! Returns the point of age phi of the vortex trailed from boundary b
  ! of blade l at the time t, in numbers
  !===================================================================!

  function vortex_point(this, l, b, t, phi) result(e)

    class(prescribed_wake), intent(in) :: this
    integer               , intent(in) :: l, b
    real(dp)              , intent(in) :: t, phi
    real(dp)                           :: e(3)

    real(dp) :: psi_s, r_b, rho, x0, y0, rate, exit_age, inside, behind, f, ee

    r_b   = this % edges(b + 1)
    psi_s = this % speed * t - phi + 2.0_dp * pi * (l - 1) / this % blades
    rho   = r_b * cos(this % precone) / this % tip
    ee    = 0.5_dp * this % skew
    x0    = rho * cos(psi_s)
    y0    = abs(rho * sin(psi_s))
    rate  = this % lambda_0 * (1.0_dp + ee * x0 - ee * y0**3) - this % mu_z
    if (this % mu_x > 0.0_dp) then
       exit_age = (sqrt(max(1.0e-6_dp, 1.0_dp - y0**2)) - x0) / this % mu_x
       behind   = max(0.0_dp, phi - exit_age)
       inside   = phi - behind
       f = rate * inside + 0.5_dp * this % lambda_0 * ee * this % mu_x * inside**2 &
            & + (2.0_dp * this % lambda_0 * (1.0_dp - ee * y0**3) - this % mu_z) * behind
    else
       f = rate * phi
    end if
    e = [r_b * cos(this % precone) * cos(psi_s) + this % tip * this % mu_x * phi, &
         & r_b * cos(this % precone) * sin(psi_s), r_b * sin(this % precone) - this % tip * f]

  end function vortex_point

  !===================================================================!
  ! Returns a whole number as its numeral
  !===================================================================!

  function numeral(n) result(s)

    integer, intent(in)           :: n
    character(len=:), allocatable :: s

    character(len=12) :: buffer

    write(buffer, '(i0)') n
    s = trim(buffer)

  end function numeral

end module rotor_wake
