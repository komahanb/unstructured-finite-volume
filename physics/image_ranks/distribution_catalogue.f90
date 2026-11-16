!=====================================================================!
! The catalogue of the distribution Lagrangian: the objectives and the
! constraints on the manifold of an image, from which a scenario's
! Lagrangian is written
!
!      L_r = sum over objectives of int f + sum over constraints of lambda c
!
! An objective is a functional, J = int f over the image's manifold,
! and the catalogue states its integrand f. A constraint is a function
! on the manifold, c = 0 or c <= 0, and the catalogue states c, the
! images it restricts and the name of its multiplier. The uniform
! distribution is itself in the catalogue, its objective and its
! constraint; each scenario of a machine or a program adds others.
!
!      objective           f on image r
!      load_energy         n^2 / (2 c_r)
!      exchange_volume     alpha s_r, each cut
!      migration_cost      a (s_r - s_r^0)^2 / 2, each cut
!      phase_energy        beta (V(s_r) - V(s_(r-1)))^2 / (2 c_r)
!
!      constraint          c on image r                           multiplier
!      density_law         n - (s_r - s_(r-1)) = 0                lambda_r
!      pinned_cut          s_k - S = 0                            kappa
!      memory_capacity     M(s_r) - M(s_(r-1)) - M_r <= 0          mu_memory_r
!      undivided_body      s_(b-1) - B_1 <= 0, B_2 - s_b <= 0      mu_body_r
!      absent_image        s_a - s_(a-1) <= 0                      mu_absent_a
!
! Each entry is verified by its scenario in rank_distribution, whose
! cuts equal the closed form of the conditions of Karush, Kuhn and
! Tucker. Each describes itself, the text a telemetry layer exposes,
! and reports the quantity it states.
!=====================================================================!

module distribution_catalogue

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold
  use operation_field     , only : continuous_field, discrete_field, sqrt
  use operation_field     , only : operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian, only : continuous_residual

  implicit none

  private
  public :: ranked_image, objective, constraint, any_objective, any_constraint
  public :: load_energy, exchange_volume, migration_cost, phase_energy
  public :: density_law, pinned_cut, memory_capacity, undivided_body, absent_image

  !-------------------------------------------------------------------!
  ! Image r of P: its manifold [r - 1, r], its speed c_r, its density
  ! n, the cuts as fields of its design, and N, the degrees of freedom
  ! in all
  !-------------------------------------------------------------------!

  type :: ranked_image
     integer                             :: r     = 0
     integer                             :: P     = 0
     real(dp)                            :: total = 0.0_dp
     real(dp)                            :: speed = 1.0_dp
     type(continuous_manifold)           :: omega
     type(continuous_field)              :: density
     type(continuous_field), allocatable :: s(:)
   contains
     procedure :: load
     procedure :: named
  end type ranked_image

  !-------------------------------------------------------------------!
  ! An objective, the functional J = int f over the image's manifold
  !-------------------------------------------------------------------!

  type, abstract :: objective
   contains
     procedure(objective_integrand)  , deferred :: integrand
     procedure(objective_description), deferred :: description
     procedure                                  :: report => objective_report
  end type objective

  !-------------------------------------------------------------------!
  ! A constraint, the function c = 0 or c <= 0 on the image's manifold,
  ! paired in the Lagrangian with its multiplier
  !-------------------------------------------------------------------!

  type, abstract :: constraint
   contains
     procedure(constraint_restricts) , deferred :: restricts
     procedure(constraint_residual)  , deferred :: residual
     procedure(constraint_multiplier), deferred :: multiplier
     procedure(constraint_description), deferred :: description
     procedure                                  :: started
     procedure                                  :: report => constraint_report
  end type constraint

  abstract interface

     ! the integrand f of the objective on the image
     function objective_integrand(this, image) result(f)
       import :: objective, ranked_image, continuous_field
       class(objective)  , intent(in) :: this
       type(ranked_image), intent(in) :: image
       type(continuous_field)         :: f
     end function objective_integrand

     ! the objective and its data, as text
     function objective_description(this) result(text)
       import :: objective
       class(objective), intent(in)  :: this
       character(len=:), allocatable :: text
     end function objective_description

     ! whether the constraint restricts the image
     logical function constraint_restricts(this, image)
       import :: constraint, ranked_image
       class(constraint) , intent(in) :: this
       type(ranked_image), intent(in) :: image
     end function constraint_restricts

     ! the function c of the constraint on the image
     function constraint_residual(this, image) result(c)
       import :: constraint, ranked_image, continuous_residual
       class(constraint) , intent(in) :: this
       type(ranked_image), intent(in) :: image
       type(continuous_residual)      :: c
     end function constraint_residual

     ! the name of its multiplier on the image
     function constraint_multiplier(this, image) result(text)
       import :: constraint, ranked_image
       class(constraint) , intent(in) :: this
       type(ranked_image), intent(in) :: image
       character(len=:), allocatable  :: text
     end function constraint_multiplier

     ! the constraint and its data, as text
     function constraint_description(this) result(text)
       import :: constraint
       class(constraint), intent(in) :: this
       character(len=:), allocatable :: text
     end function constraint_description

  end interface

  ! any objective, and any constraint, of a scenario's list: the
  ! entries of a list are of different types
  type :: any_objective
     class(objective), allocatable :: entry
  end type any_objective

  type :: any_constraint
     class(constraint), allocatable :: entry
  end type any_constraint

  !-------------------------------------------------------------------!
  ! The objectives
  !-------------------------------------------------------------------!

  ! the energy of the load, n^2 / (2 c_r): its least value makes the
  ! time of every image the same
  type, extends(objective) :: load_energy
   contains
     procedure :: integrand   => energy_integrand
     procedure :: description => energy_description
  end type load_energy

  ! the values exchanged at each cut, alpha s_r
  type, extends(objective) :: exchange_volume
     real(dp) :: alpha = 0.0_dp
   contains
     procedure :: integrand   => exchange_integrand
     procedure :: description => exchange_description
  end type exchange_volume

  ! the degrees of freedom moved from the cuts before, a (s_r - s_r^0)^2 / 2
  type, extends(objective) :: migration_cost
     real(dp)              :: moved = 0.0_dp
     real(dp), allocatable :: before(:)
   contains
     procedure :: integrand   => migration_integrand
     procedure :: description => migration_description
  end type migration_cost

  ! the energy of a second phase of other work V, beta V^2 / (2 c_r)
  type, extends(objective) :: phase_energy
     real(dp)              :: beta = 0.0_dp
     real(dp), allocatable :: work(:)   ! its work per degree of freedom, by body
     real(dp), allocatable :: ends(:)   ! the bodies' ends, in degrees of freedom
   contains
     procedure :: integrand   => phase_integrand
     procedure :: description => phase_description
     procedure :: report      => phase_report
  end type phase_energy

  !-------------------------------------------------------------------!
  ! The constraints
  !-------------------------------------------------------------------!

  ! the density of the image its load: n - (s_r - s_(r-1)) = 0
  type, extends(constraint) :: density_law
   contains
     procedure :: restricts   => law_restricts
     procedure :: residual    => law_residual
     procedure :: multiplier  => law_multiplier
     procedure :: description => law_description
  end type density_law

  ! a cut pinned at a value: s_k - S = 0
  type, extends(constraint) :: pinned_cut
     integer  :: cut = 1
     real(dp) :: at  = 0.0_dp
   contains
     procedure :: restricts   => pin_restricts
     procedure :: residual    => pin_residual
     procedure :: multiplier  => pin_multiplier
     procedure :: description => pin_description
     procedure :: started     => pin_started
     procedure :: report      => pin_report
  end type pinned_cut

  ! the memory of each image at most its capacity: M(s_r) - M(s_(r-1))
  ! - M_r <= 0, M the cumulative memory, piecewise along the bodies
  type, extends(constraint) :: memory_capacity
     real(dp), allocatable :: capacity(:)   ! M_r
     real(dp), allocatable :: density(:)    ! memory per degree of freedom, by body
     real(dp), allocatable :: ends(:)
   contains
     procedure :: restricts   => memory_restricts
     procedure :: residual    => memory_residual
     procedure :: multiplier  => memory_multiplier
     procedure :: description => memory_description
     procedure :: report      => memory_report
  end type memory_capacity

  ! a body undivided on image b: its ends B_1 and B_2 within [s_(b-1), s_b]
  type, extends(constraint) :: undivided_body
     integer  :: image = 1
     real(dp) :: first = 0.0_dp
     real(dp) :: last  = 0.0_dp
   contains
     procedure :: restricts   => body_restricts
     procedure :: residual    => body_residual
     procedure :: multiplier  => body_multiplier
     procedure :: description => body_description
  end type undivided_body

  ! an image without capacity: its load at most zero
  type, extends(constraint) :: absent_image
     integer :: image = 1
   contains
     procedure :: restricts   => absent_restricts
     procedure :: residual    => absent_residual
     procedure :: multiplier  => absent_multiplier
     procedure :: description => absent_description
  end type absent_image

contains

  !===================================================================!
  ! The image: its load s_r - s_(r-1), with s_0 = 0 and s_P = N, and
  ! the name of a multiplier on it
  !===================================================================!

  function load(this) result(d)

    class(ranked_image), intent(in) :: this
    type(continuous_field)          :: d

    if (this % r == 1) then
       d = this % s(1) - 0.0_dp
    else if (this % r == this % P) then
       d = this % total - this % s(this % P - 1)
    else
       d = this % s(this % r) - this % s(this % r - 1)
    end if

  end function load

  function named(this, prefix) result(text)
    class(ranked_image), intent(in) :: this
    character(len=*)   , intent(in) :: prefix
    character(len=:), allocatable   :: text
    character(len=12)               :: digits
    write(digits, '(i0)') this % r
    text = prefix // '_' // trim(digits)
  end function named

  !===================================================================!
  ! The defaults: the start of the design unchanged, and nothing to
  ! report beyond the cuts
  !===================================================================!

  subroutine objective_report(this, cut, speeds, solution)
    class(objective)    , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:), speeds(:)
    type(discrete_field), intent(in) :: solution
  end subroutine objective_report

  subroutine constraint_report(this, cut, speeds, solution)
    class(constraint)   , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:), speeds(:)
    type(discrete_field), intent(in) :: solution
  end subroutine constraint_report

  subroutine started(this, start)
    class(constraint), intent(in)    :: this
    real(dp)         , intent(inout) :: start(:)
  end subroutine started

  !===================================================================!
  ! The energy of the load
  !===================================================================!

  function energy_integrand(this, image) result(f)
    class(load_energy), intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_field)         :: f
    f = image % density * image % density / (2.0_dp * image % speed)
  end function energy_integrand

  function energy_description(this) result(text)
    class(load_energy), intent(in) :: this
    character(len=:), allocatable  :: text
    text = 'load energy, n^2 / (2 c_r)'
  end function energy_description

  !===================================================================!
  ! The volume exchanged: alpha s_r on the image below each cut, zero
  ! on the last
  !===================================================================!

  function exchange_integrand(this, image) result(f)
    class(exchange_volume), intent(in) :: this
    type(ranked_image)    , intent(in) :: image
    type(continuous_field)             :: f
    if (image % r < image % P) then
       f = this % alpha * image % s(image % r)
    else
       f = 0.0_dp * image % s(1)
    end if
  end function exchange_integrand

  function exchange_description(this) result(text)
    class(exchange_volume), intent(in) :: this
    character(len=:), allocatable      :: text
    character(len=48)                  :: line
    write(line, '(a,f0.4)') 'exchange volume, alpha s_r, alpha = ', this % alpha
    text = trim(line)
  end function exchange_description

  !===================================================================!
  ! The cost of migration: a (s_r - s_r^0)^2 / 2 on the image below
  ! each cut, zero on the last
  !===================================================================!

  function migration_integrand(this, image) result(f)
    class(migration_cost), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    type(continuous_field)            :: f
    integer                           :: r
    r = image % r
    if (r < image % P) then
       f = this % moved * (image % s(r) - this % before(r)) * (image % s(r) - this % before(r)) / 2.0_dp
    else
       f = 0.0_dp * image % s(1)
    end if
  end function migration_integrand

  function migration_description(this) result(text)
    class(migration_cost), intent(in) :: this
    character(len=:), allocatable     :: text
    character(len=96)                 :: line
    write(line, '(a,f0.4,a,*(f0.1,1x))') 'migration cost, a = ', this % moved, ' from ', this % before
    text = trim(line)
  end function migration_description

  !===================================================================!
  ! The energy of a second phase, and each image's work at the cuts
  ! found
  !===================================================================!

  function phase_integrand(this, image) result(f)
    class(phase_energy), intent(in) :: this
    type(ranked_image) , intent(in) :: image
    type(continuous_field)          :: f
    type(continuous_field)          :: V
    V = difference(image, this % work, this % ends)
    f = this % beta * V * V / (2.0_dp * image % speed)
  end function phase_integrand

  function phase_description(this) result(text)
    class(phase_energy), intent(in) :: this
    character(len=:), allocatable   :: text
    character(len=48)               :: line
    write(line, '(a,f0.4)') 'phase energy, beta = ', this % beta
    text = trim(line)
  end function phase_description

  subroutine phase_report(this, cut, speeds, solution)
    class(phase_energy) , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:), speeds(:)
    type(discrete_field), intent(in) :: solution
    integer                          :: r
    write(*,'(a,*(f10.4))') '   second-phase work         ', &
         & [(cumulative(cut(r), this % work, this % ends) - cumulative(cut(r - 1), this % work, this % ends), &
         &   r = 1, size(speeds))]
  end subroutine phase_report

  !===================================================================!
  ! The density law, on every image
  !===================================================================!

  logical function law_restricts(this, image)
    class(density_law), intent(in) :: this
    type(ranked_image), intent(in) :: image
    law_restricts = .true.
  end function law_restricts

  function law_residual(this, image) result(c)
    class(density_law), intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_residual)      :: c
    c = continuous_residual(image % omega, [image % density - image % load()])
  end function law_residual

  function law_multiplier(this, image) result(text)
    class(density_law), intent(in) :: this
    type(ranked_image), intent(in) :: image
    character(len=:), allocatable  :: text
    text = image % named('lambda')
  end function law_multiplier

  function law_description(this) result(text)
    class(density_law), intent(in) :: this
    character(len=:), allocatable  :: text
    text = 'density law, n - (s_r - s_(r-1)) = 0'
  end function law_description

  !===================================================================!
  ! A pinned cut: the one design is shared, so its pin is stated once,
  ! on the first image; the design started at it; kappa against its
  ! closed form -dE/ds_k, the difference of the times on either side
  !===================================================================!

  logical function pin_restricts(this, image)
    class(pinned_cut) , intent(in) :: this
    type(ranked_image), intent(in) :: image
    pin_restricts = image % r == 1
  end function pin_restricts

  function pin_residual(this, image) result(c)
    class(pinned_cut) , intent(in) :: this
    type(ranked_image), intent(in) :: image
    type(continuous_residual)      :: c
    c = continuous_residual(image % omega % design(), [image % s(this % cut) - this % at])
  end function pin_residual

  function pin_multiplier(this, image) result(text)
    class(pinned_cut) , intent(in) :: this
    type(ranked_image), intent(in) :: image
    character(len=:), allocatable  :: text
    text = 'kappa'
  end function pin_multiplier

  function pin_description(this) result(text)
    class(pinned_cut), intent(in) :: this
    character(len=:), allocatable :: text
    character(len=48)             :: line
    write(line, '(a,i0,a,f0.4)') 'pinned cut, s_', this % cut, ' = ', this % at
    text = trim(line)
  end function pin_description

  subroutine pin_started(this, start)
    class(pinned_cut), intent(in)    :: this
    real(dp)         , intent(inout) :: start(:)
    start(this % cut) = this % at
  end subroutine pin_started

  subroutine pin_report(this, cut, speeds, solution)
    class(pinned_cut)   , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:), speeds(:)
    type(discrete_field), intent(in) :: solution
    type(discrete_field)             :: chosen
    integer                          :: k
    k      = this % cut
    chosen = solution % fields(['kappa'])
    write(*,'(a,f10.4,a,f10.4)') '   kappa ', chosen % value(1, 1), ', its closed form ', &
         & -((cut(k) - cut(k - 1)) / speeds(k) - (cut(k + 1) - cut(k)) / speeds(k + 1))
  end subroutine pin_report

  !===================================================================!
  ! The memory capacity, on every image, and each image's memory at
  ! the cuts found
  !===================================================================!

  logical function memory_restricts(this, image)
    class(memory_capacity), intent(in) :: this
    type(ranked_image)    , intent(in) :: image
    memory_restricts = .true.
  end function memory_restricts

  function memory_residual(this, image) result(c)
    class(memory_capacity), intent(in) :: this
    type(ranked_image)    , intent(in) :: image
    type(continuous_residual)          :: c
    c = continuous_residual(image % omega % design(), &
         &                  [difference(image, this % density, this % ends) - this % capacity(image % r)], &
         &                  inequality=.true.)
  end function memory_residual

  function memory_multiplier(this, image) result(text)
    class(memory_capacity), intent(in) :: this
    type(ranked_image)    , intent(in) :: image
    character(len=:), allocatable      :: text
    text = image % named('mu_memory')
  end function memory_multiplier

  function memory_description(this) result(text)
    class(memory_capacity), intent(in) :: this
    character(len=:), allocatable      :: text
    character(len=64)                  :: line
    write(line, '(a,es10.3)') 'memory capacity, M(s_r) - M(s_(r-1)) <= ', minval(this % capacity)
    text = trim(line)
  end function memory_description

  subroutine memory_report(this, cut, speeds, solution)
    class(memory_capacity), intent(in) :: this
    real(dp)              , intent(in) :: cut(0:), speeds(:)
    type(discrete_field)  , intent(in) :: solution
    integer                            :: r
    write(*,'(a,*(es10.3))') '   memory                    ', &
         & [(cumulative(cut(r), this % density, this % ends) - cumulative(cut(r - 1), this % density, this % ends), &
         &   r = 1, size(speeds))]
  end subroutine memory_report

  !===================================================================!
  ! An undivided body on image b: the cut below it at most its first
  ! end, on image b - 1, and the cut above it at least its last, on
  ! image b
  !===================================================================!

  logical function body_restricts(this, image)
    class(undivided_body), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    body_restricts = image % r == this % image - 1 .or. (image % r == this % image .and. this % image < image % P)
  end function body_restricts

  function body_residual(this, image) result(c)
    class(undivided_body), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    type(continuous_residual)         :: c
    integer                           :: b
    b = this % image
    if (image % r == b - 1) then
       c = continuous_residual(image % omega % design(), [image % s(b - 1) - this % first], inequality=.true.)
    else
       c = continuous_residual(image % omega % design(), [this % last - image % s(b)], inequality=.true.)
    end if
  end function body_residual

  function body_multiplier(this, image) result(text)
    class(undivided_body), intent(in) :: this
    type(ranked_image)   , intent(in) :: image
    character(len=:), allocatable     :: text
    text = image % named('mu_body')
  end function body_multiplier

  function body_description(this) result(text)
    class(undivided_body), intent(in) :: this
    character(len=:), allocatable     :: text
    character(len=64)                 :: line
    write(line, '(a,f0.1,a,f0.1,a,i0)') 'undivided body, [', this % first, ', ', this % last, '] on image ', &
         & this % image
    text = trim(line)
  end function body_description

  !===================================================================!
  ! An absent image: its load at most zero
  !===================================================================!

  logical function absent_restricts(this, image)
    class(absent_image), intent(in) :: this
    type(ranked_image) , intent(in) :: image
    absent_restricts = image % r == this % image
  end function absent_restricts

  function absent_residual(this, image) result(c)
    class(absent_image), intent(in) :: this
    type(ranked_image) , intent(in) :: image
    type(continuous_residual)       :: c
    c = continuous_residual(image % omega % design(), [image % load()], inequality=.true.)
  end function absent_residual

  function absent_multiplier(this, image) result(text)
    class(absent_image), intent(in) :: this
    type(ranked_image) , intent(in) :: image
    character(len=:), allocatable   :: text
    text = image % named('mu_absent')
  end function absent_multiplier

  function absent_description(this) result(text)
    class(absent_image), intent(in) :: this
    character(len=:), allocatable   :: text
    character(len=32)               :: line
    write(line, '(a,i0)') 'absent image, ', this % image
    text = trim(line)
  end function absent_description

  !===================================================================!
  ! Returns the quantity of a density per degree of freedom that image
  ! r holds, X(s_r) - X(s_(r-1)), as a field of the cuts
  !===================================================================!

  function difference(image, density, ends) result(d)

    type(ranked_image), intent(in) :: image
    real(dp)          , intent(in) :: density(:), ends(:)
    type(continuous_field)         :: d

    integer :: r

    r = image % r
    if (r == 1) then
       d = accumulated(image % s(1), density, ends)
    else if (r == image % P) then
       d = cumulative(image % total, density, ends) - accumulated(image % s(r - 1), density, ends)
    else
       d = accumulated(image % s(r), density, ends) - accumulated(image % s(r - 1), density, ends)
    end if

  end function difference

  !===================================================================!
  ! Returns X(z), the quantity on the first z degrees of freedom, as a
  ! field of a cut z and as a number of a count. The density changes
  ! at the ends of the bodies, each change entering by the ramp
  ! (t + |t|) / 2 of the distance past its end
  !===================================================================!

  function accumulated(z, density, ends) result(X)

    type(continuous_field), intent(in) :: z
    real(dp)              , intent(in) :: density(:), ends(:)
    type(continuous_field)             :: X

    integer :: k

    X = density(1) * z
    do k = 1, size(ends)
       X = X + (density(k + 1) - density(k)) * ramp(z - ends(k))
    end do

  end function accumulated

  function ramp(t) result(h)
    type(continuous_field), intent(in) :: t
    type(continuous_field)             :: h
    h = (t + sqrt(t * t)) / 2.0_dp
  end function ramp

  pure real(dp) function cumulative(z, density, ends)
    real(dp), intent(in) :: z, density(:), ends(:)
    integer              :: k
    cumulative = density(1) * z
    do k = 1, size(ends)
       cumulative = cumulative + (density(k + 1) - density(k)) * max(0.0_dp, z - ends(k))
    end do
  end function cumulative

end module distribution_catalogue
