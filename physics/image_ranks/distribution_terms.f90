!=====================================================================!
! The terms of the distribution Lagrangian. Each type is the model of
! one scenario of a parallel machine or program, and its one method,
! impose, adds the model's term to the Lagrangian of an image: a term
! of Euler's scalar, the integrand, or a law paired with its
! multiplier. A scenario is a list of terms, so that the Lagrangian
! is configured by naming its models, never by a branch in the
! program that minimizes it.
!
!      type            term on image r                         multiplier
!      preference      s_k - S = 0                             kappa
!      memory_cap      M(s_r) - M(s_(r-1)) - M_r <= 0           mu_memory_r
!      whole_body      s_(b-1) - B_1 <= 0, B_2 - s_b <= 0       mu_body_r
!      absent_image    s_a - s_(a-1) <= 0                       mu_absent_a
!      exchange        alpha s_r, each cut                     -
!      migration       a (s_r - s_r^0)^2 / 2, each cut         -
!      second_phase    beta (V(s_r) - V(s_(r-1)))^2 / 2 c_r    -
!
! Each type is verified by its scenario in rank_distribution, whose
! cuts equal the closed form of the conditions of Karush, Kuhn and
! Tucker. Each also describes itself, the text a telemetry layer
! exposes, and reports the quantity its law bounds.
!=====================================================================!

module distribution_terms

  use util_precision      , only : dp
  use operation_manifold  , only : continuous_manifold
  use operation_field     , only : continuous_field, discrete_field, sqrt
  use operation_field     , only : operator(+), operator(-), operator(*), operator(/)
  use operation_lagrangian, only : continuous_residual, continuous_lagrangian, operator(+), operator(*)

  implicit none

  private
  public :: ranked_image, distribution_term, term_entry
  public :: preference, memory_cap, whole_body, absent_image, exchange, migration, second_phase
  public :: cumulative

  !-------------------------------------------------------------------!
  ! Image r of P: its manifold [r - 1, r], its speed c_r, the cuts as
  ! fields of its design, and N, the degrees of freedom in all
  !-------------------------------------------------------------------!

  type :: ranked_image
     integer                             :: r     = 0
     integer                             :: P     = 0
     real(dp)                            :: total = 0.0_dp
     real(dp)                            :: speed = 1.0_dp
     type(continuous_manifold)           :: omega
     type(continuous_field), allocatable :: s(:)
   contains
     procedure :: load
     procedure :: named
  end type ranked_image

  !-------------------------------------------------------------------!
  ! A term of the distribution Lagrangian, the model of one scenario
  !-------------------------------------------------------------------!

  type, abstract :: distribution_term
   contains
     procedure(imposed)  , deferred :: impose
     procedure(described), deferred :: description
     procedure                      :: started
     procedure                      :: report
  end type distribution_term

  abstract interface

     ! adds the term to the integrand or the laws of the image
     subroutine imposed(this, image, integrand, L)
       import :: distribution_term, ranked_image, continuous_field, continuous_lagrangian
       class(distribution_term)   , intent(in)    :: this
       type(ranked_image)         , intent(in)    :: image
       type(continuous_field)     , intent(inout) :: integrand
       type(continuous_lagrangian), intent(inout) :: L
     end subroutine imposed

     ! the model and its data, as text
     function described(this) result(text)
       import :: distribution_term
       class(distribution_term), intent(in) :: this
       character(len=:), allocatable        :: text
     end function described

  end interface

  ! a term of a list: the terms of a scenario are of different types
  type :: term_entry
     class(distribution_term), allocatable :: term
  end type term_entry

  !-------------------------------------------------------------------!
  ! The models
  !-------------------------------------------------------------------!

  ! a cut pinned at a value: s_k = S
  type, extends(distribution_term) :: preference
     integer  :: cut = 1
     real(dp) :: at  = 0.0_dp
   contains
     procedure :: impose      => preference_impose
     procedure :: description => preference_description
     procedure :: started     => preference_started
     procedure :: report      => preference_report
  end type preference

  ! the memory of each image at most its cap: M(s_r) - M(s_(r-1)) <= M_r,
  ! M the cumulative memory, piecewise along the bodies
  type, extends(distribution_term) :: memory_cap
     real(dp), allocatable :: caps(:)      ! M_r
     real(dp), allocatable :: density(:)   ! memory per degree of freedom, by body
     real(dp), allocatable :: ends(:)      ! the bodies' ends, in degrees of freedom
   contains
     procedure :: impose      => memory_impose
     procedure :: description => memory_description
     procedure :: report      => memory_report
  end type memory_cap

  ! a body whole on image b: its ends B_1 and B_2 within [s_(b-1), s_b]
  type, extends(distribution_term) :: whole_body
     integer  :: image = 1
     real(dp) :: first = 0.0_dp
     real(dp) :: last  = 0.0_dp
   contains
     procedure :: impose      => body_impose
     procedure :: description => body_description
  end type whole_body

  ! an image without capacity: its load at most zero
  type, extends(distribution_term) :: absent_image
     integer :: image = 1
   contains
     procedure :: impose      => absent_impose
     procedure :: description => absent_description
  end type absent_image

  ! the values exchanged at each cut, alpha s_r in the objective
  type, extends(distribution_term) :: exchange
     real(dp) :: alpha = 0.0_dp
   contains
     procedure :: impose      => exchange_impose
     procedure :: description => exchange_description
  end type exchange

  ! the degrees of freedom moved from the cuts before, a (s_r - s_r^0)^2 / 2
  type, extends(distribution_term) :: migration
     real(dp)              :: moved = 0.0_dp
     real(dp), allocatable :: before(:)
   contains
     procedure :: impose      => migration_impose
     procedure :: description => migration_description
  end type migration

  ! a second phase of other work V, beta (V(s_r) - V(s_(r-1)))^2 / 2 c_r
  type, extends(distribution_term) :: second_phase
     real(dp)              :: beta = 0.0_dp
     real(dp), allocatable :: work(:)   ! its work per degree of freedom, by body
     real(dp), allocatable :: ends(:)
   contains
     procedure :: impose      => phase_impose
     procedure :: description => phase_description
     procedure :: report      => phase_report
  end type second_phase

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
  ! The defaults of a term: the start of the design unchanged, and no
  ! quantity of its own to report
  !===================================================================!

  subroutine started(this, start)
    class(distribution_term), intent(in)    :: this
    real(dp)                , intent(inout) :: start(:)
  end subroutine started

  subroutine report(this, cut, speeds, solution)
    class(distribution_term), intent(in) :: this
    real(dp)                , intent(in) :: cut(0:), speeds(:)
    type(discrete_field)    , intent(in) :: solution
  end subroutine report

  !===================================================================!
  ! A preference: the pin on the first image, the design started at
  ! it, and kappa against its closed form -dE/ds_k
  !===================================================================!

  subroutine preference_impose(this, image, integrand, L)

    class(preference)          , intent(in)    :: this
    type(ranked_image)         , intent(in)    :: image
    type(continuous_field)     , intent(inout) :: integrand
    type(continuous_lagrangian), intent(inout) :: L

    type(continuous_residual) :: rule

    ! the one design is shared: its pin is stated once
    if (image % r /= 1) return
    rule = continuous_residual(image % omega % design(), [image % s(this % cut) - this % at])
    L    = L + rule % multiplier('kappa') * rule

  end subroutine preference_impose

  function preference_description(this) result(text)
    class(preference), intent(in) :: this
    character(len=:), allocatable :: text
    character(len=48)             :: line
    write(line, '(a,i0,a,f0.4)') 'preference, s_', this % cut, ' = ', this % at
    text = trim(line)
  end function preference_description

  subroutine preference_started(this, start)
    class(preference), intent(in)    :: this
    real(dp)         , intent(inout) :: start(:)
    start(this % cut) = this % at
  end subroutine preference_started

  subroutine preference_report(this, cut, speeds, solution)

    class(preference)   , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:), speeds(:)
    type(discrete_field), intent(in) :: solution

    type(discrete_field) :: chosen
    integer              :: k

    ! kappa = -dE/ds_k, the difference of the times on either side
    k      = this % cut
    chosen = solution % fields(['kappa'])
    write(*,'(a,f10.4,a,f10.4)') '   kappa ', chosen % value(1, 1), ', its closed form ', &
         & -((cut(k) - cut(k - 1)) / speeds(k) - (cut(k + 1) - cut(k)) / speeds(k + 1))

  end subroutine preference_report

  !===================================================================!
  ! A memory cap: the inequality on every image, and each image's
  ! memory at the cuts found
  !===================================================================!

  subroutine memory_impose(this, image, integrand, L)

    class(memory_cap)          , intent(in)    :: this
    type(ranked_image)         , intent(in)    :: image
    type(continuous_field)     , intent(inout) :: integrand
    type(continuous_lagrangian), intent(inout) :: L

    type(continuous_residual) :: rule

    rule = continuous_residual(image % omega % design(), &
         &                     [difference(image, this % density, this % ends) - this % caps(image % r)], &
         &                     inequality=.true.)
    L    = L + rule % multiplier(image % named('mu_memory')) * rule

  end subroutine memory_impose

  function memory_description(this) result(text)
    class(memory_cap), intent(in) :: this
    character(len=:), allocatable :: text
    character(len=64)             :: line
    write(line, '(a,es10.3)') 'memory cap, M(s_r) - M(s_(r-1)) <= ', minval(this % caps)
    text = trim(line)
  end function memory_description

  subroutine memory_report(this, cut, speeds, solution)
    class(memory_cap)   , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:), speeds(:)
    type(discrete_field), intent(in) :: solution
    integer                          :: r
    write(*,'(a,*(es10.3))') '   memory                    ', &
         & [(cumulative(cut(r), this % density, this % ends) - cumulative(cut(r - 1), this % density, this % ends), &
         &   r = 1, size(speeds))]
  end subroutine memory_report

  !===================================================================!
  ! A body whole on image b: the cut below it at most its first end,
  ! on image b - 1, and the cut above it at least its last, on image b
  !===================================================================!

  subroutine body_impose(this, image, integrand, L)

    class(whole_body)          , intent(in)    :: this
    type(ranked_image)         , intent(in)    :: image
    type(continuous_field)     , intent(inout) :: integrand
    type(continuous_lagrangian), intent(inout) :: L

    type(continuous_residual) :: rule
    integer                   :: b

    b = this % image
    if (image % r == b - 1) then
       rule = continuous_residual(image % omega % design(), [image % s(b - 1) - this % first], inequality=.true.)
    else if (image % r == b .and. b < image % P) then
       rule = continuous_residual(image % omega % design(), [this % last - image % s(b)], inequality=.true.)
    else
       return
    end if
    L = L + rule % multiplier(image % named('mu_body')) * rule

  end subroutine body_impose

  function body_description(this) result(text)
    class(whole_body), intent(in) :: this
    character(len=:), allocatable :: text
    character(len=64)             :: line
    write(line, '(a,f0.1,a,f0.1,a,i0)') 'a body whole, [', this % first, ', ', this % last, '] on image ', this % image
    text = trim(line)
  end function body_description

  !===================================================================!
  ! An absent image: its load at most zero
  !===================================================================!

  subroutine absent_impose(this, image, integrand, L)

    class(absent_image)        , intent(in)    :: this
    type(ranked_image)         , intent(in)    :: image
    type(continuous_field)     , intent(inout) :: integrand
    type(continuous_lagrangian), intent(inout) :: L

    type(continuous_residual) :: rule

    if (image % r /= this % image) return
    rule = continuous_residual(image % omega % design(), [image % load()], inequality=.true.)
    L    = L + rule % multiplier(image % named('mu_absent')) * rule

  end subroutine absent_impose

  function absent_description(this) result(text)
    class(absent_image), intent(in) :: this
    character(len=:), allocatable   :: text
    character(len=32)               :: line
    write(line, '(a,i0)') 'an absent image, ', this % image
    text = trim(line)
  end function absent_description

  !===================================================================!
  ! The exchange at each cut: alpha s_r on the image below the cut
  !===================================================================!

  subroutine exchange_impose(this, image, integrand, L)

    class(exchange)            , intent(in)    :: this
    type(ranked_image)         , intent(in)    :: image
    type(continuous_field)     , intent(inout) :: integrand
    type(continuous_lagrangian), intent(inout) :: L

    if (image % r < image % P) integrand = integrand + this % alpha * image % s(image % r)

  end subroutine exchange_impose

  function exchange_description(this) result(text)
    class(exchange), intent(in)   :: this
    character(len=:), allocatable :: text
    character(len=48)             :: line
    write(line, '(a,f0.4)') 'exchange, alpha s_r with alpha = ', this % alpha
    text = trim(line)
  end function exchange_description

  !===================================================================!
  ! Migration: a (s_r - s_r^0)^2 / 2 on the image below each cut
  !===================================================================!

  subroutine migration_impose(this, image, integrand, L)

    class(migration)           , intent(in)    :: this
    type(ranked_image)         , intent(in)    :: image
    type(continuous_field)     , intent(inout) :: integrand
    type(continuous_lagrangian), intent(inout) :: L

    integer :: r

    r = image % r
    if (r < image % P) integrand = integrand &
         & + this % moved * (image % s(r) - this % before(r)) * (image % s(r) - this % before(r)) / 2.0_dp

  end subroutine migration_impose

  function migration_description(this) result(text)
    class(migration), intent(in)  :: this
    character(len=:), allocatable :: text
    character(len=96)             :: line
    write(line, '(a,f0.4,a,*(f0.1,1x))') 'migration, a = ', this % moved, ' from ', this % before
    text = trim(line)
  end function migration_description

  !===================================================================!
  ! A second phase: its work on the image squared over twice the
  ! speed, and each image's work at the cuts found
  !===================================================================!

  subroutine phase_impose(this, image, integrand, L)

    class(second_phase)        , intent(in)    :: this
    type(ranked_image)         , intent(in)    :: image
    type(continuous_field)     , intent(inout) :: integrand
    type(continuous_lagrangian), intent(inout) :: L

    type(continuous_field) :: V

    V         = difference(image, this % work, this % ends)
    integrand = integrand + this % beta * V * V / (2.0_dp * image % speed)

  end subroutine phase_impose

  function phase_description(this) result(text)
    class(second_phase), intent(in) :: this
    character(len=:), allocatable   :: text
    character(len=48)               :: line
    write(line, '(a,f0.4)') 'a second phase, beta = ', this % beta
    text = trim(line)
  end function phase_description

  subroutine phase_report(this, cut, speeds, solution)
    class(second_phase) , intent(in) :: this
    real(dp)            , intent(in) :: cut(0:), speeds(:)
    type(discrete_field), intent(in) :: solution
    integer                          :: r
    write(*,'(a,*(f10.4))') '   second-phase work         ', &
         & [(cumulative(cut(r), this % work, this % ends) - cumulative(cut(r - 1), this % work, this % ends), &
         &   r = 1, size(speeds))]
  end subroutine phase_report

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

end module distribution_terms
