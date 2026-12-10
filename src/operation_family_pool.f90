!=====================================================================!
! Module that states the choice of each step's family from a pool,
! with the instants: the design of the discrete image along time, and
! the stationarity of its Lagrangian.
!
! The design. The design of the discrete image along time is
! s = (t_2 .. t_(N-1), c_(k,f)): the instants, and at each step k the
! weight c_(k,f) of each family f of the pool, the sum over f of
! c_(k,f) one.
!
!      instants   t_1     t_2     t_3     ...     t_(N-1)     t_N
!      steps          k=2     k=3     ...             k=N
!      family         f_2     f_3     ...             f_N
!
! Its constrained objective is the work, the solves of the steps,
! with the error of J within the tolerance:
!
!    L_s = sum_k sum_f c_(k,f) w_f + lambda (sum_k |e_k| - tol)
!            + sum_k pi_k (sum_f c_(k,f) - 1),
!
! w_f the solves of a step of f, its stages; e_k the error of J the
! step contributes; on the rows of history c_(k,f) = 0 where f would
! read an instant before the first, and on the rows of the ratio
! h_k <= rho_f h_(k-1) where f bounds the ratio of its steps.
!
! The stationarity. At leading order the stationarity of L_s splits
! by the instant: with e = a_f h^(p_f + 1), a_f the error density of
! f and n = 1/h the steps per unit time,
!
!      n_f = (lambda p_f a_f / w_f)^(1/(p_f + 1)),
!
! and the family of least work per unit time, (1 + 1/p_f) w_f n_f;
! lambda is the multiplier at which the sum of |e| meets the
! tolerance, and a family with the least error density at no more
! work is chosen wherever the tolerance tightens. At a work W of
! solves the objective is the error with the work within W,
! L_s = sum_k |e_k| + mu (sum_k sum_f c_(k,f) w_f - W) + ..., whose
! stationarity is the same at mu = 1/lambda: lambda is where the
! steps placed take W.
!
! The pool reads the instants a base family is solved on and the
! error of every family at every step of them, measured by the
! discrete image; it returns a design placed, the instants and the
! family of each step. The measurement expands the base family's
! solution along three colours of the instants (curvature_expansion),
! and the instants placed are the quantiles of a step density
! (quantiles).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_family_pool

  use util_precision     , only : dp
  use operation_family   , only : family
  use operation_expansion, only : expansion

  implicit none

  private

  public :: family_pool
  public :: quantiles, curvature_expansion, colour_of

  !-------------------------------------------------------------------!
  ! Type that models a pool of families measured on the instants of a
  ! design: the error of each family at each step, from which the
  ! stationarity of L_s places the instants and chooses the family of
  ! each step
  !-------------------------------------------------------------------!

  type :: family_pool

     ! the families, the instants before a step each reads, and the
     ! base family: of one step, the highest order, the fewest stages
     type(family), allocatable :: member(:)
     integer     , allocatable :: depth(:)
     integer                   :: base = 0

     ! the ranking of the families, lagrangian or accuracy, and the
     ! work, a number of solves, where the error is least at a work
     character(len=12)         :: ranking = 'lagrangian'
     integer                   :: work    = 0

     ! the instants measured, the error of each family at each step,
     ! and the decay rate of the fastest mode at each instant, where
     ! stated
     real(dp)    , allocatable :: instant(:)
     real(dp)    , allocatable :: error(:,:)
     real(dp)    , allocatable :: decay(:)

   contains

     procedure :: choose_design => pool_choice
     procedure :: place_halfway => halfway
     procedure :: modelled_error

     procedure, private, non_overridable :: excess_at
     procedure, private, non_overridable :: placement_at
     procedure, private, non_overridable :: error_at
     procedure, private, non_overridable :: density_at
     procedure, private, non_overridable :: ranked_value
     procedure, private, non_overridable :: steps_per_time
     procedure, private, non_overridable :: density_mean
     procedure, private, non_overridable :: psi
     procedure, private, non_overridable :: admitted_choice

  end type family_pool

  ! The pool of the families given, each read to the top degree of the
  ! laws, with its ranking and its work:
  !
  !      measured = family_pool(families, top, ranking, work)
  interface family_pool
     module procedure pool_of_families
  end interface family_pool

contains

  !===================================================================!
  ! Returns the pool of the families given: the instants before a step
  ! each reads, at the top degree of the laws along time, and the base
  ! family, of one step, the highest order, the fewest stages. Invalid
  ! input: a pool without a family of one step.
  !===================================================================!

  function pool_of_families(member, top, ranking, work) result(this)

    type(family)    , intent(in) :: member(:)
    integer         , intent(in) :: top
    character(len=*), intent(in) :: ranking
    integer         , intent(in) :: work
    type(family_pool)            :: this

    integer :: g, a

    this % member  = member
    this % ranking = ranking
    this % work    = work

    allocate(this % depth(size(member)))
    do g = 1, size(member)
       this % depth(g) = member(g) % history_depth(top)
    end do

    ! the base family: of one step, the highest order, the fewest stages
    a = 0
    do g = 1, size(member)
       if (this % depth(g) /= 1) cycle
       if (a == 0) then
          a = g
       else if (member(g) % accuracy() > member(a) % accuracy() .or. (member(g) % accuracy() == member(a) % accuracy() &
            & .and. member(g) % num_stages() < member(a) % num_stages())) then
          a = g
       end if
    end do
    if (a == 0) then
       error stop 'operation_family_pool: a pool of families includes a family of one step, whose errors the &
            &curvature gives'
    end if
    this % base = a

  end function pool_of_families

  !===================================================================!
  ! Returns the error of a design placed by the model of the design
  ! accepted, on the instants t: on each step of length h and family
  ! g, the mean error density of g over the step accepted its
  ! midpoint lies in, times h^(p_g + 1)
  !===================================================================!

  real(dp) function modelled_error(this, placed, families)

    class(family_pool), intent(in) :: this
    real(dp), intent(in) :: placed(:)
    integer , intent(in) :: families(:)

    real(dp) :: middle
    integer  :: j, cell

    modelled_error = 0.0_dp
    cell = 2
    do j = 2, size(placed)
       middle = 0.5_dp * (placed(j - 1) + placed(j))
       do while (cell < size(this % instant) .and. this % instant(cell) < middle)
          cell = cell + 1
       end do
       modelled_error = modelled_error + this % density_mean(cell, families(j)) * (placed(j) - placed(j - 1)) &
            & **(this % member(families(j)) % accuracy() + 1)
    end do

  end function modelled_error

  !===================================================================!
  ! Returns the design halfway from the design accepted, on the
  ! instants t, to the design refused, in the logarithm of the step
  ! density: the steps per unit time the geometric mean of the two
  ! designs', the count of steps its integral, three at least, the
  ! instants its quantiles; each step takes the refused design's
  ! family where its midpoint lies, or the base family where the
  ! history or the ratio rows exclude that one
  !
  !      n_halfway = (n_accepted n_refused)^(1/2)
  !===================================================================!

  subroutine halfway(this, placed, families)

    class(family_pool), intent(in) :: this
    real(dp), allocatable, intent(inout) :: placed(:)
    integer , allocatable, intent(inout) :: families(:)

    real(dp), allocatable :: refused_at(:), s(:), mass(:), h(:)
    integer , allocatable :: refused_family(:)
    real(dp)              :: middle
    integer               :: i, j, k, m, r, steps, g

    call move_alloc(placed, refused_at)
    call move_alloc(families, refused_family)
    ! the instants of both designs in order
    allocate(s(size(this % instant) + size(refused_at)))
    i = 1
    j = 1
    do m = 1, size(s)
       if (j > size(refused_at)) then
          s(m) = this % instant(i)
          i = i + 1
       else if (i > size(this % instant)) then
          s(m) = refused_at(j)
          j = j + 1
       else if (this % instant(i) <= refused_at(j)) then
          s(m) = this % instant(i)
          i = i + 1
       else
          s(m) = refused_at(j)
          j = j + 1
       end if
    end do
    ! the mass of the mean density between them
    allocate(mass(size(s)), source=0.0_dp)
    k = 2
    r = 2
    do i = 2, size(s)
       mass(i) = mass(i - 1)
       if (s(i) == s(i - 1)) cycle
       middle = 0.5_dp * (s(i - 1) + s(i))
       do while (this % instant(k) < middle)
          k = k + 1
       end do
       do while (refused_at(r) < middle)
          r = r + 1
       end do
       mass(i) = mass(i) + (s(i) - s(i - 1)) / sqrt((this % instant(k) - this % instant(k - 1)) &
            & * (refused_at(r) - refused_at(r - 1)))
    end do
    ! the count and the quantiles
    steps  = max(3, ceiling(mass(size(s))))
    placed = quantiles(s, mass, steps + 1)
    ! each step's family
    h = placed(2:) - placed(:steps)
    allocate(families(steps + 1), source=this % base)
    r = 2
    do j = 2, steps + 1
       middle = 0.5_dp * (placed(j - 1) + placed(j))
       do while (r < size(refused_at) .and. refused_at(r) < middle)
          r = r + 1
       end do
       g = refused_family(r)
       if (j - this % depth(g) < 1) cycle
       if (j > 2) then
          if (h(j - 1) > this % member(g) % step_ratio_bound() * h(j - 2)) cycle
       end if
       families(j) = g
    end do

  end subroutine halfway

  !===================================================================!
  ! Returns the placement by the stationarity of L_s: at each step k
  ! of the instants t, of length h_k, each family's error density a,
  ! the mean of |psi| over the step (density_mean), and steps per
  ! unit time n_f = (lambda p_f a / w_f)^(1/(p_f + 1)), the family of
  ! least (1 + 1/p_f) w_f n_f; lambda where the error, the sum over the
  ! steps of h_k w_f n_f / (lambda p_f), is the tolerance, or where
  ! the solves of the steps placed are the work, by bisection of
  ! log lambda to the rounding, and the placement at lambda; and
  ! lambda.
  !
  !      low <= lambda <= high,   middle = (low high)^(1/2)
  !===================================================================!

  subroutine pool_choice(this, tol, placed, families, lambda)

    class(family_pool), intent(in) :: this
    real(dp)             , intent(in)  :: tol
    real(dp), allocatable, intent(out) :: placed(:)
    integer , allocatable, intent(out) :: families(:)
    real(dp)             , intent(out) :: lambda

    real(dp) :: low, high, middle

    ! the bracket of lambda: the error falls and the work rises as
    ! lambda grows
    low  = 1.0_dp
    high = 1.0_dp
    do while (this % excess_at(low, tol) < 0.0_dp .and. low > tiny(1.0_dp))
       low = low / 2.0_dp
    end do
    do while (this % excess_at(high, tol) > 0.0_dp)
       high = high * 2.0_dp
    end do
    do
       middle = sqrt(low * high)
       if (middle <= low .or. middle >= high) exit
       if (this % excess_at(middle, tol) > 0.0_dp) then
          low = middle
       else
          high = middle
       end if
    end do
    ! within the tolerance at high, within the work at low
    lambda = merge(low, high, this % work > 0)
    call this % placement_at(lambda, placed, families)

  end subroutine pool_choice

  !===================================================================!
  ! Returns the excess at lambda of the error over the tolerance, or
  ! of the work over the solves of the steps placed, which falls as
  ! lambda grows
  !===================================================================!

  real(dp) function excess_at(this, lambda, tol)

    class(family_pool), intent(in) :: this
    real(dp), intent(in) :: lambda, tol

    real(dp), allocatable :: placed(:)
    integer , allocatable :: families(:)
    integer               :: j

    if (this % work > 0) then
       call this % placement_at(lambda, placed, families)
       excess_at = real(this % work - sum([(this % member(families(j)) % num_stages(), j = 2, size(placed))]), dp) &
            & + 0.5_dp
    else
       excess_at = this % error_at(lambda) - tol
    end if

  end function excess_at

  !===================================================================!
  ! Returns the placement at lambda: the count of steps the integral
  ! of n, three at least for the curvature, the instants its
  ! quantiles; each step placed takes the family chosen where its
  ! midpoint lies, unless the history or the ratio rows exclude it
  ! there, the least work per unit time among those they admit in its
  ! place
  !
  !      mass(t) = integral of n from t_1 to t
  !      t'_j    where mass = mass(t_N) (j - 1) / steps
  !===================================================================!

  subroutine placement_at(this, lambda, placed, families)

    class(family_pool), intent(in) :: this
    real(dp)             , intent(in)  :: lambda
    real(dp), allocatable, intent(out) :: placed(:)
    integer , allocatable, intent(out) :: families(:)

    real(dp), allocatable :: rate(:), mass(:), h(:)
    integer , allocatable :: choice(:)
    integer               :: k, j, steps, cell

    call this % density_at(lambda, rate, choice)

    ! the count and the quantiles of the density
    allocate(mass(size(this % instant)), source=0.0_dp)
    do k = 2, size(this % instant)
       mass(k) = mass(k - 1) + rate(k) * (this % instant(k) - this % instant(k - 1))
    end do
    steps  = max(3, ceiling(mass(size(this % instant))))
    placed = quantiles(this % instant, mass, steps + 1)

    ! each step's family: the choice where its midpoint lies, among
    ! those the history and the ratio rows admit
    h = placed(2:) - placed(:steps)
    allocate(families(steps + 1), source=this % base)
    do j = 2, steps + 1
       cell = 2
       do while (cell < size(this % instant) .and. this % instant(cell) < 0.5_dp * (placed(j - 1) + placed(j)))
          cell = cell + 1
       end do
       families(j) = this % admitted_choice(cell, j, h, lambda)
    end do

  end subroutine placement_at

  !===================================================================!
  ! Returns the error of the choice at lambda: the sum over the steps
  ! of h_k w_f n_f / (lambda p_f)
  !===================================================================!

  real(dp) function error_at(this, lambda)

    class(family_pool), intent(in) :: this
    real(dp), intent(in) :: lambda

    real(dp), allocatable :: rate(:)
    integer , allocatable :: choice(:)
    integer               :: k

    call this % density_at(lambda, rate, choice)
    error_at = 0.0_dp
    ! a n^(-p) per unit time, which is w n / (lambda p) where the
    ! accuracy sets n and less where the stability does
    do k = 2, size(this % instant)
       if (rate(k) <= 0.0_dp) cycle
       error_at = error_at + (this % instant(k) - this % instant(k - 1)) * this % density_mean(k, choice(k)) &
            & * rate(k)**(-real(this % member(choice(k)) % accuracy(), dp))
    end do

  end function error_at

  !===================================================================!
  ! Returns the steps per unit time and the family chosen at each
  ! step at lambda: the family of least ranked value among those the
  ! history rows admit
  !===================================================================!

  subroutine density_at(this, lambda, rate, choice)

    class(family_pool), intent(in) :: this
    real(dp)             , intent(in)  :: lambda
    real(dp), allocatable, intent(out) :: rate(:)
    integer , allocatable, intent(out) :: choice(:)

    real(dp) :: work, least, n_f
    integer  :: k, g

    allocate(rate(size(this % instant)), source=0.0_dp)
    allocate(choice(size(this % instant)), source=this % base)
    do k = 2, size(this % instant)
       least = huge(1.0_dp)
       do g = 1, size(this % member)
          ! the history rows: no family at a step it would read an
          ! instant before the first from
          if (k - this % depth(g) < 1) cycle
          n_f  = this % steps_per_time(k, g, lambda)
          work = this % ranked_value(k, g, lambda, n_f)
          if (work < least) then
             least     = work
             rate(k)   = n_f
             choice(k) = g
          end if
       end do
    end do

  end subroutine density_at

  !===================================================================!
  ! Returns the value by which family g is ranked at step k at the
  ! steps per unit time n_f: under the ranking lagrangian the
  ! stationary value of the pool's Lagrangian per unit time, its work
  ! and lambda times its error, a the error density,
  !
  !      l_f = w_f n_f + lambda a n_f^(-p_f),
  !
  ! which where the accuracy sets n_f is (1 + 1/p_f) w_f n_f, the
  ! value of the ranking accuracy at every n_f; a family of no error
  ! density has n_f = 0 where the stability does not raise it, and its
  ! value is its work
  !===================================================================!

  real(dp) function ranked_value(this, k, g, lambda, n_f)

    class(family_pool), intent(in) :: this
    integer , intent(in) :: k, g
    real(dp), intent(in) :: lambda, n_f

    real(dp) :: p, a_f

    p = real(this % member(g) % accuracy(), dp)
    if (this % ranking /= 'lagrangian' .and. this % ranking /= 'accuracy') &
         & error stop 'operation_family_pool: the ranking of a pool is lagrangian or accuracy'
    if (this % ranking == 'accuracy') then
       ranked_value = (1.0_dp + 1.0_dp / p) * this % member(g) % num_stages() * n_f
       return
    end if
    ranked_value = this % member(g) % num_stages() * n_f
    a_f = this % density_mean(k, g)
    if (a_f > 0.0_dp .and. n_f > 0.0_dp) ranked_value = ranked_value + lambda * a_f * n_f**(-p)

  end function ranked_value

  !===================================================================!
  ! Returns the steps per unit time of family g at step k,
  ! n_f = (lambda p_f a / w_f)^(1/(p_f + 1))
  !===================================================================!

  real(dp) function steps_per_time(this, k, g, lambda)

    class(family_pool), intent(in) :: this
    integer , intent(in) :: k, g
    real(dp), intent(in) :: lambda

    real(dp) :: p

    p = real(this % member(g) % accuracy(), dp)
    steps_per_time = (lambda * p * this % density_mean(k, g) / this % member(g) % num_stages())**(1.0_dp / (p + 1.0_dp))
    ! the stability of the family: at least the steps per unit time
    ! that keep h sigma within its interval
    if (allocated(this % decay)) then
       if (this % member(g) % stability_bound() < huge(1.0_dp)) &
            & steps_per_time = max(steps_per_time, max(this % decay(k - 1), this % decay(k)) &
            & / this % member(g) % stability_bound())
    end if

  end function steps_per_time

  !===================================================================!
  ! Returns the error density of family g over step k, the mean of
  ! its absolute value: the density psi = e / h^(p + 1), the error of
  ! the step over its step to the power of the order, is a smooth
  ! function of t, signed; its values at the steps' midpoints are
  ! joined linearly, constant beyond the first and the last, and
  ! |psi| integrated over the step, so that a step at which psi
  ! changes sign is weighed by the density about it, not by the sum
  ! its signs cancel in
  !
  !      psi(k - 1)        psi(k)         psi(k + 1)
  !          o--------------o--------------o          the midpoints
  !                 |---- step k ----|
  !===================================================================!

  real(dp) function density_mean(this, k, g)

    class(family_pool), intent(in) :: this
    integer, intent(in) :: k, g

    real(dp) :: midpoint, left, right, at_left, at_right, here

    here     = this % psi(k, g)
    midpoint = 0.5_dp * (this % instant(k - 1) + this % instant(k))
    at_left  = here
    at_right = here
    if (k > 2) then
       left    = 0.5_dp * (this % instant(k - 2) + this % instant(k - 1))
       at_left = here + (this % psi(k - 1, g) - here) * (midpoint - this % instant(k - 1)) / (midpoint - left)
    end if
    if (k < size(this % instant)) then
       right    = 0.5_dp * (this % instant(k) + this % instant(k + 1))
       at_right = here + (this % psi(k + 1, g) - here) * (this % instant(k) - midpoint) / (right - midpoint)
    end if
    density_mean = (absolute_integral(at_left, here) + absolute_integral(here, at_right)) / 2.0_dp

  end function density_mean

  !===================================================================!
  ! Returns the signed error density of family g at step k,
  ! e / h^(p + 1)
  !===================================================================!

  real(dp) function psi(this, k, g)

    class(family_pool), intent(in) :: this
    integer, intent(in) :: k, g

    psi = this % error(k, g) / (this % instant(k) - this % instant(k - 1))**(this % member(g) % accuracy() + 1)

  end function psi

  !===================================================================!
  ! Returns the mean of |v| over an interval on which v is linear
  ! from v0 to v1
  !
  !      of one sign      (|v0| + |v1|) / 2
  !      of two signs     (v0^2 + v1^2) / (2 (|v0| + |v1|))
  !===================================================================!

  pure real(dp) function absolute_integral(v0, v1)

    real(dp), intent(in) :: v0, v1

    if (v0 * v1 >= 0.0_dp) then
       absolute_integral = 0.5_dp * (abs(v0) + abs(v1))
    else
       absolute_integral = 0.5_dp * (v0**2 + v1**2) / (abs(v0) + abs(v1))
    end if

  end function absolute_integral

  !===================================================================!
  ! Returns the family of least work per unit time at step cell of
  ! the instants as they stand, among those admitted at step j
  ! placed, h the steps placed
  !===================================================================!

  integer function admitted_choice(this, cell, j, h, lambda)

    class(family_pool), intent(in) :: this
    integer , intent(in) :: cell, j
    real(dp), intent(in) :: h(:), lambda

    real(dp) :: least, work
    integer  :: g

    admitted_choice = this % base
    least = huge(1.0_dp)
    do g = 1, size(this % member)
       if (j - this % depth(g) < 1) cycle
       if (j > 2) then
          if (h(j - 1) > this % member(g) % step_ratio_bound() * h(j - 2)) cycle
       end if
       work = this % ranked_value(cell, g, lambda, this % steps_per_time(cell, g, lambda))
       if (work < least) then
          least = work
          admitted_choice = g
       end if
    end do

  end function admitted_choice

  !===================================================================!
  ! Returns the quantiles of a mass cumulative over the abscissae t:
  ! count of them, the first and the last the ends of t, and quantile j
  ! where the mass is the fraction (j - 1) / (count - 1) of its total,
  ! linear in t within the step that reaches it
  !
  !      t'_j    where mass = mass(t_N) (j - 1) / (count - 1)
  !===================================================================!

  pure function quantiles(t, mass, count) result(placed)

    real(dp), intent(in) :: t(:), mass(:)
    integer , intent(in) :: count
    real(dp)             :: placed(count)

    real(dp) :: target
    integer  :: n, j, k

    n             = size(t)
    placed(1)     = t(1)
    placed(count) = t(n)
    k = 2
    do j = 2, count - 1
       target = mass(n) * real(j - 1, dp) / real(count - 1, dp)
       do while (mass(k) < target)
          k = k + 1
       end do
       placed(j) = t(k - 1) + (t(k) - t(k - 1)) * (target - mass(k - 1)) / (mass(k) - mass(k - 1))
    end do

  end function quantiles

  !===================================================================!
  ! Returns the expansion of the curvature: the original's design
  ! coordinates fixed, of order one along three directions, each moving
  ! every third interior instant, colour c the instants a with
  ! mod(a, 3) = c - 1
  !
  !      instant   1   2   3   4   5   6   7   ...   n
  !      colour    -   3   1   2   3   1   2   ...   -    ends fixed
  !
  ! The derivative along colour c of the multiplier of the pin of
  ! instant b is minus row b of the Hessian of J_h in the instants
  ! summed over the colour's instants, and, where the Hessian's band is
  ! one instant wide, its entry in the column of the one instant of
  ! the colour next to b.
  !===================================================================!

  function curvature_expansion(original, n) result(expanded)

    type(expansion), intent(in) :: original
    integer        , intent(in) :: n
    type(expansion)             :: expanded

    real(dp), allocatable :: seeds(:,:), along(:,:)
    integer               :: a

    allocate(seeds(n, 3), along(max(1, original % num_designs()), 3), source=0.0_dp)
    do a = 2, n - 1
       seeds(a, colour_of(a)) = 1.0_dp
    end do
    expanded = expansion(1, along, seeds)
    if (allocated(original % at))   expanded % at   = original % at
    if (allocated(original % name)) expanded % name = original % name

  end function curvature_expansion

  !===================================================================!
  ! Returns the colour of an instant: one of three, every third instant
  ! alike
  !===================================================================!

  pure integer function colour_of(a)

    integer, intent(in) :: a

    colour_of = mod(a, 3) + 1

  end function colour_of

end module operation_family_pool
