!=====================================================================!
! Module that states the time-marching family: an edge function on a
! scheme's coupling that also declares how the scheme marches.
!
! One type stores every family as data. A multistep family (Adams,
! BDF) is an order p and the functional its coefficients are read from;
! a Runge-Kutta family (DIRK) is a tableau; Newmark is the coefficient
! pair beta and gamma. The constructors below fix the data, and every
! query is one procedure that reads it. The coefficients produced are
! dimensionless: the weight an edge finally stores is the coefficient
! times a power of the step, and that power is fixed by the two degrees
! the edge joins, which operation_weight multiplies in.
!
!      family      its data              its rows
!      adams(p)    the order p           a value from its derivative's
!                                        quadrature over the last step
!      bdf(p)      the order p           a derivative from the slope of
!                                        the interpolant at t_k
!      dirk        the tableau (a, b)    stages Q_i from the stage
!                                        derivatives, the last stage
!                                        the instant ahead
!      newmark     beta and gamma        q and q' from q'' at two instants
!
! The two Lagrange functionals. A multistep family interpolates through
! the instants behind k at the nodes
!
!      u_j  =  -(t_k - t_(k-j)) / dt_k ,     u_0 = 0 ,
!
! and every coefficient is either the slope at zero of a Lagrange basis
! function through those nodes (a difference) or its integral over the
! last step (a quadrature). On a uniform grid every u_j is -j and the
! tabulated coefficients result; they are the uniform value of the
! formula, not a separate case.
!
!      instants    t_(k-2)       t_(k-1)        t_k
!      nodes u       -2            -1            0          uniform steps
!                     |-------------|-------------|
!                                    the last step [-1, 0]
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_family

  use util_precision            , only : dp
  use, intrinsic :: iso_fortran_env , only : int64
  use operation_edge_function   , only : edge_function
  use view_directed_connectivity, only : connectivity_graph
  use util_derivative_terms     , only : derivative_terms, value, &
       & operator(+), operator(-), operator(*), operator(/)

  implicit none

  private

  public :: family
  public :: adams_family, bdf_family, dirk_family
  public :: newmark_family
  public :: alexander_two_stage, alexander_three_stage, hairer_wanner_five_stage
  public :: slope_at_zero, integral_over_step
  public :: adams, bdf, dirk, chain, refinement
  public :: blend, DISSIPATION, DISPERSION
  public :: FAMILY_NAMES
  public :: START_BY_DIRK, START_BY_LOWER_ORDERS
  public :: enrichment

  ! The families by order: adams(p) and bdf(p) the multistep families of
  ! order p, dirk(p) the tabulated tableau of order p
  interface adams
     module procedure adams_family
  end interface adams

  interface bdf
     module procedure bdf_family
  end interface bdf

  interface dirk
     module procedure dirk_of_order
  end interface dirk

  ! The blend of BDF families, by weights summing to one, or by the
  ! weights that cancel the leading terms of an error of a step on an
  ! undamped oscillation, of the two its growth factor has: the error
  ! of its modulus (DISSIPATION) and of its argument (DISPERSION)
  interface blend
     module procedure blended_family
     module procedure family_blended_cancelling
     module procedure family_blended_cancelling_terms
  end interface blend

  integer, parameter :: DISSIPATION = 1
  integer, parameter :: DISPERSION  = 2

  ! The names a family is known by, as the choices of a setup read
  ! them: a program offers every family the library states, and the
  ! family of a name refuses only an order it has no rows for
  character(len=*), parameter :: FAMILY_NAMES = 'dirk|bdf|bdf_blend|adams'

  ! The family named by its scheme, dirk, bdf, bdf_blend or adams, of
  ! an order
  interface family
     module procedure family_of_scheme
  end interface family

  ! How a march's chain starts a family that reads instants behind its
  ! step, before it has them: by the DIRK of its order (2 to 4), or by
  ! the family's own lower orders, each the highest the instants admit
  integer, parameter :: START_BY_DIRK         = 1
  integer, parameter :: START_BY_LOWER_ORDERS = 2

  !-------------------------------------------------------------------!
  ! Type that models a chain of families over the instants: scheme(k)
  ! approximates the derivative from instant from(k) to the instant
  ! before from(k+1), the last to the end. from(1) is one and the list
  ! rises.
  !
  !      instants    1   2   3 | 4   5   6   7   8
  !      from        1         | 4
  !      scheme      bdf(1)    | bdf(2)
  !-------------------------------------------------------------------!

  type :: chain

     type(family), allocatable :: scheme(:)
     integer     , allocatable :: from(:)

   contains

     procedure :: num_blocks
     procedure :: extension => chain_extension
     procedure :: family_at => chain_family_at
     procedure :: caution   => chain_caution
     procedure :: work        => chain_work
     procedure :: family_runs => chain_runs
     procedure, private :: chain_equal
     generic :: operator(==) => chain_equal

     procedure, private, non_overridable :: chain_enrichment
  end type chain

  interface chain
     module procedure create_chain
     module procedure create_march_chain
  end interface chain

  ! The family, or the chain of families, one order higher: the
  ! discretization along time an estimate of the error compares with
  interface enrichment
     module procedure family_enrichment
     module procedure chain_enrichment
  end interface enrichment

  ! The coupling geometries a family reads its edges by
  integer, parameter :: FAMILY_ADAMS   = 1
  integer, parameter :: FAMILY_BDF     = 2
  integer, parameter :: FAMILY_DIRK    = 3
  integer, parameter :: FAMILY_NEWMARK = 4

  !-------------------------------------------------------------------!
  ! Type that models a family: its label, its geometry and its data,
  ! the order of a multistep family, the tableau (a, b) of a DIRK
  ! family, or beta and gamma of a Newmark family. Every unstaged
  ! family has one stage with weight one, so b = [1]. The order is read
  ! by the multistep geometries only; a one-step family stores one, its
  ! history depth. A blend of BDF families stores the weight of each
  ! bdf(p), p = 1 .. order, its order the highest it reads; a single
  ! BDF family stores none.
  !-------------------------------------------------------------------!

  type, extends(edge_function) :: family

     integer , private              :: geometry = FAMILY_BDF
     integer , private              :: order    = 1
     real(dp), private, allocatable :: a(:,:)
     real(dp), private, allocatable :: b(:)
     real(dp), private              :: beta  = 0.0_dp
     real(dp), private              :: gamma = 0.0_dp
     real(dp), private, allocatable :: weight(:)

   contains

     procedure :: history_depth      => family_history_depth
     procedure :: accuracy           => family_accuracy
     procedure :: step_ratio_bound   => family_step_ratio_bound
     procedure :: stability_bound    => family_stability_bound
     procedure :: num_stages         => family_num_stages
     procedure :: stage_weight       => family_stage_weight
     procedure :: stage_abscissa     => family_stage_abscissa
     procedure :: step_quadrature    => family_step_quadrature
     procedure :: interpolant        => family_interpolant
     procedure :: primary_degree     => family_primary_degree
     procedure :: row_pattern        => family_row_pattern
     procedure :: block_connectivity => family_block_connectivity
     procedure :: stage_connectivity => family_stage_connectivity
     procedure :: edge_coefficient   => family_edge_coefficient
     procedure :: caution            => family_caution
     procedure :: marches_by_stages  => family_marches_by_stages
     procedure, private :: family_equal
     generic :: operator(==) => family_equal

     procedure, private, non_overridable :: require_newmark_equation
     procedure, private, non_overridable :: family_enrichment
     procedure, private, non_overridable :: tableau_order
  end type family

contains

  !===================================================================!
  ! Creates a family of a geometry from its data. The public
  ! constructors below check the data first: an order below one, a
  ! non-square tableau, a tableau entry above the diagonal, or weights
  ! that are not the tableau's last row stops the program.
  !===================================================================!

  function create(label, geometry, order, a, b, beta, gamma) result(this)

    character(len=*), intent(in)           :: label
    integer         , intent(in)           :: geometry, order
    real(dp)        , intent(in)           :: a(:,:), b(:)
    real(dp)        , optional, intent(in) :: beta, gamma
    type(family)                           :: this

    this % geometry = geometry
    this % order    = order
    this % a        = a
    this % b        = b
    if (present(beta))  this % beta  = beta
    if (present(gamma)) this % gamma = gamma
    call this % declare_edge_arguments(label)

  end function create

  !===================================================================!
  ! Creates the Adams-Moulton family of an order. Above order two its
  ! sigma has a root outside the unit circle, of modulus 1.72 at order
  ! three and 2.37 at order four, so that a component an algebraic law
  ! fixes through the weighted derivatives (a multiplier in a
  ! differential row, a joint, a norm) grows by that factor a step,
  ! whereas a law stated in an algebraic row alone keeps the order
  !===================================================================!

  function adams_family(order) result(this)

    integer, intent(in) :: order
    type(family)        :: this

    character(len=250) :: message

    if (order < 1) then
       write(message,'(a,i0)') 'operation_family: the order must be positive; order = ', order
       error stop trim(message)
    end if
    this = create('adams-moulton', FAMILY_ADAMS, order, &
         & reshape([1.0_dp], [1, 1]), [1.0_dp])

  end function adams_family

  !===================================================================!
  ! Creates the backward differentiation family of an order
  !===================================================================!

  function bdf_family(order) result(this)

    integer, intent(in) :: order
    type(family)        :: this

    character(len=250) :: message

    if (order < 1) then
       write(message,'(a,i0)') 'operation_family: the order must be positive; order = ', order
       error stop trim(message)
    end if
    this = create('bdf', FAMILY_BDF, order, reshape([1.0_dp], [1, 1]), [1.0_dp])

  end function bdf_family

  !===================================================================!
  ! Creates the blend of BDF families by weights: the derivative at
  ! the instant ahead is the weighed sum of the derivatives the
  ! families state there, over the instants the highest of them reads,
  !
  !      h q'_k = sum over p of w_p sum over j <= p of c_j^(p) q_(k-j),
  !
  ! c^(p) the slopes at zero of bdf(p). The weights sum to one, so that
  ! a constant has no derivative and a line its slope; the order is
  ! then the lowest of the families of nonzero weight. Invalid input: a
  ! family that is not BDF, one weight per family wanting, the weights
  ! not summing to one to their rounding, or a family named twice.
  !
  !      blend(of=[bdf(2), bdf(3)], by=[0.5_dp, 0.5_dp])
  !      h q'_k = 5/3 q_k - 5/2 q_(k-1) + q_(k-2) - 1/6 q_(k-3)
  !===================================================================!

  function blended_family(of, by) result(this)

    type(family), intent(in) :: of(:)
    real(dp)    , intent(in) :: by(:)
    type(family)             :: this

    real(dp), allocatable :: weight(:)
    integer               :: i, top
    character(len=250)    :: message

    if (size(of) < 1 .or. size(by) /= size(of)) then
       write(message,'(a,i0,a,i0)') 'operation_family: a blend weighs each of its families once; families = ', &
            & size(of), ', weights = ', size(by)
       error stop trim(message)
    end if
    do i = 1, size(of)
       if (of(i) % geometry /= FAMILY_BDF .or. allocated(of(i) % weight)) then
          error stop 'operation_family: a blend is of BDF families, each of one order, whose rows derive the &
               &derivative from the values alike'
       end if
    end do
    if (abs(sum(by) - 1.0_dp) > real(size(by) + 1, dp) * epsilon(1.0_dp) * (sum(abs(by)) + 1.0_dp)) then
       write(message,'(a,es24.16)') 'operation_family: the weights of a blend sum to one, so that a constant &
            &has no derivative; their sum = ', sum(by)
       error stop trim(message)
    end if
    top = maxval(of % order)
    allocate(weight(top), source=0.0_dp)
    do i = 1, size(of)
       if (count(of % order == of(i) % order) > 1) then
          write(message,'(a,i0,a)') 'operation_family: a blend names each family once; bdf(', of(i) % order, &
               & ') is named twice'
          error stop trim(message)
       end if
       weight(of(i) % order) = by(i)
    end do
    this = create('bdf', FAMILY_BDF, top, reshape([1.0_dp], [1, 1]), [1.0_dp])
    this % weight = weight

  end function blended_family

  !===================================================================!
  ! Creates the blend of BDF families by the weights that cancel the
  ! leading terms of the error named. On an undamped oscillation
  ! y' = i w y a step multiplies the solution by its growth factor R,
  ! where the exact factor is e^(i w h); their ratio has two parts, its
  ! modulus and its argument, and so the errors a blend may cancel are
  ! two, a closed list:
  !
  !      DISSIPATION   the error of the modulus, the energy a step
  !                    loses or gains, the even powers of wh
  !      DISPERSION    the error of the argument, the phase a step
  !                    leads or lags, the odd powers of wh
  !
  ! n families have n - 1 free weights, their sum being one, and so
  ! cancel n - 1 terms: cancelling names one error per term, from the
  ! leading term up, as [DISSIPATION, DISSIPATION] the two leading terms
  ! of the dissipation, or one error for the leading term of two
  ! families. A BDF family of order p derives h y'_k = sum over j of
  ! c_j y_(k-j), c_0 = 1 + 1/2 + ... + 1/p and c_j = (-1)^j C(p, j) / j;
  ! its error on e^s is
  !
  !      E(s) = sum over j of c_j e^(-j s) - s = sum over m > p of C_m s^m,
  !      m! C_m = sum over j of (-1)^(j+m) C(p, j) j^(m-1), an integer,
  !
  ! and its growth factor on s = i theta is e^(i theta - E(i theta)) to
  ! below the power 2p + 1, so that the term of the power m is of the
  ! modulus where m is even and of the argument where m is odd. A blend
  ! weighs the C_m, so that its weights solve, by Cramer's rule on
  ! integers, each weight rounded once,
  !
  !      sum over i of w_i = 1,   sum over i of w_i m! C_m^(i) = 0
  !
  ! at the powers named, above the lowest order p of the families and
  ! up to 2p, where the term is the error of the growth factor alone.
  !
  !      blend(of=[bdf(2), bdf(3)], cancelling=DISSIPATION)
  !         the power 4: -6 and +6, w = 1/2, 1/2; loses O((wh)^6),
  !         A-stable, of order two
  !      blend(of=[bdf(4), bdf(5)], cancelling=DISSIPATION)
  !         the power 6: w = 1/3, 2/3; gains O((wh)^8), A(61 degrees),
  !         less than bdf(4) alone, which gains O((wh)^6)
  !      blend(of=[bdf(3), bdf(4)], cancelling=DISSIPATION) and
  !      blend(of=[bdf(5), bdf(6)], cancelling=DISSIPATION)
  !         the powers 4 and 6, at which the family above states no
  !         term: w = 0, 1, refused, being bdf(4) or bdf(6) alone
  !      blend(of=[bdf(2), bdf(3)], cancelling=DISPERSION)
  !         the power 3, which bdf(3) does not state: w = 0, 1, refused,
  !         being bdf(3) alone, a raise of order
  !
  ! Invalid input: a family that is not BDF, an error that is neither,
  ! a count of errors other than the families less one, a power above
  ! 2p, weights that no solution fixes, or a weight of zero, which
  ! leaves the other families alone.
  !
  ! The modulus of the growth factor less one on y' = i w y, a step's
  ! gain of energy where positive, at wh = 0.1 and 0.3, by the roots of
  ! each family's polynomial: bdf(3) +2.5e-5, +1.8e-3; bdf(4) +3.3e-7,
  ! +2.3e-4; the blend of bdf(4) and bdf(5) +2.1e-9, +1.3e-5; bdf(2),
  ! the blend of bdf(2) and bdf(3), bdf(5) and bdf(6) lose. A gain that
  ! falls with the step at the family's order is its truncation error,
  ! measured by a march's power and stated by no caution, whereas the
  ! root of Adams-Moulton's sigma outside the unit circle is fixed
  ! whatever the step (family_caution).
  !===================================================================!

  function family_blended_cancelling(of, cancelling) result(this)

    type(family), intent(in) :: of(:)
    integer     , intent(in) :: cancelling

    type(family) :: this

    if (size(of) /= 2) then
       error stop 'operation_family: a blend of more than two families names the error each of its terms cancels, &
            &cancelling=[...], one per family less one'
    end if
    this = family_blended_cancelling_terms(of, [cancelling])

  end function family_blended_cancelling

  function family_blended_cancelling_terms(of, cancelling) result(this)

    type(family), intent(in) :: of(:)
    integer     , intent(in) :: cancelling(:)
    type(family)             :: this

    integer(int64), allocatable :: a(:,:), b(:,:)
    integer       , allocatable :: power(:)
    integer(int64)              :: whole
    real(dp)      , allocatable :: weight(:)
    character(len=250)          :: message
    integer                     :: n, i, k, low, next(2), m

    n = size(of)
    if (n < 2 .or. size(cancelling) /= n - 1) then
       write(message,'(a,i0,a,i0)') 'operation_family: a blend cancels one error term per family less one; &
            &families = ', n, ', errors named = ', size(cancelling)
       error stop trim(message)
    end if
    if (n > 4) error stop 'operation_family: a blend that cancels errors weighs four families at most'
    do i = 1, n
       if (of(i) % geometry /= FAMILY_BDF .or. allocated(of(i) % weight)) then
          error stop 'operation_family: a blend is of BDF families, each of one order, whose rows derive the &
               &derivative from the values alike'
       end if
    end do
    ! the powers named: the leading terms of each error above the
    ! lowest order, the even powers of the dissipation, the odd of the
    ! dispersion
    low     = minval(of % order)
    next(1) = low + 1 + mod(low + 1, 2)
    next(2) = low + 1 + mod(low, 2)
    allocate(power(n - 1))
    do k = 1, n - 1
       select case (cancelling(k))
       case (DISSIPATION)
          power(k) = next(1)
          next(1)  = next(1) + 2
       case (DISPERSION)
          power(k) = next(2)
          next(2)  = next(2) + 2
       case default
          error stop 'operation_family: a blend cancels the dissipation or the dispersion of its families, &
               &DISSIPATION or DISPERSION'
       end select
       if (power(k) > 2 * low) then
          write(message,'(a,i0,a,i0,a)') 'operation_family: the power ', power(k), ' of wh is above twice the &
               &lowest order ', low, ', where the error of the growth factor is not the term alone'
          error stop trim(message)
       end if
    end do
    ! the rows: the sum of the weights, and m! C_m of each family at
    ! each power named
    allocate(a(n, n))
    a(1, :) = 1
    do k = 1, n - 1
       do i = 1, n
          a(k + 1, i) = error_term(of(i) % order, power(k))
       end do
    end do
    whole = determinant(a)
    if (whole == 0) error stop 'operation_family: no weights of the blend cancel the errors named'
    allocate(weight(n))
    do i = 1, n
       b = a
       b(:, i) = 0
       b(1, i) = 1
       weight(i) = real(determinant(b), dp) / real(whole, dp)
    end do
    if (any(weight == 0.0_dp)) then
       m = minloc(abs(weight), dim=1)
       write(message,'(a,i0,a)') 'operation_family: the weights that cancel the errors named give bdf(', &
            & of(m) % order, ') a weight of zero; the blend is of the other families alone, which name them'
       error stop trim(message)
    end if
    this = blended_family(of, by=weight)

  contains

    ! m! C_m of bdf(p), sum over j of (-1)^(j+m) C(p, j) j^(m-1)
    pure integer(int64) function error_term(p, m)
      integer, intent(in) :: p, m
      integer(int64) :: binomial
      integer :: j, l
      error_term = 0
      do j = 1, p
         binomial = 1
         do l = 1, j
            binomial = binomial * (p - j + l) / l
         end do
         error_term = error_term + (-1)**(j + m) * binomial * int(j, int64)**(m - 1)
      end do
    end function error_term

    ! the determinant of an integer matrix of order four at most, by
    ! expansion along its first row
    pure recursive integer(int64) function determinant(x) result(d)
      integer(int64), intent(in) :: x(:,:)
      integer :: j, s
      if (size(x, 1) == 1) then
         d = x(1, 1)
         return
      end if
      d = 0
      do j = 1, size(x, 1)
         s = merge(1, -1, mod(j, 2) == 1)
         d = d + s * x(1, j) * determinant(reshape([x(2:, 1:j - 1), x(2:, j + 1:)], [size(x, 1) - 1, size(x, 1) - 1]))
      end do
    end function determinant

  end function family_blended_cancelling_terms

  !===================================================================!
  ! Creates the diagonally implicit Runge-Kutta family of a tableau:
  ! square, one weight per stage, nothing above the diagonal, and the
  ! weights its last row (stiffly accurate), so that the step ends on
  ! its last stage, Q_s = q_k. A law is stated where the family leaves
  ! a component for it to determine: at a stage, which reads its own
  ! derivative. A tableau whose weights are not its last row ends its
  ! step on a quadrature of the stages, a reading of them, where a law
  ! that reads no component of top degree, a joint's c = 0, has
  ! nothing to determine and its multiplier no column; such a tableau
  ! is refused.
  !
  !      c_1 | a_11
  !      c_2 | a_21  a_22                 c_i = sum over j of a_ij
  !      c_3 | a_31  a_32  a_33
  !      ----+-----------------
  !          | a_31  a_32  a_33           b = the last row
  !===================================================================!

  function dirk_family(a, b) result(this)

    real(dp), intent(in) :: a(:,:)
    real(dp), intent(in) :: b(:)
    type(family)         :: this

    integer            :: i, j
    character(len=250) :: message

    if (size(a, 1) /= size(a, 2) .or. size(b) /= size(a, 1)) then
       write(message,'(a,i0,a,i0,a,i0)') 'operation_family: the tableau must be square with one &
            &weight per stage; shape(a) = [', size(a, 1), ',', size(a, 2), '], size(b) = ', size(b)
       error stop trim(message)
    end if
    do i = 1, size(a, 1)
       do j = i + 1, size(a, 2)
          if (a(i, j) /= 0.0_dp) then
             write(message,'(a,i0,a,i0,a,es12.5)') 'operation_family: a diagonally implicit &
                  &tableau must have no entry above its diagonal; a(', i, ',', j, ') = ', a(i, j)
             error stop trim(message)
          end if
       end do
    end do
    if (any(b /= a(size(b), :))) then
       error stop 'operation_family: a tableau must be stiffly accurate, its weights its last row, so that its &
            &step ends on its last stage, where every law is stated; a step that ends on a quadrature of the &
            &stages leaves a law that reads no component of top degree, a joint''s c = 0, nothing to determine'
    end if
    this = create('dirk', FAMILY_DIRK, 1, a, b)

  end function dirk_family

  !===================================================================!
  ! Creates the Newmark family. Newmark is the pair (beta, gamma) and
  ! nothing else: its rows
  !
  !    q_k  = q_(k-1) + h q'_(k-1) + h^2 (1/2 - beta) q''_(k-1)
  !                                + h^2 beta q''_k
  !    q'_k = q'_(k-1) + h (1 - gamma) q''_(k-1) + h gamma q''_k
  !
  ! reproduce t^0, t^1, t^2 for every pair and are second order in h
  ! when gamma = 1/2, first order otherwise; no integer states more.
  ! The pair (0, 0) is the explicit Taylor step of the jet.
  !===================================================================!

  function newmark_family(beta, gamma) result(this)

    real(dp), intent(in) :: beta, gamma
    type(family)         :: this

    this = create('newmark', FAMILY_NEWMARK, 1, reshape([1.0_dp], [1, 1]), &
         & [1.0_dp], beta=beta, gamma=gamma)

  end function newmark_family

  !===================================================================!
  ! Requires a second-order state of a Newmark family; each query below
  ! reads the family's data
  !===================================================================!

  pure subroutine require_newmark_equation(this, equation_degree)

    class(family), intent(in) :: this
    integer      , intent(in) :: equation_degree

    if (this % geometry == FAMILY_NEWMARK .and. equation_degree /= 2) then
       error stop 'operation_family: Newmark requires a second-order (degree-two) state; a &
            &different equation degree was passed'
    end if

  end subroutine require_newmark_equation

  !===================================================================!
  ! Returns the history depth, the instants behind a step the family
  ! reads: p - 1 for adams(p), at least one; p for bdf(p); one for a
  ! one-step family
  !===================================================================!

  pure integer function family_history_depth(this, equation_degree)

    class(family), intent(in) :: this
    integer      , intent(in) :: equation_degree

    call this % require_newmark_equation(equation_degree)
    select case (this % geometry)
    case (FAMILY_ADAMS)
       family_history_depth = max(this % order - 1, 1)
    case (FAMILY_BDF)
       family_history_depth = this % order
    case default
       family_history_depth = 1
    end select

  end function family_history_depth

  !===================================================================!
  ! Returns the order of accuracy: p of adams(p) and bdf(p), the lowest
  ! order of nonzero weight of a blend, the order of a tableau by its
  ! order conditions, for Newmark two at gamma = 1/2 and one otherwise
  !===================================================================!

  pure integer function family_accuracy(this)

    class(family), intent(in) :: this

    integer :: p

    select case (this % geometry)
    case (FAMILY_ADAMS, FAMILY_BDF)
       family_accuracy = this % order
       if (allocated(this % weight)) then
          do p = 1, size(this % weight)
             if (this % weight(p) /= 0.0_dp) exit
          end do
          family_accuracy = p
       end if
    case (FAMILY_DIRK)
       family_accuracy = this % tableau_order()
    case default
       family_accuracy = merge(2, 1, this % gamma == 0.5_dp)
    end select

  end function family_accuracy

  !===================================================================!
  ! Returns the largest ratio of a step to the step before it that the
  ! family is known to march stably: 1 + sqrt(2) for bdf(2),
  ! Grigorieff's sufficient condition for zero-stability on variable
  ! steps; no bound, the largest number, for a family of one step, and
  ! none stated here for another multistep family or a blend
  !===================================================================!

  pure real(dp) function family_step_ratio_bound(this)

    class(family), intent(in) :: this

    family_step_ratio_bound = huge(1.0_dp)
    if (this % geometry == FAMILY_BDF .and. this % order == 2 .and. .not. allocated(this % weight)) &
         & family_step_ratio_bound = 1.0_dp + sqrt(2.0_dp)

  end function family_step_ratio_bound

  !===================================================================!
  ! Returns the length of the interval of absolute stability of the
  ! family on the negative real axis, the largest h sigma for a decay
  ! rate sigma at which its steps do not amplify: unbounded for the
  ! DIRK tableaus (L-stable), the BDF of every order and Newmark, whose
  ! regions contain the negative real axis, and for Adams-Moulton of
  ! orders one and two (backward Euler, the trapezoidal rule); 6, 3,
  ! 1.84 and 1.18 for Adams-Moulton of orders three to six (Hairer and
  ! Wanner, Solving ODEs II, Section V.1)
  !
  !      Adams-Moulton order   1, 2    3     4     5      6
  !      interval              inf     6     3     1.84   1.18
  !===================================================================!

  pure real(dp) function family_stability_bound(this)

    class(family), intent(in) :: this

    family_stability_bound = huge(1.0_dp)
    if (this % geometry /= FAMILY_ADAMS) return
    select case (this % order)
    case (3)
       family_stability_bound = 6.0_dp
    case (4)
       family_stability_bound = 3.0_dp
    case (5)
       family_stability_bound = 1.84_dp
    case (6)
       family_stability_bound = 1.18_dp
    end select

  end function family_stability_bound

  !===================================================================!
  ! Returns the primary degree, the one the law determines and no row
  ! of the family derives: zero for BDF, which derives the derivatives
  ! from the values; the top degree for every other family
  !===================================================================!

  pure integer function family_primary_degree(this, equation_degree)

    class(family), intent(in) :: this
    integer      , intent(in) :: equation_degree

    call this % require_newmark_equation(equation_degree)
    family_primary_degree = merge(0, equation_degree, this % geometry == FAMILY_BDF)

  end function family_primary_degree

  !===================================================================!
  ! Returns the number of stages, one for an unstaged family
  !===================================================================!

  pure integer function family_num_stages(this)

    class(family), intent(in) :: this

    family_num_stages = size(this % b)

  end function family_num_stages

  !===================================================================!
  ! Returns the weight b_i of a stage
  !===================================================================!

  pure real(dp) function family_stage_weight(this, i)

    class(family), intent(in) :: this
    integer      , intent(in) :: i

    if (i < 1 .or. i > size(this % b)) then
       error stop 'operation_family: this stage is not one of the tableau'
    end if
    family_stage_weight = this % b(i)

  end function family_stage_weight

  !===================================================================!
  ! Returns the abscissa of a stage within the step, the row sum of the
  ! tableau: the stage's time is the instant behind plus the abscissa
  ! times the step
  !===================================================================!

  pure real(dp) function family_stage_abscissa(this, i)

    class(family), intent(in) :: this
    integer      , intent(in) :: i

    if (i < 1 .or. i > size(this % b)) then
       error stop 'operation_family: this stage is not one of the tableau'
    end if
    family_stage_abscissa = sum(this % a(i, :))

  end function family_stage_abscissa

  !===================================================================!
  ! Returns the interpolatory quadrature over the step [t_(k-1), t_k],
  ! on the instants the family's rows read, so that it is of the order
  ! of the scheme: min(order, k) for a multistep family; for Newmark
  ! the two instants k - 1 and k its rows read (offsets 1 and 0), which
  ! is the trapezoidal rule, weights (1/2, 1/2), exact on linear
  ! integrands, global error -(h^2/12) [f'(T) - f'(0)] + O(h^4), the
  ! second order of the pair with gamma = 1/2. A rule on a third instant
  ! would read history the family does not hold. At k = 1 the single
  ! node has the measure dt_1 = 0. A staged family integrates over its
  ! stages with the tableau weights b, not over instants, and stops the
  ! program here. An instant outside the block stops the program.
  !
  ! The complete rule keeps the full node count at every step after the
  ! first: at a step k with fewer than n instants behind it the nodes
  ! are the instants 1 .. n, those ahead of the step included, and the
  ! weights are the integrals over [t_(k-1), t_k] of the Lagrange basis
  ! through them; the rule is then of order n at every step. It is the
  ! quadrature of an enriched functional (the functional-error
  ! estimator), never of the family's own F_h. The instant each weight
  ! multiplies is returned in instant, ordered k, k - 1, .., 1, then
  ! k + 1, .., n.
  !
  !      n = 4, k = 2    instant    2   1 | 3   4      behind, then ahead
  !===================================================================!

  pure subroutine family_step_quadrature(this, dt, k, weight, complete, instant)

    class(family)                      , intent(in)            :: this
    type(derivative_terms)             , intent(in)            :: dt(:)
    integer                            , intent(in)            :: k
    type(derivative_terms), allocatable, intent(out)           :: weight(:)
    logical                            , intent(in) , optional :: complete
    integer               , allocatable, intent(out), optional :: instant(:)

    type(derivative_terms), allocatable :: u(:)
    integer                             :: num_nodes, n, j
    logical                             :: ahead

    if (k < 1 .or. k > size(dt)) then
       error stop 'operation_family: this quadrature was evaluated at an instant outside the block'
    end if
    select case (this % geometry)
    case (FAMILY_ADAMS, FAMILY_BDF)
       n = this % order
    case (FAMILY_NEWMARK)
       n = 2
    case default
       error stop 'operation_family: this staged family cannot be integrated over instants; it &
            &integrates over its stages by the tableau weights'
    end select
    ahead = .false.
    if (present(complete)) ahead = complete .and. k > 1 .and. k < n
    num_nodes = min(n, k)
    if (ahead) num_nodes = n
    if (num_nodes > size(dt)) then
       error stop 'operation_family: this complete rule reads instants beyond the block'
    end if
    if (ahead) then
       u = nodes_ahead(dt, k, n)
    else
       u = nodes(dt, k, num_nodes)
    end if
    allocate(weight(num_nodes))
    do j = 1, num_nodes
       weight(j) = integral_over_step(u, j - 1)
    end do
    if (present(instant)) instant = [(k - j + 1, j = 1, min(n, k)), (j, j = k + 1, num_nodes)]

  end subroutine family_step_quadrature

  !===================================================================!
  ! Returns the weights of the family's interpolant at the point x of
  ! the step into the last instant the steps dt reach. The interpolant
  ! passes through that instant and the instants behind it, as many as
  ! the family's order and one more, fewer where dt runs out. The step
  ! is scaled to [-1, 0] by nodes. The weight of the j-th instant back
  ! is the value at x of its Lagrange basis function.
  !
  !      w_j  =  sum over l of  c_jl x^l,    c_j = basis_polynomial(u, j)
  !===================================================================!

  pure function family_interpolant(this, dt, x) result(w)

    class(family), intent(in) :: this
    real(dp)     , intent(in) :: dt(:), x
    real(dp)     , allocatable :: w(:)

    type(derivative_terms), allocatable :: u(:), c(:)
    integer                             :: n, j, l

    n = min(this % accuracy(), size(dt)) + 1
    u = nodes([(derivative_terms(dt(l), 0), l = 1, size(dt))], size(dt), n)
    allocate(w(n))
    do j = 1, n
       c = basis_polynomial(u, j - 1)
       w(j) = sum([(value(c(l)) * x**(l - 1), l = 1, n)])
    end do

  end function family_interpolant

  !===================================================================!
  ! Returns the row pattern: the offsets an edge reads and the degree at
  ! each, for the row that determines head_degree.
  !
  !      family      head degree d     reads
  !      adams(p)    0 .. top - 1      d at offset 1; d + 1 at offsets
  !                                    0 .. p - 1
  !      bdf(p)      1 .. top          d - 1 at offsets 0 .. p
  !      newmark     0 (q)             q, q', q'' at offset 1; q'' at 0
  !      newmark     1 (q')            q', q'' at offset 1; q'' at 0
  !      dirk                          no derived rows
  !===================================================================!

  pure subroutine family_row_pattern(this, head_degree, equation_degree, &
       & offset, tail_degree)

    class(family)       , intent(in)  :: this
    integer             , intent(in)  :: head_degree, equation_degree
    integer, allocatable, intent(out) :: offset(:), tail_degree(:)

    integer :: i

    call this % require_newmark_equation(equation_degree)
    select case (this % geometry)
    case (FAMILY_ADAMS)
       if (head_degree < 0 .or. head_degree >= equation_degree) then
          allocate(offset(0), tail_degree(0))
          return
       end if
       offset      = [1, (i, i = 0, this % order - 1)]
       tail_degree = [head_degree, (head_degree + 1, i = 0, this % order - 1)]
    case (FAMILY_BDF)
       if (head_degree < 1 .or. head_degree > equation_degree) then
          allocate(offset(0), tail_degree(0))
          return
       end if
       offset = [(i, i = 0, this % order)]
       allocate(tail_degree(this % order + 1), source=head_degree - 1)
    case (FAMILY_NEWMARK)
       select case (head_degree)
       case (0)
          offset      = [1, 1, 1, 0]
          tail_degree = [0, 1, 2, 2]
       case (1)
          offset      = [1, 1, 0]
          tail_degree = [1, 2, 2]
       case default
          allocate(offset(0), tail_degree(0))
       end select
    case default
       allocate(offset(0), tail_degree(0))
    end select

  end subroutine family_row_pattern

  !===================================================================!
  ! Returns the connectivity of the family over a block of n instants
  ! at nd degrees: the row pattern placed at every instant it fits
  ! behind, instant outer, degree inner, the primary degree omitted.
  ! The edge order is the order the coupling's relation is formed in.
  ! The first pass counts the edges, the second places them.
  !===================================================================!

  function family_block_connectivity(this, nd, n) result(connectivity)

    class(family), intent(in) :: this
    integer      , intent(in) :: nd, n
    type(connectivity_graph)  :: connectivity

    integer, allocatable :: tails(:), heads(:), tail_degree(:), head_degree(:)
    integer, allocatable :: offset(:), degrees_of(:)
    integer              :: primary, kk, d, e, counted, pass

    primary = this % primary_degree(nd - 1)
    do pass = 1, 2
       counted = 0
       do kk = 1, n
          do d = 0, nd - 1
             if (d == primary) cycle
             call this % row_pattern(d, nd - 1, offset, degrees_of)
             if (size(offset) == 0) cycle
             if (kk - maxval(offset) < 1) cycle
             do e = 1, size(offset)
                counted = counted + 1
                if (pass == 2) then
                   tails(counted)       = kk - offset(e)
                   heads(counted)       = kk
                   tail_degree(counted) = degrees_of(e)
                   head_degree(counted) = d
                end if
             end do
          end do
       end do
       if (pass == 1) allocate(tails(counted), heads(counted), &
            & tail_degree(counted), head_degree(counted))
    end do

    connectivity = connectivity_graph(n, tails, heads, tail_degree, head_degree)

  end function family_block_connectivity

  !===================================================================!
  ! Returns the connectivity of the tableau over one step at nd
  ! degrees, on the vertices 1 (the instant behind) and 2..s+1 (the
  ! stages, the last the instant ahead). Below the top degree, stage i
  ! reads its own degree at the instant behind and the degree above at
  ! stages 1..i:
  !
  !    Q_i = q_(k-1) + h sum_(j<=i) a_ij Q'_j ,  q_k = Q_s .
  !
  !      s = 2       vertex 1     2      3
  !                  q_(k-1)      Q_1    Q_2 = q_k
  !
  !      Q_1   <--   q_(k-1), Q'_1
  !      Q_2   <--   q_(k-1), Q'_1, Q'_2
  !
  ! The top degree has no row of the family: at every stage it is the
  ! law's own row, the law as stated. Degree outer, stage inner; within
  ! a row the instant behind precedes the stages. Each degree below the
  ! top has s (s + 3) / 2 edges.
  !===================================================================!

  function family_stage_connectivity(this, nd) result(connectivity)

    class(family), intent(in) :: this
    integer      , intent(in) :: nd
    type(connectivity_graph)  :: connectivity

    integer, allocatable :: tails(:), heads(:), tail_degree(:), head_degree(:)
    integer              :: s, d, i, j, at

    s  = size(this % b)
    at = (nd - 1) * (s * (s + 3) / 2)
    allocate(tails(at), heads(at), tail_degree(at), head_degree(at))
    at = 0
    do d = 0, nd - 2
       do i = 1, s
          call behind(1 + i)
          do j = 1, i
             at = at + 1
             tails(at) = 1 + j
             heads(at) = 1 + i
             tail_degree(at) = d + 1
             head_degree(at) = d
          end do
       end do
    end do

    connectivity = connectivity_graph(s + 1, tails, heads, tail_degree, head_degree)

  contains

    ! The edge from the instant behind, at degree d, into a vertex
    subroutine behind(head)
      integer, intent(in) :: head
      at = at + 1
      tails(at) = 1
      heads(at) = head
      tail_degree(at) = d
      head_degree(at) = d
    end subroutine behind

  end function family_stage_connectivity

  !===================================================================!
  ! Returns the dimensionless coefficient on one edge. An edge from an
  ! earlier instant, a source degree the geometry does not read, or an
  ! offset beyond the order stops the program.
  !
  !      adams(p)    1 at offset 1; the quadrature weight of offset i
  !      bdf(p)      the slope at zero of the basis of offset j; of a
  !                  blend, the weighed slopes of its families
  !      newmark     1, 1/2 - beta, beta, 1 - gamma, gamma as in its rows
  !      dirk        1 from the instant behind; a_ij from a stage
  !===================================================================!

  pure function family_edge_coefficient(this, dt, tail, head, &
       & tail_degree, head_degree) result(c)

    class(family)         , intent(in) :: this
    type(derivative_terms), intent(in) :: dt(:)
    integer               , intent(in) :: tail, head, tail_degree, head_degree
    type(derivative_terms)             :: c

    integer :: i, j, s

    select case (this % geometry)

    case (FAMILY_ADAMS)
       i = head - tail
       if (i < 0) error stop 'operation_family: an Adams edge runs from an instant later than its head'
       if (head_degree < 0) then
          error stop 'operation_family: an Adams constraint names a negative head_degree'
       end if
       if (tail_degree == head_degree) then
          if (i /= 1) error stop 'operation_family: the same degree must be read at offset one, &
               &but was read at a different offset'
          c = derivative_terms(1.0_dp, dt(head))
       else if (tail_degree == head_degree + 1) then
          if (i >= this % order) error stop 'operation_family: the quadrature must span at most &
               &p instants, but this offset reaches beyond p'
          c = integral_over_step(nodes(dt, head, this % order), i)
       else
          error stop 'operation_family: this source names neither the constraint''s degree nor &
               &one above it'
       end if

    case (FAMILY_BDF)
       j = head - tail
       if (j < 0) error stop 'operation_family: a BDF edge runs from an instant later than its head'
       if (head_degree < 1) error stop 'operation_family: a derived BDF row''s head_degree must &
            &name a derivative, but head_degree is not positive'
       if (tail_degree /= head_degree - 1) then
          error stop 'operation_family: this source does not name the degree below the one determined'
       end if
       if (j > this % order) error stop 'operation_family: this BDF row reaches beyond p instants'
       if (allocated(this % weight)) then
          ! the blend: the weighed slopes of the families that read
          ! offset j
          c = derivative_terms(0.0_dp, dt(head))
          do s = max(j, 1), size(this % weight)
             if (this % weight(s) == 0.0_dp) cycle
             c = c + this % weight(s) * slope_at_zero(nodes(dt, head, s + 1), j)
          end do
       else
          c = slope_at_zero(nodes(dt, head, this % order + 1), j)
       end if

    case (FAMILY_NEWMARK)
       if (head_degree < 0 .or. head_degree > 1) then
          error stop 'operation_family: a Newmark row must determine q or qdot; this head_degree &
               &names neither'
       end if
       if (tail /= head .and. tail /= head - 1) then
          error stop 'operation_family: a Newmark row must read the current or previous instant; &
               &this tail names neither'
       end if
       if (tail == head) then
          if (tail_degree /= 2) then
             error stop 'operation_family: Newmark must read the current acceleration here, but &
                  &tail_degree names a different derivative'
          end if
          if (head_degree == 0) then
             c = derivative_terms(this % beta, dt(head))
          else
             c = derivative_terms(this % gamma, dt(head))
          end if
       else
          select case (head_degree)
          case (0)
             select case (tail_degree)
             case (0, 1)
                c = derivative_terms(1.0_dp, dt(head))
             case (2)
                c = derivative_terms(0.5_dp - this % beta, dt(head))
             case default
                error stop 'operation_family: a Newmark value row must read q, qdot or qddot; &
                     &this tail_degree names none of them'
             end select
          case (1)
             select case (tail_degree)
             case (1)
                c = derivative_terms(1.0_dp, dt(head))
             case (2)
                c = derivative_terms(1.0_dp - this % gamma, dt(head))
             case default
                error stop 'operation_family: a Newmark velocity row must read qdot or qddot; &
                     &this tail_degree names neither'
             end select
          end select
       end if

    case default
       s = size(this % b)
       if (head == 1 .or. head > 1 + s .or. tail > 1 + s) then
          error stop 'operation_family: this edge runs into the instant behind, or names a vertex &
               &beyond the stages, which a staged family does not permit'
       end if
       if (tail == 1) then
          if (tail_degree /= head_degree) then
             error stop 'operation_family: the instant behind must be read at the constraint''s &
                  &degree; tail_degree and head_degree differ here'
          end if
          c = derivative_terms(1.0_dp, dt(head))
          return
       end if
       if (tail_degree /= head_degree + 1) then
          error stop 'operation_family: a stage must be read at the degree above the &
               &constraint''s; tail_degree does not name that degree here'
       end if
       j = tail - 1
       i = head - 1
       if (j > i) error stop 'operation_family: a stage must read stages at or before it; this &
            &one reads a later stage'
       c = derivative_terms(this % a(i, j), dt(head))

    end select

  end function family_edge_coefficient

  !===================================================================!
  ! Returns the n Lagrange nodes ending at instant k, scaled by dt(k)
  ! and negated so that the step just taken is the interval [-1, 0]:
  ! u_0 = 0 and u_j = u_(j-1) - dt(k - j + 1) / dt(k). A step read that
  ! is not positive stops the program.
  !===================================================================!

  pure function nodes(dt, k, n) result(u)

    type(derivative_terms), intent(in) :: dt(:)
    integer               , intent(in) :: k, n
    type(derivative_terms)             :: u(0:n-1)

    integer :: j

    do j = k - n + 2, k
       if (value(dt(j)) <= 0.0_dp) then
          error stop 'operation_family: one of the time steps behind instant k is not positive'
       end if
    end do
    u(0) = derivative_terms(0.0_dp, dt(k))
    do j = 1, n - 1
       u(j) = u(j - 1) - dt(k - j + 1) / dt(k)
    end do

  end function nodes

  !===================================================================!
  ! Returns the n Lagrange nodes at the instants 1 .. n of a step k
  ! below n, in the order of the complete rule (k, k - 1, .., 1,
  ! k + 1, .., n), scaled by dt(k) so that the step just taken is
  ! [-1, 0]: the instants behind by the backward recurrence of nodes,
  ! those ahead by the steps following k. A step read that is not
  ! positive stops the program.
  !===================================================================!

  pure function nodes_ahead(dt, k, n) result(u)

    type(derivative_terms), intent(in) :: dt(:)
    integer               , intent(in) :: k, n
    type(derivative_terms)             :: u(0:n-1)

    integer :: j

    do j = 2, n
       if (value(dt(j)) <= 0.0_dp) then
          error stop 'operation_family: one of the time steps among the first n is not positive'
       end if
    end do
    u(0:k-1) = nodes(dt, k, k)
    u(k) = derivative_terms(0.0_dp, dt(k)) + dt(k + 1) / dt(k)
    do j = k + 2, n
       u(j - 1) = u(j - 2) + dt(j) / dt(k)
    end do

  end function nodes_ahead

  !===================================================================!
  ! Returns the slope at zero of the j-th Lagrange basis function
  ! through the nodes u: the coefficient of x in its monomial
  ! coefficients, zero through one node
  !
  !      l_j'(0)  =  c_j1,    c_j = basis_polynomial(u, j)
  !===================================================================!

  pure function slope_at_zero(u, j) result(s)

    type(derivative_terms), intent(in) :: u(0:)
    integer               , intent(in) :: j
    type(derivative_terms)             :: s

    type(derivative_terms) :: c(0:ubound(u, 1))

    c = basis_polynomial(u, j)
    s = derivative_terms(0.0_dp, u(j))
    if (ubound(u, 1) >= 1) s = c(1)

  end function slope_at_zero

  !===================================================================!
  ! Returns the monomial coefficients of the j-th Lagrange basis
  ! function through the nodes u, by repeated multiplication of the
  ! linear factors (x - u_m)/(u_j - u_m)
  !===================================================================!

  pure function basis_polynomial(u, j) result(c)

    type(derivative_terms), intent(in) :: u(0:)
    integer               , intent(in) :: j
    type(derivative_terms)             :: c(0:ubound(u, 1))

    type(derivative_terms) :: shifted(0:ubound(u, 1))
    integer                :: m, l, n

    n = ubound(u, 1)
    do l = 0, n
       c(l) = derivative_terms(0.0_dp, u(j))
    end do
    c(0) = derivative_terms(1.0_dp, u(j))
    do m = 0, n
       if (m == j) cycle
       shifted(0) = derivative_terms(0.0_dp, u(j))
       do l = 1, n
          shifted(l) = c(l - 1)
       end do
       do l = 0, n
          c(l) = (shifted(l) - u(m) * c(l)) / (u(j) - u(m))
       end do
    end do

  end function basis_polynomial

  !===================================================================!
  ! Returns the integral over [-1, 0] of the j-th Lagrange basis
  ! function through the nodes u: the integral of x^n there is
  ! (-1)^n / (n + 1)
  !===================================================================!

  pure function integral_over_step(u, j) result(w)

    type(derivative_terms), intent(in) :: u(0:)
    integer               , intent(in) :: j
    type(derivative_terms)             :: w

    type(derivative_terms) :: c(0:ubound(u, 1))
    integer                :: n

    c = basis_polynomial(u, j)
    w = derivative_terms(0.0_dp, u(j))
    do n = 0, ubound(u, 1)
       w = w + (real((-1)**n, dp) / real(n + 1, dp)) * c(n)
    end do

  end function integral_over_step

  !===================================================================!
  ! Returns Alexander's two-stage SDIRK of order two, L-stable and
  ! stiffly accurate, g = 1 - 1/sqrt(2)
  !
  !      g | g
  !      1 | 1 - g    g
  !      --+------------
  !        | 1 - g    g
  !===================================================================!

  function alexander_two_stage() result(this)

    type(family) :: this
    real(dp)     :: g

    g = 1.0_dp - 1.0_dp / sqrt(2.0_dp)
    this = dirk_family(reshape([g, 1.0_dp - g, 0.0_dp, g], [2, 2]), [1.0_dp - g, g])

  end function alexander_two_stage

  !===================================================================!
  ! Returns Alexander's three-stage SDIRK of order three, L-stable and
  ! stiffly accurate, g the root of g^3 - 3 g^2 + 3 g / 2 - 1/6 = 0 in
  ! (1/6, 1/2), b_1 = -(6 g^2 - 16 g + 1) / 4 and b_2 = (6 g^2 - 20 g
  ! + 5) / 4
  !
  !        g     | g
  !      (1+g)/2 | (1-g)/2    g
  !        1     | b_1        b_2    g
  !      --------+---------------------
  !              | b_1        b_2    g
  !===================================================================!

  function alexander_three_stage() result(this)

    type(family) :: this
    real(dp)     :: g, b1, b2

    g  = 0.4358665215084589994160194_dp
    b1 = -(6.0_dp * g**2 - 16.0_dp * g + 1.0_dp) / 4.0_dp
    b2 = (6.0_dp * g**2 - 20.0_dp * g + 5.0_dp) / 4.0_dp
    this = dirk_family(reshape( &
         & [g,      (1.0_dp - g) / 2.0_dp, b1, &
         &  0.0_dp, g,                     b2, &
         &  0.0_dp, 0.0_dp,                g], [3, 3]), [b1, b2, g])

  end function alexander_three_stage

  !===================================================================!
  ! Returns the tabulated DIRK family of an order, each stiffly
  ! accurate: Alexander's two stages at two, Alexander's three stages
  ! at three, and Hairer and Wanner's five stages at four. Another
  ! order stops the program.
  !===================================================================!

  function dirk_of_order(order) result(this)

    integer, intent(in) :: order
    type(family)        :: this

    character(len=250) :: message

    select case (order)
    case (2)
       this = alexander_two_stage()
    case (3)
       this = alexander_three_stage()
    case (4)
       this = hairer_wanner_five_stage()
    case default
       write(message,'(a,i0)') 'operation_family: a DIRK tableau is tabulated at orders 2, 3 and 4; &
            &order = ', order
       error stop trim(message)
    end select

  end function dirk_of_order

  !===================================================================!
  ! Creates a chain of families, one first instant per scheme, from(1)
  ! one and the list rising
  !===================================================================!

  function create_chain(schemes, from) result(this)

    type(family), intent(in) :: schemes(:)
    integer     , intent(in) :: from(:)
    type(chain)              :: this

    integer            :: k
    character(len=250) :: message

    if (size(schemes) /= size(from)) then
       write(message,'(a,i0,a,i0)') 'operation_family: a chain requires one first instant per &
            &scheme; size(schemes) = ', size(schemes), ', size(from) = ', size(from)
       error stop trim(message)
    end if
    if (size(from) < 1 .or. from(1) /= 1) then
       error stop 'operation_family: a chain begins at the first instant'
    end if
    do k = 2, size(from)
       if (from(k) <= from(k - 1)) then
          write(message,'(a,i0,a,i0,a,i0)') 'operation_family: the first instants of a chain rise; &
               &from(', k - 1, ') = ', from(k - 1), ', from(k) = ', from(k)
          error stop trim(message)
       end if
    end do
    this % scheme = schemes
    this % from   = from

  end function create_chain

  !===================================================================!
  ! Creates the family of a scheme by its name, dirk, bdf, bdf_blend
  ! or adams, and its order; bdf_blend of order p is the blend of
  ! bdf(p) and bdf(p + 1) cancelling the leading term of their
  ! dissipation. Invalid input: another name, which stops the program, or
  ! an order its constructor refuses.
  !===================================================================!

  function family_of_scheme(scheme, order) result(this)

    character(len=*), intent(in) :: scheme
    integer         , intent(in) :: order
    type(family)                 :: this

    select case (trim(scheme))
    case ('dirk')
       this = dirk(order)
    case ('bdf')
       this = bdf(order)
    case ('bdf_blend')
       this = blend(of=[bdf(order), bdf(order + 1)], cancelling=DISSIPATION)
    case ('adams')
       this = adams(order)
    case default
       error stop 'operation_family: a scheme is named ' // FAMILY_NAMES // '; scheme = ' // trim(scheme)
    end select

  end function family_of_scheme

  !===================================================================!
  ! Creates the chain of a march by a family, stated for its first
  ! instants and extended to any count by extension: dirk(2) on the
  ! first instant, which takes no step and bears the initial data; then,
  ! for a family that reads instants behind its step, a start on each
  ! step until it has them, by the DIRK of its order (2 to 4) or by its
  ! own lower orders, each the highest the instants behind it admit;
  ! then the family. A one-step family follows the first instant at
  ! once.
  !
  !      of bdf(2), START_BY_LOWER_ORDERS    dirk(2)  bdf(1)   bdf(2)
  !      of bdf(2), START_BY_DIRK            dirk(2)  dirk(2)  bdf(2)
  !      of dirk(4)                          dirk(2)  dirk(4)
  !===================================================================!

  function create_march_chain(of, start) result(this)

    type(family), intent(in) :: of
    integer     , intent(in) :: start
    type(chain)              :: this

    type(family), allocatable :: blocks(:)
    type(family)              :: lower
    integer                   :: depth, i, k, p

    if (start /= START_BY_DIRK .and. start /= START_BY_LOWER_ORDERS) then
       error stop 'operation_family: a march starts by START_BY_DIRK or START_BY_LOWER_ORDERS'
    end if
    if (of % geometry /= FAMILY_ADAMS .and. of % geometry /= FAMILY_BDF) then
       this = chain([dirk(2), of], from=[1, 2])
       return
    end if
    depth = of % history_depth(1)
    allocate(blocks(depth + 1))
    blocks(1) = dirk(2)
    do i = 2, depth
       if (start == START_BY_DIRK) then
          blocks(i) = dirk(min(4, max(2, of % order)))
          cycle
       end if
       ! the highest order of the family whose history the i - 1
       ! instants behind the step admit
       do p = of % order, 1, -1
          if (of % geometry == FAMILY_BDF) then
             lower = bdf(p)
          else
             lower = adams(p)
          end if
          if (lower % history_depth(1) <= i - 1) exit
       end do
       blocks(i) = lower
    end do
    blocks(depth + 1) = of
    this = chain(blocks, from=[(k, k = 1, depth + 1)])

  end function create_march_chain

  !===================================================================!
  ! Returns the number of blocks of the chain
  !===================================================================!

  pure integer function num_blocks(this)
    class(chain), intent(in) :: this
    num_blocks = size(this % scheme)
  end function num_blocks

  !===================================================================!
  ! Returns the chain at another count of instants: a chain of one
  ! block per instant, whose blocks from the m-th to the last are of
  ! one family, extends to n instants, one block per instant, the
  ! blocks from the m-th of that family; below m it is the first n
  ! blocks, the start cut short. A chain is so stated once, by its
  ! start and the family that follows, for every count of instants,
  ! without an implied-do that may be empty: gfortran 15.2 reads and
  ! frees an element never constructed in an array constructor of a
  ! type with an allocatable component whose last item is an implied-do
  ! over an empty range, as [dirk(2), bdf(1), (bdf(2), k = 3, 2)].
  ! Invalid input: a chain of another form, which is written for its
  ! count, or n below one.
  !
  !      given       dirk(2) bdf(1)  bdf(2)                 m = 3
  !      n = 5       dirk(2) bdf(1)  bdf(2)  bdf(2)  bdf(2)
  !      n = 2       dirk(2) bdf(1)
  !===================================================================!

  function chain_extension(this, n) result(extended)

    class(chain), intent(in) :: this
    integer     , intent(in) :: n
    type(chain)              :: extended

    integer            :: nb, m, k
    character(len=250) :: message

    nb = size(this % scheme)
    if (any(this % from /= [(k, k = 1, nb)])) then
       error stop 'operation_family: a chain extends to another count of instants with one block per instant'
    end if
    m = nb
    do while (m > 1)
       if (.not. this % scheme(m - 1) == this % scheme(nb)) exit
       m = m - 1
    end do
    if (n < 1) then
       write(message,'(a,i0)') 'operation_family: a chain extends to one instant at least; count = ', n
       error stop trim(message)
    end if
    if (n < m) then
       extended % scheme = this % scheme(1:n)
       extended % from = [(k, k = 1, n)]
       return
    end if
    allocate(extended % scheme(n))
    extended % scheme(1:m - 1) = this % scheme(1:m - 1)
    do k = m, n
       extended % scheme(k) = this % scheme(nb)
    end do
    extended % from = [(k, k = 1, n)]

  end function chain_extension

  !===================================================================!
  ! Returns whether two families are one: geometry, order, pair,
  ! tableau and blend alike
  !===================================================================!

  elemental logical function family_equal(a, b)

    class(family), intent(in) :: a, b

    family_equal = a % geometry == b % geometry .and. a % order == b % order .and. a % beta == b % beta &
         & .and. a % gamma == b % gamma .and. size(a % b) == size(b % b) &
         & .and. (allocated(a % weight) .eqv. allocated(b % weight))
    if (family_equal) family_equal = all(a % a == b % a) .and. all(a % b == b % b)
    if (family_equal .and. allocated(a % weight)) family_equal = all(a % weight == b % weight)

  end function family_equal

  !===================================================================!
  ! Returns whether two chains are one: the same first instants, each
  ! block of the same family
  !===================================================================!

  pure logical function chain_equal(a, b)

    class(chain), intent(in) :: a, b

    integer :: k

    chain_equal = size(a % from) == size(b % from)
    if (.not. chain_equal) return
    chain_equal = all(a % from == b % from) .and. all([(a % scheme(k) == b % scheme(k), k = 1, size(a % from))])

  end function chain_equal

  !===================================================================!
  ! Returns what a march by the family should know of it, '' for
  ! nothing: Adams-Moulton above order two, whose sigma has a root
  ! outside the unit circle, of modulus 1.72, 2.37, 2.98 and 3.56 at
  ! orders three to six (the largest root of the polynomial of its
  ! derivative weights). It is a property of the family, stated, and
  ! no refusal: whether a law meets that root is the law's.
  !===================================================================!

  function family_caution(this) result(text)

    class(family), intent(in)     :: this
    character(len=:), allocatable :: text

    real(dp), parameter :: root(3:6) = [1.72_dp, 2.37_dp, 2.98_dp, 3.56_dp]
    character(len=64)   :: modulus, order

    text = ''
    if (this % geometry /= FAMILY_ADAMS .or. this % order < 3) return
    if (this % order <= 6) then
       write(modulus, '(a,f4.2)') 'a root of modulus ', root(this % order)
    else
       modulus = 'a root outside the unit circle'
    end if
    write(order, '(i0)') this % order
    text = 'adams-moulton of order ' // trim(order) // ': its sigma has ' // &
         & trim(modulus) // ', so that a component an algebraic law fixes through the weighted derivatives &
         &(a multiplier in a differential row, a joint, the norm of a rotation) grows by that factor a step &
         &and its block turns singular. A law stated in an algebraic row alone keeps the order'

  end function family_caution

  !===================================================================!
  ! Returns the cautions of the chain's families, each once and a
  ! line each, '' for none
  !===================================================================!

  function chain_caution(this) result(text)

    class(chain), intent(in)      :: this
    character(len=:), allocatable :: text

    character(len=:), allocatable :: one
    integer                       :: k

    text = ''
    do k = 1, size(this % scheme)
       one = this % scheme(k) % caution()
       if (len(one) == 0) cycle
       if (index(text, one) > 0) cycle
       if (len(text) > 0) text = text // new_line('a')
       text = text // one
    end do

  end function chain_caution

  !===================================================================!
  ! Returns the family of the block that marches into instant k: the
  ! last block whose first instant is at most k
  !===================================================================!

  function chain_family_at(this, k) result(scheme)

    class(chain), intent(in) :: this
    integer     , intent(in) :: k
    type(family)             :: scheme

    scheme = this % scheme(count(this % from <= k))

  end function chain_family_at

  !===================================================================!
  ! Returns the solves of the steps of a chain of one block per
  ! instant: the stages of each step's family
  !===================================================================!

  integer function chain_work(this) result(work)

    class(chain), intent(in) :: this

    integer :: k

    work = 0
    do k = 2, this % num_blocks()
       work = work + this % scheme(k) % num_stages()
    end do

  end function chain_work

  !===================================================================!
  ! Returns the families of the steps of a chain of one block per
  ! instant, each run of one family by its name, its order and the
  ! steps it takes: ' name(p) xm' for each run, the order by its digit,
  ! nine at most
  !===================================================================!

  function chain_runs(this) result(line)

    class(chain), intent(in)      :: this
    character(len=:), allocatable :: line

    character(len=16) :: steps
    character(len=1)  :: order
    integer           :: k, first

    line  = ''
    first = 2
    do k = 2, this % num_blocks()
       if (k < this % num_blocks()) then
          if (trim(this % scheme(k + 1) % name()) == trim(this % scheme(first) % name()) .and. &
               & this % scheme(k + 1) % accuracy() == this % scheme(first) % accuracy()) cycle
       end if
       write(steps, '(i0)') k - first + 1
       write(order, '(i1)') min(this % scheme(first) % accuracy(), 9)
       line  = line // ' ' // trim(this % scheme(first) % name()) // '(' // order // ') x' // trim(steps)
       first = k + 1
    end do

  end function chain_runs

  !===================================================================!
  ! Returns the common refinement of chains over the same instants:
  ! every first instant of every chain, each block of the family of
  ! the first chain that marches by stages there, of the first chain's
  ! family where none does. A family marching by stages gives the
  ! block its moments; two such families of different stages in one
  ! block stop the program.
  !
  !      chain 1     dirk(2)          | bdf(2)
  !      chain 2     dirk(2)                       | dirk(3)
  !      refinement  dirk(2)          | dirk(2)    | dirk(3)
  !===================================================================!

  function refinement(chains) result(this)

    type(chain), intent(in) :: chains(:)
    type(chain)             :: this

    type(family) :: scheme
    integer      :: b, k, staged

    this % from = chains(1) % from
    do k = 2, size(chains)
       this % from = [this % from, pack(chains(k) % from, [(all(this % from /= chains(k) % from(b)), &
            & b = 1, size(chains(k) % from))])]
    end do
    this % from = sorted(this % from)
    allocate(this % scheme(size(this % from)))
    do b = 1, size(this % from)
       this % scheme(b) = chains(1) % family_at(this % from(b))
       staged = 0
       do k = 1, size(chains)
          scheme = chains(k) % family_at(this % from(b))
          if (scheme % geometry /= FAMILY_DIRK) cycle
          if (staged > 0 .and. .not. scheme == this % scheme(b)) then
             error stop 'operation_family: the families of a block that march by stages are one family'
          end if
          staged = k
          this % scheme(b) = scheme
       end do
    end do

  contains

    ! The instants in rising order
    pure function sorted(from) result(rising)
      integer, intent(in)  :: from(:)
      integer              :: rising(size(from))
      integer              :: i
      do i = 1, size(from)
         rising(count(from < from(i)) + 1) = from(i)
      end do
    end function sorted

  end function refinement


  !===================================================================!
  ! Returns Hairer and Wanner's five-stage L-stable SDIRK of order
  ! four, every diagonal entry 1/4, its weights its last row (stiffly
  ! accurate)
  !===================================================================!

  function hairer_wanner_five_stage() result(this)

    type(family) :: this
    real(dp)     :: a(5, 5)

    a = 0.0_dp
    a(1, 1:1) = [1.0_dp / 4.0_dp]
    a(2, 1:2) = [1.0_dp / 2.0_dp, 1.0_dp / 4.0_dp]
    a(3, 1:3) = [17.0_dp / 50.0_dp, -1.0_dp / 25.0_dp, 1.0_dp / 4.0_dp]
    a(4, 1:4) = [371.0_dp / 1360.0_dp, -137.0_dp / 2720.0_dp, 15.0_dp / 544.0_dp, 1.0_dp / 4.0_dp]
    a(5, 1:5) = [25.0_dp / 24.0_dp, -49.0_dp / 48.0_dp, 125.0_dp / 16.0_dp, -85.0_dp / 12.0_dp, &
         &       1.0_dp / 4.0_dp]
    this = dirk_family(a, a(5, :))

  end function hairer_wanner_five_stage

  !===================================================================!
  ! Returns the enrichment of a family: the family of the same geometry
  ! one order higher, adams(p + 1) for adams(p), bdf(p + 1) for
  ! bdf(p) and for a blend of order p, for a tableau of order q the tabulated DIRK of order q + 1,
  ! its order read from the order conditions of the tableau. Invalid
  ! input: bdf(6), above which the BDF families are not zero-stable;
  ! Newmark; a tableau of order four, above the tabulated ones.
  !===================================================================!

  function family_enrichment(this) result(enriched)

    class(family), intent(in) :: this
    type(family)              :: enriched

    select case (this % geometry)
    case (FAMILY_ADAMS)
       enriched = adams_family(this % order + 1)
    case (FAMILY_BDF)
       if (this % order >= 6) then
          error stop 'operation_family: the enrichment of bdf(6) would be bdf(7), which is not zero-stable'
       end if
       enriched = bdf_family(this % accuracy() + 1)
    case (FAMILY_DIRK)
       enriched = dirk_of_order(this % tableau_order() + 1)
    case default
       error stop 'operation_family: Newmark has no enrichment of its own geometry'
    end select

  end function family_enrichment

  !===================================================================!
  ! Returns the chain of the enrichments, block by block, on the same
  ! instants
  !===================================================================!

  function chain_enrichment(this) result(enriched)

    class(chain), intent(in) :: this
    type(chain)              :: enriched

    integer :: b

    allocate(enriched % scheme(size(this % scheme)))
    do b = 1, size(this % scheme)
       enriched % scheme(b) = this % scheme(b) % family_enrichment()
    end do
    enriched % from = this % from

  end function chain_enrichment

  !===================================================================!
  ! Returns the classical order of a tableau, to four: the highest q
  ! whose order conditions are all met, c the row sums of a,
  !
  !      order 1     sum b = 1
  !      order 2     b . c = 1/2
  !      order 3     b . c^2 = 1/3            b . a c = 1/6
  !      order 4     b . c^3 = 1/4            b . (c a c) = 1/8
  !                  b . a c^2 = 1/12         b . a a c = 1/24
  !
  ! A condition is met to the rounding of its sum: n epsilon times the
  ! sum of the magnitudes of its n terms, and of the rational it
  ! equals.
  !===================================================================!

  pure integer function tableau_order(this)

    class(family), intent(in) :: this

    real(dp), allocatable :: c(:)
    integer               :: s, i, j, k

    s = size(this % b)
    c = [(sum(this % a(i, :)), i = 1, s)]
    tableau_order = 0
    if (.not. satisfied(this % b, 1.0_dp)) return
    tableau_order = 1
    if (.not. satisfied(this % b * c, 0.5_dp)) return
    tableau_order = 2
    if (.not. (satisfied(this % b * c**2, 1.0_dp / 3.0_dp) .and. &
         & satisfied([((this % b(i) * this % a(i, j) * c(j), i = 1, s), j = 1, s)], 1.0_dp / 6.0_dp))) return
    tableau_order = 3
    if (.not. (satisfied(this % b * c**3, 0.25_dp) .and. &
         & satisfied([((this % b(i) * c(i) * this % a(i, j) * c(j), i = 1, s), j = 1, s)], 0.125_dp) .and. &
         & satisfied([((this % b(i) * this % a(i, j) * c(j)**2, i = 1, s), j = 1, s)], 1.0_dp / 12.0_dp) .and. &
         & satisfied([(((this % b(i) * this % a(i, j) * this % a(j, k) * c(k), i = 1, s), j = 1, s), k = 1, s)], &
         &           1.0_dp / 24.0_dp))) return
    tableau_order = 4

  contains

    ! Whether the terms sum to the rational to the rounding of the sum
    pure logical function satisfied(terms, rational)
      real(dp), intent(in) :: terms(:), rational
      satisfied = abs(sum(terms) - rational) <= real(size(terms) + 1, dp) * epsilon(1.0_dp) &
           & * (sum(abs(terms)) + abs(rational))
    end function satisfied

  end function tableau_order

  !===================================================================!
  ! Returns whether a family marches by stages: it does when no
  ! derived row of its own determines a component below the top
  ! degree, so that the tableau's stages determine the step
  !===================================================================!

  logical function family_marches_by_stages(this, nd) result(marches_by_stages)

    class(family), intent(in) :: this
    integer      , intent(in) :: nd

    integer, allocatable :: offset(:), degrees(:)
    integer              :: d

    marches_by_stages = .true.
    do d = 0, nd - 1
       if (d == this % primary_degree(nd - 1)) cycle
       call this % row_pattern(d, nd - 1, offset, degrees)
       if (size(offset) > 0) marches_by_stages = .false.
    end do

  end function family_marches_by_stages

end module operation_family
