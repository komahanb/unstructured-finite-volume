!=====================================================================!
! Module that states level 2 of the stratification, the fitting
! family.
!
! Two abstractions, from the form-and-coefficients principle: an
! expansion has a form, which functions are in the basis, and
! coefficients, the weights computed within that form. The two change
! at different rates and belong to different types:
!
!      fit ·············· the coefficient sector, fast: given a form
!                         and a set of positions, find the weights
!                         that reproduce the target exactly on the
!                         form's span. A fit is an operation on the
!                         point set, and its solve is a minimization
!                         solved by the level's own solver, never by
!                         an explicit formula.
!
!      form_optimizer ··· the form sector, slow: it controls fits,
!                         adjusting which basis members are active,
!                         removing members the points cannot resolve
!                         and adding members the residual requires. A
!                         form change is a re-typing event; the fit
!                         then operates within the new form.
!
! The form is defined one level down, as its own type: a fit stores a
! form as an operator stores coefficients. Polynomial or wave, the fit
! is independent of the basis: it evaluates the form it was given and
! computes the coefficients. There is one concrete fit; the variation
! is defined on the form.
!
!      B(m,j) = basis_m(x_j)        r(m) = scale * d(basis_m)/dn |at
!      (B W B^T) lambda = r         w = W B^T lambda
!
! with W the diagonal of the point weights, the inverse squared
! distances of the points from the target, raised to the order m of
! the derivative where the points are more than the form's members:
!
!            x_1     x_2
!               \   /             the positions x_j around the target at,
!       x_4 ---- at ---- x_3      each weighted 1 / max(|x_j - at|^2,
!                                 the nearest such distance)^m
!
! A datum. A fit may read, beside the values at the points, a
! derivative of the function at the target, its multi-index the datum:
! the last point is then the target itself, and its column of B is the
! members' derivative there in place of their values, weighted as the
! nearest point, so that a second derivative at a point on a face
! reads the slope a condition states there (a fit of Hermite):
!
!      u_xx(at)  =  sum over j of w_j u(x_j)  +  w_d u_x(at)
!
! Where the points are as many as the members the weights are the one
! fit and the weight chooses nothing. Where they are more, the weight
! chooses the weights of least weighted norm, and a fitted second
! derivative weighted by the inverse squared distance alone reaches the
! far points enough that the laplacian's symbol on a uniform grid is
! positive at its high wavenumbers, +2.03 / h^2 of degree 4 in the
! plane, so that a march grows; weighted by its square, of degrees 4, 6
! and 8, the symbol is not positive.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_fitting

  use util_precision              , only : dp, spacing_at_one
  use operation_action            , only : operation, contract
  use operation_action            , only : binding, bound_real_vector
  use operation_action            , only : emit
  use view_directed               , only : directed_graph
  use field_calculus              , only : field, FIELD_REAL
  use graph_fractal               , only : graph
  use field_forms                 , only : form
  use field_stored                , only : stored_field
  use view_directed_stored        , only : stored_directed_graph
  use operation_stencil           , only : stencil
  use operation_conjugate_gradient, only : conjugate_gradient

  implicit none

  private

  public :: fit
  public :: form_optimizer

  !-------------------------------------------------------------------!
  ! Type that models the fit, the one concrete. The target is stored
  ! as components, and the shape is stored: a level-1 form whose
  ! membership the form sector writes and this fit respects. The form
  ! is a support, and its members specify which table entries are
  ! active.
  !-------------------------------------------------------------------!

  type, extends(operation) :: fit

     class(form), allocatable :: shape

     real(dp), allocatable :: at(:)
     real(dp)              :: direction(3) = [1.0_dp, 0.0_dp, 0.0_dp]
     real(dp)              :: scale        = 1.0_dp
     ! the derivative multi-index the fit reads, in place of the slope
     ! along the direction, when given
     integer, allocatable  :: orders(:)
     ! the multi-index of a derivative at the target the fit reads as
     ! its last point, when given
     integer, allocatable  :: datum(:)

   contains

     procedure :: name    => fit_name
     procedure :: apply   => fit_apply
     procedure :: weights => fit_weights

  end type fit

  interface fit
     module procedure create_fit
  end interface fit

  !-------------------------------------------------------------------!
  ! Type that models the form optimizer: it stores no state of its
  ! own; it evaluates a form on a point set and adjusts the member set
  !-------------------------------------------------------------------!

  type, abstract :: form_optimizer

   contains

     ! Deferred procedures
     procedure(adapt_interface), deferred :: adapt

  end type form_optimizer

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for adapting a form's member set to a point set
     !----------------------------------------------------------------!

     subroutine adapt_interface(this, shape, positions)
       import :: form_optimizer, form, dp
       class(form_optimizer), intent(in)    :: this
       class(form)          , intent(inout) :: shape
       real(dp)             , intent(in)    :: positions(:)
     end subroutine adapt_interface

  end interface

  public :: pruner

  !-------------------------------------------------------------------!
  ! Type that models the pruner, the form family's first concretion.
  !
  ! The simplest form decision, made a type: a basis member the points
  ! cannot resolve, one whose column of values vanishes on the whole
  ! point set, is removed from the member set before any fit runs.
  ! What was previously a pivot test inside a solve is now a form
  ! change, owned by the sector that changes forms, at the lower rate
  ! of form changes.
  !-------------------------------------------------------------------!

  type, extends(form_optimizer) :: pruner

     real(dp) :: threshold = spacing_at_one

   contains

     procedure :: adapt

  end type pruner

contains

  !===================================================================!
  ! Creates a fit of a form at the target, along a direction, with a
  ! scale and, when given, the multi-index of the derivative it reads
  ! in place of the slope, and that of a derivative at the target it
  ! reads as its last point
  !===================================================================!

  type(fit) function create_fit(shape, at, direction, scale, orders, datum) result(this)

    class(form), intent(in)           :: shape
    real(dp)   , intent(in)           :: at(:)
    real(dp)   , intent(in)           :: direction(3)
    real(dp)   , intent(in), optional :: scale
    integer    , intent(in), optional :: orders(:), datum(:)

    character(len=250) :: message

    allocate(this % shape, source=shape)
    this % at        = at
    this % direction = direction
    if (present(scale)) this % scale = scale
    if (present(orders)) then
       if (size(orders) /= shape % dimension() .or. any(orders < 0)) then
          write(message,'(a,i0,a,i0,a,i0)') 'fitting: one order per coordinate of the form is &
               &required, none negative; size(orders) = ', size(orders), ', dimension = ', &
               & shape % dimension(), ', minval(orders) = ', minval(orders)
          error stop trim(message)
       end if
       this % orders = orders
    end if
    if (present(datum)) this % datum = datum

    ! One argument: the field the form is fitted to. Its entries are
    ! the points of the point set and its components are their
    ! coordinates, so the count is the dimension of the space the form
    ! spans and not one. A form over a line takes one component and a
    ! form over a plane takes two, and stating one for both rejects
    ! every fit above a line.
    call this % declare_arguments(1, [contract(FIELD_REAL, shape % dimension())])

  end function create_fit

  !===================================================================!
  ! Returns the name of the fit
  !===================================================================!

  pure function fit_name(this) result(name)

    class(fit)      , intent(in)  :: this
    character(len=:), allocatable :: name

    name = 'fit over ' // merge('a stored form', 'no form yet  ', &
         & allocated(this % shape))

  end function fit_name

  !===================================================================!
  ! Returns the weights of the fit on the points pts, size(this % at)
  ! coordinates per point: one weight per point
  !===================================================================!

  function fit_weights(this, pts) result(w)

    class(fit), intent(in) :: this
    real(dp)  , intent(in) :: pts(:)
    real(dp), allocatable  :: w(:)

    type(stored_directed_graph) :: constellation
    type(stored_field)          :: positions
    class(field), allocatable   :: fitted

    ! The points as the vertices of a graph without edges
    constellation = stored_directed_graph(size(pts) / size(this % at), tails=[integer ::], heads=[integer ::])
    positions = stored_field('positions', constellation % vertex_set(), constellation % num_vertices(), &
         & num_components=size(this % at))
    call positions % set_real_vector(pts)
    call this % apply(constellation, this % bind([positions]), fitted)
    call fitted % real_vector(w)

  end function fit_weights

  !===================================================================!
  ! Applies the fit: positions in, weights out. The conditions respect
  ! the member set, and the dual (B W B^T) lambda = r is passed to the
  ! level's own solver, the conjugate gradient iteration.
  !===================================================================!

  subroutine fit_apply(this, input_graph, inputs, output)

    class(fit)               , intent(in)           :: this
    class(directed_graph)    , intent(in)           :: input_graph
    type(binding)            , intent(in), optional :: inputs(:)
    class(field), allocatable, intent(inout)        :: output

    type(stored_field)       :: out
    type(stencil)            :: dual
    type(conjugate_gradient) :: solver
    real(dp), allocatable    :: positions(:), w(:), b(:,:), bw(:,:)
    real(dp), allocatable    :: g(:,:), r(:), lam(:), point_weight(:), diagonal(:)
    integer , allocatable    :: member_list(:), axis(:)
    real(dp), allocatable    :: first(:)
    logical , allocatable    :: active(:)
    real(dp)                 :: achieved, d2, nearest
    integer                  :: npts, nc, i, j, d, power
    character(len=250)       :: message

    npts = input_graph % num_vertices()

    allocate(w(npts))
    w = 0.0_dp

    if (present(inputs)) then
       call bound_real_vector(inputs, this % argument(1), positions)

       d = this % shape % dimension()
       if (size(this % at) /= d .or. size(positions) /= d * npts) then
          write(message,'(a,i0,a,i0,a,i0)') 'fitting: the form, the target and the positions &
               &must read one dimension; dimension = ', d, ', size(at) = ', size(this % at), &
               & ', size(positions) = ', size(positions)
          error stop trim(message)
       end if

       nc = this % shape % num_members()
       allocate(b(nc, npts), g(nc, nc), r(nc), lam(nc))

       ! The distance weight: a point's weight is the inverse of its
       ! squared distance from the target, raised to the derivative's
       ! order where the points are more than the members; the target's
       ! own point, when it is a member, is weighted as the nearest
       ! neighbour
       allocate(point_weight(npts))
       nearest = huge(1.0_dp)
       do j = 1, npts
          call this % shape % values(positions(d * (j - 1) + 1 : d * j), &
               & this % at, b(:, j))
          d2 = sum((positions(d * (j - 1) + 1 : d * j) - this % at)**2)
          point_weight(j) = d2
          if (d2 > 0.0_dp) nearest = min(nearest, d2)
       end do
       ! the datum, the last point: the members' derivative at the
       ! target, weighted as the nearest point
       if (allocated(this % datum)) then
          call this % shape % derivatives(this % at, this % at, this % datum, b(:, npts))
          point_weight(npts) = 0.0_dp
       end if
       power = 1
       call this % shape % members(member_list)
       if (allocated(this % orders) .and. npts > size(member_list)) power = max(1, sum(this % orders))
       do j = 1, npts
          point_weight(j) = 1.0_dp / max(point_weight(j), nearest)**power
       end do

       ! The right side: the derivative given, or the slope along the
       ! direction
       if (allocated(this % orders)) then
          call this % shape % derivatives(this % at, this % at, this % orders, r)
       else
          ! The slope along the direction: the first derivative along
          ! each coordinate times the direction's component
          r = 0.0_dp
          allocate(axis(d), first(nc))
          do i = 1, d
             axis    = 0
             axis(i) = 1
             call this % shape % derivatives(this % at, this % at, axis, first)
             r = r + this % direction(i) * first
          end do
       end if
       r = this % scale * r

       ! Membership is the member set: a table entry outside the form's
       ! member set contributes no condition and no right-hand side
       call this % shape % members(member_list)
       allocate(active(nc))
       active = .false.
       do i = 1, size(member_list)
          if (member_list(i) >= 1 .and. member_list(i) <= nc) then
             active(member_list(i)) = .true.
          end if
       end do
       do i = 1, nc
          if (.not. active(i)) then
             b(i, :) = 0.0_dp
             r(i)    = 0.0_dp
          end if
       end do

       ! The dual, B W B^T, the identity on the inactive members, scaled
       ! by its diagonal: the members' values at the points span many
       ! orders of the spacing, x^4 near h^4 beside 1, and the
       ! conjugate gradient iteration on the dual as it is stops before
       ! it converges; on D^-1/2 (B W B^T) D^-1/2 it converges, and
       ! lambda is D^-1/2 times its solution
       allocate(bw(nc, npts))
       do j = 1, npts
          bw(:, j) = b(:, j) * point_weight(j)
       end do
       g = matmul(bw, transpose(b))
       do i = 1, nc
          if (.not. active(i)) g(i, i) = 1.0_dp
       end do
       allocate(diagonal(nc))
       do i = 1, nc
          diagonal(i) = 1.0_dp / sqrt(max(g(i, i), tiny(1.0_dp)))
       end do
       do i = 1, nc
          g(i, :) = g(i, :) * diagonal(i) * diagonal
       end do
       r = r * diagonal

       dual = stencil(g, label='fitting dual')

       call solver % state(dual, dual % pattern, dual % pattern % vertex_set(), &
            & dual % pattern % num_vertices())
       solver % tolerance      = spacing_at_one
       solver % max_iterations = 50

       lam = 0.0_dp
       call solver % solve(r, lam, achieved)
       lam = lam * diagonal

       ! The weights, w = W B^T lambda
       do j = 1, npts
          w(j) = 0.0_dp
          do i = 1, nc
             w(j) = w(j) + b(i, j) * lam(i)
          end do
          w(j) = w(j) * point_weight(j)
       end do

    end if

    out = stored_field('fit weights', input_graph % vertex_set(), input_graph % num_vertices())
    call out % set_real_vector(w)

    call emit(out, output)

  end subroutine fit_apply

  !===================================================================!
  ! Removes the members the points cannot resolve: those whose column
  ! of values on the points has a squared norm at or below the
  ! threshold times the largest. The constant member is always
  ! retained: its value is nonzero at every point.
  !
  !   member            1      x      y      x^2     ...
  !   column norm     |#####| |###|  |   |   |##|          y removed:
  !                                  ^ at or below the threshold
  !===================================================================!

  subroutine adapt(this, shape, positions)

    class(pruner), intent(in)    :: this
    class(form)  , intent(inout) :: shape
    real(dp)     , intent(in)    :: positions(:)

    real(dp), allocatable :: phi(:), column_norm(:), centroid(:)
    integer               :: nc, npts, j, m, d

    d    = shape % dimension()
    nc   = shape % num_members()
    npts = size(positions) / d
    allocate(centroid(d))

    ! The members are evaluated about the point set's centroid, so that
    ! the members the points cannot resolve do not depend on the point
    ! set's position
    centroid = 0.0_dp
    do j = 1, npts
       centroid = centroid + positions(d * (j - 1) + 1 : d * j)
    end do
    centroid = centroid / real(max(npts, 1), dp)

    allocate(phi(nc), column_norm(nc))
    column_norm = 0.0_dp

    do j = 1, npts
       call shape % values(positions(d * (j - 1) + 1 : d * j), centroid, phi)
       do m = 1, nc
          column_norm(m) = column_norm(m) + phi(m) * phi(m)
       end do
    end do

    ! Membership is the member set: the pruned form is restricted to
    ! the retained table entries. A set needs no second list to specify
    ! its members, and the form sets its own; this procedure decides the
    ! members and does not write them directly.
    call shape % restrict(pack([(m, m = 1, nc)], column_norm > this % threshold * maxval(column_norm)))

  end subroutine adapt

end module operation_fitting
