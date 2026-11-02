!=====================================================================!
! Module that states the finite-difference method on a mesh. At every
! cell it forms, over the cell's neighbours, the formula that is exact
! on the polynomials of degree p, one formula per derivative the
! residual names:
!
!                 o   o   o
!                   \ | /          a ring of neighbours, grown ring
!             o --- cell --- o     by ring until the form's members
!                   / | \          are independent on it
!                 o   o   o
!
! The weights are those of the fit of the polynomial form on the
! neighbourhood (operation_fitting, operation_fitted_balance). This
! module names the method and its order p.
!
! The order of accuracy p, and the degree of the fit each derivative
! reads. A derivative of order m from a fit of degree d has a
! truncation error O(h^(d + 1 - m)). On a neighbourhood symmetric
! about the cell the odd and even members are orthogonal, so an even d
! gives O(h^d) for the first and the second derivative alike:
!
!   derivative   degree of the fit read          error
!   first        p                               O(h^p)
!   second       p, rounded up to even           O(h^p)
!
! With that, every order from two is O(h^p) in both, and the second
! derivatives never come from an odd degree. The laplacian of an odd
! degree on the quadrilateral box has the odd-even grid mode in its
! kernel, so that the discrete equations are singular:
!
!   +1  -1  +1  -1
!   -1  +1  -1  +1     the odd-even grid mode
!   +1  -1  +1  -1
!
! Measured: at order 3, as a plain cubic fit, every linear solve
! reaches its cycle limit with the residual unreduced.
!
! A derivative along several axes, u_xy or u_xyy, is the fit's
! derivative of that multi-index (index_rows), of the full form of the
! order rounded up to even, its mixed members among the powers: the
! pure powers alone have no xy, and on a one-sided neighbourhood the
! product of the rows along each axis is not exact on it.
!
! At degree two the form is restricted to the pure powers 1, x, x^2,
! y, y^2. On a cell and its face neighbours their second derivatives
! are the central differences, and the laplacian's kernel is the
! constants alone; the form with the mixed member over two rings has a
! grid mode in its kernel:
!
!           o
!           |
!      o -- c -- o      1, x, x^2, y, y^2 on the cell c and its four
!           |           face neighbours: the central differences
!           o
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_finite_difference

  use util_precision                    , only : dp
  use field_forms                       , only : polynomial_form
  use view_mesh                         , only : mesh
  use operation_stencil                 , only : stencil
  use operation_fitted_balance          , only : fitted_derivative_stencil
  use operation_derivative_approximation, only : derivative_approximation

  implicit none

  private

  public :: finite_difference

  !-------------------------------------------------------------------!
  ! Type that models the finite-difference method of an order p
  !-------------------------------------------------------------------!

  type, extends(derivative_approximation) :: finite_difference

   contains

     procedure :: derivative_rows
     procedure :: index_rows
     procedure :: datum_rows
     procedure :: fits_datum

  end type finite_difference

  interface finite_difference
     module procedure create
  end interface finite_difference

contains

  !===================================================================!
  ! Creates the method of the given order, at least two, so that it
  ! can form a second derivative
  !===================================================================!

  function create(order) result(this)

    integer, intent(in)     :: order
    type(finite_difference) :: this

    character(len=250) :: message

    if (order < 2) then
       write(message,'(a,i0)') 'operation_finite_difference: a second derivative requires order two at &
            &least; order = ', order
       error stop trim(message)
    end if
    this % order = order

  end function create

  !===================================================================!
  ! Returns the rows of the derivative of one order along one axis of
  ! the mesh, at every cell: a stencil with one row per cell over its
  ! neighbours and no constant. An axis outside the mesh's dimension,
  ! or a derivative above the order, stops the program.
  !===================================================================!

  function derivative_rows(this, cells, axis, derivative) result(rows)

    class(finite_difference), intent(in) :: this
    type(mesh)              , intent(in) :: cells
    integer                 , intent(in) :: axis, derivative
    type(stencil)                        :: rows

    type(polynomial_form) :: shape
    integer, allocatable  :: orders(:), pure(:)
    integer               :: degree
    character(len=250)    :: message

    if (axis < 1 .or. axis > cells % dimension) then
       write(message,'(a,i0,a,i0)') 'operation_finite_difference: the axis must be one of the mesh; &
            &axis = ', axis, ', dimension = ', cells % dimension
       error stop trim(message)
    end if
    if (derivative < 1 .or. derivative > this % order) then
       write(message,'(a,i0,a,i0)') 'operation_finite_difference: the derivative must lie within the &
            &order; derivative = ', derivative, ', order = ', this % order
       error stop trim(message)
    end if

    ! The degree read: the order for a first derivative, the order
    ! rounded up to even for a second
    degree = this % order
    if (derivative >= 2) degree = degree + mod(degree, 2)

    ! The form, of the pure powers alone at degree two
    shape = polynomial_form(degree, cells % dimension)
    if (degree == 2) then
       call shape % pure_members(pure)
       call shape % restrict(pure)
    end if
    allocate(orders(cells % dimension), source=0)
    orders(axis) = derivative
    rows = fitted_derivative_stencil(cells, shape, orders)

  end function derivative_rows

  !===================================================================!
  ! Returns the rows of the derivative of a multi-index along the axes,
  ! at every cell: along one axis the rows of derivative_rows, along
  ! several the fit's derivative of the multi-index, of the full form
  ! of the order rounded up to even. Invalid input: an index of another
  ! length than the mesh's dimension, or one of a total order outside
  ! one to the order.
  !===================================================================!

  function index_rows(this, cells, index) result(rows)

    class(finite_difference), intent(in) :: this
    type(mesh)              , intent(in) :: cells
    integer                 , intent(in) :: index(:)
    type(stencil)                        :: rows

    integer            :: a
    character(len=250) :: message

    if (size(index) /= cells % dimension .or. sum(index) < 1 .or. sum(index) > this % order .or. any(index < 0)) then
       write(message,'(a,i0,a,i0)') 'operation_finite_difference: the derivative is of the mesh''s axes, of a &
            &total order within the order; total order = ', sum(index), ', order = ', this % order
       error stop trim(message)
    end if
    if (count(index > 0) == 1) then
       a    = findloc(index > 0, .true., dim=1)
       rows = this % derivative_rows(cells, a, index(a))
       return
    end if
    rows = fitted_derivative_stencil(cells, polynomial_form(this % order + mod(this % order, 2), cells % dimension), index)

  end function index_rows

  !===================================================================!
  ! Returns the rows of the derivative of one order along one axis at
  ! the cells at, each fit of the degree derivative_rows reads and
  ! reading the derivative datum at its cell beside the values (a fit
  ! of Hermite), weights(k) the datum's weight in the row of at(k): the
  ! second derivative along a face's normal at a point of the face
  ! reads the slope a condition states there, and the point keeps its
  ! law's row
  !
  !      u_xx(p) = sum over q of w_q u(q) + w_d u_x(p),   u_x(p) = g
  !===================================================================!

  function datum_rows(this, cells, axis, derivative, datum, at, weights) result(rows)

    class(finite_difference), intent(in)  :: this
    type(mesh)              , intent(in)  :: cells
    integer                 , intent(in)  :: axis, derivative, datum(:), at(:)
    real(dp), allocatable   , intent(out) :: weights(:)
    type(stencil)                         :: rows

    type(polynomial_form) :: shape
    integer, allocatable  :: orders(:), pure(:)
    integer               :: degree

    degree = this % order
    if (derivative >= 2) degree = degree + mod(degree, 2)
    shape = polynomial_form(degree, cells % dimension)
    if (degree == 2) then
       call shape % pure_members(pure)
       call shape % restrict(pure)
    end if
    allocate(orders(cells % dimension), source=0)
    orders(axis) = derivative
    rows = fitted_derivative_stencil(cells, shape, orders, datum=datum, at=at, datum_weight=weights)

  end function datum_rows

  !===================================================================!
  ! Returns true: the method fits a derivative datum (datum_rows)
  !===================================================================!

  pure logical function fits_datum(this)
    class(finite_difference), intent(in) :: this
    associate (u1 => this); end associate
    fits_datum = .true.
  end function fits_datum

end module operation_finite_difference
