!=====================================================================!
! Module that states the approximation of the derivatives along the
! coordinates of a region: on a mesh of cells, how the jet an
! unknown's law reads is formed, and how the law is tested. The
! methods extend this one type, and the residual reads every method
! through its five procedures:
!
!   derivative_rows   the relations among the components a point
!                     stores: for each axis and each derivative the
!                     law names, a stencil with one row per cell over
!                     the cells it reads, exact on the polynomials of
!                     a degree set by the order of accuracy. Finite
!                     differences fit a polynomial at the cell; finite
!                     volumes integrate over the faces of the cell.
!   projects          whether the law is tested against a basis on
!                     the cells, or at the points.
!   elements          the cells as finite elements, for a method that
!                     projects: their nodes, their quadrature points
!                     and weights, and the jet of the basis at each.
!   face_rows         how a condition on a face of the region reads the
!                     field at the face's nodes, for a method whose
!                     coefficients are not the field's value and
!                     derivatives at its nodes: the node whose row each
!                     takes, and the derivatives as sums of the
!                     coefficients through the basis.
!   face_quadrature   the quadrature of a face of the region, for a
!                     method that projects: each point of it an element
!                     of one point over the nodes of its cell, with the
!                     face's measure and the cell's outward normal, where
!                     a natural condition's data enter the law's rows.
!
! A method that places the law at the points has no elements: each of
! its points is an element of one node, whose basis is the identity
! on the stored jet and whose one quadrature point, of weight one, is
! the node:
!
!   projected          node 1                                 node 2
!                        o------x----------x----------x------o
!                               quadrature points x of the cell
!
!   at the points        o        one node, one quadrature point,
!                                 of weight one
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_derivative_approximation

  use util_precision   , only : dp
  use view_mesh        , only : mesh
  use operation_stencil, only : stencil

  implicit none

  private

  public :: derivative_approximation, element_quadrature, tested_at, tested

  !-------------------------------------------------------------------!
  ! Type that models the elements of a mesh on which a law is
  ! projected.
  !
  ! A cell has nodes, points of the mesh, at each of which an unknown
  ! stores its coefficients: its value and its pure derivatives along
  ! each axis to the element's order. A cell has quadrature points,
  ! each with a weight, a position and the jet of every basis function
  ! there: basis(d, k, i, q, e) is the derivative d of the basis
  ! function of the coefficient k of node i of cell e, at its
  ! quadrature point q.
  !
  ! A derivative and a coefficient are indexed alike: zero the value,
  ! (a - 1) * top + o the order o along the axis a, top the highest
  ! order stored (derivatives for the jet, order for the
  ! coefficients). stated is the highest order of the derivatives along
  ! space that a condition on a face states as a row, the order of the
  ! coefficients the law determines, one below the highest order of its
  ! flux form; a condition on a higher derivative is natural:
  !
  !   index    0       1 ... top       top+1 ... 2 top     ...
  !            value   axis 1,         axis 2,
  !                    orders 1..top   orders 1..top
  !
  ! The jet of an unknown at a quadrature point is the sum over the
  ! cell's nodes and coefficients of the basis's jet times the
  ! coefficient.
  !
  ! The test function of a coefficient is its basis function divided
  ! by its moment (moment(k, p)) of the coefficient's order about the
  ! node, the
  ! integral of the basis function times (x - x_i)^o / o! along the
  ! coefficient's axis: test(d, k, i, q, e) is the weight times the
  ! test function's derivative d. The row of a coefficient is then the
  ! law's component of the coefficient's order at the node, in the weak
  ! sense: the law's average about the node for the value, its slope
  ! for the slope. Tested with a point mass at the node, the row would
  ! be the law's component at the point, the row of a collocation.
  !-------------------------------------------------------------------!

  type :: element_quadrature

     integer :: dimension   = 1
     ! the order of the coefficients along each axis, and the highest
     ! order of the basis's jet stored at the quadrature points
     integer :: order       = 0
     integer :: derivatives = 0
     integer :: stated      = 0
     integer , allocatable :: node(:,:)
     real(dp), allocatable :: weight(:,:)
     real(dp), allocatable :: position(:,:,:)
     real(dp), allocatable :: basis(:,:,:,:,:)
     real(dp), allocatable :: test(:,:,:,:,:)
     ! the moment of each coefficient of each point; and on a face of
     ! the region the outward normal of the cell at each site
     real(dp), allocatable :: moment(:,:)
     real(dp), allocatable :: normal(:,:)

   contains

     procedure :: num_cells             => element_num_cells
     procedure :: num_nodes             => element_num_nodes
     procedure :: num_quadrature_points => element_num_quadrature_points
     procedure :: num_coefficients      => element_num_coefficients
     procedure :: num_derivatives       => element_num_derivatives

  end type element_quadrature

  !-------------------------------------------------------------------!
  ! Type that every approximation of the derivatives extends
  !-------------------------------------------------------------------!

  type, abstract :: derivative_approximation

     ! the order of accuracy p: a derivative from the rows is O(h^p)
     integer :: order = 2

   contains

     ! Deferred procedures
     procedure(derivative_rows_interface), deferred :: derivative_rows

     ! Provided procedures
     procedure :: projects
     procedure :: elements
     procedure :: face_rows
     procedure :: face_quadrature

  end type derivative_approximation

  abstract interface

     !----------------------------------------------------------------!
     ! Interface for the rows of the derivative of one order along one
     ! axis of the mesh, at every cell: a stencil with one row per cell
     ! over the cells it reads and no constant. An axis outside the
     ! mesh's dimension, or a derivative the method does not form,
     ! stops the program.
     !----------------------------------------------------------------!

     function derivative_rows_interface(this, cells, axis, derivative) result(rows)
       import :: derivative_approximation, mesh, stencil
       class(derivative_approximation), intent(in) :: this
       type(mesh)                     , intent(in) :: cells
       integer                        , intent(in) :: axis, derivative
       type(stencil)                               :: rows
     end function derivative_rows_interface

  end interface

contains

  !===================================================================!
  ! Returns whether the method projects the law on the cells. A method
  ! places the law at the points unless it states otherwise.
  !===================================================================!

  pure logical function projects(this)
    class(derivative_approximation), intent(in) :: this
    associate (u1 => this); end associate
    projects = .false.
  end function projects

  !===================================================================!
  ! Returns the elements of a method that places the law at the
  ! points: none. A method that projects states its cells, with the
  ! coefficients to the order given and the basis's jet to the
  ! derivatives given.
  !===================================================================!

  function elements(this, cells, order, derivatives) result(set)
    class(derivative_approximation), intent(in) :: this
    type(mesh)                     , intent(in) :: cells
    integer                        , intent(in) :: order, derivatives
    type(element_quadrature)                    :: set
    associate (u1 => this, u2 => cells); end associate
    set % dimension   = 1
    set % order       = order
    set % derivatives = derivatives
    allocate(set % node(0, 0), set % weight(0, 0), set % position(1, 0, 0), set % basis(0:0, 0:0, 0, 0, 0))
    allocate(set % test(0:0, 0:0, 0, 0, 0))
  end function elements

  !===================================================================!
  ! Returns how a condition on a face of the region reads the field at
  ! the nodes on_face on it: for the face node k, rows(k) the node whose
  ! coefficient's row the condition takes, depth layers inward from the
  ! face, and the derivative beta(:, b) along the region's axes at the
  ! point of node k the sum over i of weights(b, i, k) times the
  ! coefficient of the node nodes(i, k), zero padding. A method whose
  ! coefficients are the field's value and derivatives at its nodes
  ! returns none, unallocated: the condition then takes the row of the
  ! coefficient it fixes at the face's node itself.
  !===================================================================!

  subroutine face_rows(this, cells, on_face, depth, beta, rows, nodes, weights)
    class(derivative_approximation), intent(in)  :: this
    type(mesh)                     , intent(in)  :: cells
    integer                        , intent(in)  :: on_face(:), depth, beta(:,:)
    integer , allocatable          , intent(out) :: rows(:), nodes(:,:)
    real(dp), allocatable          , intent(out) :: weights(:,:,:)
    associate (u1 => this, u2 => cells, u3 => on_face, u4 => depth, u5 => beta); end associate
  end subroutine face_rows

  !===================================================================!
  ! Returns the quadrature of a face of the region, the nodes on_face on
  ! it: each point of the face's rule a site, an element of one
  ! quadrature point over the nodes of the cell it lies on, of the
  ! cell's coefficients to the order given, its weight the face's
  ! measure there, its position, the basis's jet there to the
  ! derivatives given, and normal(:, s) the cell's outward normal. A
  ! method that places the law at the points returns none.
  !===================================================================!

  function face_quadrature(this, cells, on_face, order, derivatives) result(set)
    class(derivative_approximation), intent(in) :: this
    type(mesh)                     , intent(in) :: cells
    integer                        , intent(in) :: on_face(:), order, derivatives
    type(element_quadrature)                    :: set
    associate (u1 => this, u2 => cells, u3 => on_face); end associate
    set % dimension   = 1
    set % order       = order
    set % derivatives = derivatives
    allocate(set % node(0, 0), set % weight(0, 0), set % position(1, 0, 0), set % basis(0:0, 0:0, 0, 0, 0))
    allocate(set % normal(1, 0))
  end function face_quadrature

  !===================================================================!
  ! Returns the number of cells, zero when no nodes are stored
  !===================================================================!

  pure integer function element_num_cells(this)
    class(element_quadrature), intent(in) :: this
    element_num_cells = 0
    if (allocated(this % node)) element_num_cells = size(this % node, 2)
  end function element_num_cells

  !===================================================================!
  ! Returns the number of nodes of a cell
  !===================================================================!

  pure integer function element_num_nodes(this)
    class(element_quadrature), intent(in) :: this
    element_num_nodes = size(this % node, 1)
  end function element_num_nodes

  !===================================================================!
  ! Returns the number of quadrature points of a cell
  !===================================================================!

  pure integer function element_num_quadrature_points(this)
    class(element_quadrature), intent(in) :: this
    element_num_quadrature_points = size(this % weight, 1)
  end function element_num_quadrature_points

  !===================================================================!
  ! Returns the coefficients a node stores of one unknown: the value
  ! and the pure derivatives to the order along each axis
  !===================================================================!

  pure integer function element_num_coefficients(this)
    class(element_quadrature), intent(in) :: this
    element_num_coefficients = 1 + this % dimension * this % order
  end function element_num_coefficients

  !===================================================================!
  ! Returns the number of derivatives of the basis's jet stored at a
  ! quadrature point
  !===================================================================!

  pure integer function element_num_derivatives(this)
    class(element_quadrature), intent(in) :: this
    element_num_derivatives = 1 + this % dimension * this % derivatives
  end function element_num_derivatives

  !===================================================================!
  ! Returns whether a test function of the derivative index d is other
  ! than zero at the quadrature point q of the cell e
  !===================================================================!

  pure logical function tested_at(el, d, q, e)
    type(element_quadrature), intent(in) :: el
    integer                 , intent(in) :: d, q, e
    tested_at = any(el % test(d, :, :, q, e) /= 0.0_dp)
  end function tested_at

  !===================================================================!
  ! Forms the test functions of a set of elements: each coefficient's
  ! basis function divided by its moment of the coefficient's order
  ! about its node, summed over the node's cells, times the weight.
  ! centre is the positions of the points, the dimension's coordinates
  ! of each.
  !
  !      moment(k, p)  =  sum over the cells of node p of
  !                       integral of phi_k (x_axis - c_axis)^o / o!
  !
  ! The coefficient k is numbered as the value first, then order
  ! coefficients along each axis in turn: k = 0 is the value, and
  ! k > 0 the order o = k - (axis - 1) order along axis
  ! (k - 1) / order + 1.
  !===================================================================!

  subroutine tested(set, centre)

    type(element_quadrature), intent(inout) :: set
    real(dp)                , intent(in)    :: centre(:)

    real(dp), allocatable :: moment(:,:)
    real(dp)              :: factorial
    integer               :: e, q, i, k, o, p, axis, d, m

    d = set % dimension
    allocate(moment(0:set % num_coefficients() - 1, size(centre) / d), source=0.0_dp)
    do e = 1, set % num_cells()
       do i = 1, set % num_nodes()
          p = set % node(i, e)
          do k = 0, set % num_coefficients() - 1
             axis = 1
             o    = 0
             if (k > 0) then
                axis = (k - 1) / set % order + 1
                o    = k - (axis - 1) * set % order
             end if
             factorial = 1.0_dp
             do m = 2, o
                factorial = factorial * real(m, dp)
             end do
             do q = 1, set % num_quadrature_points()
                moment(k, p) = moment(k, p) + set % weight(q, e) * set % basis(0, k, i, q, e) &
                     & * (set % position(axis, q, e) - centre(d * (p - 1) + axis))**o / factorial
             end do
          end do
       end do
    end do
    allocate(set % moment(0:set % num_coefficients() - 1, size(moment, 2)))
    set % moment = moment
    allocate(set % test, mold=set % basis)
    do e = 1, set % num_cells()
       do q = 1, set % num_quadrature_points()
          do i = 1, set % num_nodes()
             do k = 0, set % num_coefficients() - 1
                set % test(:, k, i, q, e) = set % weight(q, e) * set % basis(:, k, i, q, e) / moment(k, set % node(i, e))
             end do
          end do
       end do
    end do

  end subroutine tested

end module operation_derivative_approximation
