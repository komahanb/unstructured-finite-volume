!=====================================================================!
! Module that states the finite element method on a mesh: the law
! tested against a basis on the cells, in place of being placed at the
! points. The unknown and its multiplier are expanded in the same
! basis, and each row is the law tested with one basis function: an
! inner product, which is an integral, which the quadrature of the
! cells approximates.
!
! The element of degree p on a cell: the polynomials of degree p, with
! the jet of the unknown at the cell's nodes as its coefficients, to
! the order the law requires. The basis is dual to the coefficients:
! each basis function is the polynomial that its own coefficient reads
! as one and every other as zero, a column of the inverse of the square
! matrix of the coefficients of the polynomials.
!
! On a line the cells are the segments between consecutive points and
! the nodes are their ends: the value alone at degree one, the linear
! element; the value and the slope at degree three, the Hermite cubic.
!
!          node i                                  node i+1
!      -----o======================================o----- x
!        q_i, q_i'      the segment, of length h    q_i+1, q_i+1'
!              *         *              *         *
!                  the p + 1 Gauss-Legendre points
!
! The basis is formed once on the reference segment [0, 1] and mapped
! to each segment of length h, xi = (x - x_i) / h: the coefficient of
! order k along the line is the reference's divided by h^k, and a
! derivative of order o is the reference's divided by h^o, so
!
!      d^o phi_k / dx^o  =  h^(k - o)  d^o psi_k / dxi^o
!
! The quadrature of a segment: Gauss-Legendre of p + 1 points, exact on
! the polynomials of degree 2p + 1, among them the product of two basis
! functions.
!
! The test function of a coefficient: its basis function divided by its
! moment of the coefficient's order about the node, summed over the
! node's cells. For the value it is the integral of the basis function,
! the node's volume; for the slope the integral of the basis function
! times (x - x_i), h^3 / 30 on each side of the node for the Hermite
! cubic. A row is then the law's value, or its slope, about the node.
!
! In several coordinates the cells are those of a mesh read from a
! file and its corners are the nodes, the points of the region. The
! element is of degree one, the value at its corners its coefficients:
! the polynomials of degree one on a triangle and a tetrahedron, the
! bilinear and trilinear ones on a quadrangle and a hexahedron, on the
! reference cell of unit side mapped to each cell by its own basis. The
! quadrature is the tensor product of Gauss-Legendre rules of three
! points, collapsed onto the reference triangle and tetrahedron.
!
! The coefficients of a node are independent unknowns, each determined
! by the law tested with its own basis function, so the method states
! no relation among the components a point stores.
!
! The elements, their bases, their quadratures and their maps onto the
! cells are operation_reference_element's, which reads no law; this
! method reads them in the layout a projected law reads, a node's
! value and its pure derivatives along each axis, and forms the test
! functions.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_finite_element

  use util_precision                    , only : dp
  use view_mesh                         , only : mesh, values_of
  use operation_stencil                 , only : stencil
  use operation_reference_element       , only : reference_element, quadrature_rule, element_table, CELL_SEGMENT
  use operation_derivative_approximation, only : derivative_approximation, element_quadrature

  implicit none

  private

  public :: finite_element

  !-------------------------------------------------------------------!
  ! Type that models the finite element method of a degree
  !-------------------------------------------------------------------!

  type, extends(derivative_approximation) :: finite_element

     ! The degree of the polynomials of an element
     integer :: degree = 1

   contains

     procedure :: derivative_rows
     procedure :: projects
     procedure :: elements

  end type finite_element

  interface finite_element
     module procedure create
  end interface finite_element

contains

  !===================================================================!
  ! Creates the method of a degree, one at least; its order is one
  ! more than its degree
  !===================================================================!

  function create(degree) result(this)

    integer, intent(in)  :: degree
    type(finite_element) :: this

    character(len=250) :: message

    if (degree < 1) then
       write(message,'(a,i0)') 'operation_finite_element: an element is of degree one at least; degree = ', degree
       error stop trim(message)
    end if
    this % degree = degree
    this % order  = degree + 1

  end function create

  !===================================================================!
  ! Returns no relation among the components a point stores: a stencil
  ! with no entries over the cells. An axis outside the mesh's
  ! dimension stops the program.
  !===================================================================!

  function derivative_rows(this, cells, axis, derivative) result(rows)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    integer              , intent(in) :: axis, derivative
    type(stencil)                     :: rows

    character(len=250) :: message

    associate (u1 => this, u2 => derivative); end associate
    if (axis < 1 .or. axis > cells % dimension) then
       write(message,'(a,i0,a,i0)') 'operation_finite_element: the axis must be one of the mesh; &
            &axis = ', axis, ', dimension = ', cells % dimension
       error stop trim(message)
    end if
    rows = stencil([integer ::], [integer ::], [real(dp) ::], spread(0.0_dp, 1, cells % num_vertices()), &
         & 'no relation')

  end function derivative_rows

  !===================================================================!
  ! Returns true: the method projects the law on the cells
  !===================================================================!

  pure logical function projects(this)
    class(finite_element), intent(in) :: this
    associate (u1 => this); end associate
    projects = .true.
  end function projects

  !===================================================================!
  ! Returns the elements of a line: each segment between consecutive
  ! points a cell, its two ends its nodes, each storing the
  ! coefficients of orders zero to order, and its p + 1 Gauss-Legendre
  ! points, at each the jet of the basis to the order derivatives.
  !
  !      set % basis(o, k, i, q, e)    derivative o of the basis function
  !                                    of coefficient k at node i, at
  !                                    point q of cell e
  !
  ! A mesh of several coordinates is passed to corner_elements. Invalid
  ! input: a degree other than 2 order + 1, the degree of the
  ! polynomials the coefficients of two nodes determine.
  !===================================================================!

  function elements(this, cells, order, derivatives) result(set)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    integer              , intent(in) :: order, derivatives
    type(element_quadrature)          :: set

    type(reference_element) :: element
    type(element_table)     :: table
    real(dp), allocatable   :: centre(:), weight(:), position(:,:), jet(:,:,:)
    integer , allocatable   :: lower(:), upper(:)
    integer                 :: ncells, nq, e, q, i, k, o
    character(len=250)      :: message

    if (cells % dimension > 1) then
       set = corner_elements(this, cells, order, derivatives)
       return
    end if
    if (this % degree /= 2 * order + 1) then
       write(message,'(a,i0,a,i0,a,i0)') 'operation_finite_element: on a line the coefficients of order ', &
            & order, ' at two nodes determine the polynomials of degree ', 2 * order + 1, '; degree = ', &
            & this % degree
       error stop trim(message)
    end if

    ! The segments: every face with a cell at each end, from the lower
    ! point to the upper
    call values_of(cells % cell_centres, centre)
    allocate(lower(0), upper(0))
    do e = 1, cells % num_edges()
       if (.not. cells % edge_has_head(e)) cycle
       i = cells % edge_tail(e)
       k = cells % edge_head(e)
       if (centre(i) < centre(k)) then
          lower = [lower, i]
          upper = [upper, k]
       else
          lower = [lower, k]
          upper = [upper, i]
       end if
    end do
    ncells = size(lower)

    ! The element of the vertex jets of the order on the segment, at the
    ! p + 1 Gauss-Legendre points, its derivatives to the order named
    element = reference_element(CELL_SEGMENT, order)
    nq      = this % degree + 1
    table   = element % tabulated(quadrature_rule(CELL_SEGMENT, nq), reshape([(o, o = 0, derivatives)], &
         & [1, derivatives + 1]))

    ! Each segment, the reference scaled onto it
    set % dimension   = 1
    set % order       = order
    set % derivatives = derivatives
    allocate(set % node(2, ncells), set % weight(nq, ncells), set % position(1, nq, ncells))
    allocate(set % basis(0:derivatives, 0:order, 2, nq, ncells))
    do e = 1, ncells
       set % node(:, e) = [lower(e), upper(e)]
       call table % mapped(reshape([centre(lower(e)), centre(upper(e))], [1, 2]), weight, position, jet)
       set % weight(:, e)      = weight
       set % position(:, :, e) = position
       do q = 1, nq
          do i = 1, 2
             do k = 0, order
                do o = 0, derivatives
                   set % basis(o, k, i, q, e) = jet(o + 1, (i - 1) * (order + 1) + k + 1, q)
                end do
             end do
          end do
       end do
    end do

    call tested(set, centre)

  end function elements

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

  !===================================================================!
  ! Returns the elements of a mesh of several coordinates: the cells
  ! the mesh of corners keeps, all of one kind, triangles, quadrangles,
  ! tetrahedra or hexahedra, each with its corners as its nodes, the
  ! value its one coefficient, and the jet of its basis to the first
  ! derivatives at the quadrature points. The reference cells, their
  ! corners in the order stored:
  !
  !      triangle         quadrangle         tetrahedron      hexahedron
  !      3                4 ------ 3         4                bottom 1 2 3 4
  !      | \              |        |         | \              as the quadrangle
  !      |   \            |        |         |   3            at z = 0, top
  !      |     \          |        |         | /   \          5 6 7 8 the same
  !      1 ----- 2        1 ------ 2         1 ----- 2        at z = 1
  !
  ! The basis on the reference cell is dual to the values at the
  ! reference corners; a cell is the image of the reference cell under
  ! its own basis,
  !
  !      x(xi)  =  sum over the corners a of  psi_a(xi) x_a ,
  !
  ! and the derivatives along x are those along xi through the inverse
  ! transpose of that map's jacobian. Invalid input: coefficients of a
  ! derivative, a degree other than one, second derivatives, a mesh
  ! without its cells, or cells of several kinds or of another kind.
  !===================================================================!

  function corner_elements(this, cells, order, derivatives) result(set)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    integer              , intent(in) :: order, derivatives
    type(element_quadrature)          :: set

    type(reference_element) :: element
    type(element_table)     :: table
    real(dp), allocatable   :: centre(:), weight(:), position(:,:), jet(:,:,:)
    integer , allocatable   :: beta(:,:)
    integer                 :: d, nn, ne, nq, kind, e, b, r

    if (order /= 0 .or. this % degree /= 1) then
       error stop 'operation_finite_element: in several coordinates the element is of degree one, the values at &
            &the corners its coefficients: a law of the first derivatives along space'
    end if
    if (derivatives > 1) then
       error stop 'operation_finite_element: in several coordinates the law in flux form reads the first &
            &derivatives along space at most'
    end if
    if (.not. cells % has_corners()) then
       error stop 'operation_finite_element: the elements of a region of several coordinates are the cells of a &
            &mesh read from a file, its corners the points: corners(mesh(file))'
    end if
    d    = cells % dimension
    ne   = size(cells % num_cell_corners)
    kind = cells % cell_kinds(1)
    if (any(cells % cell_kinds /= kind)) then
       error stop 'operation_finite_element: the cells of a mesh are elements of one kind'
    end if
    if (kind < 2 .or. kind > 5) then
       error stop 'operation_finite_element: the elements are triangles, quadrangles, tetrahedra or hexahedra'
    end if

    ! The element of the values at the corners, at the product of
    ! Gauss-Legendre rules of three points, collapsed on a simplex; the
    ! value and the first derivatives along each axis named
    element = reference_element(kind, 0)
    if (element % dimension /= d) then
       error stop 'operation_finite_element: the cells of the mesh are of its dimension'
    end if
    nn = element % num_vertices()
    allocate(beta(d, 1 + d * derivatives), source=0)
    do r = 1, d * derivatives
       beta(r, 1 + r) = 1
    end do
    table = element % tabulated(quadrature_rule(kind, 3), beta)
    nq    = table % rule % num_points()

    ! Each cell, the image of the reference cell under its own basis
    set % dimension   = d
    set % order       = 0
    set % derivatives = derivatives
    allocate(set % node(nn, ne), set % weight(nq, ne), set % position(d, nq, ne))
    allocate(set % basis(0:d * derivatives, 0:0, nn, nq, ne), source=0.0_dp)
    do e = 1, ne
       set % node(:, e) = cells % cell_corners(1:nn, e)
       call table % mapped(cells % corners(1:d, set % node(:, e)), weight, position, jet)
       set % weight(:, e)      = weight
       set % position(:, :, e) = position
       do b = 1, size(beta, 2)
          set % basis(b - 1, 0, :, :, e) = jet(b, :, :)
       end do
    end do
    call values_of(cells % cell_centres, centre)
    call tested(set, centre)

  end function corner_elements

end module operation_finite_element
