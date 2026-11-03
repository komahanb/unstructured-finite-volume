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
! file, of any kinds together, segments, triangles, quadrangles,
! tetrahedra, hexahedra, prisms and pyramids, and the nodes of the
! lattice values of the element's degree on them are the points of the
! region: the corners at degree one (corners(mesh(file))), and above
! it the nodes along the edges, on the faces and inside as well
! (nodes(mesh(file), degree)), each shared by the cells around it. The
! element is the values at its nodes, the polynomials of degree p on a
! simplex, of degree p along each axis on a box, the Gauss-Lobatto
! points along each axis its nodes, the spectral element, and on a
! pyramid the rational space of Bergot, Cohen and Durufle, whose nodes
! on its faces are the square's and the triangle's, so that it meets
! the hexahedra and the tetrahedra beside it, on the reference cell
! mapped to each cell by the values at its vertices. On
! a line the same element reads the nodes on the segments between the
! points, nodes(points(n), degree). The quadrature is the tensor
! product of Gauss-Legendre rules of three points at degree one and of
! p + 2 above, collapsed onto a simplex and a pyramid.
! On a periodic mesh the corners and the nodes a periodic face
! identifies are one point, and each cell is mapped by its own
! corners, a corner across the period at its point translated by the
! period (corner_positions, view_mesh).
!
! On a mesh of quadrangles or hexahedra, each the reference cell scaled
! along the axes, its corners the points (corners(mesh(file))), a law
! that determines coefficients of the order r reads the vertex jets of
! that order, the degree 2r + 1: at each corner every derivative of an
! order to r along each axis, the element of Bogner, Fox and Schmit at
! r = 1 in the plane, the value, the two slopes and the twist u_xy,
! continuous with its slopes across the cells, the C1 element of a
! plate on a rectangle. On a mesh of triangles of the plane a law that
! determines coefficients of the order r reads the vertex jets of the
! total order 2r, of degree 4r + 1 (triangle_elements), C^r across
! triangles of any shapes, its basis formed on each cell in the
! coordinates of the plane: Bell's element at r = 1, of degree 5, the
! derivatives to the total order two at each corner, C1, a plate's;
! at r = 2 the element of degree 9, the derivatives to the total order
! four at each corner, C2, a law of the sixth order's.
!
! The coefficients of a node are independent unknowns, each determined
! by the law tested with its own basis function, so the method states
! no relation among the components a point stores. A condition on a
! face that states a flux, a natural condition, enters the law's rows
! by its work on the face, at a rule on each face of a cell there
! (face_quadrature): at an end of a line, the end itself.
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
  use operation_reference_element       , only : reference_element, quadrature_rule, element_table, CELL_SEGMENT, &
       & CELL_TRIANGLE, CELL_QUADRANGLE, CELL_HEXAHEDRON, conormal, triangle_jet_basis
  use operation_derivative_approximation, only : derivative_approximation, element_quadrature, tested, jet_indices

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
     procedure :: face_quadrature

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
  ! A mesh of several coordinates, or a line of the nodes of the lattice
  ! values (nodes(points(n), degree)), is passed to corner_elements.
  ! Invalid input: a degree other than 2 order + 1, the degree of the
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

    if ((cells % dimension > 1 .or. cells % has_corners()) .and. order > 0) then
       set = jet_elements(this, cells, order, derivatives)
       return
    end if
    if (cells % dimension > 1 .or. cells % has_corners()) then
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
    call set % indexed()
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
  ! Returns the elements of a mesh of the nodes of the lattice values:
  ! the cells the mesh keeps, of any kinds together, segments,
  ! triangles, quadrangles, tetrahedra, hexahedra, prisms or pyramids,
  ! each over the nodes of its element's degree, the value at each its
  ! one coefficient, and the jet of its basis to the first derivatives
  ! at the quadrature points, a cell of fewer nodes than another's
  ! repeating its first node past its own, with no basis there. The
  ! reference cells, their corners in the order stored:
  !
  !      triangle         quadrangle         tetrahedron      hexahedron
  !      3                4 ------ 3         4                bottom 1 2 3 4
  !      | \              |        |         | \              as the quadrangle
  !      |   \            |        |         |   3            at z = 0, top
  !      |     \          |        |         | /   \          5 6 7 8 the same
  !      1 ----- 2        1 ------ 2         1 ----- 2        at z = 1
  !
  ! The basis on the reference cell is dual to the values at the
  ! reference nodes; a cell is the image of the reference cell under the
  ! values at its vertices,
  !
  !      x(xi)  =  sum over the corners a of  psi_a(xi) x_a ,
  !
  ! and the derivatives along x are those along xi through the inverse
  ! transpose of that map's jacobian. Invalid input: coefficients of a
  ! derivative, second derivatives, a mesh without its cells, or cells
  ! over other nodes than the degree's (kinds_of).
  !===================================================================!

  function corner_elements(this, cells, order, derivatives) result(set)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    integer              , intent(in) :: order, derivatives
    type(element_quadrature)          :: set

    type(reference_element), allocatable :: elements(:)
    type(element_table)    , allocatable :: tables(:)
    real(dp), allocatable :: centre(:), weight(:), position(:,:), jet(:,:,:), corner(:,:)
    integer , allocatable :: beta(:,:), vertex_node(:,:), of(:)
    integer               :: d, nn, ne, nq, k, e, b, r, nc, nv

    if (order /= 0) then
       error stop 'operation_finite_element: the element of the lattice values is the values at its nodes, &
            &a law of the first derivatives along space'
    end if
    if (derivatives > 1) then
       error stop 'operation_finite_element: under the lattice values the law in flux form reads the first &
            &derivatives along space at most'
    end if
    if (.not. cells % has_corners()) then
       error stop 'operation_finite_element: the elements of a region of several coordinates are the cells of a &
            &mesh read from a file, its corners the points: corners(mesh(file))'
    end if
    d  = cells % dimension
    ne = size(cells % num_cell_corners)
    call kinds_of(this, cells, elements, of, vertex_node)

    ! The element of the values at the nodes of the degree of each kind,
    ! the corners at degree one, at the product of Gauss-Legendre rules
    ! of three points, collapsed on a simplex and a pyramid, and of p + 2
    ! above, the value and the first derivatives along each axis named;
    ! the cell is mapped by its vertices, the nodes of its vertex
    ! coefficients
    beta = jet_indices(d, derivatives, derivatives)
    allocate(tables(size(elements)))
    do k = 1, size(elements)
       tables(k) = elements(k) % tabulated(quadrature_rule(elements(k) % kind, merge(3, this % degree + 2, &
            & this % degree == 1)), beta)
    end do
    nq = tables(1) % rule % num_points()
    nn = maxval([(elements(k) % num_coefficients(), k = 1, size(elements))])

    ! Each cell, the image of the reference cell under its own basis; a
    ! cell of fewer coefficients than another's repeats its first node
    ! past its own, with no basis there
    set % dimension   = d
    set % order       = 0
    set % derivatives = derivatives
    call set % indexed()
    allocate(set % node(nn, ne), set % weight(nq, ne), set % position(d, nq, ne))
    allocate(set % basis(0:size(beta, 2) - 1, 0:0, nn, nq, ne), source=0.0_dp)
    do e = 1, ne
       k  = of(e)
       nc = elements(k) % num_coefficients()
       nv = elements(k) % num_vertices()
       set % node(1:nc, e)      = cells % cell_corners(1:nc, e)
       set % node(nc + 1:nn, e) = cells % cell_corners(1, e)
       corner = cells % corner_positions(e)
       call tables(k) % mapped(corner(:, vertex_node(1:nv, k)), weight, position, jet)
       set % weight(:, e)      = weight
       set % position(:, :, e) = position
       do b = 1, size(beta, 2)
          set % basis(b - 1, 0, 1:nc, :, e) = jet(b, :, :)
       end do
    end do
    call values_of(cells % cell_centres, centre)
    call tested(set, centre)

  end function corner_elements

  !===================================================================!
  ! Returns the elements of a mesh of quadrangles or of hexahedra, its
  ! corners its points, or of triangles (triangle_elements): the vertex jets
  ! of the order on each cell, the
  ! reference cell scaled along the axes, the coefficient alpha of a
  ! corner its derivative of that multi-index there, the twist among
  ! them, at the product of p + 1 Gauss-Legendre points along each axis,
  ! the jet of the basis to the derivatives named. Invalid input: a
  ! degree other than 2 order + 1, cells of another kind, or a cell
  ! that is not its reference cell scaled along the axes.
  !===================================================================!

  function jet_elements(this, cells, order, derivatives) result(set)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    integer              , intent(in) :: order, derivatives
    type(element_quadrature)          :: set

    type(reference_element) :: element
    type(element_table)     :: table
    real(dp), allocatable   :: centre(:), weight(:), position(:,:), jet(:,:,:), corner(:,:), sites(:,:,:)
    integer , allocatable   :: place(:,:), local(:)
    integer                 :: d, kind, ne, nv, nq, e, q, i, k, b, c

    if (triangles(cells)) then
       set = triangle_elements(this, cells, order, derivatives)
       return
    end if
    d = cells % dimension
    call jet_element(this, cells, order, kind, element, place)
    ne = size(cells % num_cell_corners)
    nv = element % num_vertices()
    set % dimension   = d
    set % order       = order
    set % derivatives = derivatives
    call set % indexed()
    table = element % tabulated(quadrature_rule(kind, this % degree + 1), set % beta)
    nq    = table % rule % num_points()
    allocate(set % node(nv, ne), set % weight(nq, ne), set % position(d, nq, ne))
    allocate(set % basis(0:set % num_derivatives() - 1, 0:set % num_coefficients() - 1, nv, nq, ne))
    allocate(sites(d, nv, ne))
    do e = 1, ne
       local  = box_corners(cells, e, element)
       corner = cells % corner_positions(e)
       set % node(:, e) = cells % cell_corners(local, e)
       sites(:, :, e)   = corner(:, local)
       call table % mapped(sites(:, :, e), weight, position, jet)
       set % weight(:, e)      = weight
       set % position(:, :, e) = position
       do q = 1, nq
          do i = 1, nv
             do k = 0, set % num_coefficients() - 1
                c = place(k, i)
                do b = 1, set % num_derivatives()
                   set % basis(b - 1, k, i, q, e) = jet(b, c, q)
                end do
             end do
          end do
       end do
    end do
    call values_of(cells % cell_centres, centre)
    call tested(set, centre, sites)

  end function jet_elements

  !===================================================================!
  ! Returns the element of the vertex jets of the order on the boxes of
  ! a mesh, its kind, and place(k, i) its coefficient of the node's
  ! coefficient k (jet_indices) at its vertex i. Invalid input: a
  ! degree other than 2 order + 1, or cells other than quadrangles in
  ! the plane or hexahedra in space.
  !===================================================================!

  subroutine jet_element(this, cells, order, kind, element, place)

    class(finite_element)  , intent(in)  :: this
    type(mesh)             , intent(in)  :: cells
    integer                , intent(in)  :: order
    integer                , intent(out) :: kind
    type(reference_element), intent(out) :: element
    integer, allocatable   , intent(out) :: place(:,:)

    integer, allocatable :: alpha(:,:)
    integer              :: d, c, k
    character(len=250)   :: message

    d = cells % dimension
    if (this % degree /= 2 * order + 1) then
       write(message,'(a,i0,a,i0,a,i0)') 'operation_finite_element: the coefficients of order ', order, &
            & ' at the corners of a box determine the polynomials of degree ', 2 * order + 1, ' along each axis; &
            &degree = ', this % degree
       error stop trim(message)
    end if
    kind = merge(CELL_QUADRANGLE, CELL_HEXAHEDRON, d == 2)
    if (.not. cells % has_corners() .or. (d /= 2 .and. d /= 3) .or. any(cells % cell_kinds /= kind)) then
       error stop 'operation_finite_element: the vertex jets of an order above zero are the elements of a mesh of &
            &quadrangles in the plane or hexahedra in space, its corners the points: corners(mesh(file))'
    end if
    element = reference_element(kind, order)
    alpha   = jet_indices(d, d * order, order)
    allocate(place(0:size(alpha, 2) - 1, element % num_vertices()), source=0)
    do c = 1, element % num_coefficients()
       do k = 1, size(alpha, 2)
          if (all(alpha(:, k) == element % alpha(:, c))) place(k - 1, element % at(c)) = c
       end do
    end do

  end subroutine jet_element

  !===================================================================!
  ! Returns the corners of the box e of a mesh in the order of its
  ! element's reference vertices, each by its place among the cell's
  ! corners: the corner at the cell's lower end along an axis where the
  ! vertex's coordinate is zero, at its upper end where it is one,
  ! whatever the order the mesh stores them in. Invalid input: a cell
  ! that is not a box along the axes.
  !===================================================================!

  function box_corners(cells, e, element) result(node)

    type(mesh)             , intent(in) :: cells
    integer                , intent(in) :: e
    type(reference_element), intent(in) :: element
    integer                             :: node(element % num_vertices())

    real(dp), allocatable :: corner(:,:), lower(:), upper(:), target(:)
    integer               :: nv, v, c

    nv     = element % num_vertices()
    corner = cells % corner_positions(e)
    corner = corner(:, 1:nv)
    lower  = minval(corner, dim=2)
    upper  = maxval(corner, dim=2)
    node   = 0
    do v = 1, nv
       target = lower + (upper - lower) * element % vertex(:, v)
       do c = 1, nv
          if (all(abs(corner(:, c) - target) <= 1.0e-9_dp * maxval(upper - lower))) node(v) = c
       end do
    end do
    if (any(node == 0)) then
       error stop 'operation_finite_element: a cell of the vertex jets is a box along the axes'
    end if

  end function box_corners

  !===================================================================!
  ! Returns the elements of a mesh of the lattice values, one per kind
  ! of its cells, of(e) the element of cell e, and vertex_node(:, k)
  ! the coefficients of element k at its vertices, the nodes that map
  ! its cell. Invalid input: a cell of another kind, of another
  ! dimension than the mesh's, or over other nodes than its element's
  ! coefficients.
  !===================================================================!

  subroutine kinds_of(this, cells, elements, of, vertex_node)

    class(finite_element)               , intent(in)  :: this
    type(mesh)                          , intent(in)  :: cells
    type(reference_element), allocatable, intent(out) :: elements(:)
    integer                , allocatable, intent(out) :: of(:), vertex_node(:,:)

    integer, allocatable :: kinds(:)
    integer              :: e, k, c, ne

    ne = size(cells % num_cell_corners)
    allocate(kinds(0), of(ne))
    do e = 1, ne
       if (cells % cell_kinds(e) < 1 .or. cells % cell_kinds(e) > 7) then
          error stop 'operation_finite_element: the elements are segments, triangles, quadrangles, tetrahedra, &
               &hexahedra, prisms or pyramids'
       end if
       if (.not. any(kinds == cells % cell_kinds(e))) kinds = [kinds, cells % cell_kinds(e)]
       of(e) = findloc(kinds, cells % cell_kinds(e), dim=1)
    end do
    allocate(elements(size(kinds)))
    allocate(vertex_node(8, size(kinds)), source=0)
    do k = 1, size(kinds)
       elements(k) = reference_element(kinds(k), 0, degree=this % degree)
       if (elements(k) % dimension /= cells % dimension) then
          error stop 'operation_finite_element: the cells of the mesh are of its dimension'
       end if
       do c = 1, elements(k) % num_coefficients()
          if (elements(k) % at(c) > 0) vertex_node(elements(k) % at(c), k) = c
       end do
    end do
    do e = 1, ne
       if (cells % num_cell_corners(e) /= elements(of(e)) % num_coefficients()) then
          error stop 'operation_finite_element: the cells of the mesh are over the nodes of the element''s degree, &
               &nodes(mesh(file), degree) for a degree above one'
       end if
    end do

  end subroutine kinds_of

  !===================================================================!
  ! Returns the quadrature of a face of the region, the points on_face
  ! on it (face_quadrature, derivative_approximation): on a line of
  ! vertex jets the end point, the segment it bounds its cell; on a
  ! mesh of the lattice values every face of a cell whose vertices are
  ! all on the region's face, at its rule of p + 2 points along each
  ! axis (face_rule), the cell's basis there as the cell's elements
  ! map it, the face's measure and the outward normal (conormal)
  !===================================================================!

  function face_quadrature(this, cells, on_face, order, derivatives, codimension) result(set)

    class(finite_element), intent(in)           :: this
    type(mesh)           , intent(in)           :: cells
    integer              , intent(in)           :: on_face(:), order, derivatives
    integer              , intent(in), optional :: codimension
    type(element_quadrature)                    :: set

    type(reference_element)              :: element
    type(reference_element), allocatable :: elements(:)
    type(element_table)      :: table
    type(quadrature_rule)    :: rule
    real(dp), allocatable    :: centre(:), weight(:), position(:,:), jet(:,:,:), tangent(:,:,:), e_face(:,:)
    real(dp), allocatable    :: site_weight(:), site_position(:,:), site_basis(:,:,:), site_normal(:,:), middle(:)
    real(dp), allocatable    :: corner(:,:), padded(:,:)
    integer , allocatable    :: beta(:,:), vertex_node(:,:), site_node(:,:), fv(:), of(:)
    logical , allocatable    :: on(:)
    real(dp)                 :: measure, normal(3)
    integer                  :: d, nn, ne, e, f, q, b, r, c, i, k, o, lower, upper, ns, nc, nv

    allocate(on(cells % num_vertices()), source=.false.)
    on(on_face) = .true.
    if (present(codimension)) then
       if (codimension > 1) then
          set = intersection_quadrature(this, cells, on, order, derivatives, codimension)
          return
       end if
    end if
    if (cells % dimension == 1 .and. .not. cells % has_corners()) then
       ! a line of vertex jets: each end point on the face, the segment
       ! it bounds
       call values_of(cells % cell_centres, centre)
       element = reference_element(CELL_SEGMENT, order)
       nn      = 2 * (order + 1)
       allocate(site_node(2, size(on_face)), site_weight(size(on_face)), site_position(1, size(on_face)))
       allocate(site_basis(0:derivatives, 0:order, 2 * size(on_face)), site_normal(1, size(on_face)))
       allocate(rule % point(1, 1), rule % weight(1))
       rule % weight = 1.0_dp
       ns = 0
       do k = 1, cells % num_edges()
          if (.not. cells % edge_has_head(k)) cycle
          lower = cells % edge_tail(k)
          upper = cells % edge_head(k)
          if (centre(lower) > centre(upper)) then
             lower = cells % edge_head(k)
             upper = cells % edge_tail(k)
          end if
          do i = 1, 2
             c = merge(lower, upper, i == 1)
             if (.not. on(c)) cycle
             ! the end point, the other end of its only segment
             if (count([(cells % edge_has_head(r) .and. (cells % edge_tail(r) == c .or. cells % edge_head(r) == c), &
                  & r = 1, cells % num_edges())]) > 1) cycle
             ns = ns + 1
             rule % point(1, 1) = real(i - 1, dp)
             table = element % tabulated(rule, reshape([(o, o = 0, derivatives)], [1, derivatives + 1]))
             call table % mapped(reshape([centre(lower), centre(upper)], [1, 2]), weight, position, jet)
             site_node(:, ns)     = [lower, upper]
             site_weight(ns)      = 1.0_dp
             site_position(:, ns) = position(:, 1)
             site_normal(1, ns)   = merge(-1.0_dp, 1.0_dp, i == 1)
             do q = 1, 2
                do o = 0, derivatives
                   site_basis(o, :, 2 * (ns - 1) + q) = jet(o + 1, (q - 1) * (order + 1) + 1:q * (order + 1), 1)
                end do
             end do
          end do
       end do
       set % dimension   = 1
       set % order       = order
       set % derivatives = derivatives
       call set % indexed()
       allocate(set % node(2, ns), set % weight(1, ns), set % position(1, 1, ns), set % normal(1, ns))
       allocate(set % basis(0:derivatives, 0:order, 2, 1, ns))
       set % node          = site_node(:, 1:ns)
       set % weight(1, :)  = site_weight(1:ns)
       set % position(:, 1, :) = site_position(:, 1:ns)
       set % normal        = site_normal(:, 1:ns)
       do k = 1, ns
          do q = 1, 2
             set % basis(:, :, q, 1, k) = site_basis(:, :, 2 * (k - 1) + q)
          end do
       end do
       return
    end if

    ! the vertex jets on boxes: each face of a cell with its corners on
    ! the region's face, at a rule of p + 1 points along each axis
    if (order > 0) then
       set = jet_face_quadrature(this, cells, on, order, derivatives)
       return
    end if

    ! the lattice values: each face of a cell with its vertices on the
    ! region's face, a cell of fewer coefficients repeating its first
    ! node past its own as its elements do
    d  = cells % dimension
    ne = size(cells % num_cell_corners)
    call kinds_of(this, cells, elements, of, vertex_node)
    nn = maxval([(elements(k) % num_coefficients(), k = 1, size(elements))])
    beta = jet_indices(d, derivatives, derivatives)
    allocate(site_node(nn, 0), site_weight(0), site_position(d, 0), site_normal(d, 0))
    ! the jets of a site after those of the sites before it, from one
    allocate(site_basis(size(beta, 2), nn, 0), padded(size(beta, 2), nn))
    do k = 1, size(elements)
       associate (el => elements(k))
         nc = el % num_coefficients()
         nv = el % num_vertices()
         do f = 1, el % num_faces()
            fv     = el % face_vertices(f)
            e_face = el % face_tangents(f)
            rule   = el % face_rule(f, this % degree + 2)
            table  = el % tabulated(rule, beta)
            do e = 1, ne
               if (of(e) /= k) cycle
               if (.not. all(on(cells % cell_corners(vertex_node(fv, k), e)))) cycle
               corner = cells % corner_positions(e)
               corner = corner(:, vertex_node(1:nv, k))
               call table % mapped(corner, weight, position, jet, tangent)
               middle = sum(corner, dim=2) / real(nv, dp)
               padded = 0.0_dp
               do q = 1, rule % num_points()
                  call conormal(tangent(:, :, q), e_face, position(:, q) - middle, measure, normal(1:d))
                  padded(:, 1:nc) = jet(:, :, q)
                  site_node     = reshape([site_node, cells % cell_corners(1:nc, e), &
                       & spread(cells % cell_corners(1, e), 1, nn - nc)], [nn, size(site_weight) + 1])
                  site_weight   = [site_weight, rule % weight(q) * measure]
                  site_position = reshape([site_position, position(:, q)], [d, size(site_weight)])
                  site_normal   = reshape([site_normal, normal(1:d)], [d, size(site_weight)])
                  site_basis    = reshape([site_basis, padded], [size(beta, 2), nn, size(site_weight)])
               end do
            end do
         end do
       end associate
    end do
    ns = size(site_weight)
    set % dimension   = d
    set % order       = 0
    set % derivatives = derivatives
    call set % indexed()
    allocate(set % node(nn, ns), set % weight(1, ns), set % position(d, 1, ns), set % normal(d, ns))
    allocate(set % basis(0:size(beta, 2) - 1, 0:0, nn, 1, ns))
    set % node              = site_node
    set % weight(1, :)      = site_weight
    set % position(:, 1, :) = site_position
    set % normal            = site_normal
    do k = 1, ns
       do b = 0, size(beta, 2) - 1
          set % basis(b, 0, :, 1, k) = site_basis(b + 1, :, k)
       end do
    end do

  end function face_quadrature

  !===================================================================!
  ! Returns the quadrature of an intersection of faces of the region,
  ! of the codimension given, on(p) whether the point p lies on it,
  ! for the lattice values and the vertex jets alike: of the dimension
  ! of the mesh, its corners, each a site at the vertex of one cell
  ! there, of weight one; of one less, in a solid, its edges, each edge
  ! of a cell whose ends lie there, once, at a rule of p + 2 points
  ! along it (p + 1 for the vertex jets), each weight times the edge's
  ! length. A site has no normal. Invalid input: an intersection of a
  ! dimension above one.
  !===================================================================!

  function intersection_quadrature(this, cells, on, order, derivatives, codimension) result(set)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    logical              , intent(in) :: on(:)
    integer              , intent(in) :: order, derivatives, codimension

    type(element_quadrature)             :: set
    type(reference_element), allocatable :: elements(:)
    type(reference_element)              :: element
    type(element_table)                  :: table
    type(quadrature_rule)                :: rule, along
    real(dp), allocatable :: weight(:), position(:,:), jet(:,:,:), tangent(:,:,:), corner(:,:), padded(:,:)
    real(dp), allocatable :: site_weight(:), site_position(:,:), site_basis(:,:,:)
    integer , allocatable :: of(:), vertex_node(:,:), place(:,:), node(:), site_node(:,:), fv(:), pairs(:,:)
    integer , allocatable :: taken(:,:), vertex_of(:)
    logical , allocatable :: used(:)
    real(dp)              :: length
    integer               :: d, ne, nn, nk, nb, kind, k, e, v, w, q, f, c, i, ns, n

    d = cells % dimension
    if (codimension /= d .and. codimension /= d - 1) then
       error stop 'operation_finite_element: an intersection of faces of the region is its corners or, in a solid, &
            &its edges'
    end if
    if (order > 0 .and. triangles(cells)) then
       set = triangle_corners(this, cells, on, (this % degree - 1) / 4, derivatives)
       return
    end if
    set % dimension   = d
    set % order       = order
    set % derivatives = derivatives
    call set % indexed()
    nk = set % num_coefficients()
    nb = set % num_derivatives()
    ne = size(cells % num_cell_corners)
    if (order > 0) then
       call jet_element(this, cells, order, kind, element, place)
       elements = [element]
       allocate(of(ne), source=1)
       nn = element % num_vertices()
       n  = this % degree + 1
    else
       call kinds_of(this, cells, elements, of, vertex_node)
       nn = maxval([(elements(k) % num_coefficients(), k = 1, size(elements))])
       n  = merge(3, this % degree + 2, this % degree == 1)
    end if
    along = quadrature_rule(CELL_SEGMENT, n)
    allocate(site_node(nn, 0), site_weight(0), site_position(d, 0), site_basis(nb, nn * nk, 0))
    allocate(used(cells % num_vertices()), source=.false.)
    allocate(taken(2, 0))
    do e = 1, ne
       k = of(e)
       associate (el => elements(k))
         ! the cell's nodes in its element's order, and its vertices' nodes
         corner = cells % corner_positions(e)
         if (order > 0) then
            vertex_of = box_corners(cells, e, el)
            node      = cells % cell_corners(vertex_of, e)
         else
            node      = [cells % cell_corners(1:el % num_coefficients(), e), &
                 & spread(cells % cell_corners(1, e), 1, nn - el % num_coefficients())]
            vertex_of = vertex_node(1:el % num_vertices(), k)
         end if
         corner = corner(:, vertex_of)
         vertex_of = cells % cell_corners(vertex_of, e)
         ! the corners, or the edges, the vertex pairs of the faces
         if (codimension == d) then
            pairs = reshape([(v, v, v = 1, el % num_vertices())], [2, el % num_vertices()])
         else
            allocate(pairs(2, 0))
            do f = 1, el % num_faces()
               fv = el % face_vertices(f)
               fv = pack(fv, fv > 0)
               do c = 1, size(fv)
                  v = min(fv(c), fv(mod(c, size(fv)) + 1))
                  w = max(fv(c), fv(mod(c, size(fv)) + 1))
                  if (.not. any(pairs(1, :) == v .and. pairs(2, :) == w)) pairs = reshape([pairs, v, w], &
                       & [2, size(pairs, 2) + 1])
               end do
            end do
         end if
         do c = 1, size(pairs, 2)
            v = pairs(1, c)
            w = pairs(2, c)
            if (.not. (on(vertex_of(v)) .and. on(vertex_of(w)))) cycle
            ! each corner or edge once
            if (codimension == d) then
               if (used(vertex_of(v))) cycle
               used(vertex_of(v)) = .true.
               allocate(rule % point(d, 1), rule % weight(1))
               rule % point(:, 1) = el % vertex(:, v)
               rule % weight      = 1.0_dp
            else
               if (any(taken(1, :) == min(vertex_of(v), vertex_of(w)) .and. &
                    & taken(2, :) == max(vertex_of(v), vertex_of(w)))) cycle
               taken = reshape([taken, min(vertex_of(v), vertex_of(w)), max(vertex_of(v), vertex_of(w))], &
                    & [2, size(taken, 2) + 1])
               allocate(rule % point(d, n), rule % weight(n))
               do q = 1, n
                  rule % point(:, q) = el % vertex(:, v) + along % point(1, q) * (el % vertex(:, w) - el % vertex(:, v))
               end do
               rule % weight = along % weight
            end if
            table = el % tabulated(rule, set % beta)
            call table % mapped(corner, weight, position, jet, tangent)
            do q = 1, rule % num_points()
               if (codimension == d) then
                  length = 1.0_dp
               else
                  length = norm2(matmul(tangent(:, :, q), el % vertex(:, w) - el % vertex(:, v)))
               end if
               allocate(padded(nb, nn * nk), source=0.0_dp)
               do i = 1, nn
                  do f = 0, nk - 1
                     if (order > 0) then
                        padded(:, (i - 1) * nk + f + 1) = jet(:, place(f, i), q)
                     else if (i <= el % num_coefficients()) then
                        padded(:, (i - 1) * nk + f + 1) = jet(:, i, q)
                     end if
                  end do
               end do
               site_node     = reshape([site_node, node], [nn, size(site_weight) + 1])
               site_weight   = [site_weight, rule % weight(q) * length]
               site_position = reshape([site_position, position(:, q)], [d, size(site_weight)])
               site_basis    = reshape([site_basis, padded], [nb, nn * nk, size(site_weight)])
               deallocate(padded)
            end do
            deallocate(rule % point, rule % weight)
         end do
         deallocate(pairs)
       end associate
    end do
    ns = size(site_weight)
    allocate(set % node(nn, ns), set % weight(1, ns), set % position(d, 1, ns), set % normal(d, ns))
    allocate(set % basis(0:nb - 1, 0:nk - 1, nn, 1, ns))
    set % node              = site_node
    set % weight(1, :)      = site_weight
    set % position(:, 1, :) = site_position
    set % normal            = 0.0_dp
    do e = 1, ns
       do i = 1, nn
          do f = 0, nk - 1
             set % basis(:, f, i, 1, e) = site_basis(:, (i - 1) * nk + f + 1, e)
          end do
       end do
    end do

  end function intersection_quadrature

  !===================================================================!
  ! Returns the quadrature of a face of the region on a mesh of the
  ! vertex jets of the order (jet_elements): each face of a cell whose
  ! corners are all on the region's face, on(p) whether point p is, at
  ! its rule of p + 1 points along each axis, a site over the cell's
  ! corners with the face's measure and the cell's outward normal
  !===================================================================!

  function jet_face_quadrature(this, cells, on, order, derivatives) result(set)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    logical              , intent(in) :: on(:)
    integer              , intent(in) :: order, derivatives
    type(element_quadrature)          :: set

    type(reference_element) :: element
    type(element_table)     :: table
    type(quadrature_rule)   :: rule
    real(dp), allocatable   :: weight(:), position(:,:), jet(:,:,:), tangent(:,:,:), e_face(:,:), corner(:,:)
    real(dp), allocatable   :: site_weight(:), site_position(:,:), site_normal(:,:), site_jet(:,:,:), middle(:)
    integer , allocatable   :: place(:,:), site_node(:,:), fv(:), node(:)
    real(dp)                :: measure, normal(3)
    integer                 :: d, kind, ne, nv, e, f, q, i, k, ns, nk, nb

    if (triangles(cells)) then
       set = triangle_face_quadrature(this, cells, on, (this % degree - 1) / 4, derivatives)
       return
    end if
    d = cells % dimension
    call jet_element(this, cells, order, kind, element, place)
    set % dimension   = d
    set % order       = order
    set % derivatives = derivatives
    call set % indexed()
    ne = size(cells % num_cell_corners)
    nv = element % num_vertices()
    nk = set % num_coefficients()
    nb = set % num_derivatives()
    allocate(site_node(nv, 0), site_weight(0), site_position(d, 0), site_normal(d, 0), site_jet(nb, nk * nv, 0))
    do f = 1, element % num_faces()
       fv     = element % face_vertices(f)
       e_face = element % face_tangents(f)
       rule   = element % face_rule(f, this % degree + 1)
       table  = element % tabulated(rule, set % beta)
       do e = 1, ne
          node   = box_corners(cells, e, element)
          corner = cells % corner_positions(e)
          corner = corner(:, node)
          node   = cells % cell_corners(node, e)
          if (.not. all(on(node(fv)))) cycle
          call table % mapped(corner, weight, position, jet, tangent)
          middle = sum(corner, dim=2) / real(nv, dp)
          do q = 1, rule % num_points()
             call conormal(tangent(:, :, q), e_face, position(:, q) - middle, measure, normal(1:d))
             site_node     = reshape([site_node, node], [nv, size(site_weight) + 1])
             site_weight   = [site_weight, rule % weight(q) * measure]
             site_position = reshape([site_position, position(:, q)], [d, size(site_weight)])
             site_normal   = reshape([site_normal, normal(1:d)], [d, size(site_weight)])
             site_jet      = reshape([site_jet, jet(:, :, q)], [nb, nk * nv, size(site_weight)])
          end do
       end do
    end do
    ns = size(site_weight)
    allocate(set % node(nv, ns), set % weight(1, ns), set % position(d, 1, ns), set % normal(d, ns))
    allocate(set % basis(0:nb - 1, 0:nk - 1, nv, 1, ns))
    set % node              = site_node
    set % weight(1, :)      = site_weight
    set % position(:, 1, :) = site_position
    set % normal            = site_normal
    do e = 1, ns
       do i = 1, nv
          do k = 0, nk - 1
             set % basis(:, k, i, 1, e) = site_jet(:, place(k, i), e)
          end do
       end do
    end do

  end function jet_face_quadrature


  !===================================================================!
  ! Returns whether the cells of a mesh are triangles of the plane, its
  ! corners its points
  !===================================================================!

  logical function triangles(cells)
    type(mesh), intent(in) :: cells
    triangles = cells % dimension == 2 .and. cells % has_corners()
    if (triangles) triangles = all(cells % cell_kinds == CELL_TRIANGLE)
  end function triangles

  !===================================================================!
  ! Returns the elements of a mesh of triangles, its corners its points,
  ! under a law that determines coefficients of the order r: the vertex
  ! jets of the total order 2r, their space the polynomials of degree
  ! N = 4r + 1 whose derivative of the order j along the normal of each
  ! edge, j = 1 to r, is of degree N - 2j along it, P_(3r+1) among them.
  ! Along an edge a member and its normal derivatives to the order r are
  ! each read from the jets at the edge's ends alone, so that the basis
  ! is C^r across the cells, whatever their shapes. At r = 1, Bell's
  ! element, of degree 5, 18 members, P4 among them, C1:
  !
  !            3           at each vertex   u  u_x  u_xx  u_y  u_yy  u_xy
  !           / \
  !          /   \         along an edge    u: P5 from u, u_t, u_tt
  !         /     \                         u_n: P3 from u_n, u_nt
  !        1 ----- 2       at both ends
  !
  ! At r = 2, of degree 9, the derivatives to the total order four at
  ! each vertex, 45 members, P7 among them, C2: along an edge u of
  ! degree 9 from its derivatives along the edge to the order four,
  ! u_n of degree 7 from those of u_n to the order three, and u_nn of
  ! degree 5 from those of u_nn to the order two.
  !
  ! Its basis is formed on each cell in the coordinates of the plane
  ! (triangle_jet_basis), at the rule of N points along each axis
  ! collapsed onto the triangle, exact on the polynomials of degree
  ! 2N - 2, the products of its derivatives of the order r + 1 among
  ! them, with every derivative the law reads. Invalid input: a degree
  ! other than 4r + 1.
  !===================================================================!

  function triangle_elements(this, cells, order, derivatives) result(set)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    integer              , intent(in) :: order, derivatives
    type(element_quadrature)          :: set

    type(quadrature_rule) :: rule
    real(dp), allocatable :: centre(:), corner(:,:), points(:,:), jet(:,:,:,:), sites(:,:,:)
    integer               :: ne, nq, e, q, i, k, b

    call require_triangle_jets(this, order)
    ne = size(cells % num_cell_corners)
    call triangle_set(set, order, derivatives)
    rule = quadrature_rule(CELL_TRIANGLE, this % degree)
    nq   = rule % num_points()
    allocate(set % node(3, ne), set % weight(nq, ne), set % position(2, nq, ne), points(2, nq))
    allocate(set % basis(0:set % num_derivatives() - 1, 0:set % num_coefficients() - 1, 3, nq, ne))
    allocate(sites(2, 3, ne))
    do e = 1, ne
       set % node(:, e) = cells % cell_corners(1:3, e)
       corner = cells % corner_positions(e)
       sites(:, :, e) = corner(:, 1:3)
       do q = 1, nq
          points(:, q) = corner(:, 1) + rule % point(1, q) * (corner(:, 2) - corner(:, 1)) &
               &       + rule % point(2, q) * (corner(:, 3) - corner(:, 1))
       end do
       set % weight(:, e)      = rule % weight * 2.0_dp * area_of(corner)
       set % position(:, :, e) = points
       jet = triangle_jet_basis(corner, order, set % alpha, set % beta, points)
       do q = 1, nq
          do i = 1, 3
             do k = 1, set % num_coefficients()
                do b = 1, set % num_derivatives()
                   set % basis(b - 1, k - 1, i, q, e) = jet(b, k, i, q)
                end do
             end do
          end do
       end do
    end do
    call values_of(cells % cell_centres, centre)
    call tested(set, centre, sites)

  end function triangle_elements

  !===================================================================!
  ! Returns the quadrature of a face of the region on a mesh of the
  ! vertex jets of the order r on triangles (triangle_elements), r the
  ! method's (degree - 1) / 4, the face's caller naming the order of the
  ! coefficients, 2r: each edge of a cell whose ends are on the region's
  ! face,
  ! on(p) whether point p is, at a rule of p + 2 points along it, a
  ! site over the cell's corners with the edge's length and the cell's
  ! outward normal, away from its third vertex
  !===================================================================!

  function triangle_face_quadrature(this, cells, on, order, derivatives) result(set)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    logical              , intent(in) :: on(:)
    integer              , intent(in) :: order, derivatives
    type(element_quadrature)          :: set

    type(quadrature_rule) :: along
    real(dp), allocatable :: corner(:,:), points(:,:), jet(:,:,:,:), weights(:), normals(:,:), positions(:,:)
    real(dp), allocatable :: jets(:,:,:,:)
    integer , allocatable :: nodes(:,:), node(:)
    real(dp)              :: tangent(2), normal(2), length
    integer               :: e, a, v, w, u, q, ns, nk, nb

    call require_triangle_jets(this, order)
    call triangle_set(set, order, derivatives)
    nk    = set % num_coefficients()
    nb    = set % num_derivatives()
    along = quadrature_rule(CELL_SEGMENT, this % degree + 2)
    allocate(nodes(3, 0), weights(0), normals(2, 0), positions(2, 0), jets(nb, nk, 3, 0))
    allocate(points(2, along % num_points()))
    do e = 1, size(cells % num_cell_corners)
       node   = cells % cell_corners(1:3, e)
       corner = cells % corner_positions(e)
       do a = 1, 3
          v = a
          w = mod(a, 3) + 1
          u = mod(a + 1, 3) + 1
          if (.not. (on(node(v)) .and. on(node(w)))) cycle
          length  = norm2(corner(:, w) - corner(:, v))
          tangent = (corner(:, w) - corner(:, v)) / length
          normal  = [tangent(2), -tangent(1)]
          if (dot_product(normal, corner(:, u) - corner(:, v)) > 0.0_dp) normal = -normal
          do q = 1, along % num_points()
             points(:, q) = corner(:, v) + along % point(1, q) * (corner(:, w) - corner(:, v))
          end do
          jet = triangle_jet_basis(corner, order, set % alpha, set % beta, points)
          do q = 1, along % num_points()
             nodes     = reshape([nodes, node], [3, size(weights) + 1])
             weights   = [weights, along % weight(q) * length]
             normals   = reshape([normals, normal], [2, size(weights)])
             positions = reshape([positions, points(:, q)], [2, size(weights)])
             jets      = reshape([jets, jet(:, :, :, q)], [nb, nk, 3, size(weights)])
          end do
       end do
    end do
    ns = size(weights)
    allocate(set % node(3, ns), set % weight(1, ns), set % position(2, 1, ns), set % normal(2, ns))
    allocate(set % basis(0:nb - 1, 0:nk - 1, 3, 1, ns))
    set % node              = nodes
    set % weight(1, :)      = weights
    set % position(:, 1, :) = positions
    set % normal            = normals
    do q = 1, ns
       set % basis(:, :, :, 1, q) = jets(:, :, :, q)
    end do

  end function triangle_face_quadrature

  !===================================================================!
  ! Returns the quadrature of the corners of the region on a mesh of the
  ! vertex jets of the order on triangles, on(p) whether point p is
  ! one: each a site at the vertex of one cell there, of weight one,
  ! without a normal
  !===================================================================!

  function triangle_corners(this, cells, on, order, derivatives) result(set)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    logical              , intent(in) :: on(:)
    integer              , intent(in) :: order, derivatives
    type(element_quadrature)          :: set

    real(dp), allocatable :: corner(:,:), jet(:,:,:,:), positions(:,:), jets(:,:,:,:)
    integer , allocatable :: nodes(:,:), node(:)
    logical , allocatable :: used(:)
    integer               :: e, v, ns, nk, nb

    associate (u1 => this); end associate
    call triangle_set(set, order, derivatives)
    nk = set % num_coefficients()
    nb = set % num_derivatives()
    allocate(nodes(3, 0), positions(2, 0), jets(nb, nk, 3, 0), used(size(on)))
    used = .false.
    do e = 1, size(cells % num_cell_corners)
       node   = cells % cell_corners(1:3, e)
       corner = cells % corner_positions(e)
       do v = 1, 3
          if (.not. on(node(v)) .or. used(node(v))) cycle
          used(node(v)) = .true.
          jet       = triangle_jet_basis(corner, order, set % alpha, set % beta, corner(:, v:v))
          nodes     = reshape([nodes, node], [3, size(nodes, 2) + 1])
          positions = reshape([positions, corner(:, v)], [2, size(nodes, 2)])
          jets      = reshape([jets, jet(:, :, :, 1)], [nb, nk, 3, size(nodes, 2)])
       end do
    end do
    ns = size(nodes, 2)
    allocate(set % node(3, ns), set % weight(1, ns), set % position(2, 1, ns), set % normal(2, ns))
    allocate(set % basis(0:nb - 1, 0:nk - 1, 3, 1, ns))
    set % node              = nodes
    set % weight            = 1.0_dp
    set % position(:, 1, :) = positions
    set % normal            = 0.0_dp
    do v = 1, ns
       set % basis(:, :, :, 1, v) = jets(:, :, :, v)
    end do

  end function triangle_corners

  !===================================================================!
  ! Sets the tables of the vertex jets of the order r on triangles: in
  ! the plane, the coefficients the derivatives to the total order 2r,
  ! the jet to derivatives
  !===================================================================!

  subroutine triangle_set(set, order, derivatives)
    type(element_quadrature), intent(inout) :: set
    integer                 , intent(in)    :: order, derivatives
    set % dimension   = 2
    set % order       = 2 * order
    set % total       = 2 * order
    set % derivatives = derivatives
    call set % indexed()
  end subroutine triangle_set

  !===================================================================!
  ! Stops unless the method is the vertex jets of the order r on
  ! triangles: of degree 4r + 1, under a law that determines
  ! coefficients of the order r, one at least, C^r across the cells
  !===================================================================!

  subroutine require_triangle_jets(this, order)
    class(finite_element), intent(in) :: this
    integer              , intent(in) :: order
    character(len=250)                :: message
    if (order < 1 .or. this % degree /= 4 * order + 1) then
       write(message,'(a,i0,a,i0)') 'operation_finite_element: on triangles the vertex jets of the total order 2r &
            &are of degree 4r + 1, C^r across the cells, under a law that determines coefficients of the order r, &
            &Bell''s element at r = 1; order = ', order, ', degree = ', this % degree
       error stop trim(message)
    end if
  end subroutine require_triangle_jets

  !===================================================================!
  ! Returns the area of a triangle of the plane, its corners the
  ! columns
  !===================================================================!

  pure real(dp) function area_of(corner)
    real(dp), intent(in) :: corner(:,:)
    area_of = 0.5_dp * abs((corner(1, 2) - corner(1, 1)) * (corner(2, 3) - corner(2, 1)) &
         &                - (corner(1, 3) - corner(1, 1)) * (corner(2, 2) - corner(2, 1)))
  end function area_of


end module operation_finite_element
