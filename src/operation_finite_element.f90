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
! points along each axis its nodes, the spectral element, on the
! reference cell mapped to each cell by the values at its vertices. On
! a line the same element reads the nodes on the segments between the
! points, nodes(points(n), degree). The quadrature is the tensor
! product of Gauss-Legendre rules of three points at degree one and of
! p + 2 above, collapsed onto a simplex and a pyramid.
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
       & conormal
  use operation_derivative_approximation, only : derivative_approximation, element_quadrature, tested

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
    real(dp), allocatable :: centre(:), weight(:), position(:,:), jet(:,:,:)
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
    allocate(beta(d, 1 + d * derivatives), source=0)
    do r = 1, d * derivatives
       beta(r, 1 + r) = 1
    end do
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
    allocate(set % node(nn, ne), set % weight(nq, ne), set % position(d, nq, ne))
    allocate(set % basis(0:d * derivatives, 0:0, nn, nq, ne), source=0.0_dp)
    do e = 1, ne
       k  = of(e)
       nc = elements(k) % num_coefficients()
       nv = elements(k) % num_vertices()
       set % node(1:nc, e)      = cells % cell_corners(1:nc, e)
       set % node(nc + 1:nn, e) = cells % cell_corners(1, e)
       call tables(k) % mapped(cells % corners(1:d, cells % cell_corners(vertex_node(1:nv, k), e)), weight, &
            & position, jet)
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

  function face_quadrature(this, cells, on_face, order, derivatives) result(set)

    class(finite_element), intent(in) :: this
    type(mesh)           , intent(in) :: cells
    integer              , intent(in) :: on_face(:), order, derivatives
    type(element_quadrature)          :: set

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

    ! the lattice values: each face of a cell with its vertices on the
    ! region's face, a cell of fewer coefficients repeating its first
    ! node past its own as its elements do
    d  = cells % dimension
    ne = size(cells % num_cell_corners)
    call kinds_of(this, cells, elements, of, vertex_node)
    nn = maxval([(elements(k) % num_coefficients(), k = 1, size(elements))])
    allocate(beta(d, 1 + d * derivatives), source=0)
    do r = 1, d * derivatives
       beta(r, 1 + r) = 1
    end do
    allocate(site_node(nn, 0), site_weight(0), site_position(d, 0), site_normal(d, 0))
    ! the jets of a site after those of the sites before it, from one
    allocate(site_basis(1 + d * derivatives, nn, 0), padded(1 + d * derivatives, nn))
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
               corner = cells % corners(1:d, cells % cell_corners(vertex_node(1:nv, k), e))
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
                  site_basis    = reshape([site_basis, padded], [1 + d * derivatives, nn, size(site_weight)])
               end do
            end do
         end do
       end associate
    end do
    ns = size(site_weight)
    set % dimension   = d
    set % order       = 0
    set % derivatives = derivatives
    allocate(set % node(nn, ns), set % weight(1, ns), set % position(d, 1, ns), set % normal(d, ns))
    allocate(set % basis(0:d * derivatives, 0:0, nn, 1, ns))
    set % node              = site_node
    set % weight(1, :)      = site_weight
    set % position(:, 1, :) = site_position
    set % normal            = site_normal
    do k = 1, ns
       do b = 0, d * derivatives
          set % basis(b, 0, :, 1, k) = site_basis(b + 1, :, k)
       end do
    end do

  end function face_quadrature

end module operation_finite_element
