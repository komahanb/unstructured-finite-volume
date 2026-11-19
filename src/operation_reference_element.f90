!=====================================================================!
! Module that states the elements of a manifold: on each kind of cell
! a space of polynomials, the functionals that read the coefficients
! of a function, and the basis dual to them; a quadrature of the cell;
! and the map of the reference cell onto each cell of a mesh. It reads
! no law. It decomposes the functions on a supplied manifold into a
! basis, as a spectral decomposition does, and its laws are its own
! (test/finite-element).
!
! An element is a triple, a cell, a space and the functionals:
!
!      cell          the reference segment, triangle, quadrangle,
!                    tetrahedron, hexahedron, prism or pyramid, and its
!                    vertices
!      space         polynomials: P_p on a simplex; on a segment and a
!                    box Q_n, every product of powers each at most n;
!                    on a prism P_p of the triangle times P_p of the
!                    segment; on a pyramid the rational space of
!                    Bergot, Cohen and Durufle, x^i y^j z^m /
!                    (1 - z)^min(i, j) with i, j <= p and
!                    m <= p - max(i, j), P_p within it, at degree one
!                    1, x, y, z and x y / (1 - z)
!      functionals   the coefficients: L_c(f) = d^alpha_c f at the
!                    vertex v_c
!
! and the basis is dual to the functionals, L_c(psi_k) = delta_ck, the
! columns of the inverse of the square matrix A(c, m) = L_c(member_m)
! of the functionals applied to the members of the space.
!
! The vertex jets. On a segment and a box the coefficients of order r
! are, at each vertex, the derivatives d^alpha with every component of
! alpha at most r: the product of the vertices and the multi-indices
! {0..r}^d, the vertex outer and, within a vertex, the first axis
! outer. The space is Q_(2r+1), as many members as coefficients, and
! the basis is the tensor product of the segment's Hermite basis.
! Order zero is the values at the vertices, Q_1. Order one on a
! quadrangle is the value, the two slopes and the twist at each
! vertex, the element of Bogner, Fox and Schmit, whose functions and
! slopes are continuous across cells. On a simplex the order is zero,
! the values at the vertices, P1.
!
!      quadrangle, order 1      at each vertex   f, f_y, f_x, f_xy
!
!      4 o-------------o 3      16 coefficients, Q_3: x^a y^b with
!        |             |        a, b = 0..3
!        |             |
!      1 o-------------o 2
!
! The vertex jets on triangles. On a triangle of the plane the vertex
! jets of the total order 2r read the polynomials of degree N = 4r + 1
! whose derivative of the order j along the normal of each edge, j = 1
! to r, is of degree N - 2j along it, P_(3r+1) among them: along an
! edge a member's derivative of the order j along the normal is read
! from its derivatives along the edge to the order 2r - j at the ends,
! so that the basis is C^r across cells of any shapes. At r = 1 it is
! Bell's triangle, u, u_x, u_xx, u_y, u_yy and u_xy at each vertex, of
! degree 5, 18 members, P4 among them, C1: along an edge a member is a
! quintic read from u, u_t and u_tt at its ends, and its normal
! derivative a cubic read from u_n and u_nt. At r = 2 it is of degree
! 9, the derivatives to the total order four at each vertex, 45
! members, P7 among them, C2, its one bubble (l1 l2 l3)^3 fixed by
! the member's orthogonality to the bubble's part outside P7. It is not
! the image of a reference element under the map, the normal's
! direction not preserved; its basis is formed on each cell in the
! coordinates of the plane (triangle_jet_basis).
!
! The lattice values. The coefficients of degree p are the values at
! the nodes of a lattice of the cell, at its vertices, along its edges,
! on its faces and inside it: on a segment and a box the product of
! the p + 1 Gauss-Lobatto points of the segment, the space Q_p, the
! spectral element; on a simplex the lattice of the barycentric indices
! summing to p, each node placed by its support alone, the
! Gauss-Lobatto points along every edge (simplex_node), the space P_p;
! on a prism the triangle's lattice times the segment's; on a pyramid
! by levels along z, the base the square's lattice, the slanted faces
! and edges the simplex's, and inside at the height of the k-th
! Gauss-Lobatto point the lattice of the square of degree p - k scaled
! by 1 - z, (p + 1)(p + 2)(2p + 3) / 6 nodes, as many as the space has
! members, a member's value at the apex its limit. The pyramid's space
! is in H1, its second derivatives of the order 1 / (1 - z) toward the
! apex. Degree one is the values at the vertices.
!
!      quadrangle, degree 3            triangle, degree 3
!
!      o---o-----o---o                 o
!      |   :     :   |                 | \
!      o...o.....o...o                 o   o
!      |   :     :   |                 |     \
!      o...o.....o...o                 o   o   o
!      |   :     :   |                 |         \
!      o---o-----o---o                 o---o---o---o
!
! The numbering. A coefficient's support is the vertices whose blend
! is its point, each with an integer weight: of a vertex jet its one
! vertex, of a lattice node its lattice coordinates, the products of k
! and p - k along the axes of a box, the barycentric coordinates times
! p on a simplex. Two cells sharing an edge or a face give a
! coefficient on it the same support, whatever the order of their
! vertices, so the coefficients of a mesh are its supports, each
! numbered once (numbered): the graded incidence of its vertices,
! edges, faces and cells, a support of one vertex a vertex, of two an
! edge, and so on.
!
!      4 ------ 3 ------ 6      degree 3: the first node from 2
!      |   a    |   b    |      toward 3 is the support (2, 6),
!      1 ------ 2 ------ 5      (3, 3), read from a or from b
!
! The quadrature of a cell: Gauss-Legendre of n points on the unit
! segment; on a box the product of the segment's along its axes, the
! first axis outer; on a simplex the box's collapsed onto it, each
! coordinate after the first scaled by one less those before it, and
! the weight by the same factors:
!
!      xi_2                         xi_2
!       1 +--------+                 1 +
!         | .  .  .|                   | .
!         | .  .  .|      -->          | .  .
!         | .  .  .|                   | .  .  .
!       0 +--------+ xi_1            0 +--------+ xi_1
!
! The map. An element of values alone maps the reference cell onto a
! cell by a geometry, the basis of the values at its vertices unless
! another is given, a lattice of a higher degree for a curved cell,
!
!      x(xi)  =  sum over the geometry's coefficients i of  g_i(xi) x_i ,
!
! in a space of the cell's dimension or more, a curve or a surface in
! space among them: with J = dx / dxi, the metric G = J^T J, the
! measure sqrt(det G), P = J G^-1 and the connection P^T d2x/dxi2, the
! gradient along the cell P dphi/dxi and the Hessian P (d2phi/dxi2 -
! Gamma^k dphi/dxi_k) P^T (mapped, mapped_point). Above the second
! order, in a space of the cell's own dimension, the derivatives along
! x are the Taylor jets': the map's jet about the point reversed as a
! series to xi(x), and each basis function's jet composed with it
! (composed_jets), so that a law of the sixth order is tested with the
! third derivatives of its test functions through a curved map. An
! element whose
! coefficients read derivatives keeps the family of its functionals
! only under a scaling along the axes, x = x_1 + h xi componentwise, so
! its cell is the reference cell scaled (on a line every cell is), and
! the basis of the coefficient alpha is the reference's times h^alpha:
!
!      d^beta phi_c / dx^beta  =  h^(alpha_c - beta)  d^beta psi_c / dxi^beta
!
! The faces. A face of a cell is a cell of one dimension lower on its
! boundary, the image of the reference segment, triangle or
! quadrangle by its vertices (face_vertices, face_tangents E), with a
! rule of its own placed on it (face_rule); mapped with the cell, its
! measure is sqrt(det((J E)^T J E)) and its outward conormal the unit
! vector in the cell's tangent space normal to J E (conormal), where a
! law's flux on the face is integrated.
!
!      hexahedron   x = 0  4 1 5 8     faces of a cell, each mapped
!                   y = 0  1 2 6 5     by the cell's own geometry
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_reference_element

  use util_precision    , only : dp
  use util_factorisation, only : dense_factorisation
  use field_forms       , only : polynomial_form
  use operation_grid         , only : gauss_node_weight
  use relation_correspondence, only : correspondence, many_to_one, many_to_many

  implicit none

  private

  public :: quadrature_rule, reference_element, element_table
  public :: CELL_SEGMENT, CELL_TRIANGLE, CELL_QUADRANGLE, CELL_TETRAHEDRON, CELL_HEXAHEDRON, CELL_PRISM, CELL_PYRAMID
  public :: numbered_cells, mapped_point, conormal, composed_jets, taylor_indices, taylor_product, taylor_pairs
  public :: factorial_of
  public :: triangle_jet_basis

  ! The kinds of a cell, numbered as a mesh file numbers them
  integer, parameter :: CELL_SEGMENT = 1, CELL_TRIANGLE = 2, CELL_QUADRANGLE = 3, CELL_TETRAHEDRON = 4
  integer, parameter :: CELL_HEXAHEDRON = 5, CELL_PRISM = 6, CELL_PYRAMID = 7

  !-------------------------------------------------------------------!
  ! Type that models a quadrature of a reference cell: its points, one
  ! column each, and their weights
  !-------------------------------------------------------------------!

  type :: quadrature_rule

     real(dp), allocatable :: point(:,:)
     real(dp), allocatable :: weight(:)

   contains

     procedure :: num_points => rule_num_points

  end type quadrature_rule

  interface quadrature_rule
     module procedure create_rule
  end interface quadrature_rule

  !-------------------------------------------------------------------!
  ! Type that models an element on its reference cell: the cell's
  ! vertices, one column each; the functionals, coefficient c reading
  ! the derivative alpha(:, c) at the reference point node(:, c), the
  ! vertex at(c) for a vertex jet (zero for a lattice node off the
  ! vertices); its support, the weight support(v, c) of each vertex, and
  ! its place local(c) among the coefficients of one support; the space,
  ! the active members of a polynomial form about the point centre (the
  ! origin for the vertex jets, the centre of the reference cell for the
  ! lattice values, whose matrix of the functionals it conditions); and
  ! the basis dual to the functionals, the basis function of coefficient
  ! c the sum over the active members of dual(:, c) times the member
  !-------------------------------------------------------------------!

  type :: reference_element

     integer :: kind      = 0
     integer :: dimension = 0
     integer :: order     = 0
     integer :: degree    = 1

     real(dp), allocatable :: vertex(:,:)
     real(dp), allocatable :: centre(:)
     real(dp), allocatable :: node(:,:)
     integer , allocatable :: at(:)
     integer , allocatable :: alpha(:,:)
     integer , allocatable :: support(:,:)
     integer , allocatable :: local(:)
     type(polynomial_form) :: shape
     integer , allocatable :: active(:)
     real(dp), allocatable :: dual(:,:)

   contains

     procedure :: num_vertices
     procedure :: num_coefficients
     procedure :: simplex
     procedure :: box
     procedure :: degree_of_space
     procedure :: jet
     procedure :: tabulated
     procedure :: numbered
     procedure :: num_faces
     procedure :: face_vertices
     procedure :: face_rule
     procedure :: face_tangents

     procedure, private, non_overridable :: lattice_functionals
  end type reference_element

  interface reference_element
     module procedure create_element
  end interface reference_element

  !-------------------------------------------------------------------!
  ! Type that models an element tabulated at the points of a rule: the
  ! basis there, its slopes and its second derivatives along xi,
  ! second(k, c, q) of the pair k of axes a <= b in turn, and where the
  ! derivatives named are along the element's own axes, those
  ! derivatives along xi, derivative(b, c, q) the derivative beta(:, b)
  ! of the basis function c at the point q; and the geometry, the basis
  ! by which a cell is mapped, with the same three tables: the values
  ! at the vertices unless another is given
  !-------------------------------------------------------------------!

  type :: element_table

     type(reference_element) :: element
     type(reference_element) :: geometry
     type(quadrature_rule)   :: rule
     integer , allocatable   :: beta(:,:)
     real(dp), allocatable   :: value(:,:)
     real(dp), allocatable   :: slope(:,:,:)
     real(dp), allocatable   :: second(:,:,:)
     real(dp), allocatable   :: derivative(:,:,:)
     real(dp), allocatable   :: geometry_value(:,:)
     real(dp), allocatable   :: geometry_slope(:,:,:)
     real(dp), allocatable   :: geometry_second(:,:,:)
     ! whether a geometry was given, by which every cell is mapped
     logical                 :: given_geometry = .false.
     ! the multi-indices of the Taylor jets of the derivatives above the
     ! second, and the pairs whose products they sum (taylor_pairs)
     integer , allocatable   :: taylor_set(:,:)
     type(many_to_many)      :: taylor_pairs

   contains

     procedure :: mapped

  end type element_table

contains

  !===================================================================!
  ! Creates the rule of n points of a kind of cell: Gauss-Legendre on
  ! the segment, its product on a box, the box's collapsed on a simplex
  !===================================================================!

  function create_rule(kind, n) result(this)

    integer, intent(in)   :: kind, n
    type(quadrature_rule) :: this

    type(quadrature_rule) :: segment
    integer               :: l
    character(len=250)    :: message

    if (n < 1) then
       write(message,'(a,i0)') 'operation_reference_element: a rule has one point at least; n = ', n
       error stop trim(message)
    end if
    allocate(segment % point(1, n), segment % weight(n))
    do l = 1, n
       call gauss_node_weight(l, n, 1.0_dp, segment % point(1, l), segment % weight(l))
    end do
    select case (kind)
    case (CELL_SEGMENT)
       this = segment
    case (CELL_QUADRANGLE)
       this = product_rule(segment, segment)
    case (CELL_HEXAHEDRON)
       this = product_rule(product_rule(segment, segment), segment)
    case (CELL_TRIANGLE)
       this = collapsed_rule(product_rule(segment, segment))
    case (CELL_TETRAHEDRON)
       this = collapsed_rule(product_rule(product_rule(segment, segment), segment))
    case (CELL_PRISM)
       this = product_rule(collapsed_rule(product_rule(segment, segment)), segment)
    case (CELL_PYRAMID)
       this = pyramid_rule(product_rule(product_rule(segment, segment), segment))
    case default
       write(message,'(a,i0)') 'operation_reference_element: a cell is a segment, a triangle, a quadrangle, &
            &a tetrahedron, a hexahedron, a prism or a pyramid; kind = ', kind
       error stop trim(message)
    end select

  end function create_rule

  !===================================================================!
  ! Returns a rule of the unit cube collapsed onto the pyramid of the
  ! unit square and the apex (0, 0, 1): x = a (1 - c), y = b (1 - c),
  ! z = c, each weight by (1 - c)^2
  !===================================================================!

  pure function pyramid_rule(cube) result(this)

    type(quadrature_rule), intent(in) :: cube
    type(quadrature_rule)             :: this

    integer :: q

    this = cube
    do q = 1, cube % num_points()
       associate (x => cube % point(:, q))
         this % point(1, q) = x(1) * (1.0_dp - x(3))
         this % point(2, q) = x(2) * (1.0_dp - x(3))
         this % weight(q)   = cube % weight(q) * (1.0_dp - x(3))**2
       end associate
    end do

  end function pyramid_rule

  !===================================================================!
  ! Returns the product of two rules, the points of the first outer
  !===================================================================!

  pure function product_rule(a, b) result(this)

    type(quadrature_rule), intent(in) :: a, b
    type(quadrature_rule)             :: this

    integer :: i, j, q

    allocate(this % point(size(a % point, 1) + size(b % point, 1), a % num_points() * b % num_points()))
    allocate(this % weight(a % num_points() * b % num_points()))
    q = 0
    do i = 1, a % num_points()
       do j = 1, b % num_points()
          q = q + 1
          this % point(:, q) = [a % point(:, i), b % point(:, j)]
          this % weight(q)   = a % weight(i) * b % weight(j)
       end do
    end do

  end function product_rule

  !===================================================================!
  ! Returns a rule of the unit box collapsed onto the simplex: in two
  ! coordinates xi_2 scaled by 1 - xi_1, in three xi_3 by
  ! (1 - xi_1)(1 - xi_2) as well, each weight by the jacobian
  !===================================================================!

  pure function collapsed_rule(box) result(this)

    type(quadrature_rule), intent(in) :: box
    type(quadrature_rule)             :: this

    integer :: q

    this = box
    do q = 1, box % num_points()
       associate (x => box % point(:, q))
         if (size(x) == 2) then
            this % point(2, q) = x(2) * (1.0_dp - x(1))
            this % weight(q)   = box % weight(q) * (1.0_dp - x(1))
         else
            this % point(2, q) = x(2) * (1.0_dp - x(1))
            this % point(3, q) = x(3) * (1.0_dp - x(1)) * (1.0_dp - x(2))
            this % weight(q)   = box % weight(q) * (1.0_dp - x(1))**2 * (1.0_dp - x(2))
         end if
       end associate
    end do

  end function collapsed_rule

  !===================================================================!
  ! Returns the number of points of a rule
  !===================================================================!

  pure integer function rule_num_points(this)
    class(quadrature_rule), intent(in) :: this
    rule_num_points = size(this % weight)
  end function rule_num_points

  !===================================================================!
  ! Creates the element of the vertex jets of an order on a kind of
  ! cell, or with a degree above one, of the lattice values of that
  ! degree: the functionals, the space and the dual basis. Invalid
  ! input: a negative order, an order above zero on a simplex or with a
  ! degree above one, or functionals that do not determine the space.
  !
  !      reference cells, their vertices in the order stored
  !
  !      segment    triangle    quadrangle    tetrahedron   hexahedron
  !                 3           4 ----- 3     4             bottom 1 2 3 4
  !                 | \         |       |     | \           as the quadrangle
  !      1 --- 2    1 -- 2      1 ----- 2     1 -- 3        at z = 0, top
  !                                           (2 at x = 1)  5 6 7 8 at z = 1
  !===================================================================!

  function create_element(kind, order, degree) result(this)

    integer, intent(in)           :: kind, order
    integer, intent(in), optional :: degree
    type(reference_element)       :: this

    type(dense_factorisation) :: factors
    real(dp), allocatable     :: a(:,:), dphi(:), unit(:), coefficients(:)
    integer , allocatable     :: table(:,:)
    integer                   :: d, nv, nk, c, v, k, r, ax, j, np, top
    character(len=250)        :: message

    if (order < 0) then
       write(message,'(a,i0)') 'operation_reference_element: the order of the vertex jets is zero or above; &
            &order = ', order
       error stop trim(message)
    end if
    this % kind  = kind
    this % order = order
    if (present(degree)) this % degree = max(degree, 1)
    if (this % degree > 1 .and. order > 0) then
       error stop 'operation_reference_element: the lattice values are values, of order zero'
    end if
    select case (kind)
    case (CELL_SEGMENT)
       this % vertex = reshape([0, 1], [1, 2]) * 1.0_dp
    case (CELL_TRIANGLE)
       this % vertex = reshape([0, 0, 1, 0, 0, 1], [2, 3]) * 1.0_dp
    case (CELL_QUADRANGLE)
       this % vertex = reshape([0, 0, 1, 0, 1, 1, 0, 1], [2, 4]) * 1.0_dp
    case (CELL_TETRAHEDRON)
       this % vertex = reshape([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 4]) * 1.0_dp
    case (CELL_HEXAHEDRON)
       this % vertex = reshape([0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1], [3, 8]) * 1.0_dp
    case (CELL_PRISM)
       this % vertex = reshape([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 0, 1, 1], [3, 6]) * 1.0_dp
    case (CELL_PYRAMID)
       this % vertex = reshape([0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1], [3, 5]) * 1.0_dp
    case default
       write(message,'(a,i0)') 'operation_reference_element: a cell is a segment, a triangle, a quadrangle, &
            &a tetrahedron, a hexahedron, a prism or a pyramid; kind = ', kind
       error stop trim(message)
    end select
    if (.not. this % box() .and. order > 0) then
       write(message,'(a,i0)') 'operation_reference_element: the vertex jets of an order above zero, the tensor &
            &products of the segment''s, are of a segment or a box; order = ', order
       error stop trim(message)
    end if
    d  = size(this % vertex, 1)
    nv = size(this % vertex, 2)
    this % dimension = d
    allocate(this % centre(d), source=0.0_dp)
    if (this % degree > 1) this % centre = sum(this % vertex, dim=2) / real(nv, dp)

    if (this % degree > 1) then
       call this % lattice_functionals()
    else
       ! The functionals: the vertices times the multi-indices {0..r}^d,
       ! the vertex outer, the first axis outer within a vertex
       nk = (order + 1)**d
       allocate(this % at(nv * nk), this % alpha(d, nv * nk), this % node(d, nv * nk))
       allocate(this % support(nv, nv * nk), source=0)
       allocate(this % local(nv * nk))
       c = 0
       do v = 1, nv
          do k = 0, nk - 1
             c = c + 1
             this % at(c)         = v
             this % node(:, c)    = this % vertex(:, v)
             this % support(v, c) = 1
             this % local(c)      = k + 1
             r = k
             do ax = d, 1, -1
                this % alpha(ax, c) = mod(r, order + 1)
                r = r / (order + 1)
             end do
          end do
       end do
    end if

    ! The space: P_p on a simplex, Q_p on a segment and a box, the members
    ! of a polynomial form of every power at most p, the degree of the
    ! space along an axis
    top = this % degree_of_space()
    if (kind == CELL_PYRAMID .and. this % degree == 1) then
       ! the polynomials of the pyramid's space, P1; its basis is the
       ! rational one of pyramid_jet, beside them x y / (1 - z)
       this % shape  = polynomial_form(1, d)
       this % active = [(j, j = 1, d + 1)]
       return
    else if (kind == CELL_PYRAMID) then
       ! the polynomials of the pyramid's space, P_p; the space itself
       ! is rational (pyramid_members), its basis dual to the values at
       ! the lattice's nodes
       this % shape  = polynomial_form(top, d)
       this % active = [(j, j = 1, this % shape % num_members())]
       np = size(this % at)
       allocate(a(np, np), unit(np), this % dual(np, np))
       do c = 1, np
          a(c, :) = pyramid_members(this % node(:, c), [0, 0, 0], top)
       end do
       if (size(a, 2) /= np) then
          error stop 'operation_reference_element: the pyramid''s space has as many members as its lattice has nodes'
       end if
       call factors % factorise(a, 0.0_dp)
       if (factors % singular()) then
          error stop 'operation_reference_element: the values at the pyramid''s nodes do not determine its space'
       end if
       do c = 1, np
          unit    = 0.0_dp
          unit(c) = 1.0_dp
          call factors % substitute(unit, coefficients, transposed=.false.)
          this % dual(:, c) = coefficients
       end do
       return
    else if (this % simplex()) then
       this % shape  = polynomial_form(top, d)
       this % active = [(j, j = 1, this % shape % num_members())]
    else if (kind == CELL_PRISM) then
       ! P_p of the triangle times P_p of the segment
       this % shape = polynomial_form(2 * top, d)
       table = this % shape % powers()
       this % active = pack([(j, j = 1, size(table, 2))], table(1, :) + table(2, :) <= top .and. table(3, :) <= top)
    else
       this % shape = polynomial_form(d * top, d)
       table = this % shape % powers()
       this % active = pack([(j, j = 1, size(table, 2))], all(table <= top, dim=1))
    end if
    np = size(this % active)
    if (np /= size(this % at)) then
       error stop 'operation_reference_element: the space has as many members as the element has coefficients'
    end if

    ! The basis dual to the functionals: row c of a is the functional c
    ! applied to the members
    allocate(a(np, np), dphi(this % shape % num_members()), unit(np), this % dual(np, np))
    do c = 1, np
       call this % shape % derivatives(this % node(:, c), this % centre, this % alpha(:, c), dphi)
       a(c, :) = dphi(this % active)
    end do
    call factors % factorise(a, 0.0_dp)
    if (factors % singular()) then
       error stop 'operation_reference_element: the functionals do not determine the polynomials of the element'
    end if
    do c = 1, np
       unit    = 0.0_dp
       unit(c) = 1.0_dp
       call factors % substitute(unit, coefficients, transposed=.false.)
       this % dual(:, c) = coefficients
    end do

  end function create_element

  !===================================================================!
  ! Forms the functionals of the lattice values of the element's
  ! degree p. On a segment and a box the product of the Gauss-Lobatto
  ! points along the axes, the first axis outer, each node's weight at
  ! the vertex of corner e the product over the axes of k or p - k as e
  ! is one or zero along the axis. On a simplex the lattice of the
  ! barycentric indices summing to p, the weights those indices; on a
  ! prism the triangle's lattice times the segment's, the weights the
  ! products. A node's place on a simplex is a function of its support
  ! alone (simplex_node), so that cells of every kind sharing an edge or
  ! a face place its nodes alike.
  !===================================================================!

  subroutine lattice_functionals(this)

    class(reference_element), intent(inout) :: this

    real(dp), allocatable :: lobatto(:), place(:)
    integer , allocatable :: lambda(:), index(:), corner(:), triangle(:,:)
    integer               :: d, nv, p, nf, c, k, r, ax, v, a, b, z, t

    d  = this % dimension
    nv = this % num_vertices()
    p  = this % degree
    lobatto = lobatto_nodes(p)
    select case (this % kind)
    case (CELL_TRIANGLE, CELL_TETRAHEDRON)
       nf = merge((p + 1) * (p + 2) / 2, (p + 1) * (p + 2) * (p + 3) / 6, d == 2)
    case (CELL_PRISM)
       nf = (p + 1) * (p + 2) / 2 * (p + 1)
    case (CELL_PYRAMID)
       nf = (p + 1) * (p + 2) * (2 * p + 3) / 6
    case default
       nf = (p + 1)**d
    end select
    allocate(this % node(d, nf), this % alpha(d, nf), this % at(nf), this % local(nf))
    allocate(this % support(nv, nf), source=0)
    this % alpha = 0
    this % at    = 0
    this % local = 1
    select case (this % kind)
    case (CELL_TRIANGLE, CELL_TETRAHEDRON)
       c = 0
       do z = 0, merge(0, p, d == 2)
          do b = 0, p - z
             do a = 0, p - b - z
                c = c + 1
                if (d == 2) then
                   lambda = [p - a - b, a, b]
                else
                   lambda = [p - a - b - z, a, b, z]
                end if
                place = simplex_node(lambda, lobatto)
                this % node(:, c)    = place(2:)
                this % support(:, c) = lambda
             end do
          end do
       end do
    case (CELL_PRISM)
       ! the triangle's lattice outer, the segment's inner
       allocate(triangle(3, (p + 1) * (p + 2) / 2))
       t = 0
       do b = 0, p
          do a = 0, p - b
             t = t + 1
             triangle(:, t) = [p - a - b, a, b]
          end do
       end do
       c = 0
       do t = 1, size(triangle, 2)
          place = simplex_node(triangle(:, t), lobatto)
          do k = 0, p
             c = c + 1
             this % node(:, c) = [place(2:3), lobatto(k + 1)]
             do v = 1, 3
                this % support(v, c)     = triangle(v, t) * (p - k)
                this % support(v + 3, c) = triangle(v, t) * k
             end do
          end do
       end do
    case (CELL_PYRAMID)
       ! level k of p + 1 - k by p + 1 - k nodes (i, j): the base the
       ! square's Gauss-Lobatto product, the apex at the top; a node of
       ! the triangles or their edges placed by its support as the
       ! simplices place theirs, its support on (V1, ..., V5)
       ! ((p-k-i)(p-k-j), i(p-k-j), i j, (p-k-i) j, k(p-k)) over p - k;
       ! inside, at the Gauss-Lobatto point k along z, the level's own
       ! product of p + 1 - k points scaled by 1 - z
       c = 0
       do z = 0, p
          do b = 0, p - z
             do a = 0, p - z
                c = c + 1
                if (z == p) then
                   this % support(:, c) = [0, 0, 0, 0, 1]
                   this % node(:, c)    = this % vertex(:, 5)
                   cycle
                end if
                this % support(:, c) = [(p - z - a) * (p - z - b), a * (p - z - b), a * b, (p - z - a) * b, z * (p - z)]
                if (z == 0) then
                   this % node(:, c) = [lobatto(a + 1), lobatto(b + 1), 0.0_dp]
                else if (count(this % support(:, c) > 0) <= 3) then
                   lambda = this % support(:, c) / (p - z)
                   place  = simplex_node(pack(lambda, lambda > 0), lobatto)
                   this % node(:, c) = matmul(this % vertex(:, pack([(v, v = 1, 5)], lambda > 0)), place)
                else
                   place = lobatto_nodes(p - z)
                   this % node(:, c) = [(1.0_dp - lobatto(z + 1)) * place(a + 1), &
                        & (1.0_dp - lobatto(z + 1)) * place(b + 1), lobatto(z + 1)]
                end if
             end do
          end do
       end do
    case default
       allocate(index(d), corner(d))
       do k = 0, nf - 1
          c = k + 1
          r = k
          do ax = d, 1, -1
             index(ax) = mod(r, p + 1)
             r = r / (p + 1)
          end do
          this % node(:, c) = lobatto(index + 1)
          do v = 1, nv
             corner = nint(this % vertex(:, v))
             this % support(v, c) = product(merge(index, p - index, corner == 1))
          end do
       end do
    end select
    do c = 1, nf
       if (count(this % support(:, c) > 0) == 1) this % at(c) = maxloc(this % support(:, c), dim=1)
    end do

  end subroutine lattice_functionals

  !===================================================================!
  ! Returns the barycentric place of the lattice node of the indices
  ! lambda of a simplex, summing to p, from the Gauss-Lobatto points v
  ! of the segment and the node's support alone, the vertices of
  ! nonzero index: a vertex; on an edge v at the two indices, the
  ! segment's points; on a face of three vertices
  ! (1 + 2 v_i - v_j - v_k) / 3, and inside a tetrahedron
  ! (1 + 3 v_i - v_j - v_k - v_l) / 4, the places of Blyth and
  ! Pozrikidis, which are the segment's points along every edge
  !===================================================================!

  pure function simplex_node(lambda, v) result(place)

    integer , intent(in)  :: lambda(:)
    real(dp), intent(in)  :: v(:)
    real(dp), allocatable :: place(:)

    integer, allocatable :: on(:)
    integer              :: m, k

    allocate(place(size(lambda)), source=0.0_dp)
    on = pack([(k, k = 1, size(lambda))], lambda > 0)
    m  = size(on)
    select case (m)
    case (1)
       place(on(1)) = 1.0_dp
    case (2)
       place(on) = v(lambda(on) + 1)
    case default
       do k = 1, m
          place(on(k)) = (1.0_dp + real(m, dp) * v(lambda(on(k)) + 1) - sum(v(lambda(on) + 1))) / real(m, dp)
       end do
    end select

  end function simplex_node

  !===================================================================!
  ! Returns the p + 1 Gauss-Lobatto points of the unit segment, x(k + 1)
  ! the k-th, the ends and the roots of the slope of the Legendre
  ! polynomial P_p, ascending, each of the lower half by Newton's
  ! iteration on P_p' from
  ! the Chebyshev estimate and the upper half its mirror, so that the
  ! points of an edge are the same read from either end
  !===================================================================!

  function lobatto_nodes(p) result(x)

    integer, intent(in)   :: p
    real(dp), allocatable :: x(:)

    real(dp) :: t, legendre, below, above, slope, curvature, pi
    integer  :: k, j, iteration

    allocate(x(p + 1))
    pi       = acos(-1.0_dp)
    x(1)     = 0.0_dp
    x(p + 1) = 1.0_dp
    do k = 1, (p - 1) / 2
       t = -cos(pi * real(k, dp) / real(p, dp))
       do iteration = 1, 64
          below    = 1.0_dp
          legendre = t
          do j = 2, p
             above    = (real(2 * j - 1, dp) * t * legendre - real(j - 1, dp) * below) / real(j, dp)
             below    = legendre
             legendre = above
          end do
          slope     = real(p, dp) * (t * legendre - below) / (t * t - 1.0_dp)
          curvature = (2.0_dp * t * slope - real(p * (p + 1), dp) * legendre) / (1.0_dp - t * t)
          if (abs(slope / curvature) <= spacing(abs(t) + 1.0_dp)) exit
          t = t - slope / curvature
       end do
       x(k + 1)     = (t + 1.0_dp) / 2.0_dp
       x(p - k + 1) = 1.0_dp - x(k + 1)
    end do
    if (mod(p, 2) == 0) x(p / 2 + 1) = 0.5_dp

  end function lobatto_nodes

  !===================================================================!
  ! Returns the degree of the space along an axis: 2r + 1 for the vertex
  ! jets of order r on a segment and a box, the degree p of the lattice
  ! values, one for the values at the vertices of a simplex, a prism or
  ! a pyramid
  !===================================================================!

  pure integer function degree_of_space(this)
    class(reference_element), intent(in) :: this
    if (this % degree > 1) then
       degree_of_space = this % degree
    else if (.not. this % box()) then
       degree_of_space = 1
    else
       degree_of_space = 2 * this % order + 1
    end if
  end function degree_of_space

  !===================================================================!
  ! Returns the coefficients of a mesh numbered by their supports: the
  ! cells given by their vertices, one column each in the order of the
  ! reference vertices, global(c, e) the number of coefficient c of
  ! cell e, and count the coefficients of the mesh (numbered_cells, of
  ! this one element)
  !===================================================================!

  subroutine numbered(this, cell_vertices, global, count, support_size)

    class(reference_element)      , intent(in)            :: this
    integer                       , intent(in)            :: cell_vertices(:,:)
    integer , allocatable         , intent(out)           :: global(:,:)
    integer                       , intent(out)           :: count
    integer , allocatable         , intent(out), optional :: support_size(:)

    type(reference_element) :: elements(1)

    elements(1) = this
    call numbered_cells(elements, spread(1, 1, size(cell_vertices, 2)), cell_vertices, global, count, support_size)

  end subroutine numbered

  !===================================================================!
  ! Returns the coefficients of a mesh of cells of several kinds
  ! numbered by their supports: the element of cell e elements(of(e)),
  ! its vertices the first of the column e of cell_vertices in the order
  ! of its reference vertices, global(c, e) the number of its
  ! coefficient c (zero past its coefficients), and count the
  ! coefficients of the mesh. A coefficient's key is its support, the
  ! pairs of a vertex of the mesh and its weight, the weights divided by
  ! their greatest common divisor and the pairs ascending by vertex, and
  ! its place among the coefficients of that support; the keys are
  ! sorted, and each distinct key numbered in turn. Divided so, the
  ! weights of a node on an edge or a face are those of the entity's own
  ! lattice whatever the cell, a box's bearing a factor p for each axis
  ! fixed at its end. support_size, given, is the vertices of each
  ! coefficient's support, the dimension of its entity plus one.
  !===================================================================!

  subroutine numbered_cells(elements, of, cell_vertices, global, count, support_size)

    type(reference_element), intent(in)            :: elements(:)
    integer                , intent(in)            :: of(:), cell_vertices(:,:)
    integer , allocatable  , intent(out)           :: global(:,:)
    integer                , intent(out)           :: count
    integer , allocatable  , intent(out), optional :: support_size(:)

    type(many_to_one)    :: by_entry
    integer, allocatable :: key(:,:), order(:), sizes(:), cell_of(:), coefficient_of(:)
    integer              :: nv, nf, ne, n, e, c, v, m, w, i, r, divisor, low

    ne = size(cell_vertices, 2)
    nv = size(cell_vertices, 1)
    nf = maxval([(elements(i) % num_coefficients(), i = 1, size(elements))])
    if (size(of) /= ne) then
       error stop 'operation_reference_element: every cell of a mesh names its element'
    end if
    n = 0
    do e = 1, ne
       if (elements(of(e)) % num_vertices() > nv) then
          error stop 'operation_reference_element: a cell of the mesh names the vertices of its reference cell'
       end if
       n = n + elements(of(e)) % num_coefficients()
    end do
    allocate(key(2 * nv + 1, n), source=0)
    allocate(sizes(n), cell_of(n), coefficient_of(n))
    i = 0
    do e = 1, ne
       associate (el => elements(of(e)))
         do c = 1, el % num_coefficients()
            i = i + 1
            cell_of(i)        = e
            coefficient_of(i) = c
            m       = 0
            divisor = 0
            do v = 1, el % num_vertices()
               if (el % support(v, c) == 0) cycle
               m = m + 1
               key(2 * m - 1, i) = cell_vertices(v, e)
               key(2 * m, i)     = el % support(v, c)
               divisor = greatest_divisor(divisor, el % support(v, c))
            end do
            key(2:2 * m:2, i) = key(2:2 * m:2, i) / divisor
            sizes(i) = m
            ! the pairs ascending by the vertex of the mesh
            do v = 2, m
               do w = v, 2, -1
                  if (key(2 * w - 1, i) >= key(2 * w - 3, i)) exit
                  key(2 * w - 3:2 * w, i) = [key(2 * w - 1:2 * w, i), key(2 * w - 3:2 * w - 2, i)]
               end do
            end do
            key(2 * nv + 1, i) = el % local(c)
         end do
       end associate
    end do

    ! The keys sorted, an entry at a time from the last, by the fibres
    ! of each entry's values: a fibre's sources are in their own order,
    ! so keys equal in an entry stay in the order the later entries set
    order = [(i, i = 1, n)]
    if (n > 0) then
       do r = size(key, 1), 1, -1
          low      = minval(key(r, :))
          by_entry = many_to_one(of=key(r, order) - low + 1, from=n, to=maxval(key(r, :)) - low + 1)
          order    = order(by_entry % source_at([(i, i = 1, n)]))
       end do
    end if

    allocate(global(nf, ne), source=0)
    if (present(support_size)) allocate(support_size(n))
    count = 0
    do i = 1, n
       if (i == 1) then
          count = 1
       else if (any(key(:, order(i)) /= key(:, order(i - 1)))) then
          count = count + 1
       end if
       global(coefficient_of(order(i)), cell_of(order(i))) = count
       if (present(support_size)) support_size(count) = sizes(order(i))
    end do
    if (present(support_size)) support_size = support_size(1:count)

  end subroutine numbered_cells

  !===================================================================!
  ! Returns the greatest common divisor of two integers, zero dividing
  ! nothing
  !===================================================================!

  pure integer function greatest_divisor(a, b) result(g)
    integer, intent(in) :: a, b
    integer             :: x, y, r
    x = abs(a)
    y = abs(b)
    do while (y /= 0)
       r = mod(x, y)
       x = y
       y = r
    end do
    g = x
  end function greatest_divisor

  !===================================================================!
  ! Returns the number of vertices of the reference cell
  !===================================================================!

  pure integer function num_vertices(this)
    class(reference_element), intent(in) :: this
    num_vertices = size(this % vertex, 2)
  end function num_vertices

  !===================================================================!
  ! Returns the number of coefficients, the functionals of the element
  !===================================================================!

  pure integer function num_coefficients(this)
    class(reference_element), intent(in) :: this
    num_coefficients = size(this % at)
  end function num_coefficients

  !===================================================================!
  ! Returns whether the reference cell is a simplex
  !===================================================================!

  pure logical function simplex(this)
    class(reference_element), intent(in) :: this
    simplex = this % kind == CELL_TRIANGLE .or. this % kind == CELL_TETRAHEDRON
  end function simplex

  !===================================================================!
  ! Returns whether the reference cell is a segment or a box, the
  ! product of segments
  !===================================================================!

  pure logical function box(this)
    class(reference_element), intent(in) :: this
    box = this % kind == CELL_SEGMENT .or. this % kind == CELL_QUADRANGLE .or. this % kind == CELL_HEXAHEDRON
  end function box

  !===================================================================!
  ! Returns the derivative beta along xi of every basis function at the
  ! reference point xi, one entry per coefficient
  !===================================================================!

  function jet(this, xi, beta) result(values)

    class(reference_element), intent(in) :: this
    real(dp)                , intent(in) :: xi(:)
    integer                 , intent(in) :: beta(:)
    real(dp), allocatable                :: values(:)

    real(dp), allocatable :: dphi(:)
    integer               :: c

    if (this % kind == CELL_PYRAMID .and. this % degree == 1) then
       values = pyramid_jet(xi, beta)
       return
    end if
    if (this % kind == CELL_PYRAMID) then
       dphi = pyramid_members(xi, beta, this % degree)
       allocate(values(this % num_coefficients()))
       do c = 1, this % num_coefficients()
          values(c) = dot_product(this % dual(:, c), dphi)
       end do
       return
    end if
    allocate(dphi(this % shape % num_members()), values(this % num_coefficients()))
    call this % shape % derivatives(xi, this % centre, beta, dphi)
    do c = 1, this % num_coefficients()
       values(c) = dot_product(this % dual(:, c), dphi(this % active))
    end do

  end function jet

  !===================================================================!
  ! Returns the derivative beta at xi of every member of the pyramid's
  ! space of degree p, that of Bergot, Cohen and Durufle,
  !
  !      x^i y^j z^m / (1 - z)^min(i, j),   0 <= i, j <= p,  0 <= m <= p - max(i, j),
  !
  ! i outer, then j, then m: in the cube's coordinates a = x / (1 - z),
  ! b = y / (1 - z), c = z the products a^i b^j (1 - c)^max(i, j) c^m,
  ! of dimension (p + 1)(p + 2)(2p + 3) / 6, P_p within it, its traces
  ! Q_p on the square and P_p on each triangle, so that it meets the
  ! hexahedra and the tetrahedra beside it, rational and in H1, its
  ! gradients bounded and its second derivatives of the order
  ! 1 / (1 - z). At the apex a member's value is its limit, one for
  ! i = j = 0 and zero otherwise; a derivative there has none.
  ! Along z, d^n (1 - z)^-r = r (r + 1) ... (r + n - 1) (1 - z)^-(r + n).
  !===================================================================!

  pure function pyramid_members(xi, beta, p) result(values)

    real(dp), intent(in)  :: xi(:)
    integer , intent(in)  :: beta(:), p
    real(dp), allocatable :: values(:)

    real(dp) :: s, along_x, along_y, along_z, term, rising
    integer  :: i, j, m, r, l, k, c

    allocate(values((p + 1) * (p + 2) * (2 * p + 3) / 6))
    s = 1.0_dp - xi(3)
    c = 0
    do i = 0, p
       do j = 0, p
          do m = 0, p - max(i, j)
             c = c + 1
             if (s <= 0.0_dp) then
                if (any(beta /= 0)) error stop 'operation_reference_element: a derivative of the pyramid''s space &
                     &at its apex has no value'
                values(c) = merge(1.0_dp, 0.0_dp, i == 0 .and. j == 0)
                cycle
             end if
             r = min(i, j)
             along_x = monomial(xi(1), i, beta(1))
             along_y = monomial(xi(2), j, beta(2))
             ! d^beta3 (z^m s^-r), by Leibniz
             along_z = 0.0_dp
             do l = 0, min(beta(3), m)
                rising = 1.0_dp
                do k = 0, beta(3) - l - 1
                   rising = rising * real(r + k, dp)
                end do
                term = binomial(beta(3), l) * monomial(xi(3), m, l) * rising * s**(-r - (beta(3) - l))
                along_z = along_z + term
             end do
             values(c) = along_x * along_y * along_z
          end do
       end do
    end do

  contains

    ! the derivative of order n of t^e
    pure real(dp) function monomial(t, e, n)
      real(dp), intent(in) :: t
      integer , intent(in) :: e, n
      integer              :: q
      monomial = 0.0_dp
      if (n > e) return
      monomial = t**(e - n)
      do q = e - n + 1, e
         monomial = monomial * real(q, dp)
      end do
    end function monomial

  end function pyramid_members

  !===================================================================!
  ! Returns the derivative beta of the basis of the pyramid of the unit
  ! square and the apex (0, 0, 1) at xi, its values at the vertices: with
  ! s = 1 - z and q = x y / s,
  !
  !      psi_1 = s - x - y + q    psi_2 = x - q    psi_3 = q
  !      psi_4 = y - q            psi_5 = z
  !
  ! linear on each triangular face and bilinear on the square, so that it
  ! meets the tetrahedra and the hexahedra beside it, q zero at the apex,
  ! its limit there; the derivative of
  ! q of the orders (a, b, c) is that of x^a, of y^b and of s^-1, c! s^-(c+1)
  ! along z, times one another
  !===================================================================!

  pure function pyramid_jet(xi, beta) result(values)

    real(dp), intent(in) :: xi(:)
    integer , intent(in) :: beta(:)
    real(dp)             :: values(5)

    real(dp) :: s, q, linear(5)
    integer  :: k, order

    s     = 1.0_dp - xi(3)
    order = sum(beta)
    ! the derivative of q; at the apex q's value is its limit, zero,
    ! and a derivative there has none
    q = 0.0_dp
    if (s <= 0.0_dp .and. order > 0) then
       error stop 'operation_reference_element: a derivative of the pyramid''s basis at its apex has no value'
    end if
    if (s > 0.0_dp .and. beta(1) <= 1 .and. beta(2) <= 1) then
       q = merge(1.0_dp, xi(1), beta(1) == 1) * merge(1.0_dp, xi(2), beta(2) == 1)
       do k = 1, beta(3)
          q = q * real(k, dp)
       end do
       q = q / s**(beta(3) + 1)
    end if
    ! the derivatives of the linear parts s - x - y, x, y and z
    linear = 0.0_dp
    if (order == 0) then
       linear = [s - xi(1) - xi(2), xi(1), 0.0_dp, xi(2), xi(3)]
    else if (order == 1) then
       if (beta(1) == 1) linear = [-1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp]
       if (beta(2) == 1) linear = [-1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp]
       if (beta(3) == 1) linear = [-1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp]
    end if
    values = linear + [q, -q, q, -q, 0.0_dp]

  end function pyramid_jet

  !===================================================================!
  ! Returns the element tabulated at the points of a rule: the basis,
  ! its slopes and its second derivatives along xi, the derivatives
  ! beta(:, b) along xi where they are along the element's own axes,
  ! and the geometry's three tables. The derivatives named are along
  ! the coordinates of the space the cells lie in, of the element's
  ! dimension or more; the geometry is the values at the vertices
  ! unless given.
  !===================================================================!

  function tabulated(this, rule, beta, geometry) result(table)

    class(reference_element), intent(in)           :: this
    type(quadrature_rule)   , intent(in)           :: rule
    integer                 , intent(in)           :: beta(:,:)
    type(reference_element) , intent(in), optional :: geometry
    type(element_table)                            :: table

    integer :: d, nf, nq, q, b

    d  = this % dimension
    nf = this % num_coefficients()
    nq = rule % num_points()
    if (size(rule % point, 1) /= d .or. size(beta, 1) < d) then
       error stop 'operation_reference_element: a rule is of the element''s dimension, and the derivatives named &
            &are along a space of that dimension or more'
    end if
    table % element = this
    table % rule    = rule
    table % beta    = beta
    call jets_of(this, rule, table % value, table % slope, table % second)
    if (size(beta, 1) == d) then
       allocate(table % derivative(size(beta, 2), nf, nq))
       do q = 1, nq
          do b = 1, size(beta, 2)
             table % derivative(b, :, q) = this % jet(rule % point(:, q), beta(:, b))
          end do
       end do
    end if

    ! the geometry: the one given, or the values at the vertices, the
    ! element's own tables where it is that element
    if (present(geometry)) then
       if (geometry % kind /= this % kind .or. geometry % order /= 0) then
          error stop 'operation_reference_element: a geometry is a basis of values on the element''s cell'
       end if
       table % geometry       = geometry
       table % given_geometry = .true.
       call jets_of(geometry, rule, table % geometry_value, table % geometry_slope, table % geometry_second)
    else if (this % degree == 1 .and. this % order == 0) then
       table % geometry        = this
       table % geometry_value  = table % value
       table % geometry_slope  = table % slope
       table % geometry_second = table % second
    else
       table % geometry = reference_element(this % kind, 0)
       call jets_of(table % geometry, rule, table % geometry_value, table % geometry_slope, table % geometry_second)
    end if

    ! the Taylor jets of the derivatives above the second, once a table
    if (size(beta, 1) == d .and. size(beta, 2) > 0) then
       if (maxval(sum(beta, dim=1)) > 2) then
          table % taylor_set   = taylor_indices(d, maxval(sum(beta, dim=1)))
          table % taylor_pairs = taylor_pairs(table % taylor_set)
       end if
    end if

  end function tabulated

  !===================================================================!
  ! Returns the jets of an element's basis at the points of a rule: the
  ! values, the slopes along each axis, and the second derivatives of
  ! each pair of axes a <= b in turn
  !===================================================================!

  subroutine jets_of(el, rule, value, slope, second)

    type(reference_element), intent(in)  :: el
    type(quadrature_rule)  , intent(in)  :: rule
    real(dp), allocatable  , intent(out) :: value(:,:), slope(:,:,:), second(:,:,:)

    integer :: d, nf, nq, q, r, a, b, k

    d  = el % dimension
    nf = el % num_coefficients()
    nq = rule % num_points()
    allocate(value(nf, nq), slope(d, nf, nq), second(d * (d + 1) / 2, nf, nq))
    do q = 1, nq
       value(:, q) = el % jet(rule % point(:, q), spread(0, 1, d))
       do r = 1, d
          slope(r, :, q) = el % jet(rule % point(:, q), unit_vector(r, d))
       end do
       k = 0
       do a = 1, d
          do b = a, d
             k = k + 1
             second(k, :, q) = el % jet(rule % point(:, q), unit_vector(a, d) + unit_vector(b, d))
          end do
       end do
    end do

  end subroutine jets_of

  !===================================================================!
  ! Returns an element tabulated, mapped onto a cell of the coordinates
  ! given, one column per coefficient of the geometry (the corners of
  ! the cell for the values at the vertices), in a space of dimension n
  ! of the element's or more: at each point of the rule its weight, its
  ! position, and the derivatives along x of every basis function,
  ! jet(b, c, q) the derivative beta(:, b) of the basis function of
  ! coefficient c; tangent(:, a, q), given, the tangent of the cell
  ! along xi_a, and curvature(:, k, q) its second derivative along the
  ! pair k of axes.
  !
  ! By the geometry, x = sum over its coefficients of g_i(xi) x_i,
  ! J = dx / dxi of n rows and d columns and H_ab = d2x / dxi_a dxi_b,
  ! the metric G = J^T J, the measure sqrt(det G) (|det J| when n = d),
  ! P = J G^-1 (the inverse transpose of J when n = d) and the
  ! connection Gamma^k_ab = (P^T H_ab)_k:
  !
  !      grad phi      =  P dphi/dxi
  !      hess phi      =  P (d2phi/dxi2 - Gamma^k dphi/dxi_k) P^T
  !
  ! the gradient and the Hessian along the cell, the tangential ones on
  ! a cell of a lower dimension than its space. An element whose
  ! coefficients read derivatives keeps their family only under a
  ! scaling along the axes, x = x_1 + h xi componentwise, its cell the
  ! reference cell scaled, its derivatives of any order; it is mapped
  ! so, as is a segment in its own line without a geometry given.
  ! Invalid input: a degenerate cell, a derivative above the second by
  ! the geometry, or a cell that is not the reference cell scaled under
  ! a scaling.
  !===================================================================!

  subroutine mapped(this, coordinates, weight, position, jet, tangent, curvature)

    class(element_table) , intent(in)            :: this
    real(dp)             , intent(in)            :: coordinates(:,:)
    real(dp), allocatable, intent(out)           :: weight(:), position(:,:), jet(:,:,:)
    real(dp), allocatable, intent(out), optional :: tangent(:,:,:), curvature(:,:,:)

    real(dp), allocatable :: h(:), tangent_at(:,:), curvature_at(:,:), low_jet(:,:), high_jet(:,:)
    real(dp), allocatable :: basis_taylor(:,:), geometry_taylor(:,:)
    integer , allocatable :: low(:), high(:), set(:,:)
    real(dp)              :: scale, size_of
    integer               :: d, n, nv, ng, nf, nq, nb, nh, q, b, c, ax, v, k
    logical               :: scaling

    associate (el => this % element, rule => this % rule)
      d  = el % dimension
      n  = size(coordinates, 1)
      nv = el % num_vertices()
      ng = this % geometry % num_coefficients()
      nf = el % num_coefficients()
      nq = rule % num_points()
      nb = size(this % beta, 2)
      nh = d * (d + 1) / 2
      if (n /= size(this % beta, 1) .or. size(coordinates, 2) /= ng) then
         error stop 'operation_reference_element: a cell has a column of coordinates per coefficient of its &
              &geometry, in the space its derivatives are named along'
      end if
      scaling = n == d .and. .not. this % given_geometry .and. (el % order > 0 .or. d == 1)
      if (el % order > 0 .and. .not. scaling) then
         error stop 'operation_reference_element: an element whose coefficients read derivatives is mapped by the &
              &scaling of its cell along the axes, in its own space'
      end if
      allocate(weight(nq), position(n, nq), jet(nb, nf, nq))
      if (present(tangent)) allocate(tangent(n, d, nq))
      if (present(curvature)) allocate(curvature(n, nh, nq), source=0.0_dp)

      if (.not. scaling) then

         ! By the geometry: the derivatives to the second by the chain
         ! rule, those above by the Taylor jets (composed_jets)
         low  = pack([(b, b = 1, nb)], sum(this % beta, dim=1) <= 2)
         high = pack([(b, b = 1, nb)], sum(this % beta, dim=1) > 2)
         if (size(high) > 0 .and. n /= d) then
            error stop 'operation_reference_element: a cell in a space of a higher dimension than its own has the &
                 &derivatives of its basis along it to the second; above, they are covariant derivatives, which the &
                 &map does not form'
         end if
         if (size(high) > 0) then
            set = this % taylor_set
            allocate(basis_taylor(size(set, 2), nf), geometry_taylor(size(set, 2), ng), high_jet(size(high), nf))
         end if
         allocate(tangent_at(n, d), curvature_at(n, nh), low_jet(size(low), nf))
         do q = 1, nq
            call mapped_point(coordinates, rule % weight(q), this % value(:, q), this % slope(:, :, q), &
                 & this % second(:, :, q), this % geometry_value(:, q), this % geometry_slope(:, :, q), &
                 & this % geometry_second(:, :, q), this % beta(:, low), weight(q), position(:, q), low_jet, &
                 & tangent_at, curvature_at)
            jet(low, :, q) = low_jet
            if (size(high) > 0) then
               do k = 1, size(set, 2)
                  basis_taylor(k, :)    = el % jet(rule % point(:, q), set(:, k)) / factorial_of(set(:, k))
                  geometry_taylor(k, :) = this % geometry % jet(rule % point(:, q), set(:, k)) / factorial_of(set(:, k))
               end do
               call composed_jets(coordinates, basis_taylor, geometry_taylor, set, this % beta(:, high), high_jet, &
                    & pairs=this % taylor_pairs)
               jet(high, :, q) = high_jet
            end if
            if (present(tangent)) tangent(:, :, q) = tangent_at
            if (present(curvature)) curvature(:, :, q) = curvature_at
         end do

      else

         ! By the scaling along the axes: h(ax) the extent of the cell
         ! along ax, from the vertex 1 to the vertex at xi = e_ax
         allocate(h(d))
         do ax = 1, d
            do v = 1, nv
               if (all(nint(el % vertex(:, v)) == unit_vector(ax, d))) h(ax) = coordinates(ax, v) - coordinates(ax, 1)
            end do
         end do
         size_of = maxval(abs(h))
         if (any(abs(h) <= epsilon(1.0_dp) * size_of)) then
            error stop 'operation_reference_element: a cell is degenerate'
         end if
         do v = 1, nv
            if (any(abs(coordinates(:, v) - coordinates(:, 1) - h * el % vertex(:, v)) > 1.0e-9_dp * size_of)) then
               error stop 'operation_reference_element: a cell of an element whose coefficients read derivatives &
                    &is its reference cell scaled along the axes'
            end if
         end do
         do q = 1, nq
            weight(q)      = rule % weight(q) * product(h)
            position(:, q) = coordinates(:, 1) + h * rule % point(:, q)
            if (present(tangent)) then
               tangent(:, :, q) = 0.0_dp
               do ax = 1, d
                  tangent(ax, ax, q) = h(ax)
               end do
            end if
            do c = 1, nf
               do b = 1, nb
                  scale = 1.0_dp
                  do ax = 1, d
                     scale = scale * h(ax)**(el % alpha(ax, c) - this % beta(ax, b))
                  end do
                  jet(b, c, q) = this % derivative(b, c, q) * scale
               end do
            end do
         end do

      end if
    end associate

  end subroutine mapped

  !===================================================================!
  ! Returns the number of faces of the reference cell, the cells of one
  ! dimension lower on its boundary: two points of a segment, three
  ! edges of a triangle, four of a quadrangle, four triangles of a
  ! tetrahedron, six quadrangles of a hexahedron, two triangles and
  ! three quadrangles of a prism, one quadrangle and four triangles of a
  ! pyramid
  !===================================================================!

  pure integer function num_faces(this)
    class(reference_element), intent(in) :: this
    integer, parameter :: count(7) = [2, 3, 4, 4, 6, 5, 5]
    num_faces = count(this % kind)
  end function num_faces

  !===================================================================!
  ! Returns the reference vertices of the face f, in an order that
  ! parametrizes it, v_1 + eta_1 (v_2 - v_1) + eta_2 (v_last - v_1),
  ! eta on the reference segment, triangle or quadrangle:
  !
  !      hexahedron   z = 0  1 2 3 4    z = 1  5 6 7 8    y = 0  1 2 6 5
  !                   x = 1  2 3 7 6    y = 1  3 4 8 7    x = 0  4 1 5 8
  !===================================================================!

  pure function face_vertices(this, f) result(v)
    class(reference_element), intent(in) :: this
    integer                 , intent(in) :: f
    integer, allocatable                 :: v(:)
    select case (this % kind)
    case (CELL_SEGMENT)
       v = [f]
    case (CELL_TRIANGLE)
       v = [f, mod(f, 3) + 1]
    case (CELL_QUADRANGLE)
       v = [f, mod(f, 4) + 1]
    case (CELL_TETRAHEDRON)
       select case (f)
       case (1); v = [1, 2, 3]
       case (2); v = [1, 2, 4]
       case (3); v = [2, 3, 4]
       case default; v = [1, 3, 4]
       end select
    case (CELL_HEXAHEDRON)
       select case (f)
       case (1); v = [1, 2, 3, 4]
       case (2); v = [5, 6, 7, 8]
       case (3); v = [1, 2, 6, 5]
       case (4); v = [2, 3, 7, 6]
       case (5); v = [3, 4, 8, 7]
       case default; v = [4, 1, 5, 8]
       end select
    case (CELL_PRISM)
       select case (f)
       case (1); v = [1, 2, 3]
       case (2); v = [4, 5, 6]
       case (3); v = [1, 2, 5, 4]
       case (4); v = [2, 3, 6, 5]
       case default; v = [3, 1, 4, 6]
       end select
    case default
       select case (f)
       case (1); v = [1, 2, 3, 4]
       case (2); v = [1, 2, 5]
       case (3); v = [2, 3, 5]
       case (4); v = [3, 4, 5]
       case default; v = [4, 1, 5]
       end select
    end select
  end function face_vertices

  !===================================================================!
  ! Returns the tangents of the face f of the reference cell, the
  ! derivatives of its parametrization along eta, one column each: none
  ! on a point of a segment
  !===================================================================!

  pure function face_tangents(this, f) result(e)
    class(reference_element), intent(in) :: this
    integer                 , intent(in) :: f
    real(dp), allocatable                :: e(:,:)
    integer , allocatable                :: v(:)
    v = this % face_vertices(f)
    allocate(e(this % dimension, this % dimension - 1))
    if (this % dimension > 1) e(:, 1) = this % vertex(:, v(2)) - this % vertex(:, v(1))
    if (this % dimension > 2) e(:, 2) = this % vertex(:, v(size(v))) - this % vertex(:, v(1))
  end function face_tangents

  !===================================================================!
  ! Returns a rule on the face f of the reference cell: Gauss-Legendre
  ! of n points on an edge, the collapsed rule on a triangle, the
  ! product on a quadrangle, its points placed on the face by its
  ! parametrization and its weights in eta; the one vertex, of weight
  ! one, on a point. The measure of the face at a point of a mapped
  ! cell is sqrt(det((J E)^T J E)), J the cell's tangent and E the
  ! face's (face_tangents).
  !===================================================================!

  function face_rule(this, f, n) result(rule)
    class(reference_element), intent(in) :: this
    integer                 , intent(in) :: f, n
    type(quadrature_rule)                :: rule
    type(quadrature_rule)                :: on_face
    real(dp), allocatable                :: e(:,:)
    integer , allocatable                :: v(:)
    integer                              :: q
    v = this % face_vertices(f)
    e = this % face_tangents(f)
    select case (this % dimension)
    case (1)
       allocate(rule % point(1, 1), rule % weight(1))
       rule % point(:, 1) = this % vertex(:, v(1))
       rule % weight      = 1.0_dp
       return
    case (2)
       on_face = quadrature_rule(CELL_SEGMENT, n)
    case default
       on_face = quadrature_rule(merge(CELL_TRIANGLE, CELL_QUADRANGLE, size(v) == 3), n)
    end select
    allocate(rule % point(this % dimension, on_face % num_points()))
    rule % weight = on_face % weight
    do q = 1, on_face % num_points()
       rule % point(:, q) = this % vertex(:, v(1)) + matmul(e, on_face % point(:, q))
    end do
  end function face_rule

  !===================================================================!
  ! Returns the measure of a face at a point of a mapped cell and its
  ! outward conormal: the cell's tangent jacobian (n rows, d columns),
  ! the face's tangents e (d rows, d - 1 columns) and outward a vector
  ! from the cell's inside toward the face. The conormal is the unit
  ! vector in the cell's tangent space normal to the face, the outward
  ! normal of a cell of the space's own dimension:
  !
  !      F = J e,   measure = sqrt(det(F^T F)),   normal _|_ F in span(J)
  !===================================================================!

  pure subroutine conormal(jacobian, e, outward, measure, normal)
    real(dp), intent(in)  :: jacobian(:,:), e(:,:), outward(:)
    real(dp), intent(out) :: measure, normal(:)
    real(dp), allocatable :: f(:,:), basis(:,:), w(:)
    real(dp)              :: metric(3, 3), inverse(3, 3), largest
    integer               :: k, a, m, n, d
    n = size(jacobian, 1)
    d = size(jacobian, 2)
    m = size(e, 2)
    f = matmul(jacobian, e)
    measure = 1.0_dp
    if (m > 0) then
       metric = 0.0_dp
       metric(1:m, 1:m) = matmul(transpose(f), f)
       call inverted(metric, m, inverse, measure)
       measure = sqrt(measure)
    end if
    ! the face's tangents made orthonormal, then the cell's tangent
    ! farthest from them, its part normal to the face
    allocate(basis(n, m), w(n))
    do k = 1, m
       w = f(:, k)
       do a = 1, k - 1
          w = w - dot_product(basis(:, a), w) * basis(:, a)
       end do
       basis(:, k) = w / norm2(w)
    end do
    largest = -1.0_dp
    do a = 1, d
       w = jacobian(:, a)
       do k = 1, m
          w = w - dot_product(basis(:, k), w) * basis(:, k)
       end do
       if (norm2(w) > largest) then
          largest = norm2(w)
          normal  = w / norm2(w)
       end if
    end do
    if (dot_product(normal, outward) < 0.0_dp) normal = -normal
  end subroutine conormal

  !===================================================================!
  ! Returns the multi-indices of d axes of a total order to top, one
  ! column each, by total order and within one the first axis's order
  ! the highest: the places of a Taylor jet's coefficients
  !
  !      d 2, top 2     (0,0) (1,0) (0,1) (2,0) (1,1) (0,2)
  !===================================================================!

  pure function taylor_indices(d, top) result(set)

    integer, intent(in)  :: d, top
    integer, allocatable :: set(:,:)

    integer, allocatable :: gamma(:)
    integer              :: s, k

    allocate(set(d, 0))
    do s = 0, top
       allocate(gamma(d), source=0)
       gamma(1) = s
       do
          set = reshape([set, gamma], [d, size(set, 2) + 1])
          ! the next of total order s: move one order from the last
          ! axis that has one, after the first, to its right
          k = d - 1
          do while (k >= 1)
             if (gamma(k) > 0) exit
             k = k - 1
          end do
          if (k < 1) exit
          gamma(k)     = gamma(k) - 1
          gamma(k + 1) = sum(gamma(k + 1:)) + 1
          gamma(k + 2:) = 0
       end do
       deallocate(gamma)
    end do

  end function taylor_indices

  !===================================================================!
  ! Returns the pairs of a set of multi-indices whose sum is in the set:
  ! the pair (i, j) at the source (i - 1) nk + j, i outer, to the place
  ! of set(:, i) + set(:, j); built once a set, so that a product of
  ! two Taylor jets truncated past the highest total order is an
  ! assembly along it: d 1, top 1, (0)(0) -> (0), (0)(1), (1)(0) -> (1)
  !===================================================================!

  pure function taylor_pairs(set) result(pairs)

    integer, intent(in) :: set(:,:)
    type(many_to_many)  :: pairs

    integer, allocatable :: of(:,:)
    integer              :: i, j, k, nk, n

    nk = size(set, 2)
    allocate(of(2, nk * nk))
    n = 0
    do i = 1, nk
       do j = 1, nk
          k = place_of(set(:, i) + set(:, j), set)
          if (k == 0) cycle
          n = n + 1
          of(:, n) = [(i - 1) * nk + j, k]
       end do
    end do
    pairs = many_to_many(of(:, 1:n), from=nk * nk, to=nk)

  end function taylor_pairs

  !===================================================================!
  ! Returns the place of a multi-index among a set's, zero for none
  !===================================================================!

  pure integer function place_of(gamma, set) result(place)

    integer, intent(in) :: gamma(:), set(:,:)

    integer :: j

    place = 0
    do j = 1, size(set, 2)
       if (all(set(:, j) == gamma)) then
          place = j
          return
       end if
    end do

  end function place_of

  !===================================================================!
  ! Returns the product of two Taylor jets, truncated past the highest
  ! total order: the products of their coefficients summed along the
  ! pairs of the set (taylor_pairs), read from its index in place, so
  ! that nothing is allocated; each sum in the order i, then j
  !===================================================================!

  pure function taylor_product(a, b, pairs) result(c)

    real(dp)             , intent(in) :: a(:), b(:)
    class(correspondence), intent(in) :: pairs
    real(dp)                          :: c(size(a))

    integer :: k, p, s

    do k = 1, size(c)
       c(k) = 0.0_dp
       do p = pairs % preimage_first(k), pairs % preimage_first(k + 1) - 1
          s    = pairs % source_at(p) - 1
          c(k) = c(k) + a(s / size(b) + 1) * b(mod(s, size(b)) + 1)
       end do
    end do

  end function taylor_product

  !===================================================================!
  ! Maps the derivatives of any order of a basis at one point by a
  ! geometry in a space of the cell's own dimension, through Taylor
  ! jets: basis(k, c) and geometry(k, i) the coefficients
  ! d^gamma f / gamma! about the point of the basis function c and of
  ! the geometry's coefficient i, gamma = set(:, k) (taylor_indices);
  ! the geometry's jet x(xi) inverted to xi(x) by the reversion of its
  ! series, and each basis function's jet composed with it. Returns
  ! jet(b, c), the derivative beta(:, b) along x of the function c.
  !
  !      x - x0  = J dxi + sum over |gamma| >= 2 of X_gamma dxi^gamma
  !      dxi     = J^-1 (dx - sum over |gamma| >= 2 of X_gamma dxi^gamma),  top - 1 times
  !      phi     = sum over gamma of Phi_gamma dxi^gamma,   d^beta phi = beta! [dx^beta] phi
  !
  ! Invalid input: a degenerate map.
  !===================================================================!

  subroutine composed_jets(coordinates, basis, geometry, set, beta, jet, pairs)

    real(dp)             , intent(in)  :: coordinates(:,:), basis(:,:), geometry(:,:)
    integer              , intent(in)  :: set(:,:), beta(:,:)
    real(dp)             , intent(out) :: jet(:,:)
    class(correspondence), intent(in), optional :: pairs

    real(dp), allocatable :: x(:,:), dxi(:,:), power(:,:), image(:,:), composed(:)
    real(dp)              :: jacobian(3, 3), inverse(3, 3), determinant
    integer               :: d, nk, top, k, a, r, i, c, b, m, from, kb
    type(many_to_many)    :: own_pairs

    ! the Taylor pairs of the set, built here when the caller has none
    if (.not. present(pairs)) own_pairs = taylor_pairs(set)
    d   = size(set, 1)
    nk  = size(set, 2)
    top = maxval(sum(set, dim=1))
    ! the geometry's jet, and its jacobian
    x = matmul(coordinates(1:d, :), transpose(geometry))
    jacobian = 0.0_dp
    do r = 1, d
       jacobian(1:d, r) = x(:, place_of(unit_vector(r, d), set))
    end do
    call inverted(jacobian, d, inverse, determinant)
    if (abs(determinant) <= epsilon(1.0_dp) * maxval(abs(jacobian(1:d, 1:d)))**d) then
       error stop 'operation_reference_element: a cell is degenerate'
    end if
    ! the reversion: dxi(:, k) the jet of the k-th parameter in dx
    allocate(dxi(nk, d), image(nk, d), power(nk, nk))
    dxi = 0.0_dp
    do k = 1, d
       do a = 1, d
          dxi(place_of(unit_vector(a, d), set), k) = inverse(k, a)
       end do
    end do
    do m = 2, top
       call powers()
       ! dx less the geometry's terms of the second order and above
       image = 0.0_dp
       do a = 1, d
          image(place_of(unit_vector(a, d), set), a) = 1.0_dp
       end do
       do i = 1, nk
          if (sum(set(:, i)) < 2) cycle
          do a = 1, d
             image(:, a) = image(:, a) - x(a, i) * power(:, i)
          end do
       end do
       dxi = matmul(image, transpose(inverse(1:d, 1:d)))
    end do
    call powers()
    ! each basis function's jet composed with the parameters' jets
    allocate(composed(nk))
    do c = 1, size(basis, 2)
       composed = matmul(power, basis(:, c))
       do b = 1, size(beta, 2)
          kb = place_of(beta(1:d, b), set)
          jet(b, c) = 0.0_dp
          if (kb > 0) jet(b, c) = factorial_of(beta(1:d, b)) * composed(kb)
       end do
    end do

  contains

    ! power(:, k) the jet of dxi^set(:, k), from the powers of lower
    ! total order times one parameter's jet
    subroutine powers()
      integer :: j, q
      power = 0.0_dp
      power(1, 1) = 1.0_dp
      do j = 2, nk
         q    = findloc(set(:, j) > 0, .true., dim=1)
         from = place_of(set(:, j) - unit_vector(q, d), set)
         if (present(pairs)) then
            power(:, j) = taylor_product(power(:, from), dxi(:, q), pairs)
         else
            power(:, j) = taylor_product(power(:, from), dxi(:, q), own_pairs)
         end if
      end do
    end subroutine powers

  end subroutine composed_jets

  !===================================================================!
  ! Returns the factorial of a multi-index, the product of its orders'
  !===================================================================!

  pure real(dp) function factorial_of(gamma) result(f)
    integer, intent(in) :: gamma(:)
    integer             :: a, i
    f = 1.0_dp
    do a = 1, size(gamma)
       do i = 2, gamma(a)
          f = f * real(i, dp)
       end do
    end do
  end function factorial_of

  !===================================================================!
  ! Returns the binomial coefficient of n over q, by its product
  !===================================================================!

  pure real(dp) function binomial(n, q)
    integer, intent(in) :: n, q
    integer             :: t
    binomial = 1.0_dp
    do t = 1, q
       binomial = binomial * real(n - q + t, dp) / real(t, dp)
    end do
  end function binomial

  !===================================================================!
  ! Maps the jets of a basis at one point by a geometry, the chain rule
  ! of mapped: the coordinates of the geometry's coefficients, one
  ! column each in a space of dimension n; the rule's weight there; the
  ! basis's value, slopes and second derivatives along the parameters
  ! xi, second(k, c) of the pair k of axes a <= b in turn, and the
  ! geometry's alike. Returns the weight, the position, jet(b, c) the
  ! derivative beta(:, b) along x of the basis function c, the tangent
  ! J and the curvature H. Any basis and any geometry tabulated so are
  ! mapped by it, a reference cell's and a span of a spline patch alike.
  !===================================================================!

  subroutine mapped_point(coordinates, rule_weight, value, slope, second, geometry_value, geometry_slope, &
       & geometry_second, beta, weight, position, jet, tangent, curvature)

    real(dp), intent(in)  :: coordinates(:,:), rule_weight, value(:), slope(:,:), second(:,:)
    real(dp), intent(in)  :: geometry_value(:), geometry_slope(:,:), geometry_second(:,:)
    integer , intent(in)  :: beta(:,:)
    real(dp), intent(out) :: weight, position(:), jet(:,:), tangent(:,:), curvature(:,:)

    real(dp), allocatable :: hessian(:,:), p(:,:), connection(:,:), d2(:,:)
    real(dp)              :: jacobian(3, 3), inverse(3, 3), determinant, x(3)
    real(dp)              :: metric(3, 3), metric_inverse(3, 3)
    integer               :: d, n, ng, nf, nh, i, j, r, b, c, a, v, k, order

    n  = size(coordinates, 1)
    ng = size(coordinates, 2)
    d  = size(slope, 1)
    nf = size(value)
    nh = d * (d + 1) / 2
    if (any(sum(beta, dim=1) > 2)) then
       error stop 'operation_reference_element: a cell mapped by its geometry has the derivatives of the &
            &basis to the second'
    end if
    allocate(hessian(n, nh), p(n, d), connection(d, nh), d2(d, d))
    jacobian = 0.0_dp
    x        = 0.0_dp
    do i = 1, ng
       do r = 1, d
          jacobian(1:n, r) = jacobian(1:n, r) + coordinates(1:n, i) * geometry_slope(r, i)
       end do
       x(1:n) = x(1:n) + coordinates(1:n, i) * geometry_value(i)
    end do
    hessian = 0.0_dp
    do i = 1, ng
       do k = 1, nh
          hessian(:, k) = hessian(:, k) + coordinates(1:n, i) * geometry_second(k, i)
       end do
    end do
    if (n == d) then
       call inverted(jacobian, d, inverse, determinant)
       if (abs(determinant) <= epsilon(1.0_dp) * maxval(abs(jacobian(1:d, 1:d)))**d) then
          error stop 'operation_reference_element: a cell is degenerate'
       end if
       weight = rule_weight * abs(determinant)
       do i = 1, n
          p(i, :) = inverse(1:d, i)
       end do
    else
       metric = 0.0_dp
       metric(1:d, 1:d) = matmul(transpose(jacobian(1:n, 1:d)), jacobian(1:n, 1:d))
       call inverted(metric, d, metric_inverse, determinant)
       if (determinant <= epsilon(1.0_dp) * maxval(abs(metric(1:d, 1:d)))**d) then
          error stop 'operation_reference_element: a cell is degenerate'
       end if
       weight = rule_weight * sqrt(determinant)
       p = matmul(jacobian(1:n, 1:d), metric_inverse(1:d, 1:d))
    end if
    position  = x(1:n)
    tangent   = jacobian(1:n, 1:d)
    curvature = hessian
    connection = matmul(transpose(p), hessian)
    do b = 1, size(beta, 2)
       order = sum(beta(:, b))
       if (order == 0) then
          jet(b, :) = value
       else if (order == 1) then
          r = findloc(beta(:, b), 1, dim=1)
          do c = 1, nf
             jet(b, c) = dot_product(p(r, 1:d), slope(1:d, c))
          end do
       else
          i = findloc(beta(:, b) > 0, .true., dim=1)
          j = findloc(beta(:, b) > 0, .true., dim=1, back=.true.)
          do c = 1, nf
             k = 0
             do a = 1, d
                do v = a, d
                   k = k + 1
                   d2(a, v) = second(k, c) - dot_product(connection(:, k), slope(1:d, c))
                   d2(v, a) = d2(a, v)
                end do
             end do
             jet(b, c) = dot_product(p(i, 1:d), matmul(d2, p(j, 1:d)))
          end do
       end if
    end do

  end subroutine mapped_point

  !===================================================================!
  ! Returns the unit vector of the axis r among d
  !===================================================================!

  pure function unit_vector(r, d) result(e)
    integer, intent(in) :: r, d
    integer             :: e(d)
    e    = 0
    e(r) = 1
  end function unit_vector

  !===================================================================!
  ! Returns the inverse of a jacobian of one, two or three coordinates,
  ! inverse(r, i) the derivative of xi_r along x_i, and its
  ! determinant, by the adjugate
  !===================================================================!

  pure subroutine inverted(jacobian, d, inverse, determinant)
    real(dp), intent(in)  :: jacobian(3, 3)
    integer , intent(in)  :: d
    real(dp), intent(out) :: inverse(3, 3), determinant
    real(dp)              :: j(3, 3)
    j = jacobian
    inverse = 0.0_dp
    if (d == 1) then
       determinant   = j(1, 1)
       inverse(1, 1) = 1.0_dp / determinant
    else if (d == 2) then
       determinant = j(1, 1) * j(2, 2) - j(1, 2) * j(2, 1)
       inverse(1, 1) =  j(2, 2) / determinant
       inverse(1, 2) = -j(1, 2) / determinant
       inverse(2, 1) = -j(2, 1) / determinant
       inverse(2, 2) =  j(1, 1) / determinant
    else
       determinant = j(1, 1) * (j(2, 2) * j(3, 3) - j(2, 3) * j(3, 2)) &
            &      - j(1, 2) * (j(2, 1) * j(3, 3) - j(2, 3) * j(3, 1)) &
            &      + j(1, 3) * (j(2, 1) * j(3, 2) - j(2, 2) * j(3, 1))
       inverse(1, 1) = (j(2, 2) * j(3, 3) - j(2, 3) * j(3, 2)) / determinant
       inverse(1, 2) = (j(1, 3) * j(3, 2) - j(1, 2) * j(3, 3)) / determinant
       inverse(1, 3) = (j(1, 2) * j(2, 3) - j(1, 3) * j(2, 2)) / determinant
       inverse(2, 1) = (j(2, 3) * j(3, 1) - j(2, 1) * j(3, 3)) / determinant
       inverse(2, 2) = (j(1, 1) * j(3, 3) - j(1, 3) * j(3, 1)) / determinant
       inverse(2, 3) = (j(1, 3) * j(2, 1) - j(1, 1) * j(2, 3)) / determinant
       inverse(3, 1) = (j(2, 1) * j(3, 2) - j(2, 2) * j(3, 1)) / determinant
       inverse(3, 2) = (j(1, 2) * j(3, 1) - j(1, 1) * j(3, 2)) / determinant
       inverse(3, 3) = (j(1, 1) * j(2, 2) - j(1, 2) * j(2, 1)) / determinant
    end if
  end subroutine inverted

  !===================================================================!
  ! Returns the basis of the vertex jets of the total order 2r on the
  ! triangle of the corners given, C^r across triangles, at the points
  ! given: jet(b, k, i, q) the derivative beta(:, b) along x at point q
  ! of the basis function of the coefficient alpha(:, k) at the vertex
  ! i. The space is spanned by the monomials xi^a eta^b, a + b <= N,
  ! N = 4r + 1, in xi = (x - x_c) / h about the centroid, h the longest
  ! edge; the basis is dual to the coefficients at the vertices, every
  ! derivative of a total order to 2r, and each member's derivative of
  ! the order j along the normal of each edge, j = 1 to r, has no part
  ! of the Legendre polynomials of the degrees N - 2j + 1 to N - j along
  ! it, so that it is of degree N - 2j there, read from the vertices.
  ! The members of the space those rows leave free are the bubbles
  ! (l1 l2 l3)^(r+1) times the polynomials of degree r - 2, l the
  ! barycentric coordinates, none at r = 1: each member is orthogonal to
  ! each bubble's part outside P_(3r+1), its residual from its L2
  ! projection onto P_(3r+1), so that P_(3r+1) is within the space. At
  ! r = 1 the space is Bell's, at r = 2 the C2 element of degree 9.
  !
  !      A(m', m) = L_m'(xi^a eta^b),   m' the coefficients at the
  !                                     vertices, the edges' parts,
  !                                     the bubbles' parts
  !      A C = [I; 0],   phi_k = sum over m of C(m, k) xi^a eta^b
  !
  ! Each row of A is scaled to its largest entry one before A is
  ! factorised. Invalid input: a degenerate triangle.
  !===================================================================!

  function triangle_jet_basis(corner, r, alpha, beta, points) result(jet)

    real(dp), intent(in)  :: corner(:,:), points(:,:)
    integer , intent(in)  :: r, alpha(:,:), beta(:,:)
    real(dp), allocatable :: jet(:,:,:,:)

    type(dense_factorisation) :: factors
    type(quadrature_rule)     :: along
    real(dp), allocatable     :: a(:,:), unit(:), c(:,:), column(:), monomials(:), scale(:)
    integer , allocatable     :: power(:,:)
    real(dp)                  :: centre(2), h, xi(2), tangent(2), normal(2), s, derivative
    integer                   :: m, i, k, row, e, w, q, b, nm, nk, p, n, j, l, o

    n = 4 * r + 1
    allocate(power(2, 0))
    do p = 0, n
       do m = 0, n - p
          power = reshape([power, p, m], [2, size(power, 2) + 1])
       end do
    end do
    nm     = size(power, 2)
    nk     = size(alpha, 2)
    centre = sum(corner(1:2, 1:3), dim=2) / 3.0_dp
    h      = maxval([(norm2(corner(1:2, mod(i, 3) + 1) - corner(1:2, i)), i = 1, 3)])
    allocate(a(nm, nm), source=0.0_dp)
    row = 0
    do i = 1, 3
       xi = (corner(1:2, i) - centre) / h
       do k = 1, nk
          row = row + 1
          do m = 1, nm
             a(row, m) = monomial(power(:, m), alpha(:, k), xi) / h**sum(alpha(:, k))
          end do
       end do
    end do
    ! along each edge the parts of the Legendre polynomials of the
    ! degrees N - 2j + 1 to N - j of the derivative of the order j
    ! along the normal, by Gauss-Legendre of N points
    along = quadrature_rule(CELL_SEGMENT, n)
    do e = 1, 3
       w       = mod(e, 3) + 1
       tangent = (corner(1:2, w) - corner(1:2, e)) / norm2(corner(1:2, w) - corner(1:2, e))
       normal  = [tangent(2), -tangent(1)]
       do j = 1, r
          do l = n - 2 * j + 1, n - j
             row = row + 1
             do q = 1, along % num_points()
                s  = 2.0_dp * along % point(1, q) - 1.0_dp
                xi = (corner(1:2, e) + along % point(1, q) * (corner(1:2, w) - corner(1:2, e)) - centre) / h
                do m = 1, nm
                   ! the derivative of the order j along the normal, the
                   ! binomial sum of the mixed derivatives
                   derivative = 0.0_dp
                   do o = 0, j
                      derivative = derivative + binomial(j, o) * normal(1)**o * normal(2)**(j - o) &
                           &     * monomial(power(:, m), [o, j - o], xi)
                   end do
                   a(row, m) = a(row, m) + along % weight(q) * legendre(l, s) * derivative
                end do
             end do
          end do
       end do
    end do
    ! inside, the bubbles' parts outside P_(3r+1)
    if (r >= 2) call bubble_rows()
    ! each row scaled to its largest entry one, its right side with it
    allocate(scale(nm))
    do m = 1, nm
       scale(m) = 1.0_dp / maxval(abs(a(m, :)))
       a(m, :)  = a(m, :) * scale(m)
    end do
    call factors % factorise(a, 0.0_dp)
    if (factors % singular()) then
       error stop 'operation_reference_element: the vertex jets on a degenerate triangle'
    end if
    allocate(c(nm, 3 * nk), unit(nm), monomials(nm))
    do k = 1, 3 * nk
       unit    = 0.0_dp
       unit(k) = scale(k)
       call factors % substitute(unit, column, transposed=.false.)
       c(:, k) = column
    end do
    allocate(jet(size(beta, 2), nk, 3, size(points, 2)))
    do q = 1, size(points, 2)
       xi = (points(1:2, q) - centre) / h
       do b = 1, size(beta, 2)
          do m = 1, nm
             monomials(m) = monomial(power(:, m), beta(:, b), xi) / h**sum(beta(:, b))
          end do
          do i = 1, 3
             do k = 1, nk
                jet(b, k, i, q) = dot_product(c(:, (i - 1) * nk + k), monomials)
             end do
          end do
       end do
    end do

  contains

    ! the rows of the bubbles: for each bubble the integral over the
    ! triangle of each monomial times the bubble less its L2 projection
    ! onto P_(3r+1), by the collapsed rule of N + 1 points along each
    ! axis, exact on the polynomials of degree 2N; the projection by an
    ! orthonormal basis of P_(3r+1) in the rule's inner product, its
    ! monomials orthogonalised in turn by Gram and Schmidt, twice
    subroutine bubble_rows()

      type(quadrature_rule) :: inside
      real(dp), allocatable :: values(:,:), basis(:,:), bubble(:), root(:), lambda(:)
      integer , allocatable :: low(:), extra(:,:)
      real(dp)              :: x(2), area
      integer               :: nq, g, f, pass, f2

      inside = quadrature_rule(CELL_TRIANGLE, n + 1)
      nq     = inside % num_points()
      area   = abs((corner(1, 2) - corner(1, 1)) * (corner(2, 3) - corner(2, 1)) &
           &     - (corner(1, 3) - corner(1, 1)) * (corner(2, 2) - corner(2, 1)))
      ! the monomials of P_(3r+1), and those of degree r - 2 that each
      ! multiply the bubble
      low = pack([(m, m = 1, nm)], sum(power, dim=1) <= 3 * r + 1)
      allocate(extra(2, 0))
      do p = 0, r - 2
         do m = 0, r - 2 - p
            extra = reshape([extra, p, m], [2, size(extra, 2) + 1])
         end do
      end do
      ! every monomial at the points, times the root of the point's
      ! weight, so that the rule's inner product is the dot product
      allocate(values(nq, nm), root(nq), lambda(3), bubble(nq))
      root = sqrt(inside % weight * area)
      do q = 1, nq
         x  = corner(1:2, 1) + inside % point(1, q) * (corner(1:2, 2) - corner(1:2, 1)) &
              & + inside % point(2, q) * (corner(1:2, 3) - corner(1:2, 1))
         xi = (x - centre) / h
         do m = 1, nm
            values(q, m) = root(q) * monomial(power(:, m), [0, 0], xi)
         end do
      end do
      basis = values(:, low)
      do f = 1, size(low)
         do pass = 1, 2
            do f2 = 1, f - 1
               basis(:, f) = basis(:, f) - dot_product(basis(:, f2), basis(:, f)) * basis(:, f2)
            end do
         end do
         basis(:, f) = basis(:, f) / norm2(basis(:, f))
      end do
      do g = 1, size(extra, 2)
         do q = 1, nq
            lambda = [1.0_dp - inside % point(1, q) - inside % point(2, q), inside % point(1, q), inside % point(2, q)]
            x      = corner(1:2, 1) + inside % point(1, q) * (corner(1:2, 2) - corner(1:2, 1)) &
                 & + inside % point(2, q) * (corner(1:2, 3) - corner(1:2, 1))
            xi     = (x - centre) / h
            bubble(q) = root(q) * product(lambda)**(r + 1) * monomial(extra(:, g), [0, 0], xi)
         end do
         ! the bubble less its projection onto P_(3r+1)
         do pass = 1, 2
            do f = 1, size(low)
               bubble = bubble - dot_product(basis(:, f), bubble) * basis(:, f)
            end do
         end do
         row = row + 1
         do m = 1, nm
            a(row, m) = dot_product(values(:, m), bubble)
         end do
      end do

    end subroutine bubble_rows

    ! the derivative of the orders d of xi^p(1) eta^p(2) at xi
    pure real(dp) function monomial(p, d, at)
      integer , intent(in) :: p(:), d(:)
      real(dp), intent(in) :: at(:)
      integer              :: j, f
      monomial = 1.0_dp
      do j = 1, 2
         if (d(j) > p(j)) then
            monomial = 0.0_dp
            return
         end if
         do f = 0, d(j) - 1
            monomial = monomial * real(p(j) - f, dp)
         end do
         monomial = monomial * at(j)**(p(j) - d(j))
      end do
    end function monomial

    ! the Legendre polynomial of degree l at s, by its recurrence
    pure real(dp) function legendre(l, s)
      integer , intent(in) :: l
      real(dp), intent(in) :: s
      real(dp)             :: before, next
      integer              :: f
      legendre = 1.0_dp
      if (l == 0) return
      before   = 1.0_dp
      legendre = s
      do f = 1, l - 1
         next     = (real(2 * f + 1, dp) * s * legendre - real(f, dp) * before) / real(f + 1, dp)
         before   = legendre
         legendre = next
      end do
    end function legendre

  end function triangle_jet_basis

end module operation_reference_element
