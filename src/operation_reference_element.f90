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
!                    tetrahedron or hexahedron, and its vertices
!      space         polynomials: P1 on a simplex; on a segment and a
!                    box Q_n, every product of powers each at most n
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
! The map. An element of values alone in several coordinates maps the
! reference cell onto a cell by its own basis,
!
!      x(xi)  =  sum over the vertices v of  psi_v(xi) x_v ,
!
! the derivatives along x those along xi through the inverse transpose
! of the jacobian, to the first order. An element whose coefficients
! read derivatives keeps the family of its functionals only under a
! scaling along the axes, x = x_1 + h xi componentwise, so its cell is
! the reference cell scaled (on a line every cell is), and the basis
! of the coefficient alpha is the reference's times h^alpha:
!
!      d^beta phi_c / dx^beta  =  h^(alpha_c - beta)  d^beta psi_c / dxi^beta
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_reference_element

  use util_precision    , only : dp
  use util_factorisation, only : dense_factorisation
  use field_forms       , only : polynomial_form
  use operation_grid    , only : gauss_node_weight

  implicit none

  private

  public :: quadrature_rule, reference_element, element_table
  public :: CELL_SEGMENT, CELL_TRIANGLE, CELL_QUADRANGLE, CELL_TETRAHEDRON, CELL_HEXAHEDRON

  ! The kinds of a cell, numbered as a mesh file numbers them
  integer, parameter :: CELL_SEGMENT = 1, CELL_TRIANGLE = 2, CELL_QUADRANGLE = 3, CELL_TETRAHEDRON = 4
  integer, parameter :: CELL_HEXAHEDRON = 5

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
  ! the derivative alpha(:, c) at the vertex at(c); the space, the
  ! active members of a polynomial form; and the basis dual to the
  ! functionals, the basis function of coefficient c the sum over the
  ! active members of dual(:, c) times the member
  !-------------------------------------------------------------------!

  type :: reference_element

     integer :: kind      = 0
     integer :: dimension = 0
     integer :: order     = 0

     real(dp), allocatable :: vertex(:,:)
     integer , allocatable :: at(:)
     integer , allocatable :: alpha(:,:)
     type(polynomial_form) :: shape
     integer , allocatable :: active(:)
     real(dp), allocatable :: dual(:,:)

   contains

     procedure :: num_vertices
     procedure :: num_coefficients
     procedure :: simplex
     procedure :: jet
     procedure :: tabulated

  end type reference_element

  interface reference_element
     module procedure create_element
  end interface reference_element

  !-------------------------------------------------------------------!
  ! Type that models an element tabulated at the points of a rule: the
  ! basis there and its slopes along xi, and the derivatives beta(:, b)
  ! along xi a caller names, derivative(b, c, q) the derivative b of the
  ! basis function c at the point q
  !-------------------------------------------------------------------!

  type :: element_table

     type(reference_element) :: element
     type(quadrature_rule)   :: rule
     integer , allocatable   :: beta(:,:)
     real(dp), allocatable   :: value(:,:)
     real(dp), allocatable   :: slope(:,:,:)
     real(dp), allocatable   :: derivative(:,:,:)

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
    case default
       write(message,'(a,i0)') 'operation_reference_element: a cell is a segment, a triangle, a quadrangle, &
            &a tetrahedron or a hexahedron; kind = ', kind
       error stop trim(message)
    end select

  end function create_rule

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
  ! cell: the functionals, the space and the dual basis. Invalid input:
  ! a negative order, an order above zero on a simplex, or functionals
  ! that do not determine the space.
  !
  !      reference cells, their vertices in the order stored
  !
  !      segment    triangle    quadrangle    tetrahedron   hexahedron
  !                 3           4 ----- 3     4             bottom 1 2 3 4
  !                 | \         |       |     | \           as the quadrangle
  !      1 --- 2    1 -- 2      1 ----- 2     1 -- 3        at z = 0, top
  !                                           (2 at x = 1)  5 6 7 8 at z = 1
  !===================================================================!

  function create_element(kind, order) result(this)

    integer, intent(in)     :: kind, order
    type(reference_element) :: this

    type(dense_factorisation) :: factors
    real(dp), allocatable     :: a(:,:), dphi(:), unit(:), coefficients(:)
    integer , allocatable     :: table(:,:)
    integer                   :: d, nv, nk, c, v, k, r, ax, j, np
    character(len=250)        :: message

    if (order < 0) then
       write(message,'(a,i0)') 'operation_reference_element: the order of the vertex jets is zero or above; &
            &order = ', order
       error stop trim(message)
    end if
    this % kind  = kind
    this % order = order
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
    case default
       write(message,'(a,i0)') 'operation_reference_element: a cell is a segment, a triangle, a quadrangle, &
            &a tetrahedron or a hexahedron; kind = ', kind
       error stop trim(message)
    end select
    if (this % simplex() .and. order > 0) then
       write(message,'(a,i0)') 'operation_reference_element: on a simplex the vertex jets are the values, of &
            &order zero; order = ', order
       error stop trim(message)
    end if
    d  = size(this % vertex, 1)
    nv = size(this % vertex, 2)
    this % dimension = d

    ! The functionals: the vertices times the multi-indices {0..r}^d,
    ! the vertex outer, the first axis outer within a vertex
    nk = (order + 1)**d
    allocate(this % at(nv * nk), this % alpha(d, nv * nk))
    c = 0
    do v = 1, nv
       do k = 0, nk - 1
          c = c + 1
          this % at(c) = v
          r = k
          do ax = d, 1, -1
             this % alpha(ax, c) = mod(r, order + 1)
             r = r / (order + 1)
          end do
       end do
    end do

    ! The space: P1 on a simplex, Q_(2r+1) on a segment and a box, the
    ! members of a polynomial form of every power at most 2r + 1
    if (this % simplex()) then
       this % shape  = polynomial_form(1, d)
       this % active = [(j, j = 1, d + 1)]
    else
       this % shape = polynomial_form(d * (2 * order + 1), d)
       table = this % shape % powers()
       this % active = pack([(j, j = 1, size(table, 2))], all(table <= 2 * order + 1, dim=1))
    end if
    np = size(this % active)
    if (np /= nv * nk) then
       error stop 'operation_reference_element: the space has as many members as the element has coefficients'
    end if

    ! The basis dual to the functionals: row c of a is the functional c
    ! applied to the members
    allocate(a(np, np), dphi(this % shape % num_members()), unit(np), this % dual(np, np))
    do c = 1, np
       call this % shape % derivatives(this % vertex(:, this % at(c)), spread(0.0_dp, 1, d), this % alpha(:, c), dphi)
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

    allocate(dphi(this % shape % num_members()), values(this % num_coefficients()))
    call this % shape % derivatives(xi, spread(0.0_dp, 1, this % dimension), beta, dphi)
    do c = 1, this % num_coefficients()
       values(c) = dot_product(this % dual(:, c), dphi(this % active))
    end do

  end function jet

  !===================================================================!
  ! Returns the element tabulated at the points of a rule: the basis,
  ! its slopes along xi, and the derivatives beta(:, b) along xi named
  !===================================================================!

  function tabulated(this, rule, beta) result(table)

    class(reference_element), intent(in) :: this
    type(quadrature_rule)   , intent(in) :: rule
    integer                 , intent(in) :: beta(:,:)
    type(element_table)                  :: table

    integer :: d, nf, nq, q, r, b

    d  = this % dimension
    nf = this % num_coefficients()
    nq = rule % num_points()
    if (size(rule % point, 1) /= d .or. size(beta, 1) /= d) then
       error stop 'operation_reference_element: a rule and the derivatives named are of the element''s dimension'
    end if
    table % element = this
    table % rule    = rule
    table % beta    = beta
    allocate(table % value(nf, nq), table % slope(d, nf, nq), table % derivative(size(beta, 2), nf, nq))
    do q = 1, nq
       table % value(:, q) = this % jet(rule % point(:, q), spread(0, 1, d))
       do r = 1, d
          table % slope(r, :, q) = this % jet(rule % point(:, q), unit_vector(r, d))
       end do
       do b = 1, size(beta, 2)
          table % derivative(b, :, q) = this % jet(rule % point(:, q), beta(:, b))
       end do
    end do

  end function tabulated

  !===================================================================!
  ! Returns an element tabulated, mapped onto a cell of the corners
  ! given, one column each in the order of the reference vertices: at
  ! each point of the rule its weight, its position, and the
  ! derivatives along x of every basis function, jet(b, c, q) the
  ! derivative beta(:, b) of the basis function of coefficient c.
  !
  ! An element of values alone in several coordinates by its own basis,
  ! to the first derivatives; any other by the scaling along the axes,
  ! its cell the reference cell scaled. Invalid input: a degenerate
  ! cell, a derivative above the first under a map by the basis, or a
  ! cell that is not the reference cell scaled under a scaling.
  !===================================================================!

  subroutine mapped(this, corners, weight, position, jet)

    class(element_table) , intent(in)  :: this
    real(dp)             , intent(in)  :: corners(:,:)
    real(dp), allocatable, intent(out) :: weight(:), position(:,:), jet(:,:,:)

    real(dp), allocatable :: h(:)
    real(dp)              :: jacobian(3, 3), inverse(3, 3), determinant, x(3), scale, size_of
    integer               :: d, nv, nf, nq, nb, q, i, r, b, c, ax, v

    associate (el => this % element, rule => this % rule)
      d  = el % dimension
      nv = el % num_vertices()
      nf = el % num_coefficients()
      nq = rule % num_points()
      nb = size(this % beta, 2)
      if (size(corners, 1) /= d .or. size(corners, 2) /= nv) then
         error stop 'operation_reference_element: a cell has the corners of its reference cell, of its dimension'
      end if
      allocate(weight(nq), position(d, nq), jet(nb, nf, nq))

      if (el % order == 0 .and. d > 1) then

         ! By the element's own basis
         if (any(sum(this % beta, dim=1) > 1)) then
            error stop 'operation_reference_element: a cell mapped by the basis of its element has the &
                 &derivatives of the basis to the first'
         end if
         do q = 1, nq
            jacobian = 0.0_dp
            x        = 0.0_dp
            do i = 1, nv
               do r = 1, d
                  jacobian(1:d, r) = jacobian(1:d, r) + corners(1:d, i) * this % slope(r, i, q)
               end do
               x(1:d) = x(1:d) + corners(1:d, i) * this % value(i, q)
            end do
            call inverted(jacobian, d, inverse, determinant)
            if (abs(determinant) <= epsilon(1.0_dp) * maxval(abs(jacobian(1:d, 1:d)))**d) then
               error stop 'operation_reference_element: a cell is degenerate'
            end if
            weight(q)      = rule % weight(q) * abs(determinant)
            position(:, q) = x(1:d)
            do b = 1, nb
               if (all(this % beta(:, b) == 0)) then
                  jet(b, :, q) = this % value(:, q)
                  cycle
               end if
               r = findloc(this % beta(:, b), 1, dim=1)
               do i = 1, nf
                  jet(b, i, q) = dot_product(inverse(1:d, r), this % slope(1:d, i, q))
               end do
            end do
         end do

      else

         ! By the scaling along the axes: h(ax) the extent of the cell
         ! along ax, from the vertex 1 to the vertex at xi = e_ax
         allocate(h(d))
         do ax = 1, d
            do v = 1, nv
               if (all(nint(el % vertex(:, v)) == unit_vector(ax, d))) h(ax) = corners(ax, v) - corners(ax, 1)
            end do
         end do
         size_of = maxval(abs(h))
         if (any(abs(h) <= epsilon(1.0_dp) * size_of)) then
            error stop 'operation_reference_element: a cell is degenerate'
         end if
         do v = 1, nv
            if (any(abs(corners(:, v) - corners(:, 1) - h * el % vertex(:, v)) > 1.0e-12_dp * size_of)) then
               error stop 'operation_reference_element: a cell of an element whose coefficients read derivatives &
                    &is its reference cell scaled along the axes'
            end if
         end do
         do q = 1, nq
            weight(q)      = rule % weight(q) * product(h)
            position(:, q) = corners(:, 1) + h * rule % point(:, q)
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
  ! Returns the unit vector of the axis r among d
  !===================================================================!

  pure function unit_vector(r, d) result(e)
    integer, intent(in) :: r, d
    integer             :: e(d)
    e    = 0
    e(r) = 1
  end function unit_vector

  !===================================================================!
  ! Returns the inverse of a jacobian of two or three coordinates,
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
    if (d == 2) then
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

end module operation_reference_element
