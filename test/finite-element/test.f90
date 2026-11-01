!=====================================================================!
! THE ELEMENT LAWS. The elements of operation_reference_element are a
! decomposition of the functions on a manifold into a basis dual to
! the coefficient functionals, with a quadrature of each cell and a
! map of the reference cell onto it. No law of physics is read here:
! each proposition is a law of the decomposition itself.
!
!   quadrature    Gauss-Legendre of n points integrates the monomials
!                 of degree 2n - 1 on the segment, their products on
!                 a box, and the collapsed rule of total degree 2n - 2
!                 on the triangle and 2n - 3 on the tetrahedron
!   duality       L_c(psi_k) = delta_ck, every element
!   partition     the basis functions of the values sum to one, and
!                 their slopes to zero
!   reproduction  every member m of the space is sum_c L_c(m) psi_c,
!                 with every derivative the space has
!   scaling       on a scaled cell the mapped basis reproduces a
!                 polynomial of the space from its derivatives at the
!                 corners, and the weights sum to the cell's measure
!   own basis     on a distorted cell the values' element reproduces
!                 the linear functions with their slopes, and the
!                 weights sum to the cell's measure
!   continuity    two cells sharing an edge or a face, one set of
!                 coefficients at the shared vertices: the vertex jets
!                 of order one agree with their slopes on it (C1), the
!                 values' element with its values (C0)
!   projection    the L2 projection onto the elements of a mesh
!                 converges at the order p + 1, the degree p of the
!                 space along an axis
!
! The vertices of a structured mesh are numbered as the product of the
! chains of points along its axes, and the coefficients of a mesh as
! the product of its vertices and the coefficients of one vertex.
!=====================================================================!

program test_finite_element

  use util_precision             , only : dp
  use util_factorisation         , only : dense_factorisation
  use view_directed_stored       , only : stored_directed_graph
  use view_directed_product      , only : product_graph
  use operation_reference_element, only : reference_element, quadrature_rule, element_table, &
       & CELL_SEGMENT, CELL_TRIANGLE, CELL_QUADRANGLE, CELL_TETRAHEDRON, CELL_HEXAHEDRON

  implicit none

  real(dp), parameter :: pi = 4.0_dp * atan(1.0_dp)
  integer :: nfail

  nfail = 0

  write(*,'(1x,a)') "============================================="
  write(*,'(1x,a)') "element laws"
  write(*,'(1x,a)') "============================================="

  call check_quadrature(nfail)
  call check_element(CELL_SEGMENT, 0, nfail)
  call check_element(CELL_SEGMENT, 1, nfail)
  call check_element(CELL_SEGMENT, 2, nfail)
  call check_element(CELL_SEGMENT, 3, nfail)
  call check_element(CELL_TRIANGLE, 0, nfail)
  call check_element(CELL_QUADRANGLE, 0, nfail)
  call check_element(CELL_QUADRANGLE, 1, nfail)
  call check_element(CELL_QUADRANGLE, 2, nfail)
  call check_element(CELL_TETRAHEDRON, 0, nfail)
  call check_element(CELL_HEXAHEDRON, 0, nfail)
  call check_element(CELL_HEXAHEDRON, 1, nfail)
  call check_scaling(CELL_SEGMENT, 1, nfail)
  call check_scaling(CELL_QUADRANGLE, 1, nfail)
  call check_scaling(CELL_HEXAHEDRON, 1, nfail)
  call check_own_basis(nfail)
  call check_continuity(nfail)
  call check_projection(CELL_SEGMENT, 1, [4, 8, 16], 4, nfail)
  call check_projection(CELL_SEGMENT, 2, [4, 8, 16], 6, nfail)
  call check_projection(CELL_QUADRANGLE, 0, [4, 8, 16], 2, nfail)
  call check_projection(CELL_QUADRANGLE, 1, [4, 8, 16], 4, nfail)
  call check_projection(CELL_TRIANGLE, 0, [4, 8, 16], 2, nfail)
  call check_projection(CELL_HEXAHEDRON, 0, [2, 4, 8], 2, nfail)
  call check_projection(CELL_TETRAHEDRON, 0, [2, 4, 8], 2, nfail)

  if (nfail == 0) then
     write(*,'(1x,a)') "ALL PROPOSITIONS ARE TRUE"
  else
     write(*,'(1x,i0,a)') nfail, " PROPOSITION(S) FAILED"
     error stop 1
  end if

contains

  !===================================================================!
  ! Quadrature: the monomials each rule integrates exactly
  !===================================================================!

  subroutine check_quadrature(nfail)

    integer, intent(inout) :: nfail

    type(quadrature_rule) :: rule
    real(dp)              :: misfit, exact, sum_
    integer               :: n, a, b, c, q

    misfit = 0.0_dp
    do n = 1, 5
       rule = quadrature_rule(CELL_SEGMENT, n)
       do a = 0, 2 * n - 1
          sum_ = 0.0_dp
          do q = 1, rule % num_points()
             sum_ = sum_ + rule % weight(q) * rule % point(1, q)**a
          end do
          misfit = max(misfit, abs(sum_ - 1.0_dp / real(a + 1, dp)))
       end do
    end do
    call report(misfit < 1.0e-14_dp, "quadrature: Gauss-Legendre of n points, the monomials of degree 2n - 1", nfail)

    misfit = 0.0_dp
    do n = 1, 4
       rule = quadrature_rule(CELL_QUADRANGLE, n)
       do a = 0, 2 * n - 1
          do b = 0, 2 * n - 1
             sum_ = 0.0_dp
             do q = 1, rule % num_points()
                sum_ = sum_ + rule % weight(q) * rule % point(1, q)**a * rule % point(2, q)**b
             end do
             misfit = max(misfit, abs(sum_ - 1.0_dp / real((a + 1) * (b + 1), dp)))
          end do
       end do
    end do
    call report(misfit < 1.0e-14_dp, "quadrature: the quadrangle, the product of the segment's", nfail)

    misfit = 0.0_dp
    do n = 1, 3
       rule = quadrature_rule(CELL_HEXAHEDRON, n)
       do a = 0, 2 * n - 1
          do b = 0, 2 * n - 1
             do c = 0, 2 * n - 1
                sum_ = 0.0_dp
                do q = 1, rule % num_points()
                   sum_ = sum_ + rule % weight(q) * rule % point(1, q)**a * rule % point(2, q)**b &
                        & * rule % point(3, q)**c
                end do
                misfit = max(misfit, abs(sum_ - 1.0_dp / real((a + 1) * (b + 1) * (c + 1), dp)))
             end do
          end do
       end do
    end do
    call report(misfit < 1.0e-14_dp, "quadrature: the hexahedron, the product of the segment's", nfail)

    misfit = 0.0_dp
    do n = 1, 4
       rule = quadrature_rule(CELL_TRIANGLE, n)
       do a = 0, 2 * n - 2
          do b = 0, 2 * n - 2 - a
             sum_ = 0.0_dp
             do q = 1, rule % num_points()
                sum_ = sum_ + rule % weight(q) * rule % point(1, q)**a * rule % point(2, q)**b
             end do
             exact = factorial(a) * factorial(b) / factorial(a + b + 2)
             misfit = max(misfit, abs(sum_ - exact))
          end do
       end do
    end do
    call report(misfit < 1.0e-14_dp, "quadrature: the triangle, collapsed, total degree 2n - 2", nfail)

    misfit = 0.0_dp
    do n = 2, 4
       rule = quadrature_rule(CELL_TETRAHEDRON, n)
       do a = 0, 2 * n - 3
          do b = 0, 2 * n - 3 - a
             do c = 0, 2 * n - 3 - a - b
                sum_ = 0.0_dp
                do q = 1, rule % num_points()
                   sum_ = sum_ + rule % weight(q) * rule % point(1, q)**a * rule % point(2, q)**b &
                        & * rule % point(3, q)**c
                end do
                exact = factorial(a) * factorial(b) * factorial(c) / factorial(a + b + c + 3)
                misfit = max(misfit, abs(sum_ - exact))
             end do
          end do
       end do
    end do
    call report(misfit < 1.0e-14_dp, "quadrature: the tetrahedron, collapsed, total degree 2n - 3", nfail)

  end subroutine check_quadrature

  !===================================================================!
  ! Duality, partition of unity and reproduction of one element
  !===================================================================!

  subroutine check_element(kind, order, nfail)

    integer, intent(in)    :: kind, order
    integer, intent(inout) :: nfail

    type(reference_element) :: el
    type(quadrature_rule)   :: rule
    real(dp), allocatable   :: psi(:), dphi(:), coefficient(:), point(:)
    integer , allocatable   :: beta(:,:)
    real(dp)                :: duality, partition, reproduction, value
    integer                 :: c, k, q, m, b, d, r, top
    character(len=80)       :: name

    el   = reference_element(kind, order)
    d    = el % dimension
    rule = quadrature_rule(kind, 4)
    write(name,'(a,a,i0)') trim(kind_name(kind)), ' of order ', order

    ! duality
    duality = 0.0_dp
    do c = 1, el % num_coefficients()
       psi = el % jet(el % vertex(:, el % at(c)), el % alpha(:, c))
       do k = 1, el % num_coefficients()
          duality = max(duality, abs(psi(k) - merge(1.0_dp, 0.0_dp, k == c)))
       end do
    end do
    call report(duality < 1.0e-9_dp, "duality: " // trim(name) // ", L_c(psi_k) = delta_ck", nfail)

    ! partition of unity: the values' basis functions sum to one, their
    ! slopes to zero
    partition = 0.0_dp
    do q = 1, rule % num_points()
       psi = el % jet(rule % point(:, q), spread(0, 1, d))
       partition = max(partition, abs(sum(psi, mask=all(el % alpha == 0, dim=1)) - 1.0_dp))
       do r = 1, d
          psi = el % jet(rule % point(:, q), unit(r, d))
          partition = max(partition, abs(sum(psi, mask=all(el % alpha == 0, dim=1))))
       end do
    end do
    call report(partition < 1.0e-10_dp, "partition: " // trim(name) // ", the values' basis sums to one", nfail)

    ! reproduction: every member of the space, with every derivative
    ! of the space, from its coefficients
    top = merge(1, 2 * order + 1, el % simplex())
    beta = multi_indices(d, top)
    allocate(dphi(el % shape % num_members()), coefficient(el % num_coefficients()))
    reproduction = 0.0_dp
    do m = 1, size(el % active)
       do c = 1, el % num_coefficients()
          call el % shape % derivatives(el % vertex(:, el % at(c)), spread(0.0_dp, 1, d), el % alpha(:, c), dphi)
          coefficient(c) = dphi(el % active(m))
       end do
       do q = 1, rule % num_points()
          point = rule % point(:, q)
          do b = 1, size(beta, 2)
             if (el % simplex() .and. sum(beta(:, b)) > 1) cycle
             psi = el % jet(point, beta(:, b))
             call el % shape % derivatives(point, spread(0.0_dp, 1, d), beta(:, b), dphi)
             value = dphi(el % active(m))
             reproduction = max(reproduction, abs(dot_product(coefficient, psi) - value) / max(1.0_dp, abs(value)))
          end do
       end do
    end do
    call report(reproduction < 1.0e-8_dp, "reproduction: " // trim(name) // &
         & ", every member of the space with its derivatives", nfail)

  end subroutine check_element

  !===================================================================!
  ! Scaling: a scaled cell reproduces a polynomial of the space from
  ! its derivatives at the corners
  !===================================================================!

  subroutine check_scaling(kind, order, nfail)

    integer, intent(in)    :: kind, order
    integer, intent(inout) :: nfail

    type(reference_element) :: el
    type(element_table)     :: table
    real(dp), allocatable   :: corners(:,:), h(:), origin(:), weight(:), position(:,:), jet(:,:,:), coefficient(:)
    integer , allocatable   :: beta(:,:)
    real(dp)                :: misfit, measure
    integer                 :: d, v, c, b, q

    el = reference_element(kind, order)
    d  = el % dimension
    h      = [0.7_dp, 1.3_dp, 0.45_dp]
    origin = [0.2_dp, -0.5_dp, 1.1_dp]
    h      = h(1:d)
    origin = origin(1:d)
    allocate(corners(d, el % num_vertices()))
    do v = 1, el % num_vertices()
       corners(:, v) = origin + h * el % vertex(:, v)
    end do
    beta  = multi_indices(d, 2 * order + 1)
    table = el % tabulated(quadrature_rule(kind, 4), beta)
    call table % mapped(corners, weight, position, jet)
    allocate(coefficient(el % num_coefficients()))
    do c = 1, el % num_coefficients()
       coefficient(c) = polynomial_derivative(corners(:, el % at(c)), el % alpha(:, c), 2 * order + 1)
    end do
    misfit = 0.0_dp
    do q = 1, size(weight)
       do b = 1, size(beta, 2)
          misfit = max(misfit, abs(dot_product(coefficient, jet(b, :, q)) - polynomial_derivative(position(:, q), beta(:, b), &
               & 2 * order + 1)) / max(1.0_dp, abs(polynomial_derivative(position(:, q), beta(:, b), 2 * order + 1))))
       end do
    end do
    measure = product(h)
    call report(misfit < 1.0e-9_dp .and. abs(sum(weight) - measure) < 1.0e-13_dp, "scaling: " // &
         & trim(kind_name(kind)) // " on a scaled cell, a polynomial of the space and the measure", nfail)

  end subroutine check_scaling

  !===================================================================!
  ! Own basis: the values' element on distorted cells reproduces the
  ! linear functions with their slopes, and the weights sum to the
  ! cell's measure
  !===================================================================!

  subroutine check_own_basis(nfail)

    integer, intent(inout) :: nfail

    real(dp) :: quadrangle(2, 4), triangle(2, 3), tetrahedron(3, 4), hexahedron(3, 8)
    real(dp) :: misfit, area

    quadrangle  = reshape([0.0_dp, 0.0_dp, 2.0_dp, 0.3_dp, 1.7_dp, 1.9_dp, -0.2_dp, 1.4_dp], [2, 4])
    triangle    = reshape([0.1_dp, 0.2_dp, 1.9_dp, -0.3_dp, 0.6_dp, 1.5_dp], [2, 3])
    tetrahedron = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.2_dp, 0.1_dp, -0.2_dp, 0.3_dp, 0.9_dp, 0.1_dp, &
         & 0.2_dp, 0.3_dp, 1.4_dp], [3, 4])
    hexahedron  = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.1_dp, 0.0_dp, 1.1_dp, 1.0_dp, 0.1_dp, &
         & -0.1_dp, 0.9_dp, 0.0_dp, 0.0_dp, 0.1_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.1_dp, 1.2_dp, 1.1_dp, 0.9_dp, &
         & 0.1_dp, 1.0_dp, 1.0_dp], [3, 8])

    area = 0.5_dp * abs((quadrangle(1, 1) * quadrangle(2, 2) - quadrangle(1, 2) * quadrangle(2, 1)) &
         & + (quadrangle(1, 2) * quadrangle(2, 3) - quadrangle(1, 3) * quadrangle(2, 2)) &
         & + (quadrangle(1, 3) * quadrangle(2, 4) - quadrangle(1, 4) * quadrangle(2, 3)) &
         & + (quadrangle(1, 4) * quadrangle(2, 1) - quadrangle(1, 1) * quadrangle(2, 4)))
    misfit = linear_reproduced(CELL_QUADRANGLE, quadrangle, area)
    call report(misfit < 1.0e-12_dp, "own basis: a distorted quadrangle, the linear functions and its area", nfail)

    area = 0.5_dp * abs((triangle(1, 2) - triangle(1, 1)) * (triangle(2, 3) - triangle(2, 1)) &
         & - (triangle(1, 3) - triangle(1, 1)) * (triangle(2, 2) - triangle(2, 1)))
    misfit = linear_reproduced(CELL_TRIANGLE, triangle, area)
    call report(misfit < 1.0e-12_dp, "own basis: a triangle, the linear functions and its area", nfail)

    area = abs(determinant3(tetrahedron(:, 2) - tetrahedron(:, 1), tetrahedron(:, 3) - tetrahedron(:, 1), &
         & tetrahedron(:, 4) - tetrahedron(:, 1))) / 6.0_dp
    misfit = linear_reproduced(CELL_TETRAHEDRON, tetrahedron, area)
    call report(misfit < 1.0e-12_dp, "own basis: a tetrahedron, the linear functions and its volume", nfail)

    misfit = linear_reproduced(CELL_HEXAHEDRON, hexahedron, -1.0_dp)
    call report(misfit < 1.0e-12_dp, "own basis: a distorted hexahedron, the linear functions", nfail)

  end subroutine check_own_basis

  !===================================================================!
  ! Returns the largest misfit of the linear function 1 + 2x - 3y (+ z)
  ! and its slopes on a cell of the values' element, with the misfit of
  ! the weights' sum to the measure given, when it is not negative
  !===================================================================!

  real(dp) function linear_reproduced(kind, corners, measure) result(misfit)

    integer , intent(in) :: kind
    real(dp), intent(in) :: corners(:,:), measure

    type(reference_element) :: el
    type(element_table)     :: table
    real(dp), allocatable   :: weight(:), position(:,:), jet(:,:,:), coefficient(:), slope(:)
    integer , allocatable   :: beta(:,:)
    integer                 :: d, c, q, r

    el = reference_element(kind, 0)
    d  = el % dimension
    allocate(beta(d, d + 1), source=0)
    do r = 1, d
       beta(r, r + 1) = 1
    end do
    slope = [2.0_dp, -3.0_dp, 1.0_dp]
    slope = slope(1:d)
    table = el % tabulated(quadrature_rule(kind, 3), beta)
    call table % mapped(corners, weight, position, jet)
    allocate(coefficient(el % num_coefficients()))
    do c = 1, el % num_coefficients()
       coefficient(c) = 1.0_dp + dot_product(slope, corners(:, c))
    end do
    misfit = 0.0_dp
    do q = 1, size(weight)
       misfit = max(misfit, abs(dot_product(coefficient, jet(1, :, q)) - 1.0_dp - dot_product(slope, position(:, q))))
       do r = 1, d
          misfit = max(misfit, abs(dot_product(coefficient, jet(r + 1, :, q)) - slope(r)))
       end do
    end do
    if (measure >= 0.0_dp) misfit = max(misfit, abs(sum(weight) - measure))

  end function linear_reproduced

  !===================================================================!
  ! Continuity: two cells sharing an edge or a face, one set of
  ! coefficients at their vertices, the coefficients of the mesh the
  ! product of its vertices and a vertex's coefficients
  !===================================================================!

  subroutine check_continuity(nfail)

    integer, intent(inout) :: nfail

    real(dp) :: misfit

    ! two rectangles sharing the edge x = 1, the vertex jets of order
    ! one: values and both slopes
    misfit = shared_misfit(CELL_QUADRANGLE, 1, &
         & reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.0_dp], [2, 4]), &
         & reshape([1.0_dp, 0.0_dp, 2.5_dp, 0.0_dp, 2.5_dp, 1.0_dp, 1.0_dp, 1.0_dp], [2, 4]), &
         & [1, 2, 3, 4], [2, 5, 6, 3], 6, 1)
    call report(misfit < 1.0e-12_dp, "continuity: two quadrangles of order 1 sharing an edge, C1", nfail)

    ! two boxes sharing the face x = 1, order one
    misfit = shared_misfit(CELL_HEXAHEDRON, 1, &
         & reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         &          0.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 1.0_dp, 0.5_dp, 0.0_dp, 1.0_dp, 0.5_dp], [3, 8]), &
         & reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.8_dp, 0.0_dp, 0.0_dp, 1.8_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, &
         &          1.0_dp, 0.0_dp, 0.5_dp, 1.8_dp, 0.0_dp, 0.5_dp, 1.8_dp, 1.0_dp, 0.5_dp, 1.0_dp, 1.0_dp, 0.5_dp], [3, 8]), &
         & [1, 2, 3, 4, 5, 6, 7, 8], [2, 9, 10, 3, 6, 11, 12, 7], 12, 1)
    call report(misfit < 1.0e-12_dp, "continuity: two hexahedra of order 1 sharing a face, C1", nfail)

    ! two distorted quadrangles sharing an edge, the values: C0
    misfit = shared_misfit(CELL_QUADRANGLE, 0, &
         & reshape([0.0_dp, 0.0_dp, 1.1_dp, 0.2_dp, 0.9_dp, 1.3_dp, -0.1_dp, 1.0_dp], [2, 4]), &
         & reshape([1.1_dp, 0.2_dp, 2.4_dp, -0.1_dp, 2.2_dp, 1.6_dp, 0.9_dp, 1.3_dp], [2, 4]), &
         & [1, 2, 3, 4], [2, 5, 6, 3], 6, 0)
    call report(misfit < 1.0e-13_dp, "continuity: two distorted quadrangles of the values sharing an edge, C0", nfail)

  end subroutine check_continuity

  !===================================================================!
  ! Returns the largest disagreement, at points of the shared edge or
  ! face xi_1 = 1 of cell a and xi_1 = 0 of cell b, of the function the
  ! coefficients at the vertices give, and of its derivatives to the
  ! order of the element's jets (the values alone for order zero)
  !===================================================================!

  real(dp) function shared_misfit(kind, order, corners_a, corners_b, vertices_a, vertices_b, nv, slopes) &
       & result(misfit)

    integer , intent(in) :: kind, order, vertices_a(:), vertices_b(:), nv, slopes
    real(dp), intent(in) :: corners_a(:,:), corners_b(:,:)

    type(reference_element)     :: el
    type(product_graph)         :: coefficients
    type(quadrature_rule)       :: on_a, on_b
    type(element_table)         :: table_a, table_b
    real(dp), allocatable       :: global(:), weight(:), pa(:,:), pb(:,:), ja(:,:,:), jb(:,:,:), ca(:), cb(:)
    integer , allocatable       :: beta(:,:)
    real(dp)                    :: t(3)
    integer                     :: d, nk, c, q, b, r, i, j

    el = reference_element(kind, order)
    d  = el % dimension
    nk = el % num_coefficients() / el % num_vertices()
    coefficients = product_graph(stored_directed_graph(nv, tails=[integer ::], heads=[integer ::]), &
         & stored_directed_graph(nk, tails=[integer ::], heads=[integer ::]))
    allocate(global(coefficients % num_vertices()))
    do c = 1, size(global)
       global(c) = sin(1.7_dp * real(c, dp)) + 0.3_dp * cos(0.9_dp * real(c * c, dp))
    end do
    ! points on the shared edge or face, the same for both cells
    t = [0.13_dp, 0.5_dp, 0.77_dp]
    allocate(on_a % point(d, 3**(d - 1)), on_a % weight(3**(d - 1)), source=1.0_dp)
    q = 0
    do i = 1, 3
       do j = 1, merge(3, 1, d == 3)
          q = q + 1
          on_a % point(1, q) = 1.0_dp
          on_a % point(2, q) = t(i)
          if (d == 3) on_a % point(3, q) = t(j)
       end do
    end do
    on_b = on_a
    on_b % point(1, :) = 0.0_dp
    allocate(beta(d, 1 + d * slopes), source=0)
    do r = 1, d * slopes
       beta(r, 1 + r) = 1
    end do
    table_a = el % tabulated(on_a, beta)
    table_b = el % tabulated(on_b, beta)
    call table_a % mapped(corners_a, weight, pa, ja)
    call table_b % mapped(corners_b, weight, pb, jb)
    allocate(ca(el % num_coefficients()), cb(el % num_coefficients()))
    do c = 1, el % num_coefficients()
       ca(c) = global(coefficients % vertex_of(vertices_a(el % at(c)), mod(c - 1, nk) + 1))
       cb(c) = global(coefficients % vertex_of(vertices_b(el % at(c)), mod(c - 1, nk) + 1))
    end do
    misfit = maxval(abs(pa - pb))
    do q = 1, size(weight)
       do b = 1, size(beta, 2)
          misfit = max(misfit, abs(dot_product(ca, ja(b, :, q)) - dot_product(cb, jb(b, :, q))))
       end do
    end do

  end function shared_misfit

  !===================================================================!
  ! Projection: the L2 projection of a smooth function onto the
  ! elements of structured meshes of the unit segment, square or cube,
  ! its error falling at the order given as the mesh is refined
  !===================================================================!

  subroutine check_projection(kind, order, divisions, expected, nfail)

    integer, intent(in)    :: kind, order, divisions(:), expected
    integer, intent(inout) :: nfail

    real(dp), allocatable :: error(:)
    real(dp)              :: rate
    integer               :: k
    character(len=120)    :: line

    allocate(error(size(divisions)))
    do k = 1, size(divisions)
       error(k) = projection_error(kind, order, divisions(k))
    end do
    rate = log(error(size(error) - 1) / error(size(error))) / log(real(divisions(size(divisions)), dp) &
         & / real(divisions(size(divisions) - 1), dp))
    write(line,'(a,a,i0,a,f5.2,a,i0)') trim(kind_name(kind)), ' of order ', order, &
         & ': L2 projection at the rate ', rate, ', expected ', expected
    call report(abs(rate - expected) < 0.25_dp, "projection: " // trim(line), nfail)

  end subroutine check_projection

  !===================================================================!
  ! Returns the L2 error of the projection of f onto the elements of a
  ! structured mesh of n divisions along each axis
  !===================================================================!

  real(dp) function projection_error(kind, order, n) result(error)

    integer, intent(in) :: kind, order, n

    type(reference_element)   :: el
    type(element_table)       :: table, fine
    type(product_graph)       :: coefficients
    type(stored_directed_graph) :: vertices
    type(dense_factorisation) :: factors
    real(dp), allocatable     :: points(:,:), mass(:,:), load(:), x(:), weight(:), position(:,:), jet(:,:,:)
    integer , allocatable     :: cells(:,:), global(:), beta(:,:)
    real(dp)                  :: fh
    integer                   :: d, nk, e, q, i, j

    el = reference_element(kind, order)
    d  = el % dimension
    nk = el % num_coefficients() / el % num_vertices()
    call structured_mesh(kind, n, points, cells)
    vertices     = stored_directed_graph(size(points, 2), tails=[integer ::], heads=[integer ::])
    coefficients = product_graph(vertices, stored_directed_graph(nk, tails=[integer ::], heads=[integer ::]))
    allocate(beta(d, 1), source=0)
    table = el % tabulated(quadrature_rule(kind, 2 * order + 3), beta)
    fine  = el % tabulated(quadrature_rule(kind, 2 * order + 5), beta)
    allocate(mass(coefficients % num_vertices(), coefficients % num_vertices()), source=0.0_dp)
    allocate(load(coefficients % num_vertices()), source=0.0_dp)
    allocate(global(el % num_coefficients()))
    do e = 1, size(cells, 2)
       do i = 1, el % num_coefficients()
          global(i) = coefficients % vertex_of(cells(el % at(i), e), mod(i - 1, nk) + 1)
       end do
       call table % mapped(points(:, cells(:, e)), weight, position, jet)
       do q = 1, size(weight)
          do i = 1, el % num_coefficients()
             load(global(i)) = load(global(i)) + weight(q) * jet(1, i, q) * f(position(:, q))
             do j = 1, el % num_coefficients()
                mass(global(i), global(j)) = mass(global(i), global(j)) + weight(q) * jet(1, i, q) * jet(1, j, q)
             end do
          end do
       end do
    end do
    call factors % factorise(mass, 0.0_dp)
    call factors % substitute(load, x, transposed=.false.)
    error = 0.0_dp
    do e = 1, size(cells, 2)
       do i = 1, el % num_coefficients()
          global(i) = coefficients % vertex_of(cells(el % at(i), e), mod(i - 1, nk) + 1)
       end do
       call fine % mapped(points(:, cells(:, e)), weight, position, jet)
       do q = 1, size(weight)
          fh = dot_product(x(global), jet(1, :, q))
          error = error + weight(q) * (f(position(:, q)) - fh)**2
       end do
    end do
    error = sqrt(error)

  end function projection_error

  !===================================================================!
  ! Returns a structured mesh of the unit segment, square or cube of n
  ! divisions per axis: its vertices numbered as the product of the
  ! chains of points along the axes, and its cells, the corners of
  ! each in the order of the reference cell; a square split into two
  ! triangles, a cube into the six tetrahedra about its diagonal
  !===================================================================!

  subroutine structured_mesh(kind, n, points, cells)

    integer              , intent(in)  :: kind, n
    real(dp), allocatable, intent(out) :: points(:,:)
    integer , allocatable, intent(out) :: cells(:,:)

    type(stored_directed_graph) :: chain
    type(product_graph)         :: square, cube
    integer, allocatable        :: corner(:)
    integer                     :: i, j, k, e, s, p(3), path(3, 6)

    chain = stored_directed_graph(n + 1, tails=[(i, i = 1, n)], heads=[(i, i = 2, n + 1)])
    select case (kind)
    case (CELL_SEGMENT)
       allocate(points(1, n + 1), cells(2, n))
       points(1, :) = [(real(i - 1, dp) / n, i = 1, n + 1)]
       cells = reshape([((i + j, j = 0, 1), i = 1, n)], [2, n])
    case (CELL_QUADRANGLE, CELL_TRIANGLE)
       square = product_graph(chain, chain)
       allocate(points(2, square % num_vertices()))
       do i = 1, n + 1
          do j = 1, n + 1
             points(:, square % vertex_of(i, j)) = [real(i - 1, dp), real(j - 1, dp)] / n
          end do
       end do
       allocate(cells(merge(4, 3, kind == CELL_QUADRANGLE), merge(1, 2, kind == CELL_QUADRANGLE) * n * n))
       e = 0
       do i = 1, n
          do j = 1, n
             corner = [square % vertex_of(i, j), square % vertex_of(i + 1, j), square % vertex_of(i + 1, j + 1), &
                  & square % vertex_of(i, j + 1)]
             if (kind == CELL_QUADRANGLE) then
                e = e + 1
                cells(:, e) = corner
             else
                cells(:, e + 1) = corner([1, 2, 4])
                cells(:, e + 2) = corner([3, 4, 2])
                e = e + 2
             end if
          end do
       end do
    case (CELL_HEXAHEDRON, CELL_TETRAHEDRON)
       square = product_graph(chain, chain)
       cube   = product_graph(square, chain)
       allocate(points(3, cube % num_vertices()))
       do i = 1, n + 1
          do j = 1, n + 1
             do k = 1, n + 1
                points(:, cube % vertex_of(square % vertex_of(i, j), k)) = [real(i - 1, dp), real(j - 1, dp), &
                     & real(k - 1, dp)] / n
             end do
          end do
       end do
       path = reshape([1, 2, 3, 1, 3, 2, 2, 1, 3, 2, 3, 1, 3, 1, 2, 3, 2, 1], [3, 6])
       allocate(cells(merge(8, 4, kind == CELL_HEXAHEDRON), merge(1, 6, kind == CELL_HEXAHEDRON) * n**3))
       e = 0
       do i = 1, n
          do j = 1, n
             do k = 1, n
                if (kind == CELL_HEXAHEDRON) then
                   e = e + 1
                   cells(:, e) = [at3(cube, square, i, j, k), at3(cube, square, i + 1, j, k), &
                        & at3(cube, square, i + 1, j + 1, k), at3(cube, square, i, j + 1, k), &
                        & at3(cube, square, i, j, k + 1), at3(cube, square, i + 1, j, k + 1), &
                        & at3(cube, square, i + 1, j + 1, k + 1), at3(cube, square, i, j + 1, k + 1)]
                else
                   ! the six paths from the cube's lowest corner to its
                   ! highest, one axis at a time: the tetrahedra of the
                   ! cube, conforming across cubes
                   do s = 1, 6
                      e = e + 1
                      p = [i, j, k]
                      cells(1, e) = at3(cube, square, p(1), p(2), p(3))
                      p(path(1, s)) = p(path(1, s)) + 1
                      cells(2, e) = at3(cube, square, p(1), p(2), p(3))
                      p(path(2, s)) = p(path(2, s)) + 1
                      cells(3, e) = at3(cube, square, p(1), p(2), p(3))
                      p(path(3, s)) = p(path(3, s)) + 1
                      cells(4, e) = at3(cube, square, p(1), p(2), p(3))
                   end do
                end if
             end do
          end do
       end do
    end select

  end subroutine structured_mesh

  !===================================================================!
  ! Returns the vertex of a cube's points at the indices (a, b, c)
  ! along its axes, the cube the product of a square and a chain
  !===================================================================!

  integer function at3(cube, square, a, b, c)
    type(product_graph), intent(in) :: cube, square
    integer            , intent(in) :: a, b, c
    at3 = cube % vertex_of(square % vertex_of(a, b), c)
  end function at3

  !===================================================================!
  ! The function projected, smooth on the unit box
  !===================================================================!

  real(dp) function f(x)
    real(dp), intent(in) :: x(:)
    f = sin(pi * x(1)) * exp(0.5_dp * x(1))
    if (size(x) > 1) f = f * cos(0.5_dp * pi * x(2))
    if (size(x) > 2) f = f * (1.0_dp + x(3)**2)
  end function f

  !===================================================================!
  ! Returns the derivative beta of the polynomial prod_a (x_a - s_a)^p
  ! of each power p, with s = (0.3, -0.2, 0.5), at x
  !===================================================================!

  real(dp) function polynomial_derivative(x, beta, p) result(v)
    real(dp), intent(in) :: x(:)
    integer , intent(in) :: beta(:), p
    real(dp)             :: s(3)
    integer              :: a, k
    s = [0.3_dp, -0.2_dp, 0.5_dp]
    v = 1.0_dp
    do a = 1, size(x)
       if (beta(a) > p) then
          v = 0.0_dp
          return
       end if
       do k = 0, beta(a) - 1
          v = v * real(p - k, dp)
       end do
       v = v * (x(a) - s(a))**(p - beta(a))
    end do
  end function polynomial_derivative

  !===================================================================!
  ! Returns every multi-index of d components each at most top, one
  ! column each
  !===================================================================!

  function multi_indices(d, top) result(beta)
    integer, intent(in)  :: d, top
    integer, allocatable :: beta(:,:)
    integer              :: k, r, a
    allocate(beta(d, (top + 1)**d))
    do k = 0, (top + 1)**d - 1
       r = k
       do a = d, 1, -1
          beta(a, k + 1) = mod(r, top + 1)
          r = r / (top + 1)
       end do
    end do
  end function multi_indices

  pure function unit(r, d) result(e)
    integer, intent(in) :: r, d
    integer             :: e(d)
    e    = 0
    e(r) = 1
  end function unit

  pure real(dp) function factorial(n)
    integer, intent(in) :: n
    integer             :: k
    factorial = 1.0_dp
    do k = 2, n
       factorial = factorial * real(k, dp)
    end do
  end function factorial

  pure real(dp) function determinant3(a, b, c)
    real(dp), intent(in) :: a(3), b(3), c(3)
    determinant3 = a(1) * (b(2) * c(3) - b(3) * c(2)) - a(2) * (b(1) * c(3) - b(3) * c(1)) &
         & + a(3) * (b(1) * c(2) - b(2) * c(1))
  end function determinant3

  function kind_name(kind) result(name)
    integer, intent(in)           :: kind
    character(len=:), allocatable :: name
    select case (kind)
    case (CELL_SEGMENT)
       name = 'segment'
    case (CELL_TRIANGLE)
       name = 'triangle'
    case (CELL_QUADRANGLE)
       name = 'quadrangle'
    case (CELL_TETRAHEDRON)
       name = 'tetrahedron'
    case default
       name = 'hexahedron'
    end select
  end function kind_name

  subroutine report(passes, label, nfail)
    logical         , intent(in)    :: passes
    character(len=*), intent(in)    :: label
    integer         , intent(inout) :: nfail
    if (passes) then
       write(*,'(1x,a,a)') "PASS : ", label
    else
       write(*,'(1x,a,a)') "FAIL : ", label
       nfail = nfail + 1
    end if
  end subroutine report

end program test_finite_element
