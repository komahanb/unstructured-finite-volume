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
!   own basis     on a distorted cell, mapped by the basis of the values
!                 at its vertices, the values and the lattice values of
!                 degrees 2 and 3 reproduce the linear functions with
!                 their slopes, and the weights sum to the cell's measure
!   second        on distorted quadrangles and hexahedra mapped by
!                 their vertices, and on triangles and tetrahedra, the
!                 values of degree 2 reproduce a quadratic with its
!                 gradient and its Hessian, through the Hessian of the
!                 map
!   curved        the measure of curved cells, their geometry the
!                 lattice values of degree g at the images of its
!                 nodes, converges at the order 2g, the measure's
!                 errors of the interpolation cancelling to it: an
!                 annulus, an arc in the plane, and a cylinder and a
!                 sphere in space, cells of a lower dimension than
!                 their space
!   composed      on a cell of the annulus mapped by its geometry of
!                 degree 3, each coordinate x_a through the map has the
!                 derivatives of x_a, its gradient e_a and every
!                 derivative of the orders 2 to 4 zero: the map's jet
!                 inverted and composed (composed_jets), which below the
!                 third order reproduces the chain rule's derivatives
!   tangential    on a cylinder the gradient of a linear function of
!                 space is its projection on the tangent plane, normal
!                 to the normal; on a plane tilted in space the Hessian
!                 of a quadratic is its projection on the plane
!   faces         the faces of each kind of cell, each a cell of one
!                 dimension lower: their measures sum to the measure of
!                 the reference cell's boundary, and on a cell of each
!                 kind under an affine map the divergence theorem holds,
!                 the integral of a derivative of a quadratic over the
!                 cell the sum over its faces of the quadratic times the
!                 outward normal (face_rule, conormal)
!   kinds         cells of different kinds meet conformingly: a
!                 triangle and a quadrangle along an edge, a
!                 tetrahedron and a prism and a prism and a hexahedron
!                 across a face, at degree 3; the pyramid's rational
!                 values across a face of a tetrahedron and of a
!                 hexahedron
!   splines       the B-splines of a knot vector are nonnegative and
!                 sum to one, are continuous with their derivatives to
!                 the order p - m across a knot of multiplicity m and
!                 jump in the next, and reproduce the polynomials of
!                 their degree; a NURBS quarter circle is the circle,
!                 an annulus has its area and a cylinder in space its;
!                 knots inserted and the degree raised leave a patch's
!                 geometry as it was, a curve discontinuous across a
!                 knot among them; on the annulus a linear function
!                 has its gradient and no Hessian through the rational
!                 basis, on its spans and at the Greville abscissae;
!                 and the L2 projection on it converges at the
!                 order p + 1 under h-refinement and k-refinement
!   numbering     the coefficients of a mesh numbered by their
!                 supports are (pN + 1)^d on a structured mesh of N
!                 divisions per axis, its vertices those of one vertex
!   continuity    two cells sharing an edge or a face, one set of
!                 coefficients of the two numbered by their supports:
!                 the vertex jets of order one agree with their slopes
!                 on it (C1), the lattice values with their values (C0)
!   projection    the L2 projection onto the elements of a mesh
!                 converges at the order p + 1, the degree p of the
!                 space along an axis
!   jet           a law's derivatives commute along several
!                 coordinates of space, D_x D_y u and D_y D_x u one
!                 component, q1xy; the jet form of D_x D_y (u_t u) at
!                 the jet of a polynomial is the polynomial's
!                 derivative, every component read in its place, and
!                 its partial in u_xy is u_t; the elements' tables list
!                 every derivative to a total order, and the vertex
!                 jets of an order the twist among them
!   intersections on the cube of hexahedra beside prisms, the values
!                 of degree 2 at its nodes, the quadrature of the edge
!                 where its faces x = 1 and y = 1 meet integrates a
!                 quadratic along it, and its corner (1, 1, 1) reads
!                 the quadratic's value there (face_quadrature of the
!                 codimension two and three); on a spline patch of the
!                 cube of degree 2 the same of a linear function
!   rows          on the corners of the square of 8 quadrangles a
!                 side, the finite differences of orders 2 and 4 fit
!                 u_xy and u_xyy exact on the polynomials of the fit's
!                 degree at every point, the corners among them; the
!                 product of the finite volumes' rows along each axis,
!                 a derivative along several, is the rows applied in
!                 turn; on the square of 32 a side the second
!                 derivative of the order 4, and its rows of Hermite
!                 reading the slope on x = 1, are exact on degree 4
!   joined        two patches sharing a face share its control points;
!                 the joined basis sums to one, reproduces a linear
!                 function, and a face of the region made of a face of
!                 each integrates it, its corner reads it
!   smooth join   two bilinear patches of degree 3 joined C1 across a
!                 skewed face: any coefficients of the region give one
!                 gradient on both sides of it, and the joined space
!                 holds a cubic
!   bell          Bell's triangle reproduces a quartic with its
!                 derivatives to the order three from its 2-jets at
!                 the vertices, and any 2-jets give one value and one
!                 gradient on both sides of an edge two cells share, C1;
!                 the vertex jets of the order four on triangles, of
!                 degree 9, reproduce a polynomial of degree 7 with its
!                 derivatives to the order four, and any 4-jets give
!                 one value and one jet to the second order on both
!                 sides of an edge, C2
!
! The vertices of a structured mesh are numbered as the product of the
! chains of points along its axes, and the coefficients of a mesh by
! their supports (numbered).
!=====================================================================!

program test_finite_element

  use util_precision             , only : dp
  use util_factorisation         , only : dense_factorisation
  use view_directed_stored       , only : stored_directed_graph
  use view_directed_product      , only : product_graph
  use operation_reference_element, only : reference_element, quadrature_rule, element_table, numbered_cells, &
       & conormal, CELL_SEGMENT, CELL_TRIANGLE, CELL_QUADRANGLE, CELL_TETRAHEDRON, CELL_HEXAHEDRON, CELL_PRISM, &
       & CELL_PYRAMID, composed_jets, taylor_indices, factorial_of, triangle_jet_basis
  use operation_spline           , only : knot_vector, spline_patch, joined_points, smooth_points
  use operation_expression       , only : expression, unknown, component, component_along, component_of, derivative
  use operation_expression       , only : jet_form, total_derivative, partial_in_component, operator(*), operator(-)
  use view_expression            , only : expression_view
  use operation_derivative_approximation, only : jet_indices
  use view_mesh                  , only : mesh, values_of
  use view_mesh_builder          , only : mesh_from_gmsh, mesh_of_corners, mesh_of_nodes
  use operation_finite_element   , only : finite_element
  use operation_isogeometric     , only : isogeometric
  use view_mesh_builder          , only : mesh_of_patch, mesh_of_patches
  use operation_derivative_approximation, only : element_quadrature
  use operation_stencil          , only : stencil
  use operation_finite_difference, only : finite_difference
  use operation_finite_volume    , only : finite_volume

  implicit none

  real(dp), parameter :: pi = 4.0_dp * atan(1.0_dp)
  integer :: nfail

  nfail = 0

  write(*,'(1x,a)') "============================================="
  write(*,'(1x,a)') "element laws"
  write(*,'(1x,a)') "============================================="

  call check_quadrature(nfail)
  call check_jet(nfail)
  call check_rows(nfail)
  call check_intersections(nfail)
  call check_joined(nfail)
  call check_smooth_join(nfail)
  call check_triangle_jets(1, nfail)
  call check_triangle_jets(2, nfail)
  ! the vertex jets
  call check_element(reference_element(CELL_SEGMENT, 0), nfail)
  call check_element(reference_element(CELL_SEGMENT, 1), nfail)
  call check_element(reference_element(CELL_SEGMENT, 2), nfail)
  call check_element(reference_element(CELL_SEGMENT, 3), nfail)
  call check_element(reference_element(CELL_TRIANGLE, 0), nfail)
  call check_element(reference_element(CELL_QUADRANGLE, 0), nfail)
  call check_element(reference_element(CELL_QUADRANGLE, 1), nfail)
  call check_element(reference_element(CELL_QUADRANGLE, 2), nfail)
  call check_element(reference_element(CELL_TETRAHEDRON, 0), nfail)
  call check_element(reference_element(CELL_HEXAHEDRON, 0), nfail)
  call check_element(reference_element(CELL_HEXAHEDRON, 1), nfail)
  ! the lattice values
  call check_element(reference_element(CELL_SEGMENT, 0, degree=2), nfail)
  call check_element(reference_element(CELL_SEGMENT, 0, degree=4), nfail)
  call check_element(reference_element(CELL_TRIANGLE, 0, degree=2), nfail)
  call check_element(reference_element(CELL_TRIANGLE, 0, degree=3), nfail)
  call check_element(reference_element(CELL_QUADRANGLE, 0, degree=2), nfail)
  call check_element(reference_element(CELL_QUADRANGLE, 0, degree=3), nfail)
  call check_element(reference_element(CELL_TETRAHEDRON, 0, degree=2), nfail)
  call check_element(reference_element(CELL_TETRAHEDRON, 0, degree=3), nfail)
  call check_element(reference_element(CELL_HEXAHEDRON, 0, degree=2), nfail)
  call check_element(reference_element(CELL_PRISM, 0), nfail)
  call check_element(reference_element(CELL_PRISM, 0, degree=2), nfail)
  call check_element(reference_element(CELL_PRISM, 0, degree=3), nfail)
  call check_element(reference_element(CELL_PYRAMID, 0), nfail)
  call check_element(reference_element(CELL_PYRAMID, 0, degree=2), nfail)
  call check_element(reference_element(CELL_PYRAMID, 0, degree=3), nfail)
  call check_element(reference_element(CELL_TETRAHEDRON, 0, degree=4), nfail)
  call check_scaling(CELL_SEGMENT, 1, nfail)
  call check_scaling(CELL_QUADRANGLE, 1, nfail)
  call check_scaling(CELL_HEXAHEDRON, 1, nfail)
  call check_own_basis(nfail)
  call check_second(nfail)
  call check_curved(nfail)
  call check_composed(nfail)
  call check_tangential(nfail)
  call check_numbering(nfail)
  call check_continuity(nfail)
  call check_kinds(nfail)
  call check_projection(reference_element(CELL_SEGMENT, 1), [4, 8, 16], nfail)
  call check_projection(reference_element(CELL_SEGMENT, 2), [2, 4, 8], nfail)
  call check_projection(reference_element(CELL_QUADRANGLE, 0), [4, 8, 16], nfail)
  call check_projection(reference_element(CELL_QUADRANGLE, 1), [4, 8, 16], nfail)
  call check_projection(reference_element(CELL_TRIANGLE, 0), [4, 8, 16], nfail)
  call check_projection(reference_element(CELL_HEXAHEDRON, 0), [2, 4, 8], nfail)
  call check_projection(reference_element(CELL_TETRAHEDRON, 0), [2, 4, 8], nfail)
  call check_projection(reference_element(CELL_SEGMENT, 0, degree=4), [4, 8, 16], nfail)
  call check_projection(reference_element(CELL_TRIANGLE, 0, degree=2), [4, 8, 16], nfail)
  call check_projection(reference_element(CELL_QUADRANGLE, 0, degree=3), [2, 4, 8], nfail)
  call check_projection(reference_element(CELL_TETRAHEDRON, 0, degree=2), [4, 7], nfail)
  call check_projection(reference_element(CELL_HEXAHEDRON, 0, degree=2), [4, 7], nfail)
  call check_projection(reference_element(CELL_PRISM, 0), [4, 8], nfail)
  call check_projection(reference_element(CELL_PRISM, 0, degree=2), [4, 7], nfail)
  call check_projection(reference_element(CELL_PYRAMID, 0), [4, 8], nfail)
  call check_projection(reference_element(CELL_PYRAMID, 0, degree=2), [4, 7], nfail)
  call check_mixed_projection(nfail)
  call check_faces(nfail)
  call check_splines(nfail)

  if (nfail == 0) then
     write(*,'(1x,a)') "ALL PROPOSITIONS ARE TRUE"
  else
     write(*,'(1x,i0,a)') nfail, " PROPOSITION(S) FAILED"
     error stop 1
  end if

contains

  !===================================================================!
  ! The jet along several coordinates: t the first, x and y after it.
  ! D_x D_y u and D_y D_x u are one leaf, u_xy; the jet form of
  ! D_x D_y (u_t u), u_txy u + u_tx u_y + u_ty u_x + u_t u_xy, read at
  ! the jet of p(t, x, y), a polynomial of degree one along each, is
  ! (p_t p)_xy, formed here from the product's own coefficients; and the
  ! tables of the elements' derivatives and coefficients
  !===================================================================!

  subroutine check_jet(nfail)

    integer, intent(inout) :: nfail

    type(expression)      :: u, uxy, uyx, law, partial
    type(expression_view) :: views(3)
    real(dp)              :: p(0:1, 0:1, 0:1), pt(0:1, 0:1, 0:1), product(0:2, 0:2, 0:2), point(3)
    real(dp), allocatable :: q(:), g(:)
    real(dp)              :: value, exact, slope
    integer               :: a, b, c, i, j, k
    logical               :: commute

    u   = unknown()
    uxy = total_derivative(component_along(u, 2, 1), 3)
    uyx = total_derivative(component_along(u, 3, 1), 2)
    law = uxy - uyx
    allocate(q(0:law % num_components() - 1), g(0:law % num_components() - 1))
    q = [(0.3_dp * real(i, dp) - 0.1_dp, i = 0, size(q) - 1)]
    call law % gradient_at(q, [0.0_dp], value, g)
    views = [expression_view(uxy), expression_view(uyx), expression_view(component_of(u, [0, 1, 2]))]
    commute = views(1) % formula() == 'q1xy' .and. views(2) % formula() == 'q1xy' .and. views(3) % formula() == 'q1xyy' &
         & .and. value == 0.0_dp .and. all(g == 0.0_dp) .and. law % num_components() == 4
    call report(commute, "jet: D_x D_y u and D_y D_x u are one component, q1xy", nfail)

    ! p = sum of p(a, b, c) t^a x^b y^c, its t-derivative, and the
    ! product p_t p
    do a = 0, 1
       do b = 0, 1
          do c = 0, 1
             p(a, b, c) = 0.4_dp + 0.3_dp * a - 0.7_dp * b + 0.2_dp * c + 0.5_dp * a * b * c - 0.6_dp * b * c
          end do
       end do
    end do
    pt = 0.0_dp
    pt(0, :, :) = p(1, :, :)
    product = 0.0_dp
    do a = 0, 1
       do b = 0, 1
          do c = 0, 1
             do i = 0, 1
                do j = 0, 1
                   do k = 0, 1
                      product(a + i, b + j, c + k) = product(a + i, b + j, c + k) + pt(a, b, c) * p(i, j, k)
                   end do
                end do
             end do
          end do
       end do
    end do
    point = [0.3_dp, -0.4_dp, 0.8_dp]
    law = jet_form(derivative(derivative(component(u, 1) * u, 2, 1), 3, 1))
    deallocate(q, g)
    allocate(q(0:law % num_components() - 1), g(0:law % num_components() - 1), source=0.0_dp)
    do a = 0, 1
       do b = 0, 1
          do c = 0, 1
             q(law % indexed_at([a, b, c])) = derivative_at(p, [a, b, c], point)
          end do
       end do
    end do
    call law % gradient_at(q, [0.0_dp], value, g)
    exact = 0.0_dp
    do a = 0, 2
       do b = 1, 2
          do c = 1, 2
             exact = exact + product(a, b, c) * real(b * c, dp) * point(1)**a * point(2)**(b - 1) * point(3)**(c - 1)
          end do
       end do
    end do
    partial = partial_in_component(law, 1, [0, 1, 1])
    call partial % gradient_at(q, [0.0_dp], slope, g)
    call report(law % num_components() == 8 .and. abs(value - exact) < 1.0e-14_dp &
         & .and. abs(slope - derivative_at(p, [1, 0, 0], point)) < 1.0e-15_dp, &
         & "jet: the jet form of D_x D_y (u_t u) at a polynomial's jet is its derivative, its partial in u_xy u_t", &
         & nfail)

    call report(all(reshape(jet_indices(2, 2, 2), [12]) == [0, 0, 1, 0, 2, 0, 0, 1, 0, 2, 1, 1]) &
         & .and. all(reshape(jet_indices(2, 2, 1), [8]) == [0, 0, 1, 0, 0, 1, 1, 1]) &
         & .and. size(jet_indices(3, 3, 1), 2) == 8 .and. size(jet_indices(3, 4, 4), 2) == 35, &
         & "jet: every derivative to a total order, and the vertex jets of order one with the twist", nfail)

  end subroutine check_jet

  !===================================================================!
  ! The rows of a derivative along several axes. On the corners of
  ! square_q8.msh the finite differences of the order p fit D_xy, and
  ! D_xyy at the order 4, from the full form of the degree p, exact on
  ! x^a y^b, a + b <= p, at every point, whatever its neighbourhood; on
  ! its cells the finite volumes, which form no derivative along
  ! several axes themselves, give D_xy as the product of their rows
  ! along x and along y, the same numbers as the rows along y applied
  ! and then those along x. On the corners of square_q32.msh the second
  ! derivative along x of the order 4 is exact on the polynomials of
  ! degree 4, and so are its rows of Hermite at the points of x = 1,
  ! the slope there a datum (datum_rows).
  !===================================================================!

  subroutine check_rows(nfail)

    integer, intent(inout) :: nfail

    type(mesh)              :: square, corners
    type(finite_difference) :: differences
    type(finite_volume)     :: volumes
    type(stencil)           :: rows, hermite
    real(dp), allocatable   :: centre(:), f(:), d(:), turn(:), datum(:)
    integer , allocatable   :: face(:)
    real(dp)                :: misfit
    integer                 :: p, a, b, k, i, nv
    integer                 :: index(2, 2)

    square  = mesh_from_gmsh('square_q8.msh')
    corners = mesh_of_corners(square)
    call values_of(corners % cell_centres, centre)
    nv = corners % num_vertices()
    index = reshape([1, 1, 1, 2], [2, 2])
    misfit = 0.0_dp
    do p = 2, 4, 2
       differences = finite_difference(order=p)
       do k = 1, merge(1, 2, p == 2)
          rows = differences % index_rows(corners, index(:, k))
          do a = 0, p
             do b = 0, p - a
                f = [(centre(2 * i - 1)**a * centre(2 * i)**b, i = 1, nv)]
                d = applied(rows, f)
                do i = 1, nv
                   misfit = max(misfit, abs(d(i) - monomial_derivative(a, index(1, k)) * monomial_derivative(b, &
                        & index(2, k)) * centre(2 * i - 1)**max(a - index(1, k), 0) &
                        & * centre(2 * i)**max(b - index(2, k), 0)))
                end do
             end do
          end do
       end do
    end do
    call report(misfit < 1.0e-9_dp, "rows: the finite differences fit D_xy and D_xyy exact on the polynomials of &
         &their degree at every point", nfail)

    ! on the corners of square_q32.msh, where the members' values span
    ! h^0 to h^4, the second derivative along x of the order 4 and its
    ! rows of Hermite at the points of x = 1, the slope there a datum
    square  = mesh_from_gmsh('square_q32.msh')
    corners = mesh_of_corners(square)
    call values_of(corners % cell_centres, centre)
    nv = corners % num_vertices()
    differences = finite_difference(order=4)
    rows = differences % derivative_rows(corners, 1, 2)
    face = pack([(i, i = 1, nv)], [(abs(centre(2 * i - 1) - 1.0_dp) < 1.0e-9_dp, i = 1, nv)])
    hermite = differences % datum_rows(corners, 1, 2, [1, 0], face, datum)
    misfit = 0.0_dp
    do a = 0, 4
       do b = 0, 4 - a
          f = [(centre(2 * i - 1)**a * centre(2 * i)**b, i = 1, nv)]
          d = applied(rows, f)
          do i = 1, nv
             misfit = max(misfit, abs(d(i) - monomial_derivative(a, 2) * centre(2 * i - 1)**max(a - 2, 0) &
                  & * centre(2 * i)**b))
          end do
          d = applied(hermite, f)
          do k = 1, size(face)
             i = face(k)
             misfit = max(misfit, abs(d(i) + datum(k) * monomial_derivative(a, 1) * centre(2 * i - 1)**max(a - 1, 0) &
                  & * centre(2 * i)**b - monomial_derivative(a, 2) * centre(2 * i - 1)**max(a - 2, 0) * centre(2 * i)**b))
          end do
       end do
    end do
    call report(misfit < 1.0e-7_dp, "rows: on the square of 32 a side the second derivative of the order 4, and its &
         &rows of Hermite reading the slope on x = 1, are exact on the polynomials of degree 4", nfail)

    volumes = finite_volume(order=2)
    call values_of(square % cell_centres, centre)
    nv = square % num_vertices()
    f = [(sin(1.3_dp * centre(2 * i - 1)) * cos(0.7_dp * centre(2 * i)), i = 1, nv)]
    d = applied(volumes % index_rows(square, [1, 1]), f)
    turn = applied(volumes % derivative_rows(square, 1, 1), applied(volumes % derivative_rows(square, 2, 1), f))
    call report(maxval(abs(d - turn)) < 1.0e-12_dp * maxval(abs(turn)), "rows: the product of the rows along each &
         &axis is the rows applied in turn", nfail)

  end subroutine check_rows

  !===================================================================!
  ! Checks the vertex jets of the order r on a triangle, (0, 0),
  ! (1, 0.2), (0.3, 0.9): the coefficients at the vertices of a
  ! polynomial of degree 3r + 1, every derivative to the total order 2r,
  ! give back the polynomial with its derivatives to the order 2r + 1 at
  ! five points inside, to 1e-10 of the largest of them; and with the
  ! triangle (1, 0.2), (1.1, 1), (0.3, 0.9) beside it, any jets at the
  ! four vertices give one value and one jet to the order r on both
  ! sides of the edge they share, C^r: Bell's at r = 1 on a quartic,
  ! C1, the element of degree 9 at r = 2 on a polynomial of degree 7, C2
  !===================================================================!

  subroutine check_triangle_jets(r, nfail)

    integer, intent(in)    :: r
    integer, intent(inout) :: nfail

    integer , allocatable :: alpha(:,:), beta(:,:), slopes(:,:)
    real(dp), allocatable :: jet(:,:,:,:), other_jet(:,:,:,:), c(:,:)
    real(dp)              :: corner(2, 3), other(2, 3), points(2, 5), edge(2, 4), reproduced, joined, value, largest
    integer               :: i, k, b, q
    character(len=250)    :: label

    alpha  = jet_indices(2, 2 * r, 2 * r)
    beta   = jet_indices(2, 2 * r + 1, 2 * r + 1)
    corner = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.2_dp, 0.3_dp, 0.9_dp], [2, 3])
    do q = 1, 5
       points(:, q) = (real(q, dp) * corner(:, 1) + 2.0_dp * corner(:, 2) + real(6 - q, dp) * corner(:, 3)) / 8.0_dp
    end do
    jet = triangle_jet_basis(corner, r, alpha, beta, points)
    allocate(c(size(alpha, 2), 4))
    do i = 1, 3
       do k = 1, size(alpha, 2)
          c(k, i) = within(r, alpha(:, k), corner(:, i))
       end do
    end do
    reproduced = 0.0_dp
    largest    = 0.0_dp
    do q = 1, 5
       do b = 1, size(beta, 2)
          value = sum([((jet(b, k, i, q) * c(k, i), k = 1, size(alpha, 2)), i = 1, 3)])
          reproduced = max(reproduced, abs(value - within(r, beta(:, b), points(:, q))))
          largest    = max(largest, abs(within(r, beta(:, b), points(:, q))))
       end do
    end do
    ! the triangle beside it over the edge from (1, 0.2) to (0.3, 0.9),
    ! its vertices 2, 4 and 3 of the four
    other = reshape([1.0_dp, 0.2_dp, 1.1_dp, 1.0_dp, 0.3_dp, 0.9_dp], [2, 3])
    do q = 1, 4
       edge(:, q) = corner(:, 2) + real(q, dp) / 5.0_dp * (corner(:, 3) - corner(:, 2))
    end do
    do i = 1, 4
       do k = 1, size(alpha, 2)
          c(k, i) = sin(1.7_dp * real(i, dp) + 0.9_dp * real(k, dp))
       end do
    end do
    slopes    = jet_indices(2, r, r)
    jet       = triangle_jet_basis(corner, r, alpha, slopes, edge)
    other_jet = triangle_jet_basis(other, r, alpha, slopes, edge)
    joined = 0.0_dp
    do q = 1, 4
       ! the value and the derivatives to the order r
       do b = 1, size(slopes, 2)
          value  = sum([((jet(b, k, i, q) * c(k, i), k = 1, size(alpha, 2)), i = 1, 3)])
          value  = value - sum([(other_jet(b, k, 1, q) * c(k, 2) + other_jet(b, k, 2, q) * c(k, 4) &
               & + other_jet(b, k, 3, q) * c(k, 3), k = 1, size(alpha, 2))])
          joined = max(joined, abs(value))
       end do
    end do
    if (r == 1) then
       label = "bell: the basis reproduces a quartic with its derivatives to the order three, and any 2-jets give &
            &one value and gradient on both sides of an edge"
    else
       label = "triangle jets: the vertex jets of the order four reproduce a polynomial of degree 7 with its &
            &derivatives to the order five, and any 4-jets give one jet to the order two on both sides of an edge"
    end if
    call report(reproduced < 1.0e-10_dp * largest .and. joined < 1.0e-10_dp, trim(label), nfail)

  end subroutine check_triangle_jets

  !===================================================================!
  ! Returns the derivative d at x of the polynomial of check_triangle_
  ! jets of the order r: at r = 1 the quartic
  ! q = 1 + x - 2 y + x y - 3 x^2 y^2 + 2 x^4 + x y^3, at r = 2 that
  ! quartic and x^5 y^2 - 2 x^3 y^4 + y^7 / 2, of degree 7
  !===================================================================!

  real(dp) function within(r, d, x)

    integer , intent(in) :: r, d(:)
    real(dp), intent(in) :: x(:)

    real(dp), parameter :: terms(3, 10) = reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, &
         & -2.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp, -3.0_dp, 2.0_dp, 2.0_dp, 2.0_dp, 4.0_dp, 0.0_dp, &
         & 1.0_dp, 1.0_dp, 3.0_dp, 1.0_dp, 5.0_dp, 2.0_dp, -2.0_dp, 3.0_dp, 4.0_dp, 0.5_dp, 0.0_dp, 7.0_dp], [3, 10])
    integer  :: j, a(2), f
    real(dp) :: term

    within = 0.0_dp
    do j = 1, merge(7, 10, r == 1)
       a = nint(terms(2:3, j))
       if (any(d(1:2) > a)) cycle
       term = terms(1, j)
       do f = 0, d(1) - 1
          term = term * real(a(1) - f, dp)
       end do
       do f = 0, d(2) - 1
          term = term * real(a(2) - f, dp)
       end do
       within = within + term * x(1)**(a(1) - d(1)) * x(2)**(a(2) - d(2))
    end do

  end function within

  !===================================================================!
  ! Two patches joined: the unit square as [0, 1/2] x [0, 1] and
  ! [1/2, 1] x [0, 1], of degree 2 and two spans a side each, the
  ! control points at their Greville abscissae, share the 4 points of
  ! the face x = 1/2, 28 points in all; the joined basis sums to one at
  ! every quadrature point of the spans and reproduces q = 1 + x + 2 y
  ! from its values at the control points; the face y = 0, a face of
  ! each patch, integrates q to 3/2, and the corner (1, 0) reads 2
  !===================================================================!

  subroutine check_joined(nfail)

    integer, intent(inout) :: nfail

    type(spline_patch)       :: patches(2)
    type(knot_vector)        :: axis(2)
    type(isogeometric)       :: splines
    type(mesh)               :: nodes
    type(element_quadrature) :: set, sites
    real(dp), allocatable    :: q(:), gx(:), gy(:), point(:,:), place(:,:)
    integer , allocatable    :: global(:,:), on(:)
    real(dp)                 :: unity, linear, face, corner, value, x(2)
    integer                  :: b, i, j, e, k, s, p, mx, my

    axis(2) = knot_vector(2, [0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 1.0_dp, 1.0_dp])
    gy = axis(2) % greville()
    my = size(gy)
    do b = 1, 2
       axis(1) = knot_vector(2, 0.5_dp * (b - 1) + [0.0_dp, 0.0_dp, 0.0_dp, 0.25_dp, 0.5_dp, 0.5_dp, 0.5_dp])
       gx = axis(1) % greville()
       mx = size(gx)
       allocate(point(2, mx * my))
       do i = 1, mx
          do j = 1, my
             point(:, (i - 1) * my + j) = [gx(i), gy(j)]
          end do
       end do
       patches(b) = spline_patch(axis, point)
       deallocate(point)
    end do
    global  = joined_points(patches)
    splines = isogeometric(patches)
    nodes   = mesh_of_patches(patches)
    allocate(q(maxval(global)), place(2, maxval(global)))
    do b = 1, 2
       do i = 1, patches(b) % num_points()
          place(:, global(i, b)) = patches(b) % point(:, i)
          q(global(i, b)) = 1.0_dp + patches(b) % point(1, i) + 2.0_dp * patches(b) % point(2, i)
       end do
    end do
    set    = splines % elements(nodes, 0, 1)
    unity  = 0.0_dp
    linear = 0.0_dp
    do e = 1, set % num_cells()
       do k = 1, set % num_quadrature_points()
          value  = sum(set % basis(0, 0, :, k, e) * q(set % node(:, e)))
          x      = set % position(:, k, e)
          unity  = max(unity, abs(sum(set % basis(0, 0, :, k, e)) - 1.0_dp))
          linear = max(linear, abs(value - (1.0_dp + x(1) + 2.0_dp * x(2))))
       end do
    end do
    on    = pack([(p, p = 1, size(q))], [(abs(place(2, p)) < 1.0e-12_dp, p = 1, size(q))])
    sites = splines % face_quadrature(nodes, on, 0, 1)
    face  = 0.0_dp
    do s = 1, sites % num_cells()
       face = face + sites % weight(1, s) * sum(sites % basis(0, 0, :, 1, s) * q(sites % node(:, s)))
    end do
    on     = pack(on, [(abs(place(1, on(p)) - 1.0_dp) < 1.0e-12_dp, p = 1, size(on))])
    sites  = splines % face_quadrature(nodes, on, 0, 1, codimension=2)
    corner = sum(sites % basis(0, 0, :, 1, 1) * q(sites % node(:, 1)))
    call report(maxval(global) == 28 .and. unity < 1.0e-12_dp .and. linear < 1.0e-12_dp .and. &
         & abs(face - 1.5_dp) < 1.0e-12_dp .and. abs(corner - 2.0_dp) < 1.0e-12_dp .and. sites % num_cells() == 1, &
         & "joined: two patches share the points of their face, 28 in all; the joined basis sums to one and &
         &reproduces a linear function, the face y = 0 of both integrates it, the corner reads it", nfail)

  end subroutine check_joined

  !===================================================================!
  ! The join C1 (smooth_points): two bilinear patches of degree 3, two
  ! spans along each parameter, each inner knot double, the first over
  ! (0, 0), (0.8, 0), (0, 1), (1.2, 1) and the second beside it to x = 2,
  ! their shared face skewed. Any coefficients of the region give one
  ! gradient on both sides of the shared face, at four points of it; and
  ! the cubic 1 + x - 2 y + x y^2 - x^3 / 2 + y^3, fitted by least
  ! squares at the images of 8 by 8 parameters of each patch, is the
  ! joined space's to 1e-10 of its largest value
  !===================================================================!

  subroutine check_smooth_join(nfail)

    integer, intent(inout) :: nfail

    type(spline_patch)        :: patches(2)
    type(knot_vector)         :: axis
    type(dense_factorisation) :: factors
    real(dp), allocatable     :: g(:), point(:,:), share(:), c(:), d(:), jet(:,:), slope(:,:), a(:,:), f(:), x(:)
    real(dp), allocatable     :: normal(:,:), right(:), fitted(:)
    integer , allocatable     :: global(:,:), first(:), dof(:), retained(:), local(:), beta(:,:)
    real(dp)                  :: corner(2, 4), jump, scale, residual, u(2)
    integer                   :: b, i, j, k, m, q, side, e

    axis = knot_vector(3, [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp])
    g = axis % greville()
    m = size(g)
    do b = 1, 2
       if (b == 1) then
          corner = reshape([0.0_dp, 0.0_dp, 0.8_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.2_dp, 1.0_dp], [2, 4])
       else
          corner = reshape([0.8_dp, 0.0_dp, 2.0_dp, 0.0_dp, 1.2_dp, 1.0_dp, 2.0_dp, 1.0_dp], [2, 4])
       end if
       allocate(point(2, m * m))
       do i = 1, m
          do j = 1, m
             point(:, (i - 1) * m + j) = (1.0_dp - g(i)) * (1.0_dp - g(j)) * corner(:, 1) &
                  & + g(i) * (1.0_dp - g(j)) * corner(:, 2) + (1.0_dp - g(i)) * g(j) * corner(:, 3) &
                  & + g(i) * g(j) * corner(:, 4)
          end do
       end do
       patches(b) = spline_patch([axis, axis], point)
       deallocate(point)
    end do
    global = joined_points(patches)
    call smooth_points(patches, global, 1, first, dof, share, retained)
    ! any coefficients: one gradient on both sides of the shared face
    d = [(sin(1.7_dp * real(j, dp) + 0.3_dp), j = 1, size(retained))]
    allocate(c(maxval(global)), source=0.0_dp)
    do k = 1, size(c)
       do e = first(k), first(k + 1) - 1
          c(k) = c(k) + share(e) * d(dof(e))
       end do
    end do
    beta = reshape([1, 0, 0, 1], [2, 2])
    jump  = 0.0_dp
    scale = 0.0_dp
    do q = 1, 4
       allocate(slope(2, 2), source=0.0_dp)
       do side = 1, 2
          u = [merge(1.0_dp, 0.0_dp, side == 1), 0.2_dp * real(q, dp) + 0.03_dp]
          call patches(side) % jets_at(u, beta, jet, local)
          do i = 1, size(local)
             slope(:, side) = slope(:, side) + c(global(local(i), side)) * jet(:, i)
          end do
       end do
       jump  = max(jump, maxval(abs(slope(:, 1) - slope(:, 2))))
       scale = max(scale, maxval(abs(slope)))
       deallocate(slope)
    end do
    ! the cubic, fitted by least squares
    allocate(a(0, size(retained)), f(0))
    allocate(right(size(retained)))
    do b = 1, 2
       do i = 1, 8
          do j = 1, 8
             u = [(real(i, dp) - 0.5_dp) / 8.0_dp, (real(j, dp) - 0.5_dp) / 8.0_dp]
             call patches(b) % jets_at(u, reshape([0, 0], [2, 1]), jet, local)
             x = patches(b) % position_at(u)
             right = 0.0_dp
             do k = 1, size(local)
                do e = first(global(local(k), b)), first(global(local(k), b) + 1) - 1
                   right(dof(e)) = right(dof(e)) + share(e) * jet(1, k)
                end do
             end do
             a = reshape([a, right], [size(retained), size(f) + 1])
             f = [f, 1.0_dp + x(1) - 2.0_dp * x(2) + x(1) * x(2)**2 - x(1)**3 / 2.0_dp + x(2)**3]
          end do
       end do
    end do
    normal = matmul(a, transpose(a))
    call factors % factorise(normal, 0.0_dp)
    call factors % substitute(matmul(a, f), fitted, transposed=.false.)
    residual = maxval(abs(matmul(fitted, a) - f)) / maxval(abs(f))
    call report(jump < 1.0e-10_dp * scale .and. residual < 1.0e-10_dp .and. size(retained) < maxval(global), &
         & "smooth join: two bilinear patches of degree 3 joined C1 across a skewed face, any coefficients give one &
         &gradient on both sides of it, and the joined space holds a cubic", nfail)

  end subroutine check_smooth_join

  !===================================================================!
  ! The quadrature of an intersection of faces of a region: on the
  ! nodes of degree 2 of the cube of hexahedra beside prisms
  ! (mixed_c2.msh), the edge x = 1, y = 1 at its rule integrates
  ! q = 1 + x y - 2 z + 3 x z^2, interpolated by the nodes, to
  ! 1 + 1 - 1 + 1 = 2, and the corner (1, 1, 1) reads its value 3.
  !===================================================================!

  subroutine check_intersections(nfail)

    integer, intent(inout) :: nfail

    type(mesh)               :: nodes
    type(finite_element)     :: method
    type(isogeometric)       :: splines
    type(element_quadrature) :: sites
    type(knot_vector)        :: axis
    type(spline_patch)       :: patch
    real(dp), allocatable    :: q(:), g(:), point(:,:)
    integer , allocatable    :: on(:)
    real(dp)                 :: edge, corner
    integer                  :: p, s, i, j, k, m
    logical                  :: patch_exact

    nodes  = mesh_of_nodes(mesh_from_gmsh('mixed_c2.msh'), 2)
    method = finite_element(degree=2)
    q  = [(1.0_dp + nodes % corners(1, p) * nodes % corners(2, p) - 2.0_dp * nodes % corners(3, p) &
         & + 3.0_dp * nodes % corners(1, p) * nodes % corners(3, p)**2, p = 1, nodes % num_vertices())]
    on = pack([(p, p = 1, nodes % num_vertices())], [(abs(nodes % corners(1, p) - 1.0_dp) < 1.0e-12_dp .and. &
         & abs(nodes % corners(2, p) - 1.0_dp) < 1.0e-12_dp, p = 1, nodes % num_vertices())])
    sites = method % face_quadrature(nodes, on, 0, 1, codimension=2)
    edge  = 0.0_dp
    do s = 1, sites % num_cells()
       do i = 1, sites % num_nodes()
          edge = edge + sites % weight(1, s) * sites % basis(0, 0, i, 1, s) * q(sites % node(i, s))
       end do
    end do
    on = pack(on, [(abs(nodes % corners(3, on(p)) - 1.0_dp) < 1.0e-12_dp, p = 1, size(on))])
    sites  = method % face_quadrature(nodes, on, 0, 1, codimension=3)
    corner = 0.0_dp
    do i = 1, sites % num_nodes()
       corner = corner + sites % weight(1, 1) * sites % basis(0, 0, i, 1, 1) * q(sites % node(i, 1))
    end do
    call report(abs(edge - 2.0_dp) < 1.0e-12_dp .and. abs(corner - 3.0_dp) < 1.0e-12_dp .and. sites % num_cells() == 1, &
         & "intersections: an edge of the cube integrates a quadratic along it, its corner reads its value", nfail)

    ! the patch of the cube of degree 2 on two spans a side, its control
    ! points at their Greville abscissae, and q = 1 + x + 2 y - z, the
    ! linear function its values there reproduce: the edge integrates it
    ! to 3.5 and the corner reads 3
    axis = knot_vector(2, [0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 1.0_dp, 1.0_dp])
    g    = axis % greville()
    m    = size(g)
    allocate(point(3, m**3))
    do i = 1, m
       do j = 1, m
          do k = 1, m
             point(:, ((i - 1) * m + j - 1) * m + k) = [g(i), g(j), g(k)]
          end do
       end do
    end do
    patch   = spline_patch([axis, axis, axis], point)
    splines = isogeometric(patch)
    nodes   = mesh_of_patch(patch)
    q  = [(1.0_dp + patch % point(1, p) + 2.0_dp * patch % point(2, p) - patch % point(3, p), p = 1, m**3)]
    on = pack([(p, p = 1, m**3)], [(abs(patch % point(1, p) - 1.0_dp) < 1.0e-12_dp .and. &
         & abs(patch % point(2, p) - 1.0_dp) < 1.0e-12_dp, p = 1, m**3)])
    sites = splines % face_quadrature(nodes, on, 0, 1, codimension=2)
    edge  = 0.0_dp
    do s = 1, sites % num_cells()
       do i = 1, sites % num_nodes()
          edge = edge + sites % weight(1, s) * sites % basis(0, 0, i, 1, s) * q(sites % node(i, s))
       end do
    end do
    on = pack(on, [(abs(patch % point(3, on(p)) - 1.0_dp) < 1.0e-12_dp, p = 1, size(on))])
    sites  = splines % face_quadrature(nodes, on, 0, 1, codimension=3)
    corner = 0.0_dp
    do i = 1, sites % num_nodes()
       corner = corner + sites % weight(1, 1) * sites % basis(0, 0, i, 1, 1) * q(sites % node(i, 1))
    end do
    patch_exact = abs(edge - 3.5_dp) < 1.0e-12_dp .and. abs(corner - 3.0_dp) < 1.0e-12_dp
    call report(patch_exact, "intersections: on a spline patch of the cube, an edge integrates a linear function, &
         &its corner reads its value", nfail)

  end subroutine check_intersections

  !===================================================================!
  ! Returns a stencil applied to values at the cells: y(head) +=
  ! w q(tail), its constants aside
  !===================================================================!

  function applied(rows, q) result(y)

    type(stencil), intent(in) :: rows
    real(dp)     , intent(in) :: q(:)
    real(dp), allocatable     :: y(:)

    real(dp), allocatable :: w(:)
    integer               :: e

    call rows % weights % real_vector(w)
    allocate(y(rows % pattern % num_vertices()), source=0.0_dp)
    do e = 1, rows % pattern % num_edges()
       y(rows % pattern % edge_head(e)) = y(rows % pattern % edge_head(e)) + w(e) * q(rows % pattern % edge_tail(e))
    end do

  end function applied

  !===================================================================!
  ! Returns the factor of the derivative of order k of x^a, a!/(a-k)!,
  ! zero for k above a
  !===================================================================!

  pure real(dp) function monomial_derivative(a, k) result(factor)

    integer, intent(in) :: a, k
    integer             :: m

    factor = 0.0_dp
    if (k > a) return
    factor = 1.0_dp
    do m = a - k + 1, a
       factor = factor * real(m, dp)
    end do

  end function monomial_derivative

  !===================================================================!
  ! Returns the derivative of the multi-index along t, x and y at a
  ! point of a polynomial of degree one along each
  !===================================================================!

  pure real(dp) function derivative_at(p, index, point) result(value)

    real(dp), intent(in) :: p(0:1, 0:1, 0:1), point(3)
    integer , intent(in) :: index(3)

    integer :: a, b, c

    value = 0.0_dp
    do a = index(1), 1
       do b = index(2), 1
          do c = index(3), 1
             value = value + p(a, b, c) * point(1)**(a - index(1)) * point(2)**(b - index(2)) * point(3)**(c - index(3))
          end do
       end do
    end do

  end function derivative_at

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

    misfit = 0.0_dp
    do n = 1, 4
       rule = quadrature_rule(CELL_PRISM, n)
       do a = 0, 2 * n - 2
          do b = 0, 2 * n - 2 - a
             do c = 0, 2 * n - 1
                sum_ = 0.0_dp
                do q = 1, rule % num_points()
                   sum_ = sum_ + rule % weight(q) * rule % point(1, q)**a * rule % point(2, q)**b &
                        & * rule % point(3, q)**c
                end do
                exact = factorial(a) * factorial(b) / factorial(a + b + 2) / real(c + 1, dp)
                misfit = max(misfit, abs(sum_ - exact))
             end do
          end do
       end do
    end do
    call report(misfit < 1.0e-14_dp, "quadrature: the prism, the triangle's times the segment's", nfail)

    misfit = 0.0_dp
    do n = 2, 4
       rule = quadrature_rule(CELL_PYRAMID, n)
       do a = 0, 2 * n - 3
          do b = 0, 2 * n - 3 - a
             do c = 0, 2 * n - 3 - a - b
                sum_ = 0.0_dp
                do q = 1, rule % num_points()
                   sum_ = sum_ + rule % weight(q) * rule % point(1, q)**a * rule % point(2, q)**b &
                        & * rule % point(3, q)**c
                end do
                exact = factorial(c) * factorial(a + b + 2) / factorial(a + b + c + 3) / real((a + 1) * (b + 1), dp)
                misfit = max(misfit, abs(sum_ - exact))
             end do
          end do
       end do
    end do
    call report(misfit < 1.0e-14_dp, "quadrature: the pyramid, the cube's collapsed, total degree 2n - 3", nfail)

  end subroutine check_quadrature

  !===================================================================!
  ! Duality, partition of unity and reproduction of one element
  !===================================================================!

  subroutine check_element(el, nfail)

    type(reference_element), intent(in)    :: el
    integer                , intent(inout) :: nfail

    type(quadrature_rule) :: rule
    real(dp), allocatable :: psi(:), dphi(:), coefficient(:), point(:)
    integer , allocatable :: beta(:,:)
    real(dp)              :: duality, partition, reproduction, value
    integer               :: c, k, q, m, b, d, r, top
    character(len=80)     :: name

    d    = el % dimension
    rule = quadrature_rule(el % kind, 4)
    name = element_name(el)

    ! duality
    duality = 0.0_dp
    do c = 1, el % num_coefficients()
       psi = el % jet(el % node(:, c), el % alpha(:, c))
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
    top  = el % degree_of_space()
    beta = multi_indices(d, top)
    allocate(dphi(el % shape % num_members()), coefficient(el % num_coefficients()))
    reproduction = 0.0_dp
    do m = 1, size(el % active)
       do c = 1, el % num_coefficients()
          call el % shape % derivatives(el % node(:, c), spread(0.0_dp, 1, d), el % alpha(:, c), dphi)
          coefficient(c) = dphi(el % active(m))
       end do
       do q = 1, rule % num_points()
          point = rule % point(:, q)
          do b = 1, size(beta, 2)
             ! P_p's derivatives above p vanish; on a simplex, and on a
             ! pyramid above degree one, whose rational basis grows as
             ! (1 - z)^-(n + 1) along its n-th derivative, they are not
             ! formed
             if ((el % simplex() .or. (el % kind == CELL_PYRAMID .and. el % degree > 1)) .and. sum(beta(:, b)) > top) cycle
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

    real(dp)           :: quadrangle(2, 4), triangle(2, 3), tetrahedron(3, 4), hexahedron(3, 8)
    real(dp)           :: misfit, area
    integer            :: degree
    character(len=120) :: line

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
    do degree = 1, 3
       misfit = linear_reproduced(CELL_QUADRANGLE, degree, quadrangle, area)
       write(line,'(a,i0,a)') 'own basis: a distorted quadrangle of degree ', degree, &
            & ', the linear functions with their slopes and its area'
       call report(misfit < 1.0e-12_dp, trim(line), nfail)
    end do

    area = 0.5_dp * abs((triangle(1, 2) - triangle(1, 1)) * (triangle(2, 3) - triangle(2, 1)) &
         & - (triangle(1, 3) - triangle(1, 1)) * (triangle(2, 2) - triangle(2, 1)))
    do degree = 1, 3
       misfit = linear_reproduced(CELL_TRIANGLE, degree, triangle, area)
       write(line,'(a,i0,a)') 'own basis: a triangle of degree ', degree, &
            & ', the linear functions with their slopes and its area'
       call report(misfit < 1.0e-12_dp, trim(line), nfail)
    end do

    area = abs(determinant3(tetrahedron(:, 2) - tetrahedron(:, 1), tetrahedron(:, 3) - tetrahedron(:, 1), &
         & tetrahedron(:, 4) - tetrahedron(:, 1))) / 6.0_dp
    do degree = 1, 3
       misfit = linear_reproduced(CELL_TETRAHEDRON, degree, tetrahedron, area)
       write(line,'(a,i0,a)') 'own basis: a tetrahedron of degree ', degree, &
            & ', the linear functions with their slopes and its volume'
       call report(misfit < 1.0e-12_dp, trim(line), nfail)
    end do

    do degree = 1, 3
       misfit = linear_reproduced(CELL_HEXAHEDRON, degree, hexahedron, -1.0_dp)
       write(line,'(a,i0,a)') 'own basis: a distorted hexahedron of degree ', degree, &
            & ', the linear functions with their slopes'
       call report(misfit < 1.0e-12_dp, trim(line), nfail)
    end do

  end subroutine check_own_basis

  !===================================================================!
  ! Returns the largest misfit of the linear function 1 + 2x - 3y (+ z)
  ! and its slopes on a cell of the values of a degree, mapped by the
  ! basis of the values at its vertices, each coefficient the function
  ! at its node's image, with the misfit of the weights' sum to the
  ! measure given, when it is not negative
  !===================================================================!

  real(dp) function linear_reproduced(kind, degree, corners, measure) result(misfit)

    integer , intent(in) :: kind, degree
    real(dp), intent(in) :: corners(:,:), measure

    type(reference_element) :: el, vertices
    type(element_table)     :: table
    real(dp), allocatable   :: weight(:), position(:,:), jet(:,:,:), coefficient(:), slope(:)
    integer , allocatable   :: beta(:,:)
    integer                 :: d, c, q, r

    el       = reference_element(kind, 0, degree=degree)
    vertices = reference_element(kind, 0)
    d  = el % dimension
    allocate(beta(d, d + 1), source=0)
    do r = 1, d
       beta(r, r + 1) = 1
    end do
    slope = [2.0_dp, -3.0_dp, 1.0_dp]
    slope = slope(1:d)
    table = el % tabulated(quadrature_rule(kind, degree + 2), beta)
    call table % mapped(corners, weight, position, jet)
    allocate(coefficient(el % num_coefficients()))
    do c = 1, el % num_coefficients()
       coefficient(c) = 1.0_dp + dot_product(slope, matmul(corners, vertices % jet(el % node(:, c), spread(0, 1, d))))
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
  ! Second derivatives: a quadratic of space with its gradient and its
  ! Hessian, by the values of degree 2 on a distorted cell mapped by its
  ! vertices
  !===================================================================!

  subroutine check_second(nfail)

    integer, intent(inout) :: nfail

    real(dp) :: quadrangle(2, 4), triangle(2, 3), tetrahedron(3, 4), hexahedron(3, 8)

    quadrangle  = reshape([0.0_dp, 0.0_dp, 2.0_dp, 0.3_dp, 1.7_dp, 1.9_dp, -0.2_dp, 1.4_dp], [2, 4])
    triangle    = reshape([0.1_dp, 0.2_dp, 1.9_dp, -0.3_dp, 0.6_dp, 1.5_dp], [2, 3])
    tetrahedron = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.2_dp, 0.1_dp, -0.2_dp, 0.3_dp, 0.9_dp, 0.1_dp, &
         & 0.2_dp, 0.3_dp, 1.4_dp], [3, 4])
    hexahedron  = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.1_dp, 0.0_dp, 1.1_dp, 1.0_dp, 0.1_dp, &
         & -0.1_dp, 0.9_dp, 0.0_dp, 0.0_dp, 0.1_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.1_dp, 1.2_dp, 1.1_dp, 0.9_dp, &
         & 0.1_dp, 1.0_dp, 1.0_dp], [3, 8])
    call report(quadratic_reproduced(CELL_QUADRANGLE, quadrangle) < 1.0e-11_dp, &
         & "second: a distorted quadrangle of degree 2, a quadratic with its gradient and Hessian", nfail)
    call report(quadratic_reproduced(CELL_TRIANGLE, triangle) < 1.0e-11_dp, &
         & "second: a triangle of degree 2, a quadratic with its gradient and Hessian", nfail)
    call report(quadratic_reproduced(CELL_TETRAHEDRON, tetrahedron) < 1.0e-11_dp, &
         & "second: a tetrahedron of degree 2, a quadratic with its gradient and Hessian", nfail)
    call report(quadratic_reproduced(CELL_HEXAHEDRON, hexahedron) < 1.0e-11_dp, &
         & "second: a distorted hexahedron of degree 2, a quadratic with its gradient and Hessian", nfail)

  end subroutine check_second

  !===================================================================!
  ! Returns the largest misfit of the quadratic 1/2 x^T A x + a . x + 1
  ! with its gradient and Hessian on a cell of the values of degree 2
  ! mapped by its vertices, each coefficient the quadratic at its
  ! node's image
  !===================================================================!

  real(dp) function quadratic_reproduced(kind, corners) result(misfit)

    integer , intent(in) :: kind
    real(dp), intent(in) :: corners(:,:)

    type(reference_element) :: el, vertices
    type(element_table)     :: table
    real(dp), allocatable   :: weight(:), position(:,:), jet(:,:,:), coefficient(:), x(:)
    integer , allocatable   :: beta(:,:)
    real(dp)                :: a(3, 3), slope(3), exact
    integer                 :: d, c, q, b, i, j

    el       = reference_element(kind, 0, degree=2)
    vertices = reference_element(kind, 0)
    d        = el % dimension
    a        = reshape([1.4_dp, -0.4_dp, 0.3_dp, -0.4_dp, 2.2_dp, 0.5_dp, 0.3_dp, 0.5_dp, -0.8_dp], [3, 3])
    slope    = [1.0_dp, -2.0_dp, 0.6_dp]
    beta     = multi_indices(d, 2)
    beta     = beta(:, pack([(b, b = 1, size(beta, 2))], sum(beta, dim=1) <= 2))
    table    = el % tabulated(quadrature_rule(kind, 4), beta)
    call table % mapped(corners, weight, position, jet)
    allocate(coefficient(el % num_coefficients()))
    do c = 1, el % num_coefficients()
       x = matmul(corners, vertices % jet(el % node(:, c), spread(0, 1, d)))
       coefficient(c) = quadratic(x, a(1:d, 1:d), slope(1:d))
    end do
    misfit = 0.0_dp
    do q = 1, size(weight)
       do b = 1, size(beta, 2)
          select case (sum(beta(:, b)))
          case (0)
             exact = quadratic(position(:, q), a(1:d, 1:d), slope(1:d))
          case (1)
             i = findloc(beta(:, b), 1, dim=1)
             exact = dot_product(a(i, 1:d), position(:, q)) + slope(i)
          case default
             i = findloc(beta(:, b) > 0, .true., dim=1)
             j = findloc(beta(:, b) > 0, .true., dim=1, back=.true.)
             exact = a(i, j)
          end select
          misfit = max(misfit, abs(dot_product(coefficient, jet(b, :, q)) - exact))
       end do
    end do

  end function quadratic_reproduced

  !===================================================================!
  ! Returns the quadratic 1/2 y^T a y + slope . y + 1
  !===================================================================!

  pure real(dp) function quadratic(y, a, slope)
    real(dp), intent(in) :: y(:), a(:,:), slope(:)
    quadratic = 0.5_dp * dot_product(y, matmul(a, y)) + dot_product(slope, y) + 1.0_dp
  end function quadratic

  !===================================================================!
  ! Curved cells: the measure of a curved region, its cells' geometry
  ! the lattice values of degree g at the images of its nodes,
  ! converging at the order 2g as the cells are divided
  !===================================================================!

  subroutine check_curved(nfail)

    integer, intent(inout) :: nfail

    character(len=8), parameter :: shapes(4) = [character(len=8) :: 'annulus', 'arc', 'cylinder', 'sphere']
    real(dp)           :: exact, error(3), rate
    integer            :: s, g, k
    character(len=160) :: line

    do s = 1, size(shapes)
       do g = 2, 3
          do k = 1, 3
             error(k) = abs(curved_measure(trim(shapes(s)), g, 2**k, exact) - exact)
          end do
          rate = log(error(2) / error(3)) / log(2.0_dp)
          write(line,'(a,a,a,i0,a,f5.2,a,i0,a,es8.1)') 'curved: the ', trim(shapes(s)), ' of degree ', g, &
               & ', its measure at the rate ', rate, ', expected ', 2 * g, ', error ', error(3)
          call report(abs(rate - real(2 * g, dp)) < 0.25_dp, trim(line), nfail)
       end do
    end do

  end subroutine check_curved

  !===================================================================!
  ! The derivatives of every order through a curved map: on the
  ! annulus's quarter as one cell of the values of degree 3, its
  ! geometry the same, the coordinates' own jets through the map are
  ! the identity's, to the fourth order; and the composition of the
  ! jets reproduces the chain rule's first and second derivatives.
  !===================================================================!

  subroutine check_composed(nfail)

    integer, intent(inout) :: nfail

    type(reference_element) :: el
    type(element_table)     :: table
    real(dp), allocatable   :: coordinates(:,:), weight(:), position(:,:), jet(:,:,:), u(:), taylor(:,:), low(:,:)
    integer , allocatable   :: beta(:,:), set(:,:)
    real(dp)                :: exact, misfit, agreement, expected
    integer                 :: c, q, b, a, k

    el    = reference_element(CELL_QUADRANGLE, 0, degree=3)
    beta  = taylor_indices(2, 4)
    table = el % tabulated(quadrature_rule(CELL_QUADRANGLE, 4), beta, geometry=el)
    allocate(coordinates(2, el % num_coefficients()))
    do c = 1, el % num_coefficients()
       u = el % node(:, c)
       coordinates(:, c) = image('annulus', u, exact)
    end do
    call table % mapped(coordinates, weight, position, jet)
    misfit = 0.0_dp
    do q = 1, size(weight)
       do b = 2, size(beta, 2)
          do a = 1, 2
             expected = merge(1.0_dp, 0.0_dp, sum(beta(:, b)) == 1 .and. beta(a, b) == 1)
             misfit = max(misfit, abs(dot_product(coordinates(a, :), jet(b, :, q)) - expected))
          end do
       end do
    end do
    ! the composition below the third order, against the chain rule
    set = taylor_indices(2, 2)
    allocate(taylor(size(set, 2), el % num_coefficients()), low(size(set, 2) - 1, el % num_coefficients()))
    agreement = 0.0_dp
    do q = 1, size(weight)
       do k = 1, size(set, 2)
          taylor(k, :) = el % jet(table % rule % point(:, q), set(:, k)) / factorial_of(set(:, k))
       end do
       call composed_jets(coordinates, taylor, taylor, set, set(:, 2:), low)
       agreement = max(agreement, maxval(abs(low - jet(2:size(set, 2), :, q))) / maxval(abs(jet(2:size(set, 2), :, q))))
    end do
    call report(misfit < 1.0e-10_dp .and. agreement < 1.0e-12_dp, "composed: through a curved map the coordinates have &
         &their own derivatives to the fourth order, and the composition is the chain rule below the third", nfail)

  end subroutine check_composed

  !===================================================================!
  ! Returns the measure of a curved region of n divisions per
  ! parametric axis, its cells' geometry the lattice values of degree
  ! g, and its exact measure: the annulus 1 < r < 2 of a quarter turn,
  ! the arc of radius 1.2 of a quarter turn, the cylinder of radius 1.3
  ! of a quarter turn and height 0.8, the sphere of radius 1.1 between
  ! the polar angles 0.3 and 1.2 and the azimuths 0 and 1
  !===================================================================!

  real(dp) function curved_measure(shape, g, n, exact) result(measure)

    character(len=*), intent(in)  :: shape
    integer         , intent(in)  :: g, n
    real(dp)        , intent(out) :: exact

    type(reference_element) :: el
    type(element_table)     :: table
    real(dp), allocatable   :: coordinates(:,:), weight(:), position(:,:), jet(:,:,:), u(:)
    integer , allocatable   :: beta(:,:)
    integer                 :: d, m, i, j, c

    d  = merge(1, 2, shape == 'arc')
    m  = merge(2, 3, shape == 'annulus' .or. shape == 'arc')
    el = reference_element(merge(CELL_SEGMENT, CELL_QUADRANGLE, d == 1), 0, degree=g)
    allocate(beta(m, 1), source=0)
    table = el % tabulated(quadrature_rule(el % kind, g + 3), beta, geometry=el)
    allocate(coordinates(m, el % num_coefficients()))
    measure = 0.0_dp
    do i = 1, n
       do j = 1, merge(1, n, d == 1)
          do c = 1, el % num_coefficients()
             u = el % node(:, c)
             u(1) = (real(i - 1, dp) + u(1)) / real(n, dp)
             if (d == 2) u(2) = (real(j - 1, dp) + u(2)) / real(n, dp)
             coordinates(:, c) = image(shape, u, exact)
          end do
          call table % mapped(coordinates, weight, position, jet)
          measure = measure + sum(weight)
       end do
    end do

  end function curved_measure

  !===================================================================!
  ! Returns the image of the parameters u of a curved region, and the
  ! region's exact measure
  !===================================================================!

  function image(shape, u, exact) result(x)
      character(len=*), intent(in)  :: shape
      real(dp)        , intent(in)  :: u(:)
      real(dp)        , intent(out) :: exact
      real(dp), allocatable         :: x(:)
      real(dp)                      :: r, angle, polar
      select case (shape)
      case ('annulus')
         r     = 1.0_dp + u(1)
         angle = 0.5_dp * pi * u(2)
         x     = [r * cos(angle), r * sin(angle)]
         exact = 0.75_dp * pi
      case ('arc')
         angle = 0.5_dp * pi * u(1)
         x     = [1.2_dp * cos(angle), 1.2_dp * sin(angle)]
         exact = 0.6_dp * pi
      case ('cylinder')
         angle = 0.5_dp * pi * u(1)
         x     = [1.3_dp * cos(angle), 1.3_dp * sin(angle), 0.8_dp * u(2)]
         exact = 1.3_dp * 0.5_dp * pi * 0.8_dp
      case default
         polar = 0.3_dp + 0.9_dp * u(1)
         angle = u(2)
         x     = 1.1_dp * [sin(polar) * cos(angle), sin(polar) * sin(angle), cos(polar)]
         exact = 1.1_dp**2 * (cos(0.3_dp) - cos(1.2_dp))
      end select
  end function image

  !===================================================================!
  ! Tangential derivatives on cells of a lower dimension than their
  ! space: on a cylinder of the values of degree 2 at their nodes'
  ! images, the gradient of a . x is J G^-1 J^T a, normal to the
  ! normal; on a plane tilted in space, the Hessian of a quadratic of
  ! space is its Hessian projected on the plane
  !===================================================================!

  subroutine check_tangential(nfail)

    integer, intent(inout) :: nfail

    type(reference_element) :: el
    type(element_table)     :: table
    real(dp), allocatable   :: coordinates(:,:), weight(:), position(:,:), jet(:,:,:), tangent(:,:,:), u(:)
    real(dp), allocatable   :: coefficient(:), gradient(:)
    integer , allocatable   :: beta(:,:)
    real(dp)                :: a(3), metric(2, 2), normal(3), projector(3, 3), hessian(3, 3), exact(3, 3), y(3)
    real(dp)                :: misfit, angle
    integer                 :: c, q, b, i, j

    el = reference_element(CELL_QUADRANGLE, 0, degree=2)
    a  = [0.7_dp, -1.1_dp, 0.4_dp]
    allocate(beta(3, 3), source=0)
    do i = 1, 3
       beta(i, i) = 1
    end do
    table = el % tabulated(quadrature_rule(CELL_QUADRANGLE, 4), beta, geometry=el)
    allocate(coordinates(3, el % num_coefficients()), coefficient(el % num_coefficients()))
    do c = 1, el % num_coefficients()
       u     = el % node(:, c)
       angle = 0.2_dp + 0.7_dp * u(1)
       coordinates(:, c) = [1.3_dp * cos(angle), 1.3_dp * sin(angle), 0.8_dp * u(2)]
       coefficient(c)    = dot_product(a, coordinates(:, c))
    end do
    call table % mapped(coordinates, weight, position, jet, tangent=tangent)
    misfit = 0.0_dp
    do q = 1, size(weight)
       gradient = [(dot_product(coefficient, jet(i, :, q)), i = 1, 3)]
       metric   = matmul(transpose(tangent(:, :, q)), tangent(:, :, q))
       metric   = reshape([metric(2, 2), -metric(2, 1), -metric(1, 2), metric(1, 1)], [2, 2]) &
            &   / (metric(1, 1) * metric(2, 2) - metric(1, 2) * metric(2, 1))
       normal   = cross(tangent(:, 1, q), tangent(:, 2, q))
       misfit   = max(misfit, maxval(abs(gradient - matmul(tangent(:, :, q), matmul(metric, &
            &      matmul(transpose(tangent(:, :, q)), a))))), abs(dot_product(gradient, normal)))
    end do
    call report(misfit < 1.0e-12_dp, "tangential: on a cylinder, the gradient of a . x its projection on the &
         &tangent plane, normal to the normal", nfail)

    ! a plane tilted in space, the quadratic 1/2 x^T A x
    deallocate(beta)
    allocate(beta(3, 6), source=0)
    b = 0
    do i = 1, 3
       do j = i, 3
          b = b + 1
          beta(i, b) = beta(i, b) + 1
          beta(j, b) = beta(j, b) + 1
       end do
    end do
    table = el % tabulated(quadrature_rule(CELL_QUADRANGLE, 4), beta)
    coordinates = reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.2_dp, 0.3_dp, 1.3_dp, 1.1_dp, 0.7_dp, &
         & 0.3_dp, 0.9_dp, 0.4_dp], [3, 4])
    exact = reshape([1.4_dp, -0.4_dp, 0.3_dp, -0.4_dp, 2.2_dp, 0.5_dp, 0.3_dp, 0.5_dp, -0.8_dp], [3, 3])
    deallocate(coefficient)
    allocate(coefficient(el % num_coefficients()))
    do c = 1, el % num_coefficients()
       u = el % node(:, c)
       y = coordinates(:, 1) + u(1) * (coordinates(:, 2) - coordinates(:, 1)) + u(2) * (coordinates(:, 4) - coordinates(:, 1))
       coefficient(c) = 0.5_dp * dot_product(y, matmul(exact, y))
    end do
    ! a parallelogram, its fourth corner the sum of the edges at the first
    coordinates(:, 3) = coordinates(:, 2) + coordinates(:, 4) - coordinates(:, 1)
    call table % mapped(coordinates, weight, position, jet, tangent=tangent)
    misfit = 0.0_dp
    do q = 1, size(weight)
       metric = matmul(transpose(tangent(:, :, q)), tangent(:, :, q))
       metric = reshape([metric(2, 2), -metric(2, 1), -metric(1, 2), metric(1, 1)], [2, 2]) &
            & / (metric(1, 1) * metric(2, 2) - metric(1, 2) * metric(2, 1))
       projector = matmul(tangent(:, :, q), matmul(metric, transpose(tangent(:, :, q))))
       b = 0
       do i = 1, 3
          do j = i, 3
             b = b + 1
             hessian(i, j) = dot_product(coefficient, jet(b, :, q))
             hessian(j, i) = hessian(i, j)
          end do
       end do
       misfit = max(misfit, maxval(abs(hessian - matmul(projector, matmul(exact, projector)))))
    end do
    call report(misfit < 1.0e-11_dp, "tangential: on a plane tilted in space, the Hessian of a quadratic its &
         &projection on the plane", nfail)

  end subroutine check_tangential

  pure function cross(u, v) result(w)
    real(dp), intent(in) :: u(3), v(3)
    real(dp)             :: w(3)
    w = [u(2) * v(3) - u(3) * v(2), u(3) * v(1) - u(1) * v(3), u(1) * v(2) - u(2) * v(1)]
  end function cross

  !===================================================================!
  ! Numbering: the coefficients of structured meshes numbered by their
  ! supports, (pN + 1)^d of them, the coefficients of one vertex the
  ! mesh's vertices
  !===================================================================!

  subroutine check_numbering(nfail)

    integer, intent(inout) :: nfail

    call numbering_counted(reference_element(CELL_QUADRANGLE, 0, degree=3), 4, nfail)
    call numbering_counted(reference_element(CELL_TRIANGLE, 0, degree=3), 4, nfail)
    call numbering_counted(reference_element(CELL_HEXAHEDRON, 0, degree=2), 3, nfail)
    call numbering_counted(reference_element(CELL_TETRAHEDRON, 0, degree=3), 3, nfail)
    call numbering_counted(reference_element(CELL_QUADRANGLE, 1), 4, nfail)
    call numbering_counted(reference_element(CELL_PRISM, 0, degree=3), 3, nfail)
    call numbering_counted(reference_element(CELL_PYRAMID, 0), 3, nfail)
    call numbering_counted(reference_element(CELL_PYRAMID, 0, degree=3), 2, nfail)

  end subroutine check_numbering

  subroutine numbering_counted(el, n, nfail)

    type(reference_element), intent(in)    :: el
    integer                , intent(in)    :: n
    integer                , intent(inout) :: nfail

    real(dp), allocatable :: points(:,:)
    integer , allocatable :: cells(:,:), global(:,:), support_size(:)
    logical , allocatable :: reached(:)
    integer               :: count, expected, per_vertex, e, p
    logical               :: used
    character(len=120)    :: line

    call structured_mesh(el % kind, n, points, cells)
    call el % numbered(cells, global, count, support_size)
    per_vertex = el % num_coefficients() / el % num_vertices()
    if (el % kind == CELL_PYRAMID) then
       ! the grid's vertices and the cubes' centres, the apexes; of the
       ! degree p, p - 1 nodes on each edge of the grid and each of the 8
       ! edges from a centre, (p - 1)^2 on each square, (p - 1)(p - 2) / 2
       ! on each of a cube's 12 triangles, and (p - 1)(p - 2)(2p - 3) / 6
       ! inside each pyramid
       p = el % degree
       expected = (n + 1)**3 + n**3 + (p - 1) * (3 * n * (n + 1)**2 + 8 * n**3) + (p - 1)**2 * 3 * n**2 * (n + 1) &
            & + (p - 1) * (p - 2) / 2 * 12 * n**3 + (p - 1) * (p - 2) * (2 * p - 3) / 6 * 6 * n**3
       write(line,'(a,a,i0,a,i0,a)') trim(element_name(el)), ' on ', n, ' divisions: ', count, &
            & ' coefficients by their supports'
       call report(count == expected, "numbering: " // trim(line), nfail)
       return
    end if
    allocate(reached(count), source=.false.)
    do e = 1, size(global, 2)
       reached(global(:, e)) = .true.
    end do
    used = all(reached) .and. size(support_size) == count
    if (el % degree > 1) then
       expected = (el % degree * n + 1)**el % dimension
       used     = used .and. count_of(support_size, 1) == (n + 1)**el % dimension
    else
       expected = per_vertex * (n + 1)**el % dimension
       used     = used .and. all(support_size == 1)
    end if
    write(line,'(a,a,i0,a,i0,a)') trim(element_name(el)), ' on ', n, ' divisions: ', count, &
         & ' coefficients by their supports'
    call report(count == expected .and. used, "numbering: " // trim(line), nfail)

  end subroutine numbering_counted

  pure integer function count_of(list, value)
    integer, intent(in) :: list(:), value
    count_of = count(list == value)
  end function count_of

  !===================================================================!
  ! Continuity: two cells sharing an edge or a face, one set of
  ! coefficients of the two, numbered by their supports
  !===================================================================!

  subroutine check_continuity(nfail)

    integer, intent(inout) :: nfail

    type(quadrature_rule) :: on_a, on_b
    real(dp)              :: misfit, t(3)
    integer               :: i, j, q

    ! points of the edge xi_1 = 1 of a quadrangle a, xi_1 = 0 of b
    t = [0.13_dp, 0.5_dp, 0.77_dp]
    allocate(on_a % point(2, 3), on_a % weight(3), source=1.0_dp)
    on_a % point(1, :) = 1.0_dp
    on_a % point(2, :) = t
    on_b = on_a
    on_b % point(1, :) = 0.0_dp

    ! two rectangles sharing the edge x = 1, the vertex jets of order
    ! one: values and both slopes
    misfit = shared_misfit(reference_element(CELL_QUADRANGLE, 1), &
         & reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.0_dp], [2, 4]), &
         & reshape([1.0_dp, 0.0_dp, 2.5_dp, 0.0_dp, 2.5_dp, 1.0_dp, 1.0_dp, 1.0_dp], [2, 4]), &
         & [1, 2, 3, 4], [2, 5, 6, 3], on_a, on_b, 1)
    call report(misfit < 1.0e-12_dp, "continuity: two quadrangles of order 1 sharing an edge, C1", nfail)

    ! two distorted quadrangles sharing an edge, the values: C0
    misfit = shared_misfit(reference_element(CELL_QUADRANGLE, 0), &
         & reshape([0.0_dp, 0.0_dp, 1.1_dp, 0.2_dp, 0.9_dp, 1.3_dp, -0.1_dp, 1.0_dp], [2, 4]), &
         & reshape([1.1_dp, 0.2_dp, 2.4_dp, -0.1_dp, 2.2_dp, 1.6_dp, 0.9_dp, 1.3_dp], [2, 4]), &
         & [1, 2, 3, 4], [2, 5, 6, 3], on_a, on_b, 0)
    call report(misfit < 1.0e-13_dp, "continuity: two distorted quadrangles of the values sharing an edge, C0", nfail)

    ! the same, the lattice values of degree three, the edge read from
    ! opposite ends by the two cells' numbering
    misfit = shared_misfit(reference_element(CELL_QUADRANGLE, 0, degree=3), &
         & reshape([0.0_dp, 0.0_dp, 1.1_dp, 0.2_dp, 0.9_dp, 1.3_dp, -0.1_dp, 1.0_dp], [2, 4]), &
         & reshape([1.1_dp, 0.2_dp, 2.4_dp, -0.1_dp, 2.2_dp, 1.6_dp, 0.9_dp, 1.3_dp], [2, 4]), &
         & [1, 2, 3, 4], [2, 5, 6, 3], on_a, on_b, 0)
    call report(misfit < 1.0e-12_dp, "continuity: two distorted quadrangles of degree 3 sharing an edge, C0", nfail)

    ! two boxes sharing the face x = 1, order one
    deallocate(on_a % point, on_a % weight)
    allocate(on_a % point(3, 9), on_a % weight(9), source=1.0_dp)
    q = 0
    do i = 1, 3
       do j = 1, 3
          q = q + 1
          on_a % point(:, q) = [1.0_dp, t(i), t(j)]
       end do
    end do
    on_b = on_a
    on_b % point(1, :) = 0.0_dp
    misfit = shared_misfit(reference_element(CELL_HEXAHEDRON, 1), &
         & reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         &          0.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 0.0_dp, 0.5_dp, 1.0_dp, 1.0_dp, 0.5_dp, 0.0_dp, 1.0_dp, 0.5_dp], [3, 8]), &
         & reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.8_dp, 0.0_dp, 0.0_dp, 1.8_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, &
         &          1.0_dp, 0.0_dp, 0.5_dp, 1.8_dp, 0.0_dp, 0.5_dp, 1.8_dp, 1.0_dp, 0.5_dp, 1.0_dp, 1.0_dp, 0.5_dp], [3, 8]), &
         & [1, 2, 3, 4, 5, 6, 7, 8], [2, 9, 10, 3, 6, 11, 12, 7], on_a, on_b, 1)
    call report(misfit < 1.0e-12_dp, "continuity: two hexahedra of order 1 sharing a face, C1", nfail)

    ! two tetrahedra sharing the face opposite their first vertex, the
    ! lattice values of degree three: C0
    deallocate(on_a % point, on_a % weight)
    allocate(on_a % point(3, 3), on_a % weight(3), source=1.0_dp)
    on_a % point = reshape([0.2_dp, 0.3_dp, 0.5_dp, 0.6_dp, 0.1_dp, 0.3_dp, 0.25_dp, 0.25_dp, 0.5_dp], [3, 3])
    on_b = on_a
    misfit = shared_misfit(reference_element(CELL_TETRAHEDRON, 0, degree=3), &
         & reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.2_dp, 0.1_dp, -0.2_dp, 0.3_dp, 0.9_dp, 0.1_dp, &
         &          0.2_dp, 0.3_dp, 1.4_dp], [3, 4]), &
         & reshape([1.4_dp, 1.1_dp, 1.0_dp, 1.2_dp, 0.1_dp, -0.2_dp, 0.3_dp, 0.9_dp, 0.1_dp, &
         &          0.2_dp, 0.3_dp, 1.4_dp], [3, 4]), &
         & [1, 2, 3, 4], [5, 2, 3, 4], on_a, on_b, 0)
    call report(misfit < 1.0e-12_dp, "continuity: two tetrahedra of degree 3 sharing a face, C0", nfail)

  end subroutine check_continuity

  !===================================================================!
  ! Kinds: cells of different kinds sharing an edge or a face, one set
  ! of coefficients of the two numbered by their supports, agree on it
  !===================================================================!

  subroutine check_kinds(nfail)

    integer, intent(inout) :: nfail

    type(quadrature_rule) :: on_a, on_b
    real(dp)              :: misfit, t(3), corner_a(3, 4), corner_b(3, 4), bary(3, 3), square(2, 4)
    integer               :: q, i

    t = [0.13_dp, 0.5_dp, 0.77_dp]

    ! a triangle (1, 2, 3) and a quadrangle (2, 5, 6, 3) sharing the edge
    ! from 2 to 3: on the triangle xi = (1 - t, t), on the quadrangle
    ! xi = (0, t)
    allocate(on_a % point(2, 3), on_a % weight(3), source=1.0_dp)
    on_a % point(1, :) = 1.0_dp - t
    on_a % point(2, :) = t
    on_b = on_a
    on_b % point(1, :) = 0.0_dp
    misfit = kinds_misfit(reference_element(CELL_TRIANGLE, 0, degree=3), reference_element(CELL_QUADRANGLE, 0, degree=3), &
         & reshape([0.0_dp, 0.0_dp, 1.1_dp, 0.2_dp, 0.3_dp, 1.4_dp], [2, 3]), &
         & reshape([1.1_dp, 0.2_dp, 2.3_dp, 0.1_dp, 2.0_dp, 1.7_dp, 0.3_dp, 1.4_dp], [2, 4]), &
         & [1, 2, 3], [2, 5, 6, 3], on_a, on_b)
    call report(misfit < 1.0e-12_dp, "kinds: a triangle and a quadrangle of degree 3 sharing an edge, C0", nfail)

    ! a tetrahedron (1, 2, 3, 4) and a prism (2, 3, 4, 5, 6, 7) sharing
    ! the face (2, 3, 4): on the tetrahedron its barycentric combination of
    ! the vertices 2, 3, 4, on the prism of its vertices 1, 2, 3, z = 0
    bary = reshape([0.2_dp, 0.3_dp, 0.5_dp, 0.6_dp, 0.1_dp, 0.3_dp, 0.25_dp, 0.25_dp, 0.5_dp], [3, 3])
    deallocate(on_a % point, on_a % weight, on_b % point, on_b % weight)
    allocate(on_a % point(3, 3), on_a % weight(3), source=1.0_dp)
    allocate(on_b % point(3, 3))
    do q = 1, 3
       on_a % point(:, q) = bary(1, q) * [1.0_dp, 0.0_dp, 0.0_dp] + bary(2, q) * [0.0_dp, 1.0_dp, 0.0_dp] &
            &             + bary(3, q) * [0.0_dp, 0.0_dp, 1.0_dp]
       on_b % point(:, q) = [bary(2, q), bary(3, q), 0.0_dp]
    end do
    on_b % weight = on_a % weight
    misfit = kinds_misfit(reference_element(CELL_TETRAHEDRON, 0, degree=3), reference_element(CELL_PRISM, 0, degree=3), &
         & reshape([-1.0_dp, 0.2_dp, 0.3_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.1_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.1_dp, 1.0_dp], &
         &         [3, 4]), &
         & reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.1_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.1_dp, 1.0_dp, &
         &          1.2_dp, 0.0_dp, 0.1_dp, 1.1_dp, 1.0_dp, 0.2_dp, 1.3_dp, 0.1_dp, 1.0_dp], [3, 6]), &
         & [1, 2, 3, 4], [2, 3, 4, 5, 6, 7], on_a, on_b)
    call report(misfit < 1.0e-12_dp, "kinds: a tetrahedron and a prism of degree 3 sharing a face, C0", nfail)

    ! a prism (1, 2, 3, 4, 5, 6) and a hexahedron sharing the prism's
    ! face (1, 2, 5, 4), the hexahedron's x = 0 face (1, 4, 5, 2 at its
    ! corners 1, 4, 8, 5): on the prism xi = (s, 0, t), on the
    ! hexahedron xi = (0, s, t)
    deallocate(on_a % point, on_a % weight, on_b % point, on_b % weight)
    allocate(on_a % point(3, 9), on_a % weight(9), source=1.0_dp)
    allocate(on_b % point(3, 9), on_b % weight(9), source=1.0_dp)
    q = 0
    do i = 1, 3
       block
         integer :: j
         do j = 1, 3
            q = q + 1
            on_a % point(:, q) = [t(i), 0.0_dp, t(j)]
            on_b % point(:, q) = [0.0_dp, t(i), t(j)]
         end do
       end block
    end do
    misfit = kinds_misfit(reference_element(CELL_PRISM, 0, degree=3), reference_element(CELL_HEXAHEDRON, 0, degree=3), &
         & reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, -1.0_dp, 0.1_dp, &
         &          0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 0.1_dp, -1.0_dp, 1.0_dp], [3, 6]), &
         & reshape([0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.1_dp, 0.0_dp, 1.0_dp, 1.2_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, &
         &          0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.1_dp, 1.0_dp, 1.1_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.0_dp], &
         &         [3, 8]), &
         & [1, 2, 3, 4, 5, 6], [1, 7, 8, 2, 4, 9, 10, 5], on_a, on_b)
    call report(misfit < 1.0e-12_dp, "kinds: a prism and a hexahedron of degree 3 sharing a face, C0", nfail)

    ! a pyramid (1, 2, 3, 4, 5) and a tetrahedron (2, 3, 5, 6) sharing the
    ! face (2, 3, 5): on the pyramid the barycentric combination of its
    ! vertices 2, 3, 5, on the tetrahedron of its vertices 1, 2, 3
    deallocate(on_a % point, on_a % weight, on_b % point, on_b % weight)
    allocate(on_a % point(3, 3), on_a % weight(3), source=1.0_dp)
    allocate(on_b % point(3, 3), on_b % weight(3), source=1.0_dp)
    do q = 1, 3
       on_a % point(:, q) = bary(1, q) * [1.0_dp, 0.0_dp, 0.0_dp] + bary(2, q) * [1.0_dp, 1.0_dp, 0.0_dp] &
            &             + bary(3, q) * [0.0_dp, 0.0_dp, 1.0_dp]
       on_b % point(:, q) = bary(2, q) * [1.0_dp, 0.0_dp, 0.0_dp] + bary(3, q) * [0.0_dp, 1.0_dp, 0.0_dp]
    end do
    misfit = kinds_misfit(reference_element(CELL_PYRAMID, 0), reference_element(CELL_TETRAHEDRON, 0), &
         & reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         &          0.5_dp, 0.5_dp, 0.6_dp], [3, 5]), &
         & reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.6_dp, 1.4_dp, 0.6_dp, 0.5_dp], &
         &         [3, 4]), &
         & [1, 2, 3, 4, 5], [2, 3, 5, 6], on_a, on_b)
    call report(misfit < 1.0e-13_dp, "kinds: a pyramid and a tetrahedron sharing a face, C0", nfail)
    misfit = kinds_misfit(reference_element(CELL_PYRAMID, 0, degree=3), reference_element(CELL_TETRAHEDRON, 0, &
         & degree=3), &
         & reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         &          0.5_dp, 0.5_dp, 0.6_dp], [3, 5]), &
         & reshape([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.6_dp, 1.4_dp, 0.6_dp, 0.5_dp], &
         &         [3, 4]), &
         & [1, 2, 3, 4, 5], [2, 3, 5, 6], on_a, on_b)
    call report(misfit < 1.0e-12_dp, "kinds: a pyramid and a tetrahedron of degree 3 sharing a face, C0", nfail)

    ! a pyramid (1, 2, 3, 4, 5) and a hexahedron below its square
    ! (6, 7, 8, 9, 1, 2, 3, 4): on the pyramid xi = (s, t, 0), on the
    ! hexahedron xi = (s, t, 1)
    deallocate(on_a % point, on_a % weight, on_b % point, on_b % weight)
    allocate(on_a % point(3, 9), on_a % weight(9), source=1.0_dp)
    allocate(on_b % point(3, 9), on_b % weight(9), source=1.0_dp)
    q = 0
    do i = 1, 3
       block
         integer :: j
         do j = 1, 3
            q = q + 1
            on_a % point(:, q) = [t(i), t(j), 0.0_dp]
            on_b % point(:, q) = [t(i), t(j), 1.0_dp]
         end do
       end block
    end do
    square = reshape([0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.0_dp], [2, 4])
    misfit = kinds_misfit(reference_element(CELL_PYRAMID, 0), reference_element(CELL_HEXAHEDRON, 0), &
         & reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         &          0.5_dp, 0.5_dp, 0.6_dp], [3, 5]), &
         & reshape([0.0_dp, 0.0_dp, -1.0_dp, 1.0_dp, 0.0_dp, -1.1_dp, 1.0_dp, 1.0_dp, -1.0_dp, 0.0_dp, 1.0_dp, -0.9_dp, &
         &          0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp], &
         &         [3, 8]), &
         & [1, 2, 3, 4, 5], [6, 7, 8, 9, 1, 2, 3, 4], on_a, on_b)
    call report(misfit < 1.0e-13_dp, "kinds: a pyramid and a hexahedron sharing its square, C0", nfail)
    misfit = kinds_misfit(reference_element(CELL_PYRAMID, 0, degree=3), reference_element(CELL_HEXAHEDRON, 0, &
         & degree=3), &
         & reshape([0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, &
         &          0.5_dp, 0.5_dp, 0.6_dp], [3, 5]), &
         & reshape([0.0_dp, 0.0_dp, -1.0_dp, 1.0_dp, 0.0_dp, -1.1_dp, 1.0_dp, 1.0_dp, -1.0_dp, 0.0_dp, 1.0_dp, -0.9_dp, &
         &          0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp], &
         &         [3, 8]), &
         & [1, 2, 3, 4, 5], [6, 7, 8, 9, 1, 2, 3, 4], on_a, on_b)
    call report(misfit < 1.0e-12_dp, "kinds: a pyramid and a hexahedron of degree 3 sharing its square, C0", nfail)

  end subroutine check_kinds

  !===================================================================!
  ! Returns the largest disagreement of the positions and the values
  ! of two cells of different elements at the points given in each
  ! cell's reference coordinates, the coefficients of the two numbered
  ! by their supports
  !===================================================================!

  real(dp) function kinds_misfit(el_a, el_b, corners_a, corners_b, vertices_a, vertices_b, on_a, on_b) result(misfit)

    type(reference_element), intent(in) :: el_a, el_b
    real(dp)               , intent(in) :: corners_a(:,:), corners_b(:,:)
    integer                , intent(in) :: vertices_a(:), vertices_b(:)
    type(quadrature_rule)  , intent(in) :: on_a, on_b

    type(element_table)     :: table_a, table_b
    type(reference_element) :: elements(2)
    real(dp), allocatable   :: global_value(:), weight(:), pa(:,:), pb(:,:), ja(:,:,:), jb(:,:,:)
    integer , allocatable   :: global(:,:), beta(:,:), cell_vertices(:,:)
    integer                 :: c, q, count, na, nb

    elements = [el_a, el_b]
    na = size(vertices_a)
    nb = size(vertices_b)
    allocate(cell_vertices(max(na, nb), 2), source=0)
    cell_vertices(1:na, 1) = vertices_a
    cell_vertices(1:nb, 2) = vertices_b
    call numbered_cells(elements, [1, 2], cell_vertices, global, count)
    allocate(global_value(count))
    do c = 1, count
       global_value(c) = sin(1.7_dp * real(c, dp)) + 0.3_dp * cos(0.9_dp * real(c * c, dp))
    end do
    allocate(beta(el_a % dimension, 1), source=0)
    table_a = el_a % tabulated(on_a, beta)
    table_b = el_b % tabulated(on_b, beta)
    call table_a % mapped(corners_a, weight, pa, ja)
    call table_b % mapped(corners_b, weight, pb, jb)
    misfit = maxval(abs(pa - pb))
    do q = 1, size(weight)
       misfit = max(misfit, abs(dot_product(global_value(global(1:el_a % num_coefficients(), 1)), ja(1, :, q)) &
            & - dot_product(global_value(global(1:el_b % num_coefficients(), 2)), jb(1, :, q))))
    end do

  end function kinds_misfit

  !===================================================================!
  ! Faces: the measures of the faces of each kind of reference cell sum
  ! to its boundary's, and under an affine map the divergence theorem,
  !
  !      integral over the cell of d phi / dx_a
  !          =  sum over its faces of the integral of phi n_a,
  !
  ! for phi = 0.3 + x - 0.5 y^2 + 0.2 x z, each face's rule of 4 points
  ! along each axis, the cell's of 4
  !===================================================================!

  subroutine check_faces(nfail)

    integer, intent(inout) :: nfail

    integer , parameter :: kinds(7) = [CELL_SEGMENT, CELL_TRIANGLE, CELL_QUADRANGLE, CELL_TETRAHEDRON, &
         & CELL_HEXAHEDRON, CELL_PRISM, CELL_PYRAMID]
    real(dp), parameter :: boundary(7) = [2.0_dp, 2.0_dp + sqrt(2.0_dp), 4.0_dp, 1.5_dp + sqrt(3.0_dp) / 2.0_dp, &
         & 6.0_dp, 3.0_dp + sqrt(2.0_dp), 2.0_dp + sqrt(2.0_dp)]
    type(reference_element) :: el
    type(element_table)     :: table
    real(dp), allocatable   :: weight(:), position(:,:), jet(:,:,:), tangent(:,:,:), corners(:,:), middle(:)
    real(dp)                :: measure, normal(3), map(3, 3), total, volume_side(3), face_side(3), misfit, boundary_misfit
    integer , allocatable   :: beta(:,:)
    integer                 :: k, d, f, q, a
    character(len=120)      :: line

    ! an affine map, x = A xi + b, of a positive determinant
    map = reshape([1.1_dp, 0.2_dp, -0.1_dp, 0.3_dp, 0.9_dp, 0.15_dp, -0.2_dp, 0.1_dp, 1.3_dp], [3, 3])
    misfit    = 0.0_dp
    boundary_misfit = 0.0_dp
    do k = 1, size(kinds)
       el = reference_element(kinds(k), 0)
       d  = el % dimension
       allocate(beta(d, 1), source=0)
       ! the faces' measures on the reference cell
       total = 0.0_dp
       do f = 1, el % num_faces()
          table = el % tabulated(el % face_rule(f, 4), beta)
          call table % mapped(el % vertex, weight, position, jet, tangent)
          do q = 1, size(weight)
             call conormal(tangent(:, :, q), el % face_tangents(f), position(:, q) - el % centre, measure, normal(1:d))
             total = total + table % rule % weight(q) * measure
          end do
       end do
       boundary_misfit = max(boundary_misfit, abs(total - boundary(k)))
       ! the divergence theorem on the mapped cell
       corners = matmul(map(1:d, 1:d), el % vertex)
       do a = 1, d
          corners(a, :) = corners(a, :) + 0.1_dp * real(a, dp)
       end do
       middle = sum(corners, dim=2) / real(el % num_vertices(), dp)
       table  = el % tabulated(quadrature_rule(kinds(k), 4), beta)
       call table % mapped(corners, weight, position, jet)
       volume_side = 0.0_dp
       do q = 1, size(weight)
          volume_side(1:d) = volume_side(1:d) + weight(q) * gradient_phi(position(:, q))
       end do
       face_side = 0.0_dp
       do f = 1, el % num_faces()
          table = el % tabulated(el % face_rule(f, 4), beta)
          call table % mapped(corners, weight, position, jet, tangent)
          do q = 1, size(weight)
             call conormal(tangent(:, :, q), el % face_tangents(f), position(:, q) - middle, measure, normal(1:d))
             face_side(1:d) = face_side(1:d) + table % rule % weight(q) * measure * phi(position(:, q)) * normal(1:d)
          end do
       end do
       misfit = max(misfit, maxval(abs(volume_side(1:d) - face_side(1:d))))
       deallocate(beta)
    end do
    write(line,'(a,es8.1)') 'faces: the measures of the faces sum to the boundary''s on every kind of cell, misfit ', &
         & boundary_misfit
    call report(boundary_misfit < 1.0e-13_dp, trim(line), nfail)
    write(line,'(a,es8.1)') 'faces: the divergence theorem on every kind of cell mapped affinely, misfit ', misfit
    call report(misfit < 1.0e-12_dp, trim(line), nfail)

  end subroutine check_faces

  !===================================================================!
  ! Returns phi = 0.3 + x - 0.5 y^2 + 0.2 x z at a point of one, two or
  ! three coordinates, and its gradient
  !===================================================================!

  pure real(dp) function phi(x)
    real(dp), intent(in) :: x(:)
    real(dp)             :: p(3)
    p = 0.0_dp
    p(1:size(x)) = x
    phi = 0.3_dp + p(1) - 0.5_dp * p(2)**2 + 0.2_dp * p(1) * p(3)
  end function phi

  pure function gradient_phi(x) result(g)
    real(dp), intent(in) :: x(:)
    real(dp)             :: g(size(x)), p(3), full(3)
    p = 0.0_dp
    p(1:size(x)) = x
    full = [1.0_dp + 0.2_dp * p(3), -p(2), 0.2_dp * p(1)]
    g = full(1:size(x))
  end function gradient_phi

  !===================================================================!
  ! Splines: the laws of the B-splines and of the NURBS patches
  !===================================================================!

  subroutine check_splines(nfail)

    integer, intent(inout) :: nfail

    type(knot_vector)     :: knots
    type(spline_patch)    :: ring, refined, cylinder, curve
    type(quadrature_rule) :: rule
    real(dp), allocatable :: ders(:,:), left(:,:), right(:,:), c(:), g(:), x(:), y(:), weight(:), position(:,:)
    real(dp), allocatable :: jet(:,:,:), coefficient(:), collocation(:,:), solved(:), jet_at(:,:), u_at(:)
    integer , allocatable :: global(:), beta(:,:)
    type(dense_factorisation) :: factors
    real(dp) :: misfit, jump, u, area, error(3), rate, slope(2), interior(3)
    integer  :: i, j, k, m, q, e, n, p, order
    character(len=160) :: line

    ! the basis of a cubic of interior knots of multiplicities 1, 2, 3;
    ! its jets assigned into arrays of the result's bounds, which keep
    ! them
    knots = knot_vector(3, [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.3_dp, 0.5_dp, 0.5_dp, 0.7_dp, 0.7_dp, 0.7_dp, &
         & 1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp])
    allocate(ders(0:2, 0:3), left(0:3, 0:3), right(0:3, 0:3))
    misfit = 0.0_dp
    do k = 0, 200
       u    = real(k, dp) / 200.0_dp
       i    = knots % span_of(u)
       ders = knots % basis_jets(i, u, 2)
       misfit = max(misfit, abs(sum(ders(0, :)) - 1.0_dp), abs(sum(ders(1, :))), abs(sum(ders(2, :))), &
            & max(0.0_dp, -minval(ders(0, :))))
    end do
    call report(misfit < 1.0e-13_dp, "splines: a cubic's basis, nonnegative, summing to one, its slopes to zero", nfail)

    ! continuity across the knots 0.3, 0.5, 0.7 of multiplicities 1, 2, 3
    c = [(sin(1.3_dp * real(j, dp)) + 0.2_dp * real(j, dp), j = 1, knots % num_functions())]
    misfit   = 0.0_dp
    jump     = huge(1.0_dp)
    interior = [0.3_dp, 0.5_dp, 0.7_dp]
    do k = 1, 3
       u = interior(k)
       m = k
       ! the spans on either side of the knot
       i = knots % span_of(u)
       right = knots % basis_jets(i, u, 3)
       j = i - 1
       do while (knots % knot(j) == knots % knot(j + 1))
          j = j - 1
       end do
       left = knots % basis_jets(j, u, 3)
       do order = 0, 3
          associate (lv => dot_product(left(order, :), c(j - 2:j + 1)), rv => dot_product(right(order, :), c(i - 2:i + 1)))
            if (order <= 3 - m) then
               misfit = max(misfit, abs(lv - rv))
            else if (order == 4 - m) then
               jump = min(jump, abs(lv - rv))
            end if
          end associate
       end do
    end do
    call report(misfit < 1.0e-10_dp .and. jump > 1.0e-3_dp, "splines: continuous to the order p - m across a knot &
         &of multiplicity m, jumping in the next", nfail)

    ! the polynomials of degree 3, collocated at the Greville abscissae
    g = knots % greville()
    n = knots % num_functions()
    allocate(collocation(n, n), source=0.0_dp)
    do k = 1, n
       i = knots % span_of(g(k))
       ders(0:0, :) = knots % basis_jets(i, g(k), 0)
       collocation(k, i - 2:i + 1) = ders(0, :)
    end do
    call factors % factorise(collocation, 0.0_dp)
    misfit = 0.0_dp
    do p = 0, 3
       call factors % substitute(g**p, solved, transposed=.false.)
       do k = 0, 50
          u = real(k, dp) / 50.0_dp
          i = knots % span_of(u)
          ders(0:0, :) = knots % basis_jets(i, u, 0)
          misfit = max(misfit, abs(dot_product(ders(0, :), solved(i - 2:i + 1)) - u**p))
       end do
    end do
    call report(misfit < 1.0e-12_dp, "splines: the polynomials of the degree reproduced", nfail)

    ! the quarter circle and the annulus 1 < r < 2 of a quarter turn
    ring   = annulus()
    misfit = 0.0_dp
    do k = 0, 40
       x = ring % position_at([1.0_dp, real(k, dp) / 40.0_dp])
       misfit = max(misfit, abs(norm2(x) - 2.0_dp))
       x = ring % position_at([0.0_dp, real(k, dp) / 40.0_dp])
       misfit = max(misfit, abs(norm2(x) - 1.0_dp))
    end do
    call report(misfit < 1.0e-14_dp, "splines: a NURBS quarter circle is the circle", nfail)
    allocate(beta(2, 6), source=0)
    beta(:, 2) = [1, 0]
    beta(:, 3) = [0, 1]
    beta(:, 4) = [2, 0]
    beta(:, 5) = [1, 1]
    beta(:, 6) = [0, 2]
    rule = quadrature_rule(CELL_QUADRANGLE, 16)
    area   = 0.0_dp
    misfit = 0.0_dp
    slope  = [0.7_dp, -1.3_dp]
    do e = 1, ring % num_cells()
       call ring % mapped(e, rule, beta, weight, position, jet, global)
       area = area + sum(weight)
       coefficient = [(0.4_dp + dot_product(slope, ring % point(:, global(j))), j = 1, size(global))]
       do q = 1, size(weight)
          misfit = max(misfit, abs(dot_product(coefficient, jet(1, :, q)) - 0.4_dp - dot_product(slope, position(:, q))), &
               & abs(dot_product(coefficient, jet(2, :, q)) - slope(1)), abs(dot_product(coefficient, jet(3, :, q)) - slope(2)), &
               & maxval(abs(matmul(coefficient, transpose(jet(4:6, :, q))))))
       end do
    end do
    call report(abs(area - 0.75_dp * pi) < 1.0e-12_dp, "splines: the NURBS annulus has its area", nfail)
    call report(misfit < 1.0e-11_dp, "splines: through the rational basis a linear function has its gradient and &
         &no Hessian", nfail)

    ! the basis at any parameters, here each control point's Greville
    ! abscissae, the points of the region (jets_at)
    misfit = 0.0_dp
    do i = 1, ring % axis(1) % num_functions()
       do j = 1, ring % axis(2) % num_functions()
          g = [ring % axis(1) % greville(), ring % axis(2) % greville()]
          u_at = [g(i), g(ring % axis(1) % num_functions() + j)]
          call ring % jets_at(u_at, beta, jet_at, global)
          x = ring % position_at(u_at)
          coefficient = [(0.4_dp + dot_product(slope, ring % point(:, global(k))), k = 1, size(global))]
          misfit = max(misfit, abs(dot_product(coefficient, jet_at(1, :)) - 0.4_dp - dot_product(slope, x)), &
               & abs(dot_product(coefficient, jet_at(2, :)) - slope(1)), abs(dot_product(coefficient, jet_at(3, :)) &
               & - slope(2)), maxval(abs(matmul(coefficient, transpose(jet_at(4:6, :))))))
       end do
    end do
    call report(misfit < 1.0e-11_dp, "splines: the basis at the Greville abscissae, a linear function with its &
         &gradient and no Hessian", nfail)

    ! refinement leaves the geometry as it was
    refined = ring % refined(2, ring % axis(2) % inserted([0.25_dp, 0.5_dp, 0.75_dp]))
    refined = refined % refined(1, refined % axis(1) % elevated())
    refined = refined % refined(2, refined % axis(2) % elevated())
    misfit = 0.0_dp
    do k = 0, 20
       do j = 0, 20
          x = ring % position_at([real(k, dp) / 20.0_dp, real(j, dp) / 20.0_dp])
          y = refined % position_at([real(k, dp) / 20.0_dp, real(j, dp) / 20.0_dp])
          misfit = max(misfit, maxval(abs(x - y)))
       end do
    end do
    call report(misfit < 1.0e-13_dp, "splines: knots inserted and the degree raised leave the geometry as it was", nfail)
    call report(refined % num_points() == refined % axis(1) % num_functions() * refined % axis(2) % num_functions() &
         & .and. refined % net % num_edges() == (refined % axis(1) % num_functions() - 1) &
         & * refined % axis(2) % num_functions() + refined % axis(1) % num_functions() &
         & * (refined % axis(2) % num_functions() - 1), "splines: the control net, the product of its chains", nfail)

    ! a quadratic curve in the plane, discontinuous across the knot 0.5
    ! of multiplicity p + 1, refined: two of its new basis functions
    ! peak at that knot, the Gram matrix invertible all the same
    curve = spline_patch([knot_vector(2, [0.0_dp, 0.0_dp, 0.0_dp, 0.5_dp, 0.5_dp, 0.5_dp, 1.0_dp, 1.0_dp, &
         & 1.0_dp])], reshape([0.0_dp, 0.0_dp, 0.2_dp, 0.4_dp, 0.5_dp, 0.1_dp, 0.6_dp, 0.9_dp, 0.8_dp, 0.7_dp, &
         & 1.0_dp, 1.2_dp], [2, 6]), [1.0_dp, 0.8_dp, 1.0_dp, 1.0_dp, 1.3_dp, 1.0_dp])
    refined = curve % refined(1, curve % axis(1) % inserted([0.25_dp, 0.75_dp]))
    refined = refined % refined(1, refined % axis(1) % elevated())
    misfit = 0.0_dp
    do k = 0, 40
       x = curve % position_at([real(k, dp) / 40.0_dp])
       y = refined % position_at([real(k, dp) / 40.0_dp])
       misfit = max(misfit, maxval(abs(x - y)))
    end do
    call report(misfit < 1.0e-13_dp .and. refined % num_points() == 12, "splines: a curve discontinuous across a &
         &knot refined, its geometry as it was", nfail)

    ! projection on the annulus: h-refinement at degree 2, k-refinement at 3
    do p = 2, 3
       do k = 1, 3
          refined = ring
          do i = refined % axis(1) % degree, p - 1
             refined = refined % refined(1, refined % axis(1) % elevated())
          end do
          do i = refined % axis(2) % degree, p - 1
             refined = refined % refined(2, refined % axis(2) % elevated())
          end do
          ! the spans of the asymptotic range, the cubic's reached on finer
          ! meshes, its rate falling to 4 from above (4.9, 4.3, 4.1 from 4
          ! to 32 spans)
          n = 2**(k + p - 1)
          refined = refined % refined(1, refined % axis(1) % inserted([(real(j, dp) / n, j = 1, n - 1)]))
          refined = refined % refined(2, refined % axis(2) % inserted([(real(j, dp) / n, j = 1, n - 1)]))
          error(k) = patch_projection_error(refined, p)
       end do
       rate = log(error(2) / error(3)) / log(2.0_dp)
       write(line,'(a,i0,a,a,f5.2,a,i0,a,es8.1)') 'splines: the annulus of degree ', p, &
            & merge(', h-refinement', ', k-refinement', p == 2), ': L2 projection at the rate ', rate, ', expected ', &
            & p + 1, ', error ', error(3)
       call report(abs(rate - real(p + 1, dp)) < 0.25_dp, trim(line), nfail)
    end do

    ! a NURBS cylinder of radius 1.3 and height 0.8 in space
    cylinder = spline_patch([knot_vector(2, [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp]), &
         & knot_vector(1, [0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp])], &
         & reshape([1.3_dp, 0.0_dp, 0.0_dp, 1.3_dp, 0.0_dp, 0.8_dp, 1.3_dp, 1.3_dp, 0.0_dp, 1.3_dp, 1.3_dp, 0.8_dp, &
         &          0.0_dp, 1.3_dp, 0.0_dp, 0.0_dp, 1.3_dp, 0.8_dp], [3, 6]), &
         & [1.0_dp, 1.0_dp, sqrt(0.5_dp), sqrt(0.5_dp), 1.0_dp, 1.0_dp])
    deallocate(beta)
    allocate(beta(3, 1), source=0)
    area = 0.0_dp
    do e = 1, cylinder % num_cells()
       call cylinder % mapped(e, rule, beta, weight, position, jet, global)
       area = area + sum(weight)
    end do
    call report(abs(area - 1.3_dp * 0.5_dp * pi * 0.8_dp) < 1.0e-12_dp, "splines: a NURBS cylinder in space has &
         &its area", nfail)
  end subroutine check_splines

  !===================================================================!
  ! Returns the NURBS annulus 1 < r < 2 of a quarter turn: degree one
  ! along the radius, the quarter circle of degree two along the turn
  !===================================================================!

  function annulus() result(patch)

    type(spline_patch) :: patch

    real(dp) :: circle(2, 3), w(3), point(2, 6), weight(6)
    integer  :: i, j

    circle = reshape([1.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp, 1.0_dp], [2, 3])
    w      = [1.0_dp, sqrt(0.5_dp), 1.0_dp]
    do i = 1, 2
       do j = 1, 3
          point(:, (i - 1) * 3 + j) = real(i, dp) * circle(:, j)
          weight((i - 1) * 3 + j)   = w(j)
       end do
    end do
    patch = spline_patch([knot_vector(1, [0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp]), &
         & knot_vector(2, [0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 1.0_dp, 1.0_dp])], point, weight)

  end function annulus

  !===================================================================!
  ! Returns the L2 error of the projection of f onto a patch of the
  ! plane, its coefficients its control points
  !===================================================================!

  real(dp) function patch_projection_error(patch, p) result(error)

    type(spline_patch), intent(in) :: patch
    integer           , intent(in) :: p

    type(dense_factorisation) :: factors
    real(dp), allocatable     :: mass(:,:), load(:), x(:), weight(:), position(:,:), jet(:,:,:)
    integer , allocatable     :: global(:), beta(:,:)
    integer                   :: e, q, i, j

    allocate(beta(2, 1), source=0)
    allocate(mass(patch % num_points(), patch % num_points()), source=0.0_dp)
    allocate(load(patch % num_points()), source=0.0_dp)
    do e = 1, patch % num_cells()
       call patch % mapped(e, quadrature_rule(CELL_QUADRANGLE, p + 3), beta, weight, position, jet, global)
       do q = 1, size(weight)
          do i = 1, size(global)
             load(global(i)) = load(global(i)) + weight(q) * jet(1, i, q) * f(position(:, q))
             do j = 1, size(global)
                mass(global(i), global(j)) = mass(global(i), global(j)) + weight(q) * jet(1, i, q) * jet(1, j, q)
             end do
          end do
       end do
    end do
    call factors % factorise(mass, 0.0_dp)
    call factors % substitute(load, x, transposed=.false.)
    error = 0.0_dp
    do e = 1, patch % num_cells()
       call patch % mapped(e, quadrature_rule(CELL_QUADRANGLE, p + 5), beta, weight, position, jet, global)
       do q = 1, size(weight)
          error = error + weight(q) * (f(position(:, q)) - dot_product(x(global), jet(1, :, q)))**2
       end do
    end do
    error = sqrt(error)

  end function patch_projection_error

  !===================================================================!
  ! Returns the largest disagreement, at the points given in each cell's
  ! reference coordinates, of the positions and of the function the
  ! coefficients of the two cells give, numbered by their supports, and
  ! of its first derivatives where slopes is one
  !===================================================================!

  real(dp) function shared_misfit(el, corners_a, corners_b, vertices_a, vertices_b, on_a, on_b, slopes) &
       & result(misfit)

    type(reference_element), intent(in) :: el
    real(dp)               , intent(in) :: corners_a(:,:), corners_b(:,:)
    integer                , intent(in) :: vertices_a(:), vertices_b(:), slopes
    type(quadrature_rule)  , intent(in) :: on_a, on_b

    type(element_table)   :: table_a, table_b
    real(dp), allocatable :: global_value(:), weight(:), pa(:,:), pb(:,:), ja(:,:,:), jb(:,:,:)
    integer , allocatable :: beta(:,:), global(:,:)
    integer               :: d, c, q, b, r, count

    d = el % dimension
    call el % numbered(reshape([vertices_a, vertices_b], [size(vertices_a), 2]), global, count)
    allocate(global_value(count))
    do c = 1, count
       global_value(c) = sin(1.7_dp * real(c, dp)) + 0.3_dp * cos(0.9_dp * real(c * c, dp))
    end do
    allocate(beta(d, 1 + d * slopes), source=0)
    do r = 1, d * slopes
       beta(r, 1 + r) = 1
    end do
    table_a = el % tabulated(on_a, beta)
    table_b = el % tabulated(on_b, beta)
    call table_a % mapped(corners_a, weight, pa, ja)
    call table_b % mapped(corners_b, weight, pb, jb)
    misfit = maxval(abs(pa - pb))
    do q = 1, size(weight)
       do b = 1, size(beta, 2)
          misfit = max(misfit, abs(dot_product(global_value(global(:, 1)), ja(b, :, q)) &
               & - dot_product(global_value(global(:, 2)), jb(b, :, q))))
       end do
    end do

  end function shared_misfit

  !===================================================================!
  ! Projection: the L2 projection of a smooth function onto the
  ! elements of structured meshes of the unit segment, square or cube,
  ! its error falling at the order given as the mesh is refined
  !===================================================================!

  subroutine check_projection(el, divisions, nfail)

    type(reference_element), intent(in)    :: el
    integer                , intent(in)    :: divisions(:)
    integer                , intent(inout) :: nfail

    real(dp), allocatable :: error(:)
    real(dp)              :: rate
    integer               :: k, expected
    character(len=160)    :: line

    expected = el % degree_of_space() + 1
    allocate(error(size(divisions)))
    do k = 1, size(divisions)
       error(k) = projection_error(el, divisions(k))
    end do
    rate = log(error(size(error) - 1) / error(size(error))) / log(real(divisions(size(divisions)), dp) &
         & / real(divisions(size(divisions) - 1), dp))
    write(line,'(a,a,f5.2,a,i0,a,es8.1)') trim(element_name(el)), ': L2 projection at the rate ', rate, &
         & ', expected ', expected, ', error ', error(size(error))
    call report(abs(rate - expected) < 0.25_dp, "projection: " // trim(line), nfail)

  end subroutine check_projection

  !===================================================================!
  ! Returns the L2 error of the projection of f onto the elements of a
  ! structured mesh of n divisions along each axis, the coefficients
  ! numbered by their supports
  !===================================================================!

  real(dp) function projection_error(el, n) result(error)

    type(reference_element), intent(in) :: el
    integer                , intent(in) :: n

    type(reference_element) :: elements(1)
    real(dp), allocatable   :: points(:,:)
    integer , allocatable   :: cells(:,:)

    elements = [el]
    call structured_mesh(el % kind, n, points, cells)
    error = projection_error_cells(elements, spread(1, 1, size(cells, 2)), points, cells)

  end function projection_error

  !===================================================================!
  ! Returns the L2 error of the projection of f onto the elements of a
  ! mesh of cells of several elements, cell e of elements(of(e)) and the
  ! points of its vertices the first of the column e of cells, the
  ! coefficients numbered by their supports
  !===================================================================!

  real(dp) function projection_error_cells(elements, of, points, cells) result(error)

    type(reference_element), intent(in) :: elements(:)
    integer                , intent(in) :: of(:), cells(:,:)
    real(dp)               , intent(in) :: points(:,:)

    type(element_table)       :: table(size(elements)), fine(size(elements))
    type(dense_factorisation) :: factors
    real(dp), allocatable     :: mass(:,:), load(:), x(:), weight(:), position(:,:), jet(:,:,:)
    integer , allocatable     :: global(:,:), beta(:,:)
    real(dp)                  :: fh
    integer                   :: d, e, q, i, j, count, top, k, nv, nf

    d = elements(1) % dimension
    call numbered_cells(elements, of, cells, global, count)
    allocate(beta(d, 1), source=0)
    do k = 1, size(elements)
       top      = elements(k) % degree_of_space()
       table(k) = elements(k) % tabulated(quadrature_rule(elements(k) % kind, top + 2), beta)
       fine(k)  = elements(k) % tabulated(quadrature_rule(elements(k) % kind, top + 4), beta)
    end do
    allocate(mass(count, count), source=0.0_dp)
    allocate(load(count), source=0.0_dp)
    do e = 1, size(cells, 2)
       k  = of(e)
       nv = elements(k) % num_vertices()
       nf = elements(k) % num_coefficients()
       call table(k) % mapped(points(:, cells(1:nv, e)), weight, position, jet)
       do q = 1, size(weight)
          do i = 1, nf
             load(global(i, e)) = load(global(i, e)) + weight(q) * jet(1, i, q) * f(position(:, q))
             do j = 1, nf
                mass(global(i, e), global(j, e)) = mass(global(i, e), global(j, e)) &
                     & + weight(q) * jet(1, i, q) * jet(1, j, q)
             end do
          end do
       end do
    end do
    call factors % factorise(mass, 0.0_dp)
    call factors % substitute(load, x, transposed=.false.)
    error = 0.0_dp
    do e = 1, size(cells, 2)
       k  = of(e)
       nv = elements(k) % num_vertices()
       nf = elements(k) % num_coefficients()
       call fine(k) % mapped(points(:, cells(1:nv, e)), weight, position, jet)
       do q = 1, size(weight)
          fh = dot_product(x(global(1:nf, e)), jet(1, :, q))
          error = error + weight(q) * (f(position(:, q)) - fh)**2
       end do
    end do
    error = sqrt(error)

  end function projection_error_cells

  !===================================================================!
  ! Projection on a mixed mesh: the unit square of n divisions, its
  ! squares in turn a quadrangle and two triangles, the values of
  ! degree 3, the error falling at the order 4
  !===================================================================!

  subroutine check_mixed_projection(nfail)

    integer, intent(inout) :: nfail

    type(reference_element) :: elements(2)
    type(stored_directed_graph) :: chain
    type(product_graph)     :: square
    real(dp), allocatable   :: points(:,:)
    integer , allocatable   :: cells(:,:), of(:), corner(:)
    real(dp)                :: error(2), rate
    integer                 :: k, n, i, j, e
    character(len=160)      :: line

    elements = [reference_element(CELL_QUADRANGLE, 0, degree=3), reference_element(CELL_TRIANGLE, 0, degree=3)]
    do k = 1, 2
       n = 4 * k
       chain  = stored_directed_graph(n + 1, tails=[(i, i = 1, n)], heads=[(i, i = 2, n + 1)])
       square = product_graph(chain, chain)
       if (allocated(points)) deallocate(points, cells, of)
       allocate(points(2, square % num_vertices()), cells(4, 2 * n * n), of(2 * n * n))
       cells = 0
       do i = 1, n + 1
          do j = 1, n + 1
             points(:, square % vertex_of(i, j)) = [real(i - 1, dp), real(j - 1, dp)] / n
          end do
       end do
       e = 0
       do i = 1, n
          do j = 1, n
             corner = [square % vertex_of(i, j), square % vertex_of(i + 1, j), square % vertex_of(i + 1, j + 1), &
                  & square % vertex_of(i, j + 1)]
             if (mod(i + j, 2) == 0) then
                e = e + 1
                cells(:, e) = corner
                of(e) = 1
             else
                cells(1:3, e + 1) = corner([1, 2, 4])
                cells(1:3, e + 2) = corner([3, 4, 2])
                of(e + 1:e + 2) = 2
                e = e + 2
             end if
          end do
       end do
       error(k) = projection_error_cells(elements, of(1:e), points, cells(:, 1:e))
    end do
    rate = log(error(1) / error(2)) / log(2.0_dp)
    write(line,'(a,f5.2,a,es8.1)') 'projection: a mixed mesh of quadrangles and triangles of degree 3 at the rate ', &
         & rate, ', expected 4, error ', error(2)
    call report(abs(rate - 4.0_dp) < 0.25_dp, trim(line), nfail)

  end subroutine check_mixed_projection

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
    case (CELL_PRISM)
       square = product_graph(chain, chain)
       cube   = product_graph(square, chain)
       allocate(points(3, cube % num_vertices()), cells(6, 2 * n**3))
       do i = 1, n + 1
          do j = 1, n + 1
             do k = 1, n + 1
                points(:, cube % vertex_of(square % vertex_of(i, j), k)) = [real(i - 1, dp), real(j - 1, dp), &
                     & real(k - 1, dp)] / n
             end do
          end do
       end do
       ! each cube two prisms, its square split along a diagonal, the
       ! triangle at k below the one at k + 1
       e = 0
       do i = 1, n
          do j = 1, n
             do k = 1, n
                e = e + 1
                cells(:, e) = [at3(cube, square, i, j, k), at3(cube, square, i + 1, j, k), &
                     & at3(cube, square, i, j + 1, k), at3(cube, square, i, j, k + 1), &
                     & at3(cube, square, i + 1, j, k + 1), at3(cube, square, i, j + 1, k + 1)]
                e = e + 1
                cells(:, e) = [at3(cube, square, i + 1, j + 1, k), at3(cube, square, i, j + 1, k), &
                     & at3(cube, square, i + 1, j, k), at3(cube, square, i + 1, j + 1, k + 1), &
                     & at3(cube, square, i, j + 1, k + 1), at3(cube, square, i + 1, j, k + 1)]
             end do
          end do
       end do
    case (CELL_PYRAMID)
       square = product_graph(chain, chain)
       cube   = product_graph(square, chain)
       ! the grid's vertices, then each cube's centre, the apex of its six
       ! pyramids, each on a face of the cube
       allocate(points(3, cube % num_vertices() + n**3), cells(5, 6 * n**3))
       do i = 1, n + 1
          do j = 1, n + 1
             do k = 1, n + 1
                points(:, cube % vertex_of(square % vertex_of(i, j), k)) = [real(i - 1, dp), real(j - 1, dp), &
                     & real(k - 1, dp)] / n
             end do
          end do
       end do
       e = 0
       s = cube % num_vertices()
       do i = 1, n
          do j = 1, n
             do k = 1, n
                s = s + 1
                points(:, s) = [real(i, dp) - 0.5_dp, real(j, dp) - 0.5_dp, real(k, dp) - 0.5_dp] / n
                cells(:, e + 1) = [at3(cube, square, i, j, k), at3(cube, square, i, j + 1, k), &
                     & at3(cube, square, i, j + 1, k + 1), at3(cube, square, i, j, k + 1), s]
                cells(:, e + 2) = [at3(cube, square, i + 1, j, k), at3(cube, square, i + 1, j, k + 1), &
                     & at3(cube, square, i + 1, j + 1, k + 1), at3(cube, square, i + 1, j + 1, k), s]
                cells(:, e + 3) = [at3(cube, square, i, j, k), at3(cube, square, i, j, k + 1), &
                     & at3(cube, square, i + 1, j, k + 1), at3(cube, square, i + 1, j, k), s]
                cells(:, e + 4) = [at3(cube, square, i, j + 1, k), at3(cube, square, i + 1, j + 1, k), &
                     & at3(cube, square, i + 1, j + 1, k + 1), at3(cube, square, i, j + 1, k + 1), s]
                cells(:, e + 5) = [at3(cube, square, i, j, k), at3(cube, square, i + 1, j, k), &
                     & at3(cube, square, i + 1, j + 1, k), at3(cube, square, i, j + 1, k), s]
                cells(:, e + 6) = [at3(cube, square, i, j, k + 1), at3(cube, square, i, j + 1, k + 1), &
                     & at3(cube, square, i + 1, j + 1, k + 1), at3(cube, square, i + 1, j, k + 1), s]
                e = e + 6
             end do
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
  ! The function projected, smooth on the unit box and of no finite
  ! degree along any axis
  !===================================================================!

  real(dp) function f(x)
    real(dp), intent(in) :: x(:)
    f = exp(0.6_dp * x(1)) * cos(1.3_dp * x(1))
    if (size(x) > 1) f = f * exp(-0.4_dp * x(2)) * cos(0.9_dp * x(2))
    if (size(x) > 2) f = f / (1.5_dp + x(3))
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

  !===================================================================!
  ! Returns the name of an element: its cell, and its order or degree
  !===================================================================!

  function element_name(el) result(name)
    type(reference_element), intent(in) :: el
    character(len=:), allocatable       :: name
    character(len=40)                   :: text
    if (el % degree > 1) then
       write(text,'(a,i0)') ', the values of degree ', el % degree
    else
       write(text,'(a,i0)') ' of order ', el % order
    end if
    name = trim(kind_name(el % kind)) // trim(text)
  end function element_name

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
    case (CELL_PRISM)
       name = 'prism'
    case (CELL_PYRAMID)
       name = 'pyramid'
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
