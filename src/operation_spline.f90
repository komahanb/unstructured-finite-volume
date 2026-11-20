!=====================================================================!
! Module that states the splines of a manifold, the bases of
! isogeometric analysis: a patch of B-splines or NURBS of one, two or
! three parameters, in a space of its dimension or more, whose basis
! is the geometry's own, so that the cells are the region exactly. It
! reads no law.
!
! A knot vector of degree p: the nondecreasing knots u_0 .. u_m, the
! basis N_0 .. N_(m-p-1) by Cox and de Boor's recurrence, each a
! piecewise polynomial of degree p, nonnegative, summing to one, and
! continuous with its derivatives to the order p - k across a knot of
! multiplicity k. The spans are the intervals between distinct knots;
! on a span the p + 1 functions N_(i-p) .. N_i are not zero.
!
!      p = 2, knots 0 0 0 1 2 2 2:    N_0   N_1   N_2   N_3
!
!      1 |\.        ./\.        ./|
!        |  \.    ./    \.    ./  |
!        |    \../        \../    |
!      0 +-------------+----------+  u
!        0             1          2
!
! A patch: a knot vector along each parameter, the control points and
! their weights, the basis the tensor product of the knot vectors',
! rational with the weights,
!
!      R_i = w_i N_i / W,   W = sum over the functions of w_j N_j,
!      x(u) = sum over the functions of R_i(u) x_i,
!
! a B-spline patch with every weight one. The control points are
! numbered as the product of the chains of points along the parameters
! (the net), the first parameter outer, and the spans as the product of
! the chains of spans (the cells), so that a span is the vertex of a
! pair of spans and its functions the product of theirs. The derivatives
! of R to the second order are the quotient rule's, and a span is mapped
! by the chain rule of the elements (mapped_point), its basis its own
! geometry.
!
! Several patches. Patches that share faces are joined there: a
! control point of a later patch at the place of an earlier patch's,
! both on the boundary of their nets, is the same point of the region
! (joined_points), so that the basis joined from the patches' bases is
! continuous across the shared face, C0, where the shared control
! points are a face, an edge or a corner of each net with the same
! weights, the two traces one spline.
!
!      patch 1          patch 2
!      o----o----o      o----o----o         o----o----@----o----o
!      |    |    |  +   |    |    |   =     |    |    |    |    |
!      o----o----@      @----o----o         o----o----@----o----o
!                                           @ the shared face's points
!
! A closed net. A patch may close along a parameter, its last control
! points along it its first (create_patch), so that one patch spans a
! ring or a tube. The seam is a face the patch shares with itself, and
! it is joined as two patches' faces are.
!
! Joined C^s, the region's coefficients are those of the joined basis's
! space whose derivatives to the order s are continuous across the
! shared faces (smooth_points): the jumps of the derivatives at points
! of each shared face reduced by Gauss-Jordan, each pivot point a
! combination of the others, the others the region's. C^1 across a
! face, the space approximates at the order p + 1 where each patch is
! C^(p-2) at most across its own knots and the patches meet as bilinear
! maps do.
!
! Refinement. A patch is the same geometry in any space that contains
! its own: knots inserted, the degree raised with every knot's
! multiplicity, or both. Its control points there are its projection in
! L2 onto that space, in the homogeneous coordinates (w x, w) along each
! parameter in turn: exact, the old patch lying in the new space, and
! the Gram matrix of a basis of B-splines invertible whatever its knots.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_spline

  use util_precision             , only : dp
  use util_factorisation         , only : dense_factorisation
  use view_directed_stored       , only : stored_directed_graph
  use view_directed_product      , only : product_graph, FIRST_FACTOR, SECOND_FACTOR
  use operation_reference_element, only : quadrature_rule, mapped_point, CELL_SEGMENT, composed_jets, taylor_indices
  use operation_reference_element, only : taylor_product, taylor_pairs, factorial_of
  use relation_correspondence    , only : correspondence, many_to_one, many_to_many
  use operation_field         , only : continuous_field, heaviside, operator(+), operator(-), operator(*), &
       &                                  operator(**)

  implicit none

  private

  public :: knot_vector, spline_patch, joined_points, smooth_points, spanned_coefficients

  !-------------------------------------------------------------------!
  ! Type that models a knot vector of a degree: the knots u_0 .. u_m
  !-------------------------------------------------------------------!

  type :: knot_vector

     integer               :: degree = 0
     real(dp), allocatable :: knot(:)

   contains

     procedure :: num_functions
     procedure :: num_spans
     procedure :: span_of
     procedure :: span_knot
     procedure :: basis_jets
     procedure :: greville
     procedure :: inserted
     procedure :: elevated
     procedure :: contained
     procedure :: basis_field

  end type knot_vector

  interface knot_vector
     module procedure create_knots
  end interface knot_vector

  !-------------------------------------------------------------------!
  ! Type that models a patch: a knot vector along each parameter, the
  ! control points, one column each in a space of the patch's dimension
  ! or more, and their weights; the net of the control points and the
  ! cells, the spans, each the product of the chains along the
  ! parameters, the plane of the first two and its product with the
  ! third, a chain past the patch's dimension of one vertex; closed(a)
  ! where the net closes along the parameter a, its last control points
  ! along it its first
  !-------------------------------------------------------------------!

  type :: spline_patch

     integer                        :: dimension = 0
     type(knot_vector), allocatable :: axis(:)
     real(dp)         , allocatable :: point(:,:)
     real(dp)         , allocatable :: weight(:)
     logical                        :: closed(3) = .false.
     type(product_graph)            :: net_plane, net
     type(product_graph)            :: cell_plane, cells

   contains

     procedure :: num_points
     procedure :: num_cells
     procedure :: num_local
     procedure :: point_index
     procedure :: net_indices
     procedure :: span_functions
     procedure :: mapped
     procedure :: jets_at
     procedure :: position_at
     procedure :: refined

     procedure, private, non_overridable :: span_indices
     procedure, private, non_overridable :: functions_of
     procedure, private, non_overridable :: point_jets
     procedure, private, non_overridable :: tensor_derivative
     procedure, private, non_overridable :: tensor_jets
  end type spline_patch

  interface spline_patch
     module procedure create_patch
     module procedure create_box_patch
  end interface spline_patch

contains

  !===================================================================!
  ! Creates a knot vector of a degree from its knots, nondecreasing,
  ! each of a multiplicity at most p + 1
  !===================================================================!

  function create_knots(degree, knots) result(this)

    integer , intent(in) :: degree
    real(dp), intent(in) :: knots(:)
    type(knot_vector)    :: this

    integer :: k, run

    if (degree < 0 .or. size(knots) < 2 * degree + 2) then
       error stop 'operation_spline: a knot vector of degree p has 2 p + 2 knots at least'
    end if
    if (any(knots(2:) < knots(:size(knots) - 1))) then
       error stop 'operation_spline: the knots are nondecreasing'
    end if
    run = 1
    do k = 2, size(knots)
       run = merge(run + 1, 1, knots(k) == knots(k - 1))
       if (run > degree + 1) error stop 'operation_spline: a knot is of a multiplicity p + 1 at most'
    end do
    this % degree = degree
    allocate(this % knot(0:size(knots) - 1))
    this % knot = knots

  end function create_knots

  !===================================================================!
  ! Returns the number of basis functions, m - p
  !===================================================================!

  pure integer function num_functions(this)
    class(knot_vector), intent(in) :: this
    num_functions = ubound(this % knot, 1) - this % degree
  end function num_functions

  !===================================================================!
  ! Returns the number of spans, the intervals between distinct knots
  ! of the basis's domain
  !===================================================================!

  pure integer function num_spans(this)
    class(knot_vector), intent(in) :: this
    integer                        :: i
    num_spans = 0
    do i = this % degree, this % num_functions() - 1
       if (this % knot(i + 1) > this % knot(i)) num_spans = num_spans + 1
    end do
  end function num_spans

  !===================================================================!
  ! Returns the knot index i of the k-th span, u_i <= u < u_(i+1)
  !===================================================================!

  pure integer function span_knot(this, k) result(i)
    class(knot_vector), intent(in) :: this
    integer           , intent(in) :: k
    integer                        :: count
    count = 0
    do i = this % degree, this % num_functions() - 1
       if (this % knot(i + 1) > this % knot(i)) count = count + 1
       if (count == k) return
    end do
  end function span_knot

  !===================================================================!
  ! Returns the knot index i of the span holding u, u_i <= u < u_(i+1),
  ! the last span holding the end of the domain; past either end of the
  ! domain, the span at that end
  !===================================================================!

  pure integer function span_of(this, u) result(i)
    class(knot_vector), intent(in) :: this
    real(dp)          , intent(in) :: u
    integer                        :: low, high, mid, n
    n = this % num_functions()
    if (u >= this % knot(n)) then
       i = n - 1
       do while (this % knot(i) == this % knot(i + 1))
          i = i - 1
       end do
       return
    end if
    if (u < this % knot(this % degree)) then
       i = this % degree
       do while (this % knot(i) == this % knot(i + 1))
          i = i + 1
       end do
       return
    end if
    low  = this % degree
    high = n
    mid  = (low + high) / 2
    do while (u < this % knot(mid) .or. u >= this % knot(mid + 1))
       if (u < this % knot(mid)) then
          high = mid
       else
          low = mid
       end if
       mid = (low + high) / 2
    end do
    i = mid
  end function span_of

  !===================================================================!
  ! Returns the p + 1 functions N_(i-p) .. N_i not zero on the span of
  ! knot index i, and their derivatives to the order n at u:
  ! ders(k, j) the k-th derivative of N_(i-p+j), by the triangular table
  ! of Cox and de Boor's recurrence (Piegl and Tiller, A2.3)
  !===================================================================!

  pure function basis_jets(this, i, u, n) result(ders)

    class(knot_vector), intent(in) :: this
    integer           , intent(in) :: i, n
    real(dp)          , intent(in) :: u
    real(dp)                       :: ders(0:n, 0:this % degree)

    real(dp) :: ndu(0:this % degree, 0:this % degree), a(0:1, 0:this % degree)
    real(dp) :: left(0:this % degree), right(0:this % degree), saved, temp, d
    integer  :: p, j, r, k, s1, s2, rk, pk, j1, j2, t

    p = this % degree
    ndu(0, 0) = 1.0_dp
    do j = 1, p
       left(j)  = u - this % knot(i + 1 - j)
       right(j) = this % knot(i + j) - u
       saved = 0.0_dp
       do r = 0, j - 1
          ndu(j, r) = right(r + 1) + left(j - r)
          temp      = ndu(r, j - 1) / ndu(j, r)
          ndu(r, j) = saved + right(r + 1) * temp
          saved     = left(j - r) * temp
       end do
       ndu(j, j) = saved
    end do
    ders = 0.0_dp
    do j = 0, p
       ders(0, j) = ndu(j, p)
    end do
    do r = 0, p
       s1 = 0
       s2 = 1
       a  = 0.0_dp
       a(0, 0) = 1.0_dp
       do k = 1, min(n, p)
          d  = 0.0_dp
          rk = r - k
          pk = p - k
          if (r >= k) then
             a(s2, 0) = a(s1, 0) / ndu(pk + 1, rk)
             d = a(s2, 0) * ndu(rk, pk)
          end if
          j1 = merge(1, -rk, rk >= -1)
          j2 = merge(k - 1, p - r, r - 1 <= pk)
          do j = j1, j2
             a(s2, j) = (a(s1, j) - a(s1, j - 1)) / ndu(pk + 1, rk + j)
             d = d + a(s2, j) * ndu(rk + j, pk)
          end do
          if (r <= pk) then
             a(s2, k) = -a(s1, k - 1) / ndu(pk + 1, r)
             d = d + a(s2, k) * ndu(r, pk)
          end if
          ders(k, r) = d
          t  = s1
          s1 = s2
          s2 = t
       end do
    end do
    r = p
    do k = 1, min(n, p)
       ders(k, :) = ders(k, :) * real(r, dp)
       r = r * (p - k)
    end do

  end function basis_jets

  !===================================================================!
  ! Returns the Greville abscissae, the average of the p knots after
  ! the first of each function, its midpoint at degree zero
  !===================================================================!

  pure function greville(this) result(g)
    class(knot_vector), intent(in) :: this
    real(dp)                       :: g(this % num_functions())
    integer                        :: j, p
    p = this % degree
    do j = 0, this % num_functions() - 1
       if (p == 0) then
          g(j + 1) = 0.5_dp * (this % knot(j) + this % knot(j + 1))
       else
          g(j + 1) = sum(this % knot(j + 1:j + p)) / real(p, dp)
       end if
    end do
  end function greville

  !===================================================================!
  ! Returns the knot vector with the knots given inserted
  !===================================================================!

  function inserted(this, knots) result(refined)
    class(knot_vector), intent(in) :: this
    real(dp)          , intent(in) :: knots(:)
    type(knot_vector)              :: refined
    real(dp), allocatable          :: all(:)
    integer                        :: k, j
    all = [this % knot, knots]
    do k = 2, size(all)
       do j = k, 2, -1
          if (all(j) >= all(j - 1)) exit
          all(j - 1:j) = [all(j), all(j - 1)]
       end do
    end do
    refined = knot_vector(this % degree, all)
  end function inserted

  !===================================================================!
  ! Returns the knot vector of the degree one higher, every distinct
  ! knot's multiplicity one higher, so that the continuity across each
  ! is as it was
  !===================================================================!

  function elevated(this) result(raised)
    class(knot_vector), intent(in) :: this
    type(knot_vector)              :: raised
    real(dp), allocatable          :: all(:)
    integer                        :: k
    all = [this % knot(0)]
    do k = 1, ubound(this % knot, 1)
       if (this % knot(k) /= this % knot(k - 1)) all = [all, this % knot(k - 1)]
       all = [all, this % knot(k)]
    end do
    all = [all, this % knot(ubound(this % knot, 1))]
    raised = knot_vector(this % degree + 1, all)
  end function elevated

  !===================================================================!
  ! Returns true if the space of this knot vector lies in the space of
  ! the other: the same domain, the other's degree as high or higher,
  ! and each knot inside the domain of a multiplicity in the other at
  ! least its own plus the rise of the degree, so that no derivative
  ! continuous in this space jumps in the other (the space on the domain
  ! is the piecewise polynomials of the degree and those continuities,
  ! after Curry and Schoenberg)
  !===================================================================!

  pure logical function contained(this, other)
    class(knot_vector), intent(in) :: this, other
    real(dp)                       :: low, high
    integer                        :: k, rise
    low  = this % knot(this % degree)
    high = this % knot(this % num_functions())
    rise = other % degree - this % degree
    contained = rise >= 0 .and. other % knot(other % degree) == low .and. &
         &      other % knot(other % num_functions()) == high
    if (.not. contained) return
    do k = this % degree + 1, this % num_functions() - 1
       if (this % knot(k) <= low .or. this % knot(k) >= high) cycle
       if (count(other % knot == this % knot(k)) < count(this % knot == this % knot(k)) + rise) contained = .false.
    end do
  end function contained

  !===================================================================!
  ! Returns the spline function N_i of the knots as a field of the
  ! coordinate z, or its derivative of the order given along z, over the
  ! spans on which it is not zero. On each span the Taylor expansion of
  ! its polynomial about the span's middle, of the degree of the knots,
  ! is exact, and its derivative the derivative of that polynomial: the
  ! windows of the spans contribute no measure where N_i is continuous,
  ! up to the order q - 1 of its continuity. The first span is open
  ! below and the last above, so that the ends of the domain are
  ! covered.
  !===================================================================!

  function basis_field(this, z, i, order) result(f)

    class(knot_vector)    , intent(in)           :: this
    type(continuous_field), intent(in)           :: z
    integer               , intent(in)           :: i
    integer               , intent(in), optional :: order   ! of the derivative along z, 0 if absent
    type(continuous_field)                       :: f

    type(continuous_field) :: piece, window
    real(dp), allocatable  :: jets(:,:)
    real(dp)               :: middle
    integer                :: k, s, q, m, d

    ! the order of the derivative, at most the degree
    d = 0
    if (present(order)) d = order
    if (d > this % degree) error stop 'operation_spline: a derivative of N_i above its degree is a measure'

    ! each span on which N_i is not zero, its polynomial's derivative
    ! about the span's middle in a window of the span
    q = this % degree
    f = 0.0_dp * z
    do k = 1, this % num_spans()
       s = this % span_knot(k)
       if (i < s - q .or. i > s) cycle
       middle = (this % knot(s) + this % knot(s + 1)) / 2.0_dp
       jets   = this % basis_jets(s, middle, q)
       piece  = jets(d + 1, i - s + q + 1) + 0.0_dp * z
       do m = 1, q - d
          piece = piece + (jets(m + d + 1, i - s + q + 1) / factorial_of([m])) * (z - middle)**m
       end do
       if (k == 1) then
          window = 1.0_dp - heaviside(z - this % knot(s + 1))
       else if (k == this % num_spans()) then
          window = heaviside(z - this % knot(s))
       else
          window = heaviside(z - this % knot(s)) - heaviside(z - this % knot(s + 1))
       end if
       f = f + window * piece
    end do

  end function basis_field

  !===================================================================!
  ! Creates a patch: a knot vector along each parameter, the control
  ! points, one column each, the first parameter outer, and their
  ! weights, one each when absent; the net and the cells. With closed,
  ! one flag a parameter, the net closes along each parameter flagged:
  ! its last control points along it are its first, at the same places
  ! with the same weights, and the patch is joined to itself there
  ! (joined_points). Invalid input: a closed parameter whose knot vector
  ! is not open at both ends, its end functions one there, or whose
  ! first and last control points are apart or of other weights.
  !===================================================================!

  function create_patch(axes, point, weight, closed) result(this)

    type(knot_vector), intent(in)           :: axes(:)
    real(dp)         , intent(in)           :: point(:,:)
    real(dp)         , intent(in), optional :: weight(:)
    logical          , intent(in), optional :: closed(:)
    type(spline_patch)                      :: this

    type(stored_directed_graph) :: chains(3), spans(3)
    integer                     :: a, n, k, j, v, w, index(3)
    real(dp)                    :: tolerance

    this % dimension = size(axes)
    if (this % dimension < 1 .or. this % dimension > 3 .or. size(point, 1) < this % dimension) then
       error stop 'operation_spline: a patch is of one, two or three parameters, in a space of its dimension or more'
    end if
    this % axis = axes
    if (size(point, 2) /= product([(axes(a) % num_functions(), a = 1, size(axes))])) then
       error stop 'operation_spline: a patch has a control point per function of its basis'
    end if
    this % point = point
    if (present(weight)) then
       if (size(weight) /= size(point, 2) .or. any(weight <= 0.0_dp)) then
          error stop 'operation_spline: a patch has a positive weight per control point'
       end if
       this % weight = weight
    else
       allocate(this % weight(size(point, 2)), source=1.0_dp)
    end if
    do a = 1, 3
       n = 1
       k = 1
       if (a <= this % dimension) then
          n = axes(a) % num_functions()
          k = axes(a) % num_spans()
       end if
       chains(a) = stored_directed_graph(n, tails=[(j, j = 1, n - 1)], heads=[(j, j = 2, n)])
       spans(a)  = stored_directed_graph(k, tails=[(j, j = 1, k - 1)], heads=[(j, j = 2, k)])
    end do
    this % net_plane  = product_graph(chains(1), chains(2))
    this % net        = product_graph(this % net_plane, chains(3))
    this % cell_plane = product_graph(spans(1), spans(2))
    this % cells      = product_graph(this % cell_plane, spans(3))
    if (.not. present(closed)) return
    if (size(closed) /= this % dimension) then
       error stop 'operation_spline: a patch states whether its net closes along each of its parameters'
    end if
    this % closed(1:this % dimension) = closed
    tolerance = 1.0e-10_dp * max(maxval(maxval(point, 2) - minval(point, 2)), 1.0_dp)
    do a = 1, this % dimension
       if (.not. closed(a)) cycle
       associate (knots => axes(a) % knot, p => axes(a) % degree)
         if (count(knots == knots(0)) /= p + 1 .or. count(knots == knots(ubound(knots, 1))) /= p + 1) then
            error stop 'operation_spline: a net closes along a parameter whose knot vector is open at both ends, &
                 &its first and last knots of the multiplicity p + 1'
         end if
       end associate
       ! each last control point along a and the first of its line
       do w = 1, this % num_points()
          index = this % net_indices(w)
          if (index(a) /= axes(a) % num_functions()) cycle
          index(a) = 1
          v = this % point_index(index(1:this % dimension))
          if (maxval(abs(point(:, w) - point(:, v))) > tolerance .or. &
               & abs(this % weight(w) - this % weight(v)) > 1.0e-12_dp * this % weight(v)) then
             error stop 'operation_spline: a net closes along a parameter where its last control points are its &
                  &first, at the same places with the same weights'
          end if
       end do
    end do

  end function create_patch

  !===================================================================!
  ! Creates the patch of the box [lower, upper] of the degree p, of
  ! spans(a) equal spans along each axis a: its knots open at both ends,
  ! k / spans(a) between, and its control points at the images of their
  ! Greville abscissae, so that the map of the parameters is the
  ! identity scaled, x_a = lower_a + (upper_a - lower_a) u_a. Invalid
  ! input: a box of more than three dimensions, or of upper not above
  ! lower, a degree below one or a division below one.
  !===================================================================!

  function create_box_patch(lower, upper, degree, spans) result(this)

    real(dp), intent(in) :: lower(:), upper(:)
    integer , intent(in) :: degree, spans(:)
    type(spline_patch)   :: this

    type(knot_vector)     :: axes(size(spans))
    real(dp), allocatable :: point(:,:), g(:)
    integer               :: n(3), index(3), a, i, k, w

    if (size(spans) < 1 .or. size(spans) > 3 .or. size(lower) /= size(spans) .or. size(upper) /= size(spans)) then
       error stop 'operation_spline: a box patch is of one, two or three dimensions'
    end if
    if (any(upper <= lower) .or. degree < 1 .or. any(spans < 1)) then
       error stop 'operation_spline: a box patch is of upper above lower, a degree and a span or more'
    end if
    n = 1
    do a = 1, size(spans)
       axes(a) = create_knots(degree, [spread(0.0_dp, 1, degree + 1), [(real(k, dp) / spans(a), k = 1, spans(a) - 1)], &
            &                          spread(1.0_dp, 1, degree + 1)])
       n(a) = axes(a) % num_functions()
    end do
    allocate(point(size(spans), product(n)))
    do w = 1, product(n)
       ! the first parameter outer
       index(3) = mod(w - 1, n(3)) + 1
       index(2) = mod((w - 1) / n(3), n(2)) + 1
       index(1) = (w - 1) / (n(2) * n(3)) + 1
       do a = 1, size(spans)
          g = axes(a) % greville()
          point(a, w) = lower(a) + (upper(a) - lower(a)) * g(index(a))
       end do
    end do
    this = create_patch(axes, point)

  end function create_box_patch

  !===================================================================!
  ! Returns the number of control points
  !===================================================================!

  pure integer function num_points(this)
    class(spline_patch), intent(in) :: this
    num_points = size(this % point, 2)
  end function num_points

  !===================================================================!
  ! Returns the number of cells, the spans
  !===================================================================!

  pure integer function num_cells(this)
    class(spline_patch), intent(in) :: this
    num_cells = this % cells % num_vertices()
  end function num_cells

  !===================================================================!
  ! Returns the number of functions not zero on a span, the product of
  ! p + 1 along the parameters
  !===================================================================!

  pure integer function num_local(this)
    class(spline_patch), intent(in) :: this
    integer                         :: a
    num_local = product([(this % axis(a) % degree + 1, a = 1, this % dimension)])
  end function num_local

  !===================================================================!
  ! Returns the control point of the indices given along the
  ! parameters, the vertex of the net
  !===================================================================!

  pure integer function point_index(this, index) result(v)
    class(spline_patch), intent(in) :: this
    integer            , intent(in) :: index(:)
    integer                         :: i(3)
    i = 1
    i(1:size(index)) = index
    v = this % net % vertex_of(this % net_plane % vertex_of(i(1), i(2)), i(3))
  end function point_index

  !===================================================================!
  ! Returns the indices along the parameters of the control point v,
  ! the members of the vertex v of the net, one past the patch's
  ! dimension
  !===================================================================!

  pure function net_indices(this, v) result(index)
    class(spline_patch), intent(in) :: this
    integer            , intent(in) :: v
    integer                         :: index(3), plane
    plane = this % net % member(FIRST_FACTOR, v)
    index = [this % net_plane % member(FIRST_FACTOR, plane), this % net_plane % member(SECOND_FACTOR, plane), &
         &   this % net % member(SECOND_FACTOR, v)]
  end function net_indices

  !===================================================================!
  ! Returns the span indices along the parameters of the cell e, the
  ! members of the vertex e of the cells
  !===================================================================!

  pure function span_indices(this, e) result(s)
    class(spline_patch), intent(in) :: this
    integer           , intent(in) :: e
    integer                        :: s(3), plane
    plane = this % cells % member(FIRST_FACTOR, e)
    s     = [this % cell_plane % member(FIRST_FACTOR, plane), this % cell_plane % member(SECOND_FACTOR, plane), &
         &   this % cells % member(SECOND_FACTOR, e)]
  end function span_indices

  !===================================================================!
  ! Returns the control points of the functions not zero on the cell
  ! e, the product of the p + 1 along each parameter, the first outer
  !===================================================================!

  function span_functions(this, e) result(global)

    class(spline_patch), intent(in) :: this
    integer            , intent(in) :: e
    integer, allocatable            :: global(:)

    integer :: s(3), knot(3), a

    s    = this % span_indices(e)
    knot = 0
    do a = 1, this % dimension
       knot(a) = this % axis(a) % span_knot(s(a))
    end do
    global = this % functions_of(knot)

  end function span_functions

  !===================================================================!
  ! Returns the control points of the functions not zero on the span of
  ! knot index knot(a) along each parameter a, the product of the
  ! p + 1 along each, the first outer
  !===================================================================!

  pure function functions_of(this, knot) result(global)

    class(spline_patch), intent(in) :: this
    integer           , intent(in) :: knot(3)
    integer, allocatable           :: global(:)

    integer :: first(3), extent(3), l1, l2, l3, c, a

    first  = 1
    extent = 1
    do a = 1, this % dimension
       first(a)  = knot(a) - this % axis(a) % degree + 1
       extent(a) = this % axis(a) % degree + 1
    end do
    allocate(global(product(extent)))
    c = 0
    do l1 = 0, extent(1) - 1
       do l2 = 0, extent(2) - 1
          do l3 = 0, extent(3) - 1
             c = c + 1
             global(c) = this % point_index([first(1) + l1, first(2) + l2, first(3) + l3])
          end do
       end do
    end do

  end function functions_of

  !===================================================================!
  ! Returns the basis of the cell e at the points of a rule of its
  ! parameters' box, each point xi of [0, 1]^d the parameters
  ! u = u_i + (u_(i+1) - u_i) xi along each, mapped as the elements map
  ! a cell (mapped_point), the patch's rational basis its own geometry:
  ! the weight, the position, jet(b, c, q) the derivative beta(:, b)
  ! along x of the function c, the control point of each function
  ! (global), and the tangent and the curvature where given, each
  ! point formed by point_jets
  !===================================================================!

  subroutine mapped(this, e, rule, beta, weight, position, jet, global, tangent, curvature)

    class(spline_patch)  , intent(in)            :: this
    integer              , intent(in)            :: e
    type(quadrature_rule), intent(in)            :: rule
    integer              , intent(in)            :: beta(:,:)
    real(dp), allocatable, intent(out)           :: weight(:), position(:,:), jet(:,:,:)
    integer , allocatable, intent(out)           :: global(:)
    real(dp), allocatable, intent(out), optional :: tangent(:,:,:), curvature(:,:,:)

    real(dp), allocatable :: t(:,:), h(:,:)
    integer , allocatable :: set(:,:)
    type(many_to_many)    :: pairs
    real(dp)              :: u(3), span(3)
    integer               :: s(3), knot(3), d, n, nh, q, a

    d  = this % dimension
    n  = size(this % point, 1)
    nh = d * (d + 1) / 2
    if (size(rule % point, 1) /= d .or. size(beta, 1) /= n) then
       error stop 'operation_spline: a rule of the parameters, and the derivatives along the space of the points'
    end if
    s    = this % span_indices(e)
    knot = 0
    u    = 0.0_dp
    span = 1.0_dp
    do a = 1, d
       knot(a) = this % axis(a) % span_knot(s(a))
       span(a) = this % axis(a) % knot(knot(a) + 1) - this % axis(a) % knot(knot(a))
    end do
    global = this % functions_of(knot)
    allocate(weight(rule % num_points()), position(n, rule % num_points()))
    allocate(jet(size(beta, 2), size(global), rule % num_points()), t(n, d), h(n, nh))
    if (present(tangent)) allocate(tangent(n, d, rule % num_points()))
    if (present(curvature)) allocate(curvature(n, nh, rule % num_points()))
    ! the Taylor jets of the derivatives above the second, once a cell
    set   = taylor_indices(d, maxval(sum(beta, dim=1)))
    pairs = taylor_pairs(set)
    do q = 1, rule % num_points()
       do a = 1, d
          u(a) = this % axis(a) % knot(knot(a)) + span(a) * rule % point(a, q)
       end do
       call this % point_jets(knot, u, global, beta, set, pairs, rule % weight(q) * product(span(1:d)), weight(q), &
            & position(:, q), jet(:, :, q), t, h)
       if (present(tangent)) tangent(:, :, q) = t
       if (present(curvature)) curvature(:, :, q) = h
    end do

  end subroutine mapped

  !===================================================================!
  ! Returns the basis at the parameters u, as mapped returns it at a
  ! point of a rule: jet(b, c) the derivative beta(:, b) along x of
  ! the function of the control point global(c), the functions not
  ! zero on the span holding u along each parameter, and the tangent
  ! dx/du there where given
  !===================================================================!

  subroutine jets_at(this, u, beta, jet, global, tangent)

    class(spline_patch)  , intent(in)            :: this
    real(dp)             , intent(in)            :: u(:)
    integer              , intent(in)            :: beta(:,:)
    real(dp), allocatable, intent(out)           :: jet(:,:)
    integer , allocatable, intent(out)           :: global(:)
    real(dp), allocatable, intent(out), optional :: tangent(:,:)

    real(dp), allocatable :: t(:,:), h(:,:), position(:)
    integer , allocatable :: set(:,:)
    real(dp)              :: v(3), weight
    integer               :: knot(3), d, n, a

    d = this % dimension
    n = size(this % point, 1)
    if (size(u) /= d .or. size(beta, 1) /= n) then
       error stop 'operation_spline: the parameters of the patch, and the derivatives along the space of the points'
    end if
    knot = 0
    v    = 0.0_dp
    do a = 1, d
       knot(a) = this % axis(a) % span_of(u(a))
       v(a)    = u(a)
    end do
    global = this % functions_of(knot)
    allocate(jet(size(beta, 2), size(global)), position(n), t(n, d), h(n, d * (d + 1) / 2))
    set = taylor_indices(d, maxval(sum(beta, dim=1)))
    call this % point_jets(knot, v, global, beta, set, taylor_pairs(set), 1.0_dp, weight, position, jet, t, h)
    if (present(tangent)) tangent = t

  end subroutine jets_at

  !===================================================================!
  ! Forms the basis of the functions global, not zero on the spans of
  ! knot indices knot, at the parameters u, mapped as the elements map
  ! a cell (mapped_point), the patch's rational basis its own
  ! geometry: the weight of the point of a rule of weight rule_weight
  ! in the parameters, the position, jet(b, c) the derivative
  ! beta(:, b) along x of the function c, the tangent and the
  ! curvature. The derivatives of R_i = w_i N_i / W along the
  ! parameters are the quotient rule's:
  !
  !      R_a  = w_i (N_a W - N W_a) / W^2
  !      R_ab = w_i (N_ab / W - (N_a W_b + N_b W_a + N W_ab) / W^2
  !                  + 2 N W_a W_b / W^3)
  !===================================================================!

  subroutine point_jets(this, knot, u, global, beta, set, pairs, rule_weight, weight, position, jet, t, h)

    class(spline_patch), intent(in)  :: this
    integer              , intent(in)  :: knot(3), global(:), beta(:,:), set(:,:)
    class(correspondence), intent(in)  :: pairs
    real(dp)          , intent(in)  :: u(3), rule_weight
    real(dp)          , intent(out) :: weight, position(:), jet(:,:), t(:,:), h(:,:)

    real(dp), allocatable :: ders(:,:,:), n0(:), n1(:,:), n2(:,:), r0(:), r1(:,:), r2(:,:), w(:)
    real(dp), allocatable :: low_jet(:,:), high_jet(:,:), taylor(:,:), reciprocal(:), shift(:), term(:)
    integer , allocatable :: low(:), high(:)
    real(dp)              :: big_w, big_w1(3), big_w2(6)
    integer               :: d, nl, nh, a, b, k, pmax, top, c

    d    = this % dimension
    nl   = size(global)
    nh   = d * (d + 1) / 2
    w    = this % weight(global)
    pmax = maxval([(this % axis(a) % degree, a = 1, d)])
    allocate(ders(0:2, 0:pmax, 3), source=0.0_dp)
    allocate(n0(nl), n1(d, nl), n2(nh, nl), r0(nl), r1(d, nl), r2(nh, nl))
    do a = 1, d
       ders(:, 0:this % axis(a) % degree, a) = this % axis(a) % basis_jets(knot(a), u(a), 2)
    end do
    ! the tensor products, the first parameter outer
    call this % tensor_jets(ders, n0, n1, n2)
    ! the rational basis
    big_w  = dot_product(w, n0)
    big_w1 = 0.0_dp
    big_w2 = 0.0_dp
    do a = 1, d
       big_w1(a) = dot_product(w, n1(a, :))
    end do
    do k = 1, nh
       big_w2(k) = dot_product(w, n2(k, :))
    end do
    r0 = w * n0 / big_w
    do a = 1, d
       r1(a, :) = w * (n1(a, :) * big_w - n0 * big_w1(a)) / big_w**2
    end do
    k = 0
    do a = 1, d
       do b = a, d
          k = k + 1
          r2(k, :) = w * (n2(k, :) / big_w - (n1(a, :) * big_w1(b) + n1(b, :) * big_w1(a) + n0 * big_w2(k)) &
               & / big_w**2 + 2.0_dp * n0 * big_w1(a) * big_w1(b) / big_w**3)
       end do
    end do
    low  = pack([(k, k = 1, size(beta, 2))], sum(beta, dim=1) <= 2)
    high = pack([(k, k = 1, size(beta, 2))], sum(beta, dim=1) > 2)
    allocate(low_jet(size(low), nl))
    call mapped_point(this % point(:, global), rule_weight, r0, r1, r2, r0, r1, r2, beta(:, low), weight, position, &
         & low_jet, t, h)
    jet(low, :) = low_jet
    if (size(high) == 0) return
    ! above the second, the Taylor jets: the rational basis's, w_i N_i
    ! times the series of 1 / W, composed with the patch's own map
    if (size(this % point, 1) /= d) then
       error stop 'operation_spline: a patch in a space of a higher dimension than its own has the derivatives of &
            &its basis along it to the second; above, they are covariant derivatives, which the map does not form'
    end if
    top = maxval(sum(beta, dim=1))
    deallocate(ders)
    allocate(ders(0:top, 0:pmax, 3), source=0.0_dp)
    do a = 1, d
       ders(:, 0:this % axis(a) % degree, a) = this % axis(a) % basis_jets(knot(a), u(a), top)
    end do
    allocate(taylor(size(set, 2), nl), reciprocal(size(set, 2)), shift(size(set, 2)), term(size(set, 2)))
    do k = 1, size(set, 2)
       taylor(k, :) = this % tensor_derivative(ders, set(:, k)) / factorial_of(set(:, k))
    end do
    ! 1 / W = (1 / W0) sum over m of (-delta)^m, delta = W / W0 - 1
    shift    = matmul(taylor, w) / dot_product(taylor(1, :), w)
    shift(1) = 0.0_dp
    term       = 0.0_dp
    term(1)    = 1.0_dp
    reciprocal = term
    do k = 1, top
       term       = -taylor_product(term, shift, pairs)
       reciprocal = reciprocal + term
    end do
    reciprocal = reciprocal / dot_product(taylor(1, :), w)
    do c = 1, nl
       taylor(:, c) = w(c) * taylor_product(taylor(:, c), reciprocal, pairs)
    end do
    allocate(high_jet(size(high), nl))
    call composed_jets(this % point(:, global), taylor, taylor, set, beta(:, high), high_jet, pairs=pairs)
    jet(high, :) = high_jet

  end subroutine point_jets

  !===================================================================!
  ! Returns the tensor product of the parameters' derivatives of the
  ! orders gamma, of every function not zero on the span, the first
  ! parameter outer; ders(k, j, a) the k-th derivative of the j-th
  ! function along the parameter a
  !===================================================================!

  pure function tensor_derivative(this, ders, gamma) result(values)

    class(spline_patch), intent(in) :: this
    real(dp)           , intent(in) :: ders(0:, 0:, :)
    integer            , intent(in) :: gamma(:)
    real(dp), allocatable           :: values(:)

    integer :: extent(3), l1, l2, l3, i, d

    d      = this % dimension
    extent = 1
    do i = 1, d
       extent(i) = this % axis(i) % degree + 1
    end do
    allocate(values(product(extent)))
    i = 0
    do l1 = 0, extent(1) - 1
       do l2 = 0, extent(2) - 1
          do l3 = 0, extent(3) - 1
             i = i + 1
             values(i) = ders(gamma(1), l1, 1)
             if (d >= 2) values(i) = values(i) * ders(gamma(2), l2, 2)
             if (d >= 3) values(i) = values(i) * ders(gamma(3), l3, 3)
          end do
       end do
    end do

  end function tensor_derivative

  !===================================================================!
  ! Forms the tensor products of the parameters' functions at a point:
  ! the values, the slopes along each parameter and the second
  ! derivatives of each pair a <= b in turn, the functions the first
  ! parameter outer; ders(k, j, a) the k-th derivative of the j-th
  ! function along the parameter a
  !===================================================================!

  pure subroutine tensor_jets(this, ders, n0, n1, n2)

    class(spline_patch), intent(in)  :: this
    real(dp)          , intent(in)  :: ders(0:, 0:, :)
    real(dp)          , intent(out) :: n0(:), n1(:,:), n2(:,:)

    integer :: d, a, b, k, order(3)

    ! the values, then the slopes along each parameter
    d  = this % dimension
    n0 = this % tensor_derivative(ders, [0, 0, 0])
    do a = 1, d
       order    = 0
       order(a) = 1
       n1(a, :) = this % tensor_derivative(ders, order)
    end do

    ! the second derivatives of each pair a <= b in turn
    k = 0
    do a = 1, d
       do b = a, d
          k = k + 1
          order    = 0
          order(a) = order(a) + 1
          order(b) = order(b) + 1
          n2(k, :) = this % tensor_derivative(ders, order)
       end do
    end do

  end subroutine tensor_jets

  !===================================================================!
  ! Returns the point of the patch at the parameters u
  !===================================================================!

  function position_at(this, u) result(x)

    class(spline_patch), intent(in) :: this
    real(dp)           , intent(in) :: u(:)
    real(dp), allocatable           :: x(:)

    real(dp), allocatable :: ders(:,:,:), basis(:), w(:)
    integer , allocatable :: global(:)
    integer               :: knot(3), a, pmax

    ! the functions not zero at u, and their values
    pmax = maxval([(this % axis(a) % degree, a = 1, this % dimension)])
    allocate(ders(0:0, 0:pmax, 3), source=0.0_dp)
    knot = 0
    do a = 1, this % dimension
       knot(a) = this % axis(a) % span_of(u(a))
       ders(:, 0:this % axis(a) % degree, a) = this % axis(a) % basis_jets(knot(a), u(a), 0)
    end do
    global = this % functions_of(knot)
    basis  = this % tensor_derivative(ders, [0, 0, 0])

    ! the control points combined by the rational basis
    w = this % weight(global)
    x = matmul(this % point(:, global), w * basis) / dot_product(w, basis)

  end function position_at

  !===================================================================!
  ! Returns the patch in the space of the knot vector given along the
  ! parameter a, which contains the patch's own there (knots inserted,
  ! the degree raised, or both): the homogeneous control points (w x, w)
  ! of each line of the net along a projected in L2 onto the new basis
  ! N^new over the parameter's domain,
  !
  !      sum_j (N_k^new, N_j^new) H_j^new  =  sum_j (N_k^new, N_j) H_j,
  !
  ! the integrals by the Gauss-Legendre rule of p + 1 points on each new
  ! span, which lies in a span of the old: exact, the old patch lying in
  ! the new space, the Gram matrix invertible whatever the knots, a knot
  ! of multiplicity p + 1 among them; at an end where both knot vectors
  ! are open, the end control point is set as it was, the patch's point
  ! there, to every digit, and a net closed along a parameter stays
  ! closed. Invalid input: a knot vector whose space does not contain
  ! the patch's own (contained).
  !===================================================================!

  function refined(this, a, axis) result(finer)

    class(spline_patch), intent(in) :: this
    integer            , intent(in) :: a
    type(knot_vector)  , intent(in) :: axis
    type(spline_patch)              :: finer

    type(dense_factorisation)      :: factors
    type(knot_vector), allocatable :: axes(:)
    type(quadrature_rule)          :: rule
    real(dp), allocatable :: gram(:,:), old(:,:), homogeneous(:,:), line(:), solved(:)
    real(dp), allocatable :: point(:,:), weight(:), row_new(:,:), row_old(:,:)
    real(dp)              :: u, length
    integer               :: n_old, n_new, p_old, p_new, s, q, k, j, i, i_old, c, idx(3), lines(3), m, comp, ncomp, v
    integer               :: i1, i2, i3

    if (.not. this % axis(a) % contained(axis)) then
       error stop 'operation_spline: a patch is refined into a space that contains its own: the same domain, a &
            &degree as high or higher, and each knot inside the domain of a multiplicity raised as the degree'
    end if
    n_old = this % axis(a) % num_functions()
    n_new = axis % num_functions()
    p_old = this % axis(a) % degree
    p_new = axis % degree
    rule  = quadrature_rule(CELL_SEGMENT, p_new + 1)
    allocate(gram(n_new, n_new), old(n_new, n_old), source=0.0_dp)
    ! the jets assigned into arrays of the bounds of the result, which
    ! keep them
    allocate(row_new(0:0, 0:p_new), row_old(0:0, 0:p_old))
    do s = 1, axis % num_spans()
       i      = axis % span_knot(s)
       length = axis % knot(i + 1) - axis % knot(i)
       do q = 1, rule % num_points()
          u       = axis % knot(i) + length * rule % point(1, q)
          row_new = axis % basis_jets(i, u, 0)
          i_old   = this % axis(a) % span_of(u)
          row_old = this % axis(a) % basis_jets(i_old, u, 0)
          do k = 0, p_new
             associate (r => i - p_new + 1 + k, dx => rule % weight(q) * length * row_new(0, k))
               gram(r, i - p_new + 1:i + 1)        = gram(r, i - p_new + 1:i + 1) + dx * row_new(0, :)
               old(r, i_old - p_old + 1:i_old + 1) = old(r, i_old - p_old + 1:i_old + 1) + dx * row_old(0, :)
             end associate
          end do
       end do
    end do
    call factors % factorise(gram, 0.0_dp)
    if (factors % singular()) then
       error stop 'operation_spline: the Gram matrix of the new basis is singular'
    end if

    axes    = this % axis
    axes(a) = axis
    ncomp   = size(this % point, 1) + 1
    lines   = 1
    do i = 1, this % dimension
       lines(i) = this % axis(i) % num_functions()
    end do
    lines(a) = 1
    m = product([(merge(n_new, this % axis(i) % num_functions(), i == a), i = 1, this % dimension)])
    allocate(point(size(this % point, 1), m), source=0.0_dp)
    allocate(weight(m), source=1.0_dp)
    ! the new net, by which the new points are numbered
    finer = spline_patch(axes, point, weight)
    allocate(homogeneous(ncomp, n_old), line(n_new))
    do i1 = 1, lines(1)
       do i2 = 1, lines(2)
          do i3 = 1, lines(3)
             idx = [i1, i2, i3]
             ! the line of the net along a through these indices
             do j = 1, n_old
                c = this % point_index(line_index(idx, a, j))
                homogeneous(1:ncomp - 1, j) = this % weight(c) * this % point(:, c)
                homogeneous(ncomp, j)       = this % weight(c)
             end do
             do comp = 1, ncomp
                line = matmul(old, homogeneous(comp, :))
                call factors % substitute(line, solved, transposed=.false.)
                ! at an end where both knot vectors are open, the end
                ! control point is the patch's point there, as it was
                if (open_at(this % axis(a), 0) .and. open_at(axis, 0)) solved(1) = homogeneous(comp, 1)
                if (open_at(this % axis(a), 1) .and. open_at(axis, 1)) solved(n_new) = homogeneous(comp, n_old)
                do k = 1, n_new
                   v = finer % point_index(line_index(idx, a, k))
                   if (comp < ncomp) then
                      point(comp, v) = solved(k)
                   else
                      weight(v) = solved(k)
                   end if
                end do
             end do
          end do
       end do
    end do
    do v = 1, m
       point(:, v) = point(:, v) / weight(v)
    end do
    finer = spline_patch(axes, point, weight, closed=this % closed(1:this % dimension))

  contains

    ! whether the knot vector is open at its first end (0) or its last
    ! (1): the knot there of the multiplicity p + 1, the end function
    ! one there and every other zero
    pure logical function open_at(knots, end)
      type(knot_vector), intent(in) :: knots
      integer          , intent(in) :: end
      real(dp)                      :: u
      u       = merge(knots % knot(0), knots % knot(ubound(knots % knot, 1)), end == 0)
      open_at = count(knots % knot == u) == knots % degree + 1
    end function open_at

    pure function line_index(idx, a, j) result(index)
      integer, intent(in) :: idx(3), a, j
      integer             :: index(3)
      index    = idx
      index(a) = j
    end function line_index

  end function refined

  !===================================================================!
  ! Returns the points of patches joined along the faces they share,
  ! global(i, b) the point of the region of the control point i of patch
  ! b: the first patch's control points in order, then each later
  ! patch's own, a control point on the boundary of its net at the
  ! place of an earlier patch's on the boundary of its own the same
  ! point. The joined basis is continuous there where the points two
  ! patches share are a face, an edge or a corner of each net, with
  ! the same weights. A net closed along a parameter is joined to itself:
  ! each of its last control points along it the point of the first of
  ! its line, identified by their places in the net, not by position.
  ! Invalid input: shared points of other weights, or that are not a
  ! face, an edge or a corner of each net.
  !===================================================================!

  function joined_points(patches) result(global)

    type(spline_patch), intent(in) :: patches(:)
    integer, allocatable           :: global(:,:)

    real(dp)             :: tolerance, extent
    integer              :: a, b, i, j, next, c, index(3)
    logical, allocatable :: shared(:)

    allocate(global(maxval([(patches(b) % num_points(), b = 1, size(patches))]), size(patches)), source=0)
    extent = 0.0_dp
    do b = 1, size(patches)
       extent = max(extent, maxval(maxval(patches(b) % point, 2) - minval(patches(b) % point, 2)))
    end do
    tolerance = 1.0e-10_dp * max(extent, 1.0_dp)
    next = 0
    do b = 1, size(patches)
       do i = 1, patches(b) % num_points()
          ! a last control point along a closed parameter, the first of
          ! its line, which the net numbers before it
          index = patches(b) % net_indices(i)
          do c = 1, patches(b) % dimension
             if (patches(b) % closed(c) .and. index(c) == patches(b) % axis(c) % num_functions()) then
                index(c) = 1
                global(i, b) = global(patches(b) % point_index(index(1:patches(b) % dimension)), b)
                exit
             end if
          end do
          if (global(i, b) > 0) cycle
          if (on_boundary(patches(b), i)) then
             do a = 1, b - 1
                do j = 1, patches(a) % num_points()
                   if (.not. on_boundary(patches(a), j)) cycle
                   if (maxval(abs(patches(a) % point(:, j) - patches(b) % point(:, i))) > tolerance) cycle
                   if (abs(patches(a) % weight(j) - patches(b) % weight(i)) > 1.0e-12_dp * patches(a) % weight(j)) then
                      error stop 'operation_spline: patches joined at a control point have the same weight there'
                   end if
                   global(i, b) = global(j, a)
                   exit
                end do
                if (global(i, b) > 0) exit
             end do
          end if
          if (global(i, b) == 0) then
             next = next + 1
             global(i, b) = next
          end if
       end do
    end do
    ! the points each two patches share, a face, an edge or a corner of
    ! each net
    do b = 2, size(patches)
       do a = 1, b - 1
          shared = [(any(global(1:patches(a) % num_points(), a) == global(i, b)), i = 1, patches(b) % num_points())]
          call require_subnet(patches(b), shared)
          shared = [(any(global(1:patches(b) % num_points(), b) == global(j, a)), j = 1, patches(a) % num_points())]
          call require_subnet(patches(a), shared)
       end do
    end do

  contains

    ! whether the control point v is at one end of the net along a
    ! parameter
    pure logical function on_boundary(patch, v)
      type(spline_patch), intent(in) :: patch
      integer           , intent(in) :: v
      integer                        :: index(3), c
      index = patch % net_indices(v)
      on_boundary = any([(index(c) == 1 .or. index(c) == patch % axis(c) % num_functions(), c = 1, patch % dimension)])
    end function on_boundary

    ! stops unless the control points marked are none, or every point
    ! of the net with some parameters each at one end of it
    subroutine require_subnet(patch, marked)
      type(spline_patch), intent(in) :: patch
      logical           , intent(in) :: marked(:)
      integer , allocatable          :: index(:,:)
      integer                        :: c, v, expected, fixed
      if (.not. any(marked)) return
      index = reshape([(patch % net_indices(v), v = 1, patch % num_points())], [3, patch % num_points()])
      expected = 1
      fixed    = 0
      do c = 1, patch % dimension
         associate (last => patch % axis(c) % num_functions())
           if (all(pack(index(c, :), marked) == 1) .or. all(pack(index(c, :), marked) == last)) then
              fixed = fixed + 1
           else
              expected = expected * last
           end if
         end associate
      end do
      if (fixed == 0 .or. count(marked) /= expected) then
         error stop 'operation_spline: patches are joined along a face, an edge or a corner of each net, all of its &
              &control points at the same places'
      end if
    end subroutine require_subnet

  end function joined_points

  !===================================================================!
  ! Returns the coefficients of patches joined C^s across the faces they
  ! share, global(i, b) the joined point of the control point i of
  ! patch b (joined_points): the region's coefficients d_j, j = 1 to
  ! size(retained), and each joined point's coefficient
  !
  !      c_g  =  sum over e = first(g) .. first(g + 1) - 1 of share(e) d_dof(e),
  !
  ! the joined basis's space whose derivatives to the order s are
  ! continuous across every shared face. The jumps of the derivatives
  ! D^beta, 1 <= |beta| <= s, of the joined basis at the Gauss-Legendre
  ! points of each span of each shared face, 2p + 2 along each of its
  ! parameters, are rows over the joined points, each scaled to its
  ! largest entry one, a row below 1e-8 of the functions' own
  ! derivatives there, a jump along the face that cancels for any
  ! continuous join, dropped. Gauss-Jordan with complete pivoting
  ! reduces them to rows of a pivot each, until every entry left is
  ! below 1e-10, the rows left jumps the others state: a pivot point the
  ! combination of the other points its row states, the other points
  ! the region's coefficients, retained(j) the joined point of coefficient
  ! j, in their order. A pivot is the largest entry left among the
  ! points more than s layers from every face of a patch that no other
  ! patch shares, where the conditions on the region's faces read their
  ! points, where it is a tenth of the largest of all at least. At s = 0
  ! the coefficients are the joined points themselves.
  !
  !      patch a | patch b      the jumps at the points * of the shared
  !        o  o  @  o  o        face @, rows over the layers beside it,
  !        o  o  *  o  o        reduced: each pivot the others'
  !        o  o  @  o  o        combination, the rest the region's
  !
  ! The exact C^1 space of patches of degree p approximates at the order
  ! p + 1 where each patch is C^(p-2) at most across its own knots and
  ! the patches meet as bilinear maps do (Collin, Sangalli and Takacs,
  ! analysis-suitable G1 parametrizations); across C^(p-1) knots the
  ! space is too small, its order falling to about 1.5 at p = 3 on a
  ! skewed interface. Invalid input: shared faces of other degrees, or
  ! of other knots up to an affine map and a reversal along each
  ! parameter.
  !===================================================================!

  subroutine smooth_points(patches, global, s, first, dof, share, retained)

    type(spline_patch)   , intent(in)  :: patches(:)
    integer              , intent(in)  :: global(:,:), s
    integer , allocatable, intent(out) :: first(:), dof(:), retained(:)
    real(dp), allocatable, intent(out) :: share(:)

    real(dp), allocatable :: rows(:,:), jet_a(:,:), jet_b(:,:), ua(:), ub(:), row(:), sample(:,:), entry_value(:)
    logical , allocatable :: reduced(:)
    integer , allocatable :: beta(:,:), local_a(:), local_b(:), faces(:,:), column_of(:), point_of(:)
    integer , allocatable :: pivot_row(:), dof_of(:), points(:), entry_row(:), entry_point(:)
    logical , allocatable :: near(:), touched(:)
    type(many_to_one)     :: at_points
    real(dp)              :: largest, allowed_largest
    integer               :: n0, n, d, f, k, c, r, m, nc, q, g, i, largest_column, away_column, nb, ne, away_row

    n0 = maxval(global)
    n  = size(patches(1) % point, 1)
    d  = patches(1) % dimension
    if (s == 0) then
       first = [(g, g = 1, n0 + 1)]
       dof   = [(g, g = 1, n0)]
       share = spread(1.0_dp, 1, n0)
       retained  = [(g, g = 1, n0)]
       return
    end if
    ! the derivatives of the orders 1 .. s along the space's axes
    beta = derivative_orders(n, s)
    nb   = size(beta, 2)
    faces = shared_faces(patches, global)
    ! the points s layers or fewer from a face no other patch shares
    allocate(near(n0), source=.false.)
    do f = 1, size(patches)
       call mark_near(f)
    end do
    ! the jumps at the points of each shared face, rows over the joined
    ! points, each row's entries those of the functions there
    allocate(row(n0), source=0.0_dp)
    allocate(touched(n0), source=.false.)
    allocate(entry_row(64), entry_point(64), entry_value(64))
    ne = 0
    m  = 0
    do f = 1, size(faces, 2)
       call face_samples(patches, faces(:, f), sample)
       do q = 1, size(sample, 2) / 2
          ua = sample(1:d, 2 * q - 1)
          ub = sample(1:d, 2 * q)
          call patches(faces(1, f)) % jets_at(ua, beta, jet_a, local_a)
          call patches(faces(4, f)) % jets_at(ub, beta, jet_b, local_b)
          points    = [global(local_a, faces(1, f)), global(local_b, faces(4, f))]
          at_points = many_to_one(of=points, from=size(points), to=n0)
          do k = 1, nb
             ! the jump of the two sides' functions, summed onto their points
             row(points) = 0.0_dp
             row = row + at_points % sum([jet_a(k, :), -jet_b(k, :)])
             ! a jump that cancels to the rounding of the functions'
             ! own derivatives, as the derivatives along the face do
             ! for any continuous join, states nothing
             largest = maxval(abs(row(points)))
             if (largest <= 1.0e-8_dp * max(maxval(abs(jet_a(k, :))), maxval(abs(jet_b(k, :))))) cycle
             m = m + 1
             do i = 1, size(points)
                g = points(i)
                if (row(g) == 0.0_dp .or. any(points(1:i - 1) == g)) cycle
                call appended(m, g, row(g) / largest)
                touched(g) = .true.
             end do
          end do
       end do
    end do
    ! the rows over the points they read alone
    point_of = pack([(g, g = 1, n0)], touched)
    nc = size(point_of)
    allocate(column_of(n0), source=0)
    column_of(point_of) = [(c, c = 1, nc)]
    allocate(rows(m, nc), source=0.0_dp)
    do i = 1, ne
       rows(entry_row(i), column_of(entry_point(i))) = entry_value(i)
    end do
    ! Gauss-Jordan with complete pivoting, a pivot per row: the largest
    ! entry of the rows not reduced, among the points away from the
    ! faces where it is within a tenth of the largest of all; the rows
    ! left once every entry is below 1e-10 are jumps the others state
    allocate(pivot_row(nc), source=0)
    allocate(reduced(m), source=.false.)
    do k = 1, m
       largest_column = 0
       away_column = 0
       r = 0
       away_row = 0
       do i = 1, m
          if (reduced(i)) cycle
          do c = 1, nc
             if (pivot_row(c) > 0) cycle
             if (largest_column == 0) then
                largest_column = c
                r    = i
             else if (abs(rows(i, c)) > abs(rows(r, largest_column))) then
                largest_column = c
                r    = i
             end if
             if (near(point_of(c))) cycle
             if (away_column == 0) then
                away_column = c
                away_row = i
             else if (abs(rows(i, c)) > abs(rows(away_row, away_column))) then
                away_column = c
                away_row = i
             end if
          end do
       end do
       if (largest_column == 0) exit
       if (abs(rows(r, largest_column)) <= 1.0e-10_dp) exit
       allowed_largest = 0.0_dp
       if (away_column > 0) allowed_largest = abs(rows(away_row, away_column))
       if (allowed_largest >= 0.1_dp * abs(rows(r, largest_column))) then
          largest_column = away_column
          r    = away_row
       end if
       rows(r, :) = rows(r, :) / rows(r, largest_column)
       do i = 1, m
          if (i == r .or. rows(i, largest_column) == 0.0_dp) cycle
          rows(i, :) = rows(i, :) - rows(i, largest_column) * rows(r, :)
       end do
       pivot_row(largest_column) = r
       reduced(r) = .true.
    end do
    ! the region's coefficients, the points not pivots, and each joined
    ! point's combination of them
    allocate(dof_of(n0), source=0)
    retained = [integer ::]
    do g = 1, n0
       if (column_of(g) > 0) then
          if (pivot_row(column_of(g)) > 0) cycle
       end if
       retained = [retained, g]
       dof_of(g) = size(retained)
    end do
    allocate(first(n0 + 1), dof(0), share(0))
    first(1) = 1
    do g = 1, n0
       c = column_of(g)
       if (c == 0) then
          dof   = [dof, dof_of(g)]
          share = [share, 1.0_dp]
       else if (pivot_row(c) == 0) then
          dof   = [dof, dof_of(g)]
          share = [share, 1.0_dp]
       else
          r = pivot_row(c)
          do i = 1, nc
             if (i == c .or. pivot_row(i) > 0) cycle
             if (abs(rows(r, i)) <= 1.0e-14_dp) cycle
             dof   = [dof, dof_of(point_of(i))]
             share = [share, -rows(r, i)]
          end do
       end if
       first(g + 1) = size(dof) + 1
    end do

  contains

    ! appends an entry of a row, the arrays doubled when full
    subroutine appended(r, g, value)
      integer , intent(in)  :: r, g
      real(dp), intent(in)  :: value
      integer , allocatable :: wider(:)
      real(dp), allocatable :: wider_value(:)
      if (ne == size(entry_row)) then
         allocate(wider(2 * ne))
         wider(1:ne) = entry_row
         call move_alloc(wider, entry_row)
         allocate(wider(2 * ne))
         wider(1:ne) = entry_point
         call move_alloc(wider, entry_point)
         allocate(wider_value(2 * ne))
         wider_value(1:ne) = entry_value
         call move_alloc(wider_value, entry_value)
      end if
      ne = ne + 1
      entry_row(ne)   = r
      entry_point(ne) = g
      entry_value(ne) = value
    end subroutine appended

    ! marks the points of patch b s layers or fewer from each face of its
    ! net that no other patch shares
    subroutine mark_near(b)
      integer, intent(in) :: b
      integer             :: a, side, v, index(3), last
      do a = 1, d
         last = patches(b) % axis(a) % num_functions()
         do side = 1, 2
            if (any(faces(1, :) == b .and. faces(2, :) == a .and. faces(3, :) == side) .or. &
                 & any(faces(4, :) == b .and. faces(5, :) == a .and. faces(6, :) == side)) cycle
            do v = 1, patches(b) % num_points()
               index = patches(b) % net_indices(v)
               if (merge(index(a) - 1, last - index(a), side == 1) <= s) near(global(v, b)) = .true.
            end do
         end do
      end do
    end subroutine mark_near

  end subroutine smooth_points

  !===================================================================!
  ! Returns the coefficients the points given combine, each once, in
  ! the order first read: the coefficients of point p are
  ! dof(first(p) : first(p + 1) - 1), as smooth_points states them
  !===================================================================!

  pure function spanned_coefficients(points, first, dof) result(coefficients)

    integer, intent(in)  :: points(:), first(:), dof(:)
    integer, allocatable :: coefficients(:)

    integer :: p, i

    allocate(coefficients(0))
    do p = 1, size(points)
       do i = first(points(p)), first(points(p) + 1) - 1
          if (.not. any(coefficients == dof(i))) coefficients = [coefficients, dof(i)]
       end do
    end do

  end function spanned_coefficients

  !===================================================================!
  ! Returns the multi-indices of the derivatives of the orders 1 to s
  ! along n axes, of every order to s along each, by total order
  !===================================================================!

  pure function derivative_orders(n, s) result(beta)
    integer, intent(in)  :: n, s
    integer, allocatable :: beta(:,:)
    integer              :: i, j, k, t, orders(3)
    allocate(beta(n, 0))
    do t = 1, s
       do i = 0, t
          do j = 0, t - i
             k = t - i - j
             if (n < 3 .and. k > 0) cycle
             if (n < 2 .and. j > 0) cycle
             orders = [i, j, k]
             beta   = reshape([beta, orders(1:n)], [n, size(beta, 2) + 1])
          end do
       end do
    end do
  end function derivative_orders

  !===================================================================!
  ! Returns the faces two patches share, one column each: the first
  ! patch, the parameter normal to its face and the end, 1 or 2, of the
  ! net along it, then the second patch's three, the second patch the
  ! later, the faces whose control points are the same joined points;
  ! of a net closed along a parameter, its first face along it and its
  ! last, the patch named twice
  !===================================================================!

  function shared_faces(patches, global) result(faces)
    type(spline_patch), intent(in) :: patches(:)
    integer           , intent(in) :: global(:,:)
    integer, allocatable           :: faces(:,:), points_a(:), points_b(:)
    integer                        :: a, b, fa, fb, ea, eb, k
    allocate(faces(6, 0))
    ! a net closed along a parameter, its first face along it and its
    ! last the same points
    do b = 1, size(patches)
       do fa = 1, patches(b) % dimension
          if (patches(b) % closed(fa)) faces = reshape([faces, b, fa, 1, b, fa, 2], [6, size(faces, 2) + 1])
       end do
    end do
    do b = 2, size(patches)
       do a = 1, b - 1
          do fa = 1, patches(a) % dimension
             do ea = 1, 2
                points_a = face_points(patches(a), global(:, a), fa, ea)
                do fb = 1, patches(b) % dimension
                   do eb = 1, 2
                      points_b = face_points(patches(b), global(:, b), fb, eb)
                      if (size(points_a) /= size(points_b)) cycle
                      if (.not. all([(any(points_b == points_a(k)), k = 1, size(points_a))])) cycle
                      faces = reshape([faces, a, fa, ea, b, fb, eb], [6, size(faces, 2) + 1])
                   end do
                end do
             end do
          end do
       end do
    end do
  contains
    ! the joined points of the face of a patch at the end e of the net
    ! along the parameter axis
    function face_points(patch, joined, axis, e) result(points)
      type(spline_patch), intent(in) :: patch
      integer           , intent(in) :: joined(:), axis, e
      integer, allocatable           :: points(:)
      integer                        :: v, index(3), at
      allocate(points(0))
      at = merge(1, patch % axis(axis) % num_functions(), e == 1)
      do v = 1, patch % num_points()
         index = patch % net_indices(v)
         if (index(axis) == at) points = [points, joined(v)]
      end do
    end function face_points
  end function shared_faces

  !===================================================================!
  ! Returns the parameters of the points where the jumps across a shared
  ! face are taken, face = (a, axis, end, b, axis, end): for each span of
  ! patch a's face, 2p + 2 Gauss-Legendre points along each of its
  ! parameters, each a pair of columns, patch a's parameters and patch
  ! b's of the same point, b's face parameters the image of a's under
  ! the map of the face's control points, a parameter of a along one of
  ! b, the same way or reversed, its knots mapped affinely onto b's.
  ! Invalid input: other degrees or knots along the face.
  !===================================================================!

  subroutine face_samples(patches, face, sample)
    type(spline_patch)   , intent(in)  :: patches(:)
    integer              , intent(in)  :: face(6)
    real(dp), allocatable, intent(out) :: sample(:,:)

    integer , allocatable :: other_a(:), other_b(:), along(:)
    logical , allocatable :: reversed(:)
    real(dp), allocatable :: gauss_point(:), gauss_weight(:), ua(:), ub(:)
    integer               :: d, k, j, nq, p, index0(3), index1(3), corner(3), v0, v1, w0, w1, spans(2), i1, i2, q1, q2
    real(dp)              :: lo_a, hi_a, lo_b, hi_b, t

    associate (pa => patches(face(1)), pb => patches(face(4)))
      d = pa % dimension
      other_a = pack([(k, k = 1, d)], [(k /= face(2), k = 1, d)])
      other_b = pack([(k, k = 1, d)], [(k /= face(5), k = 1, d)])
      allocate(along(d - 1), reversed(d - 1))
      ! the face's corner point in a, and its neighbour along each of
      ! a's face parameters, found in b
      corner = 1
      corner(face(2)) = merge(1, pa % axis(face(2)) % num_functions(), face(3) == 1)
      v0 = pa % point_index(corner(1:d))
      w0 = matched(v0)
      index0 = pb % net_indices(w0)
      do k = 1, d - 1
         index1 = corner
         index1(other_a(k)) = 2
         v1 = pa % point_index(index1(1:d))
         w1 = matched(v1)
         index1 = pb % net_indices(w1)
         along(k) = 0
         do j = 1, d - 1
            if (index1(other_b(j)) /= index0(other_b(j))) along(k) = j
         end do
         reversed(k) = index1(other_b(along(k))) < index0(other_b(along(k)))
         if (pa % axis(other_a(k)) % degree /= pb % axis(other_b(along(k))) % degree) then
            error stop 'operation_spline: patches joined smoothly share a face of the same degrees'
         end if
         call require_mapped(pa % axis(other_a(k)), pb % axis(other_b(along(k))), reversed(k))
      end do
      p  = maxval([(pa % axis(other_a(k)) % degree, k = 1, d - 1)])
      nq = 2 * p + 2
      allocate(gauss_point(nq), gauss_weight(nq))
      call gauss_rule(nq, gauss_point, gauss_weight)
      spans = 1
      do k = 1, d - 1
         spans(k) = pa % axis(other_a(k)) % num_spans()
      end do
      allocate(sample(d, 0), ua(d), ub(d))
      ua(face(2)) = end_value(pa % axis(face(2)), face(3))
      ub(face(5)) = end_value(pb % axis(face(5)), face(6))
      do i1 = 1, spans(1)
         do i2 = 1, spans(2)
            do q1 = 1, merge(nq, 1, d >= 2)
               do q2 = 1, merge(nq, 1, d == 3)
                  do k = 1, d - 1
                     associate (axis => pa % axis(other_a(k)))
                       j = axis % span_knot(merge(i1, i2, k == 1))
                       ua(other_a(k)) = axis % knot(j) + (axis % knot(j + 1) - axis % knot(j)) &
                            &         * gauss_point(merge(q1, q2, k == 1))
                       lo_a = axis % knot(axis % degree)
                       hi_a = axis % knot(axis % num_functions())
                     end associate
                     associate (axis => pb % axis(other_b(along(k))))
                       lo_b = axis % knot(axis % degree)
                       hi_b = axis % knot(axis % num_functions())
                     end associate
                     t = (ua(other_a(k)) - lo_a) / (hi_a - lo_a)
                     if (reversed(k)) t = 1.0_dp - t
                     ub(other_b(along(k))) = lo_b + t * (hi_b - lo_b)
                  end do
                  sample = reshape([sample, ua, ub], [d, size(sample, 2) + 2])
               end do
            end do
         end do
      end do
    end associate

  contains

    ! the control point of b's face at the place of a's control point v
    integer function matched(v)
      integer, intent(in) :: v
      integer             :: w, at(3)
      matched = 0
      do w = 1, patches(face(4)) % num_points()
         at = patches(face(4)) % net_indices(w)
         if (at(face(5)) /= merge(1, patches(face(4)) % axis(face(5)) % num_functions(), face(6) == 1)) cycle
         if (maxval(abs(patches(face(4)) % point(:, w) - patches(face(1)) % point(:, v))) <= &
              & 1.0e-10_dp * max(1.0_dp, maxval(abs(patches(face(1)) % point(:, v))))) then
            matched = w
            return
         end if
      end do
      error stop 'operation_spline: patches joined smoothly share the control points of the face'
    end function matched

  end subroutine face_samples

  !===================================================================!
  ! Stops unless the knots of a are b's, mapped affinely onto b's
  ! domain, reversed where given
  !===================================================================!

  subroutine require_mapped(a, b, reversed)
    type(knot_vector), intent(in) :: a, b
    logical          , intent(in) :: reversed
    real(dp)                      :: lo_a, hi_a, lo_b, hi_b, t, u
    integer                       :: i, j, na
    lo_a = a % knot(a % degree)
    hi_a = a % knot(a % num_functions())
    lo_b = b % knot(b % degree)
    hi_b = b % knot(b % num_functions())
    na   = ubound(a % knot, 1)
    if (na /= ubound(b % knot, 1)) error stop 'operation_spline: patches joined smoothly share a face of the same knots'
    do i = 0, na
       t = (a % knot(i) - lo_a) / (hi_a - lo_a)
       j = i
       if (reversed) then
          t = 1.0_dp - t
          j = na - i
       end if
       u = lo_b + t * (hi_b - lo_b)
       if (abs(u - b % knot(j)) > 1.0e-12_dp * (hi_b - lo_b)) then
          error stop 'operation_spline: patches joined smoothly share a face of the same knots'
       end if
    end do
  end subroutine require_mapped

  !===================================================================!
  ! Returns the parameter at the end, 1 or 2, of a knot vector's domain
  !===================================================================!

  pure real(dp) function end_value(axis, e)
    type(knot_vector), intent(in) :: axis
    integer          , intent(in) :: e
    end_value = merge(axis % knot(axis % degree), axis % knot(axis % num_functions()), e == 1)
  end function end_value

  !===================================================================!
  ! Returns the Gauss-Legendre rule of n points on [0, 1]
  !===================================================================!

  subroutine gauss_rule(n, point, weight)
    integer , intent(in)  :: n
    real(dp), intent(out) :: point(n), weight(n)
    type(quadrature_rule) :: rule
    rule   = quadrature_rule(CELL_SEGMENT, n)
    point  = rule % point(1, :)
    weight = rule % weight
  end subroutine gauss_rule

end module operation_spline
