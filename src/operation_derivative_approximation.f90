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
!                     volumes integrate over the faces of the cell. A
!                     derivative along several axes (index_rows) is
!                     the product of the rows along each, unless the
!                     method forms it itself, as a fit does.
!   projects          whether the law is tested against a basis on
!                     the cells, or at the points.
!   elements          the cells as finite elements, for a method that
!                     projects: their nodes, their quadrature points
!                     and weights, and the jet of the basis at each.
!   at_design         the method at a design, for a method whose points
!                     move with the design: its points moved there, so
!                     that its elements are those of the region at that
!                     design, with the motion of their quadrature points.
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
!   chart_face        the points of the face where a parameter of the
!                     region's chart takes a value, for a method over
!                     the patch that maps the chart.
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

  use util_precision         , only : dp
  use view_mesh              , only : mesh
  use operation_stencil      , only : stencil
  use relation_correspondence, only : correspondence, many_to_one, many_to_many, compose, distinct

  implicit none

  private

  public :: derivative_approximation, element_quadrature, tested_at, tested, jet_indices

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
  ! A derivative and a coefficient are each a multi-index, its order
  ! along each axis, stored in a table (jet_indices): beta(:, d) the
  ! derivative d of the jet, of every total order to derivatives, and
  ! alpha(:, k) the coefficient k, of every order to order along each
  ! axis, the tensor jet of a vertex. Each lists the value, then the
  ! orders along each axis in turn, then the derivatives along several
  ! axes, by total order. stated is the highest order of the
  ! derivatives along space that a condition on a face states as a
  ! row, the order of the coefficients the law determines, one below
  ! the highest order of its flux form; a condition reading a
  ! derivative of a higher order along its face's normals is natural:
  !
  !   beta, two axes,    0      1    2     3    4     5
  !   derivatives 2      value  d_x  d_xx  d_y  d_yy  d_xy
  !
  !   alpha, two axes,   0      1    2    3
  !   order 1            value  d_x  d_y  d_xy, the twist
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
  !
  ! Where the points move with the design, each quadrature point moves
  ! with them, by v = dx/ds along a design coordinate s. A basis
  ! function is fixed at its parameters, and the rates of the weight,
  ! of the basis's first derivatives and of the test functions follow
  ! from v and its gradient (weight_rate, basis_rate, test_rate):
  !
  !      dw/ds = w div v,    d(dN/dx_b)/ds = - dN/dx_a dv_a/dx_b
  !-------------------------------------------------------------------!

  type :: element_quadrature

     integer :: dimension   = 1
     ! the order of the coefficients along each axis, and the highest
     ! order of the basis's jet stored at the quadrature points
     integer :: order       = 0
     integer :: derivatives = 0
     integer :: stated      = 0
     ! the highest total order of the coefficients, as Bell's 2-jets;
     ! zero for every derivative of an order to order along each axis
     integer :: total       = 0
     integer , allocatable :: node(:,:)
     real(dp), allocatable :: weight(:,:)
     real(dp), allocatable :: position(:,:,:)
     real(dp), allocatable :: basis(:,:,:,:,:)
     real(dp), allocatable :: test(:,:,:,:,:)
     ! the moment of each coefficient of each point; and on a face of
     ! the region the outward normal of the cell at each site, and on a
     ! face of a patch the patch's parameters there
     real(dp), allocatable :: moment(:,:)
     real(dp), allocatable :: normal(:,:)
     real(dp), allocatable :: parameter(:,:)
     ! the multi-index of each coefficient and of each derivative
     integer , allocatable :: alpha(:,:), beta(:,:)
     ! Where the points move with the design: the motion v = dx/ds_l of
     ! each quadrature point along each design coordinate l,
     ! position_rate(a, q, e, l) = v_a, and its gradient,
     ! gradient_rate(a, b, q, e, l) = dv_a/dx_b; and the rate of each
     ! moment, moment_rate(k, p, l)
     real(dp), allocatable :: position_rate(:,:,:,:)
     real(dp), allocatable :: gradient_rate(:,:,:,:,:)
     real(dp), allocatable :: moment_rate(:,:,:)
     ! the derivative index of the row past the basis's that tests with
     ! the weight alone, where one is appended; -1 where none is
     integer :: weighted_row = -1

   contains

     procedure :: indexed
     procedure :: derivative_index
     procedure :: coefficient_index
     procedure :: moves
     procedure :: weight_rate
     procedure :: basis_rate
     procedure :: test_rate
     procedure :: num_cells             => element_num_cells
     procedure :: num_nodes             => element_num_nodes
     procedure :: num_quadrature_points => element_num_quadrature_points
     procedure :: num_coefficients      => element_num_coefficients
     procedure :: num_derivatives       => element_num_derivatives
     procedure :: with_first_point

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
     procedure :: index_rows
     procedure :: projects
     procedure :: elements
     procedure :: at_design
     procedure :: face_rows
     procedure :: face_quadrature
     procedure :: chart_face
     procedure :: datum_rows
     procedure :: fits_datum
     procedure :: relates_segments
     procedure :: segment_relations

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
  ! Returns the rows of the derivative of a multi-index along the axes,
  ! at every cell: along one axis the method's own rows, along several
  ! the product of the rows along each, the derivatives commuting, so
  ! that the product is exact on the products of the polynomials each
  ! factor is exact on. Invalid input: a multi-index of order zero.
  !
  !      D_xy = D_x D_y,   (D_x D_y)(i, k) = sum over j of D_x(i, j) D_y(j, k)
  !===================================================================!

  function index_rows(this, cells, index) result(rows)

    class(derivative_approximation), intent(in) :: this
    type(mesh)                     , intent(in) :: cells
    integer                        , intent(in) :: index(:)
    type(stencil)                               :: rows

    integer :: a
    logical :: formed

    formed = .false.
    do a = 1, size(index)
       if (index(a) == 0) cycle
       if (formed) then
          rows = product_of(rows, this % derivative_rows(cells, a, index(a)))
       else
          rows   = this % derivative_rows(cells, a, index(a))
          formed = .true.
       end if
    end do
    if (.not. formed) error stop 'operation_derivative_approximation: a derivative is of order one at least'

  end function index_rows

  !===================================================================!
  ! Returns the product of two stencils over the same cells, a applied
  ! to the result of b, its rows a's: entry (i, k) the sum over j of
  ! a(i, j) b(j, k), each row's columns in the order first reached.
  ! The paths from a row of a through its columns to the columns of b
  ! are the template's compose of a's pairs from row to column, ordered
  ! by row, with b's; read from column to row and summed onto their
  ! distinct pairs, each entry is its paths' sum, row by row
  !===================================================================!

  function product_of(a, b) result(c)

    type(stencil), intent(in) :: a, b
    type(stencil)             :: c

    type(many_to_one)                  :: a_rows
    type(many_to_many)                 :: a_pairs, b_pairs, paths, unique
    class(correspondence), allocatable :: reversed
    type(many_to_one)                  :: onto
    real(dp), allocatable              :: wa(:), wb(:)
    integer , allocatable              :: a_heads(:), a_tails(:), by_row(:), first_pair(:), second_pair(:)
    integer                            :: n, e, na, nb

    n  = a % pattern % num_vertices()
    na = a % pattern % num_edges()
    nb = b % pattern % num_edges()
    call a % weights % real_vector(wa)
    call b % weights % real_vector(wb)

    ! a's edges by their row, the head, in their order, each from its
    ! row to its column; b's from row to column in their order
    a_heads = [(a % pattern % edge_head(e), e = 1, na)]
    a_tails = [(a % pattern % edge_tail(e), e = 1, na)]
    a_rows  = many_to_one(of=a_heads, from=na, to=n)
    by_row  = a_rows % source_at([(e, e = 1, na)])
    a_pairs = many_to_many(of=reshape([a_heads(by_row), a_tails(by_row)], [2, na], order=[2, 1]), from=n, to=n)
    b_pairs = many_to_many(of=reshape([[(b % pattern % edge_head(e), e = 1, nb)], &
         &                             [(b % pattern % edge_tail(e), e = 1, nb)]], [2, nb], order=[2, 1]), from=n, to=n)

    ! The paths from each row to the columns it reaches, each entry the
    ! sum of its paths' products
    call compose(a_pairs, b_pairs, paths, first_pair, second_pair)
    allocate(reversed, source=paths % converse())
    call distinct(reversed, unique, onto)
    c = stencil(unique % pair_targets(), unique % pair_sources(), &
         & onto % sum(wa(by_row(first_pair)) * wb(second_pair)), spread(0.0_dp, 1, n), 'product of rows')

  end function product_of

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
    call set % indexed()
    allocate(set % node(0, 0), set % weight(0, 0), set % position(1, 0, 0), set % basis(0:0, 0:0, 0, 0, 0))
    allocate(set % test(0:0, 0:0, 0, 0, 0))
  end function elements

  !===================================================================!
  ! Returns the method at the design values given. The points of a
  ! method that states no motion do not move with the design, and the
  ! method is the same at every design.
  !===================================================================!

  function at_design(this, design) result(moved)
    class(derivative_approximation), intent(in)  :: this
    real(dp)                       , intent(in)  :: design(:)
    class(derivative_approximation), allocatable :: moved
    associate (u1 => design); end associate
    allocate(moved, source=this)
  end function at_design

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
  ! Returns the points of the face where the parameter k of the
  ! region's chart takes the value, ascending, the region naming n
  ! parameters. The chart is the map of a patch: a method over no
  ! patch stops the program.
  !===================================================================!

  function chart_face(this, k, value, n) result(on_face)
    class(derivative_approximation), intent(in) :: this
    integer                        , intent(in) :: k, n
    real(dp)                       , intent(in) :: value
    integer, allocatable                        :: on_face(:)
    associate (u1 => this, u2 => k, u3 => value, u4 => n); end associate
    allocate(on_face(0))
    error stop 'operation_derivative_approximation: a face where a parameter of the chart takes a value is a &
         &face of the patch the chart maps; the method of the region is over no patch'
  end function chart_face

  !===================================================================!
  ! Returns the rows of the derivative of one order along one axis at
  ! the cells at alone, each fit reading beside the values the
  ! derivative datum (a multi-index) at its cell, a slope a condition
  ! on a face states there: weights(k) the datum's weight in the row of
  ! at(k). A method that fits no datum returns none, weights
  ! unallocated: a condition on a derivative then moves its difference
  ! relation into a law's row.
  !===================================================================!

  function datum_rows(this, cells, axis, derivative, datum, at, weights) result(rows)
    class(derivative_approximation), intent(in)  :: this
    type(mesh)                     , intent(in)  :: cells
    integer                        , intent(in)  :: axis, derivative, datum(:), at(:)
    real(dp), allocatable          , intent(out) :: weights(:)
    type(stencil)                                :: rows
    associate (u1 => this, u2 => cells, u3 => axis, u4 => derivative, u5 => datum, u6 => at); end associate
    rows = stencil([integer ::], [integer ::], [real(dp) ::], spread(0.0_dp, 1, cells % num_vertices()), 'no datum')
  end function datum_rows

  !===================================================================!
  ! Returns whether the method relates the jets at the two ends of each
  ! segment of a line (segment_relations), its relations leaving rows
  ! open for the conditions on the line's faces. A method's derivatives
  ! are rows at each point unless it states otherwise.
  !===================================================================!

  pure logical function relates_segments(this)
    class(derivative_approximation), intent(in) :: this
    associate (u1 => this); end associate
    relates_segments = .false.
  end function relates_segments

  !===================================================================!
  ! Returns the relations of a method that relates the jets at the two
  ! ends of each segment of a line of points (relates_segments): on the
  ! segment s from the point tail(s) to the point head(s), the relation
  ! between the components of the orders k - 1 and k of a field along
  ! the line, stated in the row of the order k at head(s), lower(:, s)
  ! the weights of the order k - 1 at head(s) and at tail(s), upper(:, s)
  ! those of the order k. A method whose derivatives are rows at each
  ! point returns none, unallocated.
  !===================================================================!

  subroutine segment_relations(this, cells, tail, head, lower, upper)
    class(derivative_approximation), intent(in)  :: this
    type(mesh)                     , intent(in)  :: cells
    integer , allocatable          , intent(out) :: tail(:), head(:)
    real(dp), allocatable          , intent(out) :: lower(:,:), upper(:,:)
    associate (u1 => this, u2 => cells); end associate
  end subroutine segment_relations

  !===================================================================!
  ! Returns whether the method fits a derivative datum (datum_rows)
  !===================================================================!

  pure logical function fits_datum(this)
    class(derivative_approximation), intent(in) :: this
    associate (u1 => this); end associate
    fits_datum = .false.
  end function fits_datum

  !===================================================================!
  ! Returns the quadrature of a face of the region, the nodes on_face on
  ! it: each point of the face's rule a site, an element of one
  ! quadrature point over the nodes of the cell it lies on, of the
  ! cell's coefficients to the order given, its weight the face's
  ! measure there, its position, the basis's jet there to the
  ! derivatives given, and normal(:, s) the cell's outward normal. Of
  ! the codimension given above one, the intersection of faces of the
  ! region, the points on_face on each: each site a point of the rule of
  ! a cell's corner or edge lying there, its weight that one's measure,
  ! one at a corner, and no normal. A method that places the law at the
  ! points returns none.
  !===================================================================!

  function face_quadrature(this, cells, on_face, order, derivatives, codimension) result(set)
    class(derivative_approximation), intent(in)           :: this
    type(mesh)                     , intent(in)           :: cells
    integer                        , intent(in)           :: on_face(:), order, derivatives
    integer                        , intent(in), optional :: codimension
    type(element_quadrature)                              :: set
    associate (u1 => this, u2 => cells, u3 => on_face, u4 => codimension); end associate
    set % dimension   = 1
    set % order       = order
    set % derivatives = derivatives
    call set % indexed()
    allocate(set % node(0, 0), set % weight(0, 0), set % position(1, 0, 0), set % basis(0:0, 0:0, 0, 0, 0))
    allocate(set % normal(1, 0))
  end function face_quadrature

  !===================================================================!
  ! Returns the multi-indices of n axes: the value; the orders one to
  ! box along each axis in turn, at most top; then those along two or
  ! more axes, each order at most box, of a total order at most top, by
  ! total order, the last axis fastest. The jet of every derivative of
  ! a total order to t is jet_indices(n, t, t); the vertex jets of the
  ! order r are jet_indices(n, n r, r).
  !
  !      n 2, top 2, box 2    (0,0) (1,0) (2,0) (0,1) (0,2) (1,1)
  !===================================================================!

  pure function jet_indices(n, top, box) result(set)

    integer, intent(in)  :: n, top, box
    integer, allocatable :: set(:,:)

    integer, allocatable :: beta(:)
    integer              :: a, o, s, k

    allocate(set(n, 1), source=0)
    do a = 1, n
       do o = 1, min(box, top)
          allocate(beta(n), source=0)
          beta(a) = o
          set = reshape([set, beta], [n, size(set, 2) + 1])
          deallocate(beta)
       end do
    end do
    if (n < 2) return
    do s = 2, top
       allocate(beta(n), source=0)
       do
          if (sum(beta) == s .and. count(beta > 0) >= 2) set = reshape([set, beta], [n, size(set, 2) + 1])
          k = n
          do while (k >= 1)
             if (beta(k) < box) exit
             beta(k) = 0
             k = k - 1
          end do
          if (k < 1) exit
          beta(k) = beta(k) + 1
       end do
       deallocate(beta)
    end do

  end function jet_indices

  !===================================================================!
  ! Sets the multi-indices of a set's coefficients, the vertex jets of
  ! its order, and of its basis's derivatives, every one of a total
  ! order to its derivatives, from its dimension
  !===================================================================!

  pure subroutine indexed(this)
    class(element_quadrature), intent(inout) :: this
    this % alpha = jet_indices(this % dimension, merge(this % total, this % dimension * this % order, &
         & this % total > 0), this % order)
    this % beta  = jet_indices(this % dimension, this % derivatives, this % derivatives)
  end subroutine indexed

  !===================================================================!
  ! Returns the place of a derivative in the jet, its multi-index
  ! along the axes, the absent orders zero; -1 for one the jet does
  ! not store
  !===================================================================!

  pure integer function derivative_index(this, beta) result(d)
    class(element_quadrature), intent(in) :: this
    integer                  , intent(in) :: beta(:)
    d = place_of(this % beta, beta)
  end function derivative_index

  !===================================================================!
  ! Returns the place of a coefficient among a node's, as
  ! derivative_index
  !===================================================================!

  pure integer function coefficient_index(this, alpha) result(k)
    class(element_quadrature), intent(in) :: this
    integer                  , intent(in) :: alpha(:)
    k = place_of(this % alpha, alpha)
  end function coefficient_index

  !===================================================================!
  ! Returns whether the points of the elements move with the design
  !===================================================================!

  pure logical function moves(this)
    class(element_quadrature), intent(in) :: this
    moves = allocated(this % position_rate)
  end function moves

  !===================================================================!
  ! Returns the rate of the weight of the quadrature point q of cell e
  ! in the design coordinate l: the weight times the divergence of the
  ! motion v of the points, as the jacobian of the map moves
  !
  !      dw/ds_l = w div v
  !===================================================================!

  pure real(dp) function weight_rate(this, q, e, l) result(rate)
    class(element_quadrature), intent(in) :: this
    integer                  , intent(in) :: q, e, l
    integer :: a
    rate = 0.0_dp
    do a = 1, this % dimension
       rate = rate + this % gradient_rate(a, a, q, e, l)
    end do
    rate = this % weight(q, e) * rate
  end function weight_rate

  !===================================================================!
  ! Returns the rate of the basis's derivative d in the design
  ! coordinate l. A basis function is fixed at its parameters, so that
  ! its value at a quadrature point does not move. Its first derivative
  ! along the axis b moves with the gradient of the motion v of the
  ! points:
  !
  !      d(dN/dx_b)/ds_l = - sum over a of dN/dx_a dv_a/dx_b
  !
  ! A row past the basis's derivatives has no basis function. Invalid
  ! input: a derivative of the second order or above, whose rate is not
  ! stated.
  !===================================================================!

  pure real(dp) function basis_rate(this, d, k, i, q, e, l) result(rate)
    class(element_quadrature), intent(in) :: this
    integer                  , intent(in) :: d, k, i, q, e, l
    integer :: a, b, axis(this % dimension)
    rate = 0.0_dp
    if (d >= this % num_derivatives()) return
    if (sum(this % beta(:, d + 1)) == 0) return
    if (sum(this % beta(:, d + 1)) > 1) then
       error stop 'operation_derivative_approximation: where the points move with the design, the rates of the &
            &basis are stated for its value and its first derivatives'
    end if
    b = findloc(this % beta(:, d + 1), 1, 1)
    do a = 1, this % dimension
       axis    = 0
       axis(a) = 1
       rate = rate - this % basis(this % derivative_index(axis), k, i, q, e) * this % gradient_rate(a, b, q, e, l)
    end do
  end function basis_rate

  !===================================================================!
  ! Returns the rate of the test function's derivative d in the design
  ! coordinate l. The weight, the basis and the moment the test
  ! function is divided by each move:
  !
  !      d(w N_d / m)/ds_l = (dw/ds_l N_d + w dN_d/ds_l) / m
  !                          - (w N_d / m) (dm/ds_l) / m
  !
  ! The row that tests with the weight alone moves with the weight. A
  ! row that tests the value at one site does not move.
  !===================================================================!

  pure real(dp) function test_rate(this, d, k, i, q, e, l) result(rate)
    class(element_quadrature), intent(in) :: this
    integer                  , intent(in) :: d, k, i, q, e, l
    integer :: p
    rate = 0.0_dp
    if (d >= this % num_derivatives()) then
       if (d == this % weighted_row) rate = this % test(d, k, i, q, e) / this % weight(q, e) * this % weight_rate(q, e, l)
       return
    end if
    p    = this % node(i, e)
    rate = (this % weight_rate(q, e, l) * this % basis(d, k, i, q, e) &
         &  + this % weight(q, e) * this % basis_rate(d, k, i, q, e, l)) / this % moment(k, p) &
         & - this % test(d, k, i, q, e) * this % moment_rate(k, p, l) / this % moment(k, p)
  end function test_rate

  !===================================================================!
  ! Returns the place, from zero, of a multi-index among the columns of
  ! a table, the absent orders zero; -1 for none
  !===================================================================!

  pure integer function place_of(table, index) result(at)

    integer, intent(in) :: table(:,:), index(:)

    integer :: n, j

    n = min(size(table, 1), size(index))
    at = -1
    if (any(index(n + 1:) /= 0)) return
    do j = 1, size(table, 2)
       if (all(table(1:n, j) == index(1:n)) .and. all(table(n + 1:, j) == 0)) then
          at = j - 1
          return
       end if
    end do

  end function place_of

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
  ! Returns the coefficients a node stores of one unknown: its vertex
  ! jet of the order, every derivative of an order to the order along
  ! each axis
  !===================================================================!

  pure integer function element_num_coefficients(this)
    class(element_quadrature), intent(in) :: this
    element_num_coefficients = size(this % alpha, 2)
  end function element_num_coefficients

  !===================================================================!
  ! Returns the number of derivatives of the basis's jet stored at a
  ! quadrature point, every one of a total order to derivatives
  !===================================================================!

  pure integer function element_num_derivatives(this)
    class(element_quadrature), intent(in) :: this
    element_num_derivatives = size(this % beta, 2)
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
  ! basis function divided by its moment of the coefficient's
  ! multi-index about its node, summed over the node's cells, times the
  ! weight; where the moment cancels to below a thousandth of the
  ! integral of its integrand's magnitude, as the vertex functions of
  ! the values of degree 2 on a triangle integrate to zero, or a
  ! combination of a smooth join's, divided by that magnitude. centre
  ! is the positions of the points, the dimension's coordinates of
  ! each; sites(:, i, e), where given, the place of the node i of cell
  ! e in the cell's own frame, its point across a periodic face
  ! translated by the period.
  !
  !      moment(k, p)  =  sum over the cells of node p of integral of
  !                       phi_k  prod over a of (x_a - c_a)^alpha_a / alpha_a!
  !===================================================================!

  subroutine tested(set, centre, sites)

    type(element_quadrature), intent(inout)        :: set
    real(dp)                , intent(in)           :: centre(:)
    real(dp)                , intent(in), optional :: sites(:,:,:)

    type(many_to_one)     :: to_points
    real(dp), allocatable :: moment(:,:), magnitude(:,:), term(:,:,:,:), size_term(:,:,:,:), rate(:,:,:)
    logical , allocatable :: replaced(:,:)
    real(dp)              :: factorial, power, c(3)
    integer               :: e, q, i, k, p, axis, d, m, l, nk, nq, nn, ne, np

    d  = set % dimension
    nk = set % num_coefficients()
    nq = set % num_quadrature_points()
    nn = set % num_nodes()
    ne = set % num_cells()
    np = size(centre) / d

    ! Each quadrature point of each node of each cell to the point of its
    ! node, the cells outer, then the nodes, the quadrature points inner
    to_points = many_to_one(of=reshape(spread(set % node, 1, nq), [nq * nn * ne]), from=nq * nn * ne, to=np)

    ! Each one's integrand of every coefficient's moment, and its magnitude
    allocate(term(0:nk - 1, nq, nn, ne), size_term(0:nk - 1, nq, nn, ne))
    do e = 1, ne
       do i = 1, nn
          p = set % node(i, e)
          c(1:d) = centre(d * (p - 1) + 1:d * p)
          if (present(sites)) c(1:d) = sites(1:d, i, e)
          do k = 0, nk - 1
             factorial = 1.0_dp
             do axis = 1, d
                do m = 2, set % alpha(axis, k + 1)
                   factorial = factorial * real(m, dp)
                end do
             end do
             do q = 1, nq
                ! the monomial of the coefficient's multi-index about
                ! the node, along the first axis for the value
                power = (set % position(1, q, e) - c(1))**set % alpha(1, k + 1)
                do axis = 2, d
                   if (set % alpha(axis, k + 1) == 0) cycle
                   if (count(set % alpha(:, k + 1) > 0) == 1) then
                      power = (set % position(axis, q, e) - c(axis))**set % alpha(axis, k + 1)
                   else
                      power = power * (set % position(axis, q, e) - c(axis))**set % alpha(axis, k + 1)
                   end if
                end do
                term(k, q, i, e)      = set % weight(q, e) * set % basis(0, k, i, q, e) * power / factorial
                size_term(k, q, i, e) = abs(set % weight(q, e) * set % basis(0, k, i, q, e) * power) / factorial
             end do
          end do
       end do
    end do

    ! The moments and the magnitudes, each the sum onto its point
    allocate(moment(0:nk - 1, np), magnitude(0:nk - 1, np))
    moment(:, :)    = reshape(to_points % sum(reshape(term, [size(term)])), [nk, np])
    magnitude(:, :) = reshape(to_points % sum(reshape(size_term, [size(size_term)])), [nk, np])

    ! a moment that cancels to below a thousandth of the function's
    ! magnitude: the magnitude in its place
    allocate(replaced(0:nk - 1, np))
    replaced(:, :) = abs(moment) < 1.0e-3_dp * magnitude
    where (replaced) moment = magnitude
    allocate(set % moment(0:nk - 1, size(moment, 2)))
    set % moment = moment
    ! where the points move with the design, the rate of each moment:
    ! the value's basis function does not move, its weight does, and a
    ! magnitude in a moment's place moves as the sum of the magnitudes
    if (set % moves()) then
       if (nk > 1) then
          error stop 'operation_derivative_approximation: where the points move with the design, the moments are &
               &stated for the value alone; a coefficient past it reads the positions of the quadrature points'
       end if
       allocate(set % moment_rate(0:0, np, size(set % position_rate, 4)), rate(nq, nn, ne))
       do l = 1, size(set % position_rate, 4)
          do e = 1, ne
             do i = 1, nn
                p = set % node(i, e)
                do q = 1, nq
                   rate(q, i, e) = set % weight_rate(q, e, l) * set % basis(0, 0, i, q, e)
                   if (replaced(0, p)) rate(q, i, e) = sign(1.0_dp, set % basis(0, 0, i, q, e)) * rate(q, i, e)
                end do
             end do
          end do
          set % moment_rate(0, :, l) = to_points % sum(reshape(rate, [size(rate)]))
       end do
    end if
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
  ! Sets the first point of a moment as a node of every element: no
  ! basis function, so that the tuple at a quadrature point is formed
  ! as before, and, at the derivative index past the basis's last, a
  ! test function that is the weight of each quadrature point. The
  ! equation of an unknown of time alone, tested so, is its integral
  ! over the cells, stated at the first point of the moment. At the
  ! index after it, a test function that is one at the first quadrature
  ! point of the first cell and zero elsewhere: an equation tested so
  ! is stated by its value there.
  !===================================================================!

  pure subroutine with_first_point(this)

    class(element_quadrature), intent(inout) :: this

    real(dp), allocatable :: basis(:,:,:,:,:), test(:,:,:,:,:)
    integer , allocatable :: node(:,:)
    integer               :: d, nn

    d  = ubound(this % test, 1) + 1
    nn = this % num_nodes()
    allocate(basis(0:d + 1, 0:ubound(this % basis, 2), nn + 1, size(this % basis, 4), size(this % basis, 5)), &
         & source=0.0_dp)
    allocate(test(0:d + 1, 0:ubound(this % basis, 2), nn + 1, size(this % basis, 4), size(this % basis, 5)), &
         & source=0.0_dp)
    basis(0:d - 1, :, 1:nn, :, :) = this % basis
    test(0:d - 1, :, 1:nn, :, :)  = this % test
    test(d, 0, nn + 1, :, :)      = this % weight
    test(d + 1, 0, nn + 1, 1, 1)  = 1.0_dp
    allocate(node(nn + 1, size(this % node, 2)))
    node(1:nn, :)   = this % node
    node(nn + 1, :) = 1
    call move_alloc(basis, this % basis)
    call move_alloc(test, this % test)
    call move_alloc(node, this % node)
    this % weighted_row = d

  end subroutine with_first_point

end module operation_derivative_approximation
