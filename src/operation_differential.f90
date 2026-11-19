!=====================================================================!
! Module that states the differential operators on a graph, compiled
! onto stencils.
!
! Values are defined on vertices or on edges; three elementary steps
! map them, and each step is an affine sparse map, a matrix plus a
! constant vector, the constant storing the contribution of the
! boundary values:
!
!    S   the average step        edges x vertices
!
!        z_e = (q_i + q_j)/2, or one end, chosen by the sign of the
!        coefficient when the step applies it. The half is the mean of
!        a straight-line q along the edge. An edge with no head reads
!        the stored boundary value in place of the head, which enters
!        the constant.
!
!    G   the difference step     edges x vertices
!
!        z_e = c (q_j - q_i) / h_e
!
!    D   the incidence step      vertices x edges
!
!        y_v = (out - in) / m_v : the values on edges leaving v, minus
!        the values on edges entering v, over the measure of v. An
!        edge with no head contributes to its tail alone.
!
!      q_1 ---- e_1 ----> q_2 ---- e_2 ----> q_3          e: tail i -> head j
!
!      S    z_e1 = (q_1 + q_2)/2
!      G    z_e1 = c (q_2 - q_1)/h
!      D    y_2  = (z_e2 - z_e1)/m        leaving minus entering
!
!      D G  y_2  = (q_3 - 2 q_2 + q_1)/(h m)      the second difference
!
! The operator of order n is the composition of those maps by parity,
!
!    vertex(0) = C q            vertex(n) = D edge(n-1)
!    edge(0)   = S q            edge(n)   = G vertex(n-1)
!
!    vertex(2k)   = (D G)^k
!    vertex(2k+1) = (D G)^k D S
!
! and a composition of affine maps is one affine map,
!
!    (A2, k2) o (A1, k1) = (A2 A1, A2 k1 + k2),
!
! computed here by sparse triple composition with duplicate (row,
! column) entries combined. The coefficient is applied by the innermost
! step, so a per-edge coefficient makes order 2 the operator
! div(k grad q).
!
! The adjoint is the transpose. With adjoint true the operator applies
! the transpose of the composed matrix, rows and columns swapped, the
! constant removed, because the adjoint acts on the linear part. No
! reversed step kernels exist: (C B A)^T = A^T B^T C^T is an identity
! of the composition, not code.
!
! The stencil interface. The composed map on the vertex landing is
! square, and stencil_of returns it as a stencil, the same triples, the
! same constant, so a minimizer can state the explicit matrix directly.
! The edge landing is a rectangular relation (edges x vertices) and is
! rejected there, because a stencil's input and output share one vertex
! set. apply is the transfer along the composed pairs, the product of
! the rows along the columns.
!
! One incidence C, read from either side, makes D = M^{-1} C and
! G = -H^{-1} C^T (the graph's incidence); the balance and the face rows
! of a mesh (incidence_rows, of the stencil) read the same C.
!
! Given an edge field on the vertex landing, the composition enters at
! the incidence step: order 1 is then the divergence of that field.
! Given no field, or a field on the wrong domain, the operator returns
! zeros rather than reading memory that was not passed.
!
! Each step reads an edge's two ends, so order n reaches exactly n
! rings of neighbours; the composed pattern states that reach
! explicitly. Exactness is claimed on the uniform chain, where the
! discrete formulas coincide with calculus, and the test suite checks
! those numbers. No physical names and no physical signs are defined
! here; models state their own.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_differential

  use util_precision   , only : dp
  use operation_action , only : operation, contract
  use operation_action , only : binding, bound_value
  use operation_action , only : emit
  use view_directed    , only : directed_graph
  use field_calculus   , only : field, FIELD_REAL
  use graph_fractal    , only : graph
  use view_directed    , only : SIDE_VERTEX, SIDE_EDGE
  use field_stored     , only : stored_field
  use operation_stencil, only : stencil
  use relation_correspondence, only : correspondence, many_to_one, many_to_many, compose, distinct

  implicit none

  private

  public :: differential_operator
  public :: gradient, interpolation, divergence, laplacian
  public :: stencil_of

  !-------------------------------------------------------------------!
  ! Type that models a differential operator: its landing, its order,
  ! and the shared parameters. Each parameter is one number for the
  ! uniform case, with an optional per-entity array that takes
  ! precedence when allocated:
  !
  !    coefficient   c     applied at the innermost step (per edge;
  !                        per vertex at order 0 on the vertex side)
  !    spacing       h_e   the length of an edge, in G
  !    measure       m_v   the size of a vertex, in D
  !    boundary      b_e   the value substituted for the missing end
  !                        of an edge with no head, in S and G
  !-------------------------------------------------------------------!

  type, extends(operation) :: differential_operator

     integer :: landing = SIDE_VERTEX
     integer :: order   = 2

     logical :: adjoint   = .false.
     logical :: one_sided = .false.

     real(dp)              :: coefficient    = 1.0_dp
     real(dp), allocatable :: coefficients(:)
     real(dp)              :: spacing        = 1.0_dp
     real(dp), allocatable :: spacings(:)
     real(dp)              :: measure        = 1.0_dp
     real(dp), allocatable :: measures(:)
     real(dp)              :: boundary_value = 0.0_dp
     real(dp), allocatable :: boundary_values(:)

   contains

     procedure :: domain => operator_domain
     procedure :: apply  => operator_apply

     procedure, private, non_overridable :: compiled_map
     procedure, private, non_overridable :: read_values
  end type differential_operator

  interface differential_operator
     module procedure create
  end interface differential_operator

  !-------------------------------------------------------------------!
  ! Type that models one affine sparse map, y = A q + k: the triples of
  ! A and the constant k, with the two extents. Private: maps are the
  ! module's internal representation, not part of its interface.
  !-------------------------------------------------------------------!

  type :: affine_map

     integer :: nrows = 0
     integer :: ncols = 0

     integer , allocatable :: rows(:)
     integer , allocatable :: cols(:)
     real(dp), allocatable :: weights(:)
     real(dp), allocatable :: constants(:)

  end type affine_map

contains

  !===================================================================!
  ! Creates an operator: landing and order first; every parameter
  ! optional; each array takes precedence over its scalar when given.
  ! one_sided applies to the edge landing, adjoint to the vertex
  ! landing: when true, the operator applies its transpose.
  !===================================================================!

  type(differential_operator) function create &
       & (landing, order, coefficient, coefficients, spacing, spacings, &
       &  measure, measures, boundary_value, boundary_values, one_sided, &
       &  adjoint, label) result(this)

    integer         , intent(in)           :: landing
    integer         , intent(in)           :: order
    real(dp)        , intent(in), optional :: coefficient
    real(dp)        , intent(in), optional :: coefficients(:)
    real(dp)        , intent(in), optional :: spacing
    real(dp)        , intent(in), optional :: spacings(:)
    real(dp)        , intent(in), optional :: measure
    real(dp)        , intent(in), optional :: measures(:)
    real(dp)        , intent(in), optional :: boundary_value
    real(dp)        , intent(in), optional :: boundary_values(:)
    logical         , intent(in), optional :: one_sided
    logical         , intent(in), optional :: adjoint
    character(len=*), intent(in), optional :: label

    this % landing = landing
    this % order   = max(order, 0)

    if (present(one_sided))       this % one_sided      = one_sided
    if (present(adjoint))         this % adjoint        = adjoint

    if (present(coefficient))     this % coefficient    = coefficient
    if (present(coefficients))    allocate(this % coefficients, source=coefficients)
    if (present(spacing))         this % spacing        = spacing
    if (present(spacings))        allocate(this % spacings, source=spacings)
    if (present(measure))         this % measure        = measure
    if (present(measures))        allocate(this % measures, source=measures)
    if (present(boundary_value))  this % boundary_value = boundary_value
    if (present(boundary_values)) allocate(this % boundary_values, source=boundary_values)

    ! One argument: the field differentiated, of any component count
    call this % declare_arguments(1, [contract(FIELD_REAL)], label=operator_label(this % order, label))

  end function create

  !===================================================================!
  ! Returns the gradient, the first of the named operators. Four
  ! operators used by every equation, as plain functions, so a call
  ! site reads as the calculus:
  !
  !    gradient(...)        the slope along each edge         G
  !    interpolation(...)   the average onto each edge        S
  !    divergence(...)      the incidence step on an edge     D
  !                         field
  !    laplacian(...)       the second derivative at each     D G
  !                         vertex
  !===================================================================!

  type(differential_operator) function gradient(coefficient, coefficients, &
       & spacing, spacings, boundary_value, boundary_values) result(this)

    real(dp), intent(in), optional :: coefficient, coefficients(:)
    real(dp), intent(in), optional :: spacing, spacings(:)
    real(dp), intent(in), optional :: boundary_value, boundary_values(:)

    this = differential_operator(SIDE_EDGE, 1, coefficient=coefficient, &
         & coefficients=coefficients, spacing=spacing, spacings=spacings, &
         & boundary_value=boundary_value, boundary_values=boundary_values, &
         & label='gradient')

  end function gradient

  !===================================================================!
  ! Returns the interpolation: the average onto each edge
  !===================================================================!

  type(differential_operator) function interpolation(coefficient, coefficients, &
       & boundary_value, boundary_values) result(this)

    real(dp), intent(in), optional :: coefficient, coefficients(:)
    real(dp), intent(in), optional :: boundary_value, boundary_values(:)

    this = differential_operator(SIDE_EDGE, 0, coefficient=coefficient, &
         & coefficients=coefficients, boundary_value=boundary_value, &
         & boundary_values=boundary_values, label='interpolation')

  end function interpolation

  !===================================================================!
  ! Returns the divergence: the incidence step on an edge field
  !===================================================================!

  type(differential_operator) function divergence(coefficient, coefficients, &
       & measure, measures) result(this)

    real(dp), intent(in), optional :: coefficient, coefficients(:)
    real(dp), intent(in), optional :: measure, measures(:)

    this = differential_operator(SIDE_VERTEX, 1, coefficient=coefficient, &
         & coefficients=coefficients, measure=measure, measures=measures, &
         & label='divergence')

  end function divergence

  !===================================================================!
  ! Returns the laplacian: the second derivative at each vertex
  !===================================================================!

  type(differential_operator) function laplacian(coefficient, coefficients, &
       & spacing, spacings, measure, measures, boundary_value, boundary_values) result(this)

    real(dp), intent(in), optional :: coefficient, coefficients(:)
    real(dp), intent(in), optional :: spacing, spacings(:)
    real(dp), intent(in), optional :: measure, measures(:)
    real(dp), intent(in), optional :: boundary_value, boundary_values(:)

    this = differential_operator(SIDE_VERTEX, 2, coefficient=coefficient, &
         & coefficients=coefficients, spacing=spacing, spacings=spacings, &
         & measure=measure, measures=measures, boundary_value=boundary_value, &
         & boundary_values=boundary_values, label='laplacian')

  end function laplacian

  !===================================================================!
  ! Returns the name: a named operator reports its label; any other
  ! reports its order
  !===================================================================!

  pure function operator_label(order, label) result(name)

    integer         , intent(in)           :: order
    character(len=*), intent(in), optional :: label
    character(len=:), allocatable          :: name

    character(len=12) :: digits

    write(digits, '(i0)') order
    name = 'derivative of order ' // trim(digits)
    if (present(label)) name = label

  end function operator_label

  !===================================================================!
  ! Returns the domain: every edge, or every vertex, by the landing. An
  ! operator on a subset is a second instance given that subset's
  ! graph.
  !===================================================================!

  subroutine operator_domain(this, input_graph, domain, num_entries)

    class(differential_operator), intent(in)  :: this
    class(directed_graph)       , intent(in)  :: input_graph
    type(graph)                 , intent(out) :: domain
    integer                     , intent(out) :: num_entries

    if (this % landing == SIDE_EDGE) then
       domain      = input_graph % edge_set()
       num_entries = input_graph % num_edges()
    else
       domain      = input_graph % vertex_set()
       num_entries = input_graph % num_vertices()
    end if

  end subroutine operator_domain

  !===================================================================!
  ! Returns a parameter at each of n entities: the array takes
  ! precedence when allocated, its last value past its end
  !===================================================================!

  pure function parameters_at(uniform, varying, n) result(values)

    real(dp)             , intent(in) :: uniform
    real(dp), allocatable, intent(in) :: varying(:)
    integer              , intent(in) :: n
    real(dp), allocatable             :: values(:)

    integer :: e

    if (allocated(varying)) then
       values = varying([(min(e, size(varying)), e = 1, n)])
    else
       values = spread(uniform, 1, n)
    end if

  end function parameters_at

  !===================================================================!
  ! Returns the average step S, edges x vertices, the first of the
  ! three step maps. When it applies the coefficient and the one-sided
  ! flag is set, the sign of the per-edge coefficient selects the end:
  ! positive samples the tail, negative the head; otherwise both ends,
  ! half each. A missing head reads the boundary value into the
  ! constant.
  !
  !      selected     sampled                 weight
  !      > 0          the tail                c
  !      < 0          the head, or b_e        c
  !      0            both, half each         c / 2
  !===================================================================!

  function average_map(g, one_sided_by, with_c, op_c, op_cs, &
       & op_b, op_bs) result(a)

    class(directed_graph), intent(in) :: g
    real(dp)             , intent(in) :: one_sided_by
    logical              , intent(in) :: with_c
    real(dp)             , intent(in) :: op_c
    real(dp), allocatable, intent(in) :: op_cs(:)
    real(dp)             , intent(in) :: op_b
    real(dp), allocatable, intent(in) :: op_bs(:)
    type(affine_map)                  :: a

    type(many_to_one)     :: edge_of, vertex_of
    real(dp), allocatable :: role(:), c(:), selected(:), share(:)
    integer , allocatable :: edges(:)
    logical , allocatable :: chosen(:)
    integer               :: e, ne

    ! The incidence, and the extents
    edge_of   = g % incidence(SIDE_EDGE)
    vertex_of = g % incidence(SIDE_VERTEX)
    role      = real(g % incidence_roles(), dp)
    ne        = g % num_edges()
    a % nrows = ne
    a % ncols = g % num_vertices()

    ! The coefficient of each edge and the end it selects
    c        = spread(1.0_dp, 1, ne)
    selected = spread(one_sided_by, 1, ne)
    if (with_c) c        = parameters_at(op_c, op_cs, ne)
    if (with_c) selected = sign(1.0_dp, c) * merge(1.0_dp, 0.0_dp, one_sided_by /= 0.0_dp)
    share = merge(0.5_dp, 1.0_dp, selected == 0.0_dp)

    ! The pairs at the selected end, or at both ends, half each
    edges       = edge_of % pair_targets()
    chosen      = selected(edges) == 0.0_dp .or. selected(edges) * role > 0.0_dp
    a % rows    = pack(edges, chosen)
    a % cols    = pack(vertex_of % pair_targets(), chosen)
    a % weights = pack(c(edges) * share(edges), chosen)

    ! A headless edge that reads its head reads the boundary value
    a % constants = merge(c * share * parameters_at(op_b, op_bs, ne), 0.0_dp, &
         & [(edge_of % multiplicity(e) == 1, e = 1, ne)] .and. selected <= 0.0_dp)

  end function average_map

  !===================================================================!
  ! Returns the difference step G, edges x vertices:
  !
  !    z_e = c (q_head - q_tail) / h_e,
  !
  ! the head replaced by the boundary value, into the constant, on an
  ! edge with no head.
  !===================================================================!

  function difference_map(g, with_c, op_c, op_cs, op_h, op_hs, &
       & op_b, op_bs) result(a)

    class(directed_graph), intent(in) :: g
    logical              , intent(in) :: with_c
    real(dp)             , intent(in) :: op_c
    real(dp), allocatable, intent(in) :: op_cs(:)
    real(dp)             , intent(in) :: op_h
    real(dp), allocatable, intent(in) :: op_hs(:)
    real(dp)             , intent(in) :: op_b
    real(dp), allocatable, intent(in) :: op_bs(:)
    type(affine_map)                  :: a

    type(many_to_one)     :: edge_of, vertex_of
    real(dp), allocatable :: role(:), w(:)
    integer               :: e, ne

    ! The incidence, and the extents
    edge_of   = g % incidence(SIDE_EDGE)
    vertex_of = g % incidence(SIDE_VERTEX)
    role      = real(g % incidence_roles(), dp)
    ne        = g % num_edges()
    a % nrows = ne
    a % ncols = g % num_vertices()

    ! The weight of each edge, c / h
    w = 1.0_dp / parameters_at(op_h, op_hs, ne)
    if (with_c) w = parameters_at(op_c, op_cs, ne) / parameters_at(op_h, op_hs, ne)

    ! The transpose of the incidence, by minus the weight: -w on the
    ! tail and +w on the head
    a % rows    = edge_of % pair_targets()
    a % cols    = vertex_of % pair_targets()
    a % weights = -role * w(a % rows)

    ! A headless edge reads the boundary value in place of its head
    a % constants = merge(w * parameters_at(op_b, op_bs, ne), 0.0_dp, &
         & [(edge_of % multiplicity(e) == 1, e = 1, ne)])

  end function difference_map

  !===================================================================!
  ! Returns the incidence step D, vertices x edges:
  !
  !    y_v = (out - in) / m_v.
  !
  ! Out minus in gives the derivatives the conventional signs; an edge
  ! with no head contributes to its tail alone.
  !
  !      edge e, tail t, head h     D(t, e) = +1/m_t     D(h, e) = -1/m_h
  !===================================================================!

  function incidence_map(g, op_m, op_ms) result(a)

    class(directed_graph), intent(in) :: g
    real(dp)             , intent(in) :: op_m
    real(dp), allocatable, intent(in) :: op_ms(:)
    type(affine_map)                  :: a

    type(many_to_one)     :: edge_of, vertex_of
    real(dp), allocatable :: role(:), m(:)

    ! The incidence, and the measure of each vertex
    edge_of   = g % incidence(SIDE_EDGE)
    vertex_of = g % incidence(SIDE_VERTEX)
    role      = real(g % incidence_roles(), dp)
    m = parameters_at(op_m, op_ms, g % num_vertices())

    ! Each pair's role over the measure of its vertex
    a % nrows   = g % num_vertices()
    a % ncols   = g % num_edges()
    a % rows    = vertex_of % pair_targets()
    a % cols    = edge_of % pair_targets()
    a % weights = role / m(a % rows)
    allocate(a % constants(a % nrows), source=0.0_dp)

  end function incidence_map

  !===================================================================!
  ! Returns the diagonal map, n x n: y_i = c_i q_i. Order 0 on the
  ! vertex landing, and the per-edge coefficient of an edge-field
  ! entry.
  !===================================================================!

  pure function diagonal_map(n, op_c, op_cs) result(a)

    integer              , intent(in) :: n
    real(dp)             , intent(in) :: op_c
    real(dp), allocatable, intent(in) :: op_cs(:)
    type(affine_map)                  :: a

    integer :: i

    a % nrows   = n
    a % ncols   = n
    a % rows    = [(i, i = 1, n)]
    a % cols    = a % rows
    a % weights = parameters_at(op_c, op_cs, n)
    allocate(a % constants(n), source=0.0_dp)

  end function diagonal_map

  !===================================================================!
  ! Returns the composition of affine maps:
  !
  !    (A2, k2) o (A1, k1) = (A2 A1, A2 k1 + k2),
  !
  ! by the composition of their pairs: the inner extent of A2 must equal
  ! A1's row count, checked because a mismatch means the chain was
  ! assembled incorrectly. The paths of one (row, column) are summed
  ! onto their distinct pair, so the result is a matrix, one entry per
  ! pair, in the order of the rows and of the columns in each row.
  !
  !      A2 entry (r, s, w2)  x  A1 entries (s, c, w1)  ->  (r, c, w2 w1)
  !===================================================================!

  function composition(a2, a1) result(a)

    type(affine_map), intent(in) :: a2, a1
    type(affine_map)             :: a

    class(correspondence), allocatable :: by_row
    type(many_to_many)                 :: paths, unique
    type(many_to_one)                  :: onto
    integer , allocatable              :: first(:), second(:)
    real(dp), allocatable              :: w(:)
    integer                            :: r, k

    if (a2 % ncols /= a1 % nrows) then
       error stop 'differential_operator: compose requires a2 % ncols == a1 % nrows, but they differ'
    end if

    a % nrows = a2 % nrows
    a % ncols = a1 % ncols

    ! The paths from a row of A2 through a row of A1 to a column, in
    ! the order of A2's entries and of A1's entries in each row
    call compose(many_to_many(of=reshape([a2 % rows, a2 % cols], [2, size(a2 % rows)], order=[2, 1]), &
         & from=a2 % nrows, to=a2 % ncols), many_to_many(of=reshape([a1 % rows, a1 % cols], [2, size(a1 % rows)], &
         & order=[2, 1]), from=a1 % nrows, to=a1 % ncols), paths, first, second)

    ! The distinct pairs, ordered by column, each the sum of its paths'
    ! products in the order of the paths
    call distinct(paths, unique, onto)
    w = onto % sum(a2 % weights(first) * a1 % weights(second))

    ! Read by row, the columns of each row ascending
    allocate(by_row, source=unique % converse())
    a % rows    = [((r, k = by_row % preimage_first(r), by_row % preimage_first(r + 1) - 1), r = 1, a % nrows)]
    a % cols    = by_row % source_at([(k, k = 1, by_row % count())])
    a % weights = w(by_row % pair_at([(k, k = 1, by_row % count())]))

    ! The constant is mapped through the outer map
    a % constants = affine_product(a2, a1 % constants, 1)

  end function composition

  !===================================================================!
  ! Returns the transpose: rows and columns swapped, the constant
  ! removed, the adjoint acting on the linear part
  !===================================================================!

  pure function transpose_of(a) result(t)

    type(affine_map), intent(in) :: a
    type(affine_map)             :: t

    t % nrows = a % ncols
    t % ncols = a % nrows

    t % rows    = a % cols
    t % cols    = a % rows
    t % weights = a % weights

    allocate(t % constants(t % nrows))
    t % constants = 0.0_dp

  end function transpose_of

  !===================================================================!
  ! Returns the vertex chain of an order, the parity chain as the
  ! definition states: vertex(0) = C, vertex(n) = D edge(n-1); edge(0)
  ! = S, edge(1) = G, edge(n) = G vertex(n-1) with G bare. The
  ! innermost step applies the coefficient: the average one-sided by
  ! the coefficient's sign (one_sided_by = 1) wherever a vertex chain
  ! reaches it, and by the operator's own flag only at compiled_map's
  ! direct edge order 0. The composition associates as
  ! D (G (D (... S_c))), innermost first. The incidence map is formed at
  ! each vertex level, once for every order the tree uses.
  !
  !      vertex(3) = D  edge(2) = D  G  vertex(1) = D  G  D  edge(0)
  !                                                          S_c
  !===================================================================!

  recursive function vertex_chain(order, g, c, cs, h, hs, m, ms, b, bs) &
       & result(a)

    integer              , intent(in) :: order
    class(directed_graph), intent(in) :: g
    real(dp)             , intent(in) :: c, h, m, b
    real(dp), allocatable, intent(in) :: cs(:), hs(:), ms(:), bs(:)
    type(affine_map)                  :: a

    if (order <= 0) then
       a = diagonal_map(g % num_vertices(), c, cs)
    else
       a = composition(incidence_map(g, m, ms), &
            & edge_chain(order - 1, g, 1.0_dp, c, cs, h, hs, m, ms, b, bs))
    end if

  end function vertex_chain

  !===================================================================!
  ! Returns the edge chain of an order: S at order 0, G with the
  ! coefficient at order 1, and the bare G after the vertex chain of
  ! n - 1 above
  !===================================================================!

  recursive function edge_chain(order, g, one_sided_by, c, cs, h, hs, &
       & m, ms, b, bs) result(a)

    integer              , intent(in) :: order
    class(directed_graph), intent(in) :: g
    real(dp)             , intent(in) :: one_sided_by, c, h, m, b
    real(dp), allocatable, intent(in) :: cs(:), hs(:), ms(:), bs(:)
    type(affine_map)                  :: a

    if (order <= 0) then
       a = average_map(g, one_sided_by, .true., c, cs, b, bs)
    else if (order == 1) then
       a = difference_map(g, .true., c, cs, h, hs, b, bs)
    else
       a = composition(difference_map(g, .false., c, cs, h, hs, b, bs), &
            & vertex_chain(order - 1, g, c, cs, h, hs, m, ms, b, bs))
    end if

  end function edge_chain

  !===================================================================!
  ! Returns the whole operator as one affine map, by landing and entry:
  !
  !    edge landing            the edge chain of the order: S, G, or G
  !                            (bare) after the vertex chain of n - 1
  !    vertex landing          the vertex chain, transposed when
  !                            adjoint
  !    vertex landing, entry   diag(c) then D, then the bare vertex
  !    on an edge field        chain of n - 1: order 1 is the
  !                            divergence of the given field
  !===================================================================!

  function compiled_map(this, g, enters_on_edges) result(a)

    class(differential_operator), intent(in) :: this
    class(directed_graph)       , intent(in) :: g
    logical                     , intent(in) :: enters_on_edges
    type(affine_map)                         :: a

    real(dp), allocatable :: elapsed(:)   ! never allocated: the
                                          ! coefficient is applied once

    if (this % landing == SIDE_EDGE) then

       ! The operator's one-sided flag applies only to its own order 0;
       ! every average inside a chain is one-sided by its sign
       a = edge_chain(this % order, g, merge(1.0_dp, 0.0_dp, this % one_sided), &
            & this % coefficient, this % coefficients, &
            & this % spacing, this % spacings, &
            & this % measure, this % measures, &
            & this % boundary_value, this % boundary_values)

    else if (enters_on_edges) then

       a = composition(incidence_map(g, this % measure, this % measures), &
            & diagonal_map(g % num_edges(), this % coefficient, &
            & this % coefficients))
       if (this % order > 1) then
          a = composition(vertex_chain(this % order - 1, g, &
               & 1.0_dp, elapsed, &
               & this % spacing, this % spacings, &
               & this % measure, this % measures, &
               & this % boundary_value, this % boundary_values), a)
       end if

    else

       a = vertex_chain(this % order, g, &
            & this % coefficient, this % coefficients, &
            & this % spacing, this % spacings, &
            & this % measure, this % measures, &
            & this % boundary_value, this % boundary_values)
       if (this % adjoint) a = transpose_of(a)

    end if

  end function compiled_map

  !===================================================================!
  ! Returns the compiled operator as a stencil, the stencil interface.
  ! Only the vertex landing compiles to one, because a stencil's input
  ! and output share one vertex set; the edge landing is a rectangular
  ! relation and stops the program here.
  !===================================================================!

  impure function stencil_of(operator, input_graph) result(compiled)

    type(differential_operator), intent(in) :: operator
    class(directed_graph)      , intent(in) :: input_graph
    type(stencil)                           :: compiled

    type(affine_map)   :: a
    character(len=250) :: message

    if (operator % landing /= SIDE_VERTEX) then
       write(message,'(a,i0,a,i0)') 'differential_operator: only the vertex landing compiles to &
            &a stencil; operator % landing = ', operator % landing, ', SIDE_VERTEX = ', SIDE_VERTEX
       error stop trim(message)
    end if

    a = operator % compiled_map(input_graph, enters_on_edges=.false.)

    compiled = stencil(a % rows, a % cols, a % weights, &
         & a % constants, label=operator % name())

  end function stencil_of

  !===================================================================!
  ! Returns y = A q + k, num_components values an entry interleaved
  ! entry-fastest, the constant added to every component: a component
  ! that requires its own parameters requires its own operator instance
  !===================================================================!

  pure function affine_product(a, q, num_components) result(y)

    type(affine_map), intent(in) :: a
    real(dp)        , intent(in) :: q(:)
    integer         , intent(in) :: num_components
    real(dp), allocatable        :: y(:)

    type(many_to_one) :: by_column, by_row

    ! The constant on every component, the product over A's pairs added
    y         = reshape(spread(a % constants, 1, num_components), [a % nrows * num_components])
    by_column = many_to_one(of=a % cols, from=size(a % cols), to=a % ncols)
    by_row    = many_to_one(of=a % rows, from=size(a % rows), to=a % nrows)
    call by_row % product(along=by_column, weights=a % weights, x=q, into=y, adding=.true.)

  end function affine_product

  !===================================================================!
  ! Applies the operator: read the input, compile the map once, apply
  ! it to every component. A vertex field enters the chain at its innermost
  ! step; an edge field on the vertex landing enters at the incidence
  ! step; no field, or a field on the wrong domain, returns zeros rather
  ! than reading memory that was not passed.
  !===================================================================!

  subroutine operator_apply(this, input_graph, inputs, output)

    class(differential_operator), intent(in)           :: this
    class(directed_graph)       , intent(in)           :: input_graph
    type(binding)               , intent(in), optional :: inputs(:)
    class(field), allocatable   , intent(inout)        :: output

    type(stored_field)    :: out
    real(dp), allocatable :: q(:), y(:)
    integer               :: nv, ne, nout, nc
    logical               :: enters_on_edges

    nv = input_graph % num_vertices()
    ne = input_graph % num_edges()

    ! The input: vertex values first; on the vertex landing an edge
    ! field is also valid and enters at the incidence step
    enters_on_edges = .false.
    call this % read_values(inputs, input_graph, .false., nv, q, nc)
    if (nc == 0 .and. this % landing == SIDE_VERTEX) then
       call this % read_values(inputs, input_graph, .true., ne, q, nc)
       enters_on_edges = nc > 0
    end if

    if (this % landing == SIDE_EDGE) then
       nout = ne
       out  = stored_field(this % name(), input_graph % edge_set(), ne, &
            & num_components=max(nc, 1))
    else
       nout = nv
       out  = stored_field(this % name(), input_graph % vertex_set(), nv, &
            & num_components=max(nc, 1))
    end if

    ! The map compiled once, and applied to every component at once
    y = spread(0.0_dp, 1, nout * max(nc, 1))
    if (nc >= 1) y = affine_product(this % compiled_map(input_graph, enters_on_edges), q, nc)

    call out % set_real_vector(y)

    call emit(out, output)

  end subroutine operator_apply

  !===================================================================!
  ! Reads the input values once and returns the number of components in
  ! each entry. The field must cover the named side's whole set, by
  ! identity, because the transfer indexes it densely; anything else
  ! leaves a zero-length array and zero components.
  !===================================================================!

  subroutine read_values(this, inputs, input_graph, on_edges, n, q, num_components)

    class(differential_operator), intent(in)           :: this
    type(binding)               , intent(in), optional :: inputs(:)
    class(directed_graph)       , intent(in)           :: input_graph
    logical                     , intent(in)           :: on_edges
    integer                     , intent(in)           :: n
    real(dp), allocatable       , intent(out)          :: q(:)
    integer                     , intent(out)          :: num_components

    type(graph)               :: dom, expected
    class(field), allocatable :: value

    num_components = 0

    if (present(inputs)) then
       call bound_value(inputs, this % argument(1), value)
       select type (state => value)
       class is (stored_field)
          dom = state % domain()
          if (on_edges) then
             expected = input_graph % edge_set()
          else
             expected = input_graph % vertex_set()
          end if
          if (dom % same_as(expected)) then
             num_components = max(state % num_components(), 1)
             call state % real_vector(q)
             if (size(q) == n * num_components) return
             num_components = 0
          end if
       end select
    end if

    allocate(q(0))

  end subroutine read_values

end module operation_differential
