!=====================================================================!
! Module that states the stencil operator: a matrix as the tower
! represents it.
!
! A sparse matrix is a graph with a number on every edge. This type is
! that definition, stored: it contains a stored graph, one directed
! edge per dependency, column to row; a field of weights on that
! graph's edges; and a field of constants on its vertices, the affine
! part contributed by boundary values. Its apply traverses the edges
! once:
!
!      y(head) += weight * q(tail)
!
!      |  2  -1   0 |          1 <-- -1 --> 2 <-- -1 --> 3
!      | -1   2  -1 |          and a loop of weight 2 at each vertex
!      |  0  -1   2 |
!                              y(i) = c(i) + sum over edges j -> i of a_ij q(j)
!
! Because the pattern is a graph, the structure queries require no
! additional operations: the sparsity gives adjacency, the colouring
! traversal runs on it for probing and sweeps, and a coarsener applied
! to it is the Galerkin construction of a coarse operator. This is the
! spatial concretion of the discretization, and the family contract is
! satisfied: the pattern is exposed by contract. Nothing here records
! where the weights came from: a scheme computes them from geometry, a
! multigrid from a product, a test from explicit values.
!
! Interpreted and compiled. The calculus's differential operator and
! this type are the same mathematics in two execution styles. The
! differential operator interprets: it reads the host's incidence at
! every apply, matrix-free, always recomputed, the default. The stencil
! is the compiled form: weights computed once and traversed many times,
! for coarse levels, preconditioners, assembled exactness. Neither
! depends on the other's implementation.
!
! A stencil is also compiled from any operation by evaluation on the
! standard basis (zero state -> constant, basis vector minus constant
! -> column), and transposed from another stencil (edges reversed,
! constants removed: the affine part of a map has no transpose).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_stencil

  use util_precision      , only : dp
  use view_directed       , only : directed_graph, SIDE_VERTEX, SIDE_EDGE
  use field_calculus      , only : field, FIELD_REAL
  use operation_action    , only : operation, variation, contract
  use operation_action    , only : binding, bound_real_vector
  use operation_action    , only : emit, dense_of_triples
  use field_stored        , only : stored_field, typed_field_domain
  use view_directed_stored, only : stored_directed_graph
  use graph_fractal       , only : graph
  use relation_binary     , only : group_by_key
  use relation_correspondence, only : correspondence, many_to_one, many_to_many, distinct, compose

  implicit none

  private

  public :: stencil
  public :: combine_triples
  public :: triple_list
  public :: compile_matrix_from_action
  public :: compile_entries_from_action
  public :: incidence_rows

  !-------------------------------------------------------------------!
  ! Type that models the stencil: the pattern, a weight per edge, and a
  ! constant per vertex
  !
  !      pattern      edge e: tail = column, head = row
  !      weights      w(e), on the pattern's edges
  !      constants    c(v), on the pattern's vertices
  !-------------------------------------------------------------------!

  type, extends(operation) :: stencil

     type(stored_directed_graph) :: pattern

     type(stored_field) :: weights
     type(stored_field) :: constants

   contains

     ! The operation, the matrix and its transforms
     procedure :: apply          => stencil_apply
     procedure :: entries        => stencil_entries
     procedure :: transpose      => stencil_transpose
     procedure :: reverse        => stencil_reverse
     procedure :: restricted     => stencil_restricted
     procedure :: partial_action => stencil_partial_action

     ! Partial products and blocks, for relaxations and parts
     procedure :: column_product
     procedure :: row_product
     procedure :: diagonal_blocks

     procedure, private, non_overridable :: accumulate_edges
  end type stencil

  !-------------------------------------------------------------------!
  ! Type that models a list of (row, column, weight) triples being
  ! gathered, the capacity doubling when it is exhausted. Every
  ! assembly on the tower appends to one of these and reads the filled
  ! entries out; none maintains its own counter.
  !
  !      rows, columns, weights   (1:filled) placed, the rest capacity
  !-------------------------------------------------------------------!

  type :: triple_list

     integer               :: filled = 0
     integer , allocatable :: rows(:), columns(:)
     real(dp), allocatable :: weights(:)

   contains

     procedure :: assign
     procedure :: entries

  end type triple_list

  interface stencil
     module procedure create
     module procedure create_dense
     module procedure create_compiled
  end interface stencil

contains

  !===================================================================!
  ! Creates a stencil from the triples and the constants. The triples
  ! become the dependency graph, one edge per (row, column) pair, tail
  ! at the column, head at the row, and the numbers become its fields.
  !===================================================================!

  type(stencil) function create(rows, columns, weights, &
       & constant, label) result(this)

    integer         , intent(in)           :: rows(:)
    integer         , intent(in)           :: columns(:)
    real(dp)        , intent(in)           :: weights(:)
    real(dp)        , intent(in)           :: constant(:)
    character(len=*), intent(in), optional :: label

    character(len=:), allocatable :: stencil_label
    integer                       :: nv

    nv = size(constant)

    this % pattern = stored_directed_graph(nv, tails=columns, heads=rows)

    this % weights   = stored_field('stencil weights', this % pattern % edge_set(), this % pattern % num_edges())
    call this % weights % set_real_vector(weights)
    this % constants = stored_field('stencil constants', this % pattern % vertex_set(), this % pattern % num_vertices())
    call this % constants % set_real_vector(constant)

    stencil_label = 'stencil'
    if (present(label)) stencil_label = label

    ! One argument: the state the matrix multiplies; linear, so its one
    ! exact partial action is of degree one
    call this % declare_arguments(1, [contract(FIELD_REAL, 1)], label=stencil_label, max_degree=1)

  end function create

  !===================================================================!
  ! Creates a stencil from a dense matrix: each entry becomes one
  ! weighted edge, column to row, constants zero. The matrix must be
  ! square, because a stencil's input and output share one vertex set;
  ! a rectangular array stops the program.
  !===================================================================!

  type(stencil) function create_dense(a, label) result(this)

    real(dp)        , intent(in)           :: a(:,:)
    character(len=*), intent(in), optional :: label

    integer , allocatable :: rows(:), columns(:)
    real(dp), allocatable :: weights(:), constant(:)
    integer               :: n, i, j
    character(len=250)    :: message

    n = size(a, 1)
    if (size(a, 2) /= n) then
       write(message,'(a,i0,a,i0)') 'stencil: a dense matrix must be square; size(a,1) = ', n, &
            & ', size(a,2) = ', size(a, 2)
       error stop trim(message)
    end if

    ! Every entry, column by column
    rows     = [((i, i = 1, n), j = 1, n)]
    columns  = [((j, i = 1, n), j = 1, n)]
    weights  = reshape(a, [n * n])
    constant = spread(0.0_dp, 1, n)

    this = create(rows, columns, weights, constant, label)

  end function create_dense

  !===================================================================!
  ! Creates a stencil from an operation by evaluation on the standard
  ! basis: the operation applied to the zero state is the constant, and
  ! applied to each basis vector minus that constant is one column.
  ! width is the number of values a state stores; it must be a positive
  ! whole multiple of the operation's domain size, and every apply must
  ! return exactly width values; both are checked and stop the program,
  ! because a mismatched column cannot be placed in the matrix. The
  ! label defaults to the operation's name.
  !===================================================================!

  type(stencil) function create_compiled(action, context, width, label) &
       & result(this)

    class(operation)     , intent(in)           :: action
    class(directed_graph), intent(in)           :: context
    integer              , intent(in)           :: width
    character(len=*)     , intent(in), optional :: label

    type(graph)           :: dom
    real(dp), allocatable :: a(:,:), constant(:)
    integer               :: n_dom, num_components
    character(len=250)    :: message

    call action % domain(context, dom, n_dom)

    if (n_dom <= 0) then
       write(message,'(a,i0)') 'stencil: the operation''s domain must be nonempty; n_dom = ', n_dom
       error stop trim(message)
    end if
    if (width <= 0 .or. mod(width, n_dom) /= 0) then
       write(message,'(a,i0,a,i0)') 'stencil: the width must be a positive whole multiple of &
            &n_dom; width = ', width, ', n_dom = ', n_dom
       error stop trim(message)
    end if

    num_components = width / n_dom

    call compile_matrix_from_action(action, context, dom, n_dom, width, &
         & num_components, a, constant)

    if (present(label)) then
       this = create_dense(a, label)
    else
       this = create_dense(a, action % name())
    end if
    call this % constants % set_real_vector(constant)

  end function create_compiled

  !===================================================================!
  ! Returns the columns of a linear operation, one per basis vector,
  ! h the inputs fixed if any:
  !
  !      j = 0      F(0, h)                the constant c, retained
  !      j >= 1     F(e_j, h) - c          column j of A
  !
  ! The compiled stencil and the direct solver both read their matrix
  ! here. A stencil is its own matrix: it is read from its edges.
  !===================================================================!

  subroutine compile_matrix_from_action(action, context, dom, n_dom, width, &
       & num_components, a, constant, stored)

    class(operation)     , intent(in) :: action
    class(directed_graph), intent(in) :: context
    type(graph)          , intent(in) :: dom
    integer              , intent(in) :: n_dom, width, num_components

    real(dp), allocatable, intent(out)          :: a(:,:), constant(:)
    type(stored_field)   , intent(in), optional :: stored(:)

    type(stored_field)        :: state
    class(field), allocatable :: output
    real(dp)    , allocatable :: e(:), y(:), weights(:)
    integer     , allocatable :: rows(:), columns(:)
    integer                   :: j
    character(len=250)        :: message

    ! A stencil is its own matrix. Evaluating it column by column costs
    ! one application per column to recover numbers the pattern already
    ! stores, so a stencil returns its matrix from its edges and only an
    ! operation of another kind is evaluated.
    select type (action)
    type is (stencil)
       if (action % pattern % num_vertices() == width) then
          call action % constants % real_vector(constant)
          call action % entries(rows, columns, weights)
          if (size(constant) == width .and. size(weights) == size(rows)) then
             call dense_of_triples(width, rows, columns, weights, a)
             return
          end if
       end if
    end select

    allocate(a(width, width), e(width))

    do j = 0, width
       e = 0.0_dp
       if (j > 0) e(j) = 1.0_dp
       state = stored_field('basis', dom, n_dom, num_components=num_components)
       call state % set_real_vector(e)
       if (present(stored)) then
          call action % apply(context, action % bind([state, stored]), output)
       else
          call action % apply(context, action % bind([state]), output)
       end if
       call output % real_vector(y)
       if (size(y) /= width) then
          write(message,'(a,i0,a,i0)') 'stencil: the operation result must match the width; &
               &size(y) = ', size(y), ', width = ', width
          error stop trim(message)
       end if
       if (j == 0) then
          constant = y
       else
          a(:, j) = y - constant
       end if
    end do

  end subroutine compile_matrix_from_action

  !===================================================================!
  ! Returns the entries of a linear operation that is a stencil of
  ! width vertices, its matrix as compile_matrix_from_action reads it
  ! from its edges, without the matrix: stated true, rows, columns and
  ! weights; false for an operation of another kind.
  !===================================================================!

  subroutine compile_entries_from_action(action, width, rows, columns, weights, stated)

    class(operation)     , intent(in)  :: action
    integer              , intent(in)  :: width
    integer , allocatable, intent(out) :: rows(:), columns(:)
    real(dp), allocatable, intent(out) :: weights(:)
    logical              , intent(out) :: stated

    real(dp), allocatable :: constant(:)

    stated = .false.
    select type (action)
    type is (stencil)
       if (action % pattern % num_vertices() /= width) return
       call action % constants % real_vector(constant)
       call action % entries(rows, columns, weights)
       stated = size(constant) == width .and. size(weights) == size(rows)
    end select

  end subroutine compile_entries_from_action

  !===================================================================!
  ! Returns the stencil restricted to a subset of its vertices,
  ! everything outside the subset fixed at the values given: the rows
  ! retained are those of the subset, a column inside it remains a
  ! dependency, and a column outside it is added to the row's constant
  ! as its weight times the fixed value. The result is the same linear
  ! map, restricted to the subset, with the outside as an affine part.
  !
  !      retained {1, 2}, vertex 3 fixed at v_3
  !
  !      | a11  a12 | a13 |          | a11  a12 |       | c1 + a13 v_3 |
  !      | a21  a22 | a23 |    ->    | a21  a22 |  q  + | c2 + a23 v_3 |
  !      | a31  a32 | a33 |
  !
  ! A member outside the vertices, or values of the wrong extent, stops
  ! the program.
  !===================================================================!

  function stencil_restricted(this, retained, values) result(sub)

    class(stencil), intent(in) :: this
    integer       , intent(in) :: retained(:)
    real(dp)      , intent(in) :: values(:)
    type(stencil)              :: sub

    integer , allocatable :: sub_of(:), rows(:), columns(:), heads(:), tails(:)
    real(dp), allocatable :: weights(:), w(:), constant(:), stored(:)
    type(triple_list)     :: triples
    integer               :: n, m, e, row
    character(len=250)    :: message

    n = this % pattern % num_vertices()
    m = size(retained)

    if (size(values) /= n) then
       write(message,'(a,i0,a,i0)') 'stencil: one fixed value is required per vertex; &
            &size(values) = ', size(values), ', num_vertices = ', n
       error stop trim(message)
    end if
    if (any(retained < 1) .or. any(retained > n)) then
       write(message,'(a,i0,a,i0,a,i0)') 'stencil: every retained member must be one of the &
            &vertices 1..', n, '; retained ranges from ', minval(retained), ' to ', maxval(retained)
       error stop trim(message)
    end if

    allocate(sub_of(n), source=0)
    sub_of(retained) = [(e, e = 1, m)]

    call this % entries(heads, tails, w)
    call this % constants % real_vector(stored)

    allocate(constant(m))
    constant = stored(retained)

    do e = 1, size(heads)
       row = sub_of(heads(e))
       if (row == 0) cycle
       if (sub_of(tails(e)) > 0) then
          call triples % assign(row, sub_of(tails(e)), w(e))
       else
          constant(row) = constant(row) + w(e) * values(tails(e))
       end if
    end do

    call triples % entries(rows, columns, weights)
    sub = stencil(rows, columns, weights, constant, label=this % name() // ' restricted')

  end function stencil_restricted

  !===================================================================!
  ! Returns the (row, column, weight) triples of the matrix, one per
  ! edge in the pattern's edge order: the row is the head, the column
  ! the tail. Weights not yet stored give an empty weight list.
  !===================================================================!

  pure subroutine stencil_entries(this, rows, columns, weights)

    class(stencil)       , intent(in)  :: this
    integer , allocatable, intent(out) :: rows(:), columns(:)
    real(dp), allocatable, intent(out) :: weights(:)

    integer :: e

    rows    = [(this % pattern % edge_head(e), e = 1, this % pattern % num_edges())]
    columns = [(this % pattern % edge_tail(e), e = 1, this % pattern % num_edges())]
    call this % weights % real_vector(weights)

  end subroutine stencil_entries

  !===================================================================!
  ! Applies the stencil: y = constants + the dependency edges,
  ! traversed once, each edge adding its weight times the tail's value
  ! to its head. With no inputs the constants alone are returned.
  !===================================================================!

  subroutine stencil_apply(this, input_graph, inputs, output)

    class(stencil)           , intent(in)           :: this
    class(directed_graph)    , intent(in)           :: input_graph
    type(binding)            , intent(in), optional :: inputs(:)
    class(field), allocatable, intent(inout)        :: output

    type(stored_field)       :: out
    type(typed_field_domain) :: image
    real(dp), allocatable    :: q(:), y(:)

    call this % constants % real_vector(y)

    if (present(inputs)) then
       call bound_real_vector(inputs, this % argument(1), q)
       call this % accumulate_edges(q, y)
    end if

    image = typed_field_domain(input_graph % vertex_set(), input_graph % num_vertices())
    out   = image % real_field(this % name(), y)

    call emit(out, output)

  end subroutine stencil_apply

  !===================================================================!
  ! Adds A q to y: the edge traversal, shared by apply and the tangent,
  ! each edge adding its weight times the tail's value to the head. The
  ! rows are read through the pattern's incoming incidence,
  !
  !      offsets(v) .. offsets(v + 1) - 1     the edges entering v
  !      indices(p)                           edge number e
  !      sources(e)                           its tail
  !
  ! each row accumulated locally and written once.
  !===================================================================!

  subroutine accumulate_edges(this, q, y)

    class(stencil), intent(in)    :: this
    real(dp)      , intent(in)    :: q(:)
    real(dp)      , intent(inout) :: y(:)

    real(dp), pointer :: w(:)

    ! The weights are read in place: an earlier apply copied the whole
    ! edge vector before reading it
    w => this % weights % real_values()
    if (.not. associated(w)) return

    ! The graph selects its orientation once and supplies its grouped
    ! incidence to one read. Each row is accumulated locally and
    ! written once, with no copy of the topology and no per-edge
    ! procedure call.
    call this % pattern % read_incoming(accumulate_rows)

  contains

    subroutine accumulate_rows(offsets, indices, sources)

      integer, intent(in) :: offsets(:), indices(:), sources(:)
      real(dp)            :: acc
      integer             :: e, p, v

      do v = 1, size(offsets) - 1
         acc = 0.0_dp
         do p = offsets(v), offsets(v + 1) - 1
            e = indices(p)
            acc = acc + w(e) * q(sources(e))
         end do
         y(v) = y(v) + acc
      end do

    end subroutine accumulate_rows

  end subroutine accumulate_edges

  !===================================================================!
  ! Adds the product of some columns with the values at those columns
  ! to y, with a factor: y = y + factor sum over c in columns of
  ! A(:, c) q(c). A relaxation that changes the unknowns of one colour
  ! class updates its residual through this with the factor -1, at the
  ! cost of the edges leaving those columns rather than of a product
  ! over every edge.
  !
  !      column_product           row_product
  !      | .  x  . |              | .  .  . |
  !      | .  x  . |              | x  x  x |  <- row r
  !      | .  x  . |              | .  .  . |
  !           ^ column c
  !===================================================================!

  subroutine column_product(this, columns, q, y, factor)

    class(stencil), intent(in)           :: this
    integer       , intent(in)           :: columns(:)
    real(dp)      , intent(in)           :: q(:)
    real(dp)      , intent(inout)        :: y(:)
    real(dp)      , intent(in), optional :: factor

    real(dp), pointer :: w(:)
    real(dp)          :: scale

    scale = 1.0_dp
    if (present(factor)) scale = factor
    w => this % weights % real_values()
    if (.not. associated(w)) return

    call this % pattern % read_outgoing(accumulate_columns)

  contains

    subroutine accumulate_columns(offsets, indices, targets)

      integer, intent(in) :: offsets(:), indices(:), targets(:)
      integer             :: k, c, p, e
      real(dp)            :: qc

      do k = 1, size(columns)
         c  = columns(k)
         qc = scale * q(c)
         if (qc == 0.0_dp) cycle
         do p = offsets(c), offsets(c + 1) - 1
            e = indices(p)
            y(targets(e)) = y(targets(e)) + w(e) * qc
         end do
      end do

    end subroutine accumulate_columns

  end subroutine column_product

  !===================================================================!
  ! Returns the product of some rows: y(r) = sum over the edges
  ! entering r of the weight times q at the tail, for each r in rows,
  ! without the constants; y elsewhere is left as given. An image that
  ! owns some rows of a distributed system forms its rows of A q
  ! through this.
  !===================================================================!

  subroutine row_product(this, rows, q, y)

    class(stencil), intent(in)    :: this
    integer       , intent(in)    :: rows(:)
    real(dp)      , intent(in)    :: q(:)
    real(dp)      , intent(inout) :: y(:)

    real(dp), pointer :: w(:)

    w => this % weights % real_values()
    if (.not. associated(w)) then
       y(rows) = 0.0_dp
       return
    end if

    call this % pattern % read_incoming(accumulate_some_rows)

  contains

    subroutine accumulate_some_rows(offsets, indices, sources)

      integer, intent(in) :: offsets(:), indices(:), sources(:)
      real(dp)            :: acc
      integer             :: k, v, p, e

      do k = 1, size(rows)
         v   = rows(k)
         acc = 0.0_dp
         do p = offsets(v), offsets(v + 1) - 1
            e   = indices(p)
            acc = acc + w(e) * q(sources(e))
         end do
         y(v) = acc
      end do

    end subroutine accumulate_some_rows

  end subroutine row_product

  !===================================================================!
  ! Returns the diagonal blocks of a stated width,
  ! d(i, k, b) = A(row, column) for row = (b-1) width + i and
  ! column = (b-1) width + k, read from the edges whose two ends lie in
  ! one block. A vertex count that is not a whole number of blocks is
  ! invalid input.
  !
  !      width 2         | d1  d1 | .   .  |
  !                      | d1  d1 | .   .  |
  !                      | .   .  | d2  d2 |
  !                      | .   .  | d2  d2 |
  !===================================================================!

  subroutine diagonal_blocks(this, width, d)

    class(stencil)       , intent(in)  :: this
    integer              , intent(in)  :: width
    real(dp), allocatable, intent(out) :: d(:,:,:)

    real(dp), pointer  :: w(:)
    integer            :: n, nb, e, row, column, b
    character(len=250) :: message

    n  = this % pattern % num_vertices()
    nb = n / width
    if (nb * width /= n) then
       write(message,'(a,i0,a,i0)') 'stencil: the diagonal blocks require a whole number of &
            &blocks; vertices = ', n, ', width = ', width
       error stop trim(message)
    end if
    allocate(d(width, width, nb), source=0.0_dp)

    w => this % weights % real_values()
    if (.not. associated(w)) return

    do e = 1, this % pattern % num_edges()
       row    = this % pattern % edge_head(e)
       column = this % pattern % edge_tail(e)
       b      = (row - 1) / width + 1
       if ((column - 1) / width + 1 /= b) cycle
       d(row - (b - 1) * width, column - (b - 1) * width, b) = &
            & d(row - (b - 1) * width, column - (b - 1) * width, b) + w(e)
    end do

  end subroutine diagonal_blocks

  !===================================================================!
  ! Applies the partial action. A stencil is linear, so it is its own
  ! tangent: the first partial action in its one argument is the edge
  ! traversal on the direction, without the constants. An order past
  ! one or an argument other than one stops the program, because a
  ! linear map in one argument has no other partial.
  !===================================================================!

  subroutine stencil_partial_action(this, input_graph, inputs, &
       & variations, output)

    class(stencil)           , intent(in)    :: this
    class(directed_graph)    , intent(in)    :: input_graph
    type(binding)            , intent(in)    :: inputs(:)
    type(variation)          , intent(in)    :: variations(:)
    class(field), allocatable, intent(inout) :: output

    type(stored_field)       :: out
    type(typed_field_domain) :: image
    real(dp), allocatable    :: v(:), y(:)
    character(len=250)       :: message

    associate (u1 => inputs); end associate

    call this % require_owned(variations)

    if (size(variations) /= 1) then
       write(message,'(a,i0)') 'stencil: a stencil''s max_degree is 1, so exactly one variation &
            &is required; size(variations) = ', size(variations)
       error stop trim(message)
    end if
    if (.not. variations(1) % argument_is(this % argument(1))) then
       error stop 'stencil: variations(1) does not vary the stencil''s one argument'
    end if

    call variations(1) % direction(v)
    allocate(y(this % pattern % num_vertices()))
    y = 0.0_dp
    call this % accumulate_edges(v, y)

    image = typed_field_domain(input_graph % vertex_set(), input_graph % num_vertices())
    out   = image % real_field(this % name(), y)

    call emit(out, output)

  end subroutine stencil_partial_action

  !===================================================================!
  ! Returns the transpose: the same pattern read in the reverse
  ! direction, so the weight that multiplied the tail's value into the
  ! head now multiplies the head's into the tail. No edge is rebuilt and
  ! no weight is moved, and the transpose of the transpose is this
  ! stencil exactly. The constants are removed, because the affine part
  ! of a map has no transpose.
  !
  !      A        edge e: j --w(e)--> i
  !      A^T      edge e: i --w(e)--> j        the same e, the same w(e)
  !===================================================================!

  type(stencil) function stencil_transpose(this) result(transposed)

    class(stencil), intent(in) :: this

    real(dp), allocatable :: zeros(:)

    transposed % pattern   = this % pattern % transpose()
    transposed % weights   = this % weights

    allocate(zeros(this % pattern % num_vertices()))
    zeros = 0.0_dp
    transposed % constants = stored_field('stencil constants', &
         & transposed % pattern % vertex_set(), transposed % pattern % num_vertices())
    call transposed % constants % set_real_vector(zeros)

    ! The transpose is an operation of one argument as the original is;
    ! attached as a matrix-vector product, it is called with that
    ! argument
    call transposed % declare_arguments(1, [contract(FIELD_REAL, 1)], &
         & label='transpose of ' // this % name(), max_degree=1)

  end function stencil_transpose

  !===================================================================!
  ! Takes the transpose in place: the pattern's orientation reversed at
  ! constant cost, the constants removed, no weight and no edge copied.
  ! The result equals the owning transpose of the former value.
  !===================================================================!

  subroutine stencil_reverse(this)

    class(stencil), intent(inout) :: this

    real(dp), allocatable :: zeros(:)

    call this % pattern % reverse()

    allocate(zeros(this % pattern % num_vertices()))
    zeros = 0.0_dp
    this % constants = stored_field('stencil constants', &
         & this % pattern % vertex_set(), this % pattern % num_vertices())
    call this % constants % set_real_vector(zeros)

    call this % declare_arguments(1, [contract(FIELD_REAL, 1)], &
         & label='transpose of ' // this % name(), max_degree=1)

  end subroutine stencil_reverse

  !===================================================================!
  ! Combines duplicate (row, column) entries of a weighted triple list:
  ! a matrix has one entry per pair, so equal pairs sum. Two stable
  ! groupings (by column, then by row) place equal pairs adjacent; one
  ! pass merges them. Used wherever triples are produced with repeats,
  ! a sparse product's emitted terms, a Galerkin coarsening's
  ! aggregated edges, before they become a stencil.
  !
  !      given      (2,1,a)   (1,2,b)   (2,1,c)
  !      grouped    (1,2,b)   (2,1,a)   (2,1,c)      by row, then column
  !      merged     (1,2,b)   (2,1,a+c)
  !===================================================================!

  pure subroutine combine_triples(nrows, ncols, r, c, w, rows, cols, weights)

    integer              , intent(in)  :: nrows, ncols
    integer              , intent(in)  :: r(:), c(:)
    real(dp)             , intent(in)  :: w(:)
    integer , allocatable, intent(out) :: rows(:)
    integer , allocatable, intent(out) :: cols(:)
    real(dp), allocatable, intent(out) :: weights(:)

    integer, allocatable :: identity(:), ptr(:), by_c(:), by_rc(:)
    integer              :: j, n, m

    n = size(r)

    allocate(identity(n))
    identity = [(j, j = 1, n)]
    call group_by_key(ncols, c, identity, ptr, by_c)

    block
      integer, allocatable :: rkey(:), order(:)
      allocate(rkey(n))
      do j = 1, n
         rkey(j) = r(by_c(j))
      end do
      call group_by_key(nrows, rkey, identity, ptr, order)
      allocate(by_rc(n))
      do j = 1, n
         by_rc(j) = by_c(order(j))
      end do
    end block

    allocate(rows(n), cols(n), weights(n))
    m = 0
    do j = 1, n
       if (m > 0) then
          if (rows(m) == r(by_rc(j)) .and. cols(m) == c(by_rc(j))) then
             weights(m) = weights(m) + w(by_rc(j))
             cycle
          end if
       end if
       m = m + 1
       rows(m)    = r(by_rc(j))
       cols(m)    = c(by_rc(j))
       weights(m) = w(by_rc(j))
    end do

    rows    = rows(1:m)
    cols    = cols(1:m)
    weights = weights(1:m)

  end subroutine combine_triples

  !===================================================================!
  ! Appends one triple, the capacity, sixteen at first, doubling when
  ! it is exhausted
  !===================================================================!

  pure subroutine assign(this, row, column, weight)

    class(triple_list), intent(inout) :: this
    integer           , intent(in)    :: row, column
    real(dp)          , intent(in)    :: weight

    integer , allocatable :: wider(:)
    real(dp), allocatable :: heavier(:)
    integer               :: capacity

    if (.not. allocated(this % rows)) then
       allocate(this % rows(16), this % columns(16), this % weights(16))
       this % filled = 0
    end if

    if (this % filled == size(this % rows)) then
       capacity = 2 * size(this % rows)
       allocate(wider(capacity))
       wider(1:this % filled) = this % rows
       call move_alloc(wider, this % rows)
       allocate(wider(capacity))
       wider(1:this % filled) = this % columns
       call move_alloc(wider, this % columns)
       allocate(heavier(capacity))
       heavier(1:this % filled) = this % weights
       call move_alloc(heavier, this % weights)
    end if

    this % filled = this % filled + 1
    this % rows(this % filled)    = row
    this % columns(this % filled) = column
    this % weights(this % filled) = weight

  end subroutine assign

  !===================================================================!
  ! Returns the triples placed so far, exactly, in the order placed
  !===================================================================!

  pure subroutine entries(this, rows, columns, weights)

    class(triple_list)   , intent(in)  :: this
    integer , allocatable, intent(out) :: rows(:), columns(:)
    real(dp), allocatable, intent(out) :: weights(:)

    if (allocated(this % rows)) then
       rows    = this % rows(1:this % filled)
       columns = this % columns(1:this % filled)
       weights = this % weights(1:this % filled)
    else
       allocate(rows(0), columns(0), weights(0))
    end if

  end subroutine entries

  !===================================================================!
  ! Returns the cell rows of face rows, D F and D k: each face entry and
  ! constant moved to every incidence of its face, by its role over the
  ! cell's measure, one unless given. An interior face enters its two
  ! cells once each, with opposite signs, and a headless face its one
  ! cell once. The entries follow the face rows, the tail's row first;
  ! equal (row, column) entries are not combined.
  !
  !      face row e:   w(e, c) u_c + k_e          t ----e---> h
  !      row t:      + (w(e, c) u_c + k_e) / m_t
  !      row h:      - (w(e, c) u_c + k_e) / m_h
  !===================================================================!

  subroutine incidence_rows(g, face_rows, face_columns, face_weights, rows, columns, weights, &
       & constants, face_constants, measures)

    class(directed_graph), intent(in)           :: g
    integer              , intent(in)           :: face_rows(:), face_columns(:)
    real(dp)             , intent(in)           :: face_weights(:)
    integer , allocatable, intent(out)          :: rows(:), columns(:)
    real(dp), allocatable, intent(out)          :: weights(:), constants(:)
    real(dp)             , intent(in), optional :: face_constants(:), measures(:)

    type(many_to_one)     :: edge_of, vertex_of, by_column, by_row
    type(many_to_many)    :: paths
    real(dp), allocatable :: m(:), role(:)
    integer , allocatable :: cells(:), faces(:), face_entries(:), incidences(:)

    ! The incidence, its roles, and the measure of each cell
    edge_of   = g % incidence(SIDE_EDGE)
    vertex_of = g % incidence(SIDE_VERTEX)
    role      = real(g % incidence_roles(), dp)
    cells     = vertex_of % pair_targets()
    faces     = edge_of % pair_targets()
    m = spread(1.0_dp, 1, g % num_vertices())
    if (present(measures)) m = measures

    ! Each face entry on every incidence of its face, the tail's first:
    ! the paths from the entries through their faces to the cells
    call compose(many_to_one(of=face_rows, from=size(face_rows), to=g % num_edges()), &
         & many_to_many(of=reshape([faces, cells], [2, size(cells)], order=[2, 1]), from=g % num_edges(), &
         & to=g % num_vertices()), paths, face_entries, incidences)
    rows    = cells(incidences)
    columns = face_columns(face_entries)
    weights = role(incidences) * face_weights(face_entries) / m(rows)

    ! Each face constant by the incidence step, D k
    constants = spread(0.0_dp, 1, g % num_vertices())
    if (present(face_constants)) then
       by_column = many_to_one(of=faces, from=size(faces), to=g % num_edges())
       by_row    = many_to_one(of=cells, from=size(cells), to=g % num_vertices())
       call by_row % product(along=by_column, weights=role / m(cells), x=face_constants, into=constants)
    end if

  end subroutine incidence_rows

end module operation_stencil
