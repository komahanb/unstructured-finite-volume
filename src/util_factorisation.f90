!=====================================================================!
! Module that states a factorisation retained: P A = L U with partial
! pivoting, formed once from a square matrix and applied to every
! right side passed to it, against A or against its transpose.
!
!      P A  =  L U        | 1          |   | u  u  u  u |
!                         | l  1       |   |    u  u  u |
!                         | l  l  1    |   |       u  u |
!                         | l  l  l  1 |   |          u |
!
!      stored in place, one array: the l below the diagonal, the u on
!      and above it, the unit diagonal of L implied
!
! The purpose of retaining it is the operation count. A tangent solve,
! an adjoint solve and every order of an expansion read the same
! matrix frozen at the same state, so one factorisation serves them
! all and each costs a substitution. Formed again per solve, each would
! cost the factorisation again. Each factorisation is recorded by its
! caller, so the count is measured rather than modelled.
!
! Solving against the transpose uses the same factors. P A = L U gives
! A^T P^T = U^T L^T, so A^T x = b is U^T y = b, then L^T z = y, then
! x = P^T z, which is the row exchanges of the factorisation applied
! in the reverse of the order they were made.
!
! A pivot at or below the threshold given leaves the factorisation
! singular: no further elimination is done, and a substitution against
! it stops the program. Whether a singular pivot is an error or an
! expected result is the caller's decision, read from singular().
!
! Equilibrated. The matrix factorised is D_r A D_c, its rows and then
! its columns scaled to a largest entry of one, and a substitution
! scales its right side and its solution by them:
!
!      x  =  D_c (D_r A D_c)^-1 D_r b
!      x  =  D_r (D_c A^T D_r)^-1 D_c b       against the transpose
!
! A system of rows of different units, positions, rotations and
! reactions, is solved to the digits its scaled matrix allows.
!
! Block triangular. The matrix is permuted, rows and columns alike, to
! the block lower triangular form its zero pattern allows, and only
! its diagonal blocks are factorised:
!
!      | A_11             |     x_1 = A_11^-1  b_1
!      | A_21 A_22        |     x_2 = A_22^-1 (b_2 - A_21 x_1)
!      | A_31 A_32 A_33   |     x_3 = A_33^-1 (b_3 - A_31 x_1 - A_32 x_2)
!
! The blocks are the strongly connected components of the graph of the
! pattern, an edge from i to j where a_ij is not zero, found by
! Tarjan's algorithm. It emits a component after every component it
! reads, which is the order of a forward substitution:
! x_b = A_bb^-1 (b_b - sum over c before b of A_bc x_c). Against the
! transpose the blocks are solved in reverse. The matrix is nonsingular
! exactly where every diagonal block is. The step of a family of s
! stages is such a matrix, each stage reading the stages before it:
! its factorisation costs s blocks of one stage, about s^2 times less
! than the whole. A row is the law of the unknown of the same index, so
! the permutation is the same on both sides.
!
! From its entries. The block triangular factorisation of a matrix
! stated by its nonzero entries forms the diagonal blocks alone, and
! stores the entries below them by rows: no array of the order of the
! matrix squared is formed, and a substitution reads the entries below
! the blocks once each. Its scaling, its blocks and their factors are
! those of the matrix the entries state.
!
! Automatic Schur form. Recursive incidence separators give independent
! interiors and a shared interface. Complete pivoting on equilibrated
! local blocks delays weak equations and unknowns to that interface.
! Their coefficients are retained, and the interface is D - C A^-1 B.
! Stored local factors, W = A^-1 B and C serve both solve directions.
! The symbolic plan is reused while the complete stated pattern is
! unchanged, including entries whose current value is zero. A failed
! interface factorisation retries the original entries through the
! existing block-triangular solver before reporting singularity.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module util_factorisation

  use util_precision         , only : dp
  use relation_correspondence, only : correspondence, many_to_one, many_to_many, distinct

  implicit none

  private

  public :: dense_factorisation
  ! The strongly connected components of a graph in compressed rows,
  ! which the levels of a sweep (operation_traversal) also read

  !-------------------------------------------------------------------!
  ! Type that models the factorisation retained. One of four forms
  ! is stored:
  !
  !      dense             lu, pivot_rows
  !      block triangular  permutation, block_first, diagonal(:), and
  !                        lu the permuted matrix
  !      from its entries  permutation, block_first, diagonal(:), and
  !                        the entries below the blocks by rows
  !
  ! row_scale and column_scale are stored when equilibrated.
  !-------------------------------------------------------------------!

  type :: dense_factorisation

     real(dp), allocatable, private :: lu(:,:)
     real(dp), allocatable, private :: row_scale(:), column_scale(:)
     integer , allocatable, private :: pivot_rows(:)
     integer              , private :: n = 0
     logical              , private :: is_singular = .false.

     ! Block triangular: the unknowns in the order of the blocks, the
     ! first of each block in that order, the permuted matrix, and the
     ! factorisation of each diagonal block
     integer                  , allocatable, private :: permutation(:), block_first(:)
     type(dense_factorisation), allocatable, private :: diagonal(:)

     ! From its entries: the entries below the diagonal blocks, pairs
     ! from their columns to their rows of the permuted matrix, ordered
     ! by row, and their values; upper, its converse, along which the
     ! transpose is swept
     type(many_to_many)                , private :: lower
     class(correspondence), allocatable, private :: upper
     real(dp)             , allocatable, private :: lower_value(:)

     ! Schur form: rows and columns may differ after delayed pivots.
     ! diagonal contains the interiors, then the interface factor.
     ! right = A_EE^-1 A_EK and left = A_KE, for both solve directions.
     integer, allocatable, private :: schur_rows(:), schur_columns(:), schur_first(:)
     real(dp), allocatable, private :: schur_right(:,:), schur_left(:,:)
     ! Symbolic ordering survives numerical refactorisation. Its key is
     ! the complete stated pattern, including coefficients now zero.
     integer, allocatable, private :: pattern_rows(:), pattern_columns(:), interior_order(:), interior_first(:)
     integer, private :: pattern_order = 0

   contains

     ! The factorisation
     procedure :: factorise
     procedure :: factorise_entries

     ! The substitutions against it
     procedure :: substitute
     procedure :: substituted

     ! What it is
     procedure :: order
     procedure :: singular
     procedure :: schur_sizes
     procedure, private :: factorise_separated
     procedure, private :: clear_schur

  end type dense_factorisation

contains

  !===================================================================!
  ! Factorises a square matrix, L U in place in a copy. A matrix that
  ! is not square stops the program. A pivot at or below the threshold
  ! leaves the factorisation singular rather than dividing by it; given
  ! the scale of each column, at or below the threshold times its
  ! column's scale, which equilibrated is one.
  !===================================================================!

  recursive subroutine factorise(this, a, threshold, scales, equilibrated, block_triangular, &
       & partial_rank, row_order, column_order)

    class(dense_factorisation), intent(inout)        :: this
    real(dp)                  , intent(in)           :: a(:,:)
    real(dp)                  , intent(in)           :: threshold
    real(dp)                  , intent(in), optional :: scales(:)
    logical                   , intent(in), optional :: equilibrated, block_triangular
    ! With partial_rank, use complete pivoting and return the safe
    ! leading factor. Unselected equations/unknowns are delayed, never
    ! dropped. The orders identify its rows/columns in the input matrix.
    integer, intent(out), optional :: partial_rank
    integer, allocatable, intent(out), optional :: row_order(:), column_order(:)

    real(dp), allocatable :: row(:)
    real(dp)              :: factor
    integer               :: n, k, p, j, b, q, pair(2), saved_index
    character(len=150)    :: message

    n = size(a, 1)
    if (size(a, 2) /= n) then
       write(message,'(a,i0,a,i0)') 'util_factorisation: factorise requires a square matrix; &
            &size(a,1) = ', n, ', size(a,2) = ', size(a, 2)
       error stop trim(message)
    end if

    call this % clear_schur()
    this % n           = n
    this % lu          = a
    if (present(partial_rank)) then
       if (.not. present(row_order) .or. .not. present(column_order)) &
            & error stop 'util_factorisation: partial factors require row and column orders'
       partial_rank = n
       row_order = [(k, k=1,n)]; column_order = row_order
    end if
    this % is_singular = .false.
    if (allocated(this % row_scale)) deallocate(this % row_scale, this % column_scale)
    if (present(equilibrated)) then
       if (equilibrated) then
          ! The rows' largest entries and their scaling, by sweeps of
          ! the columns, the array's memory order
          allocate(this % row_scale(n), source=0.0_dp)
          do k = 1, n
             this % row_scale = max(this % row_scale, abs(a(:, k)))
          end do
          this % row_scale = 1.0_dp / max(tiny(1.0_dp), this % row_scale)
          do k = 1, n
             this % lu(:, k) = this % lu(:, k) * this % row_scale
          end do
          this % column_scale = [(1.0_dp / max(tiny(1.0_dp), maxval(abs(this % lu(:, k)))), k = 1, n)]
          do k = 1, n
             this % lu(:, k) = this % lu(:, k) * this % column_scale(k)
          end do
       end if
    end if
    if (allocated(this % permutation)) deallocate(this % permutation, this % block_first, this % diagonal)
    if (allocated(this % lower_value)) deallocate(this % lower_value)
    if (present(block_triangular)) then
       if (block_triangular) then
          call strong_components(this % lu, this % permutation, this % block_first)
          this % lu = this % lu(this % permutation, this % permutation)
          allocate(this % diagonal(size(this % block_first) - 1))
          do b = 1, size(this % diagonal)
             associate (first => this % block_first(b), last => this % block_first(b + 1) - 1)
               if (allocated(this % row_scale) .or. .not. present(scales)) then
                  call this % diagonal(b) % factorise(this % lu(first:last, first:last), threshold)
               else
                  call this % diagonal(b) % factorise(this % lu(first:last, first:last), threshold, &
                       & scales(this % permutation(first:last)))
               end if
               if (this % diagonal(b) % is_singular) then
                  this % is_singular = .true.
                  return
               end if
             end associate
          end do
          return
       end if
    end if
    if (allocated(this % pivot_rows)) deallocate(this % pivot_rows)
    allocate(this % pivot_rows(n), source=0)
    allocate(row(n))

    ! Right-looking elimination, column by column: the multipliers of
    ! column k are formed at once, and each later column is updated as
    ! a whole, so every inner sweep runs down a column, which is the
    ! array's memory order.
    !
    !      column k      k+1 .. n
    !         u_kk   |   u_kj  ...        row k, after the exchange
    !         l_ik   |   a_ij - l_ik u_kj  every later column, at once
    do k = 1, n

       if (present(partial_rank)) then
          pair = maxloc(abs(this % lu(k:n, k:n))) + k - 1
          p = pair(1); q = pair(2)
          if (abs(this % lu(p,q)) <= threshold) then
             partial_rank = k - 1
             exit
          end if
          row = this % lu(:, k); this % lu(:, k) = this % lu(:, q); this % lu(:, q) = row
          saved_index = column_order(k); column_order(k) = column_order(q); column_order(q) = saved_index
          saved_index = row_order(k); row_order(k) = row_order(p); row_order(p) = saved_index
       else
          p = k - 1 + maxloc(abs(this % lu(k:n, k)), dim=1)
       end if
       this % pivot_rows(k) = p

       if (p /= k) then
          row             = this % lu(k, :)
          this % lu(k, :) = this % lu(p, :)
          this % lu(p, :) = row
       end if

       if (allocated(this % row_scale)) then
          if (abs(this % lu(k, k)) <= threshold) then
             this % is_singular = .true.
             return
          end if
       else if (present(scales)) then
          if (abs(this % lu(k, k)) <= threshold * scales(k)) then
             this % is_singular = .true.
             return
          end if
       else if (abs(this % lu(k, k)) <= threshold) then
          this % is_singular = .true.
          return
       end if

       this % lu(k+1:n, k) = this % lu(k+1:n, k) / this % lu(k, k)
       do j = k + 1, n
          factor = this % lu(k, j)
          if (factor == 0.0_dp) cycle
          this % lu(k+1:n, j) = this % lu(k+1:n, j) - factor * this % lu(k+1:n, k)
       end do

    end do

    if (present(partial_rank)) then
       n = partial_rank
       this % lu = this % lu(1:n,1:n)
       this % pivot_rows = [(k,k=1,n)]
       if (allocated(this % row_scale)) then
          this % row_scale = this % row_scale(row_order(1:n))
          this % column_scale = this % column_scale(column_order(1:n))
       end if
       this % n = n
    end if
  end subroutine factorise

  !===================================================================!
  ! Factorises a matrix of order n stated by its entries, block
  ! triangular: weights(e) at row rows(e) and column columns(e), the
  ! weights of an entry stated more than once summed in the order
  ! given. Its scaling, its blocks and the factors of each are those of
  ! factorise on the matrix the entries state, with block_triangular
  ! and, without equilibrated, the largest entry of each column the
  ! scale of its pivots. An entry outside 1..n stops the program.
  !
  !      the entries by rows, compressed
  !
  !      start(i) .. start(i + 1) - 1     the entries of row i
  !      column(e), value(e)              their columns, ascending, and
  !                                       values, duplicates summed and
  !                                       zeros dropped
  !===================================================================!

  recursive subroutine factorise_entries(this, n, rows, columns, weights, threshold, equilibrated, &
       & nested_dissection, block_triangular)

    class(dense_factorisation), intent(inout) :: this
    integer                   , intent(in)    :: n, rows(:), columns(:)
    real(dp)                  , intent(in)    :: weights(:), threshold
    logical                   , intent(in)    :: equilibrated
    logical                   , intent(in), optional :: nested_dissection, block_triangular

    type(many_to_one)     :: by_column, by_row, onto
    type(many_to_many)    :: unique, pattern
    integer , allocatable :: start(:), column(:), row(:), position(:), sorted(:)
    integer , allocatable :: lower_row(:), lower_column(:), inner_row(:), inner_column(:)
    real(dp), allocatable :: inner_value(:)
    real(dp), allocatable :: value(:), scales(:), block(:,:), lower_value(:)
    logical , allocatable :: nonzero(:)
    logical :: separated, triangular
    integer               :: e, i, j, k, b, m, filled, ni

    separated = .false.
    if (present(nested_dissection)) separated = nested_dissection
    triangular = .false.
    if (present(block_triangular)) triangular = block_triangular
    if (size(rows) /= size(columns) .or. size(rows) /= size(weights)) &
         & error stop 'util_factorisation: entry arrays must have equal extents'
    if (any(rows < 1) .or. any(rows > n) .or. any(columns < 1) .or. any(columns > n)) then
       error stop 'util_factorisation: an entry of the matrix lies outside its order'
    end if
    call this % clear_schur()
    this % n           = n
    this % is_singular = .false.
    if (allocated(this % lu)) deallocate(this % lu)
    if (allocated(this % pivot_rows)) deallocate(this % pivot_rows)
    if (allocated(this % row_scale)) deallocate(this % row_scale, this % column_scale)
    if (allocated(this % permutation)) deallocate(this % permutation, this % block_first, this % diagonal)
    if (allocated(this % lower_value)) deallocate(this % lower_value)

    ! The entries by rows, then by columns within a row: ordered by
    ! column, stably, their distinct pairs are ordered by row and first
    ! appearance; an entry stated more than once summed from zero in the
    ! order given, an assembly onto its distinct pair, and an entry of
    ! zero dropped
    by_column = many_to_one(of=columns, from=size(columns), to=n)
    sorted    = by_column % source_at([(e, e = 1, size(columns))])
    call distinct(many_to_many(of=reshape([columns(sorted), rows(sorted)], [2, size(sorted)], order=[2, 1]), &
         & from=n, to=n), unique, onto)
    value  = onto % sum(weights(sorted))
    nonzero = value /= 0.0_dp
    if (separated) nonzero = .true.
    column = pack(unique % pair_sources(), nonzero)
    value  = pack(value, nonzero)
    filled = size(value)
    by_row = many_to_one(of=pack(unique % pair_targets(), nonzero), from=filled, to=n)
    start  = by_row % preimage_first([(i, i = 1, n + 1)])

    ! The rows and then the columns scaled to a largest entry of one; or
    ! the largest entry of each column, the scale of its pivots
    if (equilibrated) then
       allocate(this % row_scale(n), this % column_scale(n), source=0.0_dp)
       do i = 1, n
          do e = start(i), start(i + 1) - 1
             this % row_scale(i) = max(this % row_scale(i), abs(value(e)))
          end do
       end do
       this % row_scale = 1.0_dp / max(tiny(1.0_dp), this % row_scale)
       do i = 1, n
          value(start(i):start(i + 1) - 1) = value(start(i):start(i + 1) - 1) * this % row_scale(i)
       end do
       do e = 1, filled
          this % column_scale(column(e)) = max(this % column_scale(column(e)), abs(value(e)))
       end do
       this % column_scale = 1.0_dp / max(tiny(1.0_dp), this % column_scale)
       do e = 1, filled
          value(e) = value(e) * this % column_scale(column(e))
       end do
    else
       allocate(scales(n), source=0.0_dp)
       do e = 1, filled
          scales(column(e)) = max(scales(column(e)), abs(value(e)))
       end do
    end if

    ! The blocks: the components of the pattern, a pair from column j to
    ! row i where the scaled entry is not zero and i /= j
    row     = [((i, e = start(i), start(i + 1) - 1), i = 1, n)]
    if (separated .and. .not. triangular) then
       call this % factorise_separated(n, row, column, value, threshold)
       return
    end if
    nonzero = column(1:filled) /= row .and. value(1:filled) /= 0.0_dp
    if (separated) nonzero = column(1:filled) /= row
    pattern = many_to_many(of=reshape([pack(column(1:filled), nonzero), pack(row, nonzero)], [2, count(nonzero)], &
         &                            order=[2, 1]), from=n, to=n)
    call pattern % strong_components(this % permutation, this % block_first)
    allocate(position(n))
    position(this % permutation) = [(i, i = 1, n)]

    ! Each diagonal block formed and factorised; the entries below it
    ! stored by its rows
    allocate(lower_row(filled), lower_column(filled), lower_value(filled))
    allocate(this % diagonal(size(this % block_first) - 1))
    k = 0
    do b = 1, size(this % diagonal)
       associate (first => this % block_first(b), last => this % block_first(b + 1) - 1)
         m = last - first + 1
         if (separated) then
            allocate(inner_row(filled), inner_column(filled), inner_value(filled))
            ni = 0
         else
            allocate(block(m, m), source=0.0_dp)
         end if
         do i = first, last
            do e = start(this % permutation(i)), start(this % permutation(i) + 1) - 1
               ! A scaled entry of zero is no edge, and may lie above the
               ! blocks
               if (value(e) == 0.0_dp .and. .not. separated) cycle
               j = position(column(e))
               if (j >= first) then
                  if (separated) then
                     ni = ni + 1
                     inner_row(ni) = i - first + 1; inner_column(ni) = j - first + 1; inner_value(ni) = value(e)
                  else
                     block(i - first + 1, j - first + 1) = value(e)
                  end if
               else
                  k = k + 1
                  lower_row(k)    = i
                  lower_column(k) = j
                  lower_value(k)  = value(e)
               end if
            end do
         end do
         if (separated) then
            call this % diagonal(b) % factorise_entries(m, inner_row(1:ni), inner_column(1:ni), inner_value(1:ni), &
                 & threshold, .false., nested_dissection=.true.)
            deallocate(inner_row, inner_column, inner_value)
         else if (equilibrated) then
            call this % diagonal(b) % factorise(block, threshold)
         else
            call this % diagonal(b) % factorise(block, threshold, scales(this % permutation(first:last)))
         end if
         if (allocated(block)) deallocate(block)
         if (this % diagonal(b) % is_singular) then
            this % is_singular = .true.
            return
         end if
       end associate
    end do
    this % lower       = many_to_many(of=reshape([lower_column(1:k), lower_row(1:k)], [2, k], order=[2, 1]), from=n, to=n)
    this % lower_value = lower_value(1:k)
    if (allocated(this % upper)) deallocate(this % upper)
    allocate(this % upper, source=this % lower % converse())

  end subroutine factorise_entries

  subroutine clear_schur(this)
    class(dense_factorisation), intent(inout) :: this
    if (allocated(this % schur_rows)) then
       deallocate(this % schur_rows, this % schur_columns, this % schur_first, &
            & this % schur_right, this % schur_left)
       if (allocated(this % diagonal)) deallocate(this % diagonal)
    end if
  end subroutine clear_schur

  ! Sizes of the last Schur interiors, then its shared interface.
  ! Empty for an ordinary or block-triangular factorisation.
  pure function schur_sizes(this) result(sizes)
    class(dense_factorisation), intent(in) :: this
    integer, allocatable :: sizes(:)
    sizes = [integer ::]
    if (allocated(this % schur_first)) sizes = this % schur_first(2:) - &
         & this % schur_first(:size(this % schur_first)-1)
  end function schur_sizes

  ! An arrow factorisation, discovered from incidence alone. Separator
  ! ordering is symbolic; complete pivoting delays unsafe equations and
  ! unknowns to the interface. All original entries and induced fill
  ! remain in D - C A^-1 B. No inverse is formed. Each local factor and
  ! the interface reuse factorise/substituted, including the transpose.
  subroutine factorise_separated(this, n, rows, columns, values, threshold)
    class(dense_factorisation), intent(inout) :: this
    integer, intent(in) :: n, rows(:), columns(:)
    real(dp), intent(in) :: values(:), threshold
    integer, parameter :: maximum = 192
    type(many_to_many) :: pattern
    real(dp), allocatable :: block(:,:), complement(:,:), solved(:), previous_rows(:), previous_columns(:)
    integer, allocatable :: ids(:), position(:), rorder(:), corder(:), rpos(:), cpos(:)
    integer :: nb, b, m, rank, used, delayed, k, i, j, e, nr, nc, first, last
    logical :: same

    same = .false.
    if (allocated(this % pattern_rows)) then
       if (this % pattern_order == n .and. size(this % pattern_rows) == size(rows)) &
            & same = all(this % pattern_rows == rows) .and. all(this % pattern_columns == columns)
    end if
    if (.not. same) then
       pattern = many_to_many(of=reshape([columns, rows], [2,size(rows)], order=[2,1]), from=n, to=n)
       call pattern % separator_order(maximum, this % interior_order, this % interior_first)
       this % pattern_rows = rows; this % pattern_columns = columns; this % pattern_order = n
    end if
    nb = size(this % interior_first) - 2
    allocate(this % diagonal(nb + 1), this % schur_rows(n), this % schur_columns(n), this % schur_first(nb+2))
    allocate(position(n), rpos(n), cpos(n))
    used = 0; delayed = n
    do b = 1, nb
       ids = this % interior_order(this % interior_first(b):this % interior_first(b+1)-1)
       m = size(ids); position = 0; position(ids) = [(i,i=1,m)]
       allocate(block(m,m), source=0.0_dp)
       do e = 1, size(values)
          i = position(rows(e)); j = position(columns(e))
          if (i > 0 .and. j > 0) block(i,j) = values(e)
       end do
       if (m <= maximum) then
          ! A weak local pivot is postponed, not declared globally
          ! singular. A final interface pivot uses the caller's tolerance.
          call this % diagonal(b) % factorise(block, max(threshold,sqrt(epsilon(1.0_dp))), &
               & equilibrated=.true., partial_rank=rank, row_order=rorder, column_order=corder)
       else
          ! No useful separator: ordinary LU, without a
          ! complete-pivot search over a dense irreducible leaf.
          call this % diagonal(b) % factorise(block, threshold, equilibrated=.true.)
          rank = m
          if (this % diagonal(b) % singular()) rank = 0
          rorder = [(i,i=1,m)]; corder = rorder
       end if
       deallocate(block)
       this % schur_first(b) = used + 1
       this % schur_rows(used+1:used+rank) = ids(rorder(1:rank))
       this % schur_columns(used+1:used+rank) = ids(corder(1:rank))
       this % schur_rows(delayed-m+rank+1:delayed) = ids(rorder(rank+1:m))
       this % schur_columns(delayed-m+rank+1:delayed) = ids(corder(rank+1:m))
       used = used + rank; delayed = delayed - m + rank
    end do
    ids = this % interior_order(this % interior_first(nb+1):n)
    this % schur_rows(used+1:delayed) = ids
    this % schur_columns(used+1:delayed) = ids
    this % schur_first(nb+1) = used + 1; this % schur_first(nb+2) = n + 1
    k = n - used
    rpos(this % schur_rows) = [(i,i=1,n)]; cpos(this % schur_columns) = [(i,i=1,n)]
    allocate(this % schur_right(used,k), this % schur_left(k,used), complement(k,k), source=0.0_dp)
    do e = 1, size(values)
       nr = rpos(rows(e)); nc = cpos(columns(e))
       if (nr <= used .and. nc > used) this % schur_right(nr,nc-used) = values(e)
       if (nr > used .and. nc <= used) this % schur_left(nr-used,nc) = values(e)
       if (nr > used .and. nc > used) complement(nr-used,nc-used) = values(e)
    end do
    do b = 1, nb
       first = this % schur_first(b); last = this % schur_first(b+1)-1
       if (last < first) cycle
       allocate(solved(last-first+1))
       do j = 1, k
          if (.not. any(this % schur_right(first:last,j) /= 0.0_dp)) cycle
          call this % diagonal(b) % substituted(this % schur_right(first:last,j), solved, .false.)
          this % schur_right(first:last,j) = solved
       end do
       deallocate(solved)
       complement = complement - matmul(this % schur_left(:,first:last), this % schur_right(first:last,:))
    end do
    if (k > 0) then
       call this % diagonal(nb+1) % factorise(complement, threshold, equilibrated=.true.)
       this % is_singular = this % diagonal(nb+1) % singular()
       if (this % is_singular) then
          ! A numerically poor separator is not proof that the whole
          ! system is singular. Retry its original entries with the
          ! existing pivoted block-triangular factorisation. Compose
          ! its scaling with any scaling already applied by this parent.
          if (allocated(this % row_scale)) then
             previous_rows = this % row_scale; previous_columns = this % column_scale
          end if
          deallocate(complement)
          call this % factorise_entries(n, rows, columns, values, threshold, .true.)
          if (allocated(previous_rows)) then
             this % row_scale = this % row_scale * previous_rows
             this % column_scale = this % column_scale * previous_columns
          end if
       end if
    end if
  end subroutine factorise_separated

  !===================================================================!
  ! Returns x with A x = b, or with A^T x = b where transposed. A right
  ! side of the wrong extent, or a factorisation left singular or never
  ! formed, stops the program.
  !===================================================================!

  subroutine substitute(this, b, x, transposed)

    class(dense_factorisation), intent(in)  :: this
    real(dp)                  , intent(in)  :: b(:)
    real(dp), allocatable     , intent(out) :: x(:)
    logical                   , intent(in)  :: transposed

    allocate(x(size(b)))
    call this % substituted(b, x, transposed)

  end subroutine substitute

  !===================================================================!
  ! Returns the same substitution into a vector already of the order
  ! of the matrix: a relaxation that solves one block per unknown block
  ! many times allocates nothing per solve.
  !
  ! In block triangular form the blocks are solved in order, or in
  ! reverse against the transpose, each right side less the blocks
  ! already solved:
  !
  !      forward      b = 1 .. nb     y_b = A_bb^-1 (y_b - sum over c < b of A_bc y_c)
  !      transpose    b = nb .. 1     y_b = A_bb^-T (y_b - sum over c > b of A_cb^T y_c)
  !
  ! From its entries, the sum against the transpose is scattered from
  ! each block as it is solved, into the right sides of the blocks
  ! before it.
  !===================================================================!

  recursive subroutine substituted(this, b, x, transposed)

    class(dense_factorisation), intent(in)  :: this
    real(dp)                  , intent(in)  :: b(:)
    real(dp)                  , intent(out) :: x(:)
    logical                   , intent(in)  :: transposed

    real(dp), allocatable :: y(:), part(:), less(:)
    real(dp)              :: stored
    integer               :: n, i, j, k, nb
    character(len=150)    :: message

    n = this % n

    if (n == 0) then
       error stop 'util_factorisation: substitute requires a prior factorise, but this % n = 0'
    end if
    if (this % is_singular) then
       error stop 'util_factorisation: substitute requires a non-singular factorisation, but &
            &this factorisation is singular'
    end if
    if (size(b) /= n .or. size(x) /= n) then
       write(message,'(a,i0,a,i0,a,i0)') 'util_factorisation: substitute requires the right side and &
            &the solution to match the matrix; size(b) = ', size(b), ', size(x) = ', size(x), ', n = ', n
       error stop trim(message)
    end if

    x = b
    if (allocated(this % row_scale)) x = b * merge(this % column_scale, this % row_scale, transposed)

    if (allocated(this % schur_rows)) then
       nb = size(this % diagonal) - 1
       k = this % schur_first(nb + 1) - 1
       allocate(part(n))
       if (transposed) then
          y = x(this % schur_columns)
          part(k+1:n) = y(k+1:n) - matmul(transpose(this % schur_right), y(1:k))
          if (k < n) call this % diagonal(nb+1) % substituted(part(k+1:n), y(k+1:n), .true.)
          part(1:k) = y(1:k) - matmul(transpose(this % schur_left), y(k+1:n))
          do j = 1, nb
             associate (first=>this % schur_first(j), last=>this % schur_first(j+1)-1)
               if (last >= first) call this % diagonal(j) % substituted(part(first:last), y(first:last), .true.)
             end associate
          end do
          x(this % schur_rows) = y
       else
          y = x(this % schur_rows)
          do j = 1, nb
             associate (first=>this % schur_first(j), last=>this % schur_first(j+1)-1)
               if (last >= first) call this % diagonal(j) % substituted(y(first:last), part(first:last), .false.)
             end associate
          end do
          part(k+1:n) = y(k+1:n) - matmul(this % schur_left, part(1:k))
          if (k < n) call this % diagonal(nb+1) % substituted(part(k+1:n), y(k+1:n), .false.)
          y(1:k) = part(1:k) - matmul(this % schur_right, y(k+1:n))
          x(this % schur_columns) = y
       end if
       if (allocated(this % row_scale)) x = x * merge(this % row_scale, this % column_scale, transposed)
       return
    end if

    if (allocated(this % permutation)) then
       ! The blocks in order, or in reverse against the transpose, each
       ! right side less the blocks already solved
       nb = size(this % diagonal)
       y  = x(this % permutation)
       allocate(part(n))
       if (allocated(this % lower_value)) less = -this % lower_value
       do k = merge(nb, 1, transposed), merge(1, nb, transposed), merge(-1, 1, transposed)
          associate (first => this % block_first(k), last => this % block_first(k + 1) - 1)
            if (allocated(this % lower_value)) then
               ! From its entries, each row of the block less the entries
               ! below the blocks times the unknowns solved before it,
               ! along the converse against the transpose
               if (transposed) then
                  call this % upper % sweep(weights=less, values=y, order=[(i, i = first, last)])
               else
                  call this % lower % sweep(weights=less, values=y, order=[(i, i = first, last)])
               end if
            else if (transposed) then
               if (last < n) y(first:last) = y(first:last) - matmul(y(last + 1:n), this % lu(last + 1:n, first:last))
            else
               if (first > 1) y(first:last) = y(first:last) - matmul(this % lu(first:last, 1:first - 1), y(1:first - 1))
            end if
            call this % diagonal(k) % substituted(y(first:last), part(first:last), transposed)
            y(first:last) = part(first:last)
          end associate
       end do
       x(this % permutation) = y
       if (allocated(this % row_scale)) x = x * merge(this % row_scale, this % column_scale, transposed)
       return
    end if

    if (.not. transposed) then

       do k = 1, n
          if (this % pivot_rows(k) /= k) then
             stored                  = x(k)
             x(k)                    = x(this % pivot_rows(k))
             x(this % pivot_rows(k)) = stored
          end if
       end do

       ! L y = b, then U x = y, each a sweep of columns: once x(j) is
       ! computed its column is subtracted from every entry below (or
       ! above)
       do j = 1, n - 1
          x(j+1:n) = x(j+1:n) - x(j) * this % lu(j+1:n, j)
       end do

       do j = n, 1, -1
          x(j) = x(j) / this % lu(j, j)
          x(1:j-1) = x(1:j-1) - x(j) * this % lu(1:j-1, j)
       end do

    else

       ! U^T y = b, then L^T z = y: the transposes run down columns as
       ! dot products, which are the same contiguous sweeps
       do i = 1, n
          x(i) = (x(i) - dot_product(this % lu(1:i-1, i), x(1:i-1))) / this % lu(i, i)
       end do

       do i = n - 1, 1, -1
          x(i) = x(i) - dot_product(this % lu(i+1:n, i), x(i+1:n))
       end do

       do k = n, 1, -1
          if (this % pivot_rows(k) /= k) then
             stored                  = x(k)
             x(k)                    = x(this % pivot_rows(k))
             x(this % pivot_rows(k)) = stored
          end if
       end do

    end if
    if (allocated(this % row_scale)) x = x * merge(this % row_scale, this % column_scale, transposed)

  end subroutine substituted

  !===================================================================!
  ! Returns the strongly connected components of the graph of the
  ! pattern of a, an edge from i to j where a_ij is not zero and
  ! i /= j, by Tarjan's algorithm: the vertices in the order the
  ! components are emitted, each component after every component it
  ! reaches, and the first of each component in that order, with n + 1
  ! after the last.
  !
  !      a pattern          its graph               the permutation
  !      | x . . |          1 <---- 2               [ 1 | 3 2 ]
  !      | x x x |                 ^ |              block_first = 1 2 4
  !      | . x x |                 | v
  !                                 3
  !===================================================================!

  subroutine strong_components(a, permutation, block_first)

    real(dp)            , intent(in)  :: a(:,:)
    integer, allocatable, intent(out) :: permutation(:), block_first(:)

    type(many_to_many)   :: couplings
    logical, allocatable :: coupled(:)
    integer              :: n, i, j

    ! The pairs from each column to each row it couples, column by column
    n = size(a, 1)
    coupled   = [((i /= j .and. a(i, j) /= 0.0_dp, i = 1, n), j = 1, n)]
    couplings = many_to_many(of=reshape([pack([((j, i = 1, n), j = 1, n)], coupled), &
         &                               pack([((i, i = 1, n), j = 1, n)], coupled)], [2, count(coupled)], order=[2, 1]), &
         &                   from=n, to=n)
    call couplings % strong_components(permutation, block_first)

  end subroutine strong_components

  !===================================================================!
  ! Returns the order of the matrix factorised; zero before a
  ! factorisation
  !===================================================================!

  pure integer function order(this) result(n)

    class(dense_factorisation), intent(in) :: this

    n = this % n

  end function order

  !===================================================================!
  ! Returns whether the factorisation was left singular
  !===================================================================!

  pure logical function singular(this) result(is_rank_deficient)

    class(dense_factorisation), intent(in) :: this

    is_rank_deficient = this % is_singular

  end function singular

end module util_factorisation
