!=====================================================================!
! Module that states the elimination of unit-diagonal rows before a
! linear solve: a minimizer like every other, stated on the whole
! system and solving its Schur complement on the unknowns it retains.
!
! The unknowns split into the retained set K and the eliminated set E,
! one flag per unknown. The rows eliminated are the tying rows of a
! derived component (a time derivative read from its family, a spatial
! derivative read from its fit), each linear with a unit diagonal once
! divided by it, reading retained unknowns and eliminated unknowns of
! rows before it: a derivative of the second degree reads the first's,
! so the eliminated block is unit triangular in some order,
!
!      [ J_KK    J_KE  ] [ x_K ]   [ b_K ]
!      [ J_EK   I + N  ] [ x_E ] = [ b_E ] ,
!
!      x_K = q            retained
!      x_E = v, a         v = D q reads q alone             J_EK
!                         a = D v reads v and q             N, J_EK
!                         ordered v, then a: N strictly lower
!
! N strictly triangular in that order. Then x_E is read by one
! substitution, x_E = (I + N)^-1 (b_E - J_EK x_K), and the retained
! unknowns solve the complement
!
!      (J_KK - J_KE M) x_K = b_K - J_KE (I + N)^-1 b_E ,   M = (I + N)^-1 J_EK ,
!
! M assembled row by row in the order, each row the row of J_EK less
! the rows it reads. The complement is a stencil from the jacobian's
! own triples and is passed to the inner minimizer, which never sees
! the eliminated rows: its vectors, its blocks and its Krylov basis are
! over K alone. The solution is the solution of the whole system, so a
! Newton iteration over it takes the same steps whether or not the
! rows are eliminated; only the linear solve changes shape.
!
! The tangent must be explicit: the complement is read from triples,
! and a matrix-free linearisation has none. An eliminated row without a
! diagonal, or whose reads of eliminated unknowns close a cycle, is not
! of the form above, and the solve stops there naming it.
!
! Every coefficient of M and of the complement is summed over its
! dependency paths before a dependant reads it or the inner minimizer
! multiplies it, so the storage counts coefficients, never paths or
! uncombined products. The entries stored are bounded by max_entries,
! the sum of five accounts declared in elimination_storage; a
! construction beyond the limit, or beyond the largest count an index
! array addresses, is refused before its allocation and reported by the
! solve result SOLVE_STORAGE_EXCEEDED.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_elimination

  use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
  use iso_fortran_env     , only : int64
  use util_precision      , only : dp
  use graph_fractal       , only : graph
  use view_directed       , only : directed_graph
  use view_directed_stored, only : stored_directed_graph
  use operation_action    , only : operation
  use operation_minimizer , only : minimizer, state, restrict, saturated_sum
  use operation_minimizer , only : solve_result, SOLVE_INNER_FAILED, SOLVE_EXHAUSTED, SOLVE_CONTINUE
  use operation_minimizer , only : SOLVE_STORAGE_EXCEEDED
  use util_tally          , only : tally
  use operation_stencil   , only : stencil
  use field_stored        , only : stored_field
  use relation_correspondence, only : many_to_one

  implicit none

  private

  public :: elimination, elimination_storage

  ! One entry: a coefficient with its column index
  integer, parameter, public :: entry_bytes = (storage_size(1.0_dp) + storage_size(1)) / 8

  !-------------------------------------------------------------------!
  ! Type that models the entries an elimination stores, by account, and
  ! the limit their sum is admitted under. Every count is a number of
  ! entries; bytes multiply by entry_bytes. The pattern of the
  ! complement stencil and the minimizer objects themselves are outside
  ! these counts.
  !
  !   account        stores                          until
  !   input          nnz(J) triples, J_KK split out  the complement
  !   substitution   J_KE, J_EK, N, diagonals, M     the last solve
  !   temporary      positions, the accumulator,     the statement
  !                  the column permutations
  !   schur          nnz(S), the complement          the inner takes it
  !   factorisation  what the inner declares for K   the inner takes it
  !-------------------------------------------------------------------!

  type :: elimination_storage

     ! nnz(J) triples read from the stencil and the retained block J_KK
     ! split out, released once the complement is formed
     integer(int64) :: input = 0_int64

     ! J_KE, J_EK, N, the diagonals and M = (I + N)^-1 J_EK, retained
     ! through the solve
     integer(int64) :: substitution = 0_int64

     ! The position of every unknown, one row accumulator over the
     ! retained columns and two permutations of the complement's entries
     ! ordering each row's columns, all released after the statement;
     ! the index permutations grouping the input triples by row are
     ! proportional to the input account and are not counted again
     integer(int64) :: temporary = 0_int64

     ! nnz(S), the combined complement the inner minimizer is stated on
     integer(int64) :: schur = 0_int64

     ! The entries the inner minimizer declares for the retained unknowns
     integer(int64) :: factorisation = 0_int64

     ! The limit on the sum, in entries
     integer(int64) :: limit = int(huge(1), int64)

   contains

     procedure :: total    => storage_total
     procedure :: bytes    => storage_bytes
     procedure :: admitted => storage_admitted

  end type elimination_storage

  !-------------------------------------------------------------------!
  ! Type that models the elimination: the flags, the inner minimizer of
  ! the complement, the storage accounts, and the partition of the
  ! stated system into its blocks
  !-------------------------------------------------------------------!

  type, extends(minimizer) :: elimination

     ! One flag per unknown of the stated system: true for a row
     ! eliminated before the inner solve
     logical, allocatable :: eliminated(:)

     class(minimizer), allocatable :: inner

     ! The limit on the entries stored, the sum of the five accounts
     integer :: max_entries = huge(1)

     ! The accounts of the last statement, or at its refusal the
     ! accounts including the increment refused
     type(elimination_storage) :: storage

     ! Whether the last statement was refused within its limit
     logical, private :: storage_exceeded = .false.

     ! The unknowns of each set, in the order the inner reads them
     integer, allocatable, private :: retained_at(:), eliminated_at(:)

     ! The coupling blocks as triples in the numbering of each set: J_KE
     ! by row in K and column in E, J_EK by row in E and column in K
     integer , allocatable, private :: ke_row(:), ke_column(:), ek_row(:), ek_column(:)
     real(dp), allocatable, private :: ke_weight(:), ek_weight(:)

     ! The same blocks as pairs onto their columns and onto their rows,
     ! along which each is applied as copy, product and sum
     type(many_to_one), private :: ke_columns, ke_rows, ek_columns, ek_rows

     ! N by row: the eliminated unknowns each eliminated row reads,
     ! first_n(e) to first_n(e + 1) - 1, and the substitution order;
     ! every eliminated row is read divided by its diagonal
     integer , allocatable, private :: first_n(:), n_column(:), order(:)
     real(dp), allocatable, private :: n_weight(:), diagonal(:)

   contains

     procedure :: name            => elimination_name
     procedure :: state           => elimination_state
     procedure :: restrict        => elimination_restrict
     procedure :: bind_account    => elimination_bind_account
     procedure :: storage_entries => elimination_storage_entries
     procedure :: solve           => elimination_solve

     procedure, private, non_overridable :: substitution_rows
     procedure, private, non_overridable :: complement_rows
     procedure, private, non_overridable :: admitted
     procedure, private, non_overridable :: refused
     procedure, private, non_overridable :: admissible
     procedure, private, non_overridable :: clear_partition
     procedure, private, non_overridable :: substituted
  end type elimination

  ! An elimination stated by the minimizer of the rows it retains
  interface elimination
     module procedure elimination_of
  end interface elimination

contains

  !===================================================================!
  ! Returns the name: the elimination, before its inner minimizer
  !===================================================================!

  pure function elimination_name(this) result(name)

    class(elimination), intent(in)  :: this
    character(len=:)  , allocatable :: name

    if (allocated(this % inner)) then
       name = 'elimination before ' // this % inner % name()
    else
       name = 'elimination'
    end if

  end function elimination_name

  !===================================================================!
  ! Returns the sum of the five accounts, saturated at the largest
  ! int64
  !===================================================================!

  pure integer(int64) function storage_total(this) result(total)

    class(elimination_storage), intent(in) :: this

    total = saturated_sum(this % input, this % substitution)
    total = saturated_sum(total, this % temporary)
    total = saturated_sum(total, this % schur)
    total = saturated_sum(total, this % factorisation)

  end function storage_total

  !===================================================================!
  ! Returns the total in bytes, saturated at the largest int64
  !===================================================================!

  pure integer(int64) function storage_bytes(this) result(bytes)

    class(elimination_storage), intent(in) :: this

    bytes = this % total()
    if (real(bytes, dp) * real(entry_bytes, dp) > real(huge(bytes), dp)) then
       bytes = huge(bytes)
    else
       bytes = bytes * int(entry_bytes, int64)
    end if

  end function storage_bytes

  !===================================================================!
  ! Returns whether the accounts are within the limit and within the
  ! largest count a default-integer index array addresses
  !===================================================================!

  pure logical function storage_admitted(this) result(admitted)

    class(elimination_storage), intent(in) :: this

    admitted = this % total() <= min(this % limit, int(huge(1), int64))

  end function storage_admitted

  !===================================================================!
  ! States the whole system: splits its triples by set, divides the
  ! eliminated rows by their diagonals, assembles the complement and
  ! states the inner minimizer on it. Every allocation proportional to
  ! a count of coefficients follows a check of the accounts against the
  ! limit; a refused statement stores no partition.
  !
  !      J (triples) --split by K, E--> J_KK, J_KE, J_EK, N, diagonals
  !                  --order E-->       the substitution order
  !                  --M row by row-->  M = (I + N)^-1 J_EK
  !                  --S row by row-->  S = J_KK - J_KE M
  !                  --inner % state--> the inner over K alone
  !===================================================================!

  subroutine elimination_state(this, action, context, unknown_domain, num_unknowns, &
       & num_components, coupling, stored_inputs)

    class(elimination)   , intent(inout)        :: this
    class(operation)     , intent(in)           :: action
    class(directed_graph), intent(in)           :: context
    type(graph)          , intent(in)           :: unknown_domain
    integer              , intent(in)           :: num_unknowns
    integer              , intent(in), optional :: num_components
    class(directed_graph), intent(in), optional :: coupling
    type(stored_field)   , intent(in), optional :: stored_inputs(:)

    integer , allocatable       :: rows(:), columns(:), position(:), kk_row(:), kk_column(:)
    integer , allocatable       :: first_ek(:), by_row(:), n_row(:), first_m(:), count_m(:), m_column(:)
    integer , allocatable       :: s_row(:), s_column(:), first_s(:), diagonal_entries(:), block(:)
    real(dp), allocatable       :: weights(:), kk_weight(:), m_weight(:), s_weight(:)
    type(stencil)               :: complement
    type(stored_directed_graph) :: retained
    type(many_to_one)           :: onto
    integer(int64)              :: stored_substitution
    integer                     :: n, nk, ne, e, i, nkk, nke, nek, nn, m, total, capacity
    logical                     :: within
    character(len=250)          :: message

    call state(this, action, context, unknown_domain, num_unknowns, &
         & num_components, coupling, stored_inputs)
    call this % clear_partition()
    this % storage_exceeded = .false.
    if (this % max_entries < 1) then
       write(message,'(a,i0)') 'elimination: the storage limit must be one entry at least; &
            &max_entries = ', this % max_entries
       error stop trim(message)
    end if
    this % storage = elimination_storage(limit = int(this % max_entries, int64))

    if (present(num_components)) then
       if (num_components > 1) then
          write(message,'(a,i0,a)') 'elimination: an eliminated system stores one value per unknown; &
               &num_components = ', num_components, ' requests a wider right-hand side, which is not supported'
          error stop trim(message)
       end if
    end if
    if (.not. allocated(this % inner)) then
       error stop 'elimination: an inner minimizer solves the complement, and this % inner is &
            &not allocated'
    end if
    n = num_unknowns
    if (.not. allocated(this % eliminated)) then
       error stop 'elimination: one flag per unknown states which rows are eliminated, and &
            &this % eliminated is not allocated'
    end if
    if (size(this % eliminated) /= n) then
       write(message,'(a,i0,a,i0)') 'elimination: one flag is required per unknown; &
            &size(eliminated) = ', size(this % eliminated), ', num_unknowns = ', n
       error stop trim(message)
    end if

    select type (action)
    type is (stencil)
       m = action % pattern % num_edges()
    class default
       error stop 'elimination: the complement is read from the explicit jacobian, but the &
            &statement passed is a matrix-vector product without one'
    end select

    nk = count(.not. this % eliminated)
    ne = n - nk
    if (nk < 1) then
       write(message,'(a,i0,a,i0)') 'elimination: an unknown must be retained at least; n = ', &
            & n, ', eliminated count = ', ne
       error stop trim(message)
    end if

    ! The input triples, the work-space and the inner's requirement are
    ! known before any of them is allocated
    this % storage % input         = int(m, int64)
    this % storage % temporary     = int(n, int64) + int(nk, int64)
    this % storage % factorisation = this % inner % storage_entries(nk)
    if (.not. this % admitted()) return

    select type (action)
    type is (stencil)
       call action % entries(rows, columns, weights)
    end select

    ! The position of every unknown within its set
    allocate(position(n))
    nk = 0
    ne = 0
    do i = 1, n
       if (this % eliminated(i)) then
          ne = ne + 1
          position(i) = ne
       else
          nk = nk + 1
          position(i) = nk
       end if
    end do
    this % retained_at   = pack([(i, i = 1, n)], .not. this % eliminated)
    this % eliminated_at = pack([(i, i = 1, n)],       this % eliminated)

    ! The diagonal of every eliminated row, its own scale: the diagonal
    ! entries of the eliminated rows summed onto their rows
    diagonal_entries = pack([(e, e = 1, size(rows))], rows == columns .and. this % eliminated(rows))
    onto            = many_to_one(of=position(rows(diagonal_entries)), from=size(diagonal_entries), to=ne)
    this % diagonal = onto % sum(weights(diagonal_entries))
    if (any(this % diagonal == 0.0_dp)) then
       write(message,'(a,i0,a)') 'elimination: eliminated unknown ', &
            & this % eliminated_at(findloc(this % diagonal, 0.0_dp, dim=1)), ' has no diagonal - &
            &it is not the tying row of its unknown; under a staged family the states at the &
            &stages are the tied components, so its time derivatives are stated as rows'
       error stop trim(message)
    end if

    ! The block of every triple, counted before the blocks are stored:
    ! 1 J_KK, 2 J_KE, 3 J_EK, 4 N, and 0 a triple among the eliminated
    ! rows on the diagonal or of weight zero, which N does not store
    block = merge(merge(4, 3, this % eliminated(columns)), merge(2, 1, this % eliminated(columns)), &
         & this % eliminated(rows))
    where (block == 4 .and. (rows == columns .or. weights == 0.0_dp)) block = 0
    nkk = count(block == 1)
    nke = count(block == 2)
    nek = count(block == 3)
    nn  = count(block == 4)
    this % storage % input        = int(m, int64) + int(nkk, int64)
    this % storage % substitution = int(nke, int64) + int(nek, int64) + int(nn, int64) + int(ne, int64)
    if (.not. this % admitted()) return

    ! Each block's triples in the numbering of each set, an eliminated
    ! row divided by its diagonal
    kk_row               = position(pack(rows, block == 1))
    kk_column            = position(pack(columns, block == 1))
    kk_weight            = pack(weights, block == 1)
    this % ke_row        = position(pack(rows, block == 2))
    this % ke_column     = position(pack(columns, block == 2))
    this % ke_weight     = pack(weights, block == 2)
    this % ek_row        = position(pack(rows, block == 3))
    this % ek_column     = position(pack(columns, block == 3))
    this % ek_weight     = pack(weights, block == 3) / this % diagonal(this % ek_row)
    n_row                = position(pack(rows, block == 4))
    this % n_column      = position(pack(columns, block == 4))
    this % n_weight      = pack(weights, block == 4) / this % diagonal(n_row)
    deallocate(rows, columns, weights, block)

    ! N and J_EK by row
    onto            = many_to_one(of=n_row, from=nn, to=ne)
    this % first_n  = onto % preimage_first([(e, e = 1, ne + 1)])
    by_row          = onto % source_at([(e, e = 1, nn)])
    this % n_column = this % n_column(by_row)
    this % n_weight = this % n_weight(by_row)
    onto     = many_to_one(of=this % ek_row, from=nek, to=ne)
    first_ek = onto % preimage_first([(e, e = 1, ne + 1)])
    by_row   = onto % source_at([(e, e = 1, nek)])
    this % ke_columns = many_to_one(of=this % ke_column, from=nke, to=ne)
    this % ke_rows    = many_to_one(of=this % ke_row, from=nke, to=nk)
    this % ek_columns = many_to_one(of=this % ek_column, from=nek, to=nk)
    this % ek_rows    = many_to_one(of=this % ek_row, from=nek, to=ne)

    ! The substitution order: a row after every eliminated row it reads
    call ordered(ne, this % first_n, this % n_column, this % order)

    ! M = (I + N)^-1 J_EK row by row in the substitution order, then the
    ! complement J_KK - J_KE M row by row over K, each within the
    ! capacity its account admits; a row beyond it is refused with the
    ! account naming the requirement
    stored_substitution = this % storage % substitution
    capacity = this % admissible(stored_substitution) - int(stored_substitution)
    call this % substitution_rows(nk, first_ek, by_row, capacity, first_m, count_m, m_column, m_weight, total, within)
    this % storage % substitution = stored_substitution + int(total, int64)
    if (.not. within) then
       call this % refused()
       return
    end if
    capacity = this % admissible(0_int64)
    call this % complement_rows(nk, kk_row, kk_column, kk_weight, first_m, count_m, m_column, m_weight, capacity, &
         & s_row, s_column, s_weight, first_s, total, within)
    this % storage % schur = int(total, int64)
    if (.not. within) then
       call this % refused()
       return
    end if

    ! Each row's columns ascending, by two permutations of the entries
    this % storage % temporary = this % storage % temporary + 2_int64 * int(total, int64)
    if (.not. this % admitted()) return
    call ordered_columns(nk, first_s, s_row, s_column, s_weight)

    complement = stencil(s_row, s_column, s_weight, spread(0.0_dp, 1, nk), 'eliminated tangent')
    call complement % versioned(action % version(), action % transpose_version())
    retained = stored_directed_graph(nk, tails=[integer ::], heads=[integer ::])
    call this % inner % state(complement, complement % pattern, retained % vertex_set(), nk, &
         & num_components = 1, coupling = complement % pattern)

  end subroutine elimination_state

  !===================================================================!
  ! Returns M = (I + N)^-1 J_EK row by row in the substitution order:
  ! the row of J_EK less the rows of M it reads, equal retained columns
  ! summed before another row reads this one, so storage counts the
  ! nonzero coefficients of M and not dependency paths. total is the
  ! entries stored, or where a row exceeds the capacity the requirement
  ! refused, within then false.
  !
  ! A row is formed in a sparse accumulator over the retained columns:
  !
  !      column_row(c) = e        column c already begun in row e
  !      active_columns(1:k)      the columns begun, in the order met
  !      row_weight(c)            the running sum of column c
  !===================================================================!

  subroutine substitution_rows(this, nk, first_ek, ek_by_row, capacity, first_m, count_m, m_column, m_weight, &
       & total, within)

    class(elimination)   , intent(in)  :: this
    integer              , intent(in)  :: nk, first_ek(:), ek_by_row(:), capacity
    integer , allocatable, intent(out) :: first_m(:), count_m(:), m_column(:)
    real(dp), allocatable, intent(out) :: m_weight(:)
    integer              , intent(out) :: total
    logical              , intent(out) :: within

    integer , allocatable :: column_row(:), active_columns(:)
    real(dp), allocatable :: row_weight(:)
    integer               :: ne, i, j, k, e, c, num_active_columns, nonzero

    ne = size(this % order)
    allocate(first_m(ne), count_m(ne))
    allocate(column_row(nk), source=0)
    allocate(active_columns(nk), row_weight(nk), m_column(0), m_weight(0))
    within = .true.
    total = 0
    do i = 1, ne
       e = this % order(i)
       num_active_columns = 0
       do j = first_ek(e), first_ek(e + 1) - 1
          call accumulated(this % ek_column(ek_by_row(j)), this % ek_weight(ek_by_row(j)))
       end do
       do j = this % first_n(e), this % first_n(e + 1) - 1
          c = this % n_column(j)
          do k = first_m(c), first_m(c) + count_m(c) - 1
             call accumulated(m_column(k), -this % n_weight(j) * m_weight(k))
          end do
       end do
       ! The coefficients stored are the nonzero ones: counted exactly
       ! where the active columns would exceed the capacity
       nonzero = num_active_columns
       if (total + nonzero > capacity) then
          nonzero = 0
          do j = 1, num_active_columns
             if (row_weight(active_columns(j)) /= 0.0_dp) nonzero = nonzero + 1
          end do
          if (total + nonzero > capacity) then
             total = total + nonzero
             within = .false.
             return
          end if
       end if
       first_m(e) = total + 1
       call reserve_coefficients(total + nonzero, capacity, total, m_column, m_weight)
       do j = 1, num_active_columns
          c = active_columns(j)
          if (row_weight(c) == 0.0_dp) cycle
          total = total + 1
          m_column(total) = c
          m_weight(total) = row_weight(c)
       end do
       count_m(e) = total - first_m(e) + 1
    end do

  contains

    ! A coefficient of the row being formed: the first of its column
    ! begins the sum at zero
    subroutine accumulated(column, weight)
      integer , intent(in) :: column
      real(dp), intent(in) :: weight
      if (column_row(column) /= e) then
         column_row(column) = e
         num_active_columns = num_active_columns + 1
         active_columns(num_active_columns) = column
         row_weight(column) = 0.0_dp
      end if
      row_weight(column) = row_weight(column) + weight
    end subroutine accumulated

  end subroutine substitution_rows

  !===================================================================!
  ! Returns the complement row by row over K: J_KK less J_KE M, every
  ! retained column summed once per row in the order the triples of
  ! that row arrive (J_KK's, then each J_KE entry's product with its
  ! row of M), so no uncombined product is formed. first_s(r) is the
  ! first entry of row r. total is the entries stored, or where a row
  ! exceeds the capacity the requirement refused, within then false.
  !
  !      S(r, :)  =  J_KK(r, :)  -  sum over e of J_KE(r, e) M(e, :)
  !===================================================================!

  subroutine complement_rows(this, nk, kk_row, kk_column, kk_weight, first_m, count_m, m_column, m_weight, &
       & capacity, s_row, s_column, s_weight, first_s, total, within)

    class(elimination)   , intent(in)  :: this
    integer              , intent(in)  :: nk, kk_row(:), kk_column(:), first_m(:), count_m(:), m_column(:), capacity
    real(dp)             , intent(in)  :: kk_weight(:), m_weight(:)
    integer , allocatable, intent(out) :: s_row(:), s_column(:), first_s(:)
    real(dp), allocatable, intent(out) :: s_weight(:)
    integer              , intent(out) :: total
    logical              , intent(out) :: within

    integer , allocatable :: kk_by_row(:), first_kk(:), ke_by_row(:), first_ke(:), column_row(:), active_columns(:)
    real(dp), allocatable :: row_weight(:)
    type(many_to_one)     :: onto
    integer               :: r, j, k, e, c, num_active_columns

    ! J_KK and J_KE by row: each correspondence's starts and its sources
    ! in the order of their rows
    onto      = many_to_one(of=kk_row, from=size(kk_row), to=nk)
    first_kk  = onto % preimage_first([(j, j = 1, nk + 1)])
    kk_by_row = onto % source_at([(j, j = 1, size(kk_row))])
    onto      = many_to_one(of=this % ke_row, from=size(this % ke_row), to=nk)
    first_ke  = onto % preimage_first([(j, j = 1, nk + 1)])
    ke_by_row = onto % source_at([(j, j = 1, size(this % ke_row))])
    allocate(column_row(nk), source=0)
    allocate(active_columns(nk), row_weight(nk), s_row(0), s_column(0), s_weight(0), first_s(nk + 1))
    within = .true.
    total = 0
    first_s(1) = 1
    do r = 1, nk
       num_active_columns = 0
       do j = first_kk(r), first_kk(r + 1) - 1
          call combined(kk_column(kk_by_row(j)), kk_weight(kk_by_row(j)))
       end do
       do j = first_ke(r), first_ke(r + 1) - 1
          e = ke_by_row(j)
          c = this % ke_column(e)
          do k = first_m(c), first_m(c) + count_m(c) - 1
             call combined(m_column(k), -this % ke_weight(e) * m_weight(k))
          end do
       end do
       if (total + num_active_columns > capacity) then
          total = total + num_active_columns
          within = .false.
          return
       end if
       call reserve_coefficients(total + num_active_columns, capacity, total, s_column, s_weight)
       call reserve_rows(size(s_column), total, s_row)
       do j = 1, num_active_columns
          c = active_columns(j)
          total = total + 1
          s_row(total)    = r
          s_column(total) = c
          s_weight(total) = row_weight(c)
       end do
       first_s(r + 1) = total + 1
    end do

  contains

    ! A coefficient of the row being formed: the first of its column is
    ! the sum's first term
    subroutine combined(column, weight)
      integer , intent(in) :: column
      real(dp), intent(in) :: weight
      if (column_row(column) /= r) then
         column_row(column) = r
         num_active_columns = num_active_columns + 1
         active_columns(num_active_columns) = column
         row_weight(column) = weight
      else
         row_weight(column) = row_weight(column) + weight
      end if
    end subroutine combined

  end subroutine complement_rows

  !===================================================================!
  ! Orders the complement's entries by ascending column within each
  ! row: grouped by column, then that sequence by row, both groupings
  ! stable, so the triples are in the order of a combined triple list
  !===================================================================!

  subroutine ordered_columns(nk, first_s, s_row, s_column, s_weight)

    integer              , intent(in)    :: nk, first_s(:)
    integer , allocatable, intent(inout) :: s_row(:), s_column(:)
    real(dp), allocatable, intent(inout) :: s_weight(:)

    integer, allocatable :: by_column(:), by_row_column(:)
    type(many_to_one)    :: onto
    integer              :: total, j

    ! The entries by column, then that sequence by row: the rows begin
    ! at first_s, as the second grouping's starts would
    total         = first_s(nk + 1) - 1
    onto          = many_to_one(of=s_column(1:total), from=total, to=nk)
    by_column     = onto % source_at([(j, j = 1, total)])
    onto          = many_to_one(of=s_row(by_column), from=total, to=nk)
    by_row_column = by_column(onto % source_at([(j, j = 1, total)]))
    deallocate(by_column)
    s_row    = s_row(by_row_column)
    s_column = s_column(by_row_column)
    s_weight = s_weight(by_row_column)

  end subroutine ordered_columns

  !===================================================================!
  ! Returns whether the accounts are admitted; a refusal releases the
  ! partial partition and records the outcome the solve will report
  !===================================================================!

  logical function admitted(this)

    class(elimination), intent(inout) :: this

    admitted = this % storage % admitted()
    if (.not. admitted) call this % refused()

  end function admitted

  !===================================================================!
  ! Refuses the statement: the partition released and the storage
  ! exceeded recorded
  !===================================================================!

  subroutine refused(this)

    class(elimination), intent(inout) :: this

    call this % clear_partition()
    this % storage_exceeded = .true.
    call this % record_result(0.0_dp, 0, SOLVE_STORAGE_EXCEEDED)

  end subroutine refused

  !===================================================================!
  ! Returns the largest capacity an account may grow to within the
  ! limit: the limit less every other account, where the account reads
  ! entries
  !===================================================================!

  pure integer function admissible(this, account) result(capacity)

    class(elimination), intent(in) :: this
    integer(int64)    , intent(in) :: account

    integer(int64) :: others

    others = this % storage % total() - account
    capacity = int(min(this % storage % limit - others, int(huge(1), int64)))

  end function admissible

  !===================================================================!
  ! Reserves capacity for the required coefficients, doubling within
  ! the admissible capacity, never below what is required
  !===================================================================!

  subroutine reserve_coefficients(required, admissible_capacity, used, columns, weights)

    integer              , intent(in)    :: required, admissible_capacity, used
    integer , allocatable, intent(inout) :: columns(:)
    real(dp), allocatable, intent(inout) :: weights(:)

    integer , allocatable :: larger_columns(:)
    real(dp), allocatable :: larger_weights(:)
    integer               :: capacity

    capacity = size(columns)
    if (required <= capacity) return
    if (capacity <= huge(capacity) / 2) then
       capacity = 2 * capacity
    else
       capacity = huge(capacity)
    end if
    capacity = max(required, min(capacity, admissible_capacity))
    allocate(larger_columns(capacity), larger_weights(capacity))
    larger_columns(1:used) = columns(1:used)
    larger_weights(1:used) = weights(1:used)
    call move_alloc(larger_columns, columns)
    call move_alloc(larger_weights, weights)

  end subroutine reserve_coefficients

  !===================================================================!
  ! Reserves the row indices at the capacity of the columns beside
  ! them
  !===================================================================!

  subroutine reserve_rows(capacity, used, rows)

    integer             , intent(in)    :: capacity, used
    integer, allocatable, intent(inout) :: rows(:)

    integer, allocatable :: larger(:)

    if (capacity <= size(rows)) return
    allocate(larger(capacity))
    larger(1:used) = rows(1:used)
    call move_alloc(larger, rows)

  end subroutine reserve_rows

  !===================================================================!
  ! Returns the entries the last statement stored, its complement's
  ! included: an enclosing minimizer reads the accounts of the
  ! statement made
  !===================================================================!

  pure integer(int64) function elimination_storage_entries(this, num_unknowns) result(entries)

    class(elimination), intent(in) :: this
    integer           , intent(in) :: num_unknowns

    associate (u1 => num_unknowns); end associate
    entries = this % storage % total()

  end function elimination_storage_entries

  !===================================================================!
  ! Restricts the elimination: the flags of the selected unknowns, in
  ! the selection's order. The inner minimizer is over the retained set
  ! K of the whole; the selection induced on it is the position in K of
  ! every retained selected unknown, in the selection's order. The
  ! partition of the whole is invalid on the selection and is released.
  ! Invalid input: a selection retaining no unknown, or one beyond the
  ! stated flags.
  !
  !      eliminated          F  T  F  F  T  F
  !      retained_position   1  1  2  3  3  4
  !      selected 3 5 6  ->  inner restricted to 2 4
  !===================================================================!

  subroutine elimination_restrict(this, selected)

    class(elimination), intent(inout) :: this
    integer           , intent(in)    :: selected(:)

    integer, allocatable :: retained_position(:), retained_of_selection(:)
    integer              :: i, n
    character(len=250)   :: message

    call restrict(this, selected)
    call this % clear_partition()
    this % storage_exceeded = .false.
    this % storage = elimination_storage(limit = int(this % max_entries, int64))
    if (.not. allocated(this % eliminated)) then
       error stop 'elimination: one flag per unknown states which rows are eliminated, and &
            &this % eliminated is not allocated before the unknowns retained by a restriction &
            &are known'
    end if
    if (any(selected > size(this % eliminated))) then
       write(message,'(a,i0,a,i0)') 'elimination: a restriction must select unknowns of the &
            &stated flags; maxval(selected) = ', maxval(selected), ', size(eliminated) = ', &
            & size(this % eliminated)
       error stop trim(message)
    end if

    n = size(this % eliminated)
    allocate(retained_position(n))
    retained_position = 0
    do i = 1, n
       if (i > 1) retained_position(i) = retained_position(i - 1)
       if (.not. this % eliminated(i)) retained_position(i) = retained_position(i) + 1
    end do
    retained_of_selection = pack(retained_position(selected), .not. this % eliminated(selected))
    if (size(retained_of_selection) < 1) then
       error stop 'elimination: a restriction must retain an unknown at least; &
            &retained_of_selection is empty'
    end if
    this % eliminated = this % eliminated(selected)
    if (allocated(this % inner)) call this % inner % restrict(retained_of_selection)

  end subroutine elimination_restrict

  !===================================================================!
  ! Releases the stored partition before a statement is read again
  !===================================================================!

  subroutine clear_partition(this)

    class(elimination), intent(inout) :: this

    if (allocated(this % retained_at))   deallocate(this % retained_at)
    if (allocated(this % eliminated_at)) deallocate(this % eliminated_at)
    if (allocated(this % ke_row))        deallocate(this % ke_row, this % ke_column, this % ke_weight)
    if (allocated(this % ek_row))        deallocate(this % ek_row, this % ek_column, this % ek_weight)
    if (allocated(this % first_n))       deallocate(this % first_n)
    if (allocated(this % n_column))      deallocate(this % n_column, this % n_weight)
    if (allocated(this % order))         deallocate(this % order)
    if (allocated(this % diagonal))      deallocate(this % diagonal)

  end subroutine clear_partition

  !===================================================================!
  ! Returns an order of the eliminated rows with every row after the
  ! rows it reads: rows reading none first, each row released once all
  ! it reads are ordered. A cycle leaves rows unordered, and is refused.
  !
  !      pending(e)     the rows e reads that are not yet ordered
  !      order          a queue: each row placed releases its readers
  !===================================================================!

  pure subroutine ordered(ne, first_n, n_column, order)

    integer             , intent(in)  :: ne, first_n(:), n_column(:)
    integer, allocatable, intent(out) :: order(:)

    integer, allocatable :: pending(:), readers_first(:), readers(:), reads(:)
    type(many_to_one)    :: onto
    integer              :: e, j, placed, at, c

    allocate(order(ne), pending(ne), reads(size(n_column)))
    do e = 1, ne
       pending(e) = first_n(e + 1) - first_n(e)
    end do
    ! The readers of every eliminated row, by the row read
    do e = 1, ne
       reads(first_n(e):first_n(e + 1) - 1) = e
    end do
    onto          = many_to_one(of=n_column, from=size(n_column), to=ne)
    readers_first = onto % preimage_first([(j, j = 1, ne + 1)])
    readers       = onto % source_at([(j, j = 1, size(n_column))])
    placed = 0
    do e = 1, ne
       if (pending(e) == 0) then
          placed = placed + 1
          order(placed) = e
       end if
    end do
    at = 0
    do while (at < placed)
       at = at + 1
       c = order(at)
       do j = readers_first(c), readers_first(c + 1) - 1
          e = reads(readers(j))
          pending(e) = pending(e) - 1
          if (pending(e) == 0) then
             placed = placed + 1
             order(placed) = e
          end if
       end do
    end do
    if (placed /= ne) then
       error stop 'elimination: placed is below ne - the eliminated rows read one another in &
            &a cycle; state one of their kinds as rows'
    end if

  end subroutine ordered

  !===================================================================!
  ! Substitutes y <- (I + N)^-1 y in the stored order: each row less
  ! the rows before it it reads, already substituted
  !===================================================================!

  pure subroutine substituted(this, y)

    class(elimination), intent(in)    :: this
    real(dp)          , intent(inout) :: y(:)

    integer :: i, e, j

    do i = 1, size(this % order)
       e = this % order(i)
       do j = this % first_n(e), this % first_n(e + 1) - 1
          y(e) = y(e) - this % n_weight(j) * y(this % n_column(j))
       end do
    end do

  end subroutine substituted

  !===================================================================!
  ! Solves: the complement for the retained unknowns, then the
  ! eliminated ones read from their rows. The residual reported is that
  ! of the whole system.
  !
  !      z_E = (I + N)^-1 b_E / d                  the eliminated rows alone
  !      S x_K = b_K - J_KE z_E                    the inner minimizer
  !      x_E = (I + N)^-1 (b_E / d - J_EK x_K)     the eliminated rows read
  !
  ! then up to three refinements x <- x + A^-1 r while the residual
  ! falls.
  !===================================================================!

  subroutine elimination_solve(this, rhs, x, achieved)

    class(elimination), intent(inout) :: this
    real(dp)          , intent(in)    :: rhs(:)
    real(dp)          , intent(inout) :: x(:)
    real(dp)          , intent(out)   :: achieved

    real(dp), allocatable :: rhs_retained(:), x_retained(:), x_eliminated(:), r(:), correction(:), refined(:)
    real(dp)              :: inner_achieved
    integer               :: e, refinement
    logical               :: failed
    type(solve_result)    :: outcome, own
    character(len=250)    :: message

    if (size(x) /= size(rhs)) then
       write(message,'(a,i0,a,i0)') 'elimination: the solution must have the same size as rhs; &
            &size(x) = ', size(x), ', size(rhs) = ', size(rhs)
       error stop trim(message)
    end if
    if (size(rhs) /= size(this % eliminated)) then
       write(message,'(a,i0,a,i0)') 'elimination: the right-hand side must be over the stated &
            &unknowns; size(rhs) = ', size(rhs), ', size(eliminated) = ', size(this % eliminated)
       error stop trim(message)
    end if

    call this % initialize_residual_history()
    call this % imbalance(rhs, x, r)
    achieved = this % norm(r)
    call this % record_residual_norm(achieved)

    ! A statement refused within its storage limit stored no partition:
    ! the unknowns are unchanged and the refusal reported
    if (this % storage_exceeded) then
       call this % record_result(achieved, 0, SOLVE_STORAGE_EXCEEDED)
       return
    end if

    ! A singular or overflowing inner solve yields no step; its report is
    ! passed on as the residual
    call by_complement(rhs, x, failed)
    if (failed) then
       call this % record_result(achieved, outcome % iterations, SOLVE_INNER_FAILED)
       return
    end if
    call this % imbalance(rhs, x, r)
    achieved = this % norm(r)

    ! Iterative refinement: a residual above the tolerance is corrected
    ! by the same factors, x + A^-1 r, while it falls, three times at
    ! most; at 49 points of a beam's span the single pass met 1e-6 to
    ! 2e-8 of the residual it began at
    do refinement = 1, 3
       call this % record_result(achieved, outcome % iterations)
       own = this % result()
       if (own % reason /= SOLVE_CONTINUE) exit
       correction = 0.0_dp * x
       call by_complement(r, correction, failed)
       if (failed) exit
       call this % imbalance(rhs, x + correction, refined)
       if (.not. this % norm(refined) < achieved) exit
       x        = x + correction
       r        = refined
       achieved = this % norm(r)
    end do
    call this % record_result(achieved, outcome % iterations)
    own = this % result()
    if (own % reason == SOLVE_CONTINUE) then
       call this % record_result(achieved, outcome % iterations, SOLVE_EXHAUSTED)
    end if

  contains

    ! y solving the whole system for b by the complement: the eliminated
    ! rows divided by their diagonals, b_K - J_KE (I + N)^-1 b_E solved by
    ! the inner minimizer from y_K, and y_E = (I + N)^-1 (b_E - J_EK y_K);
    ! failed where the inner solve is singular or overflows
    subroutine by_complement(b, y, failed)
      real(dp), intent(in)    :: b(:)
      real(dp), intent(inout) :: y(:)
      logical , intent(out)   :: failed
      x_eliminated = b(this % eliminated_at) / this % diagonal
      call this % substituted(x_eliminated)
      rhs_retained = b(this % retained_at)
      call this % ke_rows % product(along=this % ke_columns, weights=-this % ke_weight, x=x_eliminated, into=rhs_retained, &
           & adding=.true.)
      x_retained = y(this % retained_at)
      call this % inner % solve(rhs_retained, x_retained, inner_achieved)
      outcome = this % inner % result()
      failed  = .not. ieee_is_finite(inner_achieved) .or. outcome % failed() .or. &
           & inner_achieved > huge(1.0_dp) / 2.0_dp
      if (failed) return
      x_eliminated = b(this % eliminated_at) / this % diagonal
      call this % ek_rows % product(along=this % ek_columns, weights=-this % ek_weight, x=x_retained, into=x_eliminated, &
           & adding=.true.)
      call this % substituted(x_eliminated)
      y(this % retained_at)   = x_retained
      y(this % eliminated_at) = x_eliminated
    end subroutine by_complement

  end subroutine elimination_solve

  !===================================================================!
  ! Binds the account of this minimizer and of its children
  !===================================================================!

  subroutine elimination_bind_account(this, account)

    class(elimination)  , intent(inout) :: this
    type(tally), pointer, intent(in)    :: account

    this % account => account
    if (allocated(this % inner)) call this % inner % bind_account(account)

  end subroutine elimination_bind_account

  !===================================================================!
  ! Creates an elimination stated by the minimizer of its complement;
  ! the rows it eliminates are those of the system it is paired with
  ! (operation_minimization)
  !===================================================================!

  function elimination_of(inner) result(this)
    class(minimizer), intent(in) :: inner
    type(elimination)            :: this
    allocate(this % inner, source=inner)
  end function elimination_of

end module operation_elimination
