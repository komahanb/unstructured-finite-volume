!=====================================================================!
! Tests for operation_dense_direct. dense_direct assembles its
! matrix by applying the attached operation's matvec to each basis
! vector, then eliminates with partial pivoting. Covered here:
! exact solutions of 1x1 and 2x2 stencil systems; the achieved
! residual, which must be the attached operation's norm of
! rhs - matvec(x); repeated solves on one attached operation; the
! stencil weights being left unmodified by a solve; a zero leading
! pivot handled by partial pivoting; a stencil compiled from an
! operation by evaluation on the standard basis, constants split
! from weights; and the transpose of a stencil, solved through the
! same minimizer.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program test_graph_dense_direct

  use iso_fortran_env     , only : dp => REAL64
  use field_calculus, only : field
  use field_stored  , only : stored_field
  use operation_stencil , only : stencil
  use util_factorisation, only : dense_factorisation
  use relation_correspondence, only : many_to_many
  use util_tally, only : tally, factorisations
  use operation_dense_direct, only : dense_direct
  use operation_minimizer, only : solve_result, SOLVE_SINGULAR

  implicit none

  type(stencil) :: one_by_one, two_by_two, pivoting
  type(stencil) :: compiled, affine, upper, transposed, twice
  type(stored_field) :: basis
  class(field), allocatable :: image
  type(dense_direct)     :: solver
  type(solve_result) :: outcome

  real(dp), allocatable :: x(:), w_before(:), w_after(:)
  real(dp), allocatable :: col1(:), col2(:), c(:)
  real(dp) :: achieved
  real(dp) :: amat(2,2), umat(2,2)
  integer  :: num_failures

  num_failures = 0
  call check_automatic_schur(num_failures)
  write(*,'(1x,a)') "============================================="
  write(*,'(1x,a)') "graph dense direct minimizer suite"
  write(*,'(1x,a)') "============================================="

  !-------------------------------------------------------------------!
  ! 1x1: the statement [2] x = [6] on a one-vertex, one-edge graph.
  !-------------------------------------------------------------------!

  one_by_one = stencil([1], [1], [2.0_dp], [0.0_dp], 'one by one')

  call solver % state(one_by_one, one_by_one % pattern, &
       & one_by_one % pattern % vertex_set(), &
       & one_by_one % pattern % num_vertices())

  allocate(x(1)); x = 0.0_dp
  call solver % solve([6.0_dp], x, achieved)

  call report(matches(x, [3.0_dp], 1.0e-12_dp) .and. achieved <= 1.0e-12_dp, &
       & "1x1 stencil: [2] x = [6] gives x = [3]", num_failures)
  outcome = solver % result()
  call report(outcome % converged() .and. outcome % iterations == 1 .and. &
       & outcome % initial_residual == 6.0_dp .and. outcome % residual == achieved, &
       & 'a direct solve records its true residual and completed pass', num_failures)
  call solver % solve([6.0_dp], x, achieved)
  outcome = solver % result()
  call report(outcome % converged() .and. outcome % iterations == 0 .and. achieved == 0.0_dp, &
       & 'an initially solved direct system takes no pass', num_failures)
  deallocate(x)

  !-------------------------------------------------------------------!
  ! 2x2: A = [2 1; 1 3] as four weighted edges, x = [1, 2],
  ! b = [4, 7].
  !-------------------------------------------------------------------!

  two_by_two = stencil([1, 1, 2, 2], [1, 2, 1, 2], &
       & [2.0_dp, 1.0_dp, 1.0_dp, 3.0_dp], [0.0_dp, 0.0_dp], 'two by two')

  call solver % state(two_by_two, two_by_two % pattern, &
       & two_by_two % pattern % vertex_set(), &
       & two_by_two % pattern % num_vertices())

  allocate(x(2)); x = 0.0_dp
  call solver % solve([4.0_dp, 7.0_dp], x, achieved)

  call report(matches(x, [1.0_dp, 2.0_dp], 1.0e-12_dp), &
       & "2x2 stencil: A x = b recovers x = [1, 2] exactly", num_failures)

  call report(achieved <= 1.0e-12_dp, &
       & "achieved equals the attached operation's norm of rhs - matvec(x)", &
       & num_failures)

  !-------------------------------------------------------------------!
  ! Repeated solves on one attached operation: the second solve
  ! must not be affected by the first.
  !-------------------------------------------------------------------!

  x = 0.0_dp
  call solver % solve([2.0_dp, 1.0_dp], x, achieved)
  call report(matches(x, [1.0_dp, 0.0_dp], 1.0e-12_dp), &
       & "a second solve on one attached dense_direct is exact", num_failures)
  deallocate(x)

  !-------------------------------------------------------------------!
  ! A solve must not modify the stencil's weights.
  !-------------------------------------------------------------------!

  call two_by_two % weights % real_vector(w_before)
  allocate(x(2)); x = 0.0_dp
  call solver % solve([4.0_dp, 7.0_dp], x, achieved)
  call two_by_two % weights % real_vector(w_after)
  call report(matches(w_after, w_before, 0.0_dp + tiny(1.0_dp)), &
       & "the solve leaves the stencil's weights unmodified", num_failures)
  deallocate(x)

  !-------------------------------------------------------------------!
  ! Partial pivoting: A(1,1) = 0 and the system is nonsingular -
  ! A = [0 1; 1 1], x = [3, 5], b = [5, 8].
  !-------------------------------------------------------------------!

  pivoting = stencil([1, 2, 2], [2, 1, 2], &
       & [1.0_dp, 1.0_dp, 1.0_dp], [0.0_dp, 0.0_dp], 'zero leading pivot')

  call solver % state(pivoting, pivoting % pattern, &
       & pivoting % pattern % vertex_set(), &
       & pivoting % pattern % num_vertices())

  allocate(x(2)); x = 0.0_dp
  call solver % solve([5.0_dp, 8.0_dp], x, achieved)

  call report(matches(x, [3.0_dp, 5.0_dp], 1.0e-12_dp), &
       & "a zero leading pivot still solves exactly, by partial pivoting", num_failures)
  deallocate(x)

  !-------------------------------------------------------------------!
  ! A stencil compiled from an operation by evaluation on the
  ! standard basis: compiled from two_by_two, its columns are the
  ! columns of A exactly and its constants are zero; compiled from
  ! an affine stencil, the constants are split from the weights.
  !-------------------------------------------------------------------!

  amat = reshape([2.0_dp, 1.0_dp, 1.0_dp, 3.0_dp], [2, 2])
  compiled = stencil(two_by_two, two_by_two % pattern, 2)
  call column_of(compiled, 1, col1)
  call column_of(compiled, 2, col2)
  call compiled % constants % real_vector(c)
  call report(matches([col1, col2], [amat(:, 1), amat(:, 2)], &
       &         0.0_dp + tiny(1.0_dp)) .and. all(c == 0.0_dp) .and. &
       & compiled % name() == 'two by two', &
       & "a compiled stencil represents the operation matrix exactly", num_failures)

  affine = stencil([1, 1, 2, 2], [1, 2, 1, 2], &
       & [2.0_dp, 1.0_dp, 1.0_dp, 3.0_dp], [5.0_dp, -1.0_dp], 'affine')
  compiled = stencil(affine, affine % pattern, 2, 'compiled affine')
  call compiled % constants % real_vector(c)
  call column_of(compiled, 1, col1)
  call column_of(compiled, 2, col2)
  call report(matches(c, [5.0_dp, -1.0_dp], 0.0_dp + tiny(1.0_dp)) .and. &
       & matches([col1, col2], [7.0_dp, 0.0_dp, 6.0_dp, 2.0_dp], &
       &         0.0_dp + tiny(1.0_dp)), &
       & "compiling an affine operation splits the constant from the weights", &
       & num_failures)

  !-------------------------------------------------------------------!
  ! The transpose of a stencil: for U = [2 1; 0 3] the transposed
  ! stencil applied to e_j returns row j of U, its constants are
  ! zero, transposing twice returns U, and U^T x = [2, 7] solved
  ! through dense_direct gives x = [1, 2].
  !-------------------------------------------------------------------!

  umat = reshape([2.0_dp, 0.0_dp, 1.0_dp, 3.0_dp], [2, 2])
  upper = stencil(umat, 'upper')
  transposed = upper % transpose()
  call column_of(transposed, 1, col1)
  call column_of(transposed, 2, col2)
  call transposed % constants % real_vector(c)
  call report(matches([col1, col2], [umat(1, :), umat(2, :)], &
       &         0.0_dp + tiny(1.0_dp)) .and. all(c == 0.0_dp) .and. &
       & transposed % name() == 'transpose of upper', &
       & "the transpose applied to e_j returns row j, constants dropped", num_failures)

  twice = transposed % transpose()
  call column_of(twice, 1, col1)
  call column_of(twice, 2, col2)
  call report(matches([col1, col2], [umat(:, 1), umat(:, 2)], &
       &         0.0_dp + tiny(1.0_dp)), &
       & "transposing twice returns the stencil", num_failures)

  call solver % state(transposed, transposed % pattern, &
       & transposed % pattern % vertex_set(), &
       & transposed % pattern % num_vertices())
  allocate(x(2)); x = 0.0_dp
  call solver % solve([2.0_dp, 7.0_dp], x, achieved)
  call report(matches(x, [1.0_dp, 2.0_dp], 1.0e-12_dp) .and. &
       & achieved <= 1.0e-12_dp, &
       & "U^T x = [2, 7] through dense_direct gives x = [1, 2]", num_failures)
  deallocate(x)

  singular_result: block
    type(stencil) :: zero
    type(dense_direct) :: singular
    real(dp) :: value(1)
    zero = stencil([1], [1], [0.0_dp], [0.0_dp], 'singular result')
    singular % singular_reported = .true.
    call singular % state(zero, zero % pattern, zero % pattern % vertex_set(), 1)
    value = 0.0_dp
    call singular % solve([1.0_dp], value, achieved)
    outcome = singular % result()
    call report(outcome % reason == SOLVE_SINGULAR .and. outcome % residual == 1.0_dp .and. &
         & outcome % iterations == 0 .and. all(value == 0.0_dp), &
         & 'a singular direct solve records its actual unchanged residual', num_failures)
  end block singular_result

  write(*,'(1x,a)') "============================================="
  if (num_failures .eq. 0) then
     write(*,'(1x,a)') "all dense direct minimizer checks passed"
  else
     error stop
  end if

contains

  ! A numbered, nonsymmetric constrained graph: four chains meet at
  ! one separator; an attached zero-diagonal equation must be delayed.
  ! Labels and coefficients contain no physical part information.
  subroutine check_automatic_schur(num_failures)
    integer, intent(inout) :: num_failures
    integer, parameter :: n=258
    type(dense_factorisation) :: factors
    type(dense_direct) :: solver
    type(tally), target :: account
    type(tally), pointer :: counted
    type(stencil) :: action, reverse
    type(many_to_many) :: pattern
    real(dp) :: a(n,n), expected(n), x(n), rhs(n), achieved, error
    real(dp), allocatable :: weights(:)
    integer, allocatable :: rows(:), columns(:), perm(:), first(:), sizes(:), owner(:)
    integer :: i,j,k,b,e,pass
    logical :: separated, correct
    a=0.0_dp
    do b=0,3
       do i=1,64
          k=64*b+i; a(k,k)=4.0_dp
          if(i<64) then
             a(k,k+1)=-0.3_dp; a(k+1,k)=0.2_dp
          end if
       end do
       a(64*b+1,257)=0.7_dp; a(257,64*b+1)=-0.4_dp
    end do
    a(257,257)=2.0_dp; a(257,258)=1.0_dp; a(258,257)=2.0_dp; a(258,258)=3.0_dp
    expected=[(sin(real(i,dp)),i=1,n)]
    ! Renumber the whole graph, so declaration-order chunks cannot pass.
    perm=[(mod(73*(i-1),n)+1,i=1,n)]
    a=a(perm,perm)
    allocate(rows(count(a/=0.0_dp)+1),columns(count(a/=0.0_dp)+1),weights(count(a/=0.0_dp)+1))
    e=0
    do j=1,n
       do i=1,n
          if(a(i,j)==0.0_dp) cycle
          e=e+1; rows(e)=i; columns(e)=j; weights(e)=a(i,j)
       end do
    end do
    ! A duplicate coefficient tests assembly, not a pre-canonical input.
    rows(e+1)=rows(1);columns(e+1)=columns(1)
    weights(1)=weights(1)/2;weights(e+1)=weights(1)
    pattern=many_to_many(of=reshape([columns,rows],[2,size(rows)],order=[2,1]),from=n,to=n)
    call pattern % separator_order(192,perm,first)
    allocate(owner(n),source=0)
    do b=1,size(first)-2
       owner(perm(first(b):first(b+1)-1))=b
    end do
    separated=.true.
    do e=1,size(rows)
       if(owner(rows(e))>0.and.owner(columns(e))>0) &
            & separated=separated.and.owner(rows(e))==owner(columns(e))
    end do
    call report(separated.and.size(first)>3, 'incidence separators leave independent interiors after renumbering',num_failures)
    ! Force one candidate interior row/column to rely on the separator.
    ! Its stated incidence stays unchanged: zero coefficients remain entries.
    i=0
    do e=1,size(rows)
       if(owner(rows(e))>0.and.owner(columns(e))==0) then
          i=rows(e);exit
       end if
    end do
    if(i==0) error stop 'Schur test requires an interior boundary member'
    do e=1,size(rows)
       if((rows(e)==i.and.owner(columns(e))==owner(i)).or. &
            & (columns(e)==i.and.owner(rows(e))==owner(i))) then
          weights(e)=0.0_dp; a(rows(e),columns(e))=0.0_dp
       end if
    end do
    correct=.true.
    do pass=1,2
       call factors % factorise_entries(n,rows,columns,weights,epsilon(1.0_dp),pass==2,nested_dissection=.true.)
       sizes=factors % schur_sizes()
       correct=correct.and..not.factors % singular()
       if(factors % singular()) exit
       call factors % substituted(matmul(a,expected),x,.false.)
       correct=correct.and.maxval(abs(x-expected))<1.0e-11_dp
       call factors % substituted(matmul(transpose(a),expected),x,.true.)
       correct=correct.and.maxval(abs(x-expected))<1.0e-11_dp
    end do
    call report(correct.and.sum(sizes)==n, &
         & 'automatic Schur factors solve forward and transpose with and without equilibration',num_failures)
    call report(sizes(size(sizes))>n-first(size(first)-1)+1, 'unsafe local pivots join the shared Schur system',num_failures)
    ! Same pattern, new numerical entries, including a vanished coupling.
    weights(1)=0.0_dp; a(rows(1),columns(1))=weights(size(weights))
    call factors % factorise_entries(n,rows,columns,weights,epsilon(1.0_dp),.true.,nested_dissection=.true.)
    call factors % substituted(matmul(a,expected),x,.false.)
    call report(maxval(abs(x-expected))<1.0e-11_dp, &
         & 'a repeated pattern refactors changed coefficients including zeros',num_failures)
    ! Versioned operation and its transpose use the same retained factors.
    action=stencil(rows,columns,weights,spread(0.0_dp,1,n))
    call action % versioned(71,.false.)
    reverse=action % transpose()
    call report(reverse % transpose_version().neqv.action % transpose_version(), &
         & 'reversing a versioned stencil reverses its factorisation orientation',num_failures)
    solver=dense_direct(equilibrated=.true.,block_triangular=.true.,nested_dissection=.true.)
    call account % open(0,['Schur'])
    call account % enter(1)
    counted=>account
    call solver % bind_account(counted)
    call solver % state(action,action % pattern,action % pattern % vertex_set(),n)
    x=0;rhs=matmul(a,expected);call solver % solve(rhs,x,achieved)
    error=maxval(abs(x-expected))
    call solver % state(reverse,reverse % pattern,reverse % pattern % vertex_set(),n)
    x=0;rhs=matmul(transpose(a),expected);call solver % solve(rhs,x,achieved)
    call report(max(error,maxval(abs(x-expected)))<1.0e-11_dp, &
         & 'dense_direct preserves Schur factors across a versioned transpose',num_failures)
    call account % leave()
    call report(nint(account % amount(1,0,factorisations))==1, &
         & 'the versioned forward and transpose share one numerical factorisation',num_failures)
    perm=pack([(i,i=1,n)],[(a(i,i)>3.0_dp,i=1,n)])
    call solver % restrict(perm(1:3))
    reverse=reverse % restricted(perm(1:3),spread(0.0_dp,1,n))
    call solver % state(reverse,reverse % pattern,reverse % pattern % vertex_set(),3)
    rhs(1:3)=matmul(transpose(a(perm(1:3),perm(1:3))),expected(1:3));x(1:3)=0.0_dp
    call solver % solve(rhs(1:3),x(1:3),achieved)
    call report(maxval(abs(x(1:3)-expected(1:3)))<1.0e-11_dp, &
         & 'restricting the Schur solver invalidates old factors and uses the restricted action',num_failures)
    ! Changing dimension/pattern, and changing representation, must clear
    ! old numeric factors while rebuilding only the required ordering.
    call factors % factorise_entries(2,[1,2],[2,1],[2.0_dp,3.0_dp],epsilon(1.0_dp),.false.,nested_dissection=.true.)
    call factors % substituted([4.0_dp,3.0_dp],x(1:2),.false.)
    call report(maxval(abs(x(1:2)-[1.0_dp,2.0_dp]))<1.0e-12_dp, &
         & 'a new pattern and size replace the symbolic Schur partition',num_failures)
    call factors % factorise(reshape([2.0_dp,1.0_dp,0.0_dp,3.0_dp],[2,2]),epsilon(1.0_dp))
    call factors % substituted([2.0_dp,7.0_dp],x(1:2),.false.)
    call report(maxval(abs(x(1:2)-[1.0_dp,2.0_dp]))<1.0e-12_dp,'ordinary LU can replace a Schur factorisation',num_failures)
    call factors % factorise_entries(2,[1],[1],[1.0_dp],epsilon(1.0_dp),.true.,nested_dissection=.true.)
    call report(factors % singular(),'a singular final interface is reported without inventing a pivot',num_failures)
  end subroutine check_automatic_schur

  !-------------------------------------------------------------------!
  ! Column j of a two-vertex stencil: the stencil applied to e_j on
  ! its own pattern.
  !-------------------------------------------------------------------!

  subroutine column_of(statement, j, column)

    type(stencil), intent(in) :: statement
    integer, intent(in) :: j
    real(dp), allocatable, intent(out) :: column(:)

    real(dp) :: e(2)

    e    = 0.0_dp
    e(j) = 1.0_dp
    basis = stored_field('e', statement % pattern % vertex_set(), 2)
    call basis % set_real_vector(e)
    call statement % apply(statement % pattern, statement % bind([basis]), image)
    call image % real_vector(column)

  end subroutine column_of

  pure function matches(values, expected, tolerance) result(satisfied)

    real(dp), intent(in) :: values(:), expected(:)
    real(dp), intent(in) :: tolerance
    logical :: satisfied

    satisfied = size(values) == size(expected)
    if (satisfied) satisfied = all(abs(values - expected) <= tolerance)

  end function matches

  subroutine report(satisfied, label, num_failures)
    logical, intent(in) :: satisfied
    character(len=*), intent(in) :: label
    integer, intent(inout) :: num_failures
    if (satisfied) then
       write(*,'(1x,a,a)') "PASS : ", label
    else
       write(*,'(1x,a,a)') "FAIL : ", label
       num_failures = num_failures + 1
    end if
  end subroutine report

end program test_graph_dense_direct
