!=====================================================================!
! Module that states the eigenpairs of a generalized eigenproblem near
! a shift, the complex lambda and x for which
!
!      (A + lambda B) x  =  0 ,
!
! A and B real and square, given as entries on one pattern. A march
! linearized at its solution is such a problem when each relation of
! its family, a rate from the value one order below it, is read as the
! rate of a mode, u' = lambda u, so that the linearization of a block
! gives the natural frequencies of the motion it marches.
!
! Shift and invert. With M = A + s B for a shift s, the problem reads
! M x = (s - lambda) B x, so that x is an eigenvector of T = M^-1 B
! with the eigenvalue mu = 1 / (s - lambda): the lambda nearest s have
! the largest mu, and
!
!      lambda  =  s - 1 / mu .
!
! M is complex where s is. It is factorised once in its real form of
! twice the order, and every product with T is one substitution:
!
!      | A + Re(s) B    -Im(s) B   | | y_r |     | B x_r |
!      | Im(s) B       A + Re(s) B | | y_i |  =  | B x_i |
!
! The rows of B that are zero, a law with no rate, are eigenvalues of
! the problem at infinity and of T at zero; the first vector of the
! Krylov space is T applied to a start, so that the space lies in the
! range of T and the eigenvalues at infinity do not enter it.
!
! Arnoldi's method builds an orthonormal basis V of that space,
! T V = V H + f e^T, with H upper Hessenberg, each vector orthogonalized
! twice against the ones before it. The eigenpairs of H, by the QR
! algorithm with Wilkinson's shift, give the Ritz pairs of T, x = V y,
! and the residual of each in the problem is returned beside it:
!
!      r  =  |(A + lambda B) x| / (|A x| + |lambda| |B x|) .
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module util_generalized_eigenproblem

  use util_precision    , only : dp
  use util_factorisation, only : dense_factorisation

  implicit none

  private

  public :: generalized_eigenpairs

contains

  !===================================================================!
  ! Returns the count eigenpairs of (A + lambda B) x = 0 nearest the
  ! shift, by Arnoldi's method on (A + shift B)^-1 B with a space of
  ! the dimension given, the eigenvalues in order of distance from the
  ! shift, the eigenvectors of unit norm in the columns of vectors, and
  ! the residual of each. Invalid input: entries of different lengths,
  ! a space smaller than the count or larger than the order, or a shift
  ! at which A + shift B is singular.
  !===================================================================!

  subroutine generalized_eigenpairs(n, rows, columns, a, b, shift, count, dimension, eigenvalues, vectors, residuals)

    integer    , intent(in)                :: n, rows(:), columns(:), count, dimension
    real(dp)   , intent(in)                :: a(:), b(:)
    complex(dp), intent(in)                :: shift
    complex(dp), allocatable, intent(out)  :: eigenvalues(:), vectors(:,:)
    real(dp)   , allocatable, intent(out)  :: residuals(:)

    type(dense_factorisation) :: factor
    complex(dp), allocatable  :: basis(:,:), hessenberg(:,:), schur(:,:), mu(:), ritz(:,:), w(:), x(:)
    real(dp)   , allocatable  :: distance(:)
    integer    , allocatable  :: order(:)
    complex(dp)               :: projection
    real(dp)                  :: norm, scale
    integer                   :: m, j, k, pass, e

    if (size(columns) /= size(rows) .or. size(a) /= size(rows) .or. size(b) /= size(rows)) error stop &
         & 'util_generalized_eigenproblem: the entries of A and B are given on one pattern'
    if (count < 1 .or. dimension < count .or. dimension > n) error stop &
         & 'util_generalized_eigenproblem: the dimension of the space is at least the count of eigenpairs and at most the order'
    m = dimension

    ! the real form of A + shift B, factorised once
    call factor % factorise_entries(2 * n, &
         & [rows, rows, rows + n, rows + n], &
         & [columns, columns + n, columns, columns + n], &
         & [a + real(shift, dp) * b, -aimag(shift) * b, aimag(shift) * b, a + real(shift, dp) * b], &
         & epsilon(1.0_dp), equilibrated=.true., block_triangular=.true.)
    if (factor % singular()) error stop 'util_generalized_eigenproblem: A + shift B is singular at the shift'

    ! the first vector, T applied to a start that reads every row
    allocate(basis(n, m + 1), hessenberg(m + 1, m), source=(0.0_dp, 0.0_dp))
    w = [(cmplx(1.0_dp + 0.5_dp * sin(real(k, dp)), 0.25_dp * cos(real(3 * k, dp)), dp), k = 1, n)]
    w = applied(w)
    basis(:, 1) = w / norm2_of(w)

    ! the Krylov space, each vector orthogonalized twice
    do j = 1, m
       w = applied(basis(:, j))
       do pass = 1, 2
          do k = 1, j
             projection         = dot_product(basis(:, k), w)
             hessenberg(k, j)   = hessenberg(k, j) + projection
             w                  = w - projection * basis(:, k)
          end do
       end do
       norm = norm2_of(w)
       hessenberg(j + 1, j) = norm
       if (norm <= epsilon(1.0_dp) * maxval(abs(hessenberg(1:j, j)))) then
          m = j
          exit
       end if
       basis(:, j + 1) = w / norm
    end do

    ! the eigenpairs of H, the Ritz pairs of T
    schur = hessenberg(1:m, 1:m)
    call hessenberg_eigenpairs(schur, mu, ritz)

    ! the count of them nearest the shift, in the problem
    allocate(distance(m))
    do k = 1, m
       distance(k) = huge(1.0_dp)
       if (abs(mu(k)) > tiny(1.0_dp)) distance(k) = 1.0_dp / abs(mu(k))
    end do
    order = ordered(distance)
    allocate(eigenvalues(min(count, m)), vectors(n, min(count, m)), residuals(min(count, m)))
    do e = 1, size(eigenvalues)
       k              = order(e)
       eigenvalues(e) = shift - 1.0_dp / mu(k)
       x              = matmul(basis(:, 1:m), ritz(:, k))
       x              = x / norm2_of(x)
       vectors(:, e)  = x
       scale          = norm2_of(product_with(a, x)) + abs(eigenvalues(e)) * norm2_of(product_with(b, x))
       residuals(e)   = norm2_of(product_with(a, x) + eigenvalues(e) * product_with(b, x)) / max(scale, tiny(1.0_dp))
    end do

  contains

    ! T x = (A + shift B)^-1 B x, one substitution in the real form
    function applied(v) result(t)
      complex(dp), intent(in)  :: v(:)
      complex(dp), allocatable :: t(:)
      complex(dp), allocatable :: bv(:)
      real(dp)   , allocatable :: y(:)
      bv = product_with(b, v)
      call factor % substitute([real(bv, dp), aimag(bv)], y, .false.)
      t = cmplx(y(1:n), y(n + 1:2 * n), dp)
    end function applied

    ! the product of the matrix of the given entries with a vector
    function product_with(entries, v) result(t)
      real(dp)   , intent(in)  :: entries(:)
      complex(dp), intent(in)  :: v(:)
      complex(dp), allocatable :: t(:)
      integer :: i
      allocate(t(n), source=(0.0_dp, 0.0_dp))
      do i = 1, size(rows)
         t(rows(i)) = t(rows(i)) + entries(i) * v(columns(i))
      end do
    end function product_with

  end subroutine generalized_eigenpairs

  !===================================================================!
  ! Returns the eigenvalues and the eigenvectors of a complex upper
  ! Hessenberg matrix, by the QR algorithm with Wilkinson's shift, the
  ! rotations accumulated in Z, so that H = Z T Z^H with T upper
  ! triangular; each eigenvector of T by substitution, then times Z.
  !===================================================================!

  subroutine hessenberg_eigenpairs(h, values, vectors)

    complex(dp), intent(inout)             :: h(:,:)
    complex(dp), allocatable, intent(out)  :: values(:), vectors(:,:)

    complex(dp), allocatable :: z(:,:), v(:)
    complex(dp)              :: shift, a11, a12, a21, a22, root, mean, t1, t2, denominator
    real(dp)                 :: r, small
    integer                  :: m, last, first, k, j, i, sweeps

    m = size(h, 1)
    allocate(z(m, m), source=(0.0_dp, 0.0_dp))
    do k = 1, m
       z(k, k) = (1.0_dp, 0.0_dp)
    end do

    ! the QR sweeps, deflating at the bottom
    last   = m
    sweeps = 0
    do while (last > 1)
       ! the first row of the unreduced block that ends at last
       first = last
       do while (first > 1)
          small = epsilon(1.0_dp) * (abs(h(first, first)) + abs(h(first - 1, first - 1)))
          if (abs(h(first, first - 1)) <= small) then
             h(first, first - 1) = (0.0_dp, 0.0_dp)
             exit
          end if
          first = first - 1
       end do
       if (first == last) then
          last   = last - 1
          sweeps = 0
          cycle
       end if
       sweeps = sweeps + 1
       if (sweeps > 100 * m) error stop 'util_generalized_eigenproblem: the QR algorithm does not converge'

       ! Wilkinson's shift, the eigenvalue of the trailing 2 x 2 nearer
       ! its last diagonal entry; an exceptional shift now and then
       a11  = h(last - 1, last - 1)
       a12  = h(last - 1, last)
       a21  = h(last, last - 1)
       a22  = h(last, last)
       mean = (a11 + a22) / 2.0_dp
       root = sqrt(((a11 - a22) / 2.0_dp)**2 + a12 * a21)
       t1   = mean + root
       t2   = mean - root
       if (abs(t1 - a22) < abs(t2 - a22)) then
          shift = t1
       else
          shift = t2
       end if
       if (mod(sweeps, 11) == 0) shift = a22 + abs(a21)

       ! the sweep: H - shift I = Q R by rotations, then R Q + shift I
       h(first, first) = h(first, first) - shift
       do k = first, last - 1
          h(k + 1, k + 1) = h(k + 1, k + 1) - shift
       end do
       block
         complex(dp) :: cs(m), sn(m)
         do k = first, last - 1
            call rotation(h(k, k), h(k + 1, k), cs(k), sn(k))
            do j = k, m
               t1 = h(k, j)
               t2 = h(k + 1, j)
               h(k, j)     =  conjg(cs(k)) * t1 + conjg(sn(k)) * t2
               h(k + 1, j) = -sn(k) * t1 + cs(k) * t2
            end do
         end do
         do k = first, last - 1
            do i = 1, min(k + 2, last)
               t1 = h(i, k)
               t2 = h(i, k + 1)
               h(i, k)     = t1 * cs(k) + t2 * sn(k)
               h(i, k + 1) = -t1 * conjg(sn(k)) + t2 * conjg(cs(k))
            end do
            do i = 1, m
               t1 = z(i, k)
               t2 = z(i, k + 1)
               z(i, k)     = t1 * cs(k) + t2 * sn(k)
               z(i, k + 1) = -t1 * conjg(sn(k)) + t2 * conjg(cs(k))
            end do
         end do
       end block
       do k = first, last
          h(k, k) = h(k, k) + shift
       end do
    end do

    ! the eigenvalues on the diagonal of T, each eigenvector of T by
    ! substitution, then in the coordinates of H
    values = [(h(k, k), k = 1, m)]
    allocate(vectors(m, m), v(m))
    do k = 1, m
       v       = (0.0_dp, 0.0_dp)
       v(k)    = (1.0_dp, 0.0_dp)
       do i = k - 1, 1, -1
          denominator = h(i, i) - h(k, k)
          if (abs(denominator) <= epsilon(1.0_dp) * max(abs(h(k, k)), tiny(1.0_dp))) then
             denominator = epsilon(1.0_dp) * max(abs(h(k, k)), tiny(1.0_dp))
          end if
          v(i) = -dot_product(conjg(h(i, i + 1:k)), v(i + 1:k)) / denominator
       end do
       vectors(:, k) = matmul(z, v)
       r = norm2_of(vectors(:, k))
       if (r > 0.0_dp) vectors(:, k) = vectors(:, k) / r
    end do

  contains

    ! the rotation [c s; -conj(s) conj(c)]^H that zeros q under p
    subroutine rotation(p, q, c, s)
      complex(dp), intent(in)  :: p, q
      complex(dp), intent(out) :: c, s
      real(dp) :: length
      length = sqrt(abs(p)**2 + abs(q)**2)
      if (length <= tiny(1.0_dp)) then
         c = (1.0_dp, 0.0_dp)
         s = (0.0_dp, 0.0_dp)
      else
         c = p / length
         s = q / length
      end if
    end subroutine rotation

  end subroutine hessenberg_eigenpairs

  ! the Euclidean norm of a complex vector
  pure function norm2_of(v) result(r)
    complex(dp), intent(in) :: v(:)
    real(dp) :: r
    r = sqrt(sum(real(v, dp)**2 + aimag(v)**2))
  end function norm2_of

  ! the indices that order the values from the least, by insertion
  pure function ordered(values) result(order)
    real(dp), intent(in) :: values(:)
    integer, allocatable :: order(:)
    integer :: i, j, k
    order = [(i, i = 1, size(values))]
    do i = 2, size(values)
       k = order(i)
       j = i - 1
       do while (j >= 1)
          if (values(order(j)) <= values(k)) exit
          order(j + 1) = order(j)
          j = j - 1
       end do
       order(j + 1) = k
    end do
  end function ordered

end module util_generalized_eigenproblem
