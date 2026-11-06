!=====================================================================!
! Module that states the Gauss-Seidel iteration on the tower, swept by
! colour.
!
! Jacobi corrects every cell from the old state; Gauss-Seidel lets
! each correction read the corrections already made. On a graph the
! valid order is the colouring the sweep_order delegation already
! returns: all cells of one colour share no face, so a whole colour
! updates at once, each colour reading every colour before it,
!
!      for each colour:  r = rhs - A x       (x already partly new)
!                        x <- x + omega * r / diag   on that colour
!
!   one iteration, three colours
!
!   colour 1:   x(1) += omega diag^-1 r            r from the old x
!   colour 2:   r updated, x(2) += ...             reads colour 1's new x
!   colour 3:   r updated, x(3) += ...             reads colours 1 and 2
!   then:       the residual measured, the stop tested
!
! The residual measured at the top of an iteration is the first
! colour's, so a sweep of c colours costs c products with the
! operator. Which colouring is swept is determined by the type itself:
! jacobi is this iteration over one colour class, and states so by
! extension.
!
! SOR is not another solver. SOR is this one at omega not equal to
! one: a parameter, absorbed, as the admission law requires.
!
! A row that reads every point of its moment and not its own unknown,
! the integral of p over the region, the equation of its reaction mu,
! is not relaxed by the block of its point. That block meets it by its
! point's p alone, p_1 moved by the whole integral's residual over the
! weight w_1 of one point, and mu_1 moved by p_1's own row: every
! copy of mu takes it and every p responds, and the integral's residual
! the next sweep finds has grown by about the number of points. Four
! sweeps grew it by 1e14 on the vortex of 16 x 16 cells of degree 2,
! whose GMRES then lost its residual to rounding, and finite volumes
! failed the same way on 64 x 64 cells. The block relaxes its other
! unknowns, the reaction is left, and after each sweep the reactions
! are moved together so that their rows are met, each along the
! sweep's own response to it: its copies and every p move with it,
!
!      d_j = e_j - M^-1 A e_j          a sweep from the unit reaction
!      S   = (A d)(rows of j)          the complement on their rows
!      x  <- x + d S^-1 r(rows of j)   after each sweep
!
!                 sweep alone        sweep with the reactions moved
!      16 x 16    grows ~ 10^2       reduces as the sweep of p alone
!
! the reduction of a sweep then that of the rows without the gauge,
! whatever the number of points or the spread of the weights.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_gauss_seidel

  use iso_fortran_env    , only : int64
  use util_precision     , only : dp
  use operation_minimizer, only : minimizer
  use operation_stencil  , only : stencil
  use relation_binary    , only : group_by_key
  use util_factorisation , only : dense_factorisation
  use util_tally         , only : linear_solves, factorisations
  use operation_traversal, only : traversal, ordered_colours, TRAVERSAL_LEVEL
  use field_calculus     , only : field

  implicit none

  private

  public :: gauss_seidel

  !-------------------------------------------------------------------!
  ! Type that models the Gauss-Seidel iteration, a member of the
  ! minimizer hierarchy
  !-------------------------------------------------------------------!

  type, extends(minimizer) :: gauss_seidel

     real(dp) :: omega = 1.0_dp

     ! The diagonal, its factorisations and the colouring belong to the
     ! attached operator, not to one solve: computing them costs
     ! maxval(colours) * block_width operator applications, so they are
     ! stored until the operator is attached again
     real(dp)                 , allocatable, private :: stored_diagonal(:,:,:)
     type(dense_factorisation), allocatable, private :: stored_block(:)
     integer                  , allocatable, private :: stored_colours(:)

     ! The unknowns whose rows read every point of their moment and not
     ! the unknown itself, the reactions of an integral over the region
     ! (operation_minimization, from the rows): no block relaxes them.
     ! After each sweep they are corrected together so that their rows
     ! are met, each moving along the sweep's response to it, the
     ! response's product with the operator and the complement on their
     ! rows stored with the diagonal. unrelaxed is in the numbering of
     ! the rows, the same on every image; place is each one's entry in
     ! this image's vectors, which of a part is its own numbering, zero
     ! where the part does not have it
     integer                  , allocatable          :: unrelaxed(:)
     integer                  , allocatable, private :: place(:)
     logical                  , allocatable, private :: relaxed(:)
     real(dp)                 , allocatable, private :: response(:,:), response_product(:,:)
     type(dense_factorisation), allocatable, private :: complement

   contains

     procedure :: name            => gauss_seidel_name
     procedure :: colouring
     procedure :: storage_entries => gauss_seidel_storage_entries
     procedure :: solve

  end type gauss_seidel

  ! A Gauss-Seidel iteration stated by its sweeps
  interface gauss_seidel
     module procedure gauss_seidel_of
  end interface gauss_seidel

contains

  !===================================================================!
  ! Returns the name of the iteration
  !===================================================================!

  pure function gauss_seidel_name(this) result(name)

    class(gauss_seidel), intent(in)  :: this
    character(len=:)   , allocatable :: name

    ! Names this, which the name does not read, to keep the compiler
    ! from warning that the argument is unused
    associate (u1 => this); end associate

    name = 'gauss-seidel'

  end function gauss_seidel_name

  !===================================================================!
  ! Returns the colour classes the sweep runs over: one entry per
  ! unknown, the coupling's own colouring ordered by the coupling's
  ! levels (operation_traversal), so that a block is relaxed after
  ! every block it reads outside its cycle. On the moments of a march
  ! one sweep is then the march itself.
  !===================================================================!

  subroutine colouring(this, n, colours)

    class(gauss_seidel) , intent(in)  :: this
    integer             , intent(in)  :: n
    integer, allocatable, intent(out) :: colours(:)

    type(traversal)           :: levels
    class(field), allocatable :: image
    integer     , allocatable :: level(:)
    character(len=250)        :: message

    call this % sweep_order(colours)
    levels = traversal(TRAVERSAL_LEVEL)
    call levels % apply(this % coupling, output=image)
    call image % integer_vector(level)
    colours = ordered_colours(level, colours)

    if (size(colours) /= n) then
       write(message,'(a,i0,a,i0)') 'gauss_seidel: one colour is required per unknown; &
            &size(colours) = ', size(colours), ', n = ', n
       error stop trim(message)
    end if

  end subroutine colouring

  !===================================================================!
  ! Returns the entries stored: the block diagonal, one square block of
  ! the stated width per block of unknowns, and its factorised copy
  ! where the width is above one, and the sweep's response to each
  ! reaction with its product
  !===================================================================!

  pure integer(int64) function gauss_seidel_storage_entries(this, num_unknowns) result(entries)

    class(gauss_seidel), intent(in) :: this
    integer            , intent(in) :: num_unknowns

    entries = int(num_unknowns, int64) * int(max(this % block_width, 1), int64)
    if (this % block_width > 1) entries = 2_int64 * entries
    ! the response of a sweep to each reaction and its product
    if (allocated(this % unrelaxed)) entries = entries + 2_int64 * int(num_unknowns, int64) * size(this % unrelaxed)

  end function gauss_seidel_storage_entries

  !===================================================================!
  ! Solves A x = rhs by sweeps over the colours, and returns the norm
  ! of the residual achieved.
  !
  ! An explicit operator, a stencil, keeps the residual current by
  ! subtracting the product of the columns each colour class changes;
  ! any other operator recomputes it by a full product before each
  ! class after the first:
  !
  !   stencil:          r <- r - A(:, changed columns) dx(changed)
  !   other operators:  r <- rhs - A x
  !
  ! The diagonal is taken a block at a time: a block of width one is
  ! the number itself, and a wider one is factorised once for the
  ! operator. A reaction of an integral over the region is out of its
  ! block, and after each sweep the reactions are moved together along
  ! the sweep's responses so that their rows are met. Over several
  ! images every image takes the same branches. Each image subtracts
  ! its own increments at once. The increments of a run of colours are
  ! exchanged together, at a colour another part reads later and at
  ! the last colour (operation_exchange).
  !===================================================================!

  subroutine solve(this, rhs, x, achieved)

    class(gauss_seidel), intent(inout) :: this
    real(dp)           , intent(in)    :: rhs(:)
    real(dp)           , intent(inout) :: x(:)
    real(dp)           , intent(out)   :: achieved

    real(dp), allocatable                  :: d(:,:,:), r(:), block_solution(:), dx(:), pending(:)
    type(dense_factorisation), allocatable :: block(:)
    integer , allocatable                  :: colours(:), ordered(:), first(:), halo(:), halo_first(:)
    logical , allocatable                  :: active(:)
    integer                                :: it, b, w, nb, i, j, num_colours
    logical                                :: explicit, distributed, zero_start, formed
    character(len=250)                     :: message

    call this % record_event(linear_solves)

    ! An explicit operator keeps the residual current by the product of
    ! the columns each colour class changes; any other recomputes it by
    ! a full product before each class
    explicit = .false.
    select type (a => this % action)
    type is (stencil)
       explicit = .true.
    end select

    call this % initialize_residual_history()
    ! The residual at the zero state is the right-hand side itself
    zero_start = all(x == 0.0_dp)
    ! Over several images every image takes the same branch, the one
    ! that exchanges or the one that does not
    if (allocated(this % distribution)) zero_start = this % distribution % maximum(merge(0.0_dp, 1.0_dp, zero_start)) == 0.0_dp
    if (zero_start) then
       r = rhs
    else
       call this % imbalance(rhs, x, r)
    end if
    achieved = this % norm(r)
    if (this % terminated(achieved, 0)) return

    ! The diagonal, a block at a time: a block of width one is the
    ! number itself, and a wider one is factorised once for the operator
    w  = this % block_width
    nb = size(x) / w
    distributed = allocated(this % distribution)

    formed = .not. this % diagonal_valid
    if (formed) then

       call this % block_diagonal(d)

       ! The unknowns the blocks relax: all but the reactions of an
       ! integral over the region, each block meeting its other rows
       if (allocated(this % relaxed)) deallocate(this % relaxed)
       allocate(this % relaxed(size(x)), source=.true.)
       if (allocated(this % place)) deallocate(this % place)
       if (allocated(this % unrelaxed)) then
          this % place = this % unrelaxed
          if (distributed) then
             if (allocated(this % distribution % whole_index)) then
                this % place = [(findloc(this % distribution % whole_index, this % unrelaxed(j), dim=1), &
                     &           j = 1, size(this % unrelaxed))]
             end if
          end if
          do j = 1, size(this % place)
             if (this % place(j) > 0) this % relaxed(this % place(j)) = .false.
          end do
       end if

       if (w == 1) then
          do b = 1, nb
             if (abs(d(1, 1, b)) < tiny(1.0_dp)) d(1, 1, b) = huge(1.0_dp)
          end do
       else
          allocate(block(nb))
          do b = 1, nb
             ! A block of another image's is never relaxed here, and its
             ! rows are not in this image's part
             if (distributed) then
                if (.not. this % distribution % is_owned((b - 1) * w + 1)) cycle
             end if
             ! a reaction's row and column out of its block: the block
             ! solves its other rows for its other unknowns
             do i = 1, w
                if (this % relaxed((b - 1) * w + i)) cycle
                d(i, :, b) = 0.0_dp
                d(:, i, b) = 0.0_dp
                d(i, i, b) = 1.0_dp
             end do
             call this % record_event(factorisations)
             call block(b) % factorise(d(:, :, b), tiny(1.0_dp))
             if (block(b) % singular()) then
                write(message,'(a,i0,a,i0,a)') 'gauss_seidel: the diagonal block at position ', b, &
                     & ' of ', nb, ' is singular'
                error stop trim(message)
             end if
          end do
       end if

       ! Over several images, the colours of the whole blocks, the same on
       ! every image, restricted to this image's part
       if (distributed) then
          colours = this % distribution % block_colour
       else
          call this % colouring(nb, colours)
       end if

       ! The diagonal, its factorisation and the colouring are stored for
       ! the operator and read in place by every solve on it
       call move_alloc(d, this % stored_diagonal)
       if (allocated(this % stored_block)) deallocate(this % stored_block)
       if (allocated(block)) call move_alloc(block, this % stored_block)
       call move_alloc(colours, this % stored_colours)
       this % diagonal_valid = .true.

    end if
    num_colours = maxval(this % stored_colours)
    allocate(block_solution(w))
    ! Every image sweeps the colours of the whole
    if (distributed) num_colours = this % distribution % num_colours
    if (explicit) then
       allocate(dx(size(x)), source=0.0_dp)
       ! The columns this image changes, by colour: every column, or over
       ! several images the owned; the halo's columns by colour apart,
       ! subtracted once their increments are received
       allocate(active(size(x)), source=.true.)
       if (distributed) then
          active = this % distribution % is_owned
          call columns_by_colour(this % stored_colours, w, num_colours, .not. active, halo, halo_first)
          allocate(pending(size(x)), source=0.0_dp)
       end if
       call columns_by_colour(this % stored_colours, w, num_colours, active, ordered, first)
    end if

    ! The response of a sweep to each reaction and the complement on
    ! their rows, formed with the diagonal
    if (formed) call responses()

    do it = 1, this % max_iterations

       call sweep(rhs, x, r)
       if (.not. explicit) call this % imbalance(rhs, x, r)
       if (allocated(this % complement)) call reactions_moved(x, r)
       achieved = this % norm(r)
       if (this % terminated(achieved, it)) return

    end do

  contains

    !-----------------------------------------------------------------!
    ! One sweep over the colours from xs, rs updated after each colour
    !-----------------------------------------------------------------!

    subroutine sweep(right, xs, rs)

      real(dp)             , intent(in)    :: right(:)
      real(dp)             , intent(inout) :: xs(:)
      real(dp), allocatable, intent(inout) :: rs(:)

      integer :: col, since

      since = 1
      do col = 1, num_colours
         if (col > 1 .and. .not. explicit) then
            call this % imbalance(right, xs, rs)
         end if
         ! Every block of this colour, corrected by its diagonal
         do b = 1, nb
            if (this % stored_colours(b) /= col) cycle
            if (distributed) then
               if (.not. this % distribution % is_owned((b - 1) * w + 1)) cycle
            end if
            if (w == 1) then
               block_solution(1) = rs(b) / this % stored_diagonal(1, 1, b)
            else
               call this % stored_block(b) % substituted(rs((b - 1) * w + 1:b * w), block_solution, &
                    & transposed=.false.)
            end if
            do i = 1, w
               if (.not. this % relaxed((b - 1) * w + i)) block_solution(i) = 0.0_dp
               xs((b - 1) * w + i) = xs((b - 1) * w + i) + this % omega * block_solution(i)
               if (explicit) dx((b - 1) * w + i) = this % omega * block_solution(i)
            end do
         end do
         if (explicit) then
            ! This image's increments of this colour subtracted at once,
            ! and over several images stored until they are sent
            associate (columns => ordered(first(col):first(col + 1) - 1))
              call subtracted_columns(this, columns, dx, rs)
              if (distributed) pending(columns) = dx(columns)
              dx(columns) = 0.0_dp
            end associate
            if (distributed) then
               if (this % distribution % read_later(col) .or. col == num_colours) then
                  ! The owned increments of the colours since the last
                  ! exchange sent and the halo's received, subtracted
                  ! from the owned rows, and the other parts' increments
                  ! in the summed rows this part owns, in the same sum
                  call this % distribution % gather(pending, colours=[since, col], summed_into=rs, factor=-1.0_dp)
                  associate (received => halo(halo_first(since):halo_first(col + 1) - 1), &
                       &     sent     => ordered(first(since):first(col + 1) - 1))
                    call subtracted_columns(this, received, pending, rs)
                    pending(received) = 0.0_dp
                    pending(sent)     = 0.0_dp
                  end associate
                  since = col + 1
               end if
            end if
         end if
      end do

    end subroutine sweep

    !-----------------------------------------------------------------!
    ! The response of a sweep to each reaction, d_j = e_j - M^-1 A e_j,
    ! its product with the operator, and the complement on the
    ! reactions' rows, S(i, k) = (A d_k)(row of reaction i), factorised;
    ! no complement where there are no reactions or it is singular
    !-----------------------------------------------------------------!

    subroutine responses()

      real(dp), allocatable :: unit(:), unit_residual(:), product(:), zeros(:), whole(:,:)
      integer               :: k, nk

      if (allocated(this % complement)) deallocate(this % complement)
      if (allocated(this % response)) deallocate(this % response, this % response_product)
      if (.not. allocated(this % unrelaxed)) return
      nk = size(this % unrelaxed)
      if (nk == 0) return
      allocate(this % response(size(x), nk), this % response_product(size(x), nk), whole(nk, nk))
      allocate(zeros(size(x)), source=0.0_dp)
      do k = 1, nk
         allocate(unit(size(x)), source=0.0_dp)
         if (this % place(k) > 0) unit(this % place(k)) = 1.0_dp
         call this % imbalance(zeros, unit, unit_residual)
         call sweep(zeros, unit, unit_residual)
         call this % matvec(unit, product)
         this % response(:, k)         = unit
         this % response_product(:, k) = product
         deallocate(unit)
      end do
      ! each entry from the image that owns the reaction's row
      do k = 1, nk
         do j = 1, nk
            whole(j, k) = reaction_entry(this % response_product(:, k), j)
         end do
      end do
      allocate(this % complement)
      call this % record_event(factorisations)
      call this % complement % factorise(whole, tiny(1.0_dp))
      if (this % complement % singular()) deallocate(this % complement, this % response, this % response_product)

    end subroutine responses

    !-----------------------------------------------------------------!
    ! The reactions moved together along their responses so that their
    ! rows are met: x <- x + d S^-1 r(rows), r <- r - A d S^-1 r(rows)
    !-----------------------------------------------------------------!

    subroutine reactions_moved(xs, rs)

      real(dp)             , intent(inout) :: xs(:)
      real(dp), allocatable, intent(inout) :: rs(:)

      real(dp), allocatable :: gap(:), step(:)
      integer               :: k, nk

      nk = size(this % unrelaxed)
      allocate(gap(nk), step(nk))
      do k = 1, nk
         gap(k) = reaction_entry(rs, k)
      end do
      call this % complement % substituted(gap, step, transposed=.false.)
      xs = xs + matmul(this % response, step)
      if (distributed) then
         associate (own => this % distribution % owned)
           rs(own) = rs(own) - matmul(this % response_product(own, :), step)
         end associate
      else
         rs = rs - matmul(this % response_product, step)
      end if

    end subroutine reactions_moved

    !-----------------------------------------------------------------!
    ! The entry of v at the row of reaction k, over several images from
    ! the image that owns it, a sum every image takes
    !-----------------------------------------------------------------!

    real(dp) function reaction_entry(v, k) result(entry)

      real(dp), intent(in) :: v(:)
      integer , intent(in) :: k

      entry = 0.0_dp
      if (this % place(k) > 0) entry = v(this % place(k))
      if (distributed) then
         if (this % place(k) > 0) then
            if (.not. this % distribution % is_owned(this % place(k))) entry = 0.0_dp
         end if
         entry = this % distribution % total(entry)
      end if

    end function reaction_entry

  end subroutine solve

  !===================================================================!
  ! Returns the active unknowns ordered by the colour of their block:
  ! those of colour col are ordered(first(col):first(col+1)-1),
  !
  !   colour       1               2               3
  !   ordered      [ . . . . ]     [ . . . ]       [ . . ]
  !                ^first(1)       ^first(2)       ^first(3)
  !===================================================================!

  pure subroutine columns_by_colour(colours, w, num_colours, active, ordered, first)

    integer             , intent(in)  :: colours(:), w, num_colours
    logical             , intent(in)  :: active(:)
    integer, allocatable, intent(out) :: ordered(:), first(:)

    integer :: j

    ! A column that is not active has key zero and belongs to no colour
    call group_by_key(num_colours, merge([(colours((j - 1) / w + 1), j = 1, size(active))], 0, active), &
         & [(j, j = 1, size(active))], first, ordered)

  end subroutine columns_by_colour

  !===================================================================!
  ! Subtracts from r the product of the explicit operator's columns
  ! with the increments: r = r - A(:, columns) dx(columns)
  !===================================================================!

  subroutine subtracted_columns(this, columns, dx, r)

    class(gauss_seidel), intent(in)    :: this
    integer            , intent(in)    :: columns(:)
    real(dp)           , intent(in)    :: dx(:)
    real(dp)           , intent(inout) :: r(:)

    select type (a => this % action)
    type is (stencil)
       call a % column_product(columns, dx, r, factor=-1.0_dp)
    end select

  end subroutine subtracted_columns

  !===================================================================!
  ! Creates a Gauss-Seidel iteration stated by the sweeps it takes; its
  ! blocks are those of the system it is paired with
  ! (operation_minimization)
  !===================================================================!

  function gauss_seidel_of(sweeps) result(this)
    integer, intent(in) :: sweeps
    type(gauss_seidel)  :: this
    this % max_iterations = sweeps
  end function gauss_seidel_of

end module operation_gauss_seidel
