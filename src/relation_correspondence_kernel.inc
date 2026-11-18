!=====================================================================!
! The transfer along a correspondence, written once for any algebra of
! values: a sum of values, and the product of a weight with a value.
! Included by the correspondence's module once an algebra, with the
! names and types set:
!
!      KERNEL_VALUE        the type of a value, real(dp) or a jet
!      KERNEL_ZERO(x)      the zero of the algebra, of the shape of x
!      KERNEL_DECOMPOSE    the name of the disassembly
!      KERNEL_ASSEMBLE     the name of the assembly
!
! Both read the pairs fibre by fibre, through the index built once, and
! write into the caller's storage: nothing is allocated, and a section
! is a target. The width of a value, its components, is the length of
! the values read over their members, or of the values written when
! nothing is read.
!
! The disassembly reads a target that is a copy of a share's member
! from the halo, the owners' values that arrived, when the halo and
! each target's slot in it are given: halo((slot(t) - 1) nc + j) in
! place of target_values((t - 1) nc + j), slot(t) zero for an owned
! target.
!=====================================================================!

  !===================================================================!
  ! Disassembles the targets' values onto the sources: each source the
  ! sum over its pairs of its target's value, copied (intensive) or
  ! split (extensive), equally unless the proportions are given; added
  ! to the sources' values when adding; a copy's value read from the
  ! halo when it is given
  !===================================================================!

  pure subroutine KERNEL_DECOMPOSE(this, extensive, target_values, source_values, proportions, adding, halo, slot)

    class(correspondence), intent(in)           :: this
    logical              , intent(in)           :: extensive
    KERNEL_VALUE         , intent(in)           :: target_values(:)
    KERNEL_VALUE         , intent(inout)        :: source_values(:)
    real(dp)             , intent(in), optional :: proportions(:)
    logical              , intent(in), optional :: adding
    KERNEL_VALUE         , intent(in), optional :: halo(:)
    integer              , intent(in), optional :: slot(:)

    real(dp) :: weight
    logical  :: adds, remote
    integer  :: nc, t, k, s, p, m, j, lo, hi

    nc = width_of(size(target_values), this % targets, size(source_values), this % sources)
    if (present(proportions)) then
       if (size(proportions) /= this % count()) error stop 'correspondence: one proportion a pair'
    end if
    adds = .false.
    if (present(adding)) adds = adding

    ! The sources start from zero unless the transfer adds to them
    if (.not. adds .and. size(target_values) > 0) then
       do s = 1, this % sources * nc
          source_values(s) = KERNEL_ZERO(target_values(1))
       end do
    end if

    ! Each target's value to the sources of its fibre, a copy's from
    ! the halo; copied whole, or split by its proportion or equally
    do t = 1, this % targets
       m      = this % pair_start(t + 1) - this % pair_start(t)
       remote = .false.
       if (present(slot)) remote = slot(t) > 0
       if (remote) then
          hi = (slot(t) - 1) * nc
       else
          hi = (t - 1) * nc
       end if
       do k = this % pair_start(t), this % pair_start(t + 1) - 1
          s  = this % source_order(k)
          p  = this % pair_order(k)
          lo = (s - 1) * nc
          if (.not. extensive) then
             weight = 1.0_dp
          else if (present(proportions)) then
             weight = proportions(p)
          else
             weight = 1.0_dp / real(m, dp)
          end if
          do j = 1, nc
             if (remote) then
                source_values(lo + j) = source_values(lo + j) + weight * halo(hi + j)
             else
                source_values(lo + j) = source_values(lo + j) + weight * target_values(hi + j)
             end if
          end do
       end do
    end do

  end subroutine KERNEL_DECOMPOSE

  !===================================================================!
  ! Assembles the sources' values onto their targets, fibre by fibre:
  ! the weighted mean (intensive) or the sum (extensive); a target with
  ! no pair assembles to zero; added to the targets' values when
  ! adding, y <- y + S x. Each sum starts from its first term.
  !===================================================================!

  pure subroutine KERNEL_ASSEMBLE(this, intensive, source_values, target_values, proportions, adding)

    class(correspondence), intent(in)           :: this
    logical              , intent(in)           :: intensive
    KERNEL_VALUE         , intent(in)           :: source_values(:)
    KERNEL_VALUE         , intent(inout)        :: target_values(:)
    real(dp)             , intent(in), optional :: proportions(:)
    logical              , intent(in), optional :: adding

    KERNEL_VALUE :: total, term
    logical      :: adds, weighted, first
    integer      :: nc, t, k, s, p, m, j, lo, hi

    nc = width_of(size(source_values), this % sources, size(target_values), this % targets)
    if (present(proportions)) then
       if (size(proportions) /= this % count()) error stop 'correspondence: one proportion a pair'
    end if
    adds     = .false.
    if (present(adding)) adds = adding
    weighted = intensive .and. present(proportions)

    do t = 1, this % targets
       m  = this % pair_start(t + 1) - this % pair_start(t)
       hi = (t - 1) * nc
       do j = 1, nc
          if (m == 0) then
             if (.not. adds) target_values(hi + j) = KERNEL_ZERO(target_values(hi + j))
             cycle
          end if
          first = .true.
          do k = this % pair_start(t), this % pair_start(t + 1) - 1
             s  = this % source_order(k)
             p  = this % pair_order(k)
             lo = (s - 1) * nc
             if (weighted) then
                ! a pair of proportion zero, a copy its target does not
                ! count, is skipped and never multiplied
                if (proportions(p) == 0.0_dp) cycle
                term = proportions(p) * source_values(lo + j)
             else
                term = source_values(lo + j)
             end if
             if (first) then
                total = term
                first = .false.
             else
                total = total + term
             end if
          end do
          if (first) total = KERNEL_ZERO(source_values(1))
          if (intensive .and. .not. present(proportions)) total = (1.0_dp / real(m, dp)) * total
          if (adds) then
             target_values(hi + j) = target_values(hi + j) + total
          else
             target_values(hi + j) = total
          end if
       end do
    end do

  end subroutine KERNEL_ASSEMBLE
