!=====================================================================!
! Module that states the join of discretizations: one discretization
! whose parts are discretizations, each on the points of a manifold of
! its own, at the instants and on the chain of blocks of the others.
!
!      part 1 on B_1 ---+
!      part 2 on B_2 ---+--->  the join: block b is the rows of block b
!      part 3 on B_3 ---+      of every part, on one set of unknowns
!
! A join is a discretization, so that a join of joins is one again.
!
! The join reads each part in two ways, and in no other. It reads the
! part's image (operation_discretization): its points, its conditions
! and the points it shares with a neighbour. It reads the part's march
! through the bindings the minimand defers (operation_minimization):
! the state the part begins, the rows of its block, its right sides
! and its solution. How a part forms these is not read here.
!
! Stated here are the state of a join's march, the maps of each part's
! unknowns into the join's, the rows of a block of the join, the right
! sides of its expansions and of its adjoint, what each part receives
! of the join's multipliers, the join's solution on the whole of a
! partition, and its objective, the sum of its parts'.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_join

  use util_precision                    , only : dp
  use field_stored                      , only : typed_field_domain
  use operation_expression              , only : multiplier
  use operation_expression              , only : paired
  use operation_expression              , only : operator(+), operator(-), operator(*), unknown
  use util_derivative_terms             , only : value
  use util_derivative_terms             , only : operator(*)
  use operation_field                   , only : continuous_field, discrete_field
  use operation_field                   , only : operator(+), union_shares, union_at, points_matched, discrete_support
  use operation_manifold                , only : discrete_manifold, points
  use operation_expansion               , only : expansion
  use operation_minimization            , only : march_state
  use operation_residual_operator       , only : chain_block
  use operation_residual_operator       , only : joined_rows, part_map
  use relation_correspondence           , only : many_to_one, identity
  use operation_discretization          , only : discretization, chain_state

  implicit none

  private
  public :: joined_discretization, joined_state, design_at_points

  !-------------------------------------------------------------------!
  ! Type that models the state of the march of a join: the state of
  ! each part and, at the block in hand, each part's rows and the map
  ! of its unknowns into the join's
  !-------------------------------------------------------------------!

  type, extends(march_state) :: joined_state
     type(chain_state), allocatable :: part(:)
     type(chain_block), allocatable :: block(:)
     type(part_map)   , allocatable :: maps(:)
     ! the correspondence of each part's unknowns to the join's
     type(many_to_one), allocatable :: unknowns_joined(:)
  end type joined_state

  !-------------------------------------------------------------------!
  ! Type that models the discretization on one manifold or joined of
  ! parts on several. With parts, block b of the discretization is the
  ! rows of every part's block b on one set of unknowns (joined_rows),
  ! and each binding states one reading of the join by the same reading
  ! of its parts: its state by their states, its rows by their rows,
  ! its solution by their solutions. Without parts no binding stated
  ! here is called.
  !
  !      part 1 on B_1 ---+
  !      part 2 on B_2 ---+--->  block b of the join: the rows of block b
  !      part 3 on B_3 ---+      of every part, on one set of unknowns
  !-------------------------------------------------------------------!

  type, abstract, extends(discretization) :: joined_discretization

   contains

     ! What an iteration on the design reads of a join: that its parts
     ! agree, and its objective, the sum of its parts'
     procedure, non_overridable :: joined_objective
     procedure, non_overridable :: joined_checked

     ! What the march reads of a join: the state it begins, the rows of
     ! a block of its parts on one set of unknowns, its right sides,
     ! what each part receives of its multipliers, and its solution
     procedure, non_overridable :: joined_begun
     procedure, non_overridable :: joined_block_system
     procedure, non_overridable :: declaration_of
     procedure, non_overridable :: joined_written
     procedure, non_overridable :: joined_expansion_side
     procedure, non_overridable :: joined_solved
     procedure, non_overridable :: joined_adjoint_begun
     procedure, non_overridable :: joined_adjoint_side
     procedure, non_overridable :: joined_adjoint_received
     procedure, non_overridable :: joined_adjoint_placed
     procedure, non_overridable :: joined_adjoint_solution
     procedure, non_overridable :: joined_solution

     ! The maps of the parts' unknowns into the join's, and the share
     ! of each piece of a union over the parts
     procedure, private, non_overridable :: joined_maps
     procedure, private, non_overridable :: neighbour_of
     procedure, private, non_overridable :: shares_of_unions
  end type joined_discretization

contains

  !===================================================================!
  ! Checks the parts of a join and sets what they share: each part at
  ! the instants and on the chain of blocks of the first, the families
  ! of its blocks the first's, with the first's design and expansion,
  ! its equations paired with their multipliers where the first's are,
  ! its march continued where the first's is, and each of its pullbacks
  ! of an unknown which another part declares
  !===================================================================!

  subroutine joined_checked(this)

    class(joined_discretization), intent(inout) :: this

    integer :: p, k, b, d, f, q, g, first, last, depth, first_1, last_1, depth_1

    ! the identity onto a member every image names alike, made by every
    ! image at this one point
    this % over_images = identity(1, everywhere=.true.)
    select type (parts => this % parts)
    class is (joined_discretization)
       do p = 2, size(parts)
          if (parts(p) % points % num_instants() /= parts(1) % points % num_instants()) then
             error stop 'operation_lagrangian: the parts of a join are at the instants of one time'
          end if
          if (any([(parts(p) % points % instant(k) /= parts(1) % points % instant(k), &
               & k = 1, parts(1) % points % num_instants())])) then
             error stop 'operation_lagrangian: the parts of a join are at the instants of one time'
          end if
          if ((parts(p) % with_chain .neqv. parts(1) % with_chain) .or. &
               & parts(p) % num_blocks() /= parts(1) % num_blocks()) then
             error stop 'operation_lagrangian: the parts of a join march on one chain of blocks'
          end if
          if (parts(1) % with_chain) then
             do b = 1, parts(1) % schemes % num_blocks()
                call parts(1) % block_extent(b, first_1, last_1, depth_1)
                call parts(p) % block_extent(b, first, last, depth)
                if (first /= first_1 .or. last /= last_1 .or. depth /= depth_1 .or. &
                     & parts(p) % schemes % scheme(b) % name() /= parts(1) % schemes % scheme(b) % name()) then
                   error stop 'operation_lagrangian: the parts of a join march on one chain of blocks'
                end if
             end do
          end if
          associate (e => parts(p) % points % expansion, e_1 => parts(1) % points % expansion)
            if (e % num_designs() /= e_1 % num_designs() .or. e % order /= e_1 % order .or. &
                 & e % num_expansions() /= e_1 % num_expansions() .or. e % num_columns() /= e_1 % num_columns()) then
               error stop 'operation_lagrangian: the parts of a join read one design and expand along it alike'
            end if
            if (any(e % values() /= e_1 % values())) then
               error stop 'operation_lagrangian: the parts of a join read one design and expand along it alike'
            end if
            do d = 1, e % num_expansions()
               if (any(e % seed(d) /= e_1 % seed(d))) then
                  error stop 'operation_lagrangian: the parts of a join read one design and expand along it alike'
               end if
            end do
          end associate
          if (parts(p) % with_adjoint .neqv. parts(1) % with_adjoint) then
             error stop 'operation_lagrangian: the parts of a join pair their equations with their multipliers alike'
          end if
          if (parts(p) % continued .neqv. parts(1) % continued .or. parts(p) % start /= parts(1) % start .or. &
               & parts(p) % start_of_space /= parts(1) % start_of_space) then
             error stop 'operation_lagrangian: the parts of a join continue their march alike'
          end if
       end do
       do p = 1, size(parts)
          if (.not. allocated(parts(p) % manifold % pulled_back)) cycle
          do f = 1, parts(p) % manifold % num_unknowns
             if (parts(p) % manifold % pulled_back(f)) call this % declaration_of(p, f, q, g)
          end do
       end do
       this % with_adjoint = parts(1) % with_adjoint
       this % continued      = parts(1) % continued
       this % start          = parts(1) % start
       this % start_of_space = parts(1) % start_of_space
       this % with_chain     = parts(1) % with_chain
       this % formed       = all(parts % formed)
    end select

  end subroutine joined_checked

  !===================================================================!
  ! Returns the objective of a join at the solutions of its parts: the
  ! sum of its parts' objectives, the pieces of one union (united)
  ! their union's value (union_at), counted once
  !===================================================================!

  real(dp) function joined_objective(this, solutions) result(total)

    class(joined_discretization), intent(in) :: this
    type(discrete_field)        , intent(in) :: solutions(:)

    type(continuous_field), allocatable :: pieces(:), union(:)
    type(discrete_field)                :: functional
    logical               , allocatable :: counted(:), of_union(:)
    integer                             :: p, n, i, k

    total = 0.0_dp
    ! the parts' objectives that are no piece of a union, summed, and
    ! the count of the pieces
    n = 0
    do p = 1, size(this % parts)
       select type (one => this % parts(p))
       class is (joined_discretization)
          if (.not. allocated(one % objective)) cycle
          if (one % objective % declaration % declared()) then
             n = n + 1
             cycle
          end if
          functional = one % objective % at(solutions(p))
          total      = total + functional % value(1, 1)
       end select
    end do
    if (n == 0) return
    ! the pieces, and each union's value once
    allocate(pieces(n), counted(n), of_union(n))
    n = 0
    do p = 1, size(this % parts)
       select type (one => this % parts(p))
       class is (joined_discretization)
          if (.not. allocated(one % objective)) cycle
          if (.not. one % objective % declaration % declared()) cycle
          n = n + 1
          pieces(n) = one % objective
       end select
    end do
    counted = .false.
    do i = 1, n
       if (counted(i)) cycle
       of_union = .false.
       do k = i, n
          if (pieces(k) % declaration % matches(pieces(i) % declaration)) of_union(k) = .true.
       end do
       counted = counted .or. of_union
       union   = pack(pieces, of_union)
       functional = union_at(union, solutions)
       total      = total + functional % value(1, 1)
    end do

  end function joined_objective

  !===================================================================!
  ! The minimand of a join, each binding read on the parts. The state:
  ! every part's from its estimate. Block b: the rows of every part's
  ! block b on the join's unknowns (joined_rows), its estimate and its
  ! design the parts' in their order. A column: written into each
  ! part's state through the map of its unknowns. The right side of an
  ! expansion: each part's at its added rows, summed into the join's
  ! rows. The right side of the adjoint: each part's at every one of
  ! its unknowns, summed into the join's unknown. The multipliers of a
  ! part: the join's at its added rows, zero at the others. All of it
  ! follows from the Lagrangian of the join,
  !
  !      L_J = sum_p sum_{i added} lambda_J(joined_p(i)) r_p(i),
  !      x_p = x_J(joined_p),    lambda_p(i) = lambda_J(joined_p(i))
  !                                            where added_p(i), else 0
  !===================================================================!

  recursive subroutine joined_begun(this, estimates, state)

    class(joined_discretization)   , intent(in)  :: this
    type(discrete_field)           , intent(in)  :: estimates(:)
    class(march_state), allocatable, intent(out) :: state

    type(joined_state), allocatable :: march
    class(march_state), allocatable :: one
    integer                         :: p

    if (size(estimates) /= size(this % parts)) then
       error stop 'operation_lagrangian: a join reads one estimate on the manifold of each of its parts'
    end if
    do p = 1, size(estimates)
       if (allocated(estimates(p) % node_value)) error stop 'operation_lagrangian: a join begins its parts &
            &from their estimates'' values at the points alone, not from values at their nodes'
    end do
    allocate(march)
    allocate(march % part(size(this % parts)), march % block(size(this % parts)))
    do p = 1, size(this % parts)
       call this % parts(p) % begun(estimates(p:p), one)
       select type (one)
       type is (chain_state)
          march % part(p) = one
       class default
          error stop 'operation_lagrangian: the part of a join marches on a chain of its own'
       end select
    end do
    call move_alloc(march, state)

  end subroutine joined_begun

  recursive subroutine joined_block_system(this, b, state, reversed, blk)

    class(joined_discretization), intent(in)    :: this
    integer                     , intent(in)    :: b
    class(march_state)          , intent(inout) :: state
    logical                     , intent(in)    :: reversed
    type(chain_block)           , intent(out)   :: blk

    type(typed_field_domain)             :: designs
    real(dp)               , allocatable :: nu(:)
    integer                              :: p, unknowns, width

    select type (state)
    type is (joined_state)
       allocate(nu(0))
       do p = 1, size(this % parts)
          call this % parts(p) % block_system(b, state % part(p), reversed, state % block(p))
          select type (part => this % parts(p))
          class is (joined_discretization)
             associate (rows => state % block(p) % rows)
               nu = [nu, design_at_points(part % points % expansion % values(), rows % designs, size(rows % at))]
             end associate
          end select
       end do
       call this % joined_maps(state % block, state % maps, unknowns, width)
       blk % rows   = joined_rows(state % block % rows, state % maps, unknowns, width)
       designs      = blk % rows % design_fields()
       blk % design = designs % design(nu)
       ! the map of each part's unknowns into the join's, read as pairs
       if (.not. allocated(state % unknowns_joined)) allocate(state % unknowns_joined(size(this % parts)))
       do p = 1, size(this % parts)
          state % unknowns_joined(p) = many_to_one(of=state % maps(p) % joined, from=size(state % maps(p) % joined), &
               & to=unknowns)
       end do
       ! the estimate of each unknown, that of the part whose own it is
       allocate(blk % q(unknowns), source=0.0_dp)
       do p = 1, size(this % parts)
          blk % q = blk % q + state % unknowns_joined(p) % average(state % block(p) % q, &
               & merge(1.0_dp, 0.0_dp, state % maps(p) % own))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_block_system

  !===================================================================!
  ! Returns the maps of the unknowns of the parts' rows of a block into
  ! the join's, each row added. The join's unknowns are numbered moment
  ! by moment: at each moment of the block, each part's own unknowns of
  ! that moment after those of the parts before it, so that the
  ! unknowns of one moment are contiguous, width of them where every
  ! moment has as many, and width zero otherwise (moment_width).
  ! A pullback, the unknown of another part read on the part's
  ! manifold, is that unknown at the first point of each moment,
  ! component by component and at every order along time, and its row
  ! there is added into the unknown's row where both are rows of the
  ! laws; at the other points, and in the other coefficients of the
  ! basis, it is the part's own, tied by the part's rows to the first
  ! point. A pullback of a field of space is that unknown at the other
  ! part's points on the face it is across, at every order along time,
  ! and its rows there, its law's and those a condition prescribes,
  ! each tested against the basis, are added into the unknown's rows,
  ! each part's by its share of the point's measure (part_map), where
  ! neither part fixes the row's value: the field continuous across the
  ! face, and its flux balanced there.
  !
  !      x_p(i)             = x_J(joined(i))
  !      r_J(joined(i))    += w(i) r_p(i)     where added(i)
  !
  ! Invalid input: parts whose blocks are of different counts of
  ! moments, or whose unknowns are not stored moment by moment; a row
  ! at a point a face shares that one part fixes or prescribes and the
  ! other does not.
  !===================================================================!

  subroutine joined_maps(this, blocks, maps, unknowns, width)

    class(joined_discretization), intent(in)  :: this
    type(chain_block)           , intent(in)  :: blocks(:)
    type(part_map) , allocatable, intent(out) :: maps(:)
    integer                     , intent(out) :: unknowns, width

    integer , allocatable :: first(:), owner(:), joined(:), counted(:), here(:), there(:)
    logical , allocatable :: law(:), sharing(:), across(:), fixed(:), prescribed(:)
    real(dp), allocatable :: share(:), total(:)
    integer               :: n, p, q, f, g, m, a, i, j, s, moments, lower, upper

    n = size(blocks)
    allocate(maps(n), first(n + 1), sharing(n))
    first(1) = 0
    do p = 1, n
       first(p + 1) = first(p) + size(blocks(p) % q)
    end do
    ! the slot of the unknown each pullback is, the parts' slots one
    ! after another; zero for a part's own unknown. Across a face, the
    ! slot's share of its point, the point's measure in its own part
    allocate(owner(first(n + 1)), source=0)
    allocate(across(first(n + 1)), source=.false.)
    allocate(share(first(n + 1)), source=0.0_dp)
    sharing = .false.
    select type (parts => this % parts)
    class is (joined_discretization)
       do p = 1, n
          if (.not. allocated(parts(p) % manifold % pulled_back)) cycle
          do f = 1, parts(p) % manifold % num_unknowns
             if (.not. parts(p) % manifold % pulled_back(f)) cycle
             if (parts(p) % manifold % across_face(f)) then
                call this % neighbour_of(p, f, q, g)
                call parts(p) % points_shared(f, parts(q), here, there)
                do m = 1, size(blocks(p) % rows % at) / blocks(p) % num_cells
                   do j = 1, size(here)
                      do a = 0, parts(p) % rule % degree_of_field(f)
                         s = first(p) + blocks(p) % tuple_at(m, here(j)) + parts(p) % rule % offset_of_field(f) + a + 1
                         owner(s) = first(q) + blocks(q) % tuple_at(m, there(j)) + parts(q) % rule % offset_of_field(g) &
                              & + a + 1
                         across(s)       = .true.
                         share(s)        = parts(p) % points % volume(here(j))
                         share(owner(s)) = parts(q) % points % volume(there(j))
                      end do
                   end do
                end do
                cycle
             end if
             call this % declaration_of(p, f, q, g)
             do m = 1, size(blocks(p) % rows % at) / blocks(p) % num_cells
                do a = 0, parts(p) % rule % degree_of_field(f)
                   owner(first(p) + blocks(p) % tuple_at(m, 1) + parts(p) % rule % offset_of_field(f) + a + 1) = &
                        & first(q) + blocks(q) % tuple_at(m, 1) + parts(q) % rule % offset_of_field(g) + a + 1
                end do
             end do
             sharing(p) = .true.
             sharing(q) = .true.
          end do
       end do
    end select
    ! the rows of the laws of the parts that share an unknown
    allocate(law(first(n + 1)), source=.true.)
    do p = 1, n
       if (sharing(p)) law(first(p) + 1:first(p + 1)) = blocks(p) % rows % law_rows()
    end do
    ! the fixed rows, a value each, and the prescribed rows, a
    ! condition's own tested rows, which every part that meets at a
    ! point of a face states there or none does: a fixed row is the
    ! owner's alone, the value of both, and a prescribed row, as the
    ! law's, the sum of the parts' tested rows by their shares
    allocate(fixed(first(n + 1)), prescribed(first(n + 1)), source=.false.)
    do p = 1, n
       fixed(first(p) + blocks(p) % rows % fixed_unknowns()) = .true.
       prescribed(first(p) + 1:first(p + 1)) = blocks(p) % rows % fixed_indicator()
    end do
    prescribed = prescribed .and. .not. fixed
    do s = 1, first(n + 1)
       if (.not. across(s)) cycle
       if ((fixed(s) .neqv. fixed(owner(s))) .or. (prescribed(s) .neqv. prescribed(owner(s)))) then
          error stop 'operation_lagrangian: a row at a point of a face two parts share is fixed or prescribed by &
               &both parts or by neither'
       end if
    end do
    ! the measure of each point a face shares, the shares of the parts
    ! that add their rows there
    total = share
    do s = 1, first(n + 1)
       if (across(s) .and. .not. fixed(s)) total(owner(s)) = total(owner(s)) + share(s)
    end do
    ! the join's unknowns, moment by moment and, at each moment, the
    ! parts' own in order; the slots of a part's moment m lie after the
    ! offset of its tuple at the first cell and up to that of moment
    ! m + 1, the last moment up to the last slot
    moments = size(blocks(1) % rows % at) / blocks(1) % num_cells
    allocate(joined(first(n + 1)), counted(moments), source=0)
    unknowns = 0
    do m = 1, moments
       do p = 1, n
          if (size(blocks(p) % rows % at) / blocks(p) % num_cells /= moments) then
             error stop 'operation_lagrangian: the parts of a join share the moments of each block'
          end if
          lower = 0
          if (m > 1) lower = blocks(p) % tuple_at(m, 1)
          upper = size(blocks(p) % q)
          if (m < moments) upper = blocks(p) % tuple_at(m + 1, 1)
          if (upper < lower) error stop 'operation_lagrangian: a part of a join stores its unknowns moment by moment'
          do s = first(p) + lower + 1, first(p) + upper
             if (owner(s) > 0) cycle
             unknowns   = unknowns + 1
             joined(s)  = unknowns
             counted(m) = counted(m) + 1
          end do
       end do
    end do
    if (any(joined == 0 .and. owner == 0)) then
       error stop 'operation_lagrangian: a part of a join stores its unknowns moment by moment'
    end if
    width = 0
    if (moments > 0) then
       if (all(counted == counted(1))) width = counted(1)
    end if
    do p = 1, n
       allocate(maps(p) % joined(first(p + 1) - first(p)), maps(p) % added(first(p + 1) - first(p)), &
            & maps(p) % own(first(p + 1) - first(p)))
       allocate(maps(p) % weight(first(p + 1) - first(p)), source=1.0_dp)
       do i = 1, first(p + 1) - first(p)
          s = first(p) + i
          maps(p) % own(i) = owner(s) == 0
          if (owner(s) == 0) then
             maps(p) % joined(i) = joined(s)
             maps(p) % added(i)  = .true.
             if (share(s) > 0.0_dp) maps(p) % weight(i) = share(s) / total(s)
          else if (across(s)) then
             maps(p) % joined(i) = joined(owner(s))
             maps(p) % added(i)  = .not. fixed(s)
             if (.not. fixed(s)) maps(p) % weight(i) = share(s) / total(owner(s))
          else
             maps(p) % joined(i) = joined(owner(s))
             maps(p) % added(i)  = law(s) .and. law(owner(s))
          end if
       end do
    end do

  end subroutine joined_maps

  !===================================================================!
  ! Returns the part q of a join and its unknown g which the pullback f
  ! of the part p pulls back: the unknown of q of f's declaration that
  ! is no pullback, at f's place among the components of that
  ! declaration.
  ! Invalid input: a pullback of an unknown which no other part
  ! declares, of another count of components than the unknown's, or
  ! read at an order along time which the unknown does not store.
  !===================================================================!

  subroutine declaration_of(this, p, f, q, g)

    class(joined_discretization), intent(in)  :: this
    integer                     , intent(in)  :: p, f
    integer                     , intent(out) :: q, g

    integer :: k, first_p, count_p, first_q, count_q

    select type (parts => this % parts)
    class is (joined_discretization)
       associate (mp => parts(p) % manifold)
         first_p = 0
         count_p = 0
         do k = 1, mp % num_unknowns
            if (.not. mp % unknown_token(k) % matches(mp % unknown_token(f))) cycle
            if (first_p == 0) first_p = k
            count_p = count_p + 1
         end do
         do q = 1, size(parts)
            if (q == p .or. .not. allocated(parts(q) % manifold % pulled_back)) cycle
            first_q = 0
            count_q = 0
            do k = 1, parts(q) % manifold % num_unknowns
               if (parts(q) % manifold % pulled_back(k)) cycle
               if (.not. parts(q) % manifold % unknown_token(k) % matches(mp % unknown_token(f))) cycle
               if (first_q == 0) first_q = k
               count_q = count_q + 1
            end do
            if (first_q == 0) cycle
            if (count_q /= count_p) then
               error stop 'operation_lagrangian: a pullback has the components of the unknown it pulls back'
            end if
            g = first_q + f - first_p
            if (parts(p) % rule % degree_of_field(f) > parts(q) % rule % degree_of_field(g)) then
               error stop 'operation_lagrangian: a pullback is read at the orders along time which the unknown it &
                    &pulls back stores'
            end if
            return
         end do
       end associate
    end select
    error stop 'operation_lagrangian: a pullback is of an unknown which another part of the join declares'

  end subroutine declaration_of

  !===================================================================!
  ! Returns the part q of a join that the pullback f of part p, a field
  ! of space, meets across its face, and the place g in q of the
  ! unknown of the same declaration: the part that has such an unknown,
  ! its own or a pullback itself, and a point at each point of the
  ! face, so that each cut of a partition joins the two parts it
  ! divides.
  ! Invalid input: a pullback of another count of components than the
  ! unknown's, read at an order along time that q does not store, or a
  ! face that no other part meets.
  !===================================================================!

  subroutine neighbour_of(this, p, f, q, g)

    class(joined_discretization), intent(in)  :: this
    integer                     , intent(in)  :: p, f
    integer                     , intent(out) :: q, g

    integer, allocatable :: here(:), there(:)
    logical, allocatable :: same_p(:), same_q(:)
    logical              :: met
    integer              :: k

    select type (parts => this % parts)
    class is (joined_discretization)
       associate (mp => parts(p) % manifold)
         same_p = [(mp % unknown_token(k) % matches(mp % unknown_token(f)), k = 1, mp % num_unknowns)]
         do q = 1, size(parts)
            if (q == p) cycle
            associate (mq => parts(q) % manifold)
              same_q = [(mq % unknown_token(k) % matches(mp % unknown_token(f)), k = 1, mq % num_unknowns)]
            end associate
            if (.not. any(same_q)) cycle
            call parts(p) % points_shared(f, parts(q), here, there, met)
            if (.not. met) cycle
            if (count(same_q) /= count(same_p)) then
               error stop 'operation_lagrangian: a pullback has the components of the unknown it pulls back'
            end if
            g = findloc(same_q, .true., 1) + f - findloc(same_p, .true., 1)
            if (parts(p) % rule % degree_of_field(f) > parts(q) % rule % degree_of_field(g)) then
               error stop 'operation_lagrangian: a pullback is read at the orders along time which the unknown it &
                    &pulls back stores'
            end if
            return
         end do
       end associate
    end select
    error stop 'operation_lagrangian: a pullback across a face meets another part of the join at each point of &
         &the face'

  end subroutine neighbour_of

  recursive subroutine joined_written(this, x, column, state)

    class(joined_discretization), intent(in)    :: this
    real(dp)                    , intent(in)    :: x(:)
    integer                     , intent(in)    :: column
    class(march_state)          , intent(inout) :: state

    real(dp), allocatable :: x_p(:)
    integer               :: p

    select type (state)
    type is (joined_state)
       do p = 1, size(this % parts)
          x_p = state % unknowns_joined(p) % copy(x)
          ! the part's rows at the solution, which its right sides read
          if (column == 0) state % block(p) % q = x_p
          call this % parts(p) % written(state % block(p), x_p, column, state % part(p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_written

  recursive subroutine joined_expansion_side(this, blk, d, m, state, rhs)

    class(joined_discretization), intent(in)    :: this
    type(chain_block)           , intent(in)    :: blk
    integer                     , intent(in)    :: d, m
    class(march_state)          , intent(inout) :: state
    real(dp)  , allocatable     , intent(out)   :: rhs(:)

    real(dp), allocatable :: side(:)
    integer               :: p

    select type (state)
    type is (joined_state)
       allocate(rhs(size(blk % q)), source=0.0_dp)
       do p = 1, size(this % parts)
          call this % parts(p) % expansion_right_side(state % block(p), d, m, state % part(p), side)
          rhs = rhs + state % unknowns_joined(p) % average(side, &
               & merge(state % maps(p) % weight, 0.0_dp, state % maps(p) % added))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_expansion_side

  recursive subroutine joined_solved(this, state, solutions)

    class(joined_discretization), intent(in)    :: this
    class(march_state)          , intent(inout) :: state
    type(discrete_field)        , intent(out)   :: solutions(:)

    integer :: p

    if (size(solutions) /= size(this % parts)) then
       error stop 'operation_lagrangian: a join forms one solution on the manifold of each of its parts'
    end if
    select type (state)
    type is (joined_state)
       do p = 1, size(this % parts)
          call this % parts(p) % march_solution(state % part(p), solutions(p:p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_solved

  recursive subroutine joined_adjoint_begun(this, solutions, state)

    class(joined_discretization), intent(in)    :: this
    type(discrete_field)        , intent(in)    :: solutions(:)
    class(march_state)          , intent(inout) :: state

    integer :: p

    if (size(solutions) /= size(this % parts)) then
       error stop 'operation_lagrangian: a join reads one solution on the manifold of each of its parts'
    end if
    select type (state)
    type is (joined_state)
       call this % shares_of_unions(solutions, state)
       do p = 1, size(this % parts)
          call this % parts(p) % adjoint_begun(solutions(p:p), state % part(p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_adjoint_begun

  !===================================================================!
  ! Sets the share of each piece of a union, of integrals or of smooth
  ! maxima, over the parts of a join (united) in the state of its part: the pieces are
  ! the parts' objectives and the functionals their inequalities state
  ! that share one declaration, each evaluated on the solution of its
  ! part, and their union's differential is the sum of the pieces'
  ! differentials, each times its share (union_shares). A functional of
  ! no union is its part's own, its share one.
  !
  !      L_J = U(J_1, ..., J_P) + sum_p lambda_p r_p,
  !      dL_J/dx_p = pi_p dJ_p/dx_p + lambda_p dr_p/dx_p
  !===================================================================!

  subroutine shares_of_unions(this, solutions, state)

    class(joined_discretization), intent(in)    :: this
    type(discrete_field)        , intent(in)    :: solutions(:)
    type(joined_state)          , intent(inout) :: state

    type(continuous_field), allocatable :: pieces(:)
    integer               , allocatable :: owner(:), place(:), counted(:), union_of(:), members(:)
    real(dp)              , allocatable :: value(:,:), union(:), share(:,:)
    type(discrete_field)                :: piece
    type(many_to_one)                   :: by_union
    integer                             :: n, i, k, u, ncol

    ! the pieces, each with its part and its place there: zero for the
    ! objective, m for the m-th inequality; counted, each part's
    ! inequalities
    allocate(counted(size(this % parts)), source=0)
    call pieces_listed(n)
    if (n == 0) return
    allocate(pieces(n), owner(n), place(n), union_of(n))
    call pieces_listed(n, pieces, owner, place)
    ! the union of each piece, the first piece of its declaration
    do i = 1, n
       union_of(i) = i
       do k = 1, i - 1
          if (pieces(k) % declaration % matches(pieces(i) % declaration)) then
             union_of(i) = union_of(k)
             exit
          end if
       end do
    end do
    by_union = many_to_one(of=union_of, from=n, to=n)
    do u = 1, n
       if (union_of(u) /= u) cycle
       ! the union's pieces, its fibre, on the solutions of their parts
       members = by_union % preimage(u)
       do k = 1, size(members)
          piece = pieces(members(k)) % at(solutions(owner(members(k))))
          if (k == 1) then
             ncol = size(piece % value, 2)
             if (allocated(value)) deallocate(value)
             allocate(value(size(members), ncol))
          end if
          value(k, :) = piece % value(1, :)
       end do
       call union_shares(pieces(u) % weight, value, union, share)
       do k = 1, size(members)
          i = members(k)
          associate (own => state % part(owner(i)))
            if (place(i) == 0) then
               own % objective_share = share(k, :)
            else
               if (.not. allocated(own % functional_share)) then
                  ! a functional of no union: its share one, and zero
                  ! along the expansion
                  allocate(own % functional_share(ncol, counted(owner(i))), source=0.0_dp)
                  own % functional_share(1, :) = 1.0_dp
               end if
               own % functional_share(:, place(i)) = share(k, :)
            end if
          end associate
       end do
    end do

  contains

    ! the count of the pieces and, where arrays of that count are given,
    ! the pieces with their parts and places
    subroutine pieces_listed(n, pieces, owner, place)
      integer               , intent(out)             :: n
      type(continuous_field), intent(inout), optional :: pieces(:)
      integer               , intent(inout), optional :: owner(:), place(:)
      integer :: p, j, i, m
      n = 0
      do p = 1, size(this % parts)
         select type (one => this % parts(p))
         class is (joined_discretization)
            if (allocated(one % objective)) then
               if (one % objective % declaration % declared()) then
                  n = n + 1
                  if (present(pieces)) then
                     pieces(n) = one % objective
                     owner(n)  = p
                     place(n)  = 0
                  end if
               end if
            end if
            m = 0
            do j = 1, size(one % condition)
               if (.not. one % condition(j) % constrains_design()) cycle
               do i = 1, size(one % condition(j) % equation)
                  m = m + 1
                  if (.not. one % condition(j) % equation(i) % declaration % declared()) cycle
                  n = n + 1
                  if (present(pieces)) then
                     pieces(n) = one % condition(j) % equation(i)
                     owner(n)  = p
                     place(n)  = m
                  end if
               end do
            end do
            counted(p) = m
         end select
      end do
    end subroutine pieces_listed

  end subroutine shares_of_unions

  recursive subroutine joined_adjoint_side(this, blk, o, d, state, rhs)

    class(joined_discretization), intent(in)    :: this
    type(chain_block)           , intent(in)    :: blk
    integer                     , intent(in)    :: o, d
    class(march_state)          , intent(inout) :: state
    real(dp)  , allocatable     , intent(out)   :: rhs(:)

    real(dp), allocatable :: side(:)
    integer               :: p

    select type (state)
    type is (joined_state)
       allocate(rhs(size(blk % q)), source=0.0_dp)
       do p = 1, size(this % parts)
          call this % parts(p) % adjoint_right_side(state % block(p), o, d, state % part(p), side)
          rhs = rhs + state % unknowns_joined(p) % sum(side)
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_adjoint_side

  recursive subroutine joined_adjoint_received(this, o, d, x, state)

    class(joined_discretization), intent(in)    :: this
    integer                     , intent(in)    :: o, d
    real(dp)                    , intent(in)    :: x(:)
    class(march_state)          , intent(inout) :: state

    real(dp), allocatable :: x_p(:)
    integer               :: p

    select type (state)
    type is (joined_state)
       do p = 1, size(this % parts)
          x_p = state % unknowns_joined(p) % split(x, &
               & merge(state % maps(p) % weight, 0.0_dp, state % maps(p) % added))
          call this % parts(p) % adjoint_received(state % block(p), o, d, x_p, state % part(p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_adjoint_received

  recursive subroutine joined_adjoint_placed(this, state)

    class(joined_discretization), intent(in)    :: this
    class(march_state)          , intent(inout) :: state

    integer :: p

    select type (state)
    type is (joined_state)
       do p = 1, size(this % parts)
          call this % parts(p) % adjoint_placed(state % block(p), state % part(p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_adjoint_placed

  recursive subroutine joined_adjoint_solution(this, state, solutions)

    class(joined_discretization), intent(in)    :: this
    class(march_state)          , intent(inout) :: state
    type(discrete_field)        , intent(inout) :: solutions(:)

    integer :: p

    if (size(solutions) /= size(this % parts)) then
       error stop 'operation_lagrangian: a join completes one solution on the manifold of each of its parts'
    end if
    select type (state)
    type is (joined_state)
       do p = 1, size(this % parts)
          call this % parts(p) % adjoint_solution(state % part(p), solutions(p:p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_adjoint_solution

  !===================================================================!
  ! Places every multiplier, in every column of the expansion, as a
  ! component with a row of the jet of its own after the nrow rows of
  ! the state, in the order of the columns (solution_columns). Each is
  ! read back by the manifold of its law: its rows, at(k, c) at
  ! instant k and cell c, then placed at the point (k, c).
  !
  !      the law on              at(k, c)
  !      the whole manifold      its row at instant k and cell c: the
  !                              equations' and the representation
  !                              laws'
  !      the time factor or a    its row at instant k, at every cell
  !      face of the region
  !      a face of time          its row at cell c at the face's
  !                              instant, zero at the others
  !      the design factor       its one value, at every point; an
  !                              inequality's the design iteration's
  !      the instants, the pin   -dJ_h/dt_k at every cell
  !
  ! The reverse sweep returns the work of each row, mu = m lambda, the
  ! field lambda of the law times the measure m of its manifold at the
  ! row (row_measure); placed, a multiplier is the field, mu over m,
  ! the pairing the quadrature of the integral over the law's manifold:
  !
  !      lambda * r  =  m_1 lambda_1 R_1 + m_2 lambda_2 R_2 + ...
  !
  ! A representation law's rows along its own coordinate are relations
  ! over a step of the family or a segment of the open line, its work
  ! there already the integral over it: along that coordinate its
  ! multiplier is not divided. The multipliers of the design factor
  ! and of the pin are derivatives in a coordinate, -dJ/dnu and
  ! -dJ_h/dt_k, of no measure.
  !===================================================================!

  !===================================================================!
  ! Returns the solution of a join of the parts of a partition on the
  ! whole image on, assembled from its parts' solutions. A field of the
  ! points, an unknown or the multiplier of a law, at each point of the
  ! whole is that of the first part with a point at its position, the
  ! parts agreeing at a cut, where each part's multiplier is its share
  ! of the joined row's over its share of the point's measure. The
  ! multiplier of a condition on a factor, the design, the time factor
  ! or a face of the region, which each point of a part states at its
  ! instant, is the sum over the parts that state it of their values at
  ! the instant, each part's the share of the factor's stationarity it
  ! balances, kappa = sum over p of kappa_p. The quadrature nodes are
  ! every part's, each part's weights over its own share of the points,
  ! so that a functional sums over them as over the whole's; and the
  ! support is at the design the parts reached.
  !
  !      u(x)       = u_p(x)              the first part p at x
  !      kappa(t)   = sum over p of kappa_p(t)
  !
  ! Invalid input: a point of the whole at no point of a part; a part
  ! that does not state a field of the points at a point it has; parts
  ! whose jets differ in their layout.
  !===================================================================!

  function joined_solution(this, solutions, on) result(whole)

    class(joined_discretization), intent(in) :: this
    type(discrete_field)        , intent(in) :: solutions(:)
    class(discrete_support)     , intent(in) :: on
    type(discrete_field)                     :: whole

    character(len=32), allocatable :: names(:), on_factor(:)
    integer          , allocatable :: part_at(:), point_at(:), at(:), slot(:)
    real(dp)         , allocatable :: value(:,:), jet(:,:,:)
    integer                        :: np, nf, nrow, p, q, j, k, g, c, here, row

    ! the unknowns, the manifold's in its order on every part, and the
    ! multipliers of the conditions on a factor
    nf = 0
    allocate(on_factor(0))
    do p = 1, size(this % parts)
       select type (part => this % parts(p))
       class is (joined_discretization)
          nf = part % manifold % num_unknowns
          do j = 1, size(part % condition)
             associate (term => part % condition(j))
               if (.not. term % paired) cycle
               if (term % manifold % is_design_factor() .or. term % manifold % is_time_factor() .or. &
                    & term % manifold % is_space_face()) then
                  on_factor = [character(len=32) :: on_factor, term % multiplier % name]
               end if
             end associate
          end do
       end select
    end do
    ! the names: the unknowns', then each part's multipliers, a name of
    ! several components as many times as the part that states it most
    names = solutions(1) % name
    do p = 2, size(solutions)
       do j = nf + 1, size(solutions(p) % name)
          if (column_of(names, solutions(p) % name(j), occurrence(solutions(p) % name, j)) == 0) then
             names = [names, solutions(p) % name(j)]
          end if
       end do
    end do
    ! the part and its point at each point of the whole
    np = on % num_points()
    allocate(part_at(np), point_at(np), source=0)
    do p = 1, size(solutions)
       at = points_matched(solutions(p) % on, on)
       where (part_at == 0 .and. at > 0)
          point_at = at
          part_at  = p
       end where
    end do
    if (any(part_at == 0)) then
       error stop 'operation_lagrangian: each point of the whole of a partition lies at a point of a part'
    end if
    ! the rows of the unknowns' jets, every part's the first's
    nrow = size(solutions(1) % jet, 1) - (size(solutions(1) % name) - nf)
    do p = 2, size(solutions)
       if (size(solutions(p) % jet, 1) - (size(solutions(p) % name) - nf) /= nrow .or. &
            & size(solutions(p) % jet, 3) /= size(solutions(1) % jet, 3)) then
          error stop 'operation_lagrangian: the parts of a partition form their jets in one layout'
       end if
    end do
    allocate(value(np, size(names)), source=0.0_dp)
    allocate(jet(nrow + size(names) - nf, np, size(solutions(1) % jet, 3)), source=0.0_dp)
    allocate(slot(size(names)))
    slot(1:nf) = solutions(1) % slot(1:nf)
    do j = 1, np
       value(j, 1:nf)      = solutions(part_at(j)) % value(point_at(j), 1:nf)
       jet(1:nrow, j, :)   = solutions(part_at(j)) % jet(1:nrow, point_at(j), :)
    end do
    do g = nf + 1, size(names)
       row     = nrow + g - nf
       slot(g) = row
       if (any(on_factor == names(g))) then
          ! the sum of the parts' shares at the point's instant
          do q = 1, size(solutions)
             c = column_of(solutions(q) % name, names(g), occurrence(names, g))
             if (c == 0) cycle
             do j = 1, np
                k    = instant_at(on, j)
                here = point_at_instant(solutions(q) % on, k)
                value(j, g)    = value(j, g) + solutions(q) % value(here, c)
                jet(row, j, :) = jet(row, j, :) + solutions(q) % jet(solutions(q) % slot(c), here, :)
             end do
          end do
       else
          do j = 1, np
             c = column_of(solutions(part_at(j)) % name, names(g), occurrence(names, g))
             if (c == 0) then
                error stop 'operation_lagrangian: a part of a partition states each field of the points at its points'
             end if
             value(j, g)    = solutions(part_at(j)) % value(point_at(j), c)
             jet(row, j, :) = solutions(part_at(j)) % jet(solutions(part_at(j)) % slot(c), point_at(j), :)
          end do
       end if
    end do
    whole = discrete_field(on, value, names)
    whole % on % expansion = solutions(1) % on % expansion
    whole % jet  = jet
    whole % slot = slot
    if (allocated(solutions(1) % rule)) whole % rule = solutions(1) % rule
    call nodes_joined(solutions, whole)

  contains

    !-----------------------------------------------------------------!
    ! Returns the count of the names(1:j) that are names(j)
    !-----------------------------------------------------------------!

    pure integer function occurrence(list, j)
      character(len=32), intent(in) :: list(:)
      integer          , intent(in) :: j
      occurrence = count(list(1:j) == list(j))
    end function occurrence

    !-----------------------------------------------------------------!
    ! Returns the column of the m-th occurrence of a name, zero where
    ! it has fewer
    !-----------------------------------------------------------------!

    pure integer function column_of(list, name, m)
      character(len=32), intent(in) :: list(:)
      character(len=*) , intent(in) :: name
      integer          , intent(in) :: m
      integer                       :: i, found
      column_of  = 0
      found = 0
      do i = 1, size(list)
         if (list(i) /= name) cycle
         found = found + 1
         if (found == m) then
            column_of = i
            return
         end if
      end do
    end function column_of

    !-----------------------------------------------------------------!
    ! Returns the instant of a point of an image, and the first point of
    ! an image at an instant
    !-----------------------------------------------------------------!

    integer function instant_at(support, j)
      class(discrete_support), intent(in) :: support
      integer                , intent(in) :: j
      instant_at = 0
      select type (support)
      type is (discrete_manifold)
         instant_at = support % instant_of(j)
      end select
    end function instant_at

    integer function point_at_instant(support, k)
      class(discrete_support), intent(in) :: support
      integer                , intent(in) :: k
      point_at_instant = 0
      select type (support)
      type is (discrete_manifold)
         point_at_instant = support % point_of(k, 1)
      end select
    end function point_at_instant

  end function joined_solution

  !===================================================================!
  ! Sets the quadrature nodes of a solution on the whole of a partition
  ! to every part's, in the order of the parts, so that a functional
  ! sums over the parts' nodes; the layout of the nodes' jets and
  ! whether they are divided among the images the first part's. Parts
  ! that retained their stages over checkpoints store the values of
  ! their objectives, which sum to the whole's, J = sum over p of J_p.
  ! Invalid input: nodes whose weights depend on pinned instants; parts
  ! of which some store nodes, or the value of the objective, and some
  ! do not, or whose nodes' jets differ in their layout.
  !===================================================================!

  subroutine nodes_joined(solutions, whole)

    type(discrete_field), intent(in)    :: solutions(:)
    type(discrete_field), intent(inout) :: whole

    logical, allocatable :: stored(:), valued(:)
    integer              :: p, n, first, group

    if (any([(allocated(solutions(p) % node_instant), p = 1, size(solutions))])) then
       error stop 'operation_lagrangian: a partition is solved at instants no pin moves'
    end if
    stored = [(allocated(solutions(p) % node_weight), p = 1, size(solutions))]
    valued = [(allocated(solutions(p) % objective_value), p = 1, size(solutions))]
    if ((any(stored) .and. .not. all(stored)) .or. (any(valued) .and. .not. all(valued))) then
       error stop 'operation_lagrangian: the parts of a partition store their nodes, or the values of their &
            &objectives, alike'
    end if
    if (all(valued)) then
       whole % objective_value   = sum(reshape([(solutions(p) % objective_value, p = 1, size(solutions))], &
            & [size(solutions(1) % objective_value), size(solutions)]), dim=2)
       whole % objective_formula = solutions(1) % objective_formula
    end if
    if (.not. all(stored)) return
    do p = 2, size(solutions)
       if (any(shape(solutions(p) % node_jet) /= shape(solutions(1) % node_jet) .and. [.true., .false., .true.])) then
          error stop 'operation_lagrangian: the parts of a partition form their nodes'' jets in one layout'
       end if
    end do
    n = sum([(size(solutions(p) % node_weight), p = 1, size(solutions))])
    associate (one => solutions(1))
      allocate(whole % node_jet(size(one % node_jet, 1), n, size(one % node_jet, 3)))
      allocate(whole % node_position(size(one % node_position, 1), n))
      allocate(whole % node_weight(n), whole % node_face_weight(n), whole % node_image(n))
      if (allocated(one % node_weight_derivative)) then
         allocate(whole % node_weight_derivative(n, size(one % node_weight_derivative, 2)))
      end if
      if (allocated(one % node_weight_rate)) then
         allocate(whole % node_weight_rate(n, size(one % node_weight_rate, 2)))
         allocate(whole % node_position_rate(size(one % node_position_rate, 1), n, size(one % node_position_rate, 3)))
      end if
      if (allocated(one % node_rule)) whole % node_rule = one % node_rule
      whole % nodes_divided = one % nodes_divided
      whole % over_images   = one % over_images
    end associate
    first = 0
    do p = 1, size(solutions)
       associate (part => solutions(p), at => first + 1)
         n = size(part % node_weight)
         whole % node_jet(:, at:first + n, :)    = part % node_jet
         whole % node_position(:, at:first + n)  = part % node_position
         whole % node_weight(at:first + n)       = part % node_weight
         whole % node_face_weight(at:first + n)  = part % node_face_weight
         whole % node_image(at:first + n)        = part % node_image
         if (allocated(whole % node_weight_derivative)) then
            whole % node_weight_derivative(at:first + n, :) = part % node_weight_derivative
         end if
         if (allocated(whole % node_weight_rate)) then
            whole % node_weight_rate(at:first + n, :)        = part % node_weight_rate
            whole % node_position_rate(:, at:first + n, :)   = part % node_position_rate
         end if
       end associate
       first = first + n
    end do
    ! the steps' shares, of every part that keeps them: their nodes
    ! after the parts' before, their groups after theirs
    if (all([(allocated(solutions(p) % step_node), p = 1, size(solutions))])) then
       allocate(whole % step_node(0), whole % step_group(0), whole % step_measure(0), whole % step_from(0), &
            & whole % step_to(0), whole % step_volume(0), whole % step_staged(0))
       first = 0
       group = 0
       do p = 1, size(solutions)
          associate (part => solutions(p))
            whole % step_node    = [whole % step_node, part % step_node + first]
            whole % step_group   = [whole % step_group, part % step_group + group]
            whole % step_measure = [whole % step_measure, part % step_measure]
            whole % step_from    = [whole % step_from, part % step_from]
            whole % step_to      = [whole % step_to, part % step_to]
            whole % step_volume  = [whole % step_volume, part % step_volume]
            whole % step_staged  = [whole % step_staged, part % step_staged]
            first = first + size(part % node_weight)
            group = group + maxval([0, part % step_group])
          end associate
       end do
    end if

  end subroutine nodes_joined

  !===================================================================!
  ! Returns the design vector at every point, in the point order: the
  ! manifold's values, as many as the rules read, repeated per point. A
  ! rule reading a design the manifold does not have is invalid input.
  !
  !      [ nu_1 .. nu_nd | nu_1 .. nu_nd | ... ]    one copy per point
  !===================================================================!

  function design_at_points(values, designs, npts) result(v)

    real(dp), intent(in) :: values(:)
    integer , intent(in) :: designs, npts
    real(dp), allocatable :: v(:)

    integer :: p

    if (designs > size(values)) then
       error stop 'operation_lagrangian: the equations read a design coordinate the manifold does not have'
    end if
    allocate(v(designs * npts))
    do p = 1, npts
       v((p - 1) * designs + 1:p * designs) = values(1:designs)
    end do

  end function design_at_points
end module operation_join
