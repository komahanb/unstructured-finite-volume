!=====================================================================!
! Module that states the correspondence: a source set, a target set,
! and the pairs between them, read as
!
!      the correspondence of the pairs, from the sources, to the targets
!
! A correspondence is of one of four kinds, by whether each side has
! one pair or many:
!
!                       to one target     to many targets
!      from one source  one_to_one        one_to_many
!      from many        many_to_one       many_to_many
!
! What every kind has in common is its pairs: their count, and the
! source and the target of each, read once as two arrays. A transfer
! that reads only these reads every kind alike, so that any kind may be
! passed where a correspondence is expected. Each kind stores its pairs
! with the least storage it can: a permutation, an image of every source, the
! converse of that, or the two arrays.
!
! The converse reverses every pair: many_to_one and one_to_many are
! each other's converse; one_to_one and many_to_many are self-converse,
! the converse of a one_to_one its inverse.
!
!         targets         1             2           3
!                       / | \           |          / \
!         sources      1  2  3          4         5   6
!
!         many_to_one: image = [1, 1, 1, 2, 3, 3], preimage(1) = [1, 2, 3]
!
! The two sets are named whole, each a finite set, its identity and its
! number of members: domain() is the set of the sources and codomain()
! the set of the targets. A many_to_one made from counts alone, between
! sets that have no identity of their own, names neither.
!
! What is here: the pairs, stored once and read from either side. What
! is not: values. The proportions on the pairs, and the data moved in
! accordance with the correspondence, are fields; the transfer reads
! them.
!
! The acts, copy, split, mean and sum, and the reductions over each
! fibre, move the values across the images too, by the kind of the
! target set. A set local to this image moves nothing. A whole that
! every image names alike (a set named everywhere) is assembled by one
! sum over the images; it serves a set of few members, a norm or a
! total. A whole spread in shares (a set named with each member's whole
! member and owner) ends each image's correspondence at its own
! members, owned and copied, and its traffic passes between neighbours
! alone: the copies' partial values to their owners, and the owners'
! values back to the copies. So that the matrix-vector product and the
! norm, all that linear algebra needs, are one act each, and no image
! stores or sums anything the size of the whole.
!
!      assembly onto a share      the sources' values on each image,
!                                 the copies' to their owners, summed,
!                                 and the owners' back to the copies
!      disassembly from a share   the owners' values to the copies'
!                                 halo, then each source its target's
!
! The proportions of all the copies of a whole member, on every image,
! sum to one, so that the assembly is the sum over the images of each
! image's weighted sum; on more than one image an assembly onto a share
! or a whole on every image therefore requires them.
!
! The traffic of a share is formed by its first act, by every image at
! once, and serves every later one: the neighbours, the members each
! one sends and receives, where they sit in each neighbour's box, and
! the halo of the copies. It is of the set alone, not of the width of
! the values, and its region is sized by the widest values the images
! name at that first act; a later act on wider values is refused. An
! act on a share is a collective of the images that name it, every one
! of them calling it with the same share. An act runs in two halves,
! starts and finishes, so that the work that reads no neighbour
! proceeds between them; one act is between its start and its finish
! at a time on a share.
!
! The tier-2 forms, copy, split, average and sum, and the product and
! the sweep, are pure and local: on more than one image they refuse a
! share and a whole on every image, which move through the co_ acts.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!
! The transfer along a correspondence is one template in three tiers,
! each built from the one below, so that it is optimal for one call
! and for a million:
!
!      tier 1, elemental   fibre_sum, fibre_average: the values of one
!                          fibre onto its target, nothing built, pure;
!                          a loop that has its own index calls it
!      tier 2, local       a correspondence built once with the owner
!                          of its relation; copy, split, average,
!                          sum, any, all, product, sweep loop over
!                          the fibres by tier 1, pure, on this image
!      tier 3, distributed co_copy, co_split, co_average, co_sum,
!                          co_max, co_min, co_any, co_all: impure,
!                          tier 2 on this image's part, and
!                          the traffic of a share between neighbours,
!                          or one reduction of a whole on every image
!
! A structure is built where its relation begins and applied where
! values move; a primitive the template rests on stays a primitive.
!=====================================================================!

module relation_correspondence

  use util_precision, only : dp, atomic_kind
  use map_set, only : finite_set

  implicit none

  private

  public :: index_by_target, distinct_in_fibres, compact_labels
  public :: correspondence
  public :: one_to_one, many_to_one, one_to_many, many_to_many
  public :: product, identity, collapse, compose, distinct, restrict
  public :: fibre_sum, fibre_average
  public :: receive

  !-------------------------------------------------------------------!
  ! Type that models the correspondence: its pairs, read by every kind,
  ! and its two sets
  !-------------------------------------------------------------------!

  type, abstract :: correspondence

     ! The two sets, where they are named, and their counts
     type(finite_set), private :: source_set
     type(finite_set), private :: target_set
     logical         , private :: identified = .false.
     integer         , private :: sources    = 0
     integer         , private :: targets    = 0

     ! The pairs ordered by target, built once: the fibre of target t is
     ! the positions pair_start(t) .. pair_start(t + 1) - 1, at each the
     ! pair and its source, so that a traversal allocates nothing
     integer, allocatable, private :: pair_start(:), pair_order(:), source_order(:)

   contains

     ! The pairs, as every kind states them
     procedure(count_interface)   , deferred :: count
     procedure(members_interface) , deferred :: pair_sources
     procedure(members_interface) , deferred :: pair_targets
     procedure(converse_interface), deferred :: converse

     ! The two sets, and the partners of a target, read from the pairs
     procedure :: num_sources
     procedure :: num_targets
     procedure :: domain
     procedure :: codomain
     procedure :: has_sets
     procedure :: preimage
     procedure :: multiplicity
     procedure :: preimage_first
     procedure :: acyclic_order
     procedure :: strong_components
     procedure :: breadth_first
     procedure :: separator_order
     procedure :: source_at
     procedure :: pair_at

     ! Tier 2, on this image: the four transfers into new arrays, pure;
     ! disassembly, targets to sources, copied or split; assembly,
     ! sources to targets, by the weighted average or the sum; and
     ! whether any, or all, of the flags over each fibre are true
     procedure :: copy    => copy_along
     procedure :: split   => split_along
     procedure :: average => average_along
     procedure :: sum     => sum_along
     procedure :: any     => any_along
     procedure :: all     => all_along

     ! Tier 3, across the images: the same four into the caller's
     ! storage, and the reductions, with the traffic of a share or the
     ! reduction of a set on every image
     procedure :: co_copy    => copy_reals
     procedure :: co_split   => split_reals
     procedure :: co_average => average_reals
     procedure, private :: sum_reals, sum_integers
     generic   :: co_sum     => sum_reals, sum_integers
     procedure, private :: maximum_reals, maximum_integers, minimum_reals, minimum_integers
     generic   :: co_max     => maximum_reals, maximum_integers
     generic   :: co_min     => minimum_reals, minimum_integers
     procedure :: co_any     => any_of
     procedure :: co_all     => all_of

     ! The readers and kernels the acts are written in: the sets named,
     ! the pairs indexed by target, whether the target set is spread over
     ! the images, the width on this image (the one refusal of the local
     ! tier), the assembly and disassembly, local and across the images,
     ! and the reductions
     procedure, private, non_overridable :: name_sets, index_pairs, spreads_over_images, width_on_this_image
     procedure, private, non_overridable :: disassemble_reals, assemble_reals
     procedure, private, non_overridable :: disassemble_over_images, assemble_over_images
     procedure, private, non_overridable :: reduce_flags, extremes, reduce_over_images

     ! The matrix product, the rows reading their pairs, and the ordered
     ! sweep within one set
     procedure :: product => rows_product
     procedure, private :: sweep_numbers, sweep_blocks
     generic   :: sweep   => sweep_numbers, sweep_blocks

  end type correspondence

  abstract interface

     ! the number of pairs
     pure integer function count_interface(this)
       import :: correspondence
       class(correspondence), intent(in) :: this
     end function count_interface

     ! one member a pair, in the order of the pairs
     pure function members_interface(this) result(members)
       import :: correspondence
       class(correspondence), intent(in) :: this
       integer, allocatable              :: members(:)
     end function members_interface

     ! the same pairs, read the other way
     function converse_interface(this) result(dual)
       import :: correspondence
       class(correspondence), intent(in)  :: this
       class(correspondence), allocatable :: dual
     end function converse_interface

  end interface

  !-------------------------------------------------------------------!
  ! Type that models the one-to-one correspondence: a permutation, each
  ! source its one target and each target its one source
  !-------------------------------------------------------------------!

  type, extends(correspondence) :: one_to_one
     integer, allocatable, private :: target_of(:)
   contains
     procedure :: count        => one_to_one_count
     procedure :: pair_sources => one_to_one_pair_sources
     procedure :: pair_targets => one_to_one_pair_targets
     procedure :: converse     => one_to_one_converse
  end type one_to_one

  !-------------------------------------------------------------------!
  ! Type that models the many-to-one correspondence: the image of every
  ! source, and the preimage of every target, the same pairs read from
  ! either side; each source is its own pair
  !-------------------------------------------------------------------!

  type, extends(correspondence) :: many_to_one

     ! The image of each source
     integer, allocatable, private :: image_of(:)

   contains

     procedure :: count        => many_to_one_count
     procedure :: pair_sources => many_to_one_pair_sources
     procedure :: pair_targets => many_to_one_pair_targets
     procedure :: converse     => many_to_one_converse
     procedure :: image

  end type many_to_one

  !-------------------------------------------------------------------!
  ! Type that models the one-to-many correspondence: the converse of a
  ! many-to-one, each target its one source, stated by that many-to-one
  ! read the other way
  !-------------------------------------------------------------------!

  type, extends(correspondence) :: one_to_many
     type(many_to_one), private :: reversed
   contains
     procedure :: count        => one_to_many_count
     procedure :: pair_sources => one_to_many_pair_sources
     procedure :: pair_targets => one_to_many_pair_targets
     procedure :: converse     => one_to_many_converse
  end type one_to_many

  !-------------------------------------------------------------------!
  ! Type that models the many-to-many correspondence: its pairs, the
  ! source and the target of each
  !-------------------------------------------------------------------!

  type, extends(correspondence) :: many_to_many
     integer, allocatable, private :: source_of(:)
     integer, allocatable, private :: target_of(:)
   contains
     procedure :: count        => many_to_many_count
     procedure :: pair_sources => many_to_many_pair_sources
     procedure :: pair_targets => many_to_many_pair_targets
     procedure :: converse     => many_to_many_converse
  end type many_to_many

  interface one_to_one
     module procedure create_one_to_one
     module procedure create_one_to_one_from_counts
  end interface one_to_one

  interface many_to_one
     module procedure create
     module procedure create_between
  end interface many_to_one

  interface one_to_many
     module procedure create_one_to_many
  end interface one_to_many

  interface many_to_many
     module procedure create_many_to_many
     module procedure create_many_to_many_from_counts
     module procedure create_many_to_many_of_lists
  end interface many_to_many

  ! The product of two correspondences, a generic beside the intrinsic
  ! product of an array, whose meaning is unchanged
  interface product
     module procedure correspondence_product
  end interface product

  !-------------------------------------------------------------------!
  ! Type that models the traffic of a share, of the set alone and not
  ! of the width of the values: its neighbours, ascending; the members
  ! this image owns of which neighbour k has copies, at
  ! owned_first(k):owned_first(k + 1) - 1 of owned_at, and the members
  ! it has as copies of neighbour k's, at copy_first(k):... of
  ! copy_at, in the order this image named them to their owner; where
  ! neighbour k's segments for this image begin in its box, counted in
  ! members; this share's region of the box, two buffers of length
  ! entries from base, the buffer alternated by every round, sized for
  ! the widest values the images agreed on when it was formed (width);
  ! the halo, the copies' values in the order of copy_at, and each
  ! member's slot in it, zero for an owned member. A round scales the
  ! members by the width of its values.
  !-------------------------------------------------------------------!

  type :: traffic
     type(finite_set)      :: set
     integer               :: members = 0, width = 1
     integer , allocatable :: neighbours(:)
     integer , allocatable :: owned_at(:), owned_first(:), copy_at(:), copy_first(:)
     integer , allocatable :: remote_owned_first(:), remote_copy_first(:)
     real(dp), allocatable :: halo(:)
     integer , allocatable :: slot(:)
     integer               :: base = 0, length = 0, round = 0
  end type traffic

  ! The traffic of every share transferred on this image
  type(traffic), allocatable, save :: plans(:)

  ! The box: every share's region, two buffers each, written by its
  ! owner image and read by its neighbours. Its length is the same on
  ! every image, every share's region at the same base.
  real(dp), allocatable :: box(:)[:]
  integer, save         :: box_length = 0

  ! The requests a share's first act passes to the owners of its
  ! copies: where each image's begin, reserved atomically, and the
  ! requests, the requesting image, the count and the whole members
  integer(atomic_kind), save :: incoming[*]
  integer, allocatable       :: requests(:)[:]

contains

  !===================================================================!
  ! Names the two sets of a correspondence and their counts
  !===================================================================!

  subroutine name_sets(this, from, to)

    class(correspondence), intent(inout) :: this
    type(finite_set)     , intent(in)    :: from
    type(finite_set)     , intent(in)    :: to

    this % source_set = from
    this % target_set = to
    this % sources    = from % num_members()
    this % targets    = to % num_members()
    this % identified = .true.

  end subroutine name_sets

  !===================================================================!
  ! Returns the number of sources
  !===================================================================!

  pure integer function num_sources(this)

    class(correspondence), intent(in) :: this

    num_sources = this % sources

  end function num_sources

  !===================================================================!
  ! Returns the number of targets
  !===================================================================!

  pure integer function num_targets(this)

    class(correspondence), intent(in) :: this

    num_targets = this % targets

  end function num_targets

  !===================================================================!
  ! Returns whether the two sets are named
  !===================================================================!

  pure logical function has_sets(this)

    class(correspondence), intent(in) :: this

    has_sets = this % identified

  end function has_sets

  !===================================================================!
  ! Returns the set of the sources; a correspondence made from counts
  ! alone has none, and stops the program
  !===================================================================!

  function domain(this) result(set)

    class(correspondence), intent(in) :: this
    type(finite_set)                  :: set

    if (.not. this % identified) error stop 'correspondence: made from counts alone, it names no domain'
    set = this % source_set

  end function domain

  !===================================================================!
  ! Returns the set of the targets; a correspondence made from counts
  ! alone has none, and stops the program
  !===================================================================!

  function codomain(this) result(set)

    class(correspondence), intent(in) :: this
    type(finite_set)                  :: set

    if (.not. this % identified) error stop 'correspondence: made from counts alone, it names no codomain'
    set = this % target_set

  end function codomain

  !===================================================================!
  ! Returns the preimage of a target: the sources of its pairs
  !===================================================================!

  pure function preimage(this, member) result(members)

    class(correspondence), intent(in) :: this
    integer              , intent(in) :: member
    integer, allocatable              :: members(:)

    members = this % source_order(this % pair_start(member) : this % pair_start(member + 1) - 1)

  end function preimage

  !===================================================================!
  ! Returns the members in an order in which each follows every source
  ! it reads, of a correspondence whose sources and targets are one
  ! set: the order of a sweep. A member is placed once its pairs are
  ! all met (Kahn), so that the members of a cycle are never placed and
  ! the order is then shorter than the set
  !
  !      pairs   1 -> 3   2 -> 3   3 -> 4        order   1 2 3 4
  !===================================================================!

  function acyclic_order(this) result(order)

    class(correspondence), intent(in)  :: this
    integer              , allocatable :: order(:)

    class(correspondence), allocatable :: readers
    integer              , allocatable :: pending(:), reading(:)
    integer                            :: m, j, placed, at

    if (this % sources /= this % targets) error stop 'correspondence: an order of one set, its sources its targets'

    ! The pairs each member waits on, and the members waiting on none
    allocate(readers, source=this % converse())
    pending = [(this % multiplicity(m), m = 1, this % targets)]
    allocate(order(this % targets))
    placed = 0
    do m = 1, this % targets
       if (pending(m) == 0) then
          placed = placed + 1
          order(placed) = m
       end if
    end do

    ! Each member placed meets one pair of every member that reads it
    at = 0
    do while (at < placed)
       at = at + 1
       reading = readers % preimage(order(at))
       do j = 1, size(reading)
          pending(reading(j)) = pending(reading(j)) - 1
          if (pending(reading(j)) == 0) then
             placed = placed + 1
             order(placed) = reading(j)
          end if
       end do
    end do
    order = order(1:placed)

  end function acyclic_order

  !===================================================================!
  ! Returns the strongly connected components of a correspondence whose
  ! sources and targets are one set, a member reaching the sources of
  ! its pairs, by Tarjan's algorithm: the members in the order the
  ! components are emitted, each component after every component it
  ! reaches, and the first of each component in that order, with one
  ! past the last after it. Where no member reaches itself through
  ! others, every component is one member, in an acyclic order. The
  ! recursion runs on a stack of its own:
  !
  !      visit(1:depth)    the members of the search, root first
  !      next(depth)       the next pair of visit(depth) to follow
  !      path(1:top)       the members not yet in a component, the
  !                        stack of the algorithm
  !      index, low        the number of each member in the visit, and
  !                        the least number it reaches on the path
  !
  ! A member whose low is its own index closes a component: the path
  ! is popped down to it.
  !
  !      pairs   2 -> 1   2 -> 3   3 -> 2      permutation   1 | 3 2
  !                                            block_first   1 2 4
  !===================================================================!

  ! Breadth first on the stated pairs; an undirected traversal states
  ! both orientations. The optional active set restricts the traversal
  ! without copying the incidence. Unreached members have label -1.
  pure subroutine breadth_first(this, seed, order, depth, active)
    class(correspondence), intent(in) :: this
    integer, intent(in) :: seed
    integer, allocatable, intent(out) :: order(:), depth(:)
    logical, intent(in), optional :: active(:)
    integer, allocatable :: queue(:)
    integer :: n, first, last, v, w, e
    n = this % targets
    if (this % sources /= n) error stop 'correspondence: a traversal requires one member set'
    allocate(order(n), depth(n), source=-1)
    allocate(queue(n))
    if (present(active)) then
       if (size(active) /= n) error stop 'correspondence: the active set must cover the members'
    end if
    if (seed < 1 .or. seed > n) return
    if (present(active)) then
       if (.not. active(seed)) return
    end if
    first = 1; last = 1; queue(1) = seed
    order(seed) = 1; depth(seed) = 0
    do while (first <= last)
       v = queue(first); first = first + 1
       do e = this % pair_start(v), this % pair_start(v + 1) - 1
          w = this % source_order(e)
          if (depth(w) >= 0) cycle
          if (present(active)) then
             if (.not. active(w)) cycle
          end if
          last = last + 1; queue(last) = w
          order(w) = last; depth(w) = depth(v) + 1
       end do
    end do
  end subroutine breadth_first

  ! Recursive level separators of the undirected incidence. Interiors
  ! are emitted first, one interval per leaf, and the union
  ! of separators last. No pair joins two distinct interiors. A leaf
  ! may exceed maximum where no useful separator exists (a dense graph).
  pure subroutine separator_order(this, maximum, permutation, block_first)
    class(correspondence), intent(in) :: this
    integer, intent(in) :: maximum
    integer, allocatable, intent(out) :: permutation(:), block_first(:)
    type(many_to_many) :: adjacent
    integer, allocatable :: source(:), target(:), cuts(:), boundary(:), components(:), starts(:)
    integer :: n, i, used, nb, ns
    n = this % targets
    if (this % sources /= n .or. maximum < 1) error stop 'correspondence: invalid separator ordering'
    source = this % pair_sources(); target = this % pair_targets()
    adjacent = many_to_many(of=reshape([source, target, target, source], [2, 2*size(source)], &
         & order=[2, 1]), from=n, to=n)
    allocate(permutation(n), cuts(n + 2), boundary(n))
    used = 0; nb = 0; ns = 0
    call adjacent % strong_components(components, starts)
    do i = 1, size(starts) - 1
       call visit(components(starts(i):starts(i+1)-1), permutation, cuts, boundary, used, nb, ns)
    end do
    cuts(nb + 1) = used + 1
    permutation(used + 1:n) = boundary(1:ns)
    cuts(nb + 2) = n + 1
    block_first = cuts(1:nb + 2)
  contains
    recursive pure subroutine visit(ids, permutation, cuts, boundary, used, nb, ns)
      integer, intent(in) :: ids(:)
      integer, intent(inout) :: permutation(:), cuts(:), boundary(:), used, nb, ns
      integer, allocatable :: order(:), depth(:), group(:)
      logical, allocatable :: active(:)
      integer :: seed, level, cut_level, left, right, middle, j
      real(dp) :: score, least
      if (size(ids) == 0) return
      if (size(ids) <= maximum) then
         nb = nb + 1; cuts(nb) = used + 1
         permutation(used + 1:used + size(ids)) = ids
         used = used + size(ids)
         return
      end if
      allocate(active(n), source=.false.)
      active(ids) = .true.
      ! First separate existing components, including isolated members.
      call adjacent % breadth_first(ids(1), order, depth, active)
      if (count(depth(ids) >= 0) < size(ids)) then
         do j = 1, size(ids)
            if (.not. active(ids(j))) cycle
            call adjacent % breadth_first(ids(j), order, depth, active)
            group = pack(ids, depth(ids) >= 0)
            active(group) = .false.
            call visit(group, permutation, cuts, boundary, used, nb, ns)
         end do
         return
      end if
      cut_level = -1
      if (size(ids) > maximum) then
         ! A second sweep from a distant member exposes thin levels.
         seed = maxloc(depth, dim=1)
         call adjacent % breadth_first(seed, order, depth, active)
         least = huge(1.0_dp)
         do level = 1, maxval(depth) - 1
            left = count(depth(ids) < level); right = count(depth(ids) > level)
            middle = size(ids) - left - right
            if (min(left, right) < max(1, size(ids)/8)) cycle
            score = real(middle, dp) + 0.02_dp * real(abs(left - right), dp)
            if (score < least) then
               least = score; cut_level = level
            end if
         end do
      end if
      if (cut_level < 0) then
         nb = nb + 1; cuts(nb) = used + 1
         permutation(used + 1:used + size(ids)) = ids
         used = used + size(ids)
      else
         group = pack(ids, depth(ids) == cut_level)
         boundary(ns + 1:ns + size(group)) = group; ns = ns + size(group)
         call visit(pack(ids, depth(ids) < cut_level), permutation, cuts, boundary, used, nb, ns)
         call visit(pack(ids, depth(ids) > cut_level), permutation, cuts, boundary, used, nb, ns)
      end if
    end subroutine visit
  end subroutine separator_order

  pure subroutine strong_components(this, permutation, block_first)

    class(correspondence), intent(in)  :: this
    integer, allocatable , intent(out) :: permutation(:), block_first(:)

    integer, allocatable :: index(:), low(:), path(:), next(:), visit(:)
    logical, allocatable :: on_path(:)
    integer              :: n, v, w, top, depth, number, filled, root, blocks

    if (this % sources /= this % targets) error stop 'correspondence: components of one set, its sources its targets'

    n = this % targets
    allocate(index(n), low(n), source=0)
    allocate(on_path(n), source=.false.)
    allocate(path(n), visit(n), next(n))
    allocate(permutation(n), block_first(n + 1))
    blocks = 0
    top    = 0
    depth  = 0
    number = 0
    filled = 0
    do root = 1, n
       if (index(root) /= 0) cycle
       v     = root
       depth = 1
       visit(depth) = v
       next(depth)  = this % pair_start(v)
       number     = number + 1
       index(v)   = number
       low(v)     = number
       top        = top + 1
       path(top)  = v
       on_path(v) = .true.
       do while (depth > 0)
          v = visit(depth)
          if (next(depth) < this % pair_start(v + 1)) then
             w = this % source_order(next(depth))
             next(depth) = next(depth) + 1
             if (index(w) == 0) then
                depth = depth + 1
                visit(depth) = w
                next(depth)  = this % pair_start(w)
                number     = number + 1
                index(w)   = number
                low(w)     = number
                top        = top + 1
                path(top)  = w
                on_path(w) = .true.
             else if (on_path(w)) then
                low(v) = min(low(v), index(w))
             end if
             cycle
          end if
          ! Every pair of v followed: v closes a component where it is
          ! its own root
          if (low(v) == index(v)) then
             blocks = blocks + 1
             block_first(blocks) = filled + 1
             do
                w = path(top)
                top = top - 1
                on_path(w) = .false.
                filled = filled + 1
                permutation(filled) = w
                if (w == v) exit
             end do
          end if
          depth = depth - 1
          if (depth > 0) low(visit(depth)) = min(low(visit(depth)), low(v))
       end do
    end do
    block_first(blocks + 1) = n + 1
    block_first = block_first(1:blocks + 1)

  end subroutine strong_components

  !===================================================================!
  ! Returns the multiplicity of a target, the number of its pairs
  !===================================================================!

  pure integer function multiplicity(this, member)

    class(correspondence), intent(in) :: this
    integer              , intent(in) :: member

    multiplicity = this % pair_start(member + 1) - this % pair_start(member)

  end function multiplicity

  !===================================================================!
  ! Returns where the fibre of a target begins among the pairs ordered
  ! by target: the fibre of t is preimage_first(t) .. preimage_first(t
  ! + 1) - 1, and preimage_first(num_targets + 1) is one past the last
  !===================================================================!

  elemental integer function preimage_first(this, member)

    class(correspondence), intent(in) :: this
    integer              , intent(in) :: member

    preimage_first = this % pair_start(member)

  end function preimage_first

  !===================================================================!
  ! Returns the source at a position of the pairs ordered by target
  !===================================================================!

  elemental integer function source_at(this, k)

    class(correspondence), intent(in) :: this
    integer              , intent(in) :: k

    source_at = this % source_order(k)

  end function source_at

  !===================================================================!
  ! Returns the pair at a position of the pairs ordered by target: the
  ! place of its proportion
  !===================================================================!

  elemental integer function pair_at(this, k)

    class(correspondence), intent(in) :: this
    integer              , intent(in) :: k

    if (allocated(this % pair_order)) then
       pair_at = this % pair_order(k)
    else
       pair_at = this % source_order(k)
    end if

  end function pair_at

  !===================================================================!
  ! The elemental tier of the template: the values of one fibre moved
  ! onto its target, nothing built. It costs the same called once or a
  ! million times, so a loop that has its own index (a compressed
  ! row, an element's nodes) calls it on that slice; the acts of a
  ! correspondence, the higher tier, call it once a fibre.
  !
  !      fibre_sum   sum over k of w(pairs(k)) x(sources(k)), w one
  !                  when absent
  !      fibre_average  the same weighted, a proportion of zero skipped
  !                  and never multiplied; the plain mean over the
  !                  fibre when no weights are given
  !===================================================================!

  pure real(dp) function fibre_sum(values, sources, weights, pairs) result(total)

    real(dp), intent(in)           :: values(:)
    integer , intent(in)           :: sources(:)
    real(dp), intent(in), optional :: weights(:)
    integer , intent(in), optional :: pairs(:)

    integer :: k

    total = 0.0_dp
    if (.not. present(weights)) then
       do k = 1, size(sources)
          total = total + values(sources(k))
       end do
    else if (present(pairs)) then
       do k = 1, size(sources)
          total = total + weights(pairs(k)) * values(sources(k))
       end do
    else
       do k = 1, size(sources)
          total = total + weights(sources(k)) * values(sources(k))
       end do
    end if

  end function fibre_sum

  pure real(dp) function fibre_average(values, sources, weights, pairs) result(average)

    real(dp), intent(in)           :: values(:)
    integer , intent(in)           :: sources(:)
    real(dp), intent(in), optional :: weights(:)
    integer , intent(in), optional :: pairs(:)

    integer  :: k, p
    real(dp) :: w

    average = 0.0_dp
    if (.not. present(weights)) then
       do k = 1, size(sources)
          average = average + values(sources(k))
       end do
       if (size(sources) > 0) average = (1.0_dp / real(size(sources), dp)) * average
       return
    end if
    do k = 1, size(sources)
       p = sources(k)
       if (present(pairs)) p = pairs(k)
       w = weights(p)
       ! a pair of proportion zero, a copy its target does not count
       if (w == 0.0_dp) cycle
       average = average + w * values(sources(k))
    end do

  end function fibre_average

#define KERNEL_VALUE real(dp)
#define KERNEL_ZERO(x) 0.0_dp
#define KERNEL_DECOMPOSE disassemble_reals
#define KERNEL_ASSEMBLE assemble_reals
#include "relation_correspondence_kernel.inc"
#undef KERNEL_VALUE
#undef KERNEL_ZERO
#undef KERNEL_DECOMPOSE
#undef KERNEL_ASSEMBLE


  !===================================================================!
  ! Returns the width of the values read over their members, or, when
  ! nothing is read, of the values written over theirs; one when there
  ! are neither
  !===================================================================!

  pure integer function width_of(values, members, written, onto)

    integer, intent(in) :: values, members, written, onto

    width_of = 1
    if (members > 0) then
       width_of = values / members
       if (width_of * members /= values) error stop 'correspondence: the values are not one width a member'
    else if (onto > 0) then
       width_of = written / onto
    end if

  end function width_of

  !===================================================================!
  ! Returns whether the target set is spread over the images, a share
  ! or a whole on every image, on more than one image: where an act
  ! moves values between the images
  !===================================================================!

  pure logical function spreads_over_images(this)

    class(correspondence), intent(in) :: this

    spreads_over_images = .false.
    if (num_images() == 1) return
    spreads_over_images = this % target_set % is_shared() .or. this % target_set % is_everywhere()

  end function spreads_over_images

  !===================================================================!
  ! The width of values laid over members on this image alone, the
  ! number of components of each member: the one refusal of the
  ! local tier, since a share or a whole on every image moves through
  ! the acts across the images
  !===================================================================!

  pure integer function width_on_this_image(this, values, members) result(width)

    class(correspondence), intent(in) :: this
    integer              , intent(in) :: values, members

    if (this % spreads_over_images()) error stop &
         & 'correspondence: a set spread over the images moves through co_copy, co_split, co_average, co_sum, co_any or co_all'
    width = width_of(values, members, 0, 0)

  end function width_on_this_image

  !===================================================================!
  ! Copies the targets' values onto the sources, intensive: each source
  ! its target's value; a copy of a share's member its owner's
  !===================================================================!

  impure subroutine copy_reals(this, u, into, proportions, adding, starts, finishes)
    class(correspondence), intent(in)           :: this
    real(dp)             , intent(in)           :: u(:)
    real(dp)             , intent(inout)        :: into(:)
    real(dp)             , intent(in), optional :: proportions(:)
    logical              , intent(in), optional :: adding, starts, finishes
    call this % disassemble_over_images(.false., u, into, proportions, adding, starts, finishes)
  end subroutine copy_reals

  !===================================================================!
  ! Splits the targets' values among the sources, extensive: equally,
  ! or by the proportions; a copy of a share's member its owner's
  !===================================================================!

  impure subroutine split_reals(this, u, into, proportions, adding, starts, finishes)
    class(correspondence), intent(in)           :: this
    real(dp)             , intent(in)           :: u(:)
    real(dp)             , intent(inout)        :: into(:)
    real(dp)             , intent(in), optional :: proportions(:)
    logical              , intent(in), optional :: adding, starts, finishes
    call this % disassemble_over_images(.true., u, into, proportions, adding, starts, finishes)
  end subroutine split_reals

  !===================================================================!
  ! Assembles the sources' values onto the targets, intensive: the
  ! weighted mean over each fibre, equal weights unless the proportions
  ! are given; over the images, of a share or a whole on every image
  !===================================================================!

  impure subroutine average_reals(this, x, into, proportions, adding, starts, finishes)
    class(correspondence), intent(in)           :: this
    real(dp)             , intent(in)           :: x(:)
    real(dp)             , intent(inout)        :: into(:)
    real(dp)             , intent(in), optional :: proportions(:)
    logical              , intent(in), optional :: adding, starts, finishes
    call this % assemble_over_images(.true., x, into, proportions, adding, starts, finishes)
  end subroutine average_reals

  !===================================================================!
  ! Assembles the sources' values onto the targets, extensive: the sum
  ! over each fibre; over the images, of a share or a whole on every
  ! image
  !===================================================================!

  impure subroutine sum_reals(this, x, into, proportions, adding, starts, finishes)
    class(correspondence), intent(in)           :: this
    real(dp)             , intent(in)           :: x(:)
    real(dp)             , intent(inout)        :: into(:)
    real(dp)             , intent(in), optional :: proportions(:)
    logical              , intent(in), optional :: adding, starts, finishes
    call this % assemble_over_images(.false., x, into, proportions, adding, starts, finishes)
  end subroutine sum_reals

  !===================================================================!
  ! Assembles integers onto the targets by the sum over each fibre, as
  ! the sum of reals does, on the integers as reals, exact below 2**53;
  ! over the images, of a share or a whole on every image
  !===================================================================!

  impure subroutine sum_integers(this, x, into, proportions, adding, starts, finishes)
    class(correspondence), intent(in)           :: this
    integer              , intent(in)           :: x(:)
    integer              , intent(inout)        :: into(:)
    real(dp)             , intent(in), optional :: proportions(:)
    logical              , intent(in), optional :: adding, starts, finishes
    real(dp), allocatable :: sums(:)
    sums = real(into, dp)
    call this % assemble_over_images(.false., real(x, dp), sums, proportions, adding, starts, finishes)
    into = nint(sums)
  end subroutine sum_integers

  !===================================================================!
  ! Disassembles the targets' values onto the sources, in two halves.
  ! Of a share on several images: the start posts the owned entries to
  ! the neighbours that have copies of them; the finish takes the
  ! owners' values into the halo, and each source reads its target's
  ! value, a copy's from the halo. Of any other set: the start alone,
  ! the local kernel. Nothing is allocated, and the targets' values are
  ! only read.
  !===================================================================!

  subroutine disassemble_over_images(this, extensive, u, into, proportions, adding, starts, finishes)

    class(correspondence), intent(in)           :: this
    logical              , intent(in)           :: extensive
    real(dp)             , intent(in)           :: u(:)
    real(dp)             , intent(inout)        :: into(:)
    real(dp)             , intent(in), optional :: proportions(:)
    logical              , intent(in), optional :: adding, starts, finishes

    logical :: first_half, second_half
    integer :: nc, at

    first_half  = .true.
    second_half = .true.
    if (present(starts))   first_half  = starts
    if (present(finishes)) second_half = finishes

    ! A set local to this image, or a whole on every image, has every
    ! target's value here
    if (.not. (this % target_set % is_shared() .and. num_images() > 1)) then
       if (first_half) call this % disassemble_reals(extensive, u, into, proportions, adding)
       return
    end if

    ! Of a share, the owners' values to the copies, then the kernel
    nc = width_of(size(u), this % targets, size(into), this % sources)
    at = plan_of(this % target_set, nc)
    if (first_half) call post(plans(at), u, owned=.true., width=nc)
    if (second_half) then
       call take(plans(at), owned=.true., by=0, width=nc)
       call this % disassemble_reals(extensive, u, into, proportions, adding, plans(at) % halo, plans(at) % slot)
    end if

  end subroutine disassemble_over_images

  !===================================================================!
  ! Assembles the sources' values onto the targets, in two halves. The
  ! start: the local kernel, and, of a share on several images, the
  ! copies' partial values posted to their owners. The finish: of a
  ! share, each owner adds its copies' partial values and returns the
  ! sum to them; of a whole on every image, the sum over the images.
  ! The proportions of every copy sum to one, so they are required on
  ! several images. A transfer that adds, y <- y + S x, moves S x alone
  ! and adds y after, so it is not split into halves there.
  !===================================================================!

  subroutine assemble_over_images(this, intensive, x, into, proportions, adding, starts, finishes)

    class(correspondence), intent(in)           :: this
    logical              , intent(in)           :: intensive
    real(dp)             , intent(in)           :: x(:)
    real(dp)             , intent(inout)        :: into(:)
    real(dp)             , intent(in), optional :: proportions(:)
    logical              , intent(in), optional :: adding, starts, finishes

    real(dp), allocatable :: before(:)
    logical               :: first_half, second_half, adds
    integer               :: nc, n, at

    first_half  = .true.
    second_half = .true.
    adds        = .false.
    if (present(starts))   first_half  = starts
    if (present(finishes)) second_half = finishes
    if (present(adding))   adds        = adding

    ! A set local to this image: the kernel alone
    if (.not. this % spreads_over_images()) then
       if (first_half) call this % assemble_reals(intensive, x, into, proportions, adding)
       return
    end if

    ! Over the images, the proportions count every copy on every image
    if (.not. present(proportions)) then
       error stop 'correspondence: on more than one image an assembly onto a share or a whole on every &
            &image requires the proportions of the copies on every image'
    end if
    if (adds .and. .not. (first_half .and. second_half)) then
       error stop 'correspondence: an assembly that adds onto a share or a whole on every image is not &
            &split into a start and a finish'
    end if

    ! Of a transfer that adds, the targets' values, added after
    nc = width_of(size(x), this % sources, size(into), this % targets)
    n  = this % targets * nc
    if (adds) before = into(1:n)

    ! The start: each target its sources' values on this image, and of
    ! a share, the copies' partial values to their owners
    if (first_half) then
       call this % assemble_reals(intensive, x, into, proportions)
       if (this % target_set % is_shared()) then
          at = plan_of(this % target_set, nc)
          call post(plans(at), into, owned=.false., width=nc)
       end if
    end if

    ! The finish: of a share, the owners add and return the sums; of a
    ! whole on every image, the sum over the images
    if (second_half) then
       if (this % target_set % is_shared()) then
          at = plan_of(this % target_set, nc)
          call take(plans(at), owned=.false., by=1, width=nc, x=into)
          call post(plans(at), into, owned=.true., width=nc)
          call take(plans(at), owned=.true., by=0, width=nc, x=into)
       else
          call co_sum(into(1:n))
       end if
    end if
    if (adds) into(1:n) = before + into(1:n)

  end subroutine assemble_over_images

  !===================================================================!
  ! Returns the copy, the split, the weighted mean and the sum into new
  ! arrays of the destination's length: pure, and local, so that on
  ! more than one image a share or a whole on every image is refused
  !===================================================================!

  pure function copy_along(this, u, proportions) result(x)
    class(correspondence), intent(in)           :: this
    real(dp)             , intent(in)           :: u(:)
    real(dp)             , intent(in), optional :: proportions(:)
    real(dp), allocatable                       :: x(:)
    allocate(x(this % sources * this % width_on_this_image(size(u), this % targets)))
    call this % disassemble_reals(.false., u, x, proportions)
  end function copy_along

  pure function split_along(this, u, proportions) result(x)
    class(correspondence), intent(in)           :: this
    real(dp)             , intent(in)           :: u(:)
    real(dp)             , intent(in), optional :: proportions(:)
    real(dp), allocatable                       :: x(:)
    allocate(x(this % sources * this % width_on_this_image(size(u), this % targets)))
    call this % disassemble_reals(.true., u, x, proportions)
  end function split_along

  pure function average_along(this, x, proportions) result(u)
    class(correspondence), intent(in)           :: this
    real(dp)             , intent(in)           :: x(:)
    real(dp)             , intent(in), optional :: proportions(:)
    real(dp), allocatable                       :: u(:)
    allocate(u(this % targets * this % width_on_this_image(size(x), this % sources)))
    call this % assemble_reals(.true., x, u, proportions)
  end function average_along

  pure function sum_along(this, x, proportions) result(u)
    class(correspondence), intent(in)           :: this
    real(dp)             , intent(in)           :: x(:)
    real(dp)             , intent(in), optional :: proportions(:)
    real(dp), allocatable                       :: u(:)
    allocate(u(this % targets * this % width_on_this_image(size(x), this % sources)))
    call this % assemble_reals(.false., x, u, proportions)
  end function sum_along

  !===================================================================!
  ! Returns, for each target, whether any, or all, of the flags of its
  ! fibre are true, component by component, into a new array: pure,
  ! and local, so that on more than one image a share or a whole on
  ! every image is refused, as the transfers refuse it
  !===================================================================!

  pure function any_along(this, flags) result(into)
    class(correspondence), intent(in) :: this
    logical              , intent(in) :: flags(:)
    logical, allocatable              :: into(:)
    allocate(into(this % targets * this % width_on_this_image(size(flags), this % sources)))
    call this % reduce_flags(flags, into, every=.false.)
  end function any_along

  pure function all_along(this, flags) result(into)
    class(correspondence), intent(in) :: this
    logical              , intent(in) :: flags(:)
    logical, allocatable              :: into(:)
    allocate(into(this % targets * this % width_on_this_image(size(flags), this % sources)))
    call this % reduce_flags(flags, into, every=.true.)
  end function all_along

  !===================================================================!
  ! The fibre loop of the flags, written once for both tiers: into(t)
  ! is the all, when every is true, or else the any, of the flags of
  ! the fibre of t; an empty fibre is true for all and false for any
  !===================================================================!

  pure subroutine reduce_flags(this, flags, into, every)
    class(correspondence), intent(in)    :: this
    logical              , intent(in)    :: flags(:)
    logical              , intent(inout) :: into(:)
    logical              , intent(in)    :: every
    integer :: w, t, j
    w = width_of(size(flags), this % sources, size(into), this % targets)
    do t = 1, this % targets
       associate (sources => this % source_order(this % pair_start(t) : this % pair_start(t + 1) - 1))
         do j = 1, w
            if (every) then
               into((t - 1) * w + j) = all(flags((sources - 1) * w + j))
            else
               into((t - 1) * w + j) = any(flags((sources - 1) * w + j))
            end if
         end do
       end associate
    end do
  end subroutine reduce_flags

  !===================================================================!
  ! Reduces the values over each fibre to its largest or least value,
  ! integers or reals, of the width read from the sizes as the transfer
  ! reads it: a vector of k entries over one member is one value of
  ! width k. A target with no pair is left as it is, and over the
  ! images offers the value into has. Of a whole on every image, the
  ! largest or least over the images; of a share, the copies' values to
  ! their owners, reduced, and returned. Integers are reduced as reals,
  ! exact below 2**53.
  !===================================================================!

  impure subroutine maximum_reals(this, levels, into, starts, finishes)
    class(correspondence), intent(in)           :: this
    real(dp)             , intent(in)           :: levels(:)
    real(dp)             , intent(inout)        :: into(:)
    logical              , intent(in), optional :: starts, finishes
    call this % extremes(2, levels, into, starts, finishes)
  end subroutine maximum_reals

  impure subroutine minimum_reals(this, levels, into, starts, finishes)
    class(correspondence), intent(in)           :: this
    real(dp)             , intent(in)           :: levels(:)
    real(dp)             , intent(inout)        :: into(:)
    logical              , intent(in), optional :: starts, finishes
    call this % extremes(3, levels, into, starts, finishes)
  end subroutine minimum_reals

  impure subroutine maximum_integers(this, levels, into, starts, finishes)
    class(correspondence), intent(in)           :: this
    integer              , intent(in)           :: levels(:)
    integer              , intent(inout)        :: into(:)
    logical              , intent(in), optional :: starts, finishes
    real(dp), allocatable :: reduced(:)
    reduced = real(into, dp)
    call this % extremes(2, real(levels, dp), reduced, starts, finishes)
    into = nint(reduced)
  end subroutine maximum_integers

  impure subroutine minimum_integers(this, levels, into, starts, finishes)
    class(correspondence), intent(in)           :: this
    integer              , intent(in)           :: levels(:)
    integer              , intent(inout)        :: into(:)
    logical              , intent(in), optional :: starts, finishes
    real(dp), allocatable :: reduced(:)
    reduced = real(into, dp)
    call this % extremes(3, real(levels, dp), reduced, starts, finishes)
    into = nint(reduced)
  end subroutine minimum_integers

  !===================================================================!
  ! Reduces each fibre to its largest (by = 2) or least (by = 3) value,
  ! component by component, then over the images where the target set
  ! is spread over them
  !===================================================================!

  subroutine extremes(this, by, levels, into, starts, finishes)

    class(correspondence), intent(in)           :: this
    integer              , intent(in)           :: by
    real(dp)             , intent(in)           :: levels(:)
    real(dp)             , intent(inout)        :: into(:)
    logical              , intent(in), optional :: starts, finishes

    integer :: w, t, k, lo, hi
    logical :: first_half

    w = width_of(size(levels), this % sources, size(into), this % targets)
    first_half = .true.
    if (present(starts)) first_half = starts
    if (first_half) then
       do t = 1, this % targets
          hi = (t - 1) * w
          do k = this % pair_start(t), this % pair_start(t + 1) - 1
             lo = (this % source_order(k) - 1) * w
             if (k == this % pair_start(t)) then
                into(hi + 1:hi + w) = levels(lo + 1:lo + w)
             else if (by == 2) then
                into(hi + 1:hi + w) = max(into(hi + 1:hi + w), levels(lo + 1:lo + w))
             else
                into(hi + 1:hi + w) = min(into(hi + 1:hi + w), levels(lo + 1:lo + w))
             end if
          end do
       end do
    end if
    if (this % spreads_over_images()) call this % reduce_over_images(into(1:this % targets * w), by, starts, finishes)

  end subroutine extremes

  !===================================================================!
  ! Reduces logicals over each fibre, component by component, of the
  ! width read from the sizes: whether any, or all, of its sources are
  ! true; a target with no pair is false for any, true for all. Over
  ! the images, the same as the largest, or the least, of one for true
  ! and zero for false.
  !===================================================================!

  impure subroutine any_of(this, flags, into, starts, finishes)
    class(correspondence), intent(in)           :: this
    logical              , intent(in)           :: flags(:)
    logical              , intent(inout)        :: into(:)
    logical              , intent(in), optional :: starts, finishes
    real(dp), allocatable :: level(:)
    integer :: w
    logical :: first_half
    w = width_of(size(flags), this % sources, size(into), this % targets)
    first_half = .true.
    if (present(starts)) first_half = starts
    if (first_half) call this % reduce_flags(flags, into, every=.false.)
    if (.not. this % spreads_over_images()) return
    level = merge(1.0_dp, 0.0_dp, into(1:this % targets * w))
    call this % reduce_over_images(level, 2, starts, finishes)
    into(1:this % targets * w) = level == 1.0_dp
  end subroutine any_of

  impure subroutine all_of(this, flags, into, starts, finishes)
    class(correspondence), intent(in)           :: this
    logical              , intent(in)           :: flags(:)
    logical              , intent(inout)        :: into(:)
    logical              , intent(in), optional :: starts, finishes
    real(dp), allocatable :: level(:)
    integer :: w
    logical :: first_half
    w = width_of(size(flags), this % sources, size(into), this % targets)
    first_half = .true.
    if (present(starts)) first_half = starts
    if (first_half) call this % reduce_flags(flags, into, every=.true.)
    if (.not. this % spreads_over_images()) return
    level = merge(1.0_dp, 0.0_dp, into(1:this % targets * w))
    call this % reduce_over_images(level, 3, starts, finishes)
    into(1:this % targets * w) = level == 1.0_dp
  end subroutine all_of

  !===================================================================!
  ! Reduces each target's values over the images, by the largest (by =
  ! 2) or the least (by = 3), in two halves, of the width read from
  ! their count. Of a whole on every image: the finish, a reduction
  ! over the images. Of a share: the start posts the copies' values to
  ! their owners; the finish has each owner reduce them into its own
  ! and return the result to the copies.
  !===================================================================!

  subroutine reduce_over_images(this, values, by, starts, finishes)

    class(correspondence), intent(in)           :: this
    real(dp)             , intent(inout)        :: values(:)
    integer              , intent(in)           :: by
    logical              , intent(in), optional :: starts, finishes

    logical :: first_half, second_half
    integer :: at, w

    first_half  = .true.
    second_half = .true.
    if (present(starts))   first_half  = starts
    if (present(finishes)) second_half = finishes

    ! A whole on every image, reduced over the images
    if (.not. this % target_set % is_shared()) then
       if (.not. second_half) return
       if (by == 2) then
          call co_max(values)
       else
          call co_min(values)
       end if
       return
    end if

    ! A share: the round of the sum, with the largest or the least in
    ! place of the sum
    w  = width_of(size(values), this % targets, 0, 0)
    at = plan_of(this % target_set, w)
    if (first_half) call post(plans(at), values, owned=.false., width=w)
    if (second_half) then
       call take(plans(at), owned=.false., by=by, width=w, x=values)
       call post(plans(at), values, owned=.true., width=w)
       call take(plans(at), owned=.true., by=0, width=w, x=values)
    end if

  end subroutine reduce_over_images

  !===================================================================!
  ! Returns y = A x for a matrix stated by its pairs: the rows (this)
  ! read their pairs in place, each pair its column along a many-to-one
  ! and its weight, so that nothing is allocated; added to y when
  ! adding. The transpose exchanges the two correspondences.
  !
  !      x  --copy along columns-->  pairs  --times w-->  --sum along rows-->  y
  !===================================================================!

  pure subroutine rows_product(this, along, weights, x, into, adding)

    class(correspondence), intent(in)           :: this
    class(correspondence), intent(in)           :: along
    real(dp)             , intent(in)           :: weights(:), x(:)
    real(dp)             , intent(inout)        :: into(*)
    logical              , intent(in), optional :: adding

    logical :: adds
    integer :: nc, t, k, e, c, j

    if (size(weights) /= this % sources) error stop 'correspondence: one weight a pair'
    nc   = this % width_on_this_image(size(x), along % targets)
    adds = .false.
    if (present(adding)) adds = adding
    select type (along)
    class is (many_to_one)
       do t = 1, this % targets
          do j = 1, nc
             if (.not. adds) into((t - 1) * nc + j) = 0.0_dp
          end do
          do k = this % pair_start(t), this % pair_start(t + 1) - 1
             e = this % source_order(k)
             c = along % image_of(e)
             into((t - 1) * nc + 1 : t * nc) = into((t - 1) * nc + 1 : t * nc) + weights(e) * x((c - 1) * nc + 1 : c * nc)
          end do
       end do
    class default
       error stop 'correspondence: a product reads each pair''s column along a many-to-one'
    end select

  end subroutine rows_product

  !===================================================================!
  ! Sweeps the values in the order given: each target adds the sum over
  ! its pairs of weight times the value of the pair's source, read after
  ! every earlier target was written. A triangular solve and a forward
  ! pass over an acyclic graph are such sweeps; the transpose is the
  ! converse swept in the reverse order. The weight of a pair is a
  ! number, or a square block of the width of the values, which
  ! multiplies the source's components
  !===================================================================!

  pure subroutine sweep_numbers(this, weights, values, order)

    class(correspondence), intent(in)    :: this
    real(dp)             , intent(in)    :: weights(:)
    real(dp)             , intent(inout) :: values(:)
    integer              , intent(in)    :: order(:)

    integer :: nc, i, t, k, lo, hi

    if (size(weights) /= this % count()) error stop 'correspondence: one weight a pair'
    nc = this % width_on_this_image(size(values), this % targets)
    do i = 1, size(order)
       t  = order(i)
       hi = (t - 1) * nc
       do k = this % pair_start(t), this % pair_start(t + 1) - 1
          lo = (this % source_order(k) - 1) * nc
          values(hi + 1 : hi + nc) = values(hi + 1 : hi + nc) + weights(this % pair_at(k)) * values(lo + 1 : lo + nc)
       end do
    end do

  end subroutine sweep_numbers

  pure subroutine sweep_blocks(this, weights, values, order)

    class(correspondence), intent(in)    :: this
    real(dp)             , intent(in)    :: weights(:,:,:)
    real(dp)             , intent(inout) :: values(:)
    integer              , intent(in)    :: order(:)

    integer :: nc, i, t, k, lo, hi

    if (size(weights, 3) /= this % count()) error stop 'correspondence: one weight a pair'
    nc = this % width_on_this_image(size(values), this % targets)
    if (size(weights, 1) /= nc .or. size(weights, 2) /= nc) error stop 'correspondence: a block of the width of the values'
    do i = 1, size(order)
       t  = order(i)
       hi = (t - 1) * nc
       do k = this % pair_start(t), this % pair_start(t + 1) - 1
          lo = (this % source_order(k) - 1) * nc
          values(hi + 1 : hi + nc) = values(hi + 1 : hi + nc) + matmul(weights(:, :, this % pair_at(k)), values(lo + 1 : lo + nc))
       end do
    end do

  end subroutine sweep_blocks

  !===================================================================!
  ! Orders the pairs of a correspondence by target, once, when it is
  ! made: the count of each target's pairs accumulated into its start,
  ! then each pair placed, in the order of the pairs
  !===================================================================!

  pure subroutine index_pairs(this)

    class(correspondence), intent(inout) :: this

    integer, allocatable :: pair_source(:), pair_target(:)

    ! The pairs as each kind stores them, read in place where it
    ! stores them as arrays: a many-to-one's pairs are its sources
    select type (this)
    type is (many_to_one)
       call index_by_target(this % targets, this % image_of, [integer ::], .true., &
            & this % pair_start, this % source_order, this % pair_order)
    type is (many_to_many)
       call index_by_target(this % targets, this % target_of, this % source_of, .false., &
            & this % pair_start, this % source_order, this % pair_order)
    class default
       pair_source = this % pair_sources()
       pair_target = this % pair_targets()
       call index_by_target(this % targets, pair_target, pair_source, .false., &
            & this % pair_start, this % source_order, this % pair_order)
    end select

  end subroutine index_pairs

  !===================================================================!
  ! Orders the pairs by target, stably: the start of every target's
  ! fibre, and at each position the pair's source and the pair, the
  ! pair not stored where every pair is its own source. sources_given
  ! states that the pairs' sources are the pairs themselves, so that
  ! pair_source is not read. The one counting kernel: every
  ! correspondence indexes its pairs by it, and a caller that groups
  ! values by a key reads it directly
  !===================================================================!

  pure subroutine index_by_target(targets, pair_target, pair_source, sources_given, pair_start, source_order, pair_order)

    integer             , intent(in)    :: targets
    integer             , intent(in)    :: pair_target(:), pair_source(:)
    logical             , intent(in)    :: sources_given
    integer, allocatable, intent(inout) :: pair_start(:), source_order(:), pair_order(:)

    integer, allocatable :: next(:)
    integer              :: p, t, n
    logical              :: own

    n = size(pair_target)
    if (allocated(pair_start)) deallocate(pair_start)
    if (allocated(source_order)) deallocate(source_order)
    if (allocated(pair_order)) deallocate(pair_order)
    allocate(pair_start(targets + 1), source=0)
    do p = 1, n
       pair_start(pair_target(p) + 1) = pair_start(pair_target(p) + 1) + 1
    end do
    pair_start(1) = 1
    do t = 1, targets
       pair_start(t + 1) = pair_start(t + 1) + pair_start(t)
    end do

    ! where every pair is its own source (a many-to-one, a one-to-one)
    ! the pairs in order are the sources in order, and are not stored
    own = sources_given
    if (.not. own) then
       own = .true.
       do p = 1, size(pair_source)
          if (pair_source(p) /= p) then
             own = .false.
             exit
          end if
       end do
    end if
    allocate(source_order(n), next(targets))
    if (.not. own) allocate(pair_order(n))
    next = pair_start(1:targets)
    if (own) then
       do p = 1, n
          source_order(next(pair_target(p))) = p
          next(pair_target(p)) = next(pair_target(p)) + 1
       end do
    else
       do p = 1, n
          pair_order(next(pair_target(p)))   = p
          source_order(next(pair_target(p))) = pair_source(p)
          next(pair_target(p)) = next(pair_target(p)) + 1
       end do
    end if

  end subroutine index_by_target

  !===================================================================!
  ! Returns labels renumbered compactly in order of first appearance:
  ! mapped(i) is the compact label of label(i), and representative(j)
  ! the original label of the compact label j: the many-to-one from
  ! the positions onto the labels they read, its targets numbered by
  ! first appearance. The labels may be any integers.
  !
  !      label            7  3  7  9
  !      mapped           1  2  1  3
  !      representative   7  3  9
  !===================================================================!

  pure subroutine compact_labels(label, mapped, representative)

    integer             , intent(in)  :: label(:)
    integer, allocatable, intent(out) :: mapped(:), representative(:)

    integer, allocatable :: distinct(:)
    integer              :: i, at, n

    allocate(mapped(size(label)), distinct(size(label)))
    n = 0
    do i = 1, size(label)
       at = 0
       if (n > 0) at = findloc(distinct(1:n), label(i), dim=1)
       if (at == 0) then
          n = n + 1
          distinct(n) = label(i)
          at = n
       end if
       mapped(i) = at
    end do
    representative = distinct(1:n)

  end subroutine compact_labels

  !===================================================================!
  ! Retains each member of every fibre once, at its first appearance:
  ! the fibres the positions start(f) .. start(f + 1) - 1, member(k)
  ! the member at position k, a member below one passed over. Returns
  ! the start of every fibre among the retained positions, the retained
  ! positions in order, and, if requested, the place among the retained of
  ! every position's member (zero where passed over). One mark a
  ! member, the fibre that last retained it, so that no fibre clears its
  ! marks. The second counting kernel, beside index_by_target
  !===================================================================!

  pure subroutine distinct_in_fibres(start, member, members, distinct_start, first_at, place_of)

    integer             , intent(in)            :: start(:), member(:), members
    integer, allocatable, intent(out)           :: distinct_start(:), first_at(:)
    integer, allocatable, intent(out), optional :: place_of(:)

    integer, allocatable :: marked_by(:), place(:)
    integer              :: f, k, m, n

    allocate(distinct_start(size(start)), first_at(size(member)))
    allocate(marked_by(max(members, 1)), source=0)
    allocate(place(max(members, 1)))
    if (present(place_of)) allocate(place_of(size(member)), source=0)
    n = 0
    do f = 1, size(start) - 1
       distinct_start(f) = n + 1

       ! Each member of the fibre retained once, its place among the retained
       do k = start(f), start(f + 1) - 1
          m = member(k)
          if (m < 1) cycle
          if (marked_by(m) /= f) then
             marked_by(m) = f
             n            = n + 1
             place(m)     = n
             first_at(n)   = k
          end if
          if (present(place_of)) place_of(k) = place(m)
       end do

    end do
    distinct_start(size(start)) = n + 1
    first_at = first_at(1:n)

  end subroutine distinct_in_fibres

  !===================================================================!
  ! Creates the one-to-one correspondence of a permutation: of(s) is
  ! the target of source s, every target the image of exactly one
  ! source, from one finite set to another of the same count
  !===================================================================!

  type(one_to_one) function create_one_to_one(of, from, to) result(this)

    integer         , intent(in) :: of(:)
    type(finite_set), intent(in) :: from
    type(finite_set), intent(in) :: to

    ! The permutation checked and indexed from the counts, then the sets named
    this = create_one_to_one_from_counts(of, from % num_members(), to % num_members())
    call this % name_sets(from, to)

  end function create_one_to_one

  !===================================================================!
  ! Creates the one-to-one correspondence of a permutation between two
  ! sets that have no identity of their own, from their counts
  !===================================================================!

  pure type(one_to_one) function create_one_to_one_from_counts(of, from, to) result(this)

    integer, intent(in) :: of(:)
    integer, intent(in) :: from
    integer, intent(in) :: to

    integer, allocatable :: times(:)
    integer              :: s

    ! A permutation: as many targets as sources, each reached once
    if (size(of) /= from .or. from /= to) error stop 'one_to_one: the sources and the targets are not of one count'
    allocate(times(to), source=0)
    do s = 1, size(of)
       if (of(s) < 1 .or. of(s) > to) error stop 'one_to_one: a source has no target'
       times(of(s)) = times(of(s)) + 1
    end do
    if (any(times /= 1)) error stop 'one_to_one: a target is not the image of exactly one source'

    this % target_of = of
    this % sources   = from
    this % targets   = to
    call this % index_pairs()

  end function create_one_to_one_from_counts

  !===================================================================!
  ! Returns the number of pairs of a one-to-one, one a source
  !===================================================================!

  pure integer function one_to_one_count(this) result(pairs)

    class(one_to_one), intent(in) :: this

    pairs = this % sources

  end function one_to_one_count

  !===================================================================!
  ! Returns the source of every pair of a one-to-one, the sources in
  ! order
  !===================================================================!

  pure function one_to_one_pair_sources(this) result(members)

    class(one_to_one), intent(in) :: this
    integer, allocatable          :: members(:)

    integer :: s

    members = [(s, s = 1, this % sources)]

  end function one_to_one_pair_sources

  !===================================================================!
  ! Returns the target of every pair of a one-to-one
  !===================================================================!

  pure function one_to_one_pair_targets(this) result(members)

    class(one_to_one), intent(in) :: this
    integer, allocatable          :: members(:)

    members = this % target_of

  end function one_to_one_pair_targets

  !===================================================================!
  ! Returns the converse of a one-to-one: its inverse
  !===================================================================!

  function one_to_one_converse(this) result(dual)

    class(one_to_one), intent(in)      :: this
    class(correspondence), allocatable :: dual

    integer :: s

    ! The inverse permutation, from the targets to the sources
    allocate(one_to_one :: dual)
    select type (dual)
    type is (one_to_one)
       allocate(dual % target_of(this % sources))
       do s = 1, this % sources
          dual % target_of(this % target_of(s)) = s
       end do
       dual % source_set = this % target_set
       dual % target_set = this % source_set
       dual % sources    = this % targets
       dual % targets    = this % sources
       dual % identified = this % identified
       call dual % index_pairs()
    end select

  end function one_to_one_converse

  !===================================================================!
  ! Creates the many-to-one correspondence of an image map, from its
  ! sources, to its targets: of(s) is the image of source s, from is
  ! the number of sources and to the number of targets. A target may
  ! have no source; a source without an image among 1..to stops the
  ! program.
  !===================================================================!

  pure type(many_to_one) function create(of, from, to) result(this)

    integer, intent(in) :: of(:)
    integer, intent(in) :: from
    integer, intent(in) :: to

    ! Every source has one image among the targets
    if (from /= size(of)) error stop 'many_to_one: the image map is not of every source'
    if (to < 0) error stop 'many_to_one: the number of targets is negative'
    if (from > 0) then
       if (any(of < 1) .or. any(of > to)) then
          error stop 'many_to_one: a source has no image among 1..to'
       end if
    end if
    this % image_of = of
    this % sources  = from
    this % targets  = to

    ! The pairs ordered by target, each preimage in the order of the
    ! sources
    call this % index_pairs()

  end function create

  !===================================================================!
  ! Creates the many-to-one correspondence of an image map between two
  ! finite sets: of(s) is the image of source s, from the set of the
  ! sources, to the set of the targets
  !===================================================================!

  type(many_to_one) function create_between(of, from, to) result(this)

    integer         , intent(in) :: of(:)
    type(finite_set), intent(in) :: from
    type(finite_set), intent(in) :: to

    ! The pairs, as from the counts of the two sets
    this = create(of, from % num_members(), to % num_members())

    ! The sets they relate
    call this % name_sets(from, to)

  end function create_between

  !===================================================================!
  ! Returns the number of pairs of a many-to-one, one a source
  !===================================================================!

  pure integer function many_to_one_count(this) result(pairs)

    class(many_to_one), intent(in) :: this

    pairs = this % sources

  end function many_to_one_count

  !===================================================================!
  ! Returns the source of every pair of a many-to-one, the sources in
  ! order
  !===================================================================!

  pure function many_to_one_pair_sources(this) result(members)

    class(many_to_one), intent(in) :: this
    integer, allocatable           :: members(:)

    integer :: s

    members = [(s, s = 1, this % sources)]

  end function many_to_one_pair_sources

  !===================================================================!
  ! Returns the target of every pair of a many-to-one, the image of
  ! every source
  !===================================================================!

  pure function many_to_one_pair_targets(this) result(members)

    class(many_to_one), intent(in) :: this
    integer, allocatable           :: members(:)

    members = this % image_of

  end function many_to_one_pair_targets

  !===================================================================!
  ! Returns the converse of a many-to-one: the one-to-many that reads
  ! it the other way
  !===================================================================!

  function many_to_one_converse(this) result(dual)

    class(many_to_one), intent(in)     :: this
    class(correspondence), allocatable :: dual

    allocate(one_to_many :: dual)
    select type (dual)
    type is (one_to_many)
       dual % reversed   = this
       dual % source_set = this % target_set
       dual % target_set = this % source_set
       dual % sources    = this % targets
       dual % targets    = this % sources
       dual % identified = this % identified
       call dual % index_pairs()
    end select

  end function many_to_one_converse

  !===================================================================!
  ! Returns the image of a source: its one target
  !===================================================================!

  pure integer function image(this, source)

    class(many_to_one), intent(in) :: this
    integer           , intent(in) :: source

    image = this % image_of(source)

  end function image

  !===================================================================!
  ! Creates the one-to-many correspondence in which of(t) is the one
  ! source of target t, from the set of the sources, to the set of the
  ! targets: the converse of the many-to-one of the same map
  !===================================================================!

  type(one_to_many) function create_one_to_many(of, from, to) result(this)

    integer         , intent(in) :: of(:)
    type(finite_set), intent(in) :: from
    type(finite_set), intent(in) :: to

    this % reversed = create_between(of, to, from)
    call this % name_sets(from, to)
    call this % index_pairs()

  end function create_one_to_many

  !===================================================================!
  ! Returns the number of pairs of a one-to-many, one a target
  !===================================================================!

  pure integer function one_to_many_count(this) result(pairs)

    class(one_to_many), intent(in) :: this

    pairs = this % reversed % count()

  end function one_to_many_count

  !===================================================================!
  ! Returns the source of every pair of a one-to-many: the many-to-one's
  ! targets
  !===================================================================!

  pure function one_to_many_pair_sources(this) result(members)

    class(one_to_many), intent(in) :: this
    integer, allocatable           :: members(:)

    members = this % reversed % pair_targets()

  end function one_to_many_pair_sources

  !===================================================================!
  ! Returns the target of every pair of a one-to-many: the many-to-one's
  ! sources
  !===================================================================!

  pure function one_to_many_pair_targets(this) result(members)

    class(one_to_many), intent(in) :: this
    integer, allocatable           :: members(:)

    members = this % reversed % pair_sources()

  end function one_to_many_pair_targets

  !===================================================================!
  ! Returns the converse of a one-to-many: the many-to-one it reads
  !===================================================================!

  function one_to_many_converse(this) result(dual)

    class(one_to_many), intent(in)     :: this
    class(correspondence), allocatable :: dual

    allocate(dual, source=this % reversed)

  end function one_to_many_converse

  !===================================================================!
  ! Creates the many-to-many correspondence of its pairs: of(1, p) is
  ! the source and of(2, p) the target of pair p, from one finite set
  ! to another
  !===================================================================!

  type(many_to_many) function create_many_to_many(of, from, to) result(this)

    integer         , intent(in) :: of(:, :)
    type(finite_set), intent(in) :: from
    type(finite_set), intent(in) :: to

    ! Every pair joins a source to a target
    if (size(of, 1) /= 2) error stop 'many_to_many: each pair is a source and a target'
    if (size(of, 2) > 0) then
       if (any(of(1, :) < 1) .or. any(of(1, :) > from % num_members())) &
            & error stop 'many_to_many: a pair has no source among the sources'
       if (any(of(2, :) < 1) .or. any(of(2, :) > to % num_members())) &
            & error stop 'many_to_many: a pair has no target among the targets'
    end if

    this % source_of = of(1, :)
    this % target_of = of(2, :)
    call this % name_sets(from, to)
    call this % index_pairs()

  end function create_many_to_many

  !===================================================================!
  ! Returns the number of pairs of a many-to-many
  !===================================================================!

  pure integer function many_to_many_count(this) result(pairs)

    class(many_to_many), intent(in) :: this

    pairs = 0
    if (allocated(this % source_of)) pairs = size(this % source_of)

  end function many_to_many_count

  !===================================================================!
  ! Returns the source of every pair of a many-to-many
  !===================================================================!

  pure function many_to_many_pair_sources(this) result(members)

    class(many_to_many), intent(in) :: this
    integer, allocatable            :: members(:)

    members = this % source_of

  end function many_to_many_pair_sources

  !===================================================================!
  ! Returns the target of every pair of a many-to-many
  !===================================================================!

  pure function many_to_many_pair_targets(this) result(members)

    class(many_to_many), intent(in) :: this
    integer, allocatable            :: members(:)

    members = this % target_of

  end function many_to_many_pair_targets

  !===================================================================!
  ! Returns the converse of a many-to-many: the same pairs, each source
  ! and target exchanged
  !===================================================================!

  function many_to_many_converse(this) result(dual)

    class(many_to_many), intent(in)    :: this
    class(correspondence), allocatable :: dual

    allocate(many_to_many :: dual)
    select type (dual)
    type is (many_to_many)
       dual % source_of  = this % target_of
       dual % target_of  = this % source_of
       dual % source_set = this % target_set
       dual % target_set = this % source_set
       dual % sources    = this % targets
       dual % targets    = this % sources
       dual % identified = this % identified
       call dual % index_pairs()
    end select

  end function many_to_many_converse

  !===================================================================!
  ! Creates the many-to-many correspondence of padded lists: source s
  ! paired with the first counts(s) entries of column s of lists, in
  ! their order, the targets numbered 1 .. to
  !
  !      lists      | 4  2 |      counts  2  1      pairs  (1, 4)
  !                 | 7  0 |                               (1, 7)
  !                                                        (2, 2)
  !===================================================================!

  pure type(many_to_many) function create_many_to_many_of_lists(lists, counts, to) result(this)

    integer, intent(in) :: lists(:, :)
    integer, intent(in) :: counts(:)
    integer, intent(in) :: to

    integer :: s, k

    this = create_many_to_many_from_counts(reshape([[((s, k = 1, counts(s)), s = 1, size(counts))], &
         & [(lists(1:counts(s), s), s = 1, size(counts))]], [2, sum(counts)], order=[2, 1]), size(counts), to)

  end function create_many_to_many_of_lists

  !===================================================================!
  ! Creates the many-to-many correspondence of its pairs between two
  ! sets that have no identity of their own, from their counts
  !===================================================================!

  pure type(many_to_many) function create_many_to_many_from_counts(of, from, to) result(this)

    integer, intent(in) :: of(:, :)
    integer, intent(in) :: from
    integer, intent(in) :: to

    if (size(of, 1) /= 2) error stop 'many_to_many: each pair is a source and a target'
    if (size(of, 2) > 0) then
       if (any(of(1, :) < 1) .or. any(of(1, :) > from)) error stop 'many_to_many: a pair has no source among the sources'
       if (any(of(2, :) < 1) .or. any(of(2, :) > to)) error stop 'many_to_many: a pair has no target among the targets'
    end if
    this % source_of = of(1, :)
    this % target_of = of(2, :)
    this % sources   = from
    this % targets   = to
    call this % index_pairs()

  end function create_many_to_many_from_counts

  !===================================================================!
  ! Returns the identity on n members: each its own target. Everywhere,
  ! from n members local to this image onto n members every image
  ! names alike, so that an act along it is one reduction over the
  ! images; a vector of k entries over one member is one value of
  ! width k.
  !
  !      over_images = identity(1, everywhere=.true.)
  !      call over_images % sum([a], into=sums, proportions=[1.0_dp])
  !===================================================================!

  type(one_to_one) function identity(n, everywhere)

    integer, intent(in)           :: n
    logical, intent(in), optional :: everywhere

    integer :: i

    identity = create_one_to_one_from_counts([(i, i = 1, n)], n, n)
    if (.not. present(everywhere)) return
    if (everywhere) call identity % name_sets(finite_set(n), finite_set(n, everywhere=.true.))

  end function identity

  !===================================================================!
  ! Returns the collapse of n members onto one
  !===================================================================!

  pure type(many_to_one) function collapse(n)

    integer, intent(in) :: n

    collapse = create(spread(1, 1, n), n, 1)

  end function collapse

  !===================================================================!
  ! Returns the product of two correspondences: a pair for every two
  ! pairs, the outer index slowest, at source (s1 - 1) ns2 + s2 and
  ! target (t1 - 1) nt2 + t2; a many-to-one when both factors are
  !
  !      blocks of width w        product(c, identity(w))
  !      nodes of quadrature      product(element_nodes, collapse(nq))
  !===================================================================!

  function correspondence_product(outer, inner) result(pairs)

    class(correspondence), intent(in)  :: outer, inner
    class(correspondence), allocatable :: pairs

    integer, allocatable :: s1(:), t1(:), s2(:), t2(:), of(:, :)
    integer              :: a, b, n

    s1 = outer % pair_sources()
    t1 = outer % pair_targets()
    s2 = inner % pair_sources()
    t2 = inner % pair_targets()
    allocate(of(2, size(s1) * size(s2)))
    n = 0
    do a = 1, size(s1)
       do b = 1, size(s2)
          n = n + 1
          of(1, n) = (s1(a) - 1) * inner % sources + s2(b)
          of(2, n) = (t1(a) - 1) * inner % targets + t2(b)
       end do
    end do
    select type (outer)
    class is (many_to_one)
       select type (inner)
       class is (many_to_one)
          ! each source one pair, the pairs in the order of the sources
          allocate(pairs, source=create(of(2, :), outer % sources * inner % sources, outer % targets * inner % targets))
       end select
    end select
    if (.not. allocated(pairs)) allocate(pairs, source=create_many_to_many_from_counts(of, &
         & outer % sources * inner % sources, outer % targets * inner % targets))

    ! The product of two named sets is a set of its own, with an identity of its own
    if (outer % identified .and. inner % identified) then
       call pairs % name_sets(product_set(outer % source_set, inner % source_set), &
            & product_set(outer % target_set, inner % target_set))
    end if

  end function correspondence_product

  !===================================================================!
  ! Returns the product of two named sets, with an identity of its own, of the product
  ! of their counts
  !===================================================================!

  function product_set(outer, inner) result(set)

    type(finite_set), intent(in) :: outer, inner
    type(finite_set)             :: set

    set = finite_set(outer % num_members() * inner % num_members())

  end function product_set

  !===================================================================!
  ! Composes two correspondences: a pair s -> u for every path s -> t
  ! -> u, first then second, and the pair of each that the path takes,
  ! so that the weights of a path are the product of its two pairs'
  !===================================================================!

  subroutine compose(first, second, paths, first_pair, second_pair)

    class(correspondence), intent(in)  :: first, second
    type(many_to_many)   , intent(out) :: paths
    integer, allocatable , intent(out) :: first_pair(:), second_pair(:)

    type(many_to_one)    :: by_source
    integer, allocatable :: s1(:), t1(:), s2(:), t2(:), of(:, :)
    integer              :: a, k, n

    if (first % targets /= second % sources) error stop 'compose: the first ends where the second begins'
    s1 = first % pair_sources()
    t1 = first % pair_targets()
    s2 = second % pair_sources()
    t2 = second % pair_targets()

    ! The second's pairs by their source, read for each first pair
    by_source = create(s2, size(s2), second % sources)
    n = 0
    do a = 1, size(t1)
       n = n + by_source % multiplicity(t1(a))
    end do
    allocate(of(2, n), first_pair(n), second_pair(n))
    n = 0
    do a = 1, size(t1)
       do k = by_source % preimage_first(t1(a)), by_source % preimage_first(t1(a) + 1) - 1
          n = n + 1
          first_pair(n)  = a
          second_pair(n) = by_source % source_at(k)
          of(:, n)       = [s1(a), t2(second_pair(n))]
       end do
    end do
    paths = create_many_to_many_from_counts(of, first % sources, second % targets)

    ! The paths run from the first's sources to the second's targets
    if (first % identified .and. second % identified) call paths % name_sets(first % source_set, second % target_set)

  end subroutine compose

  !===================================================================!
  ! States the distinct pairs of a correspondence, ordered by target
  ! and first appearance, and the map from every pair onto its
  ! distinct one, along which the weights of repeated pairs combine
  ! by an extensive assembly
  !===================================================================!

  subroutine distinct(pairs, unique, onto)

    class(correspondence), intent(in)  :: pairs
    type(many_to_many)   , intent(out) :: unique
    type(many_to_one)    , intent(out) :: onto

    integer, allocatable :: distinct_start(:), first_at(:), place_of(:), image_of(:), of(:, :)
    integer              :: t, k, n

    ! Each source of every target's fibre once, at its first appearance
    call distinct_in_fibres(pairs % pair_start, pairs % source_order, pairs % sources, &
         & distinct_start, first_at, place_of)
    n = size(first_at)
    allocate(of(2, n), image_of(pairs % count()))
    do t = 1, pairs % targets
       do k = distinct_start(t), distinct_start(t + 1) - 1
          of(:, k) = [pairs % source_order(first_at(k)), t]
       end do
    end do
    do k = 1, pairs % count()
       image_of(pairs % pair_at(k)) = place_of(k)
    end do
    unique = create_many_to_many_from_counts(of, pairs % sources, pairs % targets)
    onto   = create(image_of, pairs % count(), n)

    ! The distinct pairs relate the same two sets
    if (pairs % identified) call unique % name_sets(pairs % source_set, pairs % target_set)

  end subroutine distinct

  !===================================================================!
  ! Returns the pairs a mask allows, between the same two sets: a
  ! partial map, a subset of rows or of columns
  !===================================================================!

  function restrict(pairs, allowed) result(part)

    class(correspondence), intent(in) :: pairs
    logical              , intent(in) :: allowed(:)
    type(many_to_many)                :: part

    integer, allocatable :: s(:), t(:)

    if (size(allowed) /= pairs % count()) error stop 'restrict: one choice a pair'
    s = pack(pairs % pair_sources(), allowed)
    t = pack(pairs % pair_targets(), allowed)
    part = create_many_to_many_from_counts(reshape([s, t], [2, size(s)], order=[2, 1]), pairs % sources, pairs % targets)
    if (pairs % identified) then
       part % source_set = pairs % source_set
       part % target_set = pairs % target_set
       part % identified = .true.
    end if

  end function restrict


  !===================================================================!
  ! Posts a round of a share's traffic: the owned members each
  ! neighbour has copies of (owned), or the copies to their owners,
  ! each member's width entries written into this image's region of the
  ! box, in the buffer of the next round. The segments are consecutive
  ! in the members named, so a member's entries sit at its place among
  ! them, scaled by the width.
  !===================================================================!

  subroutine post(plan, x, owned, width)

    type(traffic), intent(inout) :: plan
    real(dp)     , intent(in)    :: x(:)
    logical      , intent(in)    :: owned
    integer      , intent(in)    :: width

    integer :: shift

    plan % round = plan % round + 1
    shift = plan % base + mod(plan % round, 2) * plan % length
    if (owned) then
       call post_members(plan % owned_at)
    else
       call post_members(plan % copy_at)
    end if

  contains

    ! Each member named, its entries into the box at its place
    subroutine post_members(at)
      integer, intent(in) :: at(:)
      integer             :: i
      do i = 1, size(at)
         box(shift + (i - 1) * width + 1:shift + i * width) = x((at(i) - 1) * width + 1:at(i) * width)
      end do
    end subroutine post_members

  end subroutine post

  !===================================================================!
  ! Takes the round posted, owned naming what was posted: after one
  ! synchronization with the neighbours, each neighbour's segment for
  ! this image read from its box, its owned members into this image's
  ! copies (owned), or its copies into this image's owned members, each
  ! member width entries. Without x, the owners' values go into the
  ! halo, in the order of the copies; with x, into its entries, written
  ! (by = 0), added (by = 1), or reduced to the largest (by = 2) or the
  ! least (by = 3), the halo the segment's buffer.
  !
  !      owner q            box of q: [ owned for p | ... ]
  !      copies on p        halo or x(copy_at) <- box(...)[q]
  !===================================================================!

  subroutine take(plan, owned, by, width, x)

    type(traffic), intent(inout)           :: plan
    logical      , intent(in)              :: owned
    integer      , intent(in)              :: by, width
    real(dp)     , intent(inout), optional :: x(:)

    integer :: shift

    if (size(plan % neighbours) == 0) return
    shift = plan % base + mod(plan % round, 2) * plan % length
    sync images(plan % neighbours)

    ! The neighbour's owned members, posted for this image, into its
    ! copies; or its copies into this image's owned members
    if (owned) then
       call take_segments(plan % copy_first, plan % copy_at, plan % remote_owned_first)
    else
       call take_segments(plan % owned_first, plan % owned_at, plan % remote_copy_first)
    end if

  contains

    ! Each neighbour's segment for this image, read from its box into
    ! the halo, or into the entries of the members named
    subroutine take_segments(first, at, remote_first)
      integer, intent(in) :: first(:), at(:), remote_first(:)
      integer             :: k, a, b, ra, m, i, lo, hi
      do k = 1, size(plan % neighbours)
         a = first(k)
         b = first(k + 1) - 1
         if (b < a) cycle
         m  = (b - a + 1) * width
         ra = shift + (remote_first(k) - 1) * width + 1
         if (.not. present(x)) then
            call read_remote(box, ra, ra + m - 1, plan % neighbours(k), plan % halo((a - 1) * width + 1:))
            cycle
         end if
         call read_remote(box, ra, ra + m - 1, plan % neighbours(k), plan % halo)
         do i = a, b
            lo = (at(i) - 1) * width
            hi = (i - a) * width
            select case (by)
            case (1)
               x(lo + 1:lo + width) = x(lo + 1:lo + width) + plan % halo(hi + 1:hi + width)
            case (2)
               x(lo + 1:lo + width) = max(x(lo + 1:lo + width), plan % halo(hi + 1:hi + width))
            case (3)
               x(lo + 1:lo + width) = min(x(lo + 1:lo + width), plan % halo(hi + 1:hi + width))
            case default
               x(lo + 1:lo + width) = plan % halo(hi + 1:hi + width)
            end select
         end do
      end do
    end subroutine take_segments

  end subroutine take

  !===================================================================!
  ! Returns the place of a share's traffic among the plans, of the set
  ! alone, formed by its first act, by every image at once, for the
  ! widest values the images move in it. A later act on wider values
  ! than its region was formed for is refused: the region is not grown
  ! on one image alone.
  !===================================================================!

  function plan_of(set, width) result(at)

    class(finite_set), intent(in) :: set
    integer          , intent(in) :: width
    integer                       :: at

    type(traffic), allocatable :: grown(:)

    if (allocated(plans)) then
       do at = 1, size(plans)
          if (plans(at) % members /= set % num_members()) cycle
          if (.not. plans(at) % set % same_set(set)) cycle
          if (width > plans(at) % width) then
             error stop 'correspondence: a share moves values wider than its traffic was formed for; &
                  &its first act moves the widest values'
          end if
          return
       end do
       allocate(grown(size(plans) + 1))
       grown(1:size(plans)) = plans
       call move_alloc(grown, plans)
    else
       allocate(plans(1))
    end if
    at = size(plans)
    plans(at) = traffic_of(set, width)

  end function plan_of

  !===================================================================!
  ! Forms the traffic of a share, by every image at once: each image
  ! names its copies to their owners, atomically reserving its place
  ! in each owner's requests; each owner finds there the images that
  ! have copies of its members; the neighbours are the two together,
  ! and each publishes where its segments begin, in members. The width
  ! of the region is the largest the images name, so that an image
  ! with no members, which reads no width from its values, agrees with
  ! its neighbours. Nothing is the length of the whole or of the
  ! images.
  !===================================================================!

  function traffic_of(set, width) result(plan)

    class(finite_set), intent(in) :: set
    integer          , intent(in) :: width
    type(traffic)                 :: plan

    integer , allocatable :: whole(:), owner(:), owners_of_copies(:), offset(:), named(:), requesters(:)
    integer , allocatable :: request_first(:), table(:)
    real(dp), allocatable :: published(:)
    integer               :: me, n, nn, q, k, j, i, pos, count_of, arrived, largest, length, position, w
    integer(atomic_kind)  :: need

    me    = this_image()
    whole = set % whole_members()
    owner = set % owners(me)
    n     = size(whole)
    plan % set     = set
    plan % members = n
    do i = 1, n
       if (set % position_of(whole(i)) /= i) error stop 'correspondence: a share names a whole member twice'
    end do

    ! The width of the region, the largest the images name
    w = width
    call co_max(w)
    plan % width = w

    ! The owners of this image's copies, each one's place reserved
    owners_of_copies = distinct_ascending(pack(owner, owner /= me))
    allocate(offset(size(owners_of_copies)))
    call atomic_define(incoming, 0_atomic_kind)
    sync all
    do k = 1, size(owners_of_copies)
       count_of = count(owner == owners_of_copies(k))
       offset(k) = int(reserve(incoming, owners_of_copies(k), count_of + 2))
    end do
    sync all
    call atomic_ref(need, incoming)
    arrived  = int(need)
    largest  = max(arrived, 1)
    call co_max(largest)
    if (allocated(requests)) then
       if (size(requests) < largest) deallocate(requests)
    end if
    if (.not. allocated(requests)) allocate(requests(largest)[*])

    ! Each copy named to its owner, in this image's order
    do k = 1, size(owners_of_copies)
       named = pack(whole, owner == owners_of_copies(k))
       call put_remote(requests, offset(k) + 1, [me, size(named), named], owners_of_copies(k))
    end do
    sync all

    ! The images that have copies of this image's members, ascending,
    ! and where each one's request begins
    allocate(requesters(0), request_first(0))
    pos = 1
    do while (pos <= arrived)
       requesters    = [requesters, requests(pos)]
       request_first = [request_first, pos]
       pos = pos + requests(pos + 1) + 2
    end do

    ! The neighbours: the owners of the copies and the requesters
    plan % neighbours = distinct_ascending([owners_of_copies, requesters])
    nn = size(plan % neighbours)
    allocate(plan % owned_first(nn + 1), plan % copy_first(nn + 1))
    allocate(plan % owned_at(0), plan % copy_at(0))
    allocate(plan % slot(n), source=0)
    plan % owned_first(1) = 1
    plan % copy_first(1)  = 1
    do k = 1, nn
       q = plan % neighbours(k)

       ! The members this image owns of which q has copies, in q's order
       j = findloc(requesters, q, dim=1)
       if (j > 0) then
          pos = request_first(j)
          do i = 1, requests(pos + 1)
             position = set % position_of(requests(pos + 1 + i))
             if (position == 0) error stop 'correspondence: a copy names a member its owner does not have'
             if (owner(position) /= me) error stop 'correspondence: a copy names an owner that does not own it'
             plan % owned_at = [plan % owned_at, position]
          end do
       end if
       plan % owned_first(k + 1) = size(plan % owned_at) + 1

       ! The members this image has as copies of q's, in its order, and
       ! each copy's slot in the halo
       do position = 1, n
          if (owner(position) /= q) cycle
          plan % copy_at = [plan % copy_at, position]
          plan % slot(position) = size(plan % copy_at)
       end do
       plan % copy_first(k + 1) = size(plan % copy_at) + 1
    end do

    ! The halo, allocated once for the widest values: the copies'
    ! values, and the buffer of every segment taken
    allocate(plan % halo(max(size(plan % owned_at), size(plan % copy_at), 1) * w))

    ! This share's region of the box, at the same base on every image
    length = max(max(size(plan % owned_at), size(plan % copy_at)) * w, 1 + 5 * nn)
    call co_max(length)
    plan % length = length
    plan % base   = box_length
    box_length    = box_length + 2 * length
    if (allocated(box)) then
       if (size(box) < box_length) deallocate(box)
    end if
    if (.not. allocated(box)) allocate(box(box_length)[*])

    ! Each image's segments published: its neighbours, and where its
    ! owned members and its copies for each begin and how many
    box(plan % base + 1) = real(nn, dp)
    do k = 1, nn
       box(plan % base + 1 + 5 * (k - 1) + 1) = real(plan % neighbours(k), dp)
       box(plan % base + 1 + 5 * (k - 1) + 2) = real(plan % owned_first(k), dp)
       box(plan % base + 1 + 5 * (k - 1) + 3) = real(plan % owned_first(k + 1) - plan % owned_first(k), dp)
       box(plan % base + 1 + 5 * (k - 1) + 4) = real(plan % copy_first(k), dp)
       box(plan % base + 1 + 5 * (k - 1) + 5) = real(plan % copy_first(k + 1) - plan % copy_first(k), dp)
    end do
    if (nn > 0) sync images(plan % neighbours)
    allocate(plan % remote_owned_first(nn), plan % remote_copy_first(nn))
    allocate(published(length))
    do k = 1, nn
       q = plan % neighbours(k)
       call read_remote(box, plan % base + 1, plan % base + 1, q, published)
       j = nint(published(1))
       call read_remote(box, plan % base + 2, plan % base + 1 + 5 * j, q, published)
       table = nint(published(1:5 * j))
       i = findloc(table(1::5), me, dim=1)
       if (i == 0) error stop 'correspondence: a neighbour does not name this image among its neighbours'

       ! Its owned members for this image are this image's copies of
       ! its members, and the converse
       if (table(5 * (i - 1) + 3) /= plan % copy_first(k + 1) - plan % copy_first(k) .or. &
            & table(5 * (i - 1) + 5) /= plan % owned_first(k + 1) - plan % owned_first(k)) then
          error stop 'correspondence: a share receives from a neighbour what the neighbour does not send to it'
       end if
       plan % remote_owned_first(k) = table(5 * (i - 1) + 2)
       plan % remote_copy_first(k)  = table(5 * (i - 1) + 4)
    end do

    ! Every neighbour read before the region is written again
    if (nn > 0) sync images(plan % neighbours)

  end function traffic_of

  !===================================================================!
  ! Returns the members other images send to this one, by every image
  ! at once: each image names, to each image its members go to, their
  ! whole members, atomically reserving its place in that image's
  ! requests; each image finds there what arrives and from whom. The
  ! members an image owns itself are not sent. A copy along a
  ! correspondence onto a share of the members sent, owned by their
  ! senders, and those arriving, copied, then moves their values.
  !
  !      sender p   from = [a, b, c], owners = [q, p, q]
  !      image q    arriving = [a, c], each owned by p
  !===================================================================!

  function receive(from, owners) result(arriving)

    class(finite_set), intent(in) :: from
    integer          , intent(in) :: owners(:)
    type(finite_set)              :: arriving

    integer, allocatable :: whole(:), destinations(:), offset(:), named(:), members(:), senders(:)
    integer              :: me, k, pos, arrived, largest
    integer(atomic_kind) :: need

    me    = this_image()
    whole = from % whole_members()
    if (size(owners) /= size(whole)) error stop 'received: one owner a member sent'

    ! Each destination's place reserved for what this image sends it
    destinations = distinct_ascending(pack(owners, owners /= me))
    allocate(offset(size(destinations)))
    call atomic_define(incoming, 0_atomic_kind)
    sync all
    do k = 1, size(destinations)
       offset(k) = int(reserve(incoming, destinations(k), count(owners == destinations(k)) + 2))
    end do
    sync all
    call atomic_ref(need, incoming)
    arrived = int(need)
    largest = max(arrived, 1)
    call co_max(largest)
    if (allocated(requests)) then
       if (size(requests) < largest) deallocate(requests)
    end if
    if (.not. allocated(requests)) allocate(requests(largest)[*])

    ! The members each destination receives, named to it
    do k = 1, size(destinations)
       named = pack(whole, owners == destinations(k))
       call put_remote(requests, offset(k) + 1, [me, size(named), named], destinations(k))
    end do
    sync all

    ! What arrives here, each member with its sender as its owner
    allocate(members(0), senders(0))
    pos = 1
    do while (pos <= arrived)
       members = [members, requests(pos + 2:pos + 1 + requests(pos + 1))]
       senders = [senders, spread(requests(pos), 1, requests(pos + 1))]
       pos     = pos + requests(pos + 1) + 2
    end do
    arriving = finite_set(size(members), whole=members, owners=senders)

    ! Every request read before they are written again
    sync all

  end function receive

  !===================================================================!
  ! Returns the place reserved for a request of the length given in the
  ! count on the image: the count before it, the count increased by
  ! the length, atomically, by a compare and swap until no other image
  ! changed it between
  !===================================================================!

  function reserve(counter, image, length) result(before)

    integer(atomic_kind), intent(inout) :: counter[*]
    integer             , intent(in)    :: image, length
    integer(atomic_kind)                :: before

    integer(atomic_kind) :: found

    call atomic_ref(before, counter[image])
    do
       call atomic_cas(counter[image], found, before, before + int(length, atomic_kind))
       if (found == before) return
       before = found
    end do

  end function reserve

  !===================================================================!
  ! Returns the distinct values given, ascending, by the correspondence
  ! itself: the values, shifted to begin at one, a many-to-one onto
  ! their range, and the targets of nonzero multiplicity in order
  !===================================================================!

  pure function distinct_ascending(values) result(members)

    integer, intent(in)  :: values(:)
    integer, allocatable :: members(:)

    type(many_to_one) :: onto
    integer           :: lowest, t

    allocate(members(0))
    if (size(values) == 0) return
    lowest  = minval(values)
    onto    = create(values - lowest + 1, size(values), maxval(values) - lowest + 1)
    members = pack([(lowest - 1 + t, t = 1, onto % targets)], [(onto % multiplicity(t) > 0, t = 1, onto % targets)])

  end function distinct_ascending

  !===================================================================!
  ! Reads the entries first..last of the box on the image into the
  ! leading entries of segment. The box is an allocatable dummy
  ! argument: gfortran 15 stops with an internal error compiling a
  ! remote read of a module coarray named directly in a module
  ! procedure.
  !===================================================================!

  subroutine read_remote(from, first, last, image, segment)

    real(dp), allocatable, intent(in) :: from(:)[:]
    integer , intent(in)    :: first, last, image
    real(dp), intent(inout) :: segment(:)

    segment(1:last - first + 1) = from(first:last)[image]

  end subroutine read_remote

  !===================================================================!
  ! Writes the values into the requests on the image, from first
  !===================================================================!

  subroutine put_remote(onto, first, values, image)

    integer, allocatable, intent(inout) :: onto(:)[:]
    integer, intent(in) :: first, values(:), image

    onto(first:first + size(values) - 1)[image] = values

  end subroutine put_remote

end module relation_correspondence
