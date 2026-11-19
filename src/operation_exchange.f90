!=====================================================================!
! Module that states the exchange: the distribution of the unknowns
! over the images and the operators it induces on vectors.
!
! Of the whole, an exchange serves vectors of the whole length: every
! image has every entry; those it owns are its own, and every other is
! stale until a gather. Of a part, it serves vectors of the part's
! length: the part the partitioner cuts from the coupling of the
! points, in the part's own numbering, the owned unknowns first and the
! halo after them.
!
!      of the whole   [ owned by 1 | owned by 2 | owned by 3 ]   on every
!                       current on its owner, stale elsewhere    image
!
!      of a part      [ this image's owned blocks | halo blocks ]
!
! The exchange is
!
!      gather(x)       of the whole: x(i) := x(i) of the owner of i,
!                      for every i; of a part: every halo entry takes
!                      its owner's value
!      total(s)        the sum of s over the images
!      maximum(s)      the largest s over the images
!      part(coupling, points)
!                      the part of this image, of the whole's ownership
!      restricted(f)   a field on the whole's points, on the part's
!      restriction(x)  the part's entries of a whole vector
!      assembled(x)    the whole vector of the parts' owned entries
!      columns_completed(rows, columns, weights)
!                      a part's operator completed on the columns it
!                      owns, the terms of the halo's rows received from
!                      their owners, so that its transpose is the
!                      pattern reversed
!      replicated(n)   the exchange of a vector every image forms
!                      whole, its restriction and assembly the identity
!      add_summed_rows(x, y)
!                      a summed row's owner adds to y the other parts'
!                      terms of the row at x
!      rows_summed(r), rows_completed(rows, columns, weights)
!                      a vector or an operator of a part completed on
!                      the rows it owns, the other parts' terms of each
!                      received from the halos that state them: the
!                      dual of the gather
!
! Points and neighbours. The unknowns are the product of the points
! and the components of a point's tuple, a block of the width. The
! ownership is given per unknown and is the same for every unknown of
! a point, so the part is cut from the coupling of the points, the
! projection of the unknowns' coupling onto them, and consists of whole
! points. The neighbours of a part are the owners of its halo; the
! relation is symmetric, the adjacency of the points being so.
!
! One transport. The coupling of the points is a graph on the points
! themselves, the same vertex carrier, so that a field on the points
! (the design, the positions, the state as a tuple per point) is a
! field on the graph the partitioner cuts. Every such field reaches the
! part by a disassembly and returns by an assembly, in accordance with
! the one many-to-one correspondence of the part's points to the whole's that
! the cut wrote; the vectors of the unknowns are such fields, a point's
! tuple its components.
!
!      field on P  --disassembly-->  field on P_p
!      field on P  <--assembly--     field on P_p, owned values, the
!                                    proportions one for an owned point
!                                    and zero for a halo point
!
! What is not a transport: the gather, communication between
! neighbours, the restriction of an operator to the rows a part owns
! (restricted_triples) and the completion of a part's operator on the
! columns it owns (columns_completed), the rows of an operator and not
! the values of a field.
!
! Shares. The gather and the row sums are transfers of the template
! (transform_correspondence) along a share: a part's points of a range
! of colours, each with its whole point and owner, onto itself. A
! gather copies each owner's values to the halo that copies them; the
! row sums add the halo's values into their owners. The template forms
! the traffic of each share once, between neighbours alone: the volume
! per image is that of its own halo, not of the interface of the
! whole, and no image waits for an image that is not its neighbour,
! except through the reductions of the global points and the summed
! rows when there are any.
!
! The part also stores the colouring of the whole blocks, the same on
! every image, so that a relaxation sweeping the colours in turn
! relaxes in the order one image does. A colour is read later when a
! block of another part, of a later colour, reads one of its blocks.
! The relaxation gathers a run of colours at once, at the end of each
! colour read later and at the last colour. Instants divided in order
! read no colour later: the first instant of a part reads the last of
! the part before it, of a later colour, and one gather ends the sweep.
!
!      instants     1  2  3  |  4  5  6
!      image        1  1  1  |  2  2  2
!      colour       1  2  3  |  1  2  3
!      read later   no: block 4, colour 1, reads block 3, colour 3
!
! Summed rows. A summed row reads every point, the integral of an
! unknown over the region, so it is not a coupling of the cut: its
! owner states the terms of its own columns, every other part keeps the
! terms of its owned columns here, and one sum over the images of their
! partial sums completes the row.
!
!      row r, owned by image 1, reads every column
!
!      image 1      its own columns' terms, in its own rows
!      image 2      partial(r) = terms of its owned columns at x  --+
!      image 3      partial(r) = terms of its owned columns at x  --+
!                                                                   |
!      image 1      y(r) += co_sum(partial)(r)  <-------------------+
!
! Under one image nothing is exchanged.
!
! The runtime. Every movement between images is the template's: the
! shares' traffic, and the terms passed to their owners (passed_terms)
! named to them (receive) and copied along a share of their own.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_exchange

  use util_precision       , only : dp
  use iso_fortran_env      , only : int64
  use view_directed        , only : directed_graph, SIDE_VERTEX
  use view_directed_stored , only : stored_directed_graph
  use view_directed_product, only : product_graph, FIRST_FACTOR
  use transform_partitioner, only : prescribed_partitioner
  use transform_correspondence, only : disassembly, assembly
  use relation_correspondence , only : correspondence, many_to_one, one_to_one, receive, identity
  use map_set                 , only : finite_set
  use map_set_representation  , only : listed_set_representation
  use operation_traversal  , only : traversal, TRAVERSAL_LEVEL
  use field_calculus       , only : field
  use field_stored         , only : stored_field

  implicit none

  private

  public :: exchange, blocked, state_summed_rows, replicated, part_of_points

  !-------------------------------------------------------------------!
  ! Type that models an exchange: of the whole when whole_index is not
  ! allocated, of a part when it is
  !-------------------------------------------------------------------!

  type :: exchange

     integer :: image  = 1
     integer :: images = 1

     ! The unknowns of a block, which share their owner
     integer :: width = 1

     ! The whole's ownership, one owning image per unknown
     integer, allocatable :: owner(:)

     ! Over the entries of the vectors this exchange serves
     logical, allocatable :: is_owned(:)

     ! The whole's unknowns, named as a set, and onto themselves, the
     ! correspondence along which the owned entries of every image are
     ! counted once
     type(stored_directed_graph) :: unknowns
     type(one_to_one)            :: itself
     integer, allocatable :: owned(:)

     ! A member named on every image, and this image's one member onto
     ! it, along which a vector every image forms is summed, or its
     ! largest entry found, over the images
     type(one_to_one) :: over_images

     ! Of a part: the whole's index of each entry, owned first
     integer, allocatable :: whole_index(:)

     ! The whole's unknowns of the part, searchable: each whole unknown's
     ! place in the part, zero outside it, so that a part stores nothing
     ! the length of the whole
     type(listed_set_representation) :: part_members

     ! The owning image of each of the part's unknowns: this image for an
     ! owned one, the neighbour that sends it for one of the halo
     integer, allocatable :: entry_owner(:)

     ! Of a part: the global points, every image's, each read by every
     ! point (the first point of each moment, where an unknown of time
     ! alone has its equation); the part's places of their unknowns, the
     ! whole's unknowns and their owners, in the order of the global
     ! points. Every part contains them; they are refreshed by a reduction
     ! over every image, and no neighbour is formed by them.
     integer, allocatable :: global_place(:), global_whole(:), global_owner(:)

     ! Whether the part is the whole, formed whole by each image that
     ! forms it (replicated): its restriction and assembly the identity
     logical :: identity = .false.

     ! Of a part: the part's points cut from the coupling of the
     ! whole's, a graph on the points whose vertices are a share of the
     ! whole's points
     type(stored_directed_graph) :: part_points

     ! The whole's points, named as a set: their identity and count
     type(finite_set) :: whole_points

     ! Of a part: the colour of each of its blocks in the colouring of
     ! the whole blocks, and the number of colours
     integer, allocatable :: block_colour(:)
     integer              :: num_colours = 0

     ! Of a part: whether each colour is read later, by a block of a
     ! later colour in another part (read_later)
     logical, allocatable :: later(:)

     ! Of a part: the neighbouring images, ascending, the owners of its
     ! halo; its points ordered by colour, those of colour c at
     ! by_colour(colour_first(c):colour_first(c + 1) - 1); and of each
     ! range of colours c1..c2, the share of their points onto itself,
     ! range_itself(c2 (c2 - 1) / 2 + c1), along which the gather and
     ! the row sums are transfers (transform_correspondence)
     integer, allocatable :: neighbours(:)
     integer, allocatable :: by_colour(:), colour_first(:)
     type(one_to_one), allocatable :: range_itself(:)

     ! Of a part: the summed rows, each one's row in this part when it
     ! owns it (zero otherwise) and its whole unknown, and the terms of
     ! this part's owned columns in the rows it does not own
     integer , allocatable :: summed_row(:), summed_whole(:), term_row(:), term_column(:)
     real(dp), allocatable :: term_weight(:)

   contains

     ! The gather and the reductions
     procedure :: gather
     procedure :: total
     procedure :: maximum
     procedure, private :: summed_reals, summed_integers
     generic   :: summed => summed_reals, summed_integers
     procedure :: num_owned
     procedure :: read_later

     ! The part, and the passage of fields and operators to it
     procedure :: part
     procedure :: num_part_points
     procedure :: copied_entries
     procedure :: whole_point
     procedure :: places
     procedure :: restricted
     procedure :: restriction
     procedure :: assembled
     procedure :: restricted_triples
     procedure :: columns_completed
     procedure :: add_summed_rows
     procedure :: rows_summed
     procedure :: rows_completed

     procedure, private, non_overridable :: shared_moved
     procedure, private, non_overridable :: global_refreshed
     procedure, private, non_overridable :: part_in_whole
     procedure, non_overridable :: state_summed_rows
     procedure, private, non_overridable :: passed_terms
     procedure, private, non_overridable :: owned_here
  end type exchange

  interface exchange
     module procedure create
  end interface exchange

contains

  !===================================================================!
  ! Creates the exchange of the whole of the ownership given, one
  ! owning image per unknown, the unknowns in blocks of the width
  ! given. An owner outside 1..num_images(), or an ownership not in
  ! whole blocks, is invalid input.
  !===================================================================!

  function create(owner, width) result(this)

    integer, intent(in)           :: owner(:)
    integer, intent(in), optional :: width
    type(exchange)                :: this

    integer            :: i
    character(len=250) :: message

    this % image  = this_image()
    this % images = num_images()
    if (present(width)) this % width = width
    if (any(owner < 1) .or. any(owner > this % images)) then
       write(message,'(a,i0,a,i0)') 'operation_exchange: every unknown is owned by one of the images &
            &1..', this % images, '; owners range to ', maxval(owner)
       error stop trim(message)
    end if
    if (mod(size(owner), this % width) /= 0) then
       write(message,'(a,i0,a,i0)') 'operation_exchange: the unknowns come in whole blocks; unknowns = ', &
            & size(owner), ', width = ', this % width
       error stop trim(message)
    end if
    this % owner    = owner
    this % is_owned = owner == this % image
    this % unknowns = stored_directed_graph(size(owner), tails=[integer ::], heads=[integer ::])
    this % itself   = one_to_one(of=[(i, i = 1, size(owner))], &
         & from=finite_set(this % unknowns % vertex_set(), size(owner)), &
         & to=finite_set(this % unknowns % vertex_set(), size(owner), everywhere=.true.))
    this % owned    = pack([(i, i = 1, size(owner))], this % is_owned)
    this % over_images = identity(1, everywhere=.true.)

  end function create

  !===================================================================!
  ! Returns the exchange of a vector that every image forming it forms
  ! whole: one part, the whole, on each such image, its unknowns all
  ! owned and in the whole's numbering, without halo or neighbour. Its
  ! restriction and its assembly are the identity and it reads no other
  ! image, so that an image may form the whole alone: the serial case
  ! of every exchange, and the replicated case of each phase. Unknowns
  ! not in whole blocks of the width are invalid input.
  !
  !      whole     1 2 3 4 5 6
  !      part      owned [1 2 3 4 5 6] | halo [ ]
  !===================================================================!

  function replicated(n, width) result(local)

    integer, intent(in)           :: n
    integer, intent(in), optional :: width
    type(exchange)                :: local

    integer            :: i
    character(len=250) :: message

    if (present(width)) local % width = width
    if (mod(n, local % width) /= 0) then
       write(message,'(a,i0,a,i0)') 'operation_exchange: the unknowns come in whole blocks; unknowns = ', &
            & n, ', width = ', local % width
       error stop trim(message)
    end if
    local % identity    = .true.
    local % is_owned    = spread(.true., 1, n)
    local % owned       = [(i, i = 1, n)]
    local % whole_index = [(i, i = 1, n)]
    local % part_members = listed_set_representation(local % whole_index)
    local % entry_owner  = spread(1, 1, n)
    allocate(local % neighbours(0))
    local % over_images  = identity(1, everywhere=.true.)

  end function replicated

  !===================================================================!
  ! Returns the part of this image, cut by the partitioner from the
  ! coupling of the points with the whole's ownership adopted: whole
  ! points, the owned first; and the segments sent to and received from
  ! each neighbour, from one pass over the adjacency of the points.
  ! Every image calls this at once: the shares' traffic is formed here. A
  ! coupling of another vertex count than the ownership, points of
  ! another count than the unknowns' blocks, or a point whose unknowns
  ! have several owners, is invalid input.
  !
  !      unknowns  1 2 | 3 4 | 5 6 | ...      width 2
  !      points     1     2     3    ...      block_owner(b) = owner of
  !                                           its first unknown
  !
  ! The unknowns are the product of the points and a tuple's
  ! components: the unknown j of point b the vertex of the pair (b, j).
  ! The coupling of the points is the projection of the unknowns'
  ! coupling onto the points, a graph on the points given.
  !===================================================================!

  function part(this, coupling, points, global_points, halo_coupling) result(local)

    class(exchange)      , intent(in) :: this
    class(directed_graph), intent(in) :: coupling
    ! the points the unknowns are the tuples of
    class(directed_graph), intent(in) :: points
    ! the points every point reads (global_place), none when absent,
    ! and the coupling without the edges by which every point reads
    ! them, from which the halo is grown
    integer              , intent(in), optional :: global_points(:)
    class(directed_graph), intent(in), optional :: halo_coupling
    type(exchange)                    :: local

    type(stored_directed_graph)        :: blocks
    type(product_graph)                :: unknowns
    type(prescribed_partitioner)       :: cut
    type(stored_directed_graph), allocatable :: cut_part
    integer, allocatable               :: block_owner(:)
    logical, allocatable               :: is_global(:)
    integer                            :: nb, w, i, b, j
    character(len=250)                 :: message

    w  = this % width
    nb = size(this % owner) / w
    if (coupling % num_vertices() /= size(this % owner)) then
       write(message,'(a,i0,a,i0)') 'operation_exchange: the coupling has one vertex per unknown; &
            &vertices = ', coupling % num_vertices(), ', unknowns = ', size(this % owner)
       error stop trim(message)
    end if
    if (points % num_vertices() /= nb) then
       write(message,'(a,i0,a,i0)') 'operation_exchange: the unknowns are the tuples of the points; &
            &points = ', points % num_vertices(), ', tuples = ', nb
       error stop trim(message)
    end if
    unknowns    = product_graph(stored_directed_graph(nb, tails=[integer ::], heads=[integer ::], &
         & vertices_of=points), stored_directed_graph(w, tails=[integer ::], heads=[integer ::]))
    block_owner = [(this % owner(unknowns % vertex_of(b, 1)), b = 1, nb)]
    do b = 1, nb
       if (any([(this % owner(unknowns % vertex_of(b, j)), j = 1, w)] /= block_owner(b))) then
          write(message,'(a,i0,a)') 'operation_exchange: the unknowns of block ', b, ' have several owners'
          error stop trim(message)
       end if
    end do
    ! the coupling of the points, on the points
    blocks = unknowns % projection(coupling, FIRST_FACTOR)

    ! This image's part alone, its halo grown from the coupling without
    ! the edges by which every point reads a global point
    cut = prescribed_partitioner(this % images, part=this % image, rank=block_owner)
    allocate(is_global(nb), source=.false.)
    if (present(global_points)) is_global(global_points) = .true.
    if (present(halo_coupling)) then
       call cut % partition_graph(unknowns % projection(halo_coupling, FIRST_FACTOR), cut_part, &
            & everywhere=pack([(i, i = 1, nb)], is_global))
    else
       call cut % partition_graph(blocks, cut_part)
    end if

    ! The part made from its own points alone
    local = part_of_points(cut_part, finite_set(blocks % vertex_set(), nb), w, pack([(i, i = 1, nb)], is_global))

  end function part

  !===================================================================!
  ! Returns the part of this image made from its own
  ! points alone: the graph of its points, owned first and the halo
  ! after, its vertices a share of the whole's points, each point's
  ! whole point and owner, the whole's points as a set, the width of a point's tuple,
  ! and the global points (global_place). Nothing the length of the
  ! whole is read or stored, and the images that communicate are the
  ! neighbours, but for the reductions of a few entries the colouring,
  ! the numbering of the colours and the global points need.
  !
  ! The colouring is the images' together (distributed_colours): no
  ! two adjacent points of one colour, the global points of colour 1,
  ! read first. The colours are ordered by the levels of each part's
  ! own coupling, the pairs (level, colour) that occur on any image
  ! numbered alike on every image. The shares order their points by
  ! colour, and the template checks of each neighbour that an image
  ! receives what the neighbour sends.
  !===================================================================!

  function part_of_points(graph, whole_points, width, global_points) result(local)

    type(stored_directed_graph), intent(in) :: graph
    type(finite_set)           , intent(in) :: whole_points
    integer                    , intent(in) :: width
    integer                    , intent(in) :: global_points(:)
    type(exchange)                          :: local

    type(stored_directed_graph)        :: own_coupling
    type(traversal)                    :: levels
    class(field), allocatable          :: levelled
    integer, allocatable               :: point(:), owner(:), colour(:), level(:), heads(:), tails(:)
    logical, allocatable               :: is_global(:), within(:)
    type(listed_set_representation)    :: globals
    type(finite_set)                   :: share
    integer                            :: n, owned_points, i, j, e, t, h, w, most(1)

    w = width
    n = graph % num_vertices()
    local % image        = this_image()
    local % images       = num_images()
    local % width        = w
    local % whole_points = finite_set(whole_points % identity(), whole_points % num_members(), everywhere=.true.)
    local % part_points  = graph
    local % over_images  = identity(1, everywhere=.true.)

    ! Each point's whole point and owner, and the global points among them
    share   = graph % share(SIDE_VERTEX)
    point   = share % whole_members()
    owner   = share % owners(graph % id())
    globals = listed_set_representation(global_points)
    is_global = [(globals % has(point(i)), i = 1, n)]
    owned_points = count(owner == local % image)
    if (any(owner(1:owned_points) /= local % image)) then
       error stop 'operation_exchange: a part numbers its owned points first'
    end if

    ! The part's unknowns, a point's tuple after another, each the
    ! whole's unknown of the same pair
    local % whole_index  = [(((point(i) - 1) * w + j, j = 1, w), i = 1, n)]
    local % is_owned     = [((owner(i) == local % image, j = 1, w), i = 1, n)]
    local % entry_owner  = [((owner(i), j = 1, w), i = 1, n)]
    local % part_members = listed_set_representation(local % whole_index)
    local % owned        = [(i, i = 1, owned_points * w)]

    ! The global points: every part's, refreshed by a reduction over
    ! every image
    local % global_whole = [(((global_points(i) - 1) * w + j, j = 1, w), i = 1, size(global_points))]
    local % global_place = places(local, local % global_whole)
    if (any(local % global_place == 0)) error stop 'operation_exchange: a global point lies outside a part'
    local % global_owner = local % entry_owner(local % global_place)

    ! The colouring, the images' together
    colour = distributed_colours(local, graph, point, owner, is_global)

    ! Ordered by the levels of each part's own coupling, the pairs that
    ! occur on any image numbered alike
    heads  = [(graph % edge_head(e), e = 1, graph % num_edges())]
    tails  = [(graph % edge_tail(e), e = 1, graph % num_edges())]
    within = [(heads(e) >= 1, e = 1, size(heads))]
    do e = 1, size(heads)
       if (within(e)) within(e) = owner(tails(e)) == local % image .and. owner(heads(e)) == local % image
    end do
    own_coupling = stored_directed_graph(n, tails=pack(tails, within), heads=pack(heads, within))
    levels = traversal(TRAVERSAL_LEVEL)
    call levels % apply(own_coupling, output=levelled)
    call levelled % integer_vector(level)
    colour = numbered_alike(local, owner, level, colour)
    local % block_colour = colour
    call local % over_images % co_max([maxval([colour, 1])], into=most)
    local % num_colours  = most(1)

    ! A colour read later: an edge between two parts whose head is of a
    ! later colour than its tail, and the global points', read by every
    ! point; every image's
    allocate(local % later(local % num_colours), source=.false.)
    do e = 1, size(heads)
       if (heads(e) < 1) cycle
       t = tails(e)
       h = heads(e)
       if (owner(t) == owner(h)) cycle
       if (owner(t) /= local % image .and. owner(h) /= local % image) cycle
       if (colour(h) > colour(t)) local % later(colour(t)) = .true.
    end do
    if (any(is_global)) local % later(1) = .true.
    call local % over_images % co_any([local % later], into=local % later)

    ! The shares by the final colours
    call colour_shares(local, point, owner, is_global, colour)

  end function part_of_points

  !===================================================================!
  ! Returns a colouring of the part's points made by the images
  ! together, a point of one colour adjacent to none of its colour:
  ! the global points of colour 1, and each other point, once every
  ! adjacent point of a higher priority is coloured, the least colour
  ! from 2 that none of its adjacent points has; each round colours
  ! every such owned point and gathers the colours to the halos, until
  ! no image has a point uncoloured. The priority of a point is fixed by
  ! its whole point alone, so that every image orders two points alike.
  !===================================================================!

  function distributed_colours(local, graph, point, owner, is_global) result(colour)

    type(exchange)             , intent(inout) :: local
    type(stored_directed_graph), intent(in)    :: graph
    integer                    , intent(in)    :: point(:), owner(:)
    logical                    , intent(in)    :: is_global(:)
    integer, allocatable                       :: colour(:)

    integer , allocatable :: adjacent(:), taken(:)
    real(dp), allocatable :: x(:)
    integer               :: n, i, k, c, remaining(1), w
    logical               :: ready

    n = size(point)
    w = local % width
    allocate(colour(n), source=0)
    where (is_global) colour = 1

    ! The share of one colour, through which the colours are gathered
    local % block_colour = spread(1, 1, n)
    call colour_shares(local, point, owner, is_global, local % block_colour)
    do
       do i = 1, n
          if (owner(i) /= local % image .or. colour(i) /= 0) cycle
          call graph % adjacent_vertices(i, adjacent)
          ready = .true.
          do k = 1, size(adjacent)
             if (is_global(adjacent(k))) cycle
             if (colour(adjacent(k)) == 0 .and. higher(point(adjacent(k)), point(i))) ready = .false.
          end do
          if (.not. ready) cycle
          taken = pack([(colour(adjacent(k)), k = 1, size(adjacent))], [(.not. is_global(adjacent(k)), k = 1, size(adjacent))])
          c = 2
          do while (any(taken == c))
             c = c + 1
          end do
          colour(i) = c
       end do

       ! The colours to the halos, a point's colour at each of its entries
       x = [((real(colour(i), dp), k = 1, w), i = 1, n)]
       call local % gather(x)
       colour = [(nint(x((i - 1) * w + 1)), i = 1, n)]
       where (is_global) colour = 1
       call local % over_images % co_max([count(owner == local % image .and. colour == 0)], into=remaining)
       if (remaining(1) == 0) exit
    end do

  contains

    ! whether point a precedes point b in priority, by a hash of the
    ! whole point, ties by the whole point
    logical function higher(a, b)
      integer, intent(in) :: a, b
      integer(int64)      :: ha, hb
      ha = mod(int(a, int64) * 2654435761_int64, 4294967296_int64)
      hb = mod(int(b, int64) * 2654435761_int64, 4294967296_int64)
      higher = ha > hb .or. (ha == hb .and. a > b)
    end function higher

  end function distributed_colours

  !===================================================================!
  ! Returns the colours ordered by level, then by colour, the pairs
  ! (level, colour) that occur on any image numbered alike on every
  ! image (ordered_colours, of the images together): the largest level
  ! and colour reduced over every image, then which pairs occur, a
  ! table of one entry a pair; the halo's from its owners
  !===================================================================!

  function numbered_alike(local, owner, level, colour) result(ordered)

    type(exchange), intent(inout) :: local
    integer       , intent(in)    :: owner(:), level(:), colour(:)
    integer, allocatable          :: ordered(:)

    integer , allocatable :: occurs(:,:), flat(:)
    real(dp), allocatable :: x(:)
    integer               :: n, i, k, l, c, nl, nc, w, most(1)

    n  = size(owner)
    w  = local % width
    call local % over_images % co_max([maxval([level, 1])], into=most)
    nl = most(1)
    call local % over_images % co_max([maxval([colour, 1])], into=most)
    nc = most(1)
    allocate(occurs(nl, nc), source=0)
    do i = 1, n
       if (owner(i) == local % image) occurs(max(level(i), 1), colour(i)) = 1
    end do
    flat = reshape(occurs, [nl * nc])
    call local % over_images % co_max([flat], into=flat)
    occurs = reshape(flat, [nl, nc])
    k = 0
    do l = 1, nl
       do c = 1, nc
          if (occurs(l, c) == 0) cycle
          k = k + 1
          occurs(l, c) = k
       end do
    end do
    allocate(ordered(n), source=0)
    do i = 1, n
       if (owner(i) == local % image) ordered(i) = occurs(max(level(i), 1), colour(i))
    end do

    ! The halo's ordered colours from their owners, the global points'
    ! by the reduction of the gather
    x = [((real(ordered(i), dp), k = 1, w), i = 1, n)]
    call local % gather(x)
    ordered = [(nint(x((i - 1) * w + 1)), i = 1, n)]

  end function numbered_alike

  !===================================================================!
  ! States a part's shares by colour: its neighbours, the owners of its
  ! halo; its points ordered by colour, the fibres of the colouring;
  ! and of each range of colours, the share of their points, each with
  ! its whole point and owner, onto itself. A global point is owned by every
  ! part in the shares: its value passes by a reduction over every
  ! image (global_refreshed), never as traffic to a neighbour.
  !===================================================================!

  subroutine colour_shares(local, point, owner, is_global, colour)

    type(exchange), intent(inout) :: local
    integer       , intent(in)    :: point(:), owner(:), colour(:)
    logical       , intent(in)    :: is_global(:)

    type(stored_directed_graph) :: name
    type(finite_set)            :: share
    type(many_to_one)           :: of_colour
    integer, allocatable        :: members(:), share_owner(:)
    integer                     :: nc, c, c1, c2, m, i, most(1)

    call local % over_images % co_max([maxval([colour, 1])], into=most)
    nc = most(1)
    local % num_colours = nc
    local % neighbours  = unique_ascending(pack(owner, owner /= local % image .and. .not. is_global))
    of_colour = many_to_one(of=colour, from=size(colour), to=nc)
    local % colour_first = of_colour % preimage_first([(c, c = 1, nc + 1)])
    local % by_colour    = of_colour % source_at([(i, i = 1, size(colour))])
    share_owner = merge(local % image, owner, is_global)
    if (allocated(local % range_itself)) deallocate(local % range_itself)
    allocate(local % range_itself(nc * (nc + 1) / 2))
    do c2 = 1, nc
       do c1 = 1, c2
          members = local % by_colour(local % colour_first(c1):local % colour_first(c2 + 1) - 1)
          m       = size(members)
          name    = stored_directed_graph(m, tails=[integer ::], heads=[integer ::])
          share   = finite_set(name % vertex_set(), m, whole=point(members), owners=share_owner(members))
          local % range_itself(c2 * (c2 - 1) / 2 + c1) = one_to_one(of=[(i, i = 1, m)], from=share, to=share)
       end do
    end do

  end subroutine colour_shares

  !===================================================================!
  ! Moves the entries of a part's points of the colours c1..c2 along
  ! their share: the owners' values copied to the halo, or the halo's
  ! values summed into their owners and the sums copied back (sums)
  !===================================================================!

  subroutine shared_moved(this, x, c1, c2, sums)

    class(exchange), intent(in)    :: this
    real(dp)       , intent(inout) :: x(:)
    integer        , intent(in)    :: c1, c2
    logical        , intent(in)    :: sums

    type(disassembly)         :: copying
    type(assembly)            :: summing
    type(finite_set)          :: share
    type(stored_field)        :: values, units
    class(field), allocatable :: moved
    integer , allocatable     :: members(:), entries(:)
    real(dp), allocatable     :: v(:)
    integer                   :: k, w, i, j, m

    k       = c2 * (c2 - 1) / 2 + c1
    members = this % by_colour(this % colour_first(c1):this % colour_first(c2 + 1) - 1)
    m       = size(members)
    w       = this % width
    entries = [(((members(i) - 1) * w + j, j = 1, w), i = 1, m)]
    share   = this % range_itself(k) % codomain()
    values  = stored_field('entries', share % identity(), m, num_components=w)
    call values % set_real_vector(x(entries))
    if (sums) then
       units = stored_field('proportions', share % identity(), m)
       call units % set_real_vector(spread(1.0_dp, 1, m))
       call summing % sum(values, into=moved, connectivity=this % range_itself(k), proportions=units)
    else
       call copying % copy(values, into=moved, connectivity=this % range_itself(k))
    end if
    call moved % real_vector(v)
    x(entries) = v

  end subroutine shared_moved

  !===================================================================!
  ! Returns the distinct values given, ascending
  !===================================================================!

  pure function unique_ascending(values) result(distinct)

    integer, intent(in)  :: values(:)
    integer, allocatable :: distinct(:)

    type(listed_set_representation) :: set
    integer, allocatable            :: positions(:)
    integer                         :: i

    set       = listed_set_representation(values)
    positions = set % ascending_order()
    distinct  = [(set % member(positions(i)), i = 1, size(positions))]

  end function unique_ascending


  !===================================================================!
  ! Gathers a vector. Of the whole, by one sum over the images of the
  ! vector with every entry not owned set to zero: each entry is owned
  ! by one image, so the sum is the owner's value everywhere. Of a part,
  ! by a copy along the share of the colours, the owners' values to the
  ! halo, between neighbours alone. Every image calls it, with the same
  ! colours.
  !===================================================================!

  subroutine gather(this, x, colours, summed_into, factor)

    class(exchange), intent(in)    :: this
    real(dp)       , intent(inout) :: x(:)

    ! Of a part, the segments of the colours from colours(1) to
    ! colours(2) alone
    integer, intent(in), optional :: colours(2)

    ! Of a part, the other parts' terms of the summed rows at x, times
    ! the factor, added to this vector
    real(dp), intent(inout), optional :: summed_into(:)
    real(dp), intent(in)   , optional :: factor

    integer :: c1, c2

    ! Of the whole, the owned entries assembled over the images
    if (this % images == 1) return
    if (.not. allocated(this % whole_index)) then
       x = this % assembled(x)
       return
    end if
    c1 = 1
    c2 = this % num_colours
    if (present(colours)) then
       c1 = colours(1)
       c2 = colours(2)
    end if
    call this % shared_moved(x, c1, c2, sums=.false.)
    call this % global_refreshed(x, c1, c2)
    if (present(summed_into)) call this % add_summed_rows(x, summed_into, factor)

  end subroutine gather

  !===================================================================!
  ! Refreshes the global points of a part: each one's unknowns, its
  ! owner's values, given to every image by one reduction over every
  ! image of a vector of one entry a global unknown, the owner's values
  ! and every other image's zero. A gather of the colours c1 to c2
  ! refreshes them only when one of them is of those colours: the
  ! colours are the whole's, so that every image decides alike, and
  ! every image calls it at once.
  !===================================================================!

  subroutine global_refreshed(this, x, c1, c2)

    class(exchange), intent(in)    :: this
    real(dp)       , intent(inout) :: x(:)
    integer        , intent(in)    :: c1, c2

    real(dp), allocatable :: values(:)
    integer , allocatable :: colour(:)

    if (.not. allocated(this % global_place)) return
    if (size(this % global_place) == 0) return
    colour = this % block_colour((this % global_place - 1) / this % width + 1)
    if (.not. any(colour >= c1 .and. colour <= c2)) return
    values = merge(x(this % global_place), 0.0_dp, this % global_owner == this % image)
    call this % over_images % co_sum([values], into=values, proportions=[1.0_dp])
    x(this % global_place) = values

  end subroutine global_refreshed

  !===================================================================!
  ! Returns the count of the part's points, the owned first
  !===================================================================!

  pure integer function num_part_points(this)

    class(exchange), intent(in) :: this

    num_part_points = this % part_points % num_vertices()

  end function num_part_points

  !===================================================================!
  ! Returns the owned entries a neighbour copies: those of each owned
  ! point adjacent to a point of the halo, the global points aside
  !===================================================================!

  function copied_entries(this) result(entries)

    class(exchange), intent(in) :: this
    integer, allocatable        :: entries(:)

    integer, allocatable :: adjacent(:), owner(:)
    logical, allocatable :: is_global(:)
    integer              :: n, w, i, k, j

    allocate(entries(0))
    if (.not. allocated(this % whole_index)) return
    n = this % part_points % num_vertices()
    w = this % width
    owner = [(this % entry_owner((i - 1) * w + 1), i = 1, n)]
    allocate(is_global(n), source=.false.)
    if (allocated(this % global_place)) is_global((this % global_place - 1) / w + 1) = .true.
    do i = 1, n
       if (owner(i) /= this % image .or. is_global(i)) cycle
       call this % part_points % adjacent_vertices(i, adjacent)
       do k = 1, size(adjacent)
          if (is_global(adjacent(k)) .or. owner(adjacent(k)) == this % image) cycle
          entries = [entries, [((i - 1) * w + j, j = 1, w)]]
          exit
       end do
    end do

  end function copied_entries

  !===================================================================!
  ! Returns the whole's point that the part's point i is, read from
  ! the whole's unknown of its tuple's first component; of the whole,
  ! the point itself
  !===================================================================!

  integer function whole_point(this, i)

    class(exchange), intent(in) :: this
    integer        , intent(in) :: i

    whole_point = i
    if (allocated(this % whole_index)) whole_point = (this % whole_index((i - 1) * this % width + 1) - 1) / this % width + 1

  end function whole_point

  !===================================================================!
  ! Returns the many-to-one correspondence of the part's points to the
  ! whole's, the share the cut wrote: each part point's image its whole
  ! point
  !===================================================================!

  function part_in_whole(this) result(along)

    class(exchange), intent(in) :: this
    type(many_to_one)           :: along

    type(finite_set) :: share

    share = this % part_points % share(SIDE_VERTEX)
    along = many_to_one(of=share % whole_members(), from=share, to=this % whole_points)

  end function part_in_whole

  !===================================================================!
  ! Returns a field on the whole's points disassembled into the part's:
  ! the field's every component at every point of the part, the halo's
  ! too, each its whole point's value
  !===================================================================!

  function restricted(this, whole) result(local)

    class(exchange)   , intent(in) :: this
    type(stored_field), intent(in) :: whole
    type(stored_field)             :: local

    type(disassembly)         :: disassemble
    class(field), allocatable :: part_data

    if (this % identity) then
       local = whole
       return
    end if
    call disassemble % apply(whole, into=part_data, connectivity=this % part_in_whole())
    select type (part_data)
    type is (stored_field)
       local = part_data
    end select

  end function restricted

  !===================================================================!
  ! Returns the part's entries of a whole vector of the unknowns: the
  ! vector a field on the whole's points with a tuple's components,
  ! restricted to the part's points
  !===================================================================!

  function restriction(this, x) result(y)

    class(exchange)      , intent(in) :: this
    real(dp)             , intent(in) :: x(:)
    real(dp), allocatable             :: y(:)

    type(stored_field) :: whole, local

    if (this % identity) then
       y = x
       return
    end if
    whole = stored_field('unknowns', this % whole_points % identity(), this % whole_points % num_members(), &
         & num_components=this % width)
    call whole % set_real_vector(x)
    local = this % restricted(whole)
    call local % real_vector(y)

  end function restriction

  !===================================================================!
  ! Returns the whole vector of the owned entries: each part's vector a
  ! field on its points, assembled into the whole's points in
  ! accordance with the correspondence the cut wrote, or of the whole
  ! along its unknowns onto themselves, the proportions one for an
  ! owned entry and zero elsewhere, the assembly summing over the images
  !===================================================================!

  function assembled(this, x) result(y)

    class(exchange)      , intent(in) :: this
    real(dp)             , intent(in) :: x(:)
    real(dp), allocatable             :: y(:)

    type(assembly)                     :: assemble
    class(correspondence), allocatable :: along
    type(finite_set)                   :: parts
    type(stored_field)                 :: local, proportions
    class(field), allocatable          :: whole
    real(dp), allocatable              :: owned(:)

    if (this % identity) then
       y = x
       return
    end if

    ! Of a part, its points in the whole's, one for a point it owns and
    ! zero for its halo; of the whole, its unknowns onto themselves
    if (allocated(this % whole_index)) then
       allocate(along, source=this % part_in_whole())
       parts = along % domain()
       owned = merge(1.0_dp, 0.0_dp, parts % owners(this % image) == this % image)
    else
       allocate(along, source=this % itself)
       owned = merge(1.0_dp, 0.0_dp, this % is_owned)
    end if

    ! The vector a field on the parts, assembled into the whole, the
    ! assembly summing over the images itself
    parts = along % domain()
    local = stored_field('unknowns', parts % identity(), parts % num_members(), &
         & num_components=merge(this % width, 1, allocated(this % whole_index)))
    call local % set_real_vector(x)
    proportions = stored_field('proportions', parts % identity(), parts % num_members())
    call proportions % set_real_vector(owned)
    call assemble % apply(local, into=whole, connectivity=along, proportions=proportions)
    call whole % real_vector(y)

  end function assembled

  !===================================================================!
  ! Returns the triples of an operator on the whole restricted to the
  ! part: those of the rows it owns, in the part's numbering. A column
  ! of an owned row outside the part is invalid input: the part
  ! contains every block adjacent to its own.
  !===================================================================!

  subroutine restricted_triples(this, rows, columns, weights, part_rows, part_columns, part_weights, summed)

    class(exchange)      , intent(in)  :: this
    integer              , intent(in)  :: rows(:), columns(:)
    real(dp)             , intent(in)  :: weights(:)
    integer , allocatable, intent(out) :: part_rows(:), part_columns(:)
    real(dp), allocatable, intent(out) :: part_weights(:)

    ! The whole's summed rows: of those the terms of the owned columns
    ! alone, the others' being added by add_summed_rows
    integer, intent(in), optional :: summed(:)

    type(listed_set_representation) :: summed_rows
    logical, allocatable            :: owned_row(:)
    integer                         :: e

    owned_row = this % owned_here(rows)
    if (present(summed)) then
       summed_rows = listed_set_representation(summed)
       do e = 1, size(rows)
          if (owned_row(e) .and. summed_rows % has(rows(e))) owned_row(e) = this % owned_here(columns(e))
       end do
    end if
    part_rows    = places(this, pack(rows, owned_row))
    part_columns = places(this, pack(columns, owned_row))
    part_weights = pack(weights, owned_row)
    if (any(part_columns == 0)) then
       error stop 'operation_exchange: a column of an owned row lies outside the part'
    end if

  end subroutine restricted_triples

  !===================================================================!
  ! Completes the triples of a part's operator on the columns the part
  ! owns, in the part's numbering. A part states the rows it owns, so
  ! that the terms of an owned column j lie in two places: in the rows
  ! this part owns, here, and in the rows of its halo, which their
  ! owners state. Each part retains the terms of the rows it owns,
  ! passes the terms of each column of its halo to the column's owner,
  ! every term by its whole unknowns (passed_terms), and receives the
  ! terms of its own columns in the rows of its halo; a term of a row
  ! it does not own is not its own, and is dropped. The
  ! transpose of the operator, its pattern reversed, then has every
  ! term of each row the part owns.
  !
  !      image 1 states    A(i, j), i owned by 1, j owned by 2
  !      image 2 adds      A(i, j): i a row of its halo, j its own
  !                        column, so that A^T(j, i) is a term of its
  !                        row j
  !
  ! A term received whose row lies outside the part is invalid input:
  ! the coupling of the points is symmetric, so that a row of a
  ! neighbour that reads an owned unknown lies in the halo. Under one
  ! image, the triples of the rows the part owns.
  !===================================================================!

  subroutine columns_completed(this, rows, columns, weights)

    class(exchange)      , intent(in)    :: this
    integer , allocatable, intent(inout) :: rows(:), columns(:)
    real(dp), allocatable, intent(inout) :: weights(:)

    integer , allocatable :: passed_row(:), passed_column(:)
    real(dp), allocatable :: passed_weight(:)
    logical , allocatable :: stated(:), passed(:)

    if (this % images > 1 .and. .not. allocated(this % whole_index)) then
       error stop 'operation_exchange: an operator is completed on a part'
    end if
    stated = this % is_owned(rows)
    passed = stated .and. .not. this % is_owned(columns)

    ! The terms of the owned rows in the columns of the halo, each to
    ! the owner of its column, by its whole unknowns; and the terms of
    ! this image's columns in the rows of its neighbours' halos
    call this % passed_terms(this % entry_owner(pack(columns, passed)), &
         & this % whole_index(pack(rows, passed)), this % whole_index(pack(columns, passed)), &
         & pack(weights, passed), passed_row, passed_column, passed_weight)

    ! The rows this part owns, and the terms of its own columns in the
    ! rows of its halo, in its numbering
    rows    = [pack(rows, stated), places(this, passed_row)]
    columns = [pack(columns, stated), places(this, passed_column)]
    weights = [pack(weights, stated), passed_weight]
    if (any(rows == 0)) then
       error stop 'operation_exchange: a term of an owned column lies in a row outside the part: the coupling &
            &of the points is not symmetric'
    end if

  end subroutine columns_completed

  !===================================================================!
  ! Completes a part's operator on the rows it owns, where several
  ! parts state terms of one row, each the terms it forms (a join whose
  ! parts lie on several images): each part passes its terms of the
  ! rows of its halo to the rows' owners, every term by its whole
  ! unknowns (passed_terms), and retains the terms of the
  ! rows it owns with those it receives, in its numbering. The dual of
  ! the gather: the gather passes an owned value to the halos that read
  ! it, this passes the halos' terms of a row to its owner.
  !
  !      image 2 states    A(i, j), i a row of its halo, owned by 1
  !      image 1 adds      A(i, j) to its row i
  !
  ! A term received whose column lies outside the part is invalid
  ! input. Of the whole, the triples themselves.
  !===================================================================!

  subroutine rows_completed(this, rows, columns, weights)

    class(exchange)      , intent(in)    :: this
    integer , allocatable, intent(inout) :: rows(:), columns(:)
    real(dp), allocatable, intent(inout) :: weights(:)

    integer , allocatable :: passed_row(:), passed_column(:)
    real(dp), allocatable :: passed_weight(:)
    logical , allocatable :: stated(:)

    if (this % identity .or. .not. allocated(this % whole_index)) return
    if (this % images == 1) return
    stated = this % is_owned(rows)

    ! The terms of the halo's rows, each to the owner of its row, by its
    ! whole unknowns; and the terms of this image's rows its neighbours
    ! form
    call this % passed_terms(this % entry_owner(pack(rows, .not. stated)), &
         & this % whole_index(pack(rows, .not. stated)), this % whole_index(pack(columns, .not. stated)), &
         & pack(weights, .not. stated), passed_row, passed_column, passed_weight)
    rows    = [pack(rows, stated), places(this, passed_row)]
    columns = [pack(columns, stated), places(this, passed_column)]
    weights = [pack(weights, stated), passed_weight]
    if (any(columns == 0)) then
       error stop 'operation_exchange: a term passed to the owner of its row reads a column outside the &
            &owner''s part'
    end if

  end subroutine rows_completed

  !===================================================================!
  ! Completes a vector of a part's rows on the rows it owns, each the
  ! sum of every part's term of it (rows_completed): the values of the
  ! rows of the halo returned to their owners and added there, the
  ! halo's zero after. The converse of the gather, by the same segments
  ! read the other way: each image writes its halo's values in the
  ! order of its received segments, and each owner reads, of each
  ! neighbour, the segment that neighbour received from it, entry for
  ! entry its own sent segment, and adds it. Neighbours alone
  ! communicate. Of the whole, the vector itself.
  !===================================================================!

  subroutine rows_summed(this, r)

    class(exchange), intent(in)    :: this
    real(dp)       , intent(inout) :: r(:)

    real(dp), allocatable :: segment(:)
    integer               :: nc

    if (this % identity .or. .not. allocated(this % whole_index)) return
    if (this % images == 1) return
    nc = this % num_colours

    ! The halo's values summed into their owners, along the share of
    ! every colour
    call this % shared_moved(r, 1, nc, sums=.true.)

    ! The rows of the global points, every image's terms, summed by a
    ! reduction over every image into their owners'
    if (allocated(this % global_place)) then
       if (size(this % global_place) > 0) then
          segment = merge(0.0_dp, r(this % global_place), this % global_owner == this % image)
          call this % over_images % co_sum([segment], into=segment, proportions=[1.0_dp])
          where (this % global_owner == this % image) r(this % global_place) = r(this % global_place) + segment
       end if
    end if

    ! The halo's values belong to their owners now
    where (.not. this % is_owned) r = 0.0_dp

  end subroutine rows_summed

  !===================================================================!
  ! States the summed rows of a part, from the whole's rows and the
  ! whole operator's terms (rows, columns, weights): the terms this
  ! part owns the column of, in the rows it does not own
  !===================================================================!

  subroutine state_summed_rows(this, summed, rows, columns, weights)

    class(exchange), intent(inout) :: this
    integer       , intent(in)    :: summed(:), rows(:), columns(:)
    real(dp)      , intent(in)    :: weights(:)

    type(listed_set_representation) :: summed_rows
    integer, allocatable            :: index_of(:)
    logical, allocatable            :: from_here(:)
    integer                         :: i

    summed_rows = listed_set_representation(summed)
    index_of    = [(summed_rows % local_index(rows(i)), i = 1, size(rows))]
    this % summed_row   = merge(places(this, summed), 0, this % owned_here(summed))
    this % summed_whole = summed
    from_here = index_of > 0 .and. .not. this % owned_here(rows) .and. this % owned_here(columns)
    this % term_row    = order_of_summed(summed, pack(rows, from_here))
    this % term_column = places(this, pack(columns, from_here))
    this % term_weight = pack(weights, from_here)

  end subroutine state_summed_rows

  !===================================================================!
  ! Adds the other parts' terms of the summed rows at x to y at the
  ! rows this part owns: one sum over the images of every part's
  ! partial sums. Every image calls it, the owner of no summed row too.
  !===================================================================!

  subroutine add_summed_rows(this, x, y, factor)

    class(exchange), intent(in)    :: this
    real(dp)       , intent(in)    :: x(:)
    real(dp)       , intent(inout) :: y(:)

    ! The terms times this factor, one when absent
    real(dp), intent(in), optional :: factor

    real(dp), allocatable :: partial(:)
    integer               :: e

    if (.not. allocated(this % summed_row)) return
    if (size(this % summed_row) == 0) return

    ! This image's partial sums of the summed rows it does not own
    allocate(partial(size(this % summed_row)), source=0.0_dp)
    do e = 1, size(this % term_row)
       partial(this % term_row(e)) = partial(this % term_row(e)) + this % term_weight(e) * x(this % term_column(e))
    end do

    ! A summed row sums over every point, a gauge's integral: a global
    ! quantity, every image a holder of its terms, so that its partial
    ! sums are reduced over every image, a vector of one entry a summed
    ! row and not of the whole's length
    call this % over_images % co_sum([partial], into=partial, proportions=[1.0_dp])
    if (present(factor)) partial = factor * partial
    do e = 1, size(this % summed_row)
       if (this % summed_row(e) > 0) y(this % summed_row(e)) = y(this % summed_row(e)) + partial(e)
    end do

  end subroutine add_summed_rows

  !===================================================================!
  ! Passes terms to their owners: each term (row, column, weight) to the
  ! image given, a neighbour or the owner of a global point; returns the
  ! terms other images pass to this one, in the order of their senders
  ! and of each one's terms. Each term is a member of its own, numbered
  ! uniquely over the images; the members each image receives are named
  ! to it (received), and the terms copied from their senders along the
  ! share of the terms sent and those arriving. Every image calls it at
  ! once; each call forms a share of its own, whose traffic the template
  ! forms at its first transfer.
  !
  !      sender p    sent [t1 t2 t3] to [q q r]
  !      image q     arriving [t1 t2], owned by p, copied from p
  !===================================================================!

  subroutine passed_terms(this, owners, rows, columns, weights, received_rows, received_columns, received_weights)

    class(exchange)      , intent(in)  :: this
    integer              , intent(in)  :: owners(:), rows(:), columns(:)
    real(dp)             , intent(in)  :: weights(:)
    integer , allocatable, intent(out) :: received_rows(:), received_columns(:)
    real(dp), allocatable, intent(out) :: received_weights(:)

    type(stored_directed_graph)     :: sent_name, share_name
    type(finite_set)                :: sent, arriving, share
    type(listed_set_representation) :: arrived
    type(disassembly)               :: copying
    type(stored_field)              :: records
    class(field), allocatable       :: moved
    integer , allocatable           :: ids(:)
    real(dp), allocatable           :: v(:)
    integer                         :: n, m, k, most(1)

    n = size(owners)
    allocate(received_rows(0), received_columns(0), received_weights(0))
    if (this % images == 1) return

    ! Each term a member of its own, numbered uniquely over the images,
    ! sent to the owner given; none passed where no image has a term
    call this % over_images % co_max([n], into=most)
    if (most(1) == 0) return
    ids = [((this % image - 1) * most(1) + k, k = 1, n)]
    sent_name = stored_directed_graph(n, tails=[integer ::], heads=[integer ::])
    sent      = finite_set(sent_name % vertex_set(), n, whole=ids, owners=owners)
    arriving = receive(sent, owners)
    m        = arriving % num_members()

    ! The share of the terms sent, owned here, and of those arriving,
    ! owned by their senders, each term's row, column and weight
    share_name = stored_directed_graph(n + m, tails=[integer ::], heads=[integer ::])
    share      = finite_set(share_name % vertex_set(), n + m, whole=[ids, arriving % whole_members()], &
         & owners=[spread(this % image, 1, n), arriving % owners(this % image)])
    records = stored_field('terms', share % identity(), n + m, num_components=3)
    call records % set_real_vector([[(real(rows(k), dp), real(columns(k), dp), weights(k), k = 1, n)], &
         & spread(0.0_dp, 1, 3 * m)])

    ! The terms arriving copied from their senders, ordered by their
    ! numbers: by sender, then by each one's order
    arrived = listed_set_representation(arriving % whole_members())
    call copying % copy(records, into=moved, connectivity=many_to_one(of=n + arrived % ascending_order(), &
         & from=finite_set(m), to=share))
    call moved % real_vector(v)
    received_rows    = nint(v(1::3))
    received_columns = nint(v(2::3))
    received_weights = v(3::3)

  end subroutine passed_terms

  !===================================================================!
  ! Returns the place in the part of each whole unknown given, zero for
  ! one outside the part, by a search over the part's own unknowns
  !===================================================================!

  pure function places(this, whole) result(place)

    class(exchange), intent(in) :: this
    integer        , intent(in) :: whole(:)
    integer, allocatable        :: place(:)

    integer :: i

    place = [(this % part_members % local_index(whole(i)), i = 1, size(whole))]

  end function places

  !===================================================================!
  ! Returns whether each whole unknown given is owned by this image: in
  ! the part, and owned there
  !===================================================================!

  elemental logical function owned_here(this, whole)

    class(exchange), intent(in) :: this
    integer        , intent(in) :: whole

    integer :: place

    place      = this % part_members % local_index(whole)
    owned_here = .false.
    if (place > 0) owned_here = this % is_owned(place)

  end function owned_here

  !===================================================================!
  ! Returns the position among the summed rows of each row given, each
  ! a summed row
  !===================================================================!

  pure function order_of_summed(summed, rows) result(position)

    integer, intent(in)  :: summed(:), rows(:)
    integer, allocatable :: position(:)

    type(listed_set_representation) :: summed_rows
    integer                         :: i

    summed_rows = listed_set_representation(summed)
    position    = [(summed_rows % local_index(rows(i)), i = 1, size(rows))]

  end function order_of_summed

  !===================================================================!
  ! Returns the coupling of the blocks of width consecutive unknowns:
  ! the projection of the unknowns' coupling onto the blocks, the
  ! unknowns the product of the blocks and a block's width, an edge
  ! within one block omitted
  !
  !      unknowns   1 -- 3        width 2      blocks   1 -- 2
  !                 2    4                     (1 2)    (3 4)
  !===================================================================!

  function blocked(coupling, width) result(blocks)

    class(directed_graph), intent(in) :: coupling
    integer              , intent(in) :: width
    type(stored_directed_graph)       :: blocks

    type(product_graph) :: unknowns

    unknowns = product_of(coupling % num_vertices() / width, width)
    blocks   = unknowns % projection(coupling, FIRST_FACTOR)

  end function blocked

  !===================================================================!
  ! Returns the unknowns of nb blocks of width w as the product of the
  ! blocks and a block's components, neither with edges
  !===================================================================!

  function product_of(nb, w) result(unknowns)

    integer, intent(in) :: nb, w
    type(product_graph) :: unknowns

    unknowns = product_graph(stored_directed_graph(nb, tails=[integer ::], heads=[integer ::]), &
         & stored_directed_graph(w, tails=[integer ::], heads=[integer ::]))

  end function product_of

  !===================================================================!
  ! Returns the sum of s over the images
  !===================================================================!

  real(dp) function total(this, s)
    class(exchange), intent(in) :: this
    real(dp)       , intent(in) :: s
    real(dp) :: sums(1)
    total = s
    if (this % images == 1) return
    call this % over_images % co_sum([s], into=sums, proportions=[1.0_dp])
    total = sums(1)
  end function total

  !===================================================================!
  ! Returns the largest s over the images
  !===================================================================!

  real(dp) function maximum(this, s)
    class(exchange), intent(in) :: this
    real(dp)       , intent(in) :: s
    real(dp) :: most(1)
    maximum = s
    if (this % images == 1) return
    call this % over_images % co_max([s], into=most)
    maximum = most(1)
  end function maximum

  !===================================================================!
  ! Sums an array over the images, in place: the array itself where one
  ! image forms the vector
  !===================================================================!

  subroutine summed_reals(this, a)
    class(exchange), intent(in)    :: this
    real(dp)       , intent(inout) :: a(..)
    real(dp), allocatable :: sums(:)
    if (this % images == 1) return
    select rank (a)
    rank (1)
       call this % over_images % co_sum([a], into=a, proportions=[1.0_dp])
    rank (2)
       allocate(sums(size(a)))
       call this % over_images % co_sum([a], into=sums, proportions=[1.0_dp])
       a = reshape(sums, shape(a))
    rank default
       error stop 'operation_exchange: a sum over the images reads a vector or a matrix'
    end select
  end subroutine summed_reals

  subroutine summed_integers(this, a)
    class(exchange), intent(in)    :: this
    integer        , intent(inout) :: a(:)
    if (this % images == 1) return
    call this % over_images % co_sum([a], into=a, proportions=[1.0_dp])
  end subroutine summed_integers

  !===================================================================!
  ! Returns the number of owned entries of a vector of n entries: a
  ! part's first, which the products over the owned entries read as one
  ! segment, and every entry where no part is stated
  !===================================================================!

  integer function num_owned(this, n)
    class(exchange), intent(in) :: this
    integer        , intent(in) :: n
    num_owned = n
    if (allocated(this % owned)) num_owned = size(this % owned)
  end function num_owned

  !===================================================================!
  ! Returns whether a block of a later colour in another part reads the
  ! blocks of colour col: never in the whole, which no other part reads
  !===================================================================!

  logical function read_later(this, col)
    class(exchange), intent(in) :: this
    integer        , intent(in) :: col
    read_later = .false.
    if (allocated(this % later)) read_later = this % later(col)
  end function read_later

end module operation_exchange
