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
! Segments. The part sends to each neighbour the unknowns of its owned
! blocks adjacent to that neighbour's, one segment per neighbour in
! ascending image order, each segment in the order of the colouring of
! the whole blocks, then of the block; the halo it receives from a
! neighbour is that neighbour's segment for it, in the same order.
!
!      the outbox of image k, one buffer
!
!      |  to image 1   |  to image 3, this one    |  to image 5   |
!      | c1 | c2 | c3  |  c1   |   c2   |   c3    | c1 | c2 | c3  |
!                      ^
!                      remote_first(1, k): what image 3 reads from
!
! Both ends compute the segments from the same ownership and the same
! adjacency, so nothing is exchanged to form them, and a gather of a
! part is one write of the sent segments to this image's outbox, one
! synchronisation with the neighbours, and one contiguous read of each
! neighbour's segment: the volume per image is that of its own halo,
! not of the interface of the whole, and no image waits for an image
! that is not its neighbour, except through the one sum of the summed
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
! The runtime. The outbox is a coarray allocated in this module, by
! every image at once with the same bounds. The coarray runtime in use
! (OpenCoarrays 2.9.2 under gfortran 14) mis-sizes a remote read whose
! source or destination is vector-subscripted, and rejects one of zero
! length: every remote read here is a contiguous section of positive
! length into a contiguous vector. The reductions need no coarray
! variable: the collectives are sound.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_exchange

  use util_precision       , only : dp
  use iso_fortran_env      , only : int64
  use view_directed        , only : directed_graph
  use view_directed_stored , only : stored_directed_graph
  use view_directed_product, only : product_graph, FIRST_FACTOR
  use relation_share_whole   , only : share_whole_relation
  use transform_partitioner, only : prescribed_partitioner
  use transform_correspondence, only : correspondence_transfer, disassembly, assembly
  use relation_correspondence , only : many_to_one, one_to_one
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

     ! Of a part: the coupling of the whole's points, a graph on the
     ! points, the part's points cut from it, and the relation the cut
     ! wrote between them
     type(stored_directed_graph) :: part_points

     ! The whole's points, named as a set: their identity and count
     type(finite_set) :: whole_points
     type(share_whole_relation)    :: rel

     ! Of a part: the colour of each of its blocks in the colouring of
     ! the whole blocks, and the number of colours
     integer, allocatable :: block_colour(:)
     integer              :: num_colours = 0

     ! Of a part: whether each colour is read later, by a block of a
     ! later colour in another part (read_later)
     logical, allocatable :: later(:)

     ! Of a part: the neighbouring images, ascending; the entries sent,
     ! in the order of the outbox, those of neighbour k and colour c at
     ! sent_first(c, k):sent_first(c + 1, k) - 1; the halo entries
     ! received, in the order of the neighbours' segments, those of
     ! neighbour k and colour c at
     ! received_first(c, k):received_first(c + 1, k) - 1, read from the
     ! neighbour's outbox from remote_first(c, k)
     integer, allocatable :: neighbours(:)
     integer, allocatable :: sent(:), received(:)
     integer, allocatable :: sent_first(:,:), received_first(:,:), remote_first(:,:)

     ! Of a part: where each neighbour's halo entries received from this
     ! image begin in that neighbour's outbox, by colour, so that the
     ! halo's values return to their owner (rows_summed), the converse of
     ! the gather, read from the neighbour's own segments
     integer, allocatable :: remote_received_first(:,:)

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
     procedure :: whole_point
     procedure :: restricted
     procedure :: restriction
     procedure :: assembled
     procedure :: restricted_triples
     procedure :: columns_completed
     procedure :: add_summed_rows
     procedure :: rows_summed
     procedure :: rows_completed

  end type exchange

  interface exchange
     module procedure create
  end interface exchange

  ! The outbox: the segments this image sends, in two buffers alternated
  ! by every gather of a part. A neighbour reads a buffer after the
  ! synchronisation of its gather; the next gather writes the other
  ! buffer, and the one after it passes a synchronisation the neighbour
  ! reaches only after its read, so no read is overtaken by a write.
  !
  !      gather     1          2          3          4
  !      writes     buffer 1   buffer 2   buffer 1   buffer 2
  !
  ! One vector, the second buffer after the first, each of the largest
  ! segment total over the images, the bounds being the same on every
  ! image.
  real(dp), allocatable :: outbox(:)[:]

  ! The buffer the last gather wrote; the first gather writes buffer 1
  integer :: buffer = 2

  ! The terms an image passes to its neighbours' owners (passed_terms):
  ! its neighbours, where each one's terms begin, and the terms, three
  ! entries each, written by every image and read by its neighbours
  real(dp), allocatable :: passed_box(:)[:]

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
         & to=finite_set(this % unknowns % vertex_set(), size(owner)))
    this % owned    = pack([(i, i = 1, size(owner))], this % is_owned)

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
    allocate(local % neighbours(0), local % sent(0), local % received(0))

  end function replicated

  !===================================================================!
  ! Returns the part of this image, cut by the partitioner from the
  ! coupling of the points with the whole's ownership adopted: whole
  ! points, the owned first; and the segments sent to and received from
  ! each neighbour, from one pass over the adjacency of the points.
  ! Every image calls this at once: the outbox is allocated here. A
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
    type(share_whole_relation)         :: rel
    class(directed_graph), allocatable :: cut_part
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
       call cut % partition_graph(unknowns % projection(halo_coupling, FIRST_FACTOR), cut_part, rel, &
            & everywhere=pack([(i, i = 1, nb)], is_global))
    else
       call cut % partition_graph(blocks, cut_part, rel)
    end if

    ! The part made from its own points alone
    select type (cut_part)
    type is (stored_directed_graph)
       local = part_of_points(cut_part, rel, finite_set(blocks % vertex_set(), nb), w, &
            & pack([(i, i = 1, nb)], is_global))
    end select

  end function part

  !===================================================================!
  ! Returns the part of this image made from its own
  ! points alone: the graph of its points, owned first and the halo
  ! after, each point's whole point and owner (the relation the cut
  ! wrote), the whole's points as a set, the width of a point's tuple,
  ! and the global points (global_place). Nothing the length of the
  ! whole is read or stored, and the images that communicate are the
  ! neighbours, but for the reductions of a few entries the colouring,
  ! the numbering of the colours and the global points need.
  !
  ! The colouring is the images' together (distributed_colours): no
  ! two adjacent points of one colour, the global points of colour 1,
  ! read first. The colours are ordered by the levels of each part's
  ! own coupling, the pairs (level, colour) that occur on any image
  ! numbered alike on every image. The segments order their points by
  ! colour and by whole point on both sides, and each image checks of
  ! each neighbour that it receives what the neighbour sends.
  !===================================================================!

  function part_of_points(graph, rel, whole_points, width, global_points) result(local)

    type(stored_directed_graph), intent(in) :: graph
    type(share_whole_relation) , intent(in) :: rel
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
    integer                            :: n, owned_points, i, j, e, t, h, w

    w = width
    n = graph % num_vertices()
    local % image        = this_image()
    local % images       = num_images()
    local % width        = w
    local % whole_points = whole_points
    local % rel          = rel
    local % part_points  = graph

    ! Each point's whole point and owner, and the global points among them
    point   = [(rel % global_vertex_index(i), i = 1, n)]
    owner   = [(rel % vertex_owner_part(i), i = 1, n)]
    globals = listed_set_representation(global_points)
    is_global = [(globals % has(point(i)), i = 1, n)]
    owned_points = count(owner == local % image)
    if (any(owner(1:owned_points) /= local % image)) then
       error stop 'operation_exchange: a part numbers its owned points first'
    end if

    ! The part's unknowns, a point's tuple after another, each the
    ! whole's unknown of the same pair
    allocate(local % whole_index(n * w))
    do i = 1, n
       do j = 1, w
          local % whole_index((i - 1) * w + j) = (point(i) - 1) * w + j
       end do
    end do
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
    local % num_colours  = maxval([colour, 1])
    call co_max(local % num_colours)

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
    call later_of_every_image(local % later)

    ! The segments by the final colours
    call local_segments(local, graph, point, owner, is_global, colour)

  end function part_of_points

  !===================================================================!
  ! Returns whether each colour is read later on any image: a vector of
  ! one entry a colour reduced over every image
  !===================================================================!

  subroutine later_of_every_image(later)

    logical, intent(inout) :: later(:)

    integer, allocatable :: flag(:)

    flag = merge(1, 0, later)
    call co_max(flag)
    later = flag == 1

  end subroutine later_of_every_image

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
    integer               :: n, i, k, c, remaining, w
    logical               :: ready

    n = size(point)
    w = local % width
    allocate(colour(n), source=0)
    where (is_global) colour = 1

    ! The segments of one colour, through which the colours are gathered
    local % block_colour = spread(1, 1, n)
    call local_segments(local, graph, point, owner, is_global, local % block_colour)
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
       remaining = count(owner == local % image .and. colour == 0)
       call co_max(remaining)
       if (remaining == 0) exit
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

    integer , allocatable :: occurs(:,:)
    real(dp), allocatable :: x(:)
    integer               :: n, i, k, l, c, nl, nc, w

    n  = size(owner)
    w  = local % width
    nl = maxval([level, 1])
    nc = maxval([colour, 1])
    call co_max(nl)
    call co_max(nc)
    allocate(occurs(nl, nc), source=0)
    do i = 1, n
       if (owner(i) == local % image) occurs(max(level(i), 1), colour(i)) = 1
    end do
    call co_max(occurs)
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
  ! Forms the segments of a part from its own points alone: the
  ! neighbours the owners of its halo, the global points aside; each
  ! owned point sent to each neighbour owning a point adjacent to it,
  ! each halo point received from its owner, both in the order of
  ! colour and whole point, so that a neighbour's segment and this
  ! image's agree entry for entry; then where each segment begins in
  ! each neighbour's outbox, read from the neighbour, which checks that
  ! each image receives what its neighbour sends (local_converse).
  !===================================================================!

  subroutine local_segments(local, graph, point, owner, is_global, colour)

    type(exchange)             , intent(inout) :: local
    type(stored_directed_graph), intent(in)    :: graph
    integer                    , intent(in)    :: point(:), owner(:), colour(:)
    logical                    , intent(in)    :: is_global(:)

    integer, allocatable :: adjacent(:), order(:)
    logical, allocatable :: sends(:,:)
    integer              :: n, nn, nc, me, w, i, k, kk, c, m, at, count_s, count_r

    n  = size(point)
    w  = local % width
    me = local % image
    nc = maxval([colour, 1])
    call co_max(nc)
    local % num_colours = nc

    ! The neighbours, ascending: the owners of the halo, the global
    ! points aside
    local % neighbours = unique_ascending(pack(owner, owner /= me .and. .not. is_global))
    nn = size(local % neighbours)

    ! Which owned point goes to which neighbour
    allocate(sends(n, nn), source=.false.)
    do i = 1, n
       if (owner(i) /= me .or. is_global(i)) cycle
       call graph % adjacent_vertices(i, adjacent)
       do k = 1, size(adjacent)
          if (is_global(adjacent(k))) cycle
          m = owner(adjacent(k))
          if (m == me) cycle
          kk = findloc(local % neighbours, m, dim=1)
          if (kk == 0) error stop 'operation_exchange: a point adjacent to an owned one is owned by no neighbour'
          sends(i, kk) = .true.
       end do
    end do

    ! The points in the order of colour and whole point
    order = order_by_colour_and_point(colour, point)

    ! The sent and received entries, segment by segment: the bounds
    ! counted first, the entries placed after
    if (allocated(local % sent_first)) deallocate(local % sent_first)
    if (allocated(local % received_first)) deallocate(local % received_first)
    allocate(local % sent_first(nc + 1, nn), local % received_first(nc + 1, nn))
    count_s = 1
    count_r = 1
    do kk = 1, nn
       do c = 1, nc
          local % sent_first(c, kk)     = count_s
          local % received_first(c, kk) = count_r
       end do
       do at = 1, n
          i = order(at)
          if (is_global(i)) cycle
          if (owner(i) == me .and. sends(i, kk)) then
             local % sent_first(colour(i) + 1:, kk) = local % sent_first(colour(i) + 1:, kk) + w
             count_s = count_s + w
          else if (owner(i) == local % neighbours(kk)) then
             local % received_first(colour(i) + 1:, kk) = local % received_first(colour(i) + 1:, kk) + w
             count_r = count_r + w
          end if
       end do
       local % sent_first(nc + 1, kk)     = count_s
       local % received_first(nc + 1, kk) = count_r
    end do
    if (allocated(local % sent)) deallocate(local % sent)
    if (allocated(local % received)) deallocate(local % received)
    allocate(local % sent(count_s - 1), local % received(count_r - 1))
    count_s = 0
    count_r = 0
    do kk = 1, nn
       do at = 1, n
          i = order(at)
          if (is_global(i)) cycle
          if (owner(i) == me .and. sends(i, kk)) then
             local % sent(count_s + 1:count_s + w) = [((i - 1) * w + k, k = 1, w)]
             count_s = count_s + w
          else if (owner(i) == local % neighbours(kk)) then
             local % received(count_r + 1:count_r + w) = [((i - 1) * w + k, k = 1, w)]
             count_r = count_r + w
          end if
       end do
    end do
    if (size(local % received) /= w * count(owner /= me .and. .not. is_global)) then
       error stop 'operation_exchange: the halo of the part is not the union of the neighbours'' segments'
    end if

    ! Where each segment begins in each neighbour's outbox
    call allocate_outbox(max(size(local % sent), size(local % received), 1 + nn * (2 * (nc + 1) + 1)))
    call local_converse(local)

  end subroutine local_segments

  !===================================================================!
  ! Returns the distinct values given, ascending
  !===================================================================!

  pure function unique_ascending(values) result(distinct)

    integer, intent(in)  :: values(:)
    integer, allocatable :: distinct(:)

    type(listed_set_representation) :: set
    integer                         :: i, k
    integer, allocatable            :: sorted(:)

    set = listed_set_representation(values)
    allocate(sorted(set % num_members()))
    do i = 1, set % num_members()
       sorted(i) = set % member(i)
    end do
    ! the members by value
    do i = 2, size(sorted)
       k = i
       do while (k > 1)
          if (sorted(k - 1) <= sorted(k)) exit
          sorted(k - 1:k) = [sorted(k), sorted(k - 1)]
          k = k - 1
       end do
    end do
    distinct = sorted

  end function unique_ascending

  !===================================================================!
  ! Returns the points in the order of colour, then of whole point
  !===================================================================!

  pure function order_by_colour_and_point(colour, point) result(order)

    integer, intent(in)  :: colour(:), point(:)
    integer, allocatable :: order(:)

    integer, allocatable :: work(:)
    integer              :: i, width, lo, mid, hi, a, b, k

    order = [(i, i = 1, size(point))]
    allocate(work(size(point)))

    ! A merge sort, runs of one, two, four, ... merged
    width = 1
    do while (width < size(order))
       lo = 1
       do while (lo <= size(order))
          mid = min(lo + width, size(order) + 1)
          hi  = min(lo + 2 * width, size(order) + 1)
          a = lo
          b = mid
          do k = lo, hi - 1
             if (a < mid .and. (b >= hi .or. precedes(order(a), order(b)))) then
                work(k) = order(a)
                a = a + 1
             else
                work(k) = order(b)
                b = b + 1
             end if
          end do
          lo = hi
       end do
       order = work
       width = 2 * width
    end do

  contains

    pure logical function precedes(x, y)
      integer, intent(in) :: x, y
      precedes = colour(x) < colour(y) .or. (colour(x) == colour(y) .and. point(x) <= point(y))
    end function precedes

  end function order_by_colour_and_point


  !===================================================================!
  ! Returns the first entry of each (colour, neighbour) segment: the
  ! segments of one neighbour consecutive by colour and the neighbours
  ! consecutive, each block counted contributing w entries, and one
  ! past the last segment of each neighbour in row nc + 1
  !===================================================================!

  pure subroutine segment_bounds(count, w, first)
    integer, intent(in)  :: count(:,:), w
    integer, intent(out) :: first(:,:)
    integer              :: c, k, n
    n = 1
    do k = 1, size(count, 2)
       do c = 1, size(count, 1)
          first(c, k) = n
          n = n + w * count(c, k)
       end do
       first(size(count, 1) + 1, k) = n
    end do
  end subroutine segment_bounds

  !===================================================================!
  ! States, of each neighbour, where its segment for this image begins
  ! in its outbox (remote_first) and where its halo entries received
  ! from this image begin there (remote_received_first), read from the
  ! neighbour itself, and refuses a part whose segment from a neighbour
  ! differs in any colour from the neighbour's segment for it: each
  ! image writes its neighbours and the first entry of each of its sent
  ! and received segments to its outbox, and reads, of each neighbour,
  ! the columns for itself. Neighbours alone communicate; every image
  ! calls it at once with its part.
  !
  !      outbox of image k    nn | neighbours(1:nn) | sent_first and
  !                           received_first, (nc + 1) x nn each
  !===================================================================!

  subroutine local_converse(local)

    type(exchange), intent(inout) :: local

    real(dp), allocatable :: table(:)
    integer , allocatable :: their_sent(:), their_received(:)
    integer               :: nn, nc, k, j, kk, remote_nn, first, columns

    nn = size(local % neighbours)
    nc = local % num_colours
    if (allocated(local % remote_first)) deallocate(local % remote_first)
    if (allocated(local % remote_received_first)) deallocate(local % remote_received_first)
    allocate(local % remote_first(nc + 1, nn), local % remote_received_first(nc + 1, nn))

    ! This image's neighbours and its segments, published
    columns = (nc + 1) * nn
    outbox(1) = real(nn, dp)
    if (nn > 0) then
       outbox(2:1 + nn) = real(local % neighbours, dp)
       outbox(2 + nn:1 + nn + columns) = real(reshape(local % sent_first, [columns]), dp)
       outbox(2 + nn + columns:1 + nn + 2 * columns) = real(reshape(local % received_first, [columns]), dp)
    end if
    if (nn > 0) sync images(local % neighbours)

    ! Of each neighbour, its segments for this image
    allocate(table(size(outbox)))
    do kk = 1, nn
       k = local % neighbours(kk)
       call read_remote(outbox, 1, 1, k, table)
       remote_nn = nint(table(1))
       call read_remote(outbox, 2, 1 + remote_nn, k, table)
       j = findloc(nint(table(1:remote_nn)), local % image, dim=1)
       if (j == 0) error stop 'operation_exchange: a neighbour does not name this image among its neighbours'
       first = 2 + remote_nn + (j - 1) * (nc + 1)
       call read_remote(outbox, first, first + nc, k, table)
       their_sent = nint(table(1:nc + 1))
       first = 2 + remote_nn + remote_nn * (nc + 1) + (j - 1) * (nc + 1)
       call read_remote(outbox, first, first + nc, k, table)
       their_received = nint(table(1:nc + 1))
       local % remote_first(:, kk)          = their_sent
       local % remote_received_first(:, kk) = their_received

       ! The neighbour's segment for this image, colour by colour, is
       ! the one this image receives, and the converse
       if (any(their_sent(2:) - their_sent(:nc) /= local % received_first(2:, kk) - local % received_first(:nc, kk)) .or. &
            & any(their_received(2:) - their_received(:nc) /= local % sent_first(2:, kk) - local % sent_first(:nc, kk))) then
          error stop 'operation_exchange: a part receives from a neighbour what the neighbour does not send to it'
       end if
    end do

    ! Every neighbour read before the outbox is written again
    if (nn > 0) sync images(local % neighbours)

  end subroutine local_converse

  !===================================================================!
  ! Allocates the outbox of the length given on this image, by every
  ! image at once with the largest length over the images. An outbox
  ! at least that long is left as it is: a reallocation synchronises
  ! every image, and an exchange formed earlier still writes within the
  ! length it was formed with.
  !===================================================================!

  subroutine allocate_outbox(length)

    integer, intent(in) :: length

    integer :: needed

    needed = max(length, 1)
    call co_max(needed)
    if (allocated(outbox)) then
       if (size(outbox) >= 2 * needed) return
       deallocate(outbox)
    end if
    allocate(outbox(2 * needed)[*])
    outbox = 0.0_dp

  end subroutine allocate_outbox

  !===================================================================!
  ! Gathers a vector. Of the whole, by one sum over the images of the
  ! vector with every entry not owned set to zero: each entry is owned
  ! by one image, so the sum is the owner's value everywhere. Of a part,
  ! by the neighbour exchange: the sent segments written to this
  ! image's outbox, one synchronisation with the neighbours, and each
  ! neighbour's segment for this image read from its outbox into the
  ! halo. Every image calls it, with the same colours.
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

    real(dp), allocatable     :: segment(:)
    type(assembly)            :: accumulate
    type(stored_field)        :: vector, owned
    class(field), allocatable :: whole
    integer               :: c1, c2, k, a, b, ra, rb, shift

    if (this % images == 1) return
    if (.not. allocated(this % whole_index)) then
       ! The owned entries, counted once across the images: their mean
       ! with the proportions one where owned and zero elsewhere
       vector = stored_field('unknowns', this % unknowns % vertex_set(), size(x))
       call vector % set_real_vector(x)
       owned  = stored_field('proportions', this % unknowns % vertex_set(), size(x))
       call owned % set_real_vector(merge(1.0_dp, 0.0_dp, this % is_owned))
       call accumulate % mean(vector, into=whole, connectivity=this % itself, proportions=owned)
       call whole % real_vector(segment)
       x = segment
       return
    end if
    c1 = 1
    c2 = this % num_colours
    if (present(colours)) then
       c1 = colours(1)
       c2 = colours(2)
    end if
    buffer = 3 - buffer
    shift  = (buffer - 1) * (size(outbox) / 2)
    allocate(segment(size(this % received)))
    do k = 1, size(this % neighbours)
       a = this % sent_first(c1, k)
       b = this % sent_first(c2 + 1, k) - 1
       if (b < a) cycle
       outbox(shift + a:shift + b) = x(this % sent(a:b))
    end do
    if (size(this % neighbours) > 0) sync images(this % neighbours)
    do k = 1, size(this % neighbours)
       a  = this % received_first(c1, k)
       b  = this % received_first(c2 + 1, k) - 1
       ! A section of no entries is not read: the runtime rejects a
       ! remote read of zero length
       if (b < a) cycle
       ra = shift + this % remote_first(c1, k)
       rb = ra + b - a
       ! Into a contiguous vector first: the runtime mis-sizes a remote
       ! read whose destination is vector-subscripted
       call read_remote(outbox, ra, rb, this % neighbours(k), segment)
       x(this % received(a:b)) = segment(1:b - a + 1)
    end do
    call global_refreshed(this, x, c1, c2)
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
    call co_sum(values)
    x(this % global_place) = values

  end subroutine global_refreshed

  !===================================================================!
  ! Reads the entries first..last of the box on the image into the
  ! leading entries of segment. The box is an allocatable dummy
  ! argument: gfortran 15 stops with an internal error compiling a
  ! remote read of a module coarray named directly in a module
  ! procedure, and the remote image faults reading through an
  ! assumed-shape dummy.
  !
  !      box on image i:   [ . . . x x x x . . ]
  !                              first   last
  !      segment:          [ x x x x . . . ]
  !===================================================================!

  subroutine read_remote(box, first, last, image, segment)

    real(dp), allocatable, intent(in) :: box(:)[:]
    integer , intent(in)    :: first, last, image
    real(dp), intent(inout) :: segment(:)

    segment(1:last - first + 1) = box(first:last)[image]

  end subroutine read_remote

  !===================================================================!
  ! Returns the count of the part's points, the owned first
  !===================================================================!

  pure integer function num_part_points(this)

    class(exchange), intent(in) :: this

    num_part_points = this % part_points % num_vertices()

  end function num_part_points

  !===================================================================!
  ! Returns the whole's point that the part's point i is, the relation
  ! the cut wrote read forward
  !===================================================================!

  integer function whole_point(this, i)

    class(exchange), intent(in) :: this
    integer        , intent(in) :: i

    whole_point = this % rel % global_vertex_index(i)

  end function whole_point

  !===================================================================!
  ! Returns the many-to-one correspondence of the part's points to the
  ! whole's, the one the cut wrote: each part point's image its whole
  ! point
  !===================================================================!

  function part_in_whole(this) result(along)

    class(exchange), intent(in) :: this
    type(many_to_one)           :: along

    integer :: point

    along = many_to_one(of=[(this % rel % global_index(point, .true.), point = 1, this % part_points % num_vertices())], &
         & from=finite_set(this % part_points % vertex_set(), this % part_points % num_vertices()), &
         & to=this % whole_points)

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
    call disassemble % apply(whole, into=part_data, connectivity=part_in_whole(this))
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
  ! Returns the whole vector of the parts' owned entries: each part's
  ! vector a field on its points, assembled into the whole's points in
  ! accordance with the correspondence the cut wrote and the
  ! proportions, one for an owned point and zero for a halo point, the
  ! assembly summing over the images
  !===================================================================!

  function assembled(this, x) result(y)

    class(exchange)      , intent(in) :: this
    real(dp)             , intent(in) :: x(:)
    real(dp), allocatable             :: y(:)

    type(disassembly)                           :: disassemble
    class(correspondence_transfer), allocatable :: assemble
    type(stored_field)                          :: local, proportions
    class(field), allocatable                   :: whole
    integer                                     :: point

    if (this % identity) then
       y = x
       return
    end if
    local = stored_field('unknowns', this % part_points % vertex_set(), this % part_points % num_vertices(), &
         & num_components=this % width)
    call local % set_real_vector(x)

    ! The proportions: one for a point this part owns, zero for its halo
    proportions = stored_field('proportions', this % part_points % vertex_set(), this % part_points % num_vertices())
    call proportions % set_real_vector([(merge(1.0_dp, 0.0_dp, .not. this % rel % has_part_relation() .or. &
         & this % rel % owner_part(point, .true.) == this % rel % part_id()), &
         & point = 1, this % part_points % num_vertices())])

    ! The assembly, the converse of the disassembly, summing over the
    ! images itself
    assemble = disassemble % converse()
    call assemble % apply(local, into=whole, connectivity=part_in_whole(this), proportions=proportions)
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

    owned_row = owned_here(this, rows)
    if (present(summed)) then
       summed_rows = listed_set_representation(summed)
       do e = 1, size(rows)
          if (owned_row(e) .and. summed_rows % has(rows(e))) owned_row(e) = owned_here(this, columns(e))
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
  ! every term by its whole unknowns, by one sum over the images, and
  ! receives the terms of its own columns in the rows of its halo; a
  ! term of a row it does not own is not its own, and is dropped. The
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
    call passed_terms(this, this % entry_owner(pack(columns, passed)), &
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
  ! unknowns, by one sum over the images, and retains the terms of the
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
    call passed_terms(this, this % entry_owner(pack(rows, .not. stated)), &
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
    integer               :: k, a, b, ra, rb, shift, nc

    if (this % identity .or. .not. allocated(this % whole_index)) return
    if (this % images == 1) return
    nc = this % num_colours

    ! The halo's values, written in the order of the received segments
    buffer = 3 - buffer
    shift  = (buffer - 1) * (size(outbox) / 2)
    do k = 1, size(this % neighbours)
       a = this % received_first(1, k)
       b = this % received_first(nc + 1, k) - 1
       if (b < a) cycle
       outbox(shift + a:shift + b) = r(this % received(a:b))
    end do
    if (size(this % neighbours) > 0) sync images(this % neighbours)

    ! Each owner adds, of each neighbour, the values of its own entries
    allocate(segment(max(1, size(this % sent))))
    do k = 1, size(this % neighbours)
       a = this % sent_first(1, k)
       b = this % sent_first(nc + 1, k) - 1
       if (b < a) cycle
       ra = shift + this % remote_received_first(1, k)
       rb = ra + b - a
       call read_remote(outbox, ra, rb, this % neighbours(k), segment)
       r(this % sent(a:b)) = r(this % sent(a:b)) + segment(1:b - a + 1)
    end do

    ! The rows of the global points, every image's terms, summed by a
    ! reduction over every image into their owners'
    if (allocated(this % global_place)) then
       if (size(this % global_place) > 0) then
          segment = merge(0.0_dp, r(this % global_place), this % global_owner == this % image)
          call co_sum(segment)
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

    type(exchange), intent(inout) :: this
    integer       , intent(in)    :: summed(:), rows(:), columns(:)
    real(dp)      , intent(in)    :: weights(:)

    type(listed_set_representation) :: summed_rows
    integer, allocatable            :: index_of(:)
    logical, allocatable            :: from_here(:)
    integer                         :: i

    summed_rows = listed_set_representation(summed)
    index_of    = [(summed_rows % local_index(rows(i)), i = 1, size(rows))]
    this % summed_row   = merge(places(this, summed), 0, owned_here(this, summed))
    this % summed_whole = summed
    from_here = index_of > 0 .and. .not. owned_here(this, rows) .and. owned_here(this, columns)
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
    call co_sum(partial)
    if (present(factor)) partial = factor * partial
    do e = 1, size(this % summed_row)
       if (this % summed_row(e) > 0) y(this % summed_row(e)) = y(this % summed_row(e)) + partial(e)
    end do

  end subroutine add_summed_rows

  !===================================================================!
  ! Passes terms to their owners through the neighbours alone: each
  ! term (row, column, weight) to the image given, a neighbour; returns
  ! the terms this image's neighbours pass to it, in the order of the
  ! neighbours and of each one's terms. Each image writes its
  ! neighbours, where each one's terms begin and the terms to its box;
  ! each reads, of each neighbour, the terms that neighbour wrote for
  ! it. Every image calls it at once: the box is sized by the largest
  ! length over the images, the one scalar reduced over all of them.
  !
  !      box of image k    nn | neighbours(1:nn) | first(1:nn + 1) |
  !                        terms for neighbour 1 | ... (3 entries each)
  !===================================================================!

  subroutine passed_terms(this, owners, rows, columns, weights, received_rows, received_columns, received_weights)

    class(exchange)      , intent(in)  :: this
    integer              , intent(in)  :: owners(:), rows(:), columns(:)
    real(dp)             , intent(in)  :: weights(:)
    integer , allocatable, intent(out) :: received_rows(:), received_columns(:)
    real(dp), allocatable, intent(out) :: received_weights(:)

    real(dp), allocatable :: header(:), values(:)
    integer , allocatable :: count_of(:), first(:), at(:)
    logical , allocatable :: neighbouring(:)
    integer               :: nn, k, kk, e, j, needed, remote_nn, a, b, t

    nn = size(this % neighbours)
    allocate(received_rows(0), received_columns(0), received_weights(0))
    if (this % images == 1) return

    ! A term for an image that is not a neighbour, of a global point,
    ! passed by a reduction over every image (global_terms)
    neighbouring = [(any(this % neighbours == owners(e)), e = 1, size(owners))]
    call global_terms(this, pack(owners, .not. neighbouring), pack(rows, .not. neighbouring), &
         & pack(columns, .not. neighbouring), pack(weights, .not. neighbouring), &
         & received_rows, received_columns, received_weights)

    ! The terms for each neighbour, counted, then where each begins
    allocate(count_of(nn), source=0)
    do e = 1, size(owners)
       if (.not. neighbouring(e)) cycle
       kk = findloc(this % neighbours, owners(e), dim=1)
       count_of(kk) = count_of(kk) + 1
    end do
    allocate(first(nn + 1))
    first(1) = 2 + nn + (nn + 1)
    do kk = 1, nn
       first(kk + 1) = first(kk) + 3 * count_of(kk)
    end do

    ! The box sized by the longest over the images
    needed = first(nn + 1) - 1
    call co_max(needed)
    if (allocated(passed_box)) then
       if (size(passed_box) < needed) deallocate(passed_box)
    end if
    if (.not. allocated(passed_box)) allocate(passed_box(needed)[*])

    ! This image's neighbours, where each one's terms begin, the terms
    passed_box(1) = real(nn, dp)
    if (nn > 0) then
       passed_box(2:1 + nn)               = real(this % neighbours, dp)
       passed_box(2 + nn:2 + nn + nn)     = real(first, dp)
    end if
    at = first(1:nn)
    do e = 1, size(owners)
       if (.not. neighbouring(e)) cycle
       kk = findloc(this % neighbours, owners(e), dim=1)
       passed_box(at(kk):at(kk) + 2) = [real(rows(e), dp), real(columns(e), dp), weights(e)]
       at(kk) = at(kk) + 3
    end do
    if (nn > 0) sync images(this % neighbours)

    ! Of each neighbour, the terms it wrote for this image
    allocate(header(size(passed_box)), values(size(passed_box)))
    do kk = 1, nn
       k = this % neighbours(kk)
       call read_remote(passed_box, 1, 1, k, header)
       remote_nn = nint(header(1))
       call read_remote(passed_box, 2, 2 + 2 * remote_nn, k, header)
       j = findloc(nint(header(1:remote_nn)), this % image, dim=1)
       if (j == 0) error stop 'operation_exchange: a neighbour does not name this image among its neighbours'
       a = nint(header(remote_nn + j))
       b = nint(header(remote_nn + j + 1)) - 1
       if (b < a) cycle
       call read_remote(passed_box, a, b, k, values)
       do t = 1, (b - a + 1) / 3
          received_rows    = [received_rows, nint(values(3 * t - 2))]
          received_columns = [received_columns, nint(values(3 * t - 1))]
          received_weights = [received_weights, values(3 * t)]
       end do
    end do

    ! Every neighbour read before the box is written again
    if (nn > 0) sync images(this % neighbours)

  end subroutine passed_terms

  !===================================================================!
  ! Passes terms to owners that are not neighbours, the terms of the
  ! global points' rows and columns, by a reduction over every image:
  ! their number first, a scalar, and only where some image has any,
  ! each image's terms in a segment of its own, in the order of the
  ! images; each image retains those for it. Every image calls it at
  ! once. Appends to the terms received.
  !===================================================================!

  subroutine global_terms(this, owners, rows, columns, weights, received_rows, received_columns, received_weights)

    class(exchange)      , intent(in)    :: this
    integer              , intent(in)    :: owners(:), rows(:), columns(:)
    real(dp)             , intent(in)    :: weights(:)
    integer , allocatable, intent(inout) :: received_rows(:), received_columns(:)
    real(dp), allocatable, intent(inout) :: received_weights(:)

    integer , allocatable :: count_of(:), to(:), passed_row(:), passed_column(:)
    real(dp), allocatable :: passed_weight(:)
    logical , allocatable :: addressed(:)
    integer               :: total, own, first

    total = size(owners)
    call co_sum(total)
    if (total == 0) return
    own = size(owners)
    allocate(count_of(this % images), source=0)
    count_of(this % image) = own
    call co_sum(count_of)
    first = sum(count_of(1:this % image - 1))
    allocate(to(total), passed_row(total), passed_column(total), source=0)
    allocate(passed_weight(total), source=0.0_dp)
    to(first + 1:first + own)            = owners
    passed_row(first + 1:first + own)    = rows
    passed_column(first + 1:first + own) = columns
    passed_weight(first + 1:first + own) = weights
    call co_sum(to)
    call co_sum(passed_row)
    call co_sum(passed_column)
    call co_sum(passed_weight)
    addressed = to == this % image
    received_rows    = [received_rows, pack(passed_row, addressed)]
    received_columns = [received_columns, pack(passed_column, addressed)]
    received_weights = [received_weights, pack(passed_weight, addressed)]

  end subroutine global_terms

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
    total = s
    if (this % images > 1) call co_sum(total)
  end function total

  !===================================================================!
  ! Returns the largest s over the images
  !===================================================================!

  real(dp) function maximum(this, s)
    class(exchange), intent(in) :: this
    real(dp)       , intent(in) :: s
    maximum = s
    if (this % images > 1) call co_max(maximum)
  end function maximum

  !===================================================================!
  ! Sums an array over the images, in place: the array itself where one
  ! image forms the vector
  !===================================================================!

  subroutine summed_reals(this, a)
    class(exchange), intent(in)    :: this
    real(dp)       , intent(inout) :: a(..)
    if (this % images == 1) return
    select rank (a)
    rank (1)
       call co_sum(a)
    rank (2)
       call co_sum(a)
    rank default
       error stop 'operation_exchange: a sum over the images reads a vector or a matrix'
    end select
  end subroutine summed_reals

  subroutine summed_integers(this, a)
    class(exchange), intent(in)    :: this
    integer        , intent(inout) :: a(:)
    if (this % images > 1) call co_sum(a)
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
