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
  use view_directed        , only : directed_graph
  use view_directed_stored , only : stored_directed_graph
  use view_directed_product, only : product_graph, FIRST_FACTOR
  use relation_share_whole   , only : share_whole_relation
  use transform_partitioner, only : prescribed_partitioner
  use transform_correspondence, only : correspondence_transfer, disassembly, assembly
  use relation_correspondence , only : many_to_one, one_to_one
  use map_set                 , only : finite_set
  use map_set_representation  , only : listed_set_representation
  use operation_traversal  , only : traversal, ordered_colours, TRAVERSAL_COLOURING, TRAVERSAL_LEVEL
  use field_calculus       , only : field
  use field_stored         , only : stored_field

  implicit none

  private

  public :: exchange, blocked, state_summed_rows, replicated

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

    type(stored_directed_graph)        :: blocks, own_coupling
    type(product_graph)                :: unknowns, part_unknowns
    type(prescribed_partitioner)       :: cut
    type(traversal)                    :: colouring, levels
    class(field), allocatable          :: coloured, levelled
    type(share_whole_relation)           :: rel
    class(directed_graph), allocatable :: cut_part
    integer, allocatable               :: block_owner(:), local_blocks(:), colours(:), level(:)
    logical, allocatable               :: within(:), is_global(:)
    integer                            :: nb, w, i, b, j, e, owned_blocks, length, t, h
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
    colouring = traversal(TRAVERSAL_COLOURING)
    call colouring % apply(blocks, output=coloured)
    call coloured % integer_vector(colours)
    ! the colours ordered by the levels of each part's own coupling,
    ! an edge between two parts dropped: each part relaxes its blocks
    ! in the order they read each other, every part at once, from the
    ! other parts' blocks of the sweep before
    within = [(blocks % edge_has_head(e), e = 1, blocks % num_edges())]
    do e = 1, blocks % num_edges()
       if (within(e)) within(e) = block_owner(blocks % edge_tail(e)) == block_owner(blocks % edge_head(e))
    end do
    own_coupling = stored_directed_graph(nb, &
         & tails=pack([(blocks % edge_tail(e), e = 1, blocks % num_edges())], within), &
         & heads=pack([(max(blocks % edge_head(e), 1), e = 1, blocks % num_edges())], within))
    levels = traversal(TRAVERSAL_LEVEL)
    call levels % apply(own_coupling, output=levelled)
    call levelled % integer_vector(level)
    colours = ordered_colours(level, colours)

    ! This image's part alone
    cut = prescribed_partitioner(this % images, part=this % image, rank=block_owner)
    allocate(is_global(nb), source=.false.)
    if (present(global_points)) is_global(global_points) = .true.
    if (present(halo_coupling)) then
       call cut % partition_graph(unknowns % projection(halo_coupling, FIRST_FACTOR), cut_part, rel, &
            & everywhere=pack([(i, i = 1, nb)], is_global))
    else
       call cut % partition_graph(blocks, cut_part, rel)
    end if
    owned_blocks = count(block_owner == this % image)
    local_blocks = [(rel % global_vertex_index(i), i = 1, cut_part % num_vertices())]
    local % whole_points = finite_set(blocks % vertex_set(), nb)
    local % rel    = rel
    select type (cut_part)
    type is (stored_directed_graph)
       local % part_points = cut_part
    end select

    local % image  = this % image
    local % images = this % images
    local % width  = w
    ! the part's unknowns, the product of its blocks and the width,
    ! each the whole's unknown of the same pair
    part_unknowns = product_of(size(local_blocks), w)
    length = part_unknowns % num_vertices()
    allocate(local % whole_index(length))
    do i = 1, size(local_blocks)
       do j = 1, w
          local % whole_index(part_unknowns % vertex_of(i, j)) = unknowns % vertex_of(local_blocks(i), j)
       end do
    end do
    local % is_owned     = this % owner(local % whole_index) == this % image
    local % part_members = listed_set_representation(local % whole_index)
    local % entry_owner  = this % owner(local % whole_index)
    local % block_colour = colours(local_blocks)
    local % num_colours  = maxval(colours)
    ! a colour read later: an edge between two parts whose head, the
    ! block that reads, is of a later colour than its tail
    allocate(local % later(local % num_colours), source=.false.)
    do e = 1, blocks % num_edges()
       if (.not. blocks % edge_has_head(e)) cycle
       t = blocks % edge_tail(e)
       h = blocks % edge_head(e)
       if (block_owner(t) == block_owner(h)) cycle
       if (colours(h) > colours(t)) local % later(colours(t)) = .true.
    end do
    local % owned        = pack([(i, i = 1, length)], local % is_owned)
    ! the owned entries first, which the products over them read as one
    ! segment (num_owned)
    if (any(local % owned /= [(i, i = 1, size(local % owned))])) then
       error stop 'operation_exchange: a part numbers its owned entries first'
    end if

    ! The global points: every part's, their unknowns refreshed by a
    ! reduction over every image
    local % global_whole = [((unknowns % vertex_of(global_points_of(i), j), j = 1, w), i = 1, count(is_global))]
    local % global_owner = this % owner(local % global_whole)
    local % global_place = places(local, local % global_whole)
    if (any(local % global_place == 0)) error stop 'operation_exchange: a global point lies outside a part'

    call segments(local, blocks, block_owner, colours, local_blocks, owned_blocks, is_global)
    call allocate_outbox(max(size(local % sent), size(local % received), &
         & 1 + size(local % neighbours) * (local % num_colours + 2)))
    call converse_segments(local)

  contains

    ! the i-th global point, ascending
    integer function global_points_of(i)
      integer, intent(in)  :: i
      integer, allocatable :: listed(:)
      integer              :: k
      listed = pack([(k, k = 1, nb)], is_global)
      global_points_of = listed(i)
    end function global_points_of

  end function part

  !===================================================================!
  ! Forms the segments of a part. The neighbours are the owners of the
  ! halo blocks. One pass over the blocks owned by this image or by a
  ! neighbour reads each block's adjacent owners:
  !
  !      block of          adjacent to         is
  !      this image        neighbour k         sent to k
  !      neighbour k       this image          received from k
  !      neighbour k       an image before     before k's segment for
  !                        this one            this image, in k's outbox
  !
  ! The first pass counts the blocks of each segment, the second places
  ! their unknowns in the order of the counts. A halo block received
  ! from no neighbour, or a received block outside the part, is invalid
  ! input: the partitioner's halo is the set of blocks adjacent to the
  ! owned ones, which is what the pass reads.
  !===================================================================!

  subroutine segments(local, blocks, block_owner, colours, local_blocks, owned_blocks, is_global)

    type(exchange)             , intent(inout) :: local
    type(stored_directed_graph), intent(in)    :: blocks
    integer                    , intent(in)    :: block_owner(:), colours(:), local_blocks(:)
    integer                    , intent(in)    :: owned_blocks
    ! the global points, refreshed by a reduction and not by a neighbour
    logical                    , intent(in)    :: is_global(:)

    integer, allocatable :: neighbour_index(:), marked(:), adjacent(:)
    integer, allocatable :: send_count(:,:), receive_count(:,:), before(:)
    integer, allocatable :: send_at(:,:), receive_at(:,:), place_of(:)
    integer              :: me, w, nc, nn, nb, b, o, i, k, c, m, pass, p, j, s, r

    me = local % image
    w  = local % width
    nc = local % num_colours
    nb = size(block_owner)

    ! The neighbours, ascending, from the owners of the halo blocks
    allocate(neighbour_index(local % images), source=0)
    do i = owned_blocks + 1, size(local_blocks)
       if (is_global(local_blocks(i))) cycle
       neighbour_index(block_owner(local_blocks(i))) = 1
    end do
    nn = 0
    do k = 1, local % images
       if (neighbour_index(k) == 0) cycle
       nn = nn + 1
       neighbour_index(k) = nn
    end do
    allocate(local % neighbours(nn))
    do k = 1, local % images
       if (neighbour_index(k) > 0) local % neighbours(neighbour_index(k)) = k
    end do

    allocate(send_count(nc, nn), receive_count(nc, nn), before(nn), marked(local % images))
    allocate(local % sent_first(nc + 1, nn), local % received_first(nc + 1, nn), local % remote_first(nc + 1, nn))
    allocate(send_at(nc, nn), receive_at(nc, nn))
    allocate(place_of(nb * w), source=0)
    place_of(local % whole_index) = [(i, i = 1, size(local % whole_index))]
    marked = 0

    ! The first pass counts the blocks of each segment, the second
    ! places their unknowns in the order of the counts
    do pass = 1, 2
       if (pass == 1) then
          send_count    = 0
          receive_count = 0
          before        = 0
       else
          call segment_bounds(send_count, w, local % sent_first)
          call segment_bounds(receive_count, w, local % received_first)
          do k = 1, nn
             local % remote_first(:, k) = before(k) + local % received_first(:, k) - local % received_first(1, k) + 1
          end do
          allocate(local % sent(w * sum(send_count)))
          allocate(local % received(w * sum(receive_count)))
          send_at    = local % sent_first(1:nc, :)
          receive_at = local % received_first(1:nc, :)
       end if
       do b = 1, nb
          if (is_global(b)) cycle
          o = block_owner(b)
          if (o /= me) then
             if (neighbour_index(o) == 0) cycle
          end if
          c = colours(b)
          call blocks % adjacent_vertices(b, adjacent)
          do i = 1, size(adjacent)
             if (is_global(adjacent(i))) cycle
             m = block_owner(adjacent(i))
             ! Each adjacent image once per block and pass
             if (m == o .or. marked(m) == (pass - 1) * nb + b) cycle
             marked(m) = (pass - 1) * nb + b
             if (o == me) then
                k = neighbour_index(m)
                if (pass == 1) then
                   send_count(c, k) = send_count(c, k) + 1
                else
                   do j = 1, w
                      s = send_at(c, k)
                      local % sent(s) = place_of((b - 1) * w + j)
                      send_at(c, k) = s + 1
                   end do
                end if
             else if (m == me) then
                k = neighbour_index(o)
                if (pass == 1) then
                   receive_count(c, k) = receive_count(c, k) + 1
                else
                   do j = 1, w
                      r = receive_at(c, k)
                      p = place_of((b - 1) * w + j)
                      if (p == 0) error stop 'operation_exchange: a block sent by a neighbour lies outside the part'
                      local % received(r) = p
                      receive_at(c, k) = r + 1
                   end do
                end if
             else if (m < me .and. pass == 1) then
                k = neighbour_index(o)
                before(k) = before(k) + w
             end if
          end do
       end do
    end do

    if (size(local % received) /= (size(local_blocks) - owned_blocks &
         & - count(is_global(local_blocks(owned_blocks + 1:)))) * w) then
       error stop 'operation_exchange: the halo of the part is not the union of the neighbours'' segments'
    end if

  end subroutine segments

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
  ! States where each neighbour's halo entries received from this image
  ! begin in that neighbour's outbox (remote_received_first), read from
  ! the neighbour itself: each image writes its neighbours and the first
  ! entry of each of its received segments to its outbox, and reads, of
  ! each neighbour, the column of that neighbour's segments received
  ! from it. Neighbours alone communicate; every image calls it at once
  ! with its part, the outbox free of a gather's values.
  !
  !      outbox of image k    nn | neighbours(1:nn) | received_first
  !                                                   (nc + 1) x nn
  !===================================================================!

  subroutine converse_segments(local)

    type(exchange), intent(inout) :: local

    real(dp), allocatable :: table(:)
    integer               :: nn, nc, k, j, kk, remote_nn, first

    nn = size(local % neighbours)
    nc = local % num_colours
    allocate(local % remote_received_first(nc + 1, nn))

    ! This image's neighbours and its received segments, published
    outbox(1) = real(nn, dp)
    if (nn > 0) then
       outbox(2:1 + nn) = real(local % neighbours, dp)
       outbox(2 + nn:1 + nn + (nc + 1) * nn) = real(reshape(local % received_first, [(nc + 1) * nn]), dp)
    end if
    if (nn > 0) sync images(local % neighbours)

    ! Of each neighbour, its segments received from this image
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
       local % remote_received_first(:, kk) = nint(table(1:nc + 1))
    end do

    ! Every neighbour read before the outbox is written again
    if (nn > 0) sync images(local % neighbours)

  end subroutine converse_segments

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
