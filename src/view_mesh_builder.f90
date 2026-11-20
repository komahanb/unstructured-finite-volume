!=====================================================================!
! Module that builds a mesh. A gmsh file becomes a mesh in one call,
!
!      m = mesh_from_gmsh('square-10.msh')
!
! The pipeline is the prime decomposition stated in
! view_mesh_geometry. The loader parses the file into member sets, the
! cell-to-vertex relation, the vertex coordinates and the tag names;
! the geometry module derives the face set, the incidence relations and
! every measurement; and this builder assembles the results as the
! mesh, the directed view whose vertices are cells and whose edges are
! the two-cell faces, with the measurements as fields and the tag names
! on the boundary edges:
!
!   file.msh --> loader --> cells -> vertices, coordinates, tags
!                              |
!                              v
!                           geometry --> faces, incidence, measurements
!                              |
!                              v
!                           builder --> the mesh
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module view_mesh_builder

  use util_precision   , only : dp
  use view_mesh        , only : mesh, values_of
  use map_set_representation, only : listed_set_representation
  use util_string      , only : string
  use view_mesh_loader , only : mesh_loader
  use view_gmsh_loader , only : gmsh_loader
  use view_mesh_geometry, only : element_dimension
  use operation_reference_element, only : reference_element, numbered_cells, quadrature_rule, &
       & CELL_SEGMENT, CELL_QUADRANGLE, CELL_HEXAHEDRON
  use operation_spline   , only : spline_patch, joined_points, smooth_points
  use view_mesh_geometry, only : derive_faces, derive_face_cells, &
       & mesh_from_incidence
  use relation_correspondence, only : many_to_one, many_to_many, distinct

  implicit none

  private

  public :: mesh_from_gmsh
  public :: mesh_from_points
  public :: mesh_of_corners
  public :: mesh_of_nodes
  public :: mesh_of_patch
  public :: mesh_of_patches
  public :: mesh_of_lattice
  public :: mesh_of_cells

contains

  !===================================================================!
  ! Returns the mesh of a gmsh file: load, derive, assemble. Tails and
  ! heads come from the face-to-cell relation: a face with one cell is
  ! a boundary face, an edge without a head. The per-face normal is the
  ! normal oriented from its tail cell; the per-face weight is the tail
  ! cell's interpolation share. Tag names are assigned to the boundary
  ! faces, read from the file's tag table by tag number.
  !
  ! A periodic link of the file identifies an entity with its master
  ! under a translation T, master + T = image. Each boundary face whose
  ! vertices are all images under one link is merged into the master
  ! face with those vertices' masters: the master face keeps its
  ! geometry, takes the image face's cell as its head, and stores the
  ! shift -T, the translation of the head to the master's side; the
  ! image face is removed. A link under which an image face has no
  ! master face is invalid input.
  !
  !   master face                          image face, + T
  !   cell p |                             | cell q
  !
  !   merged:  the master face, tail p, head q, shift -T;
  !            the image face removed
  !===================================================================!

  impure type(mesh) function mesh_from_gmsh(filename) result(m)

    character(len=*), intent(in) :: filename

    class(mesh_loader), allocatable :: gl

    ! The raw data the file supplies
    integer                   :: num_vertices, num_edges, bnum_faces, num_cells, num_tags
    integer , allocatable     :: vertex_numbers(:), vertex_tags(:)
    real(dp), allocatable     :: vertices(:,:)
    integer , allocatable     :: edge_numbers(:), edge_tags(:)
    integer , allocatable     :: edge_vertices(:,:), num_edge_vertices(:)
    integer , allocatable     :: edge_types(:)
    integer , allocatable     :: bface_numbers(:), bface_tags(:)
    integer , allocatable     :: bface_vertices(:,:), bnum_face_vertices(:)
    integer , allocatable     :: bface_types(:)
    integer , allocatable     :: cell_numbers(:), cell_tags(:)
    integer , allocatable     :: cell_vertices(:,:), num_cell_vertices(:)
    integer , allocatable     :: cell_types(:)
    integer , allocatable     :: tag_numbers(:), tag_physical_dimensions(:)
    type(string), allocatable :: tag_info(:)

    ! The derived relations and measurements
    integer               :: spatial_dim, num_faces
    integer , allocatable :: face_vertices(:,:), num_face_vertices(:)
    integer , allocatable :: face_tags(:), face_types(:)
    integer , allocatable :: face_cells(:,:), num_face_cells(:)

    character(len=64), allocatable :: etags(:)
    integer                        :: f, row

    ! The periodic links and the shift of every face
    integer , allocatable :: first(:), last(:), image(:), master(:), remaining(:)
    real(dp), allocatable :: translation(:,:), face_shift(:,:)

    allocate(gl, source=gmsh_loader(trim(filename)))

    call gl % mesh_data( &
         & num_vertices, vertex_numbers, vertex_tags, vertices, &
         & num_edges, edge_numbers, edge_tags, edge_vertices, &
         & num_edge_vertices, &
         & bnum_faces, bface_numbers, bface_tags, bface_vertices, &
         & bnum_face_vertices, &
         & num_cells, cell_numbers, cell_tags, cell_vertices, &
         & num_cell_vertices, &
         & cell_types, bface_types, edge_types, &
         & num_tags, tag_numbers, tag_physical_dimensions, tag_info)

    spatial_dim = maxval(element_dimension(cell_types))

    ! The face member set and its relations
    call derive_faces(spatial_dim, num_vertices, num_cells, &
         & cell_vertices, num_cell_vertices, cell_types, cell_tags, &
         & bnum_faces, bface_vertices, bnum_face_vertices, bface_tags, &
         & bface_types, num_faces, face_vertices, num_face_vertices, &
         & face_tags, face_types)

    call derive_face_cells(num_faces, face_vertices, num_face_vertices, &
         & cell_vertices, num_cell_vertices, num_vertices, face_cells, num_face_cells)

    ! The periodic faces merged, the image faces removed
    select type (gl)
    type is (gmsh_loader)
       call gl % periodic_links(vertex_numbers, first, last, image, master, translation)
    end select
    allocate(face_shift(spatial_dim, num_faces), source=0.0_dp)
    call merge_periodic_faces(first, last, image, master, translation, face_vertices, &
         & num_face_vertices, face_cells, num_face_cells, face_shift, remaining)
    num_faces         = size(remaining)
    face_vertices     = face_vertices(:, remaining)
    num_face_vertices = num_face_vertices(remaining)
    face_tags         = face_tags(remaining)
    face_types        = face_types(remaining)
    face_cells        = face_cells(:, remaining)
    num_face_cells    = num_face_cells(remaining)
    face_shift        = face_shift(:, remaining)

    ! Tag names on the boundary faces, blank inside; a name is found by
    ! its physical number and dimension, not by its line in the file
    allocate(etags(num_faces))
    etags = ''
    do f = 1, num_faces
       if (num_face_cells(f) < 2) then
          row = findloc(tag_numbers, face_tags(f), dim=1, &
               & mask=tag_physical_dimensions == spatial_dim - 1)
          if (row > 0) etags(f) = tag_info(row) % str
       end if
    end do

    ! The measurements, and the mesh
    m = mesh_from_incidence(spatial_dim, vertices(1:spatial_dim, :), cell_vertices, num_cell_vertices, &
         & face_vertices, num_face_vertices, face_cells, num_face_cells, etags, &
         & face_shift=face_shift, cell_types=cell_types)

  end function mesh_from_gmsh

  !===================================================================!
  ! Merges the periodic faces. For each link, the boundary faces whose
  ! vertices are all images: the master face is the boundary face whose
  ! vertex set is the set of masters. face_cells and num_face_cells of
  ! the master face take the image's cell as head; face_shift of the
  ! master face is -T. remaining lists the faces that remain, in order.
  !===================================================================!

  subroutine merge_periodic_faces(first, last, image, master, translation, face_vertices, &
       & num_face_vertices, face_cells, num_face_cells, face_shift, remaining)

    integer , intent(in)               :: first(:), last(:), image(:), master(:)
    real(dp), intent(in)               :: translation(:,:)
    integer , intent(in)               :: face_vertices(:,:), num_face_vertices(:)
    integer , intent(inout)            :: face_cells(:,:), num_face_cells(:)
    real(dp), intent(inout)            :: face_shift(:,:)
    integer , allocatable, intent(out) :: remaining(:)

    type(many_to_many)   :: face_vertex
    logical, allocatable :: removed(:)
    integer, allocatable :: masters(:), master_of(:), faces(:), vertices(:), candidates(:)
    integer              :: num_faces, num_vertices, f, g, l, i, k, j, at, d

    num_faces    = size(num_face_vertices)
    num_vertices = max(maxval(face_vertices), maxval(image), maxval(master), 0)
    d            = size(face_shift, 1)
    allocate(removed(num_faces), source=.false.)

    ! The faces' vertices, the fibre of a vertex the faces at it
    faces       = [((f, k = 1, num_face_vertices(f)), f = 1, num_faces)]
    vertices    = [((face_vertices(k, f), k = 1, num_face_vertices(f)), f = 1, num_faces)]
    face_vertex = many_to_many(of=reshape([faces, vertices], [2, size(faces)], order=[2, 1]), &
         & from=num_faces, to=num_vertices)
    allocate(master_of(num_vertices), source=0)

    do l = 1, size(first)

       ! The master of each image vertex under this link
       do i = first(l), last(l)
          master_of(image(i)) = master(i)
       end do

       do f = 1, num_faces
          if (num_face_cells(f) /= 1 .or. removed(f)) cycle

          ! The masters of the face's vertices under this link
          masters = master_of(face_vertices(1:num_face_vertices(f), f))
          if (any(masters == 0)) cycle

          ! The boundary face with that vertex set, among the faces at
          ! its first master
          candidates = face_vertex % preimage(masters(1))
          at = 0
          do j = 1, size(candidates)
             g = candidates(j)
             if (g == f .or. num_face_cells(g) /= 1 .or. removed(g)) cycle
             if (num_face_vertices(g) /= num_face_vertices(f)) cycle
             if (same_set(face_vertices(1:num_face_vertices(g), g), masters)) at = g
          end do
          if (at == 0) then
             error stop 'view_mesh_builder: a periodic image face has no master face with the &
                  &masters of its vertices'
          end if

          face_cells(2, at)    = face_cells(1, f)
          num_face_cells(at)   = 2
          face_shift(:, at)    = -translation(1:d, l)
          removed(f)           = .true.
       end do

       ! The link's marks cleared
       do i = first(l), last(l)
          master_of(image(i)) = 0
       end do

    end do

    remaining = pack([(f, f = 1, num_faces)], .not. removed)

  end subroutine merge_periodic_faces

  !===================================================================!
  ! Returns whether two lists hold the same set of vertices
  !===================================================================!

  pure logical function same_set(a, b)
    integer, intent(in) :: a(:), b(:)
    integer             :: k
    same_set = size(a) == size(b)
    if (.not. same_set) return
    do k = 1, size(a)
       if (all(b /= a(k))) same_set = .false.
    end do
  end function same_set

  !===================================================================!
  ! Returns the mesh of the box [lower, upper] cut into a lattice of
  ! divisions(a) equal cells along each axis a: the points of a line in
  ! one dimension (mesh_from_points), quadrangles in two and hexahedra
  ! in three, each over its vertices in gmsh's order, the first axis
  ! inner, its faces derived from them and from its boundary faces, the
  ! segments or the quadrangles of its sides, each side's faces named
  ! lower_x, upper_x, lower_y, upper_y, lower_z or upper_z,
  !
  !      4 --- 3        8 --- 7
  !      |     |       /|    /|
  !      1 --- 2      5 --- 6 |      the upper face over the lower
  !                   | 4 --|-3
  !                   |/    |/
  !                   1 --- 2
  !
  ! Invalid input: a box of more than three dimensions, or of upper not
  ! above lower, or a division below one.
  !===================================================================!

  impure type(mesh) function mesh_of_lattice(lower, upper, divisions) result(m)

    real(dp), intent(in) :: lower(:), upper(:)
    integer , intent(in) :: divisions(:)

    integer , parameter   :: kinds(3) = [1, 3, 5], counts(3) = [2, 4, 8]
    character(len=7), parameter :: sides(6) = ['lower_x', 'upper_x', 'lower_y', 'upper_y', 'lower_z', 'upper_z']
    real(dp), allocatable :: vertices(:,:)
    integer , allocatable :: cell_vertices(:,:), num_cell_vertices(:), cell_types(:), cell_tags(:)
    integer , allocatable :: face_vertices(:,:), num_face_vertices(:), face_tags(:), face_types(:)
    integer , allocatable :: face_cells(:,:), num_face_cells(:)
    integer , allocatable :: bface_vertices(:,:), bnum_face_vertices(:), bface_tags(:), bface_types(:), others(:)
    character(len=64), allocatable :: etags(:)
    integer               :: d, n(3), index(3), corner(3, 4), nv, nc, nb, i, j, k, c, v, a, side, f, num_faces

    d = size(divisions)
    if (d < 1 .or. d > 3 .or. size(lower) /= d .or. size(upper) /= d) then
       error stop 'view_mesh_builder: a lattice is of a box of one, two or three dimensions'
    end if
    if (any(upper <= lower) .or. any(divisions < 1)) then
       error stop 'view_mesh_builder: a lattice is of a box of upper above lower, a division or more an axis'
    end if
    if (d == 1) then
       m = mesh_from_points([(lower(1) + (upper(1) - lower(1)) * real(i, dp) / divisions(1), i = 0, divisions(1))])
       return
    end if

    n = 0
    n(1:d) = divisions
    nv = product(n(1:d) + 1)
    nc = product(n(1:d))
    allocate(vertices(d, nv))
    allocate(cell_vertices(counts(d), nc), source=0)
    allocate(cell_types(nc), source=kinds(d))
    allocate(cell_tags(nc), source=1)
    allocate(num_cell_vertices(nc), source=counts(d))
    do k = 0, n(3)
       do j = 0, n(2)
          do i = 0, n(1)
             v     = vertex(i, j, k)
             index = [i, j, k]
             vertices(:, v) = lower + (upper - lower) * real(index(1:d), dp) / real(n(1:d), dp)
          end do
       end do
    end do
    c = 0
    do k = 0, max(n(3) - 1, 0)
       do j = 0, n(2) - 1
          do i = 0, n(1) - 1
             c = c + 1
             cell_vertices(1:4, c) = [vertex(i, j, k), vertex(i + 1, j, k), vertex(i + 1, j + 1, k), vertex(i, j + 1, k)]
             if (d == 3) cell_vertices(5:8, c) = [vertex(i, j, k + 1), vertex(i + 1, j, k + 1), &
                  & vertex(i + 1, j + 1, k + 1), vertex(i, j + 1, k + 1)]
          end do
       end do
    end do

    ! the boundary faces: on each side a = lower or upper of each axis,
    ! the face of every cell of the layer next to it, its corners the
    ! square the other axes span from the cell's corner on the side
    nb = 0
    do a = 1, d
       nb = nb + 2 * nc / n(a)
    end do
    allocate(bface_vertices(counts(d - 1), nb), source=0)
    allocate(bnum_face_vertices(nb), source=counts(d - 1))
    allocate(bface_types(nb), source=kinds(d - 1))
    allocate(bface_tags(nb), source=0)
    f = 0
    do a = 1, d
       others = pack([1, 2, 3], [1, 2, 3] /= a .and. [1, 2, 3] <= d)
       do side = 0, 1
          do k = 0, max(n(3) - 1, 0)
             do j = 0, n(2) - 1
                do i = 0, n(1) - 1
                   index = [i, j, k]
                   if (index(a) /= 0) cycle
                   index(a) = side * n(a)
                   f = f + 1
                   bface_tags(f) = 2 * (a - 1) + side + 1
                   corner = spread(index, 2, 4)
                   corner(others(1), 2) = corner(others(1), 2) + 1
                   if (d == 3) then
                      corner(others(1), 3) = corner(others(1), 3) + 1
                      corner(others(2), 3) = corner(others(2), 3) + 1
                      corner(others(2), 4) = corner(others(2), 4) + 1
                   end if
                   do v = 1, counts(d - 1)
                      bface_vertices(v, f) = vertex(corner(1, v), corner(2, v), corner(3, v))
                   end do
                end do
             end do
          end do
       end do
    end do

    call derive_faces(d, nv, nc, cell_vertices, num_cell_vertices, cell_types, cell_tags, &
         & nb, bface_vertices, bnum_face_vertices, bface_tags, bface_types, num_faces, face_vertices, &
         & num_face_vertices, face_tags, face_types)
    call derive_face_cells(num_faces, face_vertices, num_face_vertices, cell_vertices, num_cell_vertices, &
         & nv, face_cells, num_face_cells)
    allocate(etags(num_faces))
    etags = ''
    do f = 1, num_faces
       if (num_face_cells(f) < 2 .and. face_tags(f) > 0) etags(f) = sides(face_tags(f))
    end do
    m = mesh_from_incidence(d, vertices, cell_vertices, num_cell_vertices, face_vertices, num_face_vertices, &
         & face_cells, num_face_cells, etags, cell_types=cell_types)

  contains

    ! the number of the vertex (i, j, k), the first axis inner
    pure integer function vertex(i, j, k)
      integer, intent(in) :: i, j, k
      vertex = 1 + i + (n(1) + 1) * (j + (n(2) + 1) * k)
    end function vertex

  end function mesh_of_lattice

  !===================================================================!
  ! Returns the vertex-centred mesh of points on a line, ascending.
  ! Each point is the centre of one cell, the cell between the
  ! midpoints to its neighbours, so that the cell lengths are the
  ! trapezoidal weights of the points. An interior face lies at each
  ! midpoint; a boundary face lies at each end point, tagged lower and
  ! upper, and is at the centre of its cell, so its delta is zero:
  !
  !   points      x1          x2          x3          x4
  !   cells    |--x1--|-----x2-----|-----x3-----|--x4--|
  !   faces   lower  (x1+x2)/2   (x2+x3)/2   (x3+x4)/2  upper
  !   lengths   (x2-x1)/2  (x3-x1)/2   (x4-x2)/2  (x4-x3)/2
  !
  ! Invalid input: fewer than two points, or points that do not
  ! ascend.
  !===================================================================!

  impure type(mesh) function mesh_from_points(positions) result(m)

    real(dp), intent(in) :: positions(:)

    integer , allocatable         :: tails(:), heads(:)
    real(dp), allocatable         :: volumes(:), areas(:), deltas(:), normals(:), face_centres(:), weights(:)
    character(len=5), allocatable :: tags(:)
    integer                       :: n, f

    n = size(positions)
    if (n < 2) error stop 'view_mesh_builder: a line of points requires two points at least'
    if (any(positions(2:) <= positions(:n - 1))) then
       error stop 'view_mesh_builder: the points of a line ascend'
    end if

    ! The interior faces, then the boundary faces at the two ends
    allocate(tails(n + 1), heads(n + 1), areas(n + 1), deltas(n + 1), normals(n + 1), &
         & face_centres(n + 1), weights(n + 1), tags(n + 1))
    do f = 1, n - 1
       tails(f)        = f
       heads(f)        = f + 1
       face_centres(f) = (positions(f) + positions(f + 1)) / 2.0_dp
       deltas(f)       = positions(f + 1) - positions(f)
       normals(f)      = 1.0_dp
       weights(f)      = 0.5_dp
       tags(f)         = ''
    end do
    tails(n : n + 1)        = [1, n]
    heads(n : n + 1)        = 0
    face_centres(n : n + 1) = [positions(1), positions(n)]
    deltas(n : n + 1)       = 0.0_dp
    normals(n : n + 1)      = [-1.0_dp, 1.0_dp]
    weights(n : n + 1)      = 1.0_dp
    tags(n : n + 1)         = ['lower', 'upper']
    areas = 1.0_dp

    ! The cells' lengths, from midpoint to midpoint
    allocate(volumes(n))
    volumes(1)         = (positions(2) - positions(1)) / 2.0_dp
    volumes(2 : n - 1) = (positions(3 : n) - positions(1 : n - 2)) / 2.0_dp
    volumes(n)         = (positions(n) - positions(n - 1)) / 2.0_dp

    m = mesh(n, tails=tails, heads=heads, volumes=volumes, cell_centres=positions, areas=areas, &
         & deltas=deltas, normals=normals, face_centres=face_centres, weights=weights, etags=tags, &
         & dimension=1)

  end function mesh_from_points

  !===================================================================!
  ! Returns the mesh of a subset of a mesh's cells, in the order given:
  ! the cells, every face both of whose cells are among them and every
  ! boundary face of one of them, each with the whole's measurements,
  ! tag and periodic shift. A face between a cell given and one not
  ! given is left out, so that a row of a cell whose every neighbour is
  ! given reads, on this mesh, what it reads on the whole: a part's
  ! mesh is its owned cells and the rings its stencils reach.
  !
  !      whole   . . . . . .        cells  [4 5 6 | 3 7 | 2 8]
  !              . 2 3 4 5 .               owned   ring 1  ring 2
  !              . . . . . .
  !
  ! The corners of the cells, an element's, are not copied.
  ! Invalid input: a cell not of the mesh, or a cell given twice.
  !===================================================================!

  impure type(mesh) function mesh_of_cells(m, cells) result(part)

    class(mesh), intent(in) :: m
    integer    , intent(in) :: cells(:)

    type(listed_set_representation) :: given
    real(dp), allocatable :: volumes(:), centres(:), areas(:), deltas(:), normals(:), fcentres(:)
    real(dp), allocatable :: weights(:), shifts(:)
    integer , allocatable :: tails(:), heads(:), retained(:)
    character(len=32), allocatable :: tags(:)
    integer               :: d, e, t, h, n, i

    if (any(cells < 1) .or. any(cells > m % num_vertices())) then
       error stop 'mesh_of_cells: a cell given is not a cell of the mesh'
    end if
    given = listed_set_representation(cells)
    if (given % num_members() /= size(cells)) error stop 'mesh_of_cells: a cell is given twice'
    d = m % dimension

    ! The faces retained: both cells given, or a boundary face of a cell given
    allocate(retained(m % num_edges()), tails(m % num_edges()), heads(m % num_edges()))
    n = 0
    do e = 1, m % num_edges()
       t = given % local_index(m % edge_tail(e))
       if (t == 0) cycle
       if (m % edge_has_head(e)) then
          h = given % local_index(m % edge_head(e))
          if (h == 0) cycle
       else
          h = 0
       end if
       n = n + 1
       retained(n)  = e
       tails(n) = t
       heads(n) = h
    end do

    ! The whole's measurements of the cells and the faces retained
    call values_of(m % volumes, volumes)
    call values_of(m % cell_centres, centres)
    call values_of(m % areas, areas)
    call values_of(m % deltas, deltas)
    call values_of(m % normals, normals)
    call values_of(m % face_centers_, fcentres)
    call values_of(m % weights, weights)
    call values_of(m % shifts, shifts)
    allocate(tags(n))
    do i = 1, n
       tags(i) = m % edge_tag(retained(i))
    end do

    part = mesh(size(cells), tails=tails(1:n), heads=heads(1:n), volumes=volumes(cells), &
         & cell_centres=components_of(centres, cells), areas=areas(retained(1:n)), deltas=deltas(retained(1:n)), &
         & normals=components_of(normals, retained(1:n)), face_centres=components_of(fcentres, retained(1:n)), &
         & weights=weights(retained(1:n)), etags=tags, dimension=d, shifts=components_of(shifts, retained(1:n)))

  contains

    ! the d components of each member listed, member after member
    pure function components_of(values, members) result(picked)
      real(dp), intent(in)  :: values(:)
      integer , intent(in)  :: members(:)
      real(dp), allocatable :: picked(:)
      integer               :: k
      picked = [(values(d * members(k) - d + 1:d * members(k)), k = 1, size(members))]
    end function components_of

  end function mesh_of_cells

  !===================================================================!
  ! Returns the corners of a mesh as its points: the mesh whose cells
  ! are the corners some cell of m reads, numbered in the order of the
  ! corners, each at its corner's position and with a share of the
  ! volumes of the cells around it, a cell's volume over its corner
  ! count. Its faces join every two corners of a cell, once. The cells
  ! of m are its elements, their corners renumbered:
  !
  !     4 ----- 3
  !     |       |       a cell of m, corners 1 2 3 4: each corner a
  !     |   e   |       point of the result, with a quarter of e's
  !     |       |       volume; the faces 1-2 1-3 1-4 2-3 2-4 3-4
  !     1 ----- 2
  !
  ! On a periodic mesh the corners a periodic face identifies are one
  ! point (periodic_classes), at the place of the least of them, and a
  ! cell across the period reads it with its corner's shift. Invalid
  ! input: a mesh that keeps no corners.
  !===================================================================!

  impure type(mesh) function mesh_of_corners(m) result(c)

    type(mesh), intent(in) :: m

    integer , allocatable :: number(:), class(:), cells(:,:), places(:,:)
    real(dp), allocatable :: centre(:), cell_volume(:), offset(:,:), shifts(:,:,:)
    integer               :: d, n, ncell, e, i, k

    if (.not. m % has_corners()) then
       error stop 'view_mesh_builder: the corners of a mesh are its points where the mesh keeps them, as a mesh &
            &read from a file does'
    end if
    d     = m % dimension
    ncell = size(m % num_cell_corners)
    call periodic_classes(m, class, offset)

    ! The corners some cell reads, numbered in order, those a periodic
    ! face identifies by the least of them
    allocate(number(size(m % corners, 2)), source=0)
    do e = 1, ncell
       number(class(m % cell_corners(1:m % num_cell_corners(e), e))) = 1
    end do
    n = 0
    do k = 1, size(number)
       if (number(k) == 0) cycle
       n = n + 1
       number(k) = n
    end do

    ! The positions, and the cells over the points, each corner's shift
    ! from its point; the mesh of the points shares each cell's volume
    allocate(centre(d * n), source=0.0_dp)
    do k = 1, size(number)
       if (number(k) > 0) centre(d * (number(k) - 1) + 1:d * number(k)) = m % corners(1:d, k)
    end do
    call values_of(m % cell_volume(), cell_volume)
    cells = m % cell_corners
    allocate(shifts(3, size(cells, 1), ncell), source=0.0_dp)
    do e = 1, ncell
       do i = 1, m % num_cell_corners(e)
          k = number(class(m % cell_corners(i, e)))
          cells(i, e)     = k
          shifts(:, i, e) = offset(:, m % cell_corners(i, e))
       end do
    end do
    ! the vertices of each cell its corners, in their order
    allocate(places(size(cells, 1), ncell), source=0)
    do e = 1, ncell
       places(1:m % num_cell_corners(e), e) = [(i, i = 1, m % num_cell_corners(e))]
    end do
    if (any(offset /= 0.0_dp)) then
       c = mesh_of_points(d, centre, cell_volume, cells, m % num_cell_corners, m % cell_kinds, shifts, places)
    else
       c = mesh_of_points(d, centre, cell_volume, cells, m % num_cell_corners, m % cell_kinds, places=places)
    end if

  end function mesh_of_corners

  !===================================================================!
  ! Returns the corners of a mesh identified across its periodic faces:
  ! class(k) the least corner a chain of periodic faces identifies with
  ! corner k, and offset(:, k) the translation of corner k from it, a
  ! sum of periods; class(k) = k and no offset on a mesh without a
  ! periodic face. A corner of the head cell of a periodic face is the
  ! corner of its tail cell at its place translated by the face's shift.
  ! On a box periodic along two axes the four corners of an edge along
  ! the third are one, along three the eight corners of the box:
  !
  !      4 ------ 3        periodic along x and y: 2 is 1 across x,
  !      |        |        4 is 1 across y, 3 is 2 across y; the four
  !      1 ------ 2        corners one class, of the least, 1
  !===================================================================!

  subroutine periodic_classes(m, class, offset)

    type(mesh)           , intent(in)  :: m
    integer , allocatable, intent(out) :: class(:)
    real(dp), allocatable, intent(out) :: offset(:,:)

    real(dp), allocatable :: shift(:)
    real(dp)              :: s(3), tolerance
    integer               :: d, n, f, p, q, i, j, a, b, k

    d = m % dimension
    n = size(m % corners, 2)
    allocate(class(n), offset(3, n))
    class  = [(k, k = 1, n)]
    offset = 0.0_dp
    call values_of(m % face_shift(), shift)
    if (all(shift == 0.0_dp)) return
    tolerance = 1.0e-8_dp * maxval(maxval(m % corners(1:d, :), dim=2) - minval(m % corners(1:d, :), dim=2))
    do f = 1, m % num_edges()
       if (.not. m % edge_has_head(f)) cycle
       s = 0.0_dp
       s(1:d) = shift(d * (f - 1) + 1:d * f)
       if (all(s == 0.0_dp)) cycle
       p = m % edge_tail(f)
       q = m % edge_head(f)
       do i = 1, m % num_cell_corners(q)
          a = m % cell_corners(i, q)
          do j = 1, m % num_cell_corners(p)
             b = m % cell_corners(j, p)
             if (norm2(m % corners(:, a) + s - m % corners(:, b)) > tolerance) cycle
             ! the two classes one, under the lesser root
             a = root(a)
             b = root(b)
             if (a /= b) class(max(a, b)) = min(a, b)
             a = m % cell_corners(i, q)
          end do
       end do
    end do
    do k = 1, n
       class(k)     = root(k)
       offset(:, k) = m % corners(:, k) - m % corners(:, class(k))
    end do

  contains

    ! the least corner of the class of corner k, its root
    integer function root(k)
      integer, intent(in) :: k
      root = k
      do while (class(root) /= root)
         root = class(root)
      end do
    end function root

  end subroutine periodic_classes

  !===================================================================!
  ! Returns the nodes of the lattice values of a degree on the cells of
  ! a mesh as its points: each coefficient of the elements, numbered by
  ! its support (numbered_cells) so that cells sharing an edge or a
  ! face share its nodes whatever their kinds, at its node's image
  ! under its cell's map by the vertices, with a share of the volumes
  ! of the cells around it; the cells of m its elements, each over its
  ! nodes in the order of the element's coefficients. A line of points
  ! has the segments between consecutive points as its cells, their
  ! ends their vertices. On a periodic mesh the nodes are numbered by
  ! the corners periodic_classes identifies, so that the nodes on the
  ! two sides of a periodic face are one, each at its place in the
  ! first cell that reads it, and a cell across the period reads it
  ! with its shift. Invalid input: a mesh of several coordinates
  ! without its corners.
  !
  !     4 ----- 3       degree 2: the nodes the corners, the midpoints
  !     |   .   |       of the edges and the centre, each a point of the
  !     .   .   .       result, the cell over its nine
  !     |   .   |
  !     1 ----- 2
  !===================================================================!

  impure type(mesh) function mesh_of_nodes(m, degree) result(c)

    type(mesh), intent(in) :: m
    integer   , intent(in) :: degree

    type(reference_element), allocatable :: elements(:), vertex_values(:)
    integer , allocatable :: global(:,:), of(:), kinds(:), vertices(:,:), cell_kind(:), geometry(:,:), class(:)
    integer , allocatable :: places(:,:)
    real(dp), allocatable :: centre(:), cell_volume(:), image(:), blend(:), corner(:,:), x(:)
    real(dp), allocatable :: offset(:,:), shifts(:,:,:)
    logical , allocatable :: placed(:)
    integer               :: d, ncell, e, k, count, nf, nv, f, node, i, j
    logical               :: periodic

    d = m % dimension
    periodic = .false.
    if (m % has_corners()) then
       ncell     = size(m % num_cell_corners)
       cell_kind = m % cell_kinds
       geometry  = m % cell_corners
       vertices  = m % cell_corners
       corner    = m % corners(1:d, :)
       call values_of(m % cell_volume(), cell_volume)
       ! the corners a periodic face identifies, one vertex of the
       ! numbering, the least of them
       call periodic_classes(m, class, offset)
       periodic = any(offset /= 0.0_dp)
       do e = 1, ncell
          vertices(1:m % num_cell_corners(e), e) = class(m % cell_corners(1:m % num_cell_corners(e), e))
       end do
    else if (d == 1) then
       ! the segments between consecutive points, every face with a
       ! cell at each end, from the lower point to the upper
       call values_of(m % cell_centres, x)
       ncell = 0
       allocate(vertices(2, m % num_edges()), cell_volume(m % num_edges()))
       do e = 1, m % num_edges()
          if (.not. m % edge_has_head(e)) cycle
          i = m % edge_tail(e)
          j = m % edge_head(e)
          ncell = ncell + 1
          vertices(:, ncell)  = merge([i, j], [j, i], x(i) < x(j))
          cell_volume(ncell)  = abs(x(j) - x(i))
       end do
       vertices    = vertices(:, 1:ncell)
       geometry    = vertices
       cell_volume = cell_volume(1:ncell)
       cell_kind   = spread(CELL_SEGMENT, 1, ncell)
       corner      = reshape(x, [1, size(x)])
    else
       error stop 'view_mesh_builder: the nodes of a mesh of several coordinates are formed on its cells where &
            &the mesh keeps its corners, as a mesh read from a file does'
    end if
    ! one element per kind of cell
    kinds = [integer ::]
    allocate(of(ncell))
    do e = 1, ncell
       if (.not. any(kinds == cell_kind(e))) kinds = [kinds, cell_kind(e)]
       of(e) = findloc(kinds, cell_kind(e), dim=1)
    end do
    ! and the values at its vertices, which blend the vertices into
    ! each node
    allocate(elements(size(kinds)), vertex_values(size(kinds)))
    do k = 1, size(kinds)
       elements(k)      = reference_element(kinds(k), 0, degree=degree)
       vertex_values(k) = reference_element(kinds(k), 0)
    end do
    call numbered_cells(elements, of, vertices, global, count)

    ! each node at its image under its cell's map, the first cell's on
    ! a periodic mesh; the mesh of the points shares each cell's volume;
    ! a cell across the period reads its node with the node's shift
    allocate(centre(d * count), source=0.0_dp)
    allocate(placed(count), source=.false.)
    allocate(shifts(3, size(global, 1), ncell), source=0.0_dp)
    do e = 1, ncell
       associate (el => elements(of(e)))
         nv = el % num_vertices()
         nf = el % num_coefficients()
         do f = 1, nf
            node  = global(f, e)
            blend = vertex_values(of(e)) % jet(el % node(:, f), spread(0, 1, el % dimension))
            image = matmul(corner(:, geometry(1:nv, e)), blend)
            if (.not. (periodic .and. placed(node))) centre(d * (node - 1) + 1:d * node) = image
            placed(node) = .true.
            shifts(1:d, f, e) = image - centre(d * (node - 1) + 1:d * node)
         end do
       end associate
    end do
    ! the vertices of each cell its element's vertex coefficients
    allocate(places(maxval([(elements(k) % num_vertices(), k = 1, size(kinds))]), ncell), source=0)
    do e = 1, ncell
       associate (el => elements(of(e)))
         do f = 1, el % num_coefficients()
            if (el % at(f) > 0) places(el % at(f), e) = f
         end do
       end associate
    end do
    if (.not. periodic) then
       c = mesh_of_points(d, centre, cell_volume, global, [(elements(of(e)) % num_coefficients(), e = 1, ncell)], &
            & cell_kind, places=places)
       return
    end if
    c = mesh_of_points(d, centre, cell_volume, global, [(elements(of(e)) % num_coefficients(), e = 1, ncell)], &
         & cell_kind, shifts, places)

  end function mesh_of_nodes

  !===================================================================!
  ! Returns the control points of a patch as the points of a mesh: each
  ! at the patch's image of its Greville abscissae, with a share of the
  ! measure of the spans its function is not zero on, and the spans its
  ! cells, each over the control points of its functions
  !===================================================================!

  impure type(mesh) function mesh_of_patch(patch) result(c)

    type(spline_patch), intent(in) :: patch

    c = mesh_of_patches([patch])

  end function mesh_of_patch

  !===================================================================!
  ! Returns the control points of patches joined along the faces they
  ! share (joined_points) as the points of a mesh: each at its first
  ! patch's image of its Greville abscissae, a shared point at the same
  ! place in each, with a share of the measure of the spans of every
  ! patch its function is not zero on, and the spans of every patch its
  ! cells, each over the points of its functions. Joined C^s, s above
  ! zero (smooth_points), the points are those the join keeps, each a
  ! coefficient of the region, and a span is over the coefficients its
  ! functions combine.
  !===================================================================!

  impure type(mesh) function mesh_of_patches(patches, smoothness) result(c)

    type(spline_patch), intent(in)           :: patches(:)
    integer           , intent(in), optional :: smoothness

    type(quadrature_rule) :: rule
    real(dp), allocatable :: centre(:), measure(:), x(:), weight(:), position(:,:), jet(:,:,:), u(:), g(:), share(:)
    integer , allocatable :: cells(:,:), global(:), beta(:,:), joined(:,:), sizes(:), kinds(:)
    integer , allocatable :: first(:), dof(:), retained(:), over(:)
    logical , allocatable :: placed(:)
    integer               :: n, d, a, v, e, b, ne, nl, i1, i2, i3, index(3), extent(3), kind, top, s
    type(many_to_one)     :: along

    d     = size(patches(1) % point, 1)
    joined = joined_points(patches)
    s = 0
    if (present(smoothness)) s = smoothness
    call smooth_points(patches, joined, s, first, dof, share, retained)
    n     = maxval(joined)
    allocate(centre(d * n), source=0.0_dp)
    allocate(placed(n), source=.false.)
    ! each control point at the image of its Greville abscissae in the
    ! first patch it is a point of
    do b = 1, size(patches)
       if (size(patches(b) % point, 1) /= d .or. patches(b) % dimension /= patches(1) % dimension) then
          error stop 'view_mesh_builder: joined patches have the dimension and the space of the first'
       end if
       extent = 1
       do a = 1, patches(b) % dimension
          extent(a) = patches(b) % axis(a) % num_functions()
       end do
       if (allocated(u)) deallocate(u)
       allocate(u(patches(b) % dimension))
       do i1 = 1, extent(1)
          do i2 = 1, extent(2)
             do i3 = 1, extent(3)
                index = [i1, i2, i3]
                v     = joined(patches(b) % point_index(index), b)
                if (placed(v)) cycle
                do a = 1, patches(b) % dimension
                   g    = patches(b) % axis(a) % greville()
                   u(a) = g(index(a))
                end do
                x = patches(b) % position_at(u)
                centre(d * (v - 1) + 1:d * v) = x
                placed(v) = .true.
             end do
          end do
       end do
    end do
    ! the spans of every patch, each over the coefficients of its
    ! functions, each span's measure shared among them
    kind = merge(CELL_SEGMENT, merge(CELL_QUADRANGLE, CELL_HEXAHEDRON, patches(1) % dimension == 2), &
         & patches(1) % dimension == 1)
    ne = sum([(patches(b) % num_cells(), b = 1, size(patches))])
    nl = 0
    do b = 1, size(patches)
       do e = 1, patches(b) % num_cells()
          nl = max(nl, size(spanned(joined(patches(b) % span_functions(e), b))))
       end do
    end do
    allocate(cells(nl, ne), source=0)
    allocate(sizes(ne), kinds(ne), measure(ne))
    allocate(beta(d, 1), source=0)
    ! joined smoothly, the points the join retains, each copied
    ! from its place along the correspondence of the retained points
    if (s > 0) then
       along  = many_to_one(of=retained, from=size(retained), to=n)
       centre = along % copy(centre)
    end if
    ne = 0
    do b = 1, size(patches)
       top  = maxval([(patches(b) % axis(a) % degree, a = 1, patches(b) % dimension)])
       rule = quadrature_rule(kind, top + 1)
       do e = 1, patches(b) % num_cells()
          call patches(b) % mapped(e, rule, beta, weight, position, jet, global)
          ne = ne + 1
          over = spanned(joined(global, b))
          cells(1:size(over), ne) = over
          sizes(ne) = size(over)
          kinds(ne) = kind
          measure(ne) = sum(weight)
       end do
    end do
    c = mesh_of_points(d, centre, measure, cells, sizes, kinds)

  contains

    ! the coefficients the joined points given combine, each once, in
    ! the order they are first read
    function spanned(points) result(coefficients)
      integer, intent(in)  :: points(:)
      integer, allocatable :: coefficients(:)
      integer              :: p, i
      allocate(coefficients(0))
      do p = 1, size(points)
         do i = first(points(p)), first(points(p) + 1) - 1
            if (.not. any(coefficients == dof(i))) coefficients = [coefficients, dof(i)]
         end do
      end do
    end function spanned


  end function mesh_of_patches

  !===================================================================!
  ! Returns a mesh of the points given, their positions centre, d per
  ! point, whose cells over them, cell e over the points
  ! cells(1:size(e), e) of the kind kinds(e), are its elements, each
  ! cell's measure shared equally among its points, the points' volumes:
  ! its faces join every two points of a cell, once, each measured from
  ! the points it joins. Where shifts are given, shifts(:, i, e) the
  ! translation of the i-th point of cell e from its point, a periodic
  ! face's identification, the face from a to b shifts b by b's shift
  ! less a's in a cell they share, and each cell stores its shifts;
  ! places(:, e), where given, the places of cell e's vertices among its
  ! points (vertex_places), none otherwise.
  ! Invalid input: two points joined in two cells under two shifts, a
  ! period of too few cells to tell its points apart.
  !
  !      a ---- b         the cell across the period reads a at a and
  !      : e    :         b at b + T: the face a-b shifts b by T, its
  !      a ---- b + T     span b + T - a
  !===================================================================!

  impure type(mesh) function mesh_of_points(d, centre, measure, cells, sizes, kinds, shifts, places) result(c)

    integer , intent(in)           :: d, cells(:,:), sizes(:), kinds(:)
    real(dp), intent(in)           :: centre(:), measure(:)
    real(dp), intent(in), optional :: shifts(:,:,:)
    integer , intent(in), optional :: places(:,:)

    type(many_to_many)    :: unique
    type(many_to_one)     :: onto, point_of, cell_of
    integer , allocatable :: incident(:), lesser(:), greater(:), first(:), tails(:), heads(:)
    real(dp), allocatable :: volume(:), areas(:), deltas(:), normals(:), face_centres(:), weights(:)
    real(dp), allocatable :: across(:,:), face_shifts(:)
    real(dp)              :: span(3), tolerance
    integer               :: n, ncell, e, i, j, a, b, f, nf, np

    n     = size(centre) / d
    ncell = size(cells, 2)

    ! Each cell's measure split among its points, and summed at each
    ! point, along the incidence of the cells and their points
    incident = [((e, i = 1, sizes(e)), e = 1, ncell)]
    point_of = many_to_one(of=[((cells(i, e), i = 1, sizes(e)), e = 1, ncell)], from=size(incident), to=n)
    cell_of  = many_to_one(of=incident, from=size(incident), to=ncell)
    volume   = point_of % sum(cell_of % split(measure))

    ! Every two points of a cell, the lesser first, and the shift of the
    ! greater from the lesser
    np = sum(sizes * (sizes - 1) / 2)
    allocate(lesser(np), greater(np))
    allocate(across(3, np), source=0.0_dp)
    np = 0
    do e = 1, ncell
       do i = 1, sizes(e)
          do j = 1, sizes(e)
             a = cells(i, e)
             b = cells(j, e)
             if (a >= b) cycle
             np = np + 1
             lesser(np)  = a
             greater(np) = b
             if (present(shifts)) across(:, np) = shifts(:, j, e) - shifts(:, i, e)
          end do
       end do
    end do

    ! Each pair once, ordered by its lesser point, then in the order of
    ! the cells, and the first of its repetitions
    call distinct(many_to_many(of=reshape([greater, lesser], [2, np], order=[2, 1]), from=n, to=n), unique, onto)
    nf    = onto % num_targets()
    first = onto % source_at(onto % preimage_first([(f, f = 1, nf)]))

    ! A pair repeated is the same face under the same shift
    tolerance = 0.0_dp
    if (present(shifts)) tolerance = 1.0e-8_dp * maxval(abs(shifts))
    if (any(abs(across - across(:, first(onto % pair_targets()))) > tolerance)) then
       error stop 'view_mesh_builder: two points are joined across a period in two ways; a periodic &
            &mesh has three cells across each period at least'
    end if
    tails       = lesser(first)
    heads       = greater(first)
    face_shifts = reshape(across(1:d, first), [d * nf])

    ! Each face measured from the points it joins
    allocate(areas(nf), deltas(nf), normals(d * nf), face_centres(d * nf), weights(nf))
    do f = 1, nf
       span(1:d) = centre(d * (heads(f) - 1) + 1:d * heads(f)) + face_shifts(d * (f - 1) + 1:d * f) &
            &    - centre(d * (tails(f) - 1) + 1:d * tails(f))
       areas(f)  = 1.0_dp
       deltas(f) = norm2(span(1:d))
       normals(d * (f - 1) + 1:d * f)      = span(1:d) / deltas(f)
       face_centres(d * (f - 1) + 1:d * f) = centre(d * (tails(f) - 1) + 1:d * tails(f)) + span(1:d) / 2.0_dp
       weights(f) = 0.5_dp
    end do
    if (present(shifts)) then
       c = mesh(n, tails=tails(1:nf), heads=heads(1:nf), volumes=volume, cell_centres=centre, areas=areas, &
            & deltas=deltas, normals=normals, face_centres=face_centres, weights=weights, dimension=d, &
            & shifts=face_shifts(1:d * nf))
    else
       c = mesh(n, tails=tails(1:nf), heads=heads(1:nf), volumes=volume, cell_centres=centre, areas=areas, &
            & deltas=deltas, normals=normals, face_centres=face_centres, weights=weights, dimension=d)
    end if
    allocate(c % corners(3, n), source=0.0_dp)
    c % corners(1:d, :) = reshape(centre, [d, n])
    c % cell_corners     = cells
    c % num_cell_corners = sizes
    c % cell_kinds       = kinds
    if (present(shifts)) c % corner_shifts = shifts
    if (present(places)) then
       c % vertex_places = places
    else
       allocate(c % vertex_places(0, ncell))
    end if

  end function mesh_of_points

end module view_mesh_builder
