!=====================================================================!
! Module that states the mesh derivation: the mesh expressed in the
! eight primes.
!
! A mesh file supplies three primitive pieces of data:
!
!      member sets    vertices, cells, and the tagged boundary
!                     faces                        (prime: graph)
!      one relation   C2V subset of cells x vertices
!      one field      coordinates : vertices -> R^3
!      labels         physical tag names           (prime: map)
!
! Everything else a finite-volume solver reads is derived here by
! relation algebra and geometry, as pure functions of those inputs:
!
!      faces          the interior faces are the shared-vertex
!                     intersections of cell pairs; with the file's
!                     boundary faces they form the face member set
!                     and the relation F2V subset of faces x vertices
!      V2C            C2V read onto the vertices, a many-to-one
!                     from the incidences, built once
!      F2C            {(f, c) : F2V(f) subset of C2V(c)}, at most
!                     two cells per face; one cell = boundary face
!      C2F            F2C read onto the cells, the same incidences
!      measurements   fields from coordinates and the relations:
!                     cell centres and volumes, face centres, areas,
!                     normals, centre-to-centre vectors, deltas,
!                     and interpolation weights
!      directed view  cells as graph vertices, the two-cell faces
!                     as edges with tail/head = F2C(f); assembled
!                     by view_mesh_builder into view_mesh
!
!      C2V ------> faces, F2V ------> F2C ------> C2F
!       |                  |           |           |
!       |    coordinates --+--> face centres, area vectors
!       |                              |           |
!       +-----------------------> cell volumes, centroids
!                                      |
!                       centre-to-centre vectors, deltas, weights
!
! Every routine takes plain arrays and returns plain arrays; no graph
! type is needed to measure geometry. Incidence tables are padded
! rectangles with per-entry counts, entries numbered from 1.
!
! Checks that stop the program: a shared vertex set the element table
! has no face kind for, a face incident to no cell, a face of zero
! area, and a negative cell volume (an inside-out cell).
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module view_mesh_geometry

  use util_precision         , only : dp
  use view_mesh              , only : mesh
  use relation_correspondence, only : correspondence, many_to_one, many_to_many, compose, distinct

  implicit none

  private

  public :: derive_faces
  public :: derive_face_cells
  public :: derive_cell_moments
  public :: derive_face_vectors
  public :: outward_sign
  public :: derive_centroidal_vectors
  public :: derive_face_deltas
  public :: derive_face_weights
  public :: mesh_from_incidence
  public :: element_dimension
  public :: element_num_vertices
  public :: element_kind, elements, gmsh_kinds, widest_element, face_kind

  !-------------------------------------------------------------------!
  ! Type that models one row of the element table: the meaning of each
  ! gmsh element number, stated once. Each kind stores its dimension,
  ! its vertex count, its faces (which of its vertices form each face,
  ! in the order that makes the face normal outward) and the paraview
  ! type that renders it. Every query about an element kind is a read
  ! of this table: the loader's widths, the face count the algebraic
  ! face total needs, the ordering of a shared face, the writer's cell
  ! type. A gmsh number absent from the table has dimension -1 and no
  ! other data.
  !
  !      the hexahedron, kind 5          its faces, each outward
  !
  !            8 ---------- 7            1 5 8 4     x = 0
  !           /|           /|            2 3 7 6     x = 1
  !          5 ---------- 6 |            5 6 7 8     z = 1
  !          | |          | |            1 4 3 2     z = 0
  !          | 4 ---------|-3            7 3 4 8     y = 1
  !          |/           |/             1 2 6 5     y = 0
  !          1 ---------- 2
  !-------------------------------------------------------------------!

  type :: element_kind
     integer :: dimension    = -1
     integer :: num_vertices = 0
     integer :: num_faces    = 0
     integer :: vtk_type     = 0
     integer :: num_face_vertices(6) = 0
     integer :: face_vertices(4, 6)  = 0
  end type element_kind

  integer, parameter :: gmsh_kinds = 15

  type(element_kind), parameter :: elements(gmsh_kinds) = [ &
       ! 1: a 2-node line; its faces are its two vertices
       & element_kind(1, 2, 2, 3, [1, 1, 0, 0, 0, 0], &
       &   reshape([1,0,0,0, 2,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0], [4, 6])), &
       ! 2: a 3-node triangle; its faces are its three edges
       & element_kind(2, 3, 3, 5, [2, 2, 2, 0, 0, 0], &
       &   reshape([1,2,0,0, 2,3,0,0, 3,1,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0], [4, 6])), &
       ! 3: a 4-node quadrangle; its faces are its four edges
       & element_kind(2, 4, 4, 9, [2, 2, 2, 2, 0, 0], &
       &   reshape([1,2,0,0, 2,3,0,0, 3,4,0,0, 4,1,0,0, 0,0,0,0, 0,0,0,0], [4, 6])), &
       ! 4: a 4-node tetrahedron
       & element_kind(3, 4, 4, 10, [3, 3, 3, 3, 0, 0], &
       &   reshape([1,2,3,0, 3,2,4,0, 1,3,4,0, 1,4,2,0, 0,0,0,0, 0,0,0,0], [4, 6])), &
       ! 5: an 8-node hexahedron
       & element_kind(3, 8, 6, 12, [4, 4, 4, 4, 4, 4], &
       &   reshape([1,5,8,4, 2,3,7,6, 5,6,7,8, 1,4,3,2, 7,3,4,8, 1,2,6,5], [4, 6])), &
       ! 6: a 6-node prism, three quadrangles and two triangles
       & element_kind(3, 6, 5, 13, [4, 4, 4, 3, 3, 0], &
       &   reshape([1,2,5,4, 1,3,6,4, 2,5,6,3, 1,2,3,0, 4,6,5,0, 0,0,0,0], [4, 6])), &
       ! 7: a 5-node pyramid, one quadrangle and four triangles
       & element_kind(3, 5, 5, 14, [4, 3, 3, 3, 3, 0], &
       &   reshape([1,2,3,4, 1,2,5,0, 2,3,5,0, 3,4,5,0, 1,5,4,0, 0,0,0,0], [4, 6])), &
       ! 8 to 14: second-order elements, which this table does not define
       & element_kind(), element_kind(), element_kind(), element_kind(), &
       & element_kind(), element_kind(), element_kind(), &
       ! 15: a 1-node point
       & element_kind(0, 1, 0, 1, [0, 0, 0, 0, 0, 0], reshape([0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0], [4, 6])) ]

contains

  !===================================================================!
  ! Returns the face member set and F2V. The file supplies only the
  ! tagged boundary faces; the interior faces are derived: two cells
  ! share an interior face when they share 2 vertices in 2d (a
  ! segment), or 3 or 4 vertices in 3d (a triangle or quadrilateral).
  ! The total count is computed algebraically before the search,
  !
  !      num_faces = (sum of per-cell face counts - nbfaces)/2
  !                  + nbfaces,
  !
  ! because every interior face is counted by exactly two cells.
  ! Boundary faces retain the file's order and tags, positions
  ! 1..nbfaces; interior faces follow in cell-pair order:
  !
  !      faces   [ 1 .. nbfaces | nbfaces+1 .. num_faces ]
  !                the file's     (i, j) for i < j, in that order
  !
  ! A shared vertex set of no face kind the table defines stops the
  ! program.
  !===================================================================!

  impure subroutine derive_faces(spatial_dim, num_points, num_cells, &
       & cell_vertices, num_cell_vertices, cell_types, cell_tags, &
       & nbfaces, bface_vertices, bnum_face_vertices, bface_tags, &
       & bface_types, num_faces, face_vertices, num_face_vertices, &
       & face_tags, face_types)

    integer             , intent(in)  :: spatial_dim
    integer             , intent(in)  :: num_points
    integer             , intent(in)  :: num_cells
    integer             , intent(in)  :: cell_vertices(:,:)
    integer             , intent(in)  :: num_cell_vertices(:)
    integer             , intent(in)  :: cell_types(:)
    integer             , intent(in)  :: cell_tags(:)
    integer             , intent(in)  :: nbfaces
    integer             , intent(in)  :: bface_vertices(:,:)
    integer             , intent(in)  :: bnum_face_vertices(:)
    integer             , intent(in)  :: bface_tags(:)
    integer             , intent(in)  :: bface_types(:)
    integer             , intent(out) :: num_faces
    integer, allocatable, intent(out) :: face_vertices(:,:)
    integer, allocatable, intent(out) :: num_face_vertices(:)
    integer, allocatable, intent(out) :: face_tags(:)
    integer, allocatable, intent(out) :: face_types(:)

    type(many_to_many)                 :: cell_vertex, paths, unique
    class(correspondence), allocatable :: vertex_cell
    type(many_to_one)                  :: by_higher, onto
    integer , allocatable              :: cells(:), vertices(:), lower(:), higher(:), sorted(:)
    integer , allocatable              :: first_pair(:), second_pair(:)
    real(dp), allocatable              :: shared(:)
    logical , allocatable              :: below(:)
    integer              :: iface, icell, jcell, ivertex, k
    integer              :: shared_node_count, shared_kind
    integer, allocatable :: shared_vertices(:)
    integer              :: nf
    character(len=250)   :: message

    num_faces = (sum(element_num_faces(cell_types)) - nbfaces)/2 + nbfaces

    allocate(face_vertices(widest_element(spatial_dim - 1), num_faces))
    allocate(shared_vertices(maxval(num_cell_vertices)))
    allocate(num_face_vertices(num_faces))
    allocate(face_tags(num_faces))
    allocate(face_types(num_faces))
    face_vertices     = 0
    num_face_vertices = 0
    face_tags         = 0
    face_types        = 0

    ! The file's boundary faces first, order and tags preserved
    do iface = 1, nbfaces
       face_tags(iface)         = bface_tags(iface)
       face_types(iface)        = bface_types(iface)
       num_face_vertices(iface) = bnum_face_vertices(iface)
       face_vertices(1:bnum_face_vertices(iface), iface) = &
            & bface_vertices(1:bnum_face_vertices(iface), iface)
    end do

    ! The pairs of cells that share a vertex: the paths from a cell
    ! through a vertex to another (the template's compose of the cells'
    ! vertices with its converse), the lower cell first, ordered by the
    ! higher stably and summed onto their distinct pairs, so that each
    ! pair of cells is listed once, by the lower cell and then the
    ! higher, with the number of vertices it shares
    cells       = [((icell, ivertex = 1, num_cell_vertices(icell)), icell = 1, num_cells)]
    vertices    = [((cell_vertices(ivertex, icell), ivertex = 1, num_cell_vertices(icell)), icell = 1, num_cells)]
    cell_vertex = many_to_many(of=reshape([cells, vertices], [2, size(cells)], order=[2, 1]), from=num_cells, to=num_points)
    allocate(vertex_cell, source=cell_vertex % converse())
    call compose(cell_vertex, vertex_cell, paths, first_pair, second_pair)
    lower     = paths % pair_sources()
    higher    = paths % pair_targets()
    below     = lower < higher
    lower     = pack(lower, below)
    higher    = pack(higher, below)
    by_higher = many_to_one(of=higher, from=size(higher), to=num_cells)
    sorted    = by_higher % source_at([(k, k = 1, size(higher))])
    call distinct(many_to_many(of=reshape([higher(sorted), lower(sorted)], [2, size(sorted)], order=[2, 1]), &
         & from=num_cells, to=num_cells), unique, onto)
    shared = onto % sum([(1.0_dp, k = 1, size(sorted))])
    lower  = unique % pair_targets()
    higher = unique % pair_sources()

    ! Interior faces from shared vertices, the pairs of cells in order
    nf = nbfaces

    do k = 1, unique % count()

       ! A shared vertex is never a face, and in 3d neither is a shared
       ! segment: a face has as many vertices as the space has
       ! dimensions, at the least, and is a kind the table defines
       if (nint(shared(k)) < spatial_dim) cycle
       icell = lower(k)
       jcell = higher(k)

       ! The vertices shared, in the order of the lower cell
       shared_vertices   = 0
       shared_node_count = 0
       do ivertex = 1, num_cell_vertices(icell)
          if (any(cell_vertices(1:num_cell_vertices(jcell), jcell) .eq. cell_vertices(ivertex, icell))) then
             shared_node_count = shared_node_count + 1
             shared_vertices(shared_node_count) = cell_vertices(ivertex, icell)
          end if
       end do

       shared_kind = face_kind(spatial_dim - 1, shared_node_count)
       if (shared_kind == 0) then
          write(message,'(a,i0,a,i0,a)') 'view_mesh_geometry: cells ', icell, ' and ', jcell, &
               & ' share a vertex set the element table has no face kind for'
          error stop trim(message)
       end if
       nf = nf + 1
       face_tags(nf)         = cell_tags(icell)
       face_types(nf)        = shared_kind
       num_face_vertices(nf) = shared_node_count
       call order_face_vertices(cell_types(jcell), cell_vertices(:, jcell), shared_vertices(1:shared_node_count))
       face_vertices(1:shared_node_count, nf) = shared_vertices(1:shared_node_count)

    end do

    if (nf .ne. num_faces) then
       write(message,'(a,i0,a,i0)') 'view_mesh_geometry: the derived face count must match the &
            &algebraic count; derived nf = ', nf, ', num_faces = ', num_faces
       error stop trim(message)
    end if

    if (maxval(face_vertices) .ne. num_points) then
       write(message,'(a,i0,a,i0)') 'view_mesh_geometry: every vertex must belong to a face; &
            &maxval(face_vertices) = ', maxval(face_vertices), ', num_points = ', num_points
       error stop trim(message)
    end if

  end subroutine derive_faces

  !===================================================================!
  ! Returns F2C: a cell contains a face when the cell contains every
  ! one of the face's vertices. The paths from a cell through its
  ! vertices to the faces at them are the template's compose of the
  ! cells' vertices with the converse of the faces' vertices; summed
  ! onto their distinct pairs, a cell's paths to a face count the
  ! vertices they share, and the cell contains the face when that count
  ! is the face's. The cells of each face in ascending order. At most
  ! two cells contain a face; exactly one means a boundary face. A face
  ! with no cell stops the program.
  !===================================================================!

  subroutine derive_face_cells(num_faces, face_vertices, &
       & num_face_vertices, cell_vertices, num_cell_vertices, &
       & num_points, face_cells, num_face_cells)

    integer             , intent(in)  :: num_faces
    integer             , intent(in)  :: face_vertices(:,:)
    integer             , intent(in)  :: num_face_vertices(:)
    integer             , intent(in)  :: cell_vertices(:,:)
    integer             , intent(in)  :: num_cell_vertices(:)
    integer             , intent(in)  :: num_points
    integer, allocatable, intent(out) :: face_cells(:,:)
    integer, allocatable, intent(out) :: num_face_cells(:)

    type(many_to_many)                 :: cell_vertex, face_vertex, paths, unique
    class(correspondence), allocatable :: vertex_face
    type(many_to_one)                  :: onto
    real(dp), allocatable              :: shared(:)
    integer , allocatable              :: cells(:), faces(:), first_pair(:), second_pair(:)
    integer , allocatable              :: pair_face(:), pair_cell(:)
    integer                            :: c, f, k, iface

    allocate(num_face_cells(num_faces))
    allocate(face_cells(2, num_faces))
    num_face_cells = 0
    face_cells     = 0

    ! The cells' vertices and the faces' vertices, as pairs
    cells       = [((c, k = 1, num_cell_vertices(c)), c = 1, size(num_cell_vertices))]
    cell_vertex = many_to_many(of=reshape([cells, [(cell_vertices(1:num_cell_vertices(c), c), &
         & c = 1, size(num_cell_vertices))]], [2, size(cells)], order=[2, 1]), &
         & from=size(num_cell_vertices), to=num_points)
    faces       = [((f, k = 1, num_face_vertices(f)), f = 1, num_faces)]
    face_vertex = many_to_many(of=reshape([faces, [(face_vertices(1:num_face_vertices(f), f), &
         & f = 1, num_faces)]], [2, size(faces)], order=[2, 1]), from=num_faces, to=num_points)
    allocate(vertex_face, source=face_vertex % converse())

    ! The vertices each cell shares with each face, the faces' fibres in
    ! the order of the cells
    call compose(cell_vertex, vertex_face, paths, first_pair, second_pair)
    call distinct(paths, unique, onto)
    shared = onto % sum(spread(1.0_dp, 1, paths % count()))

    pair_face = unique % pair_targets()
    pair_cell = unique % pair_sources()
    do k = 1, size(pair_face)
       iface = pair_face(k)
       if (nint(shared(k)) /= num_face_vertices(iface)) cycle
       num_face_cells(iface) = num_face_cells(iface) + 1
       face_cells(num_face_cells(iface), iface) = pair_cell(k)
    end do

    if (minval(num_face_cells) .lt. 1) then
       error stop 'view_mesh_geometry: at least one face is incident to no cell (a face with an &
            &empty vertex-to-cell search)'
    end if

  end subroutine derive_face_cells

  !===================================================================!
  ! Returns the face centres and area vectors. The one measurement of
  ! a face is its area vector S_f: the corner fan from the first
  ! vertex, each simplex of d-1 edge vectors taken through the dual and
  ! summed, over (d-1)!. In 2d that is the segment turned a quarter
  ! turn in plane, (t_y, -t_x, 0), so |S_f| is the length; in 3d half
  ! the sum of the fan's cross products, one triangle plus a second for
  ! a quadrilateral, so |S_f| is the vector area: for a planar face the
  ! scalar area, for a non-planar quadrilateral the area the divergence
  ! theorem integrates.
  !
  !      2d, a segment               3d, a quadrilateral
  !                                      4 ----------- 3
  !      1 ----------> 2                 |          /  |
  !        t = x2 - x1                   |   B    /    |
  !                                      |      /   A  |
  !      S_f = (t_y, -t_x, 0)            |    /        |
  !                                      1 ----------- 2
  !
  !                                  S_f = (A + B) / 2,
  !                                  A = (x2 - x1) x (x3 - x1)
  !                                  B = (x3 - x1) x (x4 - x1)
  !
  ! Neither case is written out here: one formula serves every
  ! dimension. The scalar area is its norm; the unit normal is S_f over
  ! its norm and is computed where it is needed. The centre is each
  ! simplex's mean weighted by its measure. A face whose area vector
  ! vanishes (coincident points, a degenerate fan) stops the program
  ! before any division by it.
  !===================================================================!

  pure subroutine derive_face_vectors(spatial_dim, coordinates, &
       & face_vertices, num_face_vertices, face_centres, face_vectors, &
       & face_areas)

    integer              , intent(in)  :: spatial_dim
    real(dp)             , intent(in)  :: coordinates(:,:)
    integer              , intent(in)  :: face_vertices(:,:)
    integer              , intent(in)  :: num_face_vertices(:)
    real(dp), allocatable, intent(out) :: face_centres(:,:)
    real(dp), allocatable, intent(out) :: face_vectors(:,:)
    real(dp), allocatable, intent(out) :: face_areas(:)

    integer  :: iface, num_faces, i, k, rows
    real(dp) :: s(size(coordinates, 1)), simplex_vector(size(coordinates, 1))
    real(dp) :: fan(size(coordinates, 1), spatial_dim - 1), mean(size(coordinates, 1))
    real(dp) :: measure, whole

    rows      = size(coordinates, 1)
    num_faces = size(num_face_vertices)
    allocate(face_centres(rows, num_faces))
    allocate(face_vectors(rows, num_faces))
    allocate(face_areas(num_faces))
    face_centres = 0.0_dp
    face_vectors = 0.0_dp

    do iface = 1, num_faces
       associate(facenodes => face_vertices(1:num_face_vertices(iface), iface))

         ! The fan from the first vertex: each simplex's dual summed is
         ! the area vector, and each simplex's mean weighted by its
         ! measure is the face's centroid, exact for any flat face: the
         ! midpoint of a segment, the vertex mean of a triangle
         s     = 0.0_dp
         mean  = 0.0_dp
         whole = 0.0_dp
         do i = 2, num_face_vertices(iface) - spatial_dim + 2
            do k = 1, spatial_dim - 1
               fan(:, k) = coordinates(:, facenodes(i + k - 1)) - coordinates(:, facenodes(1))
            end do
            simplex_vector = dual(spatial_dim, fan)
            measure = norm2(simplex_vector)
            s       = s + simplex_vector
            mean    = mean + measure * (coordinates(:, facenodes(1)) &
                 & + sum(fan, dim=2) / real(spatial_dim, dp))
            whole   = whole + measure
         end do
         s = s / real(factorial(spatial_dim - 1), dp)

         face_vectors(:, iface) = s
         face_areas(iface)      = norm2(s)
         if (whole > 0.0_dp) then
            face_centres(:, iface) = mean / whole
         else
            face_centres(:, iface) = sum(coordinates(:, facenodes), dim=2) &
                 & / real(num_face_vertices(iface), kind=dp)
         end if

       end associate
    end do

    ! The lower bound is the build's own real kind's, not one fixed
    ! kind's: a quadruple-precision build has a far smaller tiny() than
    ! a double-precision build, and the check scales with it
    if (minval(face_areas) < 10.0_dp * tiny(1.0_dp)) then
       error stop 'view_mesh_geometry: at least one face has a zero (or near-zero) area vector'
    end if

  end subroutine derive_face_vectors

  !===================================================================!
  ! Returns the sign that points a face's area vector out of a cell:
  ! +1 when S_f points from the cell centre toward the face centre, -1
  ! when S_f must be reversed. The same interior face has opposite
  ! signs relative to its two cells, which makes the assembled operator
  ! conservative.
  !
  !      cell c1           face f           cell c2
  !        *  --------->   |  S_f  <---------  *
  !      sign +1: S_f . (x_f - x_c1) > 0      sign -1 for c2
  !===================================================================!

  pure real(dp) function outward_sign(face_vector, face_centre, cell_centre)

    real(dp), intent(in) :: face_vector(:), face_centre(:), cell_centre(:)

    outward_sign = 1.0_dp
    if (dot_product(face_vector, face_centre - cell_centre) .lt. 0.0_dp) then
       outward_sign = -1.0_dp
    end if

  end function outward_sign

  !===================================================================!
  ! Returns the cell volumes and centroids by the divergence theorem.
  ! With S_f the face's area vector, x_f its centroid, sigma_cf the
  ! sign that points S_f out of the cell and d the spatial dimension,
  !
  !      V   = (1/d) sum_f sigma_cf (S_f . x_f)
  !      x_c = sum_f sigma_cf (S_f . x_f) x_f / ((d + 1) V)
  !
  ! since div(x) is d and div(x_i x) is (d + 1) x_i, and x . n is
  ! constant on a flat face: exact for any cell with flat faces. The
  ! centroid is the point about which the first moment vanishes, so a
  ! cell average evaluated there is second order; the vertex mean is
  ! not, except by symmetry. The sign is evaluated against any interior
  ! point; the vertex mean is one such point. The head of a shifted
  ! face reads it at its centre less the shift. The terms at each face's
  ! tail and head are summed onto the cells along the face-cell
  ! incidence. A negative volume, an inside-out cell, stops the program.
  !===================================================================!

  pure subroutine derive_cell_moments(spatial_dim, face_centres, face_vectors, &
       & interior, face_cells, num_face_cells, cell_volumes, cell_centres, shift)

    integer              , intent(in)  :: spatial_dim
    real(dp)             , intent(in)  :: face_centres(:,:)
    real(dp)             , intent(in)  :: face_vectors(:,:)
    real(dp)             , intent(in)  :: interior(:,:)
    integer              , intent(in)  :: face_cells(:,:)
    integer              , intent(in)  :: num_face_cells(:)
    real(dp), allocatable, intent(out) :: cell_volumes(:)
    real(dp), allocatable, intent(out) :: cell_centres(:,:)
    real(dp)             , intent(in)  :: shift(:,:)

    real(dp), allocatable :: terms(:), summed(:,:)
    real(dp)              :: flux, centre(size(face_centres, 1))
    integer               :: rows, ncell, f, j, c, p
    type(many_to_one)     :: onto

    rows  = size(face_centres, 1)
    ncell = size(interior, 2)

    ! At each incidence, the face's flux out of the cell over d and its
    ! first moment, the head of a shifted face reading it in its frame
    allocate(terms((rows + 1) * sum(num_face_cells)))
    p = 0
    do f = 1, size(num_face_cells)
       do j = 1, num_face_cells(f)
          c      = face_cells(j, f)
          centre = face_centres(:, f)
          if (face_cells(2, f) == c) centre = centre - shift(:, f)
          flux   = outward_sign(face_vectors(:, f), centre, interior(:, c)) * dot_product(face_vectors(:, f), centre)
          terms(p + 1 : p + rows + 1) = [flux / real(spatial_dim, dp), flux * centre]
          p = p + rows + 1
       end do
    end do

    ! Summed onto the cells along the face-cell incidence: the volumes
    ! and the first moments
    onto = many_to_one(of=[((face_cells(j, f), j = 1, num_face_cells(f)), f = 1, size(num_face_cells))], &
         & from=sum(num_face_cells), to=ncell)
    summed = reshape(onto % sum(terms), [rows + 1, ncell])
    cell_volumes = summed(1, :)
    if (any(cell_volumes .lt. 0.0_dp)) then
       error stop 'view_mesh_geometry: a cell''s divergence-theorem volume came out negative &
            &(an inside-out cell)'
    end if
    cell_centres = summed(2:, :) / spread(real(spatial_dim + 1, dp) * cell_volumes, 1, rows)

  end subroutine derive_cell_moments

  !===================================================================!
  ! Returns the centre-to-centre vector of each face: cell centre to
  ! cell centre across an interior face, the head's displaced by the
  ! shift; cell centre to face centre on a boundary face. This is the
  ! segment a two-point gradient differences along.
  !
  !      interior    l_f = x_c2 + shift - x_c1
  !      boundary    l_f = x_f - x_c1
  !===================================================================!

  pure subroutine derive_centroidal_vectors(face_cells, num_face_cells, &
       & cell_centres, face_centres, lvec, shift)

    integer              , intent(in)           :: face_cells(:,:)
    integer              , intent(in)           :: num_face_cells(:)
    real(dp)             , intent(in)           :: cell_centres(:,:)
    real(dp)             , intent(in)           :: face_centres(:,:)
    real(dp), allocatable, intent(out)          :: lvec(:,:)
    real(dp)             , intent(in), optional :: shift(:,:)

    integer :: iface

    allocate(lvec(size(face_centres, 1), size(num_face_cells)))
    lvec = real(0, dp)

    do iface = 1, size(num_face_cells)
       if (num_face_cells(iface) .eq. 1) then
          lvec(:, iface) = face_centres(:, iface) &
               & - cell_centres(:, face_cells(1, iface))
       else
          lvec(:, iface) = cell_centres(:, face_cells(2, iface)) &
               & - cell_centres(:, face_cells(1, iface))
          if (present(shift)) lvec(:, iface) = lvec(:, iface) + shift(:, iface)
       end if
    end do

  end subroutine derive_centroidal_vectors

  !===================================================================!
  ! Returns the face deltas: the centre-to-centre vector projected on
  ! the unit normal, |l_f . S_f| / |S_f|, one per face; the sign of the
  ! normal cancels under the modulus. On a skewed mesh the segment
  ! crosses its face obliquely, so this normal distance is shorter than
  ! the segment; it is the denominator of every two-point face
  ! gradient.
  !
  !         c1 *  - - - - - - - - - -
  !             \                     |
  !              \  l_f               |
  !      ==========\===============   |  delta = |l_f . n|  <=  |l_f|
  !                  \  face f        |
  !                    * c2  - - - - -
  !===================================================================!

  pure subroutine derive_face_deltas(lvec, face_vectors, face_deltas)

    real(dp)             , intent(in)  :: lvec(:,:)
    real(dp)             , intent(in)  :: face_vectors(:,:)
    real(dp), allocatable, intent(out) :: face_deltas(:)

    integer :: f

    allocate(face_deltas(size(face_vectors, 2)))

    do f = 1, size(face_vectors, 2)
       face_deltas(f) = abs(dot_product(lvec(:, f), face_vectors(:, f))) &
            & / norm2(face_vectors(:, f))
    end do

  end subroutine derive_face_deltas

  !===================================================================!
  ! Returns the interpolation weights per face: the two cells'
  ! fractions by inverse distance to the face centre, stored as
  ! (w, 1-w). A boundary face has one cell, which receives the whole
  ! weight.
  !
  !      c1 *--------- d1 ---------|----- d2 -----* c2
  !                           face centre
  !
  !      w = (1/d1) / (1/d1 + 1/d2) = d2 / (d1 + d2)
  !===================================================================!

  pure subroutine derive_face_weights(face_cells, num_face_cells, &
       & cell_centres, face_centres, face_cell_weights, shift)

    integer              , intent(in)           :: face_cells(:,:)
    integer              , intent(in)           :: num_face_cells(:)
    real(dp)             , intent(in)           :: cell_centres(:,:)
    real(dp)             , intent(in)           :: face_centres(:,:)
    real(dp), allocatable, intent(out)          :: face_cell_weights(:,:)
    real(dp)             , intent(in), optional :: shift(:,:)

    integer               :: iface
    real(dp)              :: d1, d2, dinv1, dinv2, weight
    real(dp), allocatable :: head(:)

    allocate(face_cell_weights(2, size(num_face_cells)))

    do iface = 1, size(num_face_cells)

       d1    = sqrt(sum((cell_centres(:, face_cells(1, iface)) - face_centres(:, iface))**2))
       dinv1 = 1.0_dp/d1

       if (num_face_cells(iface) .ne. 1) then
          head = cell_centres(:, face_cells(2, iface))
          if (present(shift)) head = head + shift(:, iface)
          d2    = sqrt(sum((head - face_centres(:, iface))**2))
          dinv2 = 1.0_dp/d2
       else
          dinv2 = 0.0_dp
       end if

       weight = dinv1/(dinv1 + dinv2)

       face_cell_weights(1:2, iface) = [weight, 1.0_dp - weight]

    end do

  end subroutine derive_face_weights

  !===================================================================!
  ! Returns the dual of d-1 vectors in d dimensions: the vector normal
  ! to all of them whose length is the volume they span. It is the
  ! cross product at d = 3, the quarter turn (t_y, -t_x) at d = 2, and
  ! in general the cofactors of the matrix whose columns they are,
  ! component i being (-1)^(i+1) times the minor with row i struck:
  !
  !      | v_11  v_12 |          s_1 = + det | v_21  v_22 |
  !      | v_21  v_22 |                      | v_31  v_32 |
  !      | v_31  v_32 |          s_2 = - det of rows 1 and 3
  !                              s_3 = + det of rows 1 and 2
  !
  ! One formula serves every dimension, so no dimension is written out.
  ! The vectors have as many rows as the coordinates have; only the
  ! first d rows are read, and the components past d are zero.
  !===================================================================!

  pure function dual(d, vectors) result(s)

    integer , intent(in) :: d
    real(dp), intent(in) :: vectors(:,:)
    real(dp)             :: s(size(vectors, 1))

    real(dp) :: minor(d - 1, d - 1)
    integer  :: i, k

    s = 0.0_dp
    do i = 1, d
       minor = vectors([(k, k = 1, i - 1), (k, k = i + 1, d)], 1:d - 1)
       s(i) = real((-1) ** (i + 1), dp) * determinant(minor)
    end do

  end function dual

  !===================================================================!
  ! Returns the determinant, by expansion along the first row. The
  ! minors here are at most (d-1) square, so the expansion's operation
  ! count is small and a factorisation is not warranted.
  !===================================================================!

  pure recursive function determinant(a) result(det)

    real(dp), intent(in) :: a(:,:)
    real(dp)             :: det

    integer :: n, j, k

    n = size(a, 1)
    if (n == 0) then
       det = 1.0_dp
    else if (n == 1) then
       det = a(1, 1)
    else
       det = 0.0_dp
       do j = 1, n
          det = det + real((-1) ** (j + 1), dp) * a(1, j) &
               & * determinant(a(2:n, [(k, k = 1, j - 1), (k, k = j + 1, n)]))
       end do
    end if

  end function determinant

  !===================================================================!
  ! Returns n!
  !===================================================================!

  pure integer function factorial(n)

    integer, intent(in) :: n

    integer :: k

    factorial = 1
    do k = 2, n
       factorial = factorial * k
    end do

  end function factorial

  !===================================================================!
  ! Returns the mesh from its incidences. Every measurement a mesh
  ! stores is a function of the coordinates and three relations, each
  ! cell's vertices, each face's vertices, each face's cells, and of
  ! nothing else: not of element types, not of how the faces were
  ! found. So this is the one terminal step of every mesh construction:
  ! the gmsh builder reaches it after deriving its faces, the spatial
  ! level after enumerating its own, and the measurements are computed
  ! once.
  !
  ! The coordinates may have more rows than the space has dimensions (a
  ! two-dimensional mesh read from a three-dimensional file); the mesh
  ! retains the first spatial_dim of them. A face with one cell is a
  ! boundary face, an edge without a head, and stores the tag given;
  ! the unit normal points out of the tail cell; the weight is the tail
  ! cell's interpolation fraction.
  !===================================================================!

  impure type(mesh) function mesh_from_incidence(spatial_dim, coordinates, &
       & cell_vertices, num_cell_vertices, face_vertices, num_face_vertices, &
       & face_cells, num_face_cells, etags, face_shift, cell_types) result(m)

    integer         , intent(in)           :: spatial_dim
    real(dp)        , intent(in)           :: coordinates(:,:)
    integer         , intent(in)           :: cell_vertices(:,:)
    integer         , intent(in)           :: num_cell_vertices(:)
    integer         , intent(in)           :: face_vertices(:,:)
    integer         , intent(in)           :: num_face_vertices(:)
    integer         , intent(in)           :: face_cells(:,:)
    integer         , intent(in)           :: num_face_cells(:)
    character(len=*), intent(in), optional :: etags(:)
    real(dp)        , intent(in), optional :: face_shift(:,:)
    integer         , intent(in), optional :: cell_types(:)

    integer , allocatable :: tails(:), heads(:)
    real(dp), allocatable :: shift(:,:)
    real(dp), allocatable :: interior(:,:), cell_centres(:,:), face_centres(:,:)
    real(dp), allocatable :: face_vectors(:,:), face_areas(:), cell_volumes(:), lvec(:,:)
    real(dp), allocatable :: face_deltas(:), face_cell_weights(:,:), normals(:), weights(:)
    integer               :: num_cells, num_faces, c, f, d
    character(len=250)    :: message

    d         = spatial_dim
    num_cells = size(num_cell_vertices)
    num_faces = size(num_face_vertices)

    if (size(coordinates, 1) < d) then
       write(message,'(a,i0,a,i0)') 'view_mesh_geometry: coordinates must have a row for every &
            &dimension of the space; size(coordinates,1) = ', size(coordinates, 1), ', spatial_dim = ', d
       error stop trim(message)
    end if

    call derive_face_vectors(d, coordinates, face_vertices, num_face_vertices, &
         & face_centres, face_vectors, face_areas)

    ! An interior point of each cell for the outward signs: the mean of
    ! its vertices, inside any convex cell
    allocate(interior(size(coordinates, 1), num_cells))
    do c = 1, num_cells
       interior(:, c) = sum(coordinates(:, cell_vertices(1:num_cell_vertices(c), c)), dim=2) &
            & / real(num_cell_vertices(c), dp)
    end do

    ! A face's geometry is stated on its tail's side; its head is at its
    ! own centre plus the shift, and reads the face at the face's centre
    ! less the shift
    allocate(shift(size(coordinates, 1), num_faces), source=0.0_dp)
    if (present(face_shift)) then
       if (size(face_shift, 1) /= d .or. size(face_shift, 2) /= num_faces) then
          write(message,'(a,i0,a,i0,a,i0,a,i0)') 'view_mesh_geometry: face_shift must have d rows &
               &and one column per face; size(face_shift) = ', size(face_shift, 1), 'x', &
               & size(face_shift, 2), ', expected ', d, 'x', num_faces
          error stop trim(message)
       end if
       shift(1:d, :) = face_shift
    end if
    call derive_cell_moments(d, face_centres, face_vectors, interior, face_cells, &
         & num_face_cells, cell_volumes, cell_centres, shift)
    call derive_centroidal_vectors(face_cells, num_face_cells, cell_centres, face_centres, lvec, shift)
    call derive_face_deltas(lvec, face_vectors, face_deltas)
    call derive_face_weights(face_cells, num_face_cells, cell_centres, face_centres, &
         & face_cell_weights, shift)

    allocate(tails(num_faces), heads(num_faces), normals(d * num_faces), weights(num_faces))
    do f = 1, num_faces
       tails(f) = face_cells(1, f)
       heads(f) = 0
       if (num_face_cells(f) >= 2) heads(f) = face_cells(2, f)
       normals(d * (f - 1) + 1 : d * f) = &
            & outward_sign(face_vectors(:, f), face_centres(:, f), cell_centres(:, tails(f))) &
            & * face_vectors(1:d, f) / face_areas(f)
       weights(f) = face_cell_weights(1, f)
    end do

    m = mesh(num_cells, tails=tails, heads=heads, &
         & volumes      = cell_volumes, &
         & cell_centres = reshape(cell_centres(1:d, :), [d * num_cells]), &
         & areas        = face_areas, &
         & deltas       = face_deltas, &
         & normals      = normals, &
         & face_centres = reshape(face_centres(1:d, :), [d * num_faces]), &
         & weights      = weights, &
         & etags        = etags, &
         & dimension    = d, &
         & shifts       = reshape(shift(1:d, :), [d * num_faces]))

    ! The corners are stored when the element type of each cell is
    ! given, the drawn form of the mesh
    if (present(cell_types)) then
       if (size(cell_types) /= num_cells) then
          write(message,'(a,i0,a,i0)') 'view_mesh_geometry: one element type per cell; types = ', &
               & size(cell_types), ', cells = ', num_cells
          error stop trim(message)
       end if
       allocate(m % corners(3, size(coordinates, 2)), source=0.0_dp)
       m % corners(1:size(coordinates, 1), :) = coordinates
       m % cell_corners     = cell_vertices
       m % num_cell_corners = num_cell_vertices
       m % cell_kinds       = cell_types
    end if

  end function mesh_from_incidence

  !===================================================================!
  ! Returns an element's dimension, -1 for a number outside the table
  !===================================================================!

  pure elemental integer function element_dimension(elem_type) result (dim)

    integer, intent(in) :: elem_type

    dim = -1
    if (elem_type >= 1 .and. elem_type <= gmsh_kinds) dim = elements(elem_type) % dimension

  end function element_dimension

  !===================================================================!
  ! Returns an element's vertex count, zero for a number outside the
  ! table
  !===================================================================!

  pure elemental integer function element_num_vertices(elem_type) result (num_vertices)

    integer, intent(in) :: elem_type

    num_vertices = 0
    if (elem_type >= 1 .and. elem_type <= gmsh_kinds) num_vertices = elements(elem_type) % num_vertices

  end function element_num_vertices

  !===================================================================!
  ! Returns an element's face count, zero for a number outside the
  ! table
  !===================================================================!

  pure elemental integer function element_num_faces(elem_type) result (num_faces)

    integer, intent(in) :: elem_type

    num_faces = 0
    if (elem_type >= 1 .and. elem_type <= gmsh_kinds) num_faces = elements(elem_type) % num_faces

  end function element_num_faces

  !===================================================================!
  ! Returns the most vertices any element of a dimension has: the width
  ! a padded list of such elements needs
  !===================================================================!

  pure integer function widest_element(dimension)

    integer, intent(in) :: dimension

    widest_element = max(0, maxval(elements % num_vertices, mask=elements % dimension == dimension))

  end function widest_element

  !===================================================================!
  ! Returns the kind of a face of a dimension with this many vertices,
  ! or zero where the table defines none
  !===================================================================!

  pure integer function face_kind(dimension, num_vertices)

    integer, intent(in) :: dimension, num_vertices

    integer :: t

    face_kind = 0
    do t = 1, gmsh_kinds
       if (elements(t) % dimension == dimension .and. elements(t) % num_vertices == num_vertices) then
          face_kind = t
          return
       end if
    end do

  end function face_kind

  !===================================================================!
  ! Orders the vertices of a face a cell shares as the table gives that
  ! face of that cell, which is the order that orients its area vector
  ! outward. The face is found among the cell's faces by its vertex
  ! set; a vertex set that is no face of the cell stops the program,
  ! because the mesh is then nonconforming.
  !===================================================================!

  impure subroutine order_face_vertices(cell_type, cell_vertices, face_vertices_unordered)

    integer, intent(in)    :: cell_type
    integer, intent(in)    :: cell_vertices(:)
    integer, intent(inout) :: face_vertices_unordered(:)

    type(element_kind) :: cell_shape
    integer            :: iface, ivertex, n, match_count
    character(len=250) :: message

    if (element_num_faces(cell_type) == 0) then
       write(message,'(a,i0)') 'view_mesh_geometry: the element table lists no faces for cell &
            &type ', cell_type
       error stop trim(message)
    end if

    cell_shape = elements(cell_type)

    do iface = 1, cell_shape % num_faces
       n = cell_shape % num_face_vertices(iface)
       if (n /= size(face_vertices_unordered)) cycle
       match_count = 0
       do ivertex = 1, n
          if (any(face_vertices_unordered == cell_vertices(cell_shape % face_vertices(ivertex, iface)))) then
             match_count = match_count + 1
          end if
       end do
       if (match_count == n) then
          face_vertices_unordered = cell_vertices(cell_shape % face_vertices(1:n, iface))
          return
       end if
    end do

    write(message,'(a,i0,a,i0)') 'view_mesh_geometry: the shared vertex set is not a face of cell &
         &type ', cell_type, '; shared vertex count = ', size(face_vertices_unordered)
    error stop trim(message)

  end subroutine order_face_vertices

end module view_mesh_geometry
