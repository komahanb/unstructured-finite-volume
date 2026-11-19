!=====================================================================!
! Module that states the paraview writer: a mesh and its cell fields
! as one .vtu file, the UnstructuredGrid format paraview reads.
!
! What the caller supplies. The mesh is cell-centred (cells as
! vertices, faces as edges, measurements as fields) and stores no
! corners, so the corners are passed beside it:
!
!      m                    the mesh: its cell count and cell_volume()
!      coordinates(:,:)     (ndim, num_points), any ndim
!      cell_vertices(:,:)   (corner, cell), padded; 1-based points
!      num_cell_vertices(:) the corner count of each cell
!                           - or the two as one ragged list of lists
!                             (relation_binary), which the padded form
!                             is converted to
!      cell_types(:)        gmsh's numbers (1 line, 2 triangle, 3 quad,
!                           4 tet, 5 hex, 6 prism, 7 pyramid), or
!                           polygon_cell, or hypercube_cell
!
! and the fields to write are passed to the call to write, one column
! per label; the cell volume is always written first, under 'volume'.
!
!      use view_paraview_writer, only : paraview_writer, hypercube_cell
!      w = paraview_writer(m, coordinates, cell_vertices, &
!                          num_cell_vertices, cell_types)
!      call w % write('state_0001.vtu', phic, labels)
!
! phic(cell, label) is real(dp) and labels(:) is type(string) from
! util_string; both are optional and omitted together. A numbered
! series of files is read by paraview as steps in time.
!
! Cells alone. Without a mesh, the cells are those the corner lists
! give and no volume is written: a surface, or the bodies of a
! mechanism moved to an instant.
!
!      w = paraview_writer(coordinates, corners, cell_types)
!
! A time series. time_series writes the collection paraview reads as
! the instants of a motion, each file with its time:
!
!      call time_series('rotor.pvd', files, times)
!
! write_binary writes the same file with its data in binary, base64
! within the elements: a third of the size, for the many files of a
! time series.
!
! From a gmsh file. mesh_from_gmsh discards the corners it reads, so a
! caller that requires the plot reads them again through the loader
! and passes them on:
!
!      allocate(gl, source=gmsh_loader(file))
!      call gl % mesh_data(num_vertices, ..., vertices, ..., &
!                          cell_vertices, num_cell_vertices, &
!                          cell_types, ...)
!      m = mesh_from_gmsh(file)
!      w = paraview_writer(m, vertices, cell_vertices, &
!                          num_cell_vertices, cell_types)
!
! The hypercube. The writer's convention for a cell in any dimension: a
! cell of 2^ndim corners in tensor order, the first coordinate varying
! fastest; corner k (from 0) is at the upper end of axis a when bit
! a-1 of k is set. In two dimensions
!
!      tensor order                       paraview's quadrangle cycle
!      3 ---- 4     1 = (lo, lo)          4 ---- 3
!      |      |     2 = (hi, lo)          |      |
!      1 ---- 2     3 = (lo, hi)          1 ---- 2
!                   4 = (hi, hi)
!
! which is not paraview's quadrangle cycle; the writer reorders. A
! mapped (curved) cell is still a hypercube here: the order is the
! parametric one, the coordinates are the images under the map.
!
! The dimension. Paraview draws three coordinates, so the writer draws
! the axes requested
!
!      axes  = [1, 2, 3]     the default: the first three, or fewer
!      axes  = [1, 3]        the xz view of a three-dimensional mesh
!      axes  = [3, 1]        x from the third coordinate, y from the first
!
! and the coordinates not drawn are either omitted (a projection, every
! cell drawn, flat) or fixed (a slice)
!
!      slice = [0.5]                one value per coordinate not
!      slice = [0.25, 0.75]         drawn, in coordinate order
!
! A slice retains the cells whose extent along each fixed coordinate
! contains its value (the extent is closed, so a slice on a face
! retains the cells on both sides) and draws each one's cross-section
! there: for a four-dimensional mesh, axes = [1,2,3] with one value
! draws hexahedra, axes = [1,2] with two values draws quadrangles, one
! axis with three values draws lines. The cross-section is computed for
! hypercube cells only: the hypercube one dimension down, its corners
! interpolated between the two opposite faces at the parameter the
! value has in the cell's extent, exact when the cell is rectangular
! and first order when it is mapped. Any other cell type has a clipped
! polytope for a section, which this writer does not compute, so a
! slice through it is rejected; a hypercube above three dimensions is
! drawn only through a slice.
!
!      w = paraview_writer(m, coordinates, cell_vertices, &
!                          num_cell_vertices, cell_types, &
!                          axes=[1, 2, 3], slice=[0.5_dp])
!
! The preconditions. Every array must fit the mesh's cells and the
! points, the drawn axes must be distinct coordinates, a slice must fix
! every coordinate not drawn, and a hypercube must have 2^ndim corners;
! the constructor stops the program otherwise.
!
! The file. Ascii .vtu, points always three wide, Float64 cell data
! (the cell volume of the mesh, then the labelled fields), the drawn
! cells only: a slice writes fewer cells than the mesh has, each with
! its own points. Each real is written with three digits of exponent:
! without them an exponent past 99 is written without its letter,
! -2.66-110, which paraview reads as two numbers.
!
!      <VTKFile type="UnstructuredGrid"> <UnstructuredGrid> <Piece>
!        <Points>      three coordinates per point
!        <Cells>       connectivity (0-based), offsets, types
!        <CellData>    volume, then the labelled fields
!      </Piece> </UnstructuredGrid> </VTKFile>
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module view_paraview_writer

  use util_precision    , only : dp
  use view_mesh_geometry, only : elements, gmsh_kinds, face_kind
  use util_string       , only : string
  use field_stored      , only : stored_field
  use view_mesh         , only : mesh, require
  use relation_binary   , only : ragged
  use operation_field   , only : discrete_field
  use operation_manifold, only : discrete_manifold

  implicit none

  private

  public :: paraview_writer
  public :: polygon_cell, hypercube_cell
  public :: paraview, time_series

  ! The writer's conventions, since gmsh defines no such elements
  integer, parameter :: polygon_cell   = -1  ! an agglomerated polygon
  integer, parameter :: hypercube_cell = -2  ! 2^ndim corners in tensor order

  ! The paraview cell types absent from the element table: the empty
  ! cell, which no element maps to, and the polygon
  integer, parameter :: vtk_empty_cell = 0
  integer, parameter :: vtk_polygon    = 7

  !-------------------------------------------------------------------!
  ! Type that models the writer of a mesh and its cell fields. It
  ! stores what is drawn: three coordinates per point, each drawn cell's
  ! points in order, ragged, its paraview type, and the mesh cell it
  ! draws; a slice draws fewer cells than the mesh has.
  !
  !      points(3, p)                                the drawn points
  !      cell_points(first_point(i) : first_point(i+1) - 1)
  !                                                  drawn cell i's points
  !      types(i), cells(i)                          its type, its mesh cell
  !-------------------------------------------------------------------!

  type :: paraview_writer

     real(dp), allocatable :: points(:,:)
     integer , allocatable :: first_point(:)
     integer , allocatable :: cell_points(:)
     integer , allocatable :: types(:)
     integer , allocatable :: cells(:)

     ! The mesh's own count and volumes, one per mesh cell
     integer               :: num_cells = 0
     real(dp), allocatable :: volumes(:)

   contains

     procedure :: write
     procedure :: write_binary

     procedure, private, non_overridable :: projected
     procedure, private, non_overridable :: sectioned
  end type paraview_writer

  ! The constructors: of a mesh and padded corners, of a mesh and
  ! ragged corners, and of cells alone
  interface paraview_writer
     module procedure construct
     module procedure construct_ragged
     module procedure construct_cells
  end interface paraview_writer

contains

  !===================================================================!
  ! Writes a discrete field on a manifold, one file per instant: the
  ! cells of the mesh drawn from their corners, every component a cell
  ! field named as the field names it, <name>_<instant>.vtu, the
  ! instant written in four digits, name_0001.vtu first. Where the
  ! points are the corners, the nodes or the control points of elements
  ! (vertex_places), each element is drawn by its vertices in its own
  ! frame (corner_positions), a cell across a periodic face where it
  ! is, every component a field at the drawn points, each point the
  ! value of its node; the control points of spans, whose vertices are
  ! not among them, are drawn as points. Invalid input: a field on a
  ! manifold without a region, or on a mesh built without its corners.
  !
  !      a cell across the period     its vertices drawn at P + T and
  !      reading P and Q              Q + T, the values of P and Q
  !===================================================================!

  impure subroutine paraview(field, name)

    type(discrete_field), intent(in) :: field
    character(len=*)    , intent(in) :: name

    type(paraview_writer)     :: writer
    type(string), allocatable :: labels(:)
    real(dp)    , allocatable :: value(:,:), coordinates(:,:)
    integer     , allocatable :: drawn(:,:), counts(:), types(:), node_of(:)
    character(len=250)        :: filename
    integer                   :: k, c, f, ncells
    logical                   :: of_points

    ! Every image has the whole field; one writes it
    if (this_image() /= 1) return

    select type (points => field % on)
    type is (discrete_manifold)
       if (.not. allocated(points % volume)) then
          error stop 'view_paraview_writer: a field is drawn on the cells of a region; the manifold has none'
       end if
       if (.not. points % cells % has_corners()) then
          error stop 'view_paraview_writer: the cells are drawn from their corners; the mesh keeps none'
       end if
       of_points = allocated(points % cells % vertex_places)
       associate (m => points % cells)
         if (of_points) then
            call elements_drawn(m, coordinates, drawn, counts, types, node_of)
            writer = paraview_writer(coordinates, ragged(drawn, counts), types)
         else
            writer = paraview_writer(m, m % corners(1:m % dimension, :), m % cell_corners, &
                 & m % num_cell_corners, m % cell_kinds)
         end if
       end associate
       ncells = points % num_cells()
       if (of_points) ncells = size(node_of)
       allocate(labels(field % num_components()), value(ncells, field % num_components()))
       do f = 1, field % num_components()
          labels(f) = string(trim(field % name(f)))
       end do
       do k = 1, points % num_instants()
          ! each drawn point or cell the values of its point at the instant
          if (of_points) then
             value = field % value([(points % point_of(k, node_of(c)), c = 1, ncells)], :)
          else
             value = field % value([(points % point_of(k, c), c = 1, ncells)], :)
          end if
          write(filename,'(a,a,i4.4,a)') trim(name), '_', k, '.vtu'
          if (of_points) then
             call writer % write(trim(filename), solution_labels=labels, phip=value)
          else
             call writer % write(trim(filename), value, labels)
          end if
       end do
    class default
       error stop 'view_paraview_writer: a field is drawn on a discrete manifold'
    end select

  end subroutine paraview

  !===================================================================!
  ! Returns the drawing of the elements over the points of a mesh: each
  ! element's vertices drawn at their places in its own frame, a point
  ! of their own, drawn(:, e) the drawn points of element e, counts(e)
  ! their count, types(e) its kind, node_of(i) the point of the mesh
  ! drawn point i is; where the elements' vertices are not among their
  ! points, the points alone, each a cell of one point
  !===================================================================!

  subroutine elements_drawn(m, coordinates, drawn, counts, types, node_of)

    type(mesh)           , intent(in)  :: m
    real(dp), allocatable, intent(out) :: coordinates(:,:)
    integer , allocatable, intent(out) :: drawn(:,:), counts(:), types(:), node_of(:)

    real(dp), allocatable :: position(:,:)
    integer , allocatable :: places(:)
    integer               :: d, ne, e, v, n

    d  = m % dimension
    ne = size(m % num_cell_corners)
    if (size(m % vertex_places, 1) == 0) then
       n           = size(m % corners, 2)
       coordinates = m % corners(1:d, :)
       drawn       = reshape([(v, v = 1, n)], [1, n])
       counts      = spread(1, 1, n)
       types       = spread(15, 1, n)
       node_of     = [(v, v = 1, n)]
       return
    end if
    n = count(m % vertex_places > 0)
    allocate(coordinates(d, n), drawn(size(m % vertex_places, 1), ne), counts(ne), types(ne), node_of(n))
    drawn = 0
    n     = 0
    do e = 1, ne
       places   = pack(m % vertex_places(:, e), m % vertex_places(:, e) > 0)
       position = m % corner_positions(e)
       do v = 1, size(places)
          n = n + 1
          coordinates(:, n) = position(:, places(v))
          node_of(n)        = m % cell_corners(places(v), e)
          drawn(v, e)       = n
       end do
       counts(e) = size(places)
       types(e)  = m % cell_kinds(e)
    end do

  end subroutine elements_drawn

  !===================================================================!
  ! Returns the paraview cell type of a gmsh element number, read from
  ! the element table, and of the agglomerated polygon. A number the
  ! table assigns no paraview type stops the program: a polyhedron needs
  ! its faces listed, which write does not do.
  !===================================================================!

  integer function element_type(gmsh_type) result (paraview_type)

    integer, intent(in) :: gmsh_type

    paraview_type = vtk_empty_cell
    if (gmsh_type == polygon_cell) then
       paraview_type = vtk_polygon
    else if (gmsh_type >= 1 .and. gmsh_type <= gmsh_kinds) then
       paraview_type = elements(gmsh_type) % vtk_type
    end if
    call require(paraview_type /= vtk_empty_cell, &
         & 'a cell type this writer draws: a first-order gmsh element, polygon_cell, hypercube_cell')

  end function element_type

  !===================================================================!
  ! Returns the paraview type of a hypercube of n axes: the element of
  ! dimension n with 2^n vertices, a point, a line, a quadrangle, a
  ! hexahedron. Paraview draws nothing above three.
  !===================================================================!

  integer function hypercube_type(n) result (paraview_type)

    integer, intent(in) :: n

    call require(n <= 3, 'a hypercube of at most three drawn axes')
    paraview_type = element_type(face_kind(n, 2 ** n))

  end function hypercube_type

  !===================================================================!
  ! Creates the writer of a mesh and its padded corners. The corners
  ! may be passed padded, one fixed width and a count per cell, or as a
  ! ragged list; the padded form is the ragged one with unused entries.
  !===================================================================!

  impure type(paraview_writer) function construct(m, coordinates, &
       & cell_vertices, num_cell_vertices, cell_types, axes, slice) &
       & result (this)

    type(mesh), intent(in)           :: m
    real(dp)  , intent(in)           :: coordinates(:,:)    ! (ndim, point)
    integer   , intent(in)           :: cell_vertices(:,:)  ! (corner, cell), padded
    integer   , intent(in)           :: num_cell_vertices(:)
    integer   , intent(in)           :: cell_types(:)
    integer   , intent(in), optional :: axes(:)
    real(dp)  , intent(in), optional :: slice(:)

    this = construct_ragged(m, coordinates, ragged(cell_vertices, num_cell_vertices), &
         & cell_types, axes, slice)

  end function construct

  !===================================================================!
  ! Creates the writer from the ragged corners. The preconditions: the
  ! corner lists must fit the mesh's cells and lie among the points, the
  ! drawn axes must be distinct coordinates, and a slice must fix every
  ! other one.
  !===================================================================!

  impure type(paraview_writer) function construct_ragged(m, coordinates, &
       & corners, cell_types, axes, slice) result (this)

    type(mesh)  , intent(in)           :: m
    real(dp)    , intent(in)           :: coordinates(:,:)    ! (ndim, point)
    type(ragged), intent(in)           :: corners             ! each cell's points, in order
    integer     , intent(in)           :: cell_types(:)
    integer     , intent(in), optional :: axes(:)
    real(dp)    , intent(in), optional :: slice(:)

    type(stored_field)   :: volume
    integer              :: ndim, num_points, c, k, n
    integer, allocatable :: projection_axes(:), fixed(:)
    logical              :: sliced

    ndim             = size(coordinates, 1)
    num_points       = size(coordinates, 2)
    this % num_cells = m % num_vertices()

    call require(corners % num_lists() == this % num_cells, 'one corner list per cell')
    call require(size(cell_types)       == this % num_cells, 'one type per cell')
    call require(all(corners % entries >= 1) .and. all(corners % entries <= num_points), &
         &    'corners among the points')
    do c = 1, this % num_cells
       n = corners % length(c)
       call require(n >= 1, 'a corner for every cell')
       if (cell_types(c) == hypercube_cell) then
          call require(n == 2 ** ndim, 'a hypercube of 2^ndim corners')
       end if
    end do

    ! The axes drawn, and the ones not drawn in coordinate order
    if (present(axes)) then
       projection_axes = axes
    else
       projection_axes = [(k, k = 1, min(ndim, 3))]
    end if
    call require(size(projection_axes) >= 1 .and. size(projection_axes) <= 3, 'one to three axes drawn')
    call require(all(projection_axes >= 1) .and. all(projection_axes <= ndim), 'drawn axes among the coordinates')
    do k = 2, size(projection_axes)
       call require(all(projection_axes(1:k-1) /= projection_axes(k)), 'drawn axes distinct')
    end do
    fixed = pack([(k, k = 1, ndim)], [(all(projection_axes /= k), k = 1, ndim)])

    sliced = .false.
    if (present(slice)) then
       call require(size(slice) == size(fixed), 'one slice value per coordinate not drawn')
       sliced = size(fixed) >= 1
    end if

    volume = m % cell_volume()
    call volume % real_vector(this % volumes)
    call require(size(this % volumes) == this % num_cells, 'one volume per cell from the mesh')

    if (sliced) then
       call require(all(cell_types == hypercube_cell), 'hypercube cells for a slice')
       call this % sectioned(coordinates, corners, projection_axes, fixed, slice)
    else
       call this % projected(coordinates, corners, cell_types, projection_axes)
    end if

  end function construct_ragged

  !===================================================================!
  ! Creates the writer of cells alone, the corner lists giving the
  ! cells, the coordinates of three or fewer axes drawn as they are; no
  ! volume
  !===================================================================!

  impure type(paraview_writer) function construct_cells(coordinates, corners, cell_types) result (this)

    real(dp)    , intent(in) :: coordinates(:,:)    ! (ndim, point)
    type(ragged), intent(in) :: corners             ! each cell's points, in order
    integer     , intent(in) :: cell_types(:)

    integer :: k

    this % num_cells = corners % num_lists()
    call require(size(cell_types) == this % num_cells, 'one type per cell')
    call require(size(coordinates, 1) <= 3, 'three or fewer coordinates drawn without a slice')
    call require(all(corners % entries >= 1) .and. all(corners % entries <= size(coordinates, 2)), &
         &    'corners among the points')
    call this % projected(coordinates, corners, cell_types, [(k, k = 1, size(coordinates, 1))])

  end function construct_cells

  !===================================================================!
  ! Writes the time series: the collection of the files of the
  ! instants, each with its time
  !
  !      <VTKFile type="Collection">
  !        <DataSet timestep="t_k" part="0" file="files(k)"/>   per file
  !      </VTKFile>
  !===================================================================!

  impure subroutine time_series(filename, files, times)

    character(len=*), intent(in) :: filename
    character(len=*), intent(in) :: files(:)
    real(dp)        , intent(in) :: times(:)

    integer :: unit, k

    call require(size(files) == size(times), 'one time per file')
    open(newunit=unit, file=trim(filename), action='write', form='formatted', status='replace')
    write(unit, '(a)') '<VTKFile type="Collection" version="0.1" byte_order="LittleEndian">'
    write(unit, '(a)') '<Collection>'
    do k = 1, size(files)
       write(unit, '(a,es24.16e3,a,a,a)') '<DataSet timestep="', times(k), '" part="0" file="', &
            & trim(files(k)), '"/>'
    end do
    write(unit, '(a)') '</Collection>'
    write(unit, '(a)') '</VTKFile>'
    close(unit)

  end subroutine time_series

  !===================================================================!
  ! Forms the projection: every point, its drawn coordinates first and
  ! zeros after; every cell, its corners as given, a hypercube's
  ! reordered to paraview's order along the drawn axes
  !===================================================================!

  subroutine projected(this, coordinates, corners, cell_types, projection_axes)

    class(paraview_writer), intent(inout) :: this
    real(dp)             , intent(in)    :: coordinates(:,:)
    type(ragged)         , intent(in)    :: corners
    integer              , intent(in)    :: cell_types(:)
    integer              , intent(in)    :: projection_axes(:)

    integer, allocatable :: list(:)
    integer              :: ndim, num_points, c, k, n, at

    ndim       = size(coordinates, 1)
    num_points = size(coordinates, 2)

    allocate(this % points(3, num_points))
    this % points = 0.0_dp
    do k = 1, size(projection_axes)
       this % points(k, :) = coordinates(projection_axes(k), :)
    end do

    this % cells = [(c, c = 1, this % num_cells)]
    allocate(this % first_point(this % num_cells + 1))
    allocate(this % types(this % num_cells))
    allocate(this % cell_points(size(corners % entries)))

    this % first_point(1) = 1
    do c = 1, this % num_cells
       n    = corners % length(c)
       at   = this % first_point(c)
       list = corners % list(c)
       if (cell_types(c) == hypercube_cell) then
          call require(ndim <= 3, 'a hypercube above three dimensions drawn through a slice')
          this % cell_points(at : at + n - 1) = list(hypercube_order(ndim, [(k, k = 1, ndim)], projection_axes))
          this % types(c) = hypercube_type(ndim)
       else
          this % cell_points(at : at + n - 1) = list
          this % types(c) = element_type(cell_types(c))
       end if
       this % first_point(c + 1) = at + n
    end do

  end subroutine projected

  !===================================================================!
  ! Forms the slice: the cells whose extent along every fixed axis
  ! contains the value there, each drawn as its cross-section, a
  ! hypercube of the drawn axes with its own points, shared with no
  ! other cell
  !===================================================================!

  subroutine sectioned(this, coordinates, corners, projection_axes, fixed, slice)

    class(paraview_writer), intent(inout) :: this
    real(dp)             , intent(in)    :: coordinates(:,:)
    type(ragged)         , intent(in)    :: corners
    integer              , intent(in)    :: projection_axes(:)
    integer              , intent(in)    :: fixed(:)
    real(dp)             , intent(in)    :: slice(:)

    integer               :: num_projected_corners, num_section_cells, c, i, j, k
    real(dp), allocatable :: section(:,:)

    num_projected_corners = 2 ** size(projection_axes)

    ! The retained cells first, so the arrays are sized once
    this % cells = pack([(c, c = 1, this % num_cells)], &
         & [(within(coordinates(:, corners % list(c)), fixed, slice), c = 1, this % num_cells)])
    num_section_cells = size(this % cells)

    allocate(this % points(3, num_projected_corners * num_section_cells))
    allocate(this % cell_points(num_projected_corners * num_section_cells))
    allocate(this % first_point(num_section_cells + 1))
    allocate(this % types(num_section_cells))
    this % points = 0.0_dp

    do i = 1, num_section_cells
       c       = this % cells(i)
       section = sectioned_corners(coordinates(:, corners % list(c)), fixed, slice, projection_axes)
       do j = 1, num_projected_corners
          k = (i - 1) * num_projected_corners + j
          this % points(1:size(projection_axes), k) = section(projection_axes, j)
          this % cell_points(k)                     = k
       end do
       this % first_point(i) = (i - 1) * num_projected_corners + 1
       this % types(i)       = hypercube_type(size(projection_axes))
    end do
    this % first_point(num_section_cells + 1) = num_projected_corners * num_section_cells + 1

  end subroutine sectioned

  !===================================================================!
  ! Returns whether a cell's extent along every fixed axis contains the
  ! slice value there; the extent is closed, so a slice on a face
  ! retains the cells on both sides
  !===================================================================!

  pure logical function within(corners, fixed, slice)

    real(dp), intent(in) :: corners(:,:)
    integer , intent(in) :: fixed(:)
    real(dp), intent(in) :: slice(:)

    integer :: f

    within = .true.
    do f = 1, size(fixed)
       within = within .and. &
            & minval(corners(fixed(f), :)) <= slice(f) .and. &
            & slice(f) <= maxval(corners(fixed(f), :))
    end do

  end function within

  !===================================================================!
  ! Returns the cross-section of one hypercube: each fixed axis is cut
  ! in turn, and the corners that remain are put in paraview's order
  ! along the drawn axes
  !===================================================================!

  pure function sectioned_corners(corners, fixed, slice, projection_axes) result (section)

    real(dp), intent(in)  :: corners(:,:)
    integer , intent(in)  :: fixed(:)
    real(dp), intent(in)  :: slice(:)
    integer , intent(in)  :: projection_axes(:)
    real(dp), allocatable :: section(:,:)

    integer, allocatable :: remaining(:)
    integer              :: f, j, k

    section = corners
    remaining = [(k, k = 1, size(corners, 1))]

    do f = 1, size(fixed)
       j       = findloc(remaining, fixed(f), dim=1)
       section = cross_section(section, fixed(f), j, slice(f))
       remaining = pack(remaining, remaining /= fixed(f))
    end do

    section = section(:, hypercube_order(size(remaining), remaining, projection_axes))

  end function sectioned_corners

  !===================================================================!
  ! Returns one cut: the hypercube's corners, in tensor order with bit
  ! j-1 running along the axis cut, become the hypercube one dimension
  ! down, each corner interpolated between the two faces at the
  ! parameter the slice value has in the cell's extent. A cell flat
  ! along the axis is its own section.
  !
  !      k1 = k0 + 2^(j-1)   *-----------*     the upper face
  !                          |           |
  !      value  - - - - - -  x - - - - - x     (1 - t) x_k0 + t x_k1
  !                          |           |
  !      k0                  *-----------*     the lower face
  !
  !      t = (value - lo) / (hi - lo); k0 is k with a zero bit inserted
  !      at position j-1
  !===================================================================!

  pure function cross_section(corners, axis, j, value) result (section)

    real(dp), intent(in)  :: corners(:,:)
    integer , intent(in)  :: axis, j
    real(dp), intent(in)  :: value
    real(dp), allocatable :: section(:,:)

    real(dp) :: lo, hi, t
    integer  :: bit, k, low, k0, k1

    lo = minval(corners(axis, :))
    hi = maxval(corners(axis, :))
    t  = 0.0_dp
    if (hi > lo) t = (value - lo) / (hi - lo)

    bit = 2 ** (j - 1)
    allocate(section(size(corners, 1), size(corners, 2) / 2))
    do k = 0, size(section, 2) - 1
       low = iand(k, bit - 1)
       k0  = low + 2 * (k - low)
       k1  = k0 + bit
       section(:, k + 1) = (1.0_dp - t) * corners(:, k0 + 1) + t * corners(:, k1 + 1)
    end do

  end function cross_section

  !===================================================================!
  ! Returns the permutation from tensor order over the remaining axes
  ! to paraview's order: the corners re-indexed with the drawn axes as
  ! the leading bits, in the order drawn, then paraview's cycle of the
  ! quadrangle and of the hexahedron's two faces,
  !
  !      quadrangle     1 2 4 3
  !      hexahedron     1 2 4 3 | 5 6 8 7
  !===================================================================!

  pure function hypercube_order(n, remaining, projection_axes) result (perm)

    integer, intent(in)  :: n
    integer, intent(in)  :: remaining(:), projection_axes(:)
    integer, allocatable :: perm(:)

    integer, allocatable :: order(:), tensor(:), ordering(:)
    integer              :: c, q, r, k

    ! The drawn axes that remain, then the rest of the remaining
    order = pack(projection_axes, [(any(remaining == projection_axes(k)), k = 1, size(projection_axes))])
    order = [order, pack(remaining, [(all(projection_axes /= remaining(k)), k = 1, size(remaining))])]

    allocate(tensor(2 ** n))
    do q = 0, 2 ** n - 1
       r = 0
       do c = 1, n
          if (btest(q, c - 1)) r = ibset(r, findloc(remaining, order(c), dim=1) - 1)
       end do
       tensor(q + 1) = r + 1
    end do

    select case (n)
    case (2)
       ordering = [1, 2, 4, 3]
    case (3)
       ordering = [1, 2, 4, 3, 5, 6, 8, 7]
    case default
       ordering = [(k, k = 1, 2 ** n)]
    end select

    perm = tensor(ordering)

  end function hypercube_order

  !===================================================================!
  ! Writes the mesh and the optional cell fields to a .vtu file in the
  ! UnstructuredGrid format, ascii
  !===================================================================!

  impure subroutine write(this, filename, phic, solution_labels, phip)

    ! These are the arguments; phip the labelled fields at the drawn
    ! points, in place of phic at the cells
    class(paraview_writer), intent(in)           :: this
    character(len=*)      , intent(in)           :: filename
    real(dp)              , intent(in), optional :: phic(:,:) ! (icell, ivar)
    type(string)          , intent(in), optional :: solution_labels(:)
    real(dp)              , intent(in), optional :: phip(:,:) ! (ipoint, ivar)

    ! These are the locals; num_projection_axes counts the drawn cells
    integer            :: ierr
    integer            :: fhandle
    integer            :: iresult
    integer            :: num_projection_axes
    character(len=250) :: message

    num_projection_axes = size(this % cells)

    if (present(solution_labels) .and. present(phic)) then
       call require(size(phic, 1) == this % num_cells, 'one value per mesh cell per label')
       call require(size(phic, 2) == size(solution_labels), 'one label per field')
    end if
    if (present(solution_labels) .and. present(phip)) then
       call require(size(phip, 1) == size(this % points, 2), 'one value per point per label')
       call require(size(phip, 2) == size(solution_labels), 'one label per field')
    end if

    ! Open the output file for formatted writing
    open(newunit=fhandle, file=trim(filename), iostat=ierr, action='write', &
         & form='formatted', status='replace')
    if (ierr .ne. 0) then
       write(message,'(a,i0)') 'paraview writer: opening ' // trim(filename) // &
            & ' failed; iostat = ', ierr
       error stop trim(message)
    end if

    !-----------------------------------------------------------------!
    ! Write the basic header information
    !-----------------------------------------------------------------!

    write(fhandle, '(a)') '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian">'
    write(fhandle, '(a)') '<UnstructuredGrid>'
    write(fhandle, '(a,i0,a,i0,a)') '<Piece NumberOfPoints="', size(this % points, 2), &
         & '" NumberOfCells="', num_projection_axes, '">'

    !-----------------------------------------------------------------!
    ! Write the vertices
    !-----------------------------------------------------------------!

    write_points: block

      integer :: ivertex

      write(fhandle, '(a)') '<Points>'
      write(fhandle, '(a)') '<DataArray type="Float64" NumberOfComponents="3" format="ascii">'
      do ivertex = 1, size(this % points, 2)
         write(fhandle, '(3(1x,es24.16e3))') this % points(:, ivertex)
      end do
      write(fhandle, '(a)') '</DataArray>'
      write(fhandle, '(a)') '</Points>'

    end block write_points

    write_cells: block

      integer :: icell, jvertex

      write(fhandle, '(a)') '<Cells>'

      !---------------------------------------------------------------!
      ! Write the cell-to-vertex connectivities
      !---------------------------------------------------------------!

      write(fhandle, '(a)') '<DataArray type="Int32" Name="connectivity" format="ascii">'
      do icell = 1, num_projection_axes
         ! Correct for paraview's 0-based numbering
         write(fhandle, '(*(1x,i0))') (this % cell_points(jvertex) - 1, &
              & jvertex = this % first_point(icell), this % first_point(icell + 1) - 1)
      end do
      write(fhandle, '(a)') '</DataArray>'

      !---------------------------------------------------------------!
      ! Write the cell-to-vertex connectivity offsets: the end of each
      ! cell's points, counted from zero
      !---------------------------------------------------------------!

      write(fhandle, '(a)') '<DataArray type="Int32" Name="offsets" format="ascii">'
      do icell = 1, num_projection_axes
         write(fhandle, '(i0)') this % first_point(icell + 1) - 1
      end do
      write(fhandle, '(a)') '</DataArray>'

      !---------------------------------------------------------------!
      ! Write the cell types
      !---------------------------------------------------------------!

      write(fhandle, '(a)') '<DataArray type="UInt8" Name="types" format="ascii">'
      do icell = 1, num_projection_axes
         write(fhandle, '(i0)') this % types(icell)
      end do
      write(fhandle, '(a)') '</DataArray>'

      write(fhandle, '(a)') '</Cells>'

      ! the labelled fields at the points, where given
      if (present(solution_labels) .and. present(phip)) then
         write(fhandle, '(a)') '<PointData>'
         do iresult = 1, size(solution_labels)
            write(fhandle, '(a,a,a)') '<DataArray type="Float64" Name="', &
                 & trim(solution_labels(iresult) % str), '" format="ascii">'
            do jvertex = 1, size(this % points, 2)
               write(fhandle, '(es24.16e3)') phip(jvertex, iresult)
            end do
            write(fhandle, '(a)') '</DataArray>'
         end do
         write(fhandle, '(a)') '</PointData>'
      else
         write(fhandle, '(a)') '<PointData></PointData>'
      end if

      !---------------------------------------------------------------!
      ! Write the cell data
      !---------------------------------------------------------------!

      write(fhandle, '(a)') '<CellData>'

      ! Export the cell volumes, of a writer with a mesh
      if (allocated(this % volumes)) then
         write(fhandle, '(a)') '<DataArray type="Float64" Name="volume" format="ascii">'
         do icell = 1, num_projection_axes
            write(fhandle, '(es24.16e3)') this % volumes(this % cells(icell))
         end do
         write(fhandle, '(a)') '</DataArray>'
      end if

      if (present(solution_labels) .and. present(phic)) then
         do iresult = 1, size(solution_labels)
            write(fhandle, '(a,a,a)') '<DataArray type="Float64" Name="', &
                 & trim(solution_labels(iresult) % str), '" format="ascii">'
            do icell = 1, num_projection_axes
               write(fhandle, '(es24.16e3)') phic(this % cells(icell), iresult)
            end do
            write(fhandle, '(a)') '</DataArray>'
         end do
      end if

      write(fhandle, '(a)') '</CellData>'

    end block write_cells

    ! Close the opened tags
    write(fhandle, '(a)') '</Piece>'
    write(fhandle, '(a)') '</UnstructuredGrid>'
    write(fhandle, '(a)') '</VTKFile>'

    close(unit=fhandle)

  end subroutine write

  !===================================================================!
  ! Writes the file with its data in binary: the same points, cells and
  ! cell fields as write, each array its byte count, an unsigned 32-bit
  ! integer, and its bytes, little endian, encoded together in base64
  ! within the element; and a vector at every point when given.
  !
  !      base64( [ byte count, 4 bytes | the array's bytes ] )
  !===================================================================!

  impure subroutine write_binary(this, filename, phic, solution_labels, point_vectors, vector_label)

    use iso_fortran_env, only : int8, int32, real64

    class(paraview_writer), intent(in)           :: this
    character(len=*)      , intent(in)           :: filename
    real(dp)              , intent(in), optional :: phic(:,:)
    type(string)          , intent(in), optional :: solution_labels(:)
    ! A vector at every point, (3, points), under its label
    real(dp)              , intent(in), optional :: point_vectors(:,:)
    character(len=*)      , intent(in), optional :: vector_label

    integer :: unit, ierr, ncells, nconnectivity, k

    ncells        = size(this % cells)
    nconnectivity = this % first_point(ncells + 1) - 1
    if (present(solution_labels) .and. present(phic)) then
       call require(size(phic, 1) == this % num_cells, 'one value per mesh cell per label')
       call require(size(phic, 2) == size(solution_labels), 'one label per field')
    end if

    open(newunit=unit, file=trim(filename), action='write', form='formatted', status='replace', iostat=ierr)
    if (ierr /= 0) error stop 'paraview writer: opening ' // trim(filename) // ' failed'
    write(unit, '(a)') '<VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian" header_type="UInt32">'
    write(unit, '(a)') '<UnstructuredGrid>'
    write(unit, '(a,i0,a,i0,a)') '<Piece NumberOfPoints="', size(this % points, 2), '" NumberOfCells="', ncells, '">'
    write(unit, '(a)') '<Points>'
    write(unit, '(a)') '<DataArray type="Float64" NumberOfComponents="3" format="binary">'
    write(unit, '(a)') encoded(transfer(real(this % points, real64), [0_int8]))
    write(unit, '(a)') '</DataArray>'
    write(unit, '(a)') '</Points>'
    write(unit, '(a)') '<Cells>'
    write(unit, '(a)') '<DataArray type="Int32" Name="connectivity" format="binary">'
    write(unit, '(a)') encoded(transfer(int(this % cell_points(1:nconnectivity) - 1, int32), [0_int8]))
    write(unit, '(a)') '</DataArray>'
    write(unit, '(a)') '<DataArray type="Int32" Name="offsets" format="binary">'
    write(unit, '(a)') encoded(transfer(int(this % first_point(2:ncells + 1) - 1, int32), [0_int8]))
    write(unit, '(a)') '</DataArray>'
    write(unit, '(a)') '<DataArray type="UInt8" Name="types" format="binary">'
    write(unit, '(a)') encoded(int(this % types(1:ncells), int8))
    write(unit, '(a)') '</DataArray>'
    write(unit, '(a)') '</Cells>'
    write(unit, '(a)') '<CellData>'
    if (allocated(this % volumes)) then
       write(unit, '(a)') '<DataArray type="Float64" Name="volume" format="binary">'
       write(unit, '(a)') encoded(transfer(real(this % volumes(this % cells), real64), [0_int8]))
       write(unit, '(a)') '</DataArray>'
    end if
    if (present(solution_labels) .and. present(phic)) then
       do k = 1, size(solution_labels)
          write(unit, '(a,a,a)') '<DataArray type="Float64" Name="', trim(solution_labels(k) % str), '" format="binary">'
          write(unit, '(a)') encoded(transfer(real(phic(this % cells, k), real64), [0_int8]))
          write(unit, '(a)') '</DataArray>'
       end do
    end if
    write(unit, '(a)') '</CellData>'
    if (present(point_vectors) .and. present(vector_label)) then
       call require(size(point_vectors, 1) == 3 .and. size(point_vectors, 2) == size(this % points, 2), &
            & 'one vector of three components per point')
       write(unit, '(a)') '<PointData>'
       write(unit, '(a,a,a)') '<DataArray type="Float64" Name="', trim(vector_label), &
            & '" NumberOfComponents="3" format="binary">'
       write(unit, '(a)') encoded(transfer(real(point_vectors, real64), [0_int8]))
       write(unit, '(a)') '</DataArray>'
       write(unit, '(a)') '</PointData>'
    end if
    write(unit, '(a)') '</Piece>'
    write(unit, '(a)') '</UnstructuredGrid>'
    write(unit, '(a)') '</VTKFile>'
    close(unit)

  contains

    !-----------------------------------------------------------------!
    ! Returns the byte count and the bytes, in base64
    !-----------------------------------------------------------------!

    function encoded(bytes) result(text)
      integer(int8)   , intent(in)  :: bytes(:)
      character(len=:), allocatable :: text
      text = base64([transfer(int(size(bytes), int32), [0_int8]), bytes])
    end function encoded

  end subroutine write_binary

  !===================================================================!
  ! Returns the bytes in base64: each three bytes four characters of
  ! the alphabet, the last group padded with =
  !
  !      bytes          b1          b2          b3
  !      bits           aaaaaabb    bbbbcccc    ccdddddd
  !      characters     a           b           c           d
  !===================================================================!

  pure function base64(bytes) result(text)

    use iso_fortran_env, only : int8

    integer(int8)   , intent(in)  :: bytes(:)
    character(len=:), allocatable :: text

    character(len=64), parameter :: alphabet = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/'
    integer                      :: n, i, k, b1, b2, b3, c

    n = size(bytes)
    allocate(character(len=4 * ((n + 2) / 3)) :: text)
    k = 0
    do i = 1, n, 3
       b1 = iand(int(bytes(i)), 255)
       b2 = 0
       b3 = 0
       if (i + 1 <= n) b2 = iand(int(bytes(i + 1)), 255)
       if (i + 2 <= n) b3 = iand(int(bytes(i + 2)), 255)
       c = ishft(b1, -2)
       text(k + 1:k + 1) = alphabet(c + 1:c + 1)
       c = ior(ishft(iand(b1, 3), 4), ishft(b2, -4))
       text(k + 2:k + 2) = alphabet(c + 1:c + 1)
       c = ior(ishft(iand(b2, 15), 2), ishft(b3, -6))
       text(k + 3:k + 3) = merge(alphabet(c + 1:c + 1), '=', i + 1 <= n)
       c = iand(b3, 63)
       text(k + 4:k + 4) = merge(alphabet(c + 1:c + 1), '=', i + 2 <= n)
       k = k + 4
    end do

  end function base64

end module view_paraview_writer
