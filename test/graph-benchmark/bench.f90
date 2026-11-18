!=====================================================================!
! The traversal benchmark: the current stack, timed before the
! relational refactor (AGENTS.md, Phase 0 / section 66).
!
! One structured grid graph, big enough that per-query overheads
! show: nx x ny cells as vertices, right and down neighbours as
! edges. The measured acts are the ones section 66 names:
!
!      incident query          incident_edges over every vertex
!      adjacent query          adjacent_vertices over every vertex
!      incoming/outgoing       both edge queries over every vertex
!      differential apply      divergence and laplacian, whole graph
!      field assembly          a copy and a mean along each share, 4 ways
!      partition construction  partition_graph, 4 ways
!
! The output is one act, one time, one rate per line, so the same
! program rerun after any migration step reads as a before/after
! table beside test/graph-benchmark/baseline.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program bench_graph_traversal

  use iso_fortran_env        , only : dp => REAL64, int64
  use view_directed    , only : SIDE_VERTEX
  use field_calculus   , only : field
  use graph_fractal          , only : graph
  use map_set_representation, only : counted_set_representation
  use map_set_store    , only : set_store
  use relation_binary  , only : integer_fibre, csr_relation
  use view_directed_stored            , only : stored_directed_graph
  use field_stored      , only : stored_field
  use transform_partitioner, only : linear_partitioner
  use transform_correspondence, only : assembly, disassembly
  use relation_correspondence , only : many_to_one
  use map_set                 , only : finite_set
  use operation_differential, only : divergence, laplacian, &
       &                                        differential_operator, &
       &                                        stencil_of
  use operation_stencil    , only : stencil

  implicit none

  integer, parameter :: nx = 700, ny = 700
  integer, parameter :: nv = nx * ny
  integer, parameter :: ne = (nx - 1) * ny + nx * (ny - 1)

  type(stored_directed_graph)              :: g
  type(graph)                 :: vcarrier, ecarrier
  type(set_store)                 :: sets
  type(csr_relation), target      :: rel
  type(integer_fibre) :: fp
  integer, allocatable            :: tab(:,:)
  type(differential_operator)     :: op
  type(stencil)          :: compiled
  type(linear_partitioner)               :: p
  type(disassembly)               :: disassemble
  type(assembly)                  :: assemble
  type(finite_set)                :: share
  type(many_to_one)               :: along
  type(stored_field)              :: owned
  type(stored_directed_graph), allocatable :: part
  class(field), allocatable :: pd, fd, yf
  type(graph)                 :: von, eon
  type(stored_field)                     :: q, z
  integer, allocatable            :: tails(:), heads(:), idx(:)
  real(dp), allocatable           :: qv(:), zv(:)
  integer(int64)                  :: t0, t1, rate
  integer(int64)                  :: touched
  integer                         :: i, j, e, v, k, rep

  write(*,'(1x,a)')       "============================================="
  write(*,'(1x,a)')       "traversal benchmark (AGENTS phase 0)"
  write(*,'(1x,a,i0,a,i0,a,i0,a,i0,a)') "grid ", nx, " x ", ny, &
       & "  ->  ", nv, " vertices, ", ne, " edges"
  write(*,'(1x,a)')       "============================================="

  ! -- build the edge list: right neighbour, then down neighbour.
  allocate(tails(ne), heads(ne))
  e = 0
  do j = 1, ny
     do i = 1, nx
        v = (j - 1) * nx + i
        if (i < nx) then
           e = e + 1
           tails(e) = v
           heads(e) = v + 1
        end if
        if (j < ny) then
           e = e + 1
           tails(e) = v
           heads(e) = v + nx
        end if
     end do
  end do

  call system_clock(t0, rate)
  g = stored_directed_graph(nv, tails=tails, heads=heads)
  call system_clock(t1)
  call line("stored_directed_graph construction", t0, t1, rate, int(nv, int64))

  ! -- traversal sweeps: every vertex once per repetition.
  touched = 0
  call system_clock(t0)
  do rep = 1, 3
     do v = 1, nv
        call g % incident_edges(v, idx)
        touched = touched + size(idx)
     end do
  end do
  call system_clock(t1)
  call line("incident_edges sweep (x3)", t0, t1, rate, int(3, int64) * nv)

  call system_clock(t0)
  do rep = 1, 3
     do v = 1, nv
        call g % adjacent_vertices(v, idx)
        touched = touched + size(idx)
     end do
  end do
  call system_clock(t1)
  call line("adjacent_vertices sweep (x3)", t0, t1, rate, int(3, int64) * nv)

  call system_clock(t0)
  do rep = 1, 3
     do v = 1, nv
        call g % outgoing_edges(v, idx)
        touched = touched + size(idx)
     end do
  end do
  call system_clock(t1)
  call line("outgoing_edges sweep (x3)", t0, t1, rate, int(3, int64) * nv)

  call system_clock(t0)
  do rep = 1, 3
     do v = 1, nv
        call g % incoming_edges(v, idx)
        touched = touched + size(idx)
     end do
  end do
  call system_clock(t1)
  call line("incoming_edges sweep (x3)", t0, t1, rate, int(3, int64) * nv)

  ! -- the relation on the same topology: the tail relation
  !    V x E, image(v) = outgoing edges, preimage(e) = tail vertex.
  call vcarrier % declare()
  call ecarrier % declare()
  call sets % bind(vcarrier, counted_set_representation(nv))
  call sets % bind(ecarrier, counted_set_representation(ne))
  allocate(tab(2, ne))
  do e = 1, ne
     tab(1, e) = tails(e)
     tab(2, e) = e
  end do

  call system_clock(t0)
  rel = csr_relation('tail', vcarrier, ecarrier, tab, sets % set_map)
  call system_clock(t1)
  call line("csr_relation construction", t0, t1, rate, int(nv, int64))

  call system_clock(t0)
  do rep = 1, 3
     do v = 1, nv
        call rel % image(v, idx)
        touched = touched + size(idx)
     end do
  end do
  call system_clock(t1)
  call line("csr image sweep (x3)", t0, t1, rate, int(3, int64) * nv)

  call system_clock(t0)
  do rep = 1, 3
     do e = 1, ne
        call rel % preimage(e, idx)
        touched = touched + size(idx)
     end do
  end do
  call system_clock(t1)
  call line("csr preimage sweep (x3)", t0, t1, rate, int(3, int64) * ne)

  ! -- the read-only views: the same fibres with no allocation anywhere.
  call system_clock(t0)
  do rep = 1, 3
     do v = 1, nv
        fp = rel % image_view(v)
        touched = touched + fp % num_members()
     end do
  end do
  call system_clock(t1)
  call line("csr image_view sweep (x3)", t0, t1, rate, int(3, int64) * nv)

  call system_clock(t0)
  do rep = 1, 3
     do e = 1, ne
        fp = rel % preimage_view(e)
        touched = touched + fp % num_members()
     end do
  end do
  call system_clock(t1)
  call line("csr preimage_view sweep (x3)", t0, t1, rate, int(3, int64) * ne)

  ! -- differential operators over the whole graph. The operator
  !    requires same_as on its input domain, so the field is defined
  !    on the graph's OWN edge identity, never on a newly declared one.
  eon = g % edge_set()
  z   = stored_field('z', eon, ne)
  allocate(zv(ne))
  do e = 1, ne
     zv(e) = real(mod(e, 97), dp) - 48.0_dp
  end do
  call z % set_real_vector(zv)

  op = divergence()
  call system_clock(t0)
  do rep = 1, 3
     call op % apply(g, op % bind([z]), yf)
  end do
  call system_clock(t1)
  call line("divergence apply (x3)", t0, t1, rate, int(3, int64) * ne)

  von = g % vertex_set()
  q   = stored_field('q', von, nv)
  allocate(qv(nv))
  do v = 1, nv
     qv(v) = real(mod(v, 89), dp) - 44.0_dp
  end do
  call q % set_real_vector(qv)

  op = laplacian()
  call system_clock(t0)
  do rep = 1, 3
     call op % apply(g, op % bind([q]), yf)
  end do
  call system_clock(t1)
  call line("laplacian apply (x3)", t0, t1, rate, int(3, int64) * ne)

  ! -- the compiled solver path: the laplacian's stencil, built once
  !    (the compile reads the incidence whole) and applied three
  !    times (the matvec every solver iteration runs).
  call system_clock(t0)
  compiled = stencil_of(op, g)
  call system_clock(t1)
  call line("stencil_of laplacian", t0, t1, rate, int(ne, int64))

  call system_clock(t0)
  do rep = 1, 3
     call compiled % apply(g, compiled % bind([q]), yf)
  end do
  call system_clock(t1)
  call line("stencil matvec (x3)", t0, t1, rate, int(3, int64) * ne)

  ! -- partition construction and the field round trip, four ways.
  ! Each part's vertices are a share of the whole's, so the transfers
  ! read the part alone.
  call system_clock(t0)
  do k = 1, 4
     p = linear_partitioner(num_parts=4, part=k)
     call p % partition_graph(g, part)
  end do
  call system_clock(t1)
  call line("partition_graph, 4 parts", t0, t1, rate, int(nv, int64))

  ! -- transport reads WHERE a whole member is: the share of each part,
  !    a copy onto the part along it and the mean back with proportion
  !    one at an owned vertex and zero at a halo copy. The cut is
  !    inside the timed loop, because the round trip cannot begin
  !    without it.
  call system_clock(t0)
  do k = 1, 4
     p = linear_partitioner(num_parts=4, part=k)
     call p % partition_graph(g, part)
     share = part % share(SIDE_VERTEX)
     owned = stored_field('proportions', share % identity(), share % num_members())
     call owned % set_real_vector(merge(1.0_dp, 0.0_dp, share % owners(part % id()) == part % id()))
     if (allocated(pd)) deallocate(pd)
     if (allocated(fd)) deallocate(fd)
     along = many_to_one(of=share % whole_members(), from=share, to=part % whole(SIDE_VERTEX))
     call disassemble % copy(q, into=pd, connectivity=along)
     call assemble % mean(pd, into=fd, connectivity=along, proportions=owned)
  end do
  call system_clock(t1)
  call line("transport + assemble field, 4 parts", t0, t1, rate, int(nv, int64))

  write(*,'(1x,a)') "============================================="
  write(*,'(1x,a,i0)') "touched (the sweeps are not elided): ", touched

contains

  !===================================================================!
  ! line prints one benchmark row: what, how long, and the per-item
  ! rate in nanoseconds.
  !===================================================================!

  subroutine line(label, t0, t1, rate, items)

    character(len=*), intent(in) :: label
    integer(int64)  , intent(in) :: t0, t1, rate, items

    real(dp) :: s

    s = real(t1 - t0, dp) / real(rate, dp)
    write(*,'(1x,a32,f10.3,a,f10.1,a)') label, s, " s  ", &
         & 1.0d9 * s / real(items, dp), " ns/item"

  end subroutine line

end program bench_graph_traversal
