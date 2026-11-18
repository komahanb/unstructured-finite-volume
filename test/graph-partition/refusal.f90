program assembly_refusal

  use util_precision, only : dp
  use view_directed_stored, only : stored_directed_graph
  use view_directed, only : SIDE_VERTEX
  use field_calculus, only : field
  use field_stored, only : stored_field
  use transform_partitioner, only : linear_partitioner
  use transform_correspondence, only : assembly
  use relation_correspondence, only : many_to_one
  use map_set, only : finite_set

  implicit none

  type(stored_directed_graph) :: whole, piece
  type(linear_partitioner) :: cut
  type(assembly) :: collect
  type(finite_set) :: share, destination
  type(stored_field) :: part_data, owned
  type(stored_directed_graph), allocatable :: part
  class(field), allocatable :: global_data
  integer, allocatable :: images(:)
  character(len=32) :: mode

  call get_command_argument(1, mode)

  ! The whole, cut into one part, and the part's copy of a field
  whole = stored_directed_graph(6, tails=[1, 2, 3, 4, 5], heads=[2, 3, 4, 5, 6])
  cut = linear_partitioner(num_parts=1, part=1)
  call cut % partition_graph(whole, part)
  share       = part % share(SIDE_VERTEX)
  destination = part % whole(SIDE_VERTEX)
  images      = share % whole_members()
  part_data   = stored_field('q', share % identity(), 6)
  call part_data % set_real_vector([10.0_dp, 20.0_dp, 30.0_dp, 40.0_dp, 50.0_dp, 60.0_dp])

  ! Each invalid assembly, or the invalid share it would read
  select case (trim(mode))
  case ('smaller-whole')
     piece = stored_directed_graph(3, tails=[1, 2], heads=[2, 3])
     destination = finite_set(piece % vertex_set(), 3)
  case ('whole-vertex-count')
     piece = stored_directed_graph(6, tails=[1, 2, 3, 4, 5], heads=[2, 3, 4, 5, 6], &
          & vglobal=[1, 2, 3, 4, 5, 6], whole_vertices=whole % vertex_set(), num_whole_vertices=3, &
          & whole_edges=whole % edge_set(), num_whole_edges=5)
  case ('whole-edge-count')
     piece = stored_directed_graph(6, tails=[1, 2, 3, 4, 5], heads=[2, 3, 4, 5, 6], &
          & vglobal=[1, 2, 3, 4, 5, 6], eglobal=[1, 2, 3, 4, 5], whole_vertices=whole % vertex_set(), &
          & num_whole_vertices=6, whole_edges=whole % edge_set(), num_whole_edges=4)
  case ('part-count')
     images = [1, 2, 3, 4, 5]
  case ('out-of-range-full')
     images = [1, 2, 3, 4, 5, 7]
  case ('field-count')
     part_data = stored_field('q short', share % identity(), 5)
     call part_data % set_real_vector([10.0_dp, 20.0_dp, 30.0_dp, 40.0_dp, 50.0_dp])
  case default
     error stop 'assembly_refusal: unknown case'
  end select

  ! The owned values assembled into the whole
  owned = stored_field('owned', share % identity(), 6)
  call owned % set_real_vector(spread(1.0_dp, 1, 6))
  call collect % mean(part_data, into=global_data, connectivity=many_to_one(of=images, from=share, &
       & to=destination), proportions=owned)
  error stop 'assembly_refusal: invalid assembly was accepted'

end program assembly_refusal
