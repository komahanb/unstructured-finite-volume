!=====================================================================!
! The physics read from a discrete Lagrangian: the demand of its
! points, so that the partition Lagrangian takes any L_h. A spatial
! point owns the unknowns of its cell at each moment of a block, the
! stride of the block's rows times its moments; its memory is the
! entries of the rows' coupling per unknown, the values of the
! Jacobian a row stores; and its edges are the interior faces of the
! mesh, a boundary face, of one cell, exposing nothing.
!
! One body: a join's parts each have their own stride, and their
! demand is not read here; the three bodies of this study remain the
! hand-stated program of distribution_program.
!=====================================================================!

module distribution_physics

  use util_precision             , only : dp
  use operation_field            , only : discrete_field
  use operation_lagrangian       , only : discrete_lagrangian
  use operation_minimization     , only : march_state
  use operation_residual_operator, only : chain_block
  use view_directed_stored       , only : stored_directed_graph
  use distribution_program       , only : program_demand

  implicit none

  private
  public :: demand_of_lagrangian

contains

  !===================================================================!
  ! Returns the demand of L_h's points from the rows of its first
  ! block, formed at the estimate
  !===================================================================!

  function demand_of_lagrangian(L_h, estimate) result(demand)

    type(discrete_lagrangian), intent(in) :: L_h
    type(discrete_field)     , intent(in) :: estimate
    type(program_demand)                  :: demand

    class(march_state), allocatable :: state
    type(chain_block)               :: blk
    type(stored_directed_graph)     :: coupling
    integer, allocatable            :: edges(:, :)
    integer                         :: cells, moments, e, tail, head

    ! the rows of the first block at the estimate
    call L_h % begun([estimate], state)
    call L_h % block_system(1, state, .false., blk)
    if (blk % rows % is_join()) error stop 'distribution_physics: a join''s parts have each their own stride'

    ! each cell's unknowns, the stride at each of the block's moments
    cells   = L_h % points % num_cells()
    moments = blk % rows % num_points() / cells
    demand % counts = [cells]
    demand % dofs   = [blk % rows % stride() * moments]

    ! the memory a degree of freedom takes, the coupling's entries per
    ! unknown
    coupling = blk % rows % coupling()
    demand % memory = [real(coupling % num_edges(), dp) / real(blk % rows % num_unknowns(), dp)]

    ! the edges, the mesh's interior faces
    allocate(edges(2, 0))
    do e = 1, L_h % points % cells % num_edges()
       tail = L_h % points % cells % edge_tail(e)
       head = L_h % points % cells % edge_head(e)
       if (tail > 0 .and. head > 0) edges = reshape([edges, [tail, head]], [2, size(edges, 2) + 1])
    end do
    demand % edges = edges

  end function demand_of_lagrangian

end module distribution_physics
