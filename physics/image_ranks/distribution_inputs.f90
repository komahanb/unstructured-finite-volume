!=====================================================================!
! The three Lagrangians a partition Lagrangian takes: the physics, the
! solver and the hardware, each with its data and its own entries of
! the catalogue, so that any physics, any solver and any machine plug
! in, n_physics x n_solver x n_hardware partitions from as many pieces.
!
!      input       what it states                      its entries
!      physics     what is solved: the points, the     the bodies undivided, the
!                  degrees of freedom of each, their   preferences, the exposure
!                  memory, the edges between them      of its edges
!      solver      how it is solved: its phases and    a second phase, the makespan
!                  how its images wait on each other   of a synchronized step
!      hardware    what it is solved on: the images,   the frequencies under the
!                  their speeds, memory, links, power  power cap, absent images
!
! The partition Lagrangian is their coupling: each image's time, the
! demand over the capacity, its multipliers the rates of exchange, and
! the entries that read two inputs at once, a memory against a memory,
! the values exposed against a link's time, the partition's previous
! state against the time of a move. Its stationary point is the
! partition, the incidence of the points and the images.
!
! The physics and the hardware data are the hand-stated stand-ins of
! distribution_program and distribution_machine; a physics read from a
! discrete Lagrangian's points replaces the first.
!=====================================================================!

module distribution_inputs

  use distribution_program  , only : program_demand
  use distribution_machine  , only : machine_supply
  use distribution_catalogue, only : any_design, any_objective, any_constraint

  implicit none

  private
  public :: physics_lagrangian, solver_lagrangian, hardware_lagrangian

  !-------------------------------------------------------------------!
  ! The physics: the demand of its points and its own entries
  !-------------------------------------------------------------------!

  type :: physics_lagrangian
     type(program_demand)              :: demand
     type(any_objective) , allocatable :: objectives(:)
     type(any_constraint), allocatable :: constraints(:)
  end type physics_lagrangian

  !-------------------------------------------------------------------!
  ! The solver: its own design variables and entries, none where its
  ! one phase's work is the physics' degrees of freedom and its images
  ! wait on none
  !-------------------------------------------------------------------!

  type :: solver_lagrangian
     character(len=24)                 :: name = 'one phase'
     type(any_design)    , allocatable :: designs(:)
     type(any_objective) , allocatable :: objectives(:)
     type(any_constraint), allocatable :: constraints(:)
  end type solver_lagrangian

  !-------------------------------------------------------------------!
  ! The hardware: the supply of its images and its own design variables
  ! and entries
  !-------------------------------------------------------------------!

  type :: hardware_lagrangian
     type(machine_supply)              :: supply
     type(any_design)    , allocatable :: designs(:)
     type(any_objective) , allocatable :: objectives(:)
     type(any_constraint), allocatable :: constraints(:)
  end type hardware_lagrangian

end module distribution_inputs
