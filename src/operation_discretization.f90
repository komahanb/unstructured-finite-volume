!=====================================================================!
! Module that states the discretization: one map, from a statement on
! a continuous manifold to its image on the graph of that manifold's
! points. The operand is a geometry, a field, a law or a Lagrangian;
! the principle is the same.
!
!      continuous, on a manifold        discrete, on its points
!
!      the manifold        ---------->  the points: the instants of
!                                       its time, the cells of its
!                                       mesh (operation_manifold)
!      a field             ---------->  its values and jets at the
!                                       points (operation_field)
!      a residual          ---------->  the rows of each block of the
!                                       chain, a row per unknown and
!                                       point
!      a Lagrangian        ---------->  those rows, their multipliers
!                                       and the objective's
!                                       differential
!
! The images of a residual and of a Lagrangian are one type, the
! discretization, stated here: the equations of the whole manifold as
! one rule, the conditions on its parts, the points, and the
! derivative approximations along time (a chain of families) and
! along space.
!
! This module states what the image is, and nothing of how it is
! solved. It states the row of each condition on its face, the
! natural loads, the form of each law at a node, the measure of each
! row, the nodes of the quadrature, the blocks of the chain, and the
! design with the laws on it. The discretization extends the minimand
! (operation_minimization) and leaves its march deferred: a type that
! extends the discretization states the march.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_discretization

  use iso_fortran_env                   , only : output_unit
  use util_precision                    , only : dp
  use graph_fractal                     , only : graph
  use view_directed_stored              , only : stored_directed_graph
  use field_calculus                    , only : field
  use operation_stencil                 , only : stencil
  use operation_expression              , only : expression, multiplier, constant, jet_form, represented_component
  use operation_expression              , only : flux_form, coefficient_form, paired
  use operation_expression              , only : operator(+), operator(-), operator(*), unknown
  use operation_expression              , only : expression_vertex, VERTEX_LEAF
  use operation_expression              , only : FIRST_COORDINATE
  use operation_expression              , only : ARGUMENT_COORDINATE
  use operation_expression              , only : ALONG_SEVERAL
  use operation_expression              , only : ARGUMENT_DESIGN, total_derivative, partial_in_design, coordinate
  use util_derivative_terms             , only : derivative_terms, coefficient, symmetric_terms
  use util_derivative_terms             , only : value
  use util_derivative_terms             , only : operator(*)
  use operation_field                   , only : continuous_field, discrete_field, WHOLE, TIME_FACE, TIME_FACTOR, SPACE_FACTOR
  use operation_field                   , only : operator(+)
  use operation_manifold                , only : continuous_manifold, discrete_manifold, points
  use operation_pairing                 , only : stated_term, united_terms
  use operation_pairing                 , only : read_unknowns
  use operation_expansion               , only : expansion
  use operation_family                  , only : family, chain, refinement
  use view_read_write                   , only : bipartite_digraph, FIRST_PART, SECOND_PART
  use view_directed_product            , only : product_graph
  use operation_derivative_approximation, only : derivative_approximation, element_quadrature
  use transform_partitioner             , only : breadth_first_partitioner
  use operation_minimization            , only : minimand, march_state
  use operation_expansion_source        , only : stated_derivative, design_condition
  use operation_residual_operator       , only : projection, stationarities, chain_block, lower_bounds
  use operation_residual_operator       , only : shared_execution
  use operation_execution               , only : execution_plan
  use operation_execution_derivative    , only : execution_linearization
  use operation_execution_llvm          , only : llvm_backend
  use operation_execution_accumulation  , only : accumulation_partition
  use relation_correspondence           , only : one_to_one, identity

  implicit none

  private
  public :: discretization, block_loads, chain_state, discretized
  public :: single_axis, moment_kind, loads_formed, loads_recorded
  public :: loads_copied

  !-------------------------------------------------------------------!
  ! The start of each block of a continued march after the first, a
  ! finite axis of values (extrapolated): of the unknowns of time
  ! alone, the polynomial of the history by default, and of the fields
  ! of space its copy by default, each chosen where it measured
  ! fastest; the others remain options
  !
  !      START_HISTORY      every component through the history's
  !                         instants, three at most
  !      START_TAYLOR       the value and the rates below the top
  !                         advanced by the derivatives above them
  !      START_TAYLOR_TOP   the same, the top derivative read
  !      START_COPY         the last instant of the history
  !-------------------------------------------------------------------!

  integer, parameter, public :: START_HISTORY = 1, START_TAYLOR = 2, START_TAYLOR_TOP = 3, START_COPY = 4

  ! The kinds of a moment of a block, by which the placement of a
  ! condition chooses its row (placed_order): a moment of the history,
  ! the manifold's first instant as the block's own, a moment at which
  ! a relation of the family reads a component of the same moment, and
  ! any other
  integer, parameter :: MOMENT_HISTORY = 0, MOMENT_FIRST = 1, MOMENT_IMPLICIT = 2, MOMENT_EXPLICIT = 3

  !-------------------------------------------------------------------!
  ! Type that models the natural load of a block at one design: the
  ! block's instants and moments and the design it was formed at, and
  ! its loads in the law's rows (natural_load). The load reads the
  ! design and the block, never the state, so that the march of the
  ! block, its expansions and every sweep of its adjoint read one
  ! formation of it.
  !-------------------------------------------------------------------!

  type :: block_loads
     logical               :: formed = .false.
     integer               :: first = 0, last = 0, depth = 0, nm = 0
     integer , allocatable :: instant_moment(:)
     logical , allocatable :: implicit_moment(:)
     real(dp), allocatable :: design(:)
     type(projection)      :: load
  end type block_loads

  !-------------------------------------------------------------------!
  ! Type that models the state of a march of the discrete residual:
  ! the tuples at every instant and cell and the stages of every step,
  ! in every column of the expansion; the space rows; the solution's
  ! columns; and the adjoint's: the Lagrangian's differential at the
  ! nodes, the multipliers, and at the block in reverse the jets of the
  ! state along each expansion and the multipliers of each order.
  !
  ! The multipliers of every row of L_h, in every column of the
  ! expansion. The differential of the objective in the jet is the
  ! source in column zero; in the column of order o along an
  ! expansion, the derivatives along it of that differential and of
  ! the product of the multipliers with the equations' jacobian, the
  ! multiplier's own derivative of that order left out. In the column
  ! of the order o along the expansion d:
  !
  !      adjoint(f, c, k, :)       the o-th derivative along d of the
  !                                multiplier of equation f at cell c
  !                                and instant k
  !      reaction(c, e, :)         of the e-th face condition equation
  !                                at cell c
  !      gauge(k, g, :)            of the g-th time-factor condition
  !                                equation at instant k
  !      design_multiplier(i, :)   of the multiplier of the design
  !                                condition on the coordinate i,
  !                                kappa_i = -dJ/dnu_i, which is
  !                                -d^(o+1) J / (dnu_i dnu_d^o) there
  !-------------------------------------------------------------------!

  type, extends(march_state) :: chain_state
     ! the tuples at every instant and cell, and the stages of every
     ! step; the space rows
     real(dp)         , allocatable :: tuple(:,:,:,:), stages(:,:,:,:,:)
     type(stencil)    , allocatable :: rows_along(:,:)
     ! the solution's columns, and the quadrature node of each stage
     real(dp)         , allocatable :: value(:,:), jet(:,:,:)
     character(len=32), allocatable :: names(:)
     integer          , allocatable :: slot(:), stage_node(:,:,:)
     integer                        :: nm = 0
     ! whether the estimate gave the values at the stages, from which
     ! the forward march begins them in place of the values of each
     ! step's first instant
     logical                        :: stages_given = .false.
     ! the components of the tuple a predictor's solution was written to
     ! at the block about to be solved, from which its estimate begins
     ! (march_solution_prolonged); unallocated, none
     logical          , allocatable :: predicted_slots(:)
     ! the derivatives of the components written there by the
     ! predictor's components at the same instant or stage and cell, an
     ! entry a column: (stage, instant, cell, component written,
     ! predictor's component), stage zero at an instant, and its weight;
     ! the coarse space of the block (march_coarse_space)
     integer          , allocatable :: spanned_at(:,:)
     real(dp)         , allocatable :: spanned_weight(:)
     integer                        :: num_spanned = 0
     ! the Lagrangian's differential at the nodes
     real(dp)         , allocatable :: gradient(:,:,:), partial(:,:)
     ! in every column, the share of the objective and of each functional
     ! an inequality states in the differential of the union of smooth
     ! maxima each is a piece of, which the march of a join sets from the
     ! solutions of its parts (united); unallocated, the functionals of
     ! the part's own
     real(dp)         , allocatable :: objective_share(:), functional_share(:,:)
     ! the multipliers, and those the later blocks pass back
     real(dp)         , allocatable :: adjoint(:,:,:,:), incoming(:,:,:,:), reaction(:,:,:), gauge(:,:,:)
     real(dp)         , allocatable :: design_multiplier(:,:)
     ! at the block in reverse: the jets of the state along each
     ! expansion and the multipliers of each order; the gauged unknowns
     real(dp)         , allocatable :: jets(:,:,:), mu(:,:,:)
     logical          , allocatable :: gauged(:)
     ! the natural load of each block, formed once at the design
     type(block_loads), allocatable :: loads(:)
  end type chain_state

  !-------------------------------------------------------------------!
  ! Type that models the discretization of a residual or of a
  ! Lagrangian: the equations of the whole manifold as one rule, the
  ! conditions on its parts, the points, and the derivative
  ! approximations along time (a chain of families) and along space (a
  ! derivative_approximation of an order: finite differences or finite
  ! volumes). Its bindings state its rows: the row of each condition on
  ! its face, the natural loads, the form of each law at a node and the
  ! measure of each row. It extends the minimand and leaves the march
  ! deferred.
  !
  ! Conditions on faces. A condition on a face at an instant is affine
  ! in the components of the parent unknowns' jets, with coefficient
  ! one on exactly one of them, the component it determines: u - g = 0,
  ! or lambda_t - u_t = 0. It becomes, at every cell of the instant,
  ! the prescribed row of that component, the affine relation in place
  ! of the component's own row. A condition on the time factor must be
  ! the integral over the region of one parent unknown: it becomes, at
  ! every moment, the prescribed row that the sum of the cell volumes
  ! times the unknown vanishes, in place of that unknown's own row at
  ! the first cell; projected on the cells, the sum of each coefficient
  ! times the integral of its basis function. Any other condition is
  ! refused.
  !
  !      u - g = 0 on the face at T      row of u at every cell of T:
  !                                      u(c, T) - g = 0
  !      integral of u over the region   row of u at the first cell:
  !        = 0, on the time factor       V_1 u_1 + V_2 u_2 + ... = 0
  !-------------------------------------------------------------------!

  type, abstract, extends(minimand) :: discretization

     type(discrete_manifold)                      :: points
     type(continuous_manifold)                    :: manifold
     type(expression)                             :: rule
     type(chain)                                  :: schemes
     logical                                      :: with_chain = .false.
     class(derivative_approximation), allocatable :: differences
     logical                                      :: with_differences = .false.
     type(stated_term)              , allocatable :: condition(:)
     ! the representation laws paired with a multiplier, whose
     ! multipliers the reverse sweep returns under their names
     type(stated_term)              , allocatable :: representation(:)
     type(continuous_field)         , allocatable :: objective
     logical                                      :: with_adjoint = .false.
     ! the name of the multiplier each equation of the physics is paired
     ! with, in the order of the equations; blank where unpaired
     character(len=32)              , allocatable :: adjoint_names(:)
     ! The law projected on the cells, for a method that tests it
     ! against a basis: its flux form as a Lagrangian, each multiplier
     ! of which tests the equation tested(1, m) with the basis's
     ! derivative tested(2, m), and the elements of the region; the
     ! rule is then the layout of the coefficients a node stores
     type(expression)               , allocatable :: flux
     integer                        , allocatable :: tested(:,:)
     type(element_quadrature)       , allocatable :: elements
     ! The laws that read no component of top degree along time, whose
     ! rows the initial data take at the manifold's first instant
     logical                        , allocatable :: data_rows(:)
     ! At the points of a method without elements, for each unknown of
     ! time alone the unknown whose integral over the region is its
     ! equation, zero for the others (gauge_rows_of)
     integer                        , allocatable :: integrated(:)
     ! For each unknown whether it is of time alone and its equation the
     ! integral of an unknown over the region, the reaction of a gauge,
     ! with elements or without: its row at the first point of each
     ! moment reads every point (reaction_rows)
     logical                        , allocatable :: gauge_reaction(:)
     ! The laws of the rules, the stationarities of each rule's
     ! Lagrangian in its multipliers, formed once for every block: of
     ! the rule, or projected, of the flux
     type(expression)               , allocatable :: rule_laws(:)
     ! the laws as one plan on the tuple of a point, their common
     ! arithmetic shared, formed with them for every block
     type(execution_plan)           , allocatable :: rule_execution
     type(execution_linearization)  , allocatable :: rule_linearization
     type(llvm_backend)             , allocatable :: rule_backend
     type(accumulation_partition)   , allocatable :: rule_partition
     ! each block after the first starts from the solution at the last
     ! instant before it (minimize, continued), extrapolated as start
     ! states for the unknowns of time alone and start_of_space for the
     ! fields of space (extrapolated)
     logical                                      :: continued      = .false.
     integer                                      :: start          = START_HISTORY
     integer                                      :: start_of_space = START_COPY
     ! The pin of the instants, t_k - t_k0 = 0, a condition on the
     ! design of the discrete image, the instants, which the rounds of
     ! a pool of families state on the solve of their base family; its
     ! multiplier named here: -(dJ/dt_k + mu . dR/dt_k) = -dJ_h/dt_k at
     ! each instant, and along an expansion its derivatives, as the
     ! multiplier of a condition on the design factor is -dJ/dnu;
     ! unallocated, no pin is stated
     character(len=32)              , allocatable :: instant_multiplier
     ! The chain of each unknown, the chain of the law in its row, where
     ! the laws are discretized by chains of their own; the blocks are
     ! then their common refinement. Unallocated, every unknown takes
     ! the family of the block.
     type(chain)                    , allocatable :: unknown_schemes(:)
     ! whether the laws are formed: a discrete Lagrangian whose laws
     ! leave an unknown they read without a law is formed in a sum
     logical                                      :: formed = .false.
     ! the laws of the physics and the unknowns they read: an arc from
     ! the f-th unknown to the i-th equation where the equation reads it
     type(bipartite_digraph)                      :: connectivity
     ! The parts of a join, each a discrete Lagrangian on the points of
     ! a manifold of its own, at the instants and on the chain of blocks
     ! of the others: block b of the join is the rows of every part's
     ! block b on one set of unknowns (joined_rows). Unallocated, the
     ! discretization is on the one manifold of its points.
     class(minimand)                , allocatable :: parts(:)
     ! The identity onto one member every image names alike, made once
     ! with the discretization: a sum or a mean along it is one sum over
     ! the images, of the multipliers, the columns above zero and the
     ! functionals over the nodes the images own
     type(one_to_one)                             :: over_images

   contains

     ! What an iteration on the design, on the instants or on the
     ! families reads of the image: its design and the laws on it, the
     ! blocks of its chain and the measures of its rows
     procedure :: seeks_design
     procedure, non_overridable :: free_design
     procedure :: constrained_design
     procedure :: pinned_coordinates
     procedure :: functional_laws
     procedure :: design_laws_at
     procedure :: elements_at_design
     procedure :: open_line
     procedure :: represented_measure
     procedure :: measure              => multiplier_measure
     procedure :: num_blocks           => march_blocks

     ! What the join and the march read of the image: the rows of its
     ! conditions on their faces, its natural loads, the forms of its
     ! laws at a node and the nodes of its quadrature
     procedure :: block_extent
     procedure :: cell_owners
     procedure :: divides_points
     procedure :: face_instant
     procedure :: face_row_moment
     procedure :: face_rows_of
     procedure :: natural_load
     procedure :: face_relation
     procedure :: space_face_placement
     procedure :: segment_rows_of
     procedure :: whole_line
     procedure :: instances_divided
     procedure :: fixed_rows_of
     procedure :: gauge_rows_of
     procedure :: time_alone_rows_of
     procedure :: quadrature_nodes
     procedure :: row_measure
     procedure :: coefficient_component
     procedure :: formed_components
     procedure :: points_shared
     procedure :: stored_order
     procedure :: placed_order
     procedure :: site_gradient
     procedure :: fixed_coefficient
     procedure :: condition_rows
     procedure :: datum_sites
     procedure :: projected_datum
     procedure, non_overridable :: block_quadrature

     ! The rows, their faces and their forms
     procedure, private :: check_representations
     procedure, private :: reads_normal
     procedure, private :: space_face_relation
     procedure, private :: condition_relation
     procedure, private :: face_field
     procedure, private :: instant_measure
     procedure, private :: leaf_axes
     procedure, private :: leaf_time_order
     procedure, private :: points_on_face
     procedure, private :: points_on
     procedure, private :: face_order
     procedure, private :: projected_nodes
     procedure, private :: site_jet
     procedure, private :: natural_condition
  end type discretization

contains

  !===================================================================!
  ! Checks the representation laws stated, each column of defined the
  ! field, the order and the coordinate of the jet component one law
  ! defines. Along a coordinate with laws stated, every component the
  ! rule stores along it, of order one to its degree, is defined
  ! exactly once, and the coordinate has its concretion: the chain of
  ! families along time, a derivative approximation along space. The
  ! rows stay those the concretion builds.
  !
  !      u of degree 2 along t   laws   D_t u - u_(1),  D_t u_(1) - u_(2)
  !                              each of u_(1) and u_(2) defined once
  !
  ! Invalid input: a component defined twice or not at all, or a law
  ! along a coordinate without its concretion.
  !===================================================================!

  subroutine check_representations(this, defined, with_chain, with_differences)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: defined(:,:)
    logical                   , intent(in) :: with_chain, with_differences

    integer            :: c, f, o, top, times
    logical            :: along_time
    character(len=250) :: message

    do c = 1, this % rule % num_coordinates()
       if (.not. any(defined(3, :) == c)) cycle
       along_time = this % manifold % with_time .and. c == 1
       if ((along_time .and. .not. with_chain) .or. (.not. along_time .and. .not. with_differences)) then
          write(message,'(a,i0)') 'operation_lagrangian: a representation law is stated along a coordinate &
               &that has no concretion; coordinate = ', c
          error stop trim(message)
       end if
       do f = 1, this % manifold % num_unknowns
          top = merge(this % rule % degree_of_field(f), this % rule % degree_along(c), along_time)
          do o = 1, top
             times = count(defined(1, :) == f .and. defined(2, :) == o .and. defined(3, :) == c)
             if (times /= 1) then
                write(message,'(a,i0,a,i0,a,i0,a,i0,a)') 'operation_lagrangian: along coordinate ', c, &
                     & ' the component of order ', o, ' of field ', f, ' is defined ', times, &
                     & ' times; a representation law defines each stored component once'
                error stop trim(message)
             end if
          end do
       end do
       if (count(defined(3, :) == c) /= sum([(merge(this % rule % degree_of_field(f), &
            & this % rule % degree_along(c), along_time), f = 1, this % manifold % num_unknowns)])) then
          write(message,'(a,i0)') 'operation_lagrangian: a representation law defines a component the rule &
               &does not store; coordinate = ', c
          error stop trim(message)
       end if
    end do

  end subroutine check_representations

  !===================================================================!
  ! Sets the discretization of the terms of a residual or of a
  ! Lagrangian. The terms on the whole manifold that are not
  ! representation laws state the physics. United into one term
  ! (united_terms), they give the rule, one equation per unknown in
  ! order. Every other term is a condition on a part of that manifold,
  ! paired in a Lagrangian, bare in a residual.
  !
  !      term on           of the form          becomes
  !      the whole         the physics          the rule, one equation
  !                                             per unknown, the terms
  !                                             in the order stated
  !      the whole         D^b u - u_(b)        a representation law
  !      a part            any other            a condition, paired or
  !                                             bare
  !
  ! The objective covers the points: the integral over the whole
  ! manifold, over the one factor of a manifold of time or of space
  ! alone, or over the face at an instant. A coordinate present without
  ! its approximation, or an approximation given for a coordinate
  ! absent, is invalid input.
  !
  ! Each law of the physics is discretized along time by the chain of
  ! its term, the chain of the unknown in whose row it is. Laws of one
  ! chain give the blocks that chain; laws of several give each unknown
  ! its chain and the blocks their common refinement (refinement).
  !===================================================================!

  subroutine discretized(image, stated, points, space, objective)

    class(discretization)          , intent(inout)        :: image
    type(stated_term)              , intent(in)           :: stated(:)
    type(discrete_manifold)        , intent(in)           :: points
    class(derivative_approximation), intent(in), optional :: space
    type(continuous_field)         , intent(in), optional :: objective

    type(stated_term)     , allocatable :: term(:)
    character(len=32)     , allocatable :: paired_with(:)
    integer                             :: k, j, i, f, whole_term, num_conditions, nf, highest, start_space
    integer               , allocatable :: defined(:,:), tails(:), heads(:), pin(:)
    logical               , allocatable :: representation(:), reads(:), read_by(:)
    logical                             :: covering, projected
    type(expression)                    :: form
    type(expression)      , allocatable :: forms(:)
    real(dp)                            :: given
    real(dp)              , allocatable :: slope(:)
    character(len=250)                  :: message
    type(chain)           , allocatable :: time
    integer               , allocatable :: of_term(:)
    character(len=:)      , allocatable :: caution

    ! the identity onto a member every image names alike, made by every
    ! image at this one point
    image % over_images = identity(1, everywhere=.true.)
    ! the terms of the physics united into one, at whole_term, each
    ! equation paired with the multiplier of its own term
    call united_terms(stated, term, whole_term, paired_with, of_term)
    ! the chain of each law of the physics, one chain where they agree
    if (any([(allocated(stated(of_term(i)) % time), i = 1, size(of_term))])) then
       if (.not. all([(allocated(stated(of_term(i)) % time), i = 1, size(of_term))])) then
          error stop 'operation_lagrangian: every law of the physics is discretized along time, or none'
       end if
       time = stated(of_term(1)) % time
       if (.not. all([(stated(of_term(i)) % time == time, i = 1, size(of_term))])) then
          image % unknown_schemes = [(stated(of_term(i)) % time, i = 1, size(of_term))]
          time = refinement(image % unknown_schemes)
       end if
    end if
    ! the other terms on the whole manifold: the representation laws,
    ! every equation of which defines a jet component
    allocate(representation(size(term)), source=.false.)
    allocate(defined(3, 0))
    num_conditions = 0
    do k = 1, size(term)
       associate (t => term(k))
         if (t % manifold % part == WHOLE) then
            representation(k) = t % represents()
            if (representation(k)) then
               do i = 1, size(t % equation)
                  defined = reshape([defined, represented_component(t % equation(i) % graph(1))], &
                       & [3, size(defined, 2) + 1])
               end do
            end if
         else
            num_conditions = num_conditions + 1
         end if
       end associate
    end do
    if (whole_term == 0) then
       error stop 'operation_lagrangian: no term states the equations on the whole manifold'
    end if

    associate (t => term(whole_term))
      if (.not. points % identity % matches(t % manifold % identity)) then
         error stop 'operation_lagrangian: the points discretize another manifold than the equations'' own'
      end if
      ! the unknowns of the state: those the laws read, numbered as the
      ! manifold declares them, the highest read the last. An unknown
      ! that no law reads, declared after them, is not the residual's:
      ! the Lagrangian's multiplier, or an unknown of another residual
      !
      !      declared   u  theta  lambda      read  u  theta  .
      !      state      u  theta              nf = 2
      !
      call read_unknowns(term, whole_term, reads, nf, objective)
      if (nf > size(reads)) then
         error stop 'operation_lagrangian: a law reads an unknown declared after the physics was formed; form &
              &the physics after every unknown the laws read'
      end if
      do f = 1, nf
         if (.not. reads(f)) then
            write(message,'(a)') 'operation_lagrangian: no law reads the unknown ' // &
                 & trim(t % manifold % unknown_name(f)) // ', declared before unknowns the laws read; declare it &
                 &after them'
            error stop trim(message)
         end if
      end do
      if (nf > 0 .and. nf < size(reads)) then
         if (t % manifold % unknown_name(nf) == t % manifold % unknown_name(nf + 1)) then
            error stop 'operation_lagrangian: the laws read some components of an unknown and not the others'
         end if
      end if
      do i = 1, size(paired_with)
         if (any(t % manifold % unknown_name(1:nf) == paired_with(i))) then
            error stop 'operation_lagrangian: a law reads the multiplier of the physics, an unknown of the &
                 &Lagrangian alone'
         end if
      end do
      if (size(t % equation) /= nf) then
         write(message,'(a,i0,a,i0)') 'operation_lagrangian: one equation is required per unknown of the &
              &residual; equations = ', size(t % equation), ', unknowns = ', nf
         error stop trim(message)
      end if
      ! the normal is of a face, read by a condition there
      do j = 1, nf
         form = t % equation(j) % graph(1)
         if (form % num_position_coordinates() >= t % manifold % normal_coordinate(1)) then
            error stop 'operation_lagrangian: a law reads the normal of a face; the normal is data of a condition on &
                 &the face'
         end if
      end do
      ! the laws and the unknowns they read, the pattern of the rows
      allocate(tails(0), heads(0))
      highest = 0
      do i = 1, nf
         read_by = spread(.false., 1, nf)
         call t % equation(i) % mark_reads(read_by, highest)
         tails = [tails, pack([(f, f = 1, nf)], read_by)]
         heads = [heads, spread(i, 1, count(read_by))]
      end do
      image % connectivity = bipartite_digraph(nf, nf, spread(SECOND_PART, 1, size(tails)), tails, &
           & spread(FIRST_PART, 1, size(heads)), heads)
      image % manifold = t % manifold
      image % manifold % num_unknowns = nf
      image % with_adjoint  = t % paired
      image % adjoint_names = paired_with
      ! the Lagrangian of the equations: its stationarity in the j-th
      ! multiplier is the j-th equation, the row of the j-th unknown,
      ! every derivative operator replaced by the jet components it
      ! denotes, here and nowhere else: the rule, the conditions and the
      ! objective are evaluated in their jet form. Under a projection on
      ! the cells the projection forms the rule from the equations as
      ! they are, the outer derivatives along space read as fluxes and
      ! never formed. The jet forms of the equations are formed once, for
      ! the rule and for the rows the initial data take (data_form)
      projected = .false.
      if (present(space)) projected = space % projects()
      if (.not. projected) then
         forms      = [(jet_form(t % equation(j) % graph(1)), j = 1, size(t % equation))]
         image % rule = paired(forms)
      end if
    end associate

    if (projected) call projected_form(image, term(whole_term), space, points, defined)
    call image % check_representations(defined, allocated(time), present(space))
    ! an unknown of time alone at the points of a method without
    ! elements, the reaction of a gauge: its equation is the integral
    ! of one unknown over the region, the sum over the cells of each
    ! volume times the unknown's value (gauge_rows_of)
    if (any(image % manifold % of_time_alone(1:nf)) .and. .not. allocated(image % elements)) then
       allocate(image % integrated(nf), source=0)
       do j = 1, nf
          if (.not. image % manifold % of_time_alone(j)) cycle
          associate (equation => term(whole_term) % equation(j))
            if (.not. (equation % is_integral() .and. equation % integrated_part == SPACE_FACTOR .and. &
                 & equation % is_unknown())) then
               error stop 'operation_lagrangian: at the points of a method without elements the equation of an &
                    &unknown of time alone is the integral of one unknown over the region'
            end if
            image % integrated(j) = equation % index(1)
          end associate
       end do
    end if
    allocate(image % gauge_reaction(nf), source=.false.)
    do j = 1, nf
       if (.not. image % manifold % of_time_alone(j)) cycle
       associate (equation => term(whole_term) % equation(j))
         image % gauge_reaction(j) = equation % is_integral() .and. equation % integrated_part == SPACE_FACTOR .and. &
              & equation % is_unknown()
       end associate
    end do
    if (allocated(time) .and. .not. allocated(image % elements)) then
       associate (t => term(whole_term))
         if (.not. allocated(forms)) forms = [(jet_form(t % equation(j) % graph(1)), j = 1, size(t % equation))]
       end associate
       call data_form(image, forms)
    end if
    if (allocated(image % elements)) then
       image % rule_laws = stationarities(image % flux)
    else
       image % rule_laws = stationarities(image % rule)
    end if
    image % rule_execution = shared_execution(image % rule_laws, &
         image % rule_linearization, image % rule_backend, image % rule_partition)
    image % representation = pack(term, representation .and. [(term(k) % paired, k = 1, size(term))])

    allocate(image % condition(num_conditions))
    j = 0
    do k = 1, size(term)
       if (k == whole_term .or. representation(k)) cycle
       j = j + 1
       image % condition(j) = term(k)
       do i = 1, size(image % condition(j) % equation)
          image % condition(j) % equation(i) = image % condition(j) % equation(i) % jet_form()
       end do
       if (.not. image % condition(j) % manifold % parent % matches(image % manifold % identity)) then
          error stop 'operation_lagrangian: a condition is stated on a part of another manifold'
       end if
       ! a condition on a face of the region takes the rows of the
       ! physics at the points nearest the face: the derivatives along
       ! space come from a closed approximation at every point
       if (image % condition(j) % manifold % is_space_face() .and. .not. present(space)) then
          error stop 'operation_lagrangian: a condition on a face of the region requires the derivatives along &
               &space approximated at every point, a derivative approximation'
       end if
       ! a face of the chart is a face of its patch, whose basis states
       ! the condition there: the method projects
       if (image % condition(j) % manifold % on_chart() .and. .not. allocated(image % elements)) then
          error stop 'operation_lagrangian: a condition on a face of the chart is stated by a method that &
               &projects, over the patch the chart maps'
       end if
       ! the normal of a face is read at the sites of its quadrature
       if (image % condition(j) % manifold % is_space_face() .and. .not. allocated(image % elements)) then
          do i = 1, size(image % condition(j) % equation)
             form = image % condition(j) % equation(i) % graph(1)
             if (form % num_position_coordinates() >= image % condition(j) % manifold % normal_coordinate(1)) then
                error stop 'operation_lagrangian: a condition that reads the normal of its face is stated through &
                     &the quadrature of the face, by a method that projects'
             end if
          end do
       end if
       ! where the points move with the design, a condition on a face of
       ! the region reads the values at its nodes, with data of time
       ! alone, whose rows do not move
       if (image % condition(j) % manifold % is_space_face() .and. allocated(image % elements)) then
          if (image % elements % moves()) then
             start_space = merge(FIRST_COORDINATE + 1, FIRST_COORDINATE, image % manifold % with_time)
             do i = 1, size(image % condition(j) % equation)
                form = image % condition(j) % equation(i) % graph(1)
                if (form % total_order_from(start_space) > 0 .or. form % num_position_coordinates() >= start_space) then
                   error stop 'operation_lagrangian: where the points move with the design, a condition on a face &
                        &of the region reads the values at its nodes, with data of time alone: the rates of its &
                        &derivatives and its data along space are not stated'
                end if
             end do
          end if
       end if
       ! an inequality on the design factor is a function of the design
       ! coordinates alone, or a functional of the state over the whole
       ! manifold, an integral or a smooth maximum; an equality on the
       ! design that reads the state is an integral of the state over the
       ! whole manifold in each of its equations, or a piece of the union
       ! of such integrals over the parts of a join, their sum
       if (image % condition(j) % constrains_design()) then
          do i = 1, size(image % condition(j) % equation)
             associate (equation => image % condition(j) % equation(i))
               form = equation % graph(1)
               if (.not. image % condition(j) % inequality .and. (.not. equation % is_integral() .or. &
                    & equation % weight > 0.0_dp)) then
                  error stop 'operation_lagrangian: an equality on the design reads the state through integrals &
                       &over the whole manifold in each of its equations, or the union of such integrals, or pins &
                       &design coordinates in each'
               end if
               if (equation % is_integral()) then
                  if (equation % integrated_part /= WHOLE .or. &
                       & .not. equation % integrated_over % matches(image % manifold % identity)) then
                     error stop 'operation_lagrangian: a law on a functional of the state is over the whole &
                          &manifold'
                  end if
               else if (form % reads_state()) then
                  error stop 'operation_lagrangian: an inequality on the design factor is a function of the design &
                       &coordinates alone, or a functional of the state over the manifold'
               end if
             end associate
          end do
       ! an equality on the design pins design coordinates at the values
       ! the manifold states: each equation nu_k - nu_k0 = 0, its slope
       ! the k-th unit vector
       else if (image % condition(j) % manifold % is_design_factor()) then
          do i = 1, size(image % condition(j) % equation)
             ! a law of the state or of a coordinate is no pin: it is a
             ! functional, the integral over the manifold
             form = image % condition(j) % equation(i) % graph(1)
             if (form % reads_state() .or. form % num_position_coordinates() > 0) then
                error stop 'operation_lagrangian: an equality on the design that reads the state or a coordinate &
                     &is a functional over the whole manifold: an integral, a sum of integrals over it, and &
                     &numbers times, plus or minus them'
             end if
             call design_condition(image % condition(j) % equation(i), points % expansion % values(), given, slope)
             if (abs(given) > 1.0e-12_dp * max(1.0_dp, maxval(abs(points % expansion % values())))) then
                error stop 'operation_lagrangian: an equality on the design is a design coordinate minus &
                     &the value the manifold states for it, nu_k - nu_k0'
             end if
             f = maxloc(abs(slope), dim=1)
             slope(f) = slope(f) - 1.0_dp
             if (any(abs(slope) > 1.0e-12_dp)) then
                error stop 'operation_lagrangian: an equality on the design is one design coordinate minus &
                     &its value, of slope one in that coordinate alone'
             end if
          end do
       end if
    end do

    ! the objective covers the points: the integral over the whole
    ! manifold, over the one factor of a manifold of time or of space
    ! alone, or over the face at an instant
    if (present(objective)) then
       covering = .false.
       select case (objective % integrated_part)
       case (WHOLE)
          covering = objective % integrated_over % matches(image % manifold % identity)
       case (TIME_FACE)
          covering = objective % integrated_parent % matches(image % manifold % identity)
       case (TIME_FACTOR)
          covering = objective % integrated_parent % matches(image % manifold % identity) &
               & .and. .not. image % manifold % with_space
       case (SPACE_FACTOR)
          covering = objective % integrated_parent % matches(image % manifold % identity) &
               & .and. .not. image % manifold % with_time
       end select
       if (.not. covering) then
          error stop 'operation_lagrangian: the objective is integrated over the whole manifold, over the &
               &one factor of a manifold of time or of space alone, or over the face at an instant; a &
               &factor of a product does not cover the points'
       end if
       if (.not. image % with_adjoint) then
          error stop 'operation_lagrangian: an objective requires the equations paired with a multiplier, &
               &the adjoint, whose equation is the stationarity of the Lagrangian in the state'
       end if
       image % objective = objective % jet_form()
       if (allocated(image % elements) .and. objective % integrated_part /= WHOLE) then
          error stop 'operation_lagrangian: under a projection on the cells the objective is integrated over the &
               &whole manifold, at the quadrature points of the cells'
       end if
    end if

    image % points = points
    ! instants that follow the design are pinned: the multipliers of the
    ! pins, -dJ_h/dt_k, times their rates add to the design's
    if (allocated(points % instant_design_rate) .and. .not. allocated(image % instant_multiplier)) then
       image % instant_multiplier = 'pin of the instants'
    end if
    ! each design coordinate is pinned once at most
    pin = image % pinned_coordinates()
    if (any([(count(pin == pin(i)) > 1, i = 1, size(pin))])) then
       error stop 'operation_lagrangian: a design coordinate is pinned by one equation at most'
    end if
    if (image % manifold % with_time .neqv. allocated(time)) then
       error stop 'operation_lagrangian: the derivatives along time are approximated by a chain of &
            &families, given exactly when the manifold has a time coordinate'
    end if
    if (image % manifold % with_space .neqv. present(space)) then
       error stop 'operation_lagrangian: the derivatives along space are approximated by a method of an &
            &order, finite differences or finite volumes, given exactly when the manifold has a region'
    end if
    if (allocated(time)) then
       image % schemes    = time
       image % with_chain = .true.
       ! what the march should know of its families, stated once here
       caution = time % caution()
       if (len(caution) > 0) then
          print '(a)', caution
          flush(output_unit)
       end if
       if (time % from(size(time % from)) > points % num_instants()) then
          error stop 'operation_lagrangian: a block of the chain begins after the last instant'
       end if
    end if
    if (present(space)) then
       allocate(image % differences, source=space)
       image % with_differences = .true.
    end if
    image % formed = .true.

  end subroutine discretized

  !===================================================================!
  ! Returns whether a design is to be found: a design coordinate that
  ! no pin fixes, or a law that constrains the design; of a join, a
  ! coordinate that a pin of no part fixes, or such a law of any part
  !===================================================================!

  logical function seeks_design(this) result(sought)

    class(discretization)     , intent(in) :: this

    logical, allocatable :: pinned(:)
    integer, allocatable :: pin(:)
    integer              :: p

    if (.not. allocated(this % parts)) then
       sought = this % free_design() .or. this % constrained_design()
       return
    end if
    sought = .false.
    do p = 1, size(this % parts)
       select type (part => this % parts(p))
       class is (discretization)
          if (part % manifold % with_design) then
             if (.not. allocated(pinned)) allocate(pinned(part % points % expansion % num_designs()), source=.false.)
             pin = part % pinned_coordinates()
             pinned(pin) = .true.
          end if
          sought = sought .or. part % constrained_design()
       end select
    end do
    if (allocated(pinned)) sought = sought .or. .not. all(pinned)

  end function seeks_design

  !===================================================================!
  ! Returns the inequalities on the design factor at the design the
  ! manifold states: c(i) the value of the i-th equation, a(i, :) its
  ! gradient in the design coordinates; none where no inequality is
  ! stated. A functional of the state is evaluated on the solution, its
  ! gradient the expansion's column of order one along each design
  ! coordinate, or, given, the m-th column of gradients, -kappa of its
  ! own reverse sweep.
  !===================================================================!

  subroutine design_laws_at(this, solution, c, a, gradients)

    class(discretization)     , intent(in)           :: this
    type(discrete_field)      , intent(in)           :: solution
    real(dp), allocatable     , intent(out)          :: c(:), a(:,:)
    real(dp)                  , intent(in), optional :: gradients(:,:)

    type(discrete_field)  :: functional
    real(dp), allocatable :: slope(:)
    real(dp)              :: given
    integer               :: j, i, m, d

    m = 0
    do j = 1, size(this % condition)
       if (this % condition(j) % constrains_design()) m = m + size(this % condition(j) % equation)
    end do
    allocate(c(m), a(m, this % points % expansion % num_designs()))
    m = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % constrains_design()) cycle
       do i = 1, size(this % condition(j) % equation)
          m = m + 1
          if (this % condition(j) % equation(i) % is_integral()) then
             functional = this % condition(j) % equation(i) % at(solution)
             c(m) = functional % value(1, 1)
             if (present(gradients)) then
                a(m, :) = gradients(:, m)
                cycle
             end if
             do d = 1, size(a, 2)
                a(m, d) = functional % value(1, 1 + this % points % expansion % column(d, 1))
             end do
             cycle
          end if
          call design_condition(this % condition(j) % equation(i), this % points % expansion % values(), given, slope)
          c(m)    = -given
          a(m, :) = slope
       end do
    end do

  end subroutine design_laws_at

  !===================================================================!
  ! Returns which of the inequalities, in the order stated, are on
  ! functionals of the state
  !===================================================================!

  function functional_laws(this) result(of_state)

    class(discretization)     , intent(in) :: this
    logical, allocatable                   :: of_state(:)

    integer :: j, i

    allocate(of_state(0))
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % constrains_design()) cycle
       of_state = [of_state, (this % condition(j) % equation(i) % is_integral(), &
            & i = 1, size(this % condition(j) % equation))]
    end do

  end function functional_laws

  !===================================================================!
  ! Returns whether a law constrains the design: an inequality, or an
  ! equality on functionals of the state
  !===================================================================!

  logical function constrained_design(this)

    class(discretization)     , intent(in) :: this

    integer :: j

    constrained_design = .false.
    do j = 1, size(this % condition)
       constrained_design = constrained_design .or. this % condition(j) % constrains_design()
    end do

  end function constrained_design

  !===================================================================!
  ! Returns whether the design is free: a design with a coordinate no
  ! pin fixes
  !===================================================================!

  logical function free_design(this)

    class(discretization)     , intent(in) :: this

    free_design = this % manifold % with_design
    if (free_design) free_design = size(this % pinned_coordinates()) < this % points % expansion % num_designs()

  end function free_design

  !===================================================================!
  ! Returns the coordinate each pin fixes, in the order of the
  ! equalities on the design and of their equations: pin(m) = k
  ! where the m-th equation is nu_k - nu_k0, its slope the k-th unit
  ! vector (design_condition)
  !===================================================================!

  function pinned_coordinates(this) result(pin)

    class(discretization)     , intent(in) :: this
    integer, allocatable                   :: pin(:)

    real(dp), allocatable :: slope(:)
    real(dp)              :: given
    integer               :: j, i

    allocate(pin(0))
    do j = 1, size(this % condition)
       if (this % condition(j) % constrains_design() .or. .not. this % condition(j) % manifold % is_design_factor()) &
            & cycle
       do i = 1, size(this % condition(j) % equation)
          call design_condition(this % condition(j) % equation(i), this % points % expansion % values(), given, slope)
          pin = [pin, maxloc(abs(slope), dim=1)]
       end do
    end do

  end function pinned_coordinates

  !===================================================================!
  ! Places the elements of a projection at the design the expansion
  ! states, where the points of the method move with the design. The
  ! method at design zero is moved to the design (at_design), and its
  ! elements are formed again to the same orders. Elements that do not
  ! move are left as they are.
  !===================================================================!

  subroutine elements_at_design(this)

    class(discretization), intent(inout) :: this

    class(derivative_approximation), allocatable :: moved
    integer                                      :: stated

    if (.not. allocated(this % elements)) return
    if (.not. this % elements % moves()) return
    stated = this % elements % stated
    moved  = this % differences % at_design(this % points % expansion % values())
    this % elements = moved % elements(this % points % cells, stated, this % elements % derivatives)
    this % elements % stated = stated

  end subroutine elements_at_design

  !===================================================================!
  ! Returns the count of the blocks: those of the chain, or the one
  ! system of the point manifold. This and the procedures after it are
  ! the minimand, what the minimization of the discrete Lagrangian
  ! reads of it (operation_minimization): the blocks, the blocks whose
  ! instants a block's history reads, and the facts its default
  ! minimizer is chosen from.
  !===================================================================!

  recursive integer function march_blocks(this)

    class(discretization)     , intent(in) :: this

    if (allocated(this % parts)) then
       march_blocks = this % parts(1) % num_blocks()
       return
    end if
    march_blocks = 1
    if (this % with_chain) march_blocks = this % schemes % num_blocks()

  end function march_blocks

  !===================================================================!
  ! Returns the quadrature nodes of a solution: the families' own rule
  ! for the integral of a functional over the manifold. Every point is
  ! a node (an instant at a cell) with the weight the multistep
  ! families' interpolatory rules over their steps give it, accumulated
  ! from every step whose rule reads the instant, the step times the
  ! weight over the unit step, and the cell's volume; every stage of a
  ! staged family's steps is a node with the tableau's weight times the
  ! step and the cell's volume, at the time the instant behind plus the
  ! abscissa times the step, its jet from the stages solved and their
  ! jets along the design; a point manifold's one point has weight one.
  !
  !      node                     weight                position
  !      point (k, c)             h w_j V_c, summed     x(k, c)
  !                               over the steps
  !                               whose rule reads k
  !      stage i of step into k   h b_i V_c             t_(k-1) + c_i h
  !      the one point            1
  !
  ! stage_node(k, i, c) is the node of stage i of the step into instant
  ! k at cell c, zero where there is none. With a density at the nodes,
  ! step_term(p) is the integral of the density over the step into the
  ! instant of point p, by that step's rule alone, at the cell of p.
  ! Where an expansion moves the instants, each weight's derivatives
  ! along it are stored; where the instants are pinned, each weight's
  ! derivatives in the instants it depends on.
  !===================================================================!

  subroutine quadrature_nodes(this, lb, tuple, stages, solution, stage_node, blocks, density, step_term)

    class(discretization)     , intent(in)            :: this
    type(lower_bounds)        , intent(in)            :: lb
    real(dp)                  , intent(in)            :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    type(discrete_field)      , intent(inout)         :: solution
    integer , allocatable     , intent(out)           :: stage_node(:,:,:)
    integer                   , intent(in), optional  :: blocks(2)
    real(dp)                  , intent(in), optional  :: density(:)
    real(dp), allocatable     , intent(out), optional :: step_term(:)

    type(derivative_terms), allocatable :: moved(:), moved_weight(:)
    type(derivative_terms)              :: product
    integer , allocatable               :: instant(:), cell_owner(:), step_end(:), weighed(:), stage_of(:)
    real(dp), allocatable               :: position(:), motion(:,:), column_values(:), measure(:), rate(:,:)
    integer                             :: stride, ncells, ninst, npts, nb, b, first, last, depth, n, smax, k, c, j, l
    integer                             :: nnodes, nn, nf, b1, b2, klo, khi, offset, d, o, order, node, a, m
    integer                             :: shares
    logical                             :: staged, moving, pinned
    real(dp)                            :: h

    ! an expansion that moves the instants moves the steps, and the
    ! weights the families' rules give the nodes with them
    order  = this % points % expansion % order
    moving = allocated(this % points % expansion % instants) .and. order > 0
    pinned = allocated(this % instant_multiplier)
    if ((moving .or. pinned) .and. allocated(this % elements)) then
       error stop 'operation_lagrangian: the instants are moved or pinned in a residual whose solution is not &
            &projected on the cells'
    end if
    if (allocated(this % elements)) then
       call this % projected_nodes(tuple, stages, solution, stage_node, density, step_term)
       return
    end if

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    npts   = this % points % num_points()

    ! the blocks whose nodes are formed: every block, or the range
    ! given, whose nodes are the points from the first instant of the
    ! window, lb % instant, to the range's last, the history instants
    ! before the range's own among them: a multistep rule weighs them,
    ! and they are nodes without a point, outside every face
    smax   = 1
    nnodes = npts
    offset = lb % node - 1
    nb     = 0
    b1     = 1
    b2     = 0
    klo    = 1
    khi    = ninst
    if (this % with_chain) then
       nb = this % schemes % num_blocks()
       b2 = nb
       if (present(blocks)) then
          b1 = blocks(1)
          b2 = blocks(2)
          call this % block_extent(b1, first, last, depth)
          klo = first + depth
          call this % block_extent(b2, first, last, depth)
          khi = last
          nnodes = (khi - lb % instant + 1) * ncells
          if (lb % node /= this % points % point_of(lb % instant, 1)) then
             error stop 'operation_lagrangian: the first node of a window is the first point of its first instant'
          end if
       end if
       do b = 1, nb
          smax = max(smax, this % schemes % scheme(b) % num_stages())
          if (b < b1 .or. b > b2) cycle
          call this % block_extent(b, first, last, depth)
          if (this % schemes % scheme(b) % marches_by_stages(this % rule % top_degree(nf) + 1)) then
             nnodes = nnodes + (last - first - max(1, depth) + 1) * this % schemes % scheme(b) % num_stages() * ncells
          end if
       end do
    end if
    allocate(stage_node(lb % stage:ubound(stages, 4), smax, ncells), source=0)
    if (allocated(solution % node_jet)) then
       deallocate(solution % node_jet, solution % node_weight, solution % node_position, solution % node_face_weight, &
            & solution % node_image)
    end if
    if (allocated(solution % node_weight_derivative)) deallocate(solution % node_weight_derivative)
    if (allocated(solution % node_instant)) deallocate(solution % node_instant, solution % node_instant_weight)
    if (allocated(solution % step_node)) then
       deallocate(solution % step_node, solution % step_group, solution % step_measure, solution % step_from, &
            & solution % step_to, solution % step_volume, solution % step_staged)
    end if
    allocate(solution % node_jet(stride, nnodes, this % points % expansion % num_columns()), source=0.0_dp)
    allocate(solution % node_weight(nnodes), source=0.0_dp)
    ! the instants pinned: each node's weight differentiated in the
    ! instants it depends on, two to begin with, more as they come
    if (pinned) then
       allocate(solution % node_instant(2, nnodes), source=0)
       allocate(solution % node_instant_weight(2, nnodes, 0:this % points % expansion % num_columns() - 1), &
            & source=0.0_dp)
       solution % pinned_instants = ninst
       allocate(column_values(0:this % points % expansion % num_columns() - 1))
    end if
    if (moving) allocate(solution % node_weight_derivative(nnodes, this % points % expansion % num_columns() - 1), &
         & source=0.0_dp)
    if (moving .or. pinned) then
       allocate(motion(ninst, max(1, this % points % expansion % num_expansions())))
       do d = 1, size(motion, 2)
          motion(:, d) = this % points % step_seeds(d)
       end do
       ! the time of each node as its instants' shares, for the
       ! functionals that read the time
       if (allocated(solution % node_time_instant)) deallocate(solution % node_time_instant, solution % node_time_share)
       allocate(solution % node_time_instant(2, nnodes), source=0)
       allocate(solution % node_time_share(2, nnodes), source=0.0_dp)
    end if
    allocate(solution % node_position(this % points % num_coordinates(), nnodes), source=0.0_dp)
    allocate(solution % node_face_weight(nnodes), source=0.0_dp)
    allocate(solution % node_image(nnodes), source=this_image())
    solution % nodes_divided = this % divides_points()
    solution % over_images   = this % over_images
    cell_owner = this % cell_owners()
    if (present(step_term)) allocate(step_term(npts), source=0.0_dp)

    ! the points as nodes, their jets those of the solution
    do k = lb % instant, khi
       do c = 1, ncells
          nn = this % points % point_of(k, c) - offset
          if (k >= klo) solution % node_face_weight(nn) = cell_volume(c)
          solution % node_image(nn)       = cell_owner(c)
          solution % node_position(:, nn) = this % points % position(nn + offset)
          solution % node_jet(:, nn, :) = tuple(:, c, k, :)
          if ((moving .or. pinned) .and. k >= 1) then
             solution % node_time_instant(:, nn) = [k, 0]
             solution % node_time_share(:, nn)   = [1.0_dp, 0.0_dp]
          end if
       end do
    end do

    if (.not. this % with_chain) then
       solution % node_weight = 1.0_dp
       return
    end if

    nn = (khi - lb % instant + 1) * ncells
    ! each step's share of each node's weight, recorded for the functionals
    ! over a window of time
    shares = 0
    allocate(solution % step_node(max(1, nnodes)), solution % step_group(max(1, nnodes)), &
         & solution % step_measure(max(1, nnodes)), solution % step_from(max(1, nnodes)), &
         & solution % step_to(max(1, nnodes)), solution % step_volume(max(1, nnodes)), &
         & solution % step_staged(max(1, nnodes)))
    do b = b1, b2
       call this % block_extent(b, first, last, depth)
       n      = last - first + 1
       staged = this % schemes % scheme(b) % marches_by_stages(this % rule % top_degree(nf) + 1)
       if (moving) then
          call this % block_quadrature(b, step_end, weighed, stage_of, measure, rate, motion)
       else
          call this % block_quadrature(b, step_end, weighed, stage_of, measure, rate)
       end if
       associate (scheme => this % schemes % scheme(b))
         do l = 1, size(measure)
            if (staged) then
               ! a node at each cell for each stage of the step
               h = this % points % step(step_end(l))
               do c = 1, ncells
                  nn = nn + 1
                  stage_node(step_end(l), stage_of(l), c) = nn + offset
                  solution % node_image(nn)   = cell_owner(c)
                  solution % node_weight(nn)  = measure(l) * cell_volume(c)
                  call share_recorded(nn, measure(l) * cell_volume(c), step_end(l), c, .true.)
                  ! the weight is linear in its step: one derivative
                  if (moving) solution % node_weight_derivative(nn, :) = rate(:, l) * cell_volume(c)
                  ! in the instants the step joins, plus and minus the
                  ! tableau's weight, along any expansion constant
                  if (pinned) then
                     column_values    = 0.0_dp
                     column_values(0) = scheme % stage_weight(stage_of(l)) * cell_volume(c)
                     call pin(nn, step_end(l), column_values)
                     call pin(nn, step_end(l) - 1, -column_values)
                  end if
                  position = this % points % position(this % points % point_of(step_end(l) - 1, c))
                  position(1) = position(1) + scheme % stage_abscissa(stage_of(l)) * h
                  solution % node_position(:, nn) = position
                  if (moving .or. pinned) then
                     solution % node_time_instant(:, nn) = [step_end(l) - 1, step_end(l)]
                     solution % node_time_share(:, nn)   = [1.0_dp - scheme % stage_abscissa(stage_of(l)), &
                          & scheme % stage_abscissa(stage_of(l))]
                  end if
                  solution % node_jet(:, nn, :) = stages(:, c, stage_of(l), step_end(l), :)
                  if (present(step_term)) step_term(this % points % point_of(step_end(l), c)) = &
                       & step_term(this % points % point_of(step_end(l), c)) + solution % node_weight(nn) * density(nn)
               end do
            else
               ! the point of each cell at the instant the rule weighs
               do c = 1, ncells
                  node = this % points % point_of(weighed(l), c) - offset
                  solution % node_weight(node) = solution % node_weight(node) + measure(l) * cell_volume(c)
                  call share_recorded(node, measure(l) * cell_volume(c), step_end(l), c, .false.)
                  if (moving) solution % node_weight_derivative(node, :) = solution % node_weight_derivative(node, :) &
                       & + rate(:, l) * cell_volume(c)
                  if (present(step_term)) step_term(this % points % point_of(step_end(l), c)) = &
                       & step_term(this % points % point_of(step_end(l), c)) + measure(l) * cell_volume(c) * density(node)
               end do
            end if
         end do
         ! in each instant the block's steps join, the step times the
         ! rule's weight along each expansion: the steps seeded with
         ! their derivatives along it, and on one direction more with
         ! their derivative in the instant
         if (pinned .and. .not. staged) then
            allocate(moved(n))
            do k = depth + 1, n
               do a = max(1, first - 1), last
                  do d = 1, size(motion, 2)
                     do m = 1, n
                        moved(m) = symmetric_terms(this % points % step(first + m - 1), &
                             & [(merge(motion(first + m - 1, d), 0.0_dp, o == 1), o = 1, order)], order + 1)
                        if (first + m - 1 < 2) cycle
                        call moved(m) % set_coefficient(2**order, merge(1.0_dp, 0.0_dp, first + m - 1 == a) &
                             & - merge(1.0_dp, 0.0_dp, first + m - 1 == a + 1))
                     end do
                     call scheme % step_quadrature(moved, k, moved_weight, instant=instant)
                     do j = 1, size(moved_weight)
                        product = moved(k) * moved_weight(j)
                        column_values = 0.0_dp
                        column_values(0) = coefficient(product, 2**order)
                        do o = 1, order
                           column_values(this % points % expansion % column(d, o)) = &
                                & coefficient(product, 2**o - 1 + 2**order)
                        end do
                        ! column zero once, with the first expansion
                        if (d > 1) column_values(0) = 0.0_dp
                        do c = 1, ncells
                           call pin(this % points % point_of(first + instant(j) - 1, c) - offset, a, &
                                & column_values * cell_volume(c))
                        end do
                     end do
                  end do
               end do
            end do
            deallocate(moved)
         end if
       end associate
    end do
    solution % step_node    = solution % step_node(1:shares)
    solution % step_group   = solution % step_group(1:shares)
    solution % step_measure = solution % step_measure(1:shares)
    solution % step_from    = solution % step_from(1:shares)
    solution % step_to      = solution % step_to(1:shares)
    solution % step_volume  = solution % step_volume(1:shares)
    solution % step_staged  = solution % step_staged(1:shares)
    ! the derivative of each node's time along each expansion that
    ! moves the instants, its time affine in them
    if (moving) then
       if (allocated(solution % node_time_rate)) deallocate(solution % node_time_rate)
       allocate(solution % node_time_rate(nnodes, this % points % expansion % num_expansions()), source=0.0_dp)
       do d = 1, size(solution % node_time_rate, 2)
          motion(:, 1) = this % points % expansion % instant_seed(d, ninst)
          do nn = 1, nnodes
             do l = 1, 2
                if (solution % node_time_instant(l, nn) < 1) cycle
                solution % node_time_rate(nn, d) = solution % node_time_rate(nn, d) &
                     & + solution % node_time_share(l, nn) * motion(solution % node_time_instant(l, nn), 1)
             end do
          end do
       end do
    end if

  contains

    !-----------------------------------------------------------------!
    ! Keeps the share of a step of a node's weight: the step into the
    ! instant given, at cell c, from its instant behind to it, its
    ! group the step and the cell numbered from the first instant of
    ! the nodes; the arrays doubled where full
    !-----------------------------------------------------------------!

    subroutine share_recorded(node, weight, into, c, by_stages)

      integer , intent(in) :: node, into, c
      real(dp), intent(in) :: weight
      logical , intent(in) :: by_stages

      real(dp), allocatable :: behind(:), ahead(:)

      if (shares == size(solution % step_node)) then
         solution % step_node    = [solution % step_node, solution % step_node]
         solution % step_group   = [solution % step_group, solution % step_group]
         solution % step_measure = [solution % step_measure, solution % step_measure]
         solution % step_from    = [solution % step_from, solution % step_from]
         solution % step_to      = [solution % step_to, solution % step_to]
         solution % step_volume  = [solution % step_volume, solution % step_volume]
         solution % step_staged  = [solution % step_staged, solution % step_staged]
      end if
      shares = shares + 1
      solution % step_node(shares)    = node
      solution % step_group(shares)   = (into - lb % instant) * ncells + c
      solution % step_measure(shares) = weight
      behind = this % points % position(this % points % point_of(into - 1, c))
      ahead  = this % points % position(this % points % point_of(into, c))
      solution % step_from(shares)    = behind(1)
      solution % step_to(shares)      = ahead(1)
      solution % step_volume(shares)  = cell_volume(c)
      solution % step_staged(shares)  = by_stages

    end subroutine share_recorded

    !-----------------------------------------------------------------!
    ! Returns the cell's volume, one without a region
    !-----------------------------------------------------------------!

    pure real(dp) function cell_volume(c)

      integer, intent(in) :: c

      cell_volume = 1.0_dp
      if (this % manifold % with_space) cell_volume = this % points % volume(c)

    end function cell_volume

    !-----------------------------------------------------------------!
    ! Adds the derivative of the node's weight in instant a, in every
    ! column: at the node's entry of the instant, or at a new one, the
    ! entries doubled where the node has none free
    !
    !      node_instant(:, node)          a_1   a_2   0   ...
    !      node_instant_weight(:, node)   the derivatives in each
    !-----------------------------------------------------------------!

    subroutine pin(node, a, derivative)

      integer , intent(in) :: node, a
      real(dp), intent(in) :: derivative(0:)

      integer , allocatable :: grown(:,:)
      real(dp), allocatable :: grown_weight(:,:,:)
      integer               :: l, lmax

      lmax = size(solution % node_instant, 1)
      l = findloc(solution % node_instant(:, node), a, dim=1)
      if (l == 0) l = findloc(solution % node_instant(:, node), 0, dim=1)
      if (l == 0) then
         allocate(grown(2 * lmax, size(solution % node_instant, 2)), source=0)
         allocate(grown_weight(2 * lmax, size(solution % node_instant, 2), 0:size(derivative) - 1), source=0.0_dp)
         grown(1:lmax, :)           = solution % node_instant
         grown_weight(1:lmax, :, :) = solution % node_instant_weight
         call move_alloc(grown, solution % node_instant)
         call move_alloc(grown_weight, solution % node_instant_weight)
         l = lmax + 1
      end if
      solution % node_instant(l, node) = a
      solution % node_instant_weight(l, node, :) = solution % node_instant_weight(l, node, :) + derivative

    end subroutine pin

  end subroutine quadrature_nodes

  !===================================================================!
  ! Returns the measure of the time factor at each instant, m(k, :) in
  ! every column of the expansion: the weight the families' rules give
  ! the rows of instant k. A multistep family's rule weighs the instant
  ! itself, summed over the steps whose rule reads it; a family that
  ! marches by stages weighs the stages of its step into the instant,
  ! which the instant's rows stand for. Without a chain an instant has
  ! weight one. Where an expansion moves the instants, the derivatives
  ! of each weight along it.
  !
  !      m(k) = h_k (b_1 + b_2 + ...)       the staged step into k
  !           + h_j w_j(k) + ...            each multistep step j whose
  !                                         rule reads k
  !===================================================================!

  function instant_measure(this) result(m)

    class(discretization), intent(in) :: this
    real(dp), allocatable             :: m(:,:)

    real(dp), allocatable :: motion(:,:), measure(:), rate(:,:)
    integer , allocatable :: step_end(:), weighed(:), stage_of(:)
    integer               :: ninst, b, d, l

    ninst = this % points % num_instants()
    allocate(m(ninst, 0:this % points % expansion % num_columns() - 1), source=0.0_dp)
    if (.not. this % with_chain) then
       m(:, 0) = 1.0_dp
       return
    end if

    ! the motion of the steps, where an expansion moves the instants
    if (allocated(this % points % expansion % instants) .and. this % points % expansion % order > 0) then
       allocate(motion(ninst, this % points % expansion % num_expansions()))
       do d = 1, size(motion, 2)
          motion(:, d) = this % points % step_seeds(d)
       end do
    end if

    ! each weight of each block's rule summed into the instant it weighs
    do b = 1, this % schemes % num_blocks()
       call this % block_quadrature(b, step_end, weighed, stage_of, measure, rate, motion)
       do l = 1, size(measure)
          m(weighed(l), 0) = m(weighed(l), 0) + measure(l)
          if (allocated(motion)) m(weighed(l), 1:) = m(weighed(l), 1:) + rate(:, l)
       end do
    end do

  end function instant_measure

  !===================================================================!
  ! Returns the quadrature in time of block b, an entry for each weight
  ! its family's rule gives: the instant whose step the weight is in,
  ! the instant it weighs and the stage there, zero for the instant
  ! itself, the weight, the step times the rule's, and its derivatives
  ! along the expansion in every column after the first, zero unless
  ! the motion of the steps along each expansion is given. A family
  ! that marches by stages weighs the stages of its step into the
  ! instant, which the instant's rows stand for, linear in the step; a
  ! multistep family weighs the instants its rule reads, the steps
  ! seeded with their derivatives along each expansion.
  !
  !      measure = h_k b_i          stage i of the step into k
  !      measure = h_k w_j(k)       instant j the step into k reads
  !===================================================================!

  subroutine block_quadrature(this, b, step_end, weighed, stage_of, measure, rate, motion)

    class(discretization), intent(in)           :: this
    integer              , intent(in)           :: b
    integer , allocatable, intent(out)          :: step_end(:), weighed(:), stage_of(:)
    real(dp), allocatable, intent(out)          :: measure(:), rate(:,:)
    real(dp)             , intent(in), optional :: motion(:,:)

    type(derivative_terms), allocatable :: dt(:), weight(:), moved(:), moved_weight(:)
    integer , allocatable               :: instant(:)
    integer                             :: first, last, depth, n, s, k, i, j, d, o, ncol, order
    real(dp)                            :: h

    call this % block_extent(b, first, last, depth)
    n     = last - first + 1
    ncol  = this % points % expansion % num_columns()
    order = this % points % expansion % order
    associate (scheme => this % schemes % scheme(b), expanded => this % points % expansion)
      if (scheme % marches_by_stages(this % rule % top_degree(this % manifold % num_unknowns) + 1)) then

         ! the stages of the step into first + k, linear in the step
         s        = scheme % num_stages()
         step_end = [((first + k, i = 1, s), k = max(1, depth), n - 1)]
         stage_of = [((i, i = 1, s), k = max(1, depth), n - 1)]
         weighed  = step_end
         measure  = [((this % points % step(first + k) * scheme % stage_weight(i), i = 1, s), k = max(1, depth), n - 1)]
         allocate(rate(ncol - 1, size(measure)), source=0.0_dp)
         if (present(motion)) then
            do j = 1, size(measure)
               do d = 1, size(motion, 2)
                  rate(expanded % column(d, 1), j) = motion(step_end(j), d) * scheme % stage_weight(stage_of(j))
               end do
            end do
         end if

      else

         ! the count of the weights of the steps' rules, the rule of the
         ! step into first + k - 1 one for each instant it reads
         allocate(dt(n))
         do j = 1, n
            dt(j) = derivative_terms(this % points % step(first + j - 1), 0)
         end do
         s = 0
         do k = depth + 1, n
            call scheme % step_quadrature(dt, k, weight, instant=instant)
            s = s + size(weight)
         end do
         allocate(step_end(s), weighed(s), stage_of(s), measure(s))
         allocate(rate(ncol - 1, s), source=0.0_dp)

         ! each weight at its place, and along each expansion its
         ! derivatives, the steps seeded with theirs
         s = 0
         do k = depth + 1, n
            call scheme % step_quadrature(dt, k, weight, instant=instant)
            h = this % points % step(first + k - 1)
            step_end(s + 1:s + size(weight)) = first + k - 1
            weighed(s + 1:s + size(weight))  = first + instant - 1
            stage_of(s + 1:s + size(weight)) = 0
            measure(s + 1:s + size(weight))  = [(h * value(weight(j)), j = 1, size(weight))]
            if (present(motion)) then
               allocate(moved(n))
               do d = 1, size(motion, 2)
                  do j = 1, n
                     moved(j) = symmetric_terms(this % points % step(first + j - 1), &
                          & [motion(first + j - 1, d), spread(0.0_dp, 1, order - 1)], order)
                  end do
                  call scheme % step_quadrature(moved, k, moved_weight, instant=instant)
                  do j = 1, size(moved_weight)
                     do o = 1, order
                        rate(expanded % column(d, o), s + j) = coefficient(moved(k) * moved_weight(j), 2**o - 1)
                     end do
                  end do
               end do
               deallocate(moved)
            end if
            s = s + size(weight)
         end do

      end if
    end associate

  end subroutine block_quadrature

  !===================================================================!
  ! Returns the measure of the rows of a law at instant k and cell c,
  ! m(k, c, :) in every column of the expansion: the product of the
  ! measure of the instant (instant_measure) where the law extends
  ! along time and of the cell's volume where it extends over the
  ! region, one along a factor it does not extend along. An instant the
  ! families' rules do not weigh is a point of time, its measure there
  ! a unit mass: a row there is a point evaluation, its multiplier a
  ! force concentrated at the instant.
  !
  !      the law on                 along_time   over_region
  !      the whole manifold         yes          yes
  !      the time factor, a face    yes          no
  !      of the region
  !      a face of time             no           yes
  !===================================================================!

  function row_measure(this, along_time, over_region) result(m)

    class(discretization), intent(in) :: this
    logical              , intent(in) :: along_time, over_region
    real(dp), allocatable             :: m(:,:,:)

    real(dp), allocatable :: instants(:,:)
    integer               :: ninst, ncells, k, c

    ninst  = this % points % num_instants()
    ncells = this % points % num_cells()
    allocate(m(ninst, ncells, 0:this % points % expansion % num_columns() - 1), source=0.0_dp)
    m(:, :, 0) = 1.0_dp
    if (along_time) then
       allocate(instants(ninst, 0:this % points % expansion % num_columns() - 1))
       instants = this % instant_measure()
       do k = 1, ninst
          if (instants(k, 0) == 0.0_dp) cycle
          do c = 1, ncells
             m(k, c, :) = instants(k, :)
          end do
       end do
    end if
    if (over_region .and. this % manifold % with_space) then
       do c = 1, ncells
          m(:, c, :) = m(:, c, :) * this % points % volume(c)
       end do
    end if

  end function row_measure

  !===================================================================!
  ! Returns the measure of the rows of a representation law, m(k, c, :)
  ! as row_measure's: along its own coordinate its rows are relations
  ! over a step of the family or a segment of the open line, the
  ! integral over it, so that the coordinate adds no measure; on the
  ! open line the rows of the first instant are the closed ones.
  !
  !      along time                     the cell's volume
  !      along space, the open line     the instant's measure; at the
  !                                     first instant, times the cell's
  !      along space, otherwise         the instant's times the cell's
  !===================================================================!

  function represented_measure(this, law) result(m)

    class(discretization), intent(in) :: this
    integer              , intent(in) :: law(3)
    real(dp), allocatable             :: m(:,:,:)

    real(dp), allocatable :: closed(:,:,:)

    if (this % manifold % with_time .and. law(3) == FIRST_COORDINATE) then
       m = this % row_measure(.false., .true.)
    else if (this % open_line()) then
       m      = this % row_measure(.true., .false.)
       closed = this % row_measure(.true., .true.)
       m(1, :, :) = closed(1, :, :)
    else
       m = this % row_measure(.true., .true.)
    end if

  end function represented_measure

  !===================================================================!
  ! Returns the measure of the rows of the law whose multiplier is
  ! named, at every point, one component per equation: the weights of
  ! the discrete pairing, so that the integral of the multiplier over
  ! its law's manifold is the sum over the points of its measure times
  ! the multiplier, the work of the law's rows (multipliers_assembled).
  ! A law on the time factor or a face of the region, and its
  ! multiplier, are the same at every cell of an instant: its integral
  ! is the sum over the instants at one cell.
  !
  !      integral of lambda over M  =  m_1 lambda_1 + m_2 lambda_2 + ...
  !
  ! Invalid input: a name no multiplier of the discretization has.
  !===================================================================!

  function multiplier_measure(this, name) result(measured)

    class(discretization), intent(in) :: this
    character(len=*)     , intent(in) :: name
    type(discrete_field)              :: measured

    real(dp)         , allocatable :: m(:,:,:), value(:,:)
    character(len=32), allocatable :: names(:)
    integer :: ninst, ncells, j, f, k, c, law(3)

    ninst  = this % points % num_instants()
    ncells = this % points % num_cells()
    allocate(value(this % points % num_points(), 0))
    if (allocated(this % adjoint_names)) then
       if (any(this % adjoint_names == name)) then
          m = this % row_measure(.true., .true.)
          do f = 1, size(this % adjoint_names)
             if (this % adjoint_names(f) == name) call appended()
          end do
       end if
    end if
    do j = 1, size(this % condition)
       associate (term => this % condition(j))
         if (.not. term % paired .or. trim(term % multiplier % name) /= trim(name)) cycle
         if (term % manifold % is_time_factor() .or. term % manifold % is_space_face()) then
            m = this % row_measure(.true., .false.)
         else if (term % manifold % is_time_face()) then
            m = this % row_measure(.false., .true.)
         else
            m = this % row_measure(.false., .false.)
         end if
         do f = 1, size(term % equation)
            call appended()
         end do
       end associate
    end do
    do j = 1, size(this % representation)
       if (trim(this % representation(j) % multiplier % name) /= trim(name)) cycle
       do f = 1, size(this % representation(j) % equation)
          law = represented_component(this % representation(j) % equation(f) % graph(1))
          m   = this % represented_measure(law)
          call appended()
       end do
    end do
    if (allocated(this % instant_multiplier)) then
       if (trim(this % instant_multiplier) == trim(name)) then
          m = this % row_measure(.false., .false.)
          call appended()
       end if
    end if
    if (size(value, 2) == 0) error stop 'operation_lagrangian: the measure is of a multiplier the discretization names'
    allocate(names(size(value, 2)), source=name)
    measured = discrete_field(this % points, value, names)

  contains

    !-----------------------------------------------------------------!
    ! Appends the measure m(k, c) of one equation as a component
    !-----------------------------------------------------------------!

    subroutine appended()

      real(dp) :: column(this % points % num_points())

      do k = 1, ninst
         do c = 1, ncells
            column(this % points % point_of(k, c)) = m(k, c, lbound(m, 3))
         end do
      end do
      value = reshape([value, column], [size(column), size(value, 2) + 1])

    end subroutine appended

  end function multiplier_measure

  !===================================================================!
  ! Returns the instants of block b, its history among them: the
  ! instants first .. last, the first depth of them the history
  !
  !      first ... first + depth - 1 | first + depth ... last
  !      the history                 | from(b), the block's own
  !===================================================================!

  subroutine block_extent(this, b, first, last, depth)

    class(discretization)     , intent(in)  :: this
    integer                   , intent(in)  :: b
    integer                   , intent(out) :: first, last, depth

    integer      :: nb, nd, f
    type(family) :: scheme

    nb    = this % schemes % num_blocks()
    nd    = this % rule % top_degree(this % manifold % num_unknowns)
    first = this % schemes % from(b)
    last  = this % points % num_instants()
    if (b < nb) last = this % schemes % from(b + 1) - 1
    depth = 0
    if (b > 1) depth = this % schemes % scheme(b) % history_depth(nd)
    ! the deepest history of the families of the unknowns
    if (b > 1 .and. allocated(this % unknown_schemes)) then
       do f = 1, size(this % unknown_schemes)
          scheme = this % unknown_schemes(f) % family_at(first)
          depth  = max(depth, scheme % history_depth(nd))
          ! an unknown traced at the stages of the block reads the instants of its order
          if (this % schemes % scheme(b) % marches_by_stages(nd + 1) .and. .not. scheme % marches_by_stages(nd + 1)) &
               & depth = max(depth, scheme % accuracy())
       end do
    end if
    first = first - depth

  end subroutine block_extent

  !===================================================================!
  ! Returns the owner of every cell: image 1 of everything on one
  ! image; over several, the partitioner's breadth-first rule on the
  ! mesh, each part connected. The points of a block, moment outer and
  ! cell inner, are owned by their cell's image, and every loop of the
  ! sensitivity work over the points (the sources of the expansions,
  ! the adjoint's, the design products, the functional over its nodes)
  ! runs over the owned points alone and sums its result over the
  ! images once.
  !===================================================================!

  function cell_owners(this) result(cell_owner)

    class(discretization)     , intent(in) :: this
    integer, allocatable                   :: cell_owner(:)

    type(breadth_first_partitioner) :: cut

    ! without a region nothing is shared: every image owns every cell
    ! of its own, and no sum over the images is taken
    allocate(cell_owner(this % points % num_cells()), source=this_image())
    if (.not. this % divides_points()) return
    cut = breadth_first_partitioner(num_images())
    call cut % assign_owners(this % points % cells, cell_owner)

  end function cell_owners

  !===================================================================!
  ! Returns whether the points are divided among the images: over
  ! several images, on a manifold with a region, whose cells the
  ! partitioner divides. Each image then forms the terms of its own
  ! points, and every image sums each sum over the images. Without a
  ! region every image owns every point, and an image may form a sum
  ! alone, as each image of a wavefront forms its own order: no sum is
  ! taken over the images.
  !
  !      a region, two images     cells' images  1 1 1 2 2 2   divided
  !      time alone, two images   the point      on 1 and on 2
  !===================================================================!

  logical function divides_points(this)

    class(discretization)     , intent(in) :: this

    divides_points = num_images() > 1 .and. this % manifold % with_space

  end function divides_points

  !===================================================================!
  ! Sets the projected form of the physics on the cells, for a method
  ! that tests the law against a basis. Each equation is put in flux
  ! form, each group of its terms paired with a multiplier of its own
  ! and tested with the derivative of the basis the group names: the
  ! Lagrangian of the projection. The coefficients a node stores reach
  ! one order below the highest derivative along space that the flux
  ! form puts on the unknown or on the multiplier, and their layout
  ! becomes the rule's; the basis's jet reaches that highest order. The
  ! equation of an unknown of time alone is stated at the first point of
  ! each moment by two groups: its terms of time, tested at one site of
  ! the moment, and the integrand of its integral over the region,
  ! tested with the weight alone, so that it sums to the integral. The
  ! elements are those of the region at the design the manifold states,
  ! the points of a method that moves them placed there (at_design).
  ! Invalid input: a representation law along space, which the basis
  ! states; points that move with a design the manifold does not have,
  ! or with a design expanded above order zero.
  !
  !      equation --flux_form--> groups g --> lambda_g tested with
  !                                           D^(order(g)) of the basis
  !===================================================================!

  subroutine projected_form(image, physics, space, points, defined)

    class(discretization)          , intent(inout) :: image
    type(stated_term)              , intent(in)    :: physics
    class(derivative_approximation), intent(in)    :: space
    type(discrete_manifold)        , intent(in)    :: points
    integer                        , intent(in)    :: defined(:,:)

    ! how each group is tested: by the basis's derivative it names, with
    ! the weight alone, or at one site of each moment
    integer, parameter :: BY_BASIS = 0, BY_WEIGHT = 1, AT_ONE_SITE = 2

    class(derivative_approximation), allocatable :: moved
    type(expression), allocatable :: flux(:), groups(:)
    type(expression)              :: law
    integer, allocatable          :: index(:,:), group(:,:), axes(:), tested_by(:)
    integer                       :: first, last, j, g, m, top, n

    first = merge(FIRST_COORDINATE + 1, FIRST_COORDINATE, image % manifold % with_time)
    last  = first + points % dimension - 1
    if (any(defined(3, :) >= first)) then
       error stop 'operation_lagrangian: under a projection on the cells the basis states the representation &
            &laws along space; none is stated'
    end if
    ! group(:, g) the law of the group g and the multi-index along the
    ! axes of the derivative of the multiplier that tests it
    allocate(group(1 + points % dimension, 0), groups(0), tested_by(0))
    allocate(axes(points % dimension))
    m   = 0
    top = 0
    do j = 1, size(physics % equation)
       associate (equation => physics % equation(j))
         if (image % manifold % of_time_alone(j)) then
            ! the equation of an unknown of time alone, without its flux
            ! form: its terms of time, and the integrand of its integral
            ! over the region
            axes = 0
            if (allocated(equation % integrand)) then
               call grouped(jet_form(equation % graph(1)), AT_ONE_SITE)
               call grouped(jet_form(equation % integrand(1)), BY_WEIGHT)
            else if (equation % is_integral() .and. equation % integrated_part == SPACE_FACTOR) then
               call grouped(jet_form(equation % graph(1)), BY_WEIGHT)
            else
               call grouped(jet_form(equation % graph(1)), AT_ONE_SITE)
            end if
         else
            if (allocated(equation % integrand)) then
               error stop 'operation_lagrangian: an integral over the region is a term of the equation of an &
                    &unknown of time alone'
            end if
            call flux_form(equation % graph(1), first, index, flux)
            do g = 1, size(flux)
               axes = 0
               n    = min(size(index, 1), last) - first + 1
               if (n > 0) axes(1:n) = index(first:first + n - 1, g)
               if (any(index(last + 1:, g) /= 0)) then
                  error stop 'operation_lagrangian: a flux is differentiated along a coordinate the region does not have'
               end if
               call grouped(flux(g), BY_BASIS)
            end do
         end if
       end associate
    end do
    ! the elements at the design the manifold states
    if (image % manifold % with_design) then
       moved = space % at_design(points % expansion % values())
    else
       allocate(moved, source=space)
    end if
    image % elements = moved % elements(points % cells, max(top - 1, 0), top)
    image % elements % stated = max(top - 1, 0)
    if (image % elements % moves()) then
       if (.not. image % manifold % with_design) then
          error stop 'operation_lagrangian: the points of the method move with the design; the manifold has none'
       end if
       if (points % expansion % order > 0) then
          error stop 'operation_lagrangian: where the points move with the design, the rates of the elements are &
               &stated to first order, and the design is expanded to order zero: expansion(order=0), the design &
               &iterated by the BFGS update'
       end if
    end if
    law = constant(0.0_dp)
    allocate(image % tested(2, m))
    do g = 1, m
       image % tested(1, g) = group(1, g)
       select case (tested_by(g))
       case (BY_WEIGHT)
          image % tested(2, g) = ubound(image % elements % test, 1) + 1
       case (AT_ONE_SITE)
          image % tested(2, g) = ubound(image % elements % test, 1) + 2
       case default
          image % tested(2, g) = 0
          if (any(group(2:, g) > 0)) image % tested(2, g) = image % elements % derivative_index(group(2:, g))
       end select
       law = law + multiplier(g) * groups(g)
    end do
    image % flux = law
    ! the layout of the coefficients the elements store, which the law
    ! determines to the order top - 1 and a basis smooth to that order
    ! across the cells stores as values alone
    image % rule = coefficient_form(law, first, last, image % elements % order, image % elements % total)

  contains

    ! appends the group of the term, of the equation j, its multiplier's
    ! derivative axes, tested as given
    subroutine grouped(term, by)
      type(expression), intent(in) :: term
      integer         , intent(in) :: by
      m         = m + 1
      groups    = [groups, term]
      tested_by = [tested_by, by]
      group     = reshape([group, j, axes], [1 + points % dimension, m])
      top       = max(top, sum(axes), term % total_order_from(first))
    end subroutine grouped

  end subroutine projected_form

  !===================================================================!
  ! Marks the laws whose rows the initial data take. At the manifold's
  ! first instant the initial data fix every component of a field below
  ! its top degree along time, so that a law that reads no component of
  ! top degree (a mechanism's condition on its positions, c, and on its
  ! velocities, Dc) reads only what the data fix: a datum on its own
  ! unknown takes its row there (block_rows), as the zero of the
  ! multipliers mu and nu that vanish on every compatible motion. The
  ! laws are given in their jet forms, one a law.
  !===================================================================!

  subroutine data_form(image, forms)

    class(discretization), intent(inout) :: image
    type(expression)     , intent(in)    :: forms(:)

    integer :: j, nf

    nf = image % manifold % num_unknowns
    allocate(image % data_rows(size(forms)))
    do j = 1, size(forms)
       image % data_rows(j) = .not. forms(j) % reads_top_degree(image % rule, nf)
    end do

  end subroutine data_form

  !===================================================================!
  ! Returns the component of a node's tuple storing the coefficient k
  ! of the field f at the order a along time: the value's own order for
  ! the coefficient zero, and otherwise the mixed component of the
  ! coefficient's multi-index along the axes. Without time the order a
  ! is zero.
  !===================================================================!

  pure integer function coefficient_component(this, f, k, a) result(at)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: f, k, a

    if (k == 0) then
       at = this % rule % offset_of_field(f) + a
       return
    end if
    if (this % manifold % with_time) then
       at = this % rule % indexed_at([a, this % elements % alpha(:, k + 1)], f)
    else
       at = this % rule % indexed_at(this % elements % alpha(:, k + 1), f)
    end if

  end function coefficient_component

  !===================================================================!
  ! Returns the multi-index of n axes of the order o along one axis
  !===================================================================!

  pure function single_axis(axis, o, n) result(index)

    integer, intent(in) :: axis, o, n
    integer             :: index(n)

    index = 0
    if (o > 0) index(axis) = o

  end function single_axis

  !===================================================================!
  ! Returns the multi-index along the axes of space of a condition's
  ! leaf (affine_part): with time its derivatives along the
  ! coordinates after the first, without time along every coordinate,
  ! the first the first axis
  !===================================================================!

  pure function leaf_axes(this, leaf) result(alpha)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: leaf(:)
    integer                                :: alpha(this % points % dimension)

    integer :: start, r

    start = merge(FIRST_COORDINATE + 1, FIRST_COORDINATE, this % manifold % with_time)
    alpha = 0
    select case (leaf(2))
    case (ALONG_SEVERAL)
       do r = 1, size(leaf) - 4
          if (leaf(4 + r) > 0) alpha(FIRST_COORDINATE + r - start + 1) = leaf(4 + r)
       end do
       if (.not. this % manifold % with_time) alpha(1) = leaf(4)
    case (FIRST_COORDINATE)
       if (.not. this % manifold % with_time) alpha(1) = leaf(3)
    case default
       if (leaf(3) > 0) alpha(leaf(2) - start + 1) = leaf(3)
       if (.not. this % manifold % with_time) alpha(1) = alpha(1) + leaf(4)
    end select

  end function leaf_axes

  !===================================================================!
  ! Returns the order along time of a condition's leaf (affine_part),
  ! zero without time
  !===================================================================!

  pure integer function leaf_time_order(this, leaf) result(order)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: leaf(:)

    order = 0
    if (.not. this % manifold % with_time) return
    if (leaf(2) == FIRST_COORDINATE) then
       order = leaf(3)
    else
       order = leaf(4)
    end if

  end function leaf_time_order

  !===================================================================!
  ! Returns the field and the order along time of a component of a
  ! node's tuple that stores no derivative along space: the condition
  ! on a time face reads and determines such components alone
  !===================================================================!

  pure subroutine stored_order(this, component, field, order)

    class(discretization)     , intent(in)  :: this
    integer                   , intent(in)  :: component
    integer                   , intent(out) :: field, order

    integer :: f

    field = 0
    order = 0
    do f = 1, this % manifold % num_unknowns
       if (component >= this % rule % offset_of_field(f) .and. &
            & component <= this % rule % offset_of_field(f) + this % rule % degree_of_field(f)) then
          field = f
          order = component - this % rule % offset_of_field(f)
       end if
    end do
    if (field == 0) then
       error stop 'operation_lagrangian: a condition on a time face reads the values of the unknowns and their &
            &derivatives along time'
    end if

  end subroutine stored_order

  !===================================================================!
  ! Returns the order along time of the component of the field f whose
  ! row the j-th condition takes at a moment of the kind given, the
  ! condition determining the component of order determined; -1 where
  ! it takes none. The placement of every condition: the face rows, the
  ! data's reactions, the expansion's side and the reverse sweep's
  ! partials of the data read it.
  !
  ! A row is named by the component it determines, and at each moment
  ! the family's relations determine the components below the one it
  ! leaves free, where the law is stated (law, the order of the law's
  ! row of f). A condition takes the row of the component it
  ! determines where nothing else determines it, and otherwise the
  ! free one it reaches:
  !
  !      moment          a datum (a time face)       a condition on a face of the region
  !      first instant   its component; projected,   projected, its component, in
  !                      where the first family      place of the datum's there;
  !                      states the law of f in      at the points, none
  !                      that row, the lowest order
  !                      of f no datum fixes
  !      implicit        its component               the law's, which it displaces
  !      explicit        its component               the law's where it is the
  !                                                  level that determines the free
  !                                                  component, none otherwise
  !      history         its component               none
  !
  ! A datum at another instant than the first, the two-point problem,
  ! takes its own component at the rows of the block's first instant
  ! (face_row_moment). Data on the rate and the acceleration of a field
  ! leave its value to its law: a body at rest in its frame and not
  ! accelerated there takes its equilibrium.
  !
  ! At an explicit moment the family's quadrature of the moments before
  ! determines every component below the free one, so a condition there
  ! is the level the physics states of that component, if it states
  ! one: a value u = g reads only what the family determines, and an
  ! acceleration u'' = g'' the free component. The family never
  ! restates a condition by its derivative along time; where the
  ! physics states no such level, the law keeps the row.
  !===================================================================!

  integer function placed_order(this, j, f, determined, kind, law) result(order)

    class(discretization), intent(in)           :: this
    integer              , intent(in)           :: j, f, determined, kind
    ! the order of the law's row of f at the moment, a condition on a
    ! face of the region's
    integer              , intent(in), optional :: law

    integer , allocatable :: columns(:)
    real(dp), allocatable :: slopes(:)
    logical , allocatable :: fixed(:)
    real(dp)              :: given
    integer               :: jj, i, row, rf, ro, k, degree

    order = -1
    associate (face => this % condition(j) % manifold)
      if (face % is_time_face()) then
         order = determined
         if (kind /= MOMENT_FIRST .or. .not. allocated(this % elements)) return
         if (this % face_instant(face % face_value) /= 1) return
         degree = this % rule % degree_of_field(f)
         if (determined /= this % schemes % scheme(1) % primary_degree(degree)) return
         ! the orders of f the data at the first instant fix
         allocate(fixed(0:degree), source=.false.)
         do jj = 1, size(this % condition)
            if (.not. this % condition(jj) % manifold % is_time_face()) cycle
            if (this % face_instant(this % condition(jj) % manifold % face_value) /= 1) cycle
            do i = 1, size(this % condition(jj) % equation)
               call this % face_relation(this % condition(jj) % equation(i), this % points % expansion % values(), &
                    & this % points % position(this % points % point_of(1, 1)), columns, slopes, given, row)
               call this % stored_order(row, rf, ro)
               if (rf == f) fixed(ro) = .true.
            end do
         end do
         do k = 0, degree
            if (fixed(k)) cycle
            order = k
            return
         end do
      else if (face % is_space_face()) then
         select case (kind)
         case (MOMENT_FIRST)
            if (allocated(this % elements)) order = determined
         case (MOMENT_IMPLICIT)
            order = law
         case (MOMENT_EXPLICIT)
            if (determined == law) order = law
         end select
      end if
    end associate

  end function placed_order

  !===================================================================!
  ! Returns the kind of the moment m of a block, of its first instant,
  ! its history and its implicit moments
  !===================================================================!

  pure integer function moment_kind(m, first, depth, instant_moment, implicit_moment) result(kind)

    integer, intent(in) :: m, first, depth, instant_moment(:)
    logical, intent(in) :: implicit_moment(:)

    if (any(instant_moment(1:depth) == m)) then
       kind = MOMENT_HISTORY
    else if (first == 1 .and. instant_moment(1) == m) then
       kind = merge(MOMENT_FIRST, MOMENT_HISTORY, depth == 0)
    else if (implicit_moment(m)) then
       kind = MOMENT_IMPLICIT
    else
       kind = MOMENT_EXPLICIT
    end if

  end function moment_kind

  !===================================================================!
  ! Returns how the tuple the flux form reads is formed at a quadrature
  ! point, for each of its components
  !
  !      formed(0, c)       the derivative of the basis: zero the
  !                         value, (a - 1) d + o the order o along the
  !                         axis a, d the basis's highest order
  !      formed(k + 1, c)   the component of a node's tuple that the
  !                         coefficient k contributes, of the same
  !                         field and the same order along time
  !===================================================================!

  subroutine formed_components(this, formed)

    class(discretization)     , intent(in)  :: this
    integer, allocatable      , intent(out) :: formed(:,:)

    integer, allocatable :: set(:,:)
    integer              :: f, a, c, cc, o, k, j, axis, first, n, nk

    nk    = this % elements % num_coefficients()
    n     = this % elements % dimension
    first = merge(FIRST_COORDINATE + 1, FIRST_COORDINATE, this % manifold % with_time)
    allocate(formed(0:nk, this % flux % num_components()), source=-1)
    do f = 1, this % manifold % num_unknowns
       ! along the first coordinate: the orders along time, or without
       ! time the orders along the first axis of space
       do a = 0, this % flux % degree_of_field(f)
          c = this % flux % offset_of_field(f) + a + 1
          if (this % manifold % with_time) then
             formed(0, c) = 0
             do k = 0, nk - 1
                formed(k + 1, c) = this % coefficient_component(f, k, a)
             end do
          else
             formed(0, c) = a
             do k = 0, nk - 1
                formed(k + 1, c) = this % coefficient_component(f, k, 0)
             end do
          end if
       end do
       do cc = FIRST_COORDINATE + 1, this % flux % num_coordinates()
          axis = cc - first + 1
          do a = 0, this % flux % mixed_degree(f)
             do o = 1, this % flux % degree_along(cc)
                if (this % manifold % with_time) then
                   c = this % flux % component_at(cc, o, f, a) + 1
                   formed(0, c) = this % elements % derivative_index(single_axis(axis, o, n))
                   do k = 0, nk - 1
                      formed(k + 1, c) = this % coefficient_component(f, k, a)
                   end do
                else
                   ! without time the mixed order is along the first
                   ! axis of space
                   c = this % flux % component_at(cc, o, f, a) + 1
                   formed(0, c) = this % elements % derivative_index(single_axis(axis, o, n) + single_axis(1, a, n))
                   do k = 0, nk - 1
                      formed(k + 1, c) = this % coefficient_component(f, k, 0)
                   end do
                end if
             end do
          end do
       end do
       ! along several coordinates of space, the basis's derivative of
       ! the same multi-index along the axes
       set = this % flux % cross_indices()
       do a = 0, this % flux % mixed_degree(f)
          do j = 1, size(set, 2)
             c = this % flux % indexed_at([a, set(:, j)], f) + 1
             if (this % manifold % with_time) then
                formed(0, c) = this % elements % derivative_index(set(:, j))
                do k = 0, nk - 1
                   formed(k + 1, c) = this % coefficient_component(f, k, a)
                end do
             else
                formed(0, c) = this % elements % derivative_index([a, set(:, j)])
                do k = 0, nk - 1
                   formed(k + 1, c) = this % coefficient_component(f, k, 0)
                end do
             end if
          end do
       end do
    end do
    if (any(formed(0, :) < 0)) then
       error stop 'operation_lagrangian: the law projected reads a derivative along space that the jet of the &
            &elements does not store'
    end if

  end subroutine formed_components

  !===================================================================!
  ! Returns the quadrature nodes of a projected solution: every site of
  ! the cells at every instant and at every stage of a staged family's
  ! steps, the sites the product of the elements and their quadrature
  ! points, the nodes at the instants the product of the instants and
  ! the sites, those at the stages after them; its weight the family's
  ! rule in time times the site's in
  ! space, its jet the one the tuples of the element's nodes form there
  ! by the basis, of the layout of a node's tuple. stage_node(k, i, s)
  ! is the node of stage i of the step into instant k at site s; a site
  ! is a node without a point. With a density at the nodes, step_term
  ! at the point of an element's first node at instant k is the
  ! integral of the density over the element and the step into k. Where
  ! the points of the elements move with the design, each node's
  ! weight moves as its site's, times the family's weight in time, and
  ! its position along space as its site's (node_weight_rate,
  ! node_position_rate).
  !
  !      node weight = (the family's weight in time)
  !                    x (the site's weight in space)
  !===================================================================!

  subroutine projected_nodes(this, tuple, stages, solution, stage_node, density, step_term)

    class(discretization)     , intent(in)            :: this
    real(dp)                  , intent(in)            :: tuple(:,:,:,0:), stages(:,:,:,:,0:)
    type(discrete_field)      , intent(inout)         :: solution
    integer , allocatable     , intent(out)           :: stage_node(:,:,:)
    real(dp)                  , intent(in), optional  :: density(:)
    real(dp), allocatable     , intent(out), optional :: step_term(:)

    integer , allocatable :: cell_owner(:), formed(:,:), step_end(:), weighed(:), stage_of(:)
    real(dp), allocatable :: position(:), measure(:), rate(:,:)
    type(product_graph)   :: sites, nodes
    integer :: stride, ninst, nsites, nq, nnodes, nn, nb, b, first, last, depth, smax, k, l, e, q, site, added
    logical :: staged
    real(dp) :: h

    call this % formed_components(formed)
    stride = this % flux % num_components()
    ninst  = this % points % num_instants()
    nq     = this % elements % num_quadrature_points()
    sites  = product_graph(stored_directed_graph(this % elements % num_cells(), tails=[integer ::], heads=[integer ::]), &
         & stored_directed_graph(nq, tails=[integer ::], heads=[integer ::]))
    nodes  = product_graph(stored_directed_graph(ninst, tails=[integer ::], heads=[integer ::]), sites)
    nsites = sites % num_vertices()
    smax   = 1
    nnodes = nodes % num_vertices()
    nb     = 0
    if (this % with_chain) nb = this % schemes % num_blocks()
    do b = 1, nb
       smax = max(smax, this % schemes % scheme(b) % num_stages())
       call this % block_extent(b, first, last, depth)
       if (this % schemes % scheme(b) % marches_by_stages(this % rule % top_degree(this % manifold % num_unknowns) + 1)) &
            & nnodes = nnodes + (last - first - max(1, depth) + 1) * this % schemes % scheme(b) % num_stages() * nsites
    end do
    allocate(stage_node(lbound(stages, 4):ubound(stages, 4), smax, nsites), source=0)
    if (allocated(solution % node_jet)) then
       deallocate(solution % node_jet, solution % node_weight, solution % node_position, solution % node_face_weight, &
            & solution % node_image)
    end if
    allocate(solution % node_jet(stride, nnodes, this % points % expansion % num_columns()), source=0.0_dp)
    allocate(solution % node_weight(nnodes), source=0.0_dp)
    allocate(solution % node_position(this % points % num_coordinates(), nnodes), source=0.0_dp)
    allocate(solution % node_face_weight(nnodes), source=0.0_dp)
    allocate(solution % node_image(nnodes), source=this_image())
    solution % nodes_divided = this % divides_points()
    solution % over_images   = this % over_images
    solution % node_rule = this % flux
    cell_owner = this % cell_owners()
    if (present(step_term)) allocate(step_term(this % points % num_points()), source=0.0_dp)
    if (allocated(solution % node_weight_rate)) deallocate(solution % node_weight_rate, solution % node_position_rate)
    if (this % elements % moves()) then
       allocate(solution % node_weight_rate(nnodes, size(this % elements % position_rate, 4)), source=0.0_dp)
       allocate(solution % node_position_rate(this % elements % dimension, nnodes, &
            & size(this % elements % position_rate, 4)), source=0.0_dp)
    end if

    ! the sites at every instant
    do k = 1, ninst
       do e = 1, this % elements % num_cells()
          do q = 1, nq
             site = sites % vertex_of(e, q)
             nn   = nodes % vertex_of(k, site)
             solution % node_image(nn) = cell_owner(this % elements % node(1, e))
             solution % node_face_weight(nn) = this % elements % weight(q, e)
             position = this % points % position(this % points % point_of(k, this % elements % node(1, e)))
             position(size(position) - this % elements % dimension + 1:) = this % elements % position(:, q, e)
             solution % node_position(:, nn) = position
             solution % node_jet(:, nn, :) = this % site_jet(formed, e, q, tuple(:, :, k, :))
             call with_rates(nn, e, q, 0.0_dp)
          end do
       end do
    end do
    if (.not. this % with_chain) then
       do k = 1, ninst
          do e = 1, this % elements % num_cells()
             do q = 1, nq
                solution % node_weight(nodes % vertex_of(k, sites % vertex_of(e, q))) = this % elements % weight(q, e)
                call with_rates(nodes % vertex_of(k, sites % vertex_of(e, q)), e, q, 1.0_dp)
             end do
          end do
       end do
       return
    end if

    ! the stage nodes are numbered after the instants' nodes, counted
    ! apart from nn, which a multistep block points at an existing node
    added = nodes % num_vertices()
    do b = 1, nb
       staged = this % schemes % scheme(b) % marches_by_stages(this % rule % top_degree(this % manifold % num_unknowns) + 1)
       call this % block_quadrature(b, step_end, weighed, stage_of, measure, rate)
       associate (scheme => this % schemes % scheme(b))
         do l = 1, size(measure)
            h = this % points % step(step_end(l))
            do e = 1, this % elements % num_cells()
               do q = 1, nq
                  site = sites % vertex_of(e, q)
                  if (staged) then
                     ! a node at the site for each stage of the step
                     added = added + 1
                     nn    = added
                     stage_node(step_end(l), stage_of(l), site) = nn
                     solution % node_image(nn)  = cell_owner(this % elements % node(1, e))
                     solution % node_weight(nn) = measure(l) * this % elements % weight(q, e)
                     call with_rates(nn, e, q, measure(l))
                     position = this % points % position(this % points % point_of(step_end(l) - 1, &
                          & this % elements % node(1, e)))
                     position(1) = position(1) + scheme % stage_abscissa(stage_of(l)) * h
                     position(size(position) - this % elements % dimension + 1:) = this % elements % position(:, q, e)
                     solution % node_position(:, nn) = position
                     solution % node_jet(:, nn, :) = this % site_jet(formed, e, q, stages(:, :, stage_of(l), step_end(l), :))
                  else
                     ! the node of the site at the instant the rule weighs
                     nn   = nodes % vertex_of(weighed(l), site)
                     solution % node_weight(nn) = solution % node_weight(nn) + measure(l) * this % elements % weight(q, e)
                     call with_rates(nn, e, q, measure(l))
                  end if
                  if (present(step_term)) step_term(this % points % point_of(step_end(l), this % elements % node(1, e))) &
                       & = step_term(this % points % point_of(step_end(l), this % elements % node(1, e))) &
                       & + measure(l) * this % elements % weight(q, e) * density(nn)
               end do
            end do
         end do
       end associate
    end do

  contains

    !-----------------------------------------------------------------!
    ! Sets the rates of node nn at the site q of cell e, where the
    ! points move with the design: its position along space the site's,
    ! and its weight's rate the site's times the family's weight in
    ! time, added to the rate before it
    !-----------------------------------------------------------------!

    subroutine with_rates(nn, e, q, in_time)

      integer , intent(in) :: nn, e, q
      real(dp), intent(in) :: in_time

      integer :: l

      if (.not. allocated(solution % node_weight_rate)) return
      solution % node_position_rate(:, nn, :) = this % elements % position_rate(:, q, e, :)
      do l = 1, size(solution % node_weight_rate, 2)
         solution % node_weight_rate(nn, l) = solution % node_weight_rate(nn, l) &
              & + in_time * this % elements % weight_rate(q, e, l)
      end do

    end subroutine with_rates

  end subroutine projected_nodes

  !===================================================================!
  ! Returns the jet at a quadrature point of the layout of the flux's
  ! tuple, in every column: each component (of a field, an order along
  ! time and an order along space) the sum over the element's nodes and
  ! their coefficients of the basis's derivative it names times the
  ! nodes' components of the same field and order along time, as
  ! formed_components lays them out
  !===================================================================!

  pure function site_jet(this, formed, e, q, tuples) result(jet)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: formed(0:,:), e, q
    real(dp)                  , intent(in) :: tuples(:,:,0:)
    real(dp)                               :: jet(size(formed, 2), 0:ubound(tuples, 3))

    integer :: c, i, k

    jet = 0.0_dp
    associate (el => this % elements)
      do c = 1, size(formed, 2)
         if (formed(0, c) < 0) cycle
         do i = 1, el % num_nodes()
            do k = 0, el % num_coefficients() - 1
               jet(c, :) = jet(c, :) + el % basis(formed(0, c), k, i, q, e) * tuples(formed(k + 1, c) + 1, el % node(i, e), :)
            end do
         end do
      end do
    end associate

  end function site_jet

  !===================================================================!
  ! Subtracts a differential at a quadrature point, returned to the
  ! nodes' rows at a moment of a block, from rhs: the transpose of
  ! site_jet
  !===================================================================!

  subroutine site_gradient(this, formed, site, g, blk, m, rhs)

    class(discretization)     , intent(in)    :: this
    integer                   , intent(in)    :: formed(0:,:), site, m
    real(dp)                  , intent(in)    :: g(:)
    type(chain_block)         , intent(in)    :: blk
    real(dp)                  , intent(inout) :: rhs(:)

    integer :: c, i, k, e, q, row

    associate (el => this % elements)
      e = (site - 1) / el % num_quadrature_points() + 1
      q = site - (e - 1) * el % num_quadrature_points()
      do c = 1, size(formed, 2)
         if (g(c) == 0.0_dp .or. formed(0, c) < 0) cycle
         do i = 1, el % num_nodes()
            do k = 0, el % num_coefficients() - 1
               row = blk % tuple_at(m, el % node(i, e)) + formed(k + 1, c) + 1
               rhs(row) = rhs(row) - el % basis(formed(0, c), k, i, q, e) * g(c)
            end do
         end do
      end do
    end associate

  end subroutine site_gradient

  !===================================================================!
  ! Returns the nodes whose rows equation i of condition j on a face of
  ! the region takes under a projection, row_node(n) for the n-th node
  ! on the face (points_on_face), the coefficient it fixes there and
  ! its field: the coefficient it determines at the node itself where
  ! the method's coefficients are the field's value and derivatives at
  ! its nodes; the value's, at the node the method names, where the
  ! method states the derivatives the condition reads through its basis
  ! (face_rows). A natural condition (natural_condition) takes no row,
  ! its data a load in the law's rows (natural_load): no node and the
  ! coefficient -1.
  !===================================================================!

  subroutine condition_rows(this, j, i, row_node, coefficient, field)

    class(discretization), intent(in)  :: this
    integer              , intent(in)  :: j, i
    integer, allocatable , intent(out) :: row_node(:)
    integer              , intent(out) :: coefficient, field

    integer , allocatable :: on_face(:), column_of(:), leaves(:,:), beta(:,:), alpha(:), nodes(:,:), axes(:)
    real(dp), allocatable :: slopes(:), position(:), through(:,:,:)
    real(dp)              :: given
    integer               :: c, b, nb, highest, along(2)

    coefficient = -1
    on_face     = this % points_on_face(j)
    position    = this % points % position(this % points % point_of(1, on_face(1)))
    call this % condition_relation(this % condition(j) % equation(i), this % points % expansion % values(), position, &
         & column_of, slopes, given, leaves)
    field = this % face_field(leaves)
    allocate(beta(this % points % dimension, size(column_of)))
    nb      = 0
    highest = 0
    do c = 1, size(column_of)
       alpha = this % leaf_axes(leaves(:, c))
       if (this % elements % coefficient_index(alpha) < 0) highest = max(highest, sum(alpha))
       if (any([(all(beta(:, b) == alpha), b = 1, nb)])) cycle
       nb          = nb + 1
       beta(:, nb) = alpha
    end do
    if (this % natural_condition(j, i)) then
       allocate(row_node(0))
       return
    end if
    call this % differences % face_rows(this % points % cells, on_face, highest, beta(:, 1:nb), row_node, nodes, &
         & through)
    if (allocated(row_node)) then
       coefficient = 0
       return
    end if
    call this % space_face_relation(this % condition(j) % equation(i), position, column_of, slopes, given, field, along, &
         & axes)
    coefficient = this % elements % coefficient_index(axes)
    row_node    = on_face

  end subroutine condition_rows

  !===================================================================!
  ! Returns the component of a node's tuple that equation i of
  ! condition j on a face of the region fixes under a projection at a
  ! moment of the kind given, its coefficient of its field at the
  ! order along time placed_order gives, the law's row that of the
  ! equations (equation_row less the field's offset); -1 where it
  ! fixes none
  !===================================================================!

  integer function fixed_coefficient(this, j, i, field, coefficient, equation_row, kind) result(component)

    class(discretization), intent(in) :: this
    integer              , intent(in) :: j, i, field, coefficient, equation_row(:), kind

    integer :: order

    component = -1
    if (coefficient < 0) return
    order = this % placed_order(j, field, this % face_order(j, i, field), kind, &
         & law=equation_row(field) - this % rule % offset_of_field(field))
    if (order >= 0) component = this % coefficient_component(field, coefficient, order)

  end function fixed_coefficient

  !===================================================================!
  ! Returns whether equation i of condition j, on a face of the region
  ! or an intersection of faces, is natural under a projection: it
  ! reads a derivative whose orders along the normals of its faces sum
  ! to more than the order of the coefficients the law determines, k
  ! or more for a law of the order 2k, the force of the law's fluxes
  ! there (natural_load). Any other condition states the field's
  ! traces, the derivatives of the orders below k along the normals
  ! and of any order along the faces: fixed in the rows of the
  ! coefficients a node stores, or read through the method's basis.
  !
  !      Kirchhoff's plate, k = 2:   u, u_x, u_y, u_xy on x = 1    traces
  !                                  M_xx, V_x on x = 1            forces
  !                                  2 M_xy at the corner (1, 1)   a force
  !
  ! On a face where a parameter of the chart takes a value the normal is
  ! along no axis, and a derivative of the order m along the axes reads
  ! the order m along it. A flux there is stated with the face's normal
  ! n (normal, operation_manifold), the force along it, sum over the
  ! axes a of n_a F_a, conjugate to the multiplier of a law of the
  ! second order: of plane stress on the inner circle of a ring,
  !
  !      s_xx n_x + s_xy n_y + p n_x,   s_xy n_x + s_yy n_y + p n_y.
  !
  ! A condition that reads the normal is natural on any face. Invalid
  ! input: a flux on a face of the chart that does not read the normal.
  ! Not stated: a condition that reads the normal and states a trace,
  ! the normal at the nodes of the face; one on an intersection of
  ! faces; and one of a law of an order above 2, whose force along a
  ! curved face reads the multiplier's derivatives along it.
  !===================================================================!

  logical function natural_condition(this, j, i) result(natural)

    class(discretization), intent(in) :: this
    integer              , intent(in) :: j, i

    integer , allocatable :: column_of(:), leaves(:,:), meet(:), alpha(:)
    real(dp), allocatable :: slopes(:), position(:)
    real(dp)              :: given
    integer               :: c, start
    logical               :: chart, along_normal

    chart = this % condition(j) % manifold % on_chart()
    start = merge(FIRST_COORDINATE + 1, FIRST_COORDINATE, this % manifold % with_time)
    meet  = [this % condition(j) % manifold % face_axis - start + 1]
    if (allocated(this % condition(j) % manifold % meets_axis)) then
       meet = [meet, this % condition(j) % manifold % meets_axis - start + 1]
    end if
    ! a condition that reads the normal, at a normal and parameters of
    ! the chart of ones, which no slope of the force cancels
    along_normal = this % reads_normal(j, i)
    position     = this % points % position(1)
    if (along_normal) then
       position = [position, spread(1.0_dp, 1, this % condition(j) % manifold % normal_coordinate(1) - 1 &
            & - size(position)), spread(1.0_dp, 1, 3)]
    end if
    call this % condition_relation(this % condition(j) % equation(i), this % points % expansion % values(), &
         & position, column_of, slopes, given, leaves)
    natural = .false.
    do c = 1, size(column_of)
       alpha = this % leaf_axes(leaves(:, c))
       if (chart .or. along_normal) then
          if (sum(alpha) > this % elements % stated) natural = .true.
       else
          if (sum(alpha(meet)) > this % elements % stated) natural = .true.
       end if
    end do
    if (along_normal) then
       if (allocated(this % condition(j) % manifold % meets_axis)) then
          error stop 'operation_lagrangian: a condition that reads the normal of its face states the force along &
               &it; on an intersection of faces the force is conjugate to the product of their normals, and the &
               &normal of an intersection is not stated'
       end if
       if (.not. natural) then
          error stop 'operation_lagrangian: a condition that reads the normal of its face states the force of a &
               &law''s fluxes along it; this one states a trace, which fixes the field at the nodes of the face, &
               &where the normal is not stated'
       end if
       if (this % elements % stated > 0) then
          error stop 'operation_lagrangian: a condition that reads the normal of its face states the force &
               &conjugate to the multiplier of a law of the second order; the force of a law of a higher order &
               &along a curved face reads the derivatives of the multiplier along the face, which are not stated'
       end if
    else if (natural .and. chart) then
       error stop 'operation_lagrangian: a flux on a face of the chart is along the face''s normal, which is along &
            &no axis there; state the force with the normal, n = face % normal()'
    end if

  end function natural_condition

  !===================================================================!
  ! Returns whether equation i of condition j reads the normal of its
  ! face, a coordinate from the face's normal_coordinate(1) on
  ! (operation_manifold)
  !===================================================================!

  logical function reads_normal(this, j, i)

    class(discretization), intent(in) :: this
    integer              , intent(in) :: j, i

    type(expression) :: form

    form         = this % condition(j) % equation(i) % graph(1)
    reads_normal = form % num_position_coordinates() >= this % condition(j) % manifold % normal_coordinate(1)

  end function reads_normal

  !===================================================================!
  ! Returns the order along time of the component the i-th equation of
  ! the j-th condition determines of its field f: the highest order
  ! along time at which it reads f, a derivative along time mixed with
  ! one along space counted; zero without time. A condition on a face
  ! of the region stated at its levels, the value, the rate and the
  ! acceleration, fixes one component at each.
  !===================================================================!

  integer function face_order(this, j, i, f) result(order)

    class(discretization), intent(in) :: this
    integer              , intent(in) :: j, i, f

    type(expression) :: form

    order = 0
    if (.not. this % manifold % with_time) return
    form  = this % condition(j) % equation(i) % graph(1)
    order = max(0, form % highest_order_read(f))

  end function face_order

  !===================================================================!
  ! Writes the m-th derivative along the design of the data of a
  ! condition on a time face, projected: at the row of each node's
  ! coefficient, the integral over the cells around the node of the
  ! coefficient's basis function times the derivative of the value the
  ! condition states, written into rhs at the row the condition
  ! occupies in the block
  !===================================================================!

  subroutine projected_datum(this, j, equation, instant, m, values, seed, blk, rhs)

    class(discretization)     , intent(in)    :: this
    integer                   , intent(in)    :: j
    type(continuous_field)    , intent(in)    :: equation
    integer                   , intent(in)    :: instant, m
    real(dp)                  , intent(in)    :: values(:), seed(:)
    type(chain_block)         , intent(in)    :: blk
    real(dp)                  , intent(inout) :: rhs(:)

    integer , allocatable :: columns(:)
    real(dp), allocatable :: slopes(:), position(:)
    real(dp)              :: given, stated
    integer               :: e, q, i0, k0, row, row_field, row_order, moment, r
    logical , allocatable :: written(:)

    moment = this % face_row_moment(instant, blk % first, blk % last, blk % depth, blk % instant_moment)
    allocate(written(size(rhs)), source=.false.)
    associate (el => this % elements)
      do e = 1, el % num_cells()
         do q = 1, el % num_quadrature_points()
            position = this % points % position(this % points % point_of(instant, el % node(1, e)))
            position(size(position) - el % dimension + 1:) = el % position(:, q, e)
            call this % face_relation(equation, values, position, columns, slopes, given, row)
            call this % stored_order(row, row_field, row_order)
            row_order = this % placed_order(j, row_field, row_order, moment_kind(moment, blk % first, blk % depth, &
                 & blk % instant_moment, blk % implicit_moment))
            stated = stated_derivative(equation, m, values, seed, position)
            do i0 = 1, el % num_nodes()
               do k0 = 0, el % num_coefficients() - 1
                  r = blk % tuple_at(moment, el % node(i0, e)) + this % coefficient_component(row_field, k0, row_order) + 1
                  if (.not. written(r)) rhs(r) = 0.0_dp
                  written(r) = .true.
                  rhs(r) = rhs(r) + el % test(0, k0, i0, q, e) * stated
               end do
            end do
         end do
      end do
    end associate

  end subroutine projected_datum

  !===================================================================!
  ! Returns the points on a face of the region: those whose coordinate
  ! along the face's axis is the face's value, to the rounding of the
  ! generated positions, and on an intersection of faces those on each.
  ! Where a parameter of the region's chart takes the value, the points
  ! of the patch's face there, by the method (chart_face). A face with
  ! no point on it is invalid input.
  !===================================================================!

  function points_on_face(this, j) result(on_face)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: j
    integer, allocatable                   :: on_face(:)

    on_face = this % points_on(this % condition(j) % manifold)

  end function points_on_face

  !===================================================================!
  ! Returns the points on a face of the region, a part of the
  ! manifold, as points_on_face for a condition's face
  !===================================================================!

  function points_on(this, face) result(on_face)

    class(discretization)     , intent(in) :: this
    type(continuous_manifold) , intent(in) :: face
    integer, allocatable                   :: on_face(:)

    integer , allocatable :: axes(:), chart(:)
    real(dp), allocatable :: values(:), distance(:)
    real(dp)              :: tolerance
    integer               :: ncells, d, axis, c, q, k

    ncells = this % points % num_cells()
    d      = this % points % dimension
    on_face = [(c, c = 1, ncells)]
    ! the face's axis, and on an intersection of faces those of each
    axes   = [face % face_axis]
    values = [face % face_value]
    if (allocated(face % meets_axis)) then
       axes   = [axes, face % meets_axis]
       values = [values, face % meets_value]
    end if
    do q = 1, size(axes)
       k = face % chart_parameter(axes(q))
       if (k > 0) then
          chart   = this % differences % chart_face(k, values(q), size(face % geometry % parameters))
          on_face = pack(on_face, [(any(chart == on_face(c)), c = 1, size(on_face))])
          cycle
       end if
       axis      = axes(q) - merge(1, 0, this % manifold % with_time)
       distance  = abs(this % points % centre(axis:d * ncells:d) - values(q))
       tolerance = 4.0_dp * epsilon(1.0_dp) * max(abs(values(q)), maxval(distance))
       on_face   = pack(on_face, distance(on_face) <= tolerance)
    end do
    if (size(on_face) == 0) then
       error stop 'operation_lagrangian: a condition on a face of the region requires a point on the face'
    end if

  end function points_on

  !===================================================================!
  ! Returns the points of this part of a join on the face across which
  ! its pullback f of a field of space meets the unknown it pulls back,
  ! here, and at each the point of the other part that lies there,
  ! there: the point of the same position, to the rounding of the
  ! generated positions; with met, whether the other part has a point
  ! at each point of the face, in place of stopping where it has not.
  ! Invalid input: a point of the face at no point of the other part.
  !===================================================================!

  subroutine points_shared(this, f, other, here, there, met)

    class(discretization)     , intent(in)            :: this
    integer                   , intent(in)            :: f
    class(discretization)     , intent(in)            :: other
    integer, allocatable      , intent(out)           :: here(:), there(:)
    logical                   , intent(out), optional :: met

    character(len=1), parameter :: names(4) = ['t', 'x', 'y', 'z']
    type(continuous_manifold) :: face
    real(dp), allocatable     :: distance(:)
    real(dp)                  :: tolerance
    integer                   :: d, j, c, k

    associate (m => this % manifold)
      k    = m % across_axis(f) + merge(0, 1, m % with_time)
      face = m % boundary(m % coordinate(names(k)), m % across_value(f))
    end associate
    here = this % points_on(face)
    d    = this % points % dimension
    if (other % points % dimension /= d) then
       error stop 'operation_lagrangian: a pullback across a face meets the points of a region of its dimension'
    end if
    tolerance = 4.0_dp * epsilon(1.0_dp) * max(maxval(abs(this % points % centre)), &
         & maxval(abs(other % points % centre)))
    allocate(there(size(here)), distance(other % points % num_cells()))
    do j = 1, size(here)
       c = here(j)
       do k = 1, size(distance)
          distance(k) = norm2(other % points % centre(d * (k - 1) + 1:d * k) - this % points % centre(d * (c - 1) &
               & + 1:d * c))
       end do
       there(j) = minloc(distance, 1)
       if (distance(there(j)) > tolerance) then
          if (present(met)) then
             met = .false.
             return
          end if
          error stop 'operation_lagrangian: a pullback across a face meets the other part at a point of its own &
               &at each point of the face'
       end if
    end do
    if (present(met)) met = .true.

  end subroutine points_shared

  !===================================================================!
  ! Appends the rows of the unknowns of time alone in a block. Such an
  ! unknown is stored at every point, its equation stated at the first
  ! point of each moment; at every other point the component the
  ! equation determines equals the one at the first point, and, under
  ! elements, every coefficient of the basis but the value is zero at
  ! every order, so that the basis forms the unknown itself at every
  ! quadrature point. Appended to the prescribed rows, none where the
  ! history or a face condition takes the row; added lists them.
  !
  !      point     1          2            3            ...
  !      row       equation   q_2 - q_1    q_3 - q_1
  !
  ! Each copy tied to the first point, where its equation is, a sweep
  ! of Gauss-Seidel gives every copy the first point's value; tied each
  ! to the point before, a sweep moved it one point, and on the vortex
  ! of 16 x 16 cells newton(gmres(gauss_seidel(4))) did not end its
  ! first step of the DIRK in two minutes, where tied to the first it
  ! takes one cycle of GMRES a step and the march 1.46 s.
  !===================================================================!

  subroutine time_alone_rows_of(this, depth, nm, instant_moment, graph, at, primary, fixed_rows, rows, columns, weights, &
       & constants, added)

    class(discretization)     , intent(in)    :: this
    integer                   , intent(in)    :: depth, nm, instant_moment(:), at(:), primary(:), fixed_rows(:)
    type(product_graph)       , intent(in)    :: graph
    integer , allocatable     , intent(inout) :: rows(:), columns(:)
    real(dp), allocatable     , intent(inout) :: weights(:), constants(:)
    integer , allocatable     , intent(out)   :: added(:)

    logical , allocatable :: taken(:)
    integer , allocatable :: r(:), c(:)
    real(dp), allocatable :: w(:)
    integer               :: ncells, nk, f, a, m, p, k, row, component, e, o

    ncells = this % points % num_cells()
    nk     = 1
    if (allocated(this % elements)) nk = this % elements % num_coefficients()
    allocate(taken(maxval(at) + this % rule % num_components()), source=.false.)
    taken(fixed_rows) = .true.
    taken(rows)       = .true.
    allocate(r(2 * nm * ncells * nk * (this % rule % top_degree(this % manifold % num_unknowns) + 1) &
         & * count(this % manifold % of_time_alone(1:this % manifold % num_unknowns))))
    allocate(c(size(r)), w(size(r)), added(size(r)))
    e = 0
    o = 0
    do f = 1, this % manifold % num_unknowns
       if (.not. this % manifold % of_time_alone(f)) cycle
       a = primary(f) - this % rule % offset_of_field(f)
       do m = 1, nm
          if (any(instant_moment(1:depth) == m)) cycle
          do p = 1, ncells
             ! the value's coefficient at the order the equation
             ! determines: the one at the point before
             component = this % coefficient_component(f, 0, a)
             row = at(graph % vertex_of(m, p)) + component + 1
             if (p > 1 .and. .not. taken(row)) then
                call add(row, row, 1.0_dp)
                call add(row, at(graph % vertex_of(m, 1)) + component + 1, -1.0_dp)
                o = o + 1
                added(o) = row
             end if
             ! every other coefficient zero, at every order
             do k = 1, nk - 1
                do a = 0, this % rule % degree_of_field(f)
                   row = at(graph % vertex_of(m, p)) + this % coefficient_component(f, k, a) + 1
                   if (taken(row)) cycle
                   call add(row, row, 1.0_dp)
                   o = o + 1
                   added(o) = row
                end do
             end do
             a = primary(f) - this % rule % offset_of_field(f)
          end do
       end do
    end do
    rows      = [rows, r(1:e)]
    columns   = [columns, c(1:e)]
    weights   = [weights, w(1:e)]
    constants = [constants, spread(0.0_dp, 1, e)]
    added     = added(1:o)

  contains

    !-----------------------------------------------------------------!
    ! Appends the entry (row, column, weight)
    !-----------------------------------------------------------------!

    subroutine add(row, column, weight)

      integer , intent(in) :: row, column
      real(dp), intent(in) :: weight

      e    = e + 1
      r(e) = row
      c(e) = column
      w(e) = weight

    end subroutine add

  end subroutine time_alone_rows_of

  !===================================================================!
  ! Returns the fixed rows of a block: every component at the history
  ! instants, from the tuples already solved
  !===================================================================!

  subroutine fixed_rows_of(this, first, last, depth, instant_moment, graph, at, lb, tuple, fixed_rows, fixed)

    class(discretization)     , intent(in)  :: this
    integer                   , intent(in)  :: first, last, depth, instant_moment(:), at(:)
    type(product_graph)       , intent(in)  :: graph
    type(lower_bounds)        , intent(in)  :: lb
    real(dp)                  , intent(in)  :: tuple(:,:,lb % instant:)
    integer , allocatable     , intent(out) :: fixed_rows(:)
    real(dp), allocatable     , intent(out) :: fixed(:)

    integer  :: stride, ncells, ninst, count, k, c, i, j, f, m, e, instant, comp, degree
    real(dp) :: given, slope

    stride = this % rule % num_components()
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()

    count = depth * ncells * stride
    allocate(fixed_rows(count), fixed(count))
    e = 0

    do k = 1, depth
       m = instant_moment(k)
       do c = 1, ncells
          do i = 1, stride
             e = e + 1
             fixed_rows(e) = at(graph % vertex_of(m, c)) + i
             fixed(e)      = tuple(i, c, first + k - 1)
          end do
       end do
    end do

  end subroutine fixed_rows_of

  !===================================================================!
  ! Returns the face rows of a block, each condition's affine relation
  ! in place of the row of the component it determines, with its value
  ! at zero state as the row's constant.
  !
  ! On a face of the time factor, the first or the last instant of the
  ! manifold when it is one of the block's own, at every cell: the row
  ! of the component read with coefficient one. A face at a history
  ! instant is fixed by the history already.
  !
  ! On a face of the region, at every moment of the block after its
  ! history but the manifold's first instant, where the initial data
  ! and the physics at every point determine the jet, and but the
  ! explicit moments, where the family's quadrature of the moments
  ! before, which satisfy the condition, determines the values. Each
  ! condition takes the row of the physics at one of the points nearest
  ! the face, so the physics is stated on the points away from it. A
  ! condition on the value takes the physics row at the face's own
  ! point. A condition on a space derivative takes the row of the
  ! difference relation of that derivative at the face's point, and the
  ! relation moves to the physics row of the next point: the same
  ! equations, each point's block keeping an entry on its own
  ! components. The condition is its affine relation in the components
  ! at the face's point, with its value at zero state as the constant.
  !
  !      points        face   1      2         3 ...
  !      u = g         row of the physics at 1
  !      u_x = g       row of the difference relation at 1, the
  !                    relation moved to the physics row at 2
  !
  ! Invalid input: a face with no point on it, or more conditions on a
  ! face than the region has points.
  !===================================================================!

  subroutine face_rows_of(this, first, last, depth, nm, instant_moment, graph, at, primary, positions, rows_along, &
       & implicit_moment, rows, columns, weights, constants)

    class(discretization)     , intent(in)  :: this
    integer                   , intent(in)  :: first, last, depth, nm, instant_moment(:), at(:), primary(:)
    type(product_graph)       , intent(in)  :: graph
    real(dp)                  , intent(in)  :: positions(:,:)
    type(stencil)             , intent(in)  :: rows_along(:,:)
    logical                   , intent(in)  :: implicit_moment(:)
    integer , allocatable     , intent(out) :: rows(:), columns(:)
    real(dp), allocatable     , intent(out) :: weights(:), constants(:)

    integer , allocatable :: column_of(:), target(:,:), row_point(:,:), row_offset(:), field(:), determined(:,:)
    integer , allocatable :: face_point(:)
    real(dp), allocatable :: slopes(:), w(:)
    real(dp)              :: given
    integer               :: ncells, j, i, m, k, e, row, space, f, along(2), bound, entries, instant, base, o, kp
    logical               :: acting
    logical, allocatable  :: taken(:), claimed(:)

    ! The first capacity of the entries, of the order of the entries: an
    ! equation on a time face enters at least a column at each cell,
    ! and one on a face of the region enters at each moment a moved
    ! row, the edges into the face's point and a column. A column for
    ! every component read, and the nodes and coefficients of a
    ! projected condition, enter more, and add doubles the capacity as
    ! the entries fill it. A capacity counted from every component a
    ! point stores and from the nodes and coefficients of an element
    ! squared exceeds the default integer where a point stores many
    ! components, as the points of a region store the unknowns of time
    ! alone copied at each point.
    ncells = this % points % num_cells()
    bound  = 0
    do j = 1, size(this % condition)
       associate (face => this % condition(j) % manifold, count => size(this % condition(j) % equation))
         if (face % is_time_face()) bound = bound + count * ncells
         if (face % is_space_face()) bound = bound + count * nm * (2 + ncells)
       end associate
    end do
    bound = max(bound, 1)
    allocate(rows(bound), columns(bound), weights(bound), constants(bound))
    entries = 0
    ! projected, the initial data are projected onto the functions that
    ! satisfy the conditions on the faces of the region: at the
    ! manifold's first instant each such condition takes the row of
    ! the coefficient it fixes in place of the projection's
    allocate(taken(maxval(at) + this % rule % num_components()), source=.false.)
    ! a node on several faces: the condition stated first takes its row
    allocate(claimed(size(taken)), source=.false.)
    if (allocated(this % elements) .and. first == 1 .and. depth == 0) call taken_at_first_instant()
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_face()) cycle
       instant = this % face_instant(this % condition(j) % manifold % face_value)
       if (instant < first + depth .or. instant > last) cycle
       m = this % face_row_moment(instant, first, last, depth, instant_moment)
       if (allocated(this % elements)) then
          do i = 1, size(this % condition(j) % equation)
             ! a condition on unknowns of time alone, at every point
             if (of_time_alone(this % condition(j) % equation(i))) then
                do k = 1, ncells
                   call this % face_relation(this % condition(j) % equation(i), this % points % expansion % values(), &
                        & this % points % position(this % points % point_of(instant, k)), column_of, slopes, given, row)
                   base = at(graph % vertex_of(instant_moment(instant - first + 1), k))
                   do e = 1, size(column_of)
                      call add(at(graph % vertex_of(m, k)) + row + 1, base + column_of(e) + 1, slopes(e), -given)
                   end do
                end do
                cycle
             end if
             call projected_condition(j, this % condition(j) % equation(i), instant, &
                  & instant_moment(instant - first + 1), m)
          end do
          cycle
       end if
       do i = 1, size(this % condition(j) % equation)
          do k = 1, ncells
             call this % face_relation(this % condition(j) % equation(i), this % points % expansion % values(), &
                  & this % points % position(this % points % point_of(instant, k)), column_of, slopes, given, row)
             ! the row at the moment the condition occupies, the columns at the face's
             base = at(graph % vertex_of(instant_moment(instant - first + 1), k))
             do e = 1, size(column_of)
                call add(at(graph % vertex_of(m, k)) + row + 1, base + column_of(e) + 1, slopes(e), -given)
             end do
          end do
       end do
    end do
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_space_face()) cycle
       if (allocated(this % elements)) then
          call coefficient_condition(j)
          cycle
       end if
       call this % space_face_placement(j, primary, face_point, target, row_point, row_offset, field, determined)
       do kp = 1, size(face_point)
       do i = 1, size(this % condition(j) % equation)
          if (row_point(i, kp) == 0) cycle
          do m = 1, nm
             ! the implicit moments of the block after its history, the
             ! first instant aside: at an explicit moment the family's
             ! quadrature of the moments before, which satisfy the
             ! condition, satisfies it too
             acting = this % placed_order(j, field(i), this % face_order(j, i, field(i)), moment_kind(m, first, depth, &
                  & instant_moment, implicit_moment), law=primary(field(i)) - this % rule % offset_of_field(field(i))) >= 0
             if (.not. acting) cycle
             call this % space_face_relation(this % condition(j) % equation(i), &
                  & positions(:, graph % vertex_of(m, face_point(kp))), column_of, slopes, given, f, along)
             row = at(graph % vertex_of(m, row_point(i, kp))) + row_offset(i) + 1
             if (determined(2, i) > 0 .and. target(i, kp) > 0) then
                ! the difference relation of the derivative at the face's
                ! point, moved to the physics row of the target point
                space = determined(1, i) - merge(1, 0, this % manifold % with_time)
                o     = determined(2, i)
                if (determined(1, i) == ALONG_SEVERAL) then
                   space = this % points % dimension + determined(2, i)
                   o     = 1
                end if
                associate (op => rows_along(space, o))
                  call op % weights % real_vector(w)
                  call add(at(graph % vertex_of(m, target(i, kp))) + primary(field(i)) + 1, row, 1.0_dp, 0.0_dp)
                  do e = 1, op % pattern % num_edges()
                     if (op % pattern % edge_head(e) /= face_point(kp)) cycle
                     call add(at(graph % vertex_of(m, target(i, kp))) + primary(field(i)) + 1, &
                          & at(graph % vertex_of(m, op % pattern % edge_tail(e))) + this % rule % offset_of_field(field(i)) &
                          & + 1, -w(e), 0.0_dp)
                  end do
                end associate
             end if
             do e = 1, size(column_of)
                call add(row, at(graph % vertex_of(m, face_point(kp))) + column_of(e) + 1, slopes(e), -given)
             end do
          end do
       end do
       end do
    end do
    rows      = rows(1:entries)
    columns   = columns(1:entries)
    weights   = weights(1:entries)
    constants = constants(1:entries)

  contains

    !-----------------------------------------------------------------!
    ! Appends the entry (row, column, weight) and the row's constant
    !-----------------------------------------------------------------!

    subroutine add(row, column, weight, constant)

      integer , intent(in) :: row, column
      real(dp), intent(in) :: weight, constant

      if (entries == size(rows)) call grow()
      entries            = entries + 1
      rows(entries)      = row
      columns(entries)   = column
      weights(entries)   = weight
      constants(entries) = constant

    end subroutine add

    !-----------------------------------------------------------------!
    ! Doubles the capacity of the entries, the entries added copied
    !-----------------------------------------------------------------!

    subroutine grow()

      integer , allocatable :: more_rows(:), more_columns(:)
      real(dp), allocatable :: more_weights(:), more_constants(:)
      integer               :: capacity

      capacity = 2 * size(rows)
      allocate(more_rows(capacity), more_columns(capacity), more_weights(capacity), more_constants(capacity))
      more_rows(1:entries)      = rows(1:entries)
      more_columns(1:entries)   = columns(1:entries)
      more_weights(1:entries)   = weights(1:entries)
      more_constants(1:entries) = constants(1:entries)
      call move_alloc(more_rows, rows)
      call move_alloc(more_columns, columns)
      call move_alloc(more_weights, weights)
      call move_alloc(more_constants, constants)

    end subroutine grow

    !-----------------------------------------------------------------!
    ! Returns whether a condition reads the unknowns of time alone and
    ! no other
    !-----------------------------------------------------------------!

    logical function of_time_alone(equation)

      type(continuous_field), intent(in) :: equation
      type(expression)                   :: form
      integer                            :: f

      form = equation % graph(1)
      of_time_alone = any(this % manifold % of_time_alone(1:this % manifold % num_unknowns))
      do f = 1, this % manifold % num_unknowns
         if (.not. this % manifold % of_time_alone(f) .and. form % highest_order_read(f) >= 0) of_time_alone = .false.
      end do

    end function of_time_alone

    !-----------------------------------------------------------------!
    ! A CONDITION ON A TIME FACE, PROJECTED: for every node and every
    ! coefficient, the integral over the cells around the node of the
    ! coefficient's basis function times the condition, in place of
    ! the row of that coefficient at the order along time the
    ! condition determines, at the manifold's first instant as
    ! placed_order places it; the condition's jet at each quadrature
    ! point formed by the basis from the coefficients at the face's
    ! instant. The constant of a row is the integral of the basis
    ! function times the condition at zero state, written on each of
    ! the row's entries. columns_at and rows_at offset the points of
    ! the moment of the columns and of the rows, the face's instant
    ! being the manifold's instant.
    !-----------------------------------------------------------------!

    subroutine projected_condition(j, equation, instant, columns_moment, rows_moment)

      integer               , intent(in) :: j
      type(continuous_field), intent(in) :: equation
      integer               , intent(in) :: instant, columns_moment, rows_moment

      real(dp), allocatable :: position(:), constant_of(:)
      integer               :: e, q, i0, k0, i, k, r, cr, row_field, row_order, column_field, column_order, start, row
      real(dp)              :: tau

      allocate(constant_of(maxval(at) + this % rule % num_components()), source=0.0_dp)
      start = entries
      associate (el => this % elements)
        do e = 1, el % num_cells()
           do q = 1, el % num_quadrature_points()
              position = this % points % position(this % points % point_of(instant, el % node(1, e)))
              position(size(position) - el % dimension + 1:) = el % position(:, q, e)
              call this % face_relation(equation, this % points % expansion % values(), position, column_of, &
                   & slopes, given, row)
              call this % stored_order(row, row_field, row_order)
              row_order = this % placed_order(j, row_field, row_order, &
                   & moment_kind(rows_moment, first, depth, instant_moment, implicit_moment))
              do i0 = 1, el % num_nodes()
                 do k0 = 0, el % num_coefficients() - 1
                    tau = el % test(0, k0, i0, q, e)
                    r   = at(graph % vertex_of(rows_moment, el % node(i0, e))) &
                         & + this % coefficient_component(row_field, k0, row_order) + 1
                    if (taken(r)) cycle
                    constant_of(r) = constant_of(r) - tau * given
                    do cr = 1, size(column_of)
                       call this % stored_order(column_of(cr), column_field, column_order)
                       do i = 1, el % num_nodes()
                          do k = 0, el % num_coefficients() - 1
                             call add(r, at(graph % vertex_of(columns_moment, el % node(i, e))) &
                                  & + this % coefficient_component(column_field, k, column_order) + 1, &
                                  & tau * slopes(cr) * el % basis(0, k, i, q, e), 0.0_dp)
                          end do
                       end do
                    end do
                 end do
              end do
           end do
        end do
      end associate
      do r = start + 1, entries
         constants(r) = constant_of(rows(r))
      end do

    end subroutine projected_condition

    !-----------------------------------------------------------------!
    ! A CONDITION ON A FACE OF THE REGION under a projection that
    ! states the field's traces fixes, at every node on the face, the
    ! coefficient it determines - the value, or a derivative along
    ! space the node stores - in the row placed_order gives it at each
    ! moment. A natural condition (natural_condition) states a force,
    ! which the projection satisfies through the terms of the
    ! integration by parts, a load in the law's rows (natural_load),
    ! and it is not stated as a row. A method whose coefficients are not
    ! the field's value and derivatives at its nodes states the
    ! derivatives the condition reads through its basis (face_rows): at
    ! each node on the face the condition is the sum of the
    ! coefficients of the nodes around it times the basis's derivatives
    ! there, in the row of the node the method names.
    !-----------------------------------------------------------------!

    subroutine coefficient_condition(j)

      integer, intent(in) :: j

      integer , allocatable :: on_face(:), leaves(:,:), read_as(:), time_order(:), row_node(:), nodes(:,:), axes(:)
      real(dp), allocatable :: through(:,:,:)
      integer               :: i, m, n, c, l, coefficient, start_space, kind, order, highest, vertex

      start_space = merge(FIRST_COORDINATE + 1, FIRST_COORDINATE, this % manifold % with_time)
      on_face = this % points_on_face(j)
      do i = 1, size(this % condition(j) % equation)
         ! a natural condition states a force, a load in the law's rows
         ! (natural_load), and takes no row of its own
         if (this % natural_condition(j, i)) cycle
         call read_through(j, i, on_face, read_as, time_order, highest, row_node, nodes, through)
         do m = 1, nm
            kind = moment_kind(m, first, depth, instant_moment, implicit_moment)
            if (kind == MOMENT_HISTORY) cycle
            do n = 1, size(on_face)
               if (allocated(row_node)) then
                  vertex = graph % vertex_of(m, on_face(n))
                  call this % condition_relation(this % condition(j) % equation(i), this % points % expansion % values(), &
                       & positions(:, vertex), column_of, slopes, given, leaves)
                  f     = this % face_field(leaves)
                  order = this % placed_order(j, f, this % face_order(j, i, f), kind, &
                       & law=primary(f) - this % rule % offset_of_field(f))
                  if (order < 0) cycle
                  row = at(graph % vertex_of(m, row_node(n))) + this % coefficient_component(f, 0, order) + 1
                  if (claimed(row)) cycle
                  claimed(row) = .true.
                  do c = 1, size(column_of)
                     do l = 1, size(nodes, 1)
                        call add(row, at(graph % vertex_of(m, nodes(l, n))) &
                             & + this % coefficient_component(leaves(1, c), 0, time_order(c)) + 1, &
                             & slopes(c) * through(read_as(c), l, n), -given)
                     end do
                  end do
                  cycle
               end if
               vertex = graph % vertex_of(m, on_face(n))
               call this % space_face_relation(this % condition(j) % equation(i), &
                    & positions(:, vertex), column_of, slopes, given, f, along, axes)
               coefficient = this % elements % coefficient_index(axes)
               if (coefficient < 0) then
                  error stop 'operation_lagrangian: under a projection on the cells a condition on the traces of a &
                       &field on a face fixes a coefficient the element stores, or reads a derivative through the &
                       &method''s basis, which this method does not state (face_rows)'
               end if
               order = this % placed_order(j, f, this % face_order(j, i, f), kind, &
                    & law=primary(f) - this % rule % offset_of_field(f))
               if (order < 0) cycle
               row = at(graph % vertex_of(m, on_face(n))) + this % coefficient_component(f, coefficient, order) + 1
               if (claimed(row)) cycle
               claimed(row) = .true.
               do c = 1, size(column_of)
                  call add(row, at(graph % vertex_of(m, on_face(n))) + column_of(c) + 1, slopes(c), -given)
               end do
            end do
         end do
      end do

    end subroutine coefficient_condition

    !-----------------------------------------------------------------!
    ! Returns, for the equation i of the condition j on a face of the
    ! region, the derivatives along space its components read, the
    ! column c reading the derivative read_as(c) of the field at the
    ! order time_order(c) along time, the highest order read, and the
    ! method's statement of them at the nodes on the face (face_rows):
    ! the row node of each, and the nodes and the weights of each
    ! derivative; unallocated where the method's coefficients are the
    ! field's value and derivatives at its nodes.
    !-----------------------------------------------------------------!

    subroutine read_through(j, i, on_face, read_as, time_order, highest, row_node, nodes, through)

      integer               , intent(in)  :: j, i, on_face(:)
      integer , allocatable , intent(out) :: read_as(:), time_order(:), row_node(:), nodes(:,:)
      integer               , intent(out) :: highest
      real(dp), allocatable , intent(out) :: through(:,:,:)

      integer, allocatable :: leaves(:,:), beta(:,:), alpha(:)
      integer              :: c, b, start_space, nb, vertex

      start_space = merge(FIRST_COORDINATE + 1, FIRST_COORDINATE, this % manifold % with_time)
      vertex = graph % vertex_of(1, on_face(1))
      call this % condition_relation(this % condition(j) % equation(i), this % points % expansion % values(), &
           & positions(:, vertex), column_of, slopes, given, leaves)
      allocate(beta(this % points % dimension, size(column_of)), read_as(size(column_of)), time_order(size(column_of)))
      allocate(alpha(this % points % dimension))
      nb      = 0
      highest = 0
      do c = 1, size(column_of)
         alpha = this % leaf_axes(leaves(:, c))
         time_order(c) = this % leaf_time_order(leaves(:, c))
         ! a derivative a node stores as a coefficient is fixed in its
         ! row; any other is read through the basis
         if (this % elements % coefficient_index(alpha) < 0) highest = max(highest, sum(alpha))
         read_as(c) = 0
         do b = 1, nb
            if (all(beta(:, b) == alpha)) read_as(c) = b
         end do
         if (read_as(c) == 0) then
            nb          = nb + 1
            beta(:, nb) = alpha
            read_as(c)  = nb
         end if
      end do
      call this % differences % face_rows(this % points % cells, on_face, highest, beta(:, 1:nb), row_node, nodes, &
           & through)

    end subroutine read_through

    !-----------------------------------------------------------------!
    ! The rows the conditions on the faces of the region take at the
    ! manifold's first instant: the row of each component they fix at
    ! the nodes on the faces.
    !-----------------------------------------------------------------!

    subroutine taken_at_first_instant()

      integer , allocatable :: on_face(:), read_as(:), time_order(:), row_node(:), nodes(:,:), leaves(:,:), axes(:)
      real(dp), allocatable :: through(:,:,:)
      integer               :: jj, ii, n, coefficient, start_space, m1, highest, node, vertex

      start_space = merge(FIRST_COORDINATE + 1, FIRST_COORDINATE, this % manifold % with_time)
      m1 = instant_moment(1)
      do jj = 1, size(this % condition)
         if (.not. this % condition(jj) % manifold % is_space_face()) cycle
         on_face = this % points_on_face(jj)
         do ii = 1, size(this % condition(jj) % equation)
            if (this % natural_condition(jj, ii)) cycle
            call read_through(jj, ii, on_face, read_as, time_order, highest, row_node, nodes, through)
            do n = 1, size(on_face)
               coefficient = 0
               node        = on_face(n)
               if (allocated(row_node)) then
                  vertex = graph % vertex_of(m1, on_face(n))
                  call this % condition_relation(this % condition(jj) % equation(ii), &
                       & this % points % expansion % values(), positions(:, vertex), &
                       & column_of, slopes, given, leaves)
                  f    = this % face_field(leaves)
                  node = row_node(n)
               else
                  vertex = graph % vertex_of(m1, on_face(n))
                  call this % space_face_relation(this % condition(jj) % equation(ii), &
                       & positions(:, vertex), column_of, slopes, given, f, along, axes)
                  coefficient = this % elements % coefficient_index(axes)
               end if
               taken(at(graph % vertex_of(m1, node)) + this % coefficient_component(f, coefficient, &
                    & this % placed_order(jj, f, this % face_order(jj, ii, f), MOMENT_FIRST, &
                    & law=primary(f) - this % rule % offset_of_field(f))) + 1) = .true.
            end do
         end do
      end do

    end subroutine taken_at_first_instant

  end subroutine face_rows_of

  !===================================================================!
  ! Returns the load of the natural conditions of a block projected on
  ! the cells. The law in flux form tests each flux G_g, differentiated
  ! by a multi-index alpha, with the derivative alpha of the
  ! multiplier, and drops the terms its integration by parts leaves on
  ! the faces. On the face normal to the axis a, integrated along the
  ! normal first, they are
  !
  !      sum over k < alpha_a of (-1)^k on the face of
  !          n_a d_a^k lambda d_a^(alpha_a - 1 - k) d^alpha' G
  !
  ! alpha' the group's derivatives along the other axes, with the
  ! law's own sign of the flux form. Summed over the groups of a law,
  ! the term of each k is the force the face exerts conjugate to the
  ! multiplier's derivative of the order k along the normal,
  !
  !      F_k = sum over g of (-1)^(k + |alpha|) d_a^(alpha_a - 1 - k) d^alpha' flux(g),
  !
  ! of Kirchhoff's plate on x = const, its groups M_xx tested by
  ! lambda_xx and 2 M_xy by lambda_xy, F_0 = M_xx,x + 2 M_xy,y the
  ! effective shear and F_1 = -M_xx the moment. A natural condition
  ! (natural_condition) states one of those forces, F_k = D; it is
  ! that term's work, its data D tested with d_a^k lambda, in the rows
  ! of the multiplier's coefficients at every moment after the history:
  !
  !      r(node i, coefficient c)  +=  n_a w_s d_a^k phi_i(x_s) / moment D(t, x_s)
  !
  ! over the sites s of the face's quadrature (face_quadrature), the
  ! same test function the law's rows divide by their moment. The
  ! condition r states the force to a factor alpha, r = alpha (F_k - D):
  ! the two read the same components with proportional slopes, and
  ! D = F_k(0) - r(0) / alpha at zero state. Where no face condition
  ! states a force, it is zero there, the homogeneous natural
  ! condition. On the intersection of the faces of the axes A, an edge
  ! or a corner, the integration by parts along each normal in turn
  ! leaves the force conjugate to the product of the outward normals
  ! times the multiplier's derivative of the orders i along A,
  !
  !      F_i = sum over g of (-1)^(|i| + |A| - 1 + |alpha|) d_A^(alpha_A - 1 - i) d^alpha' flux(g),
  !
  ! at the corner of Kirchhoff's plate -2 M_xy, conjugate to lambda.
  ! A condition that reads the face's normal n states the force along
  ! it conjugate to the multiplier of a law of the second order, the
  ! sum over the axes a of n_a F_0 on the face of a,
  !
  !      F = sum over a of n_a sum over g tested by d_a lambda of -flux(g),
  !
  ! the normal at each site the outward normal of the face's quadrature,
  ! and its term's work w_s phi_i(x_s) / moment D(t, x_s), the normal in
  ! the force. Data that read a design coordinate nu have their rate in it, the
  ! load's design partial, alpha's own rate among it,
  !
  !      dD/dnu = dF_k(0)/dnu - (dr(0)/dnu) / alpha + r(0) (dalpha/dnu) / alpha^2,
  !
  ! of every order where the data are affine in the design, and of the
  ! first order otherwise, as a fixed value's. Each load's partial in
  ! the condition's value, -n_a w_s d_a^k phi_i(x_s) / (moment alpha),
  ! is what the condition's multiplier reads (multipliers_of_order).
  ! Invalid input: a natural condition that states none of the forces
  ! on its face, or a method without a quadrature of the faces.
  !===================================================================!

  subroutine natural_load(this, first, depth, nm, instant_moment, implicit_moment, graph, positions, projected)

    class(discretization), intent(in)    :: this
    integer              , intent(in)    :: first, depth, nm, instant_moment(:)
    logical              , intent(in)    :: implicit_moment(:)
    type(product_graph)  , intent(in)    :: graph
    real(dp)             , intent(in)    :: positions(:,:)
    type(projection)     , intent(inout) :: projected

    type(element_quadrature) :: faces
    type(expression)         :: stated_flux, condition, term
    type(expression), allocatable :: condition_rate(:), force_rate(:)
    integer , allocatable    :: on_face(:), leaves(:,:), flux_leaves(:,:), load_point(:), load_row(:), index(:)
    integer , allocatable    :: load_condition(:), load_equation(:), load_moment(:)
    real(dp), allocatable    :: load_unit(:)
    integer , allocatable    :: meet(:), order(:), placed(:), rate_leaves(:,:), force_leaves(:,:)
    integer , allocatable    :: rate_at(:,:), force_at(:,:)
    real(dp), allocatable    :: slopes(:), flux_slopes(:), values(:), position(:), load_value(:), load_rate(:,:)
    real(dp), allocatable    :: rate(:), rate_slopes(:), force_slopes(:)
    real(dp)                 :: given, flux_given, alpha, data, outward, rate_given, force_given, alpha_rate, factor
    integer                  :: reference, flux_reference
    logical                  :: designed, affine, along_normal
    integer                  :: j, i, g, a, b, r, q, dk, start, top, face_axis, m, s, node, k, f, highest, c
    logical                  :: found, formed, summed

    allocate(load_point(0), load_row(0), load_value(0), load_condition(0), load_equation(0), load_moment(0), &
         & load_unit(0))
    start  = merge(FIRST_COORDINATE + 1, FIRST_COORDINATE, this % manifold % with_time)
    top    = this % elements % derivatives
    values = this % points % expansion % values()
    allocate(load_rate(size(values), 0), rate(size(values)))
    affine = .true.
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_space_face()) cycle
       face_axis = this % condition(j) % manifold % face_axis
       on_face   = this % points_on_face(j)
       formed    = .false.
       ! the axes of the faces the condition lies on, its face's first,
       ! and on an intersection of several the product of their outward
       ! normals, each face at the upper or the lower end of its axis
       meet    = [face_axis - start + 1]
       outward = 1.0_dp
       if (allocated(this % condition(j) % manifold % meets_axis)) then
          meet = [meet, this % condition(j) % manifold % meets_axis - start + 1]
          do q = 1, size(meet)
             if (q == 1) then
                outward = outward * normal_sign(meet(q), this % condition(j) % manifold % face_value)
             else
                outward = outward * normal_sign(meet(q), this % condition(j) % manifold % meets_value(q - 1))
             end if
          end do
       end if
       do i = 1, size(this % condition(j) % equation)
          condition = this % condition(j) % equation(i) % graph(1)
          if (.not. this % natural_condition(j, i)) cycle
          if (this % elements % moves()) then
             error stop 'operation_lagrangian: where the points move with the design, the face quadrature of a &
                  &natural condition and its rates are not stated'
          end if
          if (.not. formed) then
             faces  = this % differences % face_quadrature(this % points % cells, on_face, this % elements % order, top, &
                  & codimension=size(meet))
             formed = .true.
          end if
          if (faces % num_cells() == 0) then
             error stop 'operation_lagrangian: a natural condition enters the law''s rows through a quadrature of &
                  &the face, which the method states none of'
          end if
          ! the parameters of the chart at the sites, those of the patch
          ! the face's quadrature states
          if (this % reads_normal(j, i) .and. reads_chart(condition)) then
             if (.not. chart_at_sites()) then
                error stop 'operation_lagrangian: a condition reads the parameters of the chart at the sites of its &
                     &face, which the method states where the chart is the parameters of one patch'
             end if
          end if
          ! the force the condition states: of the multiplier of a law,
          ! the one conjugate on the faces of the axes meet to its
          ! derivative of the orders order(q) along each, the sum over
          ! the law's groups tested by a derivative alpha above order
          ! along each of them of their fluxes integrated by parts along
          ! the normals first,
          !
          !      F = sum over g of (-1)^(|order| + |meet| - 1 + |alpha|)
          !          d_meet^(alpha - 1 - order) d^alpha' G_g,
          !
          ! alpha' the group's derivatives along the other axes; on one
          ! face of the axis a, F_k = sum of (-1)^(k + |alpha|)
          ! d_a^(alpha_a - 1 - k) d^alpha' G_g
          along_normal = this % reads_normal(j, i)
          position     = site_position(positions(:, graph % vertex_of(1, on_face(1))), 1)
          call condition % affine_part(values, position, slopes, given, leaves)
          a     = meet(1)
          found = .false.
          if (along_normal) then
             ! the force along the normal: of each law, the sum over the
             ! axes a of n_a times the force conjugate to the multiplier
             ! on the face of a
             do f = 1, maxval(this % tested(1, :))
                summed = .false.
                do b = 1, this % points % dimension
                   do g = 1, size(this % tested, 2)
                      if (this % tested(1, g) /= f) cycle
                      if (this % tested(2, g) < 1 .or. this % tested(2, g) >= this % elements % num_derivatives()) cycle
                      index = this % elements % beta(:, this % tested(2, g) + 1)
                      if (index(b) < 1) cycle
                      term = -coordinate(this % condition(j) % manifold % normal_coordinate(b)) * this % rule_laws(g)
                      if (summed) then
                         stated_flux = stated_flux + term
                      else
                         stated_flux = term
                         summed      = .true.
                      end if
                   end do
                end do
                if (.not. summed) cycle
                call stated_flux % affine_part(values, position, flux_slopes, flux_given, flux_leaves)
                if (proportional(leaves, slopes, flux_leaves, flux_slopes, alpha)) then
                   found = .true.
                   allocate(order(1), source=0)
                   exit
                end if
             end do
          end if
          if (.not. along_normal) then
             do f = 1, maxval(this % tested(1, :))
                allocate(order(size(meet)), source=0)
                do
                   summed = .false.
                   do g = 1, size(this % tested, 2)
                      if (this % tested(1, g) /= f) cycle
                      if (this % tested(2, g) < 1 .or. this % tested(2, g) >= this % elements % num_derivatives()) cycle
                      index = this % elements % beta(:, this % tested(2, g) + 1)
                      if (any(index(meet) <= order)) cycle
                      term = this % rule_laws(g)
                      do b = 1, size(index)
                         if (any(meet == b)) cycle
                         do r = 1, index(b)
                            term = total_derivative(term, start + b - 1)
                         end do
                      end do
                      do q = 1, size(meet)
                         do r = 1, index(meet(q)) - 1 - order(q)
                            term = total_derivative(term, start + meet(q) - 1)
                         end do
                      end do
                      if (mod(sum(order) + size(meet) - 1 + sum(index), 2) == 1) term = -term
                      if (summed) then
                         stated_flux = stated_flux + term
                      else
                         stated_flux = term
                         summed      = .true.
                      end if
                   end do
                   if (summed) then
                      call stated_flux % affine_part(values, position, flux_slopes, flux_given, flux_leaves)
                      if (proportional(leaves, slopes, flux_leaves, flux_slopes, alpha)) then
                         found = .true.
                         exit
                      end if
                   end if
                   ! the next orders, the last axis fastest
                   q = size(order)
                   do while (q >= 1)
                      if (order(q) < top - 1) exit
                      order(q) = 0
                      q = q - 1
                   end do
                   if (q < 1) exit
                   order(q) = order(q) + 1
                end do
                if (found) exit
                deallocate(order)
             end do
          end if
          if (.not. found) then
             error stop 'operation_lagrangian: a natural condition states on its face the force a law''s fluxes &
                  &differentiated along the face''s normal exert there, conjugate to a derivative of the multiplier &
                  &along the normal; this condition states none'
          end if
          ! the data's partials in the design coordinates, where the
          ! condition or the force reads one
          designed = reads_design(condition) .or. reads_design(stated_flux)
          if (designed) then
             allocate(condition_rate(size(values)), force_rate(size(values)))
             allocate(rate_at(size(leaves, 2), size(values)), force_at(size(flux_leaves, 2), size(values)))
             do q = 1, size(values)
                condition_rate(q) = partial_in_design(condition, q)
                force_rate(q)     = partial_in_design(stated_flux, q)
                if (reads_design(condition_rate(q)) .or. reads_design(force_rate(q)) .or. &
                     & condition_rate(q) % reads_state() .or. force_rate(q) % reads_state()) affine = .false.
                ! the places of the condition's leaves among its rate's,
                ! and of the force's among its rate's, fixed by the
                ! expressions alone
                call condition_rate(q) % affine_leaves(rate_leaves)
                call force_rate(q) % affine_leaves(force_leaves)
                rate_at(:, q)  = places_of(rate_leaves, leaves)
                force_at(:, q) = places_of(force_leaves, flux_leaves)
             end do
          end if
          allocate(placed(faces % dimension), source=0)
          if (.not. along_normal) placed(meet) = order
          dk = faces % derivative_index(placed)
          deallocate(placed, order)
          do m = 1, nm
             if (moment_kind(m, first, depth, instant_moment, implicit_moment) == MOMENT_HISTORY) cycle
             do s = 1, faces % num_cells()
                ! the moment's time, the site's place
                position = site_position(positions(:, graph % vertex_of(m, 1)), s)
                call condition % affine_slopes(values, position, slopes, given)
                call stated_flux % affine_slopes(values, position, flux_slopes, flux_given)
                data = given / alpha - flux_given
                ! the data's design rate: D = given / alpha - F_given,
                ! alpha the ratio of the two's slopes in a component
                rate = 0.0_dp
                if (designed) then
                   call reference_slopes(leaves, slopes, flux_leaves, flux_slopes, reference, flux_reference)
                   do q = 1, size(values)
                      call condition_rate(q) % affine_slopes(values, position, rate_slopes, rate_given)
                      call force_rate(q) % affine_slopes(values, position, force_slopes, force_given)
                      alpha_rate = (slope_at(rate_slopes, rate_at(reference, q)) &
                           & - alpha * slope_at(force_slopes, force_at(flux_reference, q))) &
                           & / flux_slopes(flux_reference)
                      rate(q) = rate_given / alpha - given * alpha_rate / alpha**2 - force_given
                   end do
                end if
                do c = 1, faces % num_nodes()
                   node = faces % node(c, s)
                   do k = 0, faces % num_coefficients() - 1
                      load_point = [load_point, graph % vertex_of(m, node)]
                      load_row   = [load_row, projected % coefficient_row(k, f)]
                      if (along_normal) then
                         factor = faces % weight(1, s) * faces % basis(dk, k, c, 1, s) / this % elements % moment(k, node)
                      else if (size(meet) == 1) then
                         factor = faces % normal(a, s) * faces % weight(1, s) * faces % basis(dk, k, c, 1, s) &
                              & / this % elements % moment(k, node)
                      else
                         factor = outward * faces % weight(1, s) * faces % basis(dk, k, c, 1, s) &
                              & / this % elements % moment(k, node)
                      end if
                      load_value = [load_value, factor * data]
                      load_rate = reshape([load_rate, factor * rate], [size(values), size(load_value)])
                      ! the load's partial in the condition's value r, through
                      ! D = given / alpha - F_given and given = -r at zero
                      ! state
                      load_condition = [load_condition, j]
                      load_equation  = [load_equation, i]
                      load_moment    = [load_moment, m]
                      load_unit      = [load_unit, -factor / alpha]
                   end do
                end do
             end do
          end do
          if (allocated(condition_rate)) deallocate(condition_rate, force_rate, rate_at, force_at)
       end do
    end do
    if (size(load_point) > 0) then
       projected % load_point = load_point
       projected % load_row   = load_row
       projected % load_value = load_value
       projected % load_rate  = load_rate
       projected % load_affine = affine
       projected % load_condition = load_condition
       projected % load_equation  = load_equation
       projected % load_moment    = load_moment
       projected % load_unit      = load_unit
    end if

  contains

    ! the position at site s of the face, the time of the moment at; and
    ! where the condition reads the normal, the normal there after the
    ! coordinates of the chart, zero along an axis the region does not
    ! have
    function site_position(at, s) result(place)
      real(dp), intent(in)  :: at(:)
      integer , intent(in)  :: s
      real(dp), allocatable :: place(:)
      integer               :: n
      n     = this % points % dimension
      place = at
      place(size(place) - n + 1:) = faces % position(:, 1, s)
      if (along_normal) then
         place = [place, spread(0.0_dp, 1, this % condition(j) % manifold % normal_coordinate(1) - 1 - size(place)), &
              & faces % normal(:, s), spread(0.0_dp, 1, 3 - n)]
         if (chart_at_sites()) place(chart_first() + 1:chart_first() + size(faces % parameter, 1)) = faces % parameter(:, s)
      end if
    end function site_position

    ! the coordinate before the first parameter of the chart of the
    ! condition's face: time and the three axes of space
    integer function chart_first()
      chart_first = merge(1, 0, this % condition(j) % manifold % with_time) + 3
    end function chart_first

    ! whether the face's quadrature states at its sites the parameters
    ! of the chart, a patch's of as many parameters as the chart has
    logical function chart_at_sites()
      integer :: nparams
      nparams = this % condition(j) % manifold % normal_coordinate(1) - 1 - chart_first()
      chart_at_sites = .false.
      if (nparams > 0 .and. allocated(faces % parameter)) chart_at_sites = size(faces % parameter, 1) == nparams
    end function chart_at_sites

    ! whether an expression reads a parameter of the chart of the
    ! condition's face
    logical function reads_chart(x)
      type(expression), intent(in)         :: x
      type(expression_vertex), allocatable :: v(:)
      integer                              :: p
      v = x % vertices()
      reads_chart = .false.
      do p = 1, size(v)
         if (v(p) % kind /= VERTEX_LEAF .or. v(p) % position /= ARGUMENT_COORDINATE) cycle
         if (v(p) % field > chart_first() .and. &
              & v(p) % field < this % condition(j) % manifold % normal_coordinate(1)) reads_chart = .true.
      end do
    end function reads_chart

    ! the places of the condition's first component of a slope not zero
    ! and of the same component among the force's: the slopes alpha
    ! is the ratio of
    subroutine reference_slopes(leaves, slopes, flux_leaves, flux_slopes, reference, flux_reference)
      integer , intent(in)  :: leaves(:,:), flux_leaves(:,:)
      real(dp), intent(in)  :: slopes(:), flux_slopes(:)
      integer , intent(out) :: reference, flux_reference
      integer               :: p, q
      reference      = 0
      flux_reference = 0
      do p = 1, size(slopes)
         if (abs(slopes(p)) <= 1.0e-12_dp * maxval(abs(slopes))) cycle
         do q = 1, size(flux_slopes)
            if (same_leaf(flux_leaves(:, q), leaves(:, p))) then
               reference      = p
               flux_reference = q
               return
            end if
         end do
      end do
    end subroutine reference_slopes

    ! the place of each of the leaves among the leaves of another affine
    ! part, zero for one that part does not read
    function places_of(of_leaves, leaves) result(at)
      integer, intent(in)  :: of_leaves(:,:), leaves(:,:)
      integer, allocatable :: at(:)
      integer              :: p, r
      allocate(at(size(leaves, 2)), source=0)
      do p = 1, size(leaves, 2)
         do r = 1, size(of_leaves, 2)
            if (same_leaf(of_leaves(:, r), leaves(:, p))) at(p) = r
         end do
      end do
    end function places_of

    ! the slope of an affine part at a place among its leaves, zero at
    ! the place of a leaf it does not read
    real(dp) function slope_at(of_slopes, at)
      real(dp), intent(in) :: of_slopes(:)
      integer , intent(in) :: at
      slope_at = 0.0_dp
      if (at > 0) slope_at = of_slopes(at)
    end function slope_at

    ! whether two affine parts read the same components with slopes in
    ! one ratio alpha, r = alpha G
    logical function proportional(leaves, slopes, flux_leaves, flux_slopes, alpha)
      integer , intent(in)  :: leaves(:,:), flux_leaves(:,:)
      real(dp), intent(in)  :: slopes(:), flux_slopes(:)
      real(dp), intent(out) :: alpha
      real(dp)              :: scale
      integer               :: p, q, hit
      proportional = .false.
      alpha        = 0.0_dp
      scale        = max(maxval(abs(slopes)), tiny(1.0_dp))
      do p = 1, size(slopes)
         if (abs(slopes(p)) <= 1.0e-12_dp * scale) cycle
         hit = 0
         do q = 1, size(flux_slopes)
            if (same_leaf(flux_leaves(:, q), leaves(:, p))) hit = q
         end do
         if (hit == 0) return
         if (abs(flux_slopes(hit)) <= tiny(1.0_dp)) return
         if (alpha == 0.0_dp) alpha = slopes(p) / flux_slopes(hit)
         if (abs(slopes(p) - alpha * flux_slopes(hit)) > 1.0e-10_dp * scale) return
      end do
      if (alpha == 0.0_dp) return
      do q = 1, size(flux_slopes)
         if (abs(alpha * flux_slopes(q)) <= 1.0e-12_dp * scale) cycle
         hit = 0
         do p = 1, size(slopes)
            if (same_leaf(flux_leaves(:, q), leaves(:, p))) hit = p
         end do
         if (hit == 0) return
      end do
      proportional = .true.
    end function proportional

    ! the outward normal's sign along the axis a of the face of the
    ! region at a value of its coordinate: one at the upper end of the
    ! points, minus one at the lower
    real(dp) function normal_sign(a, value)
      integer , intent(in) :: a
      real(dp), intent(in) :: value
      real(dp)             :: upper
      upper = maxval(this % points % centre(a:this % points % dimension * this % points % num_cells(): &
           & this % points % dimension))
      normal_sign = merge(1.0_dp, -1.0_dp, value >= upper - 1.0e-9_dp * max(1.0_dp, abs(upper)))
    end function normal_sign

    ! whether two leaves are one component: the field, the coordinate,
    ! the orders, and the orders along several coordinates, the absent
    ! ones zero
    pure logical function same_leaf(u, v)
      integer, intent(in) :: u(:), v(:)
      integer             :: n
      n = min(size(u), size(v))
      same_leaf = all(u(1:n) == v(1:n)) .and. all(u(n + 1:) == 0) .and. all(v(n + 1:) == 0)
    end function same_leaf

    ! whether an expression reads a design coordinate
    logical function reads_design(x)
      type(expression), intent(in)         :: x
      type(expression_vertex), allocatable :: v(:)
      integer                              :: p
      v = x % vertices()
      reads_design = .false.
      do p = 1, size(v)
         if (v(p) % kind == VERTEX_LEAF .and. v(p) % position == ARGUMENT_DESIGN) reads_design = .true.
      end do
    end function reads_design

  end subroutine natural_load

  !===================================================================!
  ! Returns whether a block's natural load was formed for these
  ! instants and moments at this design (block_loads)
  !===================================================================!

  pure logical function loads_formed(record, first, last, depth, nm, instant_moment, implicit_moment, design)

    type(block_loads), intent(in) :: record
    integer          , intent(in) :: first, last, depth, nm, instant_moment(:)
    logical          , intent(in) :: implicit_moment(:)
    real(dp)         , intent(in) :: design(:)

    loads_formed = .false.
    if (.not. record % formed) return
    if (record % first /= first .or. record % last /= last .or. record % depth /= depth .or. record % nm /= nm) return
    if (size(record % instant_moment) /= size(instant_moment)) return
    if (any(record % instant_moment /= instant_moment)) return
    if (size(record % implicit_moment) /= size(implicit_moment)) return
    if (any(record % implicit_moment .neqv. implicit_moment)) return
    if (size(record % design) /= size(design)) return
    loads_formed = all(record % design == design)

  end function loads_formed

  !===================================================================!
  ! Records a block's natural load, formed in the projection, with the
  ! instants, the moments and the design it was formed at
  !===================================================================!

  pure subroutine loads_recorded(record, first, last, depth, nm, instant_moment, implicit_moment, design, projected)

    type(block_loads), intent(inout) :: record
    integer          , intent(in)    :: first, last, depth, nm, instant_moment(:)
    logical          , intent(in)    :: implicit_moment(:)
    real(dp)         , intent(in)    :: design(:)
    type(projection) , intent(in)    :: projected

    type(projection) :: unformed

    record % formed          = .true.
    record % first           = first
    record % last            = last
    record % depth           = depth
    record % nm              = nm
    record % instant_moment  = instant_moment
    record % implicit_moment = implicit_moment
    record % design          = design
    record % load            = unformed
    call loads_copied(projected, record % load)

  end subroutine loads_recorded

  !===================================================================!
  ! Copies the natural load of one projection into another: the loads'
  ! points, rows, values, rates in the design, conditions, equations,
  ! moments and units, and whether they are affine in the design; what
  ! the first lacks, the second does not receive
  !===================================================================!

  pure subroutine loads_copied(from, to)

    type(projection), intent(in)    :: from
    type(projection), intent(inout) :: to

    if (allocated(from % load_point))     to % load_point     = from % load_point
    if (allocated(from % load_row))       to % load_row       = from % load_row
    if (allocated(from % load_value))     to % load_value     = from % load_value
    if (allocated(from % load_rate))      to % load_rate      = from % load_rate
    if (allocated(from % load_condition)) to % load_condition = from % load_condition
    if (allocated(from % load_equation))  to % load_equation  = from % load_equation
    if (allocated(from % load_moment))    to % load_moment    = from % load_moment
    if (allocated(from % load_unit))      to % load_unit      = from % load_unit
    to % load_affine = from % load_affine

  end subroutine loads_copied

  !===================================================================!
  ! Returns whether the derivatives along space are relations on the
  ! segments of a line, which leave rows open for the conditions on its
  ! faces
  !===================================================================!

  logical function open_line(this)

    class(discretization)     , intent(in) :: this

    open_line = .false.
    if (.not. this % with_differences) return
    open_line = this % differences % relates_segments()

  end function open_line

  !===================================================================!
  ! Returns whether a block of the sweeps is the whole line at one
  ! moment: on an open line, and for a law projected on the cells of a
  ! line
  !===================================================================!

  logical function whole_line(this)

    class(discretization)     , intent(in) :: this

    whole_line = this % open_line()
    if (allocated(this % elements)) whole_line = whole_line .or. this % points % dimension == 1

  end function whole_line

  !===================================================================!
  ! Returns whether the instances of a block's law projected on the
  ! cells are divided over the images (residual_operator, divided):
  ! over several images, on a line every image solves whole, every
  ! block alike
  !===================================================================!

  logical function instances_divided(this)

    class(discretization)     , intent(in) :: this

    instances_divided = num_images() > 1 .and. this % manifold % with_space .and. this % whole_line()

  end function instances_divided

  !===================================================================!
  ! Returns the segment rows of a block, at its implicit moments: for
  ! each field, each space coordinate and each order k of its chain,
  ! the method's relation between the components of orders k - 1 and k
  ! at the two ends of every segment (segment_relations), in the row of
  ! the component of order k at the segment's head.
  !
  !      tail ------------ head
  !      lower(1) u^(k-1)_head + lower(2) u^(k-1)_tail
  !        + upper(1) u^(k)_head + upper(2) u^(k)_tail = 0,
  !      in the row of u^(k) at the head
  !
  ! Invalid input: a mixed component, whose chain along the line would
  ! need conditions of its own at the ends.
  !===================================================================!

  subroutine segment_rows_of(this, nm, graph, at, implicit_moment, rows, columns, weights)

    class(discretization)     , intent(in)  :: this
    integer                   , intent(in)  :: nm, at(:)
    type(product_graph)       , intent(in)  :: graph
    logical                   , intent(in)  :: implicit_moment(:)
    integer , allocatable     , intent(out) :: rows(:), columns(:)
    real(dp), allocatable     , intent(out) :: weights(:)

    integer , allocatable :: tail(:), head(:)
    real(dp), allocatable :: lower_weight(:,:), upper_weight(:,:)
    integer               :: m, f, c, k, i, lower, upper, row, here, next, e, entries

    call this % differences % segment_relations(this % points % cells, tail, head, lower_weight, upper_weight)
    if (any([(this % rule % mixed_degree(f) > 0, f = 1, this % manifold % num_unknowns)])) then
       error stop 'operation_lagrangian: the segment relations do not state a mixed component; its chain &
            &along the line has no conditions at the ends'
    end if
    ! four entries per segment, order and coordinate at each implicit moment
    entries = 0
    do c = merge(2, 1, this % manifold % with_time), this % rule % num_coordinates()
       entries = entries + this % rule % degree_along(c)
    end do
    entries = 4 * size(tail) * entries * this % manifold % num_unknowns * count(implicit_moment)
    allocate(rows(entries), columns(entries), weights(entries))
    e = 0
    do m = 1, nm
       if (.not. implicit_moment(m)) cycle
       do f = 1, this % manifold % num_unknowns
          do c = merge(2, 1, this % manifold % with_time), this % rule % num_coordinates()
             do k = 1, this % rule % degree_along(c)
                lower = this % rule % offset_of_field(f)
                if (k > 1) lower = this % rule % component_at(c, k - 1, f)
                upper = this % rule % component_at(c, k, f)
                do i = 1, size(tail)
                   here = at(graph % vertex_of(m, tail(i)))
                   next = at(graph % vertex_of(m, head(i)))
                   row  = next + upper + 1
                   rows(e + 1:e + 4)    = row
                   columns(e + 1:e + 4) = [next + lower + 1, here + lower + 1, next + upper + 1, here + upper + 1]
                   weights(e + 1:e + 4) = [lower_weight(:, i), upper_weight(:, i)]
                   e = e + 4
                end do
             end do
          end do
       end do
    end do

  end subroutine segment_rows_of

  !===================================================================!
  ! Returns where the conditions on one face of the region are stated:
  ! the face's points, and for equation i of condition j at the face's
  ! point k the point whose physics row it displaces, target(i, k), and
  ! the point and the offset within its tuple of the row the condition
  ! occupies, row_point(i, k) (zero where it is not stated) and
  ! row_offset(i), the field, and the space derivative it determines
  ! (the order zero for a value). On a line the face is one point:
  ! conditions on the value come first, on the face's own point, and the
  ! conditions stated before on the same face take the nearer points. In
  ! several coordinates every point of the face states the face's
  ! conditions: a value at the point itself, in its physics row, unless
  ! a face stated before takes it there, at a corner where two meet; a
  ! derivative in the row of its component at the point. Where the
  ! method fits a derivative as a datum (fits_datum) the point keeps
  ! its law's row and the relations of the higher derivatives along the
  ! axis there read the datum (datum_sites, the relations of Hermite of
  ! block_rows), target zero; otherwise the derivative's difference
  ! relation moves to the physics row of the nearest point along the
  ! face's normal that no value of any face and no derivative stated
  ! before takes, and nowhere when none is left, at a corner where the
  ! faces' values fix the points near it. Invalid input: a face with no
  ! point on it, or on a line more conditions on a face than the line
  ! has points.
  !===================================================================!

  subroutine space_face_placement(this, j, primary, face_point, target, row_point, row_offset, field, &
       & determined)

    class(discretization)     , intent(in)  :: this
    integer                   , intent(in)  :: j, primary(:)
    integer , allocatable     , intent(out) :: face_point(:), target(:,:), row_point(:,:), row_offset(:), field(:)
    integer , allocatable     , intent(out) :: determined(:,:)

    integer , allocatable :: nearest(:), column_of(:), cross(:,:), on_face(:), line(:), owner(:,:)
    real(dp), allocatable :: distance(:), slopes(:)
    logical , allocatable :: taken(:,:), past(:)
    real(dp)              :: given, scale
    integer               :: ncells, d, n, i, k, used, axis, pass, f, along(2), top, jj, q, c

    ncells = this % points % num_cells()
    d      = this % points % dimension
    n      = size(this % condition(j) % equation)
    allocate(row_offset(n), field(n), determined(2, n))
    if (d > 1 .and. .not. this % open_line()) then
       ! every point of the face: the values of every face first, a point
       ! and a field the first face's that states a value there; then the
       ! derivatives of the faces in their order to this one, each at a
       ! point of its face taking the nearest point along the normal that
       ! no value and no derivative before takes
       allocate(owner(ncells, size(primary)), source=0)
       do jj = 1, size(this % condition)
          if (.not. this % condition(jj) % manifold % is_space_face()) cycle
          on_face = this % points_on_face(jj)
          do i = 1, size(this % condition(jj) % equation)
             call this % space_face_relation(this % condition(jj) % equation(i), &
                  & this % points % position(on_face(1)), column_of, slopes, given, f, along)
             if (along(2) /= 0) cycle
             where (owner(on_face, f) == 0) owner(on_face, f) = jj
          end do
       end do
       allocate(taken(ncells, size(primary)))
       taken = owner > 0
       scale = maxval(abs(this % points % centre))
       do jj = 1, j
          if (.not. this % condition(jj) % manifold % is_space_face()) cycle
          on_face = this % points_on_face(jj)
          if (jj == j) then
             face_point = on_face
             allocate(target(n, size(on_face)), row_point(n, size(on_face)), source=0)
          end if
          axis = this % condition(jj) % manifold % face_axis - merge(1, 0, this % manifold % with_time)
          do pass = 1, 2
             do i = 1, size(this % condition(jj) % equation)
                call this % space_face_relation(this % condition(jj) % equation(i), &
                     & this % points % position(on_face(1)), column_of, slopes, given, f, along)
                if ((pass == 1) .neqv. (along(2) == 0)) cycle
                if (jj == j) then
                   field(i)         = f
                   determined(:, i) = along
                   if (along(2) == 0) then
                      row_offset(i) = primary(f)
                   else if (along(1) == ALONG_SEVERAL) then
                      cross         = this % rule % cross_indices()
                      row_offset(i) = this % rule % indexed_at([0, cross(:, along(2))], f)
                   else
                      row_offset(i) = this % rule % component_at(along(1), along(2), f)
                   end if
                end if
                do k = 1, size(on_face)
                   if (along(2) == 0) then
                      if (jj == j .and. owner(on_face(k), f) == j) then
                         target(i, k)    = on_face(k)
                         row_point(i, k) = on_face(k)
                      end if
                      cycle
                   end if
                   ! a method that fits the derivative as a datum keeps the
                   ! point's law's row (datum_sites); the condition takes
                   ! the row of its component alone
                   if (this % differences % fits_datum()) then
                      if (jj == j) row_point(i, k) = on_face(k)
                      cycle
                   end if
                   ! the points along the normal through the face's point,
                   ! by their distance; where none is aligned with it, the
                   ! nearest point
                   line = normal_line(on_face(k), axis)
                   c = 0
                   do q = 1, size(line)
                      if (.not. taken(line(q), f)) then
                         c = line(q)
                         exit
                      end if
                   end do
                   if (c == 0 .and. size(line) == 1 .and. .not. all(taken(:, f))) then
                      c = minloc([(norm2(this % points % centre(d * (q - 1) + 1:d * q) &
                           & - this % points % centre(d * (on_face(k) - 1) + 1:d * on_face(k))), q = 1, ncells)], &
                           & dim=1, mask=.not. taken(:, f))
                   end if
                   if (c == 0) cycle
                   taken(c, f) = .true.
                   if (jj == j) then
                      target(i, k)    = c
                      row_point(i, k) = on_face(k)
                   end if
                end do
             end do
          end do
       end do
       return
    end if
    allocate(face_point(1), target(n, 1), row_point(n, 1))
    associate (face => this % condition(j) % manifold)
      ! the points by their distance to the face along its axis, ties
      ! by index
      axis     = face % face_axis - merge(1, 0, this % manifold % with_time)
      distance = abs(this % points % centre(axis:d * ncells:d) - face % face_value)
      allocate(nearest(ncells))
      allocate(past(ncells), source=.false.)
      do k = 1, ncells
         nearest(k) = minloc(distance, dim=1, mask=.not. past)
         past(nearest(k)) = .true.
      end do
      face_point = nearest(1)
      ! a point on the face, up to the rounding of the generated
      ! positions: the vertex-centred mesh of an interval has one at
      ! each end, a cell-centred mesh has none
      if (distance(face_point(1)) > 4.0_dp * epsilon(1.0_dp) * max(abs(face % face_value), distance(nearest(2)))) then
         error stop 'operation_lagrangian: a condition on a face of the region requires a point on the face; &
              &the region of an interval discretized by points has one at each end'
      end if
      used = 0
      do k = 1, j - 1
         if (.not. this % condition(k) % manifold % is_space_face()) cycle
         if (this % condition(k) % manifold % face_axis == face % face_axis .and. &
              & this % condition(k) % manifold % face_value == face % face_value) then
            used = used + size(this % condition(k) % equation)
         end if
      end do
      if (used + n > ncells) then
         error stop 'operation_lagrangian: a face of the region has more conditions than the region has points'
      end if
    end associate
    if (this % open_line()) then
       ! the segment relations leave the rows of the chain's components
       ! open at the line's lower point: the conditions of both faces
       ! take them in the order they are stated, the rows at one end and
       ! the columns at the other, no physics row displaced
       used = 0
       top  = 0
       do k = 1, size(this % condition)
          if (.not. this % condition(k) % manifold % is_space_face()) cycle
          if (k < j) used = used + size(this % condition(k) % equation)
          top = top + size(this % condition(k) % equation)
       end do
       axis = this % condition(j) % manifold % face_axis
       if (top /= this % rule % degree_along(axis)) then
          error stop 'operation_lagrangian: the faces of an open line state as many conditions as its chain has &
               &orders; each takes one open row'
       end if
       do i = 1, n
          call this % space_face_relation(this % condition(j) % equation(i), &
               & this % points % position(face_point(1)), column_of, slopes, given, f, along)
          target(i, 1)     = 0
          field(i)         = f
          determined(:, i) = [axis, 0]
          row_point(i, 1)  = minloc(this % points % centre(1:ncells), dim=1)
          row_offset(i)    = this % rule % component_at(axis, used + i, f)
       end do
       return
    end if
    do pass = 1, 2
       do i = 1, n
          call this % space_face_relation(this % condition(j) % equation(i), &
               & this % points % position(face_point(1)), column_of, slopes, given, f, along)
          if ((pass == 1) .neqv. (along(2) == 0)) cycle
          used             = used + 1
          target(i, 1)     = nearest(used)
          field(i)         = f
          determined(:, i) = along
          if (along(2) == 0) then
             row_point(i, 1) = target(i, 1)
             row_offset(i)   = primary(f)
          else if (along(1) == ALONG_SEVERAL) then
             row_point(i, 1) = face_point(1)
             cross           = this % rule % cross_indices()
             row_offset(i)   = this % rule % indexed_at([0, cross(:, along(2))], f)
          else
             row_point(i, 1) = face_point(1)
             row_offset(i)   = this % rule % component_at(along(1), along(2), f)
          end if
       end do
    end do

  contains

    !-----------------------------------------------------------------!
    ! Returns the points along the normal of the axis through point p,
    ! its tangential coordinates its own, by their distance from p, p
    ! first
    !-----------------------------------------------------------------!

    function normal_line(p, axis) result(line)

      integer, intent(in)  :: p, axis
      integer, allocatable :: line(:)

      real(dp), allocatable :: along_normal(:)
      logical , allocatable :: aligned(:), placed(:)
      integer               :: c, b, q

      allocate(along_normal(ncells), aligned(ncells))
      do c = 1, ncells
         along_normal(c) = abs(this % points % centre(d * (c - 1) + axis) - this % points % centre(d * (p - 1) + axis))
         aligned(c) = .true.
         do b = 1, d
            if (b == axis) cycle
            if (abs(this % points % centre(d * (c - 1) + b) - this % points % centre(d * (p - 1) + b)) &
                 & > 1.0e-9_dp * scale) aligned(c) = .false.
         end do
      end do
      allocate(line(0), placed(ncells))
      placed = .not. aligned
      do q = 1, count(aligned)
         c    = minloc(along_normal, dim=1, mask=.not. placed)
         line = [line, c]
         placed(c) = .true.
      end do

    end function normal_line

  end subroutine space_face_placement

  !===================================================================!
  ! Returns the points of the region's faces where a condition states a
  ! derivative along one axis that the method fits as a datum
  ! (datum_rows), in several coordinates: sites(:, k) the field, the
  ! axis, the order and the point. None where the method fits no datum
  ! or the region is a line.
  !===================================================================!

  subroutine datum_sites(this, primary, sites)

    class(discretization), intent(in)  :: this
    integer              , intent(in)  :: primary(:)
    integer, allocatable , intent(out) :: sites(:,:)

    integer, allocatable :: face_point(:), target(:,:), row_point(:,:), row_offset(:), field(:), determined(:,:)
    integer              :: j, i, kp

    allocate(sites(4, 0))
    if (this % points % dimension < 2 .or. this % open_line()) return
    if (.not. this % differences % fits_datum()) return
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_space_face()) cycle
       call this % space_face_placement(j, primary, face_point, target, row_point, row_offset, field, determined)
       do i = 1, size(this % condition(j) % equation)
          if (determined(2, i) == 0 .or. determined(1, i) == ALONG_SEVERAL) cycle
          do kp = 1, size(face_point)
             if (row_point(i, kp) == 0) cycle
             sites = reshape([sites, field(i), determined(1, i) - merge(1, 0, this % manifold % with_time), &
                  & determined(2, i), face_point(kp)], [4, size(sites, 2) + 1])
          end do
       end do
    end do

  end subroutine datum_sites

  !===================================================================!
  ! Returns a condition as an affine relation of the components of the
  ! rule's tuple at one point, given = -g at zero state:
  !
  !      slopes(1) q(columns(1)) + slopes(2) q(columns(2)) + ...
  !                                                      = given
  !
  ! The components are in the order of the condition's own tuple;
  ! leaves(:, k) is the field, the coordinate and the order of each,
  ! and its order along the first coordinate too, time's, for a
  ! derivative along space. A derivative along space that the rule's
  ! tuple does not store has the column -1: a method whose basis is
  ! smooth across its cells stores the values alone and states such a
  ! derivative through its basis (face_rows).
  ! Invalid input: a condition that reads no component of the unknowns.
  !===================================================================!

  subroutine condition_relation(this, equation, values, position, columns, slopes, given, leaves)

    class(discretization)     , intent(in)  :: this
    type(continuous_field)    , intent(in)  :: equation
    real(dp)                  , intent(in)  :: values(:), position(:)
    integer , allocatable     , intent(out) :: columns(:), leaves(:,:)
    real(dp), allocatable     , intent(out) :: slopes(:)
    real(dp)                  , intent(out) :: given

    integer :: k

    call equation % component(1) % affine_part(values, position, slopes, given, leaves)
    if (size(slopes) < 1) then
       error stop 'operation_lagrangian: a condition on a face reads a component of the unknowns'
    end if
    allocate(columns(size(slopes)))
    do k = 1, size(slopes)
       columns(k) = -1
       if (leaves(2, k) == ALONG_SEVERAL) then
          if (this % rule % stores_index([leaves(4, k), leaves(5:, k)], leaves(1, k))) &
               & columns(k) = this % rule % indexed_at([leaves(4, k), leaves(5:, k)], leaves(1, k))
          cycle
       end if
       ! a coordinate after the first, its degree read only where the
       ! rule has it: the operands of .and. are not evaluated in order
       if (leaves(2, k) == FIRST_COORDINATE) then
          columns(k) = this % rule % component_at(leaves(2, k), leaves(3, k), leaves(1, k), leaves(4, k))
       else if (leaves(2, k) <= this % rule % num_coordinates()) then
          if (leaves(3, k) <= this % rule % degree_along(leaves(2, k)) .and. &
               & leaves(4, k) <= this % rule % mixed_degree(leaves(1, k))) &
               & columns(k) = this % rule % component_at(leaves(2, k), leaves(3, k), leaves(1, k), leaves(4, k))
       end if
    end do

  end subroutine condition_relation

  !===================================================================!
  ! Returns the field that a condition on a face of the region
  ! determines, of the leaves of its affine relation
  ! (condition_relation): the field of the last leaf that is no unknown
  ! of time alone. An unknown of time alone has a copy at each node of
  ! the face, and the condition reads it as data: the velocity of a
  ! moving section in the velocity of the air on its boundary. Where
  ! every leaf is of time alone, the last leaf's field.
  !
  !      v + h_t + a_c x + a_s y = 0   determines v; h, a_c, a_s data
  !===================================================================!

  pure integer function face_field(this, leaves) result(field)

    class(discretization), intent(in) :: this
    integer              , intent(in) :: leaves(:,:)

    integer :: k

    field = leaves(1, size(leaves, 2))
    do k = size(leaves, 2), 1, -1
       if (.not. this % manifold % of_time_alone(leaves(1, k))) then
          field = leaves(1, k)
          return
       end if
    end do

  end function face_field

  !===================================================================!
  ! Returns a condition on a face of the region as that relation, with
  ! the field of its last component, and the coordinate and the order
  ! of the space derivative of highest order it reads (the order zero
  ! when it reads none), for a derivative along several coordinates
  ! ALONG_SEVERAL and its place among the rule's cross_indices; axes
  ! its multi-index along the axes of space
  !===================================================================!

  subroutine space_face_relation(this, equation, position, columns, slopes, given, field, determined, axes)

    class(discretization)     , intent(in)            :: this
    type(continuous_field)    , intent(in)            :: equation
    real(dp)                  , intent(in)            :: position(:)
    integer , allocatable     , intent(out)           :: columns(:)
    real(dp), allocatable     , intent(out)           :: slopes(:)
    real(dp)                  , intent(out)           :: given
    integer                   , intent(out)           :: field, determined(2)
    integer , allocatable     , intent(out), optional :: axes(:)

    integer, allocatable :: leaves(:,:), cross(:,:)
    integer              :: k, top_leaf

    call this % condition_relation(equation, this % points % expansion % values(), position, columns, slopes, given, &
         & leaves)
    if (any(columns < 0)) then
       error stop 'operation_lagrangian: a condition on a face reads a derivative along space that the tuple of a &
            &point does not store'
    end if
    field      = this % face_field(leaves)
    determined = [FIRST_COORDINATE, 0]
    top_leaf   = 0
    do k = 1, size(columns)
       if (leaves(2, k) == FIRST_COORDINATE .and. this % manifold % with_time) cycle
       if (leaves(3, k) > determined(2)) then
          determined = leaves(2:3, k)
          top_leaf   = k
       end if
    end do
    if (determined(1) == ALONG_SEVERAL) then
       cross = this % rule % cross_indices()
       do k = 1, size(cross, 2)
          if (all(cross(:, k) == [leaves(5:, top_leaf), spread(0, 1, size(cross, 1) - size(leaves(5:, top_leaf)))])) &
               & determined(2) = k
       end do
    end if
    if (present(axes)) then
       allocate(axes(this % points % dimension), source=0)
       if (top_leaf > 0) axes = this % leaf_axes(leaves(:, top_leaf))
    end if

  end subroutine space_face_relation

  !===================================================================!
  ! Returns the moment whose rows a face condition occupies. At the
  ! block's first instant the components of a field are determined by
  ! nothing (no family reads back past the first instant), so a
  ! condition at the manifold's first instant occupies the rows there.
  ! A condition at the manifold's last instant, whose components the
  ! family's relations determine from the instants before, occupies the
  ! free rows at the block's first instant instead: the two-point
  ! problem, the rows at one end and the columns at the other. It
  ! therefore requires a block without history whose instants reach the
  ! last instant; a chain of several blocks cannot satisfy it, and is
  ! refused.
  !
  !      instants   1 ............................ N
  !      condition  at 1   --> the rows at instant 1
  !                 at N   --> the free rows at instant 1, the
  !                            two-point problem
  !===================================================================!

  integer function face_row_moment(this, instant, first, last, depth, instant_moment) result(m)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: instant, first, last, depth, instant_moment(:)

    if (instant == 1) then
       m = instant_moment(instant - first + 1)
    else if (instant == this % points % num_instants()) then
       if (depth > 0 .or. first > 1 .or. last < instant) then
          error stop 'operation_lagrangian: a condition at the last instant is satisfied by one block over every &
               &instant, its rows at the first instant; a chain of several blocks marches past it'
       end if
       m = instant_moment(1)
    else
       error stop 'operation_lagrangian: a face is at the first or the last instant'
    end if

  end function face_row_moment

  !===================================================================!
  ! Returns a condition on a face of the time factor as that relation,
  ! and the component it determines: of the last field declared among
  ! those read with coefficient +1 or -1 (the adjoint's, declared after
  ! the state, at the far face), the component of highest order, the
  ! relation negated when its coefficient is -1. Invalid input: a
  ! derivative along space, or no component of coefficient +1 or -1.
  !===================================================================!

  subroutine face_relation(this, equation, values, position, columns, slopes, given, row)

    class(discretization)     , intent(in)  :: this
    type(continuous_field)    , intent(in)  :: equation
    real(dp)                  , intent(in)  :: values(:), position(:)
    integer , allocatable     , intent(out) :: columns(:)
    real(dp), allocatable     , intent(out) :: slopes(:)
    real(dp)                  , intent(out) :: given
    integer                   , intent(out) :: row

    integer, allocatable :: leaves(:,:)
    real(dp)             :: sign
    integer              :: k, row_field, row_degree

    call this % condition_relation(equation, values, position, columns, slopes, given, leaves)
    if (any(columns < 0)) then
       error stop 'operation_lagrangian: a condition on a face reads a derivative along space that the tuple of a &
            &point does not store'
    end if
    row_field  = 0
    row_degree = -1
    do k = 1, size(columns)
       if (leaves(2, k) /= FIRST_COORDINATE .and. leaves(3, k) > 0) then
          error stop 'operation_lagrangian: a condition on a face reads the values of the unknowns and their &
               &derivatives along time'
       end if
       if (abs(abs(slopes(k)) - 1.0_dp) > 1.0e-12_dp) cycle
       if (leaves(1, k) > row_field .or. (leaves(1, k) == row_field .and. leaves(3, k) > row_degree)) then
          row_field  = leaves(1, k)
          row_degree = leaves(3, k)
          row        = columns(k)
          sign       = slopes(k)
       end if
    end do
    if (row_field == 0) then
       error stop 'operation_lagrangian: a condition on a face determines one component, read with coefficient &
            &+1 or -1: of the last field declared among those so read, the one of highest order'
    end if
    slopes = slopes / sign
    given  = given / sign

  end subroutine face_relation

  !===================================================================!
  ! Returns the instant of a face at a time of the interval, to a
  ! relative 1e-12; a time that is not an instant stops the program
  !===================================================================!

  integer function face_instant(this, time)

    class(discretization)     , intent(in) :: this
    real(dp)                  , intent(in) :: time
    integer                                :: k

    face_instant = 0
    do k = 1, this % points % num_instants()
       if (abs(this % points % instant(k) - time) <= 1.0e-12_dp * max(1.0_dp, abs(time))) face_instant = k
    end do
    if (face_instant == 0) then
       error stop 'operation_lagrangian: a face condition is stated at a time that is not an instant'
    end if

  end function face_instant

  !===================================================================!
  ! Returns the gauge rows: for each condition on the time factor, the
  ! integral of one parent unknown over the region, at every moment
  ! after the history: the sum over the cells of the volume times the
  ! unknown's value, in place of the unknown's own row at the first
  ! cell. Projected on the cells, the unknown is its expansion in the
  ! basis, and the integral the sum over the nodes of each coefficient
  ! times the integral of its basis function, by the cells' quadrature.
  ! At the points of a method without elements, the equation of an
  ! unknown of time alone mu, the integral of the unknown p it gauges
  ! (integrated), is the same sum in the row of mu at the first cell,
  ! its own row: the law of p keeps its row at every cell, mu its
  ! reaction there, and mu's copies at the other cells are tied to it
  ! (time_alone_rows_of).
  !
  !      row of u at cell 1:   V_1 u_1 + V_2 u_2 + ... + V_n u_n = 0
  !      projected:            sum over p, k of (integral of phi_kp) u_kp = 0
  !      row of mu at cell 1:  V_1 p_1 + V_2 p_2 + ... + V_n p_n = 0
  !
  ! Invalid input: a condition on the time factor that is not such an
  ! integral.
  !===================================================================!

  subroutine gauge_rows_of(this, nm, history_last, graph, at, primary, rows, columns, weights)

    class(discretization)     , intent(in)  :: this
    integer                   , intent(in)  :: nm, history_last, at(:), primary(:)
    type(product_graph)       , intent(in)  :: graph
    integer , allocatable     , intent(out) :: rows(:), columns(:)
    real(dp), allocatable     , intent(out) :: weights(:)

    real(dp), allocatable :: whole(:,:)
    integer :: ncells, count, j, i, m, c, e, f, nk, k, q
    logical :: reacted

    ncells  = this % points % num_cells()
    reacted = allocated(this % integrated)
    if (.not. any([(this % condition(j) % manifold % is_time_factor(), j = 1, size(this % condition))]) &
         & .and. .not. reacted) then
       allocate(rows(0), columns(0), weights(0))
       return
    end if
    ! the integral of each basis function over the cells, or each
    ! point's volume
    nk = 1
    if (allocated(this % elements)) then
       nk = this % elements % num_coefficients()
       allocate(whole(0:nk - 1, ncells), source=0.0_dp)
       do e = 1, this % elements % num_cells()
          do i = 1, this % elements % num_nodes()
             c = this % elements % node(i, e)
             do q = 1, this % elements % num_quadrature_points()
                whole(:, c) = whole(:, c) + this % elements % weight(q, e) * this % elements % basis(0, :, i, q, e)
             end do
          end do
       end do
    else
       allocate(whole(0:0, ncells))
       do c = 1, ncells
          whole(0, c) = this % points % volume(c)
       end do
    end if
    count  = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_factor()) cycle
       count = count + size(this % condition(j) % equation) * (nm - history_last) * ncells * nk
    end do
    if (reacted) count = count + size(pack(this % integrated, this % integrated > 0)) * (nm - history_last) * ncells
    allocate(rows(count), columns(count), weights(count))
    e = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_factor()) cycle
       do i = 1, size(this % condition(j) % equation)
          associate (g => this % condition(j) % equation(i))
            if (.not. (g % is_integral() .and. g % is_unknown())) then
               error stop 'operation_lagrangian: a condition on the time factor is the integral of one &
                    &unknown over the region'
            end if
            f = g % index(1)
          end associate
          do m = history_last + 1, nm
             do c = 1, ncells
                do k = 0, nk - 1
                   e = e + 1
                   rows(e)    = at(graph % vertex_of(m, 1)) + primary(f) + 1
                   columns(e) = at(graph % vertex_of(m, c)) + this % rule % offset_of_field(f) + 1
                   if (k > 0) columns(e) = at(graph % vertex_of(m, c)) + this % coefficient_component(f, k, 0) + 1
                   weights(e) = whole(k, c)
                end do
             end do
          end do
       end do
    end do
    ! the equations of the unknowns of time alone, each in its own row
    if (reacted) then
       do f = 1, size(this % integrated)
          if (this % integrated(f) == 0) cycle
          do m = history_last + 1, nm
             do c = 1, ncells
                e = e + 1
                rows(e)    = at(graph % vertex_of(m, 1)) + primary(f) + 1
                columns(e) = at(graph % vertex_of(m, c)) + this % rule % offset_of_field(this % integrated(f)) + 1
                weights(e) = whole(0, c)
             end do
          end do
       end do
    end if

  end subroutine gauge_rows_of
end module operation_discretization
