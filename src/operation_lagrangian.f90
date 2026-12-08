!=====================================================================!
! Module that states the residual and the Lagrangian, continuous and
! discrete.
!
! Residual. Equations on a manifold, one entry per equation: a vector.
! The sum of two residuals is their conditions in the order summed.
!
! Lagrangian. A scalar: the objective J and each residual paired with
! its multiplier, a field on the residual's manifold with one
! component per equation, by the integral over that manifold, an
! integrated pairing (operation_pairing). The multiplier is an
! unknown of the Lagrangian, not of the residual.
! Pairing and stationarity are inverse in the multiplier; stationarity
! in the state is the adjoint residual, in the design the design
! condition.
!
!                   lambda * r, the integral over r's manifold
!    residual  ---------------------------------------->  Lagrangian
!        ^                                                    |
!        +-----------------------  grad  <--------------------+
!      dL/dlambda = r,  dL/dq = the adjoint residual,
!      dL/ds = the design condition
!
! A residual and a Lagrangian are not added: a vector and a scalar.
!
! Closure. Analysis closes on the cycle residual -> Lagrangian ->
! residual. The stationarity of a Lagrangian is residuals again, whose
! unknowns include its multipliers: the adjoint residual reads lambda,
! and the reaction of a joint is an unknown of the Euler-Lagrange
! residual of the bodies. These residuals pair again: a second-order
! adjoint is eta * grad L. So a multiplier may be an unknown of
! another residual, and a pairing requires dL/dlambda = r alone: the
! residual does not read its own multiplier.
!
! Discrete. Either, discretized on the points of a discrete manifold
! (the families of a chain along time, the derivative approximations
! along space), is the discrete residual or the discrete Lagrangian:
! the rows of each block of the chain (operation_residual_operator),
! the sources of every order of the expansion and, for a Lagrangian,
! of the adjoint, the data of its minimization, a minimand
! (operation_minimization). The two are one discretization; neither
! is the other.
!
!      continuous_residual R            continuous_lagrangian L
!            |  discretize                    |  discretize
!            v                                v
!      discrete_residual R_h            discrete_lagrangian L_h
!            |  minimize                      |  minimize
!            v                                v
!      its unknowns and their jets      the states and their jets, the
!                                       multipliers, the design and
!                                       its jet
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_lagrangian

  use iso_fortran_env                   , only : output_unit
  use util_precision                    , only : dp
  use operation_action                  , only : operation, contract, variation
  use operation_action                  , only : binding, bound_real_vector, bound_on
  use view_directed                     , only : directed_graph
  use graph_fractal                     , only : graph
  use view_directed_stored              , only : stored_directed_graph
  use field_calculus                    , only : field, FIELD_REAL
  use field_stored                      , only : stored_field, typed_field_domain
  use operation_stencil                 , only : stencil
  use operation_expression              , only : expression, euler_lagrange, multiplier, constant, jet_form, represented_component
  use operation_expression              , only : flux_form, coefficient_form, on_domain, paired
  use operation_expression              , only : operator(+), operator(-), operator(*), unknown, partial_derivative
  use operation_expression              , only : expression_vertex, VERTEX_LEAF, VERTEX_CONSTANT, ARGUMENT_STATE
  use operation_expression              , only : FIRST_COORDINATE
  use operation_expression              , only : ARGUMENT_COORDINATE
  use operation_expression              , only : ALONG_SEVERAL, orders_of
  use operation_expression              , only : ARGUMENT_DESIGN, total_derivative, partial_in_design, coordinate
  use operation_domain                  , only : continuous_domain, discrete_domain
  use util_derivative_terms             , only : max_subset_width, derivative_terms, mixed_partial, coefficient, symmetric_terms
  use util_derivative_terms             , only : value
  use util_derivative_terms             , only : operator(*)
  use token_identity                    , only : token
  use operation_field                   , only : continuous_field, discrete_field, WHOLE, TIME_FACE, TIME_FACTOR, SPACE_FACTOR
  use operation_field                   , only : SPACE_FACE, DESIGN_FACTOR, restriction, prolongation, monitor
  use operation_field                   , only : tuple_evaluation
  use operation_field                   , only : operator(+), union_shares, union_at, points_matched, discrete_support
  use view_expression                   , only : expression_view
  use operation_manifold                , only : continuous_manifold, discrete_manifold, points
  use operation_pairing                 , only : residual_term, integrated_pairing
  use operation_expansion               , only : expansion
  use operation_family                  , only : family, chain, enrichment, refinement
  use operation_weight                  , only : scheme_weight
  use operation_coupling                , only : weights_of, weights_terms
  use view_directed_connectivity        , only : connectivity_graph
  use view_read_write                   , only : bipartite_digraph, FIRST_PART, SECOND_PART
  use view_directed_product            , only : product_graph, FIRST_FACTOR, SECOND_FACTOR
  use operation_scheme_stencil          , only : derived_constraints
  use operation_derivative_approximation, only : derivative_approximation, element_quadrature, tested_at
  use operation_exchange                , only : exchange, state_summed_rows
  use util_verbosity                    , only : verbosity, set_verbosity
  use transform_partitioner             , only : breadth_first_partitioner, linear_partitioner
  use operation_minimizer               , only : minimizer, coarse_space, iterate_observer
  use operation_minimization            , only : minimand, march_state, block_facts, discrete_minimizer, minimizer_of
  use operation_minimization            , only : system_solution, rows_evaluated
  use operation_minimization            , only : PENALTY_AVERAGED, REFUSAL_BY_SHIFT, BFGS_START_STEP
  use operation_residual_operator       , only : residual_operator, projection, stationarities, chain_block, lower_bounds
  use operation_residual_operator       , only : shared_execution
  use operation_execution               , only : execution_plan
  use operation_execution_derivative    , only : execution_linearization
  use operation_execution_llvm          , only : llvm_backend
  use operation_execution_accumulation  , only : accumulation_partition
  use operation_residual_operator       , only : origin, HISTORY_MOMENTS, OWN_MOMENTS, EVERY_MOMENT
  use operation_residual_operator       , only : joined_rows, part_map
  use relation_correspondence           , only : many_to_one, one_to_one, identity

  implicit none

  private
  public :: continuous_residual, discrete_residual, continuous_lagrangian, discrete_lagrangian
  public :: minimize_together, joined_lagrangian, joined_residual
  public :: equidistribution

  interface joined_residual
     module procedure joined_discrete
     module procedure joined_pieces
  end interface joined_residual

  interface joined_lagrangian
     module procedure joined_discrete_lagrangians
     module procedure joined_lagrangian_pieces
  end interface joined_lagrangian
  public :: operator(+), operator(*), sum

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

  !-------------------------------------------------------------------!
  ! Type that models a condition as the discretization reads it: the
  ! equations of a law on a manifold, each a scalar field, its
  ! multiplier and whether it is paired, a law of a Lagrangian, and
  ! whether it is an inequality, each equation on the design factor at
  ! most zero, its multiplier nonnegative and zero where the equation
  ! is below zero. Formed from the laws of a residual, unpaired, or
  ! from the pairings of a Lagrangian. A law of the physics is
  ! discretized along time by its own chain.
  !-------------------------------------------------------------------!

  type :: stated_term

     type(continuous_manifold)              :: manifold
     type(continuous_field)   , allocatable :: equation(:)
     type(continuous_field)                 :: multiplier
     logical                                :: paired = .false.
     logical                                :: inequality = .false.
     type(chain)              , allocatable :: time

   contains

     procedure :: constrains_design

  end type stated_term

  ! The actions of a scheduled reverse sweep
  integer, parameter :: ACTION_RESTORE = 1, ACTION_ADVANCE = 2, ACTION_STORE = 3, ACTION_REVERSE = 4

  ! The kinds of a moment of a block, by which the placement of a
  ! condition chooses its row (placed_order): a moment of the history,
  ! the manifold's first instant as the block's own, a moment at which
  ! a relation of the family reads a component of the same moment, and
  ! any other
  integer, parameter :: MOMENT_HISTORY = 0, MOMENT_FIRST = 1, MOMENT_IMPLICIT = 2, MOMENT_EXPLICIT = 3

  !-------------------------------------------------------------------!
  ! Type that models the continuous residual: one or more conditions,
  ! each a list of equations, each a scalar field, on one manifold. A
  ! vector, one entry per equation. The sum of two residuals is the
  ! residual of their conditions in the order summed. The equations of
  ! a condition on a part of a manifold (a face at an instant, the
  ! time factor) read the unknowns of the parent. A condition declares
  ! its multiplier, a field on its manifold with one component per
  ! equation (multiplier), an unknown of the Lagrangian it is paired
  ! in and not of the residual it multiplies; it may be an unknown of
  ! another residual (closure, above). The unknowns of a residual are
  ! those its laws read, numbered as its manifold declares them; an
  ! unknown declared after them that no law reads is not its own.
  ! unknowns(read) names them, and those no law reads (not read), so
  ! that its printed formula shows the state it solves for and a state
  ! whose law is missing. Minimizing a residual returns its unknowns
  ! and their jets, whatever they denote, and no multiplier.
  !-------------------------------------------------------------------!

  type :: continuous_residual

     type(residual_term), allocatable :: term(:)
     ! the coarser tier this residual composes, the restrictions of
     ! the coarser's fields this one does not name, and the
     ! prolongations of this one's fields the coarser does not name
     ! (a continuous residual, stated unlimited, as the minimand's)
     class(*)                 , allocatable :: coarser
     type(restriction)        , allocatable :: restrictions(:)
     type(prolongation)       , allocatable :: prolongations(:)

   contains

     procedure :: discretize => residual_discretize
     procedure :: partition  => residual_partition
     procedure :: multiplier => residual_multiplier
     procedure :: unknowns   => residual_unknowns

  end type continuous_residual

  ! The residual of a finer tier composes its coarser tier through its
  ! constructor, and the coarser tier may compose its own:
  !
  !      lumped = continuous_residual(of=lumped_laws, coarser=centre_laws, prolongations=[...])
  !      parts  = continuous_residual(of=parts_laws, coarser=lumped, restrictions=[...])
  !
  ! The discrete image of the finer tier is the image of each tier on
  ! the finer tier's instants and chain, so that every march of it is
  ! predicted along the graded chain of its tiers
  interface continuous_residual
     module procedure create_continuous
     module procedure lagrangian_laws
     module procedure residual_composing_continuous
  end interface continuous_residual

  !-------------------------------------------------------------------!
  ! Type that models the continuous Lagrangian: a scalar, the objective
  ! J and the integrated pairings, each a residual of one condition
  ! paired with its multiplier by the integral over the condition's
  ! manifold: the total virtual work. Its stationarity in a multiplier
  ! is that condition, in the state the adjoint equation, and the
  ! multipliers are the sensitivities of J to their equalities.
  !
  !      L  =  J          +  lambda_r * r  +  lambda * g  +  ...
  !            objective     pairing          pairing
  !
  ! Every condition of a Lagrangian is paired, and a residual and a
  ! Lagrangian are not added. Two pairings on one multiplier are the
  ! pairing of the sum of their laws, lambda r_1 + lambda r_2 =
  ! lambda (r_1 + r_2), so that a law stated in parts by several
  ! Lagrangians, a part reading unknowns declared after the
  ! multiplier, has its rows once. Minimizing a Lagrangian returns the
  ! states and their jets, each multiplier under its name, and the
  ! design and its jet.
  !-------------------------------------------------------------------!

  type :: continuous_lagrangian

     type(integrated_pairing), allocatable :: pair(:)
     type(continuous_field)  , allocatable :: objective

   contains

     procedure :: discretize => lagrangian_discretize
     procedure :: partition  => lagrangian_partition
     procedure :: unknowns   => lagrangian_unknowns

  end type continuous_lagrangian

  ! The sums and the pairing read their arguments by class: an
  ! extension of a Lagrangian, a residual or a discrete Lagrangian
  ! enters as its parent does, and the result is of the parent's type.
  interface operator(+)
     module procedure residual_sum
     module procedure lagrangian_sum
     module procedure objective_sum
     module procedure discrete_sum
  end interface operator(+)

  interface operator(*)
     module procedure paired_term
  end interface operator(*)

  ! The sum of many Lagrangians at once, each pairing copied once
  interface sum
     module procedure lagrangian_sum_of
  end interface sum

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
  ! Type that models the state of the march of a join: the state of
  ! each part and, at the block in hand, each part's rows and the map
  ! of its unknowns into the join's
  !-------------------------------------------------------------------!

  type, extends(march_state) :: joined_state
     type(chain_state), allocatable :: part(:)
     type(chain_block), allocatable :: block(:)
     type(part_map)   , allocatable :: maps(:)
     ! the correspondence of each part's unknowns to the join's
     type(many_to_one), allocatable :: unknowns_joined(:)
  end type joined_state

  !-------------------------------------------------------------------!
  ! Type that models the equidistribution, a placement of the instants
  ! of a discrete image of L in place of their positions: the count of
  ! the instants of the manifold's image, the instants moved by
  ! minimize until the estimate of the error of the objective is the
  ! same over every step of the chain, the step density proportional to
  ! the local error density to the power 1/(p + 1), p the order of the
  ! step's family.
  !
  !      e(t)       ___/\_______/\___
  !      instants   |  |||  |  |||  |      denser where e(t) is
  !                                         larger
  !
  ! With a tolerance the count is free: the instants are as many as
  ! place the estimate within the tolerance, relative to the size of
  ! the objective, or of the design when the design is free, unless
  ! absolute. With a pool of families, each step's family is chosen
  ! from the pool with the instants (pool_iteration), to the least work
  ! within a tolerance, or to the least error at a work, a number of
  ! solves.
  !-------------------------------------------------------------------!

  type :: equidistribution
     real(dp)                  :: tolerance = 0.0_dp
     logical                   :: absolute  = .false.
     type(family), allocatable :: pool(:)
     integer                   :: work      = 0
     ! the decay rate sigma of the fastest mode, an expression of the
     ! state: with it, a family of the pool is chosen at a step only at
     ! a step length h with h max(sigma, 0) within its interval of
     ! absolute stability, so that n_f >= max(sigma, 0) / s_f
     type(continuous_field), allocatable :: stiffness
     ! the measure by which a family is chosen at a step: lagrangian, the
     ! stationary value of the pool's Lagrangian per unit time,
     ! w_f n_f + lambda a_f n_f^(-p_f), at the steps per unit time n_f
     ! after the stability bound; or accuracy, (1 + 1/p_f) w_f n_f, which
     ! equals it where the accuracy sets n_f and exceeds it by less than
     ! the factor 1 + 1/p_f where the stability does
     character(len=12) :: ranking = 'lagrangian'
  end type equidistribution

  !-------------------------------------------------------------------!
  ! Type that models the discretization of a residual or of a
  ! Lagrangian, which the discrete residual and the discrete Lagrangian
  ! both are: the equations of the whole manifold as one rule, the
  ! conditions on its parts, the points, and the derivative
  ! approximations along time (a chain of families) and along space (a
  ! derivative_approximation of an order: finite differences or finite
  ! volumes). minimize assembles one residual_operator per block of
  ! the chain over the block's instants, its stages and the cells, and
  ! solves the blocks in order.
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
  !
  ! The adjoint. Of a Lagrangian, its equations paired, minimize
  ! follows the forward sweep over the blocks by a reverse sweep: each
  ! block's jacobian at its solution, transposed, determines the
  ! multipliers of the block's rows from the differential of the
  ! objective and the multipliers the later blocks pass back through
  ! the block's history instants.
  !
  !      forward   block 1 --> block 2 --> ... --> block B
  !      reverse   block 1 <-- block 2 <-- ... <-- block B
  !                each block: its jacobian, transposed, against dJ and
  !                what the later blocks pass back
  !
  ! The multiplier of each equation at each instant is returned under
  ! the name the term declared; the multiplier of each face condition,
  ! the reaction, under its own name at the face's points; the
  ! multiplier of each condition on the time factor under its name at
  ! every cell of the instant; and the multiplier of the design
  ! condition under its name at every point. The reverse sweep forms
  ! the multiplier of each discrete row, the sensitivity of the
  ! objective to a unit perturbation of that row, its work; returned,
  ! it is over the measure of its law's manifold at the row
  ! (multipliers_assembled), the field of the pairing: the multiplier
  ! of an equation is the continuous adjoint at the instant, for a
  ! family marching by stages at the stages of the step into the
  ! instant, and the multiplier of a datum's row is the sensitivity to
  ! the datum itself. A design field is an unknown with a paired equation
  ! f - f_0 = 0 among the equations of the manifold: the multiplier of
  ! that equation at each instant is the sensitivity of the objective
  ! to the datum there, the functional derivative.
  !-------------------------------------------------------------------!

  type, extends(minimand) :: discretization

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
     ! the march of a design iteration with no objective and its
     ! hessian by the expansion: forward alone, the reverse sweep's
     ! source being zero (design_iteration)
     logical                                      :: forward_alone = .false.
     ! two images divide a checkpointed reverse sweep: image 2 solves
     ! the segments again, image 1 forms their multipliers; every
     ! image then owns every expansion
     logical                                      :: overlapped = .false.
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
     ! The multipliers of the inequalities on functionals of the state,
     ! one per inequality in the order stated, zero for one on the
     ! design alone: the reverse sweep adds each functional's
     ! differential times its multiplier to the objective's, the
     ! Lagrangian's, so that the multipliers of the design and their
     ! expansion are its gradient and its hessian in the design
     real(dp)                       , allocatable :: functional_weight(:)
     ! the placement of the instants, an equidistribution, minimize
     ! moving them; unallocated, the instants are the image's
     type(equidistribution)         , allocatable :: placement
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

     ! The minimization, the placement of the instants, the pool of
     ! families and the design
     procedure, private :: minimize_field
     procedure, private :: field_named
     procedure, private :: minimizer_paired
     procedure, private :: field_width
     procedure, private :: minimize_fields
     generic :: minimize => minimize_field, minimize_fields
     procedure, private :: continues
     procedure, private :: restates_march
     procedure, private :: time_disagreement
     procedure, private :: chain_of_enrichment
     procedure, private :: placement_iteration
     procedure, private :: placement_instants
     procedure, private :: design_disagreement
     procedure, private :: pool_iteration
     procedure, private :: curvature_errors
     procedure, private :: space_rows
     procedure, private :: lagrangian_differential
     procedure, private :: zero_at_design
     procedure, private :: elements_at_design
     procedure, private :: design_multipliers_of
     procedure, private :: design_laws_at
     procedure, private :: functional_laws
     procedure, private :: constrained_design
     procedure, private :: extrapolated
     procedure, private :: continues_history
     procedure, private :: place_design_multipliers
     procedure, private :: pinned_coordinates
     procedure, private :: check_representations
     procedure, private :: num_represented
     procedure, private :: block_positions

     ! The blocks, their rows, their faces and their adjoint
     procedure, private :: adjoint_block
     procedure, private :: adjoint_order
     procedure, private :: adjoint_rows
     procedure, private :: allocate_multipliers
     procedure, private :: block_extent
     procedure, private :: block_inputs
     procedure, private :: block_rows
     procedure, private :: completed_estimate
     procedure, private :: cell_owners
     procedure, private :: divides_points
     procedure, private :: alone_in_time
     procedure, private :: shares_expansions
     procedure, private :: divides_instants
     procedure, private :: expansion_order
     procedure, private :: expansion_source
     procedure, private :: expansion_owned
     procedure, private :: face_instant
     procedure, private :: face_row_moment
     procedure, private :: face_rows_of
     procedure, private :: natural_load
     procedure, private :: reads_normal
     procedure, private :: space_face_relation
     procedure, private :: face_relation
     procedure, private :: condition_relation
     procedure, private :: face_field
     procedure, private :: space_face_placement
     procedure, private :: segment_rows_of
     procedure, private :: open_line
     procedure, private :: whole_line
     procedure, private :: instances_divided
     procedure, private :: fixed_rows_of
     procedure, private :: gauge_rows_of
     procedure, private :: time_alone_rows_of
     procedure, private :: estimated_rates
     procedure, private :: gauged_unknowns
     procedure, private :: multipliers_of_order
     procedure, private :: owners_of_unknowns
     procedure, private :: pipelined
     procedure, private :: point_owners
     procedure, private :: point_rows
     procedure, private :: quadrature_nodes
     procedure, private :: instant_measure
     procedure, private :: row_measure
     procedure, private :: represented_measure
     procedure :: measure => multiplier_measure
     procedure, private :: scheduled_sweeps
     procedure, private :: shared_expansions_summed
     procedure, private :: solve_block
     procedure, private :: solve_rows
     procedure, private :: solved
     procedure, private :: wavefront_adjoint
     procedure, private :: wavefront_expansion
     procedure, private :: coefficient_component
     procedure, private :: leaf_axes
     procedure, private :: leaf_time_order
     procedure, private :: formed_components
     procedure, private :: points_on_face
     procedure, private :: points_on
     procedure, private :: points_shared
     procedure, private :: stored_order
     procedure, private :: placed_order
     procedure, private :: face_order
     procedure, private :: projected_nodes
     procedure, private :: site_jet
     procedure, private :: site_gradient
     procedure, private :: coefficient_derivative
     procedure, private :: fixed_coefficient
     procedure, private :: condition_rows
     procedure, private :: natural_condition
     procedure, private :: datum_sites
     procedure, private :: projected_datum
     ! The minimand, what the minimization reads
     procedure :: validate
     ! The laws and the unknowns they read, along the fields and along a
     ! block's points
     procedure :: law_incidence
     procedure :: jacobian_pattern
     procedure :: block_linearization
     procedure, private :: unknown_of_column
     procedure :: num_blocks           => march_blocks
     procedure :: history_of           => block_history
     procedure :: block_label
     procedure :: facts                => blocks_facts
     procedure :: unknown_owners       => owners_of_unknowns
     procedure :: begun                => march_begun
     procedure :: block_system         => march_block_system
     procedure :: written              => block_written
     procedure :: expansion_columns    => march_columns
     procedure :: expansion_right_side => march_expansion_side
     procedure :: march_solution       => march_solved
     procedure :: equation_pairing     => pairing_of_equations
     procedure :: adjoint_begun        => march_adjoint_begun
     procedure :: adjoint_right_side   => march_adjoint_side
     procedure :: adjoint_received     => march_adjoint_received
     procedure :: adjoint_placed       => march_adjoint_placed
     procedure :: adjoint_solution     => march_adjoint_solution
     procedure :: matched              => predictor_matched_to
     procedure :: restricted_estimates => march_estimates_restricted
     procedure :: restricted           => march_history_restricted
     procedure :: prolonged            => march_solution_prolonged
     procedure :: spanning             => march_coarse_space
     procedure :: monitoring           => march_monitoring
     procedure, private :: blocks_checked
     procedure, private :: rows_design
     procedure, private :: solution_columns
     procedure, private :: multipliers_assembled
     procedure, private :: scheduled_march
     procedure, private :: wavefront_march
     procedure, private :: adjoint_right_side_of
     procedure, private, non_overridable :: part_added
     procedure, private, non_overridable :: joined_checked
     procedure, private, non_overridable :: joined_march
     procedure, private, non_overridable :: free_design
     procedure, private, non_overridable :: joined_zero_at_design
     procedure, private, non_overridable :: joined_objective
     procedure, private, non_overridable :: joined_begun
     procedure, private, non_overridable :: joined_block_system
     procedure, private, non_overridable :: joined_maps
     procedure, private, non_overridable :: declaration_of
     procedure, private, non_overridable :: neighbour_of
     procedure, private, non_overridable :: joined_written
     procedure, private, non_overridable :: joined_expansion_side
     procedure, private, non_overridable :: joined_solved
     procedure, private, non_overridable :: joined_adjoint_begun
     procedure, private, non_overridable :: shares_of_unions
     procedure, private, non_overridable :: joined_adjoint_side
     procedure, private, non_overridable :: joined_adjoint_received
     procedure, private, non_overridable :: joined_adjoint_placed
     procedure, private, non_overridable :: joined_adjoint_solution
     procedure, private, non_overridable :: joined_solution
     procedure, private, non_overridable :: solution_completed
     procedure, private, non_overridable :: block_quadrature
  end type discretization

  !-------------------------------------------------------------------!
  ! Type that models the discrete residual: a residual discretized,
  ! whose minimization returns its unknowns and their jets
  !-------------------------------------------------------------------!

  type, extends(discretization) :: discrete_residual
  end type discrete_residual

  ! The discrete residual of a finer tier, composing its coarser tier
  ! and the maps between them:
  !
  !      R_II = discrete_residual(of=R_h, coarser=P_h, restrictions=[...], prolongations=[...])
  !
  ! and a coarser tier composed of its own, R_III of R_II of R_I, the
  ! graded chain each march of R_III predicts its blocks along
  interface discrete_residual
     module procedure residual_composing
  end interface discrete_residual

  !-------------------------------------------------------------------!
  ! Type that models the discrete Lagrangian: a Lagrangian discretized,
  ! whose minimization returns the states and their jets, the
  ! multipliers, and the design and its jet; its disagreement with
  ! another discretization estimates the error of the objective
  !-------------------------------------------------------------------!

  type, extends(discretization) :: discrete_lagrangian
     ! the terms as stated, each with its chain: the sum of two
     ! discrete Lagrangians is the image of all their terms
     type(stated_term), allocatable :: stated(:)
   contains
     procedure :: disagreement
     procedure, private :: image_of
  end type discrete_lagrangian

  ! The discrete Lagrangian of a finer tier, composing its coarser tier
  ! and the maps between them, as the discrete residual composes its
  interface discrete_lagrangian
     module procedure lagrangian_composing
  end interface discrete_lagrangian

  !-------------------------------------------------------------------!
  ! Type that models a member of an iteration on a design: a discrete
  ! Lagrangian on one manifold, an iterate of its own or a part of the
  ! join an iterate is, and the iterate whose march solves it
  !-------------------------------------------------------------------!

  type :: design_member
     class(discretization), pointer :: one     => null()
     integer                        :: iterate = 0
  end type design_member

  !-------------------------------------------------------------------!
  ! Type that models the observer of a block's iterates that follows
  ! the rate of each monitor over the block: each monitor's field at
  ! the block's last instant, from the iterate, against its value at
  ! the last instant of the history, over the time between them
  !
  !      rate = (phi(t_b; x) - phi(t_a)) / (t_b - t_a)
  !
  ! phi summed over the cells of the instant
  !-------------------------------------------------------------------!

  type, extends(iterate_observer) :: block_monitor
     character(len=64)     , allocatable :: names(:)
     type(tuple_evaluation), allocatable :: jets(:)
     ! the value of each monitor at the history's last instant
     real(dp)              , allocatable :: before(:)
     ! the offset of each cell's tuple in the block's unknowns at its
     ! last instant, and the tuple's width
     integer               , allocatable :: base(:)
     integer                             :: stride = 0
     ! each cell's position at the last instant, and the design
     real(dp)              , allocatable :: positions(:,:), design(:)
     real(dp)                            :: t_a = 0.0_dp, t_b = 0.0_dp
   contains
     procedure :: observed => block_monitor_observed
  end type block_monitor

contains

  !===================================================================!
  ! Creates a term: the equations on a manifold; with inequality, on
  ! the design factor, each equation at most zero. Invalid input: an
  ! equation that is not a scalar field, or one on neither the
  ! manifold nor its parent; an inequality on another part.
  !===================================================================!

  function create_continuous(manifold, equations, inequality) result(this)

    class(continuous_manifold), intent(in)           :: manifold
    type(continuous_field)    , intent(in)           :: equations(:)
    logical                   , intent(in), optional :: inequality
    type(continuous_residual)                        :: this

    integer            :: k
    character(len=250) :: message

    allocate(this % term(1))
    this % term(1) % manifold = manifold
    this % term(1) % equation = equations
    if (present(inequality)) this % term(1) % inequality = inequality
    if (this % term(1) % inequality .and. .not. manifold % is_design_factor()) then
       error stop 'operation_lagrangian: an inequality is a condition on the design factor'
    end if
    do k = 1, size(equations)
       ! a smooth maximum of several components is a scalar
       if (equations(k) % num_components() /= 1 .and. .not. equations(k) % weight > 0.0_dp) then
          write(message,'(a,i0,a,i0)') 'operation_lagrangian: an equation is a scalar field; equation ', &
               & k, ' has components = ', equations(k) % num_components()
          error stop trim(message)
       end if
       if (.not. (manifold % same_support(equations(k) % on) .or. manifold % parent % matches(equations(k) % on))) then
          write(message,'(a,i0,a)') 'operation_lagrangian: equation ', k, ' is a field on neither the &
               &manifold given nor its parent'
          error stop trim(message)
       end if
    end do

  end function create_continuous

  !===================================================================!
  ! Creates the laws of a Lagrangian, its stationarity in its
  ! multipliers: the law of each pairing unpaired, in the order of the
  ! pairings, the laws paired with one multiplier summed in the place
  ! of the first (united_terms), so that the i-th equation of the
  ! physics is the row of the i-th unknown, as in the Lagrangian.
  ! Minimizing them returns the state that minimizing the Lagrangian
  ! returns, without the multipliers and without the adjoint's sweep.
  ! The objective, a function of the state, enters no law.
  !
  !      L = J + lambda r_1 + mu g + lambda r_2  ->  R = [r_1 + r_2, g]
  !===================================================================!

  function lagrangian_laws(L) result(this)

    class(continuous_lagrangian), intent(in) :: L
    type(continuous_residual)                :: this

    type(stated_term), allocatable :: united(:)
    character(len=32), allocatable :: names(:)
    integer                        :: physics, k

    call united_terms(stated_pairs(L % pair), united, physics, names)
    allocate(this % term(size(united)))
    do k = 1, size(united)
       this % term(k) % manifold   = united(k) % manifold
       this % term(k) % equation   = united(k) % equation
       this % term(k) % inequality = united(k) % inequality
    end do

  end function lagrangian_laws

  !===================================================================!
  ! Returns the sum of two residuals: the conditions of both in the
  ! order summed
  !===================================================================!

  function residual_sum(a, b) result(this)

    class(continuous_residual), intent(in) :: a, b
    type(continuous_residual)              :: this

    this % term = [a % term, b % term]

  end function residual_sum

  !===================================================================!
  ! Returns the sum of two Lagrangians: the pairings of both in the
  ! order summed, and the objective of either; two objectives stop the
  ! program
  !===================================================================!

  function lagrangian_sum(a, b) result(this)

    class(continuous_lagrangian), intent(in) :: a, b
    type(continuous_lagrangian)              :: this

    this % pair = [a % pair, b % pair]
    if (allocated(a % objective) .and. allocated(b % objective)) then
       error stop 'operation_lagrangian: one objective enters the Lagrangian'
    end if
    if (allocated(a % objective)) this % objective = a % objective
    if (allocated(b % objective)) this % objective = b % objective

  end function lagrangian_sum

  !===================================================================!
  ! Returns the sum of Lagrangians: the pairings of all in the order
  ! summed, each copied once, and the objective of one of them; two
  ! objectives stop the program. A sum taken a term at a time copies
  ! the pairings before each term again, so that n terms copy the
  ! first n times.
  !
  !      sum([L_1, L_2, L_3])   =   (L_1 + L_2) + L_3
  !===================================================================!

  function lagrangian_sum_of(terms) result(this)

    class(continuous_lagrangian), intent(in) :: terms(:)
    type(continuous_lagrangian)              :: this

    integer :: k, n

    n = 0
    do k = 1, size(terms)
       if (allocated(terms(k) % pair)) n = n + size(terms(k) % pair)
    end do
    allocate(this % pair(n))
    n = 0
    do k = 1, size(terms)
       if (allocated(terms(k) % pair)) then
          this % pair(n + 1:n + size(terms(k) % pair)) = terms(k) % pair
          n = n + size(terms(k) % pair)
       end if
       if (.not. allocated(terms(k) % objective)) cycle
       if (allocated(this % objective)) error stop 'operation_lagrangian: one objective enters the Lagrangian'
       this % objective = terms(k) % objective
    end do

  end function lagrangian_sum_of

  !===================================================================!
  ! Returns the objective added to a Lagrangian, J + lambda * r: a
  ! scalar field, the integral of a function of the state over the
  ! manifold, or the smooth maximum of several. Invalid input: a field
  ! that is neither, or a Lagrangian with an objective already.
  !===================================================================!

  function objective_sum(objective, lagrangian) result(this)

    type(continuous_field)      , intent(in) :: objective
    class(continuous_lagrangian), intent(in) :: lagrangian
    type(continuous_lagrangian)              :: this

    if (.not. objective % is_integral()) then
       error stop 'operation_lagrangian: the objective is the integral of a field over the manifold, or its &
            &smooth maximum'
    end if
    if (objective % num_components() /= 1 .and. .not. objective % weight > 0.0_dp) then
       error stop 'operation_lagrangian: the objective is the integral of a scalar field'
    end if
    if (allocated(lagrangian % objective)) then
       error stop 'operation_lagrangian: one objective enters the Lagrangian'
    end if
    this = lagrangian
    this % objective = objective

  end function objective_sum

  !===================================================================!
  ! Returns the multiplier of a residual of one condition, declared by
  ! its law (operation_pairing): a field on the law's manifold with one
  ! component per equation, an unknown of the Lagrangian it is paired
  ! in, not of the residual, which is unchanged. Invalid input: a
  ! residual of several terms, or the name of one of the law's
  ! unknowns.
  !===================================================================!

  function residual_multiplier(this, name, arguments) result(lambda)

    class(continuous_residual), intent(in)           :: this
    character(len=*)          , intent(in)           :: name
    type(continuous_field)    , intent(in), optional :: arguments(:)
    type(continuous_field)                           :: lambda

    if (size(this % term) /= 1) then
       error stop 'operation_lagrangian: a multiplier is declared by one term; declare it before summing'
    end if
    lambda = this % term(1) % multiplier(name, arguments)

  end function residual_multiplier

  !===================================================================!
  ! Returns the pairing lambda * g, a Lagrangian of one integrated
  ! pairing (operation_pairing): the integral over the residual's
  ! manifold of the multiplier times the equations. The multiplier
  ! joins the unknowns of the Lagrangian; the residual's are unchanged,
  ! and it may be an unknown of another residual, as the adjoint
  ! residual's lambda is. Invalid input: a residual of several terms,
  ! or a pair the integrated pairing refuses.
  !===================================================================!

  function paired_term(lambda, g) result(this)

    type(continuous_field)     , intent(in) :: lambda
    class(continuous_residual) , intent(in) :: g
    type(continuous_lagrangian)             :: this

    if (size(g % term) /= 1) then
       error stop 'operation_lagrangian: a multiplier pairs with one term; pair each term before summing'
    end if
    this % pair = [integrated_pairing(lambda, g % term(1))]

  end function paired_term

  !===================================================================!
  ! Returns the laws of a residual as the discretization reads them,
  ! unpaired, each discretized along time by the chain given
  !===================================================================!

  function stated_laws(term, time) result(stated)

    type(residual_term), intent(in)           :: term(:)
    type(chain)        , intent(in), optional :: time
    type(stated_term)                         :: stated(size(term))

    integer :: k

    do k = 1, size(term)
       stated(k) % manifold   = term(k) % manifold
       stated(k) % equation   = term(k) % equation
       stated(k) % inequality = term(k) % inequality
       if (present(time)) stated(k) % time = time
    end do

  end function stated_laws

  !===================================================================!
  ! Marks the unknowns a field reads, numbered as its manifold declares
  ! them: reads(f) where the f-th is read and f is within reads, and
  ! highest raised to the highest read, within reads or past it. Its
  ! components are read, and of an integral or a smooth maximum the
  ! integrand.
  !===================================================================!

  subroutine mark_reads(field, reads, highest)

    type(continuous_field), intent(in)    :: field
    logical               , intent(inout) :: reads(:)
    integer               , intent(inout) :: highest

    integer :: c

    do c = 1, size(field % component)
       call marked(field % component(c))
    end do
    if (allocated(field % integrand)) then
       do c = 1, size(field % integrand)
          call marked(field % integrand(c))
       end do
    end if

  contains

    subroutine marked(form)

      type(expression), intent(in) :: form

      integer :: f

      do f = 1, form % num_fields()
         if (form % highest_order_read(f) < 0) cycle
         highest = max(highest, f)
         if (f <= size(reads)) reads(f) = .true.
      end do

    end subroutine marked

  end subroutine mark_reads

  !===================================================================!
  ! Marks the unknowns the laws read, and the objective where present,
  ! among those the manifold of the physics, term physics, declares:
  ! reads(f) where the f-th is read, nf the highest read, within reads
  ! or past it. A pullback is read whether or not a law reads it: its
  ! value is that of the unknown it pulls back, and its row is the
  ! row of that unknown, to which the law paired with the pullback
  ! here adds, a zero where the physics of this manifold adds none.
  !===================================================================!

  subroutine read_unknowns(term, physics, reads, nf, objective)

    type(stated_term)     , intent(in)              :: term(:)
    integer               , intent(in)              :: physics
    logical, allocatable  , intent(out)             :: reads(:)
    integer               , intent(out)             :: nf
    type(continuous_field), intent(in)   , optional :: objective

    integer :: k, i, f

    allocate(reads(term(physics) % manifold % num_unknowns), source=.false.)
    nf = 0
    do k = 1, size(term)
       do i = 1, size(term(k) % equation)
          call mark_reads(term(k) % equation(i), reads, nf)
       end do
    end do
    if (present(objective)) call mark_reads(objective, reads, nf)
    associate (m => term(physics) % manifold)
      if (allocated(m % pulled_back)) then
         do f = 1, min(size(reads), size(m % pulled_back))
            if (.not. m % pulled_back(f)) cycle
            reads(f) = .true.
            nf       = max(nf, f)
         end do
      end if
    end associate

  end subroutine read_unknowns

  !===================================================================!
  ! Returns whether a term is a representation law: on the whole
  ! manifold, every equation of the form D^b u - u_(b)
  !===================================================================!

  logical function represents(t)

    type(stated_term), intent(in) :: t

    integer :: i

    represents = .false.
    if (t % manifold % part /= WHOLE) return
    represents = all([(represented_component(t % equation(i) % graph(1)) /= 0, i = 1, size(t % equation))])

  end function represents

  !===================================================================!
  ! Returns the terms with the terms of the physics united into one.
  ! The terms of the physics are those on the whole manifold that are
  ! not representation laws. The united term takes the place of the
  ! first of them, at index physics, or physics is 0 where none is
  ! stated. Its equations are those of each term in the order stated,
  ! and the i-th equation is the row of the i-th unknown. names(i) is
  ! the multiplier the i-th equation is paired with, blank where
  ! unpaired, and of_term(i) the term it is stated in. Its manifold is
  ! the latest copy among the terms', the one that declares the most
  ! unknowns. Every other term keeps its order.
  !
  ! Two terms paired with one multiplier, of one declaration, are the
  ! pairing of the sum of their equations: the equations of the later
  ! term are added to those of the earlier, in its place, so that a
  ! Lagrangian of several pairings on one multiplier has the rows of
  ! the multiplier's law once. An equation of a later term that is the
  ! constant zero adds nothing, lambda r + lambda 0 = lambda r.
  !
  !      L = lambda r_1 + lambda r_2  =  lambda (r_1 + r_2)
  !
  ! Invalid input: terms of the physics on two manifolds; two terms on
  ! one multiplier of different counts of equations, or discretized
  ! along time by different chains.
  !
  !      L = lambda_1 r_1 + lambda_2 r_2 + lambda_c r_c + mu r_ic
  !      united    r_1  r_2  r_c     names  lambda_1  lambda_2  lambda_c
  !      then      r_ic, a condition
  !===================================================================!

  subroutine united_terms(stated, term, physics, names, of_term)

    type(stated_term), intent(in)                         :: stated(:)
    type(stated_term), intent(out), allocatable           :: term(:)
    integer          , intent(out)                        :: physics
    character(len=32), intent(out), allocatable           :: names(:)
    integer          , intent(out), allocatable, optional :: of_term(:)

    type(continuous_field), allocatable :: equation(:)
    logical               , allocatable :: of_physics(:)
    integer               , allocatable :: first(:), offset(:)
    type(stated_term)                   :: united
    integer                             :: k, i, j, m, n, latest

    allocate(of_physics(size(stated)), first(size(stated)), offset(size(stated)))
    do k = 1, size(stated)
       of_physics(k) = stated(k) % manifold % part == WHOLE .and. .not. represents(stated(k))
    end do
    physics = 0
    allocate(names(0))
    if (present(of_term)) allocate(of_term(0))
    if (.not. any(of_physics)) then
       term = stated
       return
    end if
    physics = findloc(of_physics, .true., dim=1)
    latest  = physics
    n = 0
    do k = 1, size(stated)
       if (.not. of_physics(k)) cycle
       if (.not. stated(k) % manifold % identity % matches(stated(physics) % manifold % identity)) then
          error stop 'operation_lagrangian: the terms of the physics lie on one manifold'
       end if
       if (stated(k) % manifold % num_unknowns > stated(latest) % manifold % num_unknowns) latest = k
       ! the first term paired with the multiplier of this one, whose
       ! place its equations take
       first(k) = k
       do m = 1, k - 1
          if (.not. of_physics(m)) cycle
          if (.not. (stated(m) % paired .and. stated(k) % paired)) cycle
          if (.not. stated(m) % multiplier % declaration % matches(stated(k) % multiplier % declaration)) cycle
          if (size(stated(m) % equation) /= size(stated(k) % equation)) then
             error stop 'operation_lagrangian: the terms paired with one multiplier state one equation for each of &
                  &its components'
          end if
          if (allocated(stated(m) % time) .neqv. allocated(stated(k) % time)) then
             error stop 'operation_lagrangian: the terms paired with one multiplier are discretized along time by &
                  &one chain'
          end if
          if (allocated(stated(m) % time)) then
             if (.not. (stated(m) % time == stated(k) % time)) then
                error stop 'operation_lagrangian: the terms paired with one multiplier are discretized along time by &
                     &one chain'
             end if
          end if
          first(k) = m
          exit
       end do
       if (first(k) /= k) cycle
       offset(k) = n
       n = n + size(stated(k) % equation)
    end do
    deallocate(names)
    allocate(equation(n), names(n))
    do k = 1, size(stated)
       if (.not. of_physics(k)) cycle
       do i = 1, size(stated(k) % equation)
          j = offset(first(k)) + i
          if (first(k) /= k) then
             if (.not. constant_zero(stated(k) % equation(i))) equation(j) = equation(j) + stated(k) % equation(i)
             cycle
          end if
          equation(j) = stated(k) % equation(i)
          names(j)    = ''
          if (stated(k) % paired) names(j) = stated(k) % multiplier % name
          if (present(of_term)) of_term = [of_term, k]
       end do
    end do
    united            = stated(physics)
    united % manifold = stated(latest) % manifold
    united % equation = equation
    united % paired   = all(pack(stated % paired, of_physics))
    allocate(term(size(stated) - count(of_physics) + 1))
    i = 0
    do k = 1, size(stated)
       if (of_physics(k) .and. k /= physics) cycle
       i = i + 1
       if (k == physics) then
          term(i) = united
       else
          term(i) = stated(k)
       end if
    end do

  end subroutine united_terms

  !===================================================================!
  ! Returns whether an equation is the constant zero: one component,
  ! one vertex, a constant of value zero, and no integral
  !===================================================================!

  logical function constant_zero(equation)

    type(continuous_field), intent(in) :: equation

    type(expression_vertex), allocatable :: vertices(:)

    constant_zero = .false.
    if (allocated(equation % integrand) .or. equation % is_integral()) return
    if (size(equation % component) /= 1) return
    vertices = equation % component(1) % vertices()
    if (size(vertices) /= 1) return
    constant_zero = vertices(1) % kind == VERTEX_CONSTANT .and. vertices(1) % coefficient == 0.0_dp

  end function constant_zero

  !===================================================================!
  ! Returns the unknowns the manifold of the physics declares, each
  ! name once, in the order declared: read, those the laws read, the
  ! state minimizing returns; not read, those no law reads, an unknown
  ! of another residual or of the Lagrangian alone, or a state whose
  ! law is missing. The physics is the terms on the whole manifold
  ! that are not representation laws, united into one (united_terms);
  ! without one, none.
  !
  !      declared   u  theta  lambda      laws read  u  theta
  !      read       u  theta              not read   lambda
  !===================================================================!

  function declared_unknowns(stated, read, objective) result(names)

    type(stated_term)     , intent(in)           :: stated(:)
    logical               , intent(in)           :: read
    type(continuous_field), intent(in), optional :: objective
    character(len=32)     , allocatable          :: names(:)

    type(stated_term)     , allocatable :: term(:)
    character(len=32)     , allocatable :: paired_with(:)
    logical               , allocatable :: reads(:)
    integer                             :: physics, nf, f

    allocate(names(0))
    call united_terms(stated, term, physics, paired_with)
    if (physics == 0) return
    call read_unknowns(term, physics, reads, nf, objective)
    associate (declared => term(physics) % manifold % unknown_name)
      do f = 1, size(reads)
         if (reads(f) .neqv. read) cycle
         if (any(names == declared(f))) cycle
         names = [names, declared(f)]
      end do
    end associate

  end function declared_unknowns

  !===================================================================!
  ! Returns the pairings of a Lagrangian as the discretization reads
  ! them: each law with its multiplier, paired, each discretized along
  ! time by the chain given
  !===================================================================!

  function stated_pairs(pair, time) result(stated)

    type(integrated_pairing), intent(in)           :: pair(:)
    type(chain)             , intent(in), optional :: time
    type(stated_term)                              :: stated(size(pair))

    integer :: k

    do k = 1, size(pair)
       associate (p => pair(k) % integrand)
         stated(k) % manifold   = p % law % manifold
         stated(k) % equation   = p % law % equation
         stated(k) % inequality = p % law % inequality
         stated(k) % multiplier = p % multiplier
         stated(k) % paired     = .true.
       end associate
       if (present(time)) stated(k) % time = time
    end do

  end function stated_pairs

  !===================================================================!
  ! Returns the count of the equations of the representation laws
  ! paired with a multiplier
  !===================================================================!

  pure integer function num_represented(this)

    class(discretization)     , intent(in) :: this

    integer :: r

    num_represented = 0
    if (.not. allocated(this % representation)) return
    do r = 1, size(this % representation)
       num_represented = num_represented + size(this % representation(r) % equation)
    end do

  end function num_represented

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

  subroutine discretized(image, stated, points, space, placement, objective)

    class(discretization)          , intent(inout)        :: image
    type(stated_term)              , intent(in)           :: stated(:)
    type(discrete_manifold)        , intent(in)           :: points
    class(derivative_approximation), intent(in), optional :: space
    type(equidistribution)         , intent(in), optional :: placement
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
          if (present(placement)) then
             error stop 'operation_lagrangian: an equidistribution places the instants of laws of one chain'
          end if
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
            representation(k) = represents(t)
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
         call mark_reads(t % equation(i), read_by, highest)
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
    if (present(placement)) then
       if (.not. allocated(time)) then
          error stop 'operation_lagrangian: an equidistribution places instants; the manifold has no time'
       end if
       if (.not. allocated(image % objective)) then
          error stop 'operation_lagrangian: an equidistribution places the instants by the error of the objective; &
               &the Lagrangian has none'
       end if
       image % placement = placement
    end if
    image % formed = .true.

  end subroutine discretized

  !===================================================================!
  ! Returns the discrete residual: the residual discretized on the
  ! points, the derivatives along time by a chain of families and
  ! along space by a derivative approximation
  !===================================================================!

  recursive function residual_discretize(this, points, time, space) result(image)

    class(continuous_residual)     , intent(in)           :: this
    type(discrete_manifold)        , intent(in)           :: points
    type(chain)                    , intent(in), optional :: time
    class(derivative_approximation), intent(in), optional :: space
    type(discrete_residual)                               :: image

    call discretized(image, stated_laws(this % term, time), points, space)
    ! the coarser tier on the same instants and the same chain, and the
    ! maps between the two
    if (allocated(this % coarser)) then
       select type (coarser => this % coarser)
       type is (continuous_residual)
          allocate(image % coarser, source=coarser % discretize(instants_matched(coarser, points), time))
       class default
          error stop 'operation_lagrangian: the coarser tier of a continuous residual is a continuous residual'
       end select
       image % restrictions  = this % restrictions
       image % prolongations = this % prolongations
    end if

  end function residual_discretize

  !===================================================================!
  ! Returns a residual composing its coarser tier: the laws of, with
  ! the coarser residual whose solution at each block begins its own,
  ! the restrictions of the coarser's fields it does not name, and the
  ! prolongations of its fields the coarser does not name, none where
  ! absent. The coarser tier is discretized with it, on its instants
  ! and its chain; a coarser tier of a region or a design is stated
  ! with its own points, at the discrete level (residual_composing).
  !===================================================================!

  function residual_composing_continuous(of, coarser, restrictions, prolongations) result(this)

    class(continuous_residual), intent(in)           :: of
    class(continuous_residual), intent(in)           :: coarser
    type(restriction)         , intent(in), optional :: restrictions(:)
    type(prolongation)        , intent(in), optional :: prolongations(:)
    type(continuous_residual)                        :: this

    this % term = of % term
    allocate(this % coarser, source=coarser)
    if (present(restrictions)) then
       this % restrictions = restrictions
    else
       allocate(this % restrictions(0))
    end if
    if (present(prolongations)) then
       this % prolongations = prolongations
    else
       allocate(this % prolongations(0))
    end if

  end function residual_composing_continuous

  !===================================================================!
  ! Returns the points of a coarser tier's manifold at the instants of
  ! the finer tier's points: its whole manifold, of time alone,
  ! discretized at as many instants, and those instants set to the
  ! finer's. Invalid input: a coarser tier whose manifold has a region
  ! or a design, whose points the finer's do not imply.
  !===================================================================!

  function instants_matched(coarser, finer) result(image)

    class(continuous_residual), intent(in) :: coarser
    type(discrete_manifold)   , intent(in) :: finer
    type(discrete_manifold)                :: image

    integer :: k

    do k = 1, size(coarser % term)
       if (coarser % term(k) % manifold % part == WHOLE) exit
    end do
    if (k > size(coarser % term)) error stop 'operation_lagrangian: no term states the coarser tier''s equations &
         &on its whole manifold'
    associate (whole => coarser % term(k) % manifold)
      if (whole % with_space .or. whole % with_design .or. .not. whole % with_time) then
         error stop 'operation_lagrangian: a coarser tier of a region or a design is discretized by its own points; &
              &compose it at the discrete level'
      end if
      image = whole % discretize(time=points(finer % num_instants()))
    end associate
    call image % set_instants(finer % instant)

  end function instants_matched

  !===================================================================!
  ! Returns a discrete residual composing its coarser tier: the
  ! residual of, with the coarser minimand whose solution at each block
  ! begins its own, the restrictions of the coarser's fields it does not
  ! name, and the prolongations of its fields the coarser does not name,
  ! none where absent. A march of the result is predicted by the
  ! coarser tier, and by that tier's own coarser one, with no predictor
  ! stated to its minimizer. Invalid input: a residual of an extension
  ! of the discrete residual, whose components the result would drop.
  !===================================================================!

  function residual_composing(of, coarser, restrictions, prolongations) result(image)

    class(discrete_residual), intent(in)           :: of
    class(minimand)         , intent(in)           :: coarser
    type(restriction)       , intent(in), optional :: restrictions(:)
    type(prolongation)      , intent(in), optional :: prolongations(:)
    type(discrete_residual)                        :: image

    select type (of)
    type is (discrete_residual)
       image = of
    class default
       error stop 'operation_lagrangian: a discrete residual composes its coarser tier as a discrete residual'
    end select
    if (allocated(image % coarser)) deallocate(image % coarser)
    allocate(image % coarser, source=coarser)
    if (present(restrictions)) then
       image % restrictions = restrictions
    else
       allocate(image % restrictions(0))
    end if
    if (present(prolongations)) then
       image % prolongations = prolongations
    else
       allocate(image % prolongations(0))
    end if

  end function residual_composing

  !===================================================================!
  ! Returns a discrete Lagrangian composing its coarser tier, as
  ! residual_composing composes a residual's. Invalid input: a
  ! Lagrangian of an extension of the discrete Lagrangian.
  !===================================================================!

  function lagrangian_composing(of, coarser, restrictions, prolongations) result(image)

    class(discrete_lagrangian), intent(in)           :: of
    class(minimand)           , intent(in)           :: coarser
    type(restriction)         , intent(in), optional :: restrictions(:)
    type(prolongation)        , intent(in), optional :: prolongations(:)
    type(discrete_lagrangian)                        :: image

    select type (of)
    type is (discrete_lagrangian)
       image = of
    class default
       error stop 'operation_lagrangian: a discrete Lagrangian composes its coarser tier as a discrete Lagrangian'
    end select
    if (allocated(image % coarser)) deallocate(image % coarser)
    allocate(image % coarser, source=coarser)
    if (present(restrictions)) then
       image % restrictions = restrictions
    else
       allocate(image % restrictions(0))
    end if
    if (present(prolongations)) then
       image % prolongations = prolongations
    else
       allocate(image % prolongations(0))
    end if

  end function lagrangian_composing

  !===================================================================!
  ! Returns the residual on each part of a partition of its manifold
  ! (manifold_partition), the restriction of each term: a law on the
  ! whole manifold is a law on each part; a condition on a face of time,
  ! or on a face of the region along another coordinate than the cuts',
  ! is on that face of each part, and one on a face along the cuts'
  ! coordinate on that face of the part whose end it is; a law on the
  ! region's factor is on each part's region, a condition on the time
  ! factor or an inequality on the design the first part's, stated once,
  ! and a pin of the design every part's (term_restricted). The parts
  ! declare the unknowns of the manifold in its order, so that each
  ! equation reads them on a part as it read them on the whole, the
  ! equation itself unchanged. At each cut the pullback of the later
  ! part makes the field continuous, and the join of the parts' images
  ! balances its flux there (joined_pieces): the parts' rows add to the
  ! whole's.
  !
  !      R on B  ->  R_p on B_p,    sum over p of R_p = R
  !
  ! Invalid input: parts not cut from the manifold of every term; an
  ! equation that integrates over a factor, whose sum over the parts is
  ! not stated; a condition where faces of the region meet.
  !===================================================================!

  function residual_partition(this, parts) result(pieces)

    class(continuous_residual), intent(in)  :: this
    type(continuous_manifold) , intent(in)  :: parts(:)
    type(continuous_residual) , allocatable :: pieces(:)

    type(residual_term), allocatable :: taken(:)
    type(residual_term)              :: t
    integer                          :: p, k
    logical                          :: on_part

    if (size(parts) < 1) error stop 'operation_lagrangian: a partition has one part at least'
    allocate(pieces(size(parts)))
    do p = 1, size(parts)
       allocate(taken(0))
       do k = 1, size(this % term)
          call term_restricted(this % term(k), parts(p), p == 1, t, on_part)
          if (on_part) taken = [taken, t]
       end do
       pieces(p) % term = taken
       deallocate(taken)
    end do

  end function residual_partition

  !===================================================================!
  ! Returns the Lagrangian on each part of a partition of its manifold
  ! (manifold_partition): each pairing's law restricted to the part as
  ! a residual's term is (term_restricted), paired with its multiplier
  ! on the part's manifold of the law, of the same declaration, so that
  ! the pairings on one multiplier pair the sum of their laws on each
  ! part as on the whole; and the objective's integral over the part
  ! (objective_restricted). The join of the parts' images adds their
  ! rows at each cut, and its objective is the sum of its parts', the
  ! pieces of one smooth maximum their union's value (joined_objective):
  !
  !      L on B  ->  L_p on B_p,    J = sum over p of J_p
  !===================================================================!

  function lagrangian_partition(this, parts) result(pieces)

    class(continuous_lagrangian), intent(in)  :: this
    type(continuous_manifold)   , intent(in)  :: parts(:)
    type(continuous_lagrangian) , allocatable :: pieces(:)

    type(integrated_pairing), allocatable :: taken(:)
    type(residual_term)                   :: t
    type(continuous_field)                :: lambda
    integer                               :: p, k
    logical                               :: on_part

    if (size(parts) < 1) error stop 'operation_lagrangian: a partition has one part at least'
    allocate(pieces(size(parts)))
    do p = 1, size(parts)
       allocate(taken(0))
       do k = 1, size(this % pair)
          call term_restricted(this % pair(k) % integrand % law, parts(p), p == 1, t, on_part)
          if (.not. on_part) cycle
          lambda      = this % pair(k) % integrand % multiplier
          lambda % on = t % manifold % identity
          taken = [taken, integrated_pairing(lambda, t)]
       end do
       pieces(p) % pair = taken
       deallocate(taken)
       if (allocated(this % objective)) pieces(p) % objective = objective_restricted(this % objective, parts(p))
    end do

  end function lagrangian_partition

  !===================================================================!
  ! Returns the restriction of a term to a part of a partition of its
  ! manifold, and whether the part states it: a law on the whole
  ! manifold is a law on the part; a condition on a face of time, or on
  ! a face of the region along another coordinate than the cuts', is on
  ! that face of the part, and one on a face along the cuts' coordinate
  ! on that face of the part whose end it is; a law on the region's
  ! factor is on the part's region; a condition on the time factor, or
  ! an inequality on the design, is the first part's, stated once; and a
  ! pin of the design is every part's, as each body of a join pins the
  ! design it reads, so that each part's multiplier balances its own
  ! part of the design's stationarity and the whole's multiplier is the
  ! sum of the parts', kappa = sum over p of kappa_p. The part declares
  ! the unknowns of the manifold in its order, so that each equation
  ! reads them on the part as it read them on the whole, the equation
  ! itself unchanged but for its support.
  ! Invalid input: a part not cut from the term's manifold; an equation
  ! that integrates over a factor, whose sum over the parts is not
  ! stated; a condition where faces of the region meet.
  !===================================================================!

  subroutine term_restricted(term, part, first, t, on_part)

    type(residual_term)      , intent(in)  :: term
    type(continuous_manifold), intent(in)  :: part
    logical                  , intent(in)  :: first
    type(residual_term)      , intent(out) :: t
    logical                  , intent(out) :: on_part

    character(len=1), parameter :: names(4) = ['t', 'x', 'y', 'z']
    type(continuous_field) :: x
    type(token)            :: uncut
    real(dp)               :: tolerance
    integer                :: i, axis

    associate (m => term % manifold)
      uncut = m % identity
      if (m % part /= WHOLE) uncut = m % parent
      if (.not. part % cut_from % matches(uncut)) then
         error stop 'operation_lagrangian: a partition cuts the manifold of each of its terms'
      end if
      t       = term
      on_part = .true.
      select case (m % part)
      case (WHOLE)
         t % manifold = part
      case (TIME_FACE)
         t % manifold = part % boundary(part % coordinate('t'), m % face_value)
      case (SPACE_FACE)
         if (allocated(m % meets_axis)) then
            if (size(m % meets_axis) > 0) then
               error stop 'operation_lagrangian: a partition cuts no condition where faces of the region meet'
            end if
         end if
         axis = m % face_axis + merge(0, 1, m % with_time)
         x    = part % coordinate('x')
         if (m % face_axis == x % coordinate) then
            associate (e => part % geometry % extent)
              tolerance = 4.0_dp * epsilon(1.0_dp) * max(abs(e % a), abs(e % b))
              on_part   = abs(m % face_value - e % a) <= tolerance .or. abs(m % face_value - e % b) <= tolerance
            end associate
         end if
         if (on_part) t % manifold = part % boundary(part % coordinate(names(axis)), m % face_value)
      case (TIME_FACTOR)
         on_part = first
         if (on_part) t % manifold = part % time()
      case (SPACE_FACTOR)
         t % manifold = part % space()
      case (DESIGN_FACTOR)
         on_part = first .or. .not. (term % inequality .or. term % equation(1) % is_integral())
         if (on_part) t % manifold = part % design()
      case default
         error stop 'operation_lagrangian: a partition restricts laws on a manifold, its faces and its factors'
      end select
      if (.not. on_part) return
      ! each equation read on the part: a field of the whole on the part,
      ! a field of the face on the part's face
      do i = 1, size(t % equation)
         if (t % equation(i) % is_integral() .or. allocated(t % equation(i) % integrand)) then
            error stop 'operation_lagrangian: a partition of an equation that integrates over a factor, the sum of &
                 &its parts, is not stated'
         end if
         if (t % equation(i) % on % matches(uncut)) then
            t % equation(i) % on = part % identity
         else if (t % equation(i) % on % matches(m % identity)) then
            t % equation(i) % on = t % manifold % identity
         else
            error stop 'operation_lagrangian: a partition restricts equations on the manifold of their term'
         end if
      end do
    end associate

  end subroutine term_restricted

  !===================================================================!
  ! Returns the restriction of an objective to a part of a partition of
  ! its manifold: its integral over the part, or over the part's face
  ! at its instant, the integrand unchanged, so that the parts'
  ! integrals sum to the whole's.
  ! Invalid input: an objective integrated over a factor of a product,
  ! which a part of the region does not cover.
  !===================================================================!

  function objective_restricted(objective, part) result(piece)

    type(continuous_field)   , intent(in) :: objective
    type(continuous_manifold), intent(in) :: part
    type(continuous_field)                :: piece

    type(continuous_manifold) :: face

    piece = objective
    select case (objective % integrated_part)
    case (WHOLE)
       if (.not. objective % integrated_over % matches(part % cut_from)) then
          error stop 'operation_lagrangian: a partition restricts an objective on the manifold it cuts'
       end if
       if (piece % on % matches(part % cut_from)) piece % on = part % identity
       piece % integrated_over = part % identity
    case (TIME_FACE)
       if (.not. objective % integrated_parent % matches(part % cut_from)) then
          error stop 'operation_lagrangian: a partition restricts an objective on the manifold it cuts'
       end if
       face = part % boundary(part % coordinate('t'), objective % integrated_time)
       if (piece % on % matches(part % cut_from)) then
          piece % on = part % identity
       else if (piece % on % matches(objective % integrated_over)) then
          piece % on = face % identity
       end if
       piece % integrated_over   = face % identity
       piece % integrated_parent = part % identity
    case default
       error stop 'operation_lagrangian: a partition restricts an objective integrated over the whole manifold or &
            &over its face at an instant'
    end select

  end function objective_restricted

  !===================================================================!
  ! Returns the unknowns of the residual, read, the state it solves
  ! for, or those its manifold declares that no law reads, not read
  ! (declared_unknowns)
  !===================================================================!

  function residual_unknowns(this, read) result(names)

    class(continuous_residual), intent(in)  :: this
    logical                   , intent(in)  :: read
    character(len=32)         , allocatable :: names(:)

    names = declared_unknowns(stated_laws(this % term), read)

  end function residual_unknowns

  !===================================================================!
  ! Returns the discrete Lagrangian: the Lagrangian discretized on the
  ! points as a residual is, its objective with it, and with placement
  ! its instants placed by the error of the objective (image_of)
  !===================================================================!

  function lagrangian_discretize(this, points, time, space, placement) result(image)

    class(continuous_lagrangian)   , intent(in)           :: this
    type(discrete_manifold)        , intent(in)           :: points
    type(chain)                    , intent(in), optional :: time
    class(derivative_approximation), intent(in), optional :: space
    type(equidistribution)         , intent(in), optional :: placement
    type(discrete_lagrangian)                             :: image

    image % stated = stated_pairs(this % pair, time)
    if (allocated(this % objective)) image % objective = this % objective
    call image % image_of(points, space, placement)

  end function lagrangian_discretize

  !===================================================================!
  ! Returns the sum of two discrete Lagrangians on one manifold: the
  ! image of the terms of both in the order summed, each law with its
  ! own chain, the i-th law of the physics the row of the i-th unknown
  ! (united_terms). The points, the approximation along space and the
  ! placement are those of the first; the second shares them, and at
  ! most one states the objective. On the points of two manifolds, or
  ! where either is a join, the sum is their join (joined_lagrangian).
  !
  !      L1_h + L2_h + Lc_h       the laws of u1, u2 and f in that order
  !      L_T,h + L_B,h            the join of the parts on T_h and B_h
  !===================================================================!

  recursive function discrete_sum(a, b) result(this)

    class(discrete_lagrangian), intent(in) :: a, b
    type(discrete_lagrangian)              :: this

    integer :: k

    if (allocated(a % parts) .or. allocated(b % parts) .or. .not. a % points % identity % matches(b % points % identity)) then
       call this % part_added(a)
       call this % part_added(b)
       call this % joined_checked()
       return
    end if
    if (a % points % num_instants() /= b % points % num_instants()) then
       error stop 'operation_lagrangian: discrete Lagrangians are summed on the points of one manifold'
    end if
    if (any([(a % points % instant(k) /= b % points % instant(k), k = 1, a % points % num_instants())]) .or. &
         & (allocated(a % differences) .neqv. allocated(b % differences)) .or. allocated(b % placement)) then
       error stop 'operation_lagrangian: discrete Lagrangians are summed at the instants and with the approximation &
            &along space and the placement of the first'
    end if
    if (allocated(a % objective) .and. allocated(b % objective)) then
       error stop 'operation_lagrangian: one objective enters the Lagrangian'
    end if
    this % stated = [a % stated, b % stated]
    if (allocated(a % objective)) this % objective = a % objective
    if (allocated(b % objective)) this % objective = b % objective
    if (allocated(a % placement)) then
       call this % image_of(a % points, a % differences, a % placement)
    else
       call this % image_of(a % points, a % differences)
    end if

  end function discrete_sum

  !===================================================================!
  ! Returns the join of discrete Lagrangians on manifolds of one time,
  ! in the order of the terms: the terms on the points of one manifold
  ! summed into one part, a join entering by its parts. Of one term,
  ! the join of that term alone. Every part is at the instants and on
  ! the chain of blocks of the first, and reads its design.
  !
  !      [L_T,h, L_B,h]    the join of the parts on T_h and on B_h
  !===================================================================!

  function joined_discrete_lagrangians(terms) result(this)

    class(discrete_lagrangian), intent(in) :: terms(:)
    type(discrete_lagrangian)              :: this

    integer :: k

    if (size(terms) == 0) error stop 'operation_lagrangian: a join has one part at least'
    do k = 1, size(terms)
       call this % part_added(terms(k))
    end do
    call this % joined_checked()

  end function joined_discrete_lagrangians

  !===================================================================!
  ! Returns the join of the pieces of a Lagrangian on the parts of a
  ! partition (lagrangian_partition), each discretized on the image of
  ! its part (discrete_partition) by the chain and the method given:
  ! the assembly of the parts, whose rows the join adds at each cut and
  ! whose objectives it sums
  !
  !      L_h = [L_1,h, ..., L_P,h],   L_p,h = L_p % discretize(B_p,h)
  !===================================================================!

  function joined_lagrangian_pieces(pieces, images, time, space) result(this)

    type(continuous_lagrangian)    , intent(in)           :: pieces(:)
    type(discrete_manifold)        , intent(in)           :: images(:)
    type(chain)                    , intent(in), optional :: time
    class(derivative_approximation), intent(in), optional :: space
    type(discrete_lagrangian)                             :: this

    type(discrete_lagrangian), allocatable :: parts(:)
    integer                                :: p

    if (size(pieces) /= size(images)) then
       error stop 'operation_lagrangian: the pieces of a partition are discretized on one image each'
    end if
    allocate(parts(size(pieces)))
    do p = 1, size(pieces)
       parts(p) = pieces(p) % discretize(images(p), time, space)
    end do
    this = joined_discrete_lagrangians(parts)

  end function joined_lagrangian_pieces

  !===================================================================!
  ! Returns the join of discrete residuals on manifolds of one time, in
  ! the order of the terms, one on the points of each manifold, a join
  ! entering by its parts
  !
  !      [R_T,h, R_B,h]    the join of the parts on T_h and on B_h
  !===================================================================!

  function joined_discrete(terms) result(this)

    class(discrete_residual), intent(in) :: terms(:)
    type(discrete_residual)              :: this

    integer :: k

    if (size(terms) == 0) error stop 'operation_lagrangian: a join has one part at least'
    do k = 1, size(terms)
       call this % part_added(terms(k))
    end do
    call this % joined_checked()

  end function joined_discrete

  !===================================================================!
  ! Returns the join of the pieces of a residual on the parts of a
  ! partition (residual_partition), each discretized on the image of
  ! its part (discrete_partition) by the chain and the method given:
  ! the assembly of the parts, whose rows the join adds at each cut
  !
  !      R_h = [R_1,h, ..., R_P,h],   R_p,h = R_p % discretize(B_p,h)
  !===================================================================!

  function joined_pieces(pieces, images, time, space) result(this)

    type(continuous_residual)      , intent(in)           :: pieces(:)
    type(discrete_manifold)        , intent(in)           :: images(:)
    type(chain)                    , intent(in), optional :: time
    class(derivative_approximation), intent(in), optional :: space
    type(discrete_residual)                               :: this

    type(discrete_residual), allocatable :: parts(:)
    integer                              :: p

    if (size(pieces) /= size(images)) then
       error stop 'operation_lagrangian: the pieces of a partition are discretized on one image each'
    end if
    allocate(parts(size(pieces)))
    do p = 1, size(pieces)
       parts(p) = pieces(p) % discretize(images(p), time, space)
    end do
    this = joined_discrete(parts)

  end function joined_pieces

  !===================================================================!
  ! Adds a discretization to a join: a part of its own after the
  ! others, or, a discrete Lagrangian on the points of a part's
  ! manifold, summed into that part by their terms as stated; a join
  ! enters by its parts. Each part is stored as a discrete Lagrangian,
  ! its terms as stated those of a discrete Lagrangian added, none
  ! those of a discrete residual, whose bindings are the
  ! discretization's either way.
  !===================================================================!

  recursive subroutine part_added(this, term)

    class(discretization)     , intent(inout) :: this
    class(discretization)     , intent(in)    :: term

    class(minimand), allocatable :: previous(:)
    type(discrete_lagrangian)    :: one
    integer                      :: p, n

    if (allocated(term % parts)) then
       select type (inner => term % parts)
       type is (discrete_lagrangian)
          do p = 1, size(inner)
             call this % part_added(inner(p))
          end do
       end select
       return
    end if
    ! the term's discretization, and its terms as stated where it is a
    ! discrete Lagrangian
    one % discretization = term
    select type (term)
    class is (discrete_lagrangian)
       if (allocated(term % stated)) one % stated = term % stated
    end select
    n = 0
    if (allocated(this % parts)) n = size(this % parts)
    ! on the points of a part's manifold, summed into that part
    if (n > 0) then
       select type (old => this % parts)
       type is (discrete_lagrangian)
          do p = 1, n
             if (.not. old(p) % points % identity % matches(one % points % identity)) cycle
             if (.not. (allocated(old(p) % stated) .and. allocated(one % stated))) then
                error stop 'operation_lagrangian: a join has one discrete residual on the points of each manifold'
             end if
             old(p) = discrete_sum(old(p), one)
             return
          end do
       end select
    end if
    ! otherwise a part of its own after the others
    call move_alloc(this % parts, previous)
    allocate(discrete_lagrangian :: this % parts(n + 1))
    select type (grown => this % parts)
    type is (discrete_lagrangian)
       if (n > 0) then
          select type (previous)
          type is (discrete_lagrangian)
             grown(1:n) = previous
          end select
       end if
       grown(n + 1) = one
    end select

  end subroutine part_added

  !===================================================================!
  ! Checks the parts of a join and sets what they share: each part at
  ! the instants and on the chain of blocks of the first, the families
  ! of its blocks the first's, with the first's design and expansion,
  ! its equations paired with their multipliers where the first's are,
  ! its march continued where the first's is, and each of its pullbacks
  ! of an unknown which another part declares
  !===================================================================!

  subroutine joined_checked(this)

    class(discretization)    , intent(inout) :: this

    integer :: p, k, b, d, f, q, g, first, last, depth, first_1, last_1, depth_1

    ! the identity onto a member every image names alike, made by every
    ! image at this one point
    this % over_images = identity(1, everywhere=.true.)
    select type (parts => this % parts)
    type is (discrete_lagrangian)
       do p = 2, size(parts)
          if (parts(p) % points % num_instants() /= parts(1) % points % num_instants()) then
             error stop 'operation_lagrangian: the parts of a join are at the instants of one time'
          end if
          if (any([(parts(p) % points % instant(k) /= parts(1) % points % instant(k), &
               & k = 1, parts(1) % points % num_instants())])) then
             error stop 'operation_lagrangian: the parts of a join are at the instants of one time'
          end if
          if ((parts(p) % with_chain .neqv. parts(1) % with_chain) .or. &
               & parts(p) % num_blocks() /= parts(1) % num_blocks()) then
             error stop 'operation_lagrangian: the parts of a join march on one chain of blocks'
          end if
          if (parts(1) % with_chain) then
             do b = 1, parts(1) % schemes % num_blocks()
                call parts(1) % block_extent(b, first_1, last_1, depth_1)
                call parts(p) % block_extent(b, first, last, depth)
                if (first /= first_1 .or. last /= last_1 .or. depth /= depth_1 .or. &
                     & parts(p) % schemes % scheme(b) % name() /= parts(1) % schemes % scheme(b) % name()) then
                   error stop 'operation_lagrangian: the parts of a join march on one chain of blocks'
                end if
             end do
          end if
          associate (e => parts(p) % points % expansion, e_1 => parts(1) % points % expansion)
            if (e % num_designs() /= e_1 % num_designs() .or. e % order /= e_1 % order .or. &
                 & e % num_expansions() /= e_1 % num_expansions() .or. e % num_columns() /= e_1 % num_columns()) then
               error stop 'operation_lagrangian: the parts of a join read one design and expand along it alike'
            end if
            if (any(e % values() /= e_1 % values())) then
               error stop 'operation_lagrangian: the parts of a join read one design and expand along it alike'
            end if
            do d = 1, e % num_expansions()
               if (any(e % seed(d) /= e_1 % seed(d))) then
                  error stop 'operation_lagrangian: the parts of a join read one design and expand along it alike'
               end if
            end do
          end associate
          if (parts(p) % with_adjoint .neqv. parts(1) % with_adjoint) then
             error stop 'operation_lagrangian: the parts of a join pair their equations with their multipliers alike'
          end if
          if (parts(p) % continued .neqv. parts(1) % continued .or. parts(p) % start /= parts(1) % start .or. &
               & parts(p) % start_of_space /= parts(1) % start_of_space) then
             error stop 'operation_lagrangian: the parts of a join continue their march alike'
          end if
       end do
       do p = 1, size(parts)
          if (.not. allocated(parts(p) % manifold % pulled_back)) cycle
          do f = 1, parts(p) % manifold % num_unknowns
             if (parts(p) % manifold % pulled_back(f)) call this % declaration_of(p, f, q, g)
          end do
       end do
       this % with_adjoint = parts(1) % with_adjoint
       this % continued      = parts(1) % continued
       this % start          = parts(1) % start
       this % start_of_space = parts(1) % start_of_space
       this % with_chain     = parts(1) % with_chain
       this % formed       = all(parts % formed)
    end select

  end subroutine joined_checked

  !===================================================================!
  ! Sets the image of the terms stated on the points: discretized where
  ! the laws state a law for every unknown they read, one equation per
  ! unknown read; otherwise the points, the approximation along space
  ! and the placement alone, the laws formed in a sum that states the
  ! others
  !===================================================================!

  subroutine image_of(this, points, space, placement)

    class(discrete_lagrangian)     , intent(inout)        :: this
    type(discrete_manifold)        , intent(in)           :: points
    class(derivative_approximation), intent(in), optional :: space
    type(equidistribution)         , intent(in), optional :: placement

    type(stated_term)     , allocatable :: stated(:), term(:)
    type(continuous_field), allocatable :: objective
    character(len=32)     , allocatable :: names(:)
    logical               , allocatable :: reads(:)
    integer                             :: physics, nf

    stated = this % stated
    if (allocated(this % objective)) objective = this % objective
    call united_terms(stated, term, physics, names)
    if (physics > 0) then
       call read_unknowns(term, physics, reads, nf, objective)
       if (nf <= size(reads) .and. size(term(physics) % equation) < nf) then
          this % points = points
          if (present(space)) allocate(this % differences, source=space)
          if (present(placement)) this % placement = placement
          this % over_images = identity(1, everywhere=.true.)
          return
       end if
    end if
    call discretized(this, stated, points, space, placement, objective)

  end subroutine image_of

  !===================================================================!
  ! Returns the unknowns of the state of the Lagrangian, read, those
  ! its laws and its objective read, or those its manifold declares
  ! that none reads, not read (declared_unknowns); its multipliers and
  ! its design are its unknowns as well, written in its formula
  !===================================================================!

  function lagrangian_unknowns(this, read) result(names)

    class(continuous_lagrangian), intent(in)  :: this
    logical                     , intent(in)  :: read
    character(len=32)           , allocatable :: names(:)

    if (allocated(this % objective)) then
       names = declared_unknowns(stated_pairs(this % pair), read, this % objective)
    else
       names = declared_unknowns(stated_pairs(this % pair), read)
    end if

  end function lagrangian_unknowns

  !===================================================================!
  ! Minimizes the discrete residual: its zero at the design the image
  ! states, or, where a design coordinate has no pin, at the design
  ! where dJ/ds = 0 along the free coordinates, the stationarity of L_h
  ! in the design once the pins that would fix them are removed.
  !
  !      continued differs   minimize a copy with continued set
  !      a placement         placement_iteration
  !      every coordinate    zero_at_design
  !        pinned
  !      a free coordinate   design_iteration, Newton's iteration on s
  !        or an inequality
  !
  ! Free design. The design is found by Newton's iteration on s from
  ! the value the manifold states, each iterate the zero with the
  ! design prescribed there, the gradient -kappa and the hessian
  ! -dkappa/ds from the expansion of order one along each design
  ! coordinate: the reduced-space method.
  !
  !      s_(n+1) = s_n - H^(-1) g,    g = dJ/ds = -kappa,
  !                                   H = -dkappa/ds
  !
  ! The iteration ends where |dJ/ds| is below the tolerance of the
  ! design times the larger of one and its first value, and the
  ! solution is the zero at that design. A free design requires an
  ! objective, the equations paired with their multiplier, and the
  ! expansion of order one along each design coordinate.
  !
  ! The stop. The discrete minimizer by states the tolerance of the
  ! design and the most iterates, 1e-10 and 50 where by is absent or
  ! does not state them. An iteration that reaches the most iterates
  ! unconverged stops the program, or, with converged present, returns
  ! it false with the last design accepted: the solution is the zero at
  ! that design, and the multipliers are those of the design there, by
  ! least squares on the inequalities active in its step. They are not
  ! the rates of J, which the multipliers are at a stationary point
  ! alone. The conditions reached are printed with the iteration.
  !
  !      reached           converged present   converged absent
  !      the tolerance     true                the solution
  !      the most          false, the last     the program stops
  !        iterates          design accepted
  !
  ! Under inequalities c(s) <= 0 on the design factor, each step is the
  ! minimizer of the quadratic model of J under the inequalities
  ! linearized at the iterate, c + A d <= 0, with their multipliers mu,
  ! nonnegative and zero where an inequality is not active. The
  ! multipliers are returned under the inequality's name, those of the
  ! design returned: the stationarity of L = J + mu . c in the design
  ! there, by least squares on the inequalities active in the step.
  ! The iteration ends where the conditions of Karush, Kuhn and Tucker
  ! are met at the design and the multipliers it returns:
  !
  !      stationarity      |dJ/ds + A^T mu| below the same tolerance
  !      feasibility       no inequality above 1e-12 of its scale
  !      sign              every mu_k |A_k| above minus that tolerance
  !      complementarity   every |mu_k c_k| below the tolerance of J
  !
  ! A product mu_k c_k is a part of L - J, so that it is a quantity of
  ! J. Its tolerance is the tolerance of the design times the larger
  ! of one and |J| at the first iterate, as the tolerance of the
  ! stationarity is that times the larger of one and its first value.
  ! mu_k |A_k| is the part of the stationarity the multiplier makes, so
  ! that a negative multiplier smaller than the stationarity's
  ! tolerance in it is zero to the precision of the stationarity.
  !
  ! Pins. An equality on the design pins design coordinates at the
  ! values the manifold states, nu_k - nu_k0 = 0. The step is along
  ! the free coordinates alone: a pinned one has a zero gradient, the
  ! unit row and column in the hessian, and a zero column in A. The
  ! multiplier of each pin is returned under its name, the stationarity
  ! of L in its coordinate, minus the rate of the least J along nu_k0,
  ! the free coordinates found again at each value:
  !
  !      lambda_k = -(dJ/dnu_k + (A^T mu)_k)
  !
  ! With every coordinate pinned the iteration ends at its first
  ! iterate, where each inequality is met with mu = 0.
  !
  ! An inequality on a functional of the state (an integral or a smooth
  ! maximum over the manifold) has its value and its gradient from the
  ! expansion of the state, and enters the reverse sweep times its
  ! multiplier of the step before: the hessian of the model is that of
  ! the Lagrangian J + mu . c. The merit of an iterate is J plus each
  ! violation times its penalty, at least twice the inequality's own
  ! multiplier, the mean of its last value and twice the multiplier
  ! (the minimizer's design_penalty, PENALTY_AVERAGED, Powell's), so
  ! that a multiplier inflated by a shifted step leaves no penalty
  ! whose curvature of the inequality the model omits, zero while it
  ! has not been active (the next step's linearization then restores
  ! it): the inequalities are of their own units, and one penalty of
  ! the largest multiplier weighed the rotor's smooth maximum of the
  ! stress, of multiplier 0.04, by the 34.6 of its bounds on the
  ! thickness.
  !
  !      merit = J + p_1 max(0, c_1) + p_2 max(0, c_2) + ...,
  !              p_j >= 2 mu_j
  !
  ! A step that does not decrease the merit by a tenth of the decrease
  ! its model predicts is taken again from the design before it, at
  ! most half as long (the minimizer's design_refusal,
  ! REFUSAL_BY_RADIUS; by REFUSAL_BY_SHIFT, the hessian also shifted by
  ! sigma times the identity, sigma raised fourfold from at least
  ! |dJ/ds| / (0.1 max(1, |s|))), and with each violated inequality
  ! linearized to remove a quarter of the fraction of its violation the
  ! step before removed, c + A d <= (1 - theta) c; the shift does not
  ! shorten a step its active inequalities fix. A hessian that is not
  ! positive definite is shifted from that value too, and the shift
  ! falls and theta rises fourfold, to one, after a step that decreases
  ! the merit by more than three quarters of its prediction. A positive
  ! definite hessian whose steps all decrease the merit is never
  ! shifted, and theta is one. Where no step meets the inequalities
  ! linearized, theta is quartered for that step, three times, and then
  ! zero: each violated inequality is then required only not to grow,
  ! which the null step meets.
  !
  ! Continued. Each block of the chain after the first starts Newton's
  ! iteration from the solution at the last instant before it,
  ! extrapolated to the block's last instant by the start stated
  ! (extrapolated), at its instants and the stages of its steps, rather than
  ! from the estimate, which then gives the first block alone, its
  ! derivatives along time those of the estimate: the march of a
  ! motion the estimate does not follow.
  !
  ! Without a design to find, converged present, a block whose Newton
  ! iteration does not converge ends the march with converged false
  ! (zero_at_design), so that a caller may march the same statement
  ! again on finer instants.
  !===================================================================!

  recursive subroutine minimize_field(this, estimate, solution, checkpoint, snapshots, continued, by, converged, start, &
       & start_of_space)

    class(discretization)     , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimate
    type(discrete_field)      , intent(out)           :: solution
    integer                   , intent(in) , optional :: checkpoint, snapshots
    logical                   , intent(in) , optional :: continued
    type(discrete_minimizer)  , intent(in) , optional :: by
    logical                   , intent(out), optional :: converged
    integer                   , intent(in) , optional :: start, start_of_space

    type(discretization)                 :: iterate(1)
    type(discrete_field)                 :: estimates(1), solutions(1)
    type(discrete_manifold), allocatable :: images(:)
    type(discrete_field)   , allocatable :: part_estimates(:), part_solutions(:)
    integer                              :: p

    ! a join of the parts of a partition of the manifold the estimate is
    ! on: the estimate restricted to each part, the join solved, and the
    ! parts' solutions assembled on the whole (joined_solution)
    if (allocated(this % parts)) then
       allocate(images(size(this % parts)), part_solutions(size(this % parts)))
       do p = 1, size(this % parts)
          select type (part => this % parts(p))
          class is (discretization)
             if (.not. (part % manifold % cut_from % declared() .and. &
                  & part % manifold % cut_from % matches(estimate % on % identity))) then
                error stop 'operation_lagrangian: a join reads one estimate on the manifold of each of its parts, &
                     &or one on the whole they are cut from'
             end if
             images(p) = part % points
          end select
       end do
       part_estimates = estimate % partition(images)
       call this % minimize(part_estimates, part_solutions, checkpoint, snapshots, continued, by, converged, start, &
            & start_of_space)
       solution = this % joined_solution(part_solutions, estimate % on)
       return
    end if
    call this % validate()
    if (present(converged)) converged = .true.
    if (this % restates_march(continued, start, start_of_space)) then
       iterate(1) = this
       call iterate(1) % continues(continued, start, start_of_space)
       call iterate(1) % minimize(estimate, solution, checkpoint, snapshots, by=by, converged=converged)
       return
    end if
    if (allocated(this % placement)) then
       call this % placement_iteration(estimate, solution, checkpoint, snapshots, by=by)
       return
    end if
    if (.not. this % free_design() .and. .not. this % constrained_design()) then
       call this % zero_at_design(estimate, solution, checkpoint, snapshots, converged=converged, by=by)
       return
    end if
    if (.not. (this % with_adjoint .and. (allocated(this % objective) .or. this % constrained_design()))) then
       error stop 'operation_lagrangian: a design coordinate that no pin fixes is free, and is found where &
            &dJ/ds = 0, which requires an objective or a law on the design, and the equations paired with &
            &their multiplier'
    end if
    iterate(1) = this
    ! the estimate in an array of its own: a constructor passed straight
    ! as an argument is a temporary the compiler in use mishandles
    estimates(1) = estimate
    call design_iteration(iterate, estimates, solutions, checkpoint, snapshots, by=by, converged=converged)
    solution = solutions(1)

  end subroutine minimize_field

  !===================================================================!
  ! Minimizes on the manifolds of a join: the estimates and the
  ! solutions one field on the points of each part's manifold, in the
  ! order of the parts; on one manifold, the one field of each
  !
  !      L_h % minimize(estimates, solutions)    [q_T, q_B] on [T_h, B_h]
  !===================================================================!

  recursive subroutine minimize_fields(this, estimates, solutions, checkpoint, snapshots, continued, by, converged, start, &
       & start_of_space)

    class(discretization)     , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimates(:)
    type(discrete_field)      , intent(out)           :: solutions(:)
    integer                   , intent(in) , optional :: checkpoint, snapshots
    logical                   , intent(in) , optional :: continued
    type(discrete_minimizer)  , intent(in) , optional :: by
    logical                   , intent(out), optional :: converged
    integer                   , intent(in) , optional :: start, start_of_space

    if (.not. allocated(this % parts)) then
       if (size(estimates) /= 1 .or. size(solutions) /= 1) then
          error stop 'operation_lagrangian: a discretization on one manifold reads one estimate and forms one solution'
       end if
       call this % minimize(estimates(1), solutions(1), checkpoint, snapshots, continued, by, converged, start, &
            & start_of_space)
       return
    end if
    call this % joined_march(estimates, solutions, checkpoint, snapshots, continued, by, converged, start, start_of_space)

  end subroutine minimize_fields

  !===================================================================!
  ! States the march's continuation, each choice given: whether each
  ! block after the first starts from the history, and the start of
  ! its unknowns of time alone and of its fields of space; on a join,
  ! on each of its parts alike. Invalid input: a start that is none of
  ! the values START_HISTORY, START_TAYLOR, START_TAYLOR_TOP and
  ! START_COPY.
  !===================================================================!

  recursive subroutine continues(this, continued, start, start_of_space)

    class(discretization), intent(inout)        :: this
    logical              , intent(in), optional :: continued
    integer              , intent(in), optional :: start, start_of_space

    integer :: p

    if (present(continued)) this % continued = continued
    if (present(start)) then
       if (start < START_HISTORY .or. start > START_COPY) error stop 'operation_lagrangian: a start is one of &
            &START_HISTORY, START_TAYLOR, START_TAYLOR_TOP and START_COPY'
       this % start = start
    end if
    if (present(start_of_space)) then
       if (start_of_space < START_HISTORY .or. start_of_space > START_COPY) error stop 'operation_lagrangian: &
            &a start is one of START_HISTORY, START_TAYLOR, START_TAYLOR_TOP and START_COPY'
       this % start_of_space = start_of_space
    end if
    if (.not. allocated(this % parts)) return
    select type (parts => this % parts)
    class is (discretization)
       do p = 1, size(parts)
          call parts(p) % continues(continued, start, start_of_space)
       end do
    end select

  end subroutine continues

  !===================================================================!
  ! Returns whether a choice given of the march's continuation differs
  ! from the one this discretization states (continues)
  !===================================================================!

  logical function restates_march(this, continued, start, start_of_space) result(differs)

    class(discretization), intent(in)           :: this
    logical              , intent(in), optional :: continued
    integer              , intent(in), optional :: start, start_of_space

    differs = .false.
    if (present(continued)) differs = differs .or. (continued .neqv. this % continued)
    if (present(start)) differs = differs .or. start /= this % start
    if (present(start_of_space)) differs = differs .or. start_of_space /= this % start_of_space

  end function restates_march

  !===================================================================!
  ! Minimizes a join at its design: the march of its blocks, block b
  ! the rows of every part's block b on one set of unknowns, forward
  ! with the expansions along the design and, the equations paired, in
  ! reverse for the multipliers, each part's solution on the points of
  ! its own manifold. A join is solved on any count of images, each
  ! image's part of a block the part its exchange gives it (owners_of_
  ! unknowns), at the instants of its parts, without a schedule of
  ! checkpoints or snapshots. Where a
  ! design coordinate is fixed by the pin of no part, or a part states
  ! an inequality, the design is found by the iteration on it, each
  ! part a member (design_iteration); otherwise the join is solved at
  ! the design its pins state.
  !===================================================================!

  recursive subroutine joined_march(this, estimates, solutions, checkpoint, snapshots, continued, by, converged, start, &
       & start_of_space)

    class(discretization)     , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimates(:)
    type(discrete_field)      , intent(out)           :: solutions(:)
    integer                   , intent(in) , optional :: checkpoint, snapshots
    logical                   , intent(in) , optional :: continued
    type(discrete_minimizer)  , intent(in) , optional :: by
    logical                   , intent(out), optional :: converged
    integer                   , intent(in) , optional :: start, start_of_space

    type(discrete_minimizer) :: M_h
    type(discretization)     :: iterate, iterates(1)
    logical    , allocatable :: pinned(:)
    integer    , allocatable :: pin(:)
    logical                  :: designed
    integer                  :: p
    integer(8)               :: tick, tock, rate

    call this % validate()
    if (size(estimates) /= size(this % parts) .or. size(solutions) /= size(this % parts)) then
       error stop 'operation_lagrangian: a join reads one estimate on the manifold of each of its parts, and forms one &
            &solution on each'
    end if
    if (present(checkpoint) .or. present(snapshots)) then
       error stop 'operation_lagrangian: a join is solved without a schedule of checkpoints or snapshots'
    end if
    ! continued, each part continues its march
    if (this % restates_march(continued, start, start_of_space)) then
       iterate = this
       call iterate % continues(continued, start, start_of_space)
       call iterate % joined_march(estimates, solutions, by=by, converged=converged)
       return
    end if
    designed = .false.
    do p = 1, size(this % parts)
       select type (part => this % parts(p))
       class is (discretization)
          if (allocated(part % placement)) then
             error stop 'operation_lagrangian: a join is solved at the instants of its parts, which no placement moves'
          end if
          if (part % manifold % with_design) then
             if (.not. allocated(pinned)) allocate(pinned(part % points % expansion % num_designs()), source=.false.)
             pin = part % pinned_coordinates()
             pinned(pin) = .true.
          end if
          designed = designed .or. part % constrained_design()
       end select
    end do
    if (allocated(pinned)) designed = designed .or. .not. all(pinned)
    ! a design coordinate that a pin of no part fixes, or an inequality:
    ! the iteration on the design, each part a member of it
    if (designed) then
       iterates(1) = this
       call design_iteration(iterates, estimates, solutions, by=by, converged=converged)
       return
    end if

    call system_clock(tick, rate)
    M_h = this % minimizer_paired(by)
    if (verbosity >= 2) print '(a)', M_h % tree()
    call M_h % minimize(this, estimates, solutions, converged)
    if (present(converged)) then
       if (.not. converged) return
    end if
    call system_clock(tock)
    if (verbosity >= 1) print '(a,f10.3,a,i0,a)', 'the march with its expansions and its adjoint took ', &
         & real(tock - tick, dp) / real(rate, dp), ' s; resident memory ', resident_kilobytes() / 1024, ' MB'

  end subroutine joined_march

  !===================================================================!
  ! Minimizes by the rounds of an equidistribution. Each round solves
  ! the Lagrangian on the instants as they stand (the design free, from
  ! the design the round before found) and estimates the error of the
  ! objective step by step, eta_k, by the disagreement along time.
  ! A = |eta_1| + |eta_2| + ... is the measure the placement lowers;
  ! the uncertainty of the estimate is the difference of
  ! eta_1 + eta_2 + ... from J+(Q+) - J(Q), Q+ the solution of the
  ! enrichment on the same instants. With the design free, the measure
  ! is that of the error of the design found, its part of each step and
  ! its uncertainty by design_disagreement, in place of eta_k.
  !
  !      solve on the instants --> eta_k --> A --> place the instants
  !        ^                                            |
  !        +--------------------------------------------+
  !
  ! At a count of instants the rounds place them again
  ! (placement_instants), each solving from the solution's values at
  ! the same points, until a round does not lower A (rejected, the
  ! round before taken) or lowers it by less than the uncertainty
  ! (taken): the placement at that count is then settled.
  !
  ! To a tolerance the settled placement is returned, met, where its A
  ! is within the tolerance times the scale: the sum of |w f| over the
  ! nodes for the objective, |J| on a face, the norm of the design for
  ! the design, one when absolute. Otherwise the count of steps is
  ! raised to the one at which A, falling as the steps to the power -r,
  ! would meet the tolerance, at least by one, r the lowest order of
  ! the chain's families until two counts observe the order themselves;
  !
  !      steps' = max(steps + 1, ceil(steps (A / (tol scale))^(1/r)))
  !
  ! the chain is extended to it (chain % extension), the instants
  ! placed at that count, and the next round solves from the solution's
  ! values interpolated along time. A settled A that does not fall
  ! below that of the count before returns the count before, and one
  ! within the uncertainty of the estimate is returned: the outcome is
  ! unmet, the refinement no longer resolved by the estimate.
  !
  ! A density zero over every step returns the placement. No stop is a
  ! chosen number. Invalid input: a checkpoint or snapshot schedule,
  ! under which the stages of the steps are not retained.
  !===================================================================!

  recursive subroutine placement_iteration(this, estimate, solution, checkpoint, snapshots, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discretization)     , intent(in)           :: this
    type(discrete_field)      , intent(in)           :: estimate
    type(discrete_field)      , intent(out)          :: solution
    integer                   , intent(in), optional :: checkpoint, snapshots

    type(discretization)           :: iterate, plus
    type(discrete_field)           :: start, trial, enriched, at_points, settled, objective_field
    type(equidistribution)         :: placement
    real(dp), allocatable          :: eta(:), goal(:), accepted_goal(:), position(:), total(:), total_plus(:)
    real(dp), allocatable          :: gradient(:,:,:), partial(:,:), slope(:), slope_plus(:), shift(:), density(:)
    character(len=32), allocatable :: names(:)
    real(dp)                       :: measure, measure_before, accepted, uncertainty, accepted_uncertainty, scale, accepted_scale
    real(dp)                       :: settled_measure, signed, rate
    integer                        :: round, rounds, nf, i, nd, b, count, settled_count
    logical                        :: free, taken

    if (present(checkpoint) .or. present(snapshots)) then
       error stop 'operation_lagrangian: an equidistribution reads the stages of every step, which a checkpoint or &
            &snapshot schedule does not retain'
    end if
    iterate = this
    placement = iterate % placement
    deallocate(iterate % placement)
    if (allocated(placement % pool)) then
       call iterate % pool_iteration(placement, estimate, solution, by=by)
       return
    end if
    if (placement % work > 0) then
       error stop 'operation_lagrangian: the least error at a work is chosen with a pool of families'
    end if
    free  = iterate % free_design()
    nf    = iterate % manifold % num_unknowns
    allocate(names(nf))
    names = iterate % manifold % unknown_name(1:nf)
    ! the order A falls at with the count of steps until two counts
    ! observe one: the lowest of the chain's families
    rate = real(huge(1), dp)
    do b = 1, iterate % schemes % num_blocks()
       rate = min(rate, real(iterate % schemes % scheme(b) % accuracy(), dp))
    end do
    start = estimate
    settled_count = 0
    round  = 0
    rounds = 0
    measure_before = huge(1.0_dp)
    do
       round  = round + 1
       rounds = rounds + 1
       count  = iterate % points % num_instants()
       call iterate % minimize(start, trial, by=by)
       eta    = iterate % time_disagreement(trial, by=by)
       signed = sum(eta)
       ! the enrichment solved on the same instants, at the design found
       plus = iterate
       select type (on => trial % on)
       type is (discrete_manifold)
          plus % points = on
       end select
       plus % schemes      = iterate % chain_of_enrichment()
       plus % with_adjoint = .false.
       at_points = discrete_field(plus % points, trial % value(:, 1:nf), names)
       call plus % zero_at_design(at_points, enriched, by=by)
       objective_field = iterate % objective % at(trial)
       total           = objective_field % value(1, :)
       objective_field = plus % objective % at(enriched)
       total_plus      = objective_field % value(1, :)
       if (free) then
          nd = size(plus % points % expansion % at)
          slope      = [(total(1 + plus % points % expansion % column(i, 1)), i = 1, nd)]
          slope_plus = [(total_plus(1 + plus % points % expansion % column(i, 1)), i = 1, nd)]
          call iterate % design_disagreement(trial, slope, slope_plus, goal, uncertainty, shift, by=by)
          if (verbosity >= 1) print '(a, i0, a, *(es12.4))', 'placement round ', rounds, &
               & ': nu* - nu_h estimated ', shift
          scale = norm2(plus % points % expansion % at)
       else
          goal = abs(eta)
          uncertainty = abs(signed - (total_plus(1) - total(1)))
          if (iterate % objective % integrated_part == TIME_FACE .or. iterate % objective % weight > 0.0_dp) then
             scale = abs(total(1))
          else
             call iterate % objective % differential(trial, gradient, partial, density)
             scale = stepwise_scale(trial % node_weight, density, trial % node_position, plus % points % instant)
          end if
       end if
       if (placement % absolute) scale = 1.0_dp
       measure = sum(goal)
       if (verbosity >= 1) print '(a, i0, a, i0, a, es12.4, a, es12.4, a, es12.4, a, es10.2)', 'placement round ', &
            & rounds, ': instants ', count, '  measure ', measure, '  sum eta ', signed, '  J+(Q+) - J ', &
            & total_plus(1) - total(1), '  uncertainty ', uncertainty

       ! at the count: the round taken, or the round before
       taken = round == 1 .or. measure < measure_before
       if (taken) then
          solution = trial
          accepted = measure
          accepted_goal = goal
          accepted_uncertainty = uncertainty
          accepted_scale = scale
       end if
       if (taken .and. .not. (round > 1 .and. measure_before - measure < accepted_uncertainty)) then
          measure_before = measure
          position = iterate % placement_instants(solution, accepted_goal, count)
          if (size(position) == 0) then
             if (verbosity >= 1) print '(a)', 'placement: the estimate is zero over every step'
             exit
          end if
          call place(position)
          cycle
       end if

       ! the placement at the count settled
       if (placement % tolerance <= 0.0_dp) exit
       if (settled_count > 0) then
          if (accepted >= settled_measure) then
             solution = settled
             if (verbosity >= 1) print '(a)', 'placement unmet: the refinement does not lower the measure; the &
                  &count before returned'
             exit
          end if
          rate = log(settled_measure / accepted) / log(real(count - 1, dp) / real(settled_count - 1, dp))
       end if
       if (accepted <= placement % tolerance * accepted_scale) then
          if (verbosity >= 1) print '(a)', 'placement met: the measure is within the tolerance'
          exit
       end if
       if (accepted <= accepted_uncertainty) then
          if (verbosity >= 1) print '(a)', 'placement unmet: the measure is within the uncertainty of the estimate'
          exit
       end if
       settled         = solution
       settled_measure = accepted
       settled_count   = count
       count = 1 + max(count, ceiling(real(count - 1, dp) * (accepted / (placement % tolerance * accepted_scale)) &
            & **(1.0_dp / rate)))
       position = iterate % placement_instants(solution, accepted_goal, count)
       if (size(position) == 0) then
          if (verbosity >= 1) print '(a)', 'placement: the estimate is zero over every step'
          exit
       end if
       call place(position)
       round = 0
       measure_before = huge(1.0_dp)
    end do

  contains

    !-----------------------------------------------------------------!
    ! Sets the instants placed at their count, the chain extended to
    ! it, and the next estimate the solution's values along time there
    !-----------------------------------------------------------------!

    subroutine place(t)

      real(dp), intent(in) :: t(:)

      select type (on => solution % on)
      type is (discrete_manifold)
         iterate % points = on
      end select
      if (size(t) /= iterate % points % num_instants()) iterate % schemes = iterate % schemes % extension(size(t))
      call iterate % points % set_instants(t)
      start = discrete_field(iterate % points, values_along(solution, iterate % points), names)

    end subroutine place

    !-----------------------------------------------------------------!
    ! Returns the unknowns of a field on the points of another manifold
    ! of the same cells, at its instants t, linear along time between
    ! the field's instants s
    !
    !      v(t_j) = (1 - w) field(s_k) + w field(s_(k+1)),
    !      w = (t_j - s_k) / (s_(k+1) - s_k)
    !-----------------------------------------------------------------!

    function values_along(field, to) result(v)

      type(discrete_field)   , intent(in) :: field
      type(discrete_manifold), intent(in) :: to
      real(dp), allocatable               :: v(:,:)

      real(dp), allocatable :: s(:), t(:)
      integer , allocatable :: point(:,:)
      real(dp)              :: w
      integer               :: j, k, c, ncells

      ! the field's point of each cell at each instant
      select type (on => field % on)
      type is (discrete_manifold)
         s = on % instant
         ncells = on % num_cells()
         point = reshape([((on % point_of(k, c), c = 1, ncells), k = 1, size(s))], [ncells, size(s)])
      end select
      t = to % instant
      allocate(v(to % num_points(), nf))
      k = 1
      do j = 1, size(t)
         do while (k < size(s) - 1 .and. s(k + 1) < t(j))
            k = k + 1
         end do
         w = (t(j) - s(k)) / (s(k + 1) - s(k))
         do c = 1, ncells
            v(to % point_of(j, c), :) = (1.0_dp - w) * field % value(point(c, k), 1:nf) &
                 & + w * field % value(point(c, k + 1), 1:nf)
         end do
      end do

    end function values_along

  end subroutine placement_iteration

  !===================================================================!
  ! Minimizes by the choice of each step's family from a pool, with
  ! the instants.
  !
  ! The design. The design of the discrete image along time is
  ! s = (t_2 .. t_(N-1), c_(k,f)): the instants, and at each step k the
  ! weight c_(k,f) of each family f of the pool, the sum over f of
  ! c_(k,f) one.
  !
  !      instants   t_1     t_2     t_3     ...     t_(N-1)     t_N
  !      steps          k=2     k=3     ...             k=N
  !      family         f_2     f_3     ...             f_N
  !
  ! Its constrained objective is the work, the solves of the steps,
  ! with the error of J within the tolerance:
  !
  !    L_s = sum_k sum_f c_(k,f) w_f + lambda (sum_k |e_k| - tol)
  !            + sum_k pi_k (sum_f c_(k,f) - 1),
  !
  ! w_f the solves of a step of f, its stages; e_k the error of J the
  ! step contributes; on the rows of history c_(k,f) = 0 where f would
  ! read an instant before the first, and on the rows of the ratio
  ! h_k <= rho_f h_(k-1) where f bounds the ratio of its steps.
  !
  ! The stationarity. At leading order the stationarity of L_s splits
  ! by the instant: with e = a_f h^(p_f + 1), a_f the error density of
  ! f and n = 1/h the steps per unit time,
  !
  !      n_f = (lambda p_f a_f / w_f)^(1/(p_f + 1)),
  !
  ! and the family of least work per unit time, (1 + 1/p_f) w_f n_f;
  ! lambda is the multiplier at which the sum of |e| meets the
  ! tolerance, and a family with the least error density at no more
  ! work is chosen wherever the tolerance tightens. At a work W of
  ! solves the objective is the error with the work within W,
  ! L_s = sum_k |e_k| + mu (sum_k sum_f c_(k,f) w_f - W) + ..., whose
  ! stationarity is the same at mu = 1/lambda: lambda is where the
  ! steps placed take W.
  !
  ! The error of every family at every step. J does not depend on s,
  ! so every derivative of J_h along s is minus that of J - J_h, and
  ! the error of a design s is E(s0) - (J_h(s) - J_h(s0)) from any base
  ! s0. The base family (of one step, of the highest order in the pool)
  ! is solved on the instants, pinned, and the derivatives of the pins'
  ! multipliers along three colours give the curvature of J_h, and with
  ! it the error of each of its steps (curvature_errors), and its
  ! uncertainty, the residual of the curvature's sum over the steps.
  ! The change of J_h were step k's family that of a chain of f, the
  ! disagreement with that chain, is the derivative along c_(k,f) to
  ! first order, so that e_k(f) = e_k(base) less it. The errors of a
  ! family reach as far below the base family's as the curvature
  ! resolves the base family's own.
  !
  ! The rounds. Each round solves the base family on the instants as
  ! they stand, measures the error and the work of the present design,
  ! and places the instants and chooses the families by the conditions
  ! above.
  !
  !      solve the base family, pinned --> e_k(f) of every family
  !        ^                                        |
  !        |                                        v
  !      place the instants and the   <-- measure the design, then
  !      families at lambda               lambda by pool_choice
  !
  ! The step control is that of the design's own iteration: the merit
  ! of a design is its work plus its error beyond the tolerance times
  ! the penalty, at least twice the multiplier lambda; a design whose
  ! merit falls by less than a tenth of the fall the model of the
  ! design accepted before it predicted (its error density over each
  ! step times the step to the power p + 1), or on which the base
  ! family does not converge, is refused, and the design halfway to it
  ! in the logarithm of the step density is measured in its place.
  !
  ! The end. The rounds end where a design placed is one measured
  ! before, where the design meets the tolerance and the placement does
  ! not lower its work, where a design solved fails the tolerance after
  ! one that met it, or where the design halfway has the count of the
  ! design accepted. The design returned is, of those measured, the one
  ! of least work that met the tolerance, or of least error where none
  ! did, solved with its own families from the base family's values,
  ! the user's expansion along the design restored; its error is
  ! E(base) - (J_h - J_h(base)). Invalid input: a free design, a pool
  ! without a family of one step, a chain of other than one block per
  ! instant, fewer than four instants.
  !===================================================================!

  subroutine pool_iteration(this, placement, estimate, solution, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discretization)     , intent(in)           :: this
    type(equidistribution)    , intent(in)           :: placement
    type(discrete_field)      , intent(in)           :: estimate
    type(discrete_field)      , intent(out)          :: solution

    ! a design of the rounds: its instants and chain, its solves, and
    ! its error by the errors of the round that measured it
    type :: design_record
       real(dp)   , allocatable :: instants(:)
       type(chain)              :: schemes
       integer                  :: work = 0
       real(dp)                 :: error = 0.0_dp
       logical                  :: met = .false.
       real(dp)                 :: tolerance = 0.0_dp
    end type design_record

    type(discretization)             :: iterate, base_residual
    type(discrete_field)             :: start, base_solution, objective_field, accepted_solution
    type(design_record), allocatable :: designs(:)
    type(expansion)                  :: original
    type(family)                     :: base
    type(family), allocatable        :: pool(:)
    type(chain)                      :: proposed_schemes

    real(dp), allocatable          :: t(:), e_base(:), eta(:), e(:,:), gradient(:,:,:), partial(:,:), density(:)
    real(dp), allocatable          :: sigma(:)
    type(discrete_field)           :: sigma_field
    real(dp), allocatable          :: proposed(:), accepted_t(:), accepted_e(:,:)
    integer , allocatable          :: depth(:), proposed_family(:)
    character(len=32), allocatable :: names(:)
    real(dp)                       :: scale, tol, error_current, j_base, j_final, uncertainty, lambda, penalty, predicted, decrease
    integer                        :: nf, top, g, n, k, round, returned, a, level, accepted
    logical                        :: converged, refused, at_work

    if (this % free_design()) then
       error stop 'operation_lagrangian: a pool of families is chosen for a design fixed by an equality'
    end if
    if ((placement % tolerance > 0.0_dp) .eqv. (placement % work > 0)) then
       error stop 'operation_lagrangian: a pool of families is chosen to a tolerance on the error of J or at a work, &
            &a number of solves, one of the two'
    end if
    at_work = placement % work > 0
    if (.not. allocated(this % objective)) then
       error stop 'operation_lagrangian: a pool of families is chosen by the error of the objective; the residual &
            &has none'
    end if
    if (.not. this % with_adjoint) then
       error stop 'operation_lagrangian: a pool of families reads the multipliers of the pins of the instants; the &
            &equations are paired with their multiplier'
    end if
    iterate = this
    pool = placement % pool
    nf   = iterate % manifold % num_unknowns
    top  = top_degree(iterate % rule, nf)
    allocate(names(nf))
    names = iterate % manifold % unknown_name(1:nf)
    allocate(depth(size(pool)))
    do g = 1, size(pool)
       depth(g) = pool(g) % history_depth(top)
    end do
    ! the base family: of one step, the highest order, the fewest stages
    a = 0
    do g = 1, size(pool)
       if (depth(g) /= 1) cycle
       if (a == 0) then
          a = g
       else if (pool(g) % accuracy() > pool(a) % accuracy() .or. (pool(g) % accuracy() == pool(a) % accuracy() &
            & .and. pool(g) % num_stages() < pool(a) % num_stages())) then
          a = g
       end if
    end do
    if (a == 0) then
       error stop 'operation_lagrangian: a pool of families includes a family of one step, whose errors the curvature gives'
    end if
    base   = pool(a)
    original = iterate % points % expansion
    if (iterate % schemes % num_blocks() /= iterate % points % num_instants()) then
       error stop 'operation_lagrangian: a pool of families chooses the family of each step, a chain of one block &
            &per instant'
    end if

    ! the rounds print their own lines, their solves none
    level = verbosity
    call set_verbosity(0)
    start = estimate
    round = 0
    accepted = 0
    penalty = 0.0_dp
    predicted = 0.0_dp
    allocate(designs(0))
    do
       round = round + 1
       t = iterate % points % instant
       n = size(t)
       if (n < 4) then
          error stop 'operation_lagrangian: the curvature of J_h gives the error of each step from four instants'
       end if
       call solve_base(converged)
       if (converged) then
          ! the decay rate of the fastest mode at each instant, where stated
          if (allocated(placement % stiffness)) then
             sigma_field = placement % stiffness % at(base_solution)
             sigma = [(max(sigma_field % value(k, 1), 0.0_dp), k = 1, n)]
          end if
          ! the error of each family at each step, and of the present design
          if (allocated(e)) deallocate(e)
          allocate(e(n, size(pool)))
          do g = 1, size(pool)
             eta = base_residual % time_disagreement(base_solution, &
                  & chain([(base, k = 1, min(depth(g), n)), (pool(g), k = depth(g) + 1, n)], from=[(k, k = 1, n)]), by=by)
             e(:, g) = e_base - eta
          end do
          eta = base_residual % time_disagreement(base_solution, iterate % schemes, by=by)
          error_current = sum(abs(e_base(2:n) - eta(2:n)))

          ! the tolerance, relative to the sum over the steps of |w f|
          ! over the base family's nodes of the step, unless absolute
          scale = 1.0_dp
          if (.not. placement % absolute) then
             if (iterate % objective % integrated_part == TIME_FACE) then
                scale = abs(j_base)
             else
                call base_residual % objective % differential(base_solution, gradient, partial, density)
                scale = stepwise_scale(base_solution % node_weight, density, base_solution % node_position, t)
             end if
          end if
          tol = placement % tolerance * scale
          designs = [designs, design_record(t, iterate % schemes, chain_work(iterate % schemes), error_current, &
               & error_current <= tol, tol)]
          if (at_work) designs(round) % met = designs(round) % work <= placement % work
          if (level >= 1 .and. at_work) then
             print '(a, i0, a, i0, a, es12.4, a, es10.2, a, i0, a, i0)', 'pool round ', round, ': instants ', n, &
                  & '  error ', error_current, '  uncertainty ', uncertainty, '  work ', placement % work, &
                  & '  solves ', designs(round) % work
          else if (level >= 1) then
             print '(a, i0, a, i0, a, es12.4, a, es10.2, a, es12.4, a, i0)', 'pool round ', round, ': instants ', n, &
                  & '  error ', error_current, '  uncertainty ', uncertainty, '  tolerance ', tol, '  solves ', &
                  & designs(round) % work
          end if
       else
          ! a design on which the base family does not converge fails the
          ! tolerance, no error measured
          if (accepted == 0) then
             error stop 'operation_lagrangian: the base family of the pool does not converge on the instants given'
          end if
          designs = [designs, design_record(t, iterate % schemes, chain_work(iterate % schemes), huge(1.0_dp), &
               & .false., huge(1.0_dp))]
          if (level >= 1) print '(a, i0, a, i0, a)', 'pool round ', round, ': instants ', n, &
               & '  the base family does not converge'
       end if

       ! a design solved that fails the tolerance after one that met it
       ! ends the rounds; one not solved is refused, as before any met
       if (converged .and. .not. designs(round) % met .and. any(designs(1:round - 1) % met)) exit
       ! the step control, as of the design's own iteration: a design
       ! that does not converge, or whose merit falls by less than a
       ! tenth of the fall the model of the design accepted predicted,
       ! is refused, and the design halfway from that one to it measured
       ! in its place
       if (accepted > 0) then
          refused = .not. converged
          if (converged) then
             decrease = merit(designs(accepted)) - merit(designs(round))
             refused  = refusal(decrease, predicted, merit(designs(accepted)))
             if (refused .and. level >= 1) print '(a, i0, a, es12.4, a, es12.4)', 'pool round ', round, &
                  & ': refused, the merit fell by ', decrease, ' where the model predicted ', predicted
          end if
          if (refused) then
             t = accepted_t
             n = size(t)
             e = accepted_e
             call halfway(proposed, proposed_family)
             ! the step shortened to the count of the design accepted, or
             ! to a design measured, ends the rounds
             if (size(proposed) == n) exit
             if (any([(same_design(designs(k)), k = 1, size(designs))])) exit
             proposed_schemes = chain([(pool(proposed_family(k)), k = 1, size(proposed))], &
                  & from=[(k, k = 1, size(proposed))])
             if (level >= 1) then
                print '(a, i0, a, i0, a, i0, a, a)', 'pool round ', round, ': halfway ', size(proposed), &
                     & '  solves ', chain_work(proposed_schemes), '  steps', runs(proposed_schemes)
             end if
             predicted = merit(designs(accepted)) - modelled_merit(proposed, proposed_family)
             call iterate % points % set_instants(proposed)
             iterate % schemes = proposed_schemes
             start = discrete_field(iterate % points, values_at(accepted_solution, accepted_t, proposed, nf), names)
             cycle
          end if
       end if
       accepted          = round
       accepted_solution = base_solution
       accepted_t        = t
       accepted_e        = e
       if (all(e == 0.0_dp)) then
          if (level >= 1) print '(a)', 'pool: the error is zero at every step'
          exit
       end if

       ! the placement and the families by the stationarity of L_s, each
       ! penalty of the merit at least twice the multiplier of the error
       call pool_choice(tol, proposed, proposed_family, lambda)
       ! the multiplier of the work, where the work is given, is 1/lambda
       if (at_work) then
          penalty = merit_penalty(penalty, 1.0_dp / lambda)
       else
          penalty = merit_penalty(penalty, lambda)
       end if
       proposed_schemes = chain([(pool(proposed_family(k)), k = 1, size(proposed))], &
            & from=[(k, k = 1, size(proposed))])
       if (level >= 1) then
          print '(a, i0, a, i0, a, i0, a, a)', 'pool round ', round, ': placed ', size(proposed), &
               & '  solves ', chain_work(proposed_schemes), '  steps', runs(proposed_schemes)
       end if
       if (any([(same_design(designs(k)), k = 1, size(designs))])) exit
       if (designs(round) % met .and. at_work) then
          if (modelled_error(proposed, proposed_family) >= designs(round) % error) exit
       else if (designs(round) % met) then
          if (chain_work(proposed_schemes) >= designs(round) % work) exit
       end if
       predicted = merit(designs(accepted)) - modelled_merit(proposed, proposed_family)
       call iterate % points % set_instants(proposed)
       iterate % schemes = proposed_schemes
       start = discrete_field(iterate % points, values_at(base_solution, t, proposed, nf), names)
    end do

    ! the design returned: of the designs measured, the one of least
    ! work that met the tolerance, the latest of equal work, or the one
    ! of least error where none met it; at a work, the one of least
    ! error within it, or of least work where none is
    returned = size(designs)
    if (any(designs % met)) then
       do k = size(designs), 1, -1
          if (.not. designs(k) % met) cycle
          if (.not. designs(returned) % met) then
             returned = k
          else if (at_work) then
             if (designs(k) % error < designs(returned) % error) returned = k
          else if (designs(k) % work < designs(returned) % work) then
             returned = k
          end if
       end do
    else if (at_work) then
       returned = minloc(designs % work, dim=1)
    else
       returned = minloc(designs % error, dim=1)
    end if
    if (returned /= size(designs)) then
       call iterate % points % set_instants(designs(returned) % instants)
       iterate % schemes = designs(returned) % schemes
       start = discrete_field(iterate % points, values_at(accepted_solution, accepted_t, designs(returned) % instants, &
            & nf), names)
       t = iterate % points % instant
       n = size(t)
       call solve_base(converged)
       if (.not. converged) then
          error stop 'operation_lagrangian: the base family of the pool does not converge again on a design it converged on'
       end if
       start = discrete_field(iterate % points, values_at(base_solution, t, t, nf), names)
    else
       start = discrete_field(iterate % points, values_at(base_solution, t, t, nf), names)
    end if
    iterate % points % expansion = original
    call set_verbosity(level)
    call iterate % zero_at_design(start, solution, by=by)
    objective_field = iterate % objective % at(solution)
    j_final = objective_field % value(1, 1)
    if (level >= 1) then
       print '(a, i0, a, i0, a, a)', 'pool: instants ', iterate % points % num_instants(), &
            & '  solves ', chain_work(iterate % schemes), '  steps', runs(iterate % schemes)
       if (at_work) then
          print '(a, es12.4, a, es10.2, a, i0)', 'pool: the error of J estimated ', sum(e_base) - (j_final - j_base), &
               & '  uncertainty ', uncertainty, '  work ', placement % work
       else
          print '(a, es12.4, a, es10.2, a, es12.4)', 'pool: the error of J estimated ', sum(e_base) - (j_final - j_base), &
               & '  uncertainty ', uncertainty, '  tolerance ', tol
       end if
    end if

  contains

    !-----------------------------------------------------------------!
    ! Returns the families of a chain's steps, each run of one family
    ! by its name, its order and the steps it takes: ' name(p) xm' for
    ! each run
    !-----------------------------------------------------------------!

    function runs(schemes) result(line)

      type(chain), intent(in)       :: schemes
      character(len=:), allocatable :: line

      character(len=16) :: steps
      integer           :: k, first

      line  = ''
      first = 2
      do k = 2, schemes % num_blocks()
         if (k < schemes % num_blocks()) then
            if (trim(schemes % scheme(k + 1) % name()) == trim(schemes % scheme(first) % name()) .and. &
                 & schemes % scheme(k + 1) % accuracy() == schemes % scheme(first) % accuracy()) cycle
         end if
         write(steps, '(i0)') k - first + 1
         line  = line // ' ' // trim(schemes % scheme(first) % name()) // '(' &
              & // digit(schemes % scheme(first) % accuracy()) // ') x' // trim(steps)
         first = k + 1
      end do

    end function runs

    !-----------------------------------------------------------------!
    ! Solves the base family on the instants t, by the curvature
    ! expansion: its solution, the error of each of its steps and its
    ! J_h, or converged false
    !-----------------------------------------------------------------!

    subroutine solve_base(converged)

      logical, intent(out) :: converged

      base_residual = iterate
      base_residual % schemes      = chain([(base, k = 1, n)], from=[(k, k = 1, n)])
      ! the instants pinned, the curvature their multipliers' derivatives
      base_residual % instant_multiplier = 'pin of the instants'
      base_residual % points % expansion = curvature_expansion(original, n)
      call base_residual % zero_at_design(start, base_solution, converged=converged, by=by)
      if (.not. converged) return
      e_base = base_residual % curvature_errors(base_solution, base % accuracy(), uncertainty)
      objective_field = base_residual % objective % at(base_solution)
      j_base = objective_field % value(1, 1)

    end subroutine solve_base

    !-----------------------------------------------------------------!
    ! Returns the solves of the steps of a chain of one block per
    ! instant: the stages of each step's family
    !-----------------------------------------------------------------!

    integer function chain_work(schemes)

      type(chain), intent(in) :: schemes

      integer :: k

      chain_work = 0
      do k = 2, schemes % num_blocks()
         chain_work = chain_work + schemes % scheme(k) % num_stages()
      end do

    end function chain_work

    !-----------------------------------------------------------------!
    ! Returns the digit of an order, nine at most
    !-----------------------------------------------------------------!

    character(len=1) function digit(p)

      integer, intent(in) :: p

      write(digit, '(i1)') min(p, 9)

    end function digit

    !-----------------------------------------------------------------!
    ! Returns whether the design placed is the design recorded: its
    ! families, and its instants to the rounding
    !-----------------------------------------------------------------!

    logical function same_design(record)

      type(design_record), intent(in) :: record

      same_design = same_families(record)
      if (.not. same_design) return
      same_design = all(abs(record % instants - proposed) <= 4.0_dp * epsilon(1.0_dp) * maxval(abs(proposed)))

    end function same_design

    !-----------------------------------------------------------------!
    ! Returns whether the steps placed are as many as recorded, each
    ! of the family recorded
    !-----------------------------------------------------------------!

    logical function same_families(record)

      type(design_record), intent(in) :: record

      integer :: k

      same_families = size(record % instants) == size(proposed)
      if (.not. same_families) return
      do k = 2, size(proposed)
         same_families = same_families .and. trim(record % schemes % scheme(k) % name()) &
              & == trim(pool(proposed_family(k)) % name()) .and. record % schemes % scheme(k) % accuracy() &
              & == pool(proposed_family(k)) % accuracy()
      end do

    end function same_families

    !-----------------------------------------------------------------!
    ! Returns the merit of a design measured: its work, and its error
    ! beyond the tolerance at the penalty; at a work, its error, and
    ! its work beyond the work at the penalty
    !
    !      to a tolerance   work + penalty max(error - tolerance, 0)
    !      at a work        error + penalty max(work - W, 0)
    !-----------------------------------------------------------------!

    real(dp) function merit(record)

      type(design_record), intent(in) :: record

      if (at_work) then
         merit = record % error + penalty * max(real(record % work - placement % work, dp), 0.0_dp)
      else
         merit = real(record % work, dp) + penalty * max(record % error - record % tolerance, 0.0_dp)
      end if

    end function merit

    !-----------------------------------------------------------------!
    ! Returns the merit of a design placed, its error by the model of
    ! the design accepted
    !-----------------------------------------------------------------!

    real(dp) function modelled_merit(placed, families)

      real(dp), intent(in) :: placed(:)
      integer , intent(in) :: families(:)

      integer :: work, j

      work = sum([(pool(families(j)) % num_stages(), j = 2, size(placed))])
      if (at_work) then
         modelled_merit = modelled_error(placed, families) + penalty * max(real(work - placement % work, dp), 0.0_dp)
      else
         modelled_merit = real(work, dp) + penalty * max(modelled_error(placed, families) &
              & - designs(accepted) % tolerance, 0.0_dp)
      end if

    end function modelled_merit

    !-----------------------------------------------------------------!
    ! Returns the error of a design placed by the model of the design
    ! accepted, on the instants t: on each step of length h and family
    ! g, the mean error density of g over the step accepted its
    ! midpoint lies in, times h^(p_g + 1)
    !-----------------------------------------------------------------!

    real(dp) function modelled_error(placed, families)

      real(dp), intent(in) :: placed(:)
      integer , intent(in) :: families(:)

      real(dp) :: middle
      integer  :: j, cell

      modelled_error = 0.0_dp
      cell = 2
      do j = 2, size(placed)
         middle = 0.5_dp * (placed(j - 1) + placed(j))
         do while (cell < n .and. t(cell) < middle)
            cell = cell + 1
         end do
         modelled_error = modelled_error + density_mean(cell, families(j)) * (placed(j) - placed(j - 1)) &
              & **(pool(families(j)) % accuracy() + 1)
      end do

    end function modelled_error

    !-----------------------------------------------------------------!
    ! Returns the design halfway from the design accepted, on the
    ! instants t, to the design refused, in the logarithm of the step
    ! density: the steps per unit time the geometric mean of the two
    ! designs', the count of steps its integral, three at least, the
    ! instants its quantiles; each step takes the refused design's
    ! family where its midpoint lies, or the base family where the
    ! history or the ratio rows exclude that one
    !
    !      n_halfway = (n_accepted n_refused)^(1/2)
    !-----------------------------------------------------------------!

    subroutine halfway(placed, families)

      real(dp), allocatable, intent(inout) :: placed(:)
      integer , allocatable, intent(inout) :: families(:)

      real(dp), allocatable :: refused_at(:), s(:), mass(:), h(:)
      integer , allocatable :: refused_family(:)
      real(dp)              :: middle
      integer               :: i, j, k, m, r, steps, g

      call move_alloc(placed, refused_at)
      call move_alloc(families, refused_family)
      ! the instants of both designs in order
      allocate(s(size(t) + size(refused_at)))
      i = 1
      j = 1
      do m = 1, size(s)
         if (j > size(refused_at)) then
            s(m) = t(i)
            i = i + 1
         else if (i > size(t)) then
            s(m) = refused_at(j)
            j = j + 1
         else if (t(i) <= refused_at(j)) then
            s(m) = t(i)
            i = i + 1
         else
            s(m) = refused_at(j)
            j = j + 1
         end if
      end do
      ! the mass of the mean density between them
      allocate(mass(size(s)), source=0.0_dp)
      k = 2
      r = 2
      do i = 2, size(s)
         mass(i) = mass(i - 1)
         if (s(i) == s(i - 1)) cycle
         middle = 0.5_dp * (s(i - 1) + s(i))
         do while (t(k) < middle)
            k = k + 1
         end do
         do while (refused_at(r) < middle)
            r = r + 1
         end do
         mass(i) = mass(i) + (s(i) - s(i - 1)) / sqrt((t(k) - t(k - 1)) * (refused_at(r) - refused_at(r - 1)))
      end do
      ! the count and the quantiles
      steps  = max(3, ceiling(mass(size(s))))
      placed = quantiles(s, mass, steps + 1)
      ! each step's family
      h = placed(2:) - placed(:steps)
      allocate(families(steps + 1), source=a)
      r = 2
      do j = 2, steps + 1
         middle = 0.5_dp * (placed(j - 1) + placed(j))
         do while (r < size(refused_at) .and. refused_at(r) < middle)
            r = r + 1
         end do
         g = refused_family(r)
         if (j - depth(g) < 1) cycle
         if (j > 2) then
            if (h(j - 1) > pool(g) % step_ratio_bound() * h(j - 2)) cycle
         end if
         families(j) = g
      end do

    end subroutine halfway

    !-----------------------------------------------------------------!
    ! Returns the placement by the stationarity of L_s: at each step k
    ! of the instants t, of length h_k, each family's error density a,
    ! the mean of |psi| over the step (density_mean), and steps per
    ! unit time n_f = (lambda p_f a / w_f)^(1/(p_f + 1)), the family of
    ! least (1 + 1/p_f) w_f n_f; lambda where the error, the sum over the
    ! steps of h_k w_f n_f / (lambda p_f), is the tolerance, or where
    ! the solves of the steps placed are the work, by bisection of
    ! log lambda to the rounding, and the placement at lambda; and
    ! lambda.
    !
    !      low <= lambda <= high,   middle = (low high)^(1/2)
    !-----------------------------------------------------------------!

    subroutine pool_choice(tol, placed, families, lambda)

      real(dp)             , intent(in)  :: tol
      real(dp), allocatable, intent(out) :: placed(:)
      integer , allocatable, intent(out) :: families(:)
      real(dp)             , intent(out) :: lambda

      real(dp) :: low, high, middle

      ! the bracket of lambda: the error falls and the work rises as
      ! lambda grows
      low  = 1.0_dp
      high = 1.0_dp
      do while (excess_at(low, tol) < 0.0_dp .and. low > tiny(1.0_dp))
         low = low / 2.0_dp
      end do
      do while (excess_at(high, tol) > 0.0_dp)
         high = high * 2.0_dp
      end do
      do
         middle = sqrt(low * high)
         if (middle <= low .or. middle >= high) exit
         if (excess_at(middle, tol) > 0.0_dp) then
            low = middle
         else
            high = middle
         end if
      end do
      ! within the tolerance at high, within the work at low
      lambda = merge(low, high, at_work)
      call placement_at(lambda, placed, families)

    end subroutine pool_choice

    !-----------------------------------------------------------------!
    ! Returns the excess at lambda of the error over the tolerance, or
    ! of the work over the solves of the steps placed, which falls as
    ! lambda grows
    !-----------------------------------------------------------------!

    real(dp) function excess_at(lambda, tol)

      real(dp), intent(in) :: lambda, tol

      real(dp), allocatable :: placed(:)
      integer , allocatable :: families(:)
      integer               :: j

      if (at_work) then
         call placement_at(lambda, placed, families)
         excess_at = real(placement % work - sum([(pool(families(j)) % num_stages(), j = 2, size(placed))]), dp) &
              & + 0.5_dp
      else
         excess_at = error_at(lambda) - tol
      end if

    end function excess_at

    !-----------------------------------------------------------------!
    ! Returns the placement at lambda: the count of steps the integral
    ! of n, three at least for the curvature, the instants its
    ! quantiles; each step placed takes the family chosen where its
    ! midpoint lies, unless the history or the ratio rows exclude it
    ! there, the least work per unit time among those they admit in its
    ! place
    !
    !      mass(t) = integral of n from t_1 to t
    !      t'_j    where mass = mass(t_N) (j - 1) / steps
    !-----------------------------------------------------------------!

    subroutine placement_at(lambda, placed, families)

      real(dp)             , intent(in)  :: lambda
      real(dp), allocatable, intent(out) :: placed(:)
      integer , allocatable, intent(out) :: families(:)

      real(dp), allocatable :: rate(:), mass(:), h(:)
      integer , allocatable :: choice(:)
      integer               :: k, j, steps, cell

      call density_at(lambda, rate, choice)

      ! the count and the quantiles of the density
      allocate(mass(n), source=0.0_dp)
      do k = 2, n
         mass(k) = mass(k - 1) + rate(k) * (t(k) - t(k - 1))
      end do
      steps  = max(3, ceiling(mass(n)))
      placed = quantiles(t, mass, steps + 1)

      ! each step's family: the choice where its midpoint lies, among
      ! those the history and the ratio rows admit
      h = placed(2:) - placed(:steps)
      allocate(families(steps + 1), source=a)
      do j = 2, steps + 1
         cell = 2
         do while (cell < n .and. t(cell) < 0.5_dp * (placed(j - 1) + placed(j)))
            cell = cell + 1
         end do
         families(j) = admitted_choice(cell, j, h, lambda)
      end do

    end subroutine placement_at

    !-----------------------------------------------------------------!
    ! Returns the error of the choice at lambda: the sum over the steps
    ! of h_k w_f n_f / (lambda p_f)
    !-----------------------------------------------------------------!

    real(dp) function error_at(lambda)

      real(dp), intent(in) :: lambda

      real(dp), allocatable :: rate(:)
      integer , allocatable :: choice(:)
      integer               :: k

      call density_at(lambda, rate, choice)
      error_at = 0.0_dp
      ! a n^(-p) per unit time, which is w n / (lambda p) where the
      ! accuracy sets n and less where the stability does
      do k = 2, n
         if (rate(k) <= 0.0_dp) cycle
         error_at = error_at + (t(k) - t(k - 1)) * density_mean(k, choice(k)) &
              & * rate(k)**(-real(pool(choice(k)) % accuracy(), dp))
      end do

    end function error_at

    !-----------------------------------------------------------------!
    ! Returns the steps per unit time and the family chosen at each
    ! step at lambda: the family of least ranked value among those the
    ! history rows admit
    !-----------------------------------------------------------------!

    subroutine density_at(lambda, rate, choice)

      real(dp)             , intent(in)  :: lambda
      real(dp), allocatable, intent(out) :: rate(:)
      integer , allocatable, intent(out) :: choice(:)

      real(dp) :: work, least, n_f
      integer  :: k, g

      allocate(rate(n), source=0.0_dp)
      allocate(choice(n), source=a)
      do k = 2, n
         least = huge(1.0_dp)
         do g = 1, size(pool)
            ! the history rows: no family at a step it would read an
            ! instant before the first from
            if (k - depth(g) < 1) cycle
            n_f  = steps_per_time(k, g, lambda)
            work = ranked_value(k, g, lambda, n_f)
            if (work < least) then
               least     = work
               rate(k)   = n_f
               choice(k) = g
            end if
         end do
      end do

    end subroutine density_at

    !-----------------------------------------------------------------!
    ! Returns the value by which family g is ranked at step k at the
    ! steps per unit time n_f: under the ranking lagrangian the
    ! stationary value of the pool's Lagrangian per unit time, its work
    ! and lambda times its error, a the error density,
    !
    !      l_f = w_f n_f + lambda a n_f^(-p_f),
    !
    ! which where the accuracy sets n_f is (1 + 1/p_f) w_f n_f, the
    ! value of the ranking accuracy at every n_f; a family of no error
    ! density has n_f = 0 where the stability does not raise it, and its
    ! value is its work
    !-----------------------------------------------------------------!

    real(dp) function ranked_value(k, g, lambda, n_f)

      integer , intent(in) :: k, g
      real(dp), intent(in) :: lambda, n_f

      real(dp) :: p, a_f

      p = real(pool(g) % accuracy(), dp)
      if (placement % ranking /= 'lagrangian' .and. placement % ranking /= 'accuracy') &
           & error stop 'operation_lagrangian: the ranking of a pool is lagrangian or accuracy'
      if (placement % ranking == 'accuracy') then
         ranked_value = (1.0_dp + 1.0_dp / p) * pool(g) % num_stages() * n_f
         return
      end if
      ranked_value = pool(g) % num_stages() * n_f
      a_f = density_mean(k, g)
      if (a_f > 0.0_dp .and. n_f > 0.0_dp) ranked_value = ranked_value + lambda * a_f * n_f**(-p)

    end function ranked_value

    !-----------------------------------------------------------------!
    ! Returns the steps per unit time of family g at step k,
    ! n_f = (lambda p_f a / w_f)^(1/(p_f + 1))
    !-----------------------------------------------------------------!

    real(dp) function steps_per_time(k, g, lambda)

      integer , intent(in) :: k, g
      real(dp), intent(in) :: lambda

      real(dp) :: p

      p = real(pool(g) % accuracy(), dp)
      steps_per_time = (lambda * p * density_mean(k, g) / pool(g) % num_stages())**(1.0_dp / (p + 1.0_dp))
      ! the stability of the family: at least the steps per unit time
      ! that keep h sigma within its interval
      if (allocated(placement % stiffness) .and. allocated(sigma)) then
         if (pool(g) % stability_bound() < huge(1.0_dp)) &
              & steps_per_time = max(steps_per_time, max(sigma(k - 1), sigma(k)) / pool(g) % stability_bound())
      end if

    end function steps_per_time

    !-----------------------------------------------------------------!
    ! Returns the error density of family g over step k, the mean of
    ! its absolute value: the density psi = e / h^(p + 1), the error of
    ! the step over its step to the power of the order, is a smooth
    ! function of t, signed; its values at the steps' midpoints are
    ! joined linearly, constant beyond the first and the last, and
    ! |psi| integrated over the step, so that a step at which psi
    ! changes sign is weighed by the density about it, not by the sum
    ! its signs cancel in
    !
    !      psi(k - 1)        psi(k)         psi(k + 1)
    !          o--------------o--------------o          the midpoints
    !                 |---- step k ----|
    !-----------------------------------------------------------------!

    real(dp) function density_mean(k, g)

      integer, intent(in) :: k, g

      real(dp) :: midpoint, left, right, at_left, at_right, here

      here     = psi(k, g)
      midpoint = 0.5_dp * (t(k - 1) + t(k))
      at_left  = here
      at_right = here
      if (k > 2) then
         left    = 0.5_dp * (t(k - 2) + t(k - 1))
         at_left = here + (psi(k - 1, g) - here) * (midpoint - t(k - 1)) / (midpoint - left)
      end if
      if (k < n) then
         right    = 0.5_dp * (t(k) + t(k + 1))
         at_right = here + (psi(k + 1, g) - here) * (t(k) - midpoint) / (right - midpoint)
      end if
      density_mean = (absolute_integral(at_left, here) + absolute_integral(here, at_right)) / 2.0_dp

    end function density_mean

    !-----------------------------------------------------------------!
    ! Returns the signed error density of family g at step k,
    ! e / h^(p + 1)
    !-----------------------------------------------------------------!

    real(dp) function psi(k, g)

      integer, intent(in) :: k, g

      psi = e(k, g) / (t(k) - t(k - 1))**(pool(g) % accuracy() + 1)

    end function psi

    !-----------------------------------------------------------------!
    ! Returns the mean of |v| over an interval on which v is linear
    ! from v0 to v1
    !
    !      of one sign      (|v0| + |v1|) / 2
    !      of two signs     (v0^2 + v1^2) / (2 (|v0| + |v1|))
    !-----------------------------------------------------------------!

    pure real(dp) function absolute_integral(v0, v1)

      real(dp), intent(in) :: v0, v1

      if (v0 * v1 >= 0.0_dp) then
         absolute_integral = 0.5_dp * (abs(v0) + abs(v1))
      else
         absolute_integral = 0.5_dp * (v0**2 + v1**2) / (abs(v0) + abs(v1))
      end if

    end function absolute_integral

    !-----------------------------------------------------------------!
    ! Returns the family of least work per unit time at step cell of
    ! the instants as they stand, among those admitted at step j
    ! placed, h the steps placed
    !-----------------------------------------------------------------!

    integer function admitted_choice(cell, j, h, lambda)

      integer , intent(in) :: cell, j
      real(dp), intent(in) :: h(:), lambda

      real(dp) :: least, work
      integer  :: g

      admitted_choice = a
      least = huge(1.0_dp)
      do g = 1, size(pool)
         if (j - depth(g) < 1) cycle
         if (j > 2) then
            if (h(j - 1) > pool(g) % step_ratio_bound() * h(j - 2)) cycle
         end if
         work = ranked_value(cell, g, lambda, steps_per_time(cell, g, lambda))
         if (work < least) then
            least = work
            admitted_choice = g
         end if
      end do

    end function admitted_choice

  end subroutine pool_iteration

  !===================================================================!
  ! Returns the expansion of the curvature: the original's design
  ! coordinates fixed, of order one along three directions, each moving
  ! every third interior instant, colour c the instants a with
  ! mod(a, 3) = c - 1
  !
  !      instant   1   2   3   4   5   6   7   ...   n
  !      colour    -   3   1   2   3   1   2   ...   -    ends fixed
  !
  ! The derivative along colour c of the multiplier of the pin of
  ! instant b is minus row b of the Hessian of J_h in the instants
  ! summed over the colour's instants, and, where the Hessian's band is
  ! one instant wide, its entry in the column of the one instant of
  ! the colour next to b.
  !===================================================================!

  function curvature_expansion(original, n) result(expanded)

    type(expansion), intent(in) :: original
    integer        , intent(in) :: n
    type(expansion)             :: expanded

    real(dp), allocatable :: seeds(:,:), along(:,:)
    integer               :: a

    allocate(seeds(n, 3), along(max(1, original % num_designs()), 3), source=0.0_dp)
    do a = 2, n - 1
       seeds(a, colour_of(a)) = 1.0_dp
    end do
    expanded = expansion(1, along, seeds)
    if (allocated(original % at))   expanded % at   = original % at
    if (allocated(original % name)) expanded % name = original % name

  end function curvature_expansion

  !===================================================================!
  ! Returns the colour of an instant: one of three, every third instant
  ! alike
  !===================================================================!

  pure integer function colour_of(a)

    integer, intent(in) :: a

    colour_of = mod(a, 3) + 1

  end function colour_of

  !===================================================================!
  ! Returns the error of each step from the curvature of J_h in the
  ! instants, on a solution of a chain of one-step families of order p
  ! by the curvature expansion, the instants pinned: e_k, the error of
  ! J the step into instant k contributes, homogeneous of degree
  ! m = p + 1 in its step, so that with D_a = d^2 J_h / dt_a^2 and
  ! M_a = d^2 J_h / dt_a dt_(a+1), minus the derivatives of the pins'
  ! multipliers along the colours of a and of a + 1,
  !
  !    e_(a+1) = h_(a+1)^2 M_a / (m (m - 1)),   a = 2 .. n - 2,
  !
  ! and at the two steps with an end of the interval, fixed, by the
  ! diagonal at their free instant, D_a = -(M_(a-1) + M_a) the steps'
  ! parts:
  !
  !    e_2 = h_2^2 (-D_2 - M_2) / (m (m - 1))
  !    e_n = h_n^2 (-D_(n-1) - M_(n-2)) / (m (m - 1))
  !
  ! e_1 = 0, no step reaching the first instant. Where the error is the
  ! sum of its steps' parts, D_a + M_(a-1) + M_a = 0 at every instant
  ! a = 3 .. n - 2; its residual there, times the square of the mean of
  ! the two steps over m (m - 1), summed over those instants, is the
  ! uncertainty of the steps' errors.
  !===================================================================!

  function curvature_errors(this, solution, p, uncertainty) result(e)

    class(discretization)     , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: solution
    integer                   , intent(in)            :: p
    real(dp)                  , intent(out), optional :: uncertainty
    real(dp), allocatable                             :: e(:)

    type(discrete_field)  :: pins
    real(dp), allocatable :: diagonal(:), mixed(:), t(:)
    real(dp)              :: m
    integer               :: n, a

    t = this % points % instant
    n = size(t)
    m = real(p + 1, dp)
    pins = solution % fields([this % instant_multiplier])
    allocate(diagonal(n), mixed(n), e(n), source=0.0_dp)
    do a = 2, n - 1
       diagonal(a) = -pins % jet(pins % slot(1), this % points % point_of(a, 1), &
            & 1 + this % points % expansion % column(colour_of(a), 1))
    end do
    do a = 2, n - 2
       mixed(a) = -pins % jet(pins % slot(1), this % points % point_of(a, 1), &
            & 1 + this % points % expansion % column(colour_of(a + 1), 1))
       e(a + 1) = (t(a + 1) - t(a))**2 * mixed(a) / (m * (m - 1.0_dp))
    end do
    e(2) = (t(2) - t(1))**2 * (-diagonal(2) - mixed(2)) / (m * (m - 1.0_dp))
    e(n) = (t(n) - t(n - 1))**2 * (-diagonal(n - 1) - mixed(n - 2)) / (m * (m - 1.0_dp))
    if (present(uncertainty)) then
       uncertainty = 0.0_dp
       do a = 3, n - 2
          uncertainty = uncertainty + (0.5_dp * (t(a + 1) - t(a - 1)))**2 &
               & * abs(diagonal(a) + mixed(a - 1) + mixed(a)) / (m * (m - 1.0_dp))
       end do
    end if

  end function curvature_errors

  !===================================================================!
  ! Returns the values of a solution's first nf components, its
  ! unknowns, at the instants placed, linear along time between the
  ! instants t it is solved at
  !
  !      v(placed_j) = (1 - w) field(t_k) + w field(t_(k+1)),
  !      w = (placed_j - t_k) / (t_(k+1) - t_k)
  !===================================================================!

  function values_at(field, t, placed, nf) result(v)

    type(discrete_field), intent(in) :: field
    real(dp)            , intent(in) :: t(:), placed(:)
    integer             , intent(in) :: nf
    real(dp), allocatable            :: v(:,:)

    real(dp) :: w
    integer  :: j, k

    allocate(v(size(placed), nf))
    k = 1
    do j = 1, size(placed)
       do while (k < size(t) - 1 .and. t(k + 1) < placed(j))
          k = k + 1
       end do
       w = (placed(j) - t(k)) / (t(k + 1) - t(k))
       v(j, :) = (1.0_dp - w) * field % value(k, 1:nf) + w * field % value(k + 1, 1:nf)
    end do

  end function values_at

  !===================================================================!
  ! Returns the disagreement in the design found, the design free: the
  ! error of nu* follows that of the gradient,
  !
  !      nu* - nu_h ~ -H^(-1) E'(nu_h),    E = J - J_h,
  !
  ! and each point's part of E' is the derivative of its eta along each
  ! design coordinate, by the disagreement expanded along it; H the
  ! derivative of the gradient, minus that of the design multipliers
  ! along each coordinate, by the reverse sweep's expansion, one solve
  ! at nu_h.
  !
  !      contribution(p)   |H^(-1) d eta(p) / dnu|
  !      shift             -H^(-1) times the sum over the points of
  !                        d eta / dnu, the estimate of nu* - nu_h
  !      uncertainty       its distance from -H^(-1) (slope_plus -
  !                        slope), the gradients of J+ at Q+ and of
  !                        J_h at Q
  !
  ! Invalid input: an expansion along other than each design
  ! coordinate. A singular H stops the program.
  !===================================================================!

  subroutine design_disagreement(this, solution, slope, slope_plus, contribution, uncertainty, shift, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discretization)     , intent(in)           :: this
    type(discrete_field)      , intent(in)           :: solution
    real(dp)                  , intent(in)           :: slope(:), slope_plus(:)
    real(dp), allocatable     , intent(out)          :: contribution(:), shift(:)
    real(dp)                  , intent(out)          :: uncertainty

    type(discretization)           :: pinned
    type(discrete_field)           :: start, side
    real(dp), allocatable          :: values(:), derivative(:,:), hessian(:,:), eta(:), kappa(:,:), eta_derivative(:,:)
    character(len=32), allocatable :: names(:)
    integer                        :: nd, nf, npts, i, p

    pinned = this
    select type (on => solution % on)
    type is (discrete_manifold)
       pinned % points = on
    end select
    if (.not. along_each_coordinate(pinned % points % expansion)) then
       error stop 'operation_lagrangian: the error of the design found is read along each design coordinate'
    end if
    ! the derivatives of order one, read whatever the order of the
    ! image's expansion
    pinned % points % expansion % order = max(1, pinned % points % expansion % order)
    values = pinned % points % expansion % at
    nd     = size(values)
    nf     = pinned % manifold % num_unknowns
    npts   = pinned % points % num_points()
    allocate(names(nf))
    names = pinned % manifold % unknown_name(1:nf)
    start = discrete_field(pinned % points, solution % value(:, 1:nf), names)
    call pinned % zero_at_design(start, side, kappa=kappa, by=by)
    eta = pinned % time_disagreement(side, derivative=eta_derivative, by=by)
    allocate(derivative(npts, nd), hessian(nd, nd))
    do i = 1, nd
       derivative(:, i) = eta_derivative(:, pinned % points % expansion % column(i, 1))
       hessian(:, i)    = -kappa(:, pinned % points % expansion % column(i, 1))
    end do
    allocate(contribution(npts))
    do p = 1, npts
       contribution(p) = norm2(linear_solution(hessian, derivative(p, :)))
    end do
    shift       = -linear_solution(hessian, sum(derivative, dim=1))
    uncertainty = norm2(shift + linear_solution(hessian, slope_plus - slope))

  end subroutine design_disagreement

  !===================================================================!
  ! Returns the instants of the next placement, count of them. On each
  ! step of a solution's instants, the step into instant k of length
  ! h_k, the step density is e_k^(1/(p_k + 1)) / h_k, e_k the sum over
  ! the cells of |eta| at instant k and p_k the order of the step's
  ! family: the density a_k^(1/(p_k + 1)) of the local error density
  ! a_k = e_k / h_k^(p_k + 1), the stationary point of the error at a
  ! count of steps. The instants are its quantiles, the first and the
  ! last the interval's ends.
  !
  !      mass(k) = mass(k - 1) + e_k^(1/(p_k + 1))
  !      t'_j    where mass = mass(t_N) (j - 1) / (count - 1)
  !
  ! Each step is then limited to the bound the chain's families state
  ! on its ratio to the step before it, from the first step forward
  ! and from the last back, every step only shortened, and the steps
  ! scaled to the interval, which keeps their ratios.
  !
  !      h_k <= bound h_(k-1)    forward from the first step
  !      h_k <= bound h_(k+1)    back from the last
  !      h   scaled to t_N - t_1
  !
  ! A density zero over every step returns no instant.
  !===================================================================!

  function placement_instants(this, solution, eta, count) result(position)

    class(discretization)     , intent(in) :: this
    type(discrete_field)      , intent(in) :: solution
    real(dp)                  , intent(in) :: eta(:)
    integer                   , intent(in) :: count
    real(dp), allocatable                  :: position(:)

    real(dp), allocatable :: t(:), mass(:), h(:)
    integer , allocatable :: accuracy(:)
    real(dp)              :: bound
    integer               :: ninst, ncells, nb, b, first, last, depth, k, c

    select type (on => solution % on)
    type is (discrete_manifold)
       t = on % instant
    class default
       error stop 'operation_lagrangian: an equidistribution places the instants of a manifold'
    end select
    ninst  = size(t)
    ncells = this % points % num_cells()
    nb     = this % schemes % num_blocks()
    allocate(accuracy(ninst), source=1)
    bound = huge(1.0_dp)
    do b = 1, nb
       call this % block_extent(b, first, last, depth)
       accuracy(first + depth:last) = this % schemes % scheme(b) % accuracy()
       bound = min(bound, this % schemes % scheme(b) % step_ratio_bound())
    end do

    ! the step density times the step, the mass of each step, and their
    ! sums from the first instant
    allocate(mass(ninst), source=0.0_dp)
    do k = 2, ninst
       mass(k) = mass(k - 1) + sum([(abs(eta(this % points % point_of(k, c))), c = 1, ncells)]) &
            & ** (1.0_dp / real(accuracy(k) + 1, dp))
    end do
    if (mass(ninst) == 0.0_dp) then
       allocate(position(0))
       return
    end if

    ! the quantiles: instant j of the count at the fraction (j - 1) /
    ! (count - 1) of the mass
    position = quantiles(t, mass, count)

    ! the bound on the ratio of a step to the step before it
    if (bound < huge(1.0_dp)) then
       h = position(2:) - position(:count - 1)
       do k = 2, size(h)
          h(k) = min(h(k), bound * h(k - 1))
       end do
       do k = size(h) - 1, 1, -1
          h(k) = min(h(k), bound * h(k + 1))
       end do
       h = h * (t(ninst) - t(1)) / sum(h)
       do k = 2, count - 1
          position(k) = position(k - 1) + h(k - 1)
       end do
       position(count) = t(ninst)
    end if

  end function placement_instants

  !===================================================================!
  ! Returns the quantiles of a mass cumulative over the abscissae t:
  ! count of them, the first and the last the ends of t, and quantile j
  ! where the mass is the fraction (j - 1) / (count - 1) of its total,
  ! linear in t within the step that reaches it
  !
  !      t'_j    where mass = mass(t_N) (j - 1) / (count - 1)
  !===================================================================!

  pure function quantiles(t, mass, count) result(placed)

    real(dp), intent(in) :: t(:), mass(:)
    integer , intent(in) :: count
    real(dp)             :: placed(count)

    real(dp) :: target
    integer  :: n, j, k

    n             = size(t)
    placed(1)     = t(1)
    placed(count) = t(n)
    k = 2
    do j = 2, count - 1
       target = mass(n) * real(j - 1, dp) / real(count - 1, dp)
       do while (mass(k) < target)
          k = k + 1
       end do
       placed(j) = t(k - 1) + (t(k) - t(k - 1)) * (target - mass(k - 1)) / (mass(k) - mass(k - 1))
    end do

  end function quantiles

  !===================================================================!
  ! Minimizes several Lagrangians on one design, on manifolds of the
  ! same design coordinates, each with its own estimate and solution:
  ! the scenarios of one design. The
  ! design is found where the sum of the Lagrangians is stationary in
  ! it: the sum of their objectives, any of which may have none, least
  ! under the inequalities of all, by the iteration of minimize, every
  ! Lagrangian's forward and reverse sweeps at each iterate and its
  ! multipliers returned with its solution. A coordinate a pin of any
  ! of them fixes does not move. Where one Lagrangian pins it, the
  ! pin's multiplier is the stationarity of the sum in the coordinate,
  ! minus the rate of the least sum of the objectives along its value.
  ! Where several pin it, each pin's multiplier is its own Lagrangian's
  ! share, and their sum is that rate. The stop is minimize's, by the
  ! discrete minimizer by, with converged as minimize returns it. A
  ! Lagrangian may be a join: its parts are members of the design as
  ! the Lagrangians on one manifold are, marched together, and the
  ! estimates and the solutions are one on the manifold of each member,
  ! each Lagrangian on one manifold and each part of a join in turn.
  !
  !      L = L_1 + L_2 + ... on one design s,    dL/ds = 0
  !
  ! Invalid input: not one estimate and one solution for each member;
  ! members of different design coordinates, or none with an
  ! objective (design_iteration).
  !===================================================================!

  subroutine minimize_together(lagrangians, estimates, solutions, checkpoint, snapshots, continued, by, converged, start, &
       & start_of_space)
    type(discrete_minimizer) , intent(in) , optional :: by
    logical                  , intent(out), optional :: converged

    type(discrete_lagrangian), intent(in)            :: lagrangians(:)
    type(discrete_field)     , intent(in)            :: estimates(:)
    type(discrete_field)     , intent(out)           :: solutions(:)
    integer                  , intent(in) , optional :: checkpoint, snapshots
    logical                  , intent(in) , optional :: continued
    integer                  , intent(in) , optional :: start, start_of_space

    type(discretization)     , allocatable :: iterates(:)
    integer                                :: k

    iterates = lagrangians % discretization
    do k = 1, size(iterates)
       call iterates(k) % validate()
       call iterates(k) % continues(continued, start, start_of_space)
    end do
    call design_iteration(iterates, estimates, solutions, checkpoint, snapshots, by=by, converged=converged)

  end subroutine minimize_together

  !===================================================================!
  ! Returns whether a step is refused, by the step control of an
  ! iteration on a design, the design's own (design_iteration) and the
  ! rounds of a pool's (pool_iteration): a step whose merit falls by
  ! less than a tenth of the fall its model predicted is refused, a
  ! fall predicted below the rounding of the merit, of size scale, not
  ! tested
  !===================================================================!

  pure logical function refusal(fall, predicted, scale)

    real(dp), intent(in) :: fall, predicted, scale

    refusal = fall < 0.1_dp * predicted .and. predicted > 1.0e-12_dp * max(1.0_dp, scale)

  end function refusal

  !===================================================================!
  ! Returns whether a condition constrains the design iteration: an
  ! inequality, or an equality on the design factor whose equations are
  ! functionals of the state, whose multiplier the iteration finds as
  ! it finds an inequality's, of either sign. An equality on the design
  ! that reads no state is a pin.
  !===================================================================!

  pure logical function constrains_design(this)

    class(stated_term), intent(in) :: this

    integer :: i

    constrains_design = this % inequality
    if (constrains_design .or. .not. allocated(this % equation)) return
    if (size(this % equation) == 0) return
    constrains_design = this % manifold % is_design_factor() .and. &
         & any([(this % equation(i) % is_integral(), i = 1, size(this % equation))])

  end function constrains_design

  !===================================================================!
  ! Returns each penalty of the merit, at least twice its multiplier and
  ! its last value, or by the rule PENALTY_AVERAGED the mean of its last
  ! value and twice the multiplier (Powell's), at least twice it: a
  ! penalty that follows a falling multiplier down, and settles where
  ! the multipliers settle
  !
  !      rising     p' = max(p, 2 mu)
  !      averaged   p' = max(2 mu, (p + 2 mu) / 2)
  !===================================================================!

  elemental real(dp) function merit_penalty(penalty, multiplier, rule)

    real(dp), intent(in)           :: penalty, multiplier
    integer , intent(in), optional :: rule

    merit_penalty = max(penalty, 2.0_dp * multiplier)
    if (present(rule)) then
       if (rule == PENALTY_AVERAGED) merit_penalty = max(2.0_dp * multiplier, (penalty + 2.0_dp * multiplier) / 2.0_dp)
    end if

  end function merit_penalty

  !===================================================================!
  ! Iterates on the free design of one residual or of several on one
  ! design, as minimize states it: the gradient and the hessian the
  ! sums of every member's, the inequalities those of all, the merit
  ! the sum of the objectives plus each violation times its penalty.
  ! The members are the iterates on one manifold and the parts of each
  ! iterate that is a join, the estimates and the solutions one on the
  ! manifold of each member in that order: an iterate is marched as a
  ! whole, the parts of a join together (joined_zero_at_design), and
  ! each member reads its multipliers of the design, its inequalities
  ! and its objective on its own solution. The smooth maxima of one
  ! union on the parts of a join (united) are one functional: the
  ! pieces of an objective their union's value (joined_objective), and
  ! the pieces of inequalities one inequality, the union of their
  ! values, whose gradient is the sum of the pieces' each times its
  ! share, and whose multiplier weighs every piece in the reverse
  ! sweep, which applies the shares (lagrangian_differential).
  !
  !      at each iterate s
  !        every member     zero_at_design: kappa, and its
  !                         inequalities c and their gradients A
  !        a union          c = U(c_q), A = sum_q pi_q A_q
  !        gradient         -(kappa_1 + kappa_2 + ...), less each
  !                         functional's gradient times its multiplier
  !        hessian          the expansion's, or the BFGS update's from
  !                         the minimizer's bfgs_start
  !        penalty          each at least twice its multiplier, by the
  !                         minimizer's design_penalty
  !        pins             a pinned coordinate's gradient zero, its
  !                         hessian the unit's, its column of A zero
  !        refused          back to the design accepted, the step at
  !                         most half as long, by REFUSAL_BY_SHIFT the
  !                         shift raised
  !        the step         quadratic_step under the inequalities
  !                         c + A d <= (1 - theta) max(c, 0)
  !        its length       at most the trust radius: a quarter of the
  !                         design's length at first, half a step
  !                         refused, twice a step whose merit fell by
  !                         three quarters of the model's; the step
  !                         scaled, the inequalities still met
  !        the end          |dJ/ds + A^T mu| < tolerance, every c <= 0,
  !                         and at the multipliers of the design every
  !                         mu_k |A_k| > -tolerance and every |mu_k c_k|
  !                         below the tolerance of J;
  !                         each pin's multiplier -(dJ/dnu_k + (A^T mu)_k),
  !                         of the sum where one member pins nu_k
  !        the most         at an iterate accepted, the stop of
  !          iterates       minimize: converged false and that design,
  !                         or the program stopped
  !
  ! Invalid input: not one estimate and one solution for each member; a
  ! part of a join that is not a discretization; members of different
  ! design coordinates or designs, or with their equations not paired
  ! with their multipliers; no member with an objective; the pieces of
  ! one union on different iterates.
  !===================================================================!

  subroutine design_iteration(iterates, estimates, solutions, checkpoint, snapshots, by, converged)
    type(discrete_minimizer) , intent(in) , optional :: by
    logical                  , intent(out), optional :: converged

    type(discretization)     , intent(inout), target :: iterates(:)
    type(discrete_field)     , intent(in)            :: estimates(:)
    type(discrete_field)     , intent(out)           :: solutions(:)
    integer                  , intent(in) , optional :: checkpoint, snapshots

    type(discrete_minimizer)         :: defaults
    type(design_member), allocatable :: members(:)
    real(dp), allocatable :: kappa(:,:,:), gradient(:), hessian(:,:), c(:), a(:,:), step(:), mu(:), weight(:)
    real(dp), allocatable :: accepted(:), accepted_gradient(:), accepted_hessian(:,:), accepted_c(:), accepted_a(:,:)
    real(dp), allocatable :: ck(:), ak(:,:), functional_kappa(:,:,:), quasi_hessian(:,:), penalty(:)
    real(dp), allocatable :: own(:,:), lambda(:), mu_design(:), cq(:), aq(:,:), shared_a(:,:), rho(:)
    integer , allocatable :: active(:), first(:), pin(:), pins(:), entered(:), group(:)
    logical , allocatable :: of_state(:), equal(:)
    real(dp)              :: tolerance, stationarity, objective, accepted_objective, shift, reach, predicted, decrease
    real(dp)              :: reduction, radius, theta, relative, objective_tolerance, complementarity, least_mu
    real(dp)              :: law_tolerance
    integer               :: n, j, k, i, p, iteration, quartering, most, penalty_rule, refusal_rule, start_rule
    logical               :: with_accepted, refused, quasi, solvable, met, forward_alone
    character(len=700)    :: message

    ! the stop of the design, the discrete minimizer's or the defaults of
    ! one that states none
    if (present(converged)) converged = .true.
    most         = defaults % design_iterations
    relative     = defaults % design_tolerance
    penalty_rule = defaults % design_penalty
    refusal_rule = defaults % design_refusal
    start_rule   = defaults % bfgs_start
    if (present(by)) then
       most         = by % design_iterations
       relative     = by % design_tolerance
       penalty_rule = by % design_penalty
       refusal_rule = by % design_refusal
       start_rule   = by % bfgs_start
    end if

    ! the members, each iterate on one manifold and each part of a join
    ! in turn, entered(k) the first of the k-th iterate's
    allocate(entered(size(iterates) + 1))
    entered(1) = 1
    do k = 1, size(iterates)
       entered(k + 1) = entered(k) + 1
       if (allocated(iterates(k) % parts)) entered(k + 1) = entered(k) + size(iterates(k) % parts)
    end do
    allocate(members(entered(size(iterates) + 1) - 1))
    do k = 1, size(iterates)
       members(entered(k):entered(k + 1) - 1) % iterate = k
       if (.not. allocated(iterates(k) % parts)) then
          members(entered(k)) % one => iterates(k)
          cycle
       end if
       ! each member's pointer assigned alone: a member formed by its
       ! constructor in an array constructor stops the compiler in use
       select type (parts => iterates(k) % parts)
       class is (discretization)
          do p = 1, size(parts)
             members(entered(k) + p - 1) % one => parts(p)
          end do
       end select
    end do
    if (size(estimates) /= size(members) .or. size(solutions) /= size(members)) then
       error stop 'operation_lagrangian: a design iteration reads one estimate on the manifold of each member, each &
            &Lagrangian on one manifold and each part of a join in turn, and forms one solution on each'
    end if
    do i = 1, size(members)
       if (.not. associated(members(i) % one)) then
          error stop 'operation_lagrangian: the parts of a join on a design are discretizations'
       end if
       associate (one => members(i) % one)
         if (.not. one % with_adjoint) then
            error stop 'operation_lagrangian: Lagrangians on one design have their equations paired with their &
                 &multiplier'
         end if
         if (one % points % expansion % num_designs() /= members(1) % one % points % expansion % num_designs()) then
            error stop 'operation_lagrangian: Lagrangians on one design have the same design coordinates'
         end if
         if (any(one % points % expansion % values() /= members(1) % one % points % expansion % values())) then
            error stop 'operation_lagrangian: Lagrangians on one design begin at the same design'
         end if
       end associate
    end do
    if (.not. any([(allocated(members(i) % one % objective) .or. members(i) % one % constrained_design(), &
         & i = 1, size(members))])) then
       error stop 'operation_lagrangian: Lagrangians on one design have an objective, one at least, or a law on the design'
    end if

    ! the hessian of the model: the expansion's of order one along each
    ! design coordinate, or, of order zero, the damped BFGS update's of
    ! the Lagrangian's gradient, each functional's by its own reverse
    ! sweep
    quasi = all([(members(i) % one % points % expansion % order == 0, i = 1, size(members))])
    do i = 1, size(members)
       if (.not. quasi .and. (members(i) % one % points % expansion % order < 1 .or. &
            & .not. along_each_coordinate(members(i) % one % points % expansion))) then
          error stop 'operation_lagrangian: a free design is found by Newton''s iteration, whose hessian is the &
               &expansion of order one along each design coordinate, or, of order zero, its BFGS update'
       end if
    end do
    ! with no objective and the hessian by the expansion, the march goes
    ! forward alone: the law's jacobian A is the expansion's, and the
    ! reverse sweep's source, dJ/dq + mu dc/dq, is zero, for dJ/dq is
    ! and the multipliers mu of the laws are too, A^T mu = -H s - dJ/ds
    ! with H = sum of mu_k times c_k's hessian zero from the start
    forward_alone = .not. quasi .and. .not. any([(allocated(members(i) % one % objective), i = 1, size(members))])
    do i = 1, size(members)
       members(i) % one % forward_alone = forward_alone
    end do
    if (forward_alone .and. verbosity >= 1) print '(a)', '(design) no objective: each march forward alone, its &
         &reverse sweep of no source'
    n = members(1) % one % points % expansion % num_designs()
    allocate(gradient(n), hessian(n, n), quasi_hessian(n, n), own(n, size(members)), source=0.0_dp)
    ! the coordinates a pin of any member fixes, pins(j) the number of
    ! members that pin the coordinate j
    allocate(pins(n), source=0)
    do i = 1, size(members)
       pin = members(i) % one % pinned_coordinates()
       pins(pin) = pins(pin) + 1
    end do
    pin = pack([(j, j = 1, n)], pins > 0)
    tolerance = 0.0_dp
    ! the inequalities of every member in turn, first(i) the first of
    ! the i-th member's, and the inequality of the iteration each is
    ! (grouped)
    allocate(of_state(0), first(size(members) + 1))
    first(1) = 1
    do i = 1, size(members)
       of_state = [of_state, members(i) % one % functional_laws()]
       first(i + 1) = size(of_state) + 1
    end do
    call grouped()
    allocate(weight(size(of_state)), penalty(size(rho)), source=0.0_dp)
    shift     = 0.0_dp
    reduction = 1.0_dp
    predicted = 0.0_dp
    radius    = huge(1.0_dp)
    with_accepted = .false.
    ! the iterates are counted to the most, and the iteration ends at the
    ! first accepted from there: a refused iterate is not a design
    iteration = 0
    do
       iteration = iteration + 1
       gradient  = 0.0_dp
       hessian   = 0.0_dp
       objective = 0.0_dp
       allocate(cq(0), aq(0, n))
       do k = 1, size(iterates)
          ! the elements of each member at the design, where the points
          ! move with it, and the weights of its functionals
          do i = entered(k), entered(k + 1) - 1
             call members(i) % one % elements_at_design()
             call members(i) % one % points % instants_at_design()
             if (.not. quasi .and. any(of_state(first(i):first(i + 1) - 1))) &
                  & members(i) % one % functional_weight = weight(first(i):first(i + 1) - 1)
          end do
          call marched(k)
          do i = entered(k), entered(k + 1) - 1
             p = i - entered(k) + 1
             if (quasi) then
                call members(i) % one % design_laws_at(solutions(i), ck, ak, -functional_kappa(:, :, p))
             else
                call members(i) % one % design_laws_at(solutions(i), ck, ak)
             end if
             cq = [cq, ck]
             aq = reshape([transpose(aq), transpose(ak)], [size(cq), n], order=[2, 1])
             ! each member's gradient of J: the Lagrangian's less the
             ! functionals' times the multipliers the reverse sweep read;
             ! forward alone, zero, and no term of the hessian
             own(:, i) = 0.0_dp
             if (forward_alone) cycle
             own(:, i) = -kappa(:, 0, p)
             if (.not. quasi) then
                do j = 1, n
                   hessian(:, j) = hessian(:, j) - kappa(:, members(i) % one % points % expansion % column(j, 1), p)
                end do
             end if
          end do
          if (size(of_state) > 0 .or. quasi) objective = objective + objective_of(k)
       end do
       call united_inequalities()
       ! J evaluated only under inequalities or bfgs: without them the
       ! line below states the iterate by |dJ/ds| and s
       if (verbosity >= 1 .and. (size(of_state) > 0 .or. quasi)) &
            & print '(a, i0, a, es24.16, a, *(es24.16))', 'design iterate ', iteration, '  J = ', objective, &
            & '  c = ', c
       if (any(of_state) .and. .not. (quasi .or. forward_alone)) then
          do i = 1, size(members)
             own(:, i) = own(:, i) - matmul(weight(first(i):first(i + 1) - 1), shared_a(first(i):first(i + 1) - 1, :))
          end do
       end if
       gradient = sum(own, dim=2)
       if (quasi) hessian = quasi_hessian
       ! a pinned coordinate does not move: its gradient zero, its row and
       ! column of the hessian the unit's, its column of A zero
       gradient(pin) = 0.0_dp
       hessian(pin, :) = 0.0_dp
       hessian(:, pin) = 0.0_dp
       do j = 1, size(pin)
          hessian(pin(j), pin(j)) = 1.0_dp
       end do
       a(:, pin) = 0.0_dp
       if (all(pins > 0) .and. size(c) > 0) then
          if (maxval(violation(c)) > 1.0e-12_dp * max(1.0_dp, maxval(abs(c)))) then
             error stop 'operation_lagrangian: every design coordinate is pinned and a law on the design is &
                  &not met: no free coordinate can meet it'
          end if
       end if
       if (iteration == 1) then
          tolerance           = relative * max(1.0_dp, norm2(gradient))
          objective_tolerance = relative * max(1.0_dp, abs(objective))
          law_tolerance       = 1.0e-12_dp
          if (any(equal)) law_tolerance = relative * max(1.0_dp, maxval(abs(c), mask=equal))
       end if
       complementarity = 0.0_dp
       least_mu        = 0.0_dp
       if (size(c) == 0 .and. .not. quasi) then
          if (verbosity >= 1) print '(a, i0, a, es12.4, a, *(es24.16))', 'design iteration ', iteration, &
               & '  |dJ/ds| = ', norm2(gradient), '  s = ', members(1) % one % points % expansion % at
          met = norm2(gradient) < tolerance
          if (met .or. iteration >= most) then
             call stop_note(norm2(gradient), 0.0_dp)
             mu = [real(dp) ::]
             call place_multipliers()
             return
          end if
          step = -linear_solution(hessian, gradient)
          do i = 1, size(members)
             members(i) % one % points % expansion % at = members(i) % one % points % expansion % at + step
          end do
          deallocate(cq, aq, c, a, shared_a)
          cycle
       end if

       ! the iterate against the design before it: refused, the step is
       ! taken again from there, shorter
       refused = .false.
       if (with_accepted) then
          decrease = accepted_objective + dot_product(penalty, violation(accepted_c)) &
               & - (objective + dot_product(penalty, violation(c)))
          refused  = refusal(decrease, predicted, abs(accepted_objective) + dot_product(penalty, violation(accepted_c)))
          if (refused) then
             if (verbosity >= 1) print '(a, es12.4, a, es12.4)', 'refused: the merit decreased by ', decrease, &
                  & ' where the model predicted ', predicted
             radius = norm2(step) / 2.0_dp
             do i = 1, size(members)
                members(i) % one % points % expansion % at = accepted
             end do
             gradient  = accepted_gradient
             hessian   = accepted_hessian
             c         = accepted_c
             a         = accepted_a
             objective = accepted_objective
             if (refusal_rule == REFUSAL_BY_SHIFT) shift = max(4.0_dp * shift, reach)
             reduction = reduction / 4.0_dp
          else if (decrease > 0.75_dp * predicted) then
             shift = shift / 4.0_dp
             if (shift < 1.0e-3_dp * reach) shift = 0.0_dp
             reduction = min(1.0_dp, 4.0_dp * reduction)
             radius    = max(radius, 2.0_dp * norm2(step))
          end if
       end if
       if (.not. refused) then
          ! the update of the Lagrangian's hessian by the step accepted and
          ! the change of its gradient, at the multipliers of that step
          if (quasi .and. with_accepted) then
             call bfgs_update(quasi_hessian, members(1) % one % points % expansion % at - accepted, &
                  & gradient + matmul(transpose(a), mu) - accepted_gradient - matmul(transpose(accepted_a), mu), start_rule)
             hessian = quasi_hessian
          end if
          accepted           = members(1) % one % points % expansion % at
          accepted_gradient  = gradient
          accepted_hessian   = hessian
          accepted_c         = c
          accepted_a         = a
          accepted_objective = objective
          ! the trust region of the first step a quarter of the design's
          ! length, unbounded at a design of zero
          if (.not. with_accepted .and. norm2(accepted) > 0.0_dp) radius = norm2(accepted) / 4.0_dp
          with_accepted      = .true.
       end if

       ! the step: the hessian shifted while it is not positive definite;
       ! at a zero gradient, as at a start where J is stationary and a
       ! condition is not met, the curvature of J's own scale, J / s^2,
       ! and the least positive shift where J is zero, so that the
       ! doubling ends
       reach = norm2(gradient) / (0.1_dp * max(1.0_dp, maxval(abs(accepted))))
       if (.not. reach > 0.0_dp) reach = abs(objective) / max(1.0_dp, maxval(abs(accepted)))**2
       if (.not. positive_definite(hessian, shift)) shift = max(shift, reach, tiny(1.0_dp))
       do while (.not. positive_definite(hessian, shift))
          shift = 2.0_dp * shift
       end do
       ! where no step meets the inequalities linearized, each violated
       ! one is required to remove a quarter of its fraction, three
       ! times, and then only not to grow, which the null step meets
       theta = reduction
       do quartering = 0, 4
          call quadratic_step(shifted(hessian, shift), gradient, c - (1.0_dp - theta) * merge(c, max(c, 0.0_dp), equal), &
               & a, step, mu, solvable, equal)
          if (solvable) exit
          theta = merge(0.0_dp, theta / 4.0_dp, quartering == 3)
       end do
       if (.not. solvable) then
          error stop 'operation_lagrangian: no step meets the inequalities on the design, not even the null step'
       end if
       if (norm2(step) > radius) step = step * (radius / norm2(step))
       stationarity = norm2(gradient + matmul(transpose(a), mu))
       if (verbosity >= 1) then
          write(message, '(a, i0, a)') '(a, i0, a, es12.4, a, es12.4, a, ', n, 'es24.16, a, *(es24.16))'
          print trim(message), 'design iteration ', iteration, '  |dJ/ds + A^T mu| = ', stationarity, &
               & '  shift = ', shift, '  s = ', members(1) % one % points % expansion % at, '  mu = ', mu
       end if
       met = stationarity < tolerance
       if (any(.not. equal)) met = met .and. maxval(c, mask=.not. equal) <= 1.0e-12_dp * max(1.0_dp, maxval(abs(c)))
       if (any(equal))       met = met .and. maxval(abs(c), mask=equal) <= law_tolerance
       if (.not. refused .and. (met .or. iteration >= most)) then
          ! the multipliers of the design returned, not of the step:
          ! dJ/ds + A^T mu = 0 by least squares on the active inequalities
          mu_design = mu
          active = pack([(j, j = 1, size(c))], mu > 0.0_dp .or. equal)
          if (size(active) > 0) mu_design(active) = linear_solution(matmul(a(active, :), transpose(a(active, :))), &
               & -matmul(a(active, :), gradient))
          ! the sign and the complementarity of the multipliers returned
          if (any(.not. equal)) then
             least_mu        = minval(mu_design * norm2(a, dim=2), mask=.not. equal)
             complementarity = maxval(abs(mu_design * c), mask=.not. equal)
          end if
          met = met .and. least_mu > -tolerance .and. complementarity < objective_tolerance
          if (met .or. iteration >= most) then
             call stop_note(stationarity, maxval(violation(c)))
             mu = mu_design
             call place_multipliers()
             return
          end if
       end if
       ! each penalty at least twice its multiplier, and the decrease of
       ! the merit the model predicts for the step
       penalty   = merit_penalty(penalty, abs(mu), penalty_rule)
       predicted = -(dot_product(gradient, step) + dot_product(step, matmul(hessian, step)) / 2.0_dp) &
            & + dot_product(penalty, violation(c) - violation(c + matmul(a, step)))
       ! the weight of each functional in the next reverse sweep, its
       ! inequality's multiplier
       weight = merge(mu(group), 0.0_dp, of_state)
       do i = 1, size(members)
          members(i) % one % points % expansion % at = accepted + step
       end do
       deallocate(cq, aq, c, a, shared_a)
    end do

  contains

    !-----------------------------------------------------------------!
    ! Returns the violation of each law on the design at its values:
    ! an inequality's positive part, an equality's magnitude
    !-----------------------------------------------------------------!

    function violation(value) result(v)

      real(dp), intent(in) :: value(:)
      real(dp)             :: v(size(value))

      v = merge(abs(value), max(value, 0.0_dp), equal)

    end function violation

    !-----------------------------------------------------------------!
    ! States the stop with the conditions reached, at verbosity 1. Met:
    ! the iterate that met them. At the most iterates short of them:
    ! the program stopped, or, with converged present, converged false.
    !-----------------------------------------------------------------!

    subroutine stop_note(reached, largest)

      real(dp), intent(in)          :: reached, largest
      character(len=:), allocatable :: conditions
      character(len=200)            :: line

      write(line, '(2(a, es10.3))') '|dJ/ds + A^T mu| is ', reached, ' against the tolerance ', tolerance
      conditions = trim(line)
      if (size(c) > 0) then
         write(line, '(4(a, es10.3))') ', the largest violation ', largest, ', the least mu_k |A_k| ', least_mu, &
              & ', the largest |mu_k c_k| ', complementarity, ' against the tolerance of J ', objective_tolerance
         conditions = conditions // trim(line)
      end if
      if (met) then
         if (verbosity >= 1) print '(a, i0, a)', 'operation_lagrangian: the design iteration met the conditions of &
              &Karush, Kuhn and Tucker at its iterate ', iteration, ': ' // conditions
         return
      end if
      write(message, '(a, i0, a)') 'operation_lagrangian: the design iteration ended at its most iterates, ', most, &
           & ', short of its tolerance:'
      message = trim(message) // ' ' // conditions // '. The design returned is the last it accepted. Its &
           &multipliers are those of that iterate, not the rates of J, which they are at a stationary point alone'
      if (.not. present(converged)) error stop trim(message)
      converged = .false.
      if (verbosity >= 1) print '(a)', trim(message)

    end subroutine stop_note

    !-----------------------------------------------------------------!
    ! Writes each member's multipliers of the design into its solution:
    ! the inequalities' mu, a piece of a union its union's, and each
    ! pin's, the stationarity of L in its coordinate,
    ! lambda_k = -(dJ/dnu_k + (A^T mu)_k). lambda_k is the sum's where
    ! one member pins nu_k, and each member's own share where several
    ! do, a piece's share of A^T mu its own.
    !-----------------------------------------------------------------!

    subroutine place_multipliers()

      real(dp), allocatable :: mu_q(:)

      mu_q = mu(group)
      do i = 1, size(members)
         own(:, i) = own(:, i) + matmul(mu_q(first(i):first(i + 1) - 1), shared_a(first(i):first(i + 1) - 1, :))
      end do
      do i = 1, size(members)
         lambda = -merge(sum(own, dim=2), own(:, i), pins == 1)
         call members(i) % one % place_design_multipliers(mu_q(first(i):first(i + 1) - 1), lambda, solutions(i))
      end do

    end subroutine place_multipliers

    !-----------------------------------------------------------------!
    ! Marches the k-th iterate at the design: kappa(:, :, p), the
    ! multipliers of the design of its p-th member, and, by BFGS,
    ! functional_kappa(:, m, p), -dc_m/ds of the m-th functional of an
    ! inequality of its p-th member
    !-----------------------------------------------------------------!

    subroutine marched(k)

      integer, intent(in)   :: k
      real(dp), allocatable :: one_kappa(:,:), one_functional(:,:)

      if (allocated(kappa)) deallocate(kappa)
      if (allocated(functional_kappa)) deallocate(functional_kappa)
      if (allocated(iterates(k) % parts)) then
         if (present(checkpoint) .or. present(snapshots)) then
            error stop 'operation_lagrangian: a join is solved without a schedule of checkpoints or snapshots'
         end if
         if (quasi) then
            call iterates(k) % joined_zero_at_design(estimates(entered(k):entered(k + 1) - 1), &
                 & solutions(entered(k):entered(k + 1) - 1), kappa, functional_kappa, by)
         else
            call iterates(k) % joined_zero_at_design(estimates(entered(k):entered(k + 1) - 1), &
                 & solutions(entered(k):entered(k + 1) - 1), kappa, by=by)
         end if
         return
      end if
      if (quasi) then
         call iterates(k) % zero_at_design(estimates(entered(k)), solutions(entered(k)), checkpoint, snapshots, &
              & one_kappa, one_functional, by=by)
         allocate(functional_kappa(size(one_functional, 1), size(one_functional, 2), 1))
         functional_kappa(:, :, 1) = one_functional
      else
         call iterates(k) % zero_at_design(estimates(entered(k)), solutions(entered(k)), checkpoint, snapshots, &
              & one_kappa, by=by)
      end if
      ! forward alone, no multipliers of the design
      if (.not. allocated(one_kappa)) return
      allocate(kappa(size(one_kappa, 1), 0:ubound(one_kappa, 2), 1))
      kappa(:, :, 1) = one_kappa

    end subroutine marched

    !-----------------------------------------------------------------!
    ! Returns the objective of the k-th iterate at its solutions: of
    ! one on one manifold, its objective's value, zero without one; of
    ! a join, the sum of its parts' (joined_objective)
    !-----------------------------------------------------------------!

    real(dp) function objective_of(k)

      integer, intent(in)  :: k
      type(discrete_field) :: functional

      if (allocated(iterates(k) % parts)) then
         objective_of = iterates(k) % joined_objective(solutions(entered(k):entered(k + 1) - 1))
         return
      end if
      objective_of = 0.0_dp
      if (.not. allocated(iterates(k) % objective)) return
      functional   = iterates(k) % objective % at(solutions(entered(k)))
      objective_of = functional % value(1, 1)

    end function objective_of

    !-----------------------------------------------------------------!
    ! Forms the laws of the iteration from the members' own, cq and aq:
    ! each its own, or the union of the pieces of one, the sum of
    ! integrals or the smooth maximum of the weight rho(g), c_g = U(c_q) and A_g the sum of shared_a over the
    ! pieces, shared_a(q, :) = pi_q A_q, the share of each piece in the
    ! union's gradient. By BFGS a piece's gradient is its own reverse
    ! sweep's, in which the shares are applied, and shared_a is it.
    !-----------------------------------------------------------------!

    subroutine united_inequalities()

      real(dp), allocatable :: value(:,:), union(:), share(:,:)
      integer , allocatable :: pieces(:)
      integer               :: g, q

      allocate(c(size(rho)), a(size(rho), n))
      shared_a = aq
      do g = 1, size(rho)
         pieces = pack([(q, q = 1, size(cq))], group == g)
         if (.not. rho(g) > 0.0_dp .and. size(pieces) == 1) then
            c(g)    = cq(pieces(1))
            a(g, :) = aq(pieces(1), :)
            cycle
         end if
         allocate(value(size(pieces), 1))
         value(:, 1) = cq(pieces)
         call union_shares(rho(g), value, union, share)
         deallocate(value)
         c(g) = union(1)
         if (.not. quasi) then
            do q = 1, size(pieces)
               shared_a(pieces(q), :) = share(q, 1) * aq(pieces(q), :)
            end do
         end if
         a(g, :) = sum(shared_a(pieces, :), dim=1)
      end do

    end subroutine united_inequalities

    !-----------------------------------------------------------------!
    ! Groups the members' inequalities into the iteration's: group(q)
    ! the law the q-th is, its own or the union of the functionals of
    ! its declaration (united), rho(g) the weight of the g-th where it
    ! is a union of smooth maxima, zero where it is a union of integrals
    ! or a law of its own
    !-----------------------------------------------------------------!

    subroutine grouped()

      type(token), allocatable :: declared(:)
      integer    , allocatable :: iterate_of(:)
      integer                  :: q, g, e, m

      allocate(group(size(of_state)), rho(0), declared(0), iterate_of(0), equal(0))
      q = 0
      do i = 1, size(members)
         associate (one => members(i) % one)
           do j = 1, size(one % condition)
              if (.not. one % condition(j) % constrains_design()) cycle
              do e = 1, size(one % condition(j) % equation)
                 q = q + 1
                 associate (piece => one % condition(j) % equation(e))
                   g = 0
                   if (piece % declaration % declared()) then
                      do m = 1, size(declared)
                         if (declared(m) % matches(piece % declaration)) g = m
                      end do
                   end if
                   if (g == 0) then
                      declared   = [declared, piece % declaration]
                      iterate_of = [iterate_of, members(i) % iterate]
                      rho        = [rho, 0.0_dp]
                      equal      = [equal, .not. one % condition(j) % inequality]
                      g          = size(declared)
                      if (piece % declaration % declared()) rho(g) = piece % weight
                   else if (iterate_of(g) /= members(i) % iterate) then
                      error stop 'operation_lagrangian: the pieces of a union are on the parts of one join'
                   end if
                   group(q) = g
                 end associate
              end do
           end do
         end associate
      end do

    end subroutine grouped

  end subroutine design_iteration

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
  ! Writes the multipliers of the conditions on the design into the
  ! solution, each a function on the design: its value at every point.
  ! mu is the inequalities' multipliers in the order stated.
  ! lambda is the pins' multipliers by the coordinate each fixes.
  !===================================================================!

  subroutine place_design_multipliers(this, mu, lambda, solution)

    class(discretization)     , intent(in)    :: this
    real(dp)                  , intent(in)    :: mu(:), lambda(:)
    type(discrete_field)      , intent(inout) :: solution

    integer, allocatable :: pin(:)
    real(dp)             :: multiplier
    integer              :: j, i, m, p, column, first

    pin = this % pinned_coordinates()
    m = 0
    p = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_design_factor()) cycle
       first = 1
       do i = 1, size(this % condition(j) % equation)
          if (this % condition(j) % constrains_design()) then
             m = m + 1
             multiplier = mu(m)
          else
             p = p + 1
             multiplier = lambda(pin(p))
          end if
          if (.not. this % condition(j) % paired) cycle
          ! the i-th column of the multiplier's name; of a march forward
          ! alone, which forms no multipliers, a column of its own after
          ! the state's, of no slot in the jet
          do column = first, size(solution % name)
             if (trim(solution % name(column)) == trim(this % condition(j) % multiplier % name)) exit
          end do
          if (column > size(solution % name)) then
             solution % name  = [character(len=32) :: solution % name, this % condition(j) % multiplier % name]
             solution % value = reshape([solution % value, spread(0.0_dp, 1, size(solution % value, 1))], &
                  & [size(solution % value, 1), column])
          end if
          first = column + 1
          solution % value(:, column) = multiplier
          if (allocated(solution % jet) .and. allocated(solution % slot)) then
             if (column <= size(solution % slot)) solution % jet(solution % slot(column), :, 1) = multiplier
          end if
       end do
    end do

  end subroutine place_design_multipliers

  !===================================================================!
  ! Returns the step of the design under its laws: the minimizer of
  ! g . d + d . H d / 2 over the steps with c + A d <= 0, and c + A d = 0
  ! where equal, H positive definite, and the multiplier of each law,
  ! an inequality's nonnegative and zero where it is not active, an
  ! equality's of either sign; solvable false where no step meets the
  ! laws. The equalities are active from the start and never leave.
  !
  ! By the dual method of Goldfarb and Idnani: from the minimizer
  ! without inequalities, d = -H^-1 g, the most violated inequality p
  ! joins the active set by raising its multiplier t from zero, the
  ! active ones remaining equalities (the step moves by -t z and their
  ! multipliers by -t r, H z + N r = a_p and N^T z = 0, N the active
  ! normals) until p is met; where an active multiplier vanishes first,
  ! that inequality leaves and p goes on joining.
  !
  !      d = -H^(-1) g, none active
  !      repeat   p = the most violated inequality
  !               raise its multiplier t:  d -> d - t z,  u -> u - t r
  !                 an active multiplier vanishes first   it leaves
  !                 p is met                              p joins
  !      until every inequality is met
  !
  ! The active normals stay independent: a_p depends on them where its
  ! part normal to them, a_p less its projection on their span, is
  ! below 1e-6 of |a_p|, a test of the normals alone, and only the
  ! multipliers then move; and no step exists where p is not
  ! met and no active multiplier vanishes, (1, -r) on p and the active
  ! set then the weights of the inequalities whose normals cancel and
  ! whose constants sum to more than zero. At every move the step and
  ! the multipliers are those of one solve of the active set's
  ! equalities, not the sum of the moves.
  !
  ! Of 2000 random problems: summed, and the dependence at 1e-12, an
  ! inequality nearly dependent raised the multipliers to 1e15 and the
  ! active values away from zero; at 1e-8, two nearly dependent in turn
  ! made five normals active in four dimensions; at 1e-6 every step
  ! meets its conditions to 1.3e-11, and each of the 230 without one
  ! has the weights to 1.4e-5. That test of dependence was a_p . z = z . H
  ! z against 1e-6 of a_p . H^-1 a_p, of H's metric: on a hessian of
  ! condition 2e8, the partition's incidence, an independent normal
  ! fell below it, and the partial steps that follow it cycled for the
  ! 2991 iterations; of 2000 random problems of dimension 2 to 6 and
  ! condition up to 1e9, half with a repeated and a nearly dependent
  ! normal, it refused 94 that are feasible, and the test of the
  ! normals alone none, settling 1654, each as the linear programme
  ! finds. The active inequalities are met by the
  ! solve, to its rounding: on the partition's incidence, a hessian of
  ! condition 9e8 met an active one to 1.2e-12 of terms of 1.7e-12, and
  ! the settled step is tested by the inactive ones alone. Where the
  ! primal active set it replaces
  ! settled, 1738 of them, the step and the multipliers are its own to
  ! every digit; it took dependent normals in, and the rotor's three
  ! scenarios at 2 cm, its eight upper bounds active and three smooth
  ! maxima violated, made its system singular.
  !===================================================================!

  subroutine quadratic_step(hessian, gradient, c, a, step, mu, solvable, equal)

    real(dp)             , intent(in)  :: hessian(:,:), gradient(:), c(:), a(:,:)
    real(dp), allocatable, intent(out) :: step(:), mu(:)
    logical              , intent(out) :: solvable
    logical              , intent(in)  :: equal(:)

    real(dp), allocatable :: u(:), r(:), z(:)
    integer , allocatable :: set(:)
    logical               :: active(size(c))
    real(dp)              :: tolerance, t1, t2, joining, met
    integer               :: j, p, leaving, iteration

    tolerance = 1.0e-12_dp * max(1.0_dp, maxval(abs(c)))
    allocate(mu(size(c)), source=0.0_dp)
    active   = equal
    solvable = .true.
    do iteration = 1, 10 * (size(c) + size(gradient) + 1)
       set = pack([(j, j = 1, size(c))], active)
       call active_solution(set, 0, 0.0_dp, step, u)
       if (all(active)) exit
       p = maxloc(c + matmul(a, step), dim=1, mask=.not. active)
       if (c(p) + dot_product(a(p, :), step) <= tolerance) exit
       ! p joins: its multiplier raised from zero until it is met
       joining = 0.0_dp
       do
          call active_solution(set, p, joining, step, u, z, r)
          met = c(p) + dot_product(a(p, :), step)
          ! the largest rise before an active multiplier vanishes, and the
          ! rise that meets p, none where a_p depends on the active normals
          t1      = huge(1.0_dp)
          leaving = 0
          do j = 1, size(set)
             if (r(j) > 0.0_dp .and. .not. equal(set(j))) then
                if (u(j) / r(j) < t1) then
                   t1      = u(j) / r(j)
                   leaving = j
                end if
             end if
          end do
          t2 = huge(1.0_dp)
          if (norm2(normal_part(set, p)) > 1.0e-6_dp * norm2(a(p, :))) t2 = met / dot_product(a(p, :), z)
          if (leaving == 0 .and. t2 == huge(1.0_dp)) then
             solvable = .false.
             return
          end if
          joining = joining + min(t1, t2)
          if (t2 <= t1) then
             active(p) = .true.
             exit
          end if
          active(set(leaving)) = .false.
          set = pack([(j, j = 1, size(c))], active)
       end do
    end do
    ! the inactive inequalities met to the tolerance they are chosen
    ! against; the active ones are met by the solve, to its rounding,
    ! which on a hessian of large condition exceeds that tolerance
    if (size(c) > 0) then
       if (maxval(c + matmul(a, step), mask=.not. active) > tolerance) then
          error stop 'operation_lagrangian: the dual method on the inequalities of the design does not settle'
       end if
    end if
    mu(set) = merge(u, max(u, 0.0_dp), equal(set))

  contains

    !-----------------------------------------------------------------!
    ! Returns the part of a_p normal to the active normals, a_p less its
    ! projection on their span, by one solve of
    !
    !      [ I    N ] [ v ]   [ a_p ]
    !      [ N^T  0 ] [ y ] = [ 0   ]
    !-----------------------------------------------------------------!

    function normal_part(set, p) result(v)

      integer, intent(in)   :: set(:), p
      real(dp), allocatable :: v(:)

      real(dp), allocatable :: system(:,:), x(:)
      integer               :: n, i

      n = size(gradient)
      allocate(system(n + size(set), n + size(set)), source=0.0_dp)
      do i = 1, n
         system(i, i) = 1.0_dp
      end do
      system(1:n, n + 1:) = transpose(a(set, :))
      system(n + 1:, 1:n) = a(set, :)
      x = linear_solution(system, [a(p, :), (0.0_dp, i = 1, size(set))])
      v = x(1:n)

    end function normal_part

    !-----------------------------------------------------------------!
    ! Returns the step and the multipliers of the active set with the
    ! multiplier joining of p, by one solve of their equalities; and,
    ! given z and r, the directions they move along as p joins
    !
    !      [ H    N ] [ d ]   [ -g - joining a_p ]
    !      [ N^T  0 ] [ u ] = [ -c_N             ]
    !
    !      [ H    N ] [ z ]   [ a_p ]
    !      [ N^T  0 ] [ r ] = [ 0   ]
    !-----------------------------------------------------------------!

    subroutine active_solution(set, p, joining, step, u, z, r)

      integer              , intent(in)            :: set(:), p
      real(dp)             , intent(in)            :: joining
      real(dp), allocatable, intent(out)           :: step(:), u(:)
      real(dp), allocatable, intent(out), optional :: z(:), r(:)

      real(dp), allocatable :: system(:,:), x(:), right(:)
      integer               :: n, i

      n = size(gradient)
      allocate(system(n + size(set), n + size(set)), source=0.0_dp)
      system(1:n, 1:n)    = hessian
      system(1:n, n + 1:) = transpose(a(set, :))
      system(n + 1:, 1:n) = a(set, :)
      right = -gradient
      if (p > 0) right = right - joining * a(p, :)
      x    = linear_solution(system, [right, -c(set)])
      step = x(1:n)
      u    = x(n + 1:)
      if (present(z)) then
         x = linear_solution(system, [a(p, :), (0.0_dp, i = 1, size(set))])
         z = x(1:n)
         r = x(n + 1:)
      end if

    end subroutine active_solution

  end subroutine quadratic_step

  !===================================================================!
  ! Returns whether h + shift I is positive definite, the symmetric
  ! part of h read: its factor by Cholesky exists
  !===================================================================!

  pure logical function positive_definite(h, shift)

    real(dp), intent(in) :: h(:,:), shift

    real(dp) :: l(size(h, 1), size(h, 1)), s
    integer  :: i, j

    l = 0.0_dp
    positive_definite = .false.
    do j = 1, size(h, 1)
       s = h(j, j) + shift - sum(l(j, 1:j - 1)**2)
       if (.not. s > 0.0_dp) return
       l(j, j) = sqrt(s)
       do i = j + 1, size(h, 1)
          l(i, j) = ((h(i, j) + h(j, i)) / 2.0_dp - sum(l(i, 1:j - 1) * l(j, 1:j - 1))) / l(j, j)
       end do
    end do
    positive_definite = .true.

  end function positive_definite

  !===================================================================!
  ! Updates b by the damped BFGS update of the step s and the change y
  ! of the gradient, Powell's: where s.y < s.b s / 5, y is replaced by
  ! theta y + (1 - theta) b s, theta = 0.8 s.b s / (s.b s - s.y), so
  ! that b stays positive definite. A zero b is first the identity
  ! times s.y / s.s, the curvature along the step, or by the rule
  ! BFGS_START_GRADIENT y.y / s.y, the largest curvature the step reads,
  ! and is left zero where s.y is not positive.
  !
  !      b' = b - (b s)(b s)^T / (s . b s) + r r^T / (s . r),
  !      r  = theta y + (1 - theta) b s
  !===================================================================!

  pure subroutine bfgs_update(b, s, y, start)

    real(dp), intent(inout) :: b(:,:)
    real(dp), intent(in)    :: s(:), y(:)
    integer , intent(in)    :: start

    real(dp) :: bs(size(s)), r(size(s)), sbs, sy, theta
    integer  :: i

    sy = dot_product(s, y)
    if (all(b == 0.0_dp)) then
       if (.not. sy > 0.0_dp) return
       do i = 1, size(s)
          b(i, i) = merge(sy / dot_product(s, s), dot_product(y, y) / sy, start == BFGS_START_STEP)
       end do
    end if
    bs  = matmul(b, s)
    sbs = dot_product(s, bs)
    if (.not. sbs > 0.0_dp) return
    theta = 1.0_dp
    if (sy < 0.2_dp * sbs) theta = 0.8_dp * sbs / (sbs - sy)
    r = theta * y + (1.0_dp - theta) * bs
    b = b - spread(bs, 2, size(s)) * spread(bs, 1, size(s)) / sbs &
         & + spread(r, 2, size(s)) * spread(r, 1, size(s)) / dot_product(s, r)

  end subroutine bfgs_update

  !===================================================================!
  ! Returns h + shift I
  !===================================================================!

  pure function shifted(h, shift) result(s)

    real(dp), intent(in) :: h(:,:), shift
    real(dp)             :: s(size(h, 1), size(h, 2))

    integer :: i

    s = h
    if (shift == 0.0_dp) return
    do i = 1, size(h, 1)
       s(i, i) = s(i, i) + shift
    end do

  end function shifted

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
  ! Returns whether the expansions are along the design coordinates,
  ! one each in their order: along(:, e) the unit vector e_e
  !===================================================================!

  logical function along_each_coordinate(expanded)

    type(expansion), intent(in) :: expanded

    integer :: e, i

    along_each_coordinate = expanded % num_expansions() == expanded % num_designs()
    if (.not. along_each_coordinate) return
    do e = 1, expanded % num_expansions()
       do i = 1, expanded % num_designs()
          if (expanded % along(i, e) /= merge(1.0_dp, 0.0_dp, i == e)) along_each_coordinate = .false.
       end do
    end do

  end function along_each_coordinate

  !===================================================================!
  ! Returns the solution x of A x = b by elimination with partial
  ! pivoting. A singular A stops the program.
  !===================================================================!

  function linear_solution(A, b) result(x)

    real(dp), intent(in) :: A(:,:), b(:)
    real(dp)             :: x(size(b))

    real(dp) :: M(size(b), size(b) + 1), row(size(b) + 1)
    integer  :: n, k, i, p

    n = size(b)
    M(:, 1:n)   = A
    M(:, n + 1) = b
    do k = 1, n
       p = k - 1 + maxloc(abs(M(k:n, k)), 1)
       if (M(p, k) == 0.0_dp) error stop 'operation_lagrangian: the hessian of the free design is singular'
       if (p /= k) then
          row     = M(k, :)
          M(k, :) = M(p, :)
          M(p, :) = row
       end if
       do i = k + 1, n
          M(i, k:) = M(i, k:) - M(i, k) / M(k, k) * M(k, k:)
       end do
    end do
    do k = n, 1, -1
       x(k) = (M(k, n + 1) - dot_product(M(k, k + 1:n), x(k + 1:n))) / M(k, k)
    end do

  end function linear_solution

  !===================================================================!
  ! Returns the multipliers of the design's pins, -dJ/ds in every
  ! column, from the multipliers of the reverse sweep's design rows,
  ! the instants' pins after the design's: where the instants follow
  ! the design, the instants' multipliers, -dJ_h/dt_k, times their
  ! rates are added, the derivative of J_h through the instants
  !
  !      kappa = kappa_s + (dt/ds)^T pi
  !===================================================================!

  subroutine design_multipliers_of(this, multiplier, kappa)

    class(discretization), intent(in)  :: this
    real(dp)             , intent(in)  :: multiplier(:,0:)
    real(dp), allocatable, intent(out) :: kappa(:,:)

    integer :: nc, ninst

    nc = size(multiplier, 1)
    ninst = 0
    if (allocated(this % instant_multiplier)) ninst = this % points % num_instants()
    nc = nc - ninst
    allocate(kappa(nc, 0:ubound(multiplier, 2)))
    kappa = multiplier(1:nc, :)
    if (allocated(this % points % instant_design_rate) .and. ninst > 0) then
       kappa = kappa + matmul(transpose(this % points % instant_design_rate), multiplier(nc + 1:nc + ninst, :))
    end if

  end subroutine design_multipliers_of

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
  ! Returns the zero at the design the image states, from an estimate:
  ! the minimization of the residual (operation_minimization), one
  ! block of the chain after another, each a residual_operator over the
  ! block's moments (its instants, and the stages of a one-step family)
  ! and the cells. The rows of every block are solved by the minimizer
  ! of by, or by the default their rows choose, and the adjoint in
  ! reverse. The solution is a discrete field of the manifold's
  ! unknowns at the instants.
  !
  !      a schedule, two images, time alone   halves, overlapped
  !      a schedule                           scheduled_march
  !      pipelined over the images            wavefront_march
  !      otherwise                            M_h % minimize
  !
  ! Schedules. With checkpoint = k or snapshots = s the state is not
  ! stored over the chain. Both sweeps run over a window of instants,
  ! the blocks being solved with the history they read; the state at
  ! the first instant of a block (the history instants before it) is
  ! stored as a snapshot where the schedule places one, and the reverse
  ! sweep solves blocks again from the snapshots, from the same
  ! estimate and through the same iterates, to form their multipliers.
  ! With checkpoint = k, a snapshot every k blocks and each segment of
  ! k blocks solved once more, its stages retained over the segment;
  !
  !      checkpoint = 3   blocks     1 2 3 | 4 5 6 | 7 8 9 | ...
  !                       snapshot   ^       ^       ^
  !
  ! with snapshots = s, the binomial schedule of Griewank, which
  ! reverses n blocks with s snapshots in the least number of block
  ! solves, t n - C(s + t + 1, t - 1) + n for the least t with
  ! C(s + 1 + t, t) >= n, the stages retained over one block. The
  ! solution stores the unknowns and the multipliers at every point,
  ! and the objective's value in place of the quadrature nodes, so that
  ! it integrates the objective alone. A chain pipelined over the
  ! images retains every stage and takes no schedule; two images on a
  ! manifold of time alone divide a scheduled reverse sweep instead.
  !
  ! With kappa present, the multipliers of the design, -dJ/ds in every
  ! column of the expansion, are returned in it. With converged
  ! present, a block whose Newton iteration does not converge ends the
  ! march, converged false and no solution formed, where it stops the
  ! program otherwise; under a schedule or a pipelined chain it stops
  ! the program either way.
  !===================================================================!

  recursive subroutine zero_at_design(this, estimate, solution, checkpoint, snapshots, kappa, functional_kappa, &
       & converged, by)

    class(discretization)     , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimate
    type(discrete_field)      , intent(out)           :: solution
    integer                   , intent(in), optional  :: checkpoint, snapshots
    real(dp), allocatable     , intent(out), optional :: kappa(:,:), functional_kappa(:,:)
    logical                   , intent(out), optional :: converged
    type(discrete_minimizer)  , intent(in), optional  :: by

    type(discrete_minimizer)        :: M_h
    class(march_state), allocatable :: state
    type(discretization)            :: halves
    type(discrete_field)            :: estimates(1), solutions(1)
    integer                         :: ninst, segment, shots, nc, k
    logical                         :: wavefront, scheduled
    integer(8)                      :: tick, tock, rate

    ninst = this % points % num_instants()
    if (present(converged)) converged = .true.
    segment = 0
    shots   = 0
    if (present(checkpoint)) segment = checkpoint
    if (present(snapshots))  shots   = snapshots
    if (segment < 0) error stop 'operation_lagrangian: checkpoint is a number of blocks, at least one'
    if (shots < 0)   error stop 'operation_lagrangian: snapshots is a number of stored states, at least one'
    if (segment > 0 .and. shots > 0) then
       error stop 'operation_lagrangian: the states are stored every checkpoint blocks, or at snapshots placed by the &
            &binomial schedule; one of the two is given'
    end if
    scheduled = segment > 0 .or. shots > 0
    if (scheduled .and. allocated(this % functional_weight)) then
       if (any(this % functional_weight /= 0.0_dp)) then
          error stop 'operation_lagrangian: an inequality on a functional of the state is solved without a checkpoint &
               &or snapshot schedule, which integrates the objective alone'
       end if
    end if
    if (scheduled .and. allocated(this % elements)) then
       error stop 'operation_lagrangian: a law projected on the cells is not solved under a checkpoint or snapshot &
            &schedule'
    end if
    if (scheduled .and. .not. this % with_chain) then
       error stop 'operation_lagrangian: checkpoints and snapshots divide a chain of blocks; the discretization has none'
    end if
    if (present(functional_kappa) .and. scheduled) then
       error stop 'operation_lagrangian: the derivatives of the functionals of the inequalities are formed &
            &without a checkpoint or snapshot schedule'
    end if
    ! with a schedule the wavefront, which retains every stage, is not
    ! formed; two images on a manifold of time alone divide the reverse
    ! sweep instead, image 2 solving the blocks again while image 1
    ! forms the multipliers of the blocks after them
    wavefront = this % pipelined() .and. .not. scheduled
    if (scheduled .and. num_images() == 2 .and. this % alone_in_time() .and. .not. this % overlapped) then
       halves = this
       halves % overlapped = .true.
       call halves % zero_at_design(estimate, solution, checkpoint, snapshots, kappa, by=by)
       return
    end if
    if (present(by)) then
       if (allocated(by % predictor) .and. (scheduled .or. wavefront)) then
          error stop 'operation_lagrangian: a predictor begins the blocks of a march solved block after block, &
               &without a checkpoint or snapshot schedule and not pipelined over the images'
       end if
    end if
    if (scheduled) then
       call this % scheduled_march(estimate, segment, shots, solution, kappa, by=by)
       return
    end if

    ! the discrete minimizer M_h of this Lagrangian: the minimizer of by
    ! paired with the blocks of this one, which may differ from the
    ! blocks by was paired with. Without by, the default of each block.
    ! Across the images, the wavefront over the blocks and the orders.
    call system_clock(tick, rate)
    M_h = this % minimizer_paired(by)
    if (verbosity >= 2) print '(a)', M_h % tree()
    ! the estimate and the solution, the one field of this manifold, in
    ! arrays of their own: a constructor passed straight as an argument
    ! is a temporary the compiler in use mishandles
    estimates(1) = estimate
    if (wavefront) then
       call this % wavefront_march(estimates, solutions, state, by=by)
    else
       call M_h % minimize(this, estimates, solutions, converged, state)
       if (present(converged)) then
          if (.not. converged) return
       end if
    end if
    call system_clock(tock)
    if (verbosity >= 1) print '(a,f10.3,a,i0,a)', 'the march with its expansions and its adjoint took ', &
         & real(tock - tick, dp) / real(rate, dp), ' s; resident memory ', resident_kilobytes() / 1024, ' MB'

    select type (state)
    type is (chain_state)
       ! the design's own multipliers, the instants' pins' after them left
       if (present(kappa) .and. allocated(state % design_multiplier)) then
          call this % design_multipliers_of(state % design_multiplier, kappa)
       end if
    end select

    ! the multipliers of the design of each functional of the state an
    ! inequality states, by a reverse sweep of its own on the same
    ! forward sweep, the functional alone the objective: -dc/ds in
    ! column m, the m-th inequality's, zero for one on the design alone
    if (present(functional_kappa)) then
       separate: block
         type(discretization)      :: alone
         logical , allocatable     :: of_state(:)
         real(dp), allocatable     :: of_design(:,:)
         integer                   :: m
         alone = this
         if (allocated(alone % objective)) deallocate(alone % objective)
         of_state = this % functional_laws()
         allocate(functional_kappa(size(this % points % expansion % values()), size(of_state)), source=0.0_dp)
         do m = 1, size(of_state)
            if (.not. of_state(m)) cycle
            alone % functional_weight    = [(0.0_dp, k = 1, size(of_state))]
            alone % functional_weight(m) = 1.0_dp
            call M_h % reversed(alone, solutions, state)
            select type (state)
            type is (chain_state)
               call this % design_multipliers_of(state % design_multiplier(:, 0:0), of_design)
               functional_kappa(:, m) = of_design(:, 0)
            end select
         end do
       end block separate
    end if
    solution = solutions(1)

  end subroutine zero_at_design

  !===================================================================!
  ! Returns the zero of a join at the design its parts state, from an
  ! estimate on the manifold of each part, a solution on each, and the
  ! multipliers of the design of each part: kappa(:, :, p) the p-th
  ! part's, -dJ/ds in every column of the expansion where the parts'
  ! are summed, as the design iteration sums them over its members.
  ! With functional_kappa present, functional_kappa(:, m, p) is -dc/ds
  ! of the m-th inequality of the p-th part, a functional of the state,
  ! by a reverse sweep of the join of its own on the same forward
  ! sweep, every part's objective removed and the functional the
  ! objective alone, the parts' multipliers summed: a functional of one
  ! part reads the others through the unknowns they share. Zero for an
  ! inequality on the design alone.
  !===================================================================!

  subroutine joined_zero_at_design(this, estimates, solutions, kappa, functional_kappa, by)

    class(discretization)   , intent(in)            :: this
    type(discrete_field)    , intent(in)            :: estimates(:)
    type(discrete_field)    , intent(out)           :: solutions(:)
    real(dp), allocatable   , intent(out)           :: kappa(:,:,:)
    real(dp), allocatable   , intent(out), optional :: functional_kappa(:,:,:)
    type(discrete_minimizer), intent(in) , optional :: by

    type(discrete_minimizer)        :: M_h
    class(march_state), allocatable :: state
    type(discretization)            :: alone
    logical           , allocatable :: of_state(:)
    integer                         :: p, q, m, nc, counted
    integer(8)                      :: tick, tock, rate

    call system_clock(tick, rate)
    M_h = this % minimizer_paired(by)
    if (verbosity >= 2) print '(a)', M_h % tree()
    call M_h % minimize(this, estimates, solutions, state=state)
    call system_clock(tock)
    if (verbosity >= 1) print '(a,f10.3,a,i0,a)', 'the march with its expansions and its adjoint took ', &
         & real(tock - tick, dp) / real(rate, dp), ' s; resident memory ', resident_kilobytes() / 1024, ' MB'

    ! each part's multipliers of the design, the instants' pins' after
    ! them left; forward alone, none
    if (.not. this % equation_pairing()) return
    select type (state)
    type is (joined_state)
       do p = 1, size(state % part)
          select type (part => this % parts(p))
          class is (discretization)
             if (.not. allocated(state % part(p) % design_multiplier)) then
                error stop 'operation_lagrangian: each part of a join on a design forms the multipliers of the design'
             end if
             nc = size(state % part(p) % design_multiplier, 1)
             if (allocated(part % instant_multiplier)) nc = nc - part % points % num_instants()
             if (p == 1) allocate(kappa(nc, 0:ubound(state % part(p) % design_multiplier, 2), size(state % part)))
             kappa(:, :, p) = state % part(p) % design_multiplier(1:nc, :)
          end select
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select
    if (.not. present(functional_kappa)) return

    ! the reverse sweep of each functional alone, every objective
    ! removed and the functional's weight one, every other weight zero
    alone = this
    counted = 0
    select type (parts => alone % parts)
    class is (discretization)
       do p = 1, size(parts)
          if (allocated(parts(p) % objective)) deallocate(parts(p) % objective)
          of_state = parts(p) % functional_laws()
          parts(p) % functional_weight = [(0.0_dp, m = 1, size(of_state))]
          counted = max(counted, size(of_state))
       end do
       allocate(functional_kappa(size(kappa, 1), counted, size(parts)), source=0.0_dp)
       do p = 1, size(parts)
          of_state = parts(p) % functional_laws()
          do m = 1, size(of_state)
             if (.not. of_state(m)) cycle
             parts(p) % functional_weight(m) = 1.0_dp
             call M_h % reversed(alone, solutions, state)
             parts(p) % functional_weight(m) = 0.0_dp
             select type (state)
             type is (joined_state)
                do q = 1, size(state % part)
                   functional_kappa(:, m, p) = functional_kappa(:, m, p) + &
                        & state % part(q) % design_multiplier(1:size(kappa, 1), 0)
                end do
             end select
          end do
       end do
    end select

  end subroutine joined_zero_at_design

  !===================================================================!
  ! Returns the objective of a join at the solutions of its parts: the
  ! sum of its parts' objectives, the pieces of one union (united)
  ! their union's value (union_at), counted once
  !===================================================================!

  real(dp) function joined_objective(this, solutions) result(total)

    class(discretization), intent(in) :: this
    type(discrete_field) , intent(in) :: solutions(:)

    type(continuous_field), allocatable :: pieces(:), union(:)
    type(discrete_field)                :: functional
    logical               , allocatable :: counted(:), of_union(:)
    integer                             :: p, n, i, k

    total = 0.0_dp
    ! the parts' objectives that are no piece of a union, summed, and
    ! the count of the pieces
    n = 0
    do p = 1, size(this % parts)
       select type (one => this % parts(p))
       class is (discretization)
          if (.not. allocated(one % objective)) cycle
          if (one % objective % declaration % declared()) then
             n = n + 1
             cycle
          end if
          functional = one % objective % at(solutions(p))
          total      = total + functional % value(1, 1)
       end select
    end do
    if (n == 0) return
    ! the pieces, and each union's value once
    allocate(pieces(n), counted(n), of_union(n))
    n = 0
    do p = 1, size(this % parts)
       select type (one => this % parts(p))
       class is (discretization)
          if (.not. allocated(one % objective)) cycle
          if (.not. one % objective % declaration % declared()) cycle
          n = n + 1
          pieces(n) = one % objective
       end select
    end do
    counted = .false.
    do i = 1, n
       if (counted(i)) cycle
       of_union = .false.
       do k = i, n
          if (pieces(k) % declaration % matches(pieces(i) % declaration)) of_union(k) = .true.
       end do
       counted = counted .or. of_union
       union   = pack(pieces, of_union)
       functional = union_at(union, solutions)
       total      = total + functional % value(1, 1)
    end do

  end function joined_objective

  !===================================================================!
  ! Marches by a schedule: both sweeps by the schedule, the state in a
  ! window, and the solution of the unknowns alone at every point, the
  ! objective's value stored and the nodes not
  !===================================================================!

  subroutine scheduled_march(this, estimate, segment, shots, solution, kappa, by)
    type(discrete_minimizer)  , intent(in), optional  :: by

    class(discretization)     , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: estimate
    integer                   , intent(in)            :: segment, shots
    type(discrete_field)      , intent(out)           :: solution
    real(dp), allocatable     , intent(out), optional :: kappa(:,:)

    real(dp), allocatable          :: value(:,:), jet(:,:,:), adjoint(:,:,:,:), reaction(:,:,:), gauge(:,:,:)
    real(dp), allocatable          :: design_multiplier(:,:), objective_value(:), field_value(:,:,:,:)
    integer , allocatable          :: slot(:)
    character(len=32), allocatable :: names(:)
    type(stencil), allocatable     :: rows_along(:,:)
    type(expression_view)          :: view
    integer                        :: nf, ncells, ninst, c, k, nc, nm

    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    call this % blocks_checked()
    rows_along = this % space_rows()
    call this % scheduled_sweeps(estimate, rows_along, segment, shots, field_value, objective_value, &
         & adjoint, reaction, gauge, design_multiplier, by=by)

    call this % solution_columns(nf, value, names, jet, slot, nm)
    do k = 1, ninst
       do c = 1, ncells
          value(this % points % point_of(k, c), 1:nf) = field_value(:, c, k, 0)
          jet(1:nf, this % points % point_of(k, c), :) = field_value(:, c, k, :)
       end do
    end do
    do k = 1, nf
       slot(k) = k
    end do
    if (this % with_adjoint) call this % multipliers_assembled(nf, adjoint, reaction, gauge, design_multiplier, &
         & names, jet, value, slot)
    solution = discrete_field(this % points, value, names)
    solution % jet  = jet
    solution % slot = slot
    solution % rule = this % rule
    solution % objective_value   = objective_value
    solution % objective_formula = ''
    if (allocated(this % objective)) then
       view = expression_view(this % objective % component(1))
       solution % objective_formula = view % formula()
    end if
    if (present(kappa) .and. allocated(design_multiplier)) then
       nc = size(design_multiplier, 1)
       if (allocated(this % instant_multiplier)) nc = nc - ninst
       allocate(kappa(nc, 0:ubound(design_multiplier, 2)))
       kappa = design_multiplier(1:nc, :)
    end if

  end subroutine scheduled_march

  !===================================================================!
  ! Marches by the wavefront across the images, when they number the
  ! orders plus one on a manifold of time alone with one expansion:
  ! image o + 1 forms order o of every block, one block behind image o,
  ! forward and in reverse, each image's multipliers of its own order
  ! summed over the images at the end
  !
  !      wave       1    2    3    4    ...
  !      image 1    b1   b2   b3   b4         order 0
  !      image 2         b1   b2   b3         order 1
  !      image 3              b1   b2         order 2
  !===================================================================!

  subroutine wavefront_march(this, estimates, solutions, state, by)
    type(discrete_minimizer)       , intent(in), optional :: by

    class(discretization)          , intent(in)           :: this
    type(discrete_field)           , intent(in)           :: estimates(:)
    type(discrete_field)           , intent(out)          :: solutions(:)
    class(march_state), allocatable, intent(out)          :: state

    real(dp), allocatable :: sums(:)

    call this % begun(estimates, state)
    select type (state)
    type is (chain_state)
       call this % wavefront_expansion(state % rows_along, state % tuple, state % stages, by=by, &
            & given_stages=state % stages_given)
    end select
    call this % march_solution(state, solutions)
    if (.not. this % with_adjoint) return
    call this % adjoint_begun(solutions, state)
    select type (state)
    type is (chain_state)
       state % design_multiplier = 0.0_dp
       state % design_multiplier(:, this_image() - 1) = -state % partial(:, this_image() - 1)
       call this % wavefront_adjoint(state % rows_along, state % tuple, state % stages, state % gradient, &
            & state % stage_node, state % adjoint, state % incoming, state % reaction, state % gauge, &
            & state % design_multiplier, by=by)
       sums = [state % adjoint]
       call this % over_images % co_sum([state % adjoint], into=sums, proportions=[1.0_dp])
       state % adjoint = reshape(sums, shape(state % adjoint))
       sums = [state % reaction]
       call this % over_images % co_sum([state % reaction], into=sums, proportions=[1.0_dp])
       state % reaction = reshape(sums, shape(state % reaction))
       sums = [state % gauge]
       call this % over_images % co_sum([state % gauge], into=sums, proportions=[1.0_dp])
       state % gauge = reshape(sums, shape(state % gauge))
       sums = [state % design_multiplier]
       call this % over_images % co_sum([state % design_multiplier], into=sums, proportions=[1.0_dp])
       state % design_multiplier = reshape(sums, shape(state % design_multiplier))
    end select
    call this % adjoint_solution(state, solutions)

  end subroutine wavefront_march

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
  ! Stops the program where the laws leave an unknown they read without
  ! a law: a discrete Lagrangian of some of the laws of a sum, formed
  ! once summed with the discrete Lagrangians that state the others.
  ! Each unknown is paired with a law that reads it, no law paired
  ! twice; laws as many as the unknowns may still leave one without a
  ! law of its own, and stop the program.
  !
  !      r1(u), r2(u), r3(u, v, w)    three laws, three unknowns:
  !                                   v and w share r3 alone
  !
  ! In a join the unknowns are the join's and so are their laws: each
  ! part's own unknowns after those of the parts before it, the i-th
  ! law of a part the row of its i-th unknown, and a pullback the
  ! unknown it pulls back, its law added into that unknown's. A
  ! pullback that no law of its part reads is paired as that unknown
  ! is.
  !
  !      part 1   q          law r1(q)
  !      part 2   f, q*      laws r2(f, q*), r3(f)     q* = q
  !      join     q, f       laws r1(q) + r3(f), r2(f, q)
  !===================================================================!

  recursive subroutine validate(this)

    class(discretization)     , intent(in) :: this

    type(bipartite_digraph)         :: joined
    integer           , allocatable :: paired(:)
    character(len=32) , allocatable :: names(:)
    integer                         :: f, p
    character(len=250)              :: message

    if (allocated(this % parts)) then
       select type (parts => this % parts)
       type is (discrete_lagrangian)
          do p = 1, size(parts)
             if (.not. parts(p) % formed) then
                error stop 'operation_lagrangian: the laws of the discrete Lagrangian leave an unknown they read &
                     &without a law; sum it with the discrete Lagrangians that state the others'
             end if
          end do
          call this % law_incidence(joined, names)
          paired = joined % pairing(SECOND_PART)
          f      = findloc(paired, 0, 1)
          if (f > 0) then
             write(message,'(a)') 'operation_lagrangian: the laws leave the unknown ' // trim(names(f)) // &
                  & ' without a law of its own; each law that reads it is the law of another unknown'
             error stop trim(message)
          end if
       class default
          error stop 'operation_lagrangian: the parts of a join are discrete Lagrangians'
       end select
       return
    end if
    if (.not. this % formed) then
       error stop 'operation_lagrangian: the laws of the discrete Lagrangian leave an unknown they read without a &
            &law; sum it with the discrete Lagrangians that state the others'
    end if
    paired = this % connectivity % pairing(SECOND_PART)
    f      = findloc(paired, 0, 1)
    if (f > 0) then
       write(message,'(a)') 'operation_lagrangian: the laws leave the unknown ' // &
            & trim(this % manifold % unknown_name(f)) // ' without a law of its own; each law that reads it is &
            &the law of another unknown'
       error stop trim(message)
    end if

  end subroutine validate

  !===================================================================!
  ! Returns the incidence of the laws and the unknowns they read, along
  ! the fields: an arc from an unknown into each law that reads it, the
  ! i-th law the row of the i-th unknown, with the name of each
  ! unknown. In a join the unknowns are the join's: each part's own
  ! unknowns after those of the parts before it, a pullback the unknown
  ! it pulls back, its law added into that unknown's (validate). The
  ! transpose, the unknowns each law reads, is its dual view.
  !
  !      part 1   q          law r1(q)
  !      part 2   f, q*      laws r2(f, q*), r3(f)     q* = q
  !      join     q, f       arcs q -> 1, f -> 2, q -> 2, f -> 2
  !===================================================================!

  recursive subroutine law_incidence(this, laws, names)

    class(discretization)          , intent(in)  :: this
    type(bipartite_digraph)        , intent(out) :: laws
    character(len=32), allocatable , intent(out) :: names(:)

    integer, allocatable :: first(:), whole(:), tails(:), heads(:), near(:)
    integer              :: f, p, q, g, i, n, m

    if (.not. allocated(this % parts)) then
       laws  = this % connectivity
       names = this % manifold % unknown_name(1:this % connectivity % order_of_part(SECOND_PART))
       return
    end if
    select type (parts => this % parts)
    class is (discretization)
       ! the join's number of each unknown of each part, a pullback's
       ! that of the unknown it pulls back
       allocate(first(size(parts) + 1))
       first(1) = 0
       do p = 1, size(parts)
          first(p + 1) = first(p) + parts(p) % connectivity % order_of_part(SECOND_PART)
       end do
       allocate(whole(first(size(parts) + 1)), source=0)
       allocate(names(first(size(parts) + 1)))
       n = 0
       do p = 1, size(parts)
          do f = 1, first(p + 1) - first(p)
             if (pulled(parts(p), f)) cycle
             n = n + 1
             whole(first(p) + f) = n
             names(n) = parts(p) % manifold % unknown_name(f)
          end do
       end do
       names = names(:n)
       do p = 1, size(parts)
          do f = 1, first(p + 1) - first(p)
             if (.not. pulled(parts(p), f)) cycle
             call this % declaration_of(p, f, q, g)
             whole(first(p) + f) = whole(first(q) + g)
          end do
       end do
       ! the arcs of each part, from an unknown into a law that reads it,
       ! in the join's numbers: counted, then written in the same order
       m = 0
       do p = 1, size(parts)
          do i = 1, first(p + 1) - first(p)
             call parts(p) % connectivity % in_neighbourhood(FIRST_PART, i, near)
             m = m + size(near)
          end do
       end do
       allocate(tails(m), heads(m))
       m = 0
       do p = 1, size(parts)
          do i = 1, first(p + 1) - first(p)
             call parts(p) % connectivity % in_neighbourhood(FIRST_PART, i, near)
             tails(m + 1:m + size(near)) = whole(first(p) + near)
             heads(m + 1:m + size(near)) = whole(first(p) + i)
             m = m + size(near)
          end do
       end do
       laws = bipartite_digraph(n, n, spread(SECOND_PART, 1, size(tails)), tails, &
            & spread(FIRST_PART, 1, size(heads)), heads)
    end select

  contains

    ! whether the f-th unknown of a part is a pullback
    logical function pulled(part, f)
      class(discretization), intent(in) :: part
      integer              , intent(in) :: f
      pulled = .false.
      if (allocated(part % manifold % pulled_back)) pulled = part % manifold % pulled_back(f)
    end function pulled

  end subroutine law_incidence

  !===================================================================!
  ! Returns the pattern of the jacobian of block b at the estimates, the
  ! matrix the march linearizes there: the row and the column of each
  ! entry, and of each column the unknown, its name as its manifold
  ! declares it, and the part of a join whose own unknown it is (one
  ! without a join), as block_linearization gives them without the
  ! entries' values.
  !
  !      rows(e), columns(e)   the e-th entry
  !      names(c), parts(c)    the unknown of column c and its part
  !===================================================================!

  recursive subroutine jacobian_pattern(this, b, estimates, rows, columns, names, parts)

    class(discretization)          , intent(in)  :: this
    integer                        , intent(in)  :: b
    type(discrete_field)           , intent(in)  :: estimates(:)
    integer          , allocatable , intent(out) :: rows(:), columns(:)
    character(len=32), allocatable , intent(out) :: names(:)
    integer          , allocatable , intent(out) :: parts(:)

    real(dp), allocatable :: weights(:)

    call this % block_linearization(b, estimates, rows, columns, weights, names, parts)

  end subroutine jacobian_pattern

  !===================================================================!
  ! Returns the jacobian of block b at the fields given, the matrix the
  ! march linearizes there: the row, the column and the value of each
  ! entry, and of each column the unknown, its name as its manifold
  ! declares it, and the part of a join whose own unknown it is (one
  ! without a join). The columns run as the block's points do, moment
  ! outer and cell inner, each point's unknowns in the order declared.
  ! At a solution it is the linearization of the solved instants, the
  ! rows of the history's moments fixed.
  !
  !      rows(e), columns(e), weights(e)   the e-th entry
  !      names(c), parts(c)                the unknown of column c and
  !                                        its part
  !===================================================================!

  recursive subroutine block_linearization(this, b, estimates, rows, columns, weights, names, parts)

    class(discretization)          , intent(in)  :: this
    integer                        , intent(in)  :: b
    type(discrete_field)           , intent(in)  :: estimates(:)
    integer          , allocatable , intent(out) :: rows(:), columns(:)
    real(dp)         , allocatable , intent(out) :: weights(:)
    character(len=32), allocatable , intent(out) :: names(:)
    integer          , allocatable , intent(out) :: parts(:)

    class(march_state), allocatable :: state
    type(chain_block)               :: blk
    type(stored_field), allocatable :: inputs(:)
    real(dp)          , allocatable :: y(:)
    logical                         :: defined
    integer                         :: p, j, c

    call this % begun(estimates, state)
    call this % block_system(b, state, .false., blk)
    call rows_evaluated(blk % rows, blk % design, blk % q, y, inputs)
    call blk % rows % explicit_jacobian(blk % rows % unknown_graph(), blk % rows % bind(inputs), 1, rows, columns, &
         & weights, defined)
    if (.not. defined .or. .not. allocated(rows)) then
       rows    = [integer ::]
       columns = [integer ::]
       weights = [real(dp) ::]
    end if

    ! the unknown of each column: of a join, that of the part whose own
    ! it is, through the map of the part's columns into the join's
    allocate(names(size(blk % q)), parts(size(blk % q)))
    names = ''
    parts = 1
    select type (state)
    type is (joined_state)
       select type (each => this % parts)
       class is (discretization)
          do p = 1, size(each)
             do j = 1, size(state % maps(p) % joined)
                if (.not. state % maps(p) % own(j)) cycle
                c = state % maps(p) % joined(j)
                names(c) = each(p) % unknown_of_column(j)
                parts(c) = p
             end do
          end do
       end select
    class default
       do c = 1, size(names)
          names(c) = this % unknown_of_column(c)
       end do
    end select

  end subroutine block_linearization

  !===================================================================!
  ! Returns the name of the unknown of the c-th column of a block: its
  ! component at its point, and the field whose components hold it
  !===================================================================!

  function unknown_of_column(this, c) result(name)

    class(discretization), intent(in) :: this
    integer              , intent(in) :: c
    character(len=32)                 :: name

    integer :: component, f, nf

    nf        = min(this % rule % num_fields(), this % manifold % num_unknowns)
    component = mod(c - 1, this % rule % num_components()) + 1
    name      = this % manifold % unknown_name(nf)
    do f = 1, nf
       if (this % rule % offset_of_field(f) >= component) exit
       name = this % manifold % unknown_name(f)
    end do

  end function unknown_of_column

  !===================================================================!
  ! Returns the blocks that solve the instants of block b's history,
  ! each once: a block c before b whose own instants cf + cd .. cl hold
  ! one of b's first depth instants
  !===================================================================!

  recursive function block_history(this, b) result(read)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: b
    integer, allocatable                   :: read(:)

    integer :: first, last, depth, k, c, cf, cl, cd

    if (allocated(this % parts)) then
       read = this % parts(1) % history_of(b)
       return
    end if
    allocate(read(0))
    if (.not. this % with_chain) return
    call this % block_extent(b, first, last, depth)
    do k = first, first + depth - 1
       do c = 1, b - 1
          call this % block_extent(c, cf, cl, cd)
          if (k < cf + cd .or. k > cl) cycle
          if (.not. any(read == c)) read = [read, c]
       end do
    end do

  end function block_history

  !===================================================================!
  ! Returns the line a block is announced by: its family, its
  ! instants, their times and its history
  !===================================================================!

  recursive function block_label(this, b) result(line)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: b
    character(len=:), allocatable          :: line

    character(len=250) :: text
    integer            :: first, last, depth

    if (allocated(this % parts)) then
       line = this % parts(1) % block_label(b)
       return
    end if
    line = ''
    if (.not. this % with_chain) return
    call this % block_extent(b, first, last, depth)
    write(text, '(a,a,a,i0,a,i0,a,es12.4,a,es12.4,a,i0,a)') 'block  ', trim(this % schemes % scheme(b) % name()), &
         & '  instants ', first, '..', last, '  t = ', this % points % instant(first), ' .. ', &
         & this % points % instant(last), '  history ', depth, ' instants'
    line = trim(text)

  end function block_label

  !===================================================================!
  ! Returns the facts a block's default minimizer is chosen from
  !===================================================================!

  recursive function blocks_facts(this) result(facts)

    class(discretization)     , intent(in) :: this
    type(block_facts)                      :: facts

    type(block_facts) :: one
    integer           :: p

    ! of a join, the first part's, with space and tying rows where a
    ! part has them, and a block the whole line where every part's is
    if (allocated(this % parts)) then
       facts = this % parts(1) % facts()
       do p = 2, size(this % parts)
          one = this % parts(p) % facts()
          facts % with_space = facts % with_space .or. one % with_space
          facts % whole_line = facts % whole_line .and. one % whole_line
          facts % tying      = facts % tying .or. one % tying
       end do
       return
    end if
    facts % with_space = this % manifold % with_space
    facts % whole_line = this % whole_line()
    facts % continued  = this % continued
    ! the rows of a block without space, and those of unknowns of time
    ! alone, state tying rows (block_rows)
    facts % tying      = .not. this % manifold % with_space .or. &
         & any(this % manifold % of_time_alone(1:this % manifold % num_unknowns))
    facts % cells      = this % points % num_cells()
    facts % width      = this % rule % num_components()

  end function blocks_facts

  !===================================================================!
  ! Checks every block's history lies within the manifold
  !===================================================================!

  subroutine blocks_checked(this)

    class(discretization)     , intent(in) :: this

    integer            :: b, first, last, depth
    character(len=250) :: message

    if (.not. this % with_chain) return
    do b = 1, this % schemes % num_blocks()
       call this % block_extent(b, first, last, depth)
       if (first < 1) then
          write(message,'(a,i0,a,i0,a,i0)') 'operation_lagrangian: block ', b, ' reads ', depth, &
               & ' instants of history before instant ', first + depth
          error stop trim(message)
       end if
    end do

  end subroutine blocks_checked

  !===================================================================!
  ! Returns the design at every point of rows, their stored input
  !===================================================================!

  function rows_design(this, rows) result(design)

    class(discretization)     , intent(in) :: this
    type(residual_operator)   , intent(in) :: rows
    type(stored_field)                     :: design

    type(typed_field_domain) :: designs

    designs = rows % design_fields()
    design  = designs % design(design_at_points(this % points % expansion % values(), rows % designs, size(rows % at)))

  end function rows_design

  !===================================================================!
  ! Returns the state from the estimate, the one field of its manifold
  ! among the estimates: the tuples at every instant
  ! and cell, in every column of the expansion along the design, and
  ! the stages of the step into each instant, one set per family that
  ! marches by stages, retained for the adjoint
  !
  !      tuple(:, c, k, 0)       the estimate's values at cell c and
  !                              instant k, every derivative component
  !                              zero, its rates where the march
  !                              continues; the coefficients of a node
  !                              beyond its value each block completes
  !                              from its law (completed_estimate)
  !      tuple(:, c, k, 1:)      zero, in the columns above
  !      stages(:, c, i, k, :)   stage i of the step into instant k
  !===================================================================!

  recursive subroutine march_begun(this, estimates, state)

    class(discretization)          , intent(in)  :: this
    type(discrete_field)           , intent(in)  :: estimates(:)
    class(march_state), allocatable, intent(out) :: state

    type(chain_state), allocatable :: march
    integer                        :: stride, nf, ncells, ninst, ncol, top, b, k, c, f
    character(len=250)             :: message
    integer , allocatable          :: step_end(:), weighed(:), stage_of(:)
    real(dp), allocatable          :: measure(:), rate(:,:)
    integer                        :: nn, l, first, last, depth
    real(dp)                       :: h, t_stage

    if (allocated(this % parts)) then
       call this % joined_begun(estimates, state)
       return
    end if
    if (size(estimates) /= 1) then
       error stop 'operation_lagrangian: a discretization on one manifold reads one estimate'
    end if
    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    ncol   = this % points % expansion % num_columns()
    if (.not. estimates(1) % on % identity % matches(this % points % identity)) then
       error stop 'operation_lagrangian: the estimate is a field on another manifold than the residual''s'
    end if
    if (estimates(1) % num_components() /= nf) then
       write(message,'(a,i0,a,i0)') 'operation_lagrangian: the estimate has one component per unknown; &
            &components = ', estimates(1) % num_components(), ', unknowns = ', nf
       error stop trim(message)
    end if
    call this % blocks_checked()
    allocate(march)
    allocate(march % tuple(stride, ncells, ninst, 0:ncol - 1), source=0.0_dp)
    do k = 1, ninst
       do c = 1, ncells
          do f = 1, estimates(1) % num_components()
             march % tuple(this % rule % offset_of_field(f) + 1, c, k, 0) = &
                  & estimates(1) % value(this % points % point_of(k, c), f)
          end do
       end do
    end do
    if (this % continued) call this % estimated_rates(march % tuple(:, :, :, 0), 1)
    if (this % with_chain) then
       top = 1
       do b = 1, this % schemes % num_blocks()
          top = max(top, this % schemes % scheme(b) % num_stages())
       end do
       allocate(march % stages(stride, ncells, top, ninst, 0:ncol - 1), source=0.0_dp)
    else
       allocate(march % stages(stride, 1, 1, 1, 0:ncol - 1), source=0.0_dp)
    end if
    ! an estimate that gives the values at the nodes of the families'
    ! stages, in the order a solution of this discretization writes
    ! them (the points, then block by block each stage of each step at
    ! every cell), begins the stages' values from them; their other
    ! components the march begins as it does without them, at each
    ! block (block_rows)
    if (this % with_chain .and. allocated(estimates(1) % node_value)) then
       if (this % continued) error stop 'operation_lagrangian: the values an estimate gives at its nodes begin &
            &a march that is not continued; a continued march extrapolates its history in their place'
       if (allocated(this % elements)) then
          if (this % elements % num_coefficients() > 1) error stop 'operation_lagrangian: the values an &
               &estimate gives at its nodes begin a march of laws at the points; a law projected on the cells &
               &completes its estimate from the law (completed_estimate)'
       end if
       if (size(estimates(1) % node_value, 2) /= nf) error stop 'operation_lagrangian: the estimate gives &
            &the values at its nodes of one field per unknown'
       if (.not. allocated(estimates(1) % node_position)) error stop 'operation_lagrangian: the estimate &
            &gives the position of each node it gives a value at'
       if (size(estimates(1) % node_position, 2) /= size(estimates(1) % node_value, 1)) error stop &
            & 'operation_lagrangian: the estimate gives the position of each node it gives a value at'
       if (size(estimates(1) % node_value, 1) > ninst * ncells) then
          nn = ninst * ncells
          do b = 1, this % schemes % num_blocks()
             if (.not. marches_by_stages(this % schemes % scheme(b), top_degree(this % rule, nf) + 1)) cycle
             call this % block_quadrature(b, step_end, weighed, stage_of, measure, rate)
             do l = 1, size(measure)
                h = this % points % step(step_end(l))
                t_stage = this % points % instant(step_end(l) - 1) &
                     &    + this % schemes % scheme(b) % stage_abscissa(stage_of(l)) * h
                do c = 1, ncells
                   nn = nn + 1
                   if (nn > size(estimates(1) % node_value, 1)) error stop 'operation_lagrangian: the estimate &
                        &gives fewer stage nodes than this discretization''s families have'
                   if (abs(estimates(1) % node_position(1, nn) - t_stage) > 1.0e-9_dp * max(1.0_dp, abs(h))) &
                        & error stop 'operation_lagrangian: the estimate''s stage nodes are not at this &
                        &discretization''s stages'
                   do f = 1, nf
                      march % stages(this % rule % offset_of_field(f) + 1, c, stage_of(l), step_end(l), 0) = &
                           & estimates(1) % node_value(nn, f)
                   end do
                end do
             end do
          end do
          march % stages_given = .true.
       end if
    end if
    march % rows_along = this % space_rows()
    call move_alloc(march, state)

  end subroutine march_begun

  !===================================================================!
  ! Returns the rows of block b at the state, column zero, with their
  ! design and the owner of every point.
  !
  ! Forward, the block's estimate is the state; a march continued from
  ! the instant before starts every moment after the history from the
  ! tuple of the last instant of the history, extrapolated to the
  ! block's last instant by the start stated (extrapolated).
  ! Reversed, the rows at the solution, the stages as solved, and the
  ! jets of the state along each expansion at every unknown of the
  ! block, from the columns of the expansion.
  !
  !      jets(:, 0, d)   the block's unknowns q
  !      jets(:, o, d)   their column of order o along the expansion d
  !===================================================================!

  recursive subroutine march_block_system(this, b, state, reversed, blk)

    class(discretization)     , intent(in)    :: this
    integer                   , intent(in)    :: b
    class(march_state)        , intent(inout) :: state
    logical                   , intent(in)    :: reversed
    type(chain_block)         , intent(out)   :: blk

    real(dp), allocatable :: predicted(:,:), completed(:)
    integer               :: first, last, depth, m, c, stride, order, nd, d, o, column, k, i, base
    logical               :: met
    integer               :: oldest

    if (allocated(this % parts)) then
       call this % joined_block_system(b, state, reversed, blk)
       return
    end if
    select type (state)
    type is (chain_state)
       if (this % with_chain) then
          call this % block_extent(b, first, last, depth)
          met = .false.
          if (.not. reversed .and. .not. this % continues_history(this % schemes % scheme(b), first, depth)) then
             call this % completed_estimate(this % schemes % scheme(b), first, last, depth, state % rows_along, &
                  & origin, state % tuple(:, :, :, 0), state % stages(:, :, :, :, 0), completed, met)
          end if
          if (.not. allocated(state % loads)) allocate(state % loads(this % schemes % num_blocks()))
          call this % block_rows(this % schemes % scheme(b), first, last, depth, state % rows_along, origin, &
               & state % tuple(:, :, :, 0), state % stages(:, :, :, :, 0), reversed, blk, loads=state % loads(b), &
               & given_stages=state % stages_given)
          if (met) blk % q = completed
          if (this % continues_history(this % schemes % scheme(b), first, depth) .and. .not. reversed) then
             stride    = this % rule % num_components()
             predicted = state % tuple(:, :, first + depth - 1, 0)
             oldest    = max(first, first + depth - 3, 2)
             call this % extrapolated(state % tuple(:, :, oldest:first + depth - 1, 0), &
                  & [(this % points % instant(k), k = oldest, first + depth - 1)], this % points % instant(last), &
                  & predicted)
             do m = blk % instant_moment(depth) + 1, blk % graph % num_factor_vertices(FIRST_FACTOR)
                do c = 1, blk % num_cells
                   blk % q(blk % tuple_at(m, c) + 1:blk % tuple_at(m, c) + stride) = predicted(:, c)
                end do
             end do
          end if
          ! a predictor's solution: the components it wrote, at the own
          ! instants and at the stages of the block's steps, in place of
          ! the estimate begun without it
          if (allocated(state % predicted_slots)) then
             if (.not. reversed) then
                do k = depth + 1, last - first + 1
                   do c = 1, blk % num_cells
                      base = blk % tuple_at(blk % instant_moment(k), c)
                      where (state % predicted_slots) blk % q(base + 1:base + size(state % predicted_slots)) = &
                           & state % tuple(:, c, first + k - 1, 0)
                   end do
                end do
                do k = max(1, depth), last - first
                   do i = 1, blk % num_stages
                      do c = 1, blk % num_cells
                         base = blk % tuple_at(blk % stage_moment(k, i), c)
                         where (state % predicted_slots) blk % q(base + 1:base + size(state % predicted_slots)) = &
                              & state % stages(:, c, i, first + k, 0)
                      end do
                   end do
                end do
             end if
             deallocate(state % predicted_slots)
          end if
       else
          call this % point_rows(state % tuple(:, :, :, 0), blk)
       end if
       blk % design = this % rows_design(blk % rows)
       blk % owner  = this % point_owners(blk)
       if (reversed) then
          order = this % points % expansion % order
          nd    = max(1, this % points % expansion % num_expansions())
          if (allocated(state % jets)) deallocate(state % jets, state % mu)
          allocate(state % jets(size(blk % q), 0:order, nd), state % mu(size(blk % q), 0:order, nd), source=0.0_dp)
          do d = 1, nd
             state % jets(:, 0, d) = blk % q
             do o = 1, order
                column = this % points % expansion % column(d, o)
                call blk % from_points(EVERY_MOMENT, origin, state % tuple(:, :, :, column), state % jets(:, o, d), &
                     & state % stages(:, :, :, :, column))
             end do
          end do
       end if
    end select

  end subroutine march_block_system

  !===================================================================!
  ! Writes a column of a block's unknowns into the state at the
  ! block's own instants and the stages of its steps
  !===================================================================!

  recursive subroutine block_written(this, blk, x, column, state)

    class(discretization)     , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    real(dp)                  , intent(in)    :: x(:)
    integer                   , intent(in)    :: column
    class(march_state)        , intent(inout) :: state

    if (allocated(this % parts)) then
       call this % joined_written(x, column, state)
       return
    end if
    select type (state)
    type is (chain_state)
       call blk % to_points(OWN_MOMENTS, origin, x, state % tuple(:, :, :, column), state % stages(:, :, :, :, column))
    end select

  end subroutine block_written

  !===================================================================!
  ! Returns the columns of the expansion this image forms, each as
  ! (d, m, column), the direction outer and the order inner
  !
  !      (1, 1, c11) (1, 2, c12) ... (2, 1, c21) (2, 2, c22) ...
  !===================================================================!

  recursive function march_columns(this) result(columns)

    class(discretization)     , intent(in) :: this
    integer, allocatable                   :: columns(:,:)

    integer :: d, m

    if (allocated(this % parts)) then
       columns = this % parts(1) % expansion_columns()
       return
    end if
    allocate(columns(3, 0))
    do d = 1, this % points % expansion % num_expansions()
       if (.not. this % expansion_owned(d)) cycle
       do m = 1, this % points % expansion % order
          columns = reshape([columns, d, m, this % points % expansion % column(d, m)], [3, size(columns, 2) + 1])
       end do
    end do

  end function march_columns

  !===================================================================!
  ! Returns the right side of the expansion of order m along d of a
  ! block
  !===================================================================!

  recursive subroutine march_expansion_side(this, blk, d, m, state, rhs)

    class(discretization)     , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: d, m
    class(march_state)        , intent(inout) :: state
    real(dp), allocatable     , intent(out)   :: rhs(:)

    if (allocated(this % parts)) then
       call this % joined_expansion_side(blk, d, m, state, rhs)
       return
    end if
    select type (state)
    type is (chain_state)
       call this % expansion_source(blk, origin, d, m, state % tuple, state % stages, rhs)
    end select

  end subroutine march_expansion_side

  !===================================================================!
  ! Returns the solution of the march: the state at every point, with
  ! the jet the rule lays out and the quadrature nodes; the expansions
  ! shared among the images summed once first, column zero being
  ! complete on every image. Where the images divide the instants of a
  ! block, every image forms every column, and nothing is summed.
  !===================================================================!

  recursive subroutine march_solved(this, state, solutions)

    class(discretization)     , intent(in)    :: this
    class(march_state)        , intent(inout) :: state
    type(discrete_field)      , intent(out)   :: solutions(:)

    integer               :: nf, ncells, ninst, stride, k, c, f

    if (allocated(this % parts)) then
       call this % joined_solved(state, solutions)
       return
    end if
    if (size(solutions) /= 1) then
       error stop 'operation_lagrangian: a discretization on one manifold forms one solution'
    end if
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    stride = this % rule % num_components()
    select type (state)
    type is (chain_state)
       ! with the instants divided every image has formed every column
       if (this % points % expansion % order > 0 .and. this % shares_expansions()) then
          call columns_above_summed(state % tuple, size(state % tuple), size(state % tuple, 4), over=this % over_images)
          call columns_above_summed(state % stages, size(state % stages), size(state % stages, 5), over=this % over_images)
       end if
       call this % solution_columns(stride, state % value, state % names, state % jet, state % slot, state % nm)
       do k = 1, ninst
          do c = 1, ncells
             do f = 1, nf
                state % value(this % points % point_of(k, c), f) = state % tuple(this % rule % offset_of_field(f) + 1, &
                     & c, k, 0)
             end do
             state % jet(1:stride, this % points % point_of(k, c), :) = state % tuple(:, c, k, :)
          end do
       end do
       solutions(1) = discrete_field(this % points, state % value(:, 1:nf), state % names(1:nf))
       solutions(1) % jet  = state % jet
       solutions(1) % slot = state % slot(1:nf)
       solutions(1) % rule = this % rule
       call this % quadrature_nodes(origin, state % tuple, state % stages, solutions(1), state % stage_node)
    end select

  end subroutine march_solved

  !===================================================================!
  ! Matches a predictor to this discretization, so that the predictor
  ! is solved on the same instants, by the same chain and on the same
  ! blocks, with the same history and the same continuation, and every
  ! field it names that this discretization also names has the same
  ! components. A field it names that this discretization does not is
  ! its own; without a restriction it is refused. A field of this
  ! discretization's that a prolongation states is not the
  ! predictor's, and is of time alone. A join, on either side, is
  ! refused.
  !
  !      the data       t1 t2 t3 | t4 t5 t6     its fields  q  r  lambda
  !      the predictor  t1 t2 t3 | t4 t5 t6     its fields  q  r
  !===================================================================!

  subroutine predictor_matched_to(this, predictor, by, prolonging)

    class(discretization)     , intent(in)    :: this
    class(minimand)           , intent(inout) :: predictor
    type(restriction)         , intent(in)    :: by(:)
    type(prolongation)        , intent(in)    :: prolonging(:)

    integer :: k, b, f, g, r, first, last, depth, pfirst, plast, pdepth, wp, wl

    select type (predictor)
    class is (discretization)
       if (allocated(this % parts) .or. allocated(predictor % parts)) then
          error stop 'operation_lagrangian: a predictor predicts a discretization on one manifold, and is one'
       end if
       if (.not. (this % with_chain .and. predictor % with_chain)) then
          error stop 'operation_lagrangian: a predictor begins the blocks of a march by a chain, and is marched by &
               &that chain'
       end if
       if (predictor % points % num_instants() /= this % points % num_instants()) then
          error stop 'operation_lagrangian: a predictor is solved on the instants of the discretization it predicts'
       end if
       do k = 1, this % points % num_instants()
          if (abs(predictor % points % instant(k) - this % points % instant(k)) > &
               & 1.0e-12_dp * max(1.0_dp, abs(this % points % instant(k)))) then
             error stop 'operation_lagrangian: a predictor is solved on the instants of the discretization it predicts'
          end if
       end do
       if (predictor % points % num_cells() /= this % points % num_cells()) then
          error stop 'operation_lagrangian: a predictor is solved on the cells of the discretization it predicts'
       end if
       if (this % with_chain) then
          if (.not. (predictor % schemes == this % schemes)) then
             error stop 'operation_lagrangian: a predictor is marched by the chain of the discretization it predicts, &
                  &on the same blocks and at the same stages'
          end if
          do b = 1, this % schemes % num_blocks()
             call this % block_extent(b, first, last, depth)
             call predictor % block_extent(b, pfirst, plast, pdepth)
             if (pfirst /= first .or. plast /= last .or. pdepth /= depth) then
                error stop 'operation_lagrangian: a predictor reads the history of each block that the discretization &
                     &it predicts reads'
             end if
          end do
       end if
       do r = 1, size(by)
          if (predictor % field_named(by(r) % name) == 0) then
             error stop 'operation_lagrangian: a restriction restricts ' // trim(by(r) % name) // ', which is not a &
                  &field of the predictor'
          end if
          if (this % field_named(by(r) % name) /= 0) then
             error stop 'operation_lagrangian: a restriction restricts ' // trim(by(r) % name) // ', a field of the &
                  &discretization predicted, which begins the predictor''s field of that name; one source a field'
          end if
          if (count(by % name == by(r) % name) > 1) then
             error stop 'operation_lagrangian: two restrictions restrict ' // trim(by(r) % name)
          end if
          if (.not. this % manifold % same_support(by(r) % field % on)) then
             error stop 'operation_lagrangian: the restriction of ' // trim(by(r) % name) // ' is from a field on &
                  &another manifold than the discretization predicted'
          end if
       end do
       do f = 1, predictor % manifold % num_unknowns
          g  = this % field_named(predictor % manifold % unknown_name(f))
          wp = predictor % field_width(f)
          if (g == 0) then
             if (.not. any(by % name == predictor % manifold % unknown_name(f))) then
                error stop 'operation_lagrangian: the predictor''s field ' // &
                     & trim(predictor % manifold % unknown_name(f)) // ' is not a field of the discretization it &
                     &predicts, and no restriction states it'
             end if
             if (wp /= predictor % rule % degree_of_field(f) + 1) then
                error stop 'operation_lagrangian: a restriction states a field of time alone, its value and its &
                     &derivatives along time; the field is ' // trim(predictor % manifold % unknown_name(f))
             end if
             cycle
          end if
          ! the same components, or the leading of a field of time alone:
          ! its value and its derivatives along time to a lower order
          wl = this % field_width(g)
          if (wp /= wl .and. .not. (wp < wl .and. wp == predictor % rule % degree_of_field(f) + 1 .and. &
               & wl == this % rule % degree_of_field(g) + 1)) then
             error stop 'operation_lagrangian: the predictor''s field ' // trim(predictor % manifold % unknown_name(f)) &
                  & // ' has other components than the field of that name of the discretization it predicts'
          end if
       end do
       do r = 1, size(prolonging)
          g = this % field_named(prolonging(r) % name)
          if (g == 0) then
             error stop 'operation_lagrangian: a prolongation prolongs ' // trim(prolonging(r) % name) // ', which is &
                  &not a field of the discretization predicted'
          end if
          if (predictor % field_named(prolonging(r) % name) /= 0) then
             error stop 'operation_lagrangian: a prolongation prolongs ' // trim(prolonging(r) % name) // ', a field &
                  &of the predictor, which begins the field of that name; one source a field'
          end if
          if (count(prolonging % name == prolonging(r) % name) > 1) then
             error stop 'operation_lagrangian: two prolongations prolong ' // trim(prolonging(r) % name)
          end if
          if (.not. predictor % manifold % same_support(prolonging(r) % field % on)) then
             error stop 'operation_lagrangian: the prolongation of ' // trim(prolonging(r) % name) // ' is from a &
                  &field on another manifold than the predictor''s'
          end if
          if (this % field_width(g) /= this % rule % degree_of_field(g) + 1) then
             error stop 'operation_lagrangian: a prolongation states a field of time alone, its value and its &
                  &derivatives along time; the field is ' // trim(prolonging(r) % name)
          end if
       end do
       predictor % continued      = this % continued
       predictor % start          = this % start
       predictor % start_of_space = this % start_of_space
    class default
       error stop 'operation_lagrangian: a predictor of a discretization is a discretization'
    end select

  end subroutine predictor_matched_to

  !===================================================================!
  ! Returns the estimates of a predictor restricted from this
  ! discretization's: each field the predictor names, the field of the
  ! same name, at every instant and cell
  !===================================================================!

  subroutine march_estimates_restricted(this, estimates, to, restricted, by)

    class(discretization)            , intent(in)  :: this
    type(discrete_field)             , intent(in)  :: estimates(:)
    class(minimand)                  , intent(in)  :: to
    type(discrete_field), allocatable, intent(out) :: restricted(:)
    type(restriction)                , intent(in)  :: by(:)

    real(dp)         , allocatable :: value(:,:), tuple(:), restricted_value(:)
    logical          , allocatable :: stored(:)
    character(len=32), allocatable :: names(:)
    integer                        :: k, c, f, g, r, p, u

    if (size(estimates) /= 1) error stop 'operation_lagrangian: a discretization on one manifold reads one estimate'
    select type (to)
    class is (discretization)
       allocate(value(size(estimates(1) % value, 1), to % manifold % num_unknowns), source=0.0_dp)
       names = to % manifold % unknown_name(1:to % manifold % num_unknowns)
       ! a tuple of the estimate's values alone, at this rule's offsets
       allocate(tuple(this % rule % num_components()), stored(this % rule % num_components()))
       stored = .false.
       do u = 1, this % manifold % num_unknowns
          stored(this % rule % offset_of_field(u) + 1) = .true.
       end do
       do f = 1, to % manifold % num_unknowns
          g = this % field_named(names(f))
          r = findloc(by % name, names(f), dim=1)
          do k = 1, this % points % num_instants()
             do c = 1, this % points % num_cells()
                p = this % points % point_of(k, c)
                if (g /= 0) then
                   value(to % points % point_of(k, c), f) = estimates(1) % value(p, g)
                else
                   tuple = 0.0_dp
                   do u = 1, this % manifold % num_unknowns
                      tuple(this % rule % offset_of_field(u) + 1) = estimates(1) % value(p, u)
                   end do
                   restricted_value = by(r) % field % on_tuple(tuple, this % rule, this % points % position(p), &
                        & this % points % expansion % values(), stored)
                   value(to % points % point_of(k, c), f) = restricted_value(1)
                end if
             end do
          end do
       end do
       allocate(restricted(1))
       restricted(1) = discrete_field(to % points, value, names)
    end select

  end subroutine march_estimates_restricted

  !===================================================================!
  ! Writes block b's history from this discretization's state into a
  ! predictor's: at each instant before the block's first own instant,
  ! each field the predictor names, from the field of the same name
  !
  !      this state   ... t_(a-1) t_a | own instants
  !                         |      |
  !      predictor    ... t_(a-1) t_a | own instants, its solve
  !===================================================================!

  subroutine march_history_restricted(this, b, state, to, onto, by)

    class(discretization)     , intent(in)    :: this
    integer                   , intent(in)    :: b
    class(march_state)        , intent(in)    :: state
    class(minimand)           , intent(in)    :: to
    class(march_state)        , intent(inout) :: onto
    type(restriction)         , intent(inout) :: by(:)

    type(continuous_field) :: t, jet
    integer :: first, last, depth, f, g, w, o, p, r, k, c, d

    if (.not. this % with_chain) return
    call this % block_extent(b, first, last, depth)
    if (depth == 0) return
    select type (to)
    class is (discretization)
       select type (state)
       type is (chain_state)
          select type (onto)
          type is (chain_state)
             do f = 1, to % manifold % num_unknowns
                g = this % field_named(to % manifold % unknown_name(f))
                w = to % field_width(f)
                p = to % rule % offset_of_field(f)
                if (g /= 0) then
                   o = this % rule % offset_of_field(g)
                   onto % tuple(p + 1:p + w, :, first:first + depth - 1, 0) = &
                        & state % tuple(o + 1:o + w, :, first:first + depth - 1, 0)
                   cycle
                end if
                ! the restriction and its derivatives along time, prepared
                ! on this tuple at the first block, at each instant of the
                ! history and each cell
                r = findloc(by % name, to % manifold % unknown_name(f), dim=1)
                if (.not. allocated(by(r) % jet)) then
                   t = this % manifold % coordinate('t')
                   allocate(by(r) % jet(w))
                   jet = by(r) % field
                   do d = 1, w
                      if (d > 1) jet = jet % derivative([t])
                      by(r) % jet(d) = jet % prepared_on(this % rule)
                   end do
                end if
                do k = first, first + depth - 1
                   do c = 1, size(state % tuple, 2)
                      do d = 1, w
                         onto % tuple(p + d, c, k, 0) = by(r) % jet(d) % value(state % tuple(:, c, k, 0), &
                              & this % points % position(this % points % point_of(k, c)), &
                              & this % points % expansion % values())
                      end do
                   end do
                end do
             end do
          end select
       end select
    end select

  end subroutine march_history_restricted

  !===================================================================!
  ! Writes this predictor's solution at block b into the state of the
  ! discretization it predicts: at each own instant of the block and
  ! each stage of its steps, each field the predictor names, into the
  ! field of the same name, and each field a prolongation states, its
  ! value and its derivatives along time evaluated on the predictor's
  ! components there. The components written are marked, so that the
  ! block's estimate is begun from them, and its other components as
  ! without a predictor (march_block_system).
  !
  !      predictor    t_a | own instants and stages: c, c'
  !                         |  by name, and x1 = c - d, x1' = c'
  !      this state   t_a | own instants and stages: x1, x1'
  !===================================================================!

  subroutine march_solution_prolonged(this, b, state, to, onto, by)

    class(discretization)     , intent(in)    :: this
    integer                   , intent(in)    :: b
    class(march_state)        , intent(in)    :: state
    class(minimand)           , intent(in)    :: to
    class(march_state)        , intent(inout) :: onto
    type(prolongation)        , intent(inout) :: by(:)

    type(continuous_field) :: t, jet
    real(dp), allocatable  :: position(:), derivatives(:)
    integer :: first, last, depth, f, g, w, o, p, ns, r, d, k, c, s, j

    select type (to)
    class is (discretization)
       select type (state)
       type is (chain_state)
          select type (onto)
          type is (chain_state)
             allocate(onto % predicted_slots(size(onto % tuple, 1)), source=.false.)
             onto % num_spanned = 0
             if (to % with_chain) then
                call to % block_extent(b, first, last, depth)
             else
                first = 1
                last  = to % points % num_instants()
                depth = 0
             end if
             ns = min(size(onto % stages, 3), size(state % stages, 3))
             do f = 1, this % manifold % num_unknowns
                g = to % field_named(this % manifold % unknown_name(f))
                if (g == 0) cycle
                w = this % field_width(f)
                p = this % rule % offset_of_field(f)
                o = to % rule % offset_of_field(g)
                onto % predicted_slots(o + 1:o + w) = .true.
                onto % tuple(o + 1:o + w, :, first + depth:last, 0) = state % tuple(p + 1:p + w, :, first + depth:last, 0)
                do k = first + depth, last
                   do c = 1, size(state % tuple, 2)
                      do d = 1, w
                         call spanned_entry(onto, [0, k, c, o + d, p + d], 1.0_dp)
                      end do
                   end do
                end do
                if (to % with_chain .and. last > first + max(1, depth) - 1) then
                   onto % stages(o + 1:o + w, :, 1:ns, first + max(1, depth):last, 0) = &
                        & state % stages(p + 1:p + w, :, 1:ns, first + max(1, depth):last, 0)
                   do k = first + max(1, depth), last
                      do s = 1, min(ns, this % schemes % scheme(b) % num_stages())
                         do c = 1, size(state % stages, 2)
                            do d = 1, w
                               call spanned_entry(onto, [s, k, c, o + d, p + d], 1.0_dp)
                            end do
                         end do
                      end do
                   end do
                end if
             end do
             ! each prolongation and its derivatives along time, at each
             ! own instant and stage and each cell
             if (size(by) > 0) t = this % manifold % coordinate('t')
             do r = 1, size(by)
                g = to % field_named(by(r) % name)
                w = to % field_width(g)
                o = to % rule % offset_of_field(g)
                onto % predicted_slots(o + 1:o + w) = .true.
                ! prepared on the predictor's tuple at the first block
                if (.not. allocated(by(r) % jet)) then
                   allocate(by(r) % jet(w))
                   jet = by(r) % field
                   do d = 1, w
                      if (d > 1) jet = jet % derivative([t])
                      by(r) % jet(d) = jet % prepared_on(this % rule)
                   end do
                end if
                do k = first + depth, last
                   do c = 1, size(state % tuple, 2)
                      do d = 1, w
                         onto % tuple(o + d, c, k, 0) = by(r) % jet(d) % value(state % tuple(:, c, k, 0), &
                              & this % points % position(this % points % point_of(k, c)), &
                              & this % points % expansion % values(), derivatives)
                         do j = 1, size(derivatives)
                            call spanned_entry(onto, [0, k, c, o + d, by(r) % jet(d) % slot(j - 1)], derivatives(j))
                         end do
                      end do
                   end do
                end do
                if (.not. (to % with_chain .and. last > first + max(1, depth) - 1)) cycle
                ! a stage at its own time, the step's start plus its
                ! abscissa times the step; a multistep family has none
                do k = first + max(1, depth), last
                   do s = 1, min(ns, this % schemes % scheme(b) % num_stages())
                      do c = 1, size(state % stages, 2)
                         position = this % points % position(this % points % point_of(k - 1, c))
                         position(1) = this % points % instant(k - 1) &
                              & + this % schemes % scheme(b) % stage_abscissa(s) * this % points % step(k)
                         do d = 1, w
                            onto % stages(o + d, c, s, k, 0) = by(r) % jet(d) % value(state % stages(:, c, s, k, 0), &
                                 & position, this % points % expansion % values(), derivatives)
                            do j = 1, size(derivatives)
                               call spanned_entry(onto, [s, k, c, o + d, by(r) % jet(d) % slot(j - 1)], derivatives(j))
                            end do
                         end do
                      end do
                   end do
                end do
             end do
          end select
       end select
    end select

  end subroutine march_solution_prolonged

  !===================================================================!
  ! Appends an entry of the coarse space a predictor's solution spans:
  ! at (stage, instant, cell, component written, predictor's component),
  ! the weight, the derivative of the one by the other
  !===================================================================!

  pure subroutine spanned_entry(onto, at, weight)

    type(chain_state), intent(inout) :: onto
    integer          , intent(in)    :: at(5)
    real(dp)         , intent(in)    :: weight

    integer , allocatable :: grown_at(:,:)
    real(dp), allocatable :: grown_weight(:)

    if (.not. allocated(onto % spanned_at)) allocate(onto % spanned_at(5, 64), onto % spanned_weight(64))
    if (onto % num_spanned == size(onto % spanned_weight)) then
       allocate(grown_at(5, 2 * size(onto % spanned_weight)), grown_weight(2 * size(onto % spanned_weight)))
       grown_at(:, 1:onto % num_spanned) = onto % spanned_at(:, 1:onto % num_spanned)
       grown_weight(1:onto % num_spanned) = onto % spanned_weight(1:onto % num_spanned)
       call move_alloc(grown_at, onto % spanned_at)
       call move_alloc(grown_weight, onto % spanned_weight)
    end if
    onto % num_spanned = onto % num_spanned + 1
    onto % spanned_at(:, onto % num_spanned) = at
    onto % spanned_weight(onto % num_spanned) = weight

  end subroutine spanned_entry

  !===================================================================!
  ! Returns the coarse space of block b's unknowns that the predictor's
  ! solution spans: the derivatives of the components it wrote, each a
  ! row of the block's unknowns, by the predictor's components, each a
  ! column of the unknowns of the predictor's block, from, at the same
  ! instant or stage and cell (march_solution_prolonged). Invalid
  ! input: a state the predictor's solution was not prolonged onto.
  !
  !      rows      blk  % tuple_at(moment, cell) + component written
  !      columns   from % tuple_at(moment, cell) + predictor's component
  !===================================================================!

  subroutine march_coarse_space(this, b, state, blk, from, space)

    class(discretization), intent(in)    :: this
    integer              , intent(in)    :: b
    class(march_state)   , intent(inout) :: state
    type(chain_block)    , intent(in)    :: blk, from
    type(coarse_space)   , intent(out)   :: space

    integer, allocatable :: rows(:), columns(:)
    logical, allocatable :: entered(:)
    integer              :: first, last, depth, e, s, k, c, m, mp

    select type (state)
    type is (chain_state)
       if (this % with_chain) then
          call this % block_extent(b, first, last, depth)
       else
          first = 1
          last  = this % points % num_instants()
          depth = 0
       end if
       allocate(rows(state % num_spanned), columns(state % num_spanned), entered(state % num_spanned))
       do e = 1, state % num_spanned
          s = state % spanned_at(1, e)
          k = state % spanned_at(2, e)
          c = state % spanned_at(3, e)
          entered(e) = .true.
          if (s == 0) then
             m  = blk % instant_moment(k - first + 1)
             mp = from % instant_moment(k - first + 1)
          else
             m  = blk % stage_moment(k - first, s)
             mp = from % stage_moment(k - first, s)
             ! the last stage of a family whose last stage is the
             ! instant, one moment, entered once, at the instant
             entered(e) = m /= blk % instant_moment(k - first + 1)
          end if
          rows(e)    = blk % tuple_at(m, c) + state % spanned_at(4, e)
          columns(e) = from % tuple_at(mp, c) + state % spanned_at(5, e)
       end do
       space = coarse_space(pack(rows, entered), pack(columns, entered), &
            & pack(state % spanned_weight(1:state % num_spanned), entered))
       state % num_spanned = 0
    class default
       error stop 'operation_lagrangian: a coarse space is spanned on the state of a chain'
    end select

  end subroutine march_coarse_space

  !===================================================================!
  ! Forms the observer of block b's iterates for the monitors: their
  ! fields prepared on the rule's tuple at the first block, their values
  ! at the last instant of the block's history, and where each cell's
  ! tuple lies in the block's unknowns at its last instant. A block
  ! without history, the first, has no rate and no observer. Invalid
  ! input: monitors of a join.
  !===================================================================!

  subroutine march_monitoring(this, b, state, blk, monitors, observer)

    class(discretization)               , intent(in)    :: this
    integer                             , intent(in)    :: b
    class(march_state)                  , intent(in)    :: state
    type(chain_block)                   , intent(in)    :: blk
    type(monitor)                       , intent(inout) :: monitors(:)
    class(iterate_observer), allocatable, intent(out)   :: observer

    type(block_monitor)   :: watch
    real(dp), allocatable :: position(:)
    integer :: first, last, depth, i, c, ka

    if (allocated(this % parts)) error stop 'operation_lagrangian: the monitors of a joined march are not stated'
    if (.not. this % with_chain) return
    call this % block_extent(b, first, last, depth)
    if (depth == 0) return
    select type (state)
    type is (chain_state)
       ka = first + depth - 1
       allocate(watch % names(size(monitors)), watch % jets(size(monitors)), watch % before(size(monitors)))
       allocate(watch % base(blk % num_cells))
       watch % design = this % points % expansion % values()
       position   = this % points % position(this % points % point_of(ka, 1))
       watch % t_a = position(1)
       position   = this % points % position(this % points % point_of(last, 1))
       watch % t_b = position(1)
       allocate(watch % positions(size(position), blk % num_cells))
       watch % stride = blk % rows % stride()
       do c = 1, blk % num_cells
          watch % base(c) = blk % tuple_at(blk % instant_moment(last - first + 1), c)
          watch % positions(:, c) = this % points % position(this % points % point_of(last, c))
       end do
       do i = 1, size(monitors)
          if (.not. allocated(monitors(i) % jet)) &
               & allocate(monitors(i) % jet, source=monitors(i) % field % prepared_on(this % rule))
          watch % names(i) = monitors(i) % name
          watch % jets(i)  = monitors(i) % jet
          watch % before(i) = 0.0_dp
          do c = 1, blk % num_cells
             watch % before(i) = watch % before(i) + watch % jets(i) % value(state % tuple(:, c, ka, 0), &
                  & this % points % position(this % points % point_of(ka, c)), watch % design)
          end do
       end do
       allocate(observer, source=watch)
    end select

  end subroutine march_monitoring

  !===================================================================!
  ! Prints the rate of each monitor over the block at an iterate, its
  ! fields read from the iterate at the block's last instant
  !===================================================================!

  subroutine block_monitor_observed(this, x, iteration)

    class(block_monitor), intent(inout) :: this
    real(dp)            , intent(in)    :: x(:)
    integer             , intent(in)    :: iteration

    real(dp) :: after
    integer  :: i, c

    if (verbosity < 1) return
    do i = 1, size(this % jets)
       after = 0.0_dp
       do c = 1, size(this % base)
          after = after + this % jets(i) % value(x(this % base(c) + 1:this % base(c) + this % stride), &
               & this % positions(:, c), this % design)
       end do
       print '(i5,es24.15,2x,a)', iteration, (after - this % before(i)) / (this % t_b - this % t_a), &
            & trim(this % names(i))
    end do

  end subroutine block_monitor_observed

  !===================================================================!
  ! Returns the minimizer of this march paired with by: by's block
  ! minimizer, predictor and its minimizer, restrictions, prolongations
  ! and monitors on this march's blocks, which may differ from the
  ! blocks by was paired with; without by, the default of each block
  !===================================================================!

  function minimizer_paired(this, by) result(M_h)

    class(discretization)   , intent(in)           :: this
    type(discrete_minimizer), intent(in), optional :: by
    type(discrete_minimizer)                       :: M_h

    M_h = discrete_minimizer(this)
    if (.not. present(by)) return
    if (allocated(by % block)) M_h = discrete_minimizer(this, by % block)
    if (allocated(by % predictor)) allocate(M_h % predictor, source=by % predictor)
    if (allocated(by % predictor_minimizer)) allocate(M_h % predictor_minimizer, source=by % predictor_minimizer)
    if (allocated(by % restrictions)) M_h % restrictions = by % restrictions
    if (allocated(by % prolongations)) M_h % prolongations = by % prolongations
    if (allocated(by % monitors)) M_h % monitors = by % monitors

  end function minimizer_paired

  !===================================================================!
  ! Returns the unknown of a discretization named name, zero where it
  ! names none
  !===================================================================!

  pure integer function field_named(this, name) result(f)

    class(discretization), intent(in) :: this
    character(len=*)     , intent(in) :: name

    integer :: g

    f = 0
    do g = 1, this % manifold % num_unknowns
       if (trim(this % manifold % unknown_name(g)) == trim(name)) then
          f = g
          return
       end if
    end do

  end function field_named

  !===================================================================!
  ! Returns the components of unknown f in a discretization's tuple:
  ! from its offset to the next field's, or to the tuple's end
  !===================================================================!

  pure integer function field_width(this, f) result(w)

    class(discretization), intent(in) :: this
    integer              , intent(in) :: f

    integer :: g, next

    next = this % rule % num_components()
    do g = 1, this % manifold % num_unknowns
       if (this % rule % offset_of_field(g) > this % rule % offset_of_field(f)) &
            & next = min(next, this % rule % offset_of_field(g))
    end do
    w = next - this % rule % offset_of_field(f)

  end function field_width

  !===================================================================!
  ! Returns whether the equations are paired with their multiplier and
  ! the march sweeps back for the multipliers: not where the march is
  ! forward alone (design_iteration)
  !===================================================================!

  recursive logical function pairing_of_equations(this)

    class(discretization)     , intent(in) :: this

    if (allocated(this % parts)) then
       pairing_of_equations = this % parts(1) % equation_pairing()
       return
    end if
    pairing_of_equations = this % with_adjoint .and. .not. this % forward_alone

  end function pairing_of_equations

  !===================================================================!
  ! Sets the adjoint's data from the solution: the Lagrangian's
  ! differential at the nodes, and the multipliers of every equality,
  ! zero
  !===================================================================!

  recursive subroutine march_adjoint_begun(this, solutions, state)

    class(discretization)     , intent(in)    :: this
    type(discrete_field)      , intent(in)    :: solutions(:)
    class(march_state)        , intent(inout) :: state

    if (allocated(this % parts)) then
       call this % joined_adjoint_begun(solutions, state)
       return
    end if
    if (size(solutions) /= 1) then
       error stop 'operation_lagrangian: a discretization on one manifold reads one solution'
    end if
    select type (state)
    type is (chain_state)
       call this % lagrangian_differential(solutions(1), state % gradient, state % partial, state % objective_share, &
            & state % functional_share)
       call this % allocate_multipliers(state % partial, this % points % num_instants(), state % adjoint, &
            & state % incoming, state % reaction, state % gauge, state % design_multiplier)
       state % gauged = this % gauged_unknowns()
    end select

  end subroutine march_adjoint_begun

  !===================================================================!
  ! Returns the right side of one order of the adjoint of a block, the
  ! o-th derivative along the expansion d: the objective's differential
  ! of order o at the block's nodes, the multipliers passed in from the
  ! block ahead at the block's own instants, and, above order zero, the
  ! derivatives of the transposed products with the multipliers of the
  ! orders below
  !===================================================================!

  recursive subroutine march_adjoint_side(this, blk, o, d, state, rhs)

    class(discretization)     , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    class(march_state)        , intent(inout) :: state
    real(dp), allocatable     , intent(out)   :: rhs(:)

    if (allocated(this % parts)) then
       call this % joined_adjoint_side(blk, o, d, state, rhs)
       return
    end if
    select type (state)
    type is (chain_state)
       call this % adjoint_right_side_of(origin, blk, o, d, state % jets(:, 0:o, d), &
            & state % mu(:, 0:max(o - 1, 0), d), state % gradient, state % stage_node, state % incoming, rhs)
    end select

  end subroutine march_adjoint_side

  !===================================================================!
  ! Receives the multipliers of order o along d: stored for the orders
  ! above, those at the block's history rows passed to the blocks that
  ! determine those instants
  !
  !      x at the history rows   -->   incoming, at the instants
  !                                    first .. first + depth - 1
  !      x                       -->   mu(:, o, d), every d at order
  !                                    zero
  !===================================================================!

  recursive subroutine march_adjoint_received(this, blk, o, d, x, state)

    class(discretization)     , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    real(dp)                  , intent(in)    :: x(:)
    class(march_state)        , intent(inout) :: state

    integer :: k, c, base, stride, column

    if (allocated(this % parts)) then
       call this % joined_adjoint_received(o, d, x, state)
       return
    end if
    stride = blk % rows % stride()
    column = this % points % expansion % column(d, o)
    select type (state)
    type is (chain_state)
       do k = 1, blk % depth
          do c = 1, blk % num_cells
             base = blk % tuple_at(blk % instant_moment(k), c)
             state % incoming(:, c, blk % first + k - 1, column) = state % incoming(:, c, blk % first + k - 1, column) &
                  & + x(base + 1:base + stride)
          end do
       end do
       if (o == 0) then
          state % mu(:, 0, :) = spread(x, 2, size(state % mu, 3))
       else
          state % mu(:, o, d) = x
       end if
    end select

  end subroutine march_adjoint_received

  !===================================================================!
  ! Places the multipliers of the block's equations, of the gauges, of
  ! the face conditions and of the design conditions, of every order
  !===================================================================!

  recursive subroutine march_adjoint_placed(this, blk, state)

    class(discretization)     , intent(in)    :: this
    type(chain_block)         , intent(inout) :: blk
    class(march_state)        , intent(inout) :: state

    integer :: d, o, order, nd

    if (allocated(this % parts)) then
       call this % joined_adjoint_placed(state)
       return
    end if
    order = this % points % expansion % order
    nd    = max(1, this % points % expansion % num_expansions())
    select type (state)
    type is (chain_state)
       do d = 1, nd
          do o = merge(1, 0, d > 1), order
             if (o > 0 .and. .not. this % expansion_owned(d)) cycle
             call this % multipliers_of_order(blk, o, d, state % gauged, state % jets(:, 0:o, d), &
                  & state % mu(:, 0:o, d), state % adjoint, state % gauge, state % reaction, state % design_multiplier)
          end do
       end do
    end select

  end subroutine march_adjoint_placed

  !===================================================================!
  ! Returns the solution with every multiplier, the expansions shared
  ! among the images summed once first
  !===================================================================!

  recursive subroutine march_adjoint_solution(this, state, solutions)

    class(discretization)     , intent(in)    :: this
    class(march_state)        , intent(inout) :: state
    type(discrete_field)      , intent(inout) :: solutions(:)

    if (allocated(this % parts)) then
       call this % joined_adjoint_solution(state, solutions)
       return
    end if
    if (size(solutions) /= 1) then
       error stop 'operation_lagrangian: a discretization on one manifold completes one solution'
    end if
    select type (state)
    type is (chain_state)
       if (.not. this % pipelined()) call this % shared_expansions_summed(state % adjoint, state % reaction, &
            & state % gauge, state % design_multiplier)
       call this % multipliers_assembled(this % rule % num_components(), state % adjoint, state % reaction, &
            & state % gauge, state % design_multiplier, state % names, state % jet, state % value, state % slot)
       call this % solution_completed(state % value, state % names, state % jet, state % slot, solutions(1))
    end select

  end subroutine march_adjoint_solution

  !===================================================================!
  ! The minimand of a join, each binding read on the parts. The state:
  ! every part's from its estimate. Block b: the rows of every part's
  ! block b on the join's unknowns (joined_rows), its estimate and its
  ! design the parts' in their order. A column: written into each
  ! part's state through the map of its unknowns. The right side of an
  ! expansion: each part's at its added rows, summed into the join's
  ! rows. The right side of the adjoint: each part's at every one of
  ! its unknowns, summed into the join's unknown. The multipliers of a
  ! part: the join's at its added rows, zero at the others. All of it
  ! follows from the Lagrangian of the join,
  !
  !      L_J = sum_p sum_{i added} lambda_J(joined_p(i)) r_p(i),
  !      x_p = x_J(joined_p),    lambda_p(i) = lambda_J(joined_p(i))
  !                                            where added_p(i), else 0
  !===================================================================!

  recursive subroutine joined_begun(this, estimates, state)

    class(discretization)          , intent(in)  :: this
    type(discrete_field)           , intent(in)  :: estimates(:)
    class(march_state), allocatable, intent(out) :: state

    type(joined_state), allocatable :: march
    class(march_state), allocatable :: one
    integer                         :: p

    if (size(estimates) /= size(this % parts)) then
       error stop 'operation_lagrangian: a join reads one estimate on the manifold of each of its parts'
    end if
    do p = 1, size(estimates)
       if (allocated(estimates(p) % node_value)) error stop 'operation_lagrangian: a join begins its parts &
            &from their estimates'' values at the points alone, not from values at their nodes'
    end do
    allocate(march)
    allocate(march % part(size(this % parts)), march % block(size(this % parts)))
    do p = 1, size(this % parts)
       call this % parts(p) % begun(estimates(p:p), one)
       select type (one)
       type is (chain_state)
          march % part(p) = one
       class default
          error stop 'operation_lagrangian: the part of a join marches on a chain of its own'
       end select
    end do
    call move_alloc(march, state)

  end subroutine joined_begun

  recursive subroutine joined_block_system(this, b, state, reversed, blk)

    class(discretization)     , intent(in)    :: this
    integer                   , intent(in)    :: b
    class(march_state)        , intent(inout) :: state
    logical                   , intent(in)    :: reversed
    type(chain_block)         , intent(out)   :: blk

    type(typed_field_domain)             :: designs
    real(dp)               , allocatable :: nu(:)
    integer                              :: p, unknowns, width

    select type (state)
    type is (joined_state)
       allocate(nu(0))
       do p = 1, size(this % parts)
          call this % parts(p) % block_system(b, state % part(p), reversed, state % block(p))
          select type (part => this % parts(p))
          class is (discretization)
             associate (rows => state % block(p) % rows)
               nu = [nu, design_at_points(part % points % expansion % values(), rows % designs, size(rows % at))]
             end associate
          end select
       end do
       call this % joined_maps(state % block, state % maps, unknowns, width)
       blk % rows   = joined_rows(state % block % rows, state % maps, unknowns, width)
       designs      = blk % rows % design_fields()
       blk % design = designs % design(nu)
       ! the map of each part's unknowns into the join's, read as pairs
       if (.not. allocated(state % unknowns_joined)) allocate(state % unknowns_joined(size(this % parts)))
       do p = 1, size(this % parts)
          state % unknowns_joined(p) = many_to_one(of=state % maps(p) % joined, from=size(state % maps(p) % joined), &
               & to=unknowns)
       end do
       ! the estimate of each unknown, that of the part whose own it is
       allocate(blk % q(unknowns), source=0.0_dp)
       do p = 1, size(this % parts)
          blk % q = blk % q + state % unknowns_joined(p) % average(state % block(p) % q, &
               & merge(1.0_dp, 0.0_dp, state % maps(p) % own))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_block_system

  !===================================================================!
  ! Returns the maps of the unknowns of the parts' rows of a block into
  ! the join's, each row added. The join's unknowns are numbered moment
  ! by moment: at each moment of the block, each part's own unknowns of
  ! that moment after those of the parts before it, so that the
  ! unknowns of one moment are contiguous, width of them where every
  ! moment has as many, and width zero otherwise (moment_width).
  ! A pullback, the unknown of another part read on the part's
  ! manifold, is that unknown at the first point of each moment,
  ! component by component and at every order along time, and its row
  ! there is added into the unknown's row where both are rows of the
  ! laws; at the other points, and in the other coefficients of the
  ! basis, it is the part's own, tied by the part's rows to the first
  ! point. A pullback of a field of space is that unknown at the other
  ! part's points on the face it is across, at every order along time,
  ! and its rows there, its law's and those a condition prescribes,
  ! each tested against the basis, are added into the unknown's rows,
  ! each part's by its share of the point's measure (part_map), where
  ! neither part fixes the row's value: the field continuous across the
  ! face, and its flux balanced there.
  !
  !      x_p(i)             = x_J(joined(i))
  !      r_J(joined(i))    += w(i) r_p(i)     where added(i)
  !
  ! Invalid input: parts whose blocks are of different counts of
  ! moments, or whose unknowns are not stored moment by moment; a row
  ! at a point a face shares that one part fixes or prescribes and the
  ! other does not.
  !===================================================================!

  subroutine joined_maps(this, blocks, maps, unknowns, width)

    class(discretization)      , intent(in)  :: this
    type(chain_block)          , intent(in)  :: blocks(:)
    type(part_map), allocatable, intent(out) :: maps(:)
    integer                    , intent(out) :: unknowns, width

    integer , allocatable :: first(:), owner(:), joined(:), counted(:), here(:), there(:)
    logical , allocatable :: law(:), sharing(:), across(:), fixed(:), prescribed(:)
    real(dp), allocatable :: share(:), total(:)
    integer               :: n, p, q, f, g, m, a, i, j, s, moments, lower, upper

    n = size(blocks)
    allocate(maps(n), first(n + 1), sharing(n))
    first(1) = 0
    do p = 1, n
       first(p + 1) = first(p) + size(blocks(p) % q)
    end do
    ! the slot of the unknown each pullback is, the parts' slots one
    ! after another; zero for a part's own unknown. Across a face, the
    ! slot's share of its point, the point's measure in its own part
    allocate(owner(first(n + 1)), source=0)
    allocate(across(first(n + 1)), source=.false.)
    allocate(share(first(n + 1)), source=0.0_dp)
    sharing = .false.
    select type (parts => this % parts)
    type is (discrete_lagrangian)
       do p = 1, n
          if (.not. allocated(parts(p) % manifold % pulled_back)) cycle
          do f = 1, parts(p) % manifold % num_unknowns
             if (.not. parts(p) % manifold % pulled_back(f)) cycle
             if (across_face(parts(p) % manifold, f)) then
                call this % neighbour_of(p, f, q, g)
                call parts(p) % points_shared(f, parts(q), here, there)
                do m = 1, size(blocks(p) % rows % at) / blocks(p) % num_cells
                   do j = 1, size(here)
                      do a = 0, parts(p) % rule % degree_of_field(f)
                         s = first(p) + blocks(p) % tuple_at(m, here(j)) + parts(p) % rule % offset_of_field(f) + a + 1
                         owner(s) = first(q) + blocks(q) % tuple_at(m, there(j)) + parts(q) % rule % offset_of_field(g) &
                              & + a + 1
                         across(s)       = .true.
                         share(s)        = parts(p) % points % volume(here(j))
                         share(owner(s)) = parts(q) % points % volume(there(j))
                      end do
                   end do
                end do
                cycle
             end if
             call this % declaration_of(p, f, q, g)
             do m = 1, size(blocks(p) % rows % at) / blocks(p) % num_cells
                do a = 0, parts(p) % rule % degree_of_field(f)
                   owner(first(p) + blocks(p) % tuple_at(m, 1) + parts(p) % rule % offset_of_field(f) + a + 1) = &
                        & first(q) + blocks(q) % tuple_at(m, 1) + parts(q) % rule % offset_of_field(g) + a + 1
                end do
             end do
             sharing(p) = .true.
             sharing(q) = .true.
          end do
       end do
    end select
    ! the rows of the laws of the parts that share an unknown
    allocate(law(first(n + 1)), source=.true.)
    do p = 1, n
       if (sharing(p)) law(first(p) + 1:first(p + 1)) = blocks(p) % rows % law_rows()
    end do
    ! the fixed rows, a value each, and the prescribed rows, a
    ! condition's own tested rows, which every part that meets at a
    ! point of a face states there or none does: a fixed row is the
    ! owner's alone, the value of both, and a prescribed row, as the
    ! law's, the sum of the parts' tested rows by their shares
    allocate(fixed(first(n + 1)), prescribed(first(n + 1)), source=.false.)
    do p = 1, n
       fixed(first(p) + blocks(p) % rows % fixed_unknowns()) = .true.
       prescribed(first(p) + 1:first(p + 1)) = blocks(p) % rows % fixed_indicator()
    end do
    prescribed = prescribed .and. .not. fixed
    do s = 1, first(n + 1)
       if (.not. across(s)) cycle
       if ((fixed(s) .neqv. fixed(owner(s))) .or. (prescribed(s) .neqv. prescribed(owner(s)))) then
          error stop 'operation_lagrangian: a row at a point of a face two parts share is fixed or prescribed by &
               &both parts or by neither'
       end if
    end do
    ! the measure of each point a face shares, the shares of the parts
    ! that add their rows there
    total = share
    do s = 1, first(n + 1)
       if (across(s) .and. .not. fixed(s)) total(owner(s)) = total(owner(s)) + share(s)
    end do
    ! the join's unknowns, moment by moment and, at each moment, the
    ! parts' own in order; the slots of a part's moment m lie after the
    ! offset of its tuple at the first cell and up to that of moment
    ! m + 1, the last moment up to the last slot
    moments = size(blocks(1) % rows % at) / blocks(1) % num_cells
    allocate(joined(first(n + 1)), counted(moments), source=0)
    unknowns = 0
    do m = 1, moments
       do p = 1, n
          if (size(blocks(p) % rows % at) / blocks(p) % num_cells /= moments) then
             error stop 'operation_lagrangian: the parts of a join share the moments of each block'
          end if
          lower = 0
          if (m > 1) lower = blocks(p) % tuple_at(m, 1)
          upper = size(blocks(p) % q)
          if (m < moments) upper = blocks(p) % tuple_at(m + 1, 1)
          if (upper < lower) error stop 'operation_lagrangian: a part of a join stores its unknowns moment by moment'
          do s = first(p) + lower + 1, first(p) + upper
             if (owner(s) > 0) cycle
             unknowns   = unknowns + 1
             joined(s)  = unknowns
             counted(m) = counted(m) + 1
          end do
       end do
    end do
    if (any(joined == 0 .and. owner == 0)) then
       error stop 'operation_lagrangian: a part of a join stores its unknowns moment by moment'
    end if
    width = 0
    if (moments > 0) then
       if (all(counted == counted(1))) width = counted(1)
    end if
    do p = 1, n
       allocate(maps(p) % joined(first(p + 1) - first(p)), maps(p) % added(first(p + 1) - first(p)), &
            & maps(p) % own(first(p + 1) - first(p)))
       allocate(maps(p) % weight(first(p + 1) - first(p)), source=1.0_dp)
       do i = 1, first(p + 1) - first(p)
          s = first(p) + i
          maps(p) % own(i) = owner(s) == 0
          if (owner(s) == 0) then
             maps(p) % joined(i) = joined(s)
             maps(p) % added(i)  = .true.
             if (share(s) > 0.0_dp) maps(p) % weight(i) = share(s) / total(s)
          else if (across(s)) then
             maps(p) % joined(i) = joined(owner(s))
             maps(p) % added(i)  = .not. fixed(s)
             if (.not. fixed(s)) maps(p) % weight(i) = share(s) / total(owner(s))
          else
             maps(p) % joined(i) = joined(owner(s))
             maps(p) % added(i)  = law(s) .and. law(owner(s))
          end if
       end do
    end do

  end subroutine joined_maps

  !===================================================================!
  ! Returns the part q of a join and its unknown g which the pullback f
  ! of the part p pulls back: the unknown of q of f's declaration that
  ! is no pullback, at f's place among the components of that
  ! declaration.
  ! Invalid input: a pullback of an unknown which no other part
  ! declares, of another count of components than the unknown's, or
  ! read at an order along time which the unknown does not store.
  !===================================================================!

  subroutine declaration_of(this, p, f, q, g)

    class(discretization)     , intent(in)  :: this
    integer                   , intent(in)  :: p, f
    integer                   , intent(out) :: q, g

    integer :: k, first_p, count_p, first_q, count_q

    select type (parts => this % parts)
    type is (discrete_lagrangian)
       associate (mp => parts(p) % manifold)
         first_p = 0
         count_p = 0
         do k = 1, mp % num_unknowns
            if (.not. mp % unknown_token(k) % matches(mp % unknown_token(f))) cycle
            if (first_p == 0) first_p = k
            count_p = count_p + 1
         end do
         do q = 1, size(parts)
            if (q == p .or. .not. allocated(parts(q) % manifold % pulled_back)) cycle
            first_q = 0
            count_q = 0
            do k = 1, parts(q) % manifold % num_unknowns
               if (parts(q) % manifold % pulled_back(k)) cycle
               if (.not. parts(q) % manifold % unknown_token(k) % matches(mp % unknown_token(f))) cycle
               if (first_q == 0) first_q = k
               count_q = count_q + 1
            end do
            if (first_q == 0) cycle
            if (count_q /= count_p) then
               error stop 'operation_lagrangian: a pullback has the components of the unknown it pulls back'
            end if
            g = first_q + f - first_p
            if (parts(p) % rule % degree_of_field(f) > parts(q) % rule % degree_of_field(g)) then
               error stop 'operation_lagrangian: a pullback is read at the orders along time which the unknown it &
                    &pulls back stores'
            end if
            return
         end do
       end associate
    end select
    error stop 'operation_lagrangian: a pullback is of an unknown which another part of the join declares'

  end subroutine declaration_of

  !===================================================================!
  ! Returns the part q of a join that the pullback f of part p, a field
  ! of space, meets across its face, and the place g in q of the
  ! unknown of the same declaration: the part that has such an unknown,
  ! its own or a pullback itself, and a point at each point of the
  ! face, so that each cut of a partition joins the two parts it
  ! divides.
  ! Invalid input: a pullback of another count of components than the
  ! unknown's, read at an order along time that q does not store, or a
  ! face that no other part meets.
  !===================================================================!

  subroutine neighbour_of(this, p, f, q, g)

    class(discretization), intent(in)  :: this
    integer              , intent(in)  :: p, f
    integer              , intent(out) :: q, g

    integer, allocatable :: here(:), there(:)
    logical, allocatable :: same_p(:), same_q(:)
    logical              :: met
    integer              :: k

    select type (parts => this % parts)
    type is (discrete_lagrangian)
       associate (mp => parts(p) % manifold)
         same_p = [(mp % unknown_token(k) % matches(mp % unknown_token(f)), k = 1, mp % num_unknowns)]
         do q = 1, size(parts)
            if (q == p) cycle
            associate (mq => parts(q) % manifold)
              same_q = [(mq % unknown_token(k) % matches(mp % unknown_token(f)), k = 1, mq % num_unknowns)]
            end associate
            if (.not. any(same_q)) cycle
            call parts(p) % points_shared(f, parts(q), here, there, met)
            if (.not. met) cycle
            if (count(same_q) /= count(same_p)) then
               error stop 'operation_lagrangian: a pullback has the components of the unknown it pulls back'
            end if
            g = findloc(same_q, .true., 1) + f - findloc(same_p, .true., 1)
            if (parts(p) % rule % degree_of_field(f) > parts(q) % rule % degree_of_field(g)) then
               error stop 'operation_lagrangian: a pullback is read at the orders along time which the unknown it &
                    &pulls back stores'
            end if
            return
         end do
       end associate
    end select
    error stop 'operation_lagrangian: a pullback across a face meets another part of the join at each point of &
         &the face'

  end subroutine neighbour_of

  recursive subroutine joined_written(this, x, column, state)

    class(discretization)     , intent(in)    :: this
    real(dp)                  , intent(in)    :: x(:)
    integer                   , intent(in)    :: column
    class(march_state)        , intent(inout) :: state

    real(dp), allocatable :: x_p(:)
    integer               :: p

    select type (state)
    type is (joined_state)
       do p = 1, size(this % parts)
          x_p = state % unknowns_joined(p) % copy(x)
          ! the part's rows at the solution, which its right sides read
          if (column == 0) state % block(p) % q = x_p
          call this % parts(p) % written(state % block(p), x_p, column, state % part(p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_written

  recursive subroutine joined_expansion_side(this, blk, d, m, state, rhs)

    class(discretization)     , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: d, m
    class(march_state)        , intent(inout) :: state
    real(dp), allocatable     , intent(out)   :: rhs(:)

    real(dp), allocatable :: side(:)
    integer               :: p

    select type (state)
    type is (joined_state)
       allocate(rhs(size(blk % q)), source=0.0_dp)
       do p = 1, size(this % parts)
          call this % parts(p) % expansion_right_side(state % block(p), d, m, state % part(p), side)
          rhs = rhs + state % unknowns_joined(p) % average(side, &
               & merge(state % maps(p) % weight, 0.0_dp, state % maps(p) % added))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_expansion_side

  recursive subroutine joined_solved(this, state, solutions)

    class(discretization)     , intent(in)    :: this
    class(march_state)        , intent(inout) :: state
    type(discrete_field)      , intent(out)   :: solutions(:)

    integer :: p

    if (size(solutions) /= size(this % parts)) then
       error stop 'operation_lagrangian: a join forms one solution on the manifold of each of its parts'
    end if
    select type (state)
    type is (joined_state)
       do p = 1, size(this % parts)
          call this % parts(p) % march_solution(state % part(p), solutions(p:p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_solved

  recursive subroutine joined_adjoint_begun(this, solutions, state)

    class(discretization)     , intent(in)    :: this
    type(discrete_field)      , intent(in)    :: solutions(:)
    class(march_state)        , intent(inout) :: state

    integer :: p

    if (size(solutions) /= size(this % parts)) then
       error stop 'operation_lagrangian: a join reads one solution on the manifold of each of its parts'
    end if
    select type (state)
    type is (joined_state)
       call this % shares_of_unions(solutions, state)
       do p = 1, size(this % parts)
          call this % parts(p) % adjoint_begun(solutions(p:p), state % part(p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_adjoint_begun

  !===================================================================!
  ! Sets the share of each piece of a union, of integrals or of smooth
  ! maxima, over the parts of a join (united) in the state of its part: the pieces are
  ! the parts' objectives and the functionals their inequalities state
  ! that share one declaration, each evaluated on the solution of its
  ! part, and their union's differential is the sum of the pieces'
  ! differentials, each times its share (union_shares). A functional of
  ! no union is its part's own, its share one.
  !
  !      L_J = U(J_1, ..., J_P) + sum_p lambda_p r_p,
  !      dL_J/dx_p = pi_p dJ_p/dx_p + lambda_p dr_p/dx_p
  !===================================================================!

  subroutine shares_of_unions(this, solutions, state)

    class(discretization), intent(in)    :: this
    type(discrete_field) , intent(in)    :: solutions(:)
    type(joined_state)   , intent(inout) :: state

    type(continuous_field), allocatable :: pieces(:)
    integer               , allocatable :: owner(:), place(:), counted(:), union_of(:), members(:)
    real(dp)              , allocatable :: value(:,:), union(:), share(:,:)
    type(discrete_field)                :: piece
    type(many_to_one)                   :: by_union
    integer                             :: n, i, k, u, ncol

    ! the pieces, each with its part and its place there: zero for the
    ! objective, m for the m-th inequality; counted, each part's
    ! inequalities
    allocate(counted(size(this % parts)), source=0)
    call pieces_listed(n)
    if (n == 0) return
    allocate(pieces(n), owner(n), place(n), union_of(n))
    call pieces_listed(n, pieces, owner, place)
    ! the union of each piece, the first piece of its declaration
    do i = 1, n
       union_of(i) = i
       do k = 1, i - 1
          if (pieces(k) % declaration % matches(pieces(i) % declaration)) then
             union_of(i) = union_of(k)
             exit
          end if
       end do
    end do
    by_union = many_to_one(of=union_of, from=n, to=n)
    do u = 1, n
       if (union_of(u) /= u) cycle
       ! the union's pieces, its fibre, on the solutions of their parts
       members = by_union % preimage(u)
       do k = 1, size(members)
          piece = pieces(members(k)) % at(solutions(owner(members(k))))
          if (k == 1) then
             ncol = size(piece % value, 2)
             if (allocated(value)) deallocate(value)
             allocate(value(size(members), ncol))
          end if
          value(k, :) = piece % value(1, :)
       end do
       call union_shares(pieces(u) % weight, value, union, share)
       do k = 1, size(members)
          i = members(k)
          associate (own => state % part(owner(i)))
            if (place(i) == 0) then
               own % objective_share = share(k, :)
            else
               if (.not. allocated(own % functional_share)) then
                  ! a functional of no union: its share one, and zero
                  ! along the expansion
                  allocate(own % functional_share(ncol, counted(owner(i))), source=0.0_dp)
                  own % functional_share(1, :) = 1.0_dp
               end if
               own % functional_share(:, place(i)) = share(k, :)
            end if
          end associate
       end do
    end do

  contains

    ! the count of the pieces and, where arrays of that count are given,
    ! the pieces with their parts and places
    subroutine pieces_listed(n, pieces, owner, place)
      integer               , intent(out)             :: n
      type(continuous_field), intent(inout), optional :: pieces(:)
      integer               , intent(inout), optional :: owner(:), place(:)
      integer :: p, j, i, m
      n = 0
      do p = 1, size(this % parts)
         select type (one => this % parts(p))
         class is (discretization)
            if (allocated(one % objective)) then
               if (one % objective % declaration % declared()) then
                  n = n + 1
                  if (present(pieces)) then
                     pieces(n) = one % objective
                     owner(n)  = p
                     place(n)  = 0
                  end if
               end if
            end if
            m = 0
            do j = 1, size(one % condition)
               if (.not. one % condition(j) % constrains_design()) cycle
               do i = 1, size(one % condition(j) % equation)
                  m = m + 1
                  if (.not. one % condition(j) % equation(i) % declaration % declared()) cycle
                  n = n + 1
                  if (present(pieces)) then
                     pieces(n) = one % condition(j) % equation(i)
                     owner(n)  = p
                     place(n)  = m
                  end if
               end do
            end do
            counted(p) = m
         end select
      end do
    end subroutine pieces_listed

  end subroutine shares_of_unions

  recursive subroutine joined_adjoint_side(this, blk, o, d, state, rhs)

    class(discretization)     , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    class(march_state)        , intent(inout) :: state
    real(dp), allocatable     , intent(out)   :: rhs(:)

    real(dp), allocatable :: side(:)
    integer               :: p

    select type (state)
    type is (joined_state)
       allocate(rhs(size(blk % q)), source=0.0_dp)
       do p = 1, size(this % parts)
          call this % parts(p) % adjoint_right_side(state % block(p), o, d, state % part(p), side)
          rhs = rhs + state % unknowns_joined(p) % sum(side)
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_adjoint_side

  recursive subroutine joined_adjoint_received(this, o, d, x, state)

    class(discretization)     , intent(in)    :: this
    integer                   , intent(in)    :: o, d
    real(dp)                  , intent(in)    :: x(:)
    class(march_state)        , intent(inout) :: state

    real(dp), allocatable :: x_p(:)
    integer               :: p

    select type (state)
    type is (joined_state)
       do p = 1, size(this % parts)
          x_p = state % unknowns_joined(p) % split(x, &
               & merge(state % maps(p) % weight, 0.0_dp, state % maps(p) % added))
          call this % parts(p) % adjoint_received(state % block(p), o, d, x_p, state % part(p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_adjoint_received

  recursive subroutine joined_adjoint_placed(this, state)

    class(discretization)     , intent(in)    :: this
    class(march_state)        , intent(inout) :: state

    integer :: p

    select type (state)
    type is (joined_state)
       do p = 1, size(this % parts)
          call this % parts(p) % adjoint_placed(state % block(p), state % part(p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_adjoint_placed

  recursive subroutine joined_adjoint_solution(this, state, solutions)

    class(discretization)     , intent(in)    :: this
    class(march_state)        , intent(inout) :: state
    type(discrete_field)      , intent(inout) :: solutions(:)

    integer :: p

    if (size(solutions) /= size(this % parts)) then
       error stop 'operation_lagrangian: a join completes one solution on the manifold of each of its parts'
    end if
    select type (state)
    type is (joined_state)
       do p = 1, size(this % parts)
          call this % parts(p) % adjoint_solution(state % part(p), solutions(p:p))
       end do
    class default
       error stop 'operation_lagrangian: the state of the march of a join is the join''s'
    end select

  end subroutine joined_adjoint_solution

  !===================================================================!
  ! Returns the columns of a solution: one per unknown and, with the
  ! equations paired, one per multiplier of every equality of L_h
  ! returned by the reverse sweep (each equation's under the name its
  ! term declared, each paired condition's under its multiplier's name
  ! at the points of its part, the pin's), with a jet of nrow rows of
  ! the state and one row per multiplier, in every column of the
  ! expansion.
  !
  !      columns   1 .. nf    nf + 1 .. 2 nf   conditions'  laws'  pin
  !                unknowns   equations'       as stated
  !
  !      jet rows   1 .. nrow, the state | nrow + 1 .. nrow + nm, the
  !                                        multipliers
  !===================================================================!

  subroutine solution_columns(this, nrow, value, names, jet, slot, nm)

    class(discretization)         , intent(in)  :: this
    integer                       , intent(in)  :: nrow
    real(dp), allocatable         , intent(out) :: value(:,:), jet(:,:,:)
    character(len=32), allocatable, intent(out) :: names(:)
    integer , allocatable         , intent(out) :: slot(:)
    integer                       , intent(out) :: nm

    integer :: nf, npts, nc, j, f

    nf   = this % manifold % num_unknowns
    npts = this % points % num_points()
    nc   = 0
    if (this % with_adjoint) then
       do j = 1, size(this % condition)
          associate (term => this % condition(j))
            if (term % paired .and. (term % manifold % is_time_face() .or. term % manifold % is_time_factor() &
                 & .or. term % manifold % is_space_face() .or. term % manifold % is_design_factor())) &
                 & nc = nc + size(term % equation)
          end associate
       end do
    end if
    ! the multiplier columns: the equations', then the conditions', then
    ! the pin's
    nm = merge(nf + nc + this % num_represented(), 0, this % with_adjoint)
    if (this % with_adjoint .and. allocated(this % instant_multiplier)) nm = nm + 1
    allocate(value(npts, nf + nm), source=0.0_dp)
    allocate(names(size(value, 2)), jet(nrow + nm, npts, this % points % expansion % num_columns()))
    allocate(slot(size(value, 2)), source=0)
    jet = 0.0_dp
    names(1:nf) = this % manifold % unknown_name(1:nf)
    do f = 1, nf
       slot(f) = this % rule % offset_of_field(f) + 1
    end do

  end subroutine solution_columns

  !===================================================================!
  ! Places every multiplier, in every column of the expansion, as a
  ! component with a row of the jet of its own after the nrow rows of
  ! the state, in the order of the columns (solution_columns). Each is
  ! read back by the manifold of its law: its rows, at(k, c) at
  ! instant k and cell c, then placed at the point (k, c).
  !
  !      the law on              at(k, c)
  !      the whole manifold      its row at instant k and cell c: the
  !                              equations' and the representation
  !                              laws'
  !      the time factor or a    its row at instant k, at every cell
  !      face of the region
  !      a face of time          its row at cell c at the face's
  !                              instant, zero at the others
  !      the design factor       its one value, at every point; an
  !                              inequality's the design iteration's
  !      the instants, the pin   -dJ_h/dt_k at every cell
  !
  ! The reverse sweep returns the work of each row, mu = m lambda, the
  ! field lambda of the law times the measure m of its manifold at the
  ! row (row_measure); placed, a multiplier is the field, mu over m,
  ! the pairing the quadrature of the integral over the law's manifold:
  !
  !      lambda * r  =  m_1 lambda_1 R_1 + m_2 lambda_2 R_2 + ...
  !
  ! A representation law's rows along its own coordinate are relations
  ! over a step of the family or a segment of the open line, its work
  ! there already the integral over it: along that coordinate its
  ! multiplier is not divided. The multipliers of the design factor
  ! and of the pin are derivatives in a coordinate, -dJ/dnu and
  ! -dJ_h/dt_k, of no measure.
  !===================================================================!

  !===================================================================!
  ! Returns the solution of a join of the parts of a partition on the
  ! whole image on, assembled from its parts' solutions. A field of the
  ! points, an unknown or the multiplier of a law, at each point of the
  ! whole is that of the first part with a point at its position, the
  ! parts agreeing at a cut, where each part's multiplier is its share
  ! of the joined row's over its share of the point's measure. The
  ! multiplier of a condition on a factor, the design, the time factor
  ! or a face of the region, which each point of a part states at its
  ! instant, is the sum over the parts that state it of their values at
  ! the instant, each part's the share of the factor's stationarity it
  ! balances, kappa = sum over p of kappa_p. The quadrature nodes are
  ! every part's, each part's weights over its own share of the points,
  ! so that a functional sums over them as over the whole's; and the
  ! support is at the design the parts reached.
  !
  !      u(x)       = u_p(x)              the first part p at x
  !      kappa(t)   = sum over p of kappa_p(t)
  !
  ! Invalid input: a point of the whole at no point of a part; a part
  ! that does not state a field of the points at a point it has; parts
  ! whose jets differ in their layout.
  !===================================================================!

  function joined_solution(this, solutions, on) result(whole)

    class(discretization)  , intent(in) :: this
    type(discrete_field)   , intent(in) :: solutions(:)
    class(discrete_support), intent(in) :: on
    type(discrete_field)                :: whole

    character(len=32), allocatable :: names(:), on_factor(:)
    integer          , allocatable :: part_at(:), point_at(:), at(:), slot(:)
    real(dp)         , allocatable :: value(:,:), jet(:,:,:)
    integer                        :: np, nf, nrow, p, q, j, k, g, c, here, row

    ! the unknowns, the manifold's in its order on every part, and the
    ! multipliers of the conditions on a factor
    nf = 0
    allocate(on_factor(0))
    do p = 1, size(this % parts)
       select type (part => this % parts(p))
       class is (discretization)
          nf = part % manifold % num_unknowns
          do j = 1, size(part % condition)
             associate (term => part % condition(j))
               if (.not. term % paired) cycle
               if (term % manifold % is_design_factor() .or. term % manifold % is_time_factor() .or. &
                    & term % manifold % is_space_face()) then
                  on_factor = [character(len=32) :: on_factor, term % multiplier % name]
               end if
             end associate
          end do
       end select
    end do
    ! the names: the unknowns', then each part's multipliers, a name of
    ! several components as many times as the part that states it most
    names = solutions(1) % name
    do p = 2, size(solutions)
       do j = nf + 1, size(solutions(p) % name)
          if (column_of(names, solutions(p) % name(j), occurrence(solutions(p) % name, j)) == 0) then
             names = [names, solutions(p) % name(j)]
          end if
       end do
    end do
    ! the part and its point at each point of the whole
    np = on % num_points()
    allocate(part_at(np), point_at(np), source=0)
    do p = 1, size(solutions)
       at = points_matched(solutions(p) % on, on)
       where (part_at == 0 .and. at > 0)
          point_at = at
          part_at  = p
       end where
    end do
    if (any(part_at == 0)) then
       error stop 'operation_lagrangian: each point of the whole of a partition lies at a point of a part'
    end if
    ! the rows of the unknowns' jets, every part's the first's
    nrow = size(solutions(1) % jet, 1) - (size(solutions(1) % name) - nf)
    do p = 2, size(solutions)
       if (size(solutions(p) % jet, 1) - (size(solutions(p) % name) - nf) /= nrow .or. &
            & size(solutions(p) % jet, 3) /= size(solutions(1) % jet, 3)) then
          error stop 'operation_lagrangian: the parts of a partition form their jets in one layout'
       end if
    end do
    allocate(value(np, size(names)), source=0.0_dp)
    allocate(jet(nrow + size(names) - nf, np, size(solutions(1) % jet, 3)), source=0.0_dp)
    allocate(slot(size(names)))
    slot(1:nf) = solutions(1) % slot(1:nf)
    do j = 1, np
       value(j, 1:nf)      = solutions(part_at(j)) % value(point_at(j), 1:nf)
       jet(1:nrow, j, :)   = solutions(part_at(j)) % jet(1:nrow, point_at(j), :)
    end do
    do g = nf + 1, size(names)
       row     = nrow + g - nf
       slot(g) = row
       if (any(on_factor == names(g))) then
          ! the sum of the parts' shares at the point's instant
          do q = 1, size(solutions)
             c = column_of(solutions(q) % name, names(g), occurrence(names, g))
             if (c == 0) cycle
             do j = 1, np
                k    = instant_at(on, j)
                here = point_at_instant(solutions(q) % on, k)
                value(j, g)    = value(j, g) + solutions(q) % value(here, c)
                jet(row, j, :) = jet(row, j, :) + solutions(q) % jet(solutions(q) % slot(c), here, :)
             end do
          end do
       else
          do j = 1, np
             c = column_of(solutions(part_at(j)) % name, names(g), occurrence(names, g))
             if (c == 0) then
                error stop 'operation_lagrangian: a part of a partition states each field of the points at its points'
             end if
             value(j, g)    = solutions(part_at(j)) % value(point_at(j), c)
             jet(row, j, :) = solutions(part_at(j)) % jet(solutions(part_at(j)) % slot(c), point_at(j), :)
          end do
       end if
    end do
    whole = discrete_field(on, value, names)
    whole % on % expansion = solutions(1) % on % expansion
    whole % jet  = jet
    whole % slot = slot
    if (allocated(solutions(1) % rule)) whole % rule = solutions(1) % rule
    call nodes_joined(solutions, whole)

  contains

    !-----------------------------------------------------------------!
    ! Returns the count of the names(1:j) that are names(j)
    !-----------------------------------------------------------------!

    pure integer function occurrence(list, j)
      character(len=32), intent(in) :: list(:)
      integer          , intent(in) :: j
      occurrence = count(list(1:j) == list(j))
    end function occurrence

    !-----------------------------------------------------------------!
    ! Returns the column of the m-th occurrence of a name, zero where
    ! it has fewer
    !-----------------------------------------------------------------!

    pure integer function column_of(list, name, m)
      character(len=32), intent(in) :: list(:)
      character(len=*) , intent(in) :: name
      integer          , intent(in) :: m
      integer                       :: i, found
      column_of  = 0
      found = 0
      do i = 1, size(list)
         if (list(i) /= name) cycle
         found = found + 1
         if (found == m) then
            column_of = i
            return
         end if
      end do
    end function column_of

    !-----------------------------------------------------------------!
    ! Returns the instant of a point of an image, and the first point of
    ! an image at an instant
    !-----------------------------------------------------------------!

    integer function instant_at(support, j)
      class(discrete_support), intent(in) :: support
      integer                , intent(in) :: j
      instant_at = 0
      select type (support)
      type is (discrete_manifold)
         instant_at = support % instant_of(j)
      end select
    end function instant_at

    integer function point_at_instant(support, k)
      class(discrete_support), intent(in) :: support
      integer                , intent(in) :: k
      point_at_instant = 0
      select type (support)
      type is (discrete_manifold)
         point_at_instant = support % point_of(k, 1)
      end select
    end function point_at_instant

  end function joined_solution

  !===================================================================!
  ! Sets the quadrature nodes of a solution on the whole of a partition
  ! to every part's, in the order of the parts, so that a functional
  ! sums over the parts' nodes; the layout of the nodes' jets and
  ! whether they are divided among the images the first part's. Parts
  ! that retained their stages over checkpoints store the values of
  ! their objectives, which sum to the whole's, J = sum over p of J_p.
  ! Invalid input: nodes whose weights depend on pinned instants; parts
  ! of which some store nodes, or the value of the objective, and some
  ! do not, or whose nodes' jets differ in their layout.
  !===================================================================!

  subroutine nodes_joined(solutions, whole)

    type(discrete_field), intent(in)    :: solutions(:)
    type(discrete_field), intent(inout) :: whole

    logical, allocatable :: stored(:), valued(:)
    integer              :: p, n, first, group

    if (any([(allocated(solutions(p) % node_instant), p = 1, size(solutions))])) then
       error stop 'operation_lagrangian: a partition is solved at instants no pin moves'
    end if
    stored = [(allocated(solutions(p) % node_weight), p = 1, size(solutions))]
    valued = [(allocated(solutions(p) % objective_value), p = 1, size(solutions))]
    if ((any(stored) .and. .not. all(stored)) .or. (any(valued) .and. .not. all(valued))) then
       error stop 'operation_lagrangian: the parts of a partition store their nodes, or the values of their &
            &objectives, alike'
    end if
    if (all(valued)) then
       whole % objective_value   = sum(reshape([(solutions(p) % objective_value, p = 1, size(solutions))], &
            & [size(solutions(1) % objective_value), size(solutions)]), dim=2)
       whole % objective_formula = solutions(1) % objective_formula
    end if
    if (.not. all(stored)) return
    do p = 2, size(solutions)
       if (any(shape(solutions(p) % node_jet) /= shape(solutions(1) % node_jet) .and. [.true., .false., .true.])) then
          error stop 'operation_lagrangian: the parts of a partition form their nodes'' jets in one layout'
       end if
    end do
    n = sum([(size(solutions(p) % node_weight), p = 1, size(solutions))])
    associate (one => solutions(1))
      allocate(whole % node_jet(size(one % node_jet, 1), n, size(one % node_jet, 3)))
      allocate(whole % node_position(size(one % node_position, 1), n))
      allocate(whole % node_weight(n), whole % node_face_weight(n), whole % node_image(n))
      if (allocated(one % node_weight_derivative)) then
         allocate(whole % node_weight_derivative(n, size(one % node_weight_derivative, 2)))
      end if
      if (allocated(one % node_weight_rate)) then
         allocate(whole % node_weight_rate(n, size(one % node_weight_rate, 2)))
         allocate(whole % node_position_rate(size(one % node_position_rate, 1), n, size(one % node_position_rate, 3)))
      end if
      if (allocated(one % node_rule)) whole % node_rule = one % node_rule
      whole % nodes_divided = one % nodes_divided
      whole % over_images   = one % over_images
    end associate
    first = 0
    do p = 1, size(solutions)
       associate (part => solutions(p), at => first + 1)
         n = size(part % node_weight)
         whole % node_jet(:, at:first + n, :)    = part % node_jet
         whole % node_position(:, at:first + n)  = part % node_position
         whole % node_weight(at:first + n)       = part % node_weight
         whole % node_face_weight(at:first + n)  = part % node_face_weight
         whole % node_image(at:first + n)        = part % node_image
         if (allocated(whole % node_weight_derivative)) then
            whole % node_weight_derivative(at:first + n, :) = part % node_weight_derivative
         end if
         if (allocated(whole % node_weight_rate)) then
            whole % node_weight_rate(at:first + n, :)        = part % node_weight_rate
            whole % node_position_rate(:, at:first + n, :)   = part % node_position_rate
         end if
       end associate
       first = first + n
    end do
    ! the steps' shares, of every part that keeps them: their nodes
    ! after the parts' before, their groups after theirs
    if (all([(allocated(solutions(p) % step_node), p = 1, size(solutions))])) then
       allocate(whole % step_node(0), whole % step_group(0), whole % step_measure(0), whole % step_from(0), &
            & whole % step_to(0), whole % step_volume(0), whole % step_staged(0))
       first = 0
       group = 0
       do p = 1, size(solutions)
          associate (part => solutions(p))
            whole % step_node    = [whole % step_node, part % step_node + first]
            whole % step_group   = [whole % step_group, part % step_group + group]
            whole % step_measure = [whole % step_measure, part % step_measure]
            whole % step_from    = [whole % step_from, part % step_from]
            whole % step_to      = [whole % step_to, part % step_to]
            whole % step_volume  = [whole % step_volume, part % step_volume]
            whole % step_staged  = [whole % step_staged, part % step_staged]
            first = first + size(part % node_weight)
            group = group + maxval([0, part % step_group])
          end associate
       end do
    end if

  end subroutine nodes_joined

  subroutine multipliers_assembled(this, nrow, adjoint, reaction, gauge, design_multiplier, names, jet, value, slot)

    class(discretization)     , intent(in)    :: this
    integer                   , intent(in)    :: nrow
    real(dp)                  , intent(in)    :: adjoint(:,:,:,0:), reaction(:,:,0:), gauge(:,:,0:)
    real(dp)                  , intent(in)    :: design_multiplier(:,0:)
    character(len=32)         , intent(inout) :: names(:)
    real(dp)                  , intent(inout) :: jet(:,:,:), value(:,:)
    integer                   , intent(inout) :: slot(:)

    real(dp), allocatable :: at(:,:,:), whole(:,:,:), in_time(:,:,:), on_face(:,:,:), unit(:,:,:)
    integer , allocatable :: pin(:)
    integer               :: nf, ninst, ncells, nm, e, g, j, f, k, c, p, col, law(3)

    nf     = this % manifold % num_unknowns
    ninst  = this % points % num_instants()
    ncells = this % points % num_cells()
    nm     = size(value, 2) - nf
    allocate(at(ninst, ncells, 0:ubound(adjoint, 4)))
    ! the measures of the laws' manifolds at each row
    whole   = this % row_measure(.true., .true.)
    in_time = this % row_measure(.true., .false.)
    on_face = this % row_measure(.false., .true.)
    unit    = this % row_measure(.false., .false.)
    col = 0
    ! the equations', on the whole manifold, each under the multiplier
    ! of its own term
    do f = 1, nf
       do k = 1, ninst
          at(k, :, :) = adjoint(f, :, k, :)
       end do
       call placed(this % adjoint_names(f), whole)
    end do
    ! the conditions', each equation its column where it is paired;
    ! g counts the equations on the time factor and the faces of the
    ! region, e those on the faces of time, p the pins, the p-th of the
    ! coordinate pin(p)
    pin = this % pinned_coordinates()
    g = 0
    e = 0
    p = 0
    do j = 1, size(this % condition)
       associate (term => this % condition(j))
         do f = 1, size(term % equation)
            if (term % manifold % is_design_factor()) then
               if (.not. term % constrains_design()) p = p + 1
               if (.not. term % paired) cycle
               at = 0.0_dp
               if (.not. term % constrains_design()) then
                  do k = 1, ninst
                     do c = 1, ncells
                        at(k, c, :) = design_multiplier(pin(p), :)
                     end do
                  end do
               end if
               call placed(term % multiplier % name, unit)
            else if (term % manifold % is_time_factor() .or. term % manifold % is_space_face()) then
               g = g + 1
               if (.not. term % paired) cycle
               do c = 1, ncells
                  at(:, c, :) = gauge(:, g, :)
               end do
               call placed(term % multiplier % name, in_time)
            else if (term % manifold % is_time_face()) then
               e = e + 1
               if (.not. term % paired) cycle
               at = 0.0_dp
               at(this % face_instant(term % manifold % face_value), :, :) = reaction(:, e, :)
               call placed(term % multiplier % name, on_face)
            end if
         end do
       end associate
    end do
    ! the representation laws', on the whole manifold: equation e is
    ! entry nf + e of the adjoint (represented_measure)
    e = 0
    do j = 1, size(this % representation)
       do f = 1, size(this % representation(j) % equation)
          e = e + 1
          do k = 1, ninst
             at(k, :, :) = adjoint(nf + e, :, k, :)
          end do
          law = represented_component(this % representation(j) % equation(f) % graph(1))
          call placed(this % representation(j) % multiplier % name, this % represented_measure(law))
       end do
    end do
    ! the pin's, on the instants
    if (allocated(this % instant_multiplier)) then
       do k = 1, ninst
          do c = 1, ncells
             at(k, c, :) = design_multiplier(size(design_multiplier, 1) - ninst + k, :)
          end do
       end do
       call placed(this % instant_multiplier, unit)
    end if
    do col = 1, nm
       slot(nf + col)     = nrow + col
       value(:, nf + col) = jet(nrow + col, :, 1)
    end do

  contains

    !-----------------------------------------------------------------!
    ! Places at(k, c) over its measure m(k, c) at the point (k, c), as
    ! the next column, under the name of its multiplier: along each
    ! expansion, the derivatives of the quotient by Leibniz's rule,
    !
    !      lambda^(o) = (mu^(o) - C(o, 1) m^(1) lambda^(o-1) - ...
    !                           - C(o, o) m^(o) lambda) / m
    !-----------------------------------------------------------------!

    subroutine placed(name, m)

      character(len=*), intent(in) :: name
      real(dp)        , intent(in) :: m(:,:,0:)

      real(dp) :: q(0:size(m, 3) - 1)
      integer  :: instant, cell, d, o, i

      col = col + 1
      names(nf + col) = name
      associate (expanded => this % points % expansion)
        do instant = 1, ninst
           do cell = 1, ncells
              q(0) = at(instant, cell, 0) / m(instant, cell, 0)
              do d = 1, expanded % num_expansions()
                 do o = 1, expanded % order
                    q(expanded % column(d, o)) = at(instant, cell, expanded % column(d, o))
                    do i = 1, o
                       q(expanded % column(d, o)) = q(expanded % column(d, o)) - binomial(o, i) &
                            & * m(instant, cell, expanded % column(d, i)) * q(expanded % column(d, o - i))
                    end do
                    q(expanded % column(d, o)) = q(expanded % column(d, o)) / m(instant, cell, 0)
                 end do
              end do
              jet(nrow + col, this % points % point_of(instant, cell), :) = q
           end do
        end do
      end associate

    end subroutine placed

    !-----------------------------------------------------------------!
    ! Returns the binomial coefficient C(o, i)
    !-----------------------------------------------------------------!

    pure real(dp) function binomial(o, i)

      integer, intent(in) :: o, i

      integer :: l

      binomial = 1.0_dp
      do l = 1, i
         binomial = binomial * real(o - i + l, dp) / real(l, dp)
      end do

    end function binomial

  end subroutine multipliers_assembled

  !===================================================================!
  ! Returns the solution with its multipliers, the quadrature nodes of
  ! the solution of the state retained
  !===================================================================!

  subroutine solution_completed(this, value, names, jet, slot, solution)

    class(discretization)     , intent(in)    :: this
    real(dp)                  , intent(in)    :: value(:,:), jet(:,:,:)
    character(len=32)         , intent(in)    :: names(:)
    integer                   , intent(in)    :: slot(:)
    type(discrete_field)      , intent(inout) :: solution

    type(discrete_field) :: with_nodes

    with_nodes = solution
    solution = discrete_field(this % points, value, names)
    solution % jet  = jet
    solution % slot = slot
    solution % rule = this % rule
    solution % node_jet      = with_nodes % node_jet
    if (allocated(with_nodes % node_rule)) solution % node_rule = with_nodes % node_rule
    solution % node_weight   = with_nodes % node_weight
    if (allocated(with_nodes % node_weight_derivative)) then
       solution % node_weight_derivative = with_nodes % node_weight_derivative
    end if
    if (allocated(with_nodes % node_instant)) then
       solution % node_instant        = with_nodes % node_instant
       solution % node_instant_weight = with_nodes % node_instant_weight
       solution % pinned_instants     = with_nodes % pinned_instants
    end if
    if (allocated(with_nodes % node_time_instant)) then
       solution % node_time_instant = with_nodes % node_time_instant
       solution % node_time_share   = with_nodes % node_time_share
    end if
    if (allocated(with_nodes % node_time_rate)) solution % node_time_rate = with_nodes % node_time_rate
    if (allocated(with_nodes % node_weight_rate)) then
       solution % node_weight_rate   = with_nodes % node_weight_rate
       solution % node_position_rate = with_nodes % node_position_rate
    end if
    solution % node_position    = with_nodes % node_position
    solution % node_face_weight = with_nodes % node_face_weight
    solution % node_image       = with_nodes % node_image
    solution % nodes_divided    = with_nodes % nodes_divided
    solution % over_images      = with_nodes % over_images

  end subroutine solution_completed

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
          if (marches_by_stages(this % schemes % scheme(b), top_degree(this % rule, nf) + 1)) then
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
          motion(:, d) = step_seeds(this % points, d)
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
       staged = marches_by_stages(this % schemes % scheme(b), top_degree(this % rule, nf) + 1)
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
          motion(:, d) = step_seeds(this % points, d)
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
      if (marches_by_stages(scheme, top_degree(this % rule, this % manifold % num_unknowns) + 1)) then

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
    nd    = top_degree(this % rule, this % manifold % num_unknowns)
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
          if (marches_by_stages(this % schemes % scheme(b), nd + 1) .and. .not. marches_by_stages(scheme, nd + 1)) &
               & depth = max(depth, scheme % accuracy())
       end do
    end if
    first = first - depth

  end subroutine block_extent

  !===================================================================!
  ! Performs both sweeps by a schedule, the state in a window of
  ! instants. The window of the blocks b1..b2 runs from reach instants
  ! before the first own instant of b1, reach the deepest history of
  ! the chain, to the last instant of b2; a snapshot of the boundary m
  ! is the state at the reach instants before the first own instant of
  ! the block m.
  !
  !      from(b1) - reach ... from(b1) - 1 | from(b1) ... last of b2
  !      the history, from the state       | from the estimate
  !
  ! The forward sweep solves block after block, stores the unknowns at
  ! every point, sums the objective over each block's quadrature nodes
  ! and stores the snapshots the schedule places. The reverse sweep
  ! performs the schedule's actions: a snapshot restored, blocks solved
  ! again from it, a snapshot stored, and the blocks b1..b2 reversed:
  ! solved again with their stages, the objective's differential
  ! formed at their nodes, their multipliers formed from the last block
  ! to the first. The multipliers passed to earlier instants are stored
  ! over the same window. A multistep rule of a block weighs history
  ! instants, whose differential is passed back with the multipliers to
  ! the blocks that own them.
  !
  ! With this % overlapped, image 2 performs the solves and image 1 the
  ! reversals: image 2 writes the window of each reversal into the
  ! coarray half of its parity and meets image 1, which reads it, so
  ! that image 2 is one reversal ahead.
  !
  !      image 2   solve 1 -> half 2   solve 2 -> half 1   solve 3
  !      image 1                       reverse 1           reverse 2
  !===================================================================!

  subroutine scheduled_sweeps(this, estimate, rows_along, segment, shots, field_value, objective_value, &
       & adjoint, reaction, gauge, design_multiplier, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discretization)     , intent(in)           :: this
    type(discrete_field)      , intent(in)           :: estimate
    type(stencil)             , intent(in)           :: rows_along(:,:)
    integer                   , intent(in)           :: segment, shots
    real(dp), allocatable     , intent(out)          :: field_value(:,:,:,:), objective_value(:)
    real(dp), allocatable     , intent(out)          :: adjoint(:,:,:,:), reaction(:,:,:), gauge(:,:,:)
    real(dp), allocatable     , intent(out)          :: design_multiplier(:,:)

    real(dp), allocatable :: state(:,:,:,:), stages(:,:,:,:,:)
    real(dp), allocatable :: incoming(:,:,:,:), moved(:,:,:,:)
    real(dp), allocatable :: shot(:,:,:,:,:)
    real(dp), allocatable :: state_co(:,:,:,:,:)[:], stages_co(:,:,:,:,:,:)[:]
    real(dp), allocatable :: partial(:,:), part_value(:), part_partial(:,:), gradient(:,:,:)
    integer , allocatable :: taken(:), action(:,:), stage_node(:,:,:)
    type(discrete_field)  :: part
    type(lower_bounds)    :: lb
    integer               :: stride, nf, ncells, ninst, order, ncol, ni, nb, top, reach, b, first, last, depth, nslots, again
    integer               :: ia, k, c, f, b1, b2, wlo, whi, lo, width, half, reversals
    integer(8)            :: optimum, tick, tock, rate
    logical               :: solves, reverses
    real(dp), allocatable :: sums(:)

    if (allocated(estimate % node_value)) error stop 'operation_lagrangian: a march over checkpoints or &
         &snapshots begins from the estimate''s values at the points alone, not from values at its nodes'

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    order  = this % points % expansion % order
    ncol   = this % points % expansion % num_columns()
    ni     = size(this % points % expansion % values())
    nb     = this % schemes % num_blocks()
    solves   = .not. this % overlapped .or. this_image() == 2
    reverses = .not. this % overlapped .or. this_image() == 1

    top   = 1
    reach = 0
    do b = 1, nb
       top = max(top, this % schemes % scheme(b) % num_stages())
       call this % block_extent(b, first, last, depth)
       reach = max(reach, depth)
    end do

    ! the field of the nodes of a window: the manifold and the rule
    allocate(part % on, source=this % points)
    part % rule = this % rule

    call reversal_schedule(nb, segment, shots, taken, action, again, optimum)
    nslots = max(maxval(taken), 0)
    do ia = 1, size(action, 2)
       if (action(1, ia) == ACTION_STORE) nslots = max(nslots, action(4, ia))
    end do
    if (verbosity >= 1) then
       print '(a,i0,a,i0,a,i0,a,i0)', 'schedule: blocks ', nb, '  snapshots ', nslots, '  block solves forward ', nb, &
            & '  again ', again
       if (shots > 0) print '(a,i0)', 'schedule: the binomial count of block solves, the forward sweep among them, ', optimum
    end if
    allocate(shot(stride, ncells, reach, 0:ncol - 1, nslots), source=0.0_dp)

    ! the forward sweep
    call system_clock(tick, rate)
    allocate(field_value(nf, ncells, ninst, 0:ncol - 1), source=0.0_dp)
    allocate(objective_value(ncol), partial(ni, 0:ncol - 1), source=0.0_dp)
    allocate(state(stride, ncells, 1:0, 0:ncol - 1))
    do b = 1, nb
       if (taken(b) > 0) call stored(b, taken(b))
       call window_moved(b, b)
       call blocks_solved(b, b)
       call this % block_extent(b, first, last, depth)
       do k = first + depth, last
          do c = 1, ncells
             do f = 1, nf
                field_value(f, c, k, :) = state(this % rule % offset_of_field(f) + 1, c, k, :)
             end do
          end do
       end do
       if (allocated(this % objective)) then
          call this % quadrature_nodes(lb, state, stages, part, stage_node, [b, b])
          call this % objective % functional(part, part_value, gradient, part_partial)
          objective_value = objective_value + part_value
          partial         = partial + part_partial
       end if
       deallocate(stages)
    end do
    call system_clock(tock)
    if (verbosity >= 1) print '(a,f10.3,a,i0,a)', 'the forward sweep with its expansions took ', &
         & real(tock - tick, dp) / real(rate, dp), ' s; resident memory ', resident_kilobytes() / 1024, ' MB'
    if (.not. this % with_adjoint) return

    ! the reverse sweep
    tick = tock
    call this % allocate_multipliers(partial, 0, adjoint, incoming, reaction, gauge, design_multiplier)

    if (this % overlapped) then
       ! the widest window among the reversals, and the two halves
       width = 0
       do ia = 1, size(action, 2)
          if (action(1, ia) /= ACTION_REVERSE) cycle
          call this % block_extent(action(3, ia), first, last, depth)
          width = max(width, last - max(1, this % schemes % from(action(2, ia)) - reach) + 1)
       end do
       allocate(state_co(stride, ncells, width, 0:ncol - 1, 2)[*], stages_co(stride, ncells, top, width, 0:ncol - 1, 2)[*])
       state_co  = 0.0_dp
       stages_co = 0.0_dp
    end if

    reversals = 0
    do ia = 1, size(action, 2)
       select case (action(1, ia))
       case (ACTION_RESTORE)
          if (solves) call restored(action(2, ia), action(4, ia))
       case (ACTION_ADVANCE)
          if (solves) then
             do b = action(2, ia), action(3, ia) - 1
                call window_moved(b, b)
                call blocks_solved(b, b)
                deallocate(stages)
             end do
          end if
       case (ACTION_STORE)
          if (solves) call stored(action(2, ia), action(4, ia))
       case (ACTION_REVERSE)
          b1 = action(2, ia)
          b2 = action(3, ia)
          reversals = reversals + 1
          half = mod(reversals, 2) + 1
          if (solves) then
             call window_moved(b1, b2)
             call blocks_solved(b1, b2)
          end if
          if (this % overlapped) then
             call this % block_extent(b2, first, last, depth)
             whi = last
             wlo = max(1, this % schemes % from(b1) - reach)
             call this % block_extent(b1, first, last, depth)
             lo  = first + 1
             if (this_image() == 2) then
                state_co(:, :, 1:whi - wlo + 1, :, half) = state(:, :, wlo:whi, :)
                if (whi >= lo) stages_co(:, :, :, 1:whi - lo + 1, :, half) = stages(:, :, :, lo:whi, :)
                sync images(1)
                deallocate(stages)
                cycle
             end if
             sync images(2)
             if (allocated(state)) deallocate(state)
             allocate(state(stride, ncells, wlo:whi, 0:ncol - 1), source=0.0_dp)
             allocate(stages(stride, ncells, top, lo:whi, 0:ncol - 1), source=0.0_dp)
             ! sections on the left: an allocatable array assigned whole
             ! from another image may be allocated again
             state(:, :, wlo:whi, :) = state_co(:, :, 1:whi - wlo + 1, :, half)[2]
             if (whi >= lo) stages(:, :, :, lo:whi, :) = stages_co(:, :, :, 1:whi - lo + 1, :, half)[2]
             lb = lower_bounds(instant=wlo, stage=lo, node=this % points % point_of(wlo, 1))
          end if
          if (verbosity >= 1) print '(a,i0,a,i0,a,i0,a)', 'reversal of the blocks ', b1, '..', b2, &
               & '  resident memory ', resident_kilobytes() / 1024, ' MB'
          call reversed(b1, b2)
          deallocate(stages)
       end select
    end do
    if (this % overlapped) then
       ! the multipliers, formed by image 1, given to image 2: the mean
       ! onto a member every image names, of proportion one on image 1
       ! and zero on every other
       sync all
       sums = [adjoint]
       call this % over_images % co_average([adjoint], into=sums, proportions=[merge(1.0_dp, 0.0_dp, this_image() == 1)])
       adjoint = reshape(sums, shape(adjoint))
       sums = [reaction]
       call this % over_images % co_average([reaction], into=sums, proportions=[merge(1.0_dp, 0.0_dp, this_image() == 1)])
       reaction = reshape(sums, shape(reaction))
       sums = [gauge]
       call this % over_images % co_average([gauge], into=sums, proportions=[merge(1.0_dp, 0.0_dp, this_image() == 1)])
       gauge = reshape(sums, shape(gauge))
       sums = [design_multiplier]
       call this % over_images % co_average([design_multiplier], into=sums, proportions=[merge(1.0_dp, 0.0_dp, this_image() == 1)])
       design_multiplier = reshape(sums, shape(design_multiplier))
    end if
    call this % shared_expansions_summed(adjoint, reaction, gauge, design_multiplier)
    call system_clock(tock)
    if (verbosity >= 1) print '(a,f10.3,a,i0,a)', 'the reverse sweep with its expansions took ', &
         & real(tock - tick, dp) / real(rate, dp), ' s; resident memory ', resident_kilobytes() / 1024, ' MB'

  contains

    !-----------------------------------------------------------------!
    ! Moves the window to the blocks b1..b2: the history before b1
    ! from the state, the own instants from the estimate, their columns
    ! above zero
    !-----------------------------------------------------------------!

    subroutine window_moved(b1, b2)

      integer, intent(in) :: b1, b2

      real(dp), allocatable :: window(:,:,:,:)
      integer               :: own, first, last, depth, k, c, f

      own = this % schemes % from(b1)
      call this % block_extent(b2, first, last, depth)
      wlo = max(1, own - reach)
      whi = last
      allocate(window(stride, ncells, wlo:whi, 0:ncol - 1), source=0.0_dp)
      if (own > wlo) then
         if (lbound(state, 3) > wlo .or. ubound(state, 3) < own - 1) then
            error stop 'operation_lagrangian: the state before a block of the schedule is not in the window'
         end if
         window(:, :, wlo:own - 1, :) = state(:, :, wlo:own - 1, :)
      end if
      do k = own, whi
         do c = 1, ncells
            do f = 1, estimate % num_components()
               window(this % rule % offset_of_field(f) + 1, c, k, 0) = estimate % value(this % points % point_of(k, c), f)
            end do
         end do
      end do
      if (this % continued .and. whi - own >= 2) call this % estimated_rates(window(:, :, own:whi, 0), own)
      call move_alloc(window, state)

    end subroutine window_moved

    !-----------------------------------------------------------------!
    ! Solves the blocks b1..b2 in the window, their stages retained;
    ! the columns of expansions the images share summed once
    !-----------------------------------------------------------------!

    subroutine blocks_solved(b1, b2)

      integer, intent(in) :: b1, b2

      integer               :: b, first, last, depth, from

      call this % block_extent(b1, first, last, depth)
      lo = first + 1
      lb = lower_bounds(instant=wlo, stage=lo, node=this % points % point_of(wlo, 1))
      allocate(stages(stride, ncells, top, lo:whi, 0:ncol - 1), source=0.0_dp)
      do b = b1, b2
         call this % block_extent(b, first, last, depth)
         call this % solve_block(this % schemes % scheme(b), first, last, depth, rows_along, lb, state, stages, by=by)
      end do
      ! the columns are summed only where each expansion ran on one image:
      ! not with the instants divided, where every image formed them all
      if (order > 0 .and. this % shares_expansions()) then
         from = this % schemes % from(b1)
         call columns_above_summed(state(:, :, from:whi, :), size(state(:, :, from:whi, :)), ncol, over=this % over_images)
         call columns_above_summed(stages, size(stages), ncol, over=this % over_images)
      end if

    end subroutine blocks_solved

    !-----------------------------------------------------------------!
    ! Stores the snapshot of the boundary m at the place: the state at
    ! the reach instants before the first own instant of the block m
    !-----------------------------------------------------------------!

    subroutine stored(m, place)

      integer, intent(in) :: m, place

      integer :: own, from

      own  = this % schemes % from(m)
      from = max(1, own - reach)
      if (own == from) return
      shot(:, :, 1:own - from, :, place) = state(:, :, from:own - 1, :)

    end subroutine stored

    !-----------------------------------------------------------------!
    ! Restores the snapshot of the boundary m from the place: the state
    ! a window of those instants alone
    !-----------------------------------------------------------------!

    subroutine restored(m, place)

      integer, intent(in) :: m, place

      integer :: own, from

      own  = this % schemes % from(m)
      from = max(1, own - reach)
      if (allocated(state)) deallocate(state)
      allocate(state(stride, ncells, from:own - 1, 0:ncol - 1))
      if (own == from) return
      state = shot(:, :, 1:own - from, :, place)

    end subroutine restored

    !-----------------------------------------------------------------!
    ! Forms the multipliers of the blocks b1..b2, solved in the window
    ! with their stages: the objective's differential at their nodes,
    ! its part at the history instants passed back with the multipliers
    !-----------------------------------------------------------------!

    subroutine reversed(b1, b2)

      integer, intent(in) :: b1, b2

      integer :: b, first, last, depth, own, k, c, low, high, node

      own = this % schemes % from(b1)
      call this % quadrature_nodes(lb, state, stages, part, stage_node, [b1, b2])
      if (allocated(this % objective)) then
         call this % objective % functional(part, part_value, gradient, part_partial)
      else
         if (allocated(gradient)) deallocate(gradient)
         allocate(gradient(stride, size(part % node_weight), 0:ncol - 1), source=0.0_dp)
      end if
      ! the multipliers passed in, over the window
      allocate(moved(stride, ncells, lb % instant:ubound(state, 3), 0:ncol - 1), source=0.0_dp)
      low  = max(lbound(moved, 3), lbound(incoming, 3))
      high = min(ubound(moved, 3), ubound(incoming, 3))
      if (high >= low) moved(:, :, low:high, :) = incoming(:, :, low:high, :)
      call move_alloc(moved, incoming)
      do k = lb % instant, own - 1
         do c = 1, ncells
            node = this % points % point_of(k, c) - lb % node + 1
            incoming(:, c, k, :) = incoming(:, c, k, :) - gradient(:, node, :)
         end do
      end do
      do b = b2, b1, -1
         call this % block_extent(b, first, last, depth)
         call this % adjoint_block(this % schemes % scheme(b), first, last, depth, rows_along, lb, state, stages, &
              & gradient, stage_node, adjoint, incoming, reaction, gauge, design_multiplier, by=by)
      end do

    end subroutine reversed

  end subroutine scheduled_sweeps

  !===================================================================!
  ! Returns the schedule of a reverse sweep over nb blocks. taken(m) is
  ! the place of the snapshot the forward sweep stores at the boundary
  ! m, zero where it stores none; action(:, i) is the i-th action of
  ! the reverse sweep, (kind, a, b, place):
  !
  !      ACTION_RESTORE   the snapshot of the boundary a restored from
  !                       the place (place zero the beginning, which
  !                       stores nothing)
  !      ACTION_ADVANCE   the blocks a..b-1 solved again
  !      ACTION_STORE     the snapshot of the boundary a stored at the
  !                       place
  !      ACTION_REVERSE   the blocks a..b reversed
  !
  ! With segment = k: a snapshot at the first block of every segment
  ! of k blocks, each segment restored and reversed whole.
  !
  !      segment 3, nb 7   taken: boundary 4 at place 1, 7 at place 2
  !                        restore 7 from 2, reverse 7..7
  !                        restore 4 from 1, reverse 4..6
  !                        restore 1 from 0, reverse 1..3
  !
  ! With shots = s: the binomial schedule. cost(s, n), the least
  ! number of block solves that reverse n blocks from a stored state
  ! with s free places, one block being reversed by one solve, is
  !
  !      cost(s, 1) = 1,     cost(0, n) = n (n + 1) / 2,
  !      cost(s, n) = min over l of l + cost(s - 1, n - l) + cost(s, l),
  !
  ! l blocks solved to the place of a snapshot, the blocks after it
  ! reversed with one place fewer, the blocks before it with all; the
  ! least l that attains the minimum does not decrease with n and grows
  ! by one at most, so that the table is formed from two candidates per
  ! entry. cost(s, n) = t n - C(s + t + 1, t - 1) + n for the least t
  ! with C(s + 1 + t, t) >= n, Griewank's count. The forward sweep is
  ! the first descent: it solves every block once and stores the
  ! snapshots of that descent. again counts the blocks the reverse
  ! sweep solves.
  !===================================================================!

  subroutine reversal_schedule(nb, segment, shots, taken, action, again, optimum)

    integer             , intent(in)  :: nb, segment, shots
    integer, allocatable, intent(out) :: taken(:), action(:,:)
    integer             , intent(out) :: again
    integer(8)          , intent(out) :: optimum

    integer(8), allocatable :: cost(:,:)
    integer   , allocatable :: split(:,:), grown(:,:)
    integer(8)              :: candidate
    integer                 :: count, s, n, l, sg, nseg, b1, b2, i

    allocate(taken(nb + 1), source=0)
    allocate(action(4, 64), source=0)
    count   = 0
    optimum = 0

    if (segment > 0) then
       nseg = (nb + segment - 1) / segment
       do sg = 2, nseg
          taken((sg - 1) * segment + 1) = sg - 1
       end do
       do sg = nseg, 1, -1
          b1 = (sg - 1) * segment + 1
          b2 = min(nb, sg * segment)
          call emitted(ACTION_RESTORE, b1, 0, sg - 1)
          call emitted(ACTION_REVERSE, b1, b2, 0)
       end do
    else
       allocate(cost(0:shots, nb), split(0:shots, nb))
       split = 0
       do n = 1, nb
          cost(0, n) = int(n, 8) * int(n + 1, 8) / 2
       end do
       do s = 1, shots
          cost(s, 1) = 1
          do n = 2, nb
             cost(s, n) = huge(cost)
             do l = max(1, split(s, n - 1)), min(n - 1, split(s, n - 1) + 1)
                candidate = int(l, 8) + cost(s - 1, n - l) + cost(s, l)
                if (candidate < cost(s, n)) then
                   cost(s, n)  = candidate
                   split(s, n) = l
                end if
             end do
          end do
       end do
       optimum = cost(shots, nb)
       call reversal(1, nb + 1, shots, 0, .true.)
    end if

    grown  = action(:, 1:count)
    call move_alloc(grown, action)
    again = 0
    do i = 1, count
       if (action(1, i) == ACTION_ADVANCE) again = again + action(3, i) - action(2, i)
       if (action(1, i) == ACTION_REVERSE) again = again + action(3, i) - action(2, i) + 1
    end do

  contains

    !-----------------------------------------------------------------!
    ! Appends an action, the capacity doubled when it is exhausted
    !-----------------------------------------------------------------!

    subroutine emitted(kind, a, b, place)

      integer, intent(in) :: kind, a, b, place

      if (count == size(action, 2)) then
         allocate(grown(4, 2 * count), source=0)
         grown(:, 1:count) = action
         call move_alloc(grown, action)
      end if
      count = count + 1
      action(:, count) = [kind, a, b, place]

    end subroutine emitted

    !-----------------------------------------------------------------!
    ! Emits the reversal of the blocks a..b-1 from the state of the
    ! boundary a, stored at place_a, with s free places; in the first
    ! descent the solves and the snapshots are the forward sweep's
    !
    !      a ............ m ............ b
    !      reversed       snapshot m,    reversed first, with s - 1
    !      second, with s at place_m     places
    !-----------------------------------------------------------------!

    recursive subroutine reversal(a, b, s, place_a, first_descent)

      integer, intent(in) :: a, b, s, place_a
      logical, intent(in) :: first_descent

      integer :: n, m, j, place_m

      n = b - a
      if (n == 1) then
         call emitted(ACTION_RESTORE, a, 0, place_a)
         call emitted(ACTION_REVERSE, a, a, 0)
         return
      end if
      if (s == 0) then
         do j = b - 1, a, -1
            call emitted(ACTION_RESTORE, a, 0, place_a)
            if (j > a) call emitted(ACTION_ADVANCE, a, j, 0)
            call emitted(ACTION_REVERSE, j, j, 0)
         end do
         return
      end if
      m       = a + split(s, n)
      place_m = shots - s + 1
      if (first_descent) then
         taken(m) = place_m
      else
         call emitted(ACTION_RESTORE, a, 0, place_a)
         call emitted(ACTION_ADVANCE, a, m, 0)
         call emitted(ACTION_STORE, m, 0, place_m)
      end if
      call reversal(m, b, s - 1, place_m, first_descent)
      call reversal(a, m, s, place_a, .false.)

    end subroutine reversal

  end subroutine reversal_schedule

  !===================================================================!
  ! Returns the resident memory of the process in kilobytes, from the
  ! kernel's status of the process; zero where that is not readable
  !===================================================================!

  integer function resident_kilobytes()

    character(len=128) :: line
    integer            :: unit, status

    resident_kilobytes = 0
    open(newunit=unit, file='/proc/self/status', status='old', action='read', iostat=status)
    if (status /= 0) return
    do
       read(unit, '(a)', iostat=status) line
       if (status /= 0) exit
       if (line(1:6) == 'VmRSS:') then
          read(line(7:), *, iostat=status) resident_kilobytes
          exit
       end if
    end do
    close(unit)

  end function resident_kilobytes

  !===================================================================!
  ! Returns the differential of the Lagrangian's functionals on a
  ! solution: the objective's, zero without one, and each functional of
  ! the state an inequality states times its multiplier; the gradient
  ! in the jet at every node and the partial in each design coordinate,
  ! in every column of the expansion
  !
  !      dL = dJ + w_1 dc_1 + w_2 dc_2 + ...,   w_m the multiplier of
  !                                             the m-th inequality,
  !                                             zero on the design
  !                                             alone
  !
  ! Where a functional is a piece of a union over the parts of a join
  ! (united), of integrals or of smooth maxima, its differential is the piece's times its
  ! share, objective_share, or functional_share(:, m) of the m-th
  ! inequality, in every column (shared).
  !===================================================================!

  subroutine lagrangian_differential(this, solution, gradient, partial, objective_share, functional_share)

    class(discretization)     , intent(in)           :: this
    type(discrete_field)      , intent(in)           :: solution
    real(dp), allocatable     , intent(out)          :: gradient(:,:,:), partial(:,:)
    real(dp)                  , intent(in), optional :: objective_share(0:), functional_share(0:,:)

    real(dp), allocatable :: g(:,:,:), p(:,:)
    integer               :: ncol, ni, j, i, m

    ncol = this % points % expansion % num_columns()
    ni   = size(this % points % expansion % values())
    ! the instants' pins: one row more for each instant
    if (allocated(this % instant_multiplier)) ni = ni + this % points % num_instants()
    if (allocated(this % objective)) then
       call this % objective % differential(solution, gradient, partial)
       if (present(objective_share)) call shared(objective_share, gradient, partial)
    else
       allocate(gradient(size(solution % node_jet, 1), size(solution % node_weight), 0:ncol - 1), &
            & partial(ni, 0:ncol - 1), source=0.0_dp)
    end if
    if (.not. allocated(this % functional_weight)) return
    m = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % constrains_design()) cycle
       do i = 1, size(this % condition(j) % equation)
          m = m + 1
          if (this % functional_weight(m) == 0.0_dp) cycle
          call this % condition(j) % equation(i) % differential(solution, g, p)
          if (present(functional_share)) call shared(functional_share(:, m), g, p)
          gradient = gradient + this % functional_weight(m) * g
          partial  = partial  + this % functional_weight(m) * p
       end do
    end do

  contains

    ! the differential of a piece times its share, along each
    ! expansion to the first order: (pi dJ)' = pi (dJ)' + pi' dJ
    pure subroutine shared(share, gradient, partial)
      real(dp), intent(in)    :: share(0:)
      real(dp), intent(inout) :: gradient(:,:,0:), partial(:,0:)
      integer :: c
      do c = 1, ubound(gradient, 3)
         gradient(:, :, c) = share(0) * gradient(:, :, c) + share(c) * gradient(:, :, 0)
         partial(:, c)     = share(0) * partial(:, c) + share(c) * partial(:, 0)
      end do
      gradient(:, :, 0) = share(0) * gradient(:, :, 0)
      partial(:, 0)     = share(0) * partial(:, 0)
    end subroutine shared

  end subroutine lagrangian_differential

  !===================================================================!
  ! Returns the difference rows along each space axis and order, once:
  ! rows_along(c, o) the stencil of the derivative of order o along
  ! axis c, and past the axes rows_along(dimension + j, 1) that of the
  ! j-th multi-index along several axes (cross_indices); empty without
  ! differences
  !===================================================================!

  function space_rows(this) result(rows_along)

    class(discretization)     , intent(in) :: this
    type(stencil), allocatable             :: rows_along(:,:)

    integer, allocatable :: set(:,:), index(:)
    integer              :: top, c, o, j

    if (.not. this % with_differences) then
       allocate(rows_along(0, 0))
       return
    end if
    top = 0
    do c = 2, this % rule % num_coordinates()
       top = max(top, this % rule % degree_along(c))
    end do
    set = this % rule % cross_indices()
    allocate(rows_along(this % points % dimension + size(set, 2), top))
    do c = 1, this % points % dimension
       do o = 1, top
          if (c + 1 > this % rule % num_coordinates()) cycle
          if (o > this % rule % degree_along(c + 1)) cycle
          rows_along(c, o) = this % differences % derivative_rows(this % points % cells, c, o)
       end do
    end do
    do j = 1, size(set, 2)
       allocate(index(this % points % dimension), source=0)
       index(1:size(set, 1)) = set(:, j)
       rows_along(this % points % dimension + j, 1) = this % differences % index_rows(this % points % cells, index)
       deallocate(index)
    end do

  end function space_rows

  !===================================================================!
  ! Returns the multipliers of the reverse sweep, zero, in the columns
  ! of the partial given, with the incoming multipliers over ninst
  ! instants
  !
  !      adjoint(f, c, k, :)       equation f, then the representation
  !                                laws', at cell c and instant k
  !      incoming(:, c, k, :)      those passed in, over ninst instants
  !      reaction(c, e, :)         face condition equation e at cell c
  !      gauge(k, g, :)            time-factor or space-face equation g
  !      design_multiplier(i, :)   -partial(i, :), the rows' sums added
  !                                by the blocks
  !
  ! The multipliers of the design conditions nu_i - nu_i0 = 0 and their
  ! derivatives are the stationarity of L in nu_i:
  !
  !      kappa_i = -(dJ/dnu_i at fixed state + mu_1 dR_1/dnu_i
  !                  + mu_2 dR_2/dnu_i + ...) = -dJ/dnu_i,
  !
  ! the total derivative by the adjoint, each row's multiplier times
  ! the row's partial in nu_i; the partial in nu_i here, the rows' sums
  ! by the blocks. An expansion another image owns: its columns are
  ! left zero here, and summed over the images at the end.
  !===================================================================!

  subroutine allocate_multipliers(this, partial, ninst, adjoint, incoming, reaction, gauge, design_multiplier)

    class(discretization)     , intent(in)  :: this
    real(dp)                  , intent(in)  :: partial(:,0:)
    integer                   , intent(in)  :: ninst
    real(dp), allocatable     , intent(out) :: adjoint(:,:,:,:), incoming(:,:,:,:), reaction(:,:,:)
    real(dp), allocatable     , intent(out) :: gauge(:,:,:), design_multiplier(:,:)

    integer :: nf, ncells, top, nc, ng, j, d

    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    top    = ubound(partial, 2)
    nc = 0
    ng = 0
    do j = 1, size(this % condition)
       if (this % condition(j) % manifold % is_time_face())        nc = nc + size(this % condition(j) % equation)
       ! the multipliers that are functions of time alone: of the
       ! conditions on the time factor and on the faces of the region
       if (this % condition(j) % manifold % is_time_factor() .or. this % condition(j) % manifold % is_space_face()) &
            & ng = ng + size(this % condition(j) % equation)
    end do
    allocate(adjoint(nf + this % num_represented(), ncells, this % points % num_instants(), 0:top), source=0.0_dp)
    allocate(incoming(this % rule % num_components(), ncells, ninst, 0:top), source=0.0_dp)
    allocate(reaction(ncells, nc, 0:top), gauge(this % points % num_instants(), ng, 0:top), source=0.0_dp)
    allocate(design_multiplier(size(partial, 1), 0:top), source=0.0_dp)
    design_multiplier = -partial
    associate (expanded => this % points % expansion)
      do d = 1, expanded % num_expansions()
         if (.not. this % expansion_owned(d)) then
            design_multiplier(:, expanded % column(d, 1):expanded % column(d, expanded % order)) = 0.0_dp
         end if
      end do
    end associate

  end subroutine allocate_multipliers

  !===================================================================!
  ! Sums the columns of the expansions the images shared, once: column
  ! zero is complete on every image and is left alone
  !===================================================================!

  subroutine shared_expansions_summed(this, adjoint, reaction, gauge, design_multiplier)

    class(discretization)     , intent(in)    :: this
    real(dp)                  , intent(inout) :: adjoint(:,:,:,0:), reaction(:,:,0:), gauge(:,:,0:)
    real(dp)                  , intent(inout) :: design_multiplier(:,0:)

    if (ubound(adjoint, 4) < 1 .or. .not. this % shares_expansions()) return
    call columns_above_summed(adjoint, size(adjoint), size(adjoint, 4), over=this % over_images)
    call columns_above_summed(reaction, size(reaction), size(reaction, 3), over=this % over_images)
    call columns_above_summed(gauge, size(gauge), size(gauge, 3), over=this % over_images)
    call columns_above_summed(design_multiplier, size(design_multiplier), size(design_multiplier, 2), &
         & over=this % over_images)

  end subroutine shared_expansions_summed

  !===================================================================!
  ! Sums over the images the columns above zero of n values, the last
  ! dimension the column: each expansion's copies, proportion one on
  ! its own image and zero on the others (expansion_owned), assembled
  ! onto the whole every image has, along the identity over the images
  ! of the discretization (over). The caller decides whether to sum.
  !===================================================================!

  subroutine columns_above_summed(values, n, columns, over)

    integer         , intent(in)    :: n, columns
    real(dp)        , intent(inout) :: values(n / columns, 0:columns - 1)
    class(one_to_one), intent(in)   :: over

    real(dp), allocatable :: above(:)

    ! the columns above zero, summed over the images in place
    above = [values(:, 1:)]
    call over % co_sum([values(:, 1:)], into=above, proportions=[1.0_dp])
    values(:, 1:) = reshape(above, [n / columns, columns - 1])

  end subroutine columns_above_summed

  !===================================================================!
  ! Returns the highest degree along the first coordinate of the
  ! first nf fields of a rule
  !===================================================================!

  pure integer function top_degree(rule, nf)

    type(expression), intent(in) :: rule
    integer         , intent(in) :: nf

    integer :: f

    top_degree = 0
    do f = 1, nf
       top_degree = max(top_degree, rule % degree_of_field(f))
    end do

  end function top_degree

  !===================================================================!
  ! Returns the scale of a tolerance on an integral over time, the sum
  ! over the steps of the magnitude of each step's quadrature, the
  ! nodes of a step those within it: a tableau whose weights change
  ! sign within a step (Hairer and Wanner's five stages, whose weights
  ! sum to 17 in magnitude) then scales as a tableau of positive
  ! weights, for which the sum is that of |w f| over the nodes. A node
  ! at an instant belongs to the step that ends there.
  !===================================================================!

  pure function stepwise_scale(weight, density, position, t) result(scale)

    real(dp), intent(in) :: weight(:), density(:), position(:,:), t(:)
    real(dp)             :: scale

    real(dp), allocatable :: term(:)
    integer               :: nn, k

    allocate(term(size(t)), source=0.0_dp)
    do nn = 1, size(weight)
       k = 1
       do while (k < size(t))
          if (position(1, nn) - t(k) <= 64.0_dp * epsilon(1.0_dp) * max(abs(t(k)), abs(t(k + 1) - t(k)))) exit
          k = k + 1
       end do
       term(k) = term(k) + weight(nn) * density(nn)
    end do
    scale = sum(abs(term))

  end function stepwise_scale

  !===================================================================!
  ! Returns whether a family marches by stages: it does when no
  ! derived row of its own determines a component below the top
  ! degree, so that the tableau's stages determine the step
  !===================================================================!

  logical function marches_by_stages(scheme, nd)

    type(family), intent(in) :: scheme
    integer     , intent(in) :: nd

    integer, allocatable :: offset(:), degrees(:)
    integer              :: d

    marches_by_stages = .true.
    do d = 0, nd - 1
       if (d == scheme % primary_degree(nd - 1)) cycle
       call scheme % row_pattern(d, nd - 1, offset, degrees)
       if (size(offset) > 0) marches_by_stages = .false.
    end do

  end function marches_by_stages

  !===================================================================!
  ! Returns the position of every point of a block, moment outer and
  ! cell inner: the time of the moment, then the cell's centre
  !
  !      the moment of instant k         the instant's own position
  !      the moment of stage i of the    t_(k-1) + c_i h_k, at the
  !        step into instant k           cell's centre
  !
  ! The last stage of a family that ends on it is the instant k, at
  ! the instant's own position.
  !===================================================================!

  function block_positions(this, scheme, first, n, instant_moment, stage_moment, graph, time_instant, time_share) &
       & result(positions)

    class(discretization)     , intent(in) :: this
    type(family)              , intent(in) :: scheme
    integer                   , intent(in) :: first, n, instant_moment(:), stage_moment(:,:)
    type(product_graph)       , intent(in) :: graph
    ! the time of each point as its instants' shares, where present
    integer , allocatable, intent(out), optional :: time_instant(:,:)
    real(dp), allocatable, intent(out), optional :: time_share(:,:)
    real(dp), allocatable                  :: positions(:,:)

    integer  :: ncells, k, i, c, m, p
    real(dp) :: a

    ncells = this % points % num_cells()
    allocate(positions(this % points % num_coordinates(), maxval(instant_moment) * ncells))
    if (present(time_instant)) allocate(time_instant(2, size(positions, 2)), source=0)
    if (present(time_share)) allocate(time_share(2, size(positions, 2)), source=0.0_dp)
    do k = 1, n
       do c = 1, ncells
          p = graph % vertex_of(instant_moment(k), c)
          positions(:, p) = this % points % position(this % points % point_of(first + k - 1, c))
          if (present(time_instant)) time_instant(:, p) = [first + k - 1, 0]
          if (present(time_share)) time_share(:, p) = [1.0_dp, 0.0_dp]
       end do
       if (k == 1) cycle
       do i = 1, size(stage_moment, 2)
          m = stage_moment(k - 1, i)
          if (m == 0 .or. m == instant_moment(k)) cycle
          a = scheme % stage_abscissa(i)
          do c = 1, ncells
             p = graph % vertex_of(m, c)
             positions(:, p) = this % points % position(this % points % point_of(first + k - 2, c))
             positions(1, p) = this % points % instant(first + k - 2) + a * this % points % step(first + k - 1)
             if (present(time_instant)) time_instant(:, p) = [first + k - 2, first + k - 1]
             if (present(time_share)) time_share(:, p) = [1.0_dp - a, a]
          end do
       end do
    end do

  end function block_positions

  !===================================================================!
  ! Returns one block's rows: the block of the instants first..last,
  ! the first depth of them solved by the blocks before, with the
  ! stages between consecutive instants when the family marches by
  ! stages. Its rows are stated with at((m - 1) ncells + c) the offset
  ! of the tuple of moment m and cell c and primary(f) the row of
  ! equation f within a tuple, and its q is the estimate: each
  ! instant's tuple and, at a stage of the step into instant k + 1, the
  ! stage stored at stages(:, c, i, k + 1) when the block was solved
  ! before, the tuple of instant k otherwise.
  !
  !      moments    instant 1 | stages of the step into 2 | instant 2 |
  !      at         (m - 1) stride ncells + (c - 1) stride
  !
  ! The rows, in the order they are stated:
  !
  !      along time and space   the family's relations and the
  !                             differences, as triples
  !      fixed                  the history, and the values a face
  !                             condition states at the first or the
  !                             last instant
  !      prescribed             the gauge rows and the face rows
  !      tying                  the rows eliminated before a direct
  !                             solve
  !      projected              the law tested against the basis
  !===================================================================!

  subroutine block_rows(this, scheme, first, last, depth, rows_along, lb, tuple, stages, solved_stages, blk, supplied, &
       & num_supplied, loads, given_stages)

    class(discretization)     , intent(in)  :: this
    type(family)              , intent(in)  :: scheme
    integer                   , intent(in)  :: first, last, depth
    type(stencil)             , intent(in)  :: rows_along(:,:)
    type(lower_bounds)        , intent(in)  :: lb
    real(dp)                  , intent(in)  :: tuple(:,:,lb % instant:), stages(:,:,:,lb % stage:)
    logical                   , intent(in)  :: solved_stages
    type(chain_block)         , intent(out) :: blk
    logical                   , intent(in), optional :: supplied
    integer                   , intent(out), optional :: num_supplied
    type(block_loads)         , intent(inout), optional :: loads
    logical                   , intent(in), optional :: given_stages

    integer , allocatable         :: at(:), instant_moment(:), primary(:), cross(:,:), stated(:,:)
    real(dp), allocatable         :: design_values(:)
    type(stencil)                 :: relations, gauge
    type(connectivity_graph)      :: connectivity, moments
    type(product_graph)           :: block_graph, instances, unknowns_graph
    integer                       :: em, le, df, p
    integer , allocatable         :: stage_moment(:,:), fixed_rows(:)
    integer , allocatable         :: determined(:), source(:), gauge_rows(:), gauge_columns(:), face_rows(:), face_columns(:)
    integer , allocatable         :: summed(:), reaction_rows(:)
    real(dp), allocatable         :: weight(:), fixed(:), w(:), steps(:), gauge_weights(:), zeros(:), face_weights(:)
    real(dp), allocatable         :: face_constants(:), point_positions(:,:), space_weights(:)
    integer , allocatable         :: space_rows(:), space_columns(:)
    logical , allocatable         :: implicit_moment(:)
    logical                       :: open_line
    integer                       :: stride, nf, ncells, n, s, nm, m, k, i, f, c, e, count, nd, unknowns, npts
    integer                       :: comp, axis, o, j, ne, history_last, time_relations, a, chain, chains, cells
    integer , allocatable         :: rule_primary(:)
    type(projection)              :: projected
    type(expression)              :: rule
    logical                       :: staged
    integer                       :: nodes, factor
    integer , allocatable         :: related(:), added(:)
    type(many_to_one)             :: rows_of_entries
    logical , allocatable         :: tying(:), entries(:), replaced(:), occupied(:), estimate_row(:), taken(:)
    real(dp), allocatable         :: estimate_value(:)
    type(expression), allocatable :: laws(:)
    real(dp), allocatable         :: derivative(:,:,:), table(:,:,:), instant_derivative(:,:,:,:), itable(:,:,:,:)
    integer , allocatable         :: relating(:)
    logical                       :: moving, pinned
    ! the time of each point as its instants' shares, where the laws
    ! read the time and the instants move or are pinned
    integer , allocatable         :: point_time_instant(:,:)
    real(dp), allocatable         :: point_time_share(:,:)
    ! the relations of Hermite at the points of faces that state a
    ! derivative datum (datum_sites, datum_rows): of the field's
    ! derivative of order along axis, at the points at, reading the
    ! datum's order there with weight
    type :: datum_relation
       integer                :: field = 0, axis = 0, order = 0, datum = 0
       integer , allocatable  :: at(:)
       real(dp), allocatable  :: weight(:)
       type(stencil)          :: rows
    end type datum_relation
    type(datum_relation), allocatable :: hermite(:)
    type(datum_relation)              :: relation
    integer , allocatable             :: sites(:,:)
    logical , allocatable             :: at_site(:)
    integer                           :: hh, od
    ! the distinct families, the block's first, and the kind of each
    ! unknown, its family's index; each edge of the moments of the
    ! family kinds(edge_kind), its weight and the weight's derivatives
    ! along the expansion and in the instants; own the first step into
    ! an own instant
    type(family), allocatable         :: kinds(:)
    type(family)                      :: kind
    integer , allocatable             :: edge_kind(:), kind_of(:)
    real(dp), allocatable             :: edge_w(:), edge_d(:,:,:), edge_i(:,:,:,:), trace(:)
    integer                           :: own, q, nodes_f, row

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    n      = last - first + 1
    nd     = top_degree(this % rule, nf) + 1
    staged = marches_by_stages(scheme, nd)
    s      = 0
    if (staged) s = scheme % num_stages()
    own    = max(1, depth)
    ! the kind of each unknown, the index of its family among the
    ! block's, the block's own the first
    kinds   = [scheme]
    kind_of = spread(1, 1, nf)
    if (allocated(this % unknown_schemes)) then
       do f = 1, nf
          kind       = this % unknown_schemes(f) % family_at(last)
          kind_of(f) = findloc(kinds == kind, .true., 1)
          if (kind_of(f) > 0) cycle
          kinds      = [kinds, kind]
          kind_of(f) = size(kinds)
       end do
    end if
    moving = allocated(this % points % expansion % instants) .and. this % points % expansion % order > 0
    pinned = allocated(this % instant_multiplier)
    if ((moving .or. pinned) .and. size(kinds) > 1) then
       error stop 'operation_lagrangian: the instants move or are pinned under laws of one chain'
    end if
    if (size(kinds) > 1 .and. allocated(this % elements)) then
       error stop 'operation_lagrangian: a law projected on the cells is discretized along time by one chain'
    end if

    ! the moments: instant k of the block at instant_moment(k), and
    ! when staged, stage i of the step into instant k+1 at
    ! stage_moment(k, i), the last stage the instant k+1, one moment
    !
    !      moment    m_k | m_k + 1 ... m_k + s - 1 | m_k + s
    !                q_k   Q_1  ...  Q_(s-1)         Q_s = q_(k+1)
    allocate(instant_moment(n), stage_moment(max(n - 1, 1), max(s, 1)), source=0)
    nm = 0
    do k = 1, n
       if (k > own .and. staged) then
          do i = 1, s - 1
             nm = nm + 1
             stage_moment(k - 1, i) = nm
          end do
       end if
       nm = nm + 1
       instant_moment(k) = nm
       if (k > own .and. staged) stage_moment(k - 1, s) = nm
    end do

    ! the moments as a graph: the family's connectivity at the block's
    ! top degree, over the instants when the family marches by
    ! instants, over the stages of every step when it marches by
    ! stages, each step's vertices placed at its moments, with the step
    ! of each edge and its edge of the step; and the block as the
    ! product of the moments and the cells, so that a row along time is
    ! an edge of the family paired with a cell, and the tuple of a point
    ! is at the stride of its vertex, moment outer and cell inner
    call moments_of()
    if (this % manifold % with_space) then
       block_graph = product_graph(moments, this % points % cells)
    else
       block_graph = product_graph(moments, stored_directed_graph(1, tails=[integer ::], heads=[integer ::]))
    end if
    ! the unknowns as a graph too, the points times the components of
    ! a tuple: the tuple of a point begins at the vertex of its pair
    ! with the first component, less one
    unknowns_graph = product_graph(block_graph, stored_directed_graph(stride, tails=[integer ::], heads=[integer ::]))
    unknowns = unknowns_graph % num_vertices()
    npts     = block_graph % num_vertices()
    at = [(unknowns_graph % vertex_of(p, 1) - 1, p = 1, npts)]

    ! the rows along time and space, as triples: the component
    ! determined, the component it reads, the weight. Projected on the
    ! cells, every coefficient a node stores has a chain along time of
    ! its own, related by the family as the value's. An edge of the
    ! family relates a field whose degree reaches both its ends.
    chains = 1
    if (allocated(this % elements)) chains = this % elements % num_coefficients()
    count = 0
    do f = 1, nf
       do em = 1, moments % num_edges()
          if (reads_field(em, f)) count = count + ncells * chains
       end do
    end do
    if (this % with_differences) then
       cross = this % rule % cross_indices()
       do f = 1, nf
          do c = 2, this % rule % num_coordinates()
             do o = 1, this % rule % degree_along(c)
                count = count + rows_along(c - 1, o) % pattern % num_edges() * nm &
                     & * (1 + this % rule % mixed_degree(f))
             end do
          end do
          do j = 1, size(cross, 2)
             count = count + rows_along(this % points % dimension + j, 1) % pattern % num_edges() * nm &
                  & * (1 + this % rule % mixed_degree(f))
          end do
       end do
    end if
    ! the relations of Hermite: at the points of a face that states a
    ! derivative along an axis the method fits as a datum, the
    ! relation of each higher derivative along it reads the datum
    allocate(hermite(0))
    if (this % with_differences) then
       allocate(primary(nf))
       do f = 1, nf
          primary(f) = this % rule % offset_of_field(f) + kinds(kind_of(f)) % primary_degree(this % rule % degree_of_field(f))
       end do
       call this % datum_sites(primary, sites)
       deallocate(primary)
       do f = 1, nf
          do axis = 1, this % points % dimension
             relation % at = pack(sites(4, :), sites(1, :) == f .and. sites(2, :) == axis)
             if (size(relation % at) == 0) cycle
             od = minval(pack(sites(3, :), sites(1, :) == f .and. sites(2, :) == axis))
             if (any(pack(sites(3, :), sites(1, :) == f .and. sites(2, :) == axis) /= od)) then
                error stop 'operation_lagrangian: the conditions on the faces of the region state derivatives of one &
                     &order along an axis'
             end if
             if (axis + 1 > this % rule % num_coordinates()) cycle
             do o = od + 1, this % rule % degree_along(axis + 1)
                relation % field = f
                relation % axis  = axis
                relation % order = o
                relation % datum = od
                relation % rows  = this % differences % datum_rows(this % points % cells, axis, o, &
                     & single_axis(axis, od, this % points % dimension), relation % at, relation % weight)
                hermite = [hermite, relation]
                count   = count + (relation % rows % pattern % num_edges() + size(relation % at)) * nm &
                     & * (1 + this % rule % mixed_degree(f))
             end do
          end do
       end do
    end if
    allocate(at_site(ncells))

    allocate(determined(count), source(count), weight(count))
    e = 0

    ! an expansion that moves the instants: each time edge's weight
    ! differentiated along it, the steps moving as their instants
    if (moving) then
       ! laws that read the time are read at the moments' times, which
       ! move too: their partial in the time enters by the time of each
       ! point (point_time_instant, point_time_share)
       allocate(derivative(count, this % points % expansion % order, this % points % expansion % num_expansions()), &
            & source=0.0_dp)
    end if
    ! the instants pinned: each time edge's weight differentiated in
    ! each instant its steps join, first - 1 .. last
    if (pinned) then
       allocate(instant_derivative(count, n + 1, 0:this % points % expansion % order, &
            & max(1, this % points % expansion % num_expansions())), source=0.0_dp)
    end if

    ! the rows along time: each edge of the family a field reaches,
    ! paired with every cell, in the row of the component it determines
    do f = 1, nf
       do chain = 0, chains - 1
          do em = 1, moments % num_edges()
             if (.not. reads_field(em, f)) cycle
             do c = 1, ncells
                e  = e + 1
                le = block_graph % edge_of(FIRST_FACTOR, em, c)
                determined(e) = at(block_graph % edge_head(le)) &
                     & + this % coefficient_component(f, chain, moments % head_degree(em)) + 1
                source(e)     = at(block_graph % edge_tail(le)) &
                     & + this % coefficient_component(f, chain, moments % tail_degree(em)) + 1
                weight(e) = edge_w(em)
                if (moving) derivative(e, :, :) = edge_d(em, :, :)
                if (pinned) instant_derivative(e, :, :, :) = edge_i(em, :, :, :)
             end do
          end do
       end do
    end do

    time_relations = e

    ! the implicit moments: those at which a relation of the family
    ! determines a component from a component of the same moment; at
    ! any other moment the family's quadrature of the moments before
    ! determines the values
    allocate(implicit_moment(nm), source=.false.)
    do j = 1, time_relations
       m = moment_of_unknown(determined(j))
       if (m == moment_of_unknown(source(j))) implicit_moment(m) = .true.
    end do
    open_line = this % open_line()

    ! the mixed component of order a along time and o along space is
    ! the space derivative of order o of the time component of order
    ! a, the path along space chosen by the concretion; a = 0 is the
    ! pure space derivative of the values. stated(:, k) is a component,
    ! along one axis or along several, and the place of its rows in
    ! rows_along.
    if (this % with_differences) then
       do f = 1, nf
          do a = 0, this % rule % mixed_degree(f)
             allocate(stated(3, 0))
             do c = 2, this % rule % num_coordinates()
                do o = 1, this % rule % degree_along(c)
                   stated = reshape([stated, this % rule % component_at(c, o, f, a), c - 1, o], [3, size(stated, 2) + 1])
                end do
             end do
             do j = 1, size(cross, 2)
                stated = reshape([stated, this % rule % indexed_at([a, cross(:, j)], f), this % points % dimension + j, 1], &
                     & [3, size(stated, 2) + 1])
             end do
             do k = 1, size(stated, 2)
                comp = stated(1, k)
                ! the relation of Hermite of this derivative, where a
                ! face states a datum along its axis
                hh = 0
                do j = 1, size(hermite)
                   if (hermite(j) % field == f .and. hermite(j) % axis == stated(2, k) .and. &
                        & hermite(j) % order == stated(3, k)) hh = j
                end do
                at_site = .false.
                if (hh > 0) at_site(hermite(hh) % at) = .true.
                associate (op => rows_along(stated(2, k), stated(3, k)))
                  call op % weights % real_vector(w)
                  ne = op % pattern % num_edges()
                  do m = 1, nm
                     ! on an open line the segment relations state the
                     ! derivatives at the implicit moments
                     if (open_line .and. implicit_moment(m)) cycle
                     do j = 1, ne
                        if (at_site(op % pattern % edge_head(j))) cycle
                        e = e + 1
                        determined(e) = at(block_graph % vertex_of(m, op % pattern % edge_head(j))) + comp + 1
                        source(e)     = at(block_graph % vertex_of(m, op % pattern % edge_tail(j))) &
                             & + this % rule % offset_of_field(f) + a + 1
                        weight(e)     = w(j)
                     end do
                  end do
                end associate
                if (hh == 0) cycle
                associate (op => hermite(hh) % rows)
                  call op % weights % real_vector(w)
                  ne = op % pattern % num_edges()
                  do m = 1, nm
                     do j = 1, ne
                        e = e + 1
                        determined(e) = at(block_graph % vertex_of(m, op % pattern % edge_head(j))) + comp + 1
                        source(e)     = at(block_graph % vertex_of(m, op % pattern % edge_tail(j))) &
                             & + this % rule % offset_of_field(f) + a + 1
                        weight(e)     = w(j)
                     end do
                     ! the datum, the derivative of its order along the
                     ! axis at the point itself
                     do j = 1, size(hermite(hh) % at)
                        e = e + 1
                        determined(e) = at(block_graph % vertex_of(m, hermite(hh) % at(j))) + comp + 1
                        source(e)     = at(block_graph % vertex_of(m, hermite(hh) % at(j))) &
                             & + this % rule % component_at(stated(2, k) + 1, hermite(hh) % datum, f, a) + 1
                        weight(e)     = hermite(hh) % weight(j)
                     end do
                  end do
                end associate
             end do
             deallocate(stated)
          end do
       end do
    end if

    relations = derived_constraints(determined(1:e), source(1:e), weight(1:e), unknowns, &
         & 'rows along time and space')
    related = determined(1:e)

    ! the row of each equation within a point's tuple: the value row
    ! for a family that determines the derivatives, the top derivative
    ! row for one that determines the values
    allocate(primary(nf))
    do f = 1, nf
       primary(f) = this % rule % offset_of_field(f) &
            & + kinds(kind_of(f)) % primary_degree(this % rule % degree_of_field(f))
    end do

    ! the fixed rows: every component of the history instants, and the
    ! values a face condition states at the first or the last instant
    call this % fixed_rows_of(first, last, depth, instant_moment, block_graph, at, lb, tuple, fixed_rows, fixed)

    ! the prescribed rows: the gauge rows - at every moment after the
    ! history, the mean of the integrated unknown over the cells, in
    ! place of its own row at the first cell - and the face rows at
    ! the block's own instants, one stencil with the faces' constants
    history_last = 0
    if (depth > 0) history_last = instant_moment(depth)
    call this % gauge_rows_of(nm, history_last, block_graph, at, primary, gauge_rows, gauge_columns, gauge_weights)
    if ((moving .or. pinned) .and. this % rule % num_position_coordinates() > 0) then
       point_positions = this % block_positions(scheme, first, n, instant_moment, stage_moment, block_graph, &
            & point_time_instant, point_time_share)
    else
       point_positions = this % block_positions(scheme, first, n, instant_moment, stage_moment, block_graph)
    end if
    call this % face_rows_of(first, last, depth, nm, instant_moment, block_graph, at, primary, point_positions, rows_along, &
         & implicit_moment, face_rows, face_columns, face_weights, face_constants)
    if (open_line) then
       call this % segment_rows_of(nm, block_graph, at, implicit_moment, space_rows, space_columns, space_weights)
       face_rows      = [face_rows, space_rows]
       face_columns   = [face_columns, space_columns]
       face_weights   = [face_weights, space_weights]
       face_constants = [face_constants, spread(0.0_dp, 1, size(space_rows))]
    end if
    ! the trace of an unknown at the stages of a family not its own:
    ! each component the value there of its family's interpolant
    ! through the instants the block has, in place of the unknown's rows
    !
    !      u(t_k + c_i h) - sum over j of w_j u(t_(k+1-j+1)),   w = interpolant at c_i - 1
    do f = 1, nf
       if (.not. staged .or. kind_of(f) == 1) cycle
       do k = own, n - 1
          do i = 1, s
             m = stage_moment(k, i)
             if (m == instant_moment(k + 1)) cycle
             trace   = kinds(kind_of(f)) % interpolant([(this % points % step(first + j), j = 1, k)], &
                  & scheme % stage_abscissa(i) - 1.0_dp)
             nodes_f = size(trace)
             do c = 1, ncells
                do od = 0, this % rule % degree_of_field(f)
                   row = at(block_graph % vertex_of(m, c)) + this % rule % offset_of_field(f) + od + 1
                   face_rows      = [face_rows, spread(row, 1, nodes_f + 1)]
                   face_columns   = [face_columns, row, (at(block_graph % vertex_of(instant_moment(k + 2 - j), c)) &
                        & + this % rule % offset_of_field(f) + od + 1, j = 1, nodes_f)]
                   face_weights   = [face_weights, 1.0_dp, -trace]
                   face_constants = [face_constants, spread(0.0_dp, 1, nodes_f + 1)]
                end do
             end do
          end do
       end do
    end do
    factor = merge(1, 0, any(this % manifold % of_time_alone(1:nf)))
    if (factor > 0) then
       call this % time_alone_rows_of(depth, nm, instant_moment, block_graph, at, primary, fixed_rows, face_rows, &
            & face_columns, face_weights, face_constants, added)
    else
       allocate(added(0))
    end if
    ! where supplied, the components the estimate supplies fixed at
    ! their values: the value of every field of space at the block's
    ! own instants, at every cell, but where a row of the history, the
    ! gauge or a condition is or reads it; a condition's data fix what
    ! it reads, from the row it takes, the law's at its node, the
    ! rate's under a family that marches by stages. The law in the rows
    ! left determines the components the estimate does not supply
    ! (completed_estimate).
    if (present(num_supplied)) num_supplied = 0
    if (present(supplied)) then
       if (supplied) then
          allocate(occupied(unknowns), estimate_row(unknowns), source=.false.)
          allocate(estimate_value(unknowns), source=0.0_dp)
          occupied(fixed_rows)    = .true.
          occupied(gauge_rows)    = .true.
          occupied(face_rows)     = .true.
          occupied(gauge_columns) = .true.
          occupied(face_columns)  = .true.
          do k = depth + 1, n
             do c = 1, ncells
                do f = 1, nf
                   if (this % manifold % of_time_alone(f)) cycle
                   i = at(block_graph % vertex_of(instant_moment(k), c)) + this % rule % offset_of_field(f) + 1
                   if (occupied(i)) cycle
                   estimate_row(i)   = .true.
                   estimate_value(i) = tuple(this % rule % offset_of_field(f) + 1, c, first + k - 1)
                end do
             end do
          end do
          if (present(num_supplied)) num_supplied = size(pack(estimate_row, estimate_row))
          ! a pullback, the unknown of another part of a join read on
          ! this manifold, is that part's at the first point of each
          ! moment, where this part states no law of it: the component
          ! in whose row its law would be, the value under a family that
          ! determines the derivatives and the top derivative under one
          ! that determines the values, is the estimate's there, the
          ! tuple of the instant at an instant and of the instant before
          ! at a stage of the step into the next, but where a row of the
          ! history, the gauge or a condition takes its row. The family's
          ! relations determine its other components, and the rows of
          ! the unknowns of time alone its other points. Not counted in
          ! num_supplied, which counts the fields of space.
          if (allocated(this % manifold % pulled_back)) then
             allocate(taken(unknowns), source=.false.)
             taken(fixed_rows) = .true.
             taken(gauge_rows) = .true.
             taken(face_rows)  = .true.
             do f = 1, min(nf, size(this % manifold % pulled_back))
                if (.not. this % manifold % pulled_back(f) .or. across_face(this % manifold, f)) cycle
                do k = depth + 1, n
                   do i = 0, max(s, 1) - 1
                      if (i == 0) then
                         m = instant_moment(k)
                         e = first + k - 1
                      else
                         if (.not. staged .or. k <= own) exit
                         m = stage_moment(k - 1, i)
                         e = first + k - 2
                      end if
                      j = at(block_graph % vertex_of(m, 1)) + primary(f) + 1
                      if (taken(j)) cycle
                      estimate_row(j)   = .true.
                      estimate_value(j) = tuple(primary(f) + 1, 1, e)
                   end do
                end do
             end do
          end if
          fixed_rows = [fixed_rows, pack([(i, i = 1, unknowns)], estimate_row)]
          fixed      = [fixed, pack(estimate_value, estimate_row)]
       end if
    end if
    ! the tying rows, with unknowns of time alone or on a manifold
    ! without space: the history, the family's relations, the rows of
    ! the unknowns of time alone, and the prescribed rows of one entry
    ! on their own diagonal; a prescribed row of several entries is
    ! not, though it take the row of a relation
    if (factor > 0 .or. .not. this % manifold % with_space) then
       allocate(tying(unknowns), entries(unknowns), source=.false.)
       tying(fixed_rows) = .true.
       tying(related)    = .true.
       rows_of_entries = many_to_one(of=face_rows, from=size(face_rows), to=unknowns)
       do j = 1, size(face_rows)
          if (face_columns(j) == face_rows(j)) entries(face_rows(j)) = .true.
       end do
       do j = 1, size(face_rows)
          tying(face_rows(j)) = rows_of_entries % multiplicity(face_rows(j)) == 1 .and. entries(face_rows(j))
       end do
       tying(added) = .true.
    end if
    allocate(zeros(unknowns), source=0.0_dp)
    do e = 1, size(face_rows)
       zeros(face_rows(e)) = face_constants(e)
    end do
    ! projected on the cells: each element at each moment an instance,
    ! the law in flux form tested at its quadrature points against the
    ! basis, its rules each in the row of the value's coefficient of
    ! the equation it tests
    if (allocated(this % elements)) then
       cells = this % elements % num_cells()
       nodes = this % elements % num_nodes()
       ! the instances, every element at every moment: the product of
       ! the moments and the elements
       instances = product_graph(moments, stored_directed_graph(cells, tails=[integer ::], heads=[integer ::]))
       allocate(projected % element_point(nodes + factor, nm * cells), projected % element_cell(nm * cells))
       do m = 1, nm
          do e = 1, cells
             projected % element_point(1:nodes, instances % vertex_of(m, e)) = &
                  & [(block_graph % vertex_of(m, this % elements % node(i, e)), i = 1, nodes)]
             ! the first point of the moment, where the equations of the
             ! unknowns of time alone are stated
             if (factor > 0) projected % element_point(nodes + 1, instances % vertex_of(m, e)) = block_graph % vertex_of(m, 1)
             projected % element_cell(instances % vertex_of(m, e)) = e
          end do
       end do
       projected % elements = this % elements
       if (factor > 0) call with_first_point(projected % elements)
       projected % tested   = this % tested
       allocate(projected % coefficient_row(0:this % elements % num_coefficients() - 1, nf))
       do f = 1, nf
          do k = 0, this % elements % num_coefficients() - 1
             projected % coefficient_row(k, f) = this % coefficient_component(f, k, &
                  & kinds(kind_of(f)) % primary_degree(this % rule % degree_of_field(f)))
          end do
       end do
       call this % formed_components(projected % formed)
       ! the natural load, formed once at the design where the march
       ! records it
       if (present(loads)) then
          design_values = this % points % expansion % values()
          if (loads_formed(loads, first, last, depth, nm, instant_moment, implicit_moment, design_values)) then
             call loads_copied(loads % load, projected)
          else
             call this % natural_load(first, depth, nm, instant_moment, implicit_moment, block_graph, point_positions, &
                  & projected)
             call loads_recorded(loads, first, last, depth, nm, instant_moment, implicit_moment, design_values, projected)
          end if
       else
          call this % natural_load(first, depth, nm, instant_moment, implicit_moment, block_graph, point_positions, &
               & projected)
       end if
       rule_primary = [(primary(this % tested(1, j)), j = 1, size(this % tested, 2))]
       rule = this % flux
       laws = this % rule_laws
       if (size(gauge_rows) + size(face_rows) > 0) then
          ! the gauge rows, one per moment and gauged field, read every
          ! coefficient of the moment
          gauge = stencil([gauge_rows, face_rows], [gauge_columns, face_columns], [gauge_weights, face_weights], &
               & zeros, 'prescribed')
          summed = gauge_rows(1:size(gauge_rows):max(ncells * this % elements % num_coefficients(), 1))
          if (factor > 0) then
             blk % rows = residual_operator(relations, rule, at, unknowns, stride, rule_primary, fixed_rows, &
                  & fixed, prescribed=gauge, positions=point_positions, summed_rows=summed, projected=projected, &
                  & tying=tying, laws=laws, graph=block_graph % stored_directed_graph, &
                  & rule_execution=this % rule_execution, &
                  & rule_linearization=this % rule_linearization, rule_backend=this % rule_backend, &
                  & rule_partition=this % rule_partition)
          else
             blk % rows = residual_operator(relations, rule, at, unknowns, stride, rule_primary, fixed_rows, &
                  & fixed, prescribed=gauge, positions=point_positions, summed_rows=summed, projected=projected, &
                  & laws=laws, graph=block_graph % stored_directed_graph, &
                  & rule_execution=this % rule_execution, &
                  & rule_linearization=this % rule_linearization, rule_backend=this % rule_backend, &
                  & rule_partition=this % rule_partition)
          end if
       else
          blk % rows = residual_operator(relations, rule, at, unknowns, stride, rule_primary, fixed_rows, &
               & fixed, positions=point_positions, projected=projected, laws=laws, graph=block_graph % stored_directed_graph, &
                  & rule_execution=this % rule_execution, &
                  & rule_linearization=this % rule_linearization, rule_backend=this % rule_backend, &
                  & rule_partition=this % rule_partition)
       end if
    else
       rule = this % rule
       laws = this % rule_laws
       ! at the manifold's first instant a law that reads no component
       ! of top degree reads only components the initial data fix: a
       ! datum on its unknown takes its row
       if (first == 1 .and. depth == 0 .and. allocated(this % data_rows)) then
          do f = 1, nf
             if (.not. this % data_rows(f)) cycle
             do c = 1, ncells
                if (any(face_rows == at(block_graph % vertex_of(instant_moment(1), c)) + primary(f) + 1)) cycle
                error stop 'operation_lagrangian: at the first instant the law in the row of ' &
                     & // trim(this % manifold % unknown_name(f)) // ' reads only components the initial data &
                     &fix; a datum on ' // trim(this % manifold % unknown_name(f)) // ' takes its row'
             end do
          end do
       end if
       if (size(gauge_rows) + size(face_rows) > 0) then
          gauge = stencil([gauge_rows, face_rows], [gauge_columns, face_columns], [gauge_weights, face_weights], &
               & zeros, 'prescribed')
          ! the gauge rows, one per moment and gauged field, read every
          ! cell of the moment
          blk % rows = residual_operator(relations, rule, at, unknowns, stride, primary, fixed_rows, fixed, &
               & prescribed=gauge, positions=point_positions, summed_rows=gauge_rows(1:size(gauge_rows):ncells), &
               & tying=tying, laws=laws, graph=block_graph % stored_directed_graph, &
                  & rule_execution=this % rule_execution, &
                  & rule_linearization=this % rule_linearization, rule_backend=this % rule_backend, &
                  & rule_partition=this % rule_partition)
       else
          blk % rows = residual_operator(relations, rule, at, unknowns, stride, primary, fixed_rows, fixed, &
               & positions=point_positions, tying=tying, laws=laws, graph=block_graph % stored_directed_graph, &
                  & rule_execution=this % rule_execution, &
                  & rule_linearization=this % rule_linearization, rule_backend=this % rule_backend, &
                  & rule_partition=this % rule_partition)
       end if
    end if
    ! the rows of the reactions of a gauge, at the first point of every
    ! moment after the history: each reads every point of its moment
    ! and not its own unknown (operation_gauss_seidel)
    if (allocated(this % gauge_reaction)) then
       if (any(this % gauge_reaction)) then
          allocate(reaction_rows(0))
          do m = history_last + 1, nm
             do f = 1, nf
                if (.not. this % gauge_reaction(f)) cycle
                reaction_rows = [reaction_rows, at(block_graph % vertex_of(m, 1)) + primary(f) + 1]
             end do
          end do
          blk % rows % reaction_rows = reaction_rows
       end if
    end if
    blk % rows % divided = this % instances_divided()
    blk % first      = first
    blk % last       = last
    blk % depth      = depth
    blk % num_stages = s
    blk % num_cells  = ncells
    ! the time edges whose row a fixed, gauge or face row takes state
    ! no relation there, and move nothing
    if (moving .or. pinned) then
       allocate(replaced(unknowns), source=.false.)
       replaced(fixed_rows) = .true.
       replaced(gauge_rows) = .true.
       replaced(face_rows)  = .true.
       relating = pack([(j, j = 1, time_relations)], .not. replaced(determined(1:time_relations)))
       blk % time_row          = determined(relating)
       blk % time_column       = source(relating)
       if (moving) blk % weight_derivative = derivative(relating, :, :)
       if (pinned) then
          blk % instant_first  = first - 1
          ! the orders from zero: a section assigned would have them from one
          allocate(blk % instant_weight(size(relating), size(instant_derivative, 2), &
               & 0:ubound(instant_derivative, 3), size(instant_derivative, 4)))
          blk % instant_weight = instant_derivative(relating, :, :, :)
       end if
       if (allocated(point_time_instant)) then
          call move_alloc(point_time_instant, blk % point_time_instant)
          call move_alloc(point_time_share, blk % point_time_share)
       end if
    end if
    call move_alloc(instant_moment, blk % instant_moment)
    blk % implicit_moment = implicit_moment
    blk % graph        = block_graph
    blk % stage_moment = stage_moment

    ! the estimate: the tuple at each instant; at a stage of the step
    ! into instant k + 1, the stage solved before when solved_stages,
    ! the tuple of instant k otherwise, the last stage of a family that
    ! ends on it being the instant k + 1
    allocate(blk % q(unknowns))
    if (solved_stages) then
       call blk % from_points(EVERY_MOMENT, lb, tuple, blk % q, stages)
    else
       call blk % from_points(EVERY_MOMENT, lb, tuple, blk % q)
       do k = own, n - 1
          do i = 1, s
             if (stage_moment(k, i) == blk % instant_moment(k + 1)) cycle
             do c = 1, ncells
                p = block_graph % vertex_of(stage_moment(k, i), c)
                blk % q(at(p) + 1:at(p) + stride) = tuple(:, c, first + k - 1)
                ! the values the estimate gave at the stage
                if (present(given_stages)) then
                   if (given_stages) then
                      do f = 1, nf
                         blk % q(at(p) + this % rule % offset_of_field(f) + 1) = &
                              & stages(this % rule % offset_of_field(f) + 1, c, i, first + k)
                      end do
                   end if
                end if
             end do
          end do
       end do
    end if

  contains

    !-----------------------------------------------------------------!
    ! Forms the moments as a connectivity graph, family by family of the
    ! unknowns: each family's edges at the block's top degree, of each
    ! own step's stage connectivity placed at the step's moments for the
    ! family marching by stages, of the block's connectivity placed at
    ! the instants' moments otherwise, step outer and the step's edges
    ! inner, with each edge's family and its weight with the weight's
    ! derivatives along a moving or pinned expansion, on the steps of
    ! its vertices
    !-----------------------------------------------------------------!

    subroutine moments_of()

      integer, allocatable :: tails(:), heads(:), tail_degrees(:), head_degrees(:)
      integer              :: ne, kk, jj, ns

      allocate(tails(0), heads(0), tail_degrees(0), head_degrees(0), edge_kind(0), edge_w(0))
      do q = 1, size(kinds)
         kind = kinds(q)
         if (marches_by_stages(kind, nd)) then
            connectivity = kind % stage_connectivity(nd)
            ns = n - own
         else
            connectivity = kind % block_connectivity(nd, n)
            ns = 1
         end if
         ne = connectivity % num_edges()
         if (moving) allocate(edge_d(ne * ns, this % points % expansion % order, &
              & this % points % expansion % num_expansions()))
         if (pinned) allocate(edge_i(ne * ns, n + 1, 0:this % points % expansion % order, &
              & max(1, this % points % expansion % num_expansions())))
         do kk = own, own + ns - 1
            if (ns == 1 .and. .not. marches_by_stages(kind, nd)) then
               steps = [(this % points % step(first + k - 1), k = 1, n)]
               call weights_of(scheme_weight(kind), connectivity, steps, w)
               if (moving) call weight_table(steps, [(first + k - 1, k = 1, n)], table)
               if (pinned) call instant_table(steps, [(first + k - 1, k = 1, n)], itable)
               tails = [tails, instant_moment([(connectivity % edge_tail(jj), jj = 1, ne)])]
               heads = [heads, instant_moment([(connectivity % edge_head(jj), jj = 1, ne)])]
            else
               steps = spread(this % points % step(first + kk), 1, s + 1)
               call weights_of(scheme_weight(kind), connectivity, steps, w)
               if (moving) call weight_table(steps, spread(first + kk, 1, s + 1), table)
               if (pinned) call instant_table(steps, spread(first + kk, 1, s + 1), itable)
               tails = [tails, [(moment_of(connectivity % edge_tail(jj), kk), jj = 1, ne)]]
               heads = [heads, [(moment_of(connectivity % edge_head(jj), kk), jj = 1, ne)]]
            end if
            if (moving) edge_d((kk - own) * ne + 1:(kk - own + 1) * ne, :, :) = table
            if (pinned) edge_i((kk - own) * ne + 1:(kk - own + 1) * ne, :, :, :) = itable
            tail_degrees = [tail_degrees, [(connectivity % tail_degree(jj), jj = 1, ne)]]
            head_degrees = [head_degrees, [(connectivity % head_degree(jj), jj = 1, ne)]]
            edge_kind    = [edge_kind, spread(q, 1, ne)]
            edge_w       = [edge_w, w]
         end do
      end do
      moments = connectivity_graph(nm, tails, heads, tail_degrees, head_degrees)

    end subroutine moments_of

    !-----------------------------------------------------------------!
    ! Returns the moment of an unknown of the block: the moment of the
    ! point whose tuple it is a component of
    !-----------------------------------------------------------------!

    pure integer function moment_of_unknown(u)

      integer, intent(in) :: u

      moment_of_unknown = block_graph % member(FIRST_FACTOR, unknowns_graph % member(FIRST_FACTOR, u))

    end function moment_of_unknown

    !-----------------------------------------------------------------!
    ! Returns whether an edge of the moments relates a field: the
    ! field's degree reaches the degrees at both its ends, and the
    ! degree determined is not the field's primary degree, the law's
    ! row, so that a field of degree zero has no row of the family
    !-----------------------------------------------------------------!

    pure logical function reads_field(em, f)

      integer, intent(in) :: em, f

      reads_field = moments % head_degree(em) <= this % rule % degree_of_field(f) &
           & .and. moments % tail_degree(em) <= this % rule % degree_of_field(f) &
           & .and. moments % head_degree(em) /= kinds(kind_of(f)) % primary_degree(this % rule % degree_of_field(f)) &
           & .and. edge_kind(em) == kind_of(f)

    end function reads_field

    !-----------------------------------------------------------------!
    ! Returns the moment of vertex v of the stage connectivity of the
    ! step into instant k + 1
    !
    !      vertex   1                 2 .. s + 1
    !      moment   the instant       the stages, the last the
    !               behind            instant ahead
    !-----------------------------------------------------------------!

    pure integer function moment_of(v, k)

      integer, intent(in) :: v, k

      if (v == 1) then
         moment_of = instant_moment(k)
      else
         moment_of = stage_moment(k, v - 1)
      end if

    end function moment_of

    !-----------------------------------------------------------------!
    ! Returns table(j, o, d), the o-th derivative along the expansion d
    ! of the weight of edge j of the connectivity: the step at vertex
    ! v that ending at instant step_of(v), moving as the difference of
    ! its instants; the steps seeded on the singletons of the order's
    ! directions, so that the full subset of o of them is the o-th
    ! derivative
    !-----------------------------------------------------------------!

    subroutine weight_table(steps, step_of, table)

      real(dp)             , intent(in)  :: steps(:)
      integer              , intent(in)  :: step_of(:)
      real(dp), allocatable, intent(out) :: table(:,:,:)

      real(dp), allocatable :: seeds(:,:), terms(:,:), motion(:)
      integer               :: order, d, o, mask, v

      order = this % points % expansion % order
      allocate(table(connectivity % num_edges(), order, this % points % expansion % num_expansions()))
      allocate(seeds(size(steps), 2**order - 1))
      do d = 1, this % points % expansion % num_expansions()
         motion = step_seeds(this % points, d)
         seeds  = 0.0_dp
         do mask = 1, 2**order - 1
            if (popcnt(mask) /= 1) cycle
            do v = 1, size(steps)
               seeds(v, mask) = motion(step_of(v))
            end do
         end do
         call weights_terms(scheme_weight(kind), connectivity, steps, seeds, terms)
         do o = 1, order
            table(:, o, d) = terms(:, 2**o - 1)
         end do
      end do

    end subroutine weight_table

    !-----------------------------------------------------------------!
    ! Returns itable(j, a, k, d), the derivative in the instant
    ! first - 2 + a, a = 1 .. n + 1 the instants first - 1 .. last, of
    ! the k-th derivative along the expansion d of edge j's weight; the
    ! steps seeded on the singletons of the order's directions with
    ! their derivatives along d, and on one direction more with their
    ! derivative in the instant, one where the step ends at it, minus
    ! one where it begins there; the step ending at the first instant,
    ! zero, has none
    !
    !      the step   t_(a-1) --- t_a --- t_(a+1)
    !      d h / d t_a       +1         -1
    !-----------------------------------------------------------------!

    subroutine instant_table(steps, step_of, itable)

      real(dp)             , intent(in)  :: steps(:)
      integer              , intent(in)  :: step_of(:)
      real(dp), allocatable, intent(out) :: itable(:,:,:,:)

      real(dp), allocatable :: seeds(:,:), terms(:,:), motion(:)
      integer               :: order, d, a, k, mask, v, instant

      order = this % points % expansion % order
      allocate(itable(connectivity % num_edges(), n + 1, 0:order, &
           & max(1, this % points % expansion % num_expansions())), source=0.0_dp)
      allocate(seeds(size(steps), 2**(order + 1) - 1))
      do d = 1, size(itable, 4)
         motion = step_seeds(this % points, d)
         do a = 1, n + 1
            instant = first - 2 + a
            if (instant < 1) cycle
            seeds = 0.0_dp
            do mask = 1, 2**(order + 1) - 1
               if (popcnt(mask) /= 1) cycle
               do v = 1, size(steps)
                  if (step_of(v) < 2) cycle
                  if (mask == 2**order) then
                     seeds(v, mask) = merge(1.0_dp, 0.0_dp, step_of(v) == instant) &
                          & - merge(1.0_dp, 0.0_dp, step_of(v) == instant + 1)
                  else
                     seeds(v, mask) = motion(step_of(v))
                  end if
               end do
            end do
            call weights_terms(scheme_weight(kind), connectivity, steps, seeds, terms)
            do k = 0, order
               itable(:, a, k, d) = terms(:, 2**k - 1 + 2**order)
            end do
         end do
      end do

    end subroutine instant_table

  end subroutine block_rows

  !===================================================================!
  ! Returns the derivative of every step along the expansion d: the
  ! difference of the derivatives of the instants it joins, zero at
  ! the first instant, which no step ends at
  !
  !      motion(k) = t_k' - t_(k-1)',   motion(1) = 0
  !===================================================================!

  pure function step_seeds(points, d) result(motion)

    type(discrete_manifold), intent(in) :: points
    integer                , intent(in) :: d
    real(dp), allocatable               :: motion(:)

    real(dp), allocatable :: v(:)
    integer               :: k

    v = points % expansion % instant_seed(d, points % num_instants())
    allocate(motion(size(v)), source=0.0_dp)
    do k = 2, size(v)
       motion(k) = v(k) - v(k - 1)
    end do

  end function step_seeds

  !===================================================================!
  ! Sets the rows' inputs at the block's q, by which their jacobian is
  ! formed there, and the image of every point of the block
  !===================================================================!

  subroutine block_inputs(this, blk)

    class(discretization)     , intent(in)    :: this
    type(chain_block)         , intent(inout) :: blk

    real(dp), allocatable :: y(:)

    call rows_evaluated(blk % rows, this % rows_design(blk % rows), blk % q, y, blk % inputs)
    blk % owner = this % point_owners(blk)

  end subroutine block_inputs

  !===================================================================!
  ! Solves one block: its rows formed at the tuples of column zero, and
  ! solved as one system of rows
  !===================================================================!

  subroutine solve_block(this, scheme, first, last, depth, rows_along, lb, tuple, stages, expand, converged, by, &
       & given_stages)
    type(discrete_minimizer)  , intent(in), optional  :: by

    class(discretization)     , intent(in)            :: this
    type(family)              , intent(in)            :: scheme
    integer                   , intent(in)            :: first, last, depth
    type(stencil)             , intent(in)            :: rows_along(:,:)
    type(lower_bounds)        , intent(in)            :: lb
    real(dp)                  , intent(inout)         :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    logical                   , intent(in), optional  :: expand
    logical                   , intent(out), optional :: converged
    logical                   , intent(in), optional  :: given_stages

    type(chain_block)     :: blk
    real(dp), allocatable :: predicted(:,:), completed(:)
    integer               :: m, c, k, oldest
    logical               :: met

    if (verbosity >= 1) then
       print '(a,a,a,i0,a,i0,a,es12.4,a,es12.4,a,i0,a)', 'block  ', trim(scheme % name()), '  instants ', first, &
            & '..', last, '  t = ', this % points % instant(first), ' .. ', this % points % instant(last), &
            & '  history ', depth, ' instants'
    end if
    ! from the estimate, its components completed before the block's
    ! rows are formed, one block's rows at a time; continued, every
    ! moment after the history starts from the tuple of the last
    ! instant of the history, extrapolated to the block's last instant
    ! by the start stated (extrapolated), through the instants of the
    ! history after the first, where the block's family wrote them
    ! (continues_history)
    met = .false.
    if (.not. this % continues_history(scheme, first, depth)) then
       call this % completed_estimate(scheme, first, last, depth, rows_along, lb, tuple(:, :, :, 0), &
            & stages(:, :, :, :, 0), completed, met, by=by)
    end if
    call this % block_rows(scheme, first, last, depth, rows_along, lb, tuple(:, :, :, 0), stages(:, :, :, :, 0), &
         & .false., blk, given_stages=given_stages)
    if (met) blk % q = completed
    if (this % continues_history(scheme, first, depth)) then
       associate (stride => this % rule % num_components())
         predicted = tuple(:, :, first + depth - 1, 0)
         oldest    = max(first, first + depth - 3, 2)
         call this % extrapolated(tuple(:, :, oldest:first + depth - 1, 0), &
              & [(this % points % instant(k), k = oldest, first + depth - 1)], this % points % instant(last), predicted)
         do m = blk % instant_moment(depth) + 1, blk % graph % num_factor_vertices(FIRST_FACTOR)
            do c = 1, blk % num_cells
               blk % q(blk % tuple_at(m, c) + 1:blk % tuple_at(m, c) + stride) = predicted(:, c)
            end do
         end do
       end associate
    end if
    call this % solve_rows(blk, lb, tuple, stages, expand, converged, by=by)

  end subroutine solve_block

  !===================================================================!
  ! Completes the estimate of a block whose nodes store coefficients
  ! the estimate does not supply, the derivatives of the vertex jets,
  ! which it gives zero: the block's rows with the components it
  ! supplies fixed, the value of every field of space at the block's
  ! own instants (block_rows, supplied), solved by the minimizer of by
  ! or the rows' default, the law in the rows left determining every
  ! other component, as the initial data fix the values at the
  ! manifold's first instant and the law the rest of the jet. Its
  ! solution, completed, is the block's estimate, from which Newton
  ! begins near the solution and stops at its tolerance relative to a
  ! first residual of the scale of the error rather than of the law;
  ! met is false where the conditions take every component the
  ! estimate supplies, or the solve does not converge, and the
  ! estimate is then as it was. It is formed and solved before the
  ! block's own rows, so that the rows of one block are formed at a
  ! time.
  !
  !      fixed     u                          the estimate's, at each node
  !      solved    u_x, u_y, u_xx, ...        the law's
  !                and the rates
  !===================================================================!

  subroutine completed_estimate(this, scheme, first, last, depth, rows_along, lb, tuple, stages, completed, met, by)

    class(discretization)     , intent(in)           :: this
    type(family)              , intent(in)           :: scheme
    integer                   , intent(in)           :: first, last, depth
    type(stencil)             , intent(in)           :: rows_along(:,:)
    type(lower_bounds)        , intent(in)           :: lb
    real(dp)                  , intent(in)           :: tuple(:,:,lb % instant:), stages(:,:,:,lb % stage:)
    real(dp), allocatable     , intent(out)          :: completed(:)
    logical                   , intent(out)          :: met
    type(discrete_minimizer)  , intent(in), optional :: by

    type(chain_block) :: estimated
    integer           :: num_supplied

    met = .false.
    if (.not. allocated(this % elements)) return
    if (this % elements % num_coefficients() == 1) return
    call this % block_rows(scheme, first, last, depth, rows_along, lb, tuple, stages, .false., estimated, &
         & supplied=.true., num_supplied=num_supplied)
    ! the conditions take every row the estimate supplies
    if (num_supplied == 0) return
    if (verbosity >= 1) print '(a)', 'the estimate completed: its values fixed, the components they leave solved'
    completed = estimated % q
    call this % solved(estimated % rows, estimated, completed, met, by=by)

  end subroutine completed_estimate

  !===================================================================!
  ! Solves one system of rows, a block's or the point manifold's:
  ! Newton from the estimate, the block's own instants and the stages
  ! of its steps written to column zero, the stages retained for the
  ! adjoint, which linearizes the block at its solution; then every
  ! column above, expansion by expansion and order by order. With
  ! converged present, a Newton iteration that does not converge
  ! returns it false and forms no column.
  !
  !      Newton on the rows                --> column 0
  !      d = 1, 2, ...,  m = 1 .. order    --> column(d, m)
  !===================================================================!

  subroutine solve_rows(this, blk, lb, tuple, stages, expand, converged, by)
    type(discrete_minimizer)  , intent(in), optional  :: by

    class(discretization)     , intent(in)            :: this
    type(chain_block)         , intent(inout)         :: blk
    type(lower_bounds)        , intent(in)            :: lb
    real(dp)                  , intent(inout)         :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    logical                   , intent(in), optional  :: expand
    logical                   , intent(out), optional :: converged

    integer :: d, m

    call this % solved(blk % rows, blk, blk % q, converged, by=by)
    if (present(converged)) then
       if (.not. converged) return
    end if
    call blk % to_points(OWN_MOMENTS, lb, blk % q, tuple(:, :, :, 0), stages(:, :, :, :, 0))

    if (this % points % expansion % order == 0) return
    if (present(expand)) then
       if (.not. expand) return
    end if
    call this % block_inputs(blk)
    do d = 1, this % points % expansion % num_expansions()
       if (.not. this % expansion_owned(d)) cycle
       do m = 1, this % points % expansion % order
          if (verbosity >= 1) print '(a,i0,a,i0)', 'expansion ', d, ' along the design, order ', m
          call this % expansion_order(blk, lb, d, m, tuple, stages, by=by)
       end do
    end do

  end subroutine solve_rows

  !===================================================================!
  ! Solves one order of the expansion of a block: the m-th derivative
  ! of the block's unknowns along the expansion d is the solution of
  ! A x = b, A the block's jacobian at its solution and b the m-th
  ! derivative along d of the rows with the m-th derivative of the
  ! state left out, negated
  !
  !      d^m/dnu^m R(q(nu), nu) = 0   -->   A q^(m) = b
  !
  ! at the row of an equation, by the jet arithmetic on the derivatives
  ! of lower order and the design; at the fixed row of a history
  ! instant, the derivative solved before; at the fixed row of a face
  ! condition, the m-th derivative of the value it states; zero at the
  ! rows along time and space, which are linear in the state. The
  ! derivatives below m are read from their columns of the tuples and
  ! of the stages, the m-th at the history instants from its own, and
  ! the solution is written to that column at the block's own instants
  ! and at the stages of its steps.
  !===================================================================!

  subroutine expansion_order(this, blk, lb, d, m, tuple, stages, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discretization)     , intent(in)           :: this
    type(chain_block)         , intent(in)           :: blk
    type(lower_bounds)        , intent(in)           :: lb
    integer                   , intent(in)           :: d, m
    real(dp)                  , intent(inout)        :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)

    type(residual_operator) :: lin
    real(dp), allocatable   :: rhs(:), x(:)
    integer                 :: unknowns, column

    unknowns = size(blk % q)
    column   = this % points % expansion % column(d, m)
    call this % expansion_source(blk, lb, d, m, tuple, stages, rhs)
    lin = blk % rows % linearize(blk % rows % unknown_graph(), blk % rows % bind(blk % inputs), rhs, &
         & transposed=.false., version_number=blk % rows % version())
    allocate(x(unknowns), source=0.0_dp)
    call this % solved(lin, blk, x, by=by)
    call blk % to_points(OWN_MOMENTS, lb, x, tuple(:, :, :, column), stages(:, :, :, :, column))

  end subroutine expansion_order

  !===================================================================!
  ! Returns the right side b of one order of the expansion of a block,
  ! as expansion_order states it: on the block's rows at the tuple of
  ! column zero, the derivatives below m read from their columns of the
  ! tuples and of the stages, the m-th at the history instants from its
  ! own. At a state that is the rows' zero, A x = b gives the m-th
  ! derivative of the state; at any other, A x - b is the m-th
  ! derivative of the rows themselves, x the state's.
  !
  !      the rows of the equations   design_source and time_source
  !      the history rows            the m-th column there
  !      the face rows               the m-th derivative of the value
  !                                  stated, or projected, of the datum
  !===================================================================!

  subroutine expansion_source(this, blk, lb, d, m, tuple, stages, rhs)

    class(discretization)     , intent(in)  :: this
    type(chain_block)         , intent(in)  :: blk
    type(lower_bounds)        , intent(in)  :: lb
    integer                   , intent(in)  :: d, m
    real(dp)                  , intent(in)  :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    real(dp), allocatable     , intent(out) :: rhs(:)

    real(dp), allocatable :: jets(:,:), slopes(:), values(:), seed(:)
    integer , allocatable :: columns(:)
    real(dp)              :: given
    integer               :: unknowns, column, o, c, base, j, i, instant, row

    unknowns = size(blk % q)
    values   = this % points % expansion % values()
    seed     = this % points % expansion % seed(d)

    allocate(jets(unknowns, 0:m - 1), rhs(unknowns), source=0.0_dp)
    jets(:, 0) = blk % q
    do o = 1, m - 1
       column = this % points % expansion % column(d, o)
       call blk % from_points(EVERY_MOMENT, lb, tuple(:, :, :, column), jets(:, o), stages(:, :, :, :, column))
    end do
    column = this % points % expansion % column(d, m)
    call design_source(blk % rows, jets, m, values, seed, blk % owner, this % divides_points(), rhs, &
         & point_time_rates(blk, this % points, d))
    call time_source(blk, d, m, jets, rhs, transposed=.false.)
    call blk % from_points(HISTORY_MOMENTS, lb, tuple(:, :, :, column), rhs)
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_face()) cycle
       instant = this % face_instant(this % condition(j) % manifold % face_value)
       if (instant < blk % first + blk % depth .or. instant > blk % last) cycle
       if (allocated(this % elements)) then
          ! projected: the derivative of each row's datum is the
          ! integral of the derivative of the condition's against the
          ! row's basis function
          do i = 1, size(this % condition(j) % equation)
             call this % projected_datum(j, this % condition(j) % equation(i), instant, m, values, seed, blk, rhs)
          end do
          cycle
       end if
       do i = 1, size(this % condition(j) % equation)
          do c = 1, blk % num_cells
             call this % face_relation(this % condition(j) % equation(i), values, &
                  & this % points % position(this % points % point_of(instant, c)), columns, slopes, given, row)
             base = blk % tuple_at(this % face_row_moment(instant, blk % first, blk % last, blk % depth, &
                  & blk % instant_moment), c)
             rhs(base + row + 1) = stated_derivative( &
                  & this % condition(j) % equation(i), m, values, seed, &
                  & this % points % position(this % points % point_of(instant, c)))
          end do
       end do
    end do

  end subroutine expansion_source

  !===================================================================!
  ! Forms the wavefront over the blocks and the orders: on a manifold
  ! of time alone with one expansion, when the images number the orders
  ! plus one, image m + 1 forms order m of every block, one block
  ! behind image m. Order m of block b reads the state of block b and
  ! the orders below m, into their columns, from the images that formed
  ! them, and its own order m at the block's history instants, formed
  ! at the block before; each block ends with a rendezvous with the
  ! next image, so that every image works while the others do. The one
  ! expansion's column m is its order m. At the end every image has
  ! column zero and its own order's column, the others above zero set
  ! to zero, for the sum over the images that minimize takes.
  !
  !      wave       1    2    3    4    ...
  !      image 1    b1   b2   b3   b4         the state
  !      image 2         b1   b2   b3         order 1
  !      image 3              b1   b2         order 2
  !===================================================================!

  subroutine wavefront_expansion(this, rows_along, tuple, stages, by, given_stages)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discretization)     , intent(in)           :: this
    type(stencil)             , intent(in)           :: rows_along(:,:)
    real(dp)                  , intent(inout)        :: tuple(:,:,:,0:), stages(:,:,:,:,0:)
    logical                   , intent(in), optional :: given_stages

    real(dp), allocatable :: tuple_co(:,:,:,:)[:], stages_co(:,:,:,:,:)[:]
    type(chain_block)     :: blk
    integer               :: m, me, b, first, last, depth, o, s, order

    order = this % points % expansion % order
    me    = this_image()
    m     = me - 1

    allocate(tuple_co(size(tuple, 1), size(tuple, 2), size(tuple, 3), 0:order)[*])
    allocate(stages_co(size(stages, 1), size(stages, 2), size(stages, 3), size(stages, 4), 0:order)[*])
    tuple_co  = 0.0_dp
    stages_co = 0.0_dp

    do b = 1, this % schemes % num_blocks()
       call this % block_extent(b, first, last, depth)
       associate (scheme => this % schemes % scheme(b))
         s = 0
         if (marches_by_stages(scheme, top_degree(this % rule, this % manifold % num_unknowns) + 1)) then
            s = scheme % num_stages()
         end if
         if (m == 0) then
            ! the state, published to the image of order one
            call this % solve_block(scheme, first, last, depth, rows_along, origin, tuple, stages, expand=.false., by=by, &
                 & given_stages=given_stages)
         else
            sync images(me - 1)
            do o = 0, m - 1
               tuple(:, :, first:last, o) = tuple_co(:, :, first:last, o)[o + 1]
               if (s > 0) stages(:, :, 1:s, first + 1:last, o) = stages_co(:, :, 1:s, first + 1:last, o)[o + 1]
            end do
            if (verbosity >= 1) print '(a,i0,a,i0,a,i0)', 'wavefront: image ', me, ' forms order ', m, ' of block ', b
            call this % block_rows(scheme, first, last, depth, rows_along, origin, tuple(:, :, :, 0), &
                 & stages(:, :, :, :, 0), .true., blk)
            call this % block_inputs(blk)
            call this % expansion_order(blk, origin, 1, m, tuple, stages, by=by)
         end if
         tuple_co(:, :, first + depth:last, m) = tuple(:, :, first + depth:last, m)
         if (s > 0) stages_co(:, :, 1:s, first + 1:last, m) = stages(:, :, 1:s, first + 1:last, m)
         if (me < num_images()) sync images(me + 1)
       end associate
    end do
    ! the columns of the other orders, read from the other images, left
    ! to the sum
    do o = 1, order
       if (o == m) cycle
       tuple(:, :, :, o)     = 0.0_dp
       stages(:, :, :, :, o) = 0.0_dp
    end do
    sync all

  end subroutine wavefront_expansion

  !===================================================================!
  ! Returns whether the blocks and the orders are pipelined over the
  ! images: a chain on a manifold of time alone, one expansion, and as
  ! many images as orders plus one
  !===================================================================!

  function pipelined(this)

    class(discretization)     , intent(in) :: this
    logical                                :: pipelined

    integer :: order

    order = this % points % expansion % order
    pipelined = this % with_chain .and. this % alone_in_time() .and. order >= 1 &
         & .and. this % points % expansion % num_expansions() == 1 .and. num_images() == order + 1

  end function pipelined

  !===================================================================!
  ! Forms the wavefront in reverse over the blocks and the orders of
  ! the adjoint: image o + 1 forms order o of the multipliers of every
  ! block from the last, one block behind image o. Order o of block b
  ! reads the multipliers of the orders below o at block b from the
  ! images that formed them, and its own order at the block's history
  ! rows from block b + 1, formed before; the reactions of the orders
  ! below enter the design conditions' multipliers. Every image leaves
  ! the multipliers of the other orders zero, for the sum over the
  ! images the sweep takes.
  !
  !      wave       1    2    3    ...
  !      image 1    bB   bB-1 bB-2        order 0
  !      image 2         bB   bB-1        order 1
  !===================================================================!

  subroutine wavefront_adjoint(this, rows_along, tuple, stages, gradient, stage_node, &
       & adjoint, incoming, reaction, gauge, in_design, by)
    type(discrete_minimizer)  , intent(in), optional :: by

    class(discretization)     , intent(in)           :: this
    type(stencil)             , intent(in)           :: rows_along(:,:)
    real(dp)                  , intent(in)           :: tuple(:,:,:,0:), stages(:,:,:,:,0:)
    real(dp)                  , intent(in)           :: gradient(:,:,0:)
    integer                   , intent(in)           :: stage_node(:,:,:)
    real(dp)                  , intent(inout)        :: adjoint(:,:,:,0:), incoming(:,:,:,0:), reaction(:,:,0:)
    real(dp)                  , intent(inout)        :: gauge(:,:,0:), in_design(:,0:)

    real(dp), allocatable :: mu_co(:,:,:)[:], smu_co(:,:,:,:)[:], reaction_co(:,:,:)[:]
    real(dp), allocatable :: below(:,:,:), stages_below(:,:,:,:)
    type(chain_block)     :: blk
    real(dp), allocatable :: jets(:,:), mu(:,:), x(:)
    logical , allocatable :: gauged(:)
    integer               :: o, me, b, first, last, depth, j, s, stride, ncells, ninst, order, smax

    stride = this % rule % num_components()
    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    order  = this % points % expansion % order
    smax   = size(stages, 3)
    me     = this_image()
    o      = me - 1
    gauged = this % gauged_unknowns()

    allocate(mu_co(stride, ncells, ninst)[*], smu_co(stride, ncells, smax, ninst)[*])
    allocate(reaction_co(ncells, size(reaction, 2), 0:order)[*])
    mu_co = 0.0_dp
    smu_co = 0.0_dp
    reaction_co = 0.0_dp
    allocate(below(stride, ncells, ninst), stages_below(stride, ncells, smax, ninst), source=0.0_dp)

    do b = this % schemes % num_blocks(), 1, -1
       call this % block_extent(b, first, last, depth)
       if (o > 0) sync images(me - 1)
       if (verbosity >= 1) print '(a,i0,a,i0,a,i0)', 'wavefront: image ', me, ' forms the adjoint of order ', o, &
            & ' of block ', b
       call this % block_rows(this % schemes % scheme(b), first, last, depth, rows_along, origin, tuple(:, :, :, 0), &
            & stages(:, :, :, :, 0), .true., blk)
       call this % block_inputs(blk)
       s = blk % num_stages
       ! the jets of the state to order o, and the multipliers of the
       ! orders below at the block's own moments, from the images that
       ! formed them
       allocate(jets(size(blk % q), 0:o), mu(size(blk % q), 0:o), source=0.0_dp)
       jets(:, 0) = blk % q
       do j = 1, o
          call blk % from_points(EVERY_MOMENT, origin, tuple(:, :, :, j), jets(:, j), stages(:, :, :, :, j))
          below(:, :, first + depth:last) = mu_co(:, :, first + depth:last)[j]
          if (s > 0) stages_below(:, :, 1:s, first + 1:last) = smu_co(:, :, 1:s, first + 1:last)[j]
          call blk % from_points(OWN_MOMENTS, origin, below, mu(:, j - 1), stages_below)
          reaction(:, :, j - 1) = reaction_co(:, :, j - 1)[j]
       end do
       call this % adjoint_order(origin, blk, o, 1, jets, mu(:, 0:max(o - 1, 0)), gradient, stage_node, incoming, x, by=by)
       mu(:, o) = x
       call blk % to_points(OWN_MOMENTS, origin, x, below, stages_below)
       mu_co(:, :, first + depth:last) = below(:, :, first + depth:last)
       if (s > 0) smu_co(:, :, 1:s, first + 1:last) = stages_below(:, :, 1:s, first + 1:last)
       call this % multipliers_of_order(blk, o, 1, gauged, jets, mu, adjoint, gauge, reaction, in_design)
       reaction_co(:, :, o) = reaction(:, :, o)
       deallocate(jets, mu, x)
       if (me < num_images()) sync images(me + 1)
    end do
    ! the reactions of the other orders, read from the other images,
    ! left to the sum
    do j = 0, order
       if (j /= o) reaction(:, :, j) = 0.0_dp
    end do
    sync all

  end subroutine wavefront_adjoint

  !===================================================================!
  ! Adds the source of the rows along time where the instants move:
  ! each row q(row) - w q(column) of a block's family, its weight w a
  ! function of the steps. Its m-th derivative along the expansion d
  ! with the m-th derivative of the state left out is minus the sum
  ! over j = 1..m of binomial(m, j) times the j-th derivative of w
  ! times the (m - j)-th of q(column); negated, it is added to the
  ! forward source at the row.
  !
  !      C(m, 1) w' q^(m-1) + C(m, 2) w'' q^(m-2) + ...
  !        + C(m, m) w^(m) q
  !
  ! Transposed, the same sum of the multiplier at the row is added to
  ! the adjoint source at the column. The product rule on symmetric
  ! subsets forms the sum, the weight's value standing at zero, since
  ! it multiplies the derivative left out.
  !===================================================================!

  subroutine time_source(blk, d, m, jets, b, transposed)

    type(chain_block), intent(in)    :: blk
    integer          , intent(in)    :: d, m
    real(dp)         , intent(in)    :: jets(:,0:)
    real(dp)         , intent(inout) :: b(:)
    logical          , intent(in)    :: transposed

    integer :: e, read_at, row

    if (.not. allocated(blk % weight_derivative)) return
    do e = 1, size(blk % time_row)
       read_at = blk % time_column(e)
       row     = blk % time_row(e)
       if (transposed) then
          read_at = blk % time_row(e)
          row     = blk % time_column(e)
       end if
       b(row) = b(row) + product_derivative([0.0_dp, blk % weight_derivative(e, 1:m, d)], [jets(read_at, 0:m - 1), 0.0_dp])
    end do

  end subroutine time_source

  !===================================================================!
  ! Returns the o-th derivative of a product by Leibniz's rule on the
  ! jets, from its factors' derivatives of the orders 0 to o
  !===================================================================!

  pure real(dp) function product_derivative(a, b)

    real(dp), intent(in) :: a(0:), b(0:)

    product_derivative = mixed_partial(symmetric_terms(a(0), a(1:), ubound(a, 1)) * symmetric_terms(b(0), b(1:), ubound(a, 1)))

  end function product_derivative

  !===================================================================!
  ! Returns the derivative along the expansion d of the time of every
  ! point of a block, where its laws read the time: the sum of the
  ! derivatives of the point's instants weighed by their shares. The
  ! time of a point is affine in its instants, and so its derivatives
  ! of the second order and above are zero. Empty where the block's
  ! points keep their times, or along no expansion.
  !
  !      t_p' = (1 - c_i) t_(k-1)' + c_i t_k'
  !===================================================================!

  pure function point_time_rates(blk, points, d) result(rates)

    type(chain_block)      , intent(in) :: blk
    type(discrete_manifold), intent(in) :: points
    integer                , intent(in) :: d
    real(dp), allocatable               :: rates(:)

    real(dp), allocatable :: v(:)
    integer               :: p, l

    if (.not. allocated(blk % point_time_instant)) then
       allocate(rates(0))
       return
    end if
    allocate(rates(size(blk % point_time_instant, 2)), source=0.0_dp)
    if (d < 1 .or. .not. allocated(points % expansion % instants)) return
    v = points % expansion % instant_seed(d, points % num_instants())
    do p = 1, size(rates)
       do l = 1, 2
          if (blk % point_time_instant(l, p) < 1) cycle
          rates(p) = rates(p) + blk % point_time_share(l, p) * v(blk % point_time_instant(l, p))
       end do
    end do

  end function point_time_rates

  !===================================================================!
  ! Returns the time of a point as a quantity over width directions
  ! whose first derivative on each of the first order is its rate and
  ! whose higher derivatives are zero, the time affine in the instants
  !===================================================================!

  pure function moving_time(time, rate, order, width) result(jet)

    real(dp), intent(in)   :: time, rate
    integer , intent(in)   :: order, width
    type(derivative_terms) :: jet

    real(dp) :: unit(order)

    unit = 0.0_dp
    if (order > 0) unit(1) = rate
    jet = symmetric_terms(time, unit, width)

  end function moving_time

  !===================================================================!
  ! Returns the o-th derivative along the expansion d of the sum over
  ! the equation rows not fixed of the multiplier times the rule's
  ! partial in the time, each into the instants the point's time is
  ! a share of: at order zero by the reverse pass of every rule; above,
  ! from one evaluation on the jets over o + 1 directions, the last
  ! seeded on the time, the time itself moving with the instants along
  ! the first o (rates).
  !
  !      total(a) = d^o sum_p ( mu_p dR_p/dt ) dt_p/dt_a,
  !      dt_p/dt_(k-1) = 1 - c_i,  dt_p/dt_k = c_i
  !===================================================================!

  function time_products(blk, jets, mu, o, values, seed, rates, num_instants, divided) result(total)

    type(chain_block)      , intent(in) :: blk
    real(dp)               , intent(in) :: jets(:,0:), mu(:,0:)
    integer                , intent(in) :: o
    real(dp)               , intent(in) :: values(:), seed(:)
    real(dp)               , intent(in) :: rates(:)
    integer                , intent(in) :: num_instants
    logical                , intent(in) :: divided
    real(dp), allocatable               :: total(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r, time
    real(dp), allocatable               :: partial(:), g(:), gd(:), gx(:), x(:)
    logical , allocatable               :: is_fixed(:)
    real(dp)                            :: value, product
    integer                             :: deg, npts, j, p, c, k, l, row

    allocate(total(num_instants), source=0.0_dp)
    associate (rows => blk % rows)
      is_fixed = rows % fixed_indicator()
      deg      = rows % stride()
      npts     = size(rows % at)
      allocate(partial(0:o), q(0:deg - 1), g(0:deg - 1), gd(size(values)), x(0:deg - 1), &
           & gx(size(rows % point_positions, 1)))
      design = design_terms(values, seed, o, o + 1)
      do j = 1, rows % laws
         do p = 1, npts
            if (blk % owner(p) /= this_image()) cycle
            row = rows % at(p) + rows % primary(j) + 1
            if (is_fixed(row)) cycle
            if (o == 0) then
               x = jets(rows % at(p) + 1:rows % at(p) + deg, 0)
               call rows % rules(j) % gradient_at(x, values, value, g, rows % point_positions(:, p), g_design=gd, &
                    & g_position=gx)
               product = mu(row, 0) * gx(1)
            else
               do c = 0, deg - 1
                  q(c) = symmetric_terms(jets(rows % at(p) + c + 1, 0), jets(rows % at(p) + c + 1, 1:o), o + 1)
               end do
               time = moving_time(rows % point_positions(1, p), rates(p), o, o + 1)
               call time % set_coefficient(2**o, 1.0_dp)
               r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p), time_jet=time)
               do k = 0, o
                  partial(k) = coefficient(r, 2**k - 1 + 2**o)
               end do
               product = product_derivative(mu(row, 0:o), partial)
            end if
            do l = 1, 2
               if (blk % point_time_instant(l, p) < 1) cycle
               total(blk % point_time_instant(l, p)) = total(blk % point_time_instant(l, p)) &
                    & + blk % point_time_share(l, p) * product
            end do
         end do
      end do
      if (divided) then
         call rows % over_images % co_sum([total], into=total, proportions=[1.0_dp])
      end if
    end associate

  end function time_products

  !===================================================================!
  ! Adds the m-th derivative along the design coordinate d of every
  ! equation row at the points not fixed, with the m-th derivative of
  ! the state left out, negated: each component of a point's tuple
  ! enters as the quantity whose k-th derivative is the k-th jet
  ! coefficient for k below m and zero at m, the coordinate d as the
  ! quantity with derivative one; the coefficient of the full subset of
  ! m directions is the m-th derivative by the product rule on subsets.
  ! Each image forms the rows of the points it owns, summed over the
  ! images where the points are divided among them (divided).
  !
  !      q(c) = [ q_c, q_c', ..., q_c^(m-1), 0 ]  along d
  !===================================================================!

  subroutine design_source(rows, jets, m, values, seed, owner, divided, b, rates)

    type(residual_operator), intent(in)    :: rows
    real(dp)               , intent(in)    :: jets(:,0:)
    integer                , intent(in)    :: m
    real(dp)               , intent(in)    :: values(:), seed(:)
    integer                , intent(in)    :: owner(:)
    logical                , intent(in)    :: divided
    real(dp)               , intent(inout) :: b(:)
    ! the derivative of each point's time along the expansion, where
    ! the laws read the time and the instants move; empty, none moves
    real(dp)               , intent(in)    :: rates(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r
    logical , allocatable               :: is_fixed(:)
    real(dp), allocatable               :: source(:)
    integer                             :: deg, npts, j, p, c, k, row

    if (allocated(rows % projected)) then
       call projected_design_source(rows, jets, m, values, seed, owner, divided, b)
       return
    end if
    is_fixed = rows % fixed_indicator()
    deg      = rows % stride()
    npts     = size(rows % at)
    design   = design_terms(values, seed, m, m)
    allocate(q(0:deg - 1))
    allocate(source(size(b)), source=0.0_dp)
    do j = 1, rows % laws
       do p = 1, npts
          if (owner(p) /= this_image()) cycle
          row = rows % at(p) + rows % primary(j) + 1
          if (is_fixed(row)) cycle
          do c = 0, deg - 1
             q(c) = derivative_terms(jets(rows % at(p) + c + 1, 0), m)
             do k = 1, m - 1
                call q(c) % set_symmetric(k, jets(rows % at(p) + c + 1, k))
             end do
          end do
          if (size(rates) > 0) then
             r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p), &
                  & time_jet=moving_time(rows % point_positions(1, p), rates(p), m, m))
          else
             r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p))
          end if
          source(row) = -mixed_partial(r)
       end do
    end do
    if (divided) then
       call rows % over_images % co_sum([source], into=source, proportions=[1.0_dp])
    end if
    b = b + source

  end subroutine design_source

  !===================================================================!
  ! Returns the m-th derivative along the design coordinate d of the
  ! value a face condition states: the condition g(u) = u - h(x, nu)
  ! evaluated on a state without derivatives, so that the m-th
  ! coefficient is -h^(m), negated
  !===================================================================!

  real(dp) function stated_derivative(equation, m, values, seed, position)

    type(continuous_field), intent(in) :: equation
    integer               , intent(in) :: m
    real(dp)              , intent(in) :: values(:), seed(:)
    real(dp)              , intent(in) :: position(:)

    type(expression)                    :: g
    type(derivative_terms), allocatable :: q(:)

    g = equation % graph(1)
    allocate(q(0:g % num_components() - 1), source=derivative_terms(0.0_dp, m))
    stated_derivative = -mixed_partial(g % at_instant(q, design_terms(values, seed, m, m), position))

  end function stated_derivative

  !===================================================================!
  ! Returns the derivatives along the design coordinate d, to order o,
  ! of the partial derivative in the coordinate i of the value a face
  ! condition states: slope(k) = d^k/dnu_d^k (dh/dnu_i), from one
  ! evaluation over o + 1 directions, the last seeded on i
  !===================================================================!

  function stated_partial_jet(equation, i, seed, o, values, position) result(slope)

    type(continuous_field), intent(in) :: equation
    integer               , intent(in) :: i, o
    real(dp)              , intent(in) :: seed(:), values(:)
    real(dp)              , intent(in) :: position(:)
    real(dp), allocatable              :: slope(:)

    type(expression)                    :: g
    type(derivative_terms), allocatable :: q(:), nu(:)
    type(derivative_terms)              :: r
    integer                             :: k

    g  = equation % graph(1)
    nu = design_terms(values, seed, o, o + 1)
    call nu(i) % set_coefficient(2**o, 1.0_dp)
    allocate(q(0:g % num_components() - 1), source=derivative_terms(0.0_dp, o + 1))
    r = g % at_instant(q, nu, position)
    allocate(slope(0:o))
    do k = 0, o
       slope(k) = -coefficient(r, 2**k - 1 + 2**o)
    end do

  end function stated_partial_jet

  !===================================================================!
  ! Solves one block's adjoint, at order zero and then order by order
  ! along each expansion: the transposed linear system A^T mu = rhs at
  ! the block's solution, A the block's jacobian.
  !
  !      rhs at the block's    -dJ there (its o-th derivative along the
  !        own instants        expansion at order o), plus the
  !                            multipliers the later blocks passed to
  !                            the instant, less, above order zero, the
  !                            o-th derivative of the multipliers'
  !                            product with the equations' jacobian,
  !                            their o-th derivative left out
  !      rhs at the history    zero
  !        instants
  !
  !      mu at the row of an   the equation's multiplier at the instant
  !        equation
  !      mu at a history row   passed to the block that determines the
  !                            instant
  !      mu at the fixed row   the condition's multiplier, the reaction
  !        of a face condition
  !
  ! The block's rows' partial derivatives in each design coordinate,
  ! each times its multiplier and differentiated along the coordinate
  ! of the expansion, are subtracted from the design conditions'
  ! multipliers.
  !===================================================================!

  subroutine adjoint_block(this, scheme, first, last, depth, rows_along, lb, tuple, stages, gradient, &
       & stage_node, adjoint, incoming, reaction, gauge, in_design, by)
    type(discrete_minimizer), intent(in), optional :: by

    class(discretization)     , intent(in)    :: this
    type(family)              , intent(in)    :: scheme
    integer                   , intent(in)    :: first, last, depth
    type(stencil)             , intent(in)    :: rows_along(:,:)
    type(lower_bounds)        , intent(in)    :: lb
    real(dp)                  , intent(in)    :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    real(dp)                  , intent(in)    :: gradient(:,lb % node:,0:)
    integer                   , intent(in)    :: stage_node(lb % stage:,:,:)
    real(dp)                  , intent(inout) :: adjoint(:,:,:,0:), incoming(:,:,lb % instant:,0:), reaction(:,:,0:)
    real(dp)                  , intent(inout) :: gauge(:,:,0:), in_design(:,0:)

    type(chain_block) :: blk

    if (verbosity >= 1) then
       print '(a,a,a,i0,a,i0,a,es12.4,a,es12.4)', 'adjoint  ', trim(scheme % name()), '  instants ', &
            & first + depth, '..', last, '  t = ', this % points % instant(first + depth), ' .. ', &
            & this % points % instant(last)
    end if
    call this % block_rows(scheme, first, last, depth, rows_along, lb, tuple(:, :, :, 0), stages(:, :, :, :, 0), &
         & .true., blk)
    call this % adjoint_rows(blk, lb, tuple, stages, gradient, stage_node, adjoint, incoming, reaction, gauge, &
         & in_design, by=by)

  end subroutine adjoint_block

  !===================================================================!
  ! Solves the adjoint of one system of rows, a block's or the point
  ! manifold's, which has one moment, no history and no stages, as
  ! adjoint_block states it: column zero once, with the first
  ! expansion, then the columns above it expansion by expansion
  !
  !      expansion 1        orders 0, 1, ..., order
  !      expansion d > 1    orders 1, ..., order, column zero shared
  !===================================================================!

  subroutine adjoint_rows(this, blk, lb, tuple, stages, gradient, stage_node, adjoint, incoming, reaction, gauge, &
       & in_design, by)
    type(discrete_minimizer), intent(in), optional :: by

    class(discretization)     , intent(in)    :: this
    type(chain_block)         , intent(inout) :: blk
    type(lower_bounds)        , intent(in)    :: lb
    real(dp)                  , intent(in)    :: tuple(:,:,lb % instant:,0:), stages(:,:,:,lb % stage:,0:)
    real(dp)                  , intent(in)    :: gradient(:,lb % node:,0:)
    integer                   , intent(in)    :: stage_node(lb % stage:,:,:)
    real(dp)                  , intent(inout) :: adjoint(:,:,:,0:), incoming(:,:,lb % instant:,0:), reaction(:,:,0:)
    real(dp)                  , intent(inout) :: gauge(:,:,0:), in_design(:,0:)

    real(dp), allocatable :: mu(:,:,:), x(:), jets(:,:,:)
    logical , allocatable :: gauged(:)
    integer               :: o, order, d, nd, column

    order = this % points % expansion % order
    nd    = max(1, this % points % expansion % num_expansions())

    ! the jets of the state along each expansion at every unknown of
    ! the block: at the instants and at the stages, from the columns
    ! of the expansion
    allocate(jets(size(blk % q), 0:order, nd), mu(size(blk % q), 0:order, nd), source=0.0_dp)
    do d = 1, nd
       jets(:, 0, d) = blk % q
       do o = 1, order
          column = this % points % expansion % column(d, o)
          call blk % from_points(EVERY_MOMENT, lb, tuple(:, :, :, column), jets(:, o, d), stages(:, :, :, :, column))
       end do
    end do
    gauged = this % gauged_unknowns()
    call this % block_inputs(blk)

    ! column zero once, with the first expansion; the columns above it
    ! expansion by expansion
    do d = 1, nd
       do o = merge(1, 0, d > 1), order
          if (o > 0 .and. .not. this % expansion_owned(d)) cycle
          call this % adjoint_order(lb, blk, o, d, jets(:, 0:o, d), mu(:, 0:max(o - 1, 0), d), gradient, stage_node, &
               & incoming, x, by=by)
          if (o == 0) then
             mu(:, 0, :) = spread(x, 2, nd)
          else
             mu(:, o, d) = x
          end if
          deallocate(x)
       end do
    end do

    do d = 1, nd
       do o = merge(1, 0, d > 1), order
          if (o > 0 .and. .not. this % expansion_owned(d)) cycle
          call this % multipliers_of_order(blk, o, d, gauged, jets(:, 0:o, d), mu(:, 0:o, d), adjoint, gauge, &
               & reaction, in_design)
       end do
    end do

  end subroutine adjoint_rows

  !===================================================================!
  ! Returns the unknowns a gauge replaces the first cell's row of:
  ! those a condition on the time factor integrates
  !===================================================================!

  function gauged_unknowns(this) result(gauged)

    class(discretization)     , intent(in) :: this
    logical, allocatable                   :: gauged(:)

    integer :: i, j

    allocate(gauged(this % manifold % num_unknowns), source=.false.)
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_factor()) cycle
       do i = 1, size(this % condition(j) % equation)
          gauged(this % condition(j) % equation(i) % index(1)) = .true.
       end do
    end do

  end function gauged_unknowns

  !===================================================================!
  ! Returns the right side of one order of the adjoint of a block, the
  ! o-th derivative along the expansion d: the objective's differential
  ! of order o at the block's nodes, the multipliers passed in from the
  ! block ahead at the block's own instants, and, above order zero, the
  ! derivatives of the transposed products with the multipliers of the
  ! orders below
  !
  !      at instant k, cell c   -dJ/dq there, plus the multipliers
  !                             passed in
  !      at a stage             -dJ/dq at its quadrature node
  !      projected              the differential at the sites, returned
  !                             to the nodes by the transpose of the
  !                             basis that formed the sites' jets
  !===================================================================!

  subroutine adjoint_right_side_of(this, lb, blk, o, d, jets, mu, gradient, stage_node, incoming, rhs)

    class(discretization)     , intent(in)    :: this
    type(lower_bounds)        , intent(in)    :: lb
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    real(dp)                  , intent(in)    :: jets(:,0:), mu(:,0:), gradient(:,lb % node:,0:)
    integer                   , intent(in)    :: stage_node(lb % stage:,:,:)
    real(dp)                  , intent(in)    :: incoming(:,:,lb % instant:,0:)
    real(dp), allocatable     , intent(out)   :: rhs(:)

    integer              :: stride, n, k, c, i, base, unknowns, column, nsites, site
    integer, allocatable :: formed(:,:)

    stride   = blk % rows % stride()
    n        = blk % last - blk % first + 1
    unknowns = size(blk % q)
    column   = this % points % expansion % column(d, o)
    allocate(rhs(unknowns), source=0.0_dp)
    if (allocated(this % elements)) then
       ! projected: the differential at the sites, returned to the
       ! nodes by the transpose of the basis that formed the sites' jets
       nsites = this % elements % num_cells() * this % elements % num_quadrature_points()
       call this % formed_components(formed)
       do k = blk % depth + 1, n
          do c = 1, blk % num_cells
             base = blk % tuple_at(blk % instant_moment(k), c)
             rhs(base + 1:base + stride) = incoming(:, c, blk % first + k - 1, column)
          end do
          do site = 1, nsites
             call this % site_gradient(formed, site, gradient(:, (blk % first + k - 2) * nsites + site, column), &
                  & blk, blk % instant_moment(k), rhs)
          end do
       end do
       do k = max(1, blk % depth), n - 1
          do i = 1, blk % num_stages
             do site = 1, nsites
                call this % site_gradient(formed, site, gradient(:, stage_node(blk % first + k, i, site), column), &
                     & blk, blk % stage_moment(k, i), rhs)
             end do
          end do
       end do
    else
       do k = blk % depth + 1, n
          do c = 1, blk % num_cells
             base = blk % tuple_at(blk % instant_moment(k), c)
             rhs(base + 1:base + stride) = -gradient(1:stride, this % points % point_of(blk % first + k - 1, c), &
                  & column) + incoming(:, c, blk % first + k - 1, column)
          end do
       end do
       ! the objective's differential at the stages, the seeds of the
       ! stage quadrature, added to the instant's where the last stage
       ! is the instant ahead
       do k = max(1, blk % depth), n - 1
          do i = 1, blk % num_stages
             do c = 1, blk % num_cells
                base = blk % tuple_at(blk % stage_moment(k, i), c)
                rhs(base + 1:base + stride) = rhs(base + 1:base + stride) &
                     & - gradient(1:stride, stage_node(blk % first + k, i, c), column)
             end do
          end do
       end do
    end if
    if (o > 0) call adjoint_source(blk % rows, jets, mu(:, 0:o - 1), o, this % points % expansion % values(), &
         & this % points % expansion % seed(d), blk % owner, this % divides_points(), rhs, &
         & point_time_rates(blk, this % points, d))
    if (o > 0) call time_source(blk, d, o, mu(:, 0:o - 1), rhs, transposed=.true.)

  end subroutine adjoint_right_side_of

  !===================================================================!
  ! Solves one order of the adjoint of a block: the o-th derivative
  ! along the expansion d of the multipliers of the block's rows, x,
  ! the solution of the transposed system A^T x = rhs; the multipliers
  ! at the block's history rows are passed to the blocks that determine
  ! those instants
  !===================================================================!

  subroutine adjoint_order(this, lb, blk, o, d, jets, mu, gradient, stage_node, incoming, x, by)
    type(discrete_minimizer), intent(in), optional :: by

    class(discretization)     , intent(in)    :: this
    type(lower_bounds)        , intent(in)    :: lb
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    real(dp)                  , intent(in)    :: jets(:,0:), mu(:,0:), gradient(:,lb % node:,0:)
    integer                   , intent(in)    :: stage_node(lb % stage:,:,:)
    real(dp)                  , intent(inout) :: incoming(:,:,lb % instant:,0:)
    real(dp), allocatable     , intent(out)   :: x(:)

    type(residual_operator) :: lin
    real(dp), allocatable   :: rhs(:)
    integer                 :: stride, k, c, base, unknowns, column

    stride   = blk % rows % stride()
    unknowns = size(blk % q)
    column   = this % points % expansion % column(d, o)
    if (verbosity >= 1 .and. o > 0) print '(a,i0,a,i0)', 'adjoint expansion ', d, ' along the design, order ', o
    call this % adjoint_right_side_of(lb, blk, o, d, jets, mu, gradient, stage_node, incoming, rhs)
    lin = blk % rows % linearize(blk % rows % unknown_graph(), blk % rows % bind(blk % inputs), rhs, &
         & transposed=.true., version_number=blk % rows % version())
    allocate(x(unknowns), source=0.0_dp)
    call this % solved(lin, blk, x, by=by)
    do k = 1, blk % depth
       do c = 1, blk % num_cells
          base = blk % tuple_at(blk % instant_moment(k), c)
          incoming(:, c, blk % first + k - 1, column) = incoming(:, c, blk % first + k - 1, column) &
               & + x(base + 1:base + stride)
       end do
    end do

  end subroutine adjoint_order

  !===================================================================!
  ! Places the multipliers of order o along the expansion d at the
  ! block's own instants.
  !
  ! The equations'. The multiplier at the equation's row at the instant
  ! and, for a family marching by stages, at the stages of the step
  ! into it; a row the gauge of a time-factor condition replaces, the
  ! first cell's row of the integrated unknown, stores the gauge's
  ! multiplier instead, which is returned as the condition's; the
  ! multiplier at the fixed row of a face condition is the condition's,
  ! the reaction.
  !
  !      adjoint(f, c, k)   mu at f's row of cell c, summed over the
  !                         moments of the step into instant k
  !      gauge(k, g)        the same at the row a condition of time
  !                         alone takes
  !      reaction(c, e)     mu at the face condition's row
  !
  ! The design conditions'. Minus the o-th derivative along the
  ! expansion of the sum over the block's own rows of the multiplier
  ! times the row's partial in the coordinate i: at the equation rows
  ! the partial of the equation, at the fixed rows of the face
  ! conditions minus the derivative of the datum, from the reactions of
  ! the orders to o; the rows along time and space, and the history
  ! rows, which the block does not own, add nothing. The pins of the
  ! instants have their multipliers after the design's.
  !===================================================================!

  subroutine multipliers_of_order(this, blk, o, d, gauged, jets, mu, adjoint, gauge, reaction, in_design)

    class(discretization)     , intent(in)    :: this
    type(chain_block)         , intent(in)    :: blk
    integer                   , intent(in)    :: o, d
    logical                   , intent(in)    :: gauged(:)
    real(dp)                  , intent(in)    :: jets(:,0:), mu(:,0:)
    real(dp)                  , intent(inout) :: adjoint(:,:,:,0:), gauge(:,:,0:), reaction(:,:,0:)
    real(dp)                  , intent(inout) :: in_design(:,0:)

    ! the orders of a slope from zero: an allocatable assigned the
    ! function's result would have them from one
    real(dp)              :: slope(0:o)
    real(dp), allocatable :: products(:), slopes(:), values(:), seed(:)
    integer , allocatable :: columns(:), target(:,:), row_point(:,:), row_offset(:), field(:), determined(:,:)
    integer , allocatable :: moved(:), determined_degrees(:), face_point(:)
    integer , allocatable :: moments_of_step(:)
    logical , allocatable :: occupied(:)
    real(dp)              :: given
    integer               :: stride, nf, ncells, n, k, c, f, m, j, i, instant, degree, e, g, ni, row, mm, kp
    integer               :: law(3), law_row, q, column, lo, first, last, depth, s
    logical               :: along_time
    integer , allocatable :: equation_row(:), on_face(:)
    real(dp), allocatable :: position(:)
    logical , allocatable :: attributed(:)
    real(dp)              :: tau
    integer               :: node, el_cell, qp, i0, k0, row_field, row_order, kd, l, coefficient
    integer , allocatable :: row_node(:)
    logical , allocatable :: is_fixed(:), traced(:)

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    ncells = this % points % num_cells()
    first  = blk % first
    last   = blk % last
    depth  = blk % depth
    s      = blk % num_stages
    n      = last - first + 1
    values = this % points % expansion % values()
    ! an unknown traced at the stages takes the multiplier of its own row, at the instant
    allocate(traced(nf), source=.false.)
    if (allocated(this % unknown_schemes) .and. s > 0) traced = [(.not. marches_by_stages( &
         & this % unknown_schemes(f) % family_at(last), top_degree(this % rule, nf) + 1), f = 1, nf)]
    ! the row of each equation within a point's tuple: projected, the
    ! row of its value's coefficient
    allocate(equation_row(nf))
    do f = 1, nf
       if (allocated(this % elements)) then
          equation_row(f) = blk % rows % projected % coefficient_row(0, f)
       else
          equation_row(f) = blk % rows % primary(f)
       end if
    end do
    seed   = this % points % expansion % seed(d)
    ni     = size(values)
    ! the column of the order o along the expansion d, and the first
    ! of the expansion's own
    column = this % points % expansion % column(d, o)
    lo     = this % points % expansion % column(d, 1)

    ! the rows the conditions on the faces of the region occupy, and the
    ! physics rows their difference relations moved to: none of their
    ! multipliers is the adjoint of the physics
    allocate(occupied(size(mu, 1)), source=.false.)
    allocate(moved(size(mu, 1)), source=0)
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_space_face()) cycle
       if (allocated(this % elements)) then
          ! projected: the rows of the coefficients the condition fixes at
          ! the nodes on the face
          do i = 1, size(this % condition(j) % equation)
             call this % condition_rows(j, i, row_node, coefficient, f)
             do m = 1, blk % graph % num_factor_vertices(FIRST_FACTOR)
                row = this % fixed_coefficient(j, i, f, coefficient, equation_row, moment_kind(m, blk % first, &
                     & blk % depth, blk % instant_moment, blk % implicit_moment))
                if (row < 0) cycle
                do node = 1, size(row_node)
                   q = blk % tuple_at(m, row_node(node)) + row + 1
                   if (blk % rows % prescribed_row(q)) occupied(q) = .true.
                end do
             end do
          end do
          cycle
       end if
       call this % space_face_placement(j, blk % rows % primary, face_point, target, row_point, row_offset, field, determined)
       do kp = 1, size(face_point)
          do i = 1, size(this % condition(j) % equation)
             if (row_point(i, kp) == 0) cycle
             do m = 1, blk % graph % num_factor_vertices(FIRST_FACTOR)
                row = blk % tuple_at(m, row_point(i, kp)) + row_offset(i) + 1
                if (.not. blk % rows % prescribed_row(row)) cycle
                occupied(row) = .true.
                if (target(i, kp) > 0) occupied(blk % tuple_at(m, target(i, kp)) + blk % rows % primary(field(i)) + 1) = .true.
                if (determined(2, i) > 0 .and. target(i, kp) > 0) moved(row) = blk % tuple_at(m, target(i, kp)) &
                     & + blk % rows % primary(field(i)) + 1
             end do
          end do
       end do
    end do

    do k = depth + 1, n
       do c = 1, ncells
          do f = 1, nf
             adjoint(f, c, first + k - 1, column) = 0.0_dp
             moments_of_step = blk % step_moments(k)
             do mm = 1, size(moments_of_step)
                m = moments_of_step(mm)
                if (c == 1 .and. gauged(f)) cycle
                if (traced(f) .and. mm < size(moments_of_step)) cycle
                row = blk % tuple_at(m, c) + equation_row(f) + 1
                if (occupied(row)) cycle
                adjoint(f, c, first + k - 1, column) = adjoint(f, c, first + k - 1, column) + mu(row, o)
             end do
          end do
       end do
    end do
    ! the multipliers of the representation laws, summed over the
    ! moments of the step into each instant: law k along time of a
    ! field, the family's row of the k-th component it determines, the
    ! initial instant aside, whose rows are the initial data's; law k
    ! along a space coordinate, the difference row of that component,
    ! or where a face condition took it, the row the difference moved to
    e = 0
    do j = 1, size(this % representation)
       do i = 1, size(this % representation(j) % equation)
          e   = e + 1
          law = represented_component(this % representation(j) % equation(i) % graph(1))
          f   = law(1)
          along_time = this % manifold % with_time .and. law(3) == FIRST_COORDINATE
          if (along_time) then
             determined_degrees = pack([(q, q = 0, this % rule % degree_of_field(f))], &
                  & [(q /= blk % rows % primary(f) - this % rule % offset_of_field(f), &
                  &   q = 0, this % rule % degree_of_field(f))])
             law_row = this % rule % offset_of_field(f) + determined_degrees(law(2))
          else
             law_row = this % rule % component_at(law(3), law(2), f)
          end if
          do k = depth + 1, n
             do c = 1, ncells
                adjoint(nf + e, c, first + k - 1, column) = 0.0_dp
                if (along_time .and. first + k - 1 == 1) cycle
                moments_of_step = blk % step_moments(k)
                do mm = 1, size(moments_of_step)
                   m = moments_of_step(mm)
                   row = blk % tuple_at(m, c) + law_row + 1
                   if (moved(row) > 0) row = moved(row)
                   if (occupied(row)) cycle
                   adjoint(nf + e, c, first + k - 1, column) = adjoint(nf + e, c, first + k - 1, column) + mu(row, o)
                end do
             end do
          end do
       end do
    end do
    ! the multipliers that are functions of time alone, summed over the
    ! moments of the step into each instant: of a condition on the time
    ! factor, at its row at the first cell; of a condition on a face of
    ! the region, at the row it occupies where it acts
    g = 0
    do j = 1, size(this % condition)
       if (this % condition(j) % manifold % is_time_factor()) then
          do i = 1, size(this % condition(j) % equation)
             g = g + 1
             f = this % condition(j) % equation(i) % index(1)
             do k = depth + 1, n
                moments_of_step = blk % step_moments(k)
                do mm = 1, size(moments_of_step)
                   m = moments_of_step(mm)
                   row = blk % tuple_at(m, 1) + blk % rows % primary(f) + 1
                   gauge(first + k - 1, g, column) = gauge(first + k - 1, g, column) + mu(row, o)
                end do
             end do
          end do
       else if (this % condition(j) % manifold % is_space_face() .and. allocated(this % elements)) then
          ! projected: the multiplier of the row the condition takes at
          ! the nodes on the face, summed over the nodes; a node on
          ! several faces belongs to the condition stated first. A
          ! natural condition takes no row: its multiplier is the sum
          ! over its loads of the multiplier of each load's row times
          ! the load's partial in the condition (natural_load), a row
          ! another condition takes aside, whose load has no effect.
          if (.not. allocated(attributed)) allocate(attributed(size(mu, 1)), source=.false.)
          do i = 1, size(this % condition(j) % equation)
             g = g + 1
             call this % condition_rows(j, i, row_node, coefficient, f)
             do k = depth + 1, n
                moments_of_step = blk % step_moments(k)
                do mm = 1, size(moments_of_step)
                   m = moments_of_step(mm)
                   if (coefficient < 0) then
                      associate (pr => blk % rows % projected)
                        if (allocated(pr % load_unit)) then
                           if (.not. allocated(is_fixed)) is_fixed = blk % rows % fixed_indicator()
                           do l = 1, size(pr % load_unit)
                              if (pr % load_condition(l) /= j .or. pr % load_equation(l) /= i .or. &
                                   & pr % load_moment(l) /= m) cycle
                              q = blk % rows % at(pr % load_point(l)) + pr % load_row(l) + 1
                              if (is_fixed(q)) cycle
                              gauge(first + k - 1, g, column) = gauge(first + k - 1, g, column) + mu(q, o) * pr % load_unit(l)
                           end do
                        end if
                      end associate
                      cycle
                   end if
                   row = this % fixed_coefficient(j, i, f, coefficient, equation_row, moment_kind(m, first, depth, &
                        & blk % instant_moment, blk % implicit_moment))
                   if (row < 0) cycle
                   do node = 1, size(row_node)
                      q = blk % tuple_at(m, row_node(node)) + row + 1
                      if (.not. blk % rows % prescribed_row(q) .or. attributed(q)) cycle
                      attributed(q) = .true.
                      gauge(first + k - 1, g, column) = gauge(first + k - 1, g, column) + mu(q, o)
                   end do
                end do
             end do
          end do
       else if (this % condition(j) % manifold % is_space_face()) then
          call this % space_face_placement(j, blk % rows % primary, face_point, target, row_point, row_offset, field, determined)
          do i = 1, size(this % condition(j) % equation)
             g = g + 1
             do k = depth + 1, n
                moments_of_step = blk % step_moments(k)
                do mm = 1, size(moments_of_step)
                   m = moments_of_step(mm)
                   do kp = 1, size(face_point)
                      if (row_point(i, kp) == 0) cycle
                      row = blk % tuple_at(m, row_point(i, kp)) + row_offset(i) + 1
                      if (.not. blk % rows % prescribed_row(row)) cycle
                      gauge(first + k - 1, g, column) = gauge(first + k - 1, g, column) + mu(row, o)
                   end do
                end do
             end do
          end do
       end if
    end do
    e = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_face()) cycle
       instant = this % face_instant(this % condition(j) % manifold % face_value)
       do i = 1, size(this % condition(j) % equation)
          e = e + 1
          if (instant < first + depth .or. instant > last) cycle
          m = this % face_row_moment(instant, first, last, depth, blk % instant_moment)
          do c = 1, ncells
             call this % face_relation(this % condition(j) % equation(i), values, &
                  & this % points % position(this % points % point_of(instant, c)), columns, slopes, given, row)
             ! the row the datum takes (placed_order)
             call this % stored_order(row, row_field, row_order)
             row = this % rule % offset_of_field(row_field) + this % placed_order(j, row_field, row_order, &
                  & moment_kind(m, first, depth, blk % instant_moment, blk % implicit_moment))
             reaction(c, e, column) = mu(blk % tuple_at(m, c) + row + 1, o)
          end do
       end do
    end do

    ! the pins of the instants: their multipliers after the design's,
    ! less the o-th derivative along d of the multiplier of each row
    ! along time times the row's partial in the instant, -(dw/dt_a)
    ! times the component it reads
    if (allocated(blk % instant_weight)) then
       ! the expansion's index taken first, outside the subscripts
       g = max(1, d)
       do e = 1, size(blk % time_row)
          do i = 1, size(blk % instant_weight, 2)
             instant = blk % instant_first + i - 1
             if (instant < 1) cycle
             row = size(in_design, 1) - this % points % num_instants() + instant
             slope(0:o) = blk % instant_weight(e, i, 0:o, g)
             in_design(row, column) = in_design(row, column) + mixed_partial( &
                  & symmetric_terms(mu(blk % time_row(e), 0), mu(blk % time_row(e), 1:o), o) &
                  & * symmetric_terms(slope(0), slope(1:o), o) &
                  & * symmetric_terms(jets(blk % time_column(e), 0), jets(blk % time_column(e), 1:o), o))
          end do
       end do
       ! the laws that read the time, at the points' times, which move
       ! with the instants: less the o-th derivative along d of the
       ! multiplier times the partial in the time times the instant's
       ! share of the point's time
       if (allocated(blk % point_time_instant)) then
          products = time_products(blk, jets, mu, o, values, seed, point_time_rates(blk, this % points, d), &
               & this % points % num_instants(), this % divides_points())
          row = size(in_design, 1) - this % points % num_instants()
          in_design(row + 1:, column) = in_design(row + 1:, column) - products
       end if
    end if

    if (.not. this % manifold % with_design) return
    products = design_products(blk % rows, jets, mu, o, values, seed, blk % owner, this % divides_points(), &
         & point_time_rates(blk, this % points, d))
    in_design(1:size(products), column) = in_design(1:size(products), column) - products
    e = 0
    do j = 1, size(this % condition)
       if (.not. this % condition(j) % manifold % is_time_face()) cycle
       instant = this % face_instant(this % condition(j) % manifold % face_value)
       do i = 1, size(this % condition(j) % equation)
          e = e + 1
          if (instant < first + depth .or. instant > last) cycle
          if (allocated(this % elements)) then
             ! projected: each row of the condition is its integral
             ! against a basis function, and so is the partial of its
             ! datum, weighted by the row's multiplier
             m = this % face_row_moment(instant, first, last, depth, blk % instant_moment)
             associate (el => this % elements)
               do el_cell = 1, el % num_cells()
                  do qp = 1, el % num_quadrature_points()
                     position = this % points % position(this % points % point_of(instant, el % node(1, el_cell)))
                     position(size(position) - el % dimension + 1:) = el % position(:, qp, el_cell)
                     call this % face_relation(this % condition(j) % equation(i), values, position, columns, slopes, &
                          & given, row)
                     call this % stored_order(row, row_field, row_order)
                     row_order = this % placed_order(j, row_field, row_order, &
                          & moment_kind(m, first, depth, blk % instant_moment, blk % implicit_moment))
                     do kd = 1, ni
                        slope = stated_partial_jet(this % condition(j) % equation(i), kd, seed, o, values, position)
                        do i0 = 1, el % num_nodes()
                           do k0 = 0, el % num_coefficients() - 1
                              tau = el % test(0, k0, i0, qp, el_cell)
                              q   = blk % tuple_at(m, el % node(i0, el_cell)) &
                                   & + this % coefficient_component(row_field, k0, row_order) + 1
                              in_design(kd, column) = in_design(kd, column) + product_derivative(mu(q, 0:o), tau * slope)
                           end do
                        end do
                     end do
                  end do
               end do
             end associate
             cycle
          end if
          do c = 1, ncells
             do k = 1, ni
                slope = stated_partial_jet(this % condition(j) % equation(i), k, seed, o, values, &
                     & this % points % position(this % points % point_of(instant, c)))
                ! the row x - h(nu): its partial in nu_k is -dh/dnu_k, and
                ! the product of the row's multiplier with it is
                ! subtracted, as the equation rows' products are
                in_design(k, column) = in_design(k, column) &
                     & + product_derivative([reaction(c, e, 0), reaction(c, e, lo:lo + o - 1)], slope)
             end do
          end do
       end do
    end do

  end subroutine multipliers_of_order

  !===================================================================!
  ! Adds the source of the adjoint expansion at order o along the
  ! design coordinate d: for every equation row not fixed and every
  ! component of its point, the o-th derivative along d of the
  ! multiplier times the partial of the equation in the component, the
  ! multiplier's o-th derivative left out, subtracted from rhs at the
  ! component. The partial's derivatives along d come from one
  ! evaluation of the equation on the jets over o + 1 directions, the
  ! last seeded on the component: its coefficients on the first k
  ! directions with the last are the k-th derivatives of the partial.
  !
  !      rhs(comp) -= d^o ( mu(row) dR_row/dq_comp ),
  !                   the o-th derivative of mu left out
  !===================================================================!

  subroutine adjoint_source(rows, jets, mu, o, values, seed, owner, divided, rhs, rates)

    type(residual_operator), intent(in)    :: rows
    real(dp)               , intent(in)    :: jets(:,0:), mu(:,0:)
    integer                , intent(in)    :: o
    real(dp)               , intent(in)    :: values(:), seed(:)
    integer                , intent(in)    :: owner(:)
    logical                , intent(in)    :: divided
    real(dp)               , intent(inout) :: rhs(:)
    ! the derivative of each point's time along the expansion, as in
    ! design_source; empty, none moves
    real(dp)               , intent(in)    :: rates(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r, time
    real(dp), allocatable               :: partial(:), source(:), x(:), dx(:), g(:), gt(:), gd(:), gdt(:)
    logical, allocatable                :: is_fixed(:)
    integer, allocatable                :: reads(:)
    logical                             :: admitted
    integer                             :: deg, npts, j, p, c, k, row, m

    if (allocated(rows % projected)) then
       call projected_adjoint_source(rows, jets, mu, o, values, seed, owner, divided, rhs)
       return
    end if
    is_fixed = rows % fixed_indicator()
    deg      = rows % stride()
    npts     = size(rows % at)
    allocate(partial(0:o), source=0.0_dp)
    allocate(source(size(rhs)), source=0.0_dp)
    ! at order one, the derivative along d of the partial in every
    ! component from one pass at each row (tangent_gradient_at), no
    ! point moving along the expansion, where
    ! every rule admits it:
    !
    !      source(comp) -= mu(row) (dR_row/dq_comp)'
    if (o == 1 .and. size(rates) == 0) then
       allocate(x(0:deg - 1), dx(0:deg - 1), g(0:deg - 1), gt(0:deg - 1), gd(size(values)), gdt(size(values)))
       admitted = .true.
       laws: do j = 1, rows % laws
          do p = 1, npts
             if (owner(p) /= this_image()) cycle
             row = rows % at(p) + rows % primary(j) + 1
             if (is_fixed(row)) cycle
             x  = jets(rows % at(p) + 1:rows % at(p) + deg, 0)
             dx = jets(rows % at(p) + 1:rows % at(p) + deg, 1)
             call rows % rules(j) % tangent_gradient_at(x, dx, values, seed, g, gd, gt, gdt, &
                  & rows % point_positions(:, p), admitted)
             if (.not. admitted) exit laws
             source(rows % at(p) + 1:rows % at(p) + deg) = source(rows % at(p) + 1:rows % at(p) + deg) &
                  & - mu(row, 0) * gt
          end do
       end do laws
       if (admitted) then
          if (divided) then
             call rows % over_images % co_sum([source], into=source, proportions=[1.0_dp])
          end if
          rhs = rhs + source
          return
       end if
       source = 0.0_dp
    end if
    design = design_terms(values, seed, o, o + 1)
    allocate(q(0:deg - 1))
    do j = 1, rows % laws
       ! the components the rule reads: its partial in any other is
       ! zero
       call rows % rules(j) % read_components(reads)
       do p = 1, npts
          if (owner(p) /= this_image()) cycle
          row = rows % at(p) + rows % primary(j) + 1
          if (is_fixed(row)) cycle
          do c = 0, deg - 1
             q(c) = symmetric_terms(jets(rows % at(p) + c + 1, 0), jets(rows % at(p) + c + 1, 1:o), o + 1)
          end do
          do m = 1, size(reads)
             c = reads(m)
             call q(c) % set_coefficient(2**o, 1.0_dp)
             if (size(rates) > 0) then
                time = moving_time(rows % point_positions(1, p), rates(p), o, o + 1)
                r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p), time_jet=time)
             else
                r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p))
             end if
             call q(c) % set_coefficient(2**o, 0.0_dp)
             do k = 0, o
                partial(k) = coefficient(r, 2**k - 1 + 2**o)
             end do
             source(rows % at(p) + c + 1) = source(rows % at(p) + c + 1) &
                  & - product_derivative([mu(row, 0:o - 1), 0.0_dp], partial)
          end do
       end do
    end do
    if (divided) then
       call rows % over_images % co_sum([source], into=source, proportions=[1.0_dp])
    end if
    rhs = rhs + source

  end subroutine adjoint_source

  !===================================================================!
  ! Returns the o-th derivative along the design coordinate d of the
  ! sum over the equation rows not fixed of the multiplier times the
  ! partial of the equation in the design coordinate i, every jet
  ! complete to order o: at order zero by the reverse pass of every
  ! rule, all coordinates at once; above, the partial's derivatives
  ! from one evaluation on the jets over o + 1 directions, the last
  ! seeded on the coordinate i.
  !
  !      total(i) = d^o ( mu_1 dR_1/dnu_i + mu_2 dR_2/dnu_i + ... )
  !===================================================================!

  function design_products(rows, jets, mu, o, values, seed, owner, divided, rates) result(total)

    type(residual_operator), intent(in) :: rows
    real(dp)               , intent(in) :: jets(:,0:), mu(:,0:)
    integer                , intent(in) :: o
    real(dp)               , intent(in) :: values(:), seed(:)
    integer                , intent(in) :: owner(:)
    logical                , intent(in) :: divided
    ! the derivative of each point's time along the expansion, as in
    ! design_source; empty, none moves
    real(dp)               , intent(in) :: rates(:)
    real(dp), allocatable               :: total(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r
    real(dp), allocatable               :: partial(:), g(:), gd(:), x(:), dx(:), gt(:), gdt(:)
    logical, allocatable                :: is_fixed(:)
    real(dp)                            :: value
    logical                             :: admitted
    integer                             :: deg, npts, j, p, c, k, i, row

    if (allocated(rows % projected)) then
       total = projected_design_products(rows, jets, mu, o, values, seed, owner, divided)
       return
    end if
    is_fixed = rows % fixed_indicator()
    deg      = rows % stride()
    npts     = size(rows % at)
    allocate(total(size(values)), source=0.0_dp)
    if (o == 0) then
       allocate(g(0:deg - 1), gd(size(values)), x(0:deg - 1))
       do j = 1, rows % laws
          do p = 1, npts
             if (owner(p) /= this_image()) cycle
             row = rows % at(p) + rows % primary(j) + 1
             if (is_fixed(row)) cycle
             x = jets(rows % at(p) + 1:rows % at(p) + deg, 0)
             call rows % rules(j) % gradient_at(x, values, value, g, rows % point_positions(:, p), g_design=gd)
             total = total + mu(row, 0) * gd
          end do
       end do
       if (divided) then
          call rows % over_images % co_sum([total], into=total, proportions=[1.0_dp])
       end if
       return
    end if
    ! at order one, the partial in every coordinate and its derivative
    ! along d from one pass at each row (tangent_gradient_at), no point
    ! moving along the expansion, where
    ! every rule admits it:
    !
    !      total(i) = mu'(row) dR/dnu_i + mu(row) (dR/dnu_i)'
    if (o == 1 .and. size(rates) == 0) then
       allocate(g(0:deg - 1), gd(size(values)), x(0:deg - 1), dx(0:deg - 1), gt(0:deg - 1), gdt(size(values)))
       admitted = .true.
       laws: do j = 1, rows % laws
          do p = 1, npts
             if (owner(p) /= this_image()) cycle
             row = rows % at(p) + rows % primary(j) + 1
             if (is_fixed(row)) cycle
             x  = jets(rows % at(p) + 1:rows % at(p) + deg, 0)
             dx = jets(rows % at(p) + 1:rows % at(p) + deg, 1)
             call rows % rules(j) % tangent_gradient_at(x, dx, values, seed, g, gd, gt, gdt, &
                  & rows % point_positions(:, p), admitted)
             if (.not. admitted) exit laws
             total = total + mu(row, 1) * gd + mu(row, 0) * gdt
          end do
       end do laws
       if (admitted) then
          if (divided) then
             call rows % over_images % co_sum([total], into=total, proportions=[1.0_dp])
          end if
          return
       end if
       total = 0.0_dp
    end if
    allocate(partial(0:o), q(0:deg - 1))
    do i = 1, size(values)
       design = design_terms(values, seed, o, o + 1)
       call design(i) % set_coefficient(2**o, 1.0_dp)
       do j = 1, rows % laws
          do p = 1, npts
             if (owner(p) /= this_image()) cycle
             row = rows % at(p) + rows % primary(j) + 1
             if (is_fixed(row)) cycle
             do c = 0, deg - 1
                q(c) = symmetric_terms(jets(rows % at(p) + c + 1, 0), jets(rows % at(p) + c + 1, 1:o), o + 1)
             end do
             if (size(rates) > 0) then
                r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p), &
                     & time_jet=moving_time(rows % point_positions(1, p), rates(p), o, o + 1))
             else
                r = rows % rules(j) % at_instant(q, design, rows % point_positions(:, p))
             end if
             do k = 0, o
                partial(k) = coefficient(r, 2**k - 1 + 2**o)
             end do
             total(i) = total(i) + product_derivative(mu(row, 0:o), partial)
          end do
       end do
    end do
    if (divided) then
       call rows % over_images % co_sum([total], into=total, proportions=[1.0_dp])
    end if

  end function design_products

  !===================================================================!
  ! Adds the source of the expansion projected on the cells: as
  ! design_source, with the point replaced by the site. This and the
  ! two after it are the projected sources and products: the tuple's
  ! jets along the design at a site formed by the basis from the nodes'
  ! columns; the m-th derivative of the rule's value tested into the
  ! rows of the instance's nodes; the multiplier at a site, of the
  ! rule's equation, the sum of the rows' multipliers times the weight
  ! and the test function; and the partial in a component of the site's
  ! tuple returned to the nodes' components by the basis that formed
  ! it. An instance belongs to the image of its first node, and where
  ! the points are divided among the images (divided) the sums are
  ! taken over them once.
  !
  !      nodes' columns --basis--> jets at a site --rule--> tested into
  !                                                         the rows
  !===================================================================!

  subroutine projected_design_source(rows, jets, m, values, seed, owner, divided, b)

    type(residual_operator), intent(in)    :: rows
    real(dp)               , intent(in)    :: jets(:,0:)
    integer                , intent(in)    :: m
    real(dp)               , intent(in)    :: values(:), seed(:)
    integer                , intent(in)    :: owner(:)
    logical                , intent(in)    :: divided
    real(dp)               , intent(inout) :: b(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r
    logical , allocatable               :: is_fixed(:)
    real(dp), allocatable               :: source(:), formed(:,:)
    integer                             :: width, nq, j, f, d, n, e, qp, s, c, k, i, p, row, o
    real(dp)                            :: value

    is_fixed = rows % fixed_indicator()
    width    = size(rows % projected % formed, 2)
    design   = design_terms(values, seed, m, m)
    allocate(q(0:width - 1))
    allocate(source(size(b)), source=0.0_dp)
    allocate(formed(width * rows % sites % num_vertices(), 0:m - 1))
    do o = 0, m - 1
       formed(:, o) = rows % formed_at_sites(jets(:, o))
    end do
    associate (pr => rows % projected, el => rows % projected % elements)
      nq = el % num_quadrature_points()
      do j = 1, rows % laws
         f = pr % tested(1, j)
         d = pr % tested(2, j)
         do n = 1, size(pr % element_cell)
            if (owner(abs(pr % element_point(1, n))) /= this_image()) cycle
            e = pr % element_cell(n)
            do qp = 1, nq
               s = rows % sites % vertex_of(n, qp)
               if (.not. tested_at(el, d, qp, e)) cycle
               do c = 0, width - 1
                  q(c) = derivative_terms(formed((s - 1) * width + c + 1, 0), m)
                  do k = 1, m - 1
                     call q(c) % set_symmetric(k, formed((s - 1) * width + c + 1, k))
                  end do
               end do
               r     = rows % rules(j) % at_instant(q, design, rows % site_positions(:, s))
               value = -mixed_partial(r)
               do i = 1, size(pr % element_point, 1)
                  p = pr % element_point(i, n)
                  if (p < 1) cycle
                  do k = 0, el % num_coefficients() - 1
                     row = rows % at(p) + pr % coefficient_row(k, f) + 1
                     if (is_fixed(row)) cycle
                     source(row) = source(row) + value * el % test(d, k, i, qp, e)
                  end do
               end do
            end do
         end do
      end do
      ! the natural loads along the design's direction: their rate at
      ! the first order, none above where the data are affine in it
      if (allocated(pr % load_rate)) then
         if (m > 1 .and. .not. pr % load_affine .and. any(pr % load_rate /= 0.0_dp)) then
            error stop 'operation_lagrangian: the design rate of a natural condition''s data not affine in the &
                 &design is stated to first order, as a fixed value''s'
         end if
         if (m == 1) then
            do n = 1, size(pr % load_point)
               p = pr % load_point(n)
               if (p < 1) cycle
               if (owner(p) /= this_image()) cycle
               row = rows % at(p) + pr % load_row(n) + 1
               if (is_fixed(row)) cycle
               source(row) = source(row) - dot_product(pr % load_rate(:, n), seed)
            end do
         end if
      end if
    end associate
    if (divided) then
       call rows % over_images % co_sum([source], into=source, proportions=[1.0_dp])
    end if
    b = b + source

  end subroutine projected_design_source

  !===================================================================!
  ! Adds the source of the adjoint expansion projected on the cells: as
  ! adjoint_source, with the point replaced by the site, the multiplier
  ! at a site the sum of the rows' multipliers times the weight and the
  ! test function, and the partial returned to the nodes' components by
  ! the basis
  !===================================================================!

  subroutine projected_adjoint_source(rows, jets, mu, o, values, seed, owner, divided, rhs)

    type(residual_operator), intent(in)    :: rows
    real(dp)               , intent(in)    :: jets(:,0:), mu(:,0:)
    integer                , intent(in)    :: o
    real(dp)               , intent(in)    :: values(:), seed(:)
    integer                , intent(in)    :: owner(:)
    logical                , intent(in)    :: divided
    real(dp)               , intent(inout) :: rhs(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r
    logical , allocatable               :: is_fixed(:)
    real(dp), allocatable               :: source(:), formed(:,:), lambda(:), partial(:)
    integer , allocatable               :: reads(:)
    integer                             :: width, nq, j, f, d, n, e, qp, s, c, k, i, p, row, i2, p2, k2, offset, dd, m
    real(dp)                            :: value, tau

    is_fixed = rows % fixed_indicator()
    width    = size(rows % projected % formed, 2)
    design   = design_terms(values, seed, o, o + 1)
    allocate(q(0:width - 1), lambda(0:o - 1), partial(0:o))
    allocate(source(size(rhs)), source=0.0_dp)
    allocate(formed(width * rows % sites % num_vertices(), 0:o))
    do k = 0, o
       formed(:, k) = rows % formed_at_sites(jets(:, k))
    end do
    associate (pr => rows % projected, el => rows % projected % elements)
      nq = el % num_quadrature_points()
      do j = 1, rows % laws
         f = pr % tested(1, j)
         d = pr % tested(2, j)
         ! the components the rule reads: its partial in any other is
         ! zero
         call rows % rules(j) % read_components(reads)
         do n = 1, size(pr % element_cell)
            if (owner(abs(pr % element_point(1, n))) /= this_image()) cycle
            e = pr % element_cell(n)
            do qp = 1, nq
               s = rows % sites % vertex_of(n, qp)
               if (.not. tested_at(el, d, qp, e)) cycle
               ! the multiplier of the rule at the site, to the order
               ! below o, the o-th left out
               lambda = 0.0_dp
               do i = 1, size(pr % element_point, 1)
                  p = pr % element_point(i, n)
                  if (p < 1) cycle
                  do k = 0, el % num_coefficients() - 1
                     row = rows % at(p) + pr % coefficient_row(k, f) + 1
                     if (is_fixed(row)) cycle
                     tau    = el % test(d, k, i, qp, e)
                     lambda = lambda + tau * mu(row, 0:o - 1)
                  end do
               end do
               do c = 0, width - 1
                  q(c) = symmetric_terms(formed((s - 1) * width + c + 1, 0), &
                       & [(formed((s - 1) * width + c + 1, k), k = 1, o)], o + 1)
               end do
               do m = 1, size(reads)
                  c = reads(m)
                  call q(c) % set_coefficient(2**o, 1.0_dp)
                  r = rows % rules(j) % at_instant(q, design, rows % site_positions(:, s))
                  call q(c) % set_coefficient(2**o, 0.0_dp)
                  do k = 0, o
                     partial(k) = coefficient(r, 2**k - 1 + 2**o)
                  end do
                  value = -product_derivative([lambda, 0.0_dp], partial)
                  dd = pr % formed(0, c + 1)
                  do i2 = 1, size(pr % element_point, 1)
                     p2 = abs(pr % element_point(i2, n))
                     do k2 = 0, el % num_coefficients() - 1
                        offset = pr % formed(k2 + 1, c + 1)
                        if (offset < 0) cycle
                        source(rows % at(p2) + offset + 1) = source(rows % at(p2) + offset + 1) &
                             & + el % basis(dd, k2, i2, qp, e) * value
                     end do
                  end do
               end do
            end do
         end do
      end do
    end associate
    if (divided) then
       call rows % over_images % co_sum([source], into=source, proportions=[1.0_dp])
    end if
    rhs = rhs + source

  end subroutine projected_adjoint_source

  !===================================================================!
  ! Returns the design products projected on the cells: as
  ! design_products, with the point replaced by the site. Where the
  ! points of the elements move with the design, at order zero, the
  ! rate of each tested rule in the design coordinate l adds the rate
  ! of the test functions, the rate of the tuple the basis forms, and
  ! the rule's partial in the position times the motion v of the site:
  !
  !      dR/ds_l = sum of dtau/ds_l r + tau (g . dq/ds_l + dr/dx . v_l)
  !===================================================================!

  function projected_design_products(rows, jets, mu, o, values, seed, owner, divided) result(total)

    type(residual_operator), intent(in) :: rows
    real(dp)               , intent(in) :: jets(:,0:), mu(:,0:)
    integer                , intent(in) :: o
    real(dp)               , intent(in) :: values(:), seed(:)
    integer                , intent(in) :: owner(:)
    logical                , intent(in) :: divided
    real(dp), allocatable               :: total(:)

    type(derivative_terms), allocatable :: q(:), design(:)
    type(derivative_terms)              :: r
    logical , allocatable               :: is_fixed(:)
    real(dp), allocatable               :: formed(:,:), lambda(:), partial(:), g(:), gd(:), gx(:), formed_rate(:,:)
    real(dp), allocatable               :: lambda_rate(:)
    integer                             :: width, nq, j, f, d, n, e, qp, s, c, k, i, p, row, l, first, along
    real(dp)                            :: value, tau
    logical                             :: moving

    is_fixed = rows % fixed_indicator()
    width    = size(rows % projected % formed, 2)
    allocate(total(size(values)), source=0.0_dp)
    allocate(q(0:width - 1), lambda(0:o), partial(0:o), g(0:width - 1), gd(size(values)))
    allocate(formed(width * rows % sites % num_vertices(), 0:o))
    do k = 0, o
       formed(:, k) = rows % formed_at_sites(jets(:, k))
    end do
    ! the tuples' rates in each design coordinate, where the points move
    moving = rows % projected % elements % moves() .and. o == 0
    if (moving) then
       allocate(formed_rate(width * rows % sites % num_vertices(), size(values)))
       do l = 1, size(values)
          formed_rate(:, l) = rows % formed_at_sites(jets(:, 0), along=l)
       end do
       allocate(gx(size(rows % site_positions, 1)), lambda_rate(size(values)))
       first = size(rows % site_positions, 1) - rows % projected % elements % dimension + 1
    end if
    associate (pr => rows % projected, el => rows % projected % elements)
      nq = el % num_quadrature_points()
      do l = 1, merge(1, size(values), o == 0)
         if (o > 0) then
            design = design_terms(values, seed, o, o + 1)
            call design(l) % set_coefficient(2**o, 1.0_dp)
         end if
         do j = 1, rows % laws
            f = pr % tested(1, j)
            d = pr % tested(2, j)
            do n = 1, size(pr % element_cell)
               if (owner(abs(pr % element_point(1, n))) /= this_image()) cycle
               e = pr % element_cell(n)
               do qp = 1, nq
                  s = rows % sites % vertex_of(n, qp)
                  if (.not. tested_at(el, d, qp, e)) cycle
                  lambda = 0.0_dp
                  do i = 1, size(pr % element_point, 1)
                     p = pr % element_point(i, n)
                     if (p < 1) cycle
                     do k = 0, el % num_coefficients() - 1
                        row = rows % at(p) + pr % coefficient_row(k, f) + 1
                        if (is_fixed(row)) cycle
                        tau    = el % test(d, k, i, qp, e)
                        lambda = lambda + tau * mu(row, 0:o)
                     end do
                  end do
                  if (moving) then
                     call rows % rules(j) % gradient_at(formed((s - 1) * width + 1:s * width, 0), &
                          & values, value, g, rows % site_positions(:, s), g_design=gd, g_position=gx)
                     total = total + lambda(0) * gd
                     ! the rate of the multiplier at the site, by the rates
                     ! of the test functions
                     lambda_rate = 0.0_dp
                     do i = 1, size(pr % element_point, 1)
                        p = pr % element_point(i, n)
                        if (p < 1) cycle
                        do k = 0, el % num_coefficients() - 1
                           row = rows % at(p) + pr % coefficient_row(k, f) + 1
                           if (is_fixed(row)) cycle
                           do along = 1, size(values)
                              lambda_rate(along) = lambda_rate(along) + el % test_rate(d, k, i, qp, e, along) * mu(row, 0)
                           end do
                        end do
                     end do
                     do along = 1, size(values)
                        total(along) = total(along) + lambda_rate(along) * value + lambda(0) &
                             & * (dot_product(g, formed_rate((s - 1) * width + 1:s * width, along)) &
                             &    + dot_product(gx(first:), el % position_rate(:, qp, e, along)))
                     end do
                     cycle
                  end if
                  if (o == 0) then
                     call rows % rules(j) % gradient_at(formed((s - 1) * width + 1:s * width, 0), &
                          & values, value, g, rows % site_positions(:, s), g_design=gd)
                     total = total + lambda(0) * gd
                     cycle
                  end if
                  do c = 0, width - 1
                     q(c) = symmetric_terms(formed((s - 1) * width + c + 1, 0), &
                          & [(formed((s - 1) * width + c + 1, k), k = 1, o)], o + 1)
                  end do
                  r = rows % rules(j) % at_instant(q, design, rows % site_positions(:, s))
                  do k = 0, o
                     partial(k) = coefficient(r, 2**k - 1 + 2**o)
                  end do
                  total(l) = total(l) + product_derivative(lambda, partial)
               end do
            end do
         end do
      end do
      ! the natural loads, of the design rates of their data: affine in
      ! the design, a load's rate is the same along it at every order
      if (allocated(pr % load_rate)) then
         if (o > 0 .and. .not. pr % load_affine .and. any(pr % load_rate /= 0.0_dp)) then
            error stop 'operation_lagrangian: the design rate of a natural condition''s data not affine in the &
                 &design is stated to first order, as a fixed value''s'
         end if
         do n = 1, size(pr % load_point)
            p = pr % load_point(n)
            if (p < 1) cycle
            if (owner(p) /= this_image()) cycle
            row = rows % at(p) + pr % load_row(n) + 1
            if (is_fixed(row)) cycle
            if (o == 0) then
               total = total + mu(row, 0) * pr % load_rate(:, n)
            else
               do l = 1, size(values)
                  total(l) = total(l) + product_derivative(mu(row, 0:o), [pr % load_rate(l, n), spread(0.0_dp, 1, o)])
               end do
            end if
         end do
      end if
    end associate
    if (divided) then
       call rows % over_images % co_sum([total], into=total, proportions=[1.0_dp])
    end if

  end function projected_design_products

  !===================================================================!
  ! Returns the condition on the design factor at the design values:
  ! given = -g(nu_0) and slope(i) = dg/dnu_i, so that nu_k - nu_k0 = 0
  ! gives zero and the k-th unit vector. Each slope by a jet of one
  ! direction, seeded on nu_i: a jet of every coordinate's direction
  ! stores the mixed derivatives of every subset of them, 2^48 terms
  ! for the 48 strips of the rotor.
  !===================================================================!

  subroutine design_condition(equation, values, given, slope)

    type(continuous_field), intent(in)  :: equation
    real(dp)              , intent(in)  :: values(:)
    real(dp)              , intent(out) :: given
    real(dp), allocatable , intent(out) :: slope(:)

    type(expression)                    :: g
    type(derivative_terms), allocatable :: q(:), nu(:)
    type(derivative_terms)              :: r
    integer                             :: i, j, nd

    g  = equation % graph(1)
    nd = size(values)
    allocate(nu(nd), slope(nd))
    allocate(q(0:g % num_components() - 1), source=derivative_terms(0.0_dp, 1))
    given = 0.0_dp
    do i = 1, max(nd, 1)
       do j = 1, nd
          nu(j) = derivative_terms(values(j), 1)
       end do
       if (nd > 0) call nu(i) % set_direction(1, 1.0_dp)
       r     = g % at_instant(q, nu)
       given = -coefficient(r, 0)
       if (nd > 0) slope(i) = coefficient(r, 1)
    end do

  end subroutine design_condition

  !===================================================================!
  ! Returns the point manifold as a block: one moment, one cell, no
  ! rows along any coordinate; the equations alone
  !===================================================================!

  subroutine point_rows(this, tuple, blk)

    class(discretization)     , intent(in)  :: this
    real(dp)                  , intent(in)  :: tuple(:,:,:)
    type(chain_block)         , intent(out) :: blk

    type(stencil)         :: relations
    integer , allocatable :: primary(:)
    integer               :: stride, nf, f

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    allocate(primary(nf))
    do f = 1, nf
       primary(f) = this % rule % offset_of_field(f)
    end do
    relations = stencil([integer ::], [integer ::], [real(dp) ::], spread(0.0_dp, 1, stride), 'no relation')
    if (.not. allocated(this % elements)) then
       blk % rows = residual_operator(relations, this % rule, [0], stride, stride, primary, [integer ::], [real(dp) ::], &
            laws=this % rule_laws, rule_execution=this % rule_execution, rule_linearization=this % rule_linearization, &
            rule_backend=this % rule_backend, rule_partition=this % rule_partition)
    else
       ! The cached laws of an element discretization describe its flux.
       blk % rows = residual_operator(relations, this % rule, [0], stride, stride, primary, [integer ::], [real(dp) ::])
    end if
    blk % q    = tuple(:, 1, 1)
    blk % instant_moment = [1]
    blk % implicit_moment = [.false.]
    blk % graph = product_graph(stored_directed_graph(1, tails=[integer ::], heads=[integer ::]), &
         & stored_directed_graph(1, tails=[integer ::], heads=[integer ::]))

  end subroutine point_rows

  !===================================================================!
  ! Solves one residual_operator by Newton: a direct inner solve on a
  ! point manifold, GMRES preconditioned by block Gauss-Seidel over the
  ! tuples elsewhere. A solve that does not converge stops the program
  ! with the solver's description, or, with converged present, returns
  ! it false.
  !===================================================================!

  subroutine solved(this, rows, blk, q, converged, by)

    type(discrete_minimizer)  , intent(in), optional  :: by

    class(discretization)     , intent(in)            :: this
    type(residual_operator)   , intent(in)            :: rows
    type(chain_block)         , intent(in)            :: blk
    real(dp)                  , intent(inout)         :: q(:)
    logical                   , intent(out), optional :: converged

    class(minimizer), allocatable :: M_b
    logical                       :: met

    ! the rows solved by the minimizer of by, or by the default they
    ! choose (operation_minimization), on the part of the rows the
    ! owners of their unknowns give this image (owners_of_unknowns)
    call minimizer_of(rows, this % facts(), M_b, by)
    call system_solution(M_b, rows, this % facts(), this % rows_design(rows), q, met, &
         & owners=this % owners_of_unknowns(blk))
    if (present(converged)) then
       converged = met
       return
    end if
    if (.not. met) error stop 'operation_lagrangian: minimize did not converge'

  end subroutine solved

  !===================================================================!
  ! Returns the design vector at every point, in the point order: the
  ! manifold's values, as many as the rules read, repeated per point. A
  ! rule reading a design the manifold does not have is invalid input.
  !
  !      [ nu_1 .. nu_nd | nu_1 .. nu_nd | ... ]    one copy per point
  !===================================================================!

  function design_at_points(values, designs, npts) result(v)

    real(dp), intent(in) :: values(:)
    integer , intent(in) :: designs, npts
    real(dp), allocatable :: v(:)

    integer :: p

    if (designs > size(values)) then
       error stop 'operation_lagrangian: the equations read a design coordinate the manifold does not have'
    end if
    allocate(v(designs * npts))
    do p = 1, npts
       v((p - 1) * designs + 1:p * designs) = values(1:designs)
    end do

  end function design_at_points

  !===================================================================!
  ! Returns the jets of the design vector over a width of directions:
  ! each coordinate the quantity whose derivative on the first
  ! direction (symmetric over the expansion's) is its entry of the
  ! seed, the seed being the unit vector of a coordinate or a direction
  ! in the design
  !===================================================================!

  function design_terms(values, seed, order, width) result(nu)

    real(dp), intent(in) :: values(:), seed(:)
    integer , intent(in) :: order, width
    type(derivative_terms), allocatable :: nu(:)

    real(dp), allocatable :: unit(:)
    integer               :: i

    if (size(seed) /= size(values)) then
       error stop 'operation_lagrangian: a seed of the expansion has one entry per design coordinate'
    end if
    allocate(unit(order), source=0.0_dp)
    if (order > 0) unit(1) = 1.0_dp
    allocate(nu(size(values)))
    do i = 1, size(values)
       nu(i) = symmetric_terms(values(i), seed(i) * unit, width)
    end do

  end function design_terms

  !===================================================================!
  ! Requires one process per image: a build of one image
  ! (-fcoarray=single) started by an MPI launcher with several
  ! processes is invalid, every process solving the whole problem and
  ! printing as image 1. The launcher's process count is read from the
  ! environment (OpenMPI, MPICH).
  !===================================================================!

  subroutine require_images()

    character(len=32) :: value
    integer           :: status, ranks

    if (num_images() > 1) return
    ranks = 1
    call get_environment_variable('OMPI_COMM_WORLD_SIZE', value, status=status)
    if (status /= 0) call get_environment_variable('PMI_SIZE', value, status=status)
    if (status == 0) read(value, *, iostat=status) ranks
    if (ranks > 1) then
       error stop 'operation_lagrangian: this program was built for one image, but the launcher &
            &started several processes; run it on one process, or build it with COARRAY=lib'
    end if

  end subroutine require_images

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
  ! Returns whether the march is of one manifold of time alone, whose
  ! images share its expansions, divide its instants or pipeline its
  ! orders. A join is not: it has no manifold of its own, and the
  ! exchange of each of its blocks gives each image its part.
  !===================================================================!

  logical function alone_in_time(this)

    class(discretization)     , intent(in) :: this

    alone_in_time = .not. this % manifold % with_space .and. .not. allocated(this % parts)

  end function alone_in_time

  !===================================================================!
  ! Returns whether this image runs the expansion d. On a manifold with
  ! a region the images share the cells, and every expansion runs on
  ! every image over its owned points; so too on one image, and where
  ! two images overlap a scheduled sweep. On a manifold of time alone
  ! there are no cells to share, and the expansions are shared instead:
  ! expansion d runs on image mod(d - 1, images) + 1 alone, its jets
  ! and its multipliers' derivatives summed over the images once at the
  ! end, the other images having left them zero. The expansions never
  ! read each other, so nothing else is exchanged.
  !
  !      time alone, 3 images   expansion   1  2  3  4  5
  !                             image       1  2  3  1  2
  !===================================================================!

  logical function expansion_owned(this, d)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: d

    expansion_owned = .true.
    if (.not. this % shares_expansions()) return
    expansion_owned = mod(d - 1, num_images()) + 1 == this_image()

  end function expansion_owned

  !===================================================================!
  ! Returns whether the images share the expansions: on a manifold of
  ! time alone (alone_in_time) over several images, which have no cells
  ! to divide, unless two images overlap a scheduled sweep or divide the
  ! instants of a block. Each expansion then runs on one image
  ! (expansion_owned), and a column it forms is zero on the other images
  ! until summed over the images once.
  !===================================================================!

  logical function shares_expansions(this)

    class(discretization)     , intent(in) :: this

    shares_expansions = num_images() > 1 .and. this % alone_in_time() .and. .not. this % overlapped &
         & .and. .not. this % divides_instants()

  end function shares_expansions

  !===================================================================!
  ! Returns whether the images divide the instants of a block among
  ! them: on a manifold of time alone (alone_in_time) over several
  ! images, unless two images overlap a scheduled sweep or the images
  ! pipeline the orders of an expansion (pipelined), where a block has
  ! an own instant for every image at least. Each image then owns the
  ! rows of its own instants, and solves them where the block's
  ! minimizer solves a part (operation_minimization); every image solves
  ! every block together. A block of fewer instants every image solves
  ! whole. With blk, whether the images divide the instants of that
  ! block.
  !
  !      two images, blocks of 1, 1 and 35 own instants
  !                             the third block divided, 18 and 17
  !===================================================================!

  logical function divides_instants(this, blk)

    class(discretization)     , intent(in)           :: this
    type(chain_block)         , intent(in), optional :: blk

    integer :: b, first, last, depth

    divides_instants = num_images() > 1 .and. this % alone_in_time() .and. .not. this % overlapped &
         & .and. this % with_chain .and. .not. this % pipelined()
    if (.not. divides_instants) return
    if (present(blk)) then
       divides_instants = blk % last - blk % first + 1 - blk % depth >= num_images()
       return
    end if
    divides_instants = .false.
    do b = 1, this % schemes % num_blocks()
       call this % block_extent(b, first, last, depth)
       divides_instants = divides_instants .or. last - first + 1 - depth >= num_images()
    end do

  end function divides_instants

  !===================================================================!
  ! Returns the owner of every point of a block: its cell's, the cell
  ! of a point read off the block's graph
  !===================================================================!

  function point_owners(this, blk) result(owner)

    class(discretization)     , intent(in) :: this
    type(chain_block)         , intent(in) :: blk
    integer, allocatable                   :: owner(:)

    integer, allocatable :: cell_owner(:)
    integer              :: p

    cell_owner = this % cell_owners()
    allocate(owner(blk % graph % num_vertices()))
    do p = 1, size(owner)
       owner(p) = cell_owner(blk % graph % member(SECOND_FACTOR, p))
    end do

  end function point_owners

  !===================================================================!
  ! Returns the owner of every unknown of a block, the image whose part
  ! of the block's rows solves it, by its point read off the block's
  ! graph:
  !
  !      a region, over several   its cell's image, the cells divided
  !      images                   by the partitioner's breadth-first
  !                               rule on the mesh, each part connected
  !      instants divided         its moment's image, the block's own
  !      (divides_instants)       moments divided by the partitioner's
  !                               linear rule, each part consecutive,
  !                               the history with the first
  !      a join                   the image of the first of its parts
  !                               that adds a row into it (part_owners),
  !                               the parts divided among the images
  !      otherwise                this image: each image solves the
  !                               whole block
  !
  ! The line of an open line, and of a law projected on the cells of a
  ! line, is one block of the sweeps, which a cut would divide: its
  ! block every image solves whole. An unknown at no point stops the
  ! program.
  !===================================================================!

  function owners_of_unknowns(this, blk) result(owner)

    class(discretization)     , intent(in) :: this
    type(chain_block)         , intent(in) :: blk
    integer, allocatable                   :: owner(:)

    type(linear_partitioner) :: cut
    integer, allocatable :: point_owner(:), cell_owner(:), moment_owner(:), own_owner(:)
    integer              :: p, at, stride, history

    ! a join, by its parts
    if (allocated(this % parts)) then
       owner = blk % rows % part_owners()
       return
    end if
    allocate(point_owner(blk % graph % num_vertices()), source=this_image())
    if (num_images() > 1 .and. this % manifold % with_space .and. .not. this % whole_line()) then
       cell_owner = this % cell_owners()
       do p = 1, size(point_owner)
          point_owner(p) = cell_owner(blk % graph % member(SECOND_FACTOR, p))
       end do
    else if (this % divides_instants(blk)) then
       history = 0
       if (blk % depth > 0) history = blk % instant_moment(blk % depth)
       cut = linear_partitioner(num_images())
       call cut % assign_owners(stored_directed_graph(blk % graph % num_factor_vertices(FIRST_FACTOR) - history, &
            & tails=[integer ::], heads=[integer ::]), own_owner)
       moment_owner = [spread(1, 1, history), own_owner]
       do p = 1, size(point_owner)
          point_owner(p) = moment_owner(blk % graph % member(FIRST_FACTOR, p))
       end do
    end if
    stride = blk % rows % stride()
    allocate(owner(size(blk % q)), source=0)
    do p = 1, size(blk % rows % at)
       at = blk % rows % at(p)
       owner(at + 1:at + stride) = point_owner(p)
    end do
    if (any(owner == 0)) then
       error stop 'operation_lagrangian: an unknown of the block lies at no point of the manifold'
    end if

  end function owners_of_unknowns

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
       image % data_rows(j) = .not. reads_top_degree(forms(j), image % rule, nf)
    end do

  end subroutine data_form

  !===================================================================!
  ! Returns whether a law reads a component of top degree along time of
  ! one of the nf fields: the field's degree in the rule
  !===================================================================!

  pure logical function reads_top_degree(x, rule, nf)

    type(expression), intent(in) :: x, rule
    integer         , intent(in) :: nf
    integer                      :: f

    reads_top_degree = .false.
    do f = 1, nf
       if (x % highest_order_read(f) == rule % degree_of_field(f)) reads_top_degree = .true.
    end do

  end function reads_top_degree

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
       if (marches_by_stages(this % schemes % scheme(b), top_degree(this % rule, this % manifold % num_unknowns) + 1)) &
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
       staged = marches_by_stages(this % schemes % scheme(b), top_degree(this % rule, this % manifold % num_unknowns) + 1)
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
  ! Returns the derivative of the basis a coefficient names: the one
  ! of the same multi-index, the value for the coefficient zero
  !===================================================================!

  pure integer function coefficient_derivative(this, k) result(d)

    class(discretization)     , intent(in) :: this
    integer                   , intent(in) :: k

    d = this % elements % derivative_index(this % elements % alpha(:, k + 1))

  end function coefficient_derivative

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
  ! Returns whether the unknown f of a manifold is a pullback of a field
  ! of space, across a face
  !===================================================================!

  pure logical function across_face(m, f)

    type(continuous_manifold), intent(in) :: m
    integer                  , intent(in) :: f

    across_face = .false.
    if (allocated(m % across_axis)) across_face = m % across_axis(f) > 0

  end function across_face

  !===================================================================!
  ! Sets the estimate's derivatives along time at its instants, those
  ! of the parabola through its values at three instants about each:
  ! the first and the second derivative of every field, of its value's
  ! coefficient; above the second, none. A march begun from the instant
  ! before (continued) begins its first instant from them, where the
  ! initial data state the rates, rather than from zero rates, which a
  ! law quadratic in them reaches by a damped iteration. tuple(:, :, k)
  ! is the instant first + k - 1.
  !===================================================================!

  subroutine estimated_rates(this, tuple, first)

    class(discretization)     , intent(in)    :: this
    real(dp)                  , intent(inout) :: tuple(:,:,:)
    integer                   , intent(in)    :: first

    real(dp) :: s(3), w1(3), w2(3), tk
    integer  :: n, k, j, f, o, i

    n = size(tuple, 3)
    if (n < 3) return
    do k = 1, n
       j  = min(max(k - 1, 1), n - 2)
       s  = [(this % points % instant(first + j + i - 1), i = 0, 2)]
       tk = this % points % instant(first + k - 1)
       w1 = [((tk - s(2)) + (tk - s(3))) / ((s(1) - s(2)) * (s(1) - s(3))), &
            & ((tk - s(1)) + (tk - s(3))) / ((s(2) - s(1)) * (s(2) - s(3))), &
            & ((tk - s(1)) + (tk - s(2))) / ((s(3) - s(1)) * (s(3) - s(2)))]
       w2 = [2.0_dp / ((s(1) - s(2)) * (s(1) - s(3))), 2.0_dp / ((s(2) - s(1)) * (s(2) - s(3))), &
            & 2.0_dp / ((s(3) - s(1)) * (s(3) - s(2)))]
       do f = 1, this % manifold % num_unknowns
          o = this % rule % offset_of_field(f)
          if (this % rule % degree_of_field(f) >= 1) tuple(o + 2, :, k) = matmul(tuple(o + 1, :, j:j + 2), w1)
          if (this % rule % degree_of_field(f) >= 2) tuple(o + 3, :, k) = matmul(tuple(o + 1, :, j:j + 2), w2)
       end do
    end do

  end subroutine estimated_rates


  !===================================================================!
  ! Extrapolates a tuple, the last instant of the history, along time to
  ! the instant at, each unknown by the start the discretization states,
  ! start for an unknown of time alone and start_of_space for a field
  ! of space, of the field or of each coefficient of the basis of a
  ! projection:
  !
  !      START_HISTORY      every component, the value, each rate and a
  !                         reaction, the polynomial through its values
  !                         at the instants of the history given
  !                         x(at) = sum_j x(t_j) prod_{i /= j} (at - t_i) / (t_j - t_i)
  !      START_TAYLOR       of the second degree at least, the value and
  !                         each rate below the top the Taylor polynomial
  !                         at h = at - t_last of the derivatives above
  !                         it, the top not read
  !                         q^(j)(t + h) = q^(j) + h q^(j+1) + h^2/2 q^(j+2) + ...
  !      START_TAYLOR_TOP   the same, the top derivative read
  !      START_COPY         unchanged
  !
  ! The defaults are those measured fastest. Of the unknowns of time
  ! alone, the history: no component is read from another, and the
  ! scheme's relations between the rates begin at the history's own
  ! consistency, where Taylor left the rotor's velocities and
  ! accelerations, unknowns of the first degree each, as at the last
  ! instant; the rigid rotor of 360 steps took 1086 Newton steps where
  ! Taylor took 2347, and the march of the rotor of four beams by
  ! splines in 12 steps 3.3 s where it took 4.9 s, reading the top
  ! derivative or not alike. Of the fields of space, the copy: on that
  ! rotor the history, linear or quadratic, left the first residual of
  ! every block as the copy did to four digits, and its Newton steps
  ! the same; on the beam of case 8 on its hub, Taylor's stiff modes'
  ! rates times h and their stiffness began Newton at six times the
  ! residual of the copy, and Taylor reading the top derivative began
  ! it 1e4 times further from the solution than the copy, the top
  ! derivative at the instant ahead of a step the law's alone.
  !===================================================================!

  !===================================================================!
  ! Whether a block of a continued march starts from its history: a
  ! history beyond the first instant of the march. The first instant
  ! bears the initial data, which take the rows of some of its
  ! unknowns, the multipliers of a mechanism's positions and velocities
  ! there: its components solve those rows and not the laws of the
  ! moments after it, so that the history is read after it, and a
  ! block whose history is the first instant alone starts from the
  ! estimate. Begun from the first instant's copy, the rotor's dirk(2)
  ! start took 56 Newton steps at a factor of 1/64, its first step of
  ! 3.3e3 against a residual of 20; from the estimate 5 full steps.
  !
  ! A history written by another family starts the block from the
  ! estimate too. The multipliers that correct a mechanism's rates to
  ! its conditions on velocities and accelerations take up the error
  ! of the family in those rates, so that their values are its own:
  ! the rotor's norm_nu of a body was 1078 at the last instant of
  ! bdf(2) and -3718 at the next instant under dirk(2). Begun from the
  ! copy of bdf(2), the first step of dirk(2) took 22 to 39 Newton
  ! steps in the three maneuvers of the rotor and 168 in hover, its
  ! first step 1.8e5 along that multiplier against a residual of zero
  ! there; from the estimate 10 to 13, its functionals the same to ten
  ! digits.
  !
  !      history                          start
  !      none                             the estimate
  !      instant 1                        the estimate
  !      1 .. k, k > 1, another family    the estimate
  !      1 .. k, k > 1, the same family   instants 2 .. k, extrapolated
  !===================================================================!

  logical function continues_history(this, scheme, first, depth)

    class(discretization), intent(in) :: this
    type(family)         , intent(in) :: scheme
    integer              , intent(in) :: first, depth

    continues_history = this % continued .and. depth > 0 .and. first + depth - 1 > 1
    if (continues_history) continues_history = this % schemes % family_at(first + depth - 1) == scheme

  end function continues_history

  subroutine extrapolated(this, history, times, at, tuple)

    class(discretization), intent(in)    :: this
    real(dp)             , intent(in)    :: history(:,:,:), times(:), at
    real(dp)             , intent(inout) :: tuple(:,:)

    real(dp)             :: w(size(times)), h
    integer, allocatable :: chain(:)
    integer              :: f, k, a, top, nk, j, i, rule

    do j = 1, size(times)
       w(j) = 1.0_dp
       do i = 1, size(times)
          if (i /= j) w(j) = w(j) * (at - times(i)) / (times(j) - times(i))
       end do
    end do
    h  = at - times(size(times))
    nk = 1
    if (allocated(this % elements)) nk = this % elements % num_coefficients()
    do f = 1, this % manifold % num_unknowns
       top  = this % rule % degree_of_field(f)
       rule = this % start
       if (this % manifold % with_space .and. .not. this % manifold % of_time_alone(f)) rule = this % start_of_space
       if (rule == START_COPY) cycle
       if (rule /= START_HISTORY .and. top < 2) cycle
       do k = 0, nk - 1
          if (allocated(this % elements)) then
             chain = [(this % coefficient_component(f, k, a) + 1, a = 0, top)]
          else
             chain = [(this % rule % offset_of_field(f) + a + 1, a = 0, top)]
          end if
          select case (rule)
          case (START_HISTORY)
             do a = 1, size(chain)
                tuple(chain(a), :) = matmul(history(chain(a), :, :), w)
             end do
          case (START_TAYLOR)
             call taylor(chain(1:top))
          case (START_TAYLOR_TOP)
             call taylor(chain)
          end select
       end do
    end do

  contains

    !-----------------------------------------------------------------!
    ! Sets the components of the chain, from the value up, each the
    ! sum of those above it times h^i / i!
    !
    !      q^(j) <- q^(j) + h q^(j+1) + h^2/2! q^(j+2) + ...
    !-----------------------------------------------------------------!

    subroutine taylor(chain)

      integer, intent(in) :: chain(0:)
      real(dp)            :: term(size(tuple, 2)), factor
      integer             :: j, i

      do j = 0, ubound(chain, 1) - 1
         term   = tuple(chain(j), :)
         factor = 1.0_dp
         do i = j + 1, ubound(chain, 1)
            factor = factor * h / real(i - j, dp)
            term   = term + factor * tuple(chain(i), :)
         end do
         tuple(chain(j), :) = term
      end do

    end subroutine taylor

  end subroutine extrapolated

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
    allocate(r(2 * nm * ncells * nk * (top_degree(this % rule, this % manifold % num_unknowns) + 1) &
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
  ! Sets the first point of a moment as a node of every element: no
  ! basis function, so that the tuple at a quadrature point is formed
  ! as before, and, at the derivative index past the basis's last, a
  ! test function that is the weight of each quadrature point. The
  ! equation of an unknown of time alone, tested so, is its integral
  ! over the cells, stated at the first point of the moment. At the
  ! index after it, a test function that is one at the first quadrature
  ! point of the first cell and zero elsewhere: an equation tested so
  ! is stated by its value there.
  !===================================================================!

  pure subroutine with_first_point(el)

    type(element_quadrature), intent(inout) :: el

    real(dp), allocatable :: basis(:,:,:,:,:), test(:,:,:,:,:)
    integer , allocatable :: node(:,:)
    integer               :: d, nn

    d  = ubound(el % test, 1) + 1
    nn = el % num_nodes()
    allocate(basis(0:d + 1, 0:ubound(el % basis, 2), nn + 1, size(el % basis, 4), size(el % basis, 5)), &
         & source=0.0_dp)
    allocate(test(0:d + 1, 0:ubound(el % basis, 2), nn + 1, size(el % basis, 4), size(el % basis, 5)), &
         & source=0.0_dp)
    basis(0:d - 1, :, 1:nn, :, :) = el % basis
    test(0:d - 1, :, 1:nn, :, :)  = el % test
    test(d, 0, nn + 1, :, :)      = el % weight
    test(d + 1, 0, nn + 1, 1, 1)  = 1.0_dp
    allocate(node(nn + 1, size(el % node, 2)))
    node(1:nn, :)   = el % node
    node(nn + 1, :) = 1
    call move_alloc(basis, el % basis)
    call move_alloc(test, el % test)
    call move_alloc(node, el % node)
    el % weighted_row = d

  end subroutine with_first_point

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
          call affine_part(condition, values, position, slopes, given, leaves)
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
                call affine_part(stated_flux, values, position, flux_slopes, flux_given, flux_leaves)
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
                      call affine_part(stated_flux, values, position, flux_slopes, flux_given, flux_leaves)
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
                call affine_leaves(condition_rate(q), rate_leaves)
                call affine_leaves(force_rate(q), force_leaves)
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
                call affine_slopes(condition, values, position, slopes, given)
                call affine_slopes(stated_flux, values, position, flux_slopes, flux_given)
                data = given / alpha - flux_given
                ! the data's design rate: D = given / alpha - F_given,
                ! alpha the ratio of the two's slopes in a component
                rate = 0.0_dp
                if (designed) then
                   call reference_slopes(leaves, slopes, flux_leaves, flux_slopes, reference, flux_reference)
                   do q = 1, size(values)
                      call affine_slopes(condition_rate(q), values, position, rate_slopes, rate_given)
                      call affine_slopes(force_rate(q), values, position, force_slopes, force_given)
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
  ! Returns the disagreement of another representation with a solution:
  ! for each law of a stated representation along space, d^k w - w_(k)
  ! = 0 in the row of the component w_(k), the other concretion's
  ! derivative of the solution's values less the solution's component
  ! at every point of every instant, times the law's multiplier there,
  ! negated. The solution satisfies its own representation; were the
  ! other one exact, the solution's rows would be perturbed by these
  ! mismatches, and the work of a row, its multiplier times its measure
  ! m (represented_measure), is -dJ/d(its datum), so the contributions,
  ! one per point, sum to an estimate of J(other) - J(solution).
  !
  !      contribution(p) = -m(p) lambda(p) (D^k w(p) - w_(k)(p))
  !      contribution(1) + contribution(2) + ...
  !                      ~ J(other) - J(solution)
  !
  ! On an open line the row of a law is the method's relation of a
  ! segment (segment_relations), and its mismatch is that relation
  ! evaluated on the other concretion's jet of the solution's values,
  ! at the segment's head; at the first instant the rows are the closed ones. Invalid
  ! input: a solution without the multipliers of a representation along
  ! space. Without other, the disagreement along time with the
  ! enrichment of the residual's chain, or with the chain of families
  ! given (time_disagreement), and with derivatives its derivative in
  ! each column of the expansion above zero, of order one along each;
  ! with by, the blocks of the enrichment are solved by the minimizer
  ! of by.
  !===================================================================!

  function disagreement(this, solution, other, schemes, derivatives, by) result(contribution)

    class(discrete_lagrangian)     , intent(in)            :: this
    type(discrete_field)           , intent(in)            :: solution
    class(derivative_approximation), intent(in), optional  :: other
    type(chain)                    , intent(in), optional  :: schemes
    real(dp), allocatable          , intent(out), optional :: derivatives(:,:)
    type(discrete_minimizer)       , intent(in), optional  :: by
    real(dp), allocatable                                  :: contribution(:)

    type(stencil)         :: rows, lower_rows
    type(discrete_field)  :: multipliers
    real(dp), allocatable :: values(:), derivative(:), lower(:), measure(:,:,:), lower_weight(:,:), upper_weight(:,:)
    integer , allocatable :: tail(:), head(:)
    integer               :: ncells, ninst, j, i, k, c, f, law(3), point, axis
    logical               :: stated, open_line

    if (.not. present(other)) then
       contribution = this % time_disagreement(solution, schemes, derivatives, by=by)
       return
    end if

    ncells = this % points % num_cells()
    ninst  = this % points % num_instants()
    allocate(contribution(this % points % num_points()), source=0.0_dp)
    open_line = this % open_line()
    if (open_line) call this % differences % segment_relations(this % points % cells, tail, head, lower_weight, &
         & upper_weight)
    stated = .false.
    if (allocated(this % representation)) then
       do j = 1, size(this % representation)
          law = represented_component(this % representation(j) % equation(1) % graph(1))
          if (this % manifold % with_time .and. law(3) == FIRST_COORDINATE) cycle
          stated = .true.
          multipliers = solution % fields([this % representation(j) % multiplier % name])
          do i = 1, size(this % representation(j) % equation)
             law  = represented_component(this % representation(j) % equation(i) % graph(1))
             f    = law(1)
             axis = law(3) - merge(1, 0, this % manifold % with_time)
             ! the multiplier is the field: its row's work, mu, is the
             ! field times the row's measure
             if (.not. allocated(measure)) allocate(measure(ninst, ncells, 0:this % points % expansion % num_columns() - 1))
             measure = this % represented_measure(law)
             rows = other % derivative_rows(this % points % cells, axis, law(2))
             if (law(2) > 1) lower_rows = other % derivative_rows(this % points % cells, axis, law(2) - 1)
             allocate(values(ncells), derivative(ncells), lower(ncells))
             do k = 1, ninst
                values = solution % jet(this % rule % offset_of_field(f) + 1, [(this % points % point_of(k, c), c = 1, ncells)], 1)
                call rows % row_product([(c, c = 1, ncells)], values, derivative)
                if (open_line .and. k > 1) then
                   ! the other jet's order law(2) - 1, the values at order
                   ! zero, in the method's relation of each segment
                   lower = values
                   if (law(2) > 1) call lower_rows % row_product([(c, c = 1, ncells)], values, lower)
                   do c = 1, size(tail)
                      point = this % points % point_of(k, head(c))
                      contribution(point) = contribution(point) - multipliers % value(point, i) &
                           & * measure(k, head(c), 0) * (lower_weight(1, c) * lower(head(c)) &
                           & + lower_weight(2, c) * lower(tail(c)) + upper_weight(1, c) * derivative(head(c)) &
                           & + upper_weight(2, c) * derivative(tail(c)))
                   end do
                   cycle
                end if
                do c = 1, ncells
                   point = this % points % point_of(k, c)
                   contribution(point) = contribution(point) - multipliers % value(point, i) * measure(k, c, 0) &
                        & * (derivative(c) - solution % jet(this % rule % component_at(law(3), law(2), f) + 1, point, 1))
                end do
             end do
             deallocate(values, derivative, lower)
          end do
       end do
    end if
    if (.not. stated) then
       error stop 'operation_lagrangian: the disagreement reads the multipliers of a representation along space, &
            &stated as a residual and paired'
    end if

  end function disagreement

  !===================================================================!
  ! Returns the chain of the enrichment: each family of the residual's
  ! chain one order higher (enrichment), except where the enriched
  ! family of a block would read history before the first instant
  ! (bdf(p + 1) from block p + 1), which keeps the residual's own
  ! family, the error of its steps not estimated. A family of one step
  ! of the higher order in its place, the tabulated DIRK, is singular
  ! on the rotor's joints, whose conditions it meets at its stages
  ! alone.
  !===================================================================!

  function chain_of_enrichment(this) result(schemes)

    class(discretization)     , intent(in) :: this
    type(chain)                            :: schemes

    type(discretization)      :: enriched
    integer                   :: b, first, last, depth

    schemes = enrichment(this % schemes)
    enriched = this
    enriched % schemes = schemes
    do b = 1, schemes % num_blocks()
       call enriched % block_extent(b, first, last, depth)
       if (first < 1) schemes % scheme(b) = this % schemes % scheme(b)
    end do

  end function chain_of_enrichment

  !===================================================================!
  ! Returns the disagreement along time of a solution Q with the
  ! enrichment of the residual's chain (the same Lagrangian on the
  ! solution's instants and design, its chain the chain of the
  ! enrichment, marked +): the estimate of the error of the objective,
  !
  !    J+(Q+) - J(Q) ~ eta = J+(P Q) - J(Q) + mu+ . R+(P Q),
  !
  ! to second order in the error, mu+ the reverse sweep of R+ at P Q,
  ! A^T mu+ = -dJ+, the convention L = J + mu . R of every sweep. P Q
  ! is the solution's tuple at every instant; a staged block of the
  ! enrichment takes the stages of its steps solved from the solution's
  ! instants behind it, so that its stage rows are met and R+ is, at
  ! the rows of its instants, the local error of a step from the
  ! solution.
  !
  !      a row's product mu+ R+       to the point of its moment
  !      a stage's product            to the instant its step reaches
  !      the objective over a step,   to the instant the step reaches
  !        the enrichment's rule at
  !        P Q less the step's own
  !        rule at Q
  !
  ! One contribution per point, summing to eta; under a projection on
  ! the cells, to the point of the first node of each element. For a
  ! smooth maximum S = m + log(I) / rho the parts of I by the two
  ! rules, each over rho I of its own, are scaled to the difference of
  ! the two values, S+ - S. A difference node by node would set against
  ! each other the weights two rules divide between neighbouring
  ! instants.
  !
  ! With a chain given in place of the enrichment, + is that chain on
  ! the same instants, and the contribution of a step is the change of
  ! J_h were that step's family replaced by the chain's there: J_h(+) -
  ! J_h, the first-order change in each step's family, and with it the
  ! error of the chain's family at the step, (J - J_h) less the
  ! contribution. Invalid input: a residual without a chain or an
  ! objective, an inequality on a functional of the state, a solution
  ! on another manifold or stored over checkpoints, a chain of other
  ! blocks or one whose block would read history before the first
  ! instant.
  !===================================================================!

  function time_disagreement(this, solution, schemes, derivative, by) result(contribution)

    type(discrete_minimizer)  , intent(in), optional  :: by

    class(discretization)     , intent(in)            :: this
    type(discrete_field)      , intent(in)            :: solution
    type(chain)               , intent(in), optional  :: schemes
    real(dp), allocatable     , intent(out), optional :: derivative(:,:)
    real(dp), allocatable                             :: contribution(:)

    type(discretization)      :: base, plus
    type(discrete_field) :: state, replay, value_field, value_plus
    type(chain_block) :: blk
    type(stencil), allocatable :: rows_along(:,:)
    real(dp), allocatable :: coarse(:,:,:,:), tuple(:,:,:,:), stages(:,:,:,:,:), zeros(:,:,:,:,:)
    real(dp), allocatable :: value(:,:), total(:), gradient(:,:,:), partial(:,:), density(:), term(:), term_plus(:)
    real(dp), allocatable :: adjoint(:,:,:,:), incoming(:,:,:,:), reaction(:,:,:), gauge(:,:,:), in_design(:,:)
    real(dp), allocatable :: jets(:,:), mu(:,:), x(:), y(:), density_jet(:,:), term_column(:), x1(:), y1(:), b1(:)
    real(dp), allocatable :: jacobian_weight(:)
    integer , allocatable :: stage_node(:,:,:), base_node(:,:,:), jacobian_row(:), jacobian_column(:), row_point(:)
    type(many_to_one) :: points_of_rows, rows_of_entries
    character(len=32), allocatable :: names(:)
    integer :: stride, nf, ncells, ninst, npts, ncol, nd, nb, b, first, last, depth, k, c, f, top, r, m, width
    integer :: d, column
    logical :: face, expanding, jacobian_defined
    real(dp) :: growth
    character(len=250) :: message

    if (.not. (this % with_chain .and. allocated(this % objective))) then
       error stop 'operation_lagrangian: the disagreement along time compares a chain with its enrichment through &
            &the objective; the residual has no chain or no objective'
    end if
    ! its derivative along each expansion, of order one: the
    ! enrichment's stages solved with their derivatives, the objective's
    ! density's derivatives at the nodes, and the rows' products' by the
    ! product rule, the multipliers' derivative by the adjoint of order
    ! one and the rows' at P Q by A x - b, x the state's derivative and b
    ! the expansion's right side
    expanding = present(derivative)
    if (expanding) then
       if (this % points % expansion % order < 1) then
          error stop 'operation_lagrangian: the derivative of the disagreement is read along an expansion of order &
               &one at least'
       end if
       if (this % objective % weight > 0.0_dp) then
          error stop 'operation_lagrangian: the derivative of the disagreement is formed for an integral objective'
       end if
    end if
    if (allocated(this % functional_weight)) then
       if (any(this % functional_weight /= 0.0_dp)) then
          error stop 'operation_lagrangian: the disagreement along time reads the objective alone; an inequality on &
               &a functional of the state enters it'
       end if
    end if
    if (allocated(solution % objective_value)) then
       error stop 'operation_lagrangian: the disagreement along time reads the stages of the solution''s steps, &
            &which a solution stored over checkpoints does not retain'
    end if

    stride = this % rule % num_components()
    nf     = this % manifold % num_unknowns
    base = this
    ! the instants and the design are the solution's
    select type (on => solution % on)
    type is (discrete_manifold)
       if (.not. on % identity % matches(this % points % identity)) then
          error stop 'operation_lagrangian: the solution is a field on another manifold than the residual''s'
       end if
       base % points = on
    class default
       error stop 'operation_lagrangian: the disagreement along time reads a solution at the points of a manifold'
    end select
    plus = base
    if (present(schemes)) then
       if (schemes % num_blocks() /= base % schemes % num_blocks()) then
          error stop 'operation_lagrangian: the chain the solution is compared with has the blocks of the residual''s'
       end if
       plus % schemes = schemes
    else
       plus % schemes = base % chain_of_enrichment()
    end if

    ncells = plus % points % num_cells()
    ninst  = plus % points % num_instants()
    npts   = plus % points % num_points()
    ncol   = plus % points % expansion % num_columns()
    nd     = top_degree(plus % rule, nf) + 1
    nb     = plus % schemes % num_blocks()
    width  = stride * ncells

    ! the solution's tuple at every instant and cell, in every column
    allocate(coarse(stride, ncells, ninst, 0:ncol - 1))
    do k = 1, ninst
       do c = 1, ncells
          coarse(:, c, k, :) = solution % jet(1:stride, plus % points % point_of(k, c), 1:ncol)
       end do
    end do
    rows_along = plus % space_rows()

    ! the stages of each staged block of the enrichment, solved from the
    ! solution's instants behind it, the block's own instants then
    ! returned to the solution's
    top = 1
    do b = 1, nb
       top = max(top, plus % schemes % scheme(b) % num_stages())
       call plus % block_extent(b, first, last, depth)
       if (first < 1) then
          write(message,'(a,i0,a,i0,a,i0)') 'operation_lagrangian: block ', b, ' of the enrichment reads ', depth, &
               & ' instants of history before instant ', first + depth
          error stop trim(message)
       end if
    end do
    allocate(stages(stride, ncells, top, ninst, 0:ncol - 1), source=0.0_dp)
    tuple = coarse
    do b = 1, nb
       if (.not. marches_by_stages(plus % schemes % scheme(b), nd)) cycle
       call plus % block_extent(b, first, last, depth)
       call plus % solve_block(plus % schemes % scheme(b), first, last, depth, rows_along, origin, tuple, stages, &
            & expand=expanding, by=by)
       tuple(:, :, first + depth:last, :) = coarse(:, :, first + depth:last, :)
    end do
    ! the stages' columns of an expansion another image owns, left zero
    ! by the solves: summed over the images, every image has each
    if (expanding .and. plus % shares_expansions()) then
       call columns_above_summed(stages, size(stages), ncol, over=plus % over_images)
    end if

    ! P Q, its nodes by the enrichment's quadrature
    allocate(value(npts, nf))
    do k = 1, ninst
       do c = 1, ncells
          do f = 1, nf
             value(plus % points % point_of(k, c), f) = coarse(plus % rule % offset_of_field(f) + 1, c, k, 0)
          end do
       end do
    end do
    allocate(names(nf))
    names = plus % manifold % unknown_name(1:nf)
    state = discrete_field(plus % points, value, names)
    allocate(state % jet(stride, npts, ncol))
    do k = 1, ninst
       do c = 1, ncells
          state % jet(:, plus % points % point_of(k, c), :) = coarse(:, c, k, :)
       end do
    end do
    state % slot = [(plus % rule % offset_of_field(f) + 1, f = 1, nf)]
    state % rule = plus % rule
    replay = state
    call plus % quadrature_nodes(origin, coarse, stages, state, stage_node)

    ! the objective over each step: its integral by the enrichment's
    ! rule at P Q less that by the step's own rule at Q, the rules'
    ! weights at their nodes, the solution's nodes numbered again by its
    ! own chain; a functional on a face of time has no rule along time
    ! and the same value at P Q as at Q
    allocate(contribution(npts), source=0.0_dp)
    if (expanding) allocate(derivative(npts, ncol - 1), source=0.0_dp)
    face = this % objective % integrated_part == TIME_FACE
    if (expanding) then
       call this % objective % differential(solution, gradient, partial, density, density_jet)
    else
       call this % objective % differential(solution, gradient, partial, density)
    end if
    if (.not. face) then
       top = 1
       do b = 1, base % schemes % num_blocks()
          top = max(top, base % schemes % scheme(b) % num_stages())
       end do
       allocate(zeros(stride, ncells, top, ninst, 0:ncol - 1), source=0.0_dp)
       call base % quadrature_nodes(origin, coarse, zeros, replay, base_node, density=density, step_term=term)
       ! each column's step terms, the rule's weights the same
       if (expanding) then
          do column = 1, ncol - 1
             call base % quadrature_nodes(origin, coarse, zeros, replay, base_node, density=density_jet(:, column), &
                  & step_term=term_column)
             derivative(:, column) = derivative(:, column) - term_column
          end do
       end if
    end if
    if (expanding) then
       call plus % objective % differential(state, gradient, partial, density, density_jet)
    else
       call plus % objective % differential(state, gradient, partial, density)
    end if
    if (.not. face) then
       if (expanding) then
          do column = 1, ncol - 1
             call plus % quadrature_nodes(origin, coarse, stages, replay, base_node, density=density_jet(:, column), &
                  & step_term=term_column)
             derivative(:, column) = derivative(:, column) + term_column
          end do
       end if
       call plus % quadrature_nodes(origin, coarse, stages, replay, base_node, density=density, step_term=term_plus)
       if (this % objective % weight > 0.0_dp) then
          ! a smooth maximum, m + log(I) / rho: each step's part of I by
          ! its rule, over rho I of its own image, the enrichment's scaled
          ! by exp(rho (S+ - S)) to the solution's I, and the difference
          ! scaled to S+ - S, the difference of the two values
          value_field = this % objective % at(solution)
          value_plus  = plus % objective % at(state)
          growth = exp(this % objective % weight * (value_plus % value(1, 1) - value_field % value(1, 1)))
          if (growth /= 1.0_dp) then
             contribution = contribution + (value_plus % value(1, 1) - value_field % value(1, 1)) &
                  & * (growth * term_plus - term) * this % objective % weight / (growth - 1.0_dp)
          end if
       else
          contribution = contribution + term_plus - term
       end if
    end if

    ! the reverse sweep of the enrichment at P Q, block after block from
    ! the last, each row's multiplier times the row's residual there
    call plus % allocate_multipliers(partial, ninst, adjoint, incoming, reaction, gauge, in_design)
    do b = nb, 1, -1
       call plus % block_extent(b, first, last, depth)
       call plus % block_rows(plus % schemes % scheme(b), first, last, depth, rows_along, origin, coarse(:, :, :, 0), &
            & stages(:, :, :, :, 0), .true., blk)
       call plus % block_inputs(blk)
       allocate(jets(size(blk % q), 0:0), mu(size(blk % q), 0:0), source=0.0_dp)
       jets(:, 0) = blk % q
       call plus % adjoint_order(origin, blk, 0, 1, jets, mu, gradient, stage_node, incoming, x, by=by)
       call rows_evaluated(blk % rows, plus % rows_design(blk % rows), blk % q, y, blk % inputs)
       ! the point of each row, at its cell and its moment's first instant
       allocate(row_point(size(y)))
       do r = 1, size(y)
          m = (r - 1) / width + 1
          c = mod(r - 1, width) / stride + 1
          k = findloc(blk % instant_moment >= m, .true., dim=1)
          row_point(r) = plus % points % point_of(first + k - 1, c)
       end do
       points_of_rows = many_to_one(of=row_point, from=size(y), to=npts)
       ! each row's product summed into its point
       contribution = contribution + points_of_rows % sum(x * y)
       ! along each expansion: the multipliers' derivative x1 by the
       ! adjoint of order one, the rows' y1 = A x - b at P Q, and the
       ! product's derivative x1 y + x y1 at each row
       if (expanding) then
          mu(:, 0) = x
          call blk % rows % explicit_jacobian(blk % rows % unknown_graph(), blk % rows % bind(blk % inputs), 1, &
               & jacobian_row, jacobian_column, jacobian_weight, jacobian_defined)
          rows_of_entries = many_to_one(of=jacobian_row, from=size(jacobian_row), to=size(blk % q))
          deallocate(jets)
          allocate(jets(size(blk % q), 0:1), source=0.0_dp)
          jets(:, 0) = blk % q
          do d = 1, plus % points % expansion % num_expansions()
             column = plus % points % expansion % column(d, 1)
             call blk % from_points(EVERY_MOMENT, origin, coarse(:, :, :, column), jets(:, 1), &
                  & stages(:, :, :, :, column))
             call plus % adjoint_order(origin, blk, 1, d, jets, mu, gradient, stage_node, incoming, x1, by=by)
             call plus % expansion_source(blk, origin, d, 1, coarse, stages, b1)
             ! y1 = A x - b, the jacobian's entries summed into their rows
             y1 = -b1
             y1 = y1 + rows_of_entries % sum(jacobian_weight * jets(jacobian_column, 1))
             ! the product's derivative at each row summed into its point
             derivative(:, column) = derivative(:, column) + points_of_rows % sum(x1 * y + x * y1)
          end do
       end if
       deallocate(jets, mu, x, row_point)
    end do

  end function time_disagreement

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

    call affine_part(equation % graph(1), values, position, slopes, given, leaves)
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
  ! Returns an expression as an affine function of the components of
  ! the unknowns it reads at one point, at zero state, given = -x
  ! there:
  !
  !      slopes(1) q_1 + slopes(2) q_2 + ...  - given
  !
  ! leaves(:, k) the field, the coordinate and the order of the
  ! component k, and its order along the first coordinate too for a
  ! derivative along space; for a derivative along several coordinates
  ! after the first (ALONG_SEVERAL) its total order and then its orders
  ! along them, leaves(5:, k); in the order of the expression's own
  ! tuple
  !===================================================================!

  subroutine affine_part(g, values, position, slopes, given, leaves)

    type(expression)          , intent(in)  :: g
    real(dp)                  , intent(in)  :: values(:), position(:)
    real(dp), allocatable     , intent(out) :: slopes(:)
    real(dp)                  , intent(out) :: given
    integer , allocatable     , intent(out) :: leaves(:,:)

    call affine_slopes(g, values, position, slopes, given)
    call affine_leaves(g, leaves)

  end subroutine affine_part

  !===================================================================!
  ! Returns the slopes and the given value of an expression's affine
  ! part at one point, in the order of its leaves (affine_part): the
  ! part that changes from point to point
  !===================================================================!

  subroutine affine_slopes(g, values, position, slopes, given)

    type(expression)          , intent(in)  :: g
    real(dp)                  , intent(in)  :: values(:), position(:)
    real(dp), allocatable     , intent(out) :: slopes(:)
    real(dp)                  , intent(out) :: given

    integer , allocatable :: reads(:)
    real(dp), allocatable :: q(:), grad(:)
    real(dp)              :: value

    call g % read_components(reads)
    allocate(q(0:g % num_components() - 1), grad(0:g % num_components() - 1), source=0.0_dp)
    call g % gradient_at(q, values, value, grad, position)
    given  = -value
    slopes = grad(reads)

  end subroutine affine_slopes

  !===================================================================!
  ! Returns the leaves of an expression's affine part (affine_part):
  ! the part the expression alone fixes, the same at every point
  !===================================================================!

  subroutine affine_leaves(g, leaves)

    type(expression)          , intent(in)  :: g
    integer , allocatable     , intent(out) :: leaves(:,:)

    type(expression_vertex), allocatable :: v(:)
    integer , allocatable                :: reads(:)
    integer                              :: k, i, along

    call g % read_components(reads)
    v = g % vertices()
    allocate(leaves(4 + max(g % num_coordinates() - FIRST_COORDINATE, 0), size(reads)), source=0)
    do k = 1, size(reads)
       do i = 1, size(v)
          if (v(i) % kind /= VERTEX_LEAF .or. v(i) % position /= ARGUMENT_STATE) cycle
          if (v(i) % along == ALONG_SEVERAL) then
             if (g % indexed_at(orders_of(v(i), g % num_coordinates()), v(i) % field) /= reads(k)) cycle
             leaves(1:4, k) = [v(i) % field, ALONG_SEVERAL, v(i) % order, v(i) % mixed_order]
             leaves(5:4 + size(v(i) % cross), k) = v(i) % cross
             exit
          end if
          along = merge(FIRST_COORDINATE, v(i) % along, v(i) % order == 0)
          if (g % component_at(along, v(i) % order, v(i) % field, v(i) % mixed_order) /= reads(k)) cycle
          leaves(1:4, k) = [v(i) % field, along, v(i) % order, v(i) % mixed_order]
          exit
       end do
    end do

  end subroutine affine_leaves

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

end module operation_lagrangian
