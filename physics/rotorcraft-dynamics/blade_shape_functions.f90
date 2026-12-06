!=====================================================================!
! The shape functions of a flexible blade along its span, as the
! rotor's blades read them (rotorcraft_dynamics), for the rotor's page
! to draw while a blade's method and degree are chosen.
!
! The blade's mesh is the shelf's (body_mesh) on the span's axis,
! span_points - 1 cells of the unit span x / L. A plate's and a
! solid's shape functions are the tensor products of this axis's with
! those across the chord and the thickness, so the span's axis is the
! factor the blade's deflection along the span reads.
!
!      method          blade         along the span
!      isogeometric    any           the splines of the degree, the
!                                    patch's open knots, C^(p - 1)
!      finite_element  beam, plate   the vertex jets of the order
!                                    (p - 1) / 2, Hermite's cubic at 3
!      finite_element  solid         the lattice values of the degree,
!                                    at the Gauss-Lobatto points, C0
!
! Every function is evaluated by the library: a patch's by its jets at
! the parameters (jets_at), an element's by its table at a rule of the
! samples, mapped onto each segment, which scales the slope functions
! by the segment's length (tabulated, mapped). The global function of
! an element's coefficient is the element's numbering by supports
! (numbered), the one of the rotor's discretization.
!
! A degree of 0 is the rotor's default: 2 for a solid, else 3.
!
! The program writes a record basis (method, blade, degree,
! functions, cells, continuity) and one record function a global
! function: its index, the order of the jet its coefficient reads at
! its node (0 the value, 1 the slope; 0 for a spline), and the samples
! x and value over its support.
!
!      blade_shape_functions blade=beam method=isogeometric degree=3 span_points=9
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

program blade_shape_functions

  use util_precision            , only : dp
  use operation_reference_element, only : reference_element, quadrature_rule, element_table, CELL_SEGMENT
  use operation_isogeometric    , only : isogeometric
  use operation_finite_element  , only : finite_element
  use operation_elasticity      , only : BODY_BEAM
  use shelf                     , only : body_mesh
  use telemetry_link            , only : command, downlink

  implicit none

  type(command)         :: setup
  type(downlink)        :: link
  type(body_mesh)       :: span
  character(len=:), allocatable :: blade, method
  real(dp), allocatable :: x(:), value(:,:)
  integer , allocatable :: jet_order(:)
  integer               :: degree, span_points, samples, cells, continuity, g

  ! THE SETUP: the blade, its method and degree, its points along the
  ! span, and the samples a cell
  call setup % declare('blade', 'blade', 'beam', [character(len=5) :: 'beam', 'plate', 'solid'], 'the model &
       &of the blade, whose method reads its law''s order along the span')
  call setup % declare('method', 'blade', 'finite_element', [character(len=14) :: 'finite_element', &
       & 'isogeometric'], 'the mesh of the blade, as the rotor''s method_<deg>')
  call setup % declare('degree', 'blade', 0, 'the degree of the shape functions; 0, the rotor''s default: 3 &
       &for a beam and a plate and 2 for a solid', low=0, high=8)
  call setup % declare('span_points', 'blade', 9, 'the points of the blade along its span; by isogeometric, &
       &span_points - 1 spans', low=2, high=64)
  call setup % declare('samples', 'drawing', 32, 'the samples of each cell', low=2, high=256)
  call setup % receive('blade_shape_functions')

  blade       = setup % word('blade')
  method      = setup % word('method')
  degree      = setup % whole('degree')
  span_points = setup % whole('span_points')
  samples     = setup % whole('samples')
  cells       = span_points - 1

  ! the rotor's default degree
  if (degree == 0 .and. blade == 'solid') degree = 2
  if (degree == 0) degree = 3

  ! the samples along the unit span, samples a cell, both ends of each
  ! cell among them
  allocate(x(cells * samples + 1))
  do g = 1, size(x)
     x(g) = real(g - 1, dp) / real(size(x) - 1, dp)
  end do

  ! THE SPAN'S BASIS: the shelf's mesh of the blade on its span's axis
  span = body_mesh(method, BODY_BEAM, [0.0_dp], [1.0_dp], degree, [cells])
  select type (basis => span % shape_functions)
  type is (isogeometric)
     call evaluate_patch(basis)
     continuity = degree - 1
  type is (finite_element)
     call evaluate_elements()
  end select

  ! THE RECORDS
  call link % open('records.jsonl')
  call setup % send(link)
  call link % begin('basis')
  call link % put('method', method)
  call link % put('blade', blade)
  call link % put('degree', degree)
  call link % put('functions', size(value, 1))
  call link % put('cells', cells)
  call link % put('continuity', continuity)
  call link % send()
  do g = 1, size(value, 1)
     call send_function(g)
  end do
  call link % close()

contains

  ! the splines of the patch at each sample: x = L u on the unit span,
  ! the functions not zero on the span holding u
  subroutine evaluate_patch(basis)

    type(isogeometric), intent(in) :: basis

    real(dp), allocatable :: jet(:,:)
    integer , allocatable :: global(:)
    integer               :: q

    allocate(value(basis % patches(1) % num_points(), size(x)), jet_order(basis % patches(1) % num_points()))
    value     = 0.0_dp
    jet_order = 0
    do q = 1, size(x)
       call basis % patches(1) % jets_at([x(q)], reshape([0], [1, 1]), jet, global)
       value(global, q) = jet(1, :)
    end do

  end subroutine evaluate_patch

  ! the element of each cell at the samples of a cell, mapped onto it,
  ! the coefficients numbered by their supports; a solid's lattice
  ! values, a beam's and a plate's vertex jets
  subroutine evaluate_elements()

    type(reference_element) :: element
    type(element_table)     :: table
    type(quadrature_rule)   :: rule
    real(dp), allocatable   :: weight(:), position(:,:), jet(:,:,:)
    integer , allocatable   :: global(:,:)
    integer                 :: count, e, c, q, order

    ! the element along the span
    if (blade == 'solid') then
       element    = reference_element(CELL_SEGMENT, 0, degree)
       order      = 0
       continuity = 0
    else
       if (mod(degree, 2) == 0) error stop 'blade_shape_functions: the vertex jets of order r on a segment are &
            &of the degree 2 r + 1; a beam''s or a plate''s finite element is of an odd degree'
       order      = (degree - 1) / 2
       element    = reference_element(CELL_SEGMENT, order)
       continuity = order
    end if

    ! the coefficients of the span's cells numbered by their supports,
    ! the cell e from the point e to the point e + 1
    call element % numbered(reshape([(e, e + 1, e = 1, cells)], [2, cells]), global, count)
    allocate(value(count, size(x)), jet_order(count))
    value = 0.0_dp

    ! the rule of the samples of the reference segment, their weights
    ! unread
    rule  = quadrature_rule(reshape(x(1:samples + 1) * cells, [1, samples + 1]), spread(0.0_dp, 1, samples + 1))
    table = element % tabulated(rule, reshape([0], [1, 1]))

    ! each cell's coefficients at its samples, its jet's order the
    ! coefficient's within its vertex, the vertex outer
    do e = 1, cells
       call table % mapped(reshape([x((e - 1) * samples + 1), x(e * samples + 1)], [1, 2]), weight, position, jet)
       do c = 1, size(global, 1)
          do q = 1, samples + 1
             value(global(c, e), (e - 1) * samples + q) = jet(1, c, q)
          end do
          jet_order(global(c, e)) = merge(mod(c - 1, order + 1), 0, c <= 2 * (order + 1))
       end do
    end do

  end subroutine evaluate_elements

  ! the record of the global function g: its samples over its support,
  ! the least range holding every sample not zero
  subroutine send_function(g)

    integer, intent(in) :: g

    integer :: first, last

    first = findloc(abs(value(g, :)) > 0.0_dp, .true., dim=1)
    last  = findloc(abs(value(g, :)) > 0.0_dp, .true., dim=1, back=.true.)
    if (first == 0) return
    first = max(1, first - 1)
    last  = min(size(x), last + 1)
    call link % begin('function')
    call link % put('index', g)
    call link % put('jet_order', jet_order(g))
    call link % put('x', x(first:last))
    call link % put('value', value(g, first:last))
    call link % send()

  end subroutine send_function

end program blade_shape_functions
