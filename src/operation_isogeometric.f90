!=====================================================================!
! Module that states the isogeometric method: the law tested against
! the basis of a spline patch, the patch's own geometry, on its spans.
! The unknown and its multiplier are expanded in the patch's basis, a
! coefficient at each control point, and each row is the law tested
! with one basis function, as the finite element method tests it with
! an element's, the quadrature that of the spans.
!
!      control points   o----o----o----o----o      the points of the
!                       |    |    |    |    |      region, at the images
!      spans            +---------+---------+      of their Greville
!                         span 1    span 2         abscissae
!
! The region is discretized at the patch's control points
! (control_points(patch), operation_manifold), each span a cell over
! the control points of its functions, and the method reads the patch:
!
!      omega_h = omega % discretize(time=points(n), space=control_points(patch))
!      L_h     = L % discretize(omega_h, time=..., space=isogeometric(patch))
!
! A region of several patches is discretized at their control points
! joined along the faces they share (joined_points, operation_spline),
! control_points(patches) and isogeometric(patches), each patch's spans
! cells of the region and its basis joined continuous across the shared
! faces, C0: the space of a law of the second order. A law that reads
! derivatives across the cells, of the fourth order or above, reads
! patches joined C^s, s its order, control_points(patches, s) and
! isogeometric(patches, s): the joined basis's space whose derivatives
! to the order s are continuous across the shared faces, the jumps
! there reduced to the region's coefficients (smooth_points), each
! span's functions combining them by their shares (combined). Joined
! C^1, it approximates at the order p + 1 where each patch is C^(p-2)
! at most across its knots and the patches meet as bilinear maps do;
! a patch's own knots give its continuity within it.
!
!      control_points(patches, 1)    the coefficients the C^1 join
!      isogeometric(patches, 1)      keeps, the jumps of the gradient
!                                    across each shared face zero
!
!      patch 1   patch 2       a face of the region is faces of the
!      +----+----@----+----+   patches, each condition stated in the
!      |    |    @    |    |   patch whose face contains its point
!      +----+----@----+----+
!
! A patch whose net closes along a parameter (closed, operation_spline)
! shares its seam with itself, joined as two patches are. A face of the
! region may also be a part of a face of a patch, as a side of a box is
! a part of the outer face of a ring about a section; its quadrature is
! then the spans of that part.
!
! The parameters of the patch are the chart of the region (region,
! operation_manifold). Where a parameter takes the value of an end knot
! the face is the patch's face at that end, its points the joined
! points of the net's line there, found by net index (chart_face): the
! curve r = 0 of a ring is its inner face.
!
! A coefficient is a value, the law's components formed from the
! control values by the basis's derivatives, its continuity the
! basis's across the spans: a law tested with the derivatives of the
! order k of its test functions, of the order 2k along space, is
! conforming where the basis is C^(k-1) across every span, every
! interior knot of a multiplicity at most p - k + 1, with no
! derivative among the coefficients. A fourth-order law reads the
! second derivatives, the patch of degree 2 or more with simple knots.
!
! A condition on a face of the region states the field's value or its
! derivative at the face's control points, each at the image of its
! Greville abscissae: the sum of the control values times the basis
! there (face_rows), so that the data are interpolated at the
! abscissae of the face's trace, at the order p + 1 of the patch. A
! condition on the value takes the row of the face's point, on a
! derivative of the order o the row of the control point o places
! inward, the clamped edge of a plate its two outer layers. A
! condition reading a derivative of an order along the face's normal
! above the order the law determines states a flux, a natural
! condition, and enters the law's rows by its work on the face, at the
! patch's rule on the face's spans (face_quadrature).
!
!      face   o----o----o----o      u   = g   the row of the face's point
!             |    |    |    |      u_n = g'  the row of the point
!             o----o----o----o                inward
!
! The control points may move with the design: the rate of each joined
! point in each design coordinate given, the shape of the region is
! then a design. The patches' points are those at the design zero, and
! at the design s each point is P(0) + s dP/ds (at_design). Each
! quadrature point moves with the points of its span's functions, and
! the elements state that motion and its gradient, from which the rates
! of the weights, of the basis's derivatives and of the test functions
! follow (element_quadrature, operation_derivative_approximation):
!
!      isogeometric(patches, point_rate=rate)   rate(:, g, l) = dP_g/ds_l
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_isogeometric

  use util_precision                    , only : dp
  use view_mesh                         , only : mesh, values_of
  use operation_stencil                 , only : stencil
  use operation_reference_element       , only : quadrature_rule, conormal, CELL_SEGMENT, CELL_QUADRANGLE, &
       & CELL_HEXAHEDRON
  use operation_spline                  , only : spline_patch, joined_points, smooth_points
  use operation_derivative_approximation, only : derivative_approximation, element_quadrature, tested, jet_indices

  implicit none

  private

  public :: isogeometric

  !-------------------------------------------------------------------!
  ! Type that models the isogeometric method of patches joined along the
  ! faces they share: global(i, b) the joined point of the control point
  ! i of patch b; joined C^s, the coefficient of the joined point g the
  ! sum over e = first(g) .. first(g + 1) - 1 of share(e) times the
  ! region's coefficient dof(e), retained(j) the joined point of the
  ! region's coefficient j (smooth_points), and width the most
  ! coefficients a span's functions combine; where the points move with
  ! the design, point_rate(:, g, l) the rate of the joined point g in
  ! the design coordinate l, the patches' points those at the design
  ! zero
  !-------------------------------------------------------------------!

  type, extends(derivative_approximation) :: isogeometric

     type(spline_patch), allocatable :: patches(:)
     integer           , allocatable :: global(:,:)
     integer                         :: smoothness = 0
     integer           , allocatable :: first(:), dof(:), retained(:)
     real(dp)          , allocatable :: share(:)
     integer                         :: width = 0
     real(dp)          , allocatable :: point_rate(:,:,:)

   contains

     procedure :: derivative_rows
     procedure :: projects
     procedure :: elements
     procedure :: at_design
     procedure :: face_rows
     procedure :: face_quadrature
     procedure :: chart_face

     procedure, private, non_overridable :: patch_face
     procedure, private, non_overridable :: patch_intersection
     procedure, private, non_overridable :: contained_faces
     procedure, private, non_overridable :: combined
     procedure, private, non_overridable :: combined_nodes
     procedure, private, non_overridable :: shares_faces
     procedure, private, non_overridable :: require_points
  end type isogeometric

  interface isogeometric
     module procedure create
     module procedure create_joined
  end interface isogeometric

contains

  !===================================================================!
  ! Creates the method of a patch; its order is one more than the
  ! patch's highest degree
  !===================================================================!

  function create(patch) result(this)

    type(spline_patch), intent(in) :: patch
    type(isogeometric)             :: this

    this = create_joined([patch])

  end function create

  !===================================================================!
  ! Creates the method of patches joined along the faces they share, C^0
  ! or of the smoothness given (smooth_points); its order is one more
  ! than the highest degree of any. With point_rate, the joined points
  ! move with the design: point_rate(:, g, l) the rate of the joined
  ! point g in the design coordinate l, the patches' points those at
  ! the design zero. Invalid input: a rate of other than one column per
  ! joined point, each of the points' space.
  !===================================================================!

  function create_joined(patches, smoothness, point_rate) result(this)

    type(spline_patch), intent(in)           :: patches(:)
    integer           , intent(in), optional :: smoothness
    real(dp)          , intent(in), optional :: point_rate(:,:,:)
    type(isogeometric)                       :: this

    integer, allocatable :: nodes(:)
    integer              :: a, b, e
    character(len=250)   :: message

    this % patches = patches
    this % global  = joined_points(patches)
    if (present(point_rate)) then
       if (size(point_rate, 1) /= size(patches(1) % point, 1) .or. size(point_rate, 2) /= maxval(this % global)) then
          write(message,'(a,i0,a,i0,a,i0,a,i0)') 'operation_isogeometric: the rate of the points is one column per &
               &joined point, each of the points'' space; rows = ', size(point_rate, 1), ', columns = ', &
               & size(point_rate, 2), ', space = ', size(patches(1) % point, 1), ', joined points = ', &
               & maxval(this % global)
          error stop trim(message)
       end if
       this % point_rate = point_rate
    end if
    this % order   = maxval([((patches(b) % axis(a) % degree, a = 1, patches(b) % dimension), &
         &                    b = 1, size(patches))]) + 1
    if (present(smoothness)) this % smoothness = smoothness
    call smooth_points(patches, this % global, this % smoothness, this % first, this % dof, this % share, &
         & this % retained)
    do b = 1, size(patches)
       do e = 1, patches(b) % num_cells()
          nodes = this % combined_nodes(b, patches(b) % span_functions(e))
          this % width = max(this % width, size(nodes))
       end do
    end do

  end function create_joined

  !===================================================================!
  ! Returns no relation among the components a point stores: a stencil
  ! with no entries over the control points
  !===================================================================!

  function derivative_rows(this, cells, axis, derivative) result(rows)

    class(isogeometric), intent(in) :: this
    type(mesh)         , intent(in) :: cells
    integer            , intent(in) :: axis, derivative
    type(stencil)                   :: rows

    character(len=250) :: message

    associate (u1 => this, u2 => derivative); end associate
    if (axis < 1 .or. axis > cells % dimension) then
       write(message,'(a,i0,a,i0)') 'operation_isogeometric: the axis must be one of the region; &
            &axis = ', axis, ', dimension = ', cells % dimension
       error stop trim(message)
    end if
    rows = stencil([integer ::], [integer ::], [real(dp) ::], spread(0.0_dp, 1, cells % num_vertices()), &
         & 'no relation')

  end function derivative_rows

  !===================================================================!
  ! Returns true: the method projects the law on the spans
  !===================================================================!

  pure logical function projects(this)
    class(isogeometric), intent(in) :: this
    associate (u1 => this); end associate
    projects = .true.
  end function projects

  !===================================================================!
  ! Returns the spans of the patches as the elements: each over the
  ! points of its functions, a value at each, at the product of
  ! Gauss-Legendre rules of p + 1 points, the basis's value and its
  ! derivatives along the axes of the space to the order named; a span
  ! of fewer functions than another repeats its first point past its
  ! own, with no basis there. The law determines coefficients of the
  ! order k, its derivatives to that order continuous across the cells:
  ! the basis has them where it is C^k across every span, and the
  ! coefficients are the values. Where the points move with the design,
  ! each quadrature point moves with the points of its span's functions,
  ! the patch's map being the sum of its functions times their points:
  !
  !      v = sum over c of R_c dP_c/ds,   dv/dx = sum over c of
  !                                        dP_c/ds (dR_c/dx)^T
  !
  ! Invalid input: a patch less smooth across a knot than the law reads,
  ! patches joined C0 under a law that reads derivatives across the
  ! cells, a region of other points than the patches' control points, or
  ! points that move in a space of a higher dimension than the patch's.
  !===================================================================!

  function elements(this, cells, order, derivatives) result(set)

    class(isogeometric), intent(in) :: this
    type(mesh)         , intent(in) :: cells
    integer            , intent(in) :: order, derivatives
    type(element_quadrature)        :: set

    type(quadrature_rule) :: rule
    real(dp), allocatable :: centre(:), weight(:), position(:,:), jet(:,:,:), jets(:,:,:), motion(:,:,:)
    integer , allocatable :: beta(:,:), global(:), nodes(:), first_order(:,:)
    integer               :: n, d, nl, ne, nq, e, b, a, kind, k, c, m, l, q
    character(len=250)    :: message

    ! the basis C^(p - m) across a knot of multiplicity m
    do b = 1, size(this % patches)
       associate (patch => this % patches(b))
         do a = 1, patch % dimension
            associate (axis => patch % axis(a))
              do k = axis % degree + 1, axis % num_functions() - 1
                 if (axis % knot(k) == axis % knot(k - 1) .or. axis % knot(k) <= axis % knot(axis % degree) .or. &
                      & axis % knot(k) >= axis % knot(axis % num_functions())) cycle
                 if (axis % degree - count(axis % knot == axis % knot(k)) < order) then
                    write(message,'(a,i0,a,i0,a,i0)') 'operation_isogeometric: the law reads the derivatives of &
                         &the order ', order, ' across the spans; along the parameter ', a, ' the basis is C^', &
                         & axis % degree - count(axis % knot == axis % knot(k))
                    error stop trim(message)
                 end if
              end do
            end associate
         end do
       end associate
    end do
    if (order > this % smoothness .and. this % shares_faces()) then
       write(message,'(a,i0,a,i0,a)') 'operation_isogeometric: the law reads the derivatives of the order ', order, &
            & ' across the cells; patches joined at their shared control points are C^', this % smoothness, &
            & ' across the faces they share, isogeometric(patches, smoothness) and control_points(patches, &
            &smoothness) of the law''s order'
       error stop trim(message)
    end if
    call this % require_points(cells)
    n  = size(this % patches(1) % point, 1)
    d  = this % patches(1) % dimension
    nl = this % width
    ne = sum([(this % patches(b) % num_cells(), b = 1, size(this % patches))])
    kind = merge(CELL_SEGMENT, merge(CELL_QUADRANGLE, CELL_HEXAHEDRON, d == 2), d == 1)
    rule = quadrature_rule(kind, this % order)
    nq   = rule % num_points()
    ! the value, then the derivatives of the orders 1 .. derivatives
    ! along each axis in turn, then those along several axes
    beta = jet_indices(n, derivatives, derivatives)
    set % dimension   = n
    set % order       = 0
    set % derivatives = derivatives
    call set % indexed()
    allocate(set % node(nl, ne), set % weight(nq, ne), set % position(n, nq, ne))
    allocate(set % basis(0:size(beta, 2) - 1, 0:0, nl, nq, ne), source=0.0_dp)
    ! the motion of the quadrature points from the value and the first
    ! derivatives of the span's own functions, before they are combined
    if (allocated(this % point_rate)) then
       if (n /= d) then
          write(message,'(a,i0,a,i0)') 'operation_isogeometric: the points move with the design in the space of &
               &the patch; space = ', n, ', patch = ', d
          error stop trim(message)
       end if
       first_order = jet_indices(n, 1, 1)
       allocate(set % position_rate(n, nq, ne, size(this % point_rate, 3)))
       allocate(set % gradient_rate(n, n, nq, ne, size(this % point_rate, 3)))
    end if
    e = 0
    do b = 1, size(this % patches)
       do c = 1, this % patches(b) % num_cells()
          call this % patches(b) % mapped(c, rule, beta, weight, position, jet, global)
          e = e + 1
          call this % combined(b, global, jet, nodes, jets)
          m = size(nodes)
          set % node(1:m, e)      = nodes
          set % node(m + 1:, e)   = nodes(1)
          set % weight(:, e)      = weight
          set % position(:, :, e) = position
          set % basis(:, 0, 1:m, :, e) = jets
          if (.not. allocated(this % point_rate)) cycle
          call this % patches(b) % mapped(c, rule, first_order, weight, position, motion, global)
          do l = 1, size(this % point_rate, 3)
             do q = 1, nq
                set % position_rate(:, q, e, l) = matmul(this % point_rate(:, this % global(global, b), l), motion(1, :, q))
                do a = 1, n
                   set % gradient_rate(:, a, q, e, l) = matmul(this % point_rate(:, this % global(global, b), l), &
                        & motion(1 + a, :, q))
                end do
             end do
          end do
       end do
    end do
    call values_of(cells % cell_centres, centre)
    call tested(set, centre)

  end function elements

  !===================================================================!
  ! Returns the method at the design values given: each patch's points
  ! moved from those at the design zero by their rates times the design,
  ! the rates unchanged, the map being affine in the design. A method
  ! whose points state no rate is the same at every design. Invalid
  ! input: other than one value per design coordinate of the rates.
  !
  !      P_g(s) = P_g(0) + sum over l of s_l dP_g/ds_l
  !===================================================================!

  function at_design(this, design) result(moved)

    class(isogeometric), intent(in)              :: this
    real(dp)           , intent(in)              :: design(:)
    class(derivative_approximation), allocatable :: moved

    type(isogeometric) :: at
    integer            :: b, i
    character(len=250) :: message

    at = this
    if (allocated(this % point_rate)) then
       if (size(design) /= size(this % point_rate, 3)) then
          write(message,'(a,i0,a,i0)') 'operation_isogeometric: the points move with each design coordinate; &
               &design values = ', size(design), ', rates = ', size(this % point_rate, 3)
          error stop trim(message)
       end if
       do b = 1, size(at % patches)
          do i = 1, at % patches(b) % num_points()
             at % patches(b) % point(:, i) = this % patches(b) % point(:, i) &
                  & + matmul(this % point_rate(:, this % global(i, b), :), design)
          end do
       end do
    end if
    allocate(moved, source=at)

  end function at_design

  !===================================================================!
  ! Returns how a condition on a face of the region reads the field at
  ! the face's control points (face_rows, derivative_approximation):
  ! the face is faces of the patches, each point's the face of the
  ! first patch whose face contains it whole, its control points at one end of
  ! the net along a parameter; the row of the face's point k is the
  ! control point depth places inward along that parameter, joined
  ! smoothly the first from there inward that the join keeps, and the
  ! derivatives beta at its point the basis's at its Greville
  ! abscissae, the point's place (control_points). Invalid input: a
  ! point of the face on no face of a patch, or a depth past the net.
  !===================================================================!

  subroutine face_rows(this, cells, on_face, depth, beta, rows, nodes, weights)

    class(isogeometric)  , intent(in)  :: this
    type(mesh)           , intent(in)  :: cells
    integer              , intent(in)  :: on_face(:), depth, beta(:,:)
    integer , allocatable, intent(out) :: rows(:), nodes(:,:)
    real(dp), allocatable, intent(out) :: weights(:,:,:)

    real(dp), allocatable :: jet(:,:), u(:), g(:), jets(:,:,:)
    integer , allocatable :: local(:,:), global(:), axis(:), face_end(:), patch_of(:), combination(:)
    integer               :: k, a, b, nl, index(3), m, row

    call this % require_points(cells)
    call this % contained_faces(on_face, local, axis, face_end, patch_of)
    nl = this % width
    allocate(rows(size(on_face)), nodes(nl, size(on_face)), weights(size(beta, 2), nl, size(on_face)))
    weights = 0.0_dp
    do k = 1, size(on_face)
       b = patch_of(k)
       associate (patch => this % patches(b))
         if (depth >= patch % axis(axis(b)) % num_functions()) then
            error stop 'operation_isogeometric: a condition on a derivative of the order o takes the row o places &
                 &inward, within the net'
         end if
         index = patch % net_indices(local(k, b))
         if (allocated(u)) deallocate(u)
         allocate(u(patch % dimension))
         do a = 1, patch % dimension
            g    = patch % axis(a) % greville()
            u(a) = g(index(a))
         end do
         call patch % jets_at(u, beta, jet, global)
         call this % combined(b, global, reshape(jet, [size(jet, 1), size(jet, 2), 1]), combination, jets)
         m = size(combination)
         nodes(1:m, k)      = combination
         nodes(m + 1:, k)   = combination(1)
         weights(:, 1:m, k) = jets(:, :, 1)
         ! the point depth places inward, or past it the first the join
         ! keeps
         index(axis(b)) = index(axis(b)) + merge(1, -1, face_end(b) == 1) * depth
         row = 0
         do while (row == 0 .and. index(axis(b)) >= 1 .and. index(axis(b)) <= patch % axis(axis(b)) % num_functions())
            row = findloc(this % retained, this % global(patch % point_index(index(1:patch % dimension)), b), dim=1)
            index(axis(b)) = index(axis(b)) + merge(1, -1, face_end(b) == 1)
         end do
         if (row == 0) then
            error stop 'operation_isogeometric: a condition on a face takes the row of a control point inward that &
                 &the smooth join keeps; none is'
         end if
         rows(k) = row
       end associate
    end do

  end subroutine face_rows

  !===================================================================!
  ! Returns the quadrature of a face of the region (face_quadrature,
  ! derivative_approximation): the faces of the patches that make it,
  ! each a parameter a at one end of the patch's domain, or a part of
  ! one (contained_faces), its spans those whose functions there are of
  ! the face's points; each span
  ! along it, at the product of Gauss-Legendre rules of p + 1 points in
  ! the other parameters, the patch's basis there (jets_at), the face's
  ! measure and the outward normal (conormal), the span's tangents
  ! along the other parameters its own, and the patch's parameters at
  ! each site. An intersection of faces of the
  ! region is the intersections of faces of the patches that hold it
  ! (patch_intersection), a corner the first patch's.
  !===================================================================!

  function face_quadrature(this, cells, on_face, order, derivatives, codimension) result(set)

    class(isogeometric), intent(in)           :: this
    type(mesh)         , intent(in)           :: cells
    integer            , intent(in)           :: on_face(:), order, derivatives
    integer            , intent(in), optional :: codimension
    type(element_quadrature)                  :: set

    type(element_quadrature), allocatable :: pieces(:)
    integer , allocatable :: local(:,:), axis(:), face_end(:), patch_of(:), index(:,:), local_of(:)
    logical , allocatable :: whole(:)
    integer               :: b, k, codim

    associate (u1 => order); end associate
    call this % require_points(cells)
    codim = 1
    if (present(codimension)) codim = codimension
    allocate(pieces(0))
    if (codim > 1) then
       do b = 1, size(this % patches)
          local_of = [(findloc(this % global(1:this % patches(b) % num_points(), b), this % retained(on_face(k)), &
               &   dim=1), k = 1, size(on_face))]
          if (any(local_of == 0)) then
             ! a part of an edge: its points in the patch
             local_of = pack(local_of, local_of > 0)
             if (size(local_of) == 0 .or. codim == this % patches(b) % dimension) cycle
          end if
          index = reshape([(this % patches(b) % net_indices(local_of(k)), k = 1, size(local_of))], [3, size(local_of)])
          if (.not. contains_intersection(this % patches(b), index, codim)) cycle
          pieces = [pieces, this % patch_intersection(b, index, derivatives, codim)]
          ! a corner, the first patch's
          if (codim == this % patches(b) % dimension) exit
       end do
       if (size(pieces) == 0) then
          error stop 'operation_isogeometric: an intersection of faces of the region is an intersection of faces &
               &of the patches, its control points at one end of the net along each of its parameters'
       end if
       set = joined(pieces, derivatives)
       return
    end if
    call this % contained_faces(on_face, local, axis, face_end, patch_of, whole)
    do b = 1, size(this % patches)
       if (.not. any(patch_of == b)) cycle
       if (whole(b)) then
          pieces = [pieces, this % patch_face(b, axis(b), face_end(b), derivatives)]
       else
          pieces = [pieces, this % patch_face(b, axis(b), face_end(b), derivatives, this % retained(on_face))]
       end if
    end do
    set = joined(pieces, derivatives)

  end function face_quadrature

  !===================================================================!
  ! Returns the points of the face where the parameter k of the chart
  ! takes the value, ascending, the region naming n parameters: the
  ! patch's face at the end of the knots along k that the value is, its
  ! points the region's coefficients at the net's points there, a point
  ! the seam of a closed net joins counted once. Invalid input: a
  ! method of several patches, n other than the patch's dimension, a
  ! parameter along which the net closes, or a value other than an end
  ! knot.
  !===================================================================!

  function chart_face(this, k, value, n) result(on_face)

    class(isogeometric), intent(in) :: this
    integer            , intent(in) :: k, n
    real(dp)           , intent(in) :: value
    integer, allocatable            :: on_face(:)

    integer, allocatable :: coefficient_of(:)
    logical, allocatable :: on(:)
    integer              :: end_index, i, j, index(3)

    if (size(this % patches) /= 1) then
       error stop 'operation_isogeometric: the parameters of the chart are those of one patch; the method joins &
            &several'
    end if
    associate (patch => this % patches(1))
      if (n /= patch % dimension) then
         error stop 'operation_isogeometric: the region names as many parameters of its chart as its patch has'
      end if
      if (patch % closed(k)) then
         error stop 'operation_isogeometric: a face of the chart is at an end of a parameter; the net closes &
              &along this one, which has no end'
      end if
      associate (knot => patch % axis(k) % knot)
        if (value == knot(lbound(knot, 1))) then
           end_index = 1
        else if (value == knot(ubound(knot, 1))) then
           end_index = patch % axis(k) % num_functions()
        else
           error stop 'operation_isogeometric: a face of the chart is where its parameter takes the value of an &
                &end knot'
        end if
      end associate
      ! the region's coefficient of each joined point, zero for none
      allocate(coefficient_of(maxval(this % global)), source=0)
      coefficient_of(this % retained) = [(j, j = 1, size(this % retained))]
      allocate(on(size(this % retained)), source=.false.)
      do i = 1, patch % num_points()
         index = patch % net_indices(i)
         if (index(k) /= end_index) cycle
         j = coefficient_of(this % global(i, 1))
         if (j > 0) on(j) = .true.
      end do
    end associate
    on_face = pack([(j, j = 1, size(on))], on)

  end function chart_face

  !===================================================================!
  ! Returns the quadrature of the face of patch b at the end face_end
  ! of the net along the parameter axis, its sites' nodes the points of
  ! the region. With face_points, the joined points of a part of the
  ! face, only its spans whose functions not zero on the face are of
  ! those points, among the points the join keeps, one at least.
  !===================================================================!

  function patch_face(this, b, axis, face_end, derivatives, face_points) result(set)

    class(isogeometric), intent(in)           :: this
    integer            , intent(in)           :: b, axis, face_end, derivatives
    integer            , intent(in), optional :: face_points(:)
    type(element_quadrature)                  :: set

    type(quadrature_rule) :: rule
    real(dp), allocatable :: jet(:,:), tangent(:,:), e_face(:,:), u(:), jets(:,:,:)
    integer , allocatable :: global(:), beta(:,:), other(:), span(:), nodes(:)
    logical , allocatable :: of_part(:,:), coefficient(:), on_face(:)
    real(dp)              :: measure, normal(3), width(3), end_value
    integer               :: n, d, nl, a, k, q, s, ns, nsites, i1, i2, inward, m

    associate (patch => this % patches(b))
      n  = size(patch % point, 1)
      d  = patch % dimension
      nl = patch % num_local()
      inward = merge(1, -1, face_end == 1)
      associate (along => patch % axis(axis))
        end_value = merge(along % knot(along % degree), along % knot(along % num_functions()), inward == 1)
      end associate
      other = pack([(a, a = 1, d)], [(a /= axis, a = 1, d)])
      ! the value and the derivatives of every order to derivatives, as
      ! the elements
      beta = jet_indices(n, derivatives, derivatives)
      if (d == 1) then
         allocate(rule % point(0, 1), rule % weight(1))
         rule % weight = 1.0_dp
      else
         rule = quadrature_rule(merge(CELL_SEGMENT, CELL_QUADRANGLE, d == 2), this % order)
      end if
      ! the spans along the other parameters, all of their pairs
      allocate(span(2), source=1)
      do k = 1, size(other)
         span(k) = patch % axis(other(k)) % num_spans()
      end do
      ! the spans of the part of the face
      allocate(of_part(span(1), span(2)), source=.true.)
      if (present(face_points)) then
         allocate(coefficient(maxval(this % global)), on_face(maxval(this % global)), source=.false.)
         coefficient(this % retained) = .true.
         on_face(face_points)  = .true.
         do i1 = 1, span(1)
            do i2 = 1, span(2)
               of_part(i1, i2) = of_face(i1, i2)
            end do
         end do
      end if
      nsites = count(of_part) * rule % num_points()
      set % dimension   = n
      set % order       = 0
      set % derivatives = derivatives
      call set % indexed()
      nl = this % width
      allocate(set % node(nl, nsites), set % weight(1, nsites), set % position(n, 1, nsites))
      allocate(set % basis(0:size(beta, 2) - 1, 0:0, nl, 1, nsites), set % normal(n, nsites), source=0.0_dp)
      allocate(set % parameter(d, nsites))
      allocate(u(d), e_face(d, d - 1))
      ns = 0
      do i1 = 1, merge(span(1), 1, size(other) >= 1)
         do i2 = 1, merge(span(2), 1, size(other) >= 2)
            if (.not. of_part(i1, i2)) cycle
            e_face = 0.0_dp
            width  = 1.0_dp
            do k = 1, size(other)
               associate (along => patch % axis(other(k)))
                 s        = along % span_knot(merge(i1, i2, k == 1))
                 width(k) = along % knot(s + 1) - along % knot(s)
                 e_face(other(k), k) = width(k)
               end associate
            end do
            do q = 1, rule % num_points()
               u(axis) = end_value
               do k = 1, size(other)
                  associate (along => patch % axis(other(k)))
                    s = along % span_knot(merge(i1, i2, k == 1))
                    u(other(k)) = along % knot(s) + width(k) * rule % point(k, q)
                  end associate
               end do
               call patch % jets_at(u, beta, jet, global, tangent)
               call conormal(tangent, e_face, -real(inward, dp) * tangent(:, axis), measure, normal(1:n))
               ns = ns + 1
               call this % combined(b, global, reshape(jet, [size(jet, 1), size(jet, 2), 1]), nodes, jets)
               m  = size(nodes)
               set % node(1:m, ns)      = nodes
               set % node(m + 1:, ns)   = nodes(1)
               set % weight(1, ns)      = rule % weight(q) * measure
               set % position(:, 1, ns) = patch % position_at(u)
               set % normal(:, ns)      = normal(1:n)
               set % parameter(:, ns)   = u
               set % basis(:, 0, 1:m, 1, ns) = jets(:, :, 1)
            end do
         end do
      end do
    end associate

  contains

    ! whether the functions of the span (i1, i2) of the face not zero on
    ! it are of the face's points, among the points the join keeps, one
    ! at least
    logical function of_face(i1, i2)
      integer, intent(in) :: i1, i2
      integer             :: at(3), low(2), high(2), j1, j2, c, g, read_points
      associate (patch => this % patches(b))
        at       = 1
        at(axis) = merge(1, patch % axis(axis) % num_functions(), face_end == 1)
        low  = 1
        high = 1
        do c = 1, size(other)
           associate (along => patch % axis(other(c)))
             high(c) = along % span_knot(merge(i1, i2, c == 1)) + 1
             low(c)  = high(c) - along % degree
           end associate
        end do
        of_face     = .true.
        read_points = 0
        do j1 = low(1), high(1)
           do j2 = low(2), high(2)
              if (size(other) >= 1) at(other(1)) = j1
              if (size(other) >= 2) at(other(2)) = j2
              g = this % global(patch % point_index(at(1:patch % dimension)), b)
              if (.not. coefficient(g)) cycle
              read_points = read_points + 1
              if (.not. on_face(g)) of_face = .false.
           end do
        end do
        of_face = of_face .and. read_points > 0
      end associate
    end function of_face

  end function patch_face

  !===================================================================!
  ! Returns the quadrature of an intersection of faces of patch b, of
  ! the codimension given, index(:, k) the net indices of its control
  ! points: the parameters at one end of the net for every one of them
  ! fixed there, the others' spans at the patch's rule, a corner a site
  ! of weight one at its parameters, an edge the spans along its free
  ! parameter, each weight times the length there. A site has no normal.
  !===================================================================!

  function patch_intersection(this, b, index, derivatives, codimension) result(set)

    class(isogeometric), intent(in) :: this
    integer            , intent(in) :: b, index(:,:), derivatives, codimension

    type(element_quadrature)        :: set

    type(quadrature_rule) :: rule
    real(dp), allocatable :: jet(:,:), tangent(:,:), u(:), sites(:,:), lengths(:), jets(:,:,:)
    integer , allocatable :: beta(:,:), global(:), fixed(:), free(:), nodes(:)
    real(dp)              :: width
    integer               :: n, d, nl, a, s, q, ns, k

    associate (u1 => codimension, patch => this % patches(b))
      n  = size(patch % point, 1)
      d  = patch % dimension
      nl = patch % num_local()
      allocate(u(d), fixed(0))
      do a = 1, d
         associate (along => patch % axis(a))
           if (all(index(a, :) == 1)) then
              fixed = [fixed, a]
              u(a)  = along % knot(along % degree)
           else if (all(index(a, :) == along % num_functions())) then
              fixed = [fixed, a]
              u(a)  = along % knot(along % num_functions())
           end if
         end associate
      end do
      free = pack([(a, a = 1, d)], [(.not. any(fixed == a), a = 1, d)])
      ! the parameters of the sites, and the length of each
      allocate(sites(d, 0), lengths(0))
      if (size(free) == 0) then
         sites   = reshape(u, [d, 1])
         lengths = [1.0_dp]
      else
         rule = quadrature_rule(CELL_SEGMENT, this % order)
         associate (along => patch % axis(free(1)))
           do k = 1, along % num_spans()
              s     = along % span_knot(k)
              width = along % knot(s + 1) - along % knot(s)
              do q = 1, rule % num_points()
                 u(free(1)) = along % knot(s) + width * rule % point(1, q)
                 sites      = reshape([sites, u], [d, size(lengths) + 1])
                 lengths    = [lengths, rule % weight(q) * width]
              end do
           end do
         end associate
      end if
      beta = jet_indices(n, derivatives, derivatives)
      ns   = size(lengths)
      set % dimension   = n
      set % order       = 0
      set % derivatives = derivatives
      call set % indexed()
      nl = this % width
      allocate(set % node(nl, ns), set % weight(1, ns), set % position(n, 1, ns), set % normal(n, ns))
      allocate(set % basis(0:size(beta, 2) - 1, 0:0, nl, 1, ns), source=0.0_dp)
      set % normal = 0.0_dp
      do q = 1, ns
         call patch % jets_at(sites(:, q), beta, jet, global, tangent)
         call this % combined(b, global, reshape(jet, [size(jet, 1), size(jet, 2), 1]), nodes, jets)
         set % node(1:size(nodes), q)  = nodes
         set % node(size(nodes) + 1:, q) = nodes(1)
         set % weight(1, q)      = lengths(q)
         if (size(free) > 0) set % weight(1, q) = lengths(q) * norm2(tangent(:, free(1)))
         set % position(:, 1, q) = patch % position_at(sites(:, q))
         set % basis(:, 0, 1:size(nodes), 1, q) = jets(:, :, 1)
      end do
    end associate

  end function patch_intersection

  !===================================================================!
  ! Returns whether control points of a patch, index(:, k) the net
  ! indices of each, are an intersection of faces of its net of the
  ! codimension given or less: at one end of the net along that many
  ! parameters at least, every point of the net there
  !===================================================================!

  pure logical function contains_intersection(patch, index, codimension) result(contained)

    type(spline_patch), intent(in) :: patch
    integer           , intent(in) :: index(:,:), codimension

    integer :: a, fixed, expected

    fixed    = 0
    expected = 1
    do a = 1, patch % dimension
       associate (last => patch % axis(a) % num_functions())
         if (all(index(a, :) == 1) .or. all(index(a, :) == last)) then
            fixed = fixed + 1
         else
            expected = expected * last
         end if
       end associate
    end do
    contained = fixed >= codimension .and. size(index, 2) == expected

  end function contains_intersection

  !===================================================================!
  ! Returns the faces of the patches that a face of the region contains,
  ! its points on_face: of patch b the face at the end face_end(b) of
  ! the net along the parameter axis(b), every control point of it that
  ! the join keeps a point of the face, zero where the face of the
  ! region contains no face of the patch whole; local(k, b) the control
  ! point of patch b at the k-th point of the face, zero where none,
  ! and patch_of(k) the first patch whose face contains it. A point on
  ! no face contained whole is on a part of a face of a patch: the face
  ! of the first patch on which every point of the region's face in the
  ! patch lies, whole(b) false there. The control points of a closed
  ! net's seam are counted once. Invalid input: a point of the face on
  ! no face of a patch.
  !===================================================================!

  subroutine contained_faces(this, on_face, local, axis, face_end, patch_of, whole)

    class(isogeometric) , intent(in)            :: this
    integer             , intent(in)            :: on_face(:)
    integer, allocatable, intent(out)           :: local(:,:), axis(:), face_end(:), patch_of(:)
    logical, allocatable, intent(out), optional :: whole(:)

    integer, allocatable :: index(:,:)
    logical, allocatable :: retained(:), on_end(:), whole_face(:)
    integer              :: b, k, a, side, last, expected, end_index, np, v, pass
    integer              :: at(3)

    allocate(retained(maxval(this % global)), on_end(maxval(this % global)), source=.false.)
    retained(this % retained) = .true.
    allocate(local(size(on_face), size(this % patches)), source=0)
    allocate(axis(size(this % patches)), face_end(size(this % patches)), source=0)
    allocate(patch_of(size(on_face)), source=0)
    allocate(whole_face(size(this % patches)), source=.true.)
    ! a face of a patch whole, then a part of one for the points left
    do pass = 1, 2
       do b = 1, size(this % patches)
          if (axis(b) > 0) cycle
          associate (patch => this % patches(b))
            np = patch % num_points()
            do k = 1, size(on_face)
               local(k, b) = 0
               if (pass == 2 .and. patch_of(k) > 0) cycle
               local(k, b) = findloc(this % global(1:np, b), this % retained(on_face(k)), dim=1)
            end do
            if (.not. any(local(:, b) > 0)) cycle
            allocate(index(3, size(on_face)), source=0)
            do k = 1, size(on_face)
               if (local(k, b) > 0) index(:, k) = patch % net_indices(local(k, b))
            end do
            search: do a = 1, patch % dimension
               last = patch % axis(a) % num_functions()
               do side = 1, 2
                  end_index = merge(1, last, side == 1)
                  if (pass == 1) then
                     ! the face's control points the join keeps, each
                     ! once
                     on_end = .false.
                     do v = 1, np
                        at = patch % net_indices(v)
                        if (at(a) == end_index) on_end(this % global(v, b)) = .true.
                     end do
                     expected = count(on_end .and. retained)
                  else
                     expected = count(local(:, b) > 0)
                  end if
                  if (expected > 0 .and. count(local(:, b) > 0 .and. index(a, :) == end_index) == expected) then
                     axis(b)       = a
                     face_end(b)   = end_index
                     whole_face(b) = pass == 1
                     where (index(a, :) /= end_index) local(:, b) = 0
                     exit search
                  end if
               end do
            end do search
            deallocate(index)
            if (axis(b) == 0) then
               local(:, b) = 0
               cycle
            end if
            where (patch_of == 0 .and. local(:, b) > 0) patch_of = b
          end associate
       end do
       if (all(patch_of > 0)) exit
    end do
    if (present(whole)) whole = whole_face
    if (any(patch_of == 0)) then
       error stop 'operation_isogeometric: a face of the region is faces of the patches, its control points at one &
            &end of a net along a parameter'
    end if

  end subroutine contained_faces

  !===================================================================!
  ! Returns the quadratures of faces or intersections as one, the sites
  ! of each in turn, a site of fewer nodes repeating its first past its
  ! own with no basis there; the patches' parameters at the sites where
  ! every piece states them, of one count
  !===================================================================!

  function joined(pieces, derivatives) result(set)

    type(element_quadrature), intent(in) :: pieces(:)
    integer                 , intent(in) :: derivatives
    type(element_quadrature)             :: set

    integer :: nl, ns, nb, n, p, s, m, at

    n  = pieces(1) % dimension
    nl = maxval([(size(pieces(p) % node, 1), p = 1, size(pieces))])
    ns = sum([(size(pieces(p) % node, 2), p = 1, size(pieces))])
    nb = size(pieces(1) % basis, 1)
    set % dimension   = n
    set % order       = 0
    set % derivatives = derivatives
    call set % indexed()
    allocate(set % node(nl, ns), set % weight(1, ns), set % position(n, 1, ns), set % normal(n, ns))
    allocate(set % basis(0:nb - 1, 0:0, nl, 1, ns), source=0.0_dp)
    if (all([(allocated(pieces(p) % parameter), p = 1, size(pieces))])) then
       if (all([(size(pieces(p) % parameter, 1) == size(pieces(1) % parameter, 1), p = 1, size(pieces))])) then
          allocate(set % parameter(size(pieces(1) % parameter, 1), ns))
       end if
    end if
    at = 0
    do p = 1, size(pieces)
       m = size(pieces(p) % node, 1)
       do s = 1, size(pieces(p) % node, 2)
          at = at + 1
          set % node(1:m, at)               = pieces(p) % node(:, s)
          set % node(m + 1:, at)            = pieces(p) % node(1, s)
          set % weight(1, at)               = pieces(p) % weight(1, s)
          set % position(:, 1, at)          = pieces(p) % position(:, 1, s)
          set % normal(:, at)               = pieces(p) % normal(:, s)
          if (allocated(set % parameter)) set % parameter(:, at) = pieces(p) % parameter(:, s)
          set % basis(:, 0, 1:m, 1, at)     = pieces(p) % basis(:, 0, :, 1, s)
       end do
    end do

  end function joined

  !===================================================================!
  ! Returns the region's coefficients that the functions of patch b
  ! given combine (combined_nodes), and the jets of the region's basis
  ! there: jets(:, j, q) the sum over the functions of the share of the
  ! coefficient nodes(j) in each one's control point times its jet
  ! jet(:, i, q); joined C^0, the functions' own points and jets
  !===================================================================!

  subroutine combined(this, b, local, jet, nodes, jets)

    class(isogeometric)  , intent(in)  :: this
    integer              , intent(in)  :: b, local(:)
    real(dp)             , intent(in)  :: jet(:,:,:)
    integer , allocatable, intent(out) :: nodes(:)
    real(dp), allocatable, intent(out) :: jets(:,:,:)

    integer :: i, e, g, j

    nodes = this % combined_nodes(b, local)
    allocate(jets(size(jet, 1), size(nodes), size(jet, 3)), source=0.0_dp)
    do i = 1, size(local)
       g = this % global(local(i), b)
       do e = this % first(g), this % first(g + 1) - 1
          j = findloc(nodes, this % dof(e), dim=1)
          jets(:, j, :) = jets(:, j, :) + this % share(e) * jet(:, i, :)
       end do
    end do

  end subroutine combined

  !===================================================================!
  ! Returns the region's coefficients that the functions of patch b
  ! given combine, each once, in the order first read
  !===================================================================!

  function combined_nodes(this, b, local) result(nodes)

    class(isogeometric), intent(in) :: this
    integer            , intent(in) :: b, local(:)
    integer, allocatable            :: nodes(:)

    integer :: i, e, g

    allocate(nodes(0))
    do i = 1, size(local)
       g = this % global(local(i), b)
       do e = this % first(g), this % first(g + 1) - 1
          if (.not. any(nodes == this % dof(e))) nodes = [nodes, this % dof(e)]
       end do
    end do

  end function combined_nodes

  !===================================================================!
  ! Returns whether control points are shared, by two of the patches or
  ! by the seam of a closed net
  !===================================================================!

  pure logical function shares_faces(this)
    class(isogeometric), intent(in) :: this
    integer                         :: b
    shares_faces = maxval(this % global) < sum([(this % patches(b) % num_points(), b = 1, size(this % patches))])
  end function shares_faces

  !===================================================================!
  ! Stops unless the region is discretized at the patches' control
  ! points (control_points)
  !===================================================================!

  subroutine require_points(this, cells)
    class(isogeometric), intent(in) :: this
    type(mesh)         , intent(in) :: cells
    if (cells % num_vertices() /= size(this % retained)) then
       error stop 'operation_isogeometric: the region is discretized at the control points of the patches, &
            &control_points(patch), or control_points(patches) of the method''s smoothness'
    end if
  end subroutine require_points

end module operation_isogeometric
