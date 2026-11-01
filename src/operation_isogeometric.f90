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
! condition on a derivative above the order the law determines states
! a flux, a natural condition, and enters the law's rows by its work on
! the face, at the patch's rule on the face's spans (face_quadrature).
!
!      face   o----o----o----o      u   = g   the row of the face's point
!             |    |    |    |      u_n = g'  the row of the point
!             o----o----o----o                inward
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_isogeometric

  use util_precision                    , only : dp
  use view_mesh                         , only : mesh, values_of
  use operation_stencil                 , only : stencil
  use operation_reference_element       , only : quadrature_rule, conormal, CELL_SEGMENT, CELL_QUADRANGLE, &
       & CELL_HEXAHEDRON
  use operation_spline                  , only : spline_patch
  use operation_derivative_approximation, only : derivative_approximation, element_quadrature, tested

  implicit none

  private

  public :: isogeometric

  !-------------------------------------------------------------------!
  ! Type that models the isogeometric method of a patch
  !-------------------------------------------------------------------!

  type, extends(derivative_approximation) :: isogeometric

     type(spline_patch) :: patch

   contains

     procedure :: derivative_rows
     procedure :: projects
     procedure :: elements
     procedure :: face_rows
     procedure :: face_quadrature

  end type isogeometric

  interface isogeometric
     module procedure create
  end interface isogeometric

contains

  !===================================================================!
  ! Creates the method of a patch; its order is one more than the
  ! patch's highest degree
  !===================================================================!

  function create(patch) result(this)

    type(spline_patch), intent(in) :: patch
    type(isogeometric)             :: this

    integer :: a

    this % patch = patch
    this % order = maxval([(patch % axis(a) % degree, a = 1, patch % dimension)]) + 1

  end function create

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
  ! Returns the spans of the patch as the elements: each over the
  ! control points of its functions, a value at each, at the product of
  ! Gauss-Legendre rules of p + 1 points, the basis's value and its
  ! pure derivatives along each axis of the space to the order named.
  ! The law determines coefficients of the order k, its derivatives to
  ! that order continuous across the cells: the basis has them where
  ! it is C^k across every span, and the coefficients are the values.
  ! Invalid input: a patch less smooth across a knot than the law
  ! reads, or a region of other points than the patch's control points.
  !===================================================================!

  function elements(this, cells, order, derivatives) result(set)

    class(isogeometric), intent(in) :: this
    type(mesh)         , intent(in) :: cells
    integer            , intent(in) :: order, derivatives
    type(element_quadrature)        :: set

    type(quadrature_rule) :: rule
    real(dp), allocatable :: centre(:), weight(:), position(:,:), jet(:,:,:)
    integer , allocatable :: beta(:,:), global(:)
    integer               :: n, d, nl, ne, nq, e, b, a, o, kind, k
    character(len=250)    :: message

    associate (patch => this % patch)
      ! the basis C^(p - m) across a knot of multiplicity m
      do a = 1, patch % dimension
         associate (axis => patch % axis(a))
           do k = axis % degree + 1, axis % num_functions() - 1
              if (axis % knot(k) == axis % knot(k - 1) .or. axis % knot(k) <= axis % knot(axis % degree) .or. &
                   & axis % knot(k) >= axis % knot(axis % num_functions())) cycle
              if (axis % degree - count(axis % knot == axis % knot(k)) < order) then
                 write(message,'(a,i0,a,i0,a,i0)') 'operation_isogeometric: the law reads the derivatives of the &
                      &order ', order, ' across the spans; along the parameter ', a, ' the basis is C^', &
                      & axis % degree - count(axis % knot == axis % knot(k))
                 error stop trim(message)
              end if
           end do
         end associate
      end do
      if (cells % num_vertices() /= patch % num_points()) then
         error stop 'operation_isogeometric: the region is discretized at the control points of the patch, &
              &control_points(patch)'
      end if
      n  = size(patch % point, 1)
      d  = patch % dimension
      nl = patch % num_local()
      ne = patch % num_cells()
      kind = merge(CELL_SEGMENT, merge(CELL_QUADRANGLE, CELL_HEXAHEDRON, d == 2), d == 1)
      rule = quadrature_rule(kind, this % order)
      nq   = rule % num_points()
      ! the value, then the derivatives of the orders 1 .. derivatives
      ! along each axis in turn
      allocate(beta(n, 1 + n * derivatives), source=0)
      b = 1
      do a = 1, n
         do o = 1, derivatives
            b = b + 1
            beta(a, b) = o
         end do
      end do
      set % dimension   = n
      set % order       = 0
      set % derivatives = derivatives
      allocate(set % node(nl, ne), set % weight(nq, ne), set % position(n, nq, ne))
      allocate(set % basis(0:n * derivatives, 0:0, nl, nq, ne))
      do e = 1, ne
         call patch % mapped(e, rule, beta, weight, position, jet, global)
         set % node(:, e)        = global
         set % weight(:, e)      = weight
         set % position(:, :, e) = position
         do b = 1, size(beta, 2)
            set % basis(b - 1, 0, :, :, e) = jet(b, :, :)
         end do
      end do
    end associate
    call values_of(cells % cell_centres, centre)
    call tested(set, centre)

  end function elements

  !===================================================================!
  ! Returns how a condition on a face of the region reads the field at
  ! the face's control points (face_rows, derivative_approximation):
  ! the face is a face of the patch, its control points at one end of
  ! the net along a parameter; the row of the face's point k is the
  ! control point depth places inward along that parameter, and the
  ! derivatives beta at its point the basis's at its Greville
  ! abscissae, the point's place (control_points). Invalid input: a
  ! face of the region that is not a face of the patch, or a depth past
  ! the net.
  !===================================================================!

  subroutine face_rows(this, cells, on_face, depth, beta, rows, nodes, weights)

    class(isogeometric)  , intent(in)  :: this
    type(mesh)           , intent(in)  :: cells
    integer              , intent(in)  :: on_face(:), depth, beta(:,:)
    integer , allocatable, intent(out) :: rows(:), nodes(:,:)
    real(dp), allocatable, intent(out) :: weights(:,:,:)

    real(dp), allocatable :: jet(:,:), u(:), g(:,:)
    integer , allocatable :: index(:,:), global(:)
    integer               :: k, a, axis, last, inward

    associate (patch => this % patch)
      if (cells % num_vertices() /= patch % num_points()) then
         error stop 'operation_isogeometric: the region is discretized at the control points of the patch, &
              &control_points(patch)'
      end if
      allocate(index(3, size(on_face)))
      do k = 1, size(on_face)
         index(:, k) = patch % net_indices(on_face(k))
      end do
      ! the parameter of the face: every point at one end of the net
      ! along it
      axis = 0
      do a = 1, patch % dimension
         last = patch % axis(a) % num_functions()
         if (all(index(a, :) == 1) .or. all(index(a, :) == last)) then
            axis = a
            exit
         end if
      end do
      if (axis == 0) then
         error stop 'operation_isogeometric: a face of the region is a face of the patch, its control points at &
              &one end of the net along a parameter'
      end if
      last   = patch % axis(axis) % num_functions()
      inward = merge(1, -1, index(axis, 1) == 1)
      if (depth >= last) then
         error stop 'operation_isogeometric: a condition on a derivative of the order o takes the row o places &
              &inward, within the net'
      end if
      ! the Greville abscissae along each parameter
      allocate(g(maxval([(patch % axis(a) % num_functions(), a = 1, patch % dimension)]), patch % dimension))
      do a = 1, patch % dimension
         g(1:patch % axis(a) % num_functions(), a) = patch % axis(a) % greville()
      end do
      allocate(rows(size(on_face)), nodes(patch % num_local(), size(on_face)))
      allocate(weights(size(beta, 2), patch % num_local(), size(on_face)), u(patch % dimension))
      do k = 1, size(on_face)
         do a = 1, patch % dimension
            u(a) = g(index(a, k), a)
         end do
         call patch % jets_at(u, beta, jet, global)
         nodes(:, k)      = global
         weights(:, :, k) = jet
         index(axis, k)   = index(axis, k) + inward * depth
         rows(k)          = patch % point_index(index(1:patch % dimension, k))
      end do
    end associate

  end subroutine face_rows

  !===================================================================!
  ! Returns the quadrature of a face of the region (face_quadrature,
  ! derivative_approximation): the face is a face of the patch, a
  ! parameter a at one end of its domain; each span along it, at the
  ! product of Gauss-Legendre rules of p + 1 points in the other
  ! parameters, the patch's basis there (jets_at), the face's measure
  ! and the outward normal (conormal), the span's tangents along the
  ! other parameters its own
  !===================================================================!

  function face_quadrature(this, cells, on_face, order, derivatives) result(set)

    class(isogeometric), intent(in) :: this
    type(mesh)         , intent(in) :: cells
    integer            , intent(in) :: on_face(:), order, derivatives
    type(element_quadrature)        :: set

    type(quadrature_rule) :: rule
    real(dp), allocatable :: jet(:,:), tangent(:,:), e_face(:,:), u(:)
    integer , allocatable :: index(:,:), global(:), beta(:,:), other(:), span(:)
    real(dp)              :: measure, normal(3), width(3), end_value
    integer               :: n, d, nl, a, k, b, o, axis, last, q, s, ns, nsites, i1, i2, inward

    associate (u1 => order, patch => this % patch)
      if (cells % num_vertices() /= patch % num_points()) then
         error stop 'operation_isogeometric: the region is discretized at the control points of the patch, &
              &control_points(patch)'
      end if
      n  = size(patch % point, 1)
      d  = patch % dimension
      nl = patch % num_local()
      ! the parameter of the face, as face_rows finds it
      allocate(index(3, size(on_face)))
      do k = 1, size(on_face)
         index(:, k) = patch % net_indices(on_face(k))
      end do
      axis = 0
      do a = 1, d
         last = patch % axis(a) % num_functions()
         if (all(index(a, :) == 1) .or. all(index(a, :) == last)) then
            axis = a
            exit
         end if
      end do
      if (axis == 0) then
         error stop 'operation_isogeometric: a face of the region is a face of the patch, its control points at &
              &one end of the net along a parameter'
      end if
      inward = merge(1, -1, index(axis, 1) == 1)
      associate (along => patch % axis(axis))
        end_value = merge(along % knot(along % degree), along % knot(along % num_functions()), inward == 1)
      end associate
      other = pack([(a, a = 1, d)], [(a /= axis, a = 1, d)])
      ! the value and the derivatives of the orders 1 .. derivatives
      ! along each axis in turn, as the elements
      allocate(beta(n, 1 + n * derivatives), source=0)
      b = 1
      do a = 1, n
         do o = 1, derivatives
            b = b + 1
            beta(a, b) = o
         end do
      end do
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
      nsites = product(span(1:size(other))) * rule % num_points()
      set % dimension   = n
      set % order       = 0
      set % derivatives = derivatives
      allocate(set % node(nl, nsites), set % weight(1, nsites), set % position(n, 1, nsites))
      allocate(set % basis(0:n * derivatives, 0:0, nl, 1, nsites), set % normal(n, nsites))
      allocate(u(d), e_face(d, d - 1))
      ns = 0
      do i1 = 1, merge(span(1), 1, size(other) >= 1)
         do i2 = 1, merge(span(2), 1, size(other) >= 2)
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
               set % node(:, ns)        = global
               set % weight(1, ns)      = rule % weight(q) * measure
               set % position(:, 1, ns) = patch % position_at(u)
               set % normal(:, ns)      = normal(1:n)
               do b = 1, size(beta, 2)
                  set % basis(b - 1, 0, :, 1, ns) = jet(b, :)
               end do
            end do
         end do
      end do
    end associate

  end function face_quadrature

end module operation_isogeometric
