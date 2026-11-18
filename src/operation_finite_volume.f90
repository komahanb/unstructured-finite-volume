!=====================================================================!
! Module that states the finite-volume method on a mesh: a derivative
! at a cell is the integral of the quantity over the cell's faces
! divided by the cell's volume, by the divergence theorem,
!
!      d u / d x_a  at c   =  (1 / V_c) sum over the faces f of c of
!                             n_a(f) A_f u_f,
!
! with u_f the value at the face, n the face's unit normal outward
! from c and A its area:
!
!                   n
!                   ^
!            +------|------+
!            |             |
!     n <----|      c      |----> n        V_c the cell's volume,
!            |             |               A_f each face's area
!            +------|------+
!                   v
!                   n
!
! A first derivative reads the value at the face centre, interpolated
! between the two cells the face separates by the mesh's
! inverse-distance weights (view_mesh: face_weights, the tail cell's
! share s):
!
!   tail t              face e              head h
!     o-------------------|-------------------o
!     u_f = s u_t + (1 - s) u_h
!
! A second derivative along the axis reads, in place of u_f, the
! derivative along that axis at the face centre, from the polynomial
! of degree one fitted over the neighbourhood of the two cells
! (operation_fitting). On a skewed mesh that is the derivative along
! the axis and not along the line of centres. Both are exact on the
! polynomials of degree two at the face centre, and on the rectangular
! box they reduce to the central differences.
!
! The order. The quantities of this framework are values at the cell
! centres, and the rules of a residual read them there. The face
! integral of a reconstruction above degree one returns the mean of
! the derivative over the cell, which differs from its value at the
! centre by O(h^2) whatever the reconstruction, and a reconstruction
! of a higher degree is exact on its polynomials only when fitted to
! cell means, not to centre values. The finite-volume derivative of an
! order above two is therefore not defined on these quantities and is
! refused with this statement: an order above two on centre values is
! what finite_difference provides. Order one has no derivative without
! a direction of bias, and is refused too.
!
! A boundary face, one without a head, reads the tail cell's own
! value; a periodic face reads its head in the tail's frame through
! the neighbourhood's offsets.
!
! Author: Komahan Boopathy (komahan@gatech.edu)
!=====================================================================!

module operation_finite_volume

  use util_precision                    , only : dp
  use field_forms                       , only : polynomial_form
  use view_mesh                         , only : mesh, values_of
  use operation_action                  , only : binding
  use operation_stencil                 , only : stencil, triple_list, combine_triples, incidence_rows
  use operation_fitting                 , only : fit
  use operation_derivative_approximation, only : derivative_approximation

  implicit none

  private

  public :: finite_volume

  !-------------------------------------------------------------------!
  ! Type that models the finite-volume method, of order two
  !-------------------------------------------------------------------!

  type, extends(derivative_approximation) :: finite_volume

   contains

     procedure :: derivative_rows

  end type finite_volume

  interface finite_volume
     module procedure create
  end interface finite_volume

contains

  !===================================================================!
  ! Creates the method; its order must be two
  !===================================================================!

  function create(order) result(this)

    integer, intent(in) :: order
    type(finite_volume) :: this

    character(len=250) :: message

    if (order /= 2) then
       write(message,'(a,i0)') 'operation_finite_volume: on values at the cell centres the finite-volume &
            &derivative is of order two; a higher order returns the mean of the derivative over the cell, &
            &and is what finite_difference provides; order = ', order
       error stop trim(message)
    end if
    this % order = order

  end function create

  !===================================================================!
  ! Returns the rows of the first or second derivative along an axis.
  ! Each face's row is n_a A u_f, u_f the interpolated value for a first
  ! derivative and the fitted derivative along the axis for a second;
  ! the incidence then moves it to the face's cells, plus over the
  ! volume on the tail's row and minus on the head's, the normal being
  ! outward from the tail (incidence_rows), D F:
  !
  !   face row e:   n_a A u_f
  !   row t:      + n_a A u_f / V_t          t ----n---> h
  !   row h:      - n_a A u_f / V_h
  !===================================================================!

  function derivative_rows(this, cells, axis, derivative) result(rows)

    class(finite_volume), intent(in) :: this
    type(mesh)          , intent(in) :: cells
    integer             , intent(in) :: axis, derivative
    type(stencil)                    :: rows

    real(dp), allocatable :: areas(:), normals(:), fcentres(:), centres(:), volumes(:), shares(:)
    real(dp), allocatable :: w(:), pts(:), offsets(:,:), constants(:)
    integer , allocatable :: members(:), ends(:), orders(:), r(:), c(:), rows_of(:), columns_of(:)
    real(dp), allocatable :: weights(:), weights_of(:)
    type(triple_list)     :: faces
    type(polynomial_form) :: shape
    type(fit)             :: fitting
    real(dp)              :: flux
    integer               :: nv, ne, d, e, j
    character(len=250)    :: message

    nv = cells % num_vertices()
    ne = cells % num_edges()
    d  = cells % dimension
    if (axis < 1 .or. axis > d) then
       write(message,'(a,i0,a,i0)') 'operation_finite_volume: the axis must be one of the mesh; &
            &axis = ', axis, ', dimension = ', d
       error stop trim(message)
    end if
    if (derivative < 1 .or. derivative > 2) then
       write(message,'(a,i0)') 'operation_finite_volume: the faces give the first and the second &
            &derivative; derivative = ', derivative
       error stop trim(message)
    end if

    call values_of(cells % face_area()   , areas)
    call values_of(cells % face_normal() , normals)
    call values_of(cells % face_centre() , fcentres)
    call values_of(cells % cell_centre() , centres)
    call values_of(cells % cell_volume() , volumes)
    call values_of(cells % face_weights(), shares)

    ! A second derivative reads the first derivative of a fit of
    ! degree one
    if (derivative == 2) then
       shape = polynomial_form(1, d)
       allocate(orders(d), source=0)
       orders(axis) = 1
    end if

    do e = 1, ne

       ! The cells the face separates, its tail and its head if it has one
       ends = [cells % edge_tail(e)]
       if (cells % edge_has_head(e)) ends = [ends, cells % edge_head(e)]
       flux = normals(d * (e - 1) + axis) * areas(e)

       if (derivative == 1) then
          ! The interpolated face value, the tail's own on a boundary face
          members = ends
          w       = [shares(e), 1.0_dp - shares(e)]
          if (size(ends) == 1) w = [1.0_dp]
       else
          ! The derivative along the axis at the face centre, fitted
          ! over the neighbourhood of the two cells in the tail's frame
          call cells % neighbourhood(ends, 0, shape % num_members(), members, offsets)
          pts     = [(centres(d * (members(j) - 1) + 1:d * members(j)) + offsets(:, j), j = 1, size(members))]
          fitting = fit(shape, at=fcentres(d * (e - 1) + 1:d * e), direction=[1.0_dp, 0.0_dp, 0.0_dp], &
               & orders=orders)
          w = fitting % weights(pts)
       end if

       ! The face's row
       do j = 1, size(members)
          call faces % assign(e, members(j), flux * w(j))
       end do

    end do

    ! The face rows on their cells; a cell read by several faces of one
    ! row appears once, its weights summed
    call faces % entries(r, c, weights)
    call incidence_rows(cells, r, c, weights, rows_of, columns_of, weights_of, constants, measures=volumes)
    call combine_triples(nv, nv, rows_of, columns_of, weights_of, r, c, weights)
    rows = stencil(r, c, weights, constants, label='finite volume')

  end function derivative_rows

end module operation_finite_volume
