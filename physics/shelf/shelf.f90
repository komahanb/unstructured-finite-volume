!=====================================================================!
! THE SHELF: templates that turn a continuous Lagrangian or residual
! into a discrete one under an assumed context, so that a program
! states its fields, its laws and its Lagrangian, calls minimize, and
! picks the rest from here instead of restating it. Each context is a
! type whose components pair the choices that must agree, so that a
! program cannot state one without the other. A template composes the
! library's objects alone: it hides no law, no Lagrangian and no
! minimization, and it adds no mathematics of its own, which belongs
! to src/. A line that the library's own objects already state, such
! as a field of zeros discretized, is no template.
!
! This module is the catalogue. Each section declares the type of one
! context, and the submodule named beside it implements it:
!
!   section        submodule     context
!   BODY MESH      meshes        the points of an elastic body's box
!                                paired with the shape functions of a
!                                method, so that the two agree by
!                                construction
!
! A program builds the shelf beside itself, as it builds the telemetry
! (vpath ../shelf in its Makefile), and reads a template by its name:
!
!      use shelf, only : body_mesh
!=====================================================================!

module shelf

  use util_precision                    , only : dp
  use operation_derivative_approximation, only : derivative_approximation

  implicit none

  private
  public :: body_mesh

  !-------------------------------------------------------------------!
  ! BODY MESH. The mesh of an elastic body on the box [lower_corner,
  ! upper_corner], cut into cells(a) along each axis a, by a method:
  ! its points and the shape functions that read them, paired so that
  ! a program cannot read the points of one method by the shape
  ! functions of another. The kind of the body, BODY_BEAM, BODY_PLATE
  ! or BODY_SOLID of operation_elasticity, is the dimension of its box
  ! and fixes the order of its law. A solid stretches, so its law is of
  ! the second order and its shape functions are C0 across the cells.
  ! A beam and a plate bend, so their laws are of the fourth order and
  ! their shape functions are C1.
  !
  !      method          body         points                shape functions
  !      finite_element  solid        the nodes of p        the lattice values of degree p
  !      finite_element  beam, plate  the points of the     the vertex jets: Hermite's
  !                                   line, the corners     cubic on a line, Bogner, Fox
  !                                   of the quadrangles    and Schmit on quadrangles
  !      isogeometric    any          the control points    the splines of degree p
  !
  ! The library refuses shape functions that the law's order cannot
  ! read, such as splines of degree 1 for a beam. Invalid input: a
  ! method not named here, or a box of another dimension than the
  ! body's.
  !
  ! A beam by the finite element method may instead take its points
  ! at the places along its line listed in at, ascending from the box's
  ! lower corner to its upper, such as a point at every station of a
  ! tabulated section.
  !
  !      blade   = body_mesh('isogeometric', BODY_PLATE, lower_corner, upper_corner, 3, cells)
  !      omega_h = omega % discretize(time=..., space=blade % points)
  !      L_h     = L % discretize(omega_h, time=..., space=blade % shape_functions)
  !-------------------------------------------------------------------!

  type :: body_mesh
     class(*)                       , allocatable :: points
     class(derivative_approximation), allocatable :: shape_functions
  end type body_mesh

  interface body_mesh
     module function box_mesh(method, body, lower_corner, upper_corner, degree, cells, at) result(this)
       character(len=*), intent(in) :: method
       integer         , intent(in) :: body, degree, cells(:)
       real(dp)        , intent(in) :: lower_corner(:), upper_corner(:)
       real(dp)        , intent(in), optional :: at(:)
       type(body_mesh)              :: this
     end function box_mesh
  end interface body_mesh

end module shelf
