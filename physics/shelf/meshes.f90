!=====================================================================!
! The shelf's section BODY MESH: the points of an elastic body's box
! and the shape functions of a method, paired by the order of the
! body's law (shelf).
!=====================================================================!

submodule (shelf) meshes

  use operation_manifold      , only : mesh, corners, nodes, control_points, points
  use operation_finite_element, only : finite_element
  use operation_isogeometric  , only : isogeometric
  use operation_spline        , only : spline_patch
  use operation_elasticity    , only : BODY_BEAM, BODY_SOLID

  implicit none

contains

  ! the mesh of a body on the box [lower_corner, upper_corner]: by the
  ! finite element method the nodes of degree p of a solid, and the
  ! points of a beam's line or the corners of a plate's quadrangles,
  ! the vertex jets; by the isogeometric method the control points of
  ! the box's patch of degree p
  module procedure box_mesh

    type(spline_patch) :: patch

    if (size(cells) /= body .or. size(lower_corner) /= body .or. size(upper_corner) /= body) then
       error stop 'shelf: the box of a body''s mesh has the dimension of the body: one for a beam, two for a plate, three for a solid'
    end if
    if (present(at) .and. .not. (trim(method) == 'finite_element' .and. body == BODY_BEAM)) then
       error stop 'shelf: the points listed in at are a beam''s by the finite element method'
    end if
    select case (trim(method))
    case ('isogeometric')
       patch = spline_patch(lower_corner, upper_corner, degree, cells)
       allocate(this % shape_functions, source=isogeometric(patch))
       allocate(this % points, source=control_points(patch))
    case ('finite_element')
       allocate(this % shape_functions, source=finite_element(degree=degree))
       if (body == BODY_SOLID) then
          allocate(this % points, source=nodes(mesh(lower_corner, upper_corner, cells), degree))
       else if (body == BODY_BEAM) then
          if (present(at)) then
             if (abs(at(1) - lower_corner(1)) > 0.0_dp .or. abs(at(size(at)) - upper_corner(1)) > 0.0_dp) then
                error stop 'shelf: the points of a beam''s line begin at its lower corner and end at its upper'
             end if
             allocate(this % points, source=points(at))
          else
             allocate(this % points, source=points(cells(1) + 1))
          end if
       else
          allocate(this % points, source=corners(mesh(lower_corner, upper_corner, cells)))
       end if
    case default
       error stop 'shelf: the method of a body''s mesh is finite_element or isogeometric'
    end select

  end procedure box_mesh

end submodule meshes
