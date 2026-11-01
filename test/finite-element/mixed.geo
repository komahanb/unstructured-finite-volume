// The unit square of n x n cells, quadrangles on its half x < 1/2 and
// triangles on the other, or where solid = 1 the unit cube of
// n x n x n cells over it, hexahedra beside prisms, its layers along z.
// gmsh -2 mixed.geo -setnumber n 4 -o mixed_s4.msh
// gmsh -3 mixed.geo -setnumber n 4 -setnumber solid 1 -o mixed_c4.msh
If (!Exists(n))
  n = 4;
EndIf
If (!Exists(solid))
  solid = 0;
EndIf
Point(1) = {0, 0, 0};
Point(2) = {0.5, 0, 0};
Point(3) = {1, 0, 0};
Point(4) = {1, 1, 0};
Point(5) = {0.5, 1, 0};
Point(6) = {0, 1, 0};
Line(1) = {1, 2};
Line(2) = {2, 3};
Line(3) = {3, 4};
Line(4) = {4, 5};
Line(5) = {5, 6};
Line(6) = {6, 1};
Line(7) = {2, 5};
Curve Loop(1) = {1, 7, 5, 6};
Plane Surface(1) = {1};
Curve Loop(2) = {2, 3, 4, -7};
Plane Surface(2) = {2};
Transfinite Curve {1, 2, 4, 5} = n / 2 + 1;
Transfinite Curve {3, 6, 7} = n + 1;
Transfinite Surface {1};
Transfinite Surface {2};
Recombine Surface {1};
If (solid)
  left[]  = Extrude {0, 0, 1} { Surface{1}; Layers{n}; Recombine; };
  right[] = Extrude {0, 0, 1} { Surface{2}; Layers{n}; Recombine; };
  Physical Volume("cube") = {left[1], right[1]};
  outer[] = CombinedBoundary{ Volume{left[1], right[1]}; };
  Physical Surface("boundary") = {outer[]};
Else
  Physical Curve("boundary") = {1, 2, 3, 4, 5, 6};
  Physical Surface("square") = {1, 2};
EndIf
Mesh.MshFileVersion = 4.1;
