Point(1) = {0, 0, -0.25, 0.5};
Point(2) = {0, 0, 0.25, 0.5};
Point(3) = {0, 1.0, -0.25, 0.5};
Point(4) = {0, 1.0, 0.25, 0.5};
Line(1) = {1, 2};
Line(2) = {2, 4};
Line(3) = {4, 3};
Line(4) = {3, 1};
Line Loop(5) = {3, 4, 1, 2};
Plane Surface(6) = {5};
Extrude {5, 0, 0} {
  Surface{6};
}
