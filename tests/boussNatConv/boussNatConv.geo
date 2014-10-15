Point(1) = {0, 0, 0, 0.03};
Point(2) = {1, 0, 0, 0.03};
Point(3) = {0, 1, 0, 0.03};
Point(4) = {1, 1, 0, 0.03};
Line(1) = {4, 3};
Line(2) = {3, 1};
Line(3) = {1, 2};
Line(4) = {2, 4};
Line Loop(5) = {4, 1, 2, 3};
Plane Surface(6) = {5};
Extrude {0, 0, 0.2} {
  Surface{6};
}
