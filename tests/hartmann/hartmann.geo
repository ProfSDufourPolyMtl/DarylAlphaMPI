z=0.5;
L=10;
Point(1) = {0, 1, -z, 1.0};
Point(2) = {0, -1, -z, 1.0};
Point(3) = {L, -1, -z, 1.0};
Point(4) = {L, 1, -z, 1.0};
Line(1) = {1, 4};
Line(2) = {4, 3};
Line(3) = {3, 2};
Line(4) = {2, 1};
Line Loop(5) = {1, 2, 3, 4};
Plane Surface(6) = {5};
Extrude {0, 0, 2*z} {
  Surface{6};
}
