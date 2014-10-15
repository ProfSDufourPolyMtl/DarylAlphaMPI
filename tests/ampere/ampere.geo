cl1 = 0.001;
cl2 = 0.005;
Point(1) = {0, 0, 0, cl1};
Point(2) = {0, .010, 0, cl1};
Point(3) = {0, .040, 0, cl2};
Point(4) = {0, -.040, 0, cl2};
Point(5) = {0, -.010, 0, cl1};
Point(6) = {.010, 0, 0, cl1};
Point(7) = {.040, 0, 0, cl2};
Point(8) = {-.040, 0, 0, cl2};
Point(9) = {-.010, 0, 0, cl1};
Circle(1) = {2, 1, 6};
Circle(2) = {6, 1, 5};
Circle(3) = {5, 1, 9};
Circle(4) = {9, 1, 2};
Circle(5) = {3, 1, 7};
Circle(6) = {7, 1, 4};
Circle(7) = {4, 1, 8};
Circle(8) = {8, 1, 3};
Line Loop(9) = {4, 1, 2, 3};
Line Loop(10) = {8, 5, 6, 7};
Plane Surface(11) = {9, 10};
Extrude {0, 0, .002} {
  Surface{11};
}
Physical Surface(54) = {36, 24, 28, 32};
Physical Surface(55) = {40, 52, 48, 44};
