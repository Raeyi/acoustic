// Two differential IDTs on a homogeneous substrate. All coordinates in metres.
// The x-y section is uniform in z. Electrode geometry has zero thickness.
um = 1e-6;
surfaceMesh = 4 * um;
bottomMesh = 9 * um;
depth = 100 * um;
topX[] = {0, 65, 75, 85, 95, 105, 115, 125, 135,
          305, 315, 325, 335, 345, 355, 365, 375, 480};
For i In {0:#topX[]-1}
  Point(1+i) = {topX[i]*um, 0, 0, surfaceMesh};
EndFor
For i In {1:#topX[]-1}
  Line(i) = {i, i+1};
EndFor
Point(19) = {480*um, -depth, 0, bottomMesh};
Point(20) = {0, -depth, 0, bottomMesh};
Line(18) = {18, 19};
Line(19) = {19, 20};
Line(20) = {20, 1};
Curve Loop(21) = {-20:-1};
Plane Surface(22) = {21};
Physical Surface("Substrate", 1) = {22};
Physical Curve("TxP", 11) = {2, 6};
Physical Curve("TxN", 12) = {4, 8};
Physical Curve("RxP", 13) = {10, 14};
Physical Curve("RxN", 14) = {12, 16};
Physical Curve("FreeTop", 15) = {1,3,5,7,9,11,13,15,17};
Physical Curve("Left", 16) = {20};
Physical Curve("Right", 17) = {18};
Physical Curve("Bottom", 18) = {19};
Mesh.MshFileVersion = 2.2;
Mesh.Binary = 0;
Mesh.ElementOrder = 1;
