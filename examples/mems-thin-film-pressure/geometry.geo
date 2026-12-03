// Synthetic fully clamped AlN-on-Si thin-film differential-pressure receiver. SI (r,z).
// Both ideal electrode sheets have mechanical thickness in materials.json.
radius = 600e-6;
electrodeRadius = 350e-6;
oxideH = 0.3e-6;
siliconH = 4e-6;
piezoH = 0.8e-6;
obsZ = 5e-3;
airRadius = 10e-3;
r[] = {0, electrodeRadius, radius};
z[] = {-(oxideH+siliconH+piezoH), -(siliconH+piezoH), -piezoH, 0};
DefineConstant[ refinement = { 1, Min 0.75, Max 3, Step 0.25, Name "mesh/refinement" } ];
hAir = 0.25e-3/refinement;
For j In {0:3}
  For i In {0:2}
    Point(1+3*j+i) = {r[i], z[j], 0, hAir};
  EndFor
  For i In {0:1}
    Line(101+2*j+i) = {1+3*j+i, 2+3*j+i};
  EndFor
EndFor
For j In {0:2}
  For i In {0:2}
    Line(201+3*j+i) = {1+3*j+i,4+3*j+i};
  EndFor
  For i In {0:1}
    s=1+2*j+i;
    Curve Loop(s) = {101+2*j+i,202+3*j+i,-(103+2*j+i),-(201+3*j+i)};
    Plane Surface(s)={s};
    Transfinite Surface{s};
  EndFor
EndFor
Transfinite Curve{101,103,105,107}=Ceil(50*refinement)+1;
Transfinite Curve{102,104,106,108}=Ceil(22*refinement)+1;
Transfinite Curve{201,202,203}=Ceil(2*refinement)+1;
Transfinite Curve{204,205,206}=Ceil(6*refinement)+1;
Transfinite Curve{207,208,209}=Ceil(3*refinement)+1;
Point(31)={airRadius,0,0,hAir};
Point(32)={0,airRadius,0,hAir};
Point(33)={0,obsZ,0,hAir};
Line(301)={12,31};
Circle(302)={31,10,32};
Line(303)={32,33};
Line(304)={33,10};
Curve Loop(40)={107,108,301,302,303,304};
Plane Surface(40)={40};
Physical Surface("Insulator",1401)={1,2};
Physical Surface("Support",1402)={3,4};
Physical Surface("ActiveFilm",1403)={5,6};
Physical Surface("FrontFluid",1404)={40};
Physical Curve("AnchoredRim",1501)={203,206,209};
Physical Curve("SignalSheet",1502)={107};
Physical Curve("ExposedFilm",1503)={108};
Physical Curve("ReturnSheet",1504)={105,106};
Physical Curve("SolidSymmetry",1505)={201,204,207};
Physical Curve("RadiationArc",1506)={302};
Physical Curve("FluidSymmetry",1507)={303,304};
Physical Curve("FrontFlange",1508)={301};
Physical Curve("FreeRear",1509)={101,102};
Physical Point("ElectricalProbe",1601)={10};
Physical Point("OnAxisProbe",1602)={33};
Mesh.MeshSizeMax = hAir;
Mesh.MshFileVersion = 2.2;
