// Yao et al., Micromachines 15 (2024) 1377, Table 1. SI. Cross section x=r, y=z.
// All numeric dimensions are in metres. Au/Mo electrode thickness is material data.
radius = 715e-6;
electrodeRadius = 500e-6;
oxideH = 0.2e-6;
siliconH = 5e-6;
piezoH = 1e-6;
obsZ = 10e-3;
airRadius = 16e-3;
r[] = {0, electrodeRadius, radius};
z[] = {-(oxideH+siliconH+piezoH), -(siliconH+piezoH), -piezoH, 0};
DefineConstant[ refinement = { 1, Min 0.75, Max 3, Step 0.25, Name "mesh/refinement" } ];
hAir = 0.4e-3/refinement;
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
Physical Surface("SiO2",401)={1,2};
Physical Surface("Si",402)={3,4};
Physical Surface("ScAlN",403)={5,6};
Physical Surface("Air",404)={40};
Physical Curve("Clamp",501)={203,206,209};
Physical Curve("TopElectrode",502)={107};
Physical Curve("MembraneBare",503)={108};
Physical Curve("BottomElectrode",504)={105,106};
Physical Curve("AxisSolid",505)={201,204,207};
Physical Curve("Outer",506)={302};
Physical Curve("AxisAir",507)={303,304};
Physical Curve("Baffle",508)={301};
Physical Curve("Underside",509)={101,102};
Physical Point("CenterProbe",601)={10};
Physical Point("PressureProbe",602)={33};
Mesh.MeshSizeMax = hAir;
Mesh.MshFileVersion = 2.2;
