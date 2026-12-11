D = 1;
l = 1;
jetHeight = 2*D;
domainHeight = 10*D-jetHeight;

buildingStart = 2*D;
buildingEnd = buildingStart+l;
domainEnd = buildingEnd+20*l;

buildingOuterOffset = D/10;
buildingOuterStart = buildingStart-buildingOuterOffset;
buildingOuterEnd = buildingEnd+buildingOuterOffset;

Point(1) = {-D/2, 0, 0, 1.0};
Point(2) = {-D/2, jetHeight, 0, 1.0};
Point(3) = {0, jetHeight, 0, 1.0};
Point(4) = {0, jetHeight+domainHeight, 0, 1.0};
Point(5) = {0, 0, 0, 1.0};
Point(6) = {buildingStart,0,0,1.0};
Point(7) = {buildingOuterStart,jetHeight+domainHeight,0,1.0};
Point(8) = {buildingEnd,0,0,1.0};
Point(9) = {buildingOuterEnd,jetHeight+domainHeight,0,1.0};
Point(10) = {domainEnd,0,0,1.0};
Point(11) = {domainEnd,jetHeight+domainHeight,0,1.0};
Point(12) = {domainEnd,jetHeight,0,1.0};
Point(13) = {buildingStart,l,0,1.0};
Point(14) = {buildingEnd,l,0,1.0};
Point(15) = {buildingOuterStart,l+buildingOuterOffset,0,1.0};
Point(16) = {buildingOuterStart,0,0,1.0};
Point(17) = {buildingOuterEnd,0,0,1.0};
Point(18) = {buildingOuterEnd,l+buildingOuterOffset,0,1.0};
Point(19) = {0,l+buildingOuterOffset,0,1.0};
Point(20) = {-D/2,l+buildingOuterOffset,0,1.0};
Point(21) = {domainEnd,jetHeight,0,1.0};
Point(22) = {domainEnd,l+buildingOuterOffset,0,1.0};
Point(23) = {buildingOuterStart,jetHeight,0,1.0};
Point(24) = {buildingOuterEnd,jetHeight,0,1.0};


Line(1) = {1, 20};
Line(2) = {20, 2};
Line(3) = {2, 3};
Line(4) = {3, 4};
Line(5) = {4, 7};
Line(6) = {7, 9};
Line(7) = {9, 11};
Line(8) = {11, 12};
Line(9) = {12, 22};
Line(10) = {22, 10};
Line(11) = {10, 17};
Line(12) = {17, 8};
Line(13) = {8, 14};
Line(14) = {14, 13};
Line(15) = {13, 6};
Line(16) = {6, 16};
Line(17) = {16, 5};
Line(18) = {5, 1};
Line(19) = {20, 19};
Line(20) = {19, 15};
Line(21) = {15, 18};
Line(22) = {18, 22};
Line(23) = {3, 23};
Line(24) = {23, 24};
Line(25) = {24, 12};
Line(26) = {5, 19};
Line(27) = {19, 3};
Line(28) = {16, 15};
Line(29) = {15, 23};
Line(30) = {23, 7};
Line(31) = {17, 18};
Line(32) = {18, 24};
Line(33) = {24, 9};
Line(34) = {13, 15};
Line(35) = {14, 18};

Curve Loop(1) = {3, -27, -19, 2};
Plane Surface(1) = {1};

Curve Loop(2) = {1, 19, -26, 18};
Plane Surface(2) = {2};

Curve Loop(3) = {20, -28, 17, 26};
Plane Surface(3) = {3};

Curve Loop(4) = {23, -29, -20, 27};
Plane Surface(4) = {4};

Curve Loop(5) = {30, -5, -4, 23};
Plane Surface(5) = {5};

Curve Loop(6) = {6, -33, -24, 30};
Plane Surface(6) = {6};

Curve Loop(7) = {29, 24, -32, -21};
Plane Surface(7) = {7};

Curve Loop(8) = {28, -34, 15, 16};
Plane Surface(8) = {8};

Curve Loop(9) = {14, 34, 21, -35};
Plane Surface(9) = {9};

Curve Loop(10) = {13, 35, -31, 12};
Plane Surface(10) = {10};

Curve Loop(11) = {11, 31, 22, 10};
Plane Surface(11) = {11};

Curve Loop(12) = {25, 9, -22, 32};
Plane Surface(12) = {12};

Curve Loop(13) = {8, -25, 33, 7};
Plane Surface(13) = {13};


Transfinite Surface {1} = {20, 2, 3, 19};
Transfinite Surface {2} = {1, 20, 19, 5};
Transfinite Surface {3} = {5, 19, 15, 16};
Transfinite Surface {4} = {19, 3, 23, 15};
Transfinite Surface {5} = {3, 4, 7, 23};
Transfinite Surface {6} = {23, 7, 9, 24};
Transfinite Surface {7} = {15, 23, 24, 18};
Transfinite Surface {8} = {16, 15, 13, 6};
Transfinite Surface {9} = {13, 15, 18, 14};
Transfinite Surface {10} = {8, 14, 18, 17};
Transfinite Surface {13} = {24, 9, 11, 12};
Transfinite Surface {11} = {17, 18, 22, 10};
Transfinite Surface {12} = {18, 24, 12, 22};

Transfinite Curve {1, 26, 28, 15, 13, 31, 10} = 120 Using Progression 1;
Transfinite Curve {6, 24, 21, 14} = 120 Using Progression 1;
Transfinite Curve {17, 16, 34, 35, 12} = 25 Using Progression 1;

Transfinite Curve {2, 27, 29, 32, 9} = 75 Using Progression 1;

Transfinite Curve {18, 19, 3} = 75 Using Progression 1;
Transfinite Curve {17, 20, 23, 5} = 240 Using Progression 1;

a = 1.05;
Transfinite Curve {22, 25, 7} = 100 Using Progression a;
Transfinite Curve {11} = 100 Using Progression 1/a;

b = 1.05;
Transfinite Curve {4, 30, 33} = 75 Using Progression b;
Transfinite Curve {8} = 75 Using Progression 1/b;

Recombine Surface {1,2,3,4,5,6,7,8,9,10,11,12,13};

extrudeDepth = D/10;

out1[]  = Extrude {0, 0, -extrudeDepth} { Surface{1};  Layers {1}; Recombine; };
out2[]  = Extrude {0, 0, -extrudeDepth} { Surface{2};  Layers {1}; Recombine; };
out3[]  = Extrude {0, 0, -extrudeDepth} { Surface{3};  Layers {1}; Recombine; };
out4[]  = Extrude {0, 0, -extrudeDepth} { Surface{4};  Layers {1}; Recombine; };
out5[]  = Extrude {0, 0, -extrudeDepth} { Surface{5};  Layers {1}; Recombine; };
out6[]  = Extrude {0, 0, -extrudeDepth} { Surface{6};  Layers {1}; Recombine; };
out7[]  = Extrude {0, 0, -extrudeDepth} { Surface{7};  Layers {1}; Recombine; };
out8[]  = Extrude {0, 0, -extrudeDepth} { Surface{8};  Layers {1}; Recombine; };
out9[]  = Extrude {0, 0, -extrudeDepth} { Surface{9};  Layers {1}; Recombine; };
out10[] = Extrude {0, 0, -extrudeDepth} { Surface{10}; Layers {1}; Recombine; };
out11[] = Extrude {0, 0, -extrudeDepth} { Surface{11}; Layers {1}; Recombine; };
out12[] = Extrude {0, 0, -extrudeDepth} { Surface{12}; Layers {1}; Recombine; };
out13[] = Extrude {0, 0, -extrudeDepth} { Surface{13}; Layers {1}; Recombine; };

Physical Surface("Inlet", 1) = {44};
Physical Surface("Floor", 2) = {78, 96, 210, 254, 264};
Physical Surface("Slip Wall", 3) = {140};
Physical Surface("Ceiling", 4) = {320, 154, 136};
Physical Surface("Outlet", 5) = {308, 290, 276};
Physical Surface("House", 6) = {206, 220, 242};
Physical Surface("Extrusion", 7) = {79, 2, 57, 1, 123, 4, 3, 101, 7, 189, 145, 5, 6, 167, 277, 11, 299, 12, 13, 321, 8, 211, 9, 233, 255, 10};
