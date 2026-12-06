// 2D plate with a circular hole.
// Deterministic Gmsh fixture: no CAD import, explicit physical groups.
SetFactory("OpenCASCADE");

Mesh.MshFileVersion = 2.2;
Mesh.Algorithm = 6; // Frontal-Delaunay
Mesh.MeshSizeMin = 2;
Mesh.MeshSizeMax = 10;
Mesh.MeshSizeFromCurvature = 12;

Rectangle(1) = {0, 0, 0, 100, 60};
Circle(5) = {50, 30, 0, 10};

Curve Loop(3) = {1, 2, 3, 4};
Curve Loop(4) = {5};
Plane Surface(2) = {3, 4};

// Physical groups become boundary/material ids in deal.II.
Physical Surface("domain", 1) = {2};
Physical Curve("bottom", 1) = {1};
Physical Curve("right", 2) = {2};
Physical Curve("top", 3) = {3};
Physical Curve("left", 4) = {4};
Physical Curve("hole", 5) = {5};
