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
Physical Surface(1) = {2};
Physical Curve(1) = {1}; // bottom
Physical Curve(2) = {2}; // right
Physical Curve(3) = {3}; // top
Physical Curve(4) = {4}; // left
Physical Curve(5) = {5}; // hole
