// 3D plate from the SolidCraft STEP export.
// Boundary groups are selected by bounding box, so no GUI tag hunting.
SetFactory("OpenCASCADE");

v() = ShapeFromFile("../../fixtures/cad/plate.step");

Mesh.MshFileVersion = 2.2;
Mesh.MeshSizeMin = 2;
Mesh.MeshSizeMax = 10;
Mesh.Algorithm3D = 1; // Delaunay

eps = 1e-3;

Physical Volume("domain", 1) = Volume In BoundingBox{-eps, -eps, -eps, 100 + eps, 60 + eps, 10 + eps};

Physical Surface("bottom", 1) = Surface In BoundingBox{-eps, -eps, -eps, 100 + eps, 60 + eps, eps};
Physical Surface("top", 2) = Surface In BoundingBox{-eps, -eps, 10 - eps, 100 + eps, 60 + eps, 10 + eps};
Physical Surface("x_min", 3) = Surface In BoundingBox{-eps, -eps, -eps, eps, 60 + eps, 10 + eps};
Physical Surface("x_max", 4) = Surface In BoundingBox{100 - eps, -eps, -eps, 100 + eps, 60 + eps, 10 + eps};
Physical Surface("y_min", 5) = Surface In BoundingBox{-eps, -eps, -eps, 100 + eps, eps, 10 + eps};
Physical Surface("y_max", 6) = Surface In BoundingBox{-eps, 60 - eps, -eps, 100 + eps, 60 + eps, 10 + eps};
