// Template: import a STEP file and mesh it.
//
// 1. Copy this file next to your STEP file.
// 2. Replace part.step with your file name.
// 3. Open the model in the Gmsh GUI, inspect the entity tags, then define the
//    physical groups at the bottom.
SetFactory("OpenCASCADE");

ShapeFromFile("part.step");

Mesh.MshFileVersion = 2.2;
Mesh.MeshSizeMin = 1;
Mesh.MeshSizeMax = 10;
Mesh.Algorithm3D = 1; // Delaunay

// Example, once the tags are known:
// Physical Volume(1) = {1};    // material
// Physical Surface(1) = {1};   // inlet
// Physical Surface(2) = {2};   // outlet
// Physical Surface(3) = {3};   // wall
