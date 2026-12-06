# Work brief: cad-mesh

## Goal

Make the CAD-to-mesh stage reproducible: SolidCraft STEP export, Gmsh meshing,
physical groups, and fixture generation.

## Scope

- `scripts/cad/`: SolidCraft CLI scripts that export STEP.
- `scripts/mesh/`: Gmsh `.geo` files and batch commands.
- `fixtures/`: small checked-in MSH files and their metadata.

## Deliverables

1. A script that exports a simple part from SolidCraft to STEP AP242.
2. A Gmsh script that imports the STEP, defines physical groups and writes
   MSH 2.2 ASCII.
3. At least one 2D and one 3D fixture with stable boundary/material ids.
4. Documentation of the id naming convention.

## Acceptance criteria

- `scripts/make_fixtures.sh` passes.
- The generated mesh opens in Gmsh and in `tests/test_mesh_reader.cc`.
- Boundary ids are documented in the matching `.json` file.

## Dependencies

None. Uses the `main` contracts and fixtures.
