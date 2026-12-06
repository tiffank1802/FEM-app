# Work brief: dealii-io

## Goal

Own the deal.II side of mesh input and the FEM model skeleton.

## Scope

- `include/fem/io/`, `src/io/`: mesh reading and metadata extraction.
- `include/fem/contracts/fem_model.h`: model contract.
- `apps/fem_app/`: mesh inspection CLI.
- `tests/test_mesh_reader.cc`.

## Deliverables

1. `MeshReader<dim>` reads MSH 2.2 and reports boundary/material ids.
2. `FemModel<dim>` contract is implemented by a first linear model.
3. CLI prints mesh statistics and writes a `.vtu` for visual inspection.
4. Integration test on the committed fixtures.

## Acceptance criteria

- `ctest --test-dir build --output-on-failure` passes with deal.II.
- `fem_app 2 fixtures/2d/square.msh /tmp/square.vtu` writes a valid file.
- No hard-coded boundary ids: everything comes from the mesh.

## Dependencies

- `main` contracts.
- `cad-mesh` for real fixtures, but the committed fixtures unblock the start.
