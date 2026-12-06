# ADR 0001: CAD-to-FEM mesh pipeline

- Status: Accepted
- Date: 2026-12-06

## Context

The application starts from CAD built in SolidCraft and runs finite element
analysis with deal.II. deal.II does not read CAD; it consumes meshes with
material and boundary identifiers.

SolidCraft exports STEP AP242 (B-Rep, body names, colours, assemblies) and
IGES 5.3. Gmsh can import STEP through its OpenCASCADE kernel and write Gmsh
MSH files. deal.II reads Gmsh MSH 1.0/2.0 with `GridIn::read_msh`.

## Decision

The pipeline is:

```
SolidCraft -> STEP AP242 -> Gmsh (OpenCASCADE kernel) -> MSH 2.2 ASCII -> deal.II
```

- Export STEP AP242 from SolidCraft.
- Mesh with Gmsh, defining physical groups:
  - `Physical Volume` -> material id,
  - `Physical Surface` -> boundary id.
- Write MSH 2.2 ASCII for the stream reader. MSH 4.x is only read through the
  Gmsh API overload.
- Commit small deterministic MSH fixtures for tests.

## Consequences

- Gmsh is a required tool for the CAD/mesh workstream.
- Boundary and material identifiers are part of the contract between the mesh
  and physics layers; they must be stable and tested.
- Units are explicit in `MeshMeta` because deal.II is unit-agnostic.
- STEP files remain the source of truth; meshes are generated artifacts,
  except the small committed fixtures.
