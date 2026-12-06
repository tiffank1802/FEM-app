# Mesh scripts

- `plate_with_hole.geo`: deterministic 2D fixture with explicit physical
  groups.
- `plate_from_step.geo`: imports the SolidCraft STEP export
  (`fixtures/cad/plate.step`) and groups boundaries by bounding box.
- `from_step.geo`: template for another STEP import.
- `generate_fixtures.sh`: runs Gmsh, writes the MSH 2.2 fixtures, their metadata
  and updates the checksums.

## Why MSH 2.2

deal.II's stream reader (`GridIn::read_msh(std::istream&)`) supports Gmsh MSH
1.0 and 2.0. MSH 4.x is only available through the Gmsh API overload. Write
MSH 2.2 ASCII unless the project switches to the API reader.

## Physical groups

| Gmsh entity | deal.II meaning |
|---|---|
| `Physical Volume` / `Physical Surface` (dim = mesh dim) | material id |
| `Physical Surface` / `Physical Curve` (dim < mesh dim) | boundary id |

Keep the ids stable: they are part of the contract between the mesh and physics
layers.
