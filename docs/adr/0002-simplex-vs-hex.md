# ADR 0002: Simplex first, hexahedron path kept

- Status: Accepted
- Date: 2026-12-06

## Context

CAD geometries coming from SolidCraft are complex and are easiest to mesh with
tetrahedra. deal.II supports tetrahedra through `FE_SimplexP`,
`QGaussSimplex` and `MappingFE`, but its simplex support is still described as
work in progress. Hexahedral meshes have better numerical properties per
degree of freedom and a more mature deal.II path, but are hard to generate
automatically on arbitrary CAD.

## Decision

- Default path for CAD-driven geometries: tetrahedra with `FE_SimplexP`.
- Hexahedron path (`FE_Q`, `QGauss`, `MappingQ`) for simple or structured
  geometries and as a fallback.
- Mixed meshes use `hp::FECollection`, `hp::QCollection` and `hp::FEValues`.
- The test matrix covers 2D and 3D, simplex and hexahedron, so a regression in
  either path is visible.

## Consequences

- The finite element, quadrature and mapping must be selected from the cell
  type; `FE_Q` on a tetrahedron is a configuration error.
- Some deal.II features may not be ported to simplices. Each new feature must
  be validated on the simplex path before it is considered done.
- Mesh generation stays in Gmsh; deal.II is not asked to convert CAD.
