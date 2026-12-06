# Fixtures

Small, deterministic meshes used by the tests. They are committed so that a
test run does not depend on Gmsh being installed.

- `2d/square.msh`: unit square, four triangles, four boundary groups
  (`bottom`, `right`, `top`, `left`) and one material group (`domain`).
- `3d/tetra.msh`: unit tetrahedron, four boundary triangles and one volume.

Units are millimetres. The matching `.json` files document the expected
metadata.

Verify the files:

```sh
scripts/make_fixtures.sh
```

Update the checksums after an intentional change:

```sh
scripts/make_fixtures.sh --update
```
