# Work brief: infra

## Goal

Keep the build, CI, container and developer workflow healthy.

## Scope

- `CMakeLists.txt`, `cmake/`, `docker/`, `.github/workflows/`.
- `scripts/check_toolchain.sh`, `scripts/worktree.sh`.
- `docs/development.md`.

## Deliverables

1. Contracts-only build and CI job are green.
2. Development container builds with deal.II and Gmsh.
3. deal.II CI job is enabled once the container is validated.
4. Worktree helper is documented and tested.

## Acceptance criteria

- A fresh clone builds with `-DFEM_WITH_DEALII=OFF`.
- The container builds and runs the full test suite.
- CI runs on every pull request and on `main`.

## Dependencies

None. Coordinates with `dealii-io` for the CMake targets.
