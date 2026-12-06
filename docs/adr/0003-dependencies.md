# ADR 0003: Dependencies and reproducible environment

- Status: Accepted
- Date: 2026-12-06

## Context

The project depends on deal.II, Gmsh, CMake and a C++20 compiler. deal.II is
large and its version matters: the code targets 9.5+. Gmsh is GPL and is used
as an external tool, not linked into the application.

## Decision

- Pin deal.II and Gmsh through the development container
  (`docker/Dockerfile.dev`, based on `dealii/dealii:latest`) and document the
  same versions in CI.
- `CMakeLists.txt` finds deal.II through its CMake package and requires 9.5+.
- The contracts library has no deal.II dependency, so the metadata tests build
  on a machine without deal.II (`-DFEM_WITH_DEALII=OFF`).
- Gmsh stays an external process. It is not linked into the FEM application.
- The deal.II CI job is opt-in through the repository variable
  `FEM_DEALII_CI=true` until the container is validated in CI.

## Consequences

- A developer can run the contracts tests immediately after cloning.
- The full build is reproducible in Docker and locally with Spack or
  conda-forge.
- Gmsh's GPL licence does not contaminate the application as long as it is
  invoked as a separate tool.
