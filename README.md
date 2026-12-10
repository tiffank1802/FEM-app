# FEM app

A CAD-to-FEM pipeline built on deal.II:

```
SolidCraft (CAD) -> STEP AP242 -> Gmsh (mesh + physical groups) -> deal.II (FEM)
```

## Status

Bootstrap. The contracts, fixtures and the metadata test build without deal.II.
Targets that link against deal.II require a deal.II 9.5+ installation.

## Layout

```
include/fem/contracts/   Pure C++ contracts (no deal.II dependency)
include/fem/io/          deal.II mesh input
include/fem/modules/     Simulation module catalogue
include/fem/study/       Study description handed to solvers
include/fem/backends/    Solver backend interface and registry
src/                     Library implementation
apps/fem_app/            Command-line entry point
ui/                      Slint desktop and web UI
tests/                   Unit and integration tests
fixtures/                Small deterministic meshes used by tests
scripts/                 Toolchain, fixtures and worktree helpers
docs/adr/                Architecture decision records
docs/tasks/              Work briefs for parallel worktrees
docker/                  Development container
```

## Quick start (contracts only)

```sh
cmake -S . -B build -DFEM_WITH_DEALII=OFF
cmake --build build
ctest --test-dir build --output-on-failure
```

## Full build

```sh
cmake -S . -B build -DFEM_REQUIRE_DEALII=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

`deal.II` is found through its CMake package. See [docs/development.md](docs/development.md)
for installation options on macOS, Linux and Docker.

## Parallel development

Each workstream lives in its own git worktree and short-lived branch:

```sh
scripts/worktree.sh create cad-mesh
scripts/worktree.sh create dealii-io
scripts/worktree.sh create infra
scripts/worktree.sh list
scripts/worktree.sh remove cad-mesh
```

Work briefs are in `docs/tasks/`.

## Documentation

- [Development guide](docs/development.md)
- [Sidecar daemon on macOS](docs/sidecar-daemon.md)
- [Project status](docs/project-status.md)
- [ANSYS module coverage study](docs/ansys-coverage.md)
- [UX and API roadmap](docs/ux-api-roadmap.md)
- [Rust/egui migration plan](docs/rust-migration-plan.md)
- [ADR 0001: mesh pipeline](docs/adr/0001-mesh-pipeline.md)
- [ADR 0002: simplex vs hex](docs/adr/0002-simplex-vs-hex.md)
- [ADR 0003: dependencies](docs/adr/0003-dependencies.md)
- [ADR 0004: Slint UI](docs/adr/0004-slint-ui.md)
- [ADR 0005: parallel worktrees](docs/adr/0005-parallel-worktrees.md)
- [ADR 0006: modular workbench](docs/adr/0006-modular-workbench.md)
- [ADR 0008: Rust/egui UI](docs/adr/0008-rust-egui-ui.md)
