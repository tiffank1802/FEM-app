# Development guide

## Prerequisites

Required:

- git
- CMake 3.20+
- A C++20 compiler (Apple Clang, GCC 11+, Clang 14+)

Optional, for the full FEM build:

- deal.II 9.5+
- Gmsh (for regenerating meshes)
- Ninja (faster builds)
- Docker (reproducible environment)

Check what is available:

```sh
scripts/check_toolchain.sh
```

## Installing deal.II and Gmsh

### Docker (recommended, reproducible)

The official deal.II image is `dealii/dealii` on Docker Hub. A development
container is provided:

```sh
docker build -t fem-dev -f docker/Dockerfile.dev .
docker run --rm -it -v "$PWD:/work" fem-dev
```

On macOS with Colima, the repository ships a wrapper that runs a command in the
deal.II image (the default command builds and tests the deal.II targets):

```sh
scripts/dealii-container.sh
scripts/dealii-container.sh bash -lc "c++ --version"
```

It uses the Docker context `colima` by default; override with
`FEM_DOCKER_CONTEXT` and the image with `FEM_DEALII_IMAGE`. The default build
uses two jobs (`FEM_BUILD_JOBS` overrides it) because the SLEPc/parallel-modal
translation unit can exhaust an 8 GB Docker VM with four jobs.

### macOS

Gmsh is available through Homebrew:

```sh
brew install gmsh
```

deal.II has no Homebrew formula. Use one of:

- Docker (above),
- Spack (`spack install dealii`),
- conda-forge (`conda install -c conda-forge dealii`, older deal.II),
- a source build from <https://dealii.org>.

### Linux

Use your distribution package if it provides deal.II 9.5+, otherwise Spack or
the Docker image.

## Building

Contracts only (works without deal.II):

```sh
cmake -S . -B build -DFEM_WITH_DEALII=OFF
cmake --build build
ctest --test-dir build --output-on-failure
```

Full build:

```sh
cmake -S . -B build -DFEM_REQUIRE_DEALII=ON
cmake --build build
ctest --test-dir build --output-on-failure
```

The same configurations are available as CMake presets:

```sh
cmake --preset contracts
cmake --build --preset contracts
ctest --preset contracts

cmake --preset dealii
cmake --build --preset dealii
ctest --preset dealii
```

## Fixtures

Fixtures are committed Gmsh MSH 2.2 files. Verify them with:

```sh
scripts/make_fixtures.sh
```

## Parallel development with worktrees

See [parallel-development.md](parallel-development.md) for conventions, workstream
ownership, and integration rules.

One worktree per workstream, one short-lived branch per worktree:

```sh
scripts/worktree.sh create cad-mesh
scripts/worktree.sh create dealii-io
scripts/worktree.sh create infra
scripts/worktree.sh list
```

If a branch already exists, `create` reuses it instead of failing. Remove a
worktree after its merge, and prune stale entries:

```sh
scripts/worktree.sh remove cad-mesh
scripts/worktree.sh prune
```

Worktrees are created next to the repository, in `../fem-wt/<name>`, unless
`FEM_WORKTREE_ROOT` is set. Each worktree has its own build directory but can
share `ccache` and a deal.II installation.

Rules:

- Rebase on `main` every day.
- Keep a worktree for a few days, not weeks.
- Do not edit the same files from two worktrees.
- Remove the worktree after the merge:

```sh
scripts/worktree.sh remove cad-mesh
```

## Current local status

This repository was bootstrapped on macOS. At bootstrap time, `git`, `cmake`
and `clang++` were available; `gmsh`, `ninja` and `deal.II` were not installed.
The contracts-only build works; the deal.II targets need one of the
installation options above.
