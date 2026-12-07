# Parallel development

This project uses one git worktree per workstream so several areas can move in
parallel without branch-switching in a single working copy.

## Worktree conventions

- One worktree per workstream; one short-lived branch per worktree.
- Branch naming: `feat/<area>` (for example `feat/cad-mesh`).
- Worktrees live under `../fem-wt/<name>` by default (sibling of the main
  repository). Override with `FEM_WORKTREE_ROOT`.
- Create, list, and remove worktrees with `scripts/worktree.sh`:

```sh
scripts/worktree.sh create cad-mesh
scripts/worktree.sh --dry-run create cad-mesh   # show the command, make no changes
scripts/worktree.sh list
scripts/worktree.sh remove cad-mesh
scripts/worktree.sh prune
```

- Bootstrap the standard worktrees idempotently (skips existing ones):

```sh
scripts/bootstrap-worktrees.sh --dry-run
scripts/bootstrap-worktrees.sh
```

## Current workstreams

| Worktree | Branch | Area | Typical ownership |
| --- | --- | --- | --- |
| `cad-mesh` | `feat/cad-mesh` | CAD/STEP import, Gmsh meshing, mesh fixtures | `fixtures/`, mesh import scripts, CAD notes |
| `dealii-io` | `feat/dealii-io` | deal.II model, solver, Gmsh reader, results I/O | `include/fem/`, `src/dealii/`, deal.II tests |
| `infra` | `feat/infra` | Build, CI, scripts, docs, developer workflow | `CMake*`, `scripts/`, `docker/`, `docs/`, `.github/` |
| `ui-slint` | `feat/ui-slint` | Desktop UI (Slint) and user-facing workflow | `apps/`, UI sources, presentation layer |

## File ownership

- Each worktree owns the files in its area. Do not edit the same file from two
  active worktrees.
- Shared contracts (`include/fem/contract/`, shared CMake targets, fixtures) are
  coordinated: land contract changes first, then rebase dependent workstreams.
- Generated build output stays inside each worktree (`build/` is gitignored).
  Tool caches such as `ccache` and a deal.II installation may be shared.

## Integration cadence

- Rebase on `main` at least daily.
- Keep branches short-lived (days, not weeks).
- Prefer small, reviewable PRs that land one vertical slice at a time.
- Integrate through `main`; do not merge long-running workstream branches into
  each other.
- After a PR merges, remove the worktree and prune stale entries:

```sh
scripts/worktree.sh remove cad-mesh
scripts/worktree.sh prune
```

## Concurrency limits

- Limit active worktrees to 3-5 at a time.
- Only keep a worktree active when it has a clear owner and a near-term merge
  target.
- If work starts to conflict, pause the lower-priority worktree and land the
  blocking change first.

## Definition of done

A workstream change is done when:

- The change is scoped to the workstream's owned files (or shared-contract
  changes are coordinated and merged first).
- Relevant local checks pass (at minimum the contracts preset; the deal.II
  preset when the change affects deal.II code and a toolchain is available).
- Docs/scripts are updated when behavior or workflow changes.
- The branch is rebased on current `main`, the PR is small and reviewable, and
  the worktree is removed after merge.
