# ADR 0005: Parallel development with git worktrees

- Status: Accepted
- Date: 2026-12-07

## Context

The FEM application has several independent workstreams (CAD/mesh, deal.II I/O,
infrastructure, UI) that touch different parts of the repository. Developing
them in one working copy forces branch switching, mixes unrelated local state,
and makes it easy to edit the same files concurrently.

The repository already provides a small helper (`scripts/worktree.sh`) and a
basic workflow note in `docs/development.md`, but the conventions were not
documented as a decision and there was no idempotent bootstrap for the standard
workstreams.

## Decision

- Use one git worktree per workstream, with one short-lived branch per
  worktree named `feat/<area>`.
- Create worktrees under `../fem-wt/<name>` by default (overridable with
  `FEM_WORKTREE_ROOT`) so they sit next to the main repository and can share
  tool caches and a deal.II installation.
- Manage worktrees with repository scripts:
  - `scripts/worktree.sh` creates/lists/removes/prunes worktrees and supports
    `--dry-run` for create/remove/prune to show commands without making
    changes.
  - `scripts/bootstrap-worktrees.sh` idempotently creates the standard
    workstreams (`cad-mesh`, `dealii-io`, `infra`, `ui-slint`) and skips
    worktrees that already exist; it supports `--dry-run`.
- Limit concurrency to 3-5 active worktrees. Each worktree owns its area;
  shared contracts are coordinated and landed before dependent work is rebased.
- Integrate through small PRs rebased on `main` at least daily. Remove the
  worktree after merge.

## Consequences

- Parallel work is isolated by directory while still sharing one git object
  store.
- File-ownership and daily-rebase rules are required to keep merge conflicts
  small.
- The bootstrap script makes the standard setup repeatable and safe to rerun.
- Worktree metadata can become stale after manual moves; `scripts/worktree.sh
  prune` (and `git worktree prune`) cleans it up.
