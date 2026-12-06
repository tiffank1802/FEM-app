#!/usr/bin/env bash
set -euo pipefail

root="$(git rev-parse --show-toplevel)"
wt_root="${FEM_WORKTREE_ROOT:-$(dirname "$root")/fem-wt}"
command="${1:-list}"

case "$command" in
  create)
    name="${2:?usage: worktree.sh create <name> [branch]}"
    branch="${3:-feat/$name}"
    mkdir -p "$wt_root"
    if git -C "$root" show-ref --verify --quiet "refs/heads/$branch"; then
      git -C "$root" worktree add "$wt_root/$name" "$branch"
    else
      git -C "$root" worktree add "$wt_root/$name" -b "$branch"
    fi
    ;;
  list)
    git -C "$root" worktree list
    ;;
  remove)
    name="${2:?usage: worktree.sh remove <name>}"
    git -C "$root" worktree remove "$wt_root/$name"
    ;;
  prune)
    git -C "$root" worktree prune
    ;;
  *)
    echo "usage: $0 {create <name> [branch] | list | remove <name> | prune}" >&2
    exit 2
    ;;
esac
