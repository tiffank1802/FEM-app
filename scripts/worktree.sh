#!/usr/bin/env bash
set -euo pipefail

root="$(git rev-parse --show-toplevel)"
common_git_dir="$(git -C "$root" rev-parse --git-common-dir)"
if [[ "$common_git_dir" != /* ]]; then
  common_git_dir="$(cd "$root" && cd "$common_git_dir" && pwd)"
fi
main_root="$(dirname "$common_git_dir")"
wt_root="${FEM_WORKTREE_ROOT:-$(dirname "$main_root")/fem-wt}"

dry_run=false
args=()
for arg in "$@"; do
  case "$arg" in
    --dry-run) dry_run=true ;;
    *) args+=("$arg") ;;
  esac
done

command="${args[0]:-list}"

run() {
  if [[ "$dry_run" == "true" ]]; then
    printf 'dry-run:'
    printf ' %q' "$@"
    printf '\n'
    return 0
  fi
  "$@"
}

case "$command" in
  create)
    name="${args[1]:?usage: worktree.sh create <name> [branch]}"
    branch="${args[2]:-feat/$name}"
    if [[ "$dry_run" != "true" ]]; then
      mkdir -p "$wt_root"
    fi
    if git -C "$root" show-ref --verify --quiet "refs/heads/$branch"; then
      run git -C "$root" worktree add "$wt_root/$name" "$branch"
    else
      run git -C "$root" worktree add "$wt_root/$name" -b "$branch"
    fi
    ;;
  list)
    git -C "$root" worktree list
    ;;
  remove)
    name="${args[1]:?usage: worktree.sh remove <name>}"
    run git -C "$root" worktree remove "$wt_root/$name"
    ;;
  prune)
    run git -C "$root" worktree prune
    ;;
  *)
    echo "usage: $0 [--dry-run] {create <name> [branch] | list | remove <name> | prune}" >&2
    exit 2
    ;;
esac
