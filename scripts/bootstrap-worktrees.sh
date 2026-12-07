#!/usr/bin/env bash
set -euo pipefail

root="$(git rev-parse --show-toplevel)"
common_git_dir="$(git -C "$root" rev-parse --git-common-dir)"
if [[ "$common_git_dir" != /* ]]; then
  common_git_dir="$(cd "$root" && cd "$common_git_dir" && pwd)"
fi
main_root="$(dirname "$common_git_dir")"
wt_root="${FEM_WORKTREE_ROOT:-$(dirname "$main_root")/fem-wt}"
script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
worktree_sh="$script_dir/worktree.sh"

dry_run=false
for arg in "$@"; do
  case "$arg" in
    --dry-run) dry_run=true ;;
    -h|--help)
      echo "usage: $0 [--dry-run]"
      exit 0
      ;;
    *)
      echo "unknown argument: $arg" >&2
      exit 2
      ;;
  esac
done

names=(cad-mesh dealii-io infra ui-slint)

for name in "${names[@]}"; do
  path="$wt_root/$name"
  branch="feat/$name"

  if git -C "$root" worktree list --porcelain | grep -Fqx "worktree $path"; then
    echo "skip: $name (worktree exists at $path)"
    continue
  fi

  if [[ -e "$path" ]]; then
    echo "skip: $name (path exists but is not a registered worktree: $path)" >&2
    continue
  fi

  if [[ "$dry_run" == "true" ]]; then
    "$worktree_sh" --dry-run create "$name" "$branch"
  else
    "$worktree_sh" create "$name" "$branch"
    echo "created: $name ($path, $branch)"
  fi
done
