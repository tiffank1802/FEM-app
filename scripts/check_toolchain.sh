#!/usr/bin/env bash
set -u

status=0

for cmd in git cmake c++; do
  if command -v "$cmd" >/dev/null 2>&1; then
    echo "ok: $cmd"
  else
    echo "missing: $cmd"
    status=1
  fi
done

for cmd in gmsh ninja docker; do
  if command -v "$cmd" >/dev/null 2>&1; then
    echo "ok (optional): $cmd"
  else
    echo "optional: $cmd not found"
  fi
done

exit "$status"
