#!/usr/bin/env bash
set -euo pipefail

root="$(git rev-parse --show-toplevel)"
context="${FEM_DOCKER_CONTEXT:-colima}"
image="${FEM_DEALII_IMAGE:-dealii/dealii:latest}"

if [[ "$#" -eq 0 ]]; then
  set -- bash -lc "\
cmake -S . -B build-dealii \
  -DFEM_REQUIRE_DEALII=ON \
  -DFEM_BUILD_UI=OFF \
  -DCMAKE_BUILD_TYPE=Release && \
cmake --build build-dealii --parallel ${FEM_BUILD_JOBS:-2} && \
ctest --test-dir build-dealii --output-on-failure"
fi

exec docker --context "$context" run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp \
  -v "$root:/work" \
  -w /work \
  "$image" "$@"
