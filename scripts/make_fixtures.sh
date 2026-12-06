#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

hash_files() {
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum "$@"
  else
    shasum -a 256 "$@"
  fi
}

if [[ "${1:-}" == "--update" ]]; then
  hash_files fixtures/2d/*.msh fixtures/3d/*.msh > fixtures/SHA256SUMS
  echo "updated fixtures/SHA256SUMS"
else
  hash_files -c fixtures/SHA256SUMS
fi
