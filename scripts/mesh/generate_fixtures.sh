#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."

if ! command -v gmsh >/dev/null 2>&1; then
  echo "gmsh not found. Install it, for example: brew install gmsh" >&2
  exit 1
fi

mkdir -p fixtures/2d

gmsh -2 scripts/mesh/plate_with_hole.geo -o fixtures/2d/plate_with_hole.msh

cat > fixtures/2d/plate_with_hole.json <<'JSON'
{
  "source": "2d/plate_with_hole.msh",
  "unit": "mm",
  "boundary_names": {
    "1": "bottom",
    "2": "right",
    "3": "top",
    "4": "left",
    "5": "hole"
  },
  "material_names": {
    "1": "domain"
  }
}
JSON

scripts/make_fixtures.sh --update
