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

if [[ ! -f fixtures/cad/plate.step ]]; then
  echo "fixtures/cad/plate.step is missing; run the SolidCraft export first" >&2
  exit 1
fi

mkdir -p fixtures/3d

gmsh -3 scripts/mesh/plate_from_step.geo -o fixtures/3d/plate_from_step.msh

cat > fixtures/3d/plate_from_step.json <<'JSON'
{
  "source": "3d/plate_from_step.msh",
  "unit": "mm",
  "boundary_names": {
    "1": "bottom",
    "2": "top",
    "3": "x_min",
    "4": "x_max",
    "5": "y_min",
    "6": "y_max"
  },
  "material_names": {
    "1": "domain"
  }
}
JSON

if [[ ! -f fixtures/cad/plate_with_hole.step ]]; then
  echo "fixtures/cad/plate_with_hole.step is missing; run the SolidCraft export first" >&2
  exit 1
fi

gmsh -3 scripts/mesh/plate_with_hole_from_step.geo -o fixtures/3d/plate_with_hole_from_step.msh

cat > fixtures/3d/plate_with_hole_from_step.json <<'JSON'
{
  "source": "3d/plate_with_hole_from_step.msh",
  "unit": "mm",
  "boundary_names": {
    "1": "bottom",
    "2": "top",
    "3": "x_min",
    "4": "x_max",
    "5": "y_min",
    "6": "y_max",
    "7": "hole"
  },
  "material_names": {
    "1": "domain"
  }
}
JSON

scripts/make_fixtures.sh --update
