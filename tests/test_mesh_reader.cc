#include <deal.II/grid/tria.h>

#include <fem/io/mesh_reader.h>

#include <iostream>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

} // namespace

int main() {
  {
    dealii::Triangulation<2> tria;
    fem::MeshReader<2> reader(tria);
    const auto meta = reader.read(FIXTURE_DIR "/2d/square.msh");
    check(tria.n_active_cells() == 4, "2d fixture has four cells");
    check(meta.boundary_names.size() == 4, "2d fixture has four boundary groups");
    check(meta.material_names.size() == 1, "2d fixture has one material group");
  }

  {
    dealii::Triangulation<3> tria;
    fem::MeshReader<3> reader(tria);
    const auto meta = reader.read(FIXTURE_DIR "/3d/tetra.msh");
    check(tria.n_active_cells() == 1, "3d fixture has one cell");
    check(meta.boundary_names.size() == 1, "3d fixture has one boundary group");
  }

  return failures == 0 ? 0 : 1;
}
