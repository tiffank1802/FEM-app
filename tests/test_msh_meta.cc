#include <fem/io/msh_meta.h>

#include <iostream>
#include <sstream>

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
    const auto meta = fem::read_msh_meta(FIXTURE_DIR "/2d/square.msh");
    check(meta.boundary_names.size() == 4, "2d fixture has four boundary groups");
    check(meta.material_names.size() == 1, "2d fixture has one material group");
    check(meta.boundary_names.at(1) == "bottom", "2d boundary 1 is bottom");
    check(meta.boundary_names.at(4) == "left", "2d boundary 4 is left");
    check(meta.material_names.at(1) == "domain", "2d material 1 is domain");

    std::ostringstream error;
    check(meta.validate(error), "2d metadata is valid");
  }

  {
    const auto meta = fem::read_msh_meta(FIXTURE_DIR "/3d/tetra.msh");
    check(meta.boundary_names.size() == 1, "3d fixture has one boundary group");
    check(meta.material_names.size() == 1, "3d fixture has one material group");
    check(meta.boundary_names.at(1) == "boundary", "3d boundary 1 is boundary");
    check(meta.material_names.at(1) == "domain", "3d material 1 is domain");
  }

  return failures == 0 ? 0 : 1;
}
