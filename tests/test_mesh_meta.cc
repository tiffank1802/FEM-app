#include <fem/contracts/mesh_meta.h>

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
  fem::MeshMeta meta;
  meta.source = "fixtures/2d/square.msh";
  meta.unit = "mm";
  meta.boundary_names = {{1, "bottom"}, {2, "right"}, {3, "top"}, {4, "left"}};
  meta.material_names = {{1, "domain"}};

  std::ostringstream error;
  check(meta.validate(error), "valid metadata is accepted");

  meta.unit = "in";
  check(!meta.validate(error), "unknown unit is rejected");

  meta.unit = "mm";
  meta.boundary_names[5] = "";
  check(!meta.validate(error), "empty boundary name is rejected");

  return failures == 0 ? 0 : 1;
}
