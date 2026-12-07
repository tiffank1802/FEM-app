#include <stub_fem_service.h>

#include <iostream>
#include <string>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

bool contains(const std::string &haystack, const std::string &needle) {
  return haystack.find(needle) != std::string::npos;
}

// Destroying through the abstract interface must be safe.
void destroy_through_base() {
  FemService *service = new StubFemService();
  delete service;
}

} // namespace

int main() {
  StubFemService service;

  check(service.status() == "Ready", "initial status is Ready");

  service.open_step("fixtures/cad/plate.step");
  check(contains(service.status(), "fixtures/cad/plate.step"),
        "open_step reports the requested path");

  service.select_module("thermal");
  check(contains(service.status(), "thermal"),
        "select_module reports the module id");

  service.generate_mesh();
  const std::string mesh_status = service.status();
  check(contains(mesh_status, "mesh"), "generate_mesh reports meshing");
  check(contains(mesh_status, "thermal"), "generate_mesh keeps the module context");
  check(!contains(mesh_status, "would open"),
        "generate_mesh replaces the previous status");

  service.run_solver();
  check(contains(service.status(), "solver"), "run_solver reports the solve");

  destroy_through_base();

  return failures == 0 ? 0 : 1;
}
