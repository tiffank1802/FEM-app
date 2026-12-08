#include <remote_fem_service.h>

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
  FemService *service = new RemoteFemService();
  delete service;
}

} // namespace

int main() {
  RemoteFemService service;

  check(contains(service.status(), "not configured"),
        "initial status says the remote solver is not configured");

  service.open_step("fixtures/cad/plate.step");
  check(contains(service.status(), "not configured"), "open_step stays unconfigured");
  check(contains(service.status(), "fixtures/cad/plate.step"),
        "open_step reports the requested path");

  service.select_module("thermal");
  check(contains(service.status(), "thermal"), "select_module reports the module id");

  service.generate_mesh();
  const std::string mesh_status = service.status();
  check(contains(mesh_status, "not configured"), "generate_mesh stays unconfigured");
  check(contains(mesh_status, "thermal"), "generate_mesh keeps the module context");

  service.run_solver();
  check(contains(service.status(), "not configured"), "run_solver stays unconfigured");

  destroy_through_base();

  return failures == 0 ? 0 : 1;
}
