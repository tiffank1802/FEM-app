#include <remote_fem_service.h>

#include <fem/modules/module_catalog.h>
#include <fem/study/study.h>
#include <fem/study/study_json.h>

#include <iostream>
#include <sstream>
#include <stdexcept>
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

// The document the web backend would POST must be accepted by the sidecar's
// reader unchanged: it is the same fem::Study schema.
void study_document_contract() {
  const std::string document =
      RemoteFemService::study_json("static_structural", "fixtures/3d/plate_from_step.msh");
  std::istringstream input(document);
  const fem::Study study = fem::study_from_json(input);
  check(study.module == fem::ModuleId::static_structural, "the study document keeps the module");
  check(study.mesh_path == "fixtures/3d/plate_from_step.msh",
        "the study document keeps the mesh path");
  check(study.materials.at("domain") == "E=210000;nu=0.3",
        "the study document carries the default material");
  check(!study.solver_parameters.empty(), "the study document carries solver parameters");

  bool rejected = false;
  try {
    (void)RemoteFemService::study_json("not-a-module", "mesh.msh");
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  check(rejected, "an unknown module id is rejected instead of being posted");
}

void base_url_configuration() {
  RemoteFemService configured("http://example.test:9000");
  check(configured.base_url() == "http://example.test:9000",
        "the constructor stores the base URL");
  configured.set_base_url("http://other.test:1234");
  check(configured.base_url() == "http://other.test:1234", "set_base_url replaces it");
  check(!RemoteFemService::default_base_url().empty(), "a default base URL exists");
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

  study_document_contract();
  base_url_configuration();

  destroy_through_base();

  return failures == 0 ? 0 : 1;
}
