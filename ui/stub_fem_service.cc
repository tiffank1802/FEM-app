#include "stub_fem_service.h"

void StubFemService::open_step(const std::string &path) {
  status_ = "Stub: would open " + path;
}

void StubFemService::select_module(const std::string &module_id) {
  module_ = module_id;
  status_ = "Stub: selected module " + module_id;
}

void StubFemService::generate_mesh() {
  status_ = "Stub: meshing is not wired to deal.II yet (" + module_ + ")";
}

void StubFemService::run_solver() {
  status_ = "Stub: solver is not wired to deal.II yet (" + module_ + ")";
}

std::string StubFemService::status() const { return status_; }
