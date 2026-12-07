#include "stub_fem_service.h"

void StubFemService::open_step(const std::string &path) {
  status_ = "Stub: would open " + path;
}

void StubFemService::generate_mesh() {
  status_ = "Stub: meshing is not wired to deal.II yet";
}

void StubFemService::run_solver() {
  status_ = "Stub: solver is not wired to deal.II yet";
}

std::string StubFemService::status() const { return status_; }
