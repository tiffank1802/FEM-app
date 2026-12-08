#include "remote_fem_service.h"

namespace {

constexpr const char *kNotConfigured = "Remote solver not configured";

} // namespace

void RemoteFemService::open_step(const std::string &path) {
  status_ = std::string(kNotConfigured) + ": cannot open " + path;
}

void RemoteFemService::select_module(const std::string &module_id) {
  module_ = module_id;
  status_ = std::string(kNotConfigured) + ": selected module " + module_id;
}

void RemoteFemService::generate_mesh() {
  status_ = std::string(kNotConfigured) + ": no meshing backend (" + module_ + ")";
}

void RemoteFemService::run_solver() {
  status_ = std::string(kNotConfigured) + ": no solver backend (" + module_ + ")";
}

std::string RemoteFemService::status() const { return status_; }
