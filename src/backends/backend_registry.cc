#include <fem/backends/backend_registry.h>

#include <fem/modules/module_catalog.h>

#include <stdexcept>
#include <utility>

namespace fem {

void BackendRegistry::register_backend(std::unique_ptr<SolverBackend> backend) {
  if (!backend) {
    throw std::invalid_argument("cannot register a null backend");
  }
  const std::string &id = backend->info().id;
  if (id.empty()) {
    throw std::invalid_argument("cannot register a backend with an empty id");
  }
  if (find_backend(id) != nullptr) {
    throw std::invalid_argument("backend '" + id + "' is already registered");
  }
  backends_.push_back(std::move(backend));
}

const SolverBackend *BackendRegistry::find_backend(const std::string &id) const {
  for (const auto &backend : backends_) {
    if (backend->info().id == id) {
      return backend.get();
    }
  }
  return nullptr;
}

SolverBackend *BackendRegistry::find_backend(const std::string &id) {
  for (const auto &backend : backends_) {
    if (backend->info().id == id) {
      return backend.get();
    }
  }
  return nullptr;
}

const SolverBackend &BackendRegistry::backend_for(ModuleId module) const {
  for (const auto &backend : backends_) {
    if (backend->info().supports(module)) {
      return *backend;
    }
  }
  throw std::runtime_error("no solver backend supports module '" + to_string(module) + "'");
}

SolverBackend &BackendRegistry::backend_for(ModuleId module) {
  for (const auto &backend : backends_) {
    if (backend->info().supports(module)) {
      return *backend;
    }
  }
  throw std::runtime_error("no solver backend supports module '" + to_string(module) + "'");
}

std::vector<const SolverBackend *> BackendRegistry::list_backends() const {
  std::vector<const SolverBackend *> backends;
  backends.reserve(backends_.size());
  for (const auto &backend : backends_) {
    backends.push_back(backend.get());
  }
  return backends;
}

} // namespace fem
