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

namespace {

/// The backend parameter of @p study, or nullptr when it does not request one.
const std::string *requested_backend(const Study &study) {
  const auto entry = study.solver_parameters.find("backend");
  return entry == study.solver_parameters.end() ? nullptr : &entry->second;
}

/// The registered ids, for an error message that tells the user what to pick.
std::string registered_ids(const std::vector<std::unique_ptr<SolverBackend>> &backends) {
  std::string ids;
  for (const auto &backend : backends) {
    if (!ids.empty()) {
      ids += ", ";
    }
    ids += backend->info().id;
  }
  return ids.empty() ? "none" : ids;
}

} // namespace

const SolverBackend &BackendRegistry::backend_for(const Study &study) const {
  const std::string *requested = requested_backend(study);
  if (requested == nullptr) {
    return backend_for(study.module);
  }
  const SolverBackend *backend = find_backend(*requested);
  if (backend == nullptr) {
    throw std::invalid_argument("unknown solver backend '" + *requested + "' for module '" +
                                to_string(study.module) + "'; registered backends: " +
                                registered_ids(backends_));
  }
  if (!backend->info().supports(study.module)) {
    throw std::invalid_argument("solver backend '" + *requested + "' does not support module '" +
                                to_string(study.module) + "'");
  }
  return *backend;
}

SolverBackend &BackendRegistry::backend_for(const Study &study) {
  // The registry is not actually const here; delegating keeps the selection
  // logic in one place.
  return const_cast<SolverBackend &>(std::as_const(*this).backend_for(study));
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
