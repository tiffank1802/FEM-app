#pragma once

#include <fem/backends/solver_backend.h>

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace fem {

/// Owns the solver backends and maps modules to the engine that runs them.
class BackendRegistry {
public:
  /// Takes ownership of @p backend.
  /// Throws std::invalid_argument when the backend is null, or when its id is
  /// empty or already registered.
  void register_backend(std::unique_ptr<SolverBackend> backend);

  /// Returns the backend registered under @p id, or nullptr when absent.
  const SolverBackend *find_backend(const std::string &id) const;

  /// Non-const overload for callers that prepare and run the backend.
  SolverBackend *find_backend(const std::string &id);

  /// Returns the first registered backend that supports @p module.
  /// Throws std::runtime_error when no backend supports it.
  const SolverBackend &backend_for(ModuleId module) const;

  /// Non-const overload for callers that prepare and run the backend.
  SolverBackend &backend_for(ModuleId module);

  /// Returns the backend @p study selects.
  ///
  /// A `backend` solver parameter selects a backend by id, which is how a
  /// study picks one of several backends that support its module (for
  /// example the serial or the MPI-parallel elasticity solver). Without the
  /// parameter the module default is used, i.e. backend_for(study.module).
  ///
  /// Throws std::invalid_argument when the requested id is unknown or the
  /// backend does not support the study's module, and std::runtime_error
  /// when no backend supports the module.
  const SolverBackend &backend_for(const Study &study) const;

  /// Non-const overload for callers that prepare and run the backend.
  SolverBackend &backend_for(const Study &study);

  /// Registered backends, in registration order.
  std::vector<const SolverBackend *> list_backends() const;

  /// Number of registered backends.
  std::size_t size() const noexcept { return backends_.size(); }

private:
  std::vector<std::unique_ptr<SolverBackend>> backends_;
};

} // namespace fem
