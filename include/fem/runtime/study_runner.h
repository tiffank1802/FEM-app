#pragma once

#include <fem/backends/backend_registry.h>
#include <fem/study/study.h>

#include <string>

namespace fem {

/// Outcome of one study run.
struct StudyResult {
  std::string backend_id;
  std::string status;
};

/// Selects a backend for a study and runs it.
///
/// This is the glue between the workbench and the solver engines: the caller
/// validates a Study, the registry chooses the engine, and the runner prepares
/// and executes it.
class StudyRunner {
public:
  explicit StudyRunner(BackendRegistry &registry);

  /// Validates @p study, selects a backend and runs it.
  ///
  /// The selection honours the study's `backend` solver parameter (see
  /// BackendRegistry::backend_for(const Study &)); without it the module
  /// default is used. Throws std::invalid_argument for an invalid study, an
  /// unknown backend id or a backend that does not support the module, and
  /// std::runtime_error when no backend supports the module. Backend
  /// exceptions propagate.
  StudyResult run(const Study &study);

private:
  BackendRegistry &registry_;
};

} // namespace fem
