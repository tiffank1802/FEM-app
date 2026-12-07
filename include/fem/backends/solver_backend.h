#pragma once

#include <fem/modules/module_catalog.h>
#include <fem/study/study.h>

#include <algorithm>
#include <string>
#include <vector>

namespace fem {

/// How a backend distributes a solve.
enum class ExecutionModel {
  serial,
  mpi,
  mpi_gpu,
};

/// Static, human-readable description of a solver backend.
struct BackendInfo {
  std::string id;
  std::string name;
  std::string engine;
  ExecutionModel execution = ExecutionModel::serial;
  std::vector<ModuleId> supported_modules;

  /// True when @p module is listed in @ref supported_modules.
  bool supports(ModuleId module) const {
    return std::find(supported_modules.begin(), supported_modules.end(), module) !=
           supported_modules.end();
  }
};

/// Interface implemented by every solver engine (deal.II, OpenFOAM, Kratos, ...).
///
/// A backend is registered once, then receives studies prepared by the
/// workbench. Implementations own their engine objects; this interface stays
/// free of engine headers so that the registry and its tests build without
/// them.
class SolverBackend {
public:
  virtual ~SolverBackend() = default;

  /// Static description, including the id used for registration.
  virtual const BackendInfo &info() const = 0;

  /// Validates and loads @p study. Called once before run().
  virtual void prepare(const Study &study) = 0;

  /// Executes the prepared study. Blocking.
  virtual void run() = 0;

  /// Requests cooperative cancellation of a running solve.
  virtual void cancel() = 0;

  /// Human-readable state, for example "idle", "running" or "failed".
  virtual std::string status() const = 0;
};

inline std::string to_string(ExecutionModel execution) {
  switch (execution) {
  case ExecutionModel::serial:
    return "serial";
  case ExecutionModel::mpi:
    return "mpi";
  case ExecutionModel::mpi_gpu:
    return "mpi_gpu";
  }
  return "unknown";
}

} // namespace fem
