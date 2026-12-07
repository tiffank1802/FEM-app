#pragma once

#include <string>

/// Backend contract between the Slint UI and the finite-element core.
///
/// The UI only knows this interface, so the same `.slint` code can drive a
/// deal.II service on desktop (`LocalFemService`) and an HTTP service in the
/// browser (`RemoteFemService`); see `docs/adr/0004-slint-ui.md`.
///
/// Calls are synchronous and must return quickly. The UI runs solver and mesh
/// calls on a JobRunner worker thread (ui/job_runner.h) and keeps other calls
/// off the service while that job is in flight, so an implementation is never
/// called concurrently. `status()` is read back on the UI thread from the
/// posted completion callback.
class FemService {
public:
  virtual ~FemService() = default;

  /// Load a STEP file as the current geometry.
  virtual void open_step(const std::string &path) = 0;

  /// Select the active simulation module (see fem/modules/module_catalog.h).
  virtual void select_module(const std::string &module_id) = 0;

  /// Mesh the current geometry with the configured target size.
  virtual void generate_mesh() = 0;

  /// Assemble and solve the current model.
  virtual void run_solver() = 0;

  /// Last outcome, suitable for the status bar.
  virtual std::string status() const = 0;
};
