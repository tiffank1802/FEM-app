#pragma once

#include <fem/study/study.h>

#include <functional>
#include <string>
#include <vector>

/// One progress update of a study submission (see FemService::submit_study).
///
/// `state` walks "pending" (the UI queued the request) -> "running" (the
/// backend handed it to the transport) -> "done" or "failed". The UI shows it
/// in the status bar and in the Results details panel.
struct StudySubmission {
  std::string state;
  /// POST: the id the sidecar stored the result under; GET: the requested id.
  std::string study_id;
  std::string backend;
  bool has_iterations = false;
  unsigned int iterations = 0;
  std::vector<std::string> outputs;
  std::string error;
  /// HTTP status of the response; 0 when the request never completed.
  int http_status = 0;
};

/// Receives each StudySubmission update.
///
/// The callback runs wherever the transport completed the request: the
/// caller's thread for a synchronous backend, the fetch callback in the web
/// build. It must not touch the UI directly: post the update with
/// `slint::invoke_from_event_loop` (see ui/main.cc).
using StudySubmissionCallback = std::function<void(const StudySubmission &)>;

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

  /// Hand a complete study to the backend and report its progress.
  ///
  /// The default implementation reports that the backend cannot submit
  /// studies: only backends with a transport (RemoteFemService) override it.
  /// `on_progress` may be empty when the caller only wants `status()`.
  virtual void submit_study(const fem::Study &study, StudySubmissionCallback on_progress);

  /// Last outcome, suitable for the status bar.
  virtual std::string status() const = 0;
};

inline void FemService::submit_study(const fem::Study &, StudySubmissionCallback on_progress) {
  if (!on_progress) {
    return;
  }
  StudySubmission update;
  update.state = "failed";
  update.error = "the active backend cannot submit studies";
  on_progress(update);
}
