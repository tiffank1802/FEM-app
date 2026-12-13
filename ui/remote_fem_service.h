#pragma once

#include "fem_service.h"

#include <fem/study/study.h>

#include <string>

#if defined(__EMSCRIPTEN__)
extern "C" {
/// Called from the fetch promise with the service instance as an opaque
/// pointer; exported to JavaScript by EMSCRIPTEN_KEEPALIVE.
void fem_remote_deliver(void *service, int http_status);
}
#endif

/// Web backend: forwards solve requests to a fem_sidecar over HTTP.
///
/// The browser cannot run the deal.II solver, so the web build posts the study
/// document to the sidecar's JSON API (see `docs/solidcraft-integration.md`).
///
/// Transport:
/// - WASM build: an asynchronous `fetch` through Emscripten's JavaScript
///   bridge. `submit_study()` returns immediately; the fetch callback re-enters
///   C++ and delivers the parsed result to the submission callback. That
///   callback runs outside the Slint event loop, so the UI handler must only
///   post the update with `slint::invoke_from_event_loop`.
/// - native build: the same API through the vendored cpp-httplib client, so
///   the service can be tested against a real or fake sidecar without a
///   browser. The callback then runs on the calling thread.
class RemoteFemService final : public FemService {
public:
  /// Base URL assumed when nothing else is configured.
  static std::string default_base_url();

  /// @p base_url is the sidecar origin, e.g. "http://127.0.0.1:8080". An empty
  /// value resolves `window.femApiBaseUrl` (web), then the `FEM_API_BASE_URL`
  /// environment variable, then default_base_url().
  explicit RemoteFemService(std::string base_url = {});

  /// The exact study document run_solver() POSTs to /api/studies.
  ///
  /// Exposed for tests: it is the workbench schema, so the sidecar accepts it
  /// unchanged. Throws std::invalid_argument for an unknown module id.
  static std::string study_json(const std::string &module_id, const std::string &mesh_path);

  void set_base_url(std::string base_url);
  std::string base_url() const;

  /// POSTs @p study to /api/studies?wait=1 (the blocking form: the sidecar
  /// answers with the finished result document, not a queued job).
  ///
  /// Reports "running" once the request is handed to the transport, then the
  /// parsed response as "done" or "failed". A study rejected by validate() is
  /// reported as "failed" without a request. Native builds return after the
  /// sidecar answered; the web build returns while the fetch is in flight.
  void submit_study(const fem::Study &study, StudySubmissionCallback on_progress) override;

#if !defined(__EMSCRIPTEN__)
  /// GETs /api/studies/@p id (native transport only).
  ///
  /// An unknown id is reported as http_status 404 with state "failed"; the
  /// web build submits studies without polling their stored results.
  StudySubmission fetch_result(const std::string &id);
#endif

  /// The last submission update (state, backend, iterations, outputs, error).
  const StudySubmission &last_submission() const;

  void open_step(const std::string &path) override;
  void select_module(const std::string &module_id) override;
  void generate_mesh() override;
  void run_solver() override;
  std::string status() const override;

private:
  /// Publishes one update to `pending_callback_` and keeps status() in sync.
  void deliver(StudySubmission update);
  void reset_remote_state();

#if defined(__EMSCRIPTEN__)
  /// Reads the response text stored by the JS side and delivers it.
  /// Called by fem_remote_deliver() from the fetch promise.
  void complete_web_request(int http_status);
  friend void fem_remote_deliver(void *service, int http_status);
#endif

  StudySubmissionCallback pending_callback_;
  StudySubmission last_submission_;
  std::string status_ = "Remote solver: no request sent";
  std::string module_ = "static_structural";
  std::string mesh_path_;
  std::string base_url_;
  bool request_in_flight_ = false;
};
