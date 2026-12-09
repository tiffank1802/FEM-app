#pragma once

#include "fem_service.h"

#include <string>

/// Web backend: forwards solve requests to a fem_sidecar over HTTP.
///
/// The browser cannot run the deal.II solver, so the web build posts the study
/// document to the sidecar's JSON API (see `docs/solidcraft-integration.md`).
/// The HTTP call is implemented only in the WASM build through Emscripten's
/// JavaScript bridge; a native build keeps the stub messages, which is what the
/// service contract test runs against.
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

  void open_step(const std::string &path) override;
  void select_module(const std::string &module_id) override;
  void generate_mesh() override;
  void run_solver() override;
  std::string status() const override;

private:
  void reset_remote_state();

  std::string status_ = "Remote solver not configured";
  std::string module_ = "static_structural";
  std::string mesh_path_;
  std::string base_url_;
  bool request_in_flight_ = false;
};
