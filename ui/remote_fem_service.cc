#include "remote_fem_service.h"

#include <fem/io/json.h>
#include <fem/modules/module_catalog.h>
#include <fem/study/study.h>
#include <fem/study/study_json.h>

#include <cstdlib>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

#if defined(__EMSCRIPTEN__)
#include <emscripten.h>
#endif

namespace {

constexpr const char *kNotConfigured = "Remote solver not configured";
constexpr const char *kDefaultBaseUrl = "http://127.0.0.1:8080";

std::string configured_base_url() {
#if defined(__EMSCRIPTEN__)
  // The page can override the sidecar origin before the module starts:
  //   <script>window.femApiBaseUrl = "http://192.168.1.10:8080";</script>
  const char *from_page = emscripten_run_script_string(
      "(typeof window !== 'undefined' && window.femApiBaseUrl) || ''");
  if (from_page != nullptr && from_page[0] != '\0') {
    return from_page;
  }
#endif
  if (const char *from_env = std::getenv("FEM_API_BASE_URL");
      from_env != nullptr && from_env[0] != '\0') {
    return from_env;
  }
  return kDefaultBaseUrl;
}

#if defined(__EMSCRIPTEN__)
/// The fetch promise stores its outcome on Module; status() reads it back.
constexpr const char *kResponseScript = "Module.femRemoteResponse || ''";
constexpr const char *kReceivedScript = "Module.femRemoteReceived === true ? 1 : 0";

/// Formats the sidecar's result document for the status bar.
std::string remote_summary(const std::string &text) {
  try {
    const fem::detail::JsonValue document = fem::detail::JsonParser(text).parse_document();
    const auto string_field = [&document](const char *key) {
      const auto *member = fem::detail::find_member(document, key);
      return member != nullptr && member->type == fem::detail::JsonValue::Type::String
                 ? member->string_value
                 : std::string();
    };

    std::string summary = "Remote solver: ";
    const std::string result_status = string_field("status");
    summary += result_status.empty() ? "response received" : result_status;
    if (const std::string backend = string_field("backend"); !backend.empty()) {
      summary += " (" + backend + ")";
    }
    if (const auto *iterations = fem::detail::find_member(document, "iterations");
        iterations != nullptr &&
        iterations->type == fem::detail::JsonValue::Type::Number) {
      std::ostringstream count;
      count << iterations->number_value;
      summary += ", " + count.str() + " iterations";
    }
    if (const std::string error = string_field("error"); !error.empty()) {
      summary += ": " + error;
    }
    return summary;
  } catch (const std::exception &) {
    return "Remote solver: " + text;
  }
}
#endif

} // namespace

RemoteFemService::RemoteFemService(std::string base_url)
    : base_url_(base_url.empty() ? configured_base_url() : std::move(base_url)) {}

std::string RemoteFemService::default_base_url() { return kDefaultBaseUrl; }

std::string RemoteFemService::study_json(const std::string &module_id,
                                         const std::string &mesh_path) {
  fem::Study study;
  study.module = fem::module_id_from_string(module_id);
  study.mesh_path = mesh_path;
  study.materials["domain"] = "E=210000;nu=0.3";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["tolerance"] = "1e-10";
  return fem::to_json(study);
}

void RemoteFemService::set_base_url(std::string base_url) { base_url_ = std::move(base_url); }

std::string RemoteFemService::base_url() const { return base_url_; }

void RemoteFemService::reset_remote_state() {
  request_in_flight_ = false;
#if defined(__EMSCRIPTEN__)
  EM_ASM({
    Module.femRemoteResponse = '';
    Module.femRemoteReceived = false;
  });
#endif
}

void RemoteFemService::open_step(const std::string &path) {
  mesh_path_ = path;
  reset_remote_state();
#if defined(__EMSCRIPTEN__)
  status_ = "Geometry source: " + path;
#else
  status_ = std::string(kNotConfigured) + ": cannot open " + path;
#endif
}

void RemoteFemService::select_module(const std::string &module_id) {
  module_ = module_id;
  reset_remote_state();
#if defined(__EMSCRIPTEN__)
  status_ = "Module selected: " + module_id;
#else
  status_ = std::string(kNotConfigured) + ": selected module " + module_id;
#endif
}

void RemoteFemService::generate_mesh() {
  reset_remote_state();
#if defined(__EMSCRIPTEN__)
  status_ = "Meshing runs on the remote solver: open an existing .msh file";
#else
  status_ = std::string(kNotConfigured) + ": no meshing backend (" + module_ + ")";
#endif
}

void RemoteFemService::run_solver() {
#if defined(__EMSCRIPTEN__)
  reset_remote_state();
  if (mesh_path_.empty()) {
    status_ = "Open a mesh file first: there is no geometry to mesh";
    return;
  }

  std::string body;
  try {
    body = study_json(module_, mesh_path_);
  } catch (const std::exception &error) {
    status_ = std::string("Cannot build the study: ") + error.what();
    return;
  }

  const std::string url = base_url_ + "/api/studies";
  request_in_flight_ = true;
  status_ = "Remote solver: request sent to " + url;

  // The request is asynchronous: the promise writes its outcome to Module and
  // status() reads it back. The UI does not get an event when it arrives (the
  // job has already completed), so the next status read shows the result.
  EM_ASM(
      {
        var url = UTF8ToString($0);
        var body = UTF8ToString($1);
        Module.femRemoteResponse = '';
        Module.femRemoteReceived = false;
        fetch(url, {
          method: 'POST',
          headers: { 'Content-Type': 'application/json' },
          body: body
        }).then(function(response) {
          return response.text().then(function(text) {
            Module.femRemoteResponse =
                response.ok ? text : ('HTTP ' + response.status + ': ' + text);
            Module.femRemoteReceived = true;
          });
        }).catch(function(error) {
          Module.femRemoteResponse = 'fetch failed: ' + error;
          Module.femRemoteReceived = true;
        });
      },
      url.c_str(), body.c_str());
#else
  status_ = std::string(kNotConfigured) + ": no solver backend (" + module_ + ")";
#endif
}

std::string RemoteFemService::status() const {
#if defined(__EMSCRIPTEN__)
  if (emscripten_run_script_int(kReceivedScript) != 0) {
    const char *response = emscripten_run_script_string(kResponseScript);
    return remote_summary(response != nullptr ? response : "");
  }
  if (request_in_flight_) {
    return "Remote solver: waiting for the response";
  }
#endif
  return status_;
}
