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
#else
#include <httplib.h>

#include <chrono>
#endif

#if defined(__EMSCRIPTEN__)
// The fetch bridge. It stores the response on Module and then re-enters C++
// through the exported fem_remote_deliver(), which is handed the service
// instance as an opaque pointer. The C++ side parses the response and hands it
// to the submission callback; the UI handler for that callback only posts to
// the Slint event loop, so nothing here touches the window.
EM_JS(void, fem_fetch_study, (const char *url, const char *body, void *service), {
  var requestUrl = UTF8ToString(url);
  var requestBody = UTF8ToString(body);
  Module.femRemoteResponse = "";
  fetch(requestUrl, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: requestBody
  }).then(function(response) {
    return response.text().then(function(text) {
      Module.femRemoteResponse = text;
      Module["_fem_remote_deliver"](service, response.status);
    });
  }).catch(function(error) {
    Module.femRemoteResponse = "fetch failed: " + error;
    Module["_fem_remote_deliver"](service, 0);
  });
});

extern "C" {
// The fetch promise calls this by name; EMSCRIPTEN_KEEPALIVE exports it to
// JavaScript as Module["_fem_remote_deliver"].
EMSCRIPTEN_KEEPALIVE
void fem_remote_deliver(void *service, int http_status) {
  if (service != nullptr) {
    static_cast<RemoteFemService *>(service)->complete_web_request(http_status);
  }
}
}
#endif

namespace {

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

std::string normalize_base_url(std::string url) {
  while (!url.empty() && url.back() == '/') {
    url.pop_back();
  }
  return url;
}

/// The study the workbench's own fields produce: the document is the
/// workbench schema, so the sidecar accepts it unchanged.
fem::Study default_study(const std::string &module_id, const std::string &mesh_path) {
  fem::Study study;
  study.module = fem::module_id_from_string(module_id);
  study.mesh_path = mesh_path;
  study.materials["domain"] = "E=210000;nu=0.3";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["tolerance"] = "1e-10";
  return study;
}

std::string summarize(const StudySubmission &submission) {
  std::string summary = "Remote solver: ";
  if (submission.state == "pending") {
    summary += "request queued";
  } else if (submission.state == "running") {
    summary += "waiting for the response";
  } else {
    summary += submission.state.empty() ? "no response" : submission.state;
  }
  if (!submission.backend.empty()) {
    summary += " (" + submission.backend + ")";
  }
  if (submission.has_iterations) {
    summary += ", " + std::to_string(submission.iterations) + " iterations";
  }
  if (!submission.error.empty()) {
    summary += ": " + submission.error;
  }
  return summary;
}

/// Parses a sidecar response into the transport-independent update.
///
/// A 200 body is a result document (`status` done/failed); an error status
/// carries `{"error": ...}` and is reported as failed with the HTTP code.
StudySubmission parse_response(int http_status, const std::string &body) {
  StudySubmission result;
  result.http_status = http_status;

  fem::detail::JsonValue document;
  bool parsed = false;
  try {
    document = fem::detail::JsonParser(body).parse_document();
    parsed = true;
  } catch (const std::exception &) {
    // Keep parsed == false: the raw body is reported below.
  }

  const auto string_field = [&document, parsed](const char *key) {
    if (!parsed) {
      return std::string();
    }
    const auto *member = fem::detail::find_member(document, key);
    return member != nullptr && member->type == fem::detail::JsonValue::Type::String
               ? member->string_value
               : std::string();
  };

  result.study_id = string_field("id");
  result.backend = string_field("backend");
  result.error = string_field("error");

  if (parsed) {
    if (const auto *iterations = fem::detail::find_member(document, "iterations");
        iterations != nullptr &&
        iterations->type == fem::detail::JsonValue::Type::Number) {
      result.has_iterations = true;
      result.iterations = static_cast<unsigned int>(iterations->number_value);
    }
    if (const auto *outputs = fem::detail::find_member(document, "outputs");
        outputs != nullptr && outputs->type == fem::detail::JsonValue::Type::Array) {
      for (const auto &output : outputs->array) {
        if (output.type == fem::detail::JsonValue::Type::String) {
          result.outputs.push_back(output.string_value);
        }
      }
    }
  }

  if (http_status == 200) {
    const std::string sidecar_status = string_field("status");
    result.state = sidecar_status.empty() ? "done" : sidecar_status;
    if (!parsed) {
      result.state = "failed";
      result.error = "malformed sidecar response: " + body;
    }
  } else {
    result.state = "failed";
    if (result.error.empty()) {
      result.error = http_status == 0
                         ? "the sidecar did not answer"
                         : "HTTP " + std::to_string(http_status) + ": " + body;
    }
  }
  return result;
}

} // namespace

RemoteFemService::RemoteFemService(std::string base_url)
    : base_url_(normalize_base_url(base_url.empty() ? configured_base_url()
                                                    : std::move(base_url))) {}

std::string RemoteFemService::default_base_url() { return kDefaultBaseUrl; }

std::string RemoteFemService::study_json(const std::string &module_id,
                                         const std::string &mesh_path) {
  return fem::to_json(default_study(module_id, mesh_path));
}

void RemoteFemService::set_base_url(std::string base_url) {
  base_url_ = normalize_base_url(std::move(base_url));
}

std::string RemoteFemService::base_url() const { return base_url_; }

const StudySubmission &RemoteFemService::last_submission() const { return last_submission_; }

void RemoteFemService::reset_remote_state() {
  request_in_flight_ = false;
#if defined(__EMSCRIPTEN__)
  EM_ASM({ Module.femRemoteResponse = ""; });
#endif
}

void RemoteFemService::deliver(StudySubmission update) {
  last_submission_ = update;
  status_ = summarize(update);

  const bool finished = update.state == "done" || update.state == "failed";
  StudySubmissionCallback callback = pending_callback_;
  if (finished) {
    pending_callback_ = nullptr;
    request_in_flight_ = false;
  }
  if (callback) {
    callback(update);
  }
}

void RemoteFemService::submit_study(const fem::Study &study,
                                    StudySubmissionCallback on_progress) {
  pending_callback_ = std::move(on_progress);

  // Reject locally what the sidecar reader would reject anyway: no request is
  // sent for a study that is missing its mesh or materials.
  std::ostringstream validation;
  if (!study.validate(validation)) {
    StudySubmission invalid;
    invalid.state = "failed";
    invalid.error = "invalid study: " + validation.str();
    deliver(std::move(invalid));
    return;
  }

  reset_remote_state();
  request_in_flight_ = true;

  StudySubmission running;
  running.state = "running";
  deliver(running);

  // `?wait=1` keeps the request blocking: the sidecar answers with the
  // finished result document instead of a queued job to poll.
  const std::string body = fem::to_json(study);
  const std::string url = base_url_ + "/api/studies?wait=1";
#if defined(__EMSCRIPTEN__)
  // Asynchronous: the promise calls fem_remote_deliver() later.
  fem_fetch_study(url.c_str(), body.c_str(), this);
#else
  httplib::Client client(base_url_);
  client.set_connection_timeout(std::chrono::seconds(2));
  client.set_read_timeout(std::chrono::seconds(300));
  const httplib::Result response = client.Post("/api/studies?wait=1", body, "application/json");
  if (!response) {
    StudySubmission failed;
    failed.state = "failed";
    failed.error = "cannot reach " + base_url_ + ": " + httplib::to_string(response.error());
    deliver(std::move(failed));
    return;
  }
  deliver(parse_response(response->status, response->body));
#endif
}

#if !defined(__EMSCRIPTEN__)
StudySubmission RemoteFemService::fetch_result(const std::string &id) {
  httplib::Client client(base_url_);
  client.set_connection_timeout(std::chrono::seconds(2));
  client.set_read_timeout(std::chrono::seconds(300));
  const httplib::Result response = client.Get("/api/studies/" + id);
  if (!response) {
    StudySubmission failed;
    failed.study_id = id;
    failed.state = "failed";
    failed.error = "cannot reach " + base_url_ + ": " + httplib::to_string(response.error());
    return failed;
  }
  StudySubmission result = parse_response(response->status, response->body);
  if (result.study_id.empty()) {
    result.study_id = id;
  }
  return result;
}
#endif

#if defined(__EMSCRIPTEN__)
void RemoteFemService::complete_web_request(int http_status) {
  if (!request_in_flight_) {
    return; // stale response of a request the UI already reset
  }
  const char *response = emscripten_run_script_string("Module.femRemoteResponse || ''");
  deliver(parse_response(http_status, response != nullptr ? response : ""));
}
#endif

void RemoteFemService::open_step(const std::string &path) {
  mesh_path_ = path;
  reset_remote_state();
  status_ = "Geometry source: " + path;
}

void RemoteFemService::select_module(const std::string &module_id) {
  module_ = module_id;
  reset_remote_state();
  status_ = "Module selected: " + module_id;
}

void RemoteFemService::generate_mesh() {
  reset_remote_state();
  status_ = "Meshing runs on the remote solver: open an existing .msh file";
}

void RemoteFemService::run_solver() {
  if (mesh_path_.empty()) {
    status_ = "Open a mesh file first: there is no geometry to mesh";
    return;
  }
  fem::Study study;
  try {
    study = default_study(module_, mesh_path_);
  } catch (const std::exception &error) {
    status_ = std::string("Cannot build the study: ") + error.what();
    return;
  }
  submit_study(study, {});
}

std::string RemoteFemService::status() const { return status_; }
