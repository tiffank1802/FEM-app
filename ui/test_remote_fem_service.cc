// Contract test of RemoteFemService: the study document it posts is the
// workbench schema, and its HTTP transport (cpp-httplib on native) is driven
// against a fake sidecar that answers like `fem_sidecar --http`.
//
// Covers the success path, a 400 for a study the server rejects, a 404 for an
// unknown result id, a locally rejected study (no request) and an unreachable
// server. The web fetch path is compiled only under Emscripten and is not
// exercised here.

#include <remote_fem_service.h>

#include <fem/modules/module_catalog.h>
#include <fem/study/study.h>
#include <fem/study/study_json.h>

#include <httplib.h>

#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

int failures = 0;

void check(bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

bool contains(const std::string &haystack, const std::string &needle) {
  return haystack.find(needle) != std::string::npos;
}

std::string json_escape(const std::string &value) {
  std::string escaped;
  for (const char c : value) {
    switch (c) {
    case '"':
      escaped += "\\\"";
      break;
    case '\\':
      escaped += "\\\\";
      break;
    case '\n':
      escaped += "\\n";
      break;
    default:
      escaped += c;
      break;
    }
  }
  return escaped;
}

fem::Study valid_study() {
  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = "fixtures/3d/plate_from_step.msh";
  study.materials["domain"] = "E=210000;nu=0.3";
  study.solver_parameters["degree"] = "1";
  return study;
}

/// Stand-in for the sidecar HTTP API: the same three routes, no solver.
class FakeSidecar {
public:
  FakeSidecar() {
    server_.Post("/api/studies", [this](const httplib::Request &request,
                                       httplib::Response &response) {
      try {
        std::istringstream input(request.body);
        const fem::Study study = fem::study_from_json(input);
        if (study.module == fem::ModuleId::modal) {
          response.status = 400;
          response.set_content(
              R"({"error": "module not supported by the fake sidecar"})",
              "application/json");
          return;
        }
        std::string id;
        std::string document;
        {
          std::lock_guard lock(mutex_);
          id = std::to_string(next_id_++);
          document = "{\"id\": \"" + id +
                     "\", \"backend\": \"fake-elasticity\", \"status\": \"done\", "
                     "\"iterations\": 7, \"outputs\": [\"/tmp/fake-" + id + ".vtu\"]}";
          results_[id] = document;
        }
        response.set_content(document, "application/json");
      } catch (const std::exception &error) {
        response.status = 400;
        response.set_content("{\"error\": \"" + json_escape(error.what()) + "\"}",
                             "application/json");
      }
    });
    server_.Get(R"(/api/studies/([A-Za-z0-9_-]+))",
                [this](const httplib::Request &request, httplib::Response &response) {
                  std::string document;
                  {
                    std::lock_guard lock(mutex_);
                    const auto found = results_.find(std::string(request.matches[1]));
                    if (found != results_.end()) {
                      document = found->second;
                    }
                  }
                  if (document.empty()) {
                    response.status = 404;
                    response.set_content(R"({"error": "unknown study id"})",
                                         "application/json");
                    return;
                  }
                  response.set_content(document, "application/json");
                });
    port_ = server_.bind_to_any_port("127.0.0.1");
    if (port_ <= 0) {
      throw std::runtime_error("cannot bind the fake sidecar");
    }
    thread_ = std::thread([this] { server_.listen_after_bind(); });
    server_.wait_until_ready();
  }

  ~FakeSidecar() {
    server_.stop();
    if (thread_.joinable()) {
      thread_.join();
    }
  }

  FakeSidecar(const FakeSidecar &) = delete;
  FakeSidecar &operator=(const FakeSidecar &) = delete;

  std::string base_url() const { return "http://127.0.0.1:" + std::to_string(port_); }

private:
  httplib::Server server_;
  std::thread thread_;
  std::mutex mutex_;
  std::map<std::string, std::string> results_;
  unsigned long next_id_ = 1;
  int port_ = 0;
};

// The document the web backend would POST must be accepted by the sidecar's
// reader unchanged: it is the same fem::Study schema.
void study_document_contract() {
  const std::string document =
      RemoteFemService::study_json("static_structural", "fixtures/3d/plate_from_step.msh");
  std::istringstream input(document);
  const fem::Study study = fem::study_from_json(input);
  check(study.module == fem::ModuleId::static_structural, "the study document keeps the module");
  check(study.mesh_path == "fixtures/3d/plate_from_step.msh",
        "the study document keeps the mesh path");
  check(study.materials.at("domain") == "E=210000;nu=0.3",
        "the study document carries the default material");
  check(!study.solver_parameters.empty(), "the study document carries solver parameters");

  bool rejected = false;
  try {
    (void)RemoteFemService::study_json("not-a-module", "mesh.msh");
  } catch (const std::invalid_argument &) {
    rejected = true;
  }
  check(rejected, "an unknown module id is rejected instead of being posted");
}

void base_url_configuration() {
  RemoteFemService configured("http://example.test:9000/");
  check(configured.base_url() == "http://example.test:9000",
        "the constructor stores the base URL without a trailing slash");
  configured.set_base_url("http://other.test:1234");
  check(configured.base_url() == "http://other.test:1234", "set_base_url replaces it");
  check(!RemoteFemService::default_base_url().empty(), "a default base URL exists");
}

// Without a request the service keeps its local messages.
void local_messages() {
  RemoteFemService service;
  check(contains(service.status(), "no request sent"),
        "initial status says no request was sent");

  service.run_solver();
  check(contains(service.status(), "mesh file"), "run_solver needs a mesh first");

  service.open_step("fixtures/cad/plate.step");
  check(contains(service.status(), "fixtures/cad/plate.step"), "open_step reports the path");

  service.select_module("thermal");
  check(contains(service.status(), "thermal"), "select_module reports the module id");

  service.generate_mesh();
  check(contains(service.status(), "remote solver"),
        "generate_mesh points at the remote solver");
}

void submission_success(FakeSidecar &sidecar) {
  RemoteFemService service(sidecar.base_url());
  std::vector<StudySubmission> updates;
  service.submit_study(valid_study(), [&](const StudySubmission &update) {
    updates.push_back(update);
  });

  check(!updates.empty(), "a submission reports progress");
  if (updates.empty()) {
    return;
  }
  check(updates.front().state == "running", "the first update is running");
  const StudySubmission &last = updates.back();
  check(last.state == "done", "a valid study finishes done");
  check(last.http_status == 200, "the response is 200");
  check(last.study_id == "1", "the result keeps the sidecar id");
  check(last.backend == "fake-elasticity", "the backend is reported");
  check(last.has_iterations && last.iterations == 7, "the iterations are reported");
  check(last.outputs.size() == 1 && last.outputs.front() == "/tmp/fake-1.vtu",
        "the output files are reported");
  check(service.last_submission().state == "done", "the service keeps the last update");
  check(contains(service.status(), "fake-elasticity"),
        "the status summarises the backend");
}

void submission_rejected_by_server(FakeSidecar &sidecar) {
  RemoteFemService service(sidecar.base_url());
  fem::Study study = valid_study();
  study.module = fem::ModuleId::modal; // the fake sidecar rejects this module

  std::vector<StudySubmission> updates;
  service.submit_study(study, [&](const StudySubmission &update) {
    updates.push_back(update);
  });

  check(!updates.empty(), "a rejected study still reports");
  if (updates.empty()) {
    return;
  }
  check(updates.back().state == "failed", "a 400 is reported as failed");
  check(updates.back().http_status == 400, "the HTTP status is kept");
  check(contains(updates.back().error, "not supported"),
        "the server error message is reported");
}

// An invalid study is stopped by the client: no request, no HTTP status.
void submission_rejected_locally() {
  RemoteFemService service("http://127.0.0.1:1"); // nothing listens there
  fem::Study study = valid_study();
  study.materials.clear(); // fails Study::validate()

  std::vector<StudySubmission> updates;
  service.submit_study(study, [&](const StudySubmission &update) {
    updates.push_back(update);
  });

  check(updates.size() == 1, "an invalid study reports exactly once");
  if (updates.empty()) {
    return;
  }
  check(updates.back().state == "failed", "an invalid study fails");
  check(updates.back().http_status == 0, "no request was made");
  check(contains(updates.back().error, "invalid study"), "the reason is reported");
}

void result_lookup(FakeSidecar &sidecar) {
  RemoteFemService service(sidecar.base_url());

  std::string id;
  service.submit_study(valid_study(), [&](const StudySubmission &update) {
    if (update.state == "done") {
      id = update.study_id;
    }
  });
  check(!id.empty(), "the submitted study has an id");

  if (!id.empty()) {
    const StudySubmission stored = service.fetch_result(id);
    check(stored.http_status == 200, "a stored result is 200");
    check(stored.backend == "fake-elasticity", "the stored result is parsed");
  }

  const StudySubmission missing = service.fetch_result("does-not-exist");
  check(missing.http_status == 404, "an unknown id is 404");
  check(missing.state == "failed", "an unknown id is failed");
  check(contains(missing.error, "unknown study id"), "the 404 error is reported");
}

void unreachable_sidecar() {
  RemoteFemService service("http://127.0.0.1:1"); // nothing listens there
  std::vector<StudySubmission> updates;
  service.submit_study(valid_study(), [&](const StudySubmission &update) {
    updates.push_back(update);
  });

  check(!updates.empty() && updates.back().state == "failed",
        "an unreachable sidecar fails");
  if (updates.empty()) {
    return;
  }
  check(updates.back().http_status == 0, "no HTTP status without a response");
  check(contains(updates.back().error, "cannot reach"),
        "the transport error is reported");
}

// Destroying through the abstract interface must be safe.
void destroy_through_base() {
  FemService *service = new RemoteFemService();
  delete service;
}

} // namespace

int main() {
  try {
    FakeSidecar sidecar;
    submission_success(sidecar);
    submission_rejected_by_server(sidecar);
    result_lookup(sidecar);
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    ++failures;
  }

  submission_rejected_locally();
  unreachable_sidecar();
  local_messages();
  study_document_contract();
  base_url_configuration();
  destroy_through_base();

  return failures == 0 ? 0 : 1;
}
