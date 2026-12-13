// Native end-to-end test of the fem_sidecar HTTP API: the real binary is
// started on an ephemeral port (`--http 0`), driven with the vendored
// cpp-httplib client, and stopped with SIGTERM. Covers the health probe, the
// backend listing, an asynchronous study POST (202) polled until done, the
// blocking `?wait=1` form, the study list, an output download, and the
// 400/404/409 paths.

#include <fem/io/json.h>

#include <httplib.h>

#include <poll.h>
#include <signal.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace fs = std::filesystem;

namespace {

int failures = 0;

void check(bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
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

fem::detail::JsonValue parse_json(const std::string &text) {
  return fem::detail::JsonParser(text).parse_document();
}

std::string string_member(const fem::detail::JsonValue &object, const char *key) {
  const auto *member = fem::detail::find_member(object, key);
  if (member == nullptr || member->type != fem::detail::JsonValue::Type::String) {
    return {};
  }
  return member->string_value;
}

/// The string entries of an array member (missing or non-array: empty).
std::vector<std::string> string_array_member(const fem::detail::JsonValue &object,
                                             const char *key) {
  std::vector<std::string> values;
  const auto *member = fem::detail::find_member(object, key);
  if (member == nullptr || member->type != fem::detail::JsonValue::Type::Array) {
    return values;
  }
  for (const auto &entry : member->array) {
    if (entry.type == fem::detail::JsonValue::Type::String) {
      values.push_back(entry.string_value);
    }
  }
  return values;
}

/// Polls GET /api/studies/<id> until the status is done or failed.
///
/// Returns the final response; a null result means the sidecar never
/// finished the study within the timeout. Records the statuses seen so the
/// caller can check the queued/running transitions.
httplib::Result wait_for_study(httplib::Client &client, const std::string &id,
                               std::vector<std::string> &statuses_seen) {
  const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(300);
  while (std::chrono::steady_clock::now() < deadline) {
    auto response = client.Get("/api/studies/" + id);
    if (!response || response->status != 200) {
      return response;
    }
    const std::string status = string_member(parse_json(response->body), "status");
    if (statuses_seen.empty() || statuses_seen.back() != status) {
      statuses_seen.push_back(status);
    }
    if (status == "done" || status == "failed") {
      return response;
    }
    std::this_thread::sleep_for(std::chrono::milliseconds(50));
  }
  return httplib::Result(nullptr, httplib::Error::Read);
}

std::string read_file(const fs::path &path) {
  std::ifstream file(path, std::ios::binary);
  std::ostringstream content;
  content << file.rdbuf();
  return content.str();
}

/// Owns the fem_sidecar child process and the read end of its stdout.
class SidecarProcess {
public:
  SidecarProcess() = default;
  SidecarProcess(const SidecarProcess &) = delete;
  SidecarProcess &operator=(const SidecarProcess &) = delete;
  ~SidecarProcess() { stop(); }

  void start(const std::vector<std::string> &arguments) {
    int fds[2];
    if (pipe(fds) != 0) {
      throw std::runtime_error("pipe() failed");
    }
    const pid_t pid = fork();
    if (pid < 0) {
      close(fds[0]);
      close(fds[1]);
      throw std::runtime_error("fork() failed");
    }
    if (pid == 0) {
      dup2(fds[1], STDOUT_FILENO);
      close(fds[0]);
      close(fds[1]);
      std::vector<char *> argv;
      argv.push_back(const_cast<char *>(SIDECAR_BIN));
      for (const std::string &argument : arguments) {
        argv.push_back(const_cast<char *>(argument.c_str()));
      }
      argv.push_back(nullptr);
      execv(SIDECAR_BIN, argv.data());
      std::perror("execv fem_sidecar");
      _exit(127);
    }
    close(fds[1]);
    pid_ = pid;
    output_fd_ = fds[0];
  }

  /// Reads the sidecar banner until it prints the bound port.
  int wait_for_port() {
    const std::string marker = "listening on http://127.0.0.1:";
    for (int line = 0; line < 32; ++line) {
      const std::string text = read_line(std::chrono::seconds(60));
      if (text.rfind(marker, 0) == 0) {
        return std::stoi(text.substr(marker.size()));
      }
    }
    throw std::runtime_error("the sidecar did not report its listening port");
  }

  void stop() {
    if (pid_ > 0) {
      kill(pid_, SIGTERM);
      int status = 0;
      const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
      while (std::chrono::steady_clock::now() < deadline) {
        if (waitpid(pid_, &status, WNOHANG) == pid_) {
          pid_ = -1;
          break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
      }
      if (pid_ > 0) {
        kill(pid_, SIGKILL);
        waitpid(pid_, &status, 0);
        pid_ = -1;
      }
    }
    if (output_fd_ >= 0) {
      close(output_fd_);
      output_fd_ = -1;
    }
  }

private:
  std::string read_line(std::chrono::milliseconds timeout) {
    const auto deadline = std::chrono::steady_clock::now() + timeout;
    std::string line;
    while (true) {
      const auto now = std::chrono::steady_clock::now();
      if (now >= deadline) {
        throw std::runtime_error("timed out waiting for the sidecar output");
      }
      const auto remaining = std::chrono::duration_cast<std::chrono::milliseconds>(deadline - now);
      pollfd entry{output_fd_, POLLIN, 0};
      const int ready = poll(&entry, 1, static_cast<int>(remaining.count()));
      if (ready < 0) {
        throw std::runtime_error("poll() failed");
      }
      if (ready == 0) {
        continue;
      }
      char c = 0;
      const ssize_t read_count = read(output_fd_, &c, 1);
      if (read_count == 0) {
        throw std::runtime_error("the sidecar exited before reporting its port");
      }
      if (read_count < 0) {
        throw std::runtime_error("read() failed");
      }
      if (c == '\n') {
        return line;
      }
      line += c;
    }
  }

  pid_t pid_ = -1;
  int output_fd_ = -1;
};

} // namespace

int main() {
  const fs::path work =
      fs::temp_directory_path() /
      ("fem_sidecar_http_test_" +
       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  fs::remove_all(work);
  fs::create_directories(work);

  SidecarProcess sidecar;
  try {
    sidecar.start({"--http", "0", "--output", work.string()});
    const int port = sidecar.wait_for_port();

    httplib::Client client("127.0.0.1", port);
    client.set_connection_timeout(std::chrono::seconds(2));
    client.set_read_timeout(std::chrono::seconds(300));

    bool healthy = false;
    for (int attempt = 0; attempt < 100 && !healthy; ++attempt) {
      if (const auto response = client.Get("/api/health"); response && response->status == 200) {
        healthy = true;
      } else {
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
      }
    }
    check(healthy, "GET /api/health answers");
    if (healthy) {
      const auto health = client.Get("/api/health");
      check(string_member(parse_json(health->body), "status") == "ok", "health reports status ok");
      check(health->get_header_value("Access-Control-Allow-Origin") == "*",
            "responses carry the CORS header");
    }

    const auto preflight = client.Options("/api/studies");
    check(preflight != nullptr && preflight->status == 204,
          "the CORS preflight is answered with 204");

    // The backend listing feeds the solver dropdown of the UI: every entry
    // names its id and modules, and the elasticity default is present.
    const auto backends = client.Get("/api/backends");
    check(backends != nullptr && backends->status == 200, "GET /api/backends returns 200");
    if (backends && backends->status == 200) {
      const auto document = parse_json(backends->body);
      const auto *list = fem::detail::find_member(document, "backends");
      check(list != nullptr && list->type == fem::detail::JsonValue::Type::Array &&
                !list->array.empty(),
            "the backend listing is a non-empty array");
      bool elasticity_listed = false;
      bool entries_complete = true;
      if (list != nullptr && list->type == fem::detail::JsonValue::Type::Array) {
        for (const auto &entry : list->array) {
          const std::string entry_id = string_member(entry, "id");
          const auto modules = string_array_member(entry, "modules");
          if (entry_id.empty() || modules.empty() || string_member(entry, "description").empty()) {
            entries_complete = false;
          }
          if (entry_id == "dealii-elasticity" &&
              std::find(modules.begin(), modules.end(), "static_structural") != modules.end()) {
            elasticity_listed = true;
          }
        }
      }
      check(entries_complete, "every backend entry has an id, modules and a description");
      check(elasticity_listed, "dealii-elasticity is listed with static_structural");
    }

    const auto empty_list = client.Get("/api/studies");
    check(empty_list != nullptr && empty_list->status == 200, "GET /api/studies returns 200");
    if (empty_list && empty_list->status == 200) {
      const auto document = parse_json(empty_list->body);
      const auto *list = fem::detail::find_member(document, "studies");
      check(list != nullptr && list->type == fem::detail::JsonValue::Type::Array &&
                list->array.empty(),
            "the study list starts empty");
    }

    const fs::path fixture_mesh = fs::path(FIXTURE_DIR) / "3d/plate_from_step.msh";
    const std::string study_json =
        std::string("{\n") + "  \"module\": \"static_structural\",\n" + "  \"mesh_path\": \"" +
        json_escape(fixture_mesh.string()) + "\",\n" +
        "  \"materials\": {\"domain\": \"E=210000;nu=0.3\"},\n" +
        "  \"boundary_conditions\": {\"boundary_1\": \"fixed\", \"boundary_2\": "
        "\"traction=100\"},\n" +
        "  \"solver_parameters\": {\"degree\": \"1\"}\n" + "}\n";

    // Asynchronous submission: the job is accepted at once and polled.
    const auto posted = client.Post("/api/studies", study_json, "application/json");
    check(posted != nullptr, "POST /api/studies returns a response");
    std::string id;
    if (posted) {
      check(posted->status == 202, "POST /api/studies returns 202");
      const auto accepted = parse_json(posted->body);
      id = string_member(accepted, "id");
      check(!id.empty(), "the accepted job carries an id");
      check(string_member(accepted, "status") == "queued", "the accepted job is queued");
      check(fem::detail::find_member(accepted, "outputs") == nullptr,
            "the accepted job is not a result document yet");
    }

    std::vector<std::string> outputs;
    std::string final_document;
    if (!id.empty()) {
      std::vector<std::string> statuses_seen;
      const auto finished = wait_for_study(client, id, statuses_seen);
      check(finished != nullptr && finished->status == 200,
            "GET /api/studies/<id> returns 200 while polling");
      check(!statuses_seen.empty() && statuses_seen.back() == "done",
            "polling ends with the study done");
      bool only_known_statuses = true;
      for (const std::string &status : statuses_seen) {
        if (status != "queued" && status != "running" && status != "done" && status != "failed") {
          only_known_statuses = false;
        }
      }
      check(only_known_statuses, "polling only reports queued/running/done/failed");
      if (finished && finished->status == 200) {
        final_document = finished->body;
        const auto result = parse_json(finished->body);
        check(string_member(result, "id") == id, "the result carries the job id");
        check(string_member(result, "backend") == "dealii-elasticity",
              "the result names the linear elasticity backend");
        const auto *iterations = fem::detail::find_member(result, "iterations");
        check(iterations != nullptr && iterations->type == fem::detail::JsonValue::Type::Number &&
                  iterations->number_value >= 1.0,
              "the result reports the CG iterations");

        outputs = string_array_member(result, "outputs");
        bool outputs_exist = !outputs.empty();
        for (const std::string &output : outputs) {
          if (!fs::exists(output)) {
            outputs_exist = false;
          }
        }
        check(!outputs.empty(), "the result lists a solver output file");
        check(outputs_exist, "the listed solver output files exist");
      }

      const auto fetched = client.Get("/api/studies/" + id);
      check(fetched != nullptr && fetched->status == 200 && fetched->body == final_document,
            "GET /api/studies/<id> keeps returning the stored result document");
    }

    // The output download serves exactly the file the result lists.
    if (!id.empty() && !outputs.empty()) {
      const auto download = client.Get("/api/studies/" + id + "/outputs/0");
      check(download != nullptr && download->status == 200,
            "GET /api/studies/<id>/outputs/0 returns 200");
      if (download && download->status == 200) {
        check(download->get_header_value("Content-Type") == "application/octet-stream",
              "the output is served as application/octet-stream");
        check(download->body == read_file(outputs.front()),
              "the downloaded output matches the file on disk");
      }
      const auto beyond =
          client.Get("/api/studies/" + id + "/outputs/" + std::to_string(outputs.size()));
      check(beyond != nullptr && beyond->status == 404, "an output index past the end is 404");
    }
    const auto no_such_output = client.Get("/api/studies/does-not-exist/outputs/0");
    check(no_such_output != nullptr && no_such_output->status == 404,
          "an output of an unknown study is 404");

    const auto listed = client.Get("/api/studies");
    check(listed != nullptr && listed->status == 200, "GET /api/studies lists the studies");
    if (listed && listed->status == 200 && !id.empty()) {
      const auto document = parse_json(listed->body);
      const auto *list = fem::detail::find_member(document, "studies");
      bool found_done = false;
      if (list != nullptr && list->type == fem::detail::JsonValue::Type::Array) {
        for (const auto &entry : list->array) {
          if (string_member(entry, "id") == id && string_member(entry, "status") == "done") {
            found_done = true;
          }
        }
      }
      check(found_done, "the study list carries the finished study with status done");
    }

    // Blocking submission: `?wait=1` keeps the legacy behaviour, the result
    // document comes back directly.
    const auto waited = client.Post("/api/studies?wait=1", study_json, "application/json");
    check(waited != nullptr && waited->status == 200, "POST /api/studies?wait=1 returns 200");
    if (waited && waited->status == 200) {
      const auto result = parse_json(waited->body);
      const std::string waited_id = string_member(result, "id");
      check(!waited_id.empty() && waited_id != id, "the blocking run gets its own id");
      check(string_member(result, "status") == "done", "the blocking run returns the done result");
      check(string_member(result, "backend") == "dealii-elasticity",
            "the blocking run names the linear elasticity backend");
      check(!string_array_member(result, "outputs").empty(),
            "the blocking run lists its output file");
      const auto fetched = client.Get("/api/studies/" + waited_id);
      check(fetched != nullptr && fetched->status == 200 && fetched->body == waited->body,
            "the blocking run's result is stored under its id");
    }

    const auto missing = client.Get("/api/studies/does-not-exist");
    check(missing != nullptr && missing->status == 404, "an unknown id is 404");

    const auto malformed = client.Post("/api/studies", "{ this is not a study", "application/json");
    check(malformed != nullptr && malformed->status == 400, "a malformed study document is 400");

    const auto unknown_module = client.Post(
        "/api/studies", R"({"module":"nope","mesh_path":"x.msh","materials":{"domain":"E=1"}})",
        "application/json");
    check(unknown_module != nullptr && unknown_module->status == 400, "an unknown module is 400");

    // A valid study whose solve fails is still a result document, not an HTTP
    // error: the blocking client gets 200 with status "failed" and the error
    // message, and its outputs cannot be downloaded (none are listed).
    const auto missing_mesh =
        client.Post("/api/studies?wait=1",
                    R"({"module":"static_structural","mesh_path":"does-not-exist.msh",)"
                    R"("materials":{"domain":"E=1"}})",
                    "application/json");
    check(missing_mesh != nullptr && missing_mesh->status == 200,
          "a study that cannot run still returns its result document");
    if (missing_mesh && missing_mesh->status == 200) {
      const auto result = parse_json(missing_mesh->body);
      check(string_member(result, "status") == "failed", "the failed study says so");
      check(!string_member(result, "error").empty(), "the failed study carries the error");
      const auto no_output =
          client.Get("/api/studies/" + string_member(result, "id") + "/outputs/0");
      check(no_output != nullptr && no_output->status == 404,
            "a failed study without outputs answers 404 for an output");
    }

    // 409 while a study has not finished: solves run one at a time on the
    // main thread, so the last of a burst of submissions is still queued when
    // its output is requested right away. The solve is short, so the check
    // tolerates the burst having drained already (then the output exists and
    // the request is 200); it must never be a 404. All jobs are awaited so the
    // queue is empty before the sidecar is stopped.
    std::vector<std::string> burst_ids;
    for (int i = 0; i < 3; ++i) {
      const auto queued = client.Post("/api/studies", study_json, "application/json");
      if (queued && queued->status == 202) {
        burst_ids.push_back(string_member(parse_json(queued->body), "id"));
      }
    }
    check(burst_ids.size() == 3, "a burst of asynchronous submissions is accepted");
    if (burst_ids.size() == 3) {
      const std::string probe_id = burst_ids.back();
      const auto early = client.Get("/api/studies/" + probe_id + "/outputs/0");
      const auto probe = client.Get("/api/studies/" + probe_id);
      const std::string probe_status = probe && probe->status == 200
                                           ? string_member(parse_json(probe->body), "status")
                                           : std::string();
      check(early != nullptr && (early->status == 409 || early->status == 200),
            "an output of an unfinished study is 409");
      check(early != nullptr && early->status != 404,
            "an unfinished study is not reported as unknown");
      check(early != nullptr && (early->status == 409 || probe_status == "done"),
            "the output is only served once the study is done");
      if (early && early->status == 409) {
        check(string_member(parse_json(early->body), "error").find(probe_id) != std::string::npos,
              "the 409 body names the unfinished study");
      } else {
        std::cout << "note: the burst drained before the 409 probe\n";
      }

      bool all_finished = true;
      for (const std::string &burst_id : burst_ids) {
        std::vector<std::string> seen;
        const auto finished = wait_for_study(client, burst_id, seen);
        if (!finished || finished->status != 200 || seen.empty() || seen.back() != "done") {
          all_finished = false;
        }
      }
      check(all_finished, "every queued study finishes with status done");

      const auto final_list = client.Get("/api/studies");
      if (final_list && final_list->status == 200) {
        const auto document = parse_json(final_list->body);
        const auto *list = fem::detail::find_member(document, "studies");
        check(list != nullptr && list->type == fem::detail::JsonValue::Type::Array &&
                  list->array.size() == 6,
              "the study list has one entry per submitted study");
      }
    }
  } catch (const std::exception &error) {
    std::cerr << "FAIL: " << error.what() << '\n';
    ++failures;
  }

  sidecar.stop();

  if (failures == 0) {
    fs::remove_all(work);
  } else {
    std::cerr << "artifacts kept in " << work << '\n';
  }
  return failures == 0 ? 0 : 1;
}
