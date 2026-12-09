// Native end-to-end test of the fem_sidecar HTTP API: the real binary is
// started on an ephemeral port (`--http 0`), driven with the vendored
// cpp-httplib client, and stopped with SIGTERM. Covers the health probe, a
// study POST followed by a lookup of its stored result, and the 400/404 paths.

#include <fem/io/json.h>

#include <httplib.h>

#include <poll.h>
#include <signal.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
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
      const auto remaining =
          std::chrono::duration_cast<std::chrono::milliseconds>(deadline - now);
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
      if (const auto response = client.Get("/api/health");
          response && response->status == 200) {
        healthy = true;
      } else {
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
      }
    }
    check(healthy, "GET /api/health answers");
    if (healthy) {
      const auto health = client.Get("/api/health");
      check(string_member(parse_json(health->body), "status") == "ok",
            "health reports status ok");
      check(health->get_header_value("Access-Control-Allow-Origin") == "*",
            "responses carry the CORS header");
    }

    const auto preflight = client.Options("/api/studies");
    check(preflight != nullptr && preflight->status == 204,
          "the CORS preflight is answered with 204");

    const fs::path fixture_mesh = fs::path(FIXTURE_DIR) / "3d/plate_from_step.msh";
    const std::string study_json =
        std::string("{\n") + "  \"module\": \"static_structural\",\n" +
        "  \"mesh_path\": \"" + json_escape(fixture_mesh.string()) + "\",\n" +
        "  \"materials\": {\"domain\": \"E=210000;nu=0.3\"},\n" +
        "  \"boundary_conditions\": {\"boundary_1\": \"fixed\", \"boundary_2\": "
        "\"traction=100\"},\n" +
        "  \"solver_parameters\": {\"degree\": \"1\"}\n" + "}\n";

    const auto posted = client.Post("/api/studies", study_json, "application/json");
    check(posted != nullptr, "POST /api/studies returns a response");
    std::string id;
    if (posted) {
      check(posted->status == 200, "POST /api/studies returns 200");
      const auto result = parse_json(posted->body);
      id = string_member(result, "id");
      check(!id.empty(), "the result carries an id");
      check(string_member(result, "status") == "done", "the study is marked done");
      check(string_member(result, "backend") == "dealii-elasticity",
            "the result names the linear elasticity backend");
      const auto *iterations = fem::detail::find_member(result, "iterations");
      check(iterations != nullptr &&
                iterations->type == fem::detail::JsonValue::Type::Number &&
                iterations->number_value >= 1.0,
            "the result reports the CG iterations");

      bool vtu_listed = false;
      bool outputs_exist = true;
      const auto *outputs = fem::detail::find_member(result, "outputs");
      if (outputs != nullptr && outputs->type == fem::detail::JsonValue::Type::Array) {
        for (const auto &output : outputs->array) {
          if (output.type != fem::detail::JsonValue::Type::String) {
            continue;
          }
          vtu_listed = true;
          if (!fs::exists(output.string_value)) {
            outputs_exist = false;
          }
        }
      }
      check(vtu_listed, "the result lists a solver output file");
      check(outputs_exist, "the listed solver output files exist");
    }

    if (!id.empty()) {
      const auto fetched = client.Get("/api/studies/" + id);
      check(fetched != nullptr && fetched->status == 200,
            "GET /api/studies/<id> returns 200");
      if (fetched && posted) {
        check(fetched->body == posted->body, "GET returns the stored result document");
      }
    }

    const auto missing = client.Get("/api/studies/does-not-exist");
    check(missing != nullptr && missing->status == 404, "an unknown id is 404");

    const auto malformed =
        client.Post("/api/studies", "{ this is not a study", "application/json");
    check(malformed != nullptr && malformed->status == 400,
          "a malformed study document is 400");

    const auto unknown_module = client.Post(
        "/api/studies",
        R"({"module":"nope","mesh_path":"x.msh","materials":{"domain":"E=1"}})",
        "application/json");
    check(unknown_module != nullptr && unknown_module->status == 400,
          "an unknown module is 400");

    // A valid study whose solve fails is still a result document, not an HTTP
    // error: the client gets 200 with status "failed" and the error message.
    const auto missing_mesh = client.Post(
        "/api/studies",
        R"({"module":"static_structural","mesh_path":"does-not-exist.msh",)"
        R"("materials":{"domain":"E=1"}})",
        "application/json");
    check(missing_mesh != nullptr && missing_mesh->status == 200,
          "a study that cannot run still returns its result document");
    if (missing_mesh) {
      const auto result = parse_json(missing_mesh->body);
      check(string_member(result, "status") == "failed", "the failed study says so");
      check(!string_member(result, "error").empty(), "the failed study carries the error");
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
