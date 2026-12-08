// End-to-end test of the fem_sidecar executable: it runs the real binary once
// on a temporary watch folder and checks the result documents, the VTU output
// and the done/failed marking. A malformed study must be marked failed without
// stopping the sidecar.

#include <fem/io/json.h>

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <sstream>
#include <stdexcept>
#include <string>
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

std::string read_file(const fs::path &path) {
  std::ifstream input(path);
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

void write_file(const fs::path &path, const std::string &content) {
  std::ofstream output(path);
  if (!output) {
    throw std::runtime_error("cannot write " + path.string());
  }
  output << content;
}

/// Quotes a path for the POSIX shell used by std::system.
std::string shell_quote(const std::string &value) {
  std::string quoted = "'";
  for (const char c : value) {
    if (c == '\'') {
      quoted += "'\\''";
    } else {
      quoted += c;
    }
  }
  quoted += "'";
  return quoted;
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

fem::detail::JsonValue read_json(const fs::path &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open " + path.string());
  }
  std::ostringstream text;
  text << input.rdbuf();
  return fem::detail::JsonParser(text.str()).parse_document();
}

std::string string_member(const fem::detail::JsonValue &object, const char *key) {
  const auto *member = fem::detail::find_member(object, key);
  if (member == nullptr || member->type != fem::detail::JsonValue::Type::String) {
    return {};
  }
  return member->string_value;
}

int run_sidecar(const fs::path &watch_dir) {
  const std::string command =
      shell_quote(SIDECAR_BIN) + " --watch " + shell_quote(watch_dir.string()) + " --once";
  return std::system(command.c_str());
}

} // namespace

int main() {
  const fs::path fixture_mesh = fs::path(FIXTURE_DIR) / "3d/plate_from_step.msh";
  const fs::path work =
      fs::temp_directory_path() /
      ("fem_sidecar_test_" +
       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  fs::remove_all(work);
  fs::create_directories(work);

  const fs::path mesh_path = work / "plate.msh";
  const fs::path vtu_path = work / "plate.vtu";
  fs::copy_file(fixture_mesh, mesh_path);

  const fs::path good_study = work / "plate.study.json";
  const fs::path bad_study = work / "broken.study.json";

  write_file(good_study, std::string("{\n") + "  \"module\": \"static_structural\",\n" +
                             "  \"mesh_path\": \"plate.msh\",\n" +
                             "  \"materials\": {\"domain\": \"E=210000;nu=0.3\"},\n" +
                             "  \"boundary_conditions\": {\"boundary_1\": \"fixed\", "
                             "\"boundary_2\": \"traction=100\"},\n" +
                             "  \"solver_parameters\": {\"degree\": \"1\", \"output\": \"" +
                             json_escape(vtu_path.string()) + "\"}\n" + "}\n");
  write_file(bad_study, "{ this is not a study\n");

  const int exit_code = run_sidecar(work);
  check(exit_code == 0, "the sidecar exits with 0 after --once");

  // The valid study is solved and its result document is complete.
  const fs::path good_result = work / "plate.result.json";
  check(fs::exists(good_result), "the valid study has a result JSON");
  if (fs::exists(good_result)) {
    const auto result = read_json(good_result);
    check(string_member(result, "status") == "done", "the valid study is marked done");
    check(string_member(result, "backend") == "dealii-elasticity",
          "the result names the linear elasticity backend");
    const auto *iterations = fem::detail::find_member(result, "iterations");
    check(iterations != nullptr && iterations->type == fem::detail::JsonValue::Type::Number &&
              iterations->number_value >= 1.0,
          "the result reports the CG iterations");
    const auto *outputs = fem::detail::find_member(result, "outputs");
    bool lists_vtu = false;
    if (outputs != nullptr && outputs->type == fem::detail::JsonValue::Type::Array) {
      for (const auto &output : outputs->array) {
        if (output.type == fem::detail::JsonValue::Type::String &&
            output.string_value == vtu_path.string()) {
          lists_vtu = true;
        }
      }
    }
    check(lists_vtu, "the result lists the VTU output path");
  }

  check(fs::exists(vtu_path), "the solver wrote the VTU file");
  if (fs::exists(vtu_path)) {
    check(read_file(vtu_path).find("displacement") != std::string::npos,
          "the VTU contains the displacement field");
  }

  check(fs::exists(work / "plate.study.done.json"),
        "the valid study is renamed to .study.done.json");
  check(!fs::exists(good_study), "the done study no longer matches *.study.json");

  // The malformed study is marked failed with its error, and the sidecar
  // keeps going (the valid study above was processed too).
  const fs::path bad_result = work / "broken.result.json";
  check(fs::exists(bad_result), "the malformed study has a result JSON");
  if (fs::exists(bad_result)) {
    const auto result = read_json(bad_result);
    check(string_member(result, "status") == "failed", "the malformed study is marked failed");
    check(!string_member(result, "error").empty(), "the failure carries the error message");
  }
  check(fs::exists(work / "broken.study.failed.json"),
        "the malformed study is renamed to .study.failed.json");

  // A second run finds nothing pending: done/failed studies are skipped.
  const int second_exit_code = run_sidecar(work);
  check(second_exit_code == 0, "the second --once run exits with 0");
  check(fs::exists(work / "plate.study.done.json") && fs::exists(work / "broken.study.failed.json"),
        "done and failed studies are left in place");

  if (failures == 0) {
    fs::remove_all(work);
  } else {
    std::cerr << "artifacts kept in " << work << '\n';
  }
  return failures == 0 ? 0 : 1;
}
