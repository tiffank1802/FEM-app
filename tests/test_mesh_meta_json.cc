#include <fem/io/mesh_meta_json.h>
#include <fem/io/msh_meta.h>

#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

bool same_names(const std::map<unsigned int, std::string> &lhs,
                const std::map<unsigned int, std::string> &rhs) {
  return lhs == rhs;
}

/// Reads a sidecar from an in-memory string, expecting a std::runtime_error.
void check_rejects(const std::string &json, const char *what) {
  std::istringstream input(json);
  try {
    const auto meta = fem::read_mesh_meta_json(input);
    std::cerr << "FAIL: " << what << " was accepted (source='" << meta.source << "')\n";
    ++failures;
  } catch (const std::runtime_error &error) {
    if (std::string(error.what()).empty()) {
      std::cerr << "FAIL: " << what << " threw without a message\n";
      ++failures;
    }
  }
}

} // namespace

int main() {
  {
    const auto from_json = fem::read_mesh_meta_json(FIXTURE_DIR "/2d/square.json");
    const auto from_msh = fem::read_msh_meta(FIXTURE_DIR "/2d/square.msh");

    check(from_json.source == "2d/square.msh", "2d sidecar keeps the relative source");
    check(from_json.unit == from_msh.unit, "2d sidecar unit matches the mesh default");
    check(same_names(from_json.boundary_names, from_msh.boundary_names),
          "2d boundary names match the mesh physical groups");
    check(same_names(from_json.material_names, from_msh.material_names),
          "2d material names match the mesh physical groups");

    std::ostringstream error;
    check(from_json.validate(error), "2d sidecar metadata is valid");
  }

  {
    const auto from_json = fem::read_mesh_meta_json(FIXTURE_DIR "/3d/tetra.json");
    const auto from_msh = fem::read_msh_meta(FIXTURE_DIR "/3d/tetra.msh");

    check(from_json.source == "3d/tetra.msh", "3d sidecar keeps the relative source");
    check(from_json.unit == from_msh.unit, "3d sidecar unit matches the mesh default");
    check(same_names(from_json.boundary_names, from_msh.boundary_names),
          "3d boundary names match the mesh physical groups");
    check(same_names(from_json.material_names, from_msh.material_names),
          "3d material names match the mesh physical groups");
  }

  {
    // The stream overload must agree with the path overload.
    std::ifstream input(FIXTURE_DIR "/2d/square.json");
    check(static_cast<bool>(input), "2d sidecar can be opened as a stream");
    const auto from_stream = fem::read_mesh_meta_json(input);
    const auto from_path = fem::read_mesh_meta_json(FIXTURE_DIR "/2d/square.json");
    check(from_stream.source == from_path.source, "stream and path sources agree");
    check(same_names(from_stream.boundary_names, from_path.boundary_names),
          "stream and path boundary names agree");
    check(same_names(from_stream.material_names, from_path.material_names),
          "stream and path material names agree");
  }

  {
    // Escapes are decoded, and `unit` defaults to "mm" when omitted.
    std::istringstream input(R"({"source":"m.msh","boundary_names":{"1":"left \"wall\"\n"}})");
    const auto meta = fem::read_mesh_meta_json(input);
    check(meta.unit == "mm", "missing unit defaults to mm");
    check(meta.boundary_names.size() == 1, "escaped sidecar has one boundary group");
    check(meta.boundary_names.at(1) == "left \"wall\"\n", "string escapes are decoded");
  }

  {
    std::ifstream input("/nonexistent/mesh.json");
    bool threw = false;
    try {
      static_cast<void>(fem::read_mesh_meta_json(input));
    } catch (const std::runtime_error &) {
      threw = true;
    }
    check(threw, "a failing stream is rejected");
  }

  check_rejects("", "empty input");
  check_rejects("{", "unterminated object");
  check_rejects(R"({"source":"a.msh",})", "trailing comma in object");
  check_rejects(R"({"source":"a.msh"} trailing)", "trailing garbage");
  check_rejects("[]", "non-object top level");
  check_rejects(R"({"source":42})", "non-string source");
  check_rejects(R"({"unit":"mm"})", "missing source");
  check_rejects(R"({"source":"a.msh","boundary_names":[]})", "non-object name map");
  check_rejects(R"({"source":"a.msh","boundary_names":{"x":"n"}})", "non-numeric group id");
  check_rejects(R"({"source":"a.msh","boundary_names":{"1":2}})", "non-string group name");
  check_rejects(R"({"source":"a.msh","source":"b.msh"})", "duplicate object key");
  check_rejects("{\"source\":\"a\nb.msh\"}", "unescaped control character");
  check_rejects(R"({"source":"a.msh","unit":"km"})", "unknown unit");
  check_rejects(R"({"source":"a.msh","material_names":{"1":""}})", "empty group name");

  return failures == 0 ? 0 : 1;
}
