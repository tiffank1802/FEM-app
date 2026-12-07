#include <fem/study/study_json.h>

#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

template <typename Function>
void check_throws(Function &&function, const char *what, const std::string &needle) {
  try {
    function();
  } catch (const std::exception &exception) {
    const std::string message = exception.what();
    if (message.find(needle) == std::string::npos) {
      std::cerr << "FAIL: " << what << " (message: " << message << ")\n";
      ++failures;
    }
    return;
  }
  std::cerr << "FAIL: " << what << " (no exception)\n";
  ++failures;
}

} // namespace

int main() {
  const fem::Study original{
      fem::ModuleId::thermal,
      "fixtures/3d/plate_from_step.msh",
      {{"steel", "E=210000;nu=0.3"}},
      {{"bottom", "fixed"}, {"top", "flux=10"}},
      {{"tolerance", "1e-10"}},
  };

  {
    const std::string json = fem::to_json(original);
    std::istringstream input(json);
    const auto parsed = fem::study_from_json(input);
    check(parsed.module == original.module, "module round-trips");
    check(parsed.mesh_path == original.mesh_path, "mesh path round-trips");
    check(parsed.materials == original.materials, "materials round-trip");
    check(parsed.boundary_conditions == original.boundary_conditions,
          "boundary conditions round-trip");
    check(parsed.solver_parameters == original.solver_parameters,
          "solver parameters round-trip");
  }

  {
    fem::Study escaped = original;
    escaped.materials["quote\""] = "line\nvalue\\x";
    std::istringstream input(fem::to_json(escaped));
    const auto parsed = fem::study_from_json(input);
    check(parsed.materials == escaped.materials, "escaped strings round-trip");
  }

  {
    std::istringstream input(
        R"({"module":"static_structural","mesh_path":"m.msh","materials":{"steel":"E=1"}})");
    const auto parsed = fem::study_from_json(input);
    check(parsed.boundary_conditions.empty(), "boundary conditions are optional");
    check(parsed.solver_parameters.empty(), "solver parameters are optional");
  }

  check_throws(
      [] {
        std::istringstream input("{oops");
        fem::study_from_json(input);
      },
      "malformed JSON is rejected", "malformed JSON");

  check_throws(
      [] {
        std::istringstream input(
            R"({"module":"nope","mesh_path":"m.msh","materials":{"a":"b"}})");
        fem::study_from_json(input);
      },
      "unknown module is rejected", "unknown module id");

  check_throws(
      [] {
        std::istringstream input(R"({"module":"thermal","materials":{"a":"b"}})");
        fem::study_from_json(input);
      },
      "missing mesh path is rejected", "mesh_path");

  check_throws(
      [] {
        std::istringstream input(R"({"module":"thermal","mesh_path":"m.msh"})");
        fem::study_from_json(input);
      },
      "missing materials is rejected", "no materials");

  check_throws(
      [] {
        std::istringstream input(
            R"({"module":"thermal","mesh_path":"m.msh","materials":{"a":"b"},"surprise":1})");
        fem::study_from_json(input);
      },
      "unknown field is rejected", "unknown field");

  check_throws(
      [] {
        std::istringstream input(
            R"({"module":1,"mesh_path":"m.msh","materials":{"a":"b"}})");
        fem::study_from_json(input);
      },
      "non-string module is rejected", "must be a string");

  check_throws(
      [] {
        std::istringstream input(
            R"({"module":"thermal","mesh_path":"m.msh","materials":{"a":2}})");
        fem::study_from_json(input);
      },
      "non-string material value is rejected", "materials.a");

  return failures == 0 ? 0 : 1;
}
