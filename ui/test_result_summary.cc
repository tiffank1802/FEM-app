#include <fem/results/result_summary.h>

#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

using fem::ResultSummary;
using fem::result_summary_from_file;
using fem::result_summary_from_json;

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

std::string fixture(const char *name) { return std::string(FIXTURE_DIR) + "/" + name; }

} // namespace

int main() {
  {
    const ResultSummary summary = result_summary_from_file(fixture("result.json"));
    check(summary.study == "fixtures/cad/plate.study.json", "study is read");
    check(summary.backend == "dealii-elasticity", "backend is read");
    check(summary.status == "done", "done status is read");
    check(summary.iterations.has_value() && *summary.iterations == 18,
          "iterations are read");
    check(summary.outputs.size() == 1 && summary.outputs[0] == "plate.vtu",
          "outputs are read");
    check(summary.error.empty(), "error is empty for a done result");
  }

  {
    const ResultSummary summary = result_summary_from_file(fixture("result_failed.json"));
    check(summary.status == "failed", "failed status is read");
    check(!summary.iterations.has_value(), "a failed result has no iterations");
    check(summary.outputs.empty(), "a failed result has no outputs");
    check(summary.error.find("mesh not found") != std::string::npos, "error is read");
  }

  check_throws(
      [] {
        std::istringstream input("{oops");
        result_summary_from_json(input);
      },
      "malformed JSON is rejected", "malformed JSON");

  check_throws(
      [] {
        std::istringstream input(R"({"study":"s.json","backend":"dealii-elasticity"})");
        result_summary_from_json(input);
      },
      "missing status is rejected", "missing field 'status'");

  check_throws(
      [] {
        std::istringstream input(
            R"({"study":"s.json","backend":"dealii-elasticity","status":"done"})");
        result_summary_from_json(input);
      },
      "missing outputs is rejected", "missing field 'outputs'");

  check_throws(
      [] {
        std::istringstream input(
            R"({"study":"s.json","backend":"dealii-elasticity","status":"done","outputs":"plate.vtu"})");
        result_summary_from_json(input);
      },
      "non-array outputs is rejected", "'outputs' must be an array");

  check_throws(
      [] {
        std::istringstream input(
            R"({"study":"s.json","backend":"dealii-elasticity","status":"done","outputs":[1]})");
        result_summary_from_json(input);
      },
      "non-string output entry is rejected", "entries must be strings");

  check_throws(
      [] {
        std::istringstream input(
            R"({"study":"s.json","backend":"dealii-elasticity","status":"done","outputs":[],"iterations":-1})");
        result_summary_from_json(input);
      },
      "negative iterations is rejected", "non-negative integer");

  check_throws(
      [] {
        std::istringstream input(
            R"({"study":"s.json","backend":"dealii-elasticity","status":"done","outputs":[],"error":3})");
        result_summary_from_json(input);
      },
      "non-string error is rejected", "'error' must be a string");

  check_throws([] { result_summary_from_file(fixture("missing.json")); },
               "missing file is rejected", "cannot open");

  return failures == 0 ? 0 : 1;
}
