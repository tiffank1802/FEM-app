#pragma once

#include <istream>
#include <optional>
#include <string>
#include <vector>

namespace fem {

/// Summary of a `<study>.result.json` document written by the fem_sidecar.
///
/// The sidecar records one outcome per study: the study file it processed, the
/// backend that ran, whether it succeeded, the solver iteration count when the
/// backend reports one, the files it wrote and, on failure, the error message.
/// See apps/fem_sidecar/main.cc for the writer.
struct ResultSummary {
  std::string study;
  std::string backend;
  std::string status; // "done" or "failed"
  std::optional<unsigned int> iterations;
  std::vector<std::string> outputs;
  std::string error;
};

/// Parse a result summary from JSON.
///
/// Throws std::runtime_error on malformed JSON, a non-object document, a
/// missing required field (`study`, `backend`, `status`, `outputs`) or a field
/// of the wrong type. `iterations` and `error` are optional.
ResultSummary result_summary_from_json(std::istream &input);

/// Read a result summary from a file. The file path is included in errors.
ResultSummary result_summary_from_file(const std::string &path);

} // namespace fem
