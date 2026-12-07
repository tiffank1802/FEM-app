#pragma once

#include <fem/study/study.h>

#include <istream>
#include <string>

namespace fem {

/// Serialise a study to a stable JSON document.
std::string to_json(const Study &study);

/// Read a study from JSON.
///
/// Throws std::runtime_error on malformed JSON, unknown fields, an unknown
/// module id, or a study that fails validate().
Study study_from_json(std::istream &input);

/// Read a study from a JSON file. The file path is included in errors.
Study study_from_json(const std::string &path);

} // namespace fem
