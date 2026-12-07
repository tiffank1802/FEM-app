#pragma once

#include <fem/contracts/mesh_meta.h>
#include <fem/io/json.h>

#include <fstream>
#include <istream>
#include <iterator>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace fem {

namespace detail {

inline const std::string &expect_string(const JsonValue &value, const std::string &where) {
  if (value.type != JsonValue::Type::String) {
    throw std::runtime_error("malformed mesh metadata JSON: \"" + where +
                             "\" must be a string");
  }
  return value.string_value;
}

/// Parses a decimal group id such as "1" into @p id.
inline unsigned int parse_group_id(const std::string &text, const std::string &where) {
  if (text.empty()) {
    throw std::runtime_error("malformed mesh metadata JSON: \"" + where +
                             "\" has an empty id");
  }
  constexpr auto max = std::numeric_limits<unsigned int>::max();
  unsigned int id = 0;
  for (const char c : text) {
    if (c < '0' || c > '9') {
      throw std::runtime_error("malformed mesh metadata JSON: \"" + where + "\" id \"" +
                               text + "\" is not a non-negative integer");
    }
    const auto digit = static_cast<unsigned int>(c - '0');
    if (id > (max - digit) / 10) {
      throw std::runtime_error("malformed mesh metadata JSON: \"" + where + "\" id \"" +
                               text + "\" does not fit in an unsigned int");
    }
    id = id * 10 + digit;
  }
  return id;
}

inline void read_name_map(const JsonValue &object, const std::string &key,
                          std::map<unsigned int, std::string> &out) {
  if (object.type != JsonValue::Type::Object) {
    throw std::runtime_error("malformed mesh metadata JSON: \"" + key +
                             "\" must be an object mapping ids to names");
  }
  for (const auto &entry : object.object) {
    const unsigned int id = parse_group_id(entry.first, key);
    const std::string &name = expect_string(entry.second, key + "." + entry.first);
    if (!out.emplace(id, name).second) {
      throw std::runtime_error("malformed mesh metadata JSON: \"" + key +
                               "\" lists id " + std::to_string(id) + " more than once");
    }
  }
}

/// Converts a parsed JSON document into MeshMeta, validating the sidecar schema.
inline MeshMeta mesh_meta_from_json(const JsonValue &root) {
  if (root.type != JsonValue::Type::Object) {
    throw std::runtime_error(
        "malformed mesh metadata JSON: the top-level value must be an object");
  }

  MeshMeta meta;
  if (const JsonValue *source = find_member(root, "source")) {
    meta.source = expect_string(*source, "source");
  }
  if (meta.source.empty()) {
    throw std::runtime_error("malformed mesh metadata JSON: \"source\" is missing or empty");
  }
  if (const JsonValue *unit = find_member(root, "unit")) {
    meta.unit = expect_string(*unit, "unit");
  }
  if (const JsonValue *boundaries = find_member(root, "boundary_names")) {
    read_name_map(*boundaries, "boundary_names", meta.boundary_names);
  }
  if (const JsonValue *materials = find_member(root, "material_names")) {
    read_name_map(*materials, "material_names", meta.material_names);
  }

  std::ostringstream error;
  if (!meta.validate(error)) {
    std::string reason = error.str();
    while (!reason.empty() && (reason.back() == '\n' || reason.back() == ' ')) {
      reason.pop_back();
    }
    throw std::runtime_error("malformed mesh metadata JSON: " + reason);
  }
  return meta;
}

} // namespace detail

/// Reads a mesh metadata sidecar from an open stream.
///
/// The sidecar format is an object with string fields `source` and `unit` and
/// objects mapping string ids to names for `boundary_names` and
/// `material_names`. A missing `unit` defaults to "mm"; the name maps may be
/// absent. The result must also pass MeshMeta::validate, so an unknown unit or
/// an empty name is rejected. Anything that does not match the schema,
/// including malformed JSON, is rejected with std::runtime_error.
///
/// @throws std::runtime_error when the stream cannot be read or is malformed.
inline MeshMeta read_mesh_meta_json(std::istream &input) {
  const std::string text((std::istreambuf_iterator<char>(input)),
                         std::istreambuf_iterator<char>());
  if (input.bad()) {
    throw std::runtime_error("cannot read mesh metadata from stream");
  }
  detail::JsonParser parser(text);
  const detail::JsonValue root = parser.parse_document();
  return detail::mesh_meta_from_json(root);
}

/// Reads a mesh metadata sidecar from a JSON file.
///
/// @throws std::runtime_error when the file cannot be opened or is malformed.
inline MeshMeta read_mesh_meta_json(const std::string &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open mesh metadata file: " + path);
  }
  try {
    return read_mesh_meta_json(input);
  } catch (const std::runtime_error &error) {
    throw std::runtime_error(path + ": " + error.what());
  }
}

} // namespace fem
