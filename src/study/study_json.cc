#include <fem/study/study_json.h>

#include <fem/io/json.h>

#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>

namespace fem {

namespace {

using detail::JsonValue;

std::string escape_json(const std::string &value) {
  std::string result;
  result.reserve(value.size());
  for (const char c : value) {
    switch (c) {
    case '"':
      result += "\\\"";
      break;
    case '\\':
      result += "\\\\";
      break;
    case '\b':
      result += "\\b";
      break;
    case '\f':
      result += "\\f";
      break;
    case '\n':
      result += "\\n";
      break;
    case '\r':
      result += "\\r";
      break;
    case '\t':
      result += "\\t";
      break;
    default:
      result += c;
      break;
    }
  }
  return result;
}

void write_map(std::ostream &out, const std::map<std::string, std::string> &values) {
  out << '{';
  bool first = true;
  for (const auto &[key, value] : values) {
    if (!first) {
      out << ", ";
    }
    first = false;
    out << '"' << escape_json(key) << "\": \"" << escape_json(value) << '"';
  }
  out << '}';
}

const JsonValue &require_object(const JsonValue &value, const char *what) {
  if (value.type != JsonValue::Type::Object) {
    throw std::runtime_error(std::string("study JSON: ") + what + " must be an object");
  }
  return value;
}

const JsonValue &require_member(const JsonValue &object, const char *key) {
  const JsonValue *member = detail::find_member(object, key);
  if (member == nullptr) {
    throw std::runtime_error(std::string("study JSON: missing field '") + key + "'");
  }
  return *member;
}

std::string require_string(const JsonValue &object, const char *key) {
  const JsonValue &value = require_member(object, key);
  if (value.type != JsonValue::Type::String) {
    throw std::runtime_error(std::string("study JSON: field '") + key + "' must be a string");
  }
  return value.string_value;
}

std::map<std::string, std::string> read_string_map(const JsonValue &object, const char *key) {
  const JsonValue *member = detail::find_member(object, key);
  if (member == nullptr) {
    return {};
  }
  if (member->type != JsonValue::Type::Object) {
    throw std::runtime_error(std::string("study JSON: field '") + key + "' must be an object");
  }
  std::map<std::string, std::string> result;
  for (const auto &[name, value] : member->object) {
    if (value.type != JsonValue::Type::String) {
      throw std::runtime_error(std::string("study JSON: field '") + key + "." + name +
                               "' must be a string");
    }
    result.emplace(name, value.string_value);
  }
  return result;
}

void reject_unknown_fields(const JsonValue &object) {
  for (const auto &[key, value] : object.object) {
    (void)value;
    if (key != "module" && key != "mesh_path" && key != "materials" &&
        key != "boundary_conditions" && key != "solver_parameters") {
      throw std::runtime_error("study JSON: unknown field '" + key + "'");
    }
  }
}

} // namespace

std::string to_json(const Study &study) {
  std::ostringstream out;
  out << "{\n";
  out << "  \"module\": \"" << escape_json(to_string(study.module)) << "\",\n";
  out << "  \"mesh_path\": \"" << escape_json(study.mesh_path) << "\",\n";
  out << "  \"materials\": ";
  write_map(out, study.materials);
  out << ",\n";
  out << "  \"boundary_conditions\": ";
  write_map(out, study.boundary_conditions);
  out << ",\n";
  out << "  \"solver_parameters\": ";
  write_map(out, study.solver_parameters);
  out << "\n}\n";
  return out.str();
}

Study study_from_json(std::istream &input) {
  std::ostringstream buffer;
  buffer << input.rdbuf();
  if (input.bad()) {
    throw std::runtime_error("study JSON: failed to read input");
  }

  const JsonValue document = detail::JsonParser(buffer.str()).parse_document();
  const JsonValue &object = require_object(document, "top-level value");
  reject_unknown_fields(object);

  Study study;
  study.module = module_id_from_string(require_string(object, "module"));
  study.mesh_path = require_string(object, "mesh_path");
  study.materials = read_string_map(object, "materials");
  study.boundary_conditions = read_string_map(object, "boundary_conditions");
  study.solver_parameters = read_string_map(object, "solver_parameters");

  std::ostringstream error;
  if (!study.validate(error)) {
    throw std::runtime_error("study JSON: invalid study: " + error.str());
  }
  return study;
}

Study study_from_json(const std::string &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("study JSON: cannot open " + path);
  }
  try {
    return study_from_json(input);
  } catch (const std::exception &exception) {
    throw std::runtime_error(path + ": " + exception.what());
  }
}

} // namespace fem
