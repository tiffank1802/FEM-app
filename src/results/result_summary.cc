#include <fem/results/result_summary.h>

#include <fem/io/json.h>

#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace fem {

namespace {

using detail::JsonValue;

const JsonValue &require_object(const JsonValue &value) {
  if (value.type != JsonValue::Type::Object) {
    throw std::runtime_error("result JSON: top-level value must be an object");
  }
  return value;
}

const JsonValue &require_member(const JsonValue &object, const char *key) {
  const JsonValue *member = detail::find_member(object, key);
  if (member == nullptr) {
    throw std::runtime_error(std::string("result JSON: missing field '") + key + "'");
  }
  return *member;
}

std::string require_string(const JsonValue &object, const char *key) {
  const JsonValue &value = require_member(object, key);
  if (value.type != JsonValue::Type::String) {
    throw std::runtime_error(std::string("result JSON: field '") + key + "' must be a string");
  }
  return value.string_value;
}

} // namespace

ResultSummary result_summary_from_json(std::istream &input) {
  std::ostringstream buffer;
  buffer << input.rdbuf();
  if (input.bad()) {
    throw std::runtime_error("result JSON: failed to read input");
  }

  const JsonValue document = detail::JsonParser(buffer.str()).parse_document();
  const JsonValue &object = require_object(document);

  ResultSummary summary;
  summary.study = require_string(object, "study");
  summary.backend = require_string(object, "backend");
  summary.status = require_string(object, "status");

  if (const JsonValue *iterations = detail::find_member(object, "iterations")) {
    if (iterations->type != JsonValue::Type::Number) {
      throw std::runtime_error("result JSON: field 'iterations' must be a number");
    }
    const double value = iterations->number_value;
    if (value < 0 || std::floor(value) != value ||
        value > static_cast<double>(std::numeric_limits<unsigned int>::max())) {
      throw std::runtime_error(
          "result JSON: field 'iterations' must be a non-negative integer");
    }
    summary.iterations = static_cast<unsigned int>(value);
  }

  const JsonValue &outputs = require_member(object, "outputs");
  if (outputs.type != JsonValue::Type::Array) {
    throw std::runtime_error("result JSON: field 'outputs' must be an array");
  }
  for (const JsonValue &entry : outputs.array) {
    if (entry.type != JsonValue::Type::String) {
      throw std::runtime_error("result JSON: field 'outputs' entries must be strings");
    }
    summary.outputs.push_back(entry.string_value);
  }

  if (const JsonValue *error = detail::find_member(object, "error")) {
    if (error->type != JsonValue::Type::String) {
      throw std::runtime_error("result JSON: field 'error' must be a string");
    }
    summary.error = error->string_value;
  }

  return summary;
}

ResultSummary result_summary_from_file(const std::string &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("result JSON: cannot open " + path);
  }
  try {
    return result_summary_from_json(input);
  } catch (const std::exception &exception) {
    throw std::runtime_error(path + ": " + exception.what());
  }
}

} // namespace fem
