#include <fem/project/project.h>

#include <fem/io/json.h>

#include <fstream>
#include <initializer_list>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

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

void write_string_map(std::ostream &out, const std::map<std::string, std::string> &values) {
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
    throw std::runtime_error(std::string("project JSON: ") + what + " must be an object");
  }
  return value;
}

const JsonValue &require_member(const JsonValue &object, const char *key) {
  const JsonValue *member = detail::find_member(object, key);
  if (member == nullptr) {
    throw std::runtime_error(std::string("project JSON: missing field '") + key + "'");
  }
  return *member;
}

std::string require_string(const JsonValue &object, const char *key) {
  const JsonValue &value = require_member(object, key);
  if (value.type != JsonValue::Type::String) {
    throw std::runtime_error(std::string("project JSON: field '") + key + "' must be a string");
  }
  return value.string_value;
}

std::string optional_string(const JsonValue &object, const char *key,
                            const std::string &fallback = {}) {
  const JsonValue *member = detail::find_member(object, key);
  if (member == nullptr) {
    return fallback;
  }
  if (member->type != JsonValue::Type::String) {
    throw std::runtime_error(std::string("project JSON: field '") + key + "' must be a string");
  }
  return member->string_value;
}

std::map<std::string, std::string> read_string_map(const JsonValue &object, const char *key) {
  const JsonValue *member = detail::find_member(object, key);
  if (member == nullptr) {
    return {};
  }
  if (member->type != JsonValue::Type::Object) {
    throw std::runtime_error(std::string("project JSON: field '") + key + "' must be an object");
  }
  std::map<std::string, std::string> result;
  for (const auto &[name, value] : member->object) {
    if (value.type != JsonValue::Type::String) {
      throw std::runtime_error(std::string("project JSON: field '") + key + "." + name +
                               "' must be a string");
    }
    result.emplace(name, value.string_value);
  }
  return result;
}

void reject_unknown_fields(const JsonValue &object,
                           std::initializer_list<std::string_view> allowed,
                           const char *context) {
  for (const auto &[key, value] : object.object) {
    (void)value;
    bool known = false;
    for (const std::string_view name : allowed) {
      if (key == name) {
        known = true;
        break;
      }
    }
    if (!known) {
      throw std::runtime_error(std::string("project JSON: unknown field '") + key +
                               "' in " + context);
    }
  }
}

} // namespace

Project::Project(std::string name) { set_name(std::move(name)); }

void Project::set_name(std::string name) {
  if (name.empty()) {
    throw std::invalid_argument("project name must not be empty");
  }
  name_ = std::move(name);
}

const StudyEntry *Project::find_study(std::string_view id) const {
  for (const auto &entry : studies_) {
    if (std::string_view(entry.id) == id) {
      return &entry;
    }
  }
  return nullptr;
}

StudyEntry *Project::find_study(std::string_view id) {
  for (auto &entry : studies_) {
    if (std::string_view(entry.id) == id) {
      return &entry;
    }
  }
  return nullptr;
}

std::string Project::next_study_id() const {
  for (std::size_t suffix = 1;; ++suffix) {
    std::string candidate = "study-" + std::to_string(suffix);
    if (find_study(candidate) == nullptr) {
      return candidate;
    }
  }
}

StudyEntry &Project::add_study(std::string name, ModuleId module) {
  if (name.empty()) {
    throw std::invalid_argument("study name must not be empty");
  }
  for (const auto &entry : studies_) {
    if (entry.name == name) {
      throw std::invalid_argument("duplicate study name: " + name);
    }
  }

  StudyEntry entry;
  entry.id = next_study_id();
  entry.name = std::move(name);
  entry.module = module;
  entry.study.module = module;

  studies_.push_back(std::move(entry));
  if (active_study_.empty()) {
    active_study_ = studies_.back().id;
  }
  return studies_.back();
}

bool Project::remove_study(std::string_view id) {
  for (auto it = studies_.begin(); it != studies_.end(); ++it) {
    if (std::string_view(it->id) != id) {
      continue;
    }
    const bool was_active = it->id == active_study_;
    studies_.erase(it);
    if (was_active) {
      active_study_ = studies_.empty() ? std::string{} : studies_.front().id;
    }
    return true;
  }
  return false;
}

void Project::set_active_study(std::string_view id) {
  if (id.empty()) {
    active_study_.clear();
    return;
  }
  if (find_study(id) == nullptr) {
    throw std::out_of_range("unknown study id: " + std::string(id));
  }
  active_study_ = std::string(id);
}

std::string Project::to_json() const {
  std::ostringstream out;
  out << "{\n";
  out << "  \"name\": \"" << escape_json(name_) << "\",\n";
  out << "  \"active_study\": \"" << escape_json(active_study_) << "\",\n";
  out << "  \"studies\": [";
  for (std::size_t i = 0; i < studies_.size(); ++i) {
    const StudyEntry &entry = studies_[i];
    out << (i == 0 ? "\n" : ",\n");
    out << "    {\n";
    out << "      \"id\": \"" << escape_json(entry.id) << "\",\n";
    out << "      \"name\": \"" << escape_json(entry.name) << "\",\n";
    out << "      \"module\": \"" << escape_json(to_string(entry.module)) << "\",\n";
    out << "      \"study\": {\n";
    out << "        \"mesh_path\": \"" << escape_json(entry.study.mesh_path) << "\",\n";
    out << "        \"materials\": ";
    write_string_map(out, entry.study.materials);
    out << ",\n";
    out << "        \"boundary_conditions\": ";
    write_string_map(out, entry.study.boundary_conditions);
    out << ",\n";
    out << "        \"solver_parameters\": ";
    write_string_map(out, entry.study.solver_parameters);
    out << "\n      }\n";
    out << "    }";
  }
  if (!studies_.empty()) {
    out << '\n';
  }
  out << "  ]\n}\n";
  return out.str();
}

Project Project::from_json(std::istream &input) {
  std::ostringstream buffer;
  buffer << input.rdbuf();
  if (input.bad()) {
    throw std::runtime_error("project JSON: failed to read input");
  }

  const JsonValue document = detail::JsonParser(buffer.str()).parse_document();
  const JsonValue &object = require_object(document, "top-level value");
  reject_unknown_fields(object, {"name", "active_study", "studies"}, "project");

  Project project;
  const std::string name = require_string(object, "name");
  if (name.empty()) {
    throw std::runtime_error("project JSON: project name must not be empty");
  }
  project.set_name(name);

  const JsonValue &studies = require_member(object, "studies");
  if (studies.type != JsonValue::Type::Array) {
    throw std::runtime_error("project JSON: field 'studies' must be an array");
  }

  for (const JsonValue &item : studies.array) {
    const JsonValue &entry_object = require_object(item, "study entry");
    reject_unknown_fields(entry_object, {"id", "name", "module", "study"}, "study entry");

    StudyEntry entry;
    entry.id = require_string(entry_object, "id");
    entry.name = require_string(entry_object, "name");
    if (entry.id.empty()) {
      throw std::runtime_error("project JSON: study id must not be empty");
    }
    if (entry.name.empty()) {
      throw std::runtime_error("project JSON: study name must not be empty");
    }
    if (project.find_study(entry.id) != nullptr) {
      throw std::runtime_error("project JSON: duplicate study id '" + entry.id + "'");
    }
    for (const auto &existing : project.studies_) {
      if (existing.name == entry.name) {
        throw std::runtime_error("project JSON: duplicate study name '" + entry.name + "'");
      }
    }

    const std::string module_id = require_string(entry_object, "module");
    try {
      entry.module = module_id_from_string(module_id);
    } catch (const std::invalid_argument &error) {
      throw std::runtime_error(std::string("project JSON: ") + error.what());
    }
    entry.study.module = entry.module;

    const JsonValue &study_object =
        require_object(require_member(entry_object, "study"), "study");
    reject_unknown_fields(study_object,
                          {"mesh_path", "materials", "boundary_conditions",
                           "solver_parameters"},
                          "study");
    entry.study.mesh_path = optional_string(study_object, "mesh_path");
    entry.study.materials = read_string_map(study_object, "materials");
    entry.study.boundary_conditions = read_string_map(study_object, "boundary_conditions");
    entry.study.solver_parameters = read_string_map(study_object, "solver_parameters");

    project.studies_.push_back(std::move(entry));
  }

  project.active_study_ = optional_string(object, "active_study");
  if (!project.active_study_.empty() && project.find_study(project.active_study_) == nullptr) {
    throw std::runtime_error("project JSON: active_study '" + project.active_study_ +
                             "' does not match a study");
  }
  return project;
}

Project Project::from_json(const std::string &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("project JSON: cannot open " + path);
  }
  try {
    return from_json(input);
  } catch (const std::exception &exception) {
    throw std::runtime_error(path + ": " + exception.what());
  }
}

} // namespace fem
