#include <fem/api/workbench_service.h>

#include <fem/io/json.h>
#include <fem/modules/module_catalog.h>

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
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

JsonValue parse_input(const std::string &input) {
  return detail::JsonParser(input).parse_document();
}

void require_object(const JsonValue &value) {
  if (value.type != JsonValue::Type::Object) {
    throw std::runtime_error("input must be a JSON object");
  }
}

const JsonValue &require_member(const JsonValue &object, const char *key) {
  const JsonValue *member = detail::find_member(object, key);
  if (member == nullptr) {
    throw std::runtime_error(std::string("missing field '") + key + "'");
  }
  return *member;
}

std::string require_string(const JsonValue &object, const char *key) {
  const JsonValue &value = require_member(object, key);
  if (value.type != JsonValue::Type::String) {
    throw std::runtime_error(std::string("field '") + key + "' must be a string");
  }
  return value.string_value;
}

std::string optional_string(const JsonValue &object, const char *key) {
  const JsonValue *member = detail::find_member(object, key);
  if (member == nullptr) {
    return {};
  }
  if (member->type != JsonValue::Type::String) {
    throw std::runtime_error(std::string("field '") + key + "' must be a string");
  }
  return member->string_value;
}

/// Runs a handler body and turns every exception into an error result, so no
/// error crosses the registry boundary as an exception.
template <typename Function> CommandResult guard(const char *command, Function &&function) {
  try {
    return {true, function(), ""};
  } catch (const std::exception &exception) {
    return {false, "", std::string(command) + ": " + exception.what()};
  }
}

CommandInfo command_info(std::string id, std::string summary, std::string category,
                         const bool read_only, std::string input_schema,
                         std::string output_schema = R"({"type":"object"})") {
  CommandInfo info;
  info.id = std::move(id);
  info.summary = std::move(summary);
  info.category = std::move(category);
  info.read_only = read_only;
  info.input_schema = std::move(input_schema);
  info.output_schema = std::move(output_schema);
  return info;
}

bool has_study_name(const Project &project, const std::string &name,
                    std::string_view ignore_id = {}) {
  for (const auto &entry : project.studies()) {
    if (entry.name == name && entry.id != ignore_id) {
      return true;
    }
  }
  return false;
}

std::string study_summary_json(const StudyEntry &entry, const std::string &active_study) {
  std::ostringstream out;
  out << "{\"id\": \"" << escape_json(entry.id) << "\", \"name\": \"" << escape_json(entry.name)
      << "\", \"module\": \"" << escape_json(to_string(entry.module))
      << "\", \"active\": " << (entry.id == active_study ? "true" : "false") << '}';
  return out.str();
}

std::string studies_json(const Project &project) {
  std::ostringstream out;
  out << '[';
  for (std::size_t i = 0; i < project.studies().size(); ++i) {
    if (i != 0) {
      out << ", ";
    }
    out << study_summary_json(project.studies()[i], project.active_study());
  }
  out << ']';
  return out.str();
}

std::string studies_document_json(const Project &project) {
  return "{\"active_study\": \"" + escape_json(project.active_study()) +
         "\", \"studies\": " + studies_json(project) + "}";
}

std::string info_json(const Project &project, const std::string &path) {
  std::ostringstream out;
  out << "{\"name\": \"" << escape_json(project.name()) << "\", \"path\": \""
      << escape_json(path) << "\", \"active_study\": \""
      << escape_json(project.active_study()) << "\", \"study_count\": "
      << project.studies().size() << ", \"studies\": " << studies_json(project) << '}';
  return out.str();
}

} // namespace

WorkbenchService::WorkbenchService() { register_commands(); }

CommandResult WorkbenchService::run(const std::string &id,
                                    const std::string &input_json) const {
  return commands_.run(id, input_json);
}

void WorkbenchService::register_commands() {
  commands_.register_command(
      command_info(
          "project.create", "Create a new project", "project", false,
          R"({"type":"object","required":["name"],"properties":{"name":{"type":"string"},"path":{"type":"string"}}})"),
      [this](const std::string &input) { return project_create(input); });

  commands_.register_command(
      command_info(
          "project.open", "Open a project from a JSON file", "project", false,
          R"({"type":"object","required":["path"],"properties":{"path":{"type":"string"}}})"),
      [this](const std::string &input) { return project_open(input); });

  commands_.register_command(
      command_info(
          "project.save", "Save the project to its path or to the given path", "project",
          false,
          R"({"type":"object","properties":{"path":{"type":"string"}}})"),
      [this](const std::string &input) { return project_save(input); });

  commands_.register_command(
      command_info(
          "project.rename", "Rename the open project", "project", false,
          R"({"type":"object","required":["name"],"properties":{"name":{"type":"string"}}})"),
      [this](const std::string &input) { return project_rename(input); });

  commands_.register_command(
      command_info("project.info", "Describe the open project", "project", true, "{}"),
      [this](const std::string &input) { return project_info(input); });

  commands_.register_command(
      command_info(
          "study.create", "Add a study to the project", "study", false,
          R"({"type":"object","required":["name","module"],"properties":{"name":{"type":"string"},"module":{"type":"string"}}})"),
      [this](const std::string &input) { return study_create(input); });

  commands_.register_command(
      command_info(
          "study.clone", "Duplicate a study under a new name", "study", false,
          R"({"type":"object","required":["id"],"properties":{"id":{"type":"string"}}})"),
      [this](const std::string &input) { return study_clone(input); });

  commands_.register_command(
      command_info(
          "study.rename", "Rename a study", "study", false,
          R"({"type":"object","required":["id","name"],"properties":{"id":{"type":"string"},"name":{"type":"string"}}})"),
      [this](const std::string &input) { return study_rename(input); });

  commands_.register_command(
      command_info(
          "study.delete", "Remove a study", "study", false,
          R"({"type":"object","required":["id"],"properties":{"id":{"type":"string"}}})"),
      [this](const std::string &input) { return study_delete(input); });

  commands_.register_command(
      command_info(
          "study.activate", "Select the active study", "study", false,
          R"({"type":"object","required":["id"],"properties":{"id":{"type":"string"}}})"),
      [this](const std::string &input) { return study_activate(input); });

  commands_.register_command(
      command_info("study.list", "List the studies and the active one", "study", true, "{}"),
      [this](const std::string &input) { return study_list(input); });
}

CommandResult WorkbenchService::project_create(const std::string &input) {
  return guard("project.create", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string name = require_string(document, "name");
    project_ = Project(name);
    path_ = optional_string(document, "path");
    return project_.to_json();
  });
}

CommandResult WorkbenchService::project_open(const std::string &input) {
  return guard("project.open", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string path = require_string(document, "path");
    Project opened = Project::from_json(path);
    project_ = std::move(opened);
    path_ = path;
    return project_.to_json();
  });
}

CommandResult WorkbenchService::project_save(const std::string &input) {
  return guard("project.save", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string requested = optional_string(document, "path");
    const std::string target = requested.empty() ? path_ : requested;
    if (target.empty()) {
      throw std::runtime_error(
          "no project path: pass 'path' or open/create the project with one");
    }

    std::ofstream output(target);
    if (!output) {
      throw std::runtime_error("cannot write " + target);
    }
    output << project_.to_json();
    output.close();
    if (!output) {
      throw std::runtime_error("failed to write " + target);
    }

    path_ = target;
    return "{\"path\": \"" + escape_json(path_) + "\"}";
  });
}

CommandResult WorkbenchService::project_rename(const std::string &input) {
  return guard("project.rename", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    project_.set_name(require_string(document, "name"));
    return "{\"name\": \"" + escape_json(project_.name()) + "\"}";
  });
}

CommandResult WorkbenchService::project_info(const std::string &input) {
  return guard("project.info", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    return info_json(project_, path_);
  });
}

CommandResult WorkbenchService::study_create(const std::string &input) {
  return guard("study.create", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string name = require_string(document, "name");
    const ModuleId module = module_id_from_string(require_string(document, "module"));
    const StudyEntry &entry = project_.add_study(name, module);
    return study_summary_json(entry, project_.active_study());
  });
}

CommandResult WorkbenchService::study_clone(const std::string &input) {
  return guard("study.clone", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string id = require_string(document, "id");

    const StudyEntry *source = project_.find_study(id);
    if (source == nullptr) {
      throw std::runtime_error("unknown study id: " + id);
    }
    // add_study can reallocate the study vector: copy what is needed first.
    const std::string base = source->name + " copy";
    const ModuleId module = source->module;
    const Study payload = source->study;

    std::string name = base;
    for (int suffix = 2; has_study_name(project_, name); ++suffix) {
      name = base + " " + std::to_string(suffix);
    }

    StudyEntry &copy = project_.add_study(name, module);
    copy.study = payload;
    return study_summary_json(copy, project_.active_study());
  });
}

CommandResult WorkbenchService::study_rename(const std::string &input) {
  return guard("study.rename", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string id = require_string(document, "id");
    const std::string name = require_string(document, "name");

    StudyEntry *entry = project_.find_study(id);
    if (entry == nullptr) {
      throw std::runtime_error("unknown study id: " + id);
    }
    if (name.empty()) {
      throw std::runtime_error("study name must not be empty");
    }
    if (has_study_name(project_, name, id)) {
      throw std::runtime_error("duplicate study name: " + name);
    }

    entry->name = name;
    return study_summary_json(*entry, project_.active_study());
  });
}

CommandResult WorkbenchService::study_delete(const std::string &input) {
  return guard("study.delete", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string id = require_string(document, "id");
    if (!project_.remove_study(id)) {
      throw std::runtime_error("unknown study id: " + id);
    }
    return "{\"deleted\": \"" + escape_json(id) + "\", \"active_study\": \"" +
           escape_json(project_.active_study()) + "\"}";
  });
}

CommandResult WorkbenchService::study_activate(const std::string &input) {
  return guard("study.activate", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    project_.set_active_study(require_string(document, "id"));
    return "{\"active_study\": \"" + escape_json(project_.active_study()) + "\"}";
  });
}

CommandResult WorkbenchService::study_list(const std::string &input) {
  return guard("study.list", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    return studies_document_json(project_);
  });
}

} // namespace fem
