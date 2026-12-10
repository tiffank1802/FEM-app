#include <fem/api/workbench_service.h>

#include <fem/io/json.h>
#include <fem/io/msh_meta.h>
#include <fem/materials/material_card.h>
#include <fem/modules/module_catalog.h>
#include <fem/results/result_summary.h>

#include <charconv>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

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

std::string string_array_json(const std::vector<std::string> &values) {
  std::ostringstream out;
  out << '[';
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (i != 0) {
      out << ", ";
    }
    out << '"' << escape_json(values[i]) << '"';
  }
  out << ']';
  return out.str();
}

std::string string_map_json(const std::map<std::string, std::string> &values) {
  std::ostringstream out;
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
  return out.str();
}

std::string name_map_json(const std::map<unsigned int, std::string> &names) {
  std::ostringstream out;
  out << '{';
  bool first = true;
  for (const auto &[id, name] : names) {
    if (!first) {
      out << ", ";
    }
    first = false;
    out << '"' << id << "\": \"" << escape_json(name) << '"';
  }
  out << '}';
  return out.str();
}

/// Builds the MaterialCard document ({"name": ..., "properties": {...}}) from
/// a command's properties object. Numbers are SI values, strings carry a unit,
/// exactly as MaterialCard::from_json() documents.
std::string material_card_json(const std::string &name, const JsonValue &properties) {
  std::ostringstream out;
  out << "{\"name\": \"" << escape_json(name) << "\", \"properties\": {";
  bool first = true;
  for (const auto &[property, value] : properties.object) {
    if (!first) {
      out << ", ";
    }
    first = false;
    out << '"' << escape_json(property) << "\": ";
    if (value.type == JsonValue::Type::Number) {
      char buffer[64];
      const auto result = std::to_chars(buffer, buffer + sizeof(buffer), value.number_value);
      if (result.ec != std::errc{}) {
        throw std::runtime_error("cannot format material value");
      }
      out << std::string(buffer, result.ptr);
    } else if (value.type == JsonValue::Type::String) {
      out << '"' << escape_json(value.string_value) << '"';
    } else {
      throw std::runtime_error("property '" + property + "' must be a number or a string");
    }
  }
  out << "}}";
  return out.str();
}

std::string module_steps_json(const ModuleInfo &info) {
  std::ostringstream out;
  out << '[';
  for (std::size_t i = 0; i < info.steps.size(); ++i) {
    if (i != 0) {
      out << ", ";
    }
    out << "{\"title\": \"" << escape_json(info.steps[i].title) << "\", \"subtitle\": \""
        << escape_json(info.steps[i].subtitle) << "\"}";
  }
  out << ']';
  return out.str();
}

/// Solver parameter vocabulary of one module.
///
/// `common` keys are understood by every backend; `module` lists the extra
/// keys the solvers of that module read from Study::solver_parameters.
struct SolverParameterSchema {
  std::vector<std::string> common;
  std::vector<std::string> module;
};

SolverParameterSchema solver_parameter_schema(ModuleId id) {
  SolverParameterSchema schema{
      {"degree", "max_iterations", "output", "tolerance"},
      {},
  };
  switch (id) {
  case ModuleId::static_structural:
    schema.module = {"body_force", "load_steps", "source"};
    break;
  case ModuleId::modal:
    schema.module = {"eigensolver", "num_modes", "source"};
    break;
  case ModuleId::thermal:
    schema.module = {"max_linear_iterations", "relaxation", "source"};
    break;
  case ModuleId::cfd:
    schema.module = {"inflow", "max_linear_iterations", "relaxation_factor"};
    break;
  case ModuleId::electromagnetics:
    schema.module = {"conductor_material", "current_density", "num_modes"};
    break;
  case ModuleId::acoustics:
    schema.module = {"num_modes"};
    break;
  case ModuleId::multiphysics:
    schema.module = {"fluid_subdomain",    "max_coupling_iterations", "radiation_max_iterations",
                     "radiation_tolerance", "relaxation_factor",      "solid_subdomain"};
    break;
  case ModuleId::optimization:
    schema.module = {"seed"};
    break;
  }
  return schema;
}

/// Verification evidence known for one module.
///
/// This is the documented static matrix: `labels` are the CTest labels of the
/// verification targets and `cases` are the reference cases under
/// tests/verification. Planned modules have no cases yet.
struct VerificationInfo {
  std::vector<std::string> labels;
  std::vector<std::string> cases;
};

VerificationInfo verification_info(ModuleId id) {
  switch (id) {
  case ModuleId::static_structural:
    return {{"structural"},
            {"lame_quad", "lame_simplex", "mms_elasticity_quad", "mms_elasticity_simplex",
             "tension_patch"}};
  case ModuleId::thermal:
    return {{"thermal"},
            {"conduction_quad", "conduction_simplex", "mms_heat_quad", "mms_heat_simplex"}};
  default:
    return {{}, {}};
  }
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

  commands_.register_command(
      command_info(
          "result.summary", "Summarise a sidecar result document", "result", true,
          R"({"type":"object","required":["path"],"properties":{"path":{"type":"string"}}})"),
      [this](const std::string &input) { return result_summary(input); });

  commands_.register_command(
      command_info(
          "mesh.inspect", "Inspect the groups and counts of a Gmsh MSH file", "mesh", true,
          R"({"type":"object","required":["path"],"properties":{"path":{"type":"string"}}})"),
      [this](const std::string &input) { return mesh_inspect(input); });

  commands_.register_command(
      command_info(
          "material.assign", "Assign a validated material card to a mesh group", "material",
          false,
          R"({"type":"object","required":["study","group","material","properties"],"properties":{"study":{"type":"string"},"group":{"type":"string"},"material":{"type":"string"},"properties":{"type":"object"}}})"),
      [this](const std::string &input) { return material_assign(input); });

  commands_.register_command(
      command_info(
          "bc.edit", "Create, update or delete a boundary condition", "boundary", false,
          R"({"type":"object","required":["study","boundary","condition"],"properties":{"study":{"type":"string"},"boundary":{"type":"string"},"condition":{"type":["string","null"]}}})"),
      [this](const std::string &input) { return bc_edit(input); });

  commands_.register_command(
      command_info(
          "solver.schema", "Workflow steps and solver parameter keys of a module", "solver",
          true,
          R"({"type":"object","required":["module"],"properties":{"module":{"type":"string"}}})"),
      [this](const std::string &input) { return solver_schema(input); });

  commands_.register_command(
      command_info(
          "verification.status", "Catalogue status and verification cases of a module",
          "verification", true,
          R"({"type":"object","required":["module"],"properties":{"module":{"type":"string"}}})"),
      [this](const std::string &input) { return verification_status(input); });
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

CommandResult WorkbenchService::result_summary(const std::string &input) {
  return guard("result.summary", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string path = require_string(document, "path");
    const ResultSummary summary = result_summary_from_file(path);

    std::ostringstream out;
    out << "{\"path\": \"" << escape_json(path) << "\", \"study\": \""
        << escape_json(summary.study) << "\", \"backend\": \""
        << escape_json(summary.backend) << "\", \"status\": \""
        << escape_json(summary.status) << '"';
    if (summary.iterations) {
      out << ", \"iterations\": " << *summary.iterations;
    }
    out << ", \"outputs\": " << string_array_json(summary.outputs) << ", \"error\": \""
        << escape_json(summary.error) << "\"}";
    return out.str();
  });
}

CommandResult WorkbenchService::mesh_inspect(const std::string &input) {
  return guard("mesh.inspect", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string path = require_string(document, "path");

    std::size_t element_count = 0;
    const MeshMeta meta = read_msh_meta(path, "mm", &element_count);

    std::ostringstream out;
    out << "{\"path\": \"" << escape_json(path) << "\", \"source\": \""
        << escape_json(meta.source) << "\", \"unit\": \"" << escape_json(meta.unit)
        << "\", \"element_count\": " << element_count
        << ", \"material_count\": " << meta.material_names.size()
        << ", \"boundary_count\": " << meta.boundary_names.size()
        << ", \"materials\": " << name_map_json(meta.material_names)
        << ", \"boundaries\": " << name_map_json(meta.boundary_names) << '}';
    return out.str();
  });
}

CommandResult WorkbenchService::material_assign(const std::string &input) {
  return guard("material.assign", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string study_id = require_string(document, "study");
    const std::string group = require_string(document, "group");
    const std::string material = require_string(document, "material");
    const JsonValue &properties = require_member(document, "properties");
    if (properties.type != JsonValue::Type::Object) {
      throw std::runtime_error("field 'properties' must be an object");
    }
    if (group.empty()) {
      throw std::runtime_error("group must not be empty");
    }

    StudyEntry *entry = project_.find_study(study_id);
    if (entry == nullptr) {
      throw std::runtime_error("unknown study id: " + study_id);
    }

    const MaterialCard card = MaterialCard::from_json(material_card_json(material, properties));

    // The card JSON keeps the material name and its SI-normalised properties
    // together in the opaque study materials map, so it can be read back with
    // MaterialCard::from_json().
    entry->study.materials[group] = card.to_json();

    std::ostringstream out;
    out << "{\"study\": \"" << escape_json(study_id) << "\", \"group\": \""
        << escape_json(group) << "\", \"material\": \"" << escape_json(card.name())
        << "\", \"materials\": " << string_map_json(entry->study.materials) << '}';
    return out.str();
  });
}

CommandResult WorkbenchService::bc_edit(const std::string &input) {
  return guard("bc.edit", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const std::string study_id = require_string(document, "study");
    const std::string boundary = require_string(document, "boundary");
    const JsonValue &condition = require_member(document, "condition");

    StudyEntry *entry = project_.find_study(study_id);
    if (entry == nullptr) {
      throw std::runtime_error("unknown study id: " + study_id);
    }
    if (boundary.empty()) {
      throw std::runtime_error("boundary name must not be empty");
    }

    std::ostringstream out;
    out << "{\"study\": \"" << escape_json(study_id) << "\", \"boundary\": \""
        << escape_json(boundary) << "\", ";

    if (condition.type == JsonValue::Type::Null) {
      if (entry->study.boundary_conditions.erase(boundary) == 0) {
        throw std::runtime_error("unknown boundary condition: " + boundary);
      }
      out << "\"action\": \"deleted\", ";
    } else {
      if (condition.type != JsonValue::Type::String) {
        throw std::runtime_error("field 'condition' must be a string or null");
      }
      if (condition.string_value.empty()) {
        throw std::runtime_error("condition must not be empty (pass null to delete)");
      }
      const bool existed = entry->study.boundary_conditions.count(boundary) != 0;
      entry->study.boundary_conditions[boundary] = condition.string_value;
      out << "\"action\": \"" << (existed ? "updated" : "created") << "\", \"condition\": \""
          << escape_json(condition.string_value) << "\", ";
    }

    out << "\"boundary_conditions\": " << string_map_json(entry->study.boundary_conditions)
        << '}';
    return out.str();
  });
}

CommandResult WorkbenchService::solver_schema(const std::string &input) {
  return guard("solver.schema", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const ModuleId id = module_id_from_string(require_string(document, "module"));
    const ModuleInfo &info = module_info(id);
    const SolverParameterSchema schema = solver_parameter_schema(id);

    std::ostringstream out;
    out << "{\"module\": \"" << escape_json(to_string(id)) << "\", \"name\": \""
        << escape_json(info.name) << "\", \"status\": \""
        << escape_json(to_string(info.status)) << "\", \"steps\": "
        << module_steps_json(info) << ", \"parameters\": {\"common\": "
        << string_array_json(schema.common) << ", \"module\": "
        << string_array_json(schema.module) << "}}";
    return out.str();
  });
}

CommandResult WorkbenchService::verification_status(const std::string &input) {
  return guard("verification.status", [&] {
    const JsonValue document = parse_input(input);
    require_object(document);
    const ModuleId id = module_id_from_string(require_string(document, "module"));
    const ModuleInfo &info = module_info(id);
    const VerificationInfo verification = verification_info(id);

    std::ostringstream out;
    out << "{\"module\": \"" << escape_json(to_string(id)) << "\", \"name\": \""
        << escape_json(info.name) << "\", \"status\": \""
        << escape_json(to_string(info.status)) << "\", \"verification\": {\"labels\": "
        << string_array_json(verification.labels) << ", \"cases\": "
        << string_array_json(verification.cases) << "}}";
    return out.str();
  });
}

} // namespace fem
