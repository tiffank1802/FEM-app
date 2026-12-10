#include <fem/project/study_edit.h>

#include <fem/materials/material_card.h>

#include <charconv>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace fem {

namespace {

std::string trim(std::string_view text) {
  const auto is_space = [](char c) {
    return c == ' ' || c == '\t' || c == '\n' || c == '\r';
  };
  while (!text.empty() && is_space(text.front())) {
    text.remove_prefix(1);
  }
  while (!text.empty() && is_space(text.back())) {
    text.remove_suffix(1);
  }
  return std::string(text);
}

StudyEntry &require_study(Project &project, std::string_view study_id) {
  StudyEntry *entry = project.find_study(study_id);
  if (entry == nullptr) {
    throw std::out_of_range("unknown study id: " + std::string(study_id));
  }
  return *entry;
}

std::string require_text(std::string_view text, const char *what) {
  std::string value = trim(text);
  if (value.empty()) {
    throw std::invalid_argument(std::string(what) + " must not be empty");
  }
  return value;
}

/// MaterialCard property for a study material key, or nullptr when the key
/// belongs to a backend-specific vocabulary the card does not know.
const std::string *card_property(std::string_view key) {
  static const std::map<std::string, std::string, std::less<>> aliases = {
      {"E", "young_modulus"},
      {"youngs_modulus", "young_modulus"},
      {"young_modulus", "young_modulus"},
      {"nu", "poisson_ratio"},
      {"poisson_ratio", "poisson_ratio"},
      {"rho", "density"},
      {"density", "density"},
      {"k", "thermal_conductivity"},
      {"thermal_conductivity", "thermal_conductivity"},
      {"cp", "specific_heat"},
      {"specific_heat", "specific_heat"},
      {"dynamic_viscosity", "dynamic_viscosity"},
      {"relative_permittivity", "relative_permittivity"},
      {"relative_permeability", "relative_permeability"},
      {"electric_conductivity", "electric_conductivity"},
  };
  const auto it = aliases.find(key);
  return it == aliases.end() ? nullptr : &it->second;
}

std::string escape_json(std::string_view text) {
  std::string result;
  result.reserve(text.size());
  for (const char c : text) {
    switch (c) {
    case '"':
      result += "\\\"";
      break;
    case '\\':
      result += "\\\\";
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

std::string format_number(double value) {
  char buffer[64];
  const auto result = std::to_chars(buffer, buffer + sizeof(buffer), value);
  if (result.ec != std::errc{}) {
    throw std::runtime_error("cannot format material value");
  }
  return std::string(buffer, result.ptr);
}

/// Validates the "domain" solver material through MaterialCard.
///
/// A value with a unit ("210 GPa") is handed to the card as a string, so the
/// unit is checked and converted. A bare number ("210000") is handed over as a
/// JSON number: the solver vocabulary already fixes its unit, so only the
/// numeric value and the card's range checks (positive E and density,
/// Poisson ratio in (-1, 0.5), ...) apply.
void validate_domain_material(const std::string &group,
                              const std::string &properties) {
  std::ostringstream json;
  json << "{\"name\": \"" << escape_json(group) << "\", \"properties\": {";
  bool first = true;

  std::size_t begin = 0;
  while (begin <= properties.size()) {
    std::size_t end = properties.find(';', begin);
    if (end == std::string::npos) {
      end = properties.size();
    }
    const std::string pair = trim(std::string_view(properties).substr(begin, end - begin));
    begin = end + 1;
    if (pair.empty()) {
      continue;
    }

    const std::size_t separator = pair.find('=');
    if (separator == std::string::npos) {
      throw std::runtime_error("material '" + group + "': property '" + pair +
                               "' is not written as key=value");
    }
    const std::string key = trim(std::string_view(pair).substr(0, separator));
    const std::string value = trim(std::string_view(pair).substr(separator + 1));
    if (key.empty() || value.empty()) {
      throw std::runtime_error("material '" + group + "': property '" + pair +
                               "' has an empty key or value");
    }
    const std::string *property = card_property(key);
    if (property == nullptr) {
      continue; // Backend-specific key, opaque to the card.
    }

    const Quantity quantity = parse_quantity(value);
    if (!first) {
      json << ", ";
    }
    first = false;
    json << '"' << *property << "\": ";
    if (quantity.unit.empty()) {
      json << format_number(quantity.value);
    } else {
      json << '"' << escape_json(value) << '"';
    }
  }
  json << "}}";

  try {
    (void)MaterialCard::from_json(json.str());
  } catch (const std::exception &error) {
    throw std::runtime_error("material '" + group + "': " + error.what());
  }
}

} // namespace

StudyEntry &set_material(Project &project, std::string_view study_id,
                         std::string group, std::string properties) {
  StudyEntry &entry = require_study(project, study_id);
  group = require_text(group, "material group");
  const std::string value = require_text(properties, "material properties");
  if (group == "domain") {
    validate_domain_material(group, value);
  }
  entry.study.materials[group] = value;
  return entry;
}

bool remove_material(Project &project, std::string_view study_id,
                     std::string_view group) {
  StudyEntry &entry = require_study(project, study_id);
  const std::string name = require_text(group, "material group");
  return entry.study.materials.erase(name) > 0;
}

StudyEntry &set_boundary_condition(Project &project, std::string_view study_id,
                                   std::string name, std::string condition) {
  StudyEntry &entry = require_study(project, study_id);
  name = require_text(name, "boundary condition name");
  const std::string value = require_text(condition, "boundary condition");
  entry.study.boundary_conditions[name] = value;
  return entry;
}

bool remove_boundary_condition(Project &project, std::string_view study_id,
                               std::string_view name) {
  StudyEntry &entry = require_study(project, study_id);
  const std::string key = require_text(name, "boundary condition name");
  return entry.study.boundary_conditions.erase(key) > 0;
}

StudyEntry &set_solver_parameter(Project &project, std::string_view study_id,
                                 std::string name, std::string value) {
  StudyEntry &entry = require_study(project, study_id);
  name = require_text(name, "solver parameter name");
  const std::string text = require_text(value, "solver parameter value");
  entry.study.solver_parameters[name] = text;
  return entry;
}

StudyEntry &set_mesh_path(Project &project, std::string_view study_id,
                          std::string path) {
  StudyEntry &entry = require_study(project, study_id);
  entry.study.mesh_path = trim(path);
  return entry;
}

} // namespace fem
