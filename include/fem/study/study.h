#pragma once

#include <fem/modules/module_catalog.h>

#include <map>
#include <ostream>
#include <string>

namespace fem {

/// A minimal, serialisable description of one simulation study.
///
/// The study is the hand-over point between the workbench and a solver
/// backend: it names the module, the mesh, the materials, the boundary
/// conditions and the backend-specific solver parameters.
///
/// Map keys are the user-facing names taken from the mesh metadata (material
/// and boundary names); values stay opaque strings so that the same study can
/// be handed to engines with different parameter vocabularies.
struct Study {
  ModuleId module = ModuleId::static_structural;
  std::string mesh_path;
  std::map<std::string, std::string> materials;
  std::map<std::string, std::string> boundary_conditions;
  std::map<std::string, std::string> solver_parameters;

  /// Returns true when the study can be handed to a backend.
  /// On failure, writes a human-readable reason to @p error.
  bool validate(std::ostream &error) const;
};

inline bool Study::validate(std::ostream &error) const {
  if (mesh_path.empty()) {
    error << "study mesh path is empty\n";
    return false;
  }
  if (materials.empty()) {
    error << "study has no materials\n";
    return false;
  }

  const auto entries_valid = [&error](const auto &entries, const char *what) {
    for (const auto &[name, value] : entries) {
      if (name.empty()) {
        error << what << " has an empty name\n";
        return false;
      }
      if (value.empty()) {
        error << what << " '" << name << "' has an empty value\n";
        return false;
      }
    }
    return true;
  };

  if (!entries_valid(materials, "material")) {
    return false;
  }
  if (!entries_valid(boundary_conditions, "boundary condition")) {
    return false;
  }
  if (!entries_valid(solver_parameters, "solver parameter")) {
    return false;
  }
  return true;
}

} // namespace fem
