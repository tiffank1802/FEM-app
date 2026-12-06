#pragma once

#include <map>
#include <ostream>
#include <string>

namespace fem {

/// Metadata attached to an imported mesh.
///
/// The unit is explicit because deal.II is unit-agnostic: the same mesh in
/// millimetres and in metres describes different physical problems.
struct MeshMeta {
  std::string source;
  std::string unit = "mm";
  std::map<unsigned int, std::string> boundary_names;
  std::map<unsigned int, std::string> material_names;

  /// Returns true when the metadata is internally consistent.
  /// On failure, writes a human-readable reason to @p error.
  bool validate(std::ostream &error) const;
};

inline bool MeshMeta::validate(std::ostream &error) const {
  if (source.empty()) {
    error << "mesh source is empty\n";
    return false;
  }
  if (unit != "mm" && unit != "m") {
    error << "unit must be 'mm' or 'm', got '" << unit << "'\n";
    return false;
  }
  for (const auto &[id, name] : boundary_names) {
    if (name.empty()) {
      error << "boundary " << id << " has an empty name\n";
      return false;
    }
  }
  for (const auto &[id, name] : material_names) {
    if (name.empty()) {
      error << "material " << id << " has an empty name\n";
      return false;
    }
  }
  return true;
}

} // namespace fem
