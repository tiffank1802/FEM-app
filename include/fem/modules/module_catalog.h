#pragma once

#include <string>
#include <vector>

namespace fem {

/// Simulation modules exposed by the workbench.
///
/// This is the product-level catalogue, not a solver registry: a module may be
/// planned or a prototype. The solver backends implement them separately.
enum class ModuleId {
  static_structural,
  modal,
  thermal,
  cfd,
  electromagnetics,
  acoustics,
  multiphysics,
  optimization,
};

/// Implementation status, independent from the physics feasibility.
enum class ModuleStatus {
  prototype,
  planned,
};

struct ModuleStep {
  std::string title;
  std::string subtitle;
};

struct ModuleInfo {
  ModuleId id;
  std::string name;
  std::string category;
  ModuleStatus status;
  std::vector<ModuleStep> steps;
};

/// The module catalogue, in display order.
const std::vector<ModuleInfo> &module_catalog();

/// Look up one module. Throws std::out_of_range when it is absent.
const ModuleInfo &module_info(ModuleId id);

std::string to_string(ModuleId id);
std::string to_string(ModuleStatus status);

/// Parse a module id produced by to_string(). Throws std::invalid_argument
/// when the string is unknown.
ModuleId module_id_from_string(const std::string &id);

} // namespace fem
