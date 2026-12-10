#pragma once

#include <fem/project/project.h>

#include <string>
#include <string_view>

namespace fem {

/// Mutation helpers for the study payload of one project study.
///
/// These are the operations behind the details panel: they validate the
/// input, look the study up by id and change the Study maps in place. They
/// are pure C++ (no Slint), so the UI callbacks and the tests share the same
/// code.
///
/// Error contract shared by every helper:
/// - std::out_of_range when @p study_id is unknown;
/// - std::invalid_argument when a name or a value is empty or only spaces;
/// - std::runtime_error when a "domain" material fails MaterialCard
///   validation (see set_material()).
///
/// The returned reference is invalidated by the next Project mutation that
/// inserts or removes a study, like every other StudyEntry reference.

/// Sets materials[group] = properties.
///
/// The "domain" group is the solver material: its properties are a
/// semicolon-separated list of key=value pairs ("E=210000;nu=0.3"). Every key
/// MaterialCard knows (E/young_modulus, nu/poisson_ratio, rho/density, k/
/// thermal_conductivity, cp/specific_heat, ...) is parsed and range-checked by
/// MaterialCard; a value without a unit is read as a plain number and only
/// range-checked, because the solver vocabulary already fixes the unit
/// (MPa for E, ...). Other keys are backend-specific and stay opaque.
/// Other groups only need a non-empty name and value.
StudyEntry &set_material(Project &project, std::string_view study_id,
                         std::string group, std::string properties);

/// Removes materials[group]. Returns false when the group was not present.
bool remove_material(Project &project, std::string_view study_id,
                     std::string_view group);

/// Sets boundary_conditions[name] = condition.
StudyEntry &set_boundary_condition(Project &project, std::string_view study_id,
                                   std::string name, std::string condition);

/// Removes boundary_conditions[name]. Returns false when it was not present.
bool remove_boundary_condition(Project &project, std::string_view study_id,
                               std::string_view name);

/// Sets solver_parameters[name] = value ("degree", "tolerance", ...).
StudyEntry &set_solver_parameter(Project &project, std::string_view study_id,
                                 std::string name, std::string value);

/// Sets the mesh path of the study. An empty path clears it.
StudyEntry &set_mesh_path(Project &project, std::string_view study_id,
                          std::string path);

} // namespace fem
