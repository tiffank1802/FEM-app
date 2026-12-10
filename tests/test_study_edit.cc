#include <fem/project/study_edit.h>

#include <iostream>
#include <stdexcept>
#include <string>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

template <typename Function>
void check_throws(Function &&function, const char *what, const std::string &needle) {
  try {
    function();
  } catch (const std::exception &exception) {
    const std::string message = exception.what();
    if (message.find(needle) == std::string::npos) {
      std::cerr << "FAIL: " << what << " (message: " << message << ")\n";
      ++failures;
    }
    return;
  }
  std::cerr << "FAIL: " << what << " (no exception)\n";
  ++failures;
}

const std::string &material(const fem::StudyEntry &entry, const std::string &group) {
  return entry.study.materials.at(group);
}

} // namespace

int main() {
  fem::Project project("Edits");
  const std::string study_id =
      project.add_study("Static structural 1", fem::ModuleId::static_structural).id;
  const std::string other_id = project.add_study("Thermal 1", fem::ModuleId::thermal).id;

  // --- materials ----------------------------------------------------------
  {
    fem::StudyEntry &entry =
        fem::set_material(project, study_id, "domain", "E=210000;nu=0.3");
    check(material(entry, "domain") == "E=210000;nu=0.3", "a domain material is stored");
    check(project.find_study(other_id)->study.materials.empty(),
          "editing one study leaves the other untouched");

    fem::set_material(project, study_id, "domain", "young_modulus=210 GPa; poisson_ratio=0.3");
    check(material(*project.find_study(study_id), "domain") ==
              "young_modulus=210 GPa; poisson_ratio=0.3",
          "a material is overwritten");

    fem::set_material(project, study_id, "steel", "whatever the backend understands");
    check(material(*project.find_study(study_id), "steel") ==
              "whatever the backend understands",
          "a non-domain group only needs a non-empty value");

    check(fem::remove_material(project, study_id, "steel"), "remove_material removes");
    check(!fem::remove_material(project, study_id, "steel"),
          "removing twice reports false");
  }

  // Invalid material input never reaches the model.
  {
    const std::string before = material(*project.find_study(study_id), "domain");
    check_throws([&] { fem::set_material(project, study_id, "domain", "E=bogus"); },
                 "a non-numeric value is rejected", "missing numeric value");
    check_throws([&] { fem::set_material(project, study_id, "domain", "nu=0.9"); },
                 "a Poisson ratio outside (-1, 0.5) is rejected", "Poisson ratio");
    check_throws([&] { fem::set_material(project, study_id, "domain", "E=-1"); },
                 "a negative Young's modulus is rejected", "must be positive");
    check_throws([&] { fem::set_material(project, study_id, "domain", "density=0"); },
                 "a zero density is rejected", "must be positive");
    check_throws([&] { fem::set_material(project, study_id, "domain", "E=210 furlongs"); },
                 "an unknown unit is rejected", "unknown unit");
    check_throws([&] { fem::set_material(project, study_id, "domain", "E"); },
                 "a pair without '=' is rejected", "key=value");
    check_throws([&] { fem::set_material(project, study_id, "", "E=1"); },
                 "an empty material group is rejected", "must not be empty");
    check_throws([&] { fem::set_material(project, study_id, "domain", "  "); },
                 "empty properties are rejected", "must not be empty");
    check(material(*project.find_study(study_id), "domain") == before,
          "a rejected material leaves the study unchanged");
  }

  // --- boundary conditions ------------------------------------------------
  {
    fem::StudyEntry &entry =
        fem::set_boundary_condition(project, study_id, "bottom", "fixed");
    check(entry.study.boundary_conditions.at("bottom") == "fixed",
          "a boundary condition is stored");

    fem::set_boundary_condition(project, study_id, "bottom", "traction=100");
    check(project.find_study(study_id)->study.boundary_conditions.at("bottom") ==
              "traction=100",
          "a boundary condition is overwritten");

    check(fem::remove_boundary_condition(project, study_id, "bottom"),
          "remove_boundary_condition removes");
    check(!fem::remove_boundary_condition(project, study_id, "bottom"),
          "removing twice reports false");
    check_throws(
        [&] { fem::set_boundary_condition(project, study_id, "", "fixed"); },
        "an empty boundary name is rejected", "must not be empty");
    check_throws(
        [&] { fem::set_boundary_condition(project, study_id, "top", ""); },
        "an empty boundary condition is rejected", "must not be empty");
  }

  // --- solver parameters --------------------------------------------------
  {
    fem::set_solver_parameter(project, study_id, "degree", "2");
    fem::set_solver_parameter(project, study_id, "tolerance", "1e-8");
    const fem::StudyEntry *entry = project.find_study(study_id);
    check(entry->study.solver_parameters.at("degree") == "2", "degree is stored");
    check(entry->study.solver_parameters.at("tolerance") == "1e-8",
          "tolerance is stored");

    fem::set_solver_parameter(project, study_id, "degree", "3");
    check(project.find_study(study_id)->study.solver_parameters.at("degree") == "3",
          "a solver parameter is overwritten");
    check_throws([&] { fem::set_solver_parameter(project, study_id, "degree", ""); },
                 "an empty solver value is rejected", "must not be empty");
  }

  // --- mesh path ----------------------------------------------------------
  {
    fem::set_mesh_path(project, study_id, " fixtures/3d/plate_from_step.msh ");
    check(project.find_study(study_id)->study.mesh_path ==
              "fixtures/3d/plate_from_step.msh",
          "the mesh path is stored trimmed");
    fem::set_mesh_path(project, study_id, "");
    check(project.find_study(study_id)->study.mesh_path.empty(),
          "an empty mesh path clears the field");
  }

  // --- unknown study id ---------------------------------------------------
  {
    const std::string unknown = "study-404";
    check_throws([&] { fem::set_material(project, unknown, "domain", "E=1"); },
                 "set_material rejects an unknown study", "unknown study id");
    check_throws([&] { fem::remove_material(project, unknown, "domain"); },
                 "remove_material rejects an unknown study", "unknown study id");
    check_throws(
        [&] { fem::set_boundary_condition(project, unknown, "top", "fixed"); },
        "set_boundary_condition rejects an unknown study", "unknown study id");
    check_throws([&] { fem::remove_boundary_condition(project, unknown, "top"); },
                 "remove_boundary_condition rejects an unknown study",
                 "unknown study id");
    check_throws([&] { fem::set_solver_parameter(project, unknown, "degree", "1"); },
                 "set_solver_parameter rejects an unknown study", "unknown study id");
    check_throws([&] { fem::set_mesh_path(project, unknown, "mesh.msh"); },
                 "set_mesh_path rejects an unknown study", "unknown study id");
  }

  return failures == 0 ? 0 : 1;
}
