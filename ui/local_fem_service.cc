#include "local_fem_service.h"

#include <fem/io/msh_meta.h>
#include <fem/solvers/linear_elasticity.h>
#include <fem/study/study.h>

#include <filesystem>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

bool is_file(const std::string &path) {
  return !path.empty() && std::filesystem::is_regular_file(path);
}

/// True when the local deal.II backend implements @p module.
bool supported_by_local_backend(const fem::ModuleId module) {
  const fem::LinearElasticity<3> backend;
  return backend.info().supports(module);
}

} // namespace

void LocalFemService::open_step(const std::string &path) {
  mesh_path_ = path;
  if (!is_file(path)) {
    status_ = "Cannot open " + (path.empty() ? std::string("<empty path>") : path) +
              ": file not found";
    return;
  }
  status_ = "Geometry source: " + path;
}

void LocalFemService::select_module(const std::string &module_id) {
  fem::ModuleId module = fem::ModuleId::static_structural;
  try {
    module = fem::module_id_from_string(module_id);
  } catch (const std::invalid_argument &error) {
    status_ = std::string("Unknown module: ") + error.what();
    return;
  }

  if (!supported_by_local_backend(module)) {
    status_ = "Module '" + module_id +
              "' is not supported by the local deal.II backend (available: " +
              fem::to_string(fem::ModuleId::static_structural) + ")";
    return;
  }

  module_ = module;
  status_ = "Module selected: " + module_id;
}

void LocalFemService::generate_mesh() {
  if (mesh_path_.empty()) {
    status_ = "No geometry loaded: open a STEP file first";
    return;
  }
  if (!is_file(mesh_path_)) {
    status_ = "Mesh source not found: " + mesh_path_;
    return;
  }

  try {
    const fem::MeshMeta meta = fem::read_msh_meta(mesh_path_);
    if (meta.material_names.empty() && meta.boundary_names.empty()) {
      status_ = "No MSH groups found in " + mesh_path_ +
                ": meshing a STEP file with Gmsh is a follow-up, open an existing "
                ".msh file for now";
      return;
    }
    std::ostringstream message;
    message << "Mesh metadata from " << mesh_path_ << ": "
            << meta.material_names.size() << " material group(s), "
            << meta.boundary_names.size() << " boundary group(s), unit " << meta.unit
            << ". Gmsh meshing is a follow-up: the existing mesh file is used as-is";
    status_ = message.str();
  } catch (const std::exception &error) {
    status_ = std::string("Cannot read mesh metadata: ") + error.what();
  }
}

void LocalFemService::run_solver() {
  iterations_ = 0;
  output_path_.clear();

  if (mesh_path_.empty()) {
    status_ = "No geometry loaded: open a STEP file first";
    return;
  }
  if (!is_file(mesh_path_)) {
    status_ = "Mesh source not found: " + mesh_path_;
    return;
  }

  try {
    const fem::MeshMeta meta = fem::read_msh_meta(mesh_path_);

    fem::Study study;
    study.module = module_;
    study.mesh_path = mesh_path_;
    study.materials["domain"] = "E=210000;nu=0.3";

    // MeshReader exposes numeric boundary names ("boundary_<id>"), so the
    // user-facing Gmsh names from read_msh_meta are translated into that
    // vocabulary. Carrying the names through MeshReader is a follow-up.
    const auto boundary_name = [&meta](const std::string &wanted) {
      for (const auto &[id, name] : meta.boundary_names) {
        if (name == wanted) {
          return "boundary_" + std::to_string(id);
        }
      }
      throw std::runtime_error("mesh has no boundary named '" + wanted + "'");
    };
    study.boundary_conditions[boundary_name("bottom")] = "fixed";
    study.boundary_conditions[boundary_name("top")] = "traction=100";

    study.solver_parameters["degree"] = "1";
    study.solver_parameters["tolerance"] = "1e-10";

    fem::LinearElasticity<3> solver;
    solver.prepare(study);
    solver.run();

    iterations_ = solver.iterations();
    output_path_ = solver.output_path();
    std::ostringstream message;
    message << "Solved " << fem::to_string(module_) << " in " << iterations_
            << " CG iterations; wrote " << output_path_;
    status_ = message.str();
  } catch (const std::exception &error) {
    status_ = std::string("Solve failed: ") + error.what();
  }
}

std::string LocalFemService::status() const { return status_; }
