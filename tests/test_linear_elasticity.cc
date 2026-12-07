#include <fem/io/mesh_meta_json.h>
#include <fem/io/mesh_reader.h>
#include <fem/solvers/linear_elasticity.h>

#include <deal.II/grid/tria.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>

namespace {

int failures = 0;

void check(const bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

template <typename Function>
void expect_throw(Function &&function, const std::string &needle, const std::string &what) {
  try {
    function();
  } catch (const std::exception &error) {
    const std::string message = error.what();
    if (message.find(needle) == std::string::npos) {
      std::cerr << "FAIL: " << what << ": exception '" << message << "' does not mention '"
                << needle << "'\n";
      ++failures;
    }
    return;
  }
  std::cerr << "FAIL: " << what << ": no exception was thrown\n";
  ++failures;
}

std::string read_file(const std::filesystem::path &path) {
  std::ifstream input(path);
  return std::string(std::istreambuf_iterator<char>(input),
                     std::istreambuf_iterator<char>());
}

} // namespace

int main() {
  const std::filesystem::path fixture_dir = FIXTURE_DIR;
  const std::string mesh_path = (fixture_dir / "3d/plate_from_step.msh").string();
  const std::filesystem::path output_path =
      std::filesystem::temp_directory_path() / "fem_test_linear_elasticity.vtu";

  // MeshReader reports numeric boundary names ("boundary_<id>"); the fixture
  // sidecar carries the Gmsh names. Resolve "bottom"/"top" through the sidecar
  // so the study speaks the same vocabulary as the solver.
  const fem::MeshMeta sidecar =
      fem::read_mesh_meta_json((fixture_dir / "3d/plate_from_step.json").string());
  dealii::Triangulation<3> triangulation;
  fem::MeshReader<3> reader(triangulation);
  const fem::MeshMeta meta = reader.read(mesh_path);

  const auto boundary_name = [&](const std::string &wanted) {
    for (const auto &[id, name] : sidecar.boundary_names) {
      if (name == wanted) {
        const auto found = meta.boundary_names.find(id);
        if (found != meta.boundary_names.end()) {
          return found->second;
        }
      }
    }
    throw std::runtime_error("fixture has no boundary named '" + wanted + "'");
  };

  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = mesh_path;
  study.materials["domain"] = "E=210000;nu=0.3";
  study.boundary_conditions[boundary_name("bottom")] = "fixed";
  study.boundary_conditions[boundary_name("top")] = "traction=100";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["output"] = output_path.string();

  fem::LinearElasticity<3> solver;
  check(solver.info().id == "dealii-elasticity", "backend id");
  check(solver.info().engine == "dealii", "backend engine");
  check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
  check(solver.info().supports(fem::ModuleId::static_structural),
        "backend supports static_structural");
  check(solver.status() == "idle", "initial status is idle");

  solver.prepare(study);
  check(solver.status() == "prepared", "status after prepare");

  solver.run();
  check(solver.status() == "solved", "status after run");
  check(solver.iterations() > 0, "CG took at least one iteration");
  check(solver.iterations() < 1000, "CG converged before the iteration cap");
  check(solver.initial_residual() > 0.0, "initial residual is positive");
  check(std::isfinite(solver.final_residual()), "final residual is finite");
  check(solver.final_residual() <= 1e-8 * solver.initial_residual(),
        "final residual is reduced by at least 1e-8");
  check(solver.output_path() == output_path.string(), "backend reports the VTU path");

  check(std::filesystem::exists(output_path), "VTU file exists");
  check(std::filesystem::file_size(output_path) > 0, "VTU file is not empty");
  const std::string vtu = read_file(output_path);
  check(vtu.find("displacement") != std::string::npos, "VTU has the displacement field");
  check(vtu.find("von_mises") != std::string::npos, "VTU has the von Mises field");

  // Missing domain material: the error lists what the study does provide.
  {
    fem::Study broken = study;
    broken.materials.clear();
    broken.materials["steel"] = "E=210000;nu=0.3";
    expect_throw(
        [&] {
          fem::LinearElasticity<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "domain", "missing domain material");
  }

  // Out-of-range material values are rejected.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "E=210000;nu=0.5";
    expect_throw(
        [&] {
          fem::LinearElasticity<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "Poisson", "invalid Poisson ratio");
  }

  // Boundary names are resolved against the mesh metadata.
  {
    fem::Study broken = study;
    broken.boundary_conditions["does_not_exist"] = "fixed";
    expect_throw(
        [&] {
          fem::LinearElasticity<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "does_not_exist", "unknown boundary name");
  }

  // A backend cannot run before prepare().
  {
    fem::LinearElasticity<3> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  return failures == 0 ? 0 : 1;
}
