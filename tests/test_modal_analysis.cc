#include <fem/io/mesh_meta_json.h>
#include <fem/io/mesh_reader.h>
#include <fem/solvers/modal_analysis.h>

#include <deal.II/base/mpi.h>
#include <deal.II/grid/tria.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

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
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

} // namespace

int main(int argc, char *argv[]) {
  dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);

  const std::filesystem::path fixture_dir = FIXTURE_DIR;
  const std::string mesh_path = (fixture_dir / "3d/plate_from_step.msh").string();

  // MeshReader reports numeric boundary names ("boundary_<id>"); the fixture
  // sidecar carries the Gmsh names. Resolve them through the sidecar so the
  // study speaks the same vocabulary as the solver.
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

  const auto output_path = [](const std::string &name) {
    return std::filesystem::temp_directory_path() / name;
  };

  // The plate fixture is 100 x 60 x 10 mm, meshed with tetrahedra. Every node
  // lies on a boundary face, so with all six faces clamped degree 1 is fully
  // constrained and degree 2 is the lowest meaningful all-fixed model.
  fem::Study study;
  study.module = fem::ModuleId::modal;
  study.mesh_path = mesh_path;
  study.materials["domain"] = "E=210000;nu=0.3;rho=7.85e-9";
  for (const char *name : {"bottom", "top", "x_min", "x_max", "y_min", "y_max"}) {
    study.boundary_conditions[boundary_name(name)] = "fixed";
  }
  study.solver_parameters["degree"] = "2";
  study.solver_parameters["num_modes"] = "5";
  study.solver_parameters["output"] = output_path("fem_test_modal.vtu").string();

  fem::ModalAnalysis<3> solver;
  check(solver.info().id == "dealii-modal", "backend id");
  check(solver.info().engine == "dealii", "backend engine");
  check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
  check(solver.info().supports(fem::ModuleId::modal), "backend supports modal");
  check(!solver.info().supports(fem::ModuleId::thermal), "backend does not claim thermal");
  check(solver.status() == "idle", "initial status is idle");

  // All nodes are on the clamped boundary: degree 1 has no free dof and the
  // backend has to report that instead of handing an empty problem to SLEPc.
  {
    fem::Study overconstrained = study;
    overconstrained.solver_parameters["degree"] = "1";
    expect_throw(
        [&] {
          fem::ModalAnalysis<3> backend;
          backend.prepare(overconstrained);
          backend.run();
        },
        "free degrees of freedom", "fully clamped P1 plate has no free dofs");
  }

  solver.prepare(study);
  check(solver.status() == "prepared", "status after prepare");

  solver.run();
  check(solver.status().starts_with("solved"), "status after run reports a solve");
  check(solver.status().find("Hz") != std::string::npos,
        "status reports the first frequency in Hz");
  check(solver.eigensolver() == "slepc-krylov-schur-shift-invert",
        "eigensolver is SLEPc Krylov-Schur with shift-invert");

  const std::vector<double> &frequencies = solver.frequencies();
  const std::vector<double> &eigenvalues = solver.eigenvalues();
  check(frequencies.size() == 5, "the requested number of modes is returned");
  check(eigenvalues.size() == frequencies.size(), "one eigenvalue per frequency");
  for (std::size_t i = 0; i < frequencies.size(); ++i) {
    check(std::isfinite(frequencies[i]) && frequencies[i] > 0.0,
          "mode " + std::to_string(i + 1) + " has a strictly positive frequency");
    check(std::abs(frequencies[i] - std::sqrt(std::max(eigenvalues[i], 0.0)) /
                                        (2.0 * std::numbers::pi)) < 1e-9 * frequencies[i],
          "mode " + std::to_string(i + 1) + " is f = sqrt(lambda) / (2 pi)");
    if (i > 0) {
      check(frequencies[i] > frequencies[i - 1],
            "mode " + std::to_string(i + 1) + " is above mode " + std::to_string(i));
    }
  }

  check(solver.mode_output_paths().size() == frequencies.size(), "one VTU file per mode");
  for (const std::string &path : solver.mode_output_paths()) {
    check(std::filesystem::exists(path), "mode VTU file exists: " + path);
    const std::string vtu = read_file(path);
    check(vtu.find("displacement") != std::string::npos,
          "mode VTU has the displacement field: " + path);
    check(vtu.find("frequency_Hz") != std::string::npos,
          "mode VTU has the frequency field: " + path);
  }

  // Reference 1, p-convergence of the clamped plate: the fixture is coarse
  // (three node layers through the thickness), so a thin-plate formula is not
  // a meaningful absolute reference. A conforming Galerkin method gives
  // eigenvalues from above and the degree-3 space contains the degree-2 one,
  // so f1(degree 3) <= f1(degree 2), and the relative change measures the
  // discretisation error. Tolerance 5%: the measured change is ~1.7%.
  {
    fem::Study finer = study;
    finer.solver_parameters["degree"] = "3";
    finer.solver_parameters["output"] = output_path("fem_test_modal_p3.vtu").string();
    fem::ModalAnalysis<3> backend;
    backend.prepare(finer);
    backend.run();
    const double coarse = frequencies.front();
    const double fine = backend.frequencies().front();
    check(fine <= coarse * (1.0 + 1e-6), "degree 3 lowers the first frequency");
    check(std::abs(fine - coarse) / fine <= 0.05,
          "first clamped mode converges under p-refinement (P2 " + std::to_string(coarse) +
              " Hz, P3 " + std::to_string(fine) + " Hz)");
  }

  // Reference 2, cantilever first bending mode against Euler-Bernoulli:
  // f1 = (beta1^2 / 2 pi) sqrt(E I / (rho A L^4)) with beta1 = 1.8751 for a
  // clamped-free beam. The 3D solid is stiffer than the beam (constrained
  // anticlastic curvature across the 60 mm width) while shear deformation
  // lowers it, and the P2 tet mesh adds discretisation error: tolerance 5%.
  // The measured value is ~855 Hz, 2.3% above the 835.4 Hz beam estimate.
  {
    fem::Study cantilever;
    cantilever.module = fem::ModuleId::modal;
    cantilever.mesh_path = mesh_path;
    cantilever.materials["domain"] = "E=210000;nu=0.3;rho=7.85e-9";
    cantilever.boundary_conditions[boundary_name("x_min")] = "fixed";
    cantilever.solver_parameters["degree"] = "2";
    cantilever.solver_parameters["num_modes"] = "4";
    cantilever.solver_parameters["output"] = output_path("fem_test_modal_cantilever.vtu").string();
    fem::ModalAnalysis<3> backend;
    backend.prepare(cantilever);
    backend.run();

    constexpr double youngs_modulus = 210000.0; // MPa
    constexpr double density = 7.85e-9;         // t/mm^3
    constexpr double length = 100.0;            // mm
    constexpr double width = 60.0;              // mm
    constexpr double thickness = 10.0;          // mm
    constexpr double area = width * thickness;
    constexpr double inertia = width * thickness * thickness * thickness / 12.0;
    constexpr double beta1 = 1.875104068711961;
    const double euler_bernoulli =
        beta1 * beta1 / (2.0 * std::numbers::pi) *
        std::sqrt(youngs_modulus * inertia / (density * area * length * length * length * length));
    const double relative =
        std::abs(backend.frequencies().front() - euler_bernoulli) / euler_bernoulli;
    check(relative <= 0.05, "cantilever first bending mode matches Euler-Bernoulli (FE " +
                                std::to_string(backend.frequencies().front()) + " Hz, analytical " +
                                std::to_string(euler_bernoulli) + " Hz, relative " +
                                std::to_string(relative) + ")");
  }

  // A modal study has no load: traction boundary conditions are rejected.
  {
    fem::Study broken = study;
    broken.boundary_conditions[boundary_name("top")] = "traction=100";
    expect_throw(
        [&] {
          fem::ModalAnalysis<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "traction", "traction is rejected in a modal study");
  }

  // Unknown material properties are rejected, with the supported ones listed.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "E=210000;nu=0.3;damping=0.01";
    expect_throw(
        [&] {
          fem::ModalAnalysis<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown property", "unknown material property");
  }

  // Missing domain material.
  {
    fem::Study broken = study;
    broken.materials.clear();
    broken.materials["steel"] = "E=210000;nu=0.3;rho=7.85e-9";
    expect_throw(
        [&] {
          fem::ModalAnalysis<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "domain", "missing domain material");
  }

  // Out-of-range Poisson ratio.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "E=210000;nu=0.5;rho=7.85e-9";
    expect_throw(
        [&] {
          fem::ModalAnalysis<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "Poisson", "invalid Poisson ratio");
  }

  // Non-positive density.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "E=210000;nu=0.3;rho=0";
    expect_throw(
        [&] {
          fem::ModalAnalysis<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "density", "non-positive density");
  }

  // Asking for more modes than free dofs is rejected.
  {
    fem::Study broken = study;
    broken.solver_parameters["num_modes"] = "100000";
    expect_throw(
        [&] {
          fem::ModalAnalysis<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "num_modes", "too many requested modes");
  }

  // A modal backend does not accept another module's study.
  {
    fem::Study broken = study;
    broken.module = fem::ModuleId::thermal;
    expect_throw(
        [&] {
          fem::ModalAnalysis<3> backend;
          backend.prepare(broken);
        },
        "does not support module", "wrong module");
  }

  // A backend cannot run before prepare().
  {
    fem::ModalAnalysis<3> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  return failures == 0 ? 0 : 1;
}
