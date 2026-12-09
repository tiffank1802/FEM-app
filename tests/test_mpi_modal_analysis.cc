// MPI-parallel modal analysis against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_modal) on the 3D
// plate fixture with every boundary clamped:
// - rank 0 computes the serial `ModalAnalysis` reference,
// - all ranks solve with `ParallelModalAnalysis` on MPI_COMM_WORLD,
// - the root process solves again on MPI_COMM_SELF to check rank independence,
// - rank 0 compares the first three frequencies of the three runs.
//
// The clamped plate has a dense low spectrum and SLEPc sizes its Krylov basis
// from the number of requested modes, so 15 modes are requested to converge
// the first three, which are the ones compared.
//
// Tolerances:
// - serial vs parallel: relative 1e-6. Both paths hand the same discrete
//   pencil to SLEPc (the parallel free block is exactly the serial condensed
//   block), but with different LU factorizations (UMFPACK in the serial run vs
//   MUMPS/SuperLU_DIST inside PETSc), different starting vectors and SLEPc's
//   absolute residual tolerance, so the frequencies agree to solver accuracy,
//   not bitwise.
// - 1 rank vs N ranks: relative 1e-5 on the compared frequencies; the same
//   SLEPc eigensolver runs on a different partition, factorization and random
//   starting vector, which is only converged to the solver tolerance.

#include <fem/io/mesh_meta_json.h>
#include <fem/io/mesh_reader.h>
#include <fem/solvers/modal_analysis.h>
#include <fem/solvers/parallel_modal_analysis.h>

#include <deal.II/base/mpi.h>
#include <deal.II/grid/tria.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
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

void check_close(const double value, const double reference, const double relative_tolerance,
                 const std::string &what) {
  const double scale = std::max(std::abs(reference), std::numeric_limits<double>::min());
  const double relative_error = std::abs(value - reference) / scale;
  if (!(relative_error <= relative_tolerance)) {
    std::cerr << "FAIL: " << what << ": value " << value << " vs reference " << reference
              << " (relative error " << relative_error << " > " << relative_tolerance << ")\n";
    ++failures;
  }
}

std::string read_file(const std::filesystem::path &path) {
  std::ifstream input(path);
  if (!input) {
    throw std::runtime_error("cannot open '" + path.string() + "'");
  }
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  constexpr unsigned int num_modes = 15;
  constexpr unsigned int compared_modes = 3;
  const std::filesystem::path fixture_dir = FIXTURE_DIR;
  const std::string mesh_path = (fixture_dir / "3d/plate_from_step.msh").string();
  // Written below the build directory so the artifacts survive the run.
  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_modal_output";
  std::filesystem::create_directories(temp);

  // MeshReader reports numeric boundary names ("boundary_<id>"); the fixture
  // sidecar carries the Gmsh names. Resolve them through the sidecar so the
  // study speaks the same vocabulary as the serial solver test.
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
  study.module = fem::ModuleId::modal;
  study.mesh_path = mesh_path;
  study.materials["domain"] = "E=210000;nu=0.3;rho=7.85e-9";
  for (const char *name : {"bottom", "top", "x_min", "x_max", "y_min", "y_max"}) {
    study.boundary_conditions[boundary_name(name)] = "fixed";
  }
  study.solver_parameters["degree"] = "2";
  study.solver_parameters["num_modes"] = std::to_string(num_modes);

  // Serial reference on rank 0.
  std::vector<double> serial_frequencies;
  if (rank == 0) {
    fem::Study serial_study = study;
    serial_study.solver_parameters["output"] = (temp / "fem_test_mpi_modal_serial.vtu").string();
    fem::ModalAnalysis<3> serial_solver;
    serial_solver.prepare(serial_study);
    serial_solver.run();
    check(serial_solver.status().starts_with("solved"), "serial reference solves");
    check(serial_solver.frequencies().size() == num_modes,
          "serial reference returns the requested number of modes");
    serial_frequencies = serial_solver.frequencies();
  }
  serial_frequencies = dealii::Utilities::MPI::broadcast(comm, serial_frequencies, 0);

  // Parallel solve on the full communicator.
  std::vector<double> world_frequencies;
  std::string pvtu_path;
  {
    fem::Study parallel_study = study;
    parallel_study.solver_parameters["output"] = (temp / "fem_test_mpi_modal_world.vtu").string();

    fem::ParallelModalAnalysis<3> parallel_solver(comm);
    check(parallel_solver.info().id == "dealii-parallel-modal", "backend id");
    check(parallel_solver.info().engine == "dealii", "backend engine");
    check(parallel_solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(parallel_solver.info().supports(fem::ModuleId::modal), "backend supports modal");
    check(parallel_solver.status() == "idle", "initial status is idle");

    parallel_solver.prepare(parallel_study);
    check(parallel_solver.status() == "prepared", "status after prepare");
    parallel_solver.run();
    check(parallel_solver.status().starts_with("solved"), "status after parallel run");
    check(parallel_solver.eigensolver() == "slepc-krylov-schur-shift-invert",
          "eigensolver is SLEPc Krylov-Schur with shift-invert");

    world_frequencies = parallel_solver.frequencies();
    check(world_frequencies.size() == num_modes,
          "parallel run returns the requested number of modes");
    const std::vector<double> &eigenvalues = parallel_solver.eigenvalues();
    check(eigenvalues.size() == world_frequencies.size(), "one eigenvalue per frequency");
    for (std::size_t i = 0; i < world_frequencies.size(); ++i) {
      check(std::isfinite(world_frequencies[i]) && world_frequencies[i] > 0.0,
            "parallel mode " + std::to_string(i + 1) + " has a strictly positive frequency");
      check(std::abs(world_frequencies[i] -
                     std::sqrt(std::max(eigenvalues[i], 0.0)) / (2.0 * std::numbers::pi)) <
                1e-9 * world_frequencies[i],
            "parallel mode " + std::to_string(i + 1) + " is f = sqrt(lambda) / (2 pi)");
      if (i > 0) {
        check(world_frequencies[i] > world_frequencies[i - 1],
              "parallel mode " + std::to_string(i + 1) + " is above mode " + std::to_string(i));
      }
    }

    const std::vector<std::string> &paths = parallel_solver.mode_output_paths();
    check(paths.size() == world_frequencies.size(), "one PVTU master per mode");
    if (rank == 0 && !paths.empty()) {
      pvtu_path = paths.front();
    }
  }

  // Serial vs parallel frequencies, for the first compared_modes only: the
  // higher modes of the clamped plate are too clustered (and SLEPc's absolute
  // tolerance too loose) for a cross-implementation comparison.
  for (std::size_t i = 0; i < std::min({static_cast<std::size_t>(compared_modes),
                                        serial_frequencies.size(), world_frequencies.size()});
       ++i) {
    check_close(world_frequencies[i], serial_frequencies[i], 1e-6,
                "parallel mode " + std::to_string(i + 1) + " matches the serial frequency");
  }

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank). The
  // solve runs on the root process only: SLEPc starts from a random vector,
  // so an independent solve on every rank could land on a different Ritz
  // value of a clustered spectrum.
  std::vector<double> self_frequencies;
  if (rank == 0) {
    fem::Study self_study = study;
    self_study.solver_parameters["output"] = (temp / "fem_test_mpi_modal_self.vtu").string();
    fem::ParallelModalAnalysis<3> self_solver(MPI_COMM_SELF);
    self_solver.prepare(self_study);
    self_solver.run();
    check(self_solver.status().starts_with("solved"), "1-rank solve solves");
    self_frequencies = self_solver.frequencies();
  }
  self_frequencies = dealii::Utilities::MPI::broadcast(comm, self_frequencies, 0);
  for (std::size_t i = 0; i < std::min({static_cast<std::size_t>(compared_modes),
                                        self_frequencies.size(), world_frequencies.size()});
       ++i) {
    check_close(self_frequencies[i], world_frequencies[i], 1e-5,
                "1-rank and " + std::to_string(n_ranks) + "-rank frequency " +
                    std::to_string(i + 1) + " agree");
  }

  // The PVTU master of mode 1 and its pieces.
  if (rank == 0) {
    check(pvtu_path.ends_with(".pvtu"), "parallel output path is a PVTU record");
    check(std::filesystem::exists(pvtu_path), "PVTU master record exists");
    const std::string record = read_file(pvtu_path);
    check(record.find("displacement") != std::string::npos,
          "PVTU record has the displacement field");
    check(record.find("frequency_Hz") != std::string::npos, "PVTU record has the frequency field");
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = std::filesystem::path(pvtu_path).stem().string() + "_rank" +
                                std::to_string(process) + ".vtu";
      check(record.find(piece) != std::string::npos,
            "PVTU record references piece '" + piece + "'");
      check(std::filesystem::exists(std::filesystem::path(pvtu_path).parent_path() / piece),
            "PVTU piece '" + piece + "' exists");
    }

    std::cout << "[mpi_modal] ranks=" << n_ranks << " modes=" << world_frequencies.size();
    for (std::size_t i = 0; i < compared_modes; ++i) {
      std::cout << " serial_f" << i + 1 << "=" << serial_frequencies[i] << " parallel_f" << i + 1
                << "=" << world_frequencies[i] << " self_f" << i + 1 << "=" << self_frequencies[i];
    }
    std::cout << " pvtu=" << pvtu_path << '\n';
  }

  const int local_failures = failures;
  const int total_failures = dealii::Utilities::MPI::sum(local_failures, comm);
  return total_failures == 0 ? 0 : 1;
}
