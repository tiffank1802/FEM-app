// MPI-parallel acoustic cavity eigenproblem against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_acoustics) on a
// unit cube hex mesh with pressure-release walls:
// - rank 0 computes the serial `Acoustics` reference and writes its VTU,
// - all ranks solve with `ParallelAcoustics` on MPI_COMM_WORLD,
// - rank 0 solves again on MPI_COMM_SELF to check rank independence,
// - rank 0 compares the first three eigenvalues of the three runs.
//
// Tolerances:
// - serial vs parallel: relative 1e-6 on k^2. Both runs solve the same
//   discrete pencil, but the serial backend factorizes with UMFPACK while the
//   parallel shift-invert inner solve uses MUMPS or SuperLU_DIST, and SLEPc's
//   convergence criterion is an absolute residual, so the eigenvalues agree
//   to solver accuracy, not bitwise.
// - 1 rank vs N ranks: relative 1e-5 on k^2; the same SLEPc eigensolver runs
//   on a different partition, factorization and random starting vector. The
//   low cavity modes of the cube are clustered (the second mode is an exactly
//   degenerate triplet), so the computed eigenvalues split by
//   solver-tolerance-sized amounts.

#include <fem/solvers/acoustics.h>
#include <fem/solvers/parallel_acoustics.h>

#include <deal.II/base/mpi.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_out.h>
#include <deal.II/grid/tria.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <numbers>
#include <sstream>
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

/// Values of the VTU <DataArray> called @p name (pressure_mode_1, ...).
std::vector<double> parse_data_array(const std::string &vtu, const std::string &name) {
  const std::string needle = "Name=\"" + name + "\"";
  const auto name_position = vtu.find(needle);
  if (name_position == std::string::npos) {
    throw std::runtime_error("VTU has no data array named '" + name + "'");
  }
  const auto content_begin = vtu.find('>', name_position);
  const auto content_end = vtu.find("</DataArray>", content_begin);
  if (content_begin == std::string::npos || content_end == std::string::npos) {
    throw std::runtime_error("VTU data array '" + name + "' is truncated");
  }

  std::istringstream stream(vtu.substr(content_begin + 1, content_end - content_begin - 1));
  std::vector<double> values;
  double value = 0.0;
  while (stream >> value) {
    values.push_back(value);
  }
  return values;
}

double max_abs(const std::vector<double> &values) {
  double result = 0.0;
  for (const double value : values) {
    result = std::max(result, std::abs(value));
  }
  return result;
}

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  constexpr unsigned int num_modes = 6;
  constexpr unsigned int compared_modes = 3;
  constexpr double speed_of_sound = 343.0;

  // Written below the build directory so the artifacts survive the run.
  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_acoustics_output";
  if (rank == 0) {
    std::filesystem::create_directories(temp);
  }
  MPI_Barrier(comm);

  // Unit cube, hexahedra, 6x6x6 cells: the structured mesh keeps the exact
  // degeneracy of the cube cavity modes (from the second mode on).
  const std::filesystem::path mesh_path = temp / "unit_cube.msh";
  if (rank == 0) {
    dealii::Triangulation<3> cube;
    dealii::GridGenerator::subdivided_hyper_cube(cube, 6);
    std::ofstream output(mesh_path);
    dealii::GridOut().write_msh(cube, output);
  }
  MPI_Barrier(comm);

  fem::Study study;
  study.module = fem::ModuleId::acoustics;
  study.mesh_path = mesh_path.string();
  study.materials["domain"] = "speed_of_sound=" + std::to_string(speed_of_sound);
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["num_modes"] = std::to_string(num_modes);

  // Serial reference on rank 0.
  std::vector<double> serial_eigenvalues;
  if (rank == 0) {
    fem::Study serial_study = study;
    serial_study.solver_parameters["output"] = (temp / "serial.vtu").string();
    fem::Acoustics<3> serial_solver;
    serial_solver.prepare(serial_study);
    serial_solver.run();
    check(serial_solver.status() == "solved", "serial reference solves");
    check(serial_solver.eigenvalues().size() == num_modes,
          "serial reference returns the requested number of modes");
    serial_eigenvalues = serial_solver.eigenvalues();
  }
  serial_eigenvalues = dealii::Utilities::MPI::broadcast(comm, serial_eigenvalues, 0);

  // Parallel solve on the full communicator.
  std::vector<double> world_eigenvalues;
  std::vector<std::string> pvtu_paths;
  {
    fem::Study parallel_study = study;
    parallel_study.solver_parameters["output"] = (temp / "world.vtu").string();

    fem::ParallelAcoustics<3> parallel_solver(comm);
    check(parallel_solver.info().id == "dealii-parallel-acoustics", "backend id");
    check(parallel_solver.info().engine == "dealii", "backend engine");
    check(parallel_solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(parallel_solver.info().supports(fem::ModuleId::acoustics), "backend supports acoustics");
    check(parallel_solver.status() == "idle", "initial status is idle");

    parallel_solver.prepare(parallel_study);
    check(parallel_solver.status() == "prepared", "status after prepare");
    parallel_solver.run();
    check(parallel_solver.status().starts_with("solved"), "status after parallel run");
    check(parallel_solver.eigensolver() == "slepc-krylov-schur-shift-invert",
          "eigensolver is SLEPc Krylov-Schur with shift-invert");
    check(parallel_solver.speed_of_sound() == speed_of_sound,
          "speed of sound is read from the material");

    world_eigenvalues = parallel_solver.eigenvalues();
    check(world_eigenvalues.size() == num_modes,
          "parallel run returns the requested number of modes");
    check(std::is_sorted(world_eigenvalues.begin(), world_eigenvalues.end()),
          "parallel eigenvalues are ascending");
    const std::vector<double> &wavenumbers = parallel_solver.wavenumbers();
    const std::vector<double> &frequencies = parallel_solver.frequencies();
    check(wavenumbers.size() == world_eigenvalues.size(), "one wavenumber per eigenvalue");
    check(frequencies.size() == world_eigenvalues.size(), "one frequency per eigenvalue");
    for (std::size_t i = 0; i < world_eigenvalues.size(); ++i) {
      check(std::isfinite(world_eigenvalues[i]) && world_eigenvalues[i] > 0.0,
            "parallel mode " + std::to_string(i + 1) + " has a strictly positive eigenvalue");
      check(std::abs(wavenumbers[i] - std::sqrt(world_eigenvalues[i])) < 1e-12,
            "parallel mode " + std::to_string(i + 1) + " is k = sqrt(k^2)");
      check(std::abs(frequencies[i] - wavenumbers[i] * speed_of_sound / (2.0 * std::numbers::pi)) <
                1e-9 * frequencies[i],
            "parallel mode " + std::to_string(i + 1) + " is f = k c / (2 pi)");
    }

    pvtu_paths = parallel_solver.mode_output_paths();
    check(pvtu_paths.size() == world_eigenvalues.size(), "one PVTU master per mode");
  }

  // First cavity mode: the unit cube has k^2 = 3 pi^2 for the lowest mode
  // (the second mode is the three-fold degenerate 6 pi^2). P1 elements with a
  // consistent mass overestimate the eigenvalue by about 2%.
  if (!world_eigenvalues.empty()) {
    const double analytical_first = 3.0 * std::numbers::pi * std::numbers::pi;
    check_close(world_eigenvalues[0], analytical_first, 0.05,
                "parallel mode 1 is within 5% of the analytical k^2 = 3 pi^2");
  }

  // Serial vs parallel eigenvalues, for the first compared_modes only: the
  // higher modes of the cube are clustered (degenerate triplets), which is
  // where solver-tolerance differences show up.
  for (std::size_t i = 0; i < std::min({static_cast<std::size_t>(compared_modes),
                                        serial_eigenvalues.size(), world_eigenvalues.size()});
       ++i) {
    check_close(world_eigenvalues[i], serial_eigenvalues[i], 1e-6,
                "parallel mode " + std::to_string(i + 1) + " matches the serial eigenvalue");
  }

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank), on the
  // root process only (SLEPc starts from a random vector).
  std::vector<double> self_eigenvalues;
  if (rank == 0) {
    fem::Study self_study = study;
    self_study.solver_parameters["output"] = (temp / "self.vtu").string();
    fem::ParallelAcoustics<3> self_solver(MPI_COMM_SELF);
    self_solver.prepare(self_study);
    self_solver.run();
    check(self_solver.status().starts_with("solved"), "1-rank solve solves");
    self_eigenvalues = self_solver.eigenvalues();
  }
  self_eigenvalues = dealii::Utilities::MPI::broadcast(comm, self_eigenvalues, 0);
  for (std::size_t i = 0; i < std::min({static_cast<std::size_t>(compared_modes),
                                        self_eigenvalues.size(), world_eigenvalues.size()});
       ++i) {
    check_close(self_eigenvalues[i], world_eigenvalues[i], 1e-5,
                "1-rank and " + std::to_string(n_ranks) + "-rank eigenvalue " +
                    std::to_string(i + 1) + " agree");
  }

  // The PVTU master of mode 1, its pieces and the pressure field.
  if (rank == 0 && !pvtu_paths.empty()) {
    const std::string &master = pvtu_paths.front();
    check(master.ends_with(".pvtu"), "parallel output path is a PVTU record");
    check(std::filesystem::exists(master), "PVTU master record exists");
    const std::string record = read_file(master);
    check(record.find("pressure_mode_1") != std::string::npos,
          "PVTU record has the pressure field");
    check(record.find("frequency_Hz") != std::string::npos, "PVTU record has the frequency field");

    double global_pressure_max = 0.0;
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = std::filesystem::path(master).stem().string() + "_rank" +
                                std::to_string(process) + ".vtu";
      check(record.find(piece) != std::string::npos,
            "PVTU record references piece '" + piece + "'");
      const std::filesystem::path piece_path = std::filesystem::path(master).parent_path() / piece;
      check(std::filesystem::exists(piece_path), "PVTU piece '" + piece + "' exists");
      const std::vector<double> pressure =
          parse_data_array(read_file(piece_path), "pressure_mode_1");
      check(!pressure.empty(), "piece '" + piece + "' has pressure values");
      global_pressure_max = std::max(global_pressure_max, max_abs(pressure));
    }
    // The mode is normalized to max |p| = 1 over all ranks, so the peak may be
    // in any one piece.
    check(std::abs(global_pressure_max - 1.0) < 1e-9,
          "pressure_mode_1 is normalized to max |p| = 1 over all pieces");
  }

  if (rank == 0) {
    std::cout << "[mpi_acoustics] ranks=" << n_ranks << " modes=" << world_eigenvalues.size();
    for (std::size_t i = 0; i < std::min<std::size_t>(compared_modes, world_eigenvalues.size());
         ++i) {
      std::cout << " serial_k2_" << i + 1 << "=" << serial_eigenvalues[i] << " parallel_k2_"
                << i + 1 << "=" << world_eigenvalues[i] << " self_k2_" << i + 1 << "="
                << self_eigenvalues[i];
    }
    std::cout << " pvtu=" << (pvtu_paths.empty() ? std::string() : pvtu_paths.front()) << '\n';
  }

  const int local_failures = failures;
  const int total_failures = dealii::Utilities::MPI::sum(local_failures, comm);
  return total_failures == 0 ? 0 : 1;
}
