// MPI-parallel steady heat conduction against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_heat_transfer):
// - rank 0 computes the serial `HeatTransfer` reference on the plate fixture
//   and writes its VTU,
// - all ranks solve with `ParallelHeatTransfer` on MPI_COMM_WORLD,
// - every rank solves again on MPI_COMM_SELF to check rank independence,
// - the temperature L2 norm of the serial reference (read back from the VTU
//   nodal values) is compared with the parallel DoF-vector norm.
//
// Tolerances:
// - serial vs parallel temperature L2 norm: relative 1e-5. Both solvers
//   converge the relative residual to 1e-12 (`tolerance` in the study) but use
//   different preconditioners (SSOR vs BoomerAMG) and orderings, so the
//   computed fields agree to solver accuracy, not bitwise.
// - 1 rank vs N ranks: relative 1e-8 on the temperature L2 norm; the same
//   PETSc solver runs on a different partition.

#include <fem/io/mesh_meta_json.h>
#include <fem/io/mesh_reader.h>
#include <fem/solvers/heat_transfer.h>
#include <fem/solvers/parallel_heat_transfer.h>

#include <deal.II/base/mpi.h>
#include <deal.II/base/utilities.h>
#include <deal.II/grid/tria.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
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

/// Values of the VTU <DataArray> called @p name (temperature, ...).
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

/// Coordinates of the VTU <Points> array, three components per point.
std::vector<double> parse_points(const std::string &vtu) {
  const auto points_begin = vtu.find("<Points>");
  const auto array_begin =
      points_begin == std::string::npos ? points_begin : vtu.find("<DataArray", points_begin);
  if (array_begin == std::string::npos) {
    throw std::runtime_error("VTU has no <Points> data array");
  }
  const auto content_begin = vtu.find('>', array_begin);
  const auto content_end = vtu.find("</DataArray>", content_begin);
  if (content_begin == std::string::npos || content_end == std::string::npos) {
    throw std::runtime_error("VTU <Points> data array is truncated");
  }

  std::istringstream stream(vtu.substr(content_begin + 1, content_end - content_begin - 1));
  std::vector<double> values;
  double value = 0.0;
  while (stream >> value) {
    values.push_back(value);
  }
  return values;
}

/// Euclidean norm of the temperature DoF vector recovered from a serial VTU.
///
/// DataOut repeats shared vertices once per cell, so the nodal values are
/// deduplicated by coordinate (rounded to 1e-9 mm) before summing. Repeated
/// points must carry the same temperature.
double temperature_l2_norm_from_vtu(const std::filesystem::path &vtu_path,
                                   const double expected_gradient) {
  const std::string vtu = read_file(vtu_path);
  const std::vector<double> points = parse_points(vtu);
  const std::vector<double> temperature = parse_data_array(vtu, "temperature");
  if (points.size() != 3 * temperature.size()) {
    throw std::runtime_error("VTU has no 3d point per temperature value in '" + vtu_path.string() +
                             "'");
  }

  std::map<std::array<long long, 3>, double> nodal;
  double max_profile_error = 0.0;
  for (std::size_t i = 0; i < temperature.size(); ++i) {
    const std::array<long long, 3> key{{std::llround(points[3 * i] * 1e9),
                                       std::llround(points[3 * i + 1] * 1e9),
                                       std::llround(points[3 * i + 2] * 1e9)}};
    const auto [entry, inserted] = nodal.emplace(key, temperature[i]);
    if (!inserted && std::abs(entry->second - temperature[i]) > 1e-6) {
      throw std::runtime_error("inconsistent temperature at a shared point in '" +
                               vtu_path.string() + "'");
    }
    // bottom fixed at 0, top flux q, k = 1: T(z) = q * z (z in mm here).
    max_profile_error = std::max(max_profile_error,
                                 std::abs(temperature[i] - expected_gradient * points[3 * i + 2]));
  }

  check(max_profile_error < 1e-6,
        "serial reference follows T(z) = " + std::to_string(expected_gradient) +
            " * z, largest error " + std::to_string(max_profile_error));

  double square = 0.0;
  for (const auto &[point, value] : nodal) {
    (void)point;
    square += value * value;
  }
  return std::sqrt(square);
}

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  const std::filesystem::path fixture_dir = FIXTURE_DIR;
  const std::string mesh_path = (fixture_dir / "3d/plate_from_step.msh").string();
  // Written below the build directory so the artifacts survive the run.
  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_heat_transfer_output";
  std::filesystem::create_directories(temp);

  // MeshReader reports numeric boundary names ("boundary_<id>"); the fixture
  // sidecar carries the Gmsh names. Resolve "bottom"/"top" through the sidecar
  // so the study speaks the same vocabulary as the serial solver test.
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

  constexpr double flux = 10.0;  // W/m^2
  constexpr double conductivity = 1.0; // W/m/K
  constexpr double thickness = 10.0;   // mm
  // For the millimetre fixture, T(z) = (q / k) * z with z in mm.
  constexpr double expected_gradient = flux / conductivity;

  fem::Study study;
  study.module = fem::ModuleId::thermal;
  study.mesh_path = mesh_path;
  study.materials["domain"] = "thermal_conductivity=" + std::to_string(conductivity);
  study.boundary_conditions[boundary_name("bottom")] = "fixed";
  study.boundary_conditions[boundary_name("top")] = "flux=" + std::to_string(flux);
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["tolerance"] = "1e-12";

  // Serial reference on rank 0.
  const std::filesystem::path serial_output = temp / "fem_test_mpi_heat_transfer_serial.vtu";
  double serial_norm = 0.0;
  if (rank == 0) {
    try {
      fem::Study serial_study = study;
      serial_study.solver_parameters["output"] = serial_output.string();
      fem::HeatTransfer<3> serial_solver;
      serial_solver.prepare(serial_study);
      serial_solver.run();
      check(serial_solver.status() == "solved", "serial reference solves");
      serial_norm = temperature_l2_norm_from_vtu(serial_output, expected_gradient);
      check(serial_norm > 0.0, "serial reference has a positive temperature norm");
    } catch (const std::exception &error) {
      std::cerr << "FAIL: serial reference threw: " << error.what() << '\n';
      ++failures;
    }
  }
  serial_norm = dealii::Utilities::MPI::broadcast(comm, serial_norm, 0);

  // Parallel solve on the full communicator.
  const std::filesystem::path parallel_output = temp / "fem_test_mpi_heat_transfer_world.vtu";
  double world_norm = 0.0;
  std::string pvtu_path;
  unsigned int world_iterations = 0;
  double world_initial_residual = 0.0;
  double world_final_residual = 0.0;
  {
    fem::Study parallel_study = study;
    parallel_study.solver_parameters["output"] = parallel_output.string();

    fem::ParallelHeatTransfer<3> parallel_solver(comm);
    check(parallel_solver.info().id == "dealii-parallel-thermal", "backend id");
    check(parallel_solver.info().engine == "dealii", "backend engine");
    check(parallel_solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(parallel_solver.info().supports(fem::ModuleId::thermal), "backend supports thermal");
    check(parallel_solver.status() == "idle", "initial status is idle");

    parallel_solver.prepare(parallel_study);
    check(parallel_solver.status() == "prepared", "status after prepare");
    parallel_solver.run();
    check(parallel_solver.status() == "solved", "status after parallel run");
    check(parallel_solver.iterations() > 0, "parallel CG took at least one iteration");
    check(parallel_solver.iterations() < 1000, "parallel CG converged before the cap");
    check(parallel_solver.initial_residual() > 0.0, "parallel initial residual is positive");
    check(std::isfinite(parallel_solver.final_residual()), "parallel final residual is finite");
    check(parallel_solver.final_residual() <= 1e-11 * parallel_solver.initial_residual(),
          "parallel residual is reduced to the requested tolerance");
    check(parallel_solver.temperature_l2_norm() > 0.0,
          "parallel temperature norm is positive");

    world_norm = parallel_solver.temperature_l2_norm();
    pvtu_path = parallel_solver.output_path();
    world_iterations = parallel_solver.iterations();
    world_initial_residual = parallel_solver.initial_residual();
    world_final_residual = parallel_solver.final_residual();
  }

  check_close(world_norm, serial_norm, 1e-5,
              "parallel temperature L2 norm matches the serial reference");

  // The parallel PVTU master record and its pieces.
  check(pvtu_path.ends_with(".pvtu"), "parallel output path is a PVTU record");
  if (rank == 0) {
    check(std::filesystem::exists(pvtu_path), "PVTU master record exists");
    const std::string record = read_file(pvtu_path);
    check(record.find("temperature") != std::string::npos,
          "PVTU record has the temperature field");
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = std::filesystem::path(pvtu_path).stem().string() + "_rank" +
                                std::to_string(process) + ".vtu";
      check(record.find(piece) != std::string::npos,
            "PVTU record references piece '" + piece + "'");
      check(std::filesystem::exists(std::filesystem::path(pvtu_path).parent_path() / piece),
            "PVTU piece '" + piece + "' exists");
    }
  }

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
  double self_norm = 0.0;
  {
    fem::Study self_study = study;
    self_study.solver_parameters["output"] =
        (temp / ("fem_test_mpi_heat_transfer_self_" + std::to_string(rank) + ".vtu")).string();
    fem::ParallelHeatTransfer<3> self_solver(MPI_COMM_SELF);
    self_solver.prepare(self_study);
    self_solver.run();
    check(self_solver.status() == "solved", "1-rank solve solves");
    self_norm = self_solver.temperature_l2_norm();

    const double norm_difference =
        dealii::Utilities::MPI::max(std::abs(self_norm - world_norm), comm);
    check(norm_difference <= 1e-8 * world_norm,
          "1-rank and " + std::to_string(n_ranks) + "-rank temperature norms agree");
  }

  if (rank == 0) {
    std::cout << "[mpi_heat_transfer] ranks=" << n_ranks << " iterations=" << world_iterations
              << " initial_residual=" << world_initial_residual
              << " final_residual=" << world_final_residual << " serial_norm=" << serial_norm
              << " parallel_norm=" << world_norm << " self_norm=" << self_norm
              << " relative_norm_difference="
              << std::abs(world_norm - serial_norm) / serial_norm
              << " expected_top_temperature=" << expected_gradient * thickness << '\n';
  }

  const int local_failures = failures;
  const int total_failures = dealii::Utilities::MPI::sum(local_failures, comm);
  return total_failures == 0 ? 0 : 1;
}
