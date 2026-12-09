// MPI-parallel Maxwell TM waveguide eigenproblem against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_maxwell) on a
// rectangular PEC waveguide a x b = 1 x 0.5 with E_z = 0 on every wall:
// - rank 0 computes the serial `Maxwell` reference and writes its VTU,
// - all ranks solve with `ParallelMaxwell` on MPI_COMM_WORLD,
// - rank 0 solves again on MPI_COMM_SELF to check rank independence,
// - rank 0 compares the first cutoff wavenumbers of the three runs with the
//   analytical TM11 value k_c^2 = pi^2 (1/a^2 + 1/b^2).
//
// Tolerances:
// - analytical vs computed: relative 1% on k_c^2. P1 elements with a
//   consistent mass overestimate the eigenvalue by O(h^2); the 40 x 20 mesh
//   keeps the first mode within 1%, as documented by the serial Maxwell test.
// - serial vs parallel: relative 1e-6 on k_c^2. Both runs solve the same
//   discrete pencil, but the serial backend factorizes with UMFPACK while the
//   parallel shift-invert inner solve uses MUMPS or SuperLU_DIST, and SLEPc's
//   convergence criterion is an absolute residual, so the eigenvalues agree
//   to solver accuracy, not bitwise.
// - 1 rank vs N ranks: relative 1e-5 on k_c^2; the same SLEPc eigensolver runs
//   on a different partition, factorization and random starting vector.
// - material scaling: relative 1e-8; eps_r/mu_r enter only the frequency, so
//   k_c^2 is unchanged and f_c scales by 1/sqrt(eps_r mu_r).

#include <fem/solvers/maxwell.h>
#include <fem/solvers/parallel_maxwell.h>

#include <deal.II/base/mpi.h>
#include <deal.II/base/numbers.h>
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

/// Values of the VTU <DataArray> called @p name (E_z_mode_1, ...).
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

  constexpr unsigned int num_modes = 4;
  constexpr unsigned int compared_modes = 3;
  const double pi = dealii::numbers::PI;
  const double vacuum_permittivity = 8.8541878128e-12; // F/m
  const double vacuum_permeability = 4.0e-7 * pi;      // H/m
  const double vacuum_speed_of_light = 1.0 / std::sqrt(vacuum_permittivity * vacuum_permeability);

  // Rectangular PEC waveguide a x b: the TM11 cutoff wavenumber is
  // k_c^2 = pi^2 (1/a^2 + 1/b^2).
  const double a = 1.0;
  const double b = 0.5;
  const double analytical_cutoff = pi * pi * (1.0 / (a * a) + 1.0 / (b * b));

  // Written below the build directory so the artifacts survive the run.
  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_maxwell_output";
  if (rank == 0) {
    std::filesystem::create_directories(temp);
  }
  MPI_Barrier(comm);

  // Structured 40 x 20 quad mesh, the resolution of the serial Maxwell test:
  // the first eigenvalue stays within 1% of the analytical value.
  const std::filesystem::path mesh_path = temp / "waveguide.msh";
  if (rank == 0) {
    dealii::Triangulation<2> rectangle;
    dealii::GridGenerator::subdivided_hyper_rectangle(
        rectangle, {40u, 20u}, dealii::Point<2>(0.0, 0.0), dealii::Point<2>(a, b));
    std::ofstream output(mesh_path);
    dealii::GridOut().write_msh(rectangle, output);
  }
  MPI_Barrier(comm);

  fem::Study study;
  study.module = fem::ModuleId::electromagnetics;
  study.mesh_path = mesh_path.string();
  study.materials["domain"] = "relative_permittivity=1;relative_permeability=1";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["num_modes"] = std::to_string(num_modes);

  // Serial reference on rank 0.
  std::vector<double> serial_eigenvalues;
  std::vector<double> serial_frequencies;
  double serial_speed_of_light = 0.0;
  if (rank == 0) {
    fem::Study serial_study = study;
    serial_study.solver_parameters["output"] = (temp / "serial.vtu").string();
    fem::Maxwell<2> serial_solver;
    serial_solver.prepare(serial_study);
    serial_solver.run();
    check(serial_solver.status() == "solved", "serial reference solves");
    check(serial_solver.eigenvalues().size() == num_modes,
          "serial reference returns the requested number of modes");
    serial_eigenvalues = serial_solver.eigenvalues();
    serial_frequencies = serial_solver.cutoff_frequencies();
    serial_speed_of_light = serial_solver.speed_of_light();
  }
  serial_eigenvalues = dealii::Utilities::MPI::broadcast(comm, serial_eigenvalues, 0);
  serial_frequencies = dealii::Utilities::MPI::broadcast(comm, serial_frequencies, 0);
  serial_speed_of_light = dealii::Utilities::MPI::broadcast(comm, serial_speed_of_light, 0);

  // Parallel solve on the full communicator.
  std::vector<double> world_eigenvalues;
  std::vector<double> world_frequencies;
  std::vector<std::string> pvtu_paths;
  double world_speed_of_light = 0.0;
  {
    fem::Study parallel_study = study;
    parallel_study.solver_parameters["output"] = (temp / "world.vtu").string();

    fem::ParallelMaxwell<2> parallel_solver(comm);
    check(parallel_solver.info().id == "dealii-parallel-maxwell", "backend id");
    check(parallel_solver.info().engine == "dealii", "backend engine");
    check(parallel_solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(parallel_solver.info().supports(fem::ModuleId::electromagnetics),
          "backend supports electromagnetics");
    check(parallel_solver.status() == "idle", "initial status is idle");

    parallel_solver.prepare(parallel_study);
    check(parallel_solver.status() == "prepared", "status after prepare");
    parallel_solver.run();
    check(parallel_solver.status().starts_with("solved"), "status after parallel run");
    check(parallel_solver.eigensolver() == "slepc-krylov-schur-shift-invert",
          "eigensolver is SLEPc Krylov-Schur with shift-invert");
    check(parallel_solver.relative_permittivity() == 1.0,
          "relative permittivity is read from the material");
    check(parallel_solver.relative_permeability() == 1.0,
          "relative permeability is read from the material");
    check_close(parallel_solver.speed_of_light(), vacuum_speed_of_light, 1e-9,
                "vacuum speed of light is 1/sqrt(eps_0 mu_0)");

    world_eigenvalues = parallel_solver.eigenvalues();
    world_frequencies = parallel_solver.cutoff_frequencies();
    world_speed_of_light = parallel_solver.speed_of_light();
    check(world_eigenvalues.size() == num_modes,
          "parallel run returns the requested number of modes");
    check(std::is_sorted(world_eigenvalues.begin(), world_eigenvalues.end()),
          "parallel eigenvalues are ascending");
    const std::vector<double> &wavenumbers = parallel_solver.cutoff_wavenumbers();
    check(wavenumbers.size() == world_eigenvalues.size(), "one wavenumber per eigenvalue");
    check(world_frequencies.size() == world_eigenvalues.size(), "one frequency per eigenvalue");
    for (std::size_t i = 0; i < world_eigenvalues.size(); ++i) {
      check(std::isfinite(world_eigenvalues[i]) && world_eigenvalues[i] > 0.0,
            "parallel mode " + std::to_string(i + 1) + " has a strictly positive eigenvalue");
      check(std::abs(wavenumbers[i] - std::sqrt(world_eigenvalues[i])) < 1e-12,
            "parallel mode " + std::to_string(i + 1) + " is k_c = sqrt(k_c^2)");
      check(std::abs(world_frequencies[i] - wavenumbers[i] * world_speed_of_light / (2.0 * pi)) <
                1e-9 * world_frequencies[i],
            "parallel mode " + std::to_string(i + 1) + " is f_c = c k_c / (2 pi)");
    }

    pvtu_paths = parallel_solver.mode_output_paths();
    check(pvtu_paths.size() == world_eigenvalues.size(), "one PVTU master per mode");
  }

  // First cutoff: TM11 of the rectangle. P1 elements with a consistent mass
  // overestimate the eigenvalue by about 0.5% on this mesh.
  if (!world_eigenvalues.empty()) {
    check_close(world_eigenvalues[0], analytical_cutoff, 1e-2,
                "parallel mode 1 is within 1% of the analytical TM11 k_c^2");
    check_close(world_frequencies[0],
                std::sqrt(analytical_cutoff) * vacuum_speed_of_light / (2.0 * pi), 1e-2,
                "parallel mode 1 cutoff frequency is within 1% of c k_c / (2 pi)");
  }

  // Serial vs parallel eigenvalues, for the first compared_modes only: the
  // higher modes are where solver-tolerance differences show up.
  for (std::size_t i = 0; i < std::min({static_cast<std::size_t>(compared_modes),
                                        serial_eigenvalues.size(), world_eigenvalues.size()});
       ++i) {
    check_close(world_eigenvalues[i], serial_eigenvalues[i], 1e-6,
                "parallel mode " + std::to_string(i + 1) + " matches the serial eigenvalue");
    check_close(world_frequencies[i], serial_frequencies[i], 1e-6,
                "parallel mode " + std::to_string(i + 1) + " matches the serial frequency");
  }

  // The material enters only the frequency: eps_r = 2, mu_r = 3 keep the
  // cutoff wavenumbers and scale c by 1/sqrt(6).
  {
    fem::Study material_study = study;
    material_study.materials["domain"] = "eps_r=2;mu_r=3";
    material_study.solver_parameters["output"] = (temp / "material.vtu").string();

    fem::ParallelMaxwell<2> material_solver(comm);
    material_solver.prepare(material_study);
    material_solver.run();
    check(material_solver.relative_permittivity() == 2.0, "eps_r alias is accepted");
    check(material_solver.relative_permeability() == 3.0, "mu_r alias is accepted");
    check_close(material_solver.speed_of_light(), vacuum_speed_of_light / std::sqrt(6.0), 1e-9,
                "c = 1/sqrt(eps_0 eps_r mu_0 mu_r)");
    if (!world_eigenvalues.empty()) {
      check_close(material_solver.eigenvalues()[0], world_eigenvalues[0], 1e-8,
                  "cutoff wavenumbers do not depend on the material");
      check_close(material_solver.cutoff_frequencies()[0], world_frequencies[0] / std::sqrt(6.0),
                  1e-8, "cutoff frequencies scale by 1/sqrt(eps_r mu_r)");
    }
  }

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank), on the
  // root process only (SLEPc starts from a random vector).
  std::vector<double> self_eigenvalues;
  if (rank == 0) {
    fem::Study self_study = study;
    self_study.solver_parameters["output"] = (temp / "self.vtu").string();
    fem::ParallelMaxwell<2> self_solver(MPI_COMM_SELF);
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

  // The PVTU master of mode 1, its pieces and the E_z field.
  if (rank == 0 && !pvtu_paths.empty()) {
    const std::string &master = pvtu_paths.front();
    check(master.ends_with(".pvtu"), "parallel output path is a PVTU record");
    check(std::filesystem::exists(master), "PVTU master record exists");
    const std::string record = read_file(master);
    check(record.find("E_z_mode_1") != std::string::npos, "PVTU record has the E_z field");
    check(record.find("cutoff_frequency_Hz") != std::string::npos,
          "PVTU record has the cutoff frequency field");

    double global_max = 0.0;
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = std::filesystem::path(master).stem().string() + "_rank" +
                                std::to_string(process) + ".vtu";
      check(record.find(piece) != std::string::npos,
            "PVTU record references piece '" + piece + "'");
      const std::filesystem::path piece_path = std::filesystem::path(master).parent_path() / piece;
      check(std::filesystem::exists(piece_path), "PVTU piece '" + piece + "' exists");
      const std::string piece_record = read_file(piece_path);
      const std::vector<double> points = parse_points(piece_record);
      const std::vector<double> field = parse_data_array(piece_record, "E_z_mode_1");
      check(!field.empty(), "piece '" + piece + "' has E_z values");
      check(points.size() == 3 * field.size(), "piece '" + piece + "' has one 3d point per value");
      global_max = std::max(global_max, max_abs(field));

      // PEC walls: E_z = 0 on x = 0, x = a, y = 0 and y = b.
      double boundary_max = 0.0;
      for (std::size_t i = 0; i < field.size(); ++i) {
        const double x = points[3 * i];
        const double y = points[3 * i + 1];
        const bool on_boundary = std::abs(x) < 1e-12 || std::abs(y) < 1e-12 ||
                                 std::abs(x - a) < 1e-12 || std::abs(y - b) < 1e-12;
        if (on_boundary) {
          boundary_max = std::max(boundary_max, std::abs(field[i]));
        }
      }
      check(boundary_max < 1e-9, "piece '" + piece + "' has E_z = 0 on the PEC walls");

      const std::vector<double> frequency = parse_data_array(piece_record, "cutoff_frequency_Hz");
      check(!frequency.empty(), "piece '" + piece + "' has cutoff frequency values");
      // The VTU ASCII writer keeps about six significant digits, so the
      // constant field is compared at 1e-6, not bitwise.
      const auto [frequency_min, frequency_max] =
          std::minmax_element(frequency.begin(), frequency.end());
      if (!frequency.empty()) {
        check_close(*frequency_min, world_frequencies.empty() ? 0.0 : world_frequencies[0], 1e-6,
                    "piece '" + piece + "' cutoff frequency matches the reported one");
        check_close(*frequency_max, world_frequencies.empty() ? 0.0 : world_frequencies[0], 1e-6,
                    "piece '" + piece + "' cutoff frequency matches the reported one");
      }
    }
    // The mode is normalized to max |E_z| = 1 over all ranks, so the peak may
    // be in any one piece.
    check(std::abs(global_max - 1.0) < 1e-9,
          "E_z_mode_1 is normalized to max |E_z| = 1 over all pieces");
  }

  if (rank == 0) {
    std::cout << "[mpi_maxwell] ranks=" << n_ranks << " modes=" << world_eigenvalues.size();
    for (std::size_t i = 0; i < std::min<std::size_t>(compared_modes, world_eigenvalues.size());
         ++i) {
      std::cout << " serial_k2_" << i + 1 << "=" << serial_eigenvalues[i] << " parallel_k2_"
                << i + 1 << "=" << world_eigenvalues[i] << " self_k2_" << i + 1 << "="
                << self_eigenvalues[i];
    }
    std::cout << " analytical_k2=" << analytical_cutoff << " c=" << serial_speed_of_light
              << " pvtu=" << (pvtu_paths.empty() ? std::string() : pvtu_paths.front()) << '\n';
  }

  const int local_failures = failures;
  const int total_failures = dealii::Utilities::MPI::sum(local_failures, comm);
  return total_failures == 0 ? 0 : 1;
}
