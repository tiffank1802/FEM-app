// MPI-parallel combustion against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_combustion) on the
// two cases of tests/test_combustion.cc:
// 1. 0D auto-ignition: a uniform reactive mixture in a closed box on the
//    triangular square fixture (simplex elements).
// 2. 1D advection of a hot ignition front on a structured 20 x 2
//    quadrilateral strip (hypercube elements), inlet/outlet/wall boundaries.
// - rank 0 computes the serial `Combustion` reference and writes its VTU,
// - all ranks solve with `ParallelCombustion` on MPI_COMM_WORLD,
// - every rank solves again on MPI_COMM_SELF to check rank independence,
// - rank 0 compares the maximum-temperature and maximum-fuel histories with
//   the serial result (the maxima are MPI reductions, so every rank has the
//   same history).
//
// Tolerances:
// - serial vs parallel temperature/fuel history: absolute 1e-3 K / 1e-6. Both
//   backends use the same backward Euler + Picard scheme and converge the
//   Picard and GMRES residuals to the same tolerances (1e-9 and 1e-12), but
//   the serial solve uses SSOR while the parallel one uses BoomerAMG on a
//   different partition, so the histories agree to solver accuracy, not
//   bitwise. The observed deviations in the container are ~1e-10 K for the 0D
//   ignition and ~2e-8 K for the 1D front; the tolerance keeps several orders
//   of magnitude of margin for other PETSc/MPI builds.
// - 1 rank vs N ranks: relative 1e-8 on the final maximum temperature, fuel
//   and temperature L2 norm, and relative 1e-6 on the reaction total. The same
//   PETSc solver runs on a different partition; the observed differences are
//   ~1e-11 K (ignition) and ~7e-9 K (front) on the maxima, and ~1e-9 on the
//   norms.

#include <fem/solvers/combustion.h>
#include <fem/solvers/parallel_combustion.h>

#include <deal.II/base/mpi.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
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

void check_close(const double value, const double reference, const double tolerance,
                 const std::string &what) {
  const double error = std::abs(value - reference);
  if (!(error <= tolerance)) {
    std::cerr << "FAIL: " << what << ": value " << value << " vs reference " << reference
              << " (error " << error << " > " << tolerance << ")\n";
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

/// Writes [0, length] x [0, height] with nx x ny quadrilateral cells in Gmsh
/// MSH 2.2. Boundary ids: 1 left, 2 right, 3 bottom, 4 top; the surface has
/// physical id 1. Mirrors the mesh of the serial combustion test.
void write_strip_mesh(const std::filesystem::path &path, const unsigned int nx,
                      const unsigned int ny, const double length, const double height) {
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);

  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (nx + 1) + i + 1;
  };

  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n5\n"
         "1 1 \"left\"\n"
         "1 2 \"right\"\n"
         "1 3 \"bottom\"\n"
         "1 4 \"top\"\n"
         "2 1 \"gas\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << length * i / nx << ' ' << height * j / ny << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int lines = 2 * (nx + ny);
  out << "$Elements\n" << lines + nx * ny << '\n';
  unsigned int element = 1;
  const auto line = [&](const unsigned int physical, const unsigned int a, const unsigned int b) {
    out << element++ << " 1 2 " << physical << ' ' << physical << ' ' << a << ' ' << b << '\n';
  };
  for (unsigned int j = 0; j < ny; ++j) {
    line(1, node(0, j), node(0, j + 1));
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(2, node(nx, j), node(nx, j + 1));
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(3, node(i, 0), node(i + 1, 0));
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(4, node(i, ny), node(i + 1, ny));
  }
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      out << element++ << " 3 2 1 1 " << node(i, j) << ' ' << node(i + 1, j) << ' '
          << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
    }
  }
  out << "$EndElements\n";
}

/// Histories of one combustion run, as recorded by the backend.
struct History {
  std::vector<double> time;
  std::vector<double> temperature;
  std::vector<double> fuel;
};

/// Result of one parallel combustion run: the histories plus the reduced
/// diagnostics the backend exposes.
struct ParallelRun {
  History history;
  double temperature_l2_norm = 0.0;
  double fuel_l2_norm = 0.0;
  double reaction_rate_integral = 0.0;
  unsigned int linear_iterations = 0;
};

History run_serial(fem::Study study, const std::filesystem::path &output) {
  study.solver_parameters["output"] = output.string();
  fem::Combustion<2> solver;
  solver.prepare(study);
  solver.run();
  if (solver.status() != "solved") {
    throw std::runtime_error("serial combustion did not solve");
  }
  return {solver.time_history(), solver.temperature_history(), solver.fuel_history()};
}

ParallelRun run_parallel(const MPI_Comm comm, fem::Study study,
                         const std::filesystem::path &output) {
  study.solver_parameters["output"] = output.string();
  fem::ParallelCombustion<2> solver(comm);
  solver.prepare(study);
  solver.run();
  if (solver.status() != "solved") {
    throw std::runtime_error("parallel combustion did not solve");
  }
  return {{solver.time_history(), solver.temperature_history(), solver.fuel_history()},
          solver.temperature_l2_norm(),
          solver.fuel_l2_norm(),
          solver.reaction_rate_integral(),
          solver.linear_iterations()};
}

/// Largest absolute difference of two histories; the sizes must match.
double history_deviation(const std::vector<double> &values, const std::vector<double> &reference,
                         const std::string &what) {
  check(values.size() == reference.size(), what + ": history sizes match");
  if (values.size() != reference.size()) {
    return std::numeric_limits<double>::max();
  }
  double deviation = 0.0;
  for (std::size_t i = 0; i < values.size(); ++i) {
    deviation = std::max(deviation, std::abs(values[i] - reference[i]));
  }
  return deviation;
}

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  const std::filesystem::path fixture_dir = FIXTURE_DIR;
  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_combustion_output";
  std::filesystem::create_directories(temp);

  // Documented tolerances; see the header comment.
  constexpr double temperature_history_tolerance = 1e-3; // K
  constexpr double fuel_history_tolerance = 1e-6;
  constexpr double rank_temperature_tolerance = 1e-8; // relative
  constexpr double rank_fuel_tolerance = 1e-8;        // relative
  constexpr double rank_reaction_tolerance = 1e-6;    // relative

  double ignition_final_temperature = 0.0;
  double front_final_temperature = 0.0;

  // ---- 1. 0D auto-ignition ------------------------------------------------
  {
    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = (fixture_dir / "2d/square.msh").string();
    study.materials["gas"] = "thermal_conductivity=0.01";
    study.solver_parameters["A"] = "10";
    study.solver_parameters["Ea"] = "5000";
    study.solver_parameters["Q"] = "500";
    study.solver_parameters["R"] = "8.31446261815324";
    study.solver_parameters["oxidizer"] = "1";
    study.solver_parameters["initial_temperature"] = "300";
    study.solver_parameters["initial_fuel"] = "1";
    study.solver_parameters["time_step"] = "0.002";
    study.solver_parameters["end_time"] = "1";
    study.solver_parameters["degree"] = "1";

    History serial;
    if (rank == 0) {
      serial = run_serial(study, temp / "fem_test_mpi_combustion_ignition_serial.vtu");
    }

    const std::filesystem::path world_output = temp / "fem_test_mpi_combustion_ignition.pvtu";
    const ParallelRun parallel_run = run_parallel(comm, study, world_output);
    const History &parallel = parallel_run.history;
    check(parallel.time.size() == 500, "ignition: 500 steps of 0.002 s");
    check(parallel_run.temperature_l2_norm > 0.0, "ignition: temperature L2 norm is positive");
    check(parallel_run.fuel_l2_norm > 0.0, "ignition: fuel L2 norm is positive");
    check(parallel_run.reaction_rate_integral > 0.0, "ignition: reaction total is positive");
    check(parallel_run.linear_iterations > 0, "ignition: GMRES took at least one iteration");
    ignition_final_temperature = parallel.temperature.back();

    if (rank == 0) {
      const double temperature_deviation =
          history_deviation(parallel.temperature, serial.temperature, "ignition temperature");
      const double fuel_deviation = history_deviation(parallel.fuel, serial.fuel, "ignition fuel");
      check(temperature_deviation <= temperature_history_tolerance,
            "ignition: temperature history matches serial (max deviation " +
                std::to_string(temperature_deviation) + " K)");
      check(fuel_deviation <= fuel_history_tolerance,
            "ignition: fuel history matches serial (max deviation " +
                std::to_string(fuel_deviation) + ")");
      std::cout << "[mpi_combustion] ignition serial-parallel dT=" << temperature_deviation
                << " dY=" << fuel_deviation << '\n';
      check(parallel.temperature.back() > 750.0, "ignition: the mixture has burnt out (" +
                                                     std::to_string(parallel.temperature.back()) +
                                                     " K)");
      check(parallel.fuel.back() < 0.1, "ignition: the fuel is consumed");

      // Parallel VTU: a PVTU master record with the three fields and one piece
      // per rank.
      const std::string record = read_file(world_output);
      for (const std::string &field : {"temperature", "fuel", "reaction_rate"}) {
        check(record.find(field) != std::string::npos,
              "ignition: PVTU record has the " + field + " field");
      }
      const std::string stem = world_output.stem().string();
      for (unsigned int process = 0; process < n_ranks; ++process) {
        const std::string piece = stem + "_rank" + std::to_string(process) + ".vtu";
        check(record.find(piece) != std::string::npos,
              "ignition: PVTU record references piece '" + piece + "'");
        check(std::filesystem::exists(temp / piece), "ignition: PVTU piece '" + piece + "' exists");
      }
    }

    // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
    {
      const ParallelRun self = run_parallel(
          MPI_COMM_SELF, study,
          temp / ("fem_test_mpi_combustion_ignition_self_" + std::to_string(rank) + ".pvtu"));
      const double temperature_difference = dealii::Utilities::MPI::max(
          std::abs(self.history.temperature.back() - parallel.temperature.back()), comm);
      const double fuel_difference = dealii::Utilities::MPI::max(
          std::abs(self.history.fuel.back() - parallel.fuel.back()), comm);
      check(temperature_difference <=
                rank_temperature_tolerance * std::abs(parallel.temperature.back()),
            "ignition: 1-rank and " + std::to_string(n_ranks) +
                "-rank final temperatures agree (difference " +
                std::to_string(temperature_difference) + " K)");
      check(fuel_difference <= rank_fuel_tolerance * std::abs(parallel.fuel.back()),
            "ignition: 1-rank and " + std::to_string(n_ranks) +
                "-rank final fuel agrees (difference " + std::to_string(fuel_difference) + ")");
      const double norm_difference = dealii::Utilities::MPI::max(
          std::abs(self.temperature_l2_norm - parallel_run.temperature_l2_norm), comm);
      check(norm_difference <= rank_temperature_tolerance * parallel_run.temperature_l2_norm,
            "ignition: 1-rank and " + std::to_string(n_ranks) +
                "-rank temperature L2 norms agree (difference " + std::to_string(norm_difference) +
                ")");
      const double reaction_difference = dealii::Utilities::MPI::max(
          std::abs(self.reaction_rate_integral - parallel_run.reaction_rate_integral), comm);
      check(reaction_difference <= rank_reaction_tolerance * parallel_run.reaction_rate_integral,
            "ignition: 1-rank and " + std::to_string(n_ranks) +
                "-rank reaction totals agree (difference " + std::to_string(reaction_difference) +
                ")");
      if (rank == 0) {
        std::cout << "[mpi_combustion] ignition 1-vs-N dT=" << temperature_difference
                  << " dY=" << fuel_difference << " dNorm=" << norm_difference
                  << " dReaction=" << reaction_difference << '\n';
      }
    }
  }

  // ---- 2. 1D advection of a hot ignition front ----------------------------
  {
    const std::filesystem::path mesh = temp / "fem_test_mpi_combustion_strip.msh";
    if (rank == 0) {
      write_strip_mesh(mesh, 20, 2, 1.0, 0.1);
    }
    // The mesh is written by rank 0 and read by rank 0 inside the distributed
    // triangulation; the other ranks only need it to exist on the shared
    // filesystem.
    MPI_Barrier(comm);

    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = mesh.string();
    study.materials["gas"] = "thermal_conductivity=0.01";
    study.boundary_conditions["boundary_1"] = "inlet";
    study.boundary_conditions["boundary_2"] = "outlet";
    study.boundary_conditions["boundary_3"] = "wall";
    study.boundary_conditions["boundary_4"] = "wall";
    study.solver_parameters["A"] = "30";
    study.solver_parameters["Ea"] = "6000";
    study.solver_parameters["Q"] = "500";
    study.solver_parameters["velocity"] = "1;0";
    study.solver_parameters["inlet_temperature"] = "300";
    study.solver_parameters["inlet_fuel"] = "1";
    // Hot kernel at x = 0.3 with T + Q Y = 800 K everywhere: 400 K of
    // temperature replace 0.8 of fuel mass fraction.
    study.solver_parameters["initial_temperature"] =
        "300 + 400*exp(-((x-0.3)*(x-0.3))/(0.05*0.05))";
    study.solver_parameters["initial_fuel"] = "0.2 + 0.8*(1 - exp(-((x-0.3)*(x-0.3))/(0.05*0.05)))";
    study.solver_parameters["time_step"] = "0.002";
    study.solver_parameters["end_time"] = "0.4";

    History serial;
    if (rank == 0) {
      serial = run_serial(study, temp / "fem_test_mpi_combustion_front_serial.vtu");
    }

    const std::filesystem::path world_output = temp / "fem_test_mpi_combustion_front.pvtu";
    const ParallelRun parallel_run = run_parallel(comm, study, world_output);
    const History &parallel = parallel_run.history;
    check(parallel.time.size() == 200, "front: 200 steps of 0.002 s");
    check(parallel_run.temperature_l2_norm > 0.0, "front: temperature L2 norm is positive");
    check(parallel_run.fuel_l2_norm > 0.0, "front: fuel L2 norm is positive");
    check(parallel_run.reaction_rate_integral > 0.0, "front: reaction total is positive");
    check(parallel_run.linear_iterations > 0, "front: GMRES took at least one iteration");
    front_final_temperature = parallel.temperature.back();

    if (rank == 0) {
      const double temperature_deviation =
          history_deviation(parallel.temperature, serial.temperature, "front temperature");
      const double fuel_deviation = history_deviation(parallel.fuel, serial.fuel, "front fuel");
      check(temperature_deviation <= temperature_history_tolerance,
            "front: temperature history matches serial (max deviation " +
                std::to_string(temperature_deviation) + " K)");
      check(fuel_deviation <= fuel_history_tolerance,
            "front: fuel history matches serial (max deviation " + std::to_string(fuel_deviation) +
                ")");
      std::cout << "[mpi_combustion] front serial-parallel dT=" << temperature_deviation
                << " dY=" << fuel_deviation << '\n';

      // Adiabatic bound: T + Q Y is constant (= 800 K), so no step may exceed
      // it beyond a small numerical margin.
      double max_temperature = 0.0;
      for (const double value : parallel.temperature) {
        max_temperature = std::max(max_temperature, value);
      }
      check(max_temperature <= 805.0, "front: temperature stays bounded (" +
                                          std::to_string(max_temperature) + " K <= 805 K)");
      check(max_temperature > 650.0, "front: the kernel stays hot");

      const std::string record = read_file(world_output);
      for (const std::string &field : {"temperature", "fuel", "reaction_rate"}) {
        check(record.find(field) != std::string::npos,
              "front: PVTU record has the " + field + " field");
      }
    }

    // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
    {
      const ParallelRun self = run_parallel(
          MPI_COMM_SELF, study,
          temp / ("fem_test_mpi_combustion_front_self_" + std::to_string(rank) + ".pvtu"));
      const double temperature_difference = dealii::Utilities::MPI::max(
          std::abs(self.history.temperature.back() - parallel.temperature.back()), comm);
      const double fuel_difference = dealii::Utilities::MPI::max(
          std::abs(self.history.fuel.back() - parallel.fuel.back()), comm);
      check(temperature_difference <=
                rank_temperature_tolerance * std::abs(parallel.temperature.back()),
            "front: 1-rank and " + std::to_string(n_ranks) +
                "-rank final temperatures agree (difference " +
                std::to_string(temperature_difference) + " K)");
      check(fuel_difference <= rank_fuel_tolerance * std::abs(parallel.fuel.back()),
            "front: 1-rank and " + std::to_string(n_ranks) +
                "-rank final fuel agrees (difference " + std::to_string(fuel_difference) + ")");
      const double norm_difference = dealii::Utilities::MPI::max(
          std::abs(self.temperature_l2_norm - parallel_run.temperature_l2_norm), comm);
      check(norm_difference <= rank_temperature_tolerance * parallel_run.temperature_l2_norm,
            "front: 1-rank and " + std::to_string(n_ranks) +
                "-rank temperature L2 norms agree (difference " + std::to_string(norm_difference) +
                ")");
      const double reaction_difference = dealii::Utilities::MPI::max(
          std::abs(self.reaction_rate_integral - parallel_run.reaction_rate_integral), comm);
      check(reaction_difference <= rank_reaction_tolerance * parallel_run.reaction_rate_integral,
            "front: 1-rank and " + std::to_string(n_ranks) +
                "-rank reaction totals agree (difference " + std::to_string(reaction_difference) +
                ")");
      if (rank == 0) {
        std::cout << "[mpi_combustion] front 1-vs-N dT=" << temperature_difference
                  << " dY=" << fuel_difference << " dNorm=" << norm_difference
                  << " dReaction=" << reaction_difference << '\n';
      }
    }
  }

  if (rank == 0) {
    std::cout << "[mpi_combustion] ranks=" << n_ranks
              << " ignition_final_temperature=" << ignition_final_temperature
              << " front_final_temperature=" << front_final_temperature << '\n';
  }

  const int total_failures = dealii::Utilities::MPI::sum(failures, comm);
  if (total_failures != 0) {
    if (rank == 0) {
      std::cerr << total_failures << " check(s) failed\n";
    }
    return 1;
  }
  if (rank == 0) {
    std::cout << "all mpi combustion checks passed\n";
  }
  return 0;
}
