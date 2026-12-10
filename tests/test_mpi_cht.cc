// MPI-parallel conjugate heat transfer against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_cht) on the CHT
// regression case of tests/test_cht.cc: a Stokes channel [0, L] x [0, Hf] over
// a solid slab [0, L] x [-Hs, 0], coupled across the interface y = 0. The inlet
// has a parabolic velocity profile and a fixed temperature, the outlet is a
// zero-pressure outflow, the top wall is adiabatic and the bottom of the solid
// is held at a hot temperature.
//
// What is checked:
// - rank 0 solves the serial `ConjugateHeatTransfer` backend as the reference,
//   and the reference matches the regression values pinned by test_cht.cc,
// - all ranks solve the same study with `ParallelConjugateHeatTransfer` on
//   MPI_COMM_WORLD,
// - the mean interface temperature, the interface heat flow and the fluid
//   temperature DoF norm of the parallel run agree with the serial reference,
// - every rank solves again on MPI_COMM_SELF, so the 1-rank and N-rank coupled
//   solutions must agree (rank independence),
// - the fluid PVTU master record and its pieces exist and carry the velocity,
//   pressure and temperature fields, and the solid PVTU carries the
//   temperature.
//
// Tolerances:
// - serial vs parallel: relative 1e-5 on the mean interface temperature, the
//   interface heat flow and the temperature DoF norm. The coupling stops at a
//   relative interface residual of 1e-8, but that residual is amplified by the
//   fixed-point contraction factor; both backends use different direct
//   factorizations (UMFPACK vs MUMPS) and different partitions, so the coupled
//   fields agree to solver accuracy, not bitwise (the same 1e-5 tolerance that
//   pins the serial regression).
// - 1 rank vs N ranks: relative 1e-6; the same code and direct solver family
//   run on a different partition, so only round-off and the Aitken path differ.
// - the interface flux residual (fluid vs solid heat flow) is checked against
//   1e-2, as in the serial test.

#include <fem/solvers/conjugate_heat_transfer.h>
#include <fem/solvers/parallel_conjugate_heat_transfer.h>

#include <deal.II/base/mpi.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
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

std::string to_string(const double value) {
  std::ostringstream stream;
  stream.precision(17);
  stream << value;
  return stream.str();
}

std::string read_file(const std::filesystem::path &path) {
  std::ifstream input(path);
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

/// A channel-over-slab mesh on disk: fluid rows above y = 0, solid rows below.
struct ChtMesh {
  std::string path;
};

/// Writes [0, L] x [0, Hf] (material 1, fluid) over [0, L] x [-Hs, 0]
/// (material 2, solid) with nx x nyf fluid cells and nx x nys solid cells, in
/// Gmsh MSH 2.2 with named boundaries. Same generator as tests/test_cht.cc:
/// GridOut's MSH 1.0 output loses boundary ids, so the file is written by hand.
ChtMesh write_cht_mesh(const std::filesystem::path &path, const unsigned int nx,
                       const unsigned int nyf, const unsigned int nys, const double length,
                       const double fluid_height, const double solid_height) {
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);

  const unsigned int rows = nyf + nys;
  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (nx + 1) + i + 1;
  };
  const auto y = [&](const unsigned int j) {
    if (j <= nys) {
      return -solid_height + solid_height * j / nys;
    }
    return fluid_height * (j - nys) / nyf;
  };

  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n9\n"
         "1 10 \"wall_bottom\"\n"
         "1 11 \"solid_left\"\n"
         "1 12 \"solid_right\"\n"
         "1 13 \"inlet\"\n"
         "1 14 \"outlet\"\n"
         "1 15 \"top\"\n"
         "1 16 \"wall_left\"\n"
         "2 1 \"fluid\"\n"
         "2 2 \"solid\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (rows + 1) << '\n';
  for (unsigned int j = 0; j <= rows; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << length * i / nx << ' ' << y(j) << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int n_lines = 2 * nx + 2 * nyf + 2 * nys;
  out << "$Elements\n" << nx * rows + n_lines << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, 0), node(i + 1, 0), 10); // bottom of the solid
  }
  for (unsigned int j = 0; j < nys; ++j) {
    line(node(0, j), node(0, j + 1), 11);   // solid left
    line(node(nx, j), node(nx, j + 1), 12); // solid right
  }
  // The inlet starts one fluid cell above the interface: the first segment is
  // an adiabatic wall so that the inlet temperature does not pin the
  // interface corner.
  line(node(0, nys), node(0, nys + 1), 16); // fluid left wall
  for (unsigned int j = nys + 1; j < rows; ++j) {
    line(node(0, j), node(0, j + 1), 13);   // fluid inlet
    line(node(nx, j), node(nx, j + 1), 14); // fluid outlet
  }
  line(node(nx, nys), node(nx, nys + 1), 14); // outlet at the interface corner
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, rows), node(i + 1, rows), 15); // top of the fluid
  }

  for (unsigned int j = 0; j < rows; ++j) {
    const unsigned int material = j < nys ? 2 : 1;
    for (unsigned int i = 0; i < nx; ++i) {
      out << element++ << " 3 2 " << material << " 0 " << node(i, j) << ' ' << node(i + 1, j) << ' '
          << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
    }
  }
  out << "$EndElements\n";
  out.close();
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }

  ChtMesh mesh;
  mesh.path = path.string();
  return mesh;
}

/// The coupled study of the serial regression case.
fem::Study cht_study(const ChtMesh &mesh, const std::filesystem::path &output) {
  fem::Study study;
  study.module = fem::ModuleId::multiphysics;
  study.mesh_path = mesh.path;
  study.materials["fluid"] = "dynamic_viscosity=0.1 Pa s; thermal_conductivity=1 W/m/K";
  study.materials["solid"] = "thermal_conductivity=2 W/m/K";
  // MeshReader names boundaries by their physical id: boundary_<id>.
  study.boundary_conditions["boundary_13"] = "inlet=1";
  study.boundary_conditions["boundary_14"] = "outlet";
  study.boundary_conditions["boundary_15"] = "wall";
  study.boundary_conditions["boundary_10"] = "temperature=400";
  study.solver_parameters["inlet_temperature"] = "300";
  study.solver_parameters["degree"] = "2";
  study.solver_parameters["max_coupling_iterations"] = "50";
  study.solver_parameters["tolerance"] = "1e-8";
  study.solver_parameters["output"] = output.string();
  return study;
}

/// Coupled quantities reported by both CHT backends for one run.
struct ChtSummary {
  double mean_interface_temperature = 0.0;
  double interface_heat_flow = 0.0;
  double temperature_l2_norm = 0.0;
  double flux_residual = 0.0;
  double coupling_residual = 0.0;
  unsigned int coupling_iterations = 0;
};

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  // Written below the build directory so the artifacts survive the run.
  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_cht_output";
  std::filesystem::create_directories(temp);

  // Only rank 0 may write the mesh file: a concurrent write from every rank
  // would corrupt it.
  const ChtMesh mesh = [&] {
    const std::filesystem::path mesh_path = temp / "fem_test_mpi_cht.msh";
    if (rank == 0) {
      write_cht_mesh(mesh_path, /*nx=*/32, /*nyf=*/16, /*nys=*/8,
                     /*length=*/2.0, /*fluid_height=*/1.0, /*solid_height=*/0.5);
    }
    MPI_Barrier(comm);
    return ChtMesh{mesh_path.string()};
  }();

  // Serial reference on rank 0.
  ChtSummary serial;
  if (rank == 0) {
    try {
      const fem::Study study = cht_study(mesh, temp / "fem_test_mpi_cht_serial.vtu");
      fem::ConjugateHeatTransfer<2> solver;
      check(solver.info().id == "dealii-cht", "serial reference: backend id");
      solver.prepare(study);
      solver.run();
      check(solver.status() == "solved", "serial reference solves");
      serial.mean_interface_temperature = solver.mean_interface_temperature();
      serial.interface_heat_flow = solver.interface_heat_flow();
      serial.temperature_l2_norm = solver.temperature_l2_norm();
      serial.flux_residual = solver.interface_flux_residual();
      serial.coupling_residual = solver.coupling_residual();
      serial.coupling_iterations = solver.coupling_iterations();

      // The reference is the regression case pinned by tests/test_cht.cc.
      constexpr double mean_interface_temperature_reference = 378.30516907254048;
      constexpr double interface_heat_flow_reference = 173.55864741931731;
      check_close(serial.mean_interface_temperature, mean_interface_temperature_reference, 1e-5,
                  "serial reference: mean interface temperature matches the pinned value");
      check_close(serial.interface_heat_flow, interface_heat_flow_reference, 1e-5,
                  "serial reference: interface heat flow matches the pinned value");
    } catch (const std::exception &error) {
      std::cerr << "FAIL: serial reference threw: " << error.what() << '\n';
      ++failures;
    }
  }
  serial.mean_interface_temperature =
      dealii::Utilities::MPI::broadcast(comm, serial.mean_interface_temperature, 0);
  serial.interface_heat_flow =
      dealii::Utilities::MPI::broadcast(comm, serial.interface_heat_flow, 0);
  serial.temperature_l2_norm =
      dealii::Utilities::MPI::broadcast(comm, serial.temperature_l2_norm, 0);

  // Parallel solve on the full communicator.
  ChtSummary world;
  std::string pvtu_path;
  std::string solid_pvtu_path;
  {
    const fem::Study study = cht_study(mesh, temp / "fem_test_mpi_cht_world.vtu");
    fem::ParallelConjugateHeatTransfer<2> solver(comm);
    check(solver.info().id == "dealii-parallel-cht", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(solver.info().supports(fem::ModuleId::multiphysics), "backend supports multiphysics");
    check(solver.status() == "idle", "initial status is idle");

    solver.prepare(study);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after parallel run");

    check(solver.coupling_iterations() >= 1, "at least one coupling iteration");
    check(solver.coupling_iterations() <= 50, "coupling iterations below the limit");
    check(solver.coupling_residual() <= 1e-8, "coupling residual below the tolerance");
    check(solver.interface_heat_flow() > 0.0, "heat flows from the hot solid into the fluid");
    check(solver.interface_flux_residual() <= 1e-2,
          "interface flux residual " + to_string(solver.interface_flux_residual()));

    world.mean_interface_temperature = solver.mean_interface_temperature();
    world.interface_heat_flow = solver.interface_heat_flow();
    world.temperature_l2_norm = solver.temperature_l2_norm();
    world.flux_residual = solver.interface_flux_residual();
    world.coupling_residual = solver.coupling_residual();
    world.coupling_iterations = solver.coupling_iterations();
    pvtu_path = solver.output_path();
    solid_pvtu_path = solver.solid_output_path();
  }

  // The distributed coupled solution agrees with the serial reference.
  check_close(world.mean_interface_temperature, serial.mean_interface_temperature, 1e-5,
              "parallel mean interface temperature matches the serial reference");
  check_close(world.interface_heat_flow, serial.interface_heat_flow, 1e-5,
              "parallel interface heat flow matches the serial reference");
  check_close(world.temperature_l2_norm, serial.temperature_l2_norm, 1e-5,
              "parallel temperature DoF norm matches the serial reference");

  // The parallel PVTU master records and their pieces. The barrier makes sure
  // every rank has finished writing its piece before the checks.
  MPI_Barrier(comm);
  check(std::string(pvtu_path).ends_with(".pvtu"), "parallel output path is a PVTU record");
  check(std::string(solid_pvtu_path).ends_with(".pvtu"), "solid output path is a PVTU record");
  if (rank == 0) {
    check(std::filesystem::exists(pvtu_path), "PVTU master record exists");
    const std::string record = read_file(pvtu_path);
    check(record.find("velocity") != std::string::npos, "PVTU record has the velocity field");
    check(record.find("pressure") != std::string::npos, "PVTU record has the pressure field");
    check(record.find("temperature") != std::string::npos, "PVTU record has the temperature field");
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = std::filesystem::path(pvtu_path).stem().string() + "_rank" +
                                std::to_string(process) + ".vtu";
      check(record.find(piece) != std::string::npos,
            "PVTU record references piece '" + piece + "'");
      check(std::filesystem::exists(std::filesystem::path(pvtu_path).parent_path() / piece),
            "PVTU piece '" + piece + "' exists");
    }
    check(std::filesystem::exists(solid_pvtu_path), "solid PVTU master record exists");
    check(read_file(solid_pvtu_path).find("temperature") != std::string::npos,
          "solid PVTU record has the temperature field");
  }

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
  ChtSummary self;
  {
    const fem::Study study =
        cht_study(mesh, temp / ("fem_test_mpi_cht_self_" + std::to_string(rank) + ".vtu"));
    fem::ParallelConjugateHeatTransfer<2> solver(MPI_COMM_SELF);
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "1-rank solve solves");
    self.mean_interface_temperature = solver.mean_interface_temperature();
    self.interface_heat_flow = solver.interface_heat_flow();
    self.temperature_l2_norm = solver.temperature_l2_norm();

    const double mean_difference = dealii::Utilities::MPI::max(
        std::abs(self.mean_interface_temperature - world.mean_interface_temperature), comm);
    const double flow_difference = dealii::Utilities::MPI::max(
        std::abs(self.interface_heat_flow - world.interface_heat_flow), comm);
    const double norm_difference = dealii::Utilities::MPI::max(
        std::abs(self.temperature_l2_norm - world.temperature_l2_norm), comm);
    check(mean_difference <= 1e-6 * std::abs(world.mean_interface_temperature),
          "1-rank and " + std::to_string(n_ranks) + "-rank mean interface temperatures agree");
    check(flow_difference <= 1e-6 * std::abs(world.interface_heat_flow),
          "1-rank and " + std::to_string(n_ranks) + "-rank interface heat flows agree");
    check(norm_difference <= 1e-6 * std::abs(world.temperature_l2_norm),
          "1-rank and " + std::to_string(n_ranks) + "-rank temperature norms agree");
  }

  if (rank == 0) {
    std::cout.precision(17);
    std::cout << "[mpi_cht] ranks=" << n_ranks << " iterations=" << world.coupling_iterations
              << " coupling_residual=" << world.coupling_residual
              << " mean_interface_temperature=" << world.mean_interface_temperature
              << " serial_mean_interface_temperature=" << serial.mean_interface_temperature
              << " interface_heat_flow=" << world.interface_heat_flow
              << " serial_interface_heat_flow=" << serial.interface_heat_flow
              << " flux_residual=" << world.flux_residual
              << " temperature_norm=" << world.temperature_l2_norm
              << " serial_temperature_norm=" << serial.temperature_l2_norm
              << " self_mean_interface_temperature=" << self.mean_interface_temperature << '\n';
  }

  const int local_failures = failures;
  const int total_failures = dealii::Utilities::MPI::sum(local_failures, comm);
  return total_failures == 0 ? 0 : 1;
}
