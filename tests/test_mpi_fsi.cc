// MPI-parallel fluid-structure interaction against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_fsi) on the FSI
// regression case of tests/test_fsi.cc: a Stokes channel [0, L] x [0, Hf] over
// an elastic block [0, L] x [-Hs, 0], coupled across the interface y = 0. The
// inlet has a parabolic velocity profile, the outlet is a zero-pressure
// outflow, the solid is fixed at its bottom and slides vertically (fixed-x) on
// its sides.
//
// What is checked:
// - rank 0 solves the serial `FluidStructureInteraction` backend as the
//   reference, and the reference matches the regression values pinned by
//   test_fsi.cc,
// - all ranks solve the same study with `ParallelFSI` on MPI_COMM_WORLD,
// - the interface displacement, the outflow and the fluid velocity norm of the
//   parallel run agree with the serial reference within the tolerances below,
// - every rank solves again on MPI_COMM_SELF, so the 1-rank and N-rank coupled
//   solutions must agree (rank independence),
// - the fluid PVTU master record and its pieces exist and carry the velocity
//   and pressure fields, and the solid PVTU carries the displacement.
//
// Tolerances:
// - serial vs parallel: relative 1e-4 on the interface displacement and the
//   outflow (the same tolerance that pins the serial regression), relative
//   1e-4 on the fluid velocity norm. The coupled fixed point is only defined
//   to the coupling tolerance (1e-9 relative interface residual in this case),
//   amplified by the fixed-point contraction factor; the serial and parallel
//   backends also use different direct factorizations (UMFPACK vs MUMPS) and
//   partitions, so the coupled fields agree to solver accuracy, not bitwise.
// - coupling iterations: the parallel count may differ from the serial one by
//   at most 2. Both paths use Aitken relaxation, whose step sequence is
//   sensitive to round-off, but the contraction is strong.
// - coupling residual: below the coupling tolerance (1e-9), on both runs.
// - 1 rank vs N ranks: relative 1e-6 on the interface displacement; the same
//   code and direct solver family run on a different partition, so only
//   round-off and the Aitken path differ.

#include <fem/io/mesh_reader.h>
#include <fem/solvers/fsi.h>
#include <fem/solvers/parallel_fsi.h>

#include <deal.II/base/mpi.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <set>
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

/// Writes [0, L] x [-Hs, H] with the fluid block above y = 0 and the solid
/// block below, nx x (ny_fluid + ny_solid) quadrilaterals, in Gmsh MSH 2.2 with
/// distinct physical tags per boundary. Same generator as tests/test_fsi.cc.
void write_two_block_mesh_file(const std::filesystem::path &path, const unsigned int nx,
                               const unsigned int ny_fluid, const unsigned int ny_solid,
                               const double length, const double height_fluid,
                               const double height_solid) {
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);

  const unsigned int n_rows = ny_fluid + ny_solid;
  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (nx + 1) + i + 1;
  };
  const auto y = [&](const unsigned int j) {
    if (j <= ny_solid) {
      return -height_solid + height_solid * j / ny_solid;
    }
    return height_fluid * (j - ny_solid) / ny_fluid;
  };

  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n8\n"
         "1 10 \"inlet\"\n"
         "1 11 \"outlet\"\n"
         "1 12 \"top\"\n"
         "1 13 \"bottom\"\n"
         "1 14 \"solid_left\"\n"
         "1 15 \"solid_right\"\n"
         "2 1 \"fluid\"\n"
         "2 2 \"solid\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (n_rows + 1) << '\n';
  for (unsigned int j = 0; j <= n_rows; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << length * i / nx << ' ' << y(j) << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int n_lines = 2 * nx + 2 * n_rows;
  const unsigned int n_quads = nx * n_rows;
  out << "$Elements\n" << n_lines + n_quads << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, 0), node(i + 1, 0), 13); // bottom
  }
  for (unsigned int j = 0; j < ny_solid; ++j) {
    line(node(0, j), node(0, j + 1), 14);   // solid left
    line(node(nx, j), node(nx, j + 1), 15); // solid right
  }
  for (unsigned int j = ny_solid; j < n_rows; ++j) {
    line(node(0, j), node(0, j + 1), 10);   // fluid inlet
    line(node(nx, j), node(nx, j + 1), 11); // fluid outlet
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, n_rows), node(i + 1, n_rows), 12); // top
  }
  for (unsigned int j = 0; j < n_rows; ++j) {
    const unsigned int physical = j < ny_solid ? 2 : 1;
    for (unsigned int i = 0; i < nx; ++i) {
      out << element++ << " 3 2 " << physical << " 0 " << node(i, j) << ' ' << node(i + 1, j) << ' '
          << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
    }
  }
  out << "$EndElements\n";
  out.close();
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }
}

/// A two-block channel mesh on disk plus the boundary ids the solver sees
/// after reading it back, classified by geometry.
struct TwoBlockMesh {
  std::string path;
  std::map<std::string, unsigned int>
      boundary; // inlet, outlet, top, bottom, solid_left, solid_right
};

/// Reads the mesh back and classifies its boundary ids by geometry (the mesh
/// reader names boundaries `boundary_<id>`, so the ids are all we need).
TwoBlockMesh read_two_block_mesh(const std::filesystem::path &path, const double length,
                                 const double height_fluid, const double height_solid) {
  TwoBlockMesh mesh;
  mesh.path = path.string();

  dealii::Triangulation<2> read_back;
  fem::MeshReader<2> reader(read_back);
  reader.read(mesh.path);
  for (const auto &cell : read_back.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary()) {
        continue;
      }
      const dealii::Point<2> center = cell->face(face)->center();
      const unsigned int id = static_cast<unsigned int>(cell->face(face)->boundary_id());
      const bool fluid_side = center[1] > 0.0;
      if (std::abs(center[1] - height_fluid) < 1e-12) {
        mesh.boundary["top"] = id;
      } else if (std::abs(center[1] + height_solid) < 1e-12) {
        mesh.boundary["bottom"] = id;
      } else if (std::abs(center[0]) < 1e-12) {
        mesh.boundary[fluid_side ? "inlet" : "solid_left"] = id;
      } else if (std::abs(center[0] - length) < 1e-12) {
        mesh.boundary[fluid_side ? "outlet" : "solid_right"] = id;
      }
    }
  }
  std::set<unsigned int> distinct;
  for (const auto &[side, id] : mesh.boundary) {
    distinct.insert(id);
  }
  if (mesh.boundary.size() != 6 || distinct.size() != 6) {
    throw std::runtime_error("two-block mesh does not have six distinct boundaries");
  }
  return mesh;
}

std::string boundary_name(const TwoBlockMesh &mesh, const std::string &side) {
  return "boundary_" + std::to_string(mesh.boundary.at(side));
}

/// The coupled study of the serial regression case, with the numeric boundary
/// names both backends resolve ("boundary_<id>").
fem::Study fsi_study(const TwoBlockMesh &mesh, const std::filesystem::path &output) {
  fem::Study study;
  study.module = fem::ModuleId::multiphysics;
  study.mesh_path = mesh.path;
  study.materials["fluid"] = "dynamic_viscosity=0.1 Pa s";
  study.materials["solid"] = "E=5000 Pa;nu=0.3;rho=1000 kg/m3";
  study.boundary_conditions[boundary_name(mesh, "inlet")] = "inlet=1";
  study.boundary_conditions[boundary_name(mesh, "outlet")] = "outlet";
  study.boundary_conditions[boundary_name(mesh, "top")] = "wall";
  study.boundary_conditions[boundary_name(mesh, "bottom")] = "fixed";
  study.boundary_conditions[boundary_name(mesh, "solid_left")] = "fixed-x";
  study.boundary_conditions[boundary_name(mesh, "solid_right")] = "fixed-x";
  study.solver_parameters["tolerance"] = "1e-9";
  study.solver_parameters["max_coupling_iterations"] = "50";
  study.solver_parameters["output"] = output.string();
  return study;
}

/// Coupled quantities reported by both FSI backends for one run.
struct FsiSummary {
  double interface_displacement = 0.0;
  unsigned int coupling_iterations = 0;
  double coupling_residual = 0.0;
  double outflow = 0.0;
  double velocity_norm = 0.0;
  double pressure_norm = 0.0;
  double strain_energy = 0.0;
};

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  // Written below the build directory so the artifacts survive the run.
  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_fsi_output";
  std::filesystem::create_directories(temp);

  const double length = 4.0;
  const double height_fluid = 1.0;
  const double height_solid = 0.5;

  // Only rank 0 may write the mesh file: a concurrent write from every rank
  // would corrupt it.
  const std::filesystem::path mesh_path = temp / "fem_test_mpi_fsi.msh";
  if (rank == 0) {
    write_two_block_mesh_file(mesh_path, 8, 2, 2, length, height_fluid, height_solid);
  }
  MPI_Barrier(comm);
  const TwoBlockMesh mesh = read_two_block_mesh(mesh_path, length, height_fluid, height_solid);

  // Serial reference on rank 0.
  FsiSummary serial;
  if (rank == 0) {
    try {
      const fem::Study study = fsi_study(mesh, temp / "fem_test_mpi_fsi_serial.vtu");
      fem::FluidStructureInteraction<2> solver;
      check(solver.info().id == "dealii-fsi", "serial reference: backend id");
      solver.prepare(study);
      solver.run();
      check(solver.status() == "solved", "serial reference solves");
      serial.interface_displacement = solver.interface_displacement();
      serial.coupling_iterations = solver.coupling_iterations();
      serial.coupling_residual = solver.coupling_residual();
      serial.outflow = solver.outflow();
      serial.velocity_norm = solver.fluid_velocity_l2_norm();
      serial.pressure_norm = solver.fluid_pressure_l2_norm();
      serial.strain_energy = solver.solid_strain_energy();

      // The reference is the regression case pinned by tests/test_fsi.cc.
      constexpr double interface_displacement_reference = 2.3652320426476069e-4;
      check_close(serial.interface_displacement, interface_displacement_reference, 1e-4,
                  "serial reference: interface displacement matches the pinned value");
    } catch (const std::exception &error) {
      std::cerr << "FAIL: serial reference threw: " << error.what() << '\n';
      ++failures;
    }
  }
  serial.interface_displacement =
      dealii::Utilities::MPI::broadcast(comm, serial.interface_displacement, 0);
  serial.coupling_iterations =
      dealii::Utilities::MPI::broadcast(comm, serial.coupling_iterations, 0);
  serial.coupling_residual = dealii::Utilities::MPI::broadcast(comm, serial.coupling_residual, 0);
  serial.outflow = dealii::Utilities::MPI::broadcast(comm, serial.outflow, 0);
  serial.velocity_norm = dealii::Utilities::MPI::broadcast(comm, serial.velocity_norm, 0);

  // Parallel solve on the full communicator.
  FsiSummary world;
  std::string pvtu_path;
  std::string solid_pvtu_path;
  {
    const fem::Study study = fsi_study(mesh, temp / "fem_test_mpi_fsi_world.vtu");
    fem::ParallelFSI<2> solver(comm);
    check(solver.info().id == "dealii-parallel-fsi", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(solver.info().supports(fem::ModuleId::multiphysics), "backend supports multiphysics");
    check(!solver.info().supports(fem::ModuleId::cfd), "backend supports multiphysics only");
    check(solver.status() == "idle", "initial status is idle");

    solver.prepare(study);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after parallel run");

    world.interface_displacement = solver.interface_displacement();
    world.coupling_iterations = solver.coupling_iterations();
    world.coupling_residual = solver.coupling_residual();
    world.outflow = solver.outflow();
    world.velocity_norm = solver.fluid_velocity_l2_norm();
    world.pressure_norm = solver.fluid_pressure_l2_norm();
    world.strain_energy = solver.solid_strain_energy();
    pvtu_path = solver.output_path();
    solid_pvtu_path = solver.solid_output_path();

    check(world.interface_displacement > 0.0, "interface displacement is positive");
    check(world.coupling_iterations >= 2, "coupling took at least two iterations");
    check(world.coupling_iterations <= 50, "coupling stayed below the iteration cap");
    check(world.coupling_residual <= 1e-9,
          "coupling residual " + to_string(world.coupling_residual) + " is below the tolerance");
    check(world.strain_energy > 0.0, "solid strain energy is positive");
  }

  // The distributed coupled solution agrees with the serial reference.
  check_close(world.interface_displacement, serial.interface_displacement, 1e-4,
              "parallel interface displacement matches the serial reference");
  check_close(world.outflow, serial.outflow, 1e-4, "parallel outflow matches the serial reference");
  check_close(world.velocity_norm, serial.velocity_norm, 1e-4,
              "parallel fluid velocity norm matches the serial reference");
  check(std::abs(static_cast<int>(world.coupling_iterations) -
                 static_cast<int>(serial.coupling_iterations)) <= 2,
        "parallel coupling iterations (" + std::to_string(world.coupling_iterations) +
            ") are within 2 of the serial ones (" + std::to_string(serial.coupling_iterations) +
            ")");
  check(serial.coupling_residual <= 1e-9, "serial reference residual is below the tolerance");

  // The parallel PVTU master records and their pieces. The barrier makes sure
  // every rank has finished writing its piece before the checks.
  MPI_Barrier(comm);
  check(std::string(pvtu_path).ends_with(".pvtu"), "parallel output path is a PVTU record");
  check(std::string(solid_pvtu_path).ends_with(".pvtu"), "solid output path is a PVTU record");
  if (rank == 0) {
    check(std::filesystem::exists(pvtu_path), "fluid PVTU master record exists");
    const std::string record = read_file(pvtu_path);
    check(record.find("velocity") != std::string::npos, "fluid PVTU has the velocity field");
    check(record.find("pressure") != std::string::npos, "fluid PVTU has the pressure field");
    check(record.find("velocity_magnitude") != std::string::npos,
          "fluid PVTU has the velocity magnitude field");
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = std::filesystem::path(pvtu_path).stem().string() + "_rank" +
                                std::to_string(process) + ".vtu";
      check(record.find(piece) != std::string::npos, "fluid PVTU references piece '" + piece + "'");
      check(std::filesystem::exists(std::filesystem::path(pvtu_path).parent_path() / piece),
            "fluid PVTU piece '" + piece + "' exists");
    }
    check(std::filesystem::exists(solid_pvtu_path), "solid PVTU master record exists");
    const std::string solid_record = read_file(solid_pvtu_path);
    check(solid_record.find("displacement") != std::string::npos,
          "solid PVTU has the displacement field");
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = std::filesystem::path(solid_pvtu_path).stem().string() + "_rank" +
                                std::to_string(process) + ".vtu";
      check(std::filesystem::exists(std::filesystem::path(solid_pvtu_path).parent_path() / piece),
            "solid PVTU piece '" + piece + "' exists");
    }
  }

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
  FsiSummary self;
  {
    const fem::Study study =
        fsi_study(mesh, temp / ("fem_test_mpi_fsi_self_" + std::to_string(rank) + ".vtu"));
    fem::ParallelFSI<2> solver(MPI_COMM_SELF);
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "1-rank solve solves");
    self.interface_displacement = solver.interface_displacement();
    self.coupling_iterations = solver.coupling_iterations();
    self.coupling_residual = solver.coupling_residual();

    const double difference = dealii::Utilities::MPI::max(
        std::abs(self.interface_displacement - world.interface_displacement), comm);
    check(difference <= 1e-6 * std::abs(world.interface_displacement),
          "1-rank and " + std::to_string(n_ranks) + "-rank interface displacements agree");
    check(self.coupling_residual <= 1e-9, "1-rank coupling residual is below the tolerance");
  }

  if (rank == 0) {
    std::cout.precision(17);
    std::cout << "[mpi_fsi] ranks=" << n_ranks << " iterations=" << world.coupling_iterations
              << " serial_iterations=" << serial.coupling_iterations
              << " coupling_residual=" << world.coupling_residual
              << " interface_displacement=" << world.interface_displacement
              << " serial_interface_displacement=" << serial.interface_displacement
              << " self_interface_displacement=" << self.interface_displacement
              << " outflow=" << world.outflow << " serial_outflow=" << serial.outflow
              << " velocity_norm=" << world.velocity_norm
              << " serial_velocity_norm=" << serial.velocity_norm
              << " strain_energy=" << world.strain_energy << '\n';
  }

  const int local_failures = failures;
  const int total_failures = dealii::Utilities::MPI::sum(local_failures, comm);
  return total_failures == 0 ? 0 : 1;
}
