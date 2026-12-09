// MPI-parallel Stokes against the serial backend and the exact solution.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_stokes) on the
// Poiseuille channel benchmark of tests/test_stokes.cc: a [0, L] x [0, H]
// channel driven by a constant body force f, no-slip walls, exact parabolic
// inflow and a zero-pressure outlet. The exact solution
//
//   u_x(y) = f / (2 mu) y (H - y),   u_y = 0,   p = 0
//
// is polynomial, so Taylor-Hood Q2/Q1 represents it exactly and the discrete
// solution must match it to solver precision.
//
// What is checked:
// - rank 0 solves the serial `Stokes` backend as the reference,
// - all ranks solve the same study with `ParallelStokes` on MPI_COMM_WORLD,
// - the velocity L2 error of the parallel solution is recomputed against the
//   exact profile on the distributed DoFHandler (`velocity_l2_error`),
// - the parallel norms and outflow agree with the serial reference,
// - every rank solves again on MPI_COMM_SELF, so the 1-rank and N-rank
//   solutions must agree (rank independence),
// - the PVTU master record and its pieces exist and carry the velocity,
//   pressure and velocity magnitude fields,
// - a no-flow case (all walls, no pressure boundary) exercises the pressure
//   gauge pin of the parallel constraints.
//
// Tolerances:
// - serial vs parallel: relative 1e-6 on the velocity norm and the outflow,
//   absolute 1e-8 on the (zero) pressure and divergence norms. Both backends
//   use a direct solve (UMFPACK vs MUMPS) so they agree to round-off, but the
//   factorizations and orderings differ.
// - velocity L2 error: <= 1e-9 * exact velocity norm, like the serial test.
// - 1 rank vs N ranks: relative 1e-8 on the velocity norm and the outflow.

#include <fem/io/mesh_reader.h>
#include <fem/solvers/parallel_stokes.h>
#include <fem/solvers/stokes.h>

#include <deal.II/base/function.h>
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

void check_close_absolute(const double value, const double reference, const double tolerance,
                          const std::string &what) {
  if (!(std::abs(value - reference) <= tolerance)) {
    std::cerr << "FAIL: " << what << ": value " << value << " vs reference " << reference
              << " (absolute error " << std::abs(value - reference) << " > " << tolerance << ")\n";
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

/// A channel mesh on disk plus the boundary ids the solver will see after
/// reading the file back, classified by geometry.
struct ChannelMesh {
  std::string path;
  std::map<std::string, unsigned int> boundary; // "left", "right", "bottom", "top"
  bool simplex = false;
};

/// Writes a [0, L] x [0, H] channel with nx x ny cells, as quadrilaterals or
/// triangles, in Gmsh MSH 2.2 with physical groups (1 = left, 2 = right,
/// 3 = bottom, 4 = top, 5 = domain). Same generator as tests/test_stokes.cc:
/// GridOut's MSH 1.0 output loses boundary ids, so the file is written by
/// hand. Only rank 0 may write it (a concurrent write from every rank would
/// corrupt the file), so the channels of an MPI run are written once and then
/// read back with read_channel_mesh().
void write_channel_mesh_file(const std::filesystem::path &path, const unsigned int nx,
                             const unsigned int ny, const double length, const double height,
                             const bool simplex) {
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
         "2 5 \"domain\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << length * i / nx << ' ' << height * j / ny << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int n_cells = nx * ny * (simplex ? 2U : 1U);
  const unsigned int n_lines = 2 * nx + 2 * ny;
  out << "$Elements\n" << n_cells + n_lines << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, 0), node(i + 1, 0), 3); // bottom
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, ny), node(i + 1, ny), 4); // top
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(node(0, j), node(0, j + 1), 1); // left
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(node(nx, j), node(nx, j + 1), 2); // right
  }

  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      const unsigned int a = node(i, j);
      const unsigned int b = node(i + 1, j);
      const unsigned int c = node(i + 1, j + 1);
      const unsigned int d = node(i, j + 1);
      if (simplex) {
        out << element++ << " 2 2 5 0 " << a << ' ' << b << ' ' << c << '\n';
        out << element++ << " 2 2 5 0 " << a << ' ' << c << ' ' << d << '\n';
      } else {
        out << element++ << " 3 2 5 0 " << a << ' ' << b << ' ' << c << ' ' << d << '\n';
      }
    }
  }
  out << "$EndElements\n";
  out.close();
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }
}

/// Reads a channel mesh written by write_channel_mesh_file() and classifies
/// its boundary ids by geometry.
ChannelMesh read_channel_mesh(const std::filesystem::path &path, const double length,
                              const double height, const bool simplex) {
  ChannelMesh mesh;
  mesh.path = path.string();
  mesh.simplex = simplex;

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
      if (std::abs(center[0]) < 1e-12) {
        mesh.boundary["left"] = id;
      } else if (std::abs(center[0] - length) < 1e-12) {
        mesh.boundary["right"] = id;
      } else if (std::abs(center[1]) < 1e-12) {
        mesh.boundary["bottom"] = id;
      } else if (std::abs(center[1] - height) < 1e-12) {
        mesh.boundary["top"] = id;
      }
    }
  }
  std::set<unsigned int> distinct;
  for (const auto &[side, id] : mesh.boundary) {
    distinct.insert(id);
  }
  if (mesh.boundary.size() != 4 || distinct.size() != 4) {
    throw std::runtime_error("channel mesh does not have four distinct boundaries");
  }
  return mesh;
}

std::string boundary_name(const ChannelMesh &mesh, const std::string &side) {
  return "boundary_" + std::to_string(mesh.boundary.at(side));
}

/// Exact velocity of the Poiseuille benchmark: u_x(y) = f/(2 mu) y (H - y),
/// u_y = 0, embedded in the dim+1 components of the Taylor-Hood system.
class PoiseuilleVelocity : public dealii::Function<2> {
public:
  PoiseuilleVelocity(const double body_force, const double viscosity, const double height)
      : dealii::Function<2>(3), body_force_(body_force), viscosity_(viscosity), height_(height) {}

  double value(const dealii::Point<2> &point, const unsigned int component) const override {
    if (component != 0) {
      return 0.0;
    }
    return body_force_ / (2.0 * viscosity_) * point[1] * (height_ - point[1]);
  }

private:
  double body_force_;
  double viscosity_;
  double height_;
};

/// Study of the body-force-driven Poiseuille benchmark: exact parabolic
/// inflow on the left, zero-pressure outlet on the right, no-slip walls.
fem::Study poiseuille_study(const ChannelMesh &mesh, const double viscosity,
                            const double body_force, const double peak,
                            const std::filesystem::path &output) {
  fem::Study study;
  study.module = fem::ModuleId::cfd;
  study.mesh_path = mesh.path;
  study.materials["domain"] = "dynamic_viscosity=" + to_string(viscosity) + " Pa s";
  study.boundary_conditions[boundary_name(mesh, "left")] = "inlet=" + to_string(peak);
  study.boundary_conditions[boundary_name(mesh, "right")] = "outlet";
  study.boundary_conditions[boundary_name(mesh, "bottom")] = "wall";
  study.boundary_conditions[boundary_name(mesh, "top")] = "no_slip";
  study.solver_parameters["degree"] = "2";
  study.solver_parameters["body_force"] = to_string(body_force) + ",0";
  study.solver_parameters["output"] = output.string();
  return study;
}

/// Quantities reported by both Stokes backends for one run.
struct SolutionSummary {
  std::size_t n_dofs = 0;
  double velocity_norm = 0.0;
  double pressure_norm = 0.0;
  double divergence_norm = 0.0;
  double outflow = 0.0;
};

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_stokes_output";
  std::filesystem::create_directories(temp);

  const double length = 4.0;
  const double height = 1.0;
  const double viscosity = 0.1;
  const double body_force = 1.0;
  const double peak = body_force * height * height / (8.0 * viscosity);

  const ChannelMesh mesh = [&] {
    const std::filesystem::path mesh_path = temp / "fem_test_mpi_stokes_channel.msh";
    if (rank == 0) {
      write_channel_mesh_file(mesh_path, 8, 2, length, height, false);
    }
    MPI_Barrier(comm);
    return read_channel_mesh(mesh_path, length, height, false);
  }();

  const double exact_flux = body_force / (2.0 * viscosity) * height * height * height / 6.0;
  const double exact_norm =
      std::sqrt(length * (body_force / (2.0 * viscosity)) * (body_force / (2.0 * viscosity)) *
                height * height * height * height * height / 30.0);
  const PoiseuilleVelocity exact_velocity(body_force, viscosity, height);

  // Serial reference on rank 0, with the same study vocabulary as the MPI run.
  SolutionSummary serial;
  if (rank == 0) {
    fem::Study serial_study = poiseuille_study(mesh, viscosity, body_force, peak,
                                               temp / "fem_test_mpi_stokes_serial.vtu");
    fem::Stokes<2> serial_solver;
    serial_solver.prepare(serial_study);
    serial_solver.run();
    check(serial_solver.status() == "solved", "serial reference solves");
    serial.n_dofs = serial_solver.n_dofs();
    serial.velocity_norm = serial_solver.velocity_l2_norm();
    serial.pressure_norm = serial_solver.pressure_l2_norm();
    serial.divergence_norm = serial_solver.divergence_l2_norm();
    serial.outflow = serial_solver.outflow();
  }

  // Parallel solve on the full communicator.
  SolutionSummary world;
  double world_error = 0.0;
  std::string pvtu_path;
  {
    fem::Study parallel_study =
        poiseuille_study(mesh, viscosity, body_force, peak, temp / "fem_test_mpi_stokes_world.vtu");
    fem::ParallelStokes<2> solver(comm);
    check(solver.info().id == "dealii-parallel-stokes", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(solver.info().supports(fem::ModuleId::cfd), "backend supports cfd");
    check(solver.status() == "idle", "initial status is idle");

    solver.prepare(parallel_study);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after parallel run");

    world.n_dofs = solver.n_dofs();
    world.velocity_norm = solver.velocity_l2_norm();
    world.pressure_norm = solver.pressure_l2_norm();
    world.divergence_norm = solver.divergence_l2_norm();
    world.outflow = solver.outflow();
    world_error = solver.velocity_l2_error(exact_velocity);
    pvtu_path = solver.output_path();
  }

  // The distributed solution agrees with the exact polynomial solution.
  check(world_error <= 1e-9 * exact_norm, "parallel velocity L2 error " + to_string(world_error) +
                                              " is at solver precision (exact norm " +
                                              to_string(exact_norm) + ")");
  check_close(world.velocity_norm, exact_norm, 1e-6,
              "parallel velocity L2 norm matches the exact norm");
  check_close(world.outflow, exact_flux, 1e-6, "parallel outflow matches the exact flux");
  check(world.pressure_norm <= 1e-8,
        "parallel pressure is zero (L2 norm " + to_string(world.pressure_norm) + ")");
  check(world.divergence_norm <= 1e-8,
        "parallel discrete divergence vanishes (L2 norm " + to_string(world.divergence_norm) + ")");

  // The distributed solution agrees with the serial reference.
  const double serial_velocity_norm =
      dealii::Utilities::MPI::broadcast(comm, serial.velocity_norm, 0);
  const double serial_pressure_norm =
      dealii::Utilities::MPI::broadcast(comm, serial.pressure_norm, 0);
  const double serial_divergence_norm =
      dealii::Utilities::MPI::broadcast(comm, serial.divergence_norm, 0);
  const double serial_outflow = dealii::Utilities::MPI::broadcast(comm, serial.outflow, 0);
  check_close(world.velocity_norm, serial_velocity_norm, 1e-6,
              "parallel velocity norm matches the serial reference");
  check_close_absolute(world.pressure_norm, serial_pressure_norm, 1e-8,
                       "parallel pressure norm matches the serial reference");
  check_close_absolute(world.divergence_norm, serial_divergence_norm, 1e-8,
                       "parallel divergence norm matches the serial reference");
  check_close(world.outflow, serial_outflow, 1e-6, "parallel outflow matches the serial reference");

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
  SolutionSummary self;
  {
    fem::Study self_study =
        poiseuille_study(mesh, viscosity, body_force, peak,
                         temp / ("fem_test_mpi_stokes_self_" + std::to_string(rank) + ".vtu"));
    fem::ParallelStokes<2> self_solver(MPI_COMM_SELF);
    self_solver.prepare(self_study);
    self_solver.run();
    check(self_solver.status() == "solved", "1-rank solve solves");
    self.velocity_norm = self_solver.velocity_l2_norm();
    self.pressure_norm = self_solver.pressure_l2_norm();
    self.divergence_norm = self_solver.divergence_l2_norm();
    self.outflow = self_solver.outflow();

    const double velocity_difference =
        dealii::Utilities::MPI::max(std::abs(self.velocity_norm - world.velocity_norm), comm);
    const double outflow_difference =
        dealii::Utilities::MPI::max(std::abs(self.outflow - world.outflow), comm);
    const double pressure_difference =
        dealii::Utilities::MPI::max(std::abs(self.pressure_norm - world.pressure_norm), comm);
    check(velocity_difference <= 1e-8 * world.velocity_norm,
          "1-rank and N-rank velocity norms agree");
    check(outflow_difference <= 1e-8 * std::abs(world.outflow), "1-rank and N-rank outflows agree");
    check(pressure_difference <= 1e-8, "1-rank and N-rank pressure norms agree");
  }

  // The parallel PVTU master record and its pieces. The barrier makes sure
  // every rank has finished writing its piece before the checks.
  MPI_Barrier(comm);
  check(std::string(pvtu_path).ends_with(".pvtu"), "parallel output path is a PVTU record");
  if (rank == 0) {
    check(std::filesystem::exists(pvtu_path), "PVTU master record exists");
    const std::string record = read_file(pvtu_path);
    check(record.find("velocity") != std::string::npos, "PVTU record has the velocity field");
    check(record.find("pressure") != std::string::npos, "PVTU record has the pressure field");
    check(record.find("velocity_magnitude") != std::string::npos,
          "PVTU record has the velocity magnitude field");
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = std::filesystem::path(pvtu_path).stem().string() + "_rank" +
                                std::to_string(process) + ".vtu";
      check(record.find(piece) != std::string::npos,
            "PVTU record references piece '" + piece + "'");
      const std::filesystem::path piece_path =
          std::filesystem::path(pvtu_path).parent_path() / piece;
      check(std::filesystem::exists(piece_path), "PVTU piece '" + piece + "' exists");
      if (std::filesystem::exists(piece_path)) {
        const std::string data = read_file(piece_path);
        check(data.find("velocity") != std::string::npos,
              "piece '" + piece + "' has the velocity field");
        check(data.find("pressure") != std::string::npos,
              "piece '" + piece + "' has the pressure field");
        check(data.find("velocity_magnitude") != std::string::npos,
              "piece '" + piece + "' has the velocity magnitude field");
      }
    }
  }

  // No-flow case: all walls, no pressure boundary, so the pressure gauge is
  // pinned in the parallel constraints.
  {
    fem::Study noflow;
    noflow.module = fem::ModuleId::cfd;
    noflow.mesh_path = mesh.path;
    noflow.materials["domain"] = "mu=0.1";
    noflow.solver_parameters["output"] = (temp / "fem_test_mpi_stokes_noflow.vtu").string();
    fem::ParallelStokes<2> solver(comm);
    solver.prepare(noflow);
    solver.run();
    check(solver.status() == "solved", "no-flow: status after run");
    check(solver.velocity_l2_norm() < 1e-12, "no-flow: velocity is zero");
    check(solver.pressure_l2_norm() < 1e-10, "no-flow: pressure is zero");
    check(solver.divergence_l2_norm() < 1e-12, "no-flow: divergence is zero");
    check_close_absolute(solver.viscosity(), 0.1, 1e-15, "no-flow: mu alias is accepted");
  }

  // Rejected input: the Taylor-Hood pair needs a velocity degree of 2 or more.
  {
    fem::Study broken = poiseuille_study(mesh, viscosity, body_force, peak,
                                         temp / "fem_test_mpi_stokes_broken.vtu");
    broken.solver_parameters["degree"] = "1";
    bool thrown = false;
    try {
      fem::ParallelStokes<2> solver(comm);
      solver.prepare(broken);
      solver.run();
    } catch (const std::exception &error) {
      thrown = std::string(error.what()).find("at least 2") != std::string::npos;
    }
    const unsigned int any_thrown = dealii::Utilities::MPI::max(thrown ? 1u : 0u, comm);
    check(any_thrown != 0, "degree below Taylor-Hood is rejected");
    check(thrown, "degree below Taylor-Hood is rejected with the expected message");
  }

  if (rank == 0) {
    std::cout << "[mpi_stokes] ranks=" << n_ranks << " n_dofs=" << world.n_dofs
              << " velocity_l2_error=" << world_error << " exact_norm=" << exact_norm
              << " velocity_norm=" << world.velocity_norm
              << " pressure_norm=" << world.pressure_norm
              << " divergence_norm=" << world.divergence_norm << " outflow=" << world.outflow
              << " serial_velocity_norm=" << serial_velocity_norm
              << " serial_outflow=" << serial_outflow
              << " self_velocity_norm=" << self.velocity_norm << '\n';
  }

  const int local_failures = failures;
  const int total_failures = dealii::Utilities::MPI::sum(local_failures, comm);
  return total_failures == 0 ? 0 : 1;
}
