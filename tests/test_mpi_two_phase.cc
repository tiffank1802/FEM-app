// MPI-parallel two-phase Darcy flow against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_two_phase) on the
// Buckley-Leverett benchmark of tests/test_two_phase_flow.cc: water is
// injected on the left of a [0, 1] x [0, 1] rectangle (pressure 1, saturation
// 1), oil at pressure 0 is on the right, top and bottom are no-flow, and the
// relative permeabilities are quadratic with unit viscosities. The analytical
// solution is the classical Buckley-Leverett profile (shock up to the tangent
// saturation S_f = 1/sqrt(2), then a rarefaction).
//
// What is checked:
// - rank 0 solves the serial `TwoPhaseFlow` backend as the reference,
// - all ranks solve the same study with `ParallelTwoPhaseFlow` on
//   MPI_COMM_WORLD,
// - the parallel saturation profile agrees with the serial one: the shock
//   front position and the L1 norm of the profile difference,
// - the parallel mass diagnostics (saturation integral, injected volume)
//   agree with the serial ones and with each other (MPI reductions),
// - every rank solves again on MPI_COMM_SELF, so the 1-rank and N-rank
//   results must agree (rank independence),
// - the PVTU master record and its pieces exist and carry the velocity,
//   pressure and saturation fields.
//
// Tolerances:
// - front position serial vs parallel: absolute 0.25 cell width. The front is
//   interpolated between cell averages, so the two discretizations agree much
//   closer than one cell; a quarter cell leaves room for the MUMPS/UMFPACK
//   round-off without hiding a real shift.
// - L1 profile difference serial vs parallel: 1e-6 (the L1 error of each
//   profile against the analytical solution is of order 1e-2; the two runs
//   solve the same discrete equations, so the difference is round-off level).
// - saturation integral and injected volume: relative 1e-8.
// - 1 rank vs N ranks: relative 1e-8 on the integral and the injected volume,
//   absolute 1e-6 on the L1 error and 0.25 cell width on the front.
//
// No extra mpiexec flags are needed for 2 ranks in the deal.II container
// (OpenMPI, 4 slots): the CTest command is plain `mpiexec -n 2`. Pass
// `--oversubscribe` when asking for more ranks than slots and
// `--allow-run-as-root` only when the container runs as root.

#include <fem/io/mesh_reader.h>
#include <fem/solvers/parallel_two_phase_flow.h>
#include <fem/solvers/two_phase_flow.h>

#include <deal.II/base/mpi.h>
#include <deal.II/grid/tria.h>

#include <algorithm>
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
#include <utility>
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

/// A rectangle mesh on disk plus the boundary ids the solver sees after
/// reading the file back, classified by geometry.
struct RectangleMesh {
  std::string path;
  std::map<std::string, unsigned int> boundary; // "left", "right", "bottom", "top"
};

/// Writes a [0, L] x [0, H] rectangle with nx x ny quadrilateral cells in Gmsh
/// MSH 2.2 with physical groups (1 = left, 2 = right, 3 = bottom, 4 = top,
/// 5 = domain). Only rank 0 may write it (a concurrent write from every rank
/// would corrupt the file), then every rank reads it back to learn the
/// boundary ids.
void write_rectangle_mesh_file(const std::filesystem::path &path, const unsigned int nx,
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
         "2 5 \"domain\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << length * i / nx << ' ' << height * j / ny << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int n_cells = nx * ny;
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
      out << element++ << " 3 2 5 0 " << node(i, j) << ' ' << node(i + 1, j) << ' '
          << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
    }
  }
  out << "$EndElements\n";
  out.close();
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }
}

/// Reads a rectangle mesh written by write_rectangle_mesh_file() and
/// classifies its boundary ids by geometry.
RectangleMesh read_rectangle_mesh(const std::filesystem::path &path, const double length,
                                  const double height) {
  RectangleMesh mesh;
  mesh.path = path.string();

  dealii::Triangulation<2> read_back;
  fem::MeshReader<2> reader(read_back);
  reader.read(mesh.path);
  const double length_tolerance = 1e-12 * std::max(length, height);
  for (const auto &cell : read_back.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary()) {
        continue;
      }
      const dealii::Point<2> center = cell->face(face)->center();
      const unsigned int id = static_cast<unsigned int>(cell->face(face)->boundary_id());
      if (std::abs(center[0]) < length_tolerance) {
        mesh.boundary["left"] = id;
      } else if (std::abs(center[0] - length) < length_tolerance) {
        mesh.boundary["right"] = id;
      } else if (std::abs(center[1]) < length_tolerance) {
        mesh.boundary["bottom"] = id;
      } else if (std::abs(center[1] - height) < length_tolerance) {
        mesh.boundary["top"] = id;
      }
    }
  }
  std::set<unsigned int> distinct;
  for (const auto &[side, id] : mesh.boundary) {
    distinct.insert(id);
  }
  if (mesh.boundary.size() != 4 || distinct.size() != 4) {
    throw std::runtime_error("rectangle mesh does not have four distinct boundaries");
  }
  return mesh;
}

std::string boundary_name(const RectangleMesh &mesh, const std::string &side) {
  return "boundary_" + std::to_string(mesh.boundary.at(side));
}

/// Study of the Buckley-Leverett benchmark: water injected on the left
/// (pressure 1, saturation 1), oil at pressure 0 on the right, no-flow top and
/// bottom, quadratic relative permeabilities and unit viscosities.
fem::Study buckley_leverett_study(const RectangleMesh &mesh, const double end_time,
                                  const std::filesystem::path &output) {
  fem::Study study;
  study.module = fem::ModuleId::cfd;
  study.mesh_path = mesh.path;
  study.materials["domain"] = "permeability=1; viscosity_wetting=1 Pa s; "
                              "viscosity_nonwetting=1 Pa s";
  study.boundary_conditions[boundary_name(mesh, "left")] = "pressure=1; saturation=1";
  study.boundary_conditions[boundary_name(mesh, "right")] = "pressure=0";
  study.boundary_conditions[boundary_name(mesh, "bottom")] = "no_flow";
  study.boundary_conditions[boundary_name(mesh, "top")] = "no_flow";
  study.solver_parameters["end_time"] = to_string(end_time);
  study.solver_parameters["output"] = output.string();
  return study;
}

// --- Analytical Buckley-Leverett solution for the unit-viscosity, quadratic
// --- relative-permeability case -------------------------------------------

double analytical_fractional_flow(const double s) {
  const double wetting = s * s;
  const double nonwetting = (1.0 - s) * (1.0 - s);
  return wetting / (wetting + nonwetting);
}

double analytical_fractional_flow_derivative(const double s) {
  const double wetting = s * s;
  const double nonwetting = (1.0 - s) * (1.0 - s);
  const double denominator = wetting + nonwetting;
  const double derivative = 2.0 * s - 2.0 * (1.0 - s);
  return (2.0 * s * denominator - wetting * derivative) / (denominator * denominator);
}

/// Tangent (shock) saturation: the root of F(S) - S F'(S) in (0,1), which is
/// 1/sqrt(2) for this fractional flow.
double front_saturation() {
  double lower = 0.5;
  double upper = 0.9;
  for (int i = 0; i < 200; ++i) {
    const double middle = 0.5 * (lower + upper);
    if (analytical_fractional_flow(middle) -
            middle * analytical_fractional_flow_derivative(middle) <
        0.0) {
      lower = middle;
    } else {
      upper = middle;
    }
  }
  return 0.5 * (lower + upper);
}

/// Saturation profile sorted by x (one cell per column in the benchmark).
template <typename Sample>
std::vector<std::pair<double, double>> sorted_profile(const std::vector<Sample> &samples) {
  std::vector<std::pair<double, double>> profile;
  profile.reserve(samples.size());
  for (const auto &sample : samples) {
    profile.emplace_back(sample.center[0], sample.saturation);
  }
  std::sort(profile.begin(), profile.end());
  return profile;
}

/// Position where the profile crosses @p threshold from above (linear
/// interpolation between cell centres); -1 when it never does.
double front_position(const std::vector<std::pair<double, double>> &profile,
                      const double threshold) {
  for (std::size_t i = 0; i + 1 < profile.size(); ++i) {
    if (profile[i].second >= threshold && profile[i + 1].second < threshold) {
      const double fraction =
          (profile[i].second - threshold) / (profile[i].second - profile[i + 1].second);
      return profile[i].first + fraction * (profile[i + 1].first - profile[i].first);
    }
  }
  return -1.0;
}

/// L1 norm of the difference of two profiles matched by cell-centre x: both
/// runs use the same mesh, so the x coordinates coincide to round-off.
double l1_profile_difference(const std::vector<std::pair<double, double>> &a,
                             const std::vector<std::pair<double, double>> &b,
                             const double cell_width) {
  if (a.size() != b.size()) {
    return std::numeric_limits<double>::max();
  }
  double difference = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    if (std::abs(a[i].first - b[i].first) > 1e-12) {
      return std::numeric_limits<double>::max();
    }
    difference += std::abs(a[i].second - b[i].second) * cell_width;
  }
  return difference;
}

/// Metrics of one Buckley-Leverett run, reduced over ranks where needed.
struct RunResult {
  double front = 0.0;
  double l1_error = 0.0;
  double saturation_integral = 0.0;
  double injected_volume = 0.0;
  double time = 0.0;
  unsigned int steps = 0;
  std::vector<std::pair<double, double>> profile;
};

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_two_phase_output";
  if (rank == 0) {
    std::filesystem::create_directories(temp);
  }
  MPI_Barrier(comm);

  const double length = 1.0;
  const double height = 1.0;
  const unsigned int nx = 50;
  const double cell_width = length / nx;
  const double end_time = 0.4;

  const std::filesystem::path mesh_path = temp / "fem_test_mpi_two_phase.msh";
  if (rank == 0) {
    write_rectangle_mesh_file(mesh_path, nx, 1, length, height);
  }
  MPI_Barrier(comm);
  const RectangleMesh mesh = read_rectangle_mesh(mesh_path, length, height);

  // Serial reference on rank 0, with the same study vocabulary as the MPI run
  // (boundary names are boundary_<id> in both backends).
  RunResult serial;
  if (rank == 0) {
    fem::Study serial_study =
        buckley_leverett_study(mesh, end_time, temp / "fem_test_mpi_two_phase_serial.vtu");
    fem::TwoPhaseFlow<2> serial_solver;
    serial_solver.prepare(serial_study);
    serial_solver.run();
    check(serial_solver.status() == "solved", "serial reference solves");
    serial.time = serial_solver.time();
    serial.steps = serial_solver.time_steps();
    serial.saturation_integral = serial_solver.saturation_integral();
    serial.injected_volume = serial_solver.injected_volume();
    serial.profile = sorted_profile(serial_solver.saturation_samples());
    serial.front = front_position(serial.profile, 0.5 * front_saturation());
  }

  // Broadcast the serial reference: front, L1 error, diagnostics and profile.
  serial.front = dealii::Utilities::MPI::broadcast(comm, serial.front, 0);
  serial.saturation_integral =
      dealii::Utilities::MPI::broadcast(comm, serial.saturation_integral, 0);
  serial.injected_volume = dealii::Utilities::MPI::broadcast(comm, serial.injected_volume, 0);
  serial.steps = dealii::Utilities::MPI::broadcast(comm, serial.steps, 0);
  {
    std::vector<double> flat;
    if (rank == 0) {
      for (const auto &[x, saturation] : serial.profile) {
        flat.push_back(x);
        flat.push_back(saturation);
      }
    }
    flat = dealii::Utilities::MPI::broadcast(comm, flat, 0);
    serial.profile.clear();
    for (std::size_t i = 0; i + 1 < flat.size(); i += 2) {
      serial.profile.emplace_back(flat[i], flat[i + 1]);
    }
  }

  // Parallel solve on the full communicator.
  RunResult world;
  std::string pvtu_path;
  {
    fem::Study parallel_study =
        buckley_leverett_study(mesh, end_time, temp / "fem_test_mpi_two_phase_world.pvtu");
    fem::ParallelTwoPhaseFlow<2> solver(comm);
    check(solver.info().id == "dealii-parallel-two-phase-flow", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(solver.info().supports(fem::ModuleId::cfd), "backend supports cfd");
    check(solver.status() == "idle", "initial status is idle");

    solver.prepare(parallel_study);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after parallel run");

    world.time = solver.time();
    world.steps = solver.time_steps();
    world.saturation_integral = solver.saturation_integral();
    world.injected_volume = solver.injected_volume();
    world.profile = sorted_profile(solver.saturation_samples());
    world.front = front_position(world.profile, 0.5 * front_saturation());
    world.l1_error = l1_profile_difference(world.profile, serial.profile, cell_width);
    pvtu_path = solver.output_path();

    check(std::abs(world.time - end_time) < 1e-10, "parallel run reaches the end time");
    check(world.steps > 0, "parallel run has at least one time step");
    check(world.profile.size() == nx, "parallel run has one saturation sample per column (got " +
                                          std::to_string(world.profile.size()) + ")");
  }

  // Agreement with the serial reference.
  check_close_absolute(world.front, serial.front, 0.25 * cell_width,
                       "parallel shock front matches the serial front");
  check(world.l1_error <= 1e-6, "parallel saturation profile matches the serial profile in L1 (" +
                                    to_string(world.l1_error) + ")");
  check_close(world.saturation_integral, serial.saturation_integral, 1e-8,
              "parallel saturation integral matches the serial reference");
  check_close(world.injected_volume, serial.injected_volume, 1e-8,
              "parallel injected volume matches the serial reference");
  // Without capillary pressure the wetting fluid only enters by advection, so
  // the saturation integral must match the injected volume (mass conservation,
  // both reduced over ranks).
  check(std::abs(world.saturation_integral - world.injected_volume) <= 1e-6,
        "parallel saturation integral matches the injected volume (" +
            to_string(world.saturation_integral) + " vs " + to_string(world.injected_volume) + ")");

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
  RunResult self;
  {
    fem::Study self_study = buckley_leverett_study(
        mesh, end_time, temp / ("fem_test_mpi_two_phase_self_" + std::to_string(rank) + ".pvtu"));
    fem::ParallelTwoPhaseFlow<2> self_solver(MPI_COMM_SELF);
    self_solver.prepare(self_study);
    self_solver.run();
    check(self_solver.status() == "solved", "1-rank solve solves");
    self.time = self_solver.time();
    self.saturation_integral = self_solver.saturation_integral();
    self.injected_volume = self_solver.injected_volume();
    self.profile = sorted_profile(self_solver.saturation_samples());
    self.front = front_position(self.profile, 0.5 * front_saturation());
    self.l1_error = l1_profile_difference(self.profile, world.profile, cell_width);

    check_close_absolute(self.front, world.front, 0.25 * cell_width,
                         "1-rank and N-rank fronts agree");
    check(self.l1_error <= 1e-6,
          "1-rank and N-rank profiles agree in L1 (" + to_string(self.l1_error) + ")");
    check_close(self.saturation_integral, world.saturation_integral, 1e-8,
                "1-rank and N-rank saturation integrals agree");
    check_close(self.injected_volume, world.injected_volume, 1e-8,
                "1-rank and N-rank injected volumes agree");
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
    check(record.find("saturation") != std::string::npos, "PVTU record has the saturation field");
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
        check(data.find("saturation") != std::string::npos,
              "piece '" + piece + "' has the saturation field");
      }
    }
  }

  // Rejected input: the prototype's explicit transport supports RT0/DGQ0 only.
  {
    fem::Study broken =
        buckley_leverett_study(mesh, end_time, temp / "fem_test_mpi_two_phase_broken.pvtu");
    broken.solver_parameters["degree"] = "1";
    bool thrown = false;
    try {
      fem::ParallelTwoPhaseFlow<2> solver(comm);
      solver.prepare(broken);
      solver.run();
    } catch (const std::exception &error) {
      thrown = std::string(error.what()).find("degree=0") != std::string::npos;
    }
    const unsigned int any_thrown = dealii::Utilities::MPI::max(thrown ? 1u : 0u, comm);
    check(any_thrown != 0, "higher-order space is rejected");
    check(thrown, "higher-order space is rejected with the expected message");
  }

  if (rank == 0) {
    std::cout << "[mpi_two_phase] ranks=" << n_ranks << " steps=" << world.steps
              << " front=" << world.front << " serial_front=" << serial.front
              << " l1_difference=" << world.l1_error
              << " saturation_integral=" << world.saturation_integral
              << " injected_volume=" << world.injected_volume
              << " serial_integral=" << serial.saturation_integral << " self_front=" << self.front
              << " self_l1_difference=" << self.l1_error << '\n';
  }

  const int total_failures = dealii::Utilities::MPI::sum(failures, comm);
  return total_failures == 0 ? 0 : 1;
}
