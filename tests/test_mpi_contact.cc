// MPI-parallel frictionless contact against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_contact) on the 3d
// hex block-compression case of tests/test_contact.cc: a 10 mm cube on a rigid
// plane (bottom face in contact), symmetry planes x = 0 and y = 0, 10 MPa
// compressive traction on the top face, three load steps.
// - rank 0 computes the serial `ContactMechanics` reference and writes its VTU,
// - all ranks solve with `ParallelContact` on MPI_COMM_WORLD,
// - every rank solves again on MPI_COMM_SELF to check rank independence,
// - rank 0 reads the serial VTU and the per-rank pieces of the parallel PVTU
//   and compares the nodal displacement fields.
//
// Tolerances:
// - serial vs parallel contact force, maximum contact pressure and
//   displacement norm: relative 1e-6. Both backends solve the same active-set
//   problem but use different direct solvers (UMFPACK serial, MUMPS parallel)
//   and orderings, so the fields agree to solver accuracy, not bitwise.
// - 1 rank vs N ranks: relative 1e-8 on the contact force, the maximum
//   pressure and the displacement norm; the same MUMPS solver runs on a
//   different partition.
//
// mpiexec flags: the container runs as an unprivileged user, so plain
// `mpiexec -n 2` works; only root inside a container would need
// `--allow-run-as-root` (OpenMPI) / `OMPI_ALLOW_RUN_AS_ROOT=1`.

#include <fem/solvers/contact.h>
#include <fem/solvers/parallel_contact.h>

#include <deal.II/base/mpi.h>
#include <deal.II/base/utilities.h>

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

/// Numbers between the first '>' after @p position and the closing
/// </DataArray> tag.
std::vector<double> parse_data_array(const std::string &vtu, const std::size_t position) {
  const std::size_t start = vtu.find('>', position);
  const std::size_t end = vtu.find("</DataArray>", start);
  if (start == std::string::npos || end == std::string::npos) {
    return {};
  }
  std::istringstream stream(vtu.substr(start + 1, end - start - 1));
  std::vector<double> values;
  double value = 0.0;
  while (stream >> value) {
    values.push_back(value);
  }
  return values;
}

/// Numbers of the DataArray named @p name in a VTU file.
std::vector<double> data_array(const std::string &vtu, const std::string &name) {
  const std::string marker = "Name=\"" + name + "\"";
  const std::size_t position = vtu.find(marker);
  if (position == std::string::npos) {
    return {};
  }
  return parse_data_array(vtu, position);
}

/// Numbers of the (unnamed) DataArray inside the <Points> block.
std::vector<double> points_array(const std::string &vtu) {
  const std::size_t points = vtu.find("<Points>");
  const std::size_t position =
      points == std::string::npos ? std::string::npos : vtu.find("<DataArray", points);
  if (position == std::string::npos) {
    return {};
  }
  return parse_data_array(vtu, position);
}

using Point = std::array<double, 3>;
using Displacement = std::array<double, 3>;

/// Point fields of one VTU file, keyed by point coordinate.
struct Fields {
  std::map<Point, Displacement> displacement;
  std::map<Point, double> pressure;
};

/// Reads the displacement and contact pressure point data of a plain-text VTU
/// file.
Fields read_fields(const std::filesystem::path &path) {
  const std::string vtu = read_file(path);
  const std::vector<double> points = points_array(vtu);
  const std::vector<double> displacement = data_array(vtu, "displacement");
  const std::vector<double> pressure = data_array(vtu, "contact_pressure");
  if (points.empty() || points.size() % 3 != 0) {
    throw std::runtime_error("'" + path.string() + "' has no 3d point coordinates");
  }
  const std::size_t n_points = points.size() / 3;
  if (displacement.size() != 3 * n_points || pressure.size() != n_points) {
    throw std::runtime_error("'" + path.string() + "' has inconsistent point data");
  }

  Fields fields;
  for (std::size_t i = 0; i < n_points; ++i) {
    const Point point{{points[3 * i], points[3 * i + 1], points[3 * i + 2]}};
    const Displacement value{
        {displacement[3 * i], displacement[3 * i + 1], displacement[3 * i + 2]}};
    const auto [displacement_entry, displacement_inserted] =
        fields.displacement.emplace(point, value);
    if (!displacement_inserted) {
      double difference = 0.0;
      for (unsigned int d = 0; d < 3; ++d) {
        difference = std::max(difference, std::abs(displacement_entry->second[d] - value[d]));
      }
      if (difference > 1e-9) {
        throw std::runtime_error("inconsistent displacement at a shared point in '" +
                                 path.string() + "'");
      }
    }
    const auto [pressure_entry, pressure_inserted] = fields.pressure.emplace(point, pressure[i]);
    if (!pressure_inserted && std::abs(pressure_entry->second - pressure[i]) > 1e-9) {
      throw std::runtime_error("inconsistent contact pressure at a shared point in '" +
                               path.string() + "'");
    }
  }
  return fields;
}

/// Adds the points of @p source to @p target (pieces of one PVTU record).
void merge(Fields &target, const Fields &source) {
  for (const auto &[point, value] : source.displacement) {
    target.displacement.emplace(point, value);
  }
  for (const auto &[point, value] : source.pressure) {
    target.pressure.emplace(point, value);
  }
}

/// Euclidean norm of the nodal displacement vector. For degree 1 every data
/// point is a node, so this equals the norm of the DoF vector.
double displacement_norm(const Fields &fields) {
  double square = 0.0;
  for (const auto &[point, value] : fields.displacement) {
    square += value[0] * value[0] + value[1] * value[1] + value[2] * value[2];
  }
  return std::sqrt(square);
}

/// Relative L2 and maximum difference of two nodal displacement fields,
/// compared at the points of @p reference.
std::array<double, 2> displacement_difference(const std::map<Point, Displacement> &reference,
                                              const std::map<Point, Displacement> &candidate) {
  double reference_square = 0.0;
  double difference_square = 0.0;
  double max_reference = 0.0;
  double max_difference = 0.0;
  for (const auto &[point, value] : reference) {
    const auto found = candidate.find(point);
    if (found == candidate.end()) {
      throw std::runtime_error("a point of the reference output is missing from the candidate");
    }
    double point_square = 0.0;
    double point_difference_square = 0.0;
    for (unsigned int d = 0; d < 3; ++d) {
      point_square += value[d] * value[d];
      const double difference = found->second[d] - value[d];
      point_difference_square += difference * difference;
    }
    reference_square += point_square;
    difference_square += point_difference_square;
    max_reference = std::max(max_reference, std::sqrt(point_square));
    max_difference = std::max(max_difference, std::sqrt(point_difference_square));
  }
  return std::array<double, 2>{{std::sqrt(difference_square / std::max(reference_square, 1e-300)),
                                max_difference / std::max(max_reference, 1e-300)}};
}

/// Structured hex block [0, lx] x [0, ly] x [0, lz] as Gmsh MSH 2.2 ASCII.
///
/// Boundary physical tags: 1 = bottom (z = 0), 2 = top (z = lz), 3 = x = 0,
/// 4 = x = lx, 5 = y = 0, 6 = y = ly. The domain is tagged 1.
std::string hex_block_mesh_text(const unsigned int nx, const unsigned int ny, const unsigned int nz,
                                const double lx, const double ly, const double lz) {
  std::ostringstream out;
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  const unsigned int nodes_x = nx + 1;
  const unsigned int nodes_y = ny + 1;
  const auto node = [&](const unsigned int i, const unsigned int j, const unsigned int k) {
    return 1 + i + nodes_x * (j + nodes_y * k);
  };

  out << "$Nodes\n" << nodes_x * nodes_y * (nz + 1) << '\n';
  for (unsigned int k = 0; k <= nz; ++k) {
    for (unsigned int j = 0; j <= ny; ++j) {
      for (unsigned int i = 0; i <= nx; ++i) {
        out << node(i, j, k) << ' ' << lx * i / nx << ' ' << ly * j / ny << ' ' << lz * k / nz
            << '\n';
      }
    }
  }
  out << "$EndNodes\n";

  const unsigned int hexes = nx * ny * nz;
  const unsigned int faces = 2 * (ny * nz + nx * nz + nx * ny);
  out << "$Elements\n" << hexes + faces << '\n';
  unsigned int id = 1;
  for (unsigned int k = 0; k < nz; ++k) {
    for (unsigned int j = 0; j < ny; ++j) {
      for (unsigned int i = 0; i < nx; ++i) {
        out << id++ << " 5 2 1 1 " << node(i, j, k) << ' ' << node(i + 1, j, k) << ' '
            << node(i + 1, j + 1, k) << ' ' << node(i, j + 1, k) << ' ' << node(i, j, k + 1) << ' '
            << node(i + 1, j, k + 1) << ' ' << node(i + 1, j + 1, k + 1) << ' '
            << node(i, j + 1, k + 1) << '\n';
      }
    }
  }
  const auto quad = [&](const unsigned int tag, const unsigned int a, const unsigned int b,
                        const unsigned int c, const unsigned int d) {
    out << id++ << " 3 2 " << tag << ' ' << tag << ' ' << a << ' ' << b << ' ' << c << ' ' << d
        << '\n';
  };
  for (unsigned int k = 0; k < nz; ++k) {
    for (unsigned int j = 0; j < ny; ++j) {
      quad(3, node(0, j, k), node(0, j, k + 1), node(0, j + 1, k + 1), node(0, j + 1, k));
      quad(4, node(nx, j, k), node(nx, j + 1, k), node(nx, j + 1, k + 1), node(nx, j, k + 1));
    }
  }
  for (unsigned int k = 0; k < nz; ++k) {
    for (unsigned int i = 0; i < nx; ++i) {
      quad(5, node(i, 0, k), node(i + 1, 0, k), node(i + 1, 0, k + 1), node(i, 0, k + 1));
      quad(6, node(i, ny, k), node(i, ny, k + 1), node(i + 1, ny, k + 1), node(i + 1, ny, k));
    }
  }
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      quad(1, node(i, j, 0), node(i, j + 1, 0), node(i + 1, j + 1, 0), node(i + 1, j, 0));
      quad(2, node(i, j, nz), node(i + 1, j, nz), node(i + 1, j + 1, nz), node(i, j + 1, nz));
    }
  }
  out << "$EndElements\n";
  return out.str();
}

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_contact_output";
  std::filesystem::create_directories(temp);
  const std::filesystem::path mesh = temp / "fem_test_mpi_contact_hex.msh";
  if (rank == 0) {
    std::ofstream out(mesh);
    out << hex_block_mesh_text(2, 2, 2, 10.0, 10.0, 10.0);
  }
  MPI_Barrier(comm);

  // Same block-compression study as the 3d case of the serial contact test:
  // bottom in contact with the rigid plane, symmetry planes x = 0 and y = 0,
  // 10 MPa compression on the top face in 3 load steps.
  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = mesh.string();
  study.materials["domain"] = "E=1000;nu=0.3";
  study.boundary_conditions["boundary_1"] = "contact";      // bottom
  study.boundary_conditions["boundary_3"] = "fixed-x";      // x = 0, symmetry
  study.boundary_conditions["boundary_5"] = "fixed-y";      // y = 0, symmetry
  study.boundary_conditions["boundary_2"] = "traction=-10"; // top, compression
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["load_steps"] = "3";
  study.solver_parameters["penalty"] = "10000";
  study.solver_parameters["contact_tolerance"] = "1e-8";

  // Serial reference on rank 0.
  double serial_force = 0.0;
  double serial_pressure = 0.0;
  double serial_norm = 0.0;
  unsigned int serial_iterations = 0;
  const std::filesystem::path serial_output = temp / "fem_test_mpi_contact_serial.vtu";
  if (rank == 0) {
    fem::Study serial_study = study;
    serial_study.solver_parameters["output"] = serial_output.string();
    fem::ContactMechanics<3> solver;
    solver.prepare(serial_study);
    solver.run();
    check(solver.status() == "solved", "serial reference solves");
    serial_force = solver.contact_force();
    serial_pressure = solver.maximum_contact_pressure();
    serial_iterations = solver.contact_iterations();
    serial_norm = displacement_norm(read_fields(serial_output));
  }
  serial_force = dealii::Utilities::MPI::broadcast(comm, serial_force, 0);
  serial_pressure = dealii::Utilities::MPI::broadcast(comm, serial_pressure, 0);
  serial_norm = dealii::Utilities::MPI::broadcast(comm, serial_norm, 0);
  serial_iterations = dealii::Utilities::MPI::broadcast(comm, serial_iterations, 0);

  // Parallel solve on the full communicator.
  double world_force = 0.0;
  double world_pressure = 0.0;
  double world_norm = 0.0;
  double world_imbalance = 0.0;
  unsigned int world_iterations = 0;
  std::string pvtu_path;
  {
    fem::Study parallel_study = study;
    parallel_study.solver_parameters["output"] =
        (temp / "fem_test_mpi_contact_world.pvtu").string();

    fem::ParallelContact<3> solver(comm);
    check(solver.info().id == "dealii-parallel-contact", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(solver.info().supports(fem::ModuleId::static_structural),
          "backend supports static_structural");
    check(solver.status() == "idle", "initial status is idle");

    solver.prepare(parallel_study);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after parallel run");
    check(solver.contact_iterations() > 0, "parallel contact took at least one iteration");
    check(solver.minimum_gap() >= -1e-8, "parallel contact: no penetration");
    check(std::isfinite(solver.force_imbalance()), "parallel force imbalance is finite");

    world_force = solver.contact_force();
    world_pressure = solver.maximum_contact_pressure();
    world_norm = solver.displacement_l2_norm();
    world_imbalance = solver.force_imbalance();
    world_iterations = solver.contact_iterations();
    pvtu_path = solver.output_path();
  }

  check_close(world_force, serial_force, 1e-6,
              "parallel contact force matches the serial reference");
  check_close(world_pressure, serial_pressure, 1e-6,
              "parallel maximum contact pressure matches the serial reference");
  check_close(world_norm, serial_norm, 1e-6,
              "parallel displacement norm matches the serial reference");

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
  double self_force = 0.0;
  double self_pressure = 0.0;
  double self_norm = 0.0;
  {
    fem::Study self_study = study;
    self_study.solver_parameters["output"] =
        (temp / ("fem_test_mpi_contact_self_" + std::to_string(rank) + ".pvtu")).string();
    fem::ParallelContact<3> solver(MPI_COMM_SELF);
    solver.prepare(self_study);
    solver.run();
    check(solver.status() == "solved", "1-rank solve solves");
    self_force = solver.contact_force();
    self_pressure = solver.maximum_contact_pressure();
    self_norm = solver.displacement_l2_norm();

    const double force_difference =
        dealii::Utilities::MPI::max(std::abs(self_force - world_force), comm);
    const double pressure_difference =
        dealii::Utilities::MPI::max(std::abs(self_pressure - world_pressure), comm);
    const double norm_difference =
        dealii::Utilities::MPI::max(std::abs(self_norm - world_norm), comm);
    check(force_difference <= 1e-8 * std::abs(world_force),
          "1-rank and " + std::to_string(n_ranks) + "-rank contact forces agree");
    check(pressure_difference <= 1e-8 * std::abs(world_pressure),
          "1-rank and " + std::to_string(n_ranks) + "-rank maximum pressures agree");
    check(norm_difference <= 1e-8 * std::abs(world_norm),
          "1-rank and " + std::to_string(n_ranks) + "-rank displacement norms agree");
  }

  // Nodal fields read back from the parallel pieces, compared with the serial
  // VTU.
  if (rank == 0) {
    const std::filesystem::path directory = std::filesystem::path(pvtu_path).parent_path();
    const std::string stem = std::filesystem::path(pvtu_path).stem().string();

    const std::string record = read_file(pvtu_path);
    check(record.find("displacement") != std::string::npos,
          "PVTU record has the displacement field");
    check(record.find("von_mises") != std::string::npos, "PVTU record has the von Mises field");
    check(record.find("contact_pressure") != std::string::npos,
          "PVTU record has the contact pressure field");

    Fields world;
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = stem + "_rank" + std::to_string(process) + ".vtu";
      check(record.find(piece) != std::string::npos,
            "PVTU record references piece '" + piece + "'");
      merge(world, read_fields(directory / piece));
    }

    const Fields serial = read_fields(serial_output);
    check(world.displacement.size() == serial.displacement.size(),
          "parallel output covers the serial points (" + std::to_string(world.displacement.size()) +
              " vs " + std::to_string(serial.displacement.size()) + ")");

    const std::array<double, 2> difference =
        displacement_difference(serial.displacement, world.displacement);
    check(difference[0] <= 1e-6, "relative L2 displacement difference serial vs parallel (" +
                                     std::to_string(difference[0]) + ")");
    check(difference[1] <= 1e-6, "relative max displacement difference serial vs parallel (" +
                                     std::to_string(difference[1]) + ")");

    double world_max_pressure = 0.0;
    for (const auto &[point, pressure] : world.pressure) {
      world_max_pressure = std::max(world_max_pressure, pressure);
    }
    check_close(world_max_pressure, serial_pressure, 1e-6,
                "VTU maximum contact pressure matches the serial reference");

    std::cout << "[mpi_contact] ranks=" << n_ranks << " serial_iterations=" << serial_iterations
              << " parallel_iterations=" << world_iterations
              << " serial_contact_force=" << serial_force
              << " parallel_contact_force=" << world_force
              << " serial_max_pressure=" << serial_pressure
              << " parallel_max_pressure=" << world_pressure
              << " serial_displacement_norm=" << serial_norm
              << " parallel_displacement_norm=" << world_norm
              << " self_displacement_norm=" << self_norm
              << " parallel_force_imbalance=" << world_imbalance
              << " rank_relative_l2_difference=" << difference[0]
              << " rank_relative_max_difference=" << difference[1] << '\n';
  }

  const int local_failures = failures;
  const int total_failures = dealii::Utilities::MPI::sum(local_failures, comm);
  return total_failures == 0 ? 0 : 1;
}
