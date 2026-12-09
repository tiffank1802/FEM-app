// MPI-parallel J2 plasticity against the serial backend.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_plasticity) on the
// uniaxial bar case of tests/test_plasticity.cc (40 x 2 x 2 hexahedra of a
// quarter bar, symmetry planes, 300 MPa axial traction, 6 load steps):
// - rank 0 computes the serial `Plasticity` reference and writes its VTU,
// - all ranks solve with `ParallelPlasticity` on MPI_COMM_WORLD,
// - every rank solves again on MPI_COMM_SELF to check rank independence,
// - rank 0 reads the serial VTU and the per-rank pieces of the parallel PVTU
//   and compares the stress-strain response at the gauge planes.
//
// Tolerances:
// - serial vs parallel displacement norm, gauge strain and gauge von Mises
//   stress: relative 1e-5. Both solvers converge the relative Newton residual
//   to 1e-10 (`tolerance` in the study) but use different linear solvers
//   (SSOR/CG serial, MUMPS LU parallel) and orderings, so the fields agree
//   to solver accuracy, not bitwise.
// - serial vs parallel maximum equivalent plastic strain and gauge equivalent
//   plastic strain: relative 1e-4 and 1e-3. The plastic strain is the
//   difference of quantities that are ~100x smaller than the stress, so it is
//   more sensitive to the Newton path.
// - 1 rank vs N ranks: relative 1e-8 on the displacement norm, the maximum
//   equivalent plastic strain and the nodal displacement field; the same PETSc
//   solver runs on a different partition.

#include <fem/solvers/parallel_plasticity.h>
#include <fem/solvers/plasticity.h>

#include <deal.II/base/mpi.h>
#include <deal.II/base/utilities.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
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
  std::map<Point, double> von_mises;
  std::map<Point, double> alpha;
};

/// Reads the displacement, von Mises and equivalent plastic strain point data
/// of a plain-text VTU file.
Fields read_fields(const std::filesystem::path &path) {
  const std::string vtu = read_file(path);
  const std::vector<double> points = points_array(vtu);
  const std::vector<double> displacement = data_array(vtu, "displacement");
  const std::vector<double> von_mises = data_array(vtu, "von_mises");
  const std::vector<double> alpha = data_array(vtu, "equivalent_plastic_strain");
  if (points.empty() || points.size() % 3 != 0) {
    throw std::runtime_error("'" + path.string() + "' has no 3d point coordinates");
  }
  const std::size_t n_points = points.size() / 3;
  if (displacement.size() != 3 * n_points || von_mises.size() != n_points ||
      alpha.size() != n_points) {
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
    const auto [von_mises_entry, von_mises_inserted] =
        fields.von_mises.emplace(point, von_mises[i]);
    if (!von_mises_inserted && std::abs(von_mises_entry->second - von_mises[i]) > 1e-9) {
      throw std::runtime_error("inconsistent von Mises at a shared point in '" + path.string() +
                               "'");
    }
    const auto [alpha_entry, alpha_inserted] = fields.alpha.emplace(point, alpha[i]);
    if (!alpha_inserted && std::abs(alpha_entry->second - alpha[i]) > 1e-12) {
      throw std::runtime_error("inconsistent plastic strain at a shared point in '" +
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
  for (const auto &[point, value] : source.von_mises) {
    target.von_mises.emplace(point, value);
  }
  for (const auto &[point, value] : source.alpha) {
    target.alpha.emplace(point, value);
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

/// Cross-section average of the point fields on the plane x = @p x.
struct PlaneAverage {
  double ux = 0.0;
  double von_mises = 0.0;
  double alpha = 0.0;
};

PlaneAverage plane_average(const Fields &fields, const double x) {
  PlaneAverage average;
  unsigned int count = 0;
  for (const auto &[point, value] : fields.displacement) {
    if (std::abs(point[0] - x) > 1.0e-9) {
      continue;
    }
    average.ux += value[0];
    average.von_mises += fields.von_mises.at(point);
    average.alpha += fields.alpha.at(point);
    ++count;
  }
  if (count == 0) {
    throw std::runtime_error("no VTU points on the plane x = " + std::to_string(x));
  }
  average.ux /= count;
  average.von_mises /= count;
  average.alpha /= count;
  return average;
}

/// Structured hexahedral bar as Gmsh MSH 2.2 ASCII.
///
/// Boundary physical tags: 1 = x = 0, 2 = x = lx, 3 = y = 0, 4 = z = 0 and
/// 5 = the remaining (free) faces. The domain is tagged 1.
std::string bar_mesh_text(const unsigned int nx, const unsigned int ny, const unsigned int nz,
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
      quad(1, node(0, j, k), node(0, j, k + 1), node(0, j + 1, k + 1), node(0, j + 1, k));
      quad(2, node(nx, j, k), node(nx, j + 1, k), node(nx, j + 1, k + 1), node(nx, j, k + 1));
    }
  }
  for (unsigned int k = 0; k < nz; ++k) {
    for (unsigned int i = 0; i < nx; ++i) {
      quad(3, node(i, 0, k), node(i + 1, 0, k), node(i + 1, 0, k + 1), node(i, 0, k + 1));
      quad(5, node(i, ny, k), node(i, ny, k + 1), node(i + 1, ny, k + 1), node(i + 1, ny, k));
    }
  }
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      quad(4, node(i, j, 0), node(i, j + 1, 0), node(i + 1, j + 1, 0), node(i + 1, j, 0));
      quad(5, node(i, j, nz), node(i + 1, j, nz), node(i + 1, j + 1, nz), node(i, j + 1, nz));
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

  const std::filesystem::path temp = std::filesystem::current_path() / "mpi_plasticity_output";
  std::filesystem::create_directories(temp);
  const std::filesystem::path bar_mesh = temp / "fem_test_mpi_plasticity_bar.msh";
  if (rank == 0) {
    std::ofstream out(bar_mesh);
    out << bar_mesh_text(40, 2, 2, 40.0, 2.0, 2.0);
  }
  MPI_Barrier(comm);

  // Same uniaxial bar study as the serial plasticity test: 40 mm bar with a
  // 2 x 2 mm quarter cross-section, 300 MPa axial traction in 6 load steps.
  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = bar_mesh.string();
  study.materials["domain"] = "E=210000;nu=0.3;yield_stress=200;hardening=2000";
  study.boundary_conditions["boundary_1"] = "fixed-x"; // x = 0
  study.boundary_conditions["boundary_3"] = "fixed-y"; // y = 0, symmetry
  study.boundary_conditions["boundary_4"] = "fixed-z"; // z = 0, symmetry
  study.boundary_conditions["boundary_2"] = "traction=300";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["load_steps"] = "6";
  study.solver_parameters["tolerance"] = "1e-10";

  const double gauge_begin = 16.0;
  const double gauge_end = 24.0;

  // Serial reference on rank 0.
  double serial_norm = 0.0;
  double serial_strain = 0.0;
  double serial_von_mises = 0.0;
  double serial_alpha = 0.0;
  double serial_max_alpha = 0.0;
  unsigned int serial_newton = 0;
  if (rank == 0) {
    fem::Study serial_study = study;
    const std::filesystem::path serial_output = temp / "fem_test_mpi_plasticity_serial.vtu";
    serial_study.solver_parameters["output"] = serial_output.string();

    fem::Plasticity<3> solver;
    solver.prepare(serial_study);
    solver.run();
    check(solver.status() == "solved", "serial reference solves");
    check(solver.max_equivalent_plastic_strain() > 0.0, "serial reference yields");
    serial_max_alpha = solver.max_equivalent_plastic_strain();
    serial_newton = solver.newton_iterations();

    const Fields fields = read_fields(serial_output);
    serial_norm = displacement_norm(fields);
    const PlaneAverage begin = plane_average(fields, gauge_begin);
    const PlaneAverage end = plane_average(fields, gauge_end);
    serial_strain = (end.ux - begin.ux) / (gauge_end - gauge_begin);
    serial_von_mises = end.von_mises;
    serial_alpha = 0.5 * (begin.alpha + end.alpha);
  }
  serial_norm = dealii::Utilities::MPI::broadcast(comm, serial_norm, 0);
  serial_strain = dealii::Utilities::MPI::broadcast(comm, serial_strain, 0);
  serial_von_mises = dealii::Utilities::MPI::broadcast(comm, serial_von_mises, 0);
  serial_alpha = dealii::Utilities::MPI::broadcast(comm, serial_alpha, 0);
  serial_max_alpha = dealii::Utilities::MPI::broadcast(comm, serial_max_alpha, 0);
  serial_newton = dealii::Utilities::MPI::broadcast(comm, serial_newton, 0);

  // Parallel solve on the full communicator.
  double world_norm = 0.0;
  double world_max_alpha = 0.0;
  unsigned int world_newton = 0;
  std::string pvtu_path;
  {
    fem::Study parallel_study = study;
    parallel_study.solver_parameters["output"] =
        (temp / "fem_test_mpi_plasticity_world.pvtu").string();

    fem::ParallelPlasticity<3> solver(comm);
    check(solver.info().id == "dealii-parallel-plasticity", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(solver.info().supports(fem::ModuleId::static_structural),
          "backend supports static_structural");
    check(solver.status() == "idle", "initial status is idle");

    solver.prepare(parallel_study);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after parallel run");
    check(solver.newton_iterations() > 0, "parallel Newton took at least one iteration");
    check(solver.displacement_l2_norm() > 0.0, "parallel displacement norm is positive");
    check(solver.max_equivalent_plastic_strain() > 0.0, "parallel solve yields");

    world_norm = solver.displacement_l2_norm();
    world_max_alpha = solver.max_equivalent_plastic_strain();
    world_newton = solver.newton_iterations();
    pvtu_path = solver.output_path();
  }

  check_close(world_norm, serial_norm, 1e-5,
              "parallel displacement norm matches the serial reference");
  check_close(world_max_alpha, serial_max_alpha, 1e-4,
              "parallel maximum equivalent plastic strain matches the serial reference");

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
  double self_norm = 0.0;
  double self_max_alpha = 0.0;
  {
    fem::Study self_study = study;
    self_study.solver_parameters["output"] =
        (temp / ("fem_test_mpi_plasticity_self_" + std::to_string(rank) + ".pvtu")).string();
    fem::ParallelPlasticity<3> solver(MPI_COMM_SELF);
    solver.prepare(self_study);
    solver.run();
    check(solver.status() == "solved", "1-rank solve solves");
    self_norm = solver.displacement_l2_norm();
    self_max_alpha = solver.max_equivalent_plastic_strain();

    const double norm_difference =
        dealii::Utilities::MPI::max(std::abs(self_norm - world_norm), comm);
    const double alpha_difference =
        dealii::Utilities::MPI::max(std::abs(self_max_alpha - world_max_alpha), comm);
    check(norm_difference <= 1e-8 * world_norm,
          "1-rank and " + std::to_string(n_ranks) + "-rank displacement norms agree");
    check(alpha_difference <= 1e-8 * world_max_alpha,
          "1-rank and " + std::to_string(n_ranks) + "-rank plastic strains agree");
  }

  // Stress-strain response read back from the parallel pieces, plus the
  // 1-rank vs N-rank nodal displacement field.
  if (rank == 0) {
    const std::filesystem::path directory = std::filesystem::path(pvtu_path).parent_path();
    const std::string stem = std::filesystem::path(pvtu_path).stem().string();

    const std::string record = read_file(pvtu_path);
    check(record.find("displacement") != std::string::npos,
          "PVTU record has the displacement field");
    check(record.find("von_mises") != std::string::npos, "PVTU record has the von Mises field");
    check(record.find("equivalent_plastic_strain") != std::string::npos,
          "PVTU record has the equivalent plastic strain field");

    Fields world;
    for (unsigned int process = 0; process < n_ranks; ++process) {
      const std::string piece = stem + "_rank" + std::to_string(process) + ".vtu";
      check(record.find(piece) != std::string::npos,
            "PVTU record references piece '" + piece + "'");
      merge(world, read_fields(directory / piece));
    }

    const PlaneAverage begin = plane_average(world, gauge_begin);
    const PlaneAverage end = plane_average(world, gauge_end);
    const double strain = (end.ux - begin.ux) / (gauge_end - gauge_begin);
    const double alpha = 0.5 * (begin.alpha + end.alpha);

    check_close(displacement_norm(world), serial_norm, 1e-5,
                "merged parallel displacement norm matches serial");
    check_close(strain, serial_strain, 1e-5, "gauge strain matches serial");
    check_close(end.von_mises, serial_von_mises, 1e-5, "gauge von Mises matches serial");
    check_close(alpha, serial_alpha, 1e-3, "gauge equivalent plastic strain matches serial");

    const Fields self = read_fields(directory / ("fem_test_mpi_plasticity_self_0_rank0.vtu"));
    const std::array<double, 2> difference =
        displacement_difference(world.displacement, self.displacement);
    check(difference[0] <= 1e-8, "1-rank vs N-rank relative L2 displacement difference (" +
                                     std::to_string(difference[0]) + ")");
    check(difference[1] <= 1e-8, "1-rank vs N-rank relative max displacement difference (" +
                                     std::to_string(difference[1]) + ")");

    std::cout << std::setprecision(12) << "[mpi_plasticity] ranks=" << n_ranks
              << " serial_newton=" << serial_newton << " parallel_newton=" << world_newton
              << " serial_max_alpha=" << serial_max_alpha
              << " parallel_max_alpha=" << world_max_alpha
              << " serial_displacement_norm=" << serial_norm
              << " parallel_displacement_norm=" << world_norm
              << " self_displacement_norm=" << self_norm << " serial_gauge_strain=" << serial_strain
              << " parallel_gauge_strain=" << strain
              << " serial_gauge_von_mises=" << serial_von_mises
              << " parallel_gauge_von_mises=" << end.von_mises
              << " serial_gauge_alpha=" << serial_alpha << " parallel_gauge_alpha=" << alpha
              << " rank_relative_l2_difference=" << difference[0]
              << " rank_relative_max_difference=" << difference[1] << '\n';
  }

  const int local_failures = failures;
  const int total_failures = dealii::Utilities::MPI::sum(local_failures, comm);
  return total_failures == 0 ? 0 : 1;
}
