// MPI-parallel 2D magnetostatics against the serial backend and the disk
// analytical solution.
//
// Runs with 2 MPI ranks (`mpiexec -n 2`, CTest solvers.mpi_magnetostatics) on
// the disk benchmark of tests/test_magnetostatics.cc: unit-radius disk, vacuum
// permeability, uniform current density J_z, A_z = 0 on the boundary.
// - rank 0 generates the disk meshes (quadrilaterals and triangles) and
//   computes the serial `Magnetostatics` reference, writing its VTU,
// - all ranks solve with `ParallelMagnetostatics` on MPI_COMM_WORLD,
// - every rank solves again on MPI_COMM_SELF to check rank independence,
// - the A_z L2 norm (serial reference recovered from the VTU nodal values) and
//   |B| at probe radii are compared.
//
// Tolerances (documented):
// - parallel vs serial A_z L2 norm, and parallel vs serial |B| at the probe
//   radii: relative 1e-5. Both solvers converge the relative residual to 1e-12
//   (`tolerance` in the study) but use different preconditioners (SSOR vs
//   BoomerAMG) and orderings, and the VTU stores Float32 values, so the fields
//   agree to output and solver accuracy, not bitwise.
// - |B| and A_z at probe/sample points vs the analytical disk solution: 2%
//   relative, the P2 discretization error on the straight-sided polygon mesh,
//   the same tolerance as the serial magnetostatics test.
// - 1 rank vs N ranks: relative 1e-8 on the A_z L2 norm; the same PETSc solver
//   runs on a different partition.

#include <fem/solvers/magnetostatics.h>
#include <fem/solvers/parallel_magnetostatics.h>

#include <deal.II/base/mpi.h>
#include <deal.II/base/numbers.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/grid_out.h>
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

/// Values of the VTU <DataArray> called @p name (A_z, B_magnitude, ...).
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

/// Writes a disk of radius @p radius centred at the origin as Gmsh MSH.
///
/// Identical to the mesh of tests/test_magnetostatics.cc: hyper_ball refined
/// with a spherical manifold attached to the boundary cells, so the boundary
/// vertices stay on the circle of the straight-sided polygon mesh.
std::string write_disk_mesh(const std::filesystem::path &path, const unsigned int refinements) {
  dealii::Triangulation<2> triangulation;
  dealii::GridGenerator::hyper_ball(triangulation, dealii::Point<2>(), 1.0,
                                    /*attach_spherical_manifold_on_boundary_cells=*/true);
  triangulation.refine_global(refinements);
  std::ofstream output(path);
  dealii::GridOut().write_msh(triangulation, output);
  return path.string();
}

/// The same disk split into triangles, for the FE_SimplexP path.
std::string write_disk_simplex_mesh(const std::filesystem::path &path,
                                    const unsigned int refinements) {
  dealii::Triangulation<2> quads;
  dealii::GridGenerator::hyper_ball(quads, dealii::Point<2>(), 1.0,
                                    /*attach_spherical_manifold_on_boundary_cells=*/true);
  quads.refine_global(refinements);
  dealii::Triangulation<2> triangles;
  dealii::GridGenerator::convert_hypercube_to_simplex_mesh(quads, triangles, 2);
  std::ofstream output(path);
  dealii::GridOut().write_msh(triangles, output);
  return path.string();
}

/// The setup of the analytical disk benchmark, in SI units: unit-radius disk,
/// vacuum permeability, uniform current density J_z (same as the serial test).
struct DiskBenchmark {
  static constexpr double radius = 1.0;                        // m
  static constexpr double current = 1.0;                       // A/m^2
  static constexpr double mu_0 = 4.0e-7 * dealii::numbers::PI; // H/m

  /// A_z(r) = mu J (R^2 - r^2) / 4 for mu = mu_r mu_0.
  static double potential(const double r, const double mu_r) {
    return mu_r * mu_0 * current * (radius * radius - r * r) / 4.0;
  }

  /// |B|(r) = mu J r / 2.
  static double flux_density(const double r, const double mu_r) {
    return mu_r * mu_0 * current * r / 2.0;
  }
};

using PointKey = std::array<long long, 3>;

/// Nodal fields of a VTU, or of the merged pieces of a PVTU, keyed by the
/// support-point coordinate rounded to 1e-9.
///
/// A_z is a continuous nodal field, so repeated support points carry the same
/// value and are deduplicated. |B| is postprocessed from the gradient: it is
/// discontinuous across cells, so one support point may carry a different
/// value per adjacent cell. It is stored as the (min, max) range per point,
/// which is invariant to the order in which cells or ranks are written.
struct NodalFields {
  std::map<PointKey, double> potential;                       // A_z
  std::map<PointKey, std::pair<double, double>> flux_density; // B_magnitude min/max
};

/// Appends the A_z and B_magnitude arrays of one VTU to @p fields.
void merge_vtu(const std::filesystem::path &vtu_path, NodalFields &fields) {
  const std::string vtu = read_file(vtu_path);
  const std::vector<double> points = parse_points(vtu);
  const std::vector<double> potential = parse_data_array(vtu, "A_z");
  const std::vector<double> flux_density = parse_data_array(vtu, "B_magnitude");
  check(points.size() == 3 * potential.size(),
        "one 3d point per A_z value in " + vtu_path.string());
  check(points.size() == 3 * flux_density.size(),
        "one 3d point per B_magnitude value in " + vtu_path.string());
  if (points.size() != 3 * potential.size() || points.size() != 3 * flux_density.size()) {
    return;
  }

  for (std::size_t i = 0; i < potential.size(); ++i) {
    const PointKey key{{std::llround(points[3 * i] * 1e9), std::llround(points[3 * i + 1] * 1e9),
                        std::llround(points[3 * i + 2] * 1e9)}};
    const auto [entry, inserted] = fields.potential.emplace(key, potential[i]);
    // The VTU stores Float32, so a shared DoF written by two ranks (or two
    // cells) may differ by one rounding step, 1e-5 relative is generous.
    if (!inserted && std::abs(entry->second - potential[i]) >
                         1e-5 * std::max(std::abs(entry->second), std::abs(potential[i]))) {
      check(false, "inconsistent A_z at a shared point in " + vtu_path.string());
    }
  }
  for (std::size_t i = 0; i < flux_density.size(); ++i) {
    const PointKey key{{std::llround(points[3 * i] * 1e9), std::llround(points[3 * i + 1] * 1e9),
                        std::llround(points[3 * i + 2] * 1e9)}};
    const auto [entry, inserted] =
        fields.flux_density.emplace(key, std::pair{flux_density[i], flux_density[i]});
    if (!inserted) {
      entry->second.first = std::min(entry->second.first, flux_density[i]);
      entry->second.second = std::max(entry->second.second, flux_density[i]);
    }
  }
}

/// Euclidean norm of the deduplicated nodal values.
template <typename Map> double l2_norm(const Map &values) {
  double square = 0.0;
  for (const auto &[point, value] : values) {
    (void)point;
    square += value * value;
  }
  return std::sqrt(square);
}

/// Radius of a rounded support-point key.
double radius_of(const std::array<long long, 3> &key) {
  return std::hypot(static_cast<double>(key[0]) * 1e-9, static_cast<double>(key[1]) * 1e-9);
}

/// Merges the pieces referenced by a PVTU master record.
NodalFields read_pieces(const std::filesystem::path &pvtu_path, const unsigned int n_ranks) {
  NodalFields fields;
  const std::filesystem::path directory = pvtu_path.parent_path();
  const std::string stem = pvtu_path.stem().string();
  for (unsigned int rank = 0; rank < n_ranks; ++rank) {
    const std::filesystem::path piece =
        directory / (stem + "_rank" + std::to_string(rank) + ".vtu");
    check(std::filesystem::exists(piece), "PVTU piece exists: " + piece.string());
    if (std::filesystem::exists(piece)) {
      merge_vtu(piece, fields);
    }
  }
  return fields;
}

/// Analytical checks of the disk fields, with the tolerances of the serial
/// magnetostatics test: A_z = mu J (R^2-r^2)/4 in the interior, A_z = 0 on the
/// boundary, and |B| = mu J r / 2 at probe radii (all 2% relative for the P2
/// solution on the polygon mesh).
void check_disk_fields(const NodalFields &fields, const double mu_r, const std::string &label) {
  double max_potential_error = 0.0;
  double max_boundary_potential = 0.0;
  std::size_t interior_points = 0;
  for (const auto &[key, value] : fields.potential) {
    const double r = radius_of(key);
    if (r > 0.998) {
      max_boundary_potential = std::max(max_boundary_potential, std::abs(value));
      continue;
    }
    if (r > 0.9) {
      continue;
    }
    const double expected = DiskBenchmark::potential(r, mu_r);
    max_potential_error =
        std::max(max_potential_error, std::abs(value - expected) / std::abs(expected));
    ++interior_points;
  }
  check(interior_points > 0, label + ": VTU has interior points");
  check(max_boundary_potential < 1e-13, label + ": A_z vanishes on the boundary");
  check(max_potential_error < 0.02, label +
                                        ": A_z = mu J (R^2 - r^2) / 4, largest relative error " +
                                        std::to_string(max_potential_error));

  for (const double probe : {0.25, 0.5, 0.75}) {
    double max_error = 0.0;
    std::size_t count = 0;
    for (const auto &[key, bounds] : fields.flux_density) {
      const double r = radius_of(key);
      if (std::abs(r - probe) > 0.03) {
        continue;
      }
      const double expected = DiskBenchmark::flux_density(r, mu_r);
      for (const double value : {bounds.first, bounds.second}) {
        max_error = std::max(max_error, std::abs(value - expected) / expected);
      }
      ++count;
    }
    check(count > 0, label + ": VTU has points near r = " + std::to_string(probe));
    check(max_error < 0.02, label + ": |B| = mu J r / 2 at r = " + std::to_string(probe) +
                                ", largest relative error " + std::to_string(max_error));
  }
}

/// Nearest support point of @p values to @p key (the VTU stores Float32
/// coordinates, so keys can differ in their last digits) and its distance.
template <typename Map>
auto find_nearest(const Map &values, const PointKey &key, double &distance) {
  const auto exact = values.find(key);
  if (exact != values.end()) {
    distance = 0.0;
    return exact;
  }
  auto nearest = values.end();
  double nearest_distance = std::numeric_limits<double>::max();
  for (auto entry = values.begin(); entry != values.end(); ++entry) {
    const double candidate = std::hypot(
        std::hypot(entry->first[0] * 1e-9 - key[0] * 1e-9, entry->first[1] * 1e-9 - key[1] * 1e-9),
        entry->first[2] * 1e-9 - key[2] * 1e-9);
    if (candidate < nearest_distance) {
      nearest_distance = candidate;
      nearest = entry;
    }
  }
  distance = nearest_distance;
  return nearest;
}

/// Compares |B| of the parallel pieces with the serial VTU at the probe radii:
/// the (min, max) range per support point must match.
void check_against_serial(const NodalFields &parallel, const NodalFields &serial,
                          const double mu_r) {
  for (const double probe : {0.25, 0.5, 0.75}) {
    std::size_t count = 0;
    double max_error = 0.0;
    double max_distance = 0.0;
    for (const auto &[key, bounds] : parallel.flux_density) {
      if (std::abs(radius_of(key) - probe) > 0.03) {
        continue;
      }

      double distance = 0.0;
      const auto nearest = find_nearest(serial.flux_density, key, distance);
      if (nearest == serial.flux_density.end() || distance > 1e-4) {
        check(false,
              "no serial point near a parallel point at r = " + std::to_string(radius_of(key)));
        continue;
      }
      max_distance = std::max(max_distance, distance);
      for (const auto &[value, reference] : {std::pair{bounds.first, nearest->second.first},
                                             std::pair{bounds.second, nearest->second.second}}) {
        max_error = std::max(max_error,
                             std::abs(value - reference) /
                                 std::max(std::abs(reference), std::numeric_limits<double>::min()));
      }
      ++count;
    }
    check(count > 0, "parallel VTU has points near r = " + std::to_string(probe));
    check(max_distance <= 1e-4, "parallel and serial support points coincide");
    check(max_error <= 1e-5, "|B| at r = " + std::to_string(probe) +
                                 " matches the serial backend, largest relative error " +
                                 std::to_string(max_error) + " (mu_r = " + std::to_string(mu_r) +
                                 ")");
  }
}

/// Serial reference, 2-rank solve, 1-rank solve and all comparisons for one
/// disk mesh.
void run_disk_case(const MPI_Comm comm, const unsigned int rank, const unsigned int n_ranks,
                   const std::filesystem::path &output_dir, const std::string &name,
                   const std::string &mesh_path, const unsigned int degree) {
  constexpr double mu_r = 1.0;
  constexpr double current_density = 1.0;
  const std::string label = "[" + name + "]";

  fem::Study study;
  study.module = fem::ModuleId::electromagnetics;
  study.mesh_path = mesh_path;
  study.materials["domain"] = "relative_permeability=" + std::to_string(mu_r);
  study.solver_parameters["current_density"] = std::to_string(current_density);
  study.solver_parameters["degree"] = std::to_string(degree);
  study.solver_parameters["tolerance"] = "1e-12";

  // Serial reference on rank 0.
  const std::filesystem::path serial_output = output_dir / (name + "_serial.vtu");
  double serial_norm = 0.0;
  NodalFields serial_fields;
  if (rank == 0) {
    try {
      fem::Study serial_study = study;
      serial_study.solver_parameters["output"] = serial_output.string();
      fem::Magnetostatics<2> serial_solver;
      serial_solver.prepare(serial_study);
      serial_solver.run();
      check(serial_solver.status() == "solved", label + " serial reference solves");
      merge_vtu(serial_output, serial_fields);
      serial_norm = l2_norm(serial_fields.potential);
      check(serial_norm > 0.0, label + " serial reference has a positive A_z norm");
      check_disk_fields(serial_fields, mu_r, label + " serial");
    } catch (const std::exception &error) {
      std::cerr << "FAIL: " << label << " serial reference threw: " << error.what() << '\n';
      ++failures;
    }
  }
  serial_norm = dealii::Utilities::MPI::broadcast(comm, serial_norm, 0);

  // Parallel solve on the full communicator.
  const std::filesystem::path parallel_output = output_dir / (name + "_world.vtu");
  double world_norm = 0.0;
  std::string pvtu_path;
  unsigned int world_iterations = 0;
  double world_initial_residual = 0.0;
  double world_final_residual = 0.0;
  {
    fem::Study parallel_study = study;
    parallel_study.solver_parameters["output"] = parallel_output.string();

    fem::ParallelMagnetostatics<2> parallel_solver(comm);
    check(parallel_solver.info().id == "dealii-parallel-magnetostatics", label + " backend id");
    check(parallel_solver.info().engine == "dealii", label + " backend engine");
    check(parallel_solver.info().execution == fem::ExecutionModel::mpi,
          label + " backend execution model");
    check(parallel_solver.info().supports(fem::ModuleId::electromagnetics),
          label + " backend supports electromagnetics");
    check(!parallel_solver.info().supports(fem::ModuleId::thermal),
          label + " backend is electromagnetics-only");
    check(parallel_solver.status() == "idle", label + " initial status is idle");

    parallel_solver.prepare(parallel_study);
    check(parallel_solver.status() == "prepared", label + " status after prepare");
    parallel_solver.run();
    check(parallel_solver.status() == "solved", label + " status after parallel run");
    check(parallel_solver.iterations() > 0, label + " parallel CG took at least one iteration");
    check(parallel_solver.iterations() < 1000, label + " parallel CG converged before the cap");
    check(parallel_solver.initial_residual() > 0.0,
          label + " parallel initial residual is positive");
    check(std::isfinite(parallel_solver.final_residual()),
          label + " parallel final residual is finite");
    check(parallel_solver.final_residual() <= 1e-11 * parallel_solver.initial_residual(),
          label + " parallel residual is reduced to the requested tolerance");
    check(parallel_solver.relative_permeability() == mu_r,
          label + " relative permeability is read from the material");
    check(parallel_solver.current_density() == current_density,
          label + " current density is read from the solver parameter");
    check(parallel_solver.potential_l2_norm() > 0.0, label + " parallel A_z norm is positive");

    world_norm = parallel_solver.potential_l2_norm();
    pvtu_path = parallel_solver.output_path();
    world_iterations = parallel_solver.iterations();
    world_initial_residual = parallel_solver.initial_residual();
    world_final_residual = parallel_solver.final_residual();
  }

  check_close(world_norm, serial_norm, 1e-5,
              label + " parallel A_z L2 norm matches the serial reference");

  // Rank independence: the same case solved on MPI_COMM_SELF (1 rank).
  double self_norm = 0.0;
  {
    fem::Study self_study = study;
    self_study.solver_parameters["output"] =
        (output_dir / (name + "_self_" + std::to_string(rank) + ".vtu")).string();
    fem::ParallelMagnetostatics<2> self_solver(MPI_COMM_SELF);
    self_solver.prepare(self_study);
    self_solver.run();
    check(self_solver.status() == "solved", label + " 1-rank solve solves");
    self_norm = self_solver.potential_l2_norm();
  }
  const double self_difference =
      dealii::Utilities::MPI::max(std::abs(self_norm - world_norm), comm);
  check(self_difference <= 1e-8 * world_norm,
        label + " 1-rank and " + std::to_string(n_ranks) + "-rank A_z norms agree");

  // The parallel PVTU master record, its pieces and the fields they carry.
  check(std::filesystem::path(pvtu_path).extension() == ".pvtu",
        label + " parallel output path is a PVTU record");
  if (rank == 0) {
    check(std::filesystem::exists(pvtu_path), label + " PVTU master record exists");
    if (std::filesystem::exists(pvtu_path)) {
      const std::string record = read_file(pvtu_path);
      check(record.find("A_z") != std::string::npos, label + " PVTU record has the A_z field");
      check(record.find("B_magnitude") != std::string::npos,
            label + " PVTU record has the B_magnitude field");
      for (unsigned int process = 0; process < n_ranks; ++process) {
        const std::string piece = std::filesystem::path(pvtu_path).stem().string() + "_rank" +
                                  std::to_string(process) + ".vtu";
        check(record.find(piece) != std::string::npos,
              label + " PVTU record references piece '" + piece + "'");
        check(std::filesystem::exists(std::filesystem::path(pvtu_path).parent_path() / piece),
              label + " PVTU piece '" + piece + "' exists");
      }

      const NodalFields parallel_fields = read_pieces(pvtu_path, n_ranks);
      // The VTU stores Float32, hence the 1e-6 relative tolerance.
      check_close(l2_norm(parallel_fields.potential), world_norm, 1e-6,
                  label + " A_z norm recovered from the PVTU pieces matches the DoF norm");
      check_disk_fields(parallel_fields, mu_r, label + " parallel");
      check_against_serial(parallel_fields, serial_fields, mu_r);
    }
  }

  if (rank == 0) {
    std::cout << label << " ranks=" << n_ranks << " iterations=" << world_iterations
              << " initial_residual=" << world_initial_residual
              << " final_residual=" << world_final_residual << " serial_norm=" << serial_norm
              << " parallel_norm=" << world_norm << " self_norm=" << self_norm
              << " relative_norm_difference=" << std::abs(world_norm - serial_norm) / serial_norm
              << '\n';
  }
}

} // namespace

int main(int argc, char **argv) {
  const dealii::Utilities::MPI::MPI_InitFinalize mpi_initialization(argc, argv, 1);
  const MPI_Comm comm = MPI_COMM_WORLD;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  // Written below the build directory so the artifacts survive the run.
  const std::filesystem::path output_dir =
      std::filesystem::current_path() / "mpi_magnetostatics_output";
  if (rank == 0) {
    std::filesystem::create_directories(output_dir);
  }
  MPI_Barrier(comm);

  // The same disk refinements as the serial magnetostatics test, degree 2.
  const std::string quad_mesh = (output_dir / "disk_quad.msh").string();
  if (rank == 0) {
    write_disk_mesh(quad_mesh, 4);
  }
  MPI_Barrier(comm);
  run_disk_case(comm, rank, n_ranks, output_dir, "quad", quad_mesh, 2);

  const std::string simplex_mesh = (output_dir / "disk_simplex.msh").string();
  if (rank == 0) {
    write_disk_simplex_mesh(simplex_mesh, 4);
  }
  MPI_Barrier(comm);
  run_disk_case(comm, rank, n_ranks, output_dir, "simplex", simplex_mesh, 2);

  const int total_failures = dealii::Utilities::MPI::sum(failures, comm);
  return total_failures == 0 ? 0 : 1;
}
