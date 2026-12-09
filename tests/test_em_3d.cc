#include <fem/solvers/magnetostatics3d.h>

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
#include <memory>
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

template <typename Function>
void expect_throw(Function &&function, const std::string &needle, const std::string &what) {
  try {
    function();
  } catch (const std::exception &error) {
    const std::string message = error.what();
    if (message.find(needle) == std::string::npos) {
      std::cerr << "FAIL: " << what << ": exception '" << message << "' does not mention '"
                << needle << "'\n";
      ++failures;
    }
    return;
  }
  std::cerr << "FAIL: " << what << ": no exception was thrown\n";
  ++failures;
}

std::string read_file(const std::filesystem::path &path) {
  std::ifstream input(path);
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

/// Values of the VTU <DataArray> called @p name (A, B, B_magnitude, ...).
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

/// Writes a coaxial hexahedral mesh as Gmsh MSH: the conductor fills the
/// annulus @p inner < r < @p interface (material id 1) and the vacuum the
/// annulus @p interface < r < @p outer (material id 0). The domain is a
/// cylinder of length @p length around the z axis. The shells share their
/// azimuthal and axial discretization, so the interfaces match exactly.
std::string write_coaxial_mesh(const std::filesystem::path &path, const double inner,
                               const double interface, const double outer, const double length,
                               const unsigned int azimuthal_cells, const unsigned int axial_cells,
                               const unsigned int conductor_layers,
                               const unsigned int vacuum_layers) {
  std::vector<std::unique_ptr<dealii::Triangulation<3>>> parts;
  for (unsigned int layer = 0; layer < conductor_layers; ++layer) {
    const double r0 = inner + (interface - inner) * layer / conductor_layers;
    const double r1 = inner + (interface - inner) * (layer + 1) / conductor_layers;
    parts.push_back(std::make_unique<dealii::Triangulation<3>>());
    dealii::GridGenerator::cylinder_shell(*parts.back(), length, r0, r1, azimuthal_cells,
                                          axial_cells);
  }
  for (unsigned int layer = 0; layer < vacuum_layers; ++layer) {
    const double r0 = interface + (outer - interface) * layer / vacuum_layers;
    const double r1 = interface + (outer - interface) * (layer + 1) / vacuum_layers;
    parts.push_back(std::make_unique<dealii::Triangulation<3>>());
    dealii::GridGenerator::cylinder_shell(*parts.back(), length, r0, r1, azimuthal_cells,
                                          axial_cells);
  }

  std::vector<const dealii::Triangulation<3> *> inputs;
  inputs.reserve(parts.size());
  for (const auto &part : parts) {
    inputs.push_back(part.get());
  }
  dealii::Triangulation<3> merged;
  dealii::GridGenerator::merge_triangulations(inputs, merged);

  for (const auto &cell : merged.active_cell_iterators()) {
    const dealii::Point<3> center = cell->center();
    const double radius = std::hypot(center[0], center[1]);
    cell->set_material_id(radius < interface ? 1 : 0);
  }

  std::ofstream output(path);
  dealii::GridOut().write_msh(merged, output);
  return path.string();
}

/// Writes a unit cube split into tetrahedra, to check that the hypercube-only
/// Nedelec backend rejects simplex meshes.
std::string write_tetrahedral_mesh(const std::filesystem::path &path) {
  dealii::Triangulation<3> cubes;
  dealii::GridGenerator::subdivided_hyper_cube(cubes, 1);
  dealii::Triangulation<3> tetrahedra;
  dealii::GridGenerator::convert_hypercube_to_simplex_mesh(cubes, tetrahedra);
  std::ofstream output(path);
  dealii::GridOut().write_msh(tetrahedra, output);
  return path.string();
}

/// Exact magnetostatic solution of the coaxial benchmark: a conductor
/// annulus a < r < b carrying the uniform current density J_z, a vacuum
/// b < r < L, and A x n = 0 on every boundary (A_z = 0 at r = a and r = L).
///
/// With A = A_z(r) e_z, B = -A_z'(r) e_phi and (r A_z') = -mu J r^2 / 2 + C in
/// the conductor, the continuity of the flux at r = b and A_z(a) = A_z(L) = 0
/// give
///
///     C = mu J [(b^2 - a^2)/4 - (b^2/2) ln(b/L)] / ln(L/a)
///
/// and therefore B = mu J r / 2 - C / r in the conductor and
/// B = (mu J b^2 / 2 - C) / r in the vacuum.
struct CoaxialBenchmark {
  double a = 0.2;
  double b = 0.4;
  double L = 1.0;
  double j = 1.0;
  double mu = 0.0;

  double c() const {
    return mu * j * ((b * b - a * a) / 4.0 - (b * b / 2.0) * std::log(b / L)) / std::log(L / a);
  }

  /// A_z(r), continuous and vanishing at r = a and r = L.
  double potential(const double r) const {
    if (r <= b) {
      return -mu * j * r * r / 4.0 + c() * std::log(r) + (mu * j * a * a / 4.0 - c() * std::log(a));
    }
    return (c() - mu * j * b * b / 2.0) * std::log(r / L);
  }

  /// B_phi(r), the only non-zero component of B.
  double flux(const double r) const {
    if (r <= b) {
      return mu * j * r / 2.0 - c() / r;
    }
    return (mu * j * b * b / 2.0 - c()) / r;
  }
};

/// Checks the analytical solution against its boundary conditions and the
/// interface conditions, so a formula error fails before the FEM comparison.
void check_benchmark(const CoaxialBenchmark &benchmark) {
  const double scale = std::abs(benchmark.c()) + benchmark.mu * benchmark.j * benchmark.L;
  check(std::abs(benchmark.potential(benchmark.a)) < 1e-12 * scale, "benchmark: A_z(a) = 0");
  check(std::abs(benchmark.potential(benchmark.L)) < 1e-12 * scale, "benchmark: A_z(L) = 0");
  check(std::abs(benchmark.potential(benchmark.b) - benchmark.potential(benchmark.b * (1 + 1e-9))) <
            1e-6 * scale,
        "benchmark: A_z is continuous at r = b");
  check(std::abs(benchmark.flux(benchmark.b) - benchmark.flux(benchmark.b * (1 + 1e-9))) <
            1e-6 * (std::abs(benchmark.flux(benchmark.b)) + 1.0),
        "benchmark: B_phi is continuous at r = b");
}

/// Compares |B| at the VTU points of the vacuum region with the exact
/// solution, away from the conductor and from the outer wall. The
/// lowest-order Nedelec element converges with O(h) in |B|, so both a
/// pointwise and a relative L2 tolerance are documented by the caller.
void check_coaxial_vtu(const std::filesystem::path &vtu_path, const CoaxialBenchmark &benchmark,
                       const double length, const double max_tolerance, const double l2_tolerance) {
  check(std::filesystem::exists(vtu_path), "VTU file exists");
  if (!std::filesystem::exists(vtu_path)) {
    return;
  }
  check(std::filesystem::file_size(vtu_path) > 0, "VTU file is not empty");

  const std::string vtu = read_file(vtu_path);
  const std::vector<double> points = parse_points(vtu);
  const std::vector<double> flux_density = parse_data_array(vtu, "B_magnitude");
  check(!points.empty(), "VTU has points");
  check(points.size() == 3 * flux_density.size(), "one 3d point per |B| value");

  double max_error = 0.0;
  double sum_squared_error = 0.0;
  double sum_squared_exact = 0.0;
  double worst_r = 0.0;
  double worst_expected = 0.0;
  double worst_value = 0.0;
  std::size_t probes = 0;
  for (std::size_t i = 0; i < flux_density.size(); ++i) {
    const double x = points[3 * i];
    const double y = points[3 * i + 1];
    const double z = points[3 * i + 2];
    const double r = std::hypot(x, y);
    // The exact solution is z independent; probe the middle of the cylinder,
    // away from the conductor and from the polygonal outer wall.
    if (r < benchmark.b + 0.1 * (benchmark.L - benchmark.b)) {
      continue;
    }
    if (r > benchmark.L - 0.2 * benchmark.L) {
      continue;
    }
    if (std::abs(z - length / 2.0) > length / 3.0) {
      continue;
    }
    const double expected = std::abs(benchmark.flux(r));
    if (expected == 0.0) {
      continue;
    }
    const double error = std::abs(flux_density[i] - expected) / expected;
    sum_squared_error += (flux_density[i] - expected) * (flux_density[i] - expected);
    sum_squared_exact += expected * expected;
    if (error > max_error) {
      max_error = error;
      worst_r = r;
      worst_expected = expected;
      worst_value = flux_density[i];
    }
    ++probes;
  }
  check(probes > 0, "VTU has probe points in the vacuum region");
  const double l2_error = std::sqrt(sum_squared_error / sum_squared_exact);
  std::cout << "em_3d: |B| vs exact radial solution, " << probes << " probes, relative L2 error "
            << l2_error << ", largest relative error " << max_error << " at r = " << worst_r
            << " (computed " << worst_value << ", expected " << worst_expected << ")\n";
  check(max_error < max_tolerance,
        "|B| matches the exact radial solution, largest relative error " +
            std::to_string(max_error) + " (tolerance " + std::to_string(max_tolerance) + ")");
  check(l2_error < l2_tolerance, "|B| matches the exact radial solution, relative L2 error " +
                                     std::to_string(l2_error) + " (tolerance " +
                                     std::to_string(l2_tolerance) + ")");
}

} // namespace

int main() {
  const double mu_0 = 4.0e-7 * dealii::numbers::PI;
  const std::filesystem::path temp = std::filesystem::temp_directory_path();

  const std::string coaxial_mesh =
      write_coaxial_mesh(temp / "fem_test_em_3d_coaxial.msh", 0.2, 0.4, 1.0, 0.6,
                         /*azimuthal_cells=*/32, /*axial_cells=*/2,
                         /*conductor_layers=*/8, /*vacuum_layers=*/32);

  const std::filesystem::path coaxial_vtu = temp / "fem_test_em_3d_coaxial.vtu";
  const std::filesystem::path magnetic_vtu = temp / "fem_test_em_3d_magnetic.vtu";

  fem::Study study;
  study.module = fem::ModuleId::electromagnetics;
  study.mesh_path = coaxial_mesh;
  study.materials["domain"] = "relative_permeability=1";
  study.solver_parameters["current_density"] = "1";
  study.solver_parameters["tolerance"] = "1e-10";
  study.solver_parameters["output"] = coaxial_vtu.string();

  fem::Magnetostatics3D<3> solver;
  check(solver.info().id == "dealii-magnetostatics-3d", "backend id");
  check(solver.info().engine == "dealii", "backend engine");
  check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
  check(solver.info().supports(fem::ModuleId::electromagnetics),
        "backend supports electromagnetics");
  check(!solver.info().supports(fem::ModuleId::thermal), "backend is electromagnetics-only");
  check(solver.status() == "idle", "initial status is idle");

  solver.prepare(study);
  check(solver.status() == "prepared", "status after prepare");
  solver.run();
  check(solver.status() == "solved", "status after run");
  check(solver.iterations() > 0, "CG took at least one iteration");
  check(solver.iterations() < 1000, "CG converged before the iteration cap");
  check(solver.initial_residual() > 0.0, "initial residual is positive");
  check(std::isfinite(solver.final_residual()), "final residual is finite");
  check(solver.final_residual() <= 1e-8 * solver.initial_residual(),
        "final residual is reduced by at least 1e-8");
  check(solver.relative_permeability() == 1.0, "relative permeability is read from the material");
  check(solver.current_density() == 1.0, "current density is read from the solver parameter");
  check(solver.gauge_dofs() > 0, "the tree-cotree gauge fixed some degrees of freedom");
  check(solver.output_path() == coaxial_vtu.string(), "backend reports the VTU path");

  CoaxialBenchmark benchmark;
  benchmark.mu = mu_0;
  check_benchmark(benchmark);
  check_coaxial_vtu(coaxial_vtu, benchmark, 0.6, 0.05, 0.03);

  // A relative permeability of 2 doubles the flux density for the same current.
  {
    fem::Study magnetic = study;
    magnetic.materials["domain"] = "mu_r=2";
    magnetic.solver_parameters["output"] = magnetic_vtu.string();
    fem::Magnetostatics3D<3> backend;
    backend.prepare(magnetic);
    backend.run();
    check(backend.status() == "solved", "status after the mu_r=2 run");
    check(backend.relative_permeability() == 2.0, "mu_r alias is accepted");

    const std::vector<double> reference = parse_data_array(read_file(coaxial_vtu), "B_magnitude");
    const std::vector<double> doubled = parse_data_array(read_file(magnetic_vtu), "B_magnitude");
    check(reference.size() == doubled.size(), "both runs have the same points");
    double max_ratio_error = 0.0;
    for (std::size_t i = 0; i < std::min(reference.size(), doubled.size()); ++i) {
      if (reference[i] == 0.0) {
        continue;
      }
      max_ratio_error = std::max(max_ratio_error, std::abs(doubled[i] / reference[i] - 2.0));
    }
    check(max_ratio_error < 1e-4,
          "mu_r = 2 doubles |B|, largest ratio error " + std::to_string(max_ratio_error));

    CoaxialBenchmark magnetic_benchmark;
    magnetic_benchmark.mu = 2.0 * mu_0;
    check_coaxial_vtu(magnetic_vtu, magnetic_benchmark, 0.6, 0.05, 0.03);
  }

  // The lowest-order element is the only supported degree.
  {
    fem::Study broken = study;
    broken.solver_parameters["degree"] = "1";
    expect_throw(
        [&] {
          fem::Magnetostatics3D<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "must be 0", "a higher-order Nedelec degree is rejected");
  }

  // The current density is required.
  {
    fem::Study broken = study;
    broken.solver_parameters.erase("current_density");
    expect_throw(
        [&] {
          fem::Magnetostatics3D<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "current_density", "missing current density");
  }

  // The conductor subdomain must exist.
  {
    fem::Study broken = study;
    broken.solver_parameters["conductor_material"] = "7";
    expect_throw(
        [&] {
          fem::Magnetostatics3D<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "conductor", "missing conductor subdomain");
  }

  // Unknown material properties are rejected.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "density=7800";
    expect_throw(
        [&] {
          fem::Magnetostatics3D<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "relative_permeability", "unknown material property");
  }

  // Boundary conditions are not supported by the prototype.
  {
    fem::Study broken = study;
    broken.boundary_conditions["boundary_0"] = "fixed";
    expect_throw(
        [&] {
          fem::Magnetostatics3D<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "next step", "boundary conditions are rejected");
  }

  // FE_Nedelec is a hypercube element: simplex meshes are rejected.
  {
    const std::string tetrahedral_mesh =
        write_tetrahedral_mesh(temp / "fem_test_em_3d_tetrahedra.msh");
    fem::Study broken = study;
    broken.mesh_path = tetrahedral_mesh;
    expect_throw(
        [&] {
          fem::Magnetostatics3D<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "hexahedral", "a tetrahedral mesh is rejected");
  }

  // A backend cannot run before prepare().
  {
    fem::Magnetostatics3D<3> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  return failures == 0 ? 0 : 1;
}
