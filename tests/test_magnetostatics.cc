#include <fem/solvers/magnetostatics.h>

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

/// Writes a disk of radius @p radius centred at the origin as Gmsh MSH and
/// returns its path.
///
/// hyper_ball is refined with a spherical manifold attached to the boundary
/// cells so the new boundary vertices stay on the circle; the written mesh is
/// a straight-sided polygon whose boundary vertices lie on the circle.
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

/// Writes a unit cube mesh (hexahedra) as Gmsh MSH and returns its path.
std::string write_cube_mesh(const std::filesystem::path &path) {
  dealii::Triangulation<3> triangulation;
  dealii::GridGenerator::subdivided_hyper_cube(triangulation, 2);
  std::ofstream output(path);
  dealii::GridOut().write_msh(triangulation, output);
  return path.string();
}

/// The setup of the analytical disk benchmark, in SI units: unit-radius disk,
/// vacuum permeability, uniform current density J_z.
struct DiskBenchmark {
  static constexpr double radius = 1.0;    // m
  static constexpr double current = 1.0;   // A/m^2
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

/// Checks the VTU of a disk run: the fields exist, A_z matches the analytical
/// potential, A_z vanishes on the boundary and |B| matches the analytical flux
/// density at several probe radii with a 2% relative tolerance.
void check_disk_vtu(const std::filesystem::path &vtu_path, const double mu_r) {
  check(std::filesystem::exists(vtu_path), "VTU file exists");
  if (!std::filesystem::exists(vtu_path)) {
    return;
  }
  check(std::filesystem::file_size(vtu_path) > 0, "VTU file is not empty");

  const std::string vtu = read_file(vtu_path);
  const std::vector<double> points = parse_points(vtu);
  const std::vector<double> potential = parse_data_array(vtu, "A_z");
  const std::vector<double> flux_density = parse_data_array(vtu, "B_magnitude");
  check(!points.empty(), "VTU has points");
  check(points.size() == 3 * potential.size(), "one 3d point per A_z value");
  check(points.size() == 3 * flux_density.size(), "one 3d point per |B| value");

  const auto radius = [&points](const std::size_t i) {
    return std::hypot(points[3 * i], points[3 * i + 1]);
  };

  // A_z: relative error over the interior (the boundary layer of the
  // straight-sided polygon is excluded).
  double max_potential_error = 0.0;
  double max_boundary_potential = 0.0;
  std::size_t interior_points = 0;
  for (std::size_t i = 0; i < potential.size(); ++i) {
    const double r = radius(i);
    if (r > 0.998) {
      max_boundary_potential = std::max(max_boundary_potential, std::abs(potential[i]));
      continue;
    }
    if (r > 0.9) {
      continue;
    }
    const double expected = DiskBenchmark::potential(r, mu_r);
    max_potential_error = std::max(max_potential_error,
                                  std::abs(potential[i] - expected) / std::abs(expected));
    ++interior_points;
  }
  check(interior_points > 0, "VTU has interior points");
  check(max_boundary_potential < 1e-14, "A_z vanishes on the boundary");
  check(max_potential_error < 0.02,
        "A_z = mu J (R^2 - r^2) / 4, largest relative error " +
            std::to_string(max_potential_error));

  // |B| at several radii, 2% relative tolerance.
  for (const double probe : {0.25, 0.5, 0.75}) {
    double max_error = 0.0;
    std::size_t count = 0;
    for (std::size_t i = 0; i < flux_density.size(); ++i) {
      const double r = radius(i);
      if (std::abs(r - probe) > 0.03) {
        continue;
      }
      const double expected = DiskBenchmark::flux_density(r, mu_r);
      max_error = std::max(max_error, std::abs(flux_density[i] - expected) / expected);
      ++count;
    }
    check(count > 0, "VTU has points near r = " + std::to_string(probe));
    check(max_error < 0.02,
          "|B| = mu J r / 2 at r = " + std::to_string(probe) +
              ", largest relative error " + std::to_string(max_error));
  }
}

} // namespace

int main() {
  const std::filesystem::path temp = std::filesystem::temp_directory_path();
  const std::string disk_mesh = write_disk_mesh(temp / "fem_test_magnetostatics_disk.msh", 4);

  const std::filesystem::path disk_vtu = temp / "fem_test_magnetostatics_disk.vtu";
  const std::filesystem::path simplex_vtu = temp / "fem_test_magnetostatics_simplex.vtu";
  const std::filesystem::path mu_r_vtu = temp / "fem_test_magnetostatics_mu_r.vtu";
  const std::filesystem::path default_vtu = temp / "fem_test_magnetostatics_default.vtu";

  fem::Study study;
  study.module = fem::ModuleId::electromagnetics;
  study.mesh_path = disk_mesh;
  study.materials["domain"] = "relative_permeability=1";
  study.solver_parameters["current_density"] = "1";
  study.solver_parameters["degree"] = "2";
  study.solver_parameters["tolerance"] = "1e-12";
  study.solver_parameters["output"] = disk_vtu.string();

  fem::Magnetostatics<2> solver;
  check(solver.info().id == "dealii-magnetostatics", "backend id");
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
  check(solver.output_path() == disk_vtu.string(), "backend reports the VTU path");

  check_disk_vtu(disk_vtu, 1.0);

  // The simplex element family (FE_SimplexP) solves the same benchmark.
  {
    const std::string simplex_mesh =
        write_disk_simplex_mesh(temp / "fem_test_magnetostatics_simplex.msh", 4);
    fem::Study simplex = study;
    simplex.mesh_path = simplex_mesh;
    simplex.solver_parameters["output"] = simplex_vtu.string();
    fem::Magnetostatics<2> backend;
    backend.prepare(simplex);
    backend.run();
    check(backend.status() == "solved", "status after the simplex run");
    check_disk_vtu(simplex_vtu, 1.0);
  }

  // A relative permeability of 2 scales A and B by two.
  {
    fem::Study magnetic = study;
    magnetic.materials["domain"] = "mu_r=2";
    magnetic.solver_parameters["output"] = mu_r_vtu.string();
    fem::Magnetostatics<2> backend;
    backend.prepare(magnetic);
    backend.run();
    check(backend.status() == "solved", "status after the mu_r=2 run");
    check(backend.relative_permeability() == 2.0, "mu_r alias is accepted");
    check_disk_vtu(mu_r_vtu, 2.0);
  }

  // Without a domain material the documented default mu_r = 1 applies.
  {
    fem::Study defaults = study;
    defaults.materials.clear();
    defaults.materials["air"] = "density=1.2";
    defaults.solver_parameters["output"] = default_vtu.string();
    fem::Magnetostatics<2> backend;
    backend.prepare(defaults);
    backend.run();
    check(backend.status() == "solved", "status after the default-material run");
    check(backend.relative_permeability() == 1.0, "default relative permeability");
    check_disk_vtu(default_vtu, 1.0);
  }

  // 3D is documented as the next step and rejected with a clear error.
  {
    const std::string cube_mesh = write_cube_mesh(temp / "fem_test_magnetostatics_cube.msh");
    fem::Study three_d = study;
    three_d.mesh_path = cube_mesh;
    three_d.solver_parameters["output"] = (temp / "fem_test_magnetostatics_cube.vtu").string();
    expect_throw(
        [&] {
          fem::Magnetostatics<3> backend;
          backend.prepare(three_d);
          backend.run();
        },
        "3D formulation is the next step", "3D is rejected");
  }

  // Unknown material properties are rejected, with the supported ones listed.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "density=7800";
    expect_throw(
        [&] {
          fem::Magnetostatics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "relative_permeability", "unknown material property");
  }

  // A non-positive relative permeability is rejected.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "relative_permeability=0";
    expect_throw(
        [&] {
          fem::Magnetostatics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "positive", "non-positive relative permeability");
  }

  // The current density is required.
  {
    fem::Study broken = study;
    broken.solver_parameters.erase("current_density");
    expect_throw(
        [&] {
          fem::Magnetostatics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "current_density", "missing current density");
  }

  // Boundary conditions are not supported by the prototype.
  {
    fem::Study broken = study;
    broken.boundary_conditions["boundary_0"] = "fixed";
    expect_throw(
        [&] {
          fem::Magnetostatics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "next step", "boundary conditions are rejected");
  }

  // A backend cannot run before prepare().
  {
    fem::Magnetostatics<2> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  return failures == 0 ? 0 : 1;
}
