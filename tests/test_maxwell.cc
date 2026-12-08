#include <fem/solvers/maxwell.h>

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

/// Values of the VTU <DataArray> called @p name (E_z_mode_1, ...).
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

double max_abs(const std::vector<double> &values) {
  double result = 0.0;
  for (const double value : values) {
    result = std::max(result, std::abs(value));
  }
  return result;
}

double relative_error(const double value, const double expected) {
  return std::abs(value - expected) / std::abs(expected);
}

bool sorted_ascending(const std::vector<double> &values) {
  return std::is_sorted(values.begin(), values.end());
}

/// Writes an a x b rectangle (quads) as Gmsh MSH and returns its path.
std::string write_rectangle_mesh(const std::filesystem::path &path, const double a,
                                 const double b, const unsigned int n_x,
                                 const unsigned int n_y) {
  dealii::Triangulation<2> triangulation;
  dealii::GridGenerator::subdivided_hyper_rectangle(
      triangulation, {n_x, n_y}, dealii::Point<2>(0.0, 0.0), dealii::Point<2>(a, b));
  std::ofstream output(path);
  dealii::GridOut().write_msh(triangulation, output);
  return path.string();
}

/// The same rectangle split into triangles, for the FE_SimplexP path.
std::string write_rectangle_simplex_mesh(const std::filesystem::path &path, const double a,
                                         const double b, const unsigned int n_x,
                                         const unsigned int n_y) {
  dealii::Triangulation<2> quads;
  dealii::GridGenerator::subdivided_hyper_rectangle(
      quads, {n_x, n_y}, dealii::Point<2>(0.0, 0.0), dealii::Point<2>(a, b));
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

/// Checks that every requested mode is a normalized E_z field on the same
/// points and that mode @p first_mode (1-based) vanishes on the PEC walls of
/// the a x b rectangle.
void check_vtu(const std::filesystem::path &vtu_path, const double a, const double b,
               const unsigned int n_modes, const unsigned int first_mode) {
  check(std::filesystem::exists(vtu_path), "VTU file exists");
  if (!std::filesystem::exists(vtu_path)) {
    return;
  }
  check(std::filesystem::file_size(vtu_path) > 0, "VTU file is not empty");
  const std::string vtu = read_file(vtu_path);
  const std::vector<double> points = parse_points(vtu);
  check(!points.empty(), "VTU has points");

  for (unsigned int mode = 1; mode <= n_modes; ++mode) {
    const std::vector<double> field = parse_data_array(vtu, "E_z_mode_" + std::to_string(mode));
    check(!field.empty(), "mode " + std::to_string(mode) + " has E_z values");
    check(points.size() == 3 * field.size(), "mode " + std::to_string(mode) +
                                                ": one 3d point per value");
    check(std::abs(max_abs(field) - 1.0) < 1e-9,
          "mode " + std::to_string(mode) + " is normalized to max |E_z| = 1");
  }

  const std::vector<double> field =
      parse_data_array(vtu, "E_z_mode_" + std::to_string(first_mode));
  double boundary_max = 0.0;
  for (std::size_t i = 0; i < field.size(); ++i) {
    const double x = points[3 * i];
    const double y = points[3 * i + 1];
    const bool on_boundary = std::abs(x) < 1e-12 || std::abs(y) < 1e-12 ||
                             std::abs(x - a) < 1e-12 || std::abs(y - b) < 1e-12;
    if (on_boundary) {
      boundary_max = std::max(boundary_max, std::abs(field[i]));
    }
  }
  check(boundary_max < 1e-9,
        "mode " + std::to_string(first_mode) + " vanishes on the PEC walls");
}

} // namespace

int main() {
  const double pi = dealii::numbers::PI;
  const double vacuum_permittivity = 8.8541878128e-12;                  // F/m
  const double vacuum_permeability = 4.0e-7 * pi;                       // H/m
  const double vacuum_speed_of_light = 1.0 / std::sqrt(vacuum_permittivity * vacuum_permeability);
  const std::filesystem::path temp = std::filesystem::temp_directory_path();

  // Rectangular PEC waveguide a x b: the TM11 cutoff wavenumber is
  // k_c^2 = pi^2 (1/a^2 + 1/b^2).
  const double a = 1.0;
  const double b = 0.5;
  const double analytical_cutoff = pi * pi * (1.0 / (a * a) + 1.0 / (b * b));

  // Structured meshes: enough elements for the first eigenvalue within 1%.
  const std::string rectangle_mesh =
      write_rectangle_mesh(temp / "fem_test_maxwell_rectangle.msh", a, b, 40, 20);
  const std::string simplex_mesh =
      write_rectangle_simplex_mesh(temp / "fem_test_maxwell_simplex.msh", a, b, 40, 20);

  const std::filesystem::path rectangle_vtu = temp / "fem_test_maxwell_rectangle.vtu";
  const std::filesystem::path simplex_vtu = temp / "fem_test_maxwell_simplex.vtu";
  const std::filesystem::path dense_vtu = temp / "fem_test_maxwell_dense.vtu";
  const std::filesystem::path material_vtu = temp / "fem_test_maxwell_material.vtu";
  const std::filesystem::path default_vtu = temp / "fem_test_maxwell_default.vtu";

  fem::Study study;
  study.module = fem::ModuleId::electromagnetics;
  study.mesh_path = rectangle_mesh;
  study.materials["domain"] = "relative_permittivity=1;relative_permeability=1";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["num_modes"] = "4";
  study.solver_parameters["output"] = rectangle_vtu.string();

  fem::Maxwell<2> solver;
  check(solver.info().id == "dealii-maxwell", "backend id");
  check(solver.info().engine == "dealii", "backend engine");
  check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
  check(solver.info().supports(fem::ModuleId::electromagnetics),
        "backend supports electromagnetics");
  check(!solver.info().supports(fem::ModuleId::acoustics), "backend is electromagnetics-only");
  check(solver.status() == "idle", "initial status is idle");

  solver.prepare(study);
  check(solver.status() == "prepared", "status after prepare");
  solver.run();
  check(solver.status() == "solved", "status after run");

  check(solver.eigenvalues().size() == 4, "four eigenvalues returned");
  check(sorted_ascending(solver.eigenvalues()), "eigenvalues are ascending");
  check(relative_error(solver.eigenvalues()[0], analytical_cutoff) < 0.01,
        "TM11 cutoff: k_c^2 = pi^2 (1/a^2 + 1/b^2) = " + std::to_string(analytical_cutoff) +
            ", got " + std::to_string(solver.eigenvalues()[0]));
  check(std::abs(solver.cutoff_wavenumbers()[0] - std::sqrt(solver.eigenvalues()[0])) < 1e-12,
        "cutoff wavenumber is the square root of the eigenvalue");
  check(relative_error(solver.cutoff_frequencies()[0],
                       std::sqrt(analytical_cutoff) * vacuum_speed_of_light / (2.0 * pi)) < 0.01,
        "TM11 cutoff frequency f_c = c k_c / (2 pi)");
  check(solver.relative_permittivity() == 1.0,
        "relative permittivity is read from the material");
  check(solver.relative_permeability() == 1.0,
        "relative permeability is read from the material");
  check(relative_error(solver.speed_of_light(), vacuum_speed_of_light) < 1e-9,
        "vacuum speed of light is 1/sqrt(eps_0 mu_0)");
  check(solver.output_path() == rectangle_vtu.string(), "backend reports the VTU path");
  check(solver.eigensolver() == "slepc-krylov-schur" || solver.eigensolver() == "lapack-dense",
        "default eigensolver is one of the supported ones");
  std::cout << "maxwell: eigensolver " << solver.eigensolver() << ", TM11 k_c^2 "
            << solver.eigenvalues()[0] << " vs analytical " << analytical_cutoff << " (rel "
            << relative_error(solver.eigenvalues()[0], analytical_cutoff) << ")\n";
  check_vtu(rectangle_vtu, a, b, 4, 1);

  // The dense LAPACK fallback solves the same discrete problem.
  {
    fem::Study dense = study;
    dense.solver_parameters["eigensolver"] = "lapack";
    dense.solver_parameters["output"] = dense_vtu.string();
    fem::Maxwell<2> fallback;
    fallback.prepare(dense);
    fallback.run();
    check(fallback.status() == "solved", "status after the dense fallback run");
    check(fallback.eigensolver() == "lapack-dense", "the fallback reports lapack-dense");
    check(relative_error(fallback.eigenvalues()[0], solver.eigenvalues()[0]) < 1e-6,
          "SLEPc and dense eigenvalues agree");
    check(relative_error(fallback.eigenvalues()[0], analytical_cutoff) < 0.01,
          "dense fallback: k_c^2 = pi^2 (1/a^2 + 1/b^2)");
    check_vtu(dense_vtu, a, b, 4, 1);
  }

  // Triangular mesh, FE_SimplexP.
  {
    fem::Study simplex = study;
    simplex.mesh_path = simplex_mesh;
    simplex.solver_parameters["output"] = simplex_vtu.string();
    fem::Maxwell<2> simplex_solver;
    simplex_solver.prepare(simplex);
    simplex_solver.run();
    check(relative_error(simplex_solver.eigenvalues()[0], analytical_cutoff) < 0.01,
          "simplex mesh: k_c^2 = pi^2 (1/a^2 + 1/b^2), got " +
              std::to_string(simplex_solver.eigenvalues()[0]));
    check_vtu(simplex_vtu, a, b, 4, 1);
  }

  // The material enters only the frequency: eps_r = 2, mu_r = 3 keep the
  // cutoff wavenumbers and scale c by 1/sqrt(6).
  {
    fem::Study material = study;
    material.materials["domain"] = "eps_r=2;mu_r=3";
    material.solver_parameters["output"] = material_vtu.string();
    fem::Maxwell<2> backend;
    backend.prepare(material);
    backend.run();
    check(backend.relative_permittivity() == 2.0, "eps_r alias is accepted");
    check(backend.relative_permeability() == 3.0, "mu_r alias is accepted");
    check(relative_error(backend.speed_of_light(), vacuum_speed_of_light / std::sqrt(6.0)) <
              1e-9,
          "c = 1/sqrt(eps_0 eps_r mu_0 mu_r)");
    check(relative_error(backend.eigenvalues()[0], solver.eigenvalues()[0]) < 1e-8,
          "cutoff wavenumbers do not depend on the material");
    check(relative_error(backend.cutoff_frequencies()[0],
                         solver.cutoff_frequencies()[0] / std::sqrt(6.0)) < 1e-9,
          "cutoff frequencies scale by 1/sqrt(eps_r mu_r)");
  }

  // Without a domain material the documented defaults eps_r = mu_r = 1 apply.
  {
    const std::filesystem::path default_mesh = temp / "fem_test_maxwell_default.msh";
    std::filesystem::copy_file(rectangle_mesh, default_mesh,
                               std::filesystem::copy_options::overwrite_existing);
    fem::Study defaults = study;
    defaults.mesh_path = default_mesh.string();
    defaults.materials.clear();
    defaults.materials["air"] = "density=1.2";
    defaults.solver_parameters.erase("output");
    fem::Maxwell<2> backend;
    backend.prepare(defaults);
    backend.run();
    check(backend.relative_permittivity() == 1.0, "default relative permittivity");
    check(backend.relative_permeability() == 1.0, "default relative permeability");
    check(backend.output_path() == default_vtu.string(),
          "default output is the mesh path with a .vtu extension");
    check(std::filesystem::exists(default_vtu), "default VTU file exists");
  }

  // 3D is documented as the next step and rejected with a clear error.
  {
    const std::string cube_mesh = write_cube_mesh(temp / "fem_test_maxwell_cube.msh");
    fem::Study three_d = study;
    three_d.mesh_path = cube_mesh;
    three_d.solver_parameters["output"] = (temp / "fem_test_maxwell_cube.vtu").string();
    expect_throw(
        [&] {
          fem::Maxwell<3> backend;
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
          fem::Maxwell<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "relative_permittivity", "unknown material property");
  }

  // A non-positive relative permittivity is rejected.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "relative_permittivity=0";
    expect_throw(
        [&] {
          fem::Maxwell<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "positive", "non-positive relative permittivity");
  }

  // Boundary conditions are not supported by the prototype.
  {
    fem::Study broken = study;
    broken.boundary_conditions["boundary_0"] = "pec";
    expect_throw(
        [&] {
          fem::Maxwell<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "next step", "boundary conditions are rejected");
  }

  // Requested modes must be positive.
  {
    fem::Study broken = study;
    broken.solver_parameters["num_modes"] = "0";
    expect_throw(
        [&] {
          fem::Maxwell<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "positive integer", "invalid num_modes");
  }

  // Unknown eigensolver names are rejected.
  {
    fem::Study broken = study;
    broken.solver_parameters["eigensolver"] = "bogus";
    expect_throw(
        [&] {
          fem::Maxwell<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "eigensolver", "unknown eigensolver");
  }

  // A backend cannot run before prepare().
  {
    fem::Maxwell<2> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  return failures == 0 ? 0 : 1;
}
