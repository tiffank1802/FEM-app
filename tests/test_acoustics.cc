#include <fem/solvers/acoustics.h>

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

/// Values of the VTU <DataArray> called @p name (pressure_mode_1, ...).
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

/// Writes a structured unit hypercube mesh (quads/hexes) as Gmsh MSH and
/// returns its path.
template <int dim>
std::string write_unit_mesh(const std::filesystem::path &path, const unsigned int n) {
  dealii::Triangulation<dim> triangulation;
  dealii::GridGenerator::subdivided_hyper_cube(triangulation, n);
  std::ofstream output(path);
  dealii::GridOut().write_msh(triangulation, output);
  return path.string();
}

/// Writes a unit square mesh made of triangles (FE_SimplexP path).
std::string write_unit_square_simplex_mesh(const std::filesystem::path &path,
                                           const unsigned int n) {
  dealii::Triangulation<2> quads;
  dealii::GridGenerator::subdivided_hyper_cube(quads, n);
  dealii::Triangulation<2> triangles;
  dealii::GridGenerator::convert_hypercube_to_simplex_mesh(quads, triangles, 2);
  std::ofstream output(path);
  dealii::GridOut().write_msh(triangles, output);
  return path.string();
}

/// Checks that every requested mode is a normalized pressure field on the
/// same points and that mode @p first_mode (1-based) vanishes on the boundary
/// of the unit hypercube.
void check_vtu(const std::filesystem::path &vtu_path, const unsigned int dim,
               const unsigned int n_modes, const unsigned int first_mode) {
  check(std::filesystem::exists(vtu_path), "VTU file exists");
  check(std::filesystem::file_size(vtu_path) > 0, "VTU file is not empty");
  const std::string vtu = read_file(vtu_path);
  const std::vector<double> points = parse_points(vtu);
  check(!points.empty(), "VTU has points");

  for (unsigned int mode = 1; mode <= n_modes; ++mode) {
    const std::vector<double> pressure =
        parse_data_array(vtu, "pressure_mode_" + std::to_string(mode));
    check(!pressure.empty(), "mode " + std::to_string(mode) + " has pressure values");
    check(points.size() == 3 * pressure.size(),
          "mode " + std::to_string(mode) + ": one 3d point per value");
    check(std::abs(max_abs(pressure) - 1.0) < 1e-9,
          "mode " + std::to_string(mode) + " is normalized to max |p| = 1");
  }

  const std::vector<double> pressure =
      parse_data_array(vtu, "pressure_mode_" + std::to_string(first_mode));
  double boundary_max = 0.0;
  for (std::size_t i = 0; i < pressure.size(); ++i) {
    const double x = points[3 * i];
    const double y = points[3 * i + 1];
    const double z = points[3 * i + 2];
    bool on_boundary = std::abs(x) < 1e-12 || std::abs(y) < 1e-12 || std::abs(x - 1.0) < 1e-12 ||
                       std::abs(y - 1.0) < 1e-12;
    if (dim == 3) {
      on_boundary = on_boundary || std::abs(z) < 1e-12 || std::abs(z - 1.0) < 1e-12;
    }
    if (on_boundary) {
      boundary_max = std::max(boundary_max, std::abs(pressure[i]));
    }
  }
  check(boundary_max < 1e-9,
        "mode " + std::to_string(first_mode) + " vanishes on the Dirichlet walls");
}

} // namespace

int main() {
  const double pi = 3.14159265358979323846;
  const std::filesystem::path temp = std::filesystem::temp_directory_path();

  // Structured meshes: enough elements for a first eigenvalue within a few
  // percent of the analytical value.
  const std::string square_mesh = write_unit_mesh<2>(temp / "fem_test_acoustics_square.msh", 24);
  const std::string simplex_mesh =
      write_unit_square_simplex_mesh(temp / "fem_test_acoustics_simplex.msh", 24);
  const std::string cube_mesh = write_unit_mesh<3>(temp / "fem_test_acoustics_cube.msh", 12);

  const std::filesystem::path square_vtu = temp / "fem_test_acoustics_square.vtu";
  const std::filesystem::path simplex_vtu = temp / "fem_test_acoustics_simplex.vtu";
  const std::filesystem::path cube_vtu = temp / "fem_test_acoustics_cube.vtu";
  const std::filesystem::path dense_vtu = temp / "fem_test_acoustics_dense.vtu";
  const std::filesystem::path default_vtu = temp / "fem_test_acoustics_default.vtu";

  // --- Unit square, pressure-release walls: k^2 = 2 pi^2 -------------------
  fem::Study study;
  study.module = fem::ModuleId::acoustics;
  study.mesh_path = square_mesh;
  study.materials["domain"] = "speed_of_sound=343";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["num_modes"] = "4";
  study.solver_parameters["output"] = square_vtu.string();

  fem::Acoustics<2> solver;
  check(solver.info().id == "dealii-acoustics", "backend id");
  check(solver.info().engine == "dealii", "backend engine");
  check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
  check(solver.info().supports(fem::ModuleId::acoustics), "backend supports acoustics");
  check(!solver.info().supports(fem::ModuleId::thermal), "backend is acoustics-only");
  check(solver.status() == "idle", "initial status is idle");

  solver.prepare(study);
  check(solver.status() == "prepared", "status after prepare");
  solver.run();
  check(solver.status() == "solved", "status after run");

  const double analytical_square = 2.0 * pi * pi;
  check(solver.eigenvalues().size() == 4, "four eigenvalues returned");
  check(sorted_ascending(solver.eigenvalues()), "eigenvalues are ascending");
  check(relative_error(solver.eigenvalues()[0], analytical_square) < 0.01,
        "unit square: k^2 = 2 pi^2 = " + std::to_string(analytical_square) + ", got " +
            std::to_string(solver.eigenvalues()[0]));
  check(std::abs(solver.wavenumbers()[0] - std::sqrt(solver.eigenvalues()[0])) < 1e-12,
        "wavenumber is the square root of the eigenvalue");
  check(relative_error(solver.frequencies()[0], std::sqrt(analytical_square) * 343.0 / (2.0 * pi)) <
            0.01,
        "unit square: f = k c / (2 pi)");
  check(solver.speed_of_sound() == 343.0, "speed of sound is read from the material");
  check(solver.output_path() == square_vtu.string(), "backend reports the VTU path");
  check(solver.eigensolver() == "slepc-krylov-schur" || solver.eigensolver() == "lapack-dense",
        "default eigensolver is one of the supported ones");
  check_vtu(square_vtu, 2, 4, 1);

  // The dense LAPACK fallback solves the same discrete problem.
  {
    fem::Study dense = study;
    dense.solver_parameters["eigensolver"] = "lapack";
    dense.solver_parameters["output"] = dense_vtu.string();
    fem::Acoustics<2> fallback;
    fallback.prepare(dense);
    fallback.run();
    check(fallback.status() == "solved", "status after the dense fallback run");
    check(fallback.eigensolver() == "lapack-dense", "the fallback reports lapack-dense");
    check(relative_error(fallback.eigenvalues()[0], solver.eigenvalues()[0]) < 1e-6,
          "SLEPc and dense eigenvalues agree");
    check(relative_error(fallback.eigenvalues()[0], analytical_square) < 0.01,
          "dense fallback: k^2 = 2 pi^2");
    check_vtu(dense_vtu, 2, 4, 1);
  }

  // --- Triangular mesh, FE_SimplexP ----------------------------------------
  {
    fem::Study simplex = study;
    simplex.mesh_path = simplex_mesh;
    simplex.solver_parameters["output"] = simplex_vtu.string();
    fem::Acoustics<2> simplex_solver;
    simplex_solver.prepare(simplex);
    simplex_solver.run();
    check(relative_error(simplex_solver.eigenvalues()[0], analytical_square) < 0.01,
          "simplex mesh: k^2 = 2 pi^2, got " + std::to_string(simplex_solver.eigenvalues()[0]));
    check_vtu(simplex_vtu, 2, 4, 1);
  }

  // --- Unit cube, pressure-release walls: k^2 = 3 pi^2 ---------------------
  {
    fem::Study cube;
    cube.module = fem::ModuleId::acoustics;
    cube.mesh_path = cube_mesh;
    cube.materials["domain"] = "c=343 m/s";
    cube.solver_parameters["num_modes"] = "6";
    cube.solver_parameters["output"] = cube_vtu.string();
    fem::Acoustics<3> cube_solver;
    cube_solver.prepare(cube);
    cube_solver.run();
    const double analytical_cube = 3.0 * pi * pi;
    check(cube_solver.speed_of_sound() == 343.0, "c alias and m/s unit are accepted");
    check(relative_error(cube_solver.eigenvalues()[0], analytical_cube) < 0.02,
          "unit cube: k^2 = 3 pi^2 = " + std::to_string(analytical_cube) + ", got " +
              std::to_string(cube_solver.eigenvalues()[0]));
    check_vtu(cube_vtu, 3, 6, 1);
  }

  // --- Default medium: no domain material means air at 343 m/s -------------
  {
    const std::filesystem::path default_mesh = temp / "fem_test_acoustics_default.msh";
    std::filesystem::copy_file(square_mesh, default_mesh,
                               std::filesystem::copy_options::overwrite_existing);
    fem::Study defaults = study;
    defaults.mesh_path = default_mesh.string();
    defaults.materials.clear();
    defaults.materials["air"] = "density=1.2";
    defaults.solver_parameters.erase("output");
    fem::Acoustics<2> default_solver;
    default_solver.prepare(defaults);
    default_solver.run();
    check(default_solver.speed_of_sound() == 343.0, "default speed of sound");
    check(default_solver.output_path() == default_vtu.string(),
          "default output is the mesh path with a .vtu extension");
    check(std::filesystem::exists(default_vtu), "default VTU file exists");
    check(relative_error(default_solver.frequencies()[0],
                         std::sqrt(default_solver.eigenvalues()[0]) * 343.0 / (2.0 * pi)) < 1e-12,
          "frequency follows the speed of sound");
  }

  // --- Rejected inputs -----------------------------------------------------
  {
    fem::Study broken = study;
    broken.materials["domain"] = "density=7800";
    expect_throw(
        [&] {
          fem::Acoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "speed_of_sound", "unknown material property");
  }
  {
    fem::Study broken = study;
    broken.materials["domain"] = "speed_of_sound=-1";
    expect_throw(
        [&] {
          fem::Acoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "positive", "non-positive speed of sound");
  }
  {
    fem::Study broken = study;
    broken.boundary_conditions["boundary_0"] = "fixed";
    expect_throw(
        [&] {
          fem::Acoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "next step", "boundary conditions are not supported yet");
  }
  {
    fem::Study broken = study;
    broken.solver_parameters["num_modes"] = "0";
    expect_throw(
        [&] {
          fem::Acoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "positive integer", "invalid num_modes");
  }
  {
    fem::Study broken = study;
    broken.solver_parameters["eigensolver"] = "bogus";
    expect_throw(
        [&] {
          fem::Acoustics<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "eigensolver", "unknown eigensolver");
  }
  {
    fem::Study broken = study;
    broken.module = fem::ModuleId::thermal;
    expect_throw(
        [&] {
          fem::Acoustics<2> backend;
          backend.prepare(broken);
        },
        "does not support module", "module mismatch");
  }
  {
    fem::Acoustics<2> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  return failures == 0 ? 0 : 1;
}
