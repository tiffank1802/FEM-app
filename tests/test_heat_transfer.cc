#include <fem/io/mesh_meta_json.h>
#include <fem/io/mesh_reader.h>
#include <fem/solvers/heat_transfer.h>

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
  return std::string(std::istreambuf_iterator<char>(input),
                     std::istreambuf_iterator<char>());
}

/// Values of the VTU <DataArray> called @p name (temperature, ...).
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

  std::istringstream stream(
      vtu.substr(content_begin + 1, content_end - content_begin - 1));
  std::vector<double> values;
  double value = 0.0;
  while (stream >> value) {
    values.push_back(value);
  }
  return values;
}

/// Coordinates of the VTU <Points> array, three components per point. The
/// points array carries no Name attribute, so it is located by element.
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

  std::istringstream stream(
      vtu.substr(content_begin + 1, content_end - content_begin - 1));
  std::vector<double> values;
  double value = 0.0;
  while (stream >> value) {
    values.push_back(value);
  }
  return values;
}

/// Checks the written temperature field against T(z) = @p gradient * z, with z
/// the mesh coordinate (millimetres for the fixtures).
void check_temperature_profile(const std::filesystem::path &vtu_path,
                               const double gradient, const std::string &what) {
  const std::string vtu = read_file(vtu_path);
  const std::vector<double> points = parse_points(vtu);
  const std::vector<double> temperature = parse_data_array(vtu, "temperature");
  check(points.size() == 3 * temperature.size(),
        what + ": one 3d point per temperature value");

  double max_error = 0.0;
  double max_z = 0.0;
  double max_temperature = 0.0;
  for (std::size_t i = 0; i < temperature.size(); ++i) {
    const double z = points[3 * i + 2];
    max_error = std::max(max_error, std::abs(temperature[i] - gradient * z));
    max_z = std::max(max_z, z);
    max_temperature = std::max(max_temperature, temperature[i]);
  }
  check(std::abs(max_z - 10.0) < 1e-9, what + ": the plate is 10 mm thick");
  check(std::abs(max_temperature - gradient * 10.0) < 1e-6,
        what + ": the top reaches the expected temperature");
  check(max_error < 1e-6, what + ": T(z) = " + std::to_string(gradient) +
                              " * z, largest error " + std::to_string(max_error));
}

} // namespace

int main() {
  const std::filesystem::path fixture_dir = FIXTURE_DIR;
  const std::string mesh_path = (fixture_dir / "3d/plate_from_step.msh").string();

  // MeshReader reports numeric boundary names ("boundary_<id>"); the fixture
  // sidecar carries the Gmsh names. Resolve "bottom"/"top" through the sidecar
  // so the study speaks the same vocabulary as the solver.
  const fem::MeshMeta sidecar =
      fem::read_mesh_meta_json((fixture_dir / "3d/plate_from_step.json").string());
  dealii::Triangulation<3> triangulation;
  fem::MeshReader<3> reader(triangulation);
  const fem::MeshMeta meta = reader.read(mesh_path);

  const auto boundary_name = [&](const std::string &wanted) {
    for (const auto &[id, name] : sidecar.boundary_names) {
      if (name == wanted) {
        const auto found = meta.boundary_names.find(id);
        if (found != meta.boundary_names.end()) {
          return found->second;
        }
      }
    }
    throw std::runtime_error("fixture has no boundary named '" + wanted + "'");
  };
  const std::string bottom = boundary_name("bottom");
  const std::string top = boundary_name("top");

  const auto output_path = [](const std::string &name) {
    return std::filesystem::temp_directory_path() / name;
  };
  const std::filesystem::path main_output = output_path("fem_test_heat_transfer.vtu");
  const std::filesystem::path scaled_output =
      output_path("fem_test_heat_transfer_scaled.vtu");
  const std::filesystem::path default_output =
      output_path("fem_test_heat_transfer_default.vtu");

  fem::Study study;
  study.module = fem::ModuleId::thermal;
  study.mesh_path = mesh_path;
  study.materials["domain"] = "thermal_conductivity=1.0";
  study.boundary_conditions[bottom] = "fixed";
  study.boundary_conditions[top] = "flux=10";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["tolerance"] = "1e-12";
  study.solver_parameters["output"] = main_output.string();

  fem::HeatTransfer<3> solver;
  check(solver.info().id == "dealii-thermal", "backend id");
  check(solver.info().engine == "dealii", "backend engine");
  check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
  check(solver.info().supports(fem::ModuleId::thermal), "backend supports thermal");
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
  check(solver.output_path() == main_output.string(), "backend reports the VTU path");

  check(std::filesystem::exists(main_output), "VTU file exists");
  check(std::filesystem::file_size(main_output) > 0, "VTU file is not empty");
  check_temperature_profile(main_output, 10.0, "k=1, flux=10");

  // The "k" alias and an explicit unit scale the gradient: T = (q / k) * z.
  {
    fem::Study scaled = study;
    scaled.materials["domain"] = "k=2.0 W/m/K";
    scaled.boundary_conditions[bottom] = "temperature=0";
    scaled.solver_parameters["output"] = scaled_output.string();
    fem::HeatTransfer<3> backend;
    backend.prepare(scaled);
    backend.run();
    check(backend.status() == "solved", "status after the k-alias run");
    check_temperature_profile(scaled_output, 5.0, "k=2, flux=10");
  }

  // Without a domain material the documented default k = 1 W/m/K applies.
  {
    fem::Study defaults = study;
    defaults.materials.clear();
    defaults.materials["steel"] = "young_modulus=210 GPa";
    defaults.solver_parameters["output"] = default_output.string();
    fem::HeatTransfer<3> backend;
    backend.prepare(defaults);
    backend.run();
    check(backend.status() == "solved", "status after the default-material run");
    check_temperature_profile(default_output, 10.0, "default k=1");
  }

  // Unknown boundary names are rejected.
  {
    fem::Study broken = study;
    broken.boundary_conditions["does_not_exist"] = "fixed";
    expect_throw(
        [&] {
          fem::HeatTransfer<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "does_not_exist", "unknown boundary name");
  }

  // Unknown material properties are rejected, with the supported ones listed.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "density=7800";
    expect_throw(
        [&] {
          fem::HeatTransfer<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "thermal_conductivity", "unknown material property");
  }

  // Unsupported boundary condition spellings are rejected.
  {
    fem::Study broken = study;
    broken.boundary_conditions[top] = "traction=100";
    expect_throw(
        [&] {
          fem::HeatTransfer<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "flux", "unsupported boundary condition");
  }

  // A pure Neumann problem has no unique solution.
  {
    fem::Study broken = study;
    broken.boundary_conditions.erase(bottom);
    expect_throw(
        [&] {
          fem::HeatTransfer<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "Dirichlet", "no Dirichlet boundary");
  }

  // A backend cannot run before prepare().
  {
    fem::HeatTransfer<3> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  return failures == 0 ? 0 : 1;
}
