// Verification of the deal.II thermoelectricity backend.
//
// Case 1 - open-circuit thermocouple leg. A bar of one thermoelectric
// material with the cold end grounded and the hot end open: no current can
// flow, so J = 0 and the electric field balances the Seebeck drive,
// grad(V) = -S grad(T), hence V_hot - V_cold = -S (T_hot - T_cold). The
// temperature is linear and the heat flux is the conductive one.
//
// Case 2 - Peltier/Joule leg with fixed temperatures and a driven current. A
// bar with T(0) = T_left, T(L) = T_right and a current density j imposed on
// the right face (J . n = j, the grounded left face carries the return
// current). With constant sigma, k, S and div(J) = 0, J = j is uniform and the
// heat equation k T'' - S j T' + j^2 / sigma = 0 has the closed-form solution
//
//   alpha = S j / k,   beta = j^2 / (sigma k),
//   T(x) = C1 + C2 exp(alpha x) + (beta / alpha) x,
//
// with C1, C2 fixed by the end temperatures, and
// V(x) = -j x / sigma - S (T(x) - T_left). The Peltier term S j T' and the
// Joule term j^2 / sigma are both part of the profile, so the comparison
// exercises the two couplings.
//
// Error cases cover missing material data, zero conductivity, wrong or
// missing boundary conditions and run() before prepare().

#include <fem/io/mesh_reader.h>
#include <fem/solvers/thermoelectricity.h>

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
#include <vector>

namespace {

int failures = 0;

void check(const bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

void check_close(const double value, const double expected, const double tolerance,
                 const std::string &what) {
  const double scale = std::max(std::abs(expected), 1e-300);
  const double error = std::abs(value - expected) / scale;
  std::cout << "  " << what << ": value " << value << ", expected " << expected
            << ", relative error " << error << '\n';
  if (!(error <= tolerance)) {
    std::cerr << "FAIL: " << what << ": " << value << " vs " << expected << " (relative error "
              << error << " > " << tolerance << ")\n";
    ++failures;
  }
}

void check_absolute(const double value, const double expected, const double tolerance,
                    const std::string &what) {
  const double error = std::abs(value - expected);
  std::cout << "  " << what << ": value " << value << ", expected " << expected
            << ", absolute error " << error << '\n';
  if (!(error <= tolerance)) {
    std::cerr << "FAIL: " << what << ": " << value << " vs " << expected << " (absolute error "
              << error << " > " << tolerance << ")\n";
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

/// Full-precision number for study entries.
std::string number(const double value) {
  std::ostringstream stream;
  stream.precision(17);
  stream << value;
  return stream.str();
}

/// One DataArray of a VTU file written by deal.II DataOut in ASCII mode.
struct VtuArray {
  unsigned int components = 1;
  std::vector<double> values;
};

/// Minimal ASCII VTU reader: collects the Points array and every named
/// point-data array written by DataOut.
class VtuFile {
public:
  explicit VtuFile(const std::filesystem::path &path) {
    const std::string text = read_file(path);
    std::size_t position = 0;
    while ((position = text.find("<DataArray", position)) != std::string::npos) {
      const std::size_t header_end = text.find('>', position);
      const std::size_t body_end = text.find("</DataArray>", header_end);
      if (header_end == std::string::npos || body_end == std::string::npos) {
        throw std::runtime_error("malformed VTU DataArray in '" + path.string() + "'");
      }
      const std::string header = text.substr(position, header_end - position);
      const std::string body = text.substr(header_end + 1, body_end - header_end - 1);

      VtuArray array;
      if (const std::size_t found = header.find("NumberOfComponents=\"");
          found != std::string::npos) {
        array.components = static_cast<unsigned int>(
            std::stoul(header.substr(found + 20, header.find('"', found + 20) - found - 20)));
      }
      std::istringstream values(body);
      double value = 0.0;
      while (values >> value) {
        array.values.push_back(value);
      }

      std::string name = "Points";
      if (const std::size_t found = header.find("Name=\""); found != std::string::npos) {
        name = header.substr(found + 6, header.find('"', found + 6) - found - 6);
      }
      arrays_[name] = std::move(array);
      position = body_end + 11;
    }
    if (arrays_.count("Points") == 0) {
      throw std::runtime_error("VTU file '" + path.string() + "' has no Points array");
    }
  }

  const VtuArray &array(const std::string &name) const {
    const auto found = arrays_.find(name);
    if (found == arrays_.end()) {
      throw std::runtime_error("VTU file has no array named '" + name + "'");
    }
    return found->second;
  }

  bool has(const std::string &name) const { return arrays_.count(name) != 0; }

  /// Value of component @p component of array @p name at the point closest to
  /// (@p target_x, @p target_y).
  double value_at(const std::string &name, const double target_x, const double target_y,
                  const unsigned int component) const {
    const VtuArray &points = array("Points");
    const VtuArray &values = array(name);
    std::size_t best = 0;
    double best_distance = std::numeric_limits<double>::max();
    for (std::size_t i = 0; i < points.values.size() / 3; ++i) {
      const double dx = points.values[3 * i] - target_x;
      const double dy = points.values[3 * i + 1] - target_y;
      const double distance = dx * dx + dy * dy;
      if (distance < best_distance) {
        best_distance = distance;
        best = i;
      }
    }
    // The VTU points are written in single precision, so match with a
    // tolerance of the float round-off rather than exact equality.
    if (best_distance > 1e-12) {
      throw std::runtime_error("VTU file has no point at the requested location");
    }
    return values.values[best * values.components + component];
  }

  /// Largest error of component @p component of array @p name over every
  /// point, against @p expected(x, y).
  template <typename Expected>
  double field_error(const std::string &name, const unsigned int component,
                     Expected &&expected) const {
    const VtuArray &points = array("Points");
    const VtuArray &values = array(name);
    double max_error = 0.0;
    for (std::size_t i = 0; i < points.values.size() / 3; ++i) {
      const double value = values.values[i * values.components + component];
      max_error = std::max(max_error, std::abs(value - expected(points.values[3 * i],
                                                                 points.values[3 * i + 1])));
    }
    return max_error;
  }

private:
  std::map<std::string, VtuArray> arrays_;
};

/// A rectangle mesh on disk plus the boundary ids and the material id the
/// solver sees after reading it back.
struct RectangleMesh {
  std::string path;
  std::map<std::string, unsigned int> boundary; // left, right, bottom, top
  unsigned int material = 0;
};

/// Writes [0, length] x [0, height] meshed nx x ny quads in Gmsh MSH 2.2 with
/// one physical surface and physical lines per outer side. Boundary ids and
/// the material id are classified by geometry after reading the file back
/// (GridIn may renumber physical tags).
RectangleMesh write_rectangle_mesh(const std::filesystem::path &path, const double length,
                                   const double height, const unsigned int nx,
                                   const unsigned int ny) {
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n5\n";
  out << "1 10 \"left\"\n1 11 \"right\"\n1 12 \"bottom\"\n1 13 \"top\"\n2 1 \"block\"\n";
  out << "$EndPhysicalNames\n";

  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (nx + 1) + i + 1;
  };
  const auto x = [&](const unsigned int i) { return length * i / nx; };
  const auto y = [&](const unsigned int j) { return height * j / ny; };

  out << "$Nodes\n" << (nx + 1) * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << x(i) << ' ' << y(j) << " 0\n";
    }
  }
  out << "$EndNodes\n";

  out << "$Elements\n" << 2 * ny + 2 * nx + nx * ny << '\n';
  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int j = 0; j < ny; ++j) {
    line(node(0, j), node(0, j + 1), 10);
    line(node(nx, j), node(nx, j + 1), 11);
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, 0), node(i + 1, 0), 12);
    line(node(i, ny), node(i + 1, ny), 13);
  }
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      out << element++ << " 3 2 1 0 " << node(i, j) << ' ' << node(i + 1, j) << ' '
          << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
    }
  }
  out << "$EndElements\n";
  out.close();
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }

  RectangleMesh mesh;
  mesh.path = path.string();
  dealii::Triangulation<2> read_back;
  fem::MeshReader<2> reader(read_back);
  reader.read(mesh.path);
  for (const auto &cell : read_back.active_cell_iterators()) {
    mesh.material = static_cast<unsigned int>(cell->material_id());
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
  if (mesh.boundary.size() != 4) {
    throw std::runtime_error("rectangle mesh classification failed");
  }
  return mesh;
}

std::string boundary_name(const RectangleMesh &mesh, const std::string &side) {
  return "boundary_" + std::to_string(mesh.boundary.at(side));
}

std::string material_name(const RectangleMesh &mesh) {
  return "material_" + std::to_string(mesh.material);
}

} // namespace

int main() {
  const std::filesystem::path temp = std::filesystem::temp_directory_path();

  // ---- Case 1: open-circuit thermocouple leg (Seebeck) --------------------
  {
    std::cout << "open-circuit thermocouple leg (Seebeck):\n";
    const double length = 2.0; // m
    const double height = 0.2;
    const double sigma = 1e5;  // S/m
    const double k = 2.0;      // W/m/K
    const double S = 2e-4;     // V/K
    const double T_cold = 300.0;
    const double T_hot = 400.0;

    const RectangleMesh mesh =
        write_rectangle_mesh(temp / "fem_test_thermoelectric_seebeck.msh", length, height, 16, 2);
    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = mesh.path;
    study.materials[material_name(mesh)] =
        "sigma=" + number(sigma) + ";k=" + number(k) + ";S=" + number(S);
    study.boundary_conditions[boundary_name(mesh, "left")] =
        "grounded|temperature=" + number(T_cold);
    study.boundary_conditions[boundary_name(mesh, "right")] = "temperature=" + number(T_hot);
    study.solver_parameters["degree"] = "1";
    study.solver_parameters["output"] = (temp / "fem_test_thermoelectric_seebeck.vtu").string();

    fem::Thermoelectricity<2> solver;
    check(solver.info().id == "dealii-thermoelectricity", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().supports(fem::ModuleId::multiphysics), "backend supports multiphysics");
    check(solver.status() == "idle", "initial status is idle");
    solver.prepare(study);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after run");

    // Open circuit: J = 0, so grad(V) = -S grad(T) and the voltage difference
    // between the ends is S times the temperature difference (sign: the
    // potential drops towards the hot end for a positive Seebeck
    // coefficient).
    const VtuFile vtu(temp / "fem_test_thermoelectric_seebeck.vtu");
    const double v_left = vtu.value_at("potential", 0.0, height / 2.0, 0);
    const double v_right = vtu.value_at("potential", length, height / 2.0, 0);
    check_absolute(v_left, 0.0, 1e-12, "grounded potential");
    check_close(v_right - v_left, -S * (T_hot - T_cold), 1e-6,
                "Seebeck voltage V_hot - V_cold = -S (T_hot - T_cold)");
    check_close(std::abs(v_right - v_left), S * (T_hot - T_cold), 1e-6,
                "Seebeck voltage magnitude equals S Delta T");

    const double temperature_error = vtu.field_error(
        "temperature", 0,
        [&](const double x, const double) { return T_cold + (T_hot - T_cold) * x / length; });
    std::cout << "  temperature profile: max error " << temperature_error << " K\n";
    check(temperature_error < 1e-6, "open circuit keeps the linear temperature profile");

    const double current_error = vtu.field_error(
        "current_density", 0, [](const double, const double) { return 0.0; });
    std::cout << "  current density: max |J| " << current_error << " A/m^2\n";
    check(current_error < 1e-6, "open circuit carries no current");

    const double gradient = (T_hot - T_cold) / length;
    const double flux_error =
        vtu.field_error("heat_flux", 0, [&](const double, const double) { return -k * gradient; });
    std::cout << "  heat flux: max error " << flux_error << " W/m^2\n";
    check(flux_error < 1e-6, "open-circuit heat flux is the conductive one");

    check(std::abs(solver.electrode_current().at(boundary_name(mesh, "left"))) < 1e-6,
          "grounded electrode carries no current in open circuit");
    const auto range = solver.potential_range();
    check_close(range.first, -S * (T_hot - T_cold), 1e-6, "minimum potential");
    check_absolute(range.second, 0.0, 1e-12, "maximum potential");
    const auto temperatures = solver.temperature_range();
    check_absolute(temperatures.first, T_cold, 1e-9, "minimum temperature");
    check_absolute(temperatures.second, T_hot, 1e-9, "maximum temperature");
    check(solver.iterations() >= 1, "at least one Picard iteration");
    check(solver.final_residual() < 1e-9, "open circuit converges");
  }

  // ---- Case 2: Peltier/Joule leg with fixed temperatures ------------------
  {
    std::cout << "Peltier/Joule leg with fixed temperatures:\n";
    const double length = 1.0; // m
    const double height = 0.1;
    const double sigma = 1e5;  // S/m
    const double k = 1.5;      // W/m/K
    const double S = 2e-4;     // V/K
    const double j = 1e4;      // A/m^2, leaves through the right face
    const double T_left = 350.0;
    const double T_right = 300.0;

    const RectangleMesh mesh =
        write_rectangle_mesh(temp / "fem_test_thermoelectric_peltier.msh", length, height, 40, 2);
    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = mesh.path;
    study.materials[material_name(mesh)] =
        "sigma=" + number(sigma) + ";k=" + number(k) + ";S=" + number(S);
    study.boundary_conditions[boundary_name(mesh, "left")] =
        "grounded|temperature=" + number(T_left);
    study.boundary_conditions[boundary_name(mesh, "right")] =
        "current=" + number(j) + "|temperature=" + number(T_right);
    study.solver_parameters["degree"] = "2";
    study.solver_parameters["output"] = (temp / "fem_test_thermoelectric_peltier.vtu").string();

    fem::Thermoelectricity<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "Peltier leg solves");
    std::cout << "  Picard iterations " << solver.iterations() << ", residual "
              << solver.final_residual() << '\n';
    check(solver.iterations() >= 2, "the coupled leg needs more than one iteration");
    check(solver.final_residual() < 1e-9, "Peltier leg converges");

    // Closed form of k T'' - S j T' + j^2 / sigma = 0 with T(0) = T_left and
    // T(L) = T_right.
    const double alpha = S * j / k;
    const double beta = j * j / (sigma * k);
    const double C2 =
        ((T_right - T_left) - beta / alpha * length) / (std::exp(alpha * length) - 1.0);
    const double C1 = T_left - C2;
    const auto exact_temperature = [&](const double x) {
      return C1 + C2 * std::exp(alpha * x) + beta / alpha * x;
    };
    const auto exact_potential = [&](const double x) {
      return -j * x / sigma - S * (exact_temperature(x) - T_left);
    };
    const auto exact_flux = [&](const double x) {
      const double gradient = C2 * alpha * std::exp(alpha * x) + beta / alpha;
      return -k * gradient + S * exact_temperature(x) * j;
    };

    const VtuFile vtu(temp / "fem_test_thermoelectric_peltier.vtu");
    const double temperature_error = vtu.field_error(
        "temperature", 0, [&](const double x, const double) { return exact_temperature(x); });
    std::cout << "  temperature profile: max error " << temperature_error << " K\n";
    check(temperature_error < 0.05, "Peltier/Joule temperature matches the closed form");

    const double potential_error = vtu.field_error(
        "potential", 0, [&](const double x, const double) { return exact_potential(x); });
    std::cout << "  potential profile: max error " << potential_error << " V\n";
    check(potential_error < 1e-4, "potential matches the closed form");

    const double current_error = vtu.field_error(
        "current_density", 0, [&](const double, const double) { return j; });
    std::cout << "  current density: max error " << current_error << " A/m^2\n";
    check(current_error < 1e-2 * j, "current density is uniform");

    const double joule_error = vtu.field_error(
        "joule_heating", 0, [&](const double, const double) { return j * j / sigma; });
    std::cout << "  Joule heating: max error " << joule_error << " W/m^3\n";
    check(joule_error < 1e-2 * j * j / sigma, "Joule heating is uniform");

    const double flux_error = vtu.field_error(
        "heat_flux", 0, [&](const double x, const double) { return exact_flux(x); });
    std::cout << "  heat flux: max error " << flux_error << " W/m^2\n";
    check(flux_error < 1.0, "heat flux matches the closed form");

    // The right face is Neumann; the grounded left face carries the return
    // current, -j times the face length (unit depth).
    const auto &currents = solver.electrode_current();
    check(currents.size() == 1, "one electrode reports its current");
    check_close(currents.at(boundary_name(mesh, "left")), -j * height, 1e-6,
                "grounded electrode carries the return current");
  }

  // ---- Error cases --------------------------------------------------------
  {
    const RectangleMesh mesh =
        write_rectangle_mesh(temp / "fem_test_thermoelectric_errors.msh", 2.0, 0.5, 4, 2);
    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = mesh.path;
    study.materials[material_name(mesh)] = "sigma=1e5;k=2;S=2e-4";
    study.boundary_conditions[boundary_name(mesh, "left")] = "grounded|temperature=300";
    study.boundary_conditions[boundary_name(mesh, "right")] = "temperature=400";
    study.solver_parameters["output"] = (temp / "fem_test_thermoelectric_errors.vtu").string();

    // Missing Seebeck coefficient.
    {
      fem::Study broken = study;
      broken.materials[material_name(mesh)] = "sigma=1e5;k=2";
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "Seebeck", "missing Seebeck coefficient");
    }
    // Zero electrical conductivity.
    {
      fem::Study broken = study;
      broken.materials[material_name(mesh)] = "sigma=0;k=2;S=2e-4";
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "positive electrical conductivity", "zero conductivity");
    }
    // Non-positive thermal conductivity.
    {
      fem::Study broken = study;
      broken.materials[material_name(mesh)] = "sigma=1e5;k=-2;S=2e-4";
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "positive thermal conductivity", "negative thermal conductivity");
    }
    // Unknown material property.
    {
      fem::Study broken = study;
      broken.materials[material_name(mesh)] = "sigma=1e5;k=2;S=2e-4;rho=1";
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "unknown property", "unknown material property");
    }
    // No electrical Dirichlet condition: the potential is undetermined.
    {
      fem::Study broken = study;
      broken.boundary_conditions[boundary_name(mesh, "left")] = "temperature=300";
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "electrical Dirichlet", "missing electrical condition");
    }
    // No temperature boundary condition.
    {
      fem::Study broken = study;
      broken.boundary_conditions.erase(boundary_name(mesh, "right"));
      broken.boundary_conditions[boundary_name(mesh, "left")] = "grounded";
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "temperature boundary condition", "missing temperature condition");
    }
    // Unsupported condition.
    {
      fem::Study broken = study;
      broken.boundary_conditions[boundary_name(mesh, "left")] = "clamped";
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "unsupported condition", "unsupported condition");
    }
    // Unknown boundary name.
    {
      fem::Study broken = study;
      broken.boundary_conditions["does_not_exist"] = "grounded";
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "does_not_exist", "unknown boundary name");
    }
    // Two thermal conditions on one boundary.
    {
      fem::Study broken = study;
      broken.boundary_conditions[boundary_name(mesh, "left")] = "grounded|fixed|temperature=300";
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "more than one thermal", "duplicate thermal condition");
    }
    // Two electrical conditions on one boundary.
    {
      fem::Study broken = study;
      broken.boundary_conditions[boundary_name(mesh, "left")] = "grounded|voltage=1";
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "more than one electrical", "duplicate electrical condition");
    }
    // Wrong module for the backend.
    {
      fem::Study broken = study;
      broken.module = fem::ModuleId::thermal;
      expect_throw(
          [&] {
            fem::Thermoelectricity<2> backend;
            backend.prepare(broken);
          },
          "does not support module", "wrong module");
    }
    // A backend cannot run before prepare().
    {
      fem::Thermoelectricity<2> backend;
      expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
    }
  }

  return failures == 0 ? 0 : 1;
}
