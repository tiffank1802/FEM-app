// Verification of the deal.II piezoelectricity backend.
//
// Case 1 - bimorph cantilever under an applied voltage. Two piezoelectric
// layers of thickness h each (total 2h), oppositely poled (e31 of opposite
// sign), length L, clamped at x = 0, electrodes on the top (V) and bottom (0)
// faces. The electric field is E_y = -V / (2h) and each layer has the free
// strain eps_i = e31_i E_y / E_eff (E_eff = E / (1 - nu^2), plane strain). The
// bilayer (Timoshenko bimetal) curvature follows from axial force and moment
// equilibrium of the composite section; with eps(y) = eps0 + kappa y and y up,
// the deflection satisfies w'' = -kappa, so the tip is -kappa L^2/2
// (Euler-Bernoulli). The finite element tip deflection must match it within a
// few percent (shear and clamped-end effects are of order (2h/L)^2); the test
// also checks that the finer mesh is closer to the reference and that the
// electric enthalpy of the voltage-driven solve equals -1/2 V Q.
//
// Case 2 - piezoelectric block under uniaxial pressure with open electrodes.
// Bottom face grounded and roller (u_y = 0), left face symmetry (u_x = 0),
// right face pressure P, top face free and electrically insulating. The exact
// solution is the homogeneous state sigma_xx = -P, sigma_yy = 0, D_y = 0:
//
//   a = E / (1 - nu^2)                       (plane-strain uniaxial modulus)
//   eps_xx = -P / (a + e31^2 / kappa)
//   E_y = -e31 eps_xx / kappa,    V = -E_y H,
//
// which a Q1 mesh represents exactly; the test compares the generated voltage
// and field, checks that the grounded electrode carries no net charge while
// the top is open, and verifies Maxwell reciprocity: the charge Q a
// short-circuited electrode collects under pressure equals the work of the
// pressure resultant f on the displacement u produced by the voltage,
// Q V = f . u.
//
// Error cases cover missing material data, wrong or missing boundary
// conditions and run() before prepare().

#include <fem/io/mesh_reader.h>
#include <fem/solvers/piezoelectricity.h>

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

/// Full-precision number for study entries (std::to_string keeps six
/// decimals, which turns 1.5e-11 into 0).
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
  /// @p target.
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
    if (best_distance > 1e-16) {
      throw std::runtime_error("VTU file has no point at the requested location");
    }
    return values.values[best * values.components + component];
  }

private:
  std::map<std::string, VtuArray> arrays_;
};

/// A stacked-block mesh on disk plus the boundary ids and material ids the
/// solver sees after reading it back.
struct StackedMesh {
  std::string path;
  std::map<std::string, unsigned int> boundary; // left, right, bottom, top
  std::vector<unsigned int> material;           // per block, bottom to top
};

/// Writes @p blocks stacked along y (block 0 at the bottom), each block
/// [0, length] x [y0, y1] meshed nx x ny_block quads, in Gmsh MSH 2.2 with a
/// physical surface per block and physical lines per outer side. Boundary ids
/// and material ids are classified by geometry after reading the file back
/// (GridIn may renumber physical tags).
StackedMesh write_stacked_mesh(const std::filesystem::path &path, const double length,
                               const std::vector<double> &block_heights, const unsigned int nx,
                               const std::vector<unsigned int> &ny_blocks) {
  if (block_heights.size() != ny_blocks.size()) {
    throw std::runtime_error("stacked mesh needs one row count per block");
  }
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);

  std::vector<double> row_y{0.0};
  for (std::size_t block = 0; block < block_heights.size(); ++block) {
    for (unsigned int j = 0; j < ny_blocks[block]; ++j) {
      row_y.push_back(row_y.back() + block_heights[block] / ny_blocks[block]);
    }
  }
  const unsigned int n_rows = static_cast<unsigned int>(row_y.size()) - 1;
  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (nx + 1) + i + 1;
  };
  const auto x = [&](const unsigned int i) { return length * i / nx; };

  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n" << 4 + block_heights.size() << '\n';
  out << "1 10 \"left\"\n1 11 \"right\"\n1 12 \"bottom\"\n1 13 \"top\"\n";
  for (std::size_t block = 0; block < block_heights.size(); ++block) {
    out << "2 " << block + 1 << " \"block_" << block << "\"\n";
  }
  out << "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (n_rows + 1) << '\n';
  for (unsigned int j = 0; j <= n_rows; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << x(i) << ' ' << row_y[j] << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int n_quads = nx * n_rows;
  const unsigned int n_lines = 2 * n_rows + 2 * nx;
  out << "$Elements\n" << n_lines + n_quads << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int j = 0; j < n_rows; ++j) {
    line(node(0, j), node(0, j + 1), 10);
    line(node(nx, j), node(nx, j + 1), 11);
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, 0), node(i + 1, 0), 12);
    line(node(i, n_rows), node(i + 1, n_rows), 13);
  }
  unsigned int block = 0;
  unsigned int row_in_block = 0;
  for (unsigned int j = 0; j < n_rows; ++j) {
    while (row_in_block == ny_blocks[block]) {
      ++block;
      row_in_block = 0;
    }
    for (unsigned int i = 0; i < nx; ++i) {
      out << element++ << " 3 2 " << block + 1 << " 0 " << node(i, j) << ' ' << node(i + 1, j)
          << ' ' << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
    }
    ++row_in_block;
  }
  out << "$EndElements\n";
  out.close();
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }

  StackedMesh mesh;
  mesh.path = path.string();
  dealii::Triangulation<2> read_back;
  fem::MeshReader<2> reader(read_back);
  reader.read(mesh.path);
  const double height = row_y.back();
  std::set<unsigned int> material_ids;
  for (const auto &cell : read_back.active_cell_iterators()) {
    material_ids.insert(static_cast<unsigned int>(cell->material_id()));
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
  // Material ids by the height of the cell centre: blocks are stacked in
  // increasing y, so sorting the ids by the lowest cell centre recovers the
  // block order.
  std::map<unsigned int, double> lowest_y;
  for (const auto &cell : read_back.active_cell_iterators()) {
    const unsigned int id = static_cast<unsigned int>(cell->material_id());
    const double y = cell->center()[1];
    if (lowest_y.count(id) == 0 || y < lowest_y[id]) {
      lowest_y[id] = y;
    }
  }
  std::vector<std::pair<double, unsigned int>> ordered;
  for (const auto &[id, y] : lowest_y) {
    ordered.emplace_back(y, id);
  }
  std::sort(ordered.begin(), ordered.end());
  for (const auto &[y, id] : ordered) {
    mesh.material.push_back(id);
  }
  if (mesh.boundary.size() != 4 || mesh.material.size() != block_heights.size()) {
    throw std::runtime_error("stacked mesh classification failed");
  }
  return mesh;
}

std::string boundary_name(const StackedMesh &mesh, const std::string &side) {
  return "boundary_" + std::to_string(mesh.boundary.at(side));
}

std::string material_name(const StackedMesh &mesh, const std::size_t block) {
  return "material_" + std::to_string(mesh.material.at(block));
}

/// Curvature of a bilayer under an eigenstrain mismatch.
///
/// Layer 1 (thickness h1, modulus E1, eigenstrain eps1) sits on layer 2
/// (h2, E2, eps2); the interface is the origin. Plane sections remain plane,
/// eps(y) = eps0 + kappa y, and the axial force and moment vanish. Returns
/// kappa.
double bilayer_curvature(const double h1, const double E1, const double eps1, const double h2,
                         const double E2, const double eps2) {
  const auto area = [](const double h, const double E) { return E * h; };
  const auto centroid = [](const double h, const double y0) { return y0 + h / 2.0; };
  const auto second_moment = [](const double h, const double E, const double yc) {
    return E * (h * h * h / 12.0 + h * yc * yc);
  };
  const double y1 = centroid(h1, 0.0);
  const double y2 = centroid(h2, -h2);
  const double A1 = area(h1, E1), A2 = area(h2, E2);
  const double S1 = A1 * y1, S2 = A2 * y2;
  const double I1 = second_moment(h1, E1, y1), I2 = second_moment(h2, E2, y2);

  // [A1+A2  S1+S2] [eps0]   [E1 h1 eps1 + E2 h2 eps2]
  // [S1+S2  I1+I2] [kappa] = [E1 h1 y1 eps1 + E2 h2 y2 eps2]
  const double a11 = A1 + A2, a12 = S1 + S2, a22 = I1 + I2;
  const double b1 = E1 * h1 * eps1 + E2 * h2 * eps2;
  const double b2 = E1 * h1 * y1 * eps1 + E2 * h2 * y2 * eps2;
  const double determinant = a11 * a22 - a12 * a12;
  return (a11 * b2 - a12 * b1) / determinant;
}

} // namespace

int main() {
  const std::filesystem::path temp = std::filesystem::temp_directory_path();

  // ---- Case 2: block under uniaxial pressure, open electrodes ------------
  {
    std::cout << "piezoelectric block under uniaxial pressure:\n";
    const double length = 2.0, height = 1.0; // mm
    const double youngs = 60000.0;           // MPa
    const double poisson = 0.3;
    const double e31 = 1.7e-5;           // C/mm^2
    const double permittivity = 1.5e-11; // C/(V mm)
    const double pressure = 100.0;       // MPa

    const StackedMesh mesh =
        write_stacked_mesh(temp / "fem_test_piezo_block.msh", length, {height}, 8, {4});
    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = mesh.path;
    study.materials[material_name(mesh, 0)] = "E=" + number(youngs) + ";nu=" + number(poisson) +
                                              ";e31=" + number(e31) +
                                              ";permittivity=" + number(permittivity);
    study.boundary_conditions[boundary_name(mesh, "left")] = "fixed-x";
    study.boundary_conditions[boundary_name(mesh, "bottom")] = "fixed-y|grounded";
    study.boundary_conditions[boundary_name(mesh, "right")] = "traction=" + number(-pressure);
    study.solver_parameters["degree"] = "1";
    study.solver_parameters["output"] = (temp / "fem_test_piezo_block.vtu").string();

    fem::Piezoelectricity<2> solver;
    check(solver.info().id == "dealii-piezoelectricity", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().supports(fem::ModuleId::multiphysics), "backend supports multiphysics");
    check(solver.status() == "idle", "initial status is idle");
    solver.prepare(study);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after run");

    // Exact homogeneous solution of the coupled 1d problem (plane strain,
    // poling y): sigma_yy = 0 has no piezoelectric term because the coupling
    // stress lives only in the plane perpendicular to the poling axis, and
    // D_y = e31 eps_xx + kappa E_y = 0 on open electrodes. Hence
    //   a = E / (1 - nu^2)   (plane-strain uniaxial modulus)
    //   eps_xx = -P / (a + e31^2 / kappa)
    //   E_y = -e31 eps_xx / kappa,   V = -E_y H.
    const double a = youngs / (1.0 - poisson * poisson);
    const double strain_xx = -pressure / (a + e31 * e31 / permittivity);
    const double field_y = -e31 * strain_xx / permittivity;
    const double expected_voltage = -field_y * height;

    const VtuFile vtu(temp / "fem_test_piezo_block.vtu");
    const double top_potential = vtu.value_at("potential", length / 2.0, height, 0);
    const double bottom_potential = vtu.value_at("potential", length / 2.0, 0.0, 0);
    check_absolute(bottom_potential, 0.0, 1e-10, "grounded bottom potential");
    check_close(top_potential - bottom_potential, expected_voltage, 1e-6, "generated voltage");
    const auto range = solver.potential_range();
    check_close(range.first, std::min(0.0, expected_voltage), 1e-8, "minimum potential");
    check_close(range.second, std::max(0.0, expected_voltage), 1e-8, "maximum potential");

    const auto &charges = solver.electrode_charge();
    check(charges.size() == 1, "one electrode reports its charge");
    // The top electrode is open, so no net charge can reach the grounded one.
    // Scale: the charge a short-circuited electrode would collect.
    const double short_circuit_charge = std::abs(e31 * strain_xx) * length;
    check_absolute(charges.at(boundary_name(mesh, "bottom")), 0.0, 1e-6 * short_circuit_charge,
                   "open circuit leaves the ground charge-free");

    check(vtu.has("displacement"), "VTU has the displacement field");
    check(vtu.has("potential"), "VTU has the potential field");
    check(vtu.has("stress_xx") && vtu.has("stress_yy") && vtu.has("stress_xy"),
          "VTU has the stress components");
    check(vtu.has("electric_field"), "VTU has the electric field");
    // sigma_xx = -P in the loaded direction.
    check_close(vtu.value_at("stress_xx", length / 2.0, height / 2.0, 0), -pressure, 1e-8,
                "axial stress");
    check_close(vtu.value_at("electric_field", length / 2.0, height / 2.0, 1), field_y, 1e-6,
                "electric field");

    // Maxwell reciprocity on the exact block: the charge a short-circuited
    // electrode collects under pressure equals the work of the pressure on the
    // displacement produced by the voltage.
    {
      fem::Study voltage_study = study;
      voltage_study.boundary_conditions.erase(boundary_name(mesh, "right"));
      voltage_study.boundary_conditions[boundary_name(mesh, "top")] = "voltage=" + number(100.0);
      voltage_study.solver_parameters["output"] =
          (temp / "fem_test_piezo_block_voltage.vtu").string();
      fem::Piezoelectricity<2> voltage_solver;
      voltage_solver.prepare(voltage_study);
      voltage_solver.run();
      const VtuFile voltage_vtu(temp / "fem_test_piezo_block_voltage.vtu");
      const double axial = voltage_vtu.value_at("displacement", length, height / 2.0, 0);

      fem::Study short_circuit = study;
      short_circuit.boundary_conditions[boundary_name(mesh, "top")] = "grounded";
      short_circuit.solver_parameters["output"] =
          (temp / "fem_test_piezo_block_short.vtu").string();
      fem::Piezoelectricity<2> short_solver;
      short_solver.prepare(short_circuit);
      short_solver.run();
      const double generated_charge =
          short_solver.electrode_charge().at(boundary_name(mesh, "top"));

      std::cout << "  reciprocity: Q V = " << generated_charge * 100.0
                << ", -P H u = " << -pressure * height * axial << '\n';
      // Q V = f . u with f the traction resultant (-P H along x).
      check_close(generated_charge * 100.0, -pressure * height * axial, 1e-6,
                  "Maxwell reciprocity Q V = f u");
    }
  }

  // ---- Case 1: bimorph cantilever under voltage --------------------------
  const double length = 10.0;    // mm
  const double layer = 0.5;      // mm per layer
  const double youngs = 60000.0; // MPa
  const double poisson = 0.3;
  const double e31 = 1.7e-5;                                          // C/mm^2
  const double permittivity = 1.5e-11;                                // C/(V mm)
  const double voltage = 100.0;                                       // V
  const double effective_youngs = youngs / (1.0 - poisson * poisson); // plane strain
  const double field_y = -voltage / (2.0 * layer);

  // Top layer e31 = +e, bottom layer e31 = -e (oppositely poled bimorph).
  const double eigen_top = e31 * field_y / effective_youngs;
  const double eigen_bottom = -e31 * field_y / effective_youngs;
  const double curvature =
      bilayer_curvature(layer, effective_youngs, eigen_top, layer, effective_youngs, eigen_bottom);
  // With eps(y) = eps0 + kappa y (y up), the transverse deflection satisfies
  // w'' = -kappa, so the cantilever tip is w(L) = -kappa L^2 / 2.
  const double expected_tip = -curvature * length * length / 2.0;
  std::cout << "bimorph: analytic curvature " << curvature << " 1/mm, tip " << expected_tip
            << " mm\n";

  double previous_error = std::numeric_limits<double>::max();
  for (const auto &[nx, ny] :
       std::vector<std::pair<unsigned int, unsigned int>>{{20, 2}, {40, 4}}) {
    const StackedMesh mesh =
        write_stacked_mesh(temp / ("fem_test_piezo_bimorph_" + std::to_string(nx) + ".msh"), length,
                           {layer, layer}, nx, {ny, ny});
    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = mesh.path;
    const std::string common =
        ";nu=" + number(poisson) + ";permittivity=" + number(permittivity) + ";poling=y";
    study.materials[material_name(mesh, 0)] =
        "E=" + number(youngs) + ";e31=" + number(-e31) + common;
    study.materials[material_name(mesh, 1)] =
        "E=" + number(youngs) + ";e31=" + number(e31) + common;
    study.boundary_conditions[boundary_name(mesh, "left")] = "fixed";
    study.boundary_conditions[boundary_name(mesh, "bottom")] = "grounded";
    study.boundary_conditions[boundary_name(mesh, "top")] = "voltage=" + number(voltage);
    study.solver_parameters["degree"] = "2";
    const std::string output =
        (temp / ("fem_test_piezo_bimorph_" + std::to_string(nx) + ".vtu")).string();
    study.solver_parameters["output"] = output;

    fem::Piezoelectricity<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "bimorph solves");

    const VtuFile vtu(output);
    const double tip = vtu.value_at("displacement", length, layer, 1);
    const double error = std::abs(tip - expected_tip) / std::abs(expected_tip);
    std::cout << "  mesh " << nx << "x" << 2 * ny << ": tip " << tip << ", relative error " << error
              << '\n';
    // Beam theory neglects shear and the clamped-end boundary layer, so a few
    // percent are expected for 2h/L = 0.1; refinement must reduce the error.
    check(error < 0.03, "bimorph tip deflection within 3% of the bilayer formula");
    check(error < previous_error, "mesh refinement reduces the bimorph error");
    previous_error = error;

    const auto &charges = solver.electrode_charge();
    const double top_charge = charges.at(boundary_name(mesh, "top"));
    std::cout << "  top electrode charge " << top_charge << " C, enthalpy "
              << solver.electric_enthalpy() << " N mm\n";
    check_close(solver.electric_enthalpy(), -0.5 * voltage * top_charge, 1e-6,
                "enthalpy equals -1/2 V Q");
  }

  // ---- Error cases --------------------------------------------------------
  {
    const StackedMesh mesh =
        write_stacked_mesh(temp / "fem_test_piezo_errors.msh", 2.0, {1.0}, 4, {2});
    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = mesh.path;
    study.materials[material_name(mesh, 0)] = "E=60000;nu=0.3;e31=5e-6;permittivity=1.5e-11";
    study.boundary_conditions[boundary_name(mesh, "left")] = "fixed";
    study.boundary_conditions[boundary_name(mesh, "bottom")] = "grounded";
    study.solver_parameters["output"] = (temp / "fem_test_piezo_errors.vtu").string();

    // Missing piezoelectric coupling.
    {
      fem::Study broken = study;
      broken.materials[material_name(mesh, 0)] = "E=60000;nu=0.3;permittivity=1.5e-11";
      expect_throw(
          [&] {
            fem::Piezoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "e31", "missing e31");
    }
    // Missing permittivity.
    {
      fem::Study broken = study;
      broken.materials[material_name(mesh, 0)] = "E=60000;nu=0.3;e31=5e-6";
      expect_throw(
          [&] {
            fem::Piezoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "permittivity", "missing permittivity");
    }
    // Non-positive permittivity.
    {
      fem::Study broken = study;
      broken.materials[material_name(mesh, 0)] = "e31=5e-6;permittivity=0";
      expect_throw(
          [&] {
            fem::Piezoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "positive permittivity", "zero permittivity");
    }
    // No electrical boundary condition: the potential is not determined.
    {
      fem::Study broken = study;
      broken.boundary_conditions.erase(boundary_name(mesh, "bottom"));
      expect_throw(
          [&] {
            fem::Piezoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "electrical boundary condition", "missing electrical condition");
    }
    // Unknown boundary name.
    {
      fem::Study broken = study;
      broken.boundary_conditions["does_not_exist"] = "grounded";
      expect_throw(
          [&] {
            fem::Piezoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "does_not_exist", "unknown boundary name");
    }
    // A z component does not exist on a 2d mesh.
    {
      fem::Study broken = study;
      broken.boundary_conditions[boundary_name(mesh, "left")] = "fixed-z";
      expect_throw(
          [&] {
            fem::Piezoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "2d", "fixed-z on a 2d mesh");
    }
    // A poling direction outside the mesh dimension.
    {
      fem::Study broken = study;
      broken.materials[material_name(mesh, 0)] = "e31=5e-6;permittivity=1.5e-11;poling=z";
      expect_throw(
          [&] {
            fem::Piezoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "2d", "poling=z on a 2d mesh");
    }
    // Two electrical conditions on one boundary.
    {
      fem::Study broken = study;
      broken.boundary_conditions[boundary_name(mesh, "bottom")] = "grounded|voltage=10";
      expect_throw(
          [&] {
            fem::Piezoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "more than one electrical", "duplicate electrical condition");
    }
    // Unsupported condition.
    {
      fem::Study broken = study;
      broken.boundary_conditions[boundary_name(mesh, "left")] = "clamped";
      expect_throw(
          [&] {
            fem::Piezoelectricity<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "unsupported condition", "unsupported condition");
    }
    // Wrong module for the backend.
    {
      fem::Study broken = study;
      broken.module = fem::ModuleId::static_structural;
      expect_throw(
          [&] {
            fem::Piezoelectricity<2> backend;
            backend.prepare(broken);
          },
          "does not support module", "wrong module");
    }
    // A backend cannot run before prepare().
    {
      fem::Piezoelectricity<2> backend;
      expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
    }
  }

  return failures == 0 ? 0 : 1;
}
