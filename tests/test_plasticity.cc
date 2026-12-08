#include <fem/solvers/plasticity.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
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

/// Cross-section average of the point fields on the plane x = @p x.
struct PlaneAverage {
  double ux = 0.0;
  double von_mises = 0.0;
  double alpha = 0.0;
};

PlaneAverage plane_average(const std::vector<double> &points,
                           const std::vector<double> &displacement,
                           const std::vector<double> &von_mises, const std::vector<double> &alpha,
                           const double x) {
  PlaneAverage average;
  unsigned int count = 0;
  for (std::size_t point = 0; point < points.size() / 3; ++point) {
    if (std::abs(points[3 * point] - x) > 1.0e-9) {
      continue;
    }
    average.ux += displacement[3 * point];
    average.von_mises += von_mises[point];
    average.alpha += alpha[point];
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

double analytic_strain(const double stress, const double youngs_modulus, const double yield_stress,
                       const double hardening) {
  if (stress <= yield_stress) {
    return stress / youngs_modulus;
  }
  return stress / youngs_modulus + (stress - yield_stress) / hardening;
}

} // namespace

int main() {
  const std::filesystem::path temp_dir = std::filesystem::temp_directory_path();

  // Slender bar, quarter model: 40 x 2 x 2 hexahedra (1 mm cells) of a bar with
  // a 4 x 4 mm cross-section and 40 mm length. Symmetry planes at y = 0 and
  // z = 0, free surfaces at y = 2 and z = 2.
  const std::filesystem::path bar_mesh = temp_dir / "fem_test_plasticity_bar.msh";
  {
    std::ofstream out(bar_mesh);
    out << bar_mesh_text(40, 2, 2, 40.0, 2.0, 2.0);
    check(static_cast<bool>(out), "bar mesh written");
  }

  const double youngs_modulus = 210000.0;
  const double yield_stress = 200.0;
  const double hardening = 2000.0;

  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = bar_mesh.string();
  study.materials["domain"] = "E=210000;nu=0.3;yield_stress=200;hardening=2000";
  study.boundary_conditions["boundary_1"] = "fixed-x"; // x = 0
  study.boundary_conditions["boundary_3"] = "fixed-y"; // y = 0, symmetry
  study.boundary_conditions["boundary_4"] = "fixed-z"; // z = 0, symmetry
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["load_steps"] = "6";
  study.solver_parameters["output"] = (temp_dir / "fem_test_plasticity.vtu").string();

  const double gauge_begin = 16.0;
  const double gauge_end = 24.0;

  // Below yield: purely elastic, no plastic strain.
  {
    fem::Study elastic = study;
    elastic.boundary_conditions["boundary_2"] = "traction=100";
    elastic.solver_parameters["output"] = (temp_dir / "fem_test_plasticity_elastic.vtu").string();

    fem::Plasticity<3> solver;
    check(solver.info().id == "dealii-plasticity", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(solver.info().supports(fem::ModuleId::static_structural),
          "backend supports static_structural");
    check(solver.status() == "idle", "initial status is idle");

    solver.prepare(elastic);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after elastic run");
    check(solver.newton_iterations() > 0, "elastic run took Newton iterations");
    check(solver.max_equivalent_plastic_strain() == 0.0, "no plastic strain below yield");

    const std::string vtu = read_file(elastic.solver_parameters.at("output"));
    check(!vtu.empty(), "elastic VTU file is not empty");
    check(vtu.find("displacement") != std::string::npos, "VTU has the displacement field");
    check(vtu.find("von_mises") != std::string::npos, "VTU has the von Mises field");
    check(vtu.find("equivalent_plastic_strain") != std::string::npos,
          "VTU has the equivalent plastic strain field");

    const auto points = points_array(vtu);
    const auto displacement = data_array(vtu, "displacement");
    const auto von_mises = data_array(vtu, "von_mises");
    const auto alpha = data_array(vtu, "equivalent_plastic_strain");
    check(!points.empty() && !displacement.empty(), "elastic VTU has point data");
    const PlaneAverage begin = plane_average(points, displacement, von_mises, alpha, gauge_begin);
    const PlaneAverage end = plane_average(points, displacement, von_mises, alpha, gauge_end);
    const double numerical_strain = (end.ux - begin.ux) / (gauge_end - gauge_begin);
    const double expected = analytic_strain(100.0, youngs_modulus, yield_stress, hardening);
    check(std::abs(numerical_strain - expected) <= 0.01 * expected,
          "elastic gauge strain matches sigma/E");
    check(std::abs(end.von_mises - 100.0) <= 0.02 * 100.0,
          "elastic von Mises stress matches the applied traction");
    check(end.alpha == 0.0, "VTU plastic strain is zero below yield");
  }

  // Beyond yield: compare the gauge response with the 1d elastoplastic curve
  // sigma = yield + H * eps_p (total strain sigma/E + eps_p).
  {
    fem::Study plastic = study;
    plastic.boundary_conditions["boundary_2"] = "traction=300";

    fem::Plasticity<3> solver;
    solver.prepare(plastic);
    solver.run();
    check(solver.status() == "solved", "status after plastic run");

    const double applied_stress = 300.0;
    const double expected_alpha = (applied_stress - yield_stress) / hardening;
    const double expected_strain =
        analytic_strain(applied_stress, youngs_modulus, yield_stress, hardening);

    check(solver.max_equivalent_plastic_strain() > 0.0,
          "equivalent plastic strain is non-zero after yield");
    check(std::abs(solver.max_equivalent_plastic_strain() - expected_alpha) <=
              0.05 * expected_alpha,
          "max equivalent plastic strain matches (sigma - yield)/H");

    const std::string vtu = read_file(plastic.solver_parameters.at("output"));
    const auto points = points_array(vtu);
    const auto displacement = data_array(vtu, "displacement");
    const auto von_mises = data_array(vtu, "von_mises");
    const auto alpha = data_array(vtu, "equivalent_plastic_strain");
    const PlaneAverage begin = plane_average(points, displacement, von_mises, alpha, gauge_begin);
    const PlaneAverage end = plane_average(points, displacement, von_mises, alpha, gauge_end);
    const double numerical_strain = (end.ux - begin.ux) / (gauge_end - gauge_begin);

    const double strain_error = std::abs(numerical_strain - expected_strain) / expected_strain;
    std::cout << "plasticity gauge response: applied stress " << applied_stress
              << " MPa, numerical strain " << numerical_strain << ", analytical strain "
              << expected_strain << ", relative error " << strain_error << '\n';
    check(strain_error <= 0.03, "gauge strain matches the 1d elastoplastic curve");

    const double gauge_alpha = 0.5 * (begin.alpha + end.alpha);
    check(std::abs(gauge_alpha - expected_alpha) <= 0.05 * expected_alpha,
          "gauge equivalent plastic strain matches (sigma - yield)/H");
    check(std::abs(end.von_mises - applied_stress) <= 0.02 * applied_stress,
          "gauge von Mises stress matches the applied traction");
  }

  // 2d plane strain on simplex cells: the same backend runs on triangles.
  {
    fem::Study square;
    square.module = fem::ModuleId::static_structural;
    square.mesh_path = (std::filesystem::path(FIXTURE_DIR) / "2d/square.msh").string();
    square.materials["domain"] = "E=210000;nu=0.3;yield_stress=150;hardening=1000";
    square.boundary_conditions["boundary_4"] = "fixed-x";      // left
    square.boundary_conditions["boundary_1"] = "fixed-y";      // bottom
    square.boundary_conditions["boundary_2"] = "traction=300"; // right
    square.solver_parameters["output"] = (temp_dir / "fem_test_plasticity_2d.vtu").string();

    fem::Plasticity<2> solver;
    solver.prepare(square);
    solver.run();
    check(solver.status() == "solved", "2d simplex case solves");
    check(solver.max_equivalent_plastic_strain() > 0.0, "2d simplex case yields");
  }

  // Invalid inputs are rejected with an explanatory message.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "E=210000;nu=0.3;yield_stress=0";
    expect_throw(
        [&] {
          fem::Plasticity<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "yield", "non-positive yield stress");
  }
  {
    fem::Study broken = study;
    broken.materials["domain"] = "E=210000;nu=0.3;yield_stress=200;creep=1";
    expect_throw(
        [&] {
          fem::Plasticity<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown property", "unknown material property");
  }
  {
    fem::Study broken = study;
    broken.boundary_conditions["does_not_exist"] = "fixed";
    expect_throw(
        [&] {
          fem::Plasticity<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "does_not_exist", "unknown boundary name");
  }
  {
    fem::Plasticity<3> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }
  {
    fem::Study broken = study;
    broken.module = fem::ModuleId::modal;
    expect_throw(
        [&] {
          fem::Plasticity<3> backend;
          backend.prepare(broken);
        },
        "does not support", "module not supported by the backend");
  }

  return failures == 0 ? 0 : 1;
}
