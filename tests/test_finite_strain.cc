#include <fem/solvers/finite_strain.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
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

double minimum(const std::vector<double> &values) {
  return *std::min_element(values.begin(), values.end());
}

double maximum(const std::vector<double> &values) {
  return *std::max_element(values.begin(), values.end());
}

double average(const std::vector<double> &values) {
  double sum = 0.0;
  for (const double value : values) {
    sum += value;
  }
  return values.empty() ? 0.0 : sum / static_cast<double>(values.size());
}

/// Average of component @p component of a vector field with @p n_components
/// per point, over the points of the plane `coordinate[axis] == value`. The
/// VTU points are the reference (mesh) coordinates, so the plane selects a
/// reference cross-section.
double plane_average(const std::vector<double> &points, const std::vector<double> &field,
                     const unsigned int n_components, const unsigned int axis,
                     const unsigned int component, const double value) {
  double sum = 0.0;
  unsigned int count = 0;
  for (std::size_t point = 0; point < points.size() / 3; ++point) {
    if (std::abs(points[3 * point + axis] - value) > 1e-9) {
      continue;
    }
    sum += field[n_components * point + component];
    ++count;
  }
  if (count == 0) {
    throw std::runtime_error("no VTU points on the plane");
  }
  return sum / count;
}

bool all_positive(const std::vector<double> &values) {
  return std::all_of(values.begin(), values.end(), [](const double value) { return value > 0.0; });
}

bool all_zero(const std::vector<double> &values) {
  return std::all_of(values.begin(), values.end(),
                     [](const double value) { return std::abs(value) <= 1e-14; });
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

/// Uniaxial-stress state of the compressible Neo-Hookean model:
/// `F = diag(axial_stretch, lateral_stretch, lateral_stretch)`.
struct UniaxialState {
  double axial_stretch = 1.0;
  double lateral_stretch = 1.0;
};

/// Lateral stretch that makes the transverse nominal stress vanish for a
/// prescribed axial stretch: `P22 = mu (b - 1/b) + lambda ln(a b^2) / b = 0`,
/// i.e. `ln(a b^2) = mu (1 - b^2) / lambda`. The left-hand side grows with b,
/// so the root is found by bisection.
UniaxialState uniaxial_state(const double axial_stretch, const double lambda, const double mu) {
  const auto lateral_residual = [&](const double lateral) {
    return std::log(axial_stretch * lateral * lateral) - mu * (1.0 - lateral * lateral) / lambda;
  };
  double lower = 1e-6;
  double upper = 10.0;
  for (unsigned int i = 0; i < 100; ++i) {
    const double middle = 0.5 * (lower + upper);
    if (lateral_residual(middle) < 0.0) {
      lower = middle;
    } else {
      upper = middle;
    }
  }
  return {axial_stretch, 0.5 * (lower + upper)};
}

/// Nominal axial stress `P11` of a uniaxial-stress state.
double uniaxial_stress(const UniaxialState &state, const double lambda, const double mu) {
  const double det_F = state.axial_stretch * state.lateral_stretch * state.lateral_stretch;
  return mu * (state.axial_stretch - 1.0 / state.axial_stretch) +
         lambda * std::log(det_F) / state.axial_stretch;
}

/// Uniaxial-stress state for a prescribed nominal axial stress, by bisection
/// on the axial stretch (the axial stress grows monotonically with it).
UniaxialState uniaxial_state_for_stress(const double stress, const double lambda, const double mu) {
  double lower = 1.0;
  double upper = 10.0;
  for (unsigned int i = 0; i < 100; ++i) {
    const double middle = 0.5 * (lower + upper);
    if (uniaxial_stress(uniaxial_state(middle, lambda, mu), lambda, mu) < stress) {
      lower = middle;
    } else {
      upper = middle;
    }
  }
  return uniaxial_state(0.5 * (lower + upper), lambda, mu);
}

} // namespace

int main() {
  const std::filesystem::path temp_dir = std::filesystem::temp_directory_path();

  // Slender bar, quarter model: 10 x 2 x 2 hexahedra of 1 mm cells, a
  // 2 x 2 mm cross-section and 10 mm length. Symmetry planes at y = 0 and
  // z = 0, free surfaces at y = 2 and z = 2.
  const std::filesystem::path bar_mesh = temp_dir / "fem_test_finite_strain_bar.msh";
  {
    std::ofstream out(bar_mesh);
    out << bar_mesh_text(10, 2, 2, 10.0, 2.0, 2.0);
    check(static_cast<bool>(out), "bar mesh written");
  }

  const double youngs_modulus = 100.0; // MPa
  const double poisson_ratio = 0.3;
  const double mu = youngs_modulus / (2.0 * (1.0 + poisson_ratio));
  const double lambda =
      youngs_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));

  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = bar_mesh.string();
  study.materials["domain"] = "E=100;nu=0.3";
  study.boundary_conditions["boundary_1"] = "fixed-x"; // x = 0
  study.boundary_conditions["boundary_3"] = "fixed-y"; // y = 0, symmetry
  study.boundary_conditions["boundary_4"] = "fixed-z"; // z = 0, symmetry
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["load_steps"] = "5";
  study.solver_parameters["output"] = (temp_dir / "fem_test_finite_strain.vtu").string();

  // Reference state: no traction, so the solution stays at zero displacement
  // with F = I, det F = 1 and zero energy.
  {
    fem::Study reference = study;
    reference.solver_parameters["output"] =
        (temp_dir / "fem_test_finite_strain_reference.vtu").string();

    fem::FiniteStrainElasticity<3> solver;
    check(solver.info().id == "dealii-finite-strain", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(solver.info().supports(fem::ModuleId::static_structural),
          "backend supports static_structural");
    check(solver.status() == "idle", "initial status is idle");

    solver.prepare(reference);
    check(solver.status() == "prepared", "status after prepare");
    solver.run();
    check(solver.status() == "solved", "status after reference run");
    check(solver.newton_iterations() == 0, "reference state needs no Newton iteration");
    check(solver.elastic_energy() == 0.0, "reference state has zero elastic energy");
    check(solver.min_det_deformation_gradient() == 1.0, "reference min det F is 1");
    check(solver.max_det_deformation_gradient() == 1.0, "reference max det F is 1");

    const std::string vtu = read_file(reference.solver_parameters.at("output"));
    check(!vtu.empty(), "reference VTU file is not empty");
    check(vtu.find("displacement") != std::string::npos,
          "reference VTU has the displacement field");
    check(vtu.find("cauchy_stress_xx") != std::string::npos,
          "reference VTU has the Cauchy stress field");
    check(vtu.find("det_F") != std::string::npos, "reference VTU has det F");
    check(all_zero(data_array(vtu, "displacement")), "reference displacement is zero");
    check(all_zero(data_array(vtu, "cauchy_stress_xx")), "reference stress is zero");
    const auto det_F = data_array(vtu, "det_F");
    check(!det_F.empty() && minimum(det_F) == 1.0 && maximum(det_F) == 1.0,
          "reference det F is 1 everywhere");
  }

  // Uniaxial tension: the bar is loaded by a nominal traction on x = lx. The
  // homogeneous deformation F = diag(a, b, b) is exactly representable by the
  // Q1 space on the box mesh, so the numerical stretches must match the
  // analytical uniaxial-stress solution of the Neo-Hookean model.
  const double applied_traction = 20.0; // MPa, first Piola-Kirchhoff
  const UniaxialState expected = uniaxial_state_for_stress(applied_traction, lambda, mu);
  {
    fem::Study tension = study;
    tension.boundary_conditions["boundary_2"] = "traction=20";

    fem::FiniteStrainElasticity<3> solver;
    solver.prepare(tension);
    solver.run();
    check(solver.status() == "solved", "status after tension run");
    check(solver.newton_iterations() > 0, "tension run took Newton iterations");
    check(solver.elastic_energy() > 0.0, "loaded state has positive elastic energy");
    check(solver.min_det_deformation_gradient() > 0.0, "min det F is positive");
    check(std::abs(solver.min_det_deformation_gradient() - solver.max_det_deformation_gradient()) <=
              1e-8 * solver.max_det_deformation_gradient(),
          "the deformation is homogeneous (det F is constant)");

    const std::string vtu = read_file(tension.solver_parameters.at("output"));
    const auto points = points_array(vtu);
    const auto displacement = data_array(vtu, "displacement");
    check(!points.empty() && !displacement.empty(), "tension VTU has point data");
    // Gauge measurement from the displacement field on the reference
    // coordinates: the axial stretch between the planes X = 2 and X = 8 and
    // the lateral stretch on the free surface Y = 2.
    const double axial_stretch = 1.0 + (plane_average(points, displacement, 3, 0, 0, 8.0) -
                                        plane_average(points, displacement, 3, 0, 0, 2.0)) /
                                           6.0;
    const double lateral_stretch = 1.0 + plane_average(points, displacement, 3, 1, 1, 2.0) / 2.0;
    const double lateral_stretch_z = 1.0 + plane_average(points, displacement, 3, 2, 2, 2.0) / 2.0;

    const auto det_F = data_array(vtu, "det_F");
    check(!det_F.empty() && all_positive(det_F), "det F is positive at every output point");
    const double det_F_expected =
        expected.axial_stretch * expected.lateral_stretch * expected.lateral_stretch;
    const double cauchy_stress_expected =
        applied_traction / (expected.lateral_stretch * expected.lateral_stretch);
    const double cauchy_stress = average(data_array(vtu, "cauchy_stress_xx"));

    const double axial_error =
        std::abs(axial_stretch - expected.axial_stretch) / expected.axial_stretch;
    const double lateral_error =
        std::abs(lateral_stretch - expected.lateral_stretch) / expected.lateral_stretch;
    const double det_F_error = std::abs(average(det_F) - det_F_expected) / det_F_expected;
    const double stress_error =
        std::abs(cauchy_stress - cauchy_stress_expected) / cauchy_stress_expected;

    std::cout << "finite-strain uniaxial tension: axial stretch " << axial_stretch
              << " (analytical " << expected.axial_stretch << "), lateral stretch "
              << lateral_stretch << " (analytical " << expected.lateral_stretch
              << "), axial Cauchy stress " << cauchy_stress << " MPa (analytical "
              << cauchy_stress_expected << " MPa), det F " << average(det_F) << " (analytical "
              << det_F_expected << "), Newton iterations " << solver.newton_iterations() << '\n';

    check(axial_error <= 1e-6, "axial stretch matches the 1d Neo-Hookean curve");
    check(lateral_error <= 1e-6, "lateral stretch matches the 1d Neo-Hookean curve");
    check(std::abs(lateral_stretch_z - lateral_stretch) <= 1e-10,
          "lateral contraction is isotropic in y and z");
    check(det_F_error <= 1e-6, "det F matches the analytical J = a b^2");
    check(stress_error <= 1e-6, "Cauchy stress matches the applied nominal traction");
    // Quadratic Newton convergence: a handful of iterations per load step.
    check(solver.newton_iterations() <= 40u, "Newton converges in a few iterations per load step");
  }

  // A single load step to the full traction exercises the backtracking line
  // search: the full Newton step from the unloaded state overshoots and needs
  // damping, and the converged solution must be the same as with 5 steps.
  {
    fem::Study single = study;
    single.boundary_conditions["boundary_2"] = "traction=20";
    single.solver_parameters["load_steps"] = "1";
    single.solver_parameters["output"] =
        (temp_dir / "fem_test_finite_strain_single_step.vtu").string();

    fem::FiniteStrainElasticity<3> solver;
    solver.prepare(single);
    solver.run();
    check(solver.status() == "solved", "single load step converges");
    const std::string vtu = read_file(single.solver_parameters.at("output"));
    const auto points = points_array(vtu);
    const auto displacement = data_array(vtu, "displacement");
    const double axial_stretch = 1.0 + (plane_average(points, displacement, 3, 0, 0, 8.0) -
                                        plane_average(points, displacement, 3, 0, 0, 2.0)) /
                                           6.0;
    check(std::abs(axial_stretch - expected.axial_stretch) <= 1e-6 * expected.axial_stretch,
          "single load step reaches the same solution as 5 load steps");
  }

  // 2d plane strain on simplex cells: the same backend runs on triangles.
  {
    fem::Study square;
    square.module = fem::ModuleId::static_structural;
    square.mesh_path = (std::filesystem::path(FIXTURE_DIR) / "2d/square.msh").string();
    square.materials["domain"] = "E=100;nu=0.3";
    square.boundary_conditions["boundary_4"] = "fixed-x";    // left
    square.boundary_conditions["boundary_1"] = "fixed-y";    // bottom
    square.boundary_conditions["boundary_2"] = "traction=5"; // right
    square.solver_parameters["load_steps"] = "2";
    square.solver_parameters["output"] = (temp_dir / "fem_test_finite_strain_2d.vtu").string();

    fem::FiniteStrainElasticity<2> solver;
    solver.prepare(square);
    solver.run();
    check(solver.status() == "solved", "2d simplex case solves");
    check(solver.newton_iterations() > 0, "2d simplex case takes Newton iterations");
    check(solver.min_det_deformation_gradient() > 0.0, "2d simplex case keeps det F positive");
    check(solver.elastic_energy() > 0.0, "2d simplex case stores energy");

    const std::string vtu = read_file(square.solver_parameters.at("output"));
    check(all_positive(data_array(vtu, "det_F")), "2d VTU det F is positive");
    check(vtu.find("cauchy_stress_xy") != std::string::npos,
          "2d VTU has the in-plane Cauchy stress components");
  }

  // Invalid inputs are rejected with an explanatory message.
  {
    fem::Study broken = study;
    broken.materials["domain"] = "E=100;nu=0.3;creep=1";
    expect_throw(
        [&] {
          fem::FiniteStrainElasticity<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown property", "unknown material property");
  }
  {
    fem::Study broken = study;
    broken.materials["domain"] = "E=-1;nu=0.3";
    expect_throw(
        [&] {
          fem::FiniteStrainElasticity<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "Young", "non-positive Young's modulus");
  }
  {
    fem::Study broken = study;
    broken.boundary_conditions["does_not_exist"] = "fixed";
    expect_throw(
        [&] {
          fem::FiniteStrainElasticity<3> backend;
          backend.prepare(broken);
          backend.run();
        },
        "does_not_exist", "unknown boundary name");
  }
  {
    fem::FiniteStrainElasticity<3> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }
  {
    fem::Study broken = study;
    broken.module = fem::ModuleId::modal;
    expect_throw(
        [&] {
          fem::FiniteStrainElasticity<3> backend;
          backend.prepare(broken);
        },
        "does not support", "module not supported by the backend");
  }

  return failures == 0 ? 0 : 1;
}
