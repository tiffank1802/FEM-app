// Verification cases for the deal.II linear elasticity solver.
//
// 1. Tension patch test (exact linear solution, fixtures/2d/square.msh):
//    a square in plane strain loaded by a uniform normal traction on one edge,
//    with symmetry conditions on the two adjacent edges. The exact solution
//    is a constant-strain state, so the P1 space reproduces it exactly and the
//    discrete strain energy must equal the analytical energy to solver
//    precision. Exercises `fixed-x`/`fixed-y` and `traction`.
//
// 2. Lame thick cylinder under internal pressure (quarter annulus, symmetry):
//    a classical plane-strain analytical solution is compared against the
//    discrete strain energy over a sequence of refined meshes, for both the
//    hypercube (FE_Q) and simplex (FE_SimplexP) paths. The observed
//    convergence order (expected 2 for energy with P1) is checked by
//    scripts/convergence_table.py from the CMake test.
//
// Usage: verify_linear_elasticity <output-directory>
//
// The program writes lame_quad.csv, lame_simplex.csv and tension_patch.csv to
// the output directory and exits nonzero when a built-in tolerance fails.

#include <fem/solvers/linear_elasticity.h>
#include <fem/study/study.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double pi = std::numbers::pi;
int failures = 0;

void check(const bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

std::string to_string(const double value) {
  std::ostringstream stream;
  stream << std::setprecision(17) << value;
  return stream.str();
}

/// Writes a structured quarter-annulus mesh in Gmsh MSH 2.2 ASCII format.
///
/// Boundary physical ids (the solver sees them as `boundary_<id>`):
/// 1 = inner arc, 2 = outer arc, 3 = left symmetry edge (x = 0),
/// 4 = bottom symmetry edge (y = 0). The domain material id is 5.
void write_quarter_annulus(const std::filesystem::path &path, const unsigned int n_r,
                           const unsigned int n_theta, const bool triangles,
                           const double inner, const double outer) {
  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (n_r + 1) + i + 1;
  };

  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out << std::setprecision(17);
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n5\n"
      << "1 1 \"inner\"\n"
      << "1 2 \"outer\"\n"
      << "1 3 \"left\"\n"
      << "1 4 \"bottom\"\n"
      << "2 5 \"domain\"\n"
      << "$EndPhysicalNames\n";

  out << "$Nodes\n" << (n_r + 1) * (n_theta + 1) << '\n';
  for (unsigned int j = 0; j <= n_theta; ++j) {
    const double theta = 0.5 * pi * static_cast<double>(j) / n_theta;
    for (unsigned int i = 0; i <= n_r; ++i) {
      const double radius = inner + (outer - inner) * static_cast<double>(i) / n_r;
      out << node(i, j) << ' ' << radius * std::cos(theta) << ' '
          << radius * std::sin(theta) << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int cells_per_direction = triangles ? 2U : 1U;
  const unsigned int n_cells = n_r * n_theta * cells_per_direction;
  const unsigned int n_lines = 2 * n_theta + 2 * n_r;
  out << "$Elements\n" << n_cells + n_lines << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b,
                        const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int j = 0; j < n_theta; ++j) {
    line(node(0, j), node(0, j + 1), 1);         // inner arc
    line(node(n_r, j), node(n_r, j + 1), 2);     // outer arc
  }
  for (unsigned int i = 0; i < n_r; ++i) {
    line(node(i, n_theta), node(i + 1, n_theta), 3); // left symmetry edge
    line(node(i, 0), node(i + 1, 0), 4);             // bottom symmetry edge
  }

  for (unsigned int j = 0; j < n_theta; ++j) {
    for (unsigned int i = 0; i < n_r; ++i) {
      const unsigned int a = node(i, j);
      const unsigned int b = node(i + 1, j);
      const unsigned int c = node(i + 1, j + 1);
      const unsigned int d = node(i, j + 1);
      if (triangles) {
        out << element++ << " 2 2 5 0 " << a << ' ' << b << ' ' << c << '\n';
        out << element++ << " 2 2 5 0 " << a << ' ' << c << ' ' << d << '\n';
      } else {
        out << element++ << " 3 2 5 0 " << a << ' ' << b << ' ' << c << ' ' << d
            << '\n';
      }
    }
  }
  out << "$EndElements\n";
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }
}

/// Runs the solver once and returns its strain energy.
double run_case(const std::filesystem::path &mesh,
                const std::map<std::string, std::string> &boundary_conditions,
                const double youngs_modulus, const double poisson_ratio,
                const unsigned int degree, const double tolerance,
                const std::filesystem::path &output) {
  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = mesh.string();
  study.materials["domain"] =
      "E=" + to_string(youngs_modulus) + ";nu=" + to_string(poisson_ratio);
  study.boundary_conditions = boundary_conditions;
  study.solver_parameters["degree"] = std::to_string(degree);
  study.solver_parameters["tolerance"] = to_string(tolerance);
  study.solver_parameters["output"] = output.string();

  fem::LinearElasticity<2> solver;
  solver.prepare(study);
  solver.run();
  check(solver.status() == "solved", "solver status after run is 'solved'");
  check(solver.iterations() > 0, "CG took at least one iteration");
  return solver.strain_energy();
}

/// Exact plane-strain radial displacement at the inner radius of a thick
/// cylinder (Lame): C = p a^2/(b^2-a^2), sigma_theta(a) = C (1 + b^2/a^2),
/// sigma_rr(a) = -p, sigma_zz = nu (sigma_rr + sigma_theta),
/// eps_theta = (sigma_theta - nu (sigma_rr + sigma_zz)) / E, u_r(a) = a eps_theta.
///
/// This is the classical Lame solution (see e.g. Timoshenko & Goodier,
/// "Theory of Elasticity", 3rd ed., section 25, adapted to plane strain with
/// epsilon_zz = 0).
double lame_inner_displacement(const double a, const double b, const double pressure,
                                const double youngs_modulus,
                                const double poisson_ratio) {
  const double c = pressure * a * a / (b * b - a * a);
  const double sigma_theta = c * (1.0 + b * b / (a * a));
  const double sigma_rr = -pressure;
  const double sigma_zz = poisson_ratio * (sigma_rr + sigma_theta);
  const double eps_theta =
      (sigma_theta - poisson_ratio * (sigma_rr + sigma_zz)) / youngs_modulus;
  return a * eps_theta;
}

/// Exact strain energy of the quarter annulus: the work of the pressure is
/// W = 1/2 * p * u_r(a) * (quarter arc length) = pi * p * a * u_r(a) / 4,
/// and for a linear elastic solution U = W.
double lame_exact_energy(const double a, const double b, const double pressure,
                          const double youngs_modulus, const double poisson_ratio) {
  return pi * pressure * a *
         lame_inner_displacement(a, b, pressure, youngs_modulus, poisson_ratio) /
         4.0;
}

} // namespace

int main(int argc, char **argv) {
  if (argc != 2) {
    std::cerr << "usage: verify_linear_elasticity <output-directory>\n";
    return 2;
  }
  const std::filesystem::path output_dir = argv[1];
  std::filesystem::create_directories(output_dir);

  constexpr double youngs_modulus = 210000.0; // MPa
  constexpr double poisson_ratio = 0.3;
  constexpr double tolerance = 1e-12;

  // --- 1. Tension patch test on the square fixture -------------------------
  // Plane strain, sigma_xx = T, sigma_yy = 0, sigma_zz = nu T:
  // eps_xx = T (1 - nu^2) / E and U = (1 - nu^2) T^2 / 2 per unit volume.
  {
    constexpr double tension = 100.0; // MPa
    std::map<std::string, std::string> boundary_conditions;
    boundary_conditions["boundary_4"] = "fixed-x"; // left,  x = 0
    boundary_conditions["boundary_1"] = "fixed-y"; // bottom, y = 0
    boundary_conditions["boundary_2"] = "traction=" + to_string(tension); // right, +x

    const double energy = run_case(FIXTURE_DIR "/2d/square.msh", boundary_conditions,
                                   youngs_modulus, poisson_ratio, 1, tolerance,
                                   output_dir / "tension_patch.vtu");
    const double exact = (1.0 - poisson_ratio * poisson_ratio) * tension * tension /
                         (2.0 * youngs_modulus);
    const double relative_error = std::abs(energy - exact) / exact;
    check(relative_error < 1e-10,
          "tension patch test reproduces the analytical energy (relative error " +
              to_string(relative_error) + ")");

    std::ofstream csv(output_dir / "tension_patch.csv");
    csv << std::setprecision(17);
    csv << "quantity,exact,computed,rel_error\n";
    csv << "strain_energy," << exact << ',' << energy << ',' << relative_error << '\n';
    check(csv.good(), "tension patch CSV written");
  }

  // --- 2. Lame cylinder under internal pressure ----------------------------
  // Quarter annulus with symmetry on x = 0 and y = 0, pressure p on the inner
  // arc (outward normal points to the centre, so the traction value is -p).
  {
    constexpr double a = 1.0; // mm
    constexpr double b = 2.0; // mm
    constexpr double pressure = 100.0; // MPa
    const double exact = lame_exact_energy(a, b, pressure, youngs_modulus, poisson_ratio);

    std::map<std::string, std::string> boundary_conditions;
    boundary_conditions["boundary_1"] = "traction=" + to_string(-pressure); // inner arc
    boundary_conditions["boundary_3"] = "fixed-x"; // left,  x = 0
    boundary_conditions["boundary_4"] = "fixed-y"; // bottom, y = 0
    // boundary_2 (outer arc) is free.

    const std::vector<unsigned int> levels = {4, 8, 16, 32, 64};
    for (const bool triangles : {false, true}) {
      const std::string name = triangles ? "lame_simplex" : "lame_quad";
      std::ofstream csv(output_dir / (name + ".csv"));
      csv << std::setprecision(17);
      csv << "h,energy,error\n";
      double previous_h = 0.0;
      double previous_error = 0.0;
      for (const unsigned int n_r : levels) {
        const unsigned int n_theta = 2 * n_r;
        const std::filesystem::path mesh =
            output_dir / (name + "_" + std::to_string(n_r) + ".msh");
        write_quarter_annulus(mesh, n_r, n_theta, triangles, a, b);
        const double energy =
            run_case(mesh, boundary_conditions, youngs_modulus, poisson_ratio, 1,
                     tolerance, output_dir / (name + "_" + std::to_string(n_r) + ".vtu"));
        const double error = std::abs(energy - exact) / exact;
        const double h = (b - a) / n_r;
        check(std::isfinite(energy) && energy > 0.0, name + ": energy is positive");
        if (previous_error > 0.0) {
          check(error < previous_error, name + ": error decreases with refinement");
          // P1 energy converges at order 2; the CTest convergence check uses
          // the stricter --expect 2.0 --tol 0.15.
          const double order =
              std::log(previous_error / error) / std::log(previous_h / h);
          check(order > 1.8, name + ": observed order above 1.8 (got " +
                                 to_string(order) + ")");
        }
        previous_h = h;
        previous_error = error;

        csv << h << ',' << energy << ',' << error << '\n';
      }
      check(csv.good(), name + ": convergence CSV written");
    }
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all linear elasticity verification checks passed\n";
  return 0;
}
