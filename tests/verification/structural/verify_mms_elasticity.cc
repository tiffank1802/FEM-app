// STR-MMS-01: method of manufactured solutions for the linear elasticity
// solver LinearElasticity (plane strain).
//
// Exact displacement on the unit square:
//
//   u_x = sin(pi x),   u_y = cos(pi y)
//
// With the isotropic plane-strain operator sigma = lambda div(u) I + 2 mu eps(u)
// and the shear modulus mu = E / (2 (1 + nu)), lambda = E nu / ((1 + nu)(1 - 2 nu)):
//
//   div(u)   = pi (cos(pi x) - sin(pi y))
//   b        = -div(sigma) = pi^2 (lambda + 2 mu) (sin(pi x), cos(pi y))
//
// The solver is run with the body force b (solver parameter `source`) and the
// exact displacement as Dirichlet data on all four edges
// (`displacement=<expression>`), on uniformly refined structured meshes, for
// both the hypercube (FE_Q) and simplex (FE_SimplexP) paths. The L2 and H1
// errors of the VTU solution are computed against the exact field and the P1
// orders (2 in L2, 1 in H1) are checked.
//
// Usage: verify_mms_elasticity <output-directory>
//
// The program writes mms_elasticity_quad.csv / mms_elasticity_simplex.csv
// with the columns h, l2, h1, order_l2, order_h1 and exits nonzero when a
// built-in tolerance fails.

#include <fem/solvers/linear_elasticity.h>
#include <fem/study/study.h>

#include "../common/mms.h"

#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

namespace {

constexpr double pi = std::numbers::pi;
constexpr double youngs_modulus = 1000.0; // MPa
constexpr double poisson_ratio = 0.25;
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

double lambda() {
  return youngs_modulus * poisson_ratio /
         ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
}

double mu() { return youngs_modulus / (2.0 * (1.0 + poisson_ratio)); }

double exact_displacement(const unsigned int component, const mms::Point &p) {
  return component == 0 ? std::sin(pi * p[0]) : std::cos(pi * p[1]);
}

double exact_displacement_derivative(const unsigned int component,
                                     const unsigned int direction,
                                     const mms::Point &p) {
  if (component == 0) {
    return direction == 0 ? pi * std::cos(pi * p[0]) : 0.0;
  }
  return direction == 1 ? -pi * std::sin(pi * p[1]) : 0.0;
}

mms::ExactField exact_displacement_field() {
  mms::ExactField exact;
  exact.n_components = 2;
  exact.value = [](const unsigned int component, const mms::Point &p) {
    return exact_displacement(component, p);
  };
  exact.derivative = [](const unsigned int component, const unsigned int direction,
                        const mms::Point &p) {
    return exact_displacement_derivative(component, direction, p);
  };
  return exact;
}

/// Solves one level and returns its L2/H1 errors.
mms::ErrorNorms run_level(const unsigned int n, const bool simplex,
                          const std::filesystem::path &output_dir,
                          const std::string &name) {
  const std::string stem = name + "_" + std::to_string(n);
  const std::filesystem::path mesh = output_dir / (stem + ".msh");
  const std::filesystem::path vtu = output_dir / (stem + ".vtu");
  mms::write_unit_box<2>(mesh, n, simplex);

  fem::Study study;
  study.module = fem::ModuleId::static_structural;
  study.mesh_path = mesh.string();
  study.materials["domain"] =
      "E=" + to_string(youngs_modulus) + ";nu=" + to_string(poisson_ratio);
  for (const std::string &boundary : mms::unit_box_boundary_names<2>()) {
    study.boundary_conditions[boundary] = "displacement=sin(pi*x);cos(pi*y)";
  }
  const double coefficient = lambda() + 2.0 * mu();
  study.solver_parameters["source"] =
      "pi^2*" + to_string(coefficient) + "*sin(pi*x);pi^2*" +
      to_string(coefficient) + "*cos(pi*y)";
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["tolerance"] = "1e-12";
  study.solver_parameters["output"] = vtu.string();

  fem::LinearElasticity<2> solver;
  solver.prepare(study);
  solver.run();
  check(solver.status() == "solved", stem + ": solver status after run is 'solved'");
  check(solver.iterations() > 0, stem + ": CG took at least one iteration");

  return mms::compute_errors<2>(mms::read_vtu(vtu, 2), "displacement",
                               exact_displacement_field());
}

} // namespace

int main(int argc, char **argv) {
  if (argc != 2) {
    std::cerr << "usage: verify_mms_elasticity <output-directory>\n";
    return 2;
  }
  const std::filesystem::path output_dir = argv[1];
  std::filesystem::create_directories(output_dir);

  // P1 orders are asymptotic; the finest pair is the meaningful one. The
  // per-pair tolerance below is the one documented in README.md.
  constexpr double order_tolerance = 0.2;
  const std::vector<unsigned int> levels = {4, 8, 16, 32};

  for (const bool simplex : {false, true}) {
    const std::string name = simplex ? "mms_elasticity_simplex" : "mms_elasticity_quad";
    std::ofstream csv(output_dir / (name + ".csv"));
    if (!csv) {
      throw std::runtime_error("cannot open output CSV for '" + name + "'");
    }
    csv << std::setprecision(17);
    csv << "h,l2,h1,order_l2,order_h1\n";

    double previous_h = 0.0;
    double previous_l2 = 0.0;
    double previous_h1 = 0.0;
    for (const unsigned int n : levels) {
      const double h = 1.0 / n;
      const mms::ErrorNorms errors = run_level(n, simplex, output_dir, name);
      check(std::isfinite(errors.l2) && errors.l2 > 0.0, name + ": L2 error is positive");
      check(std::isfinite(errors.h1) && errors.h1 > errors.l2,
            name + ": H1 error dominates the L2 error");

      csv << h << ',' << errors.l2 << ',' << errors.h1 << ',';
      if (previous_l2 > 0.0) {
        check(errors.l2 < previous_l2, name + ": L2 error decreases with refinement");
        check(errors.h1 < previous_h1, name + ": H1 error decreases with refinement");
        const double order_l2 =
            std::log(previous_l2 / errors.l2) / std::log(previous_h / h);
        const double order_h1 =
            std::log(previous_h1 / errors.h1) / std::log(previous_h / h);
        csv << order_l2 << ',' << order_h1;
        check(std::abs(order_l2 - 2.0) < order_tolerance,
              name + ": L2 order near 2 (got " + to_string(order_l2) + ")");
        check(std::abs(order_h1 - 1.0) < order_tolerance,
              name + ": H1 order near 1 (got " + to_string(order_h1) + ")");
      }
      csv << '\n';
      previous_h = h;
      previous_l2 = errors.l2;
      previous_h1 = errors.h1;
    }
    check(csv.good(), name + ": convergence CSV written");
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all elasticity MMS verification checks passed\n";
  return 0;
}
