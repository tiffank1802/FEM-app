// EM-MMS-03: method of manufactured solutions for the 2D magnetostatics
// solver.
//
// Exact out-of-plane vector potential on the unit square:
//
//   A_z(x, y) = sin(pi x) sin(pi y) + x
//
// The x term is harmonic, so with the permeability mu = mu_r mu_0 the
// current density of
//
//   -div((1/mu) grad A_z) = J_z
//
// is
//
//   J_z = -(1/mu) Delta A_z = (2 pi^2 / mu) sin(pi x) sin(pi y).
//
// The case runs in vacuum (mu_r = 1, mu_0 = 4 pi 1e-7 H/m), so the source
// coefficient is 2 pi^2 / mu_0.
//
// The solver is run with the volumetric source J_z (solver parameter
// `source`) and the exact A_z as Dirichlet data on all four sides
// (`A_z=<expression>`), on uniformly refined structured meshes, for both the
// hypercube (FE_Q) and simplex (FE_SimplexP) paths. The L2 and H1 errors of
// the VTU solution are computed against the exact field and the P1 orders
// (2 in L2, 1 in H1) are checked.
//
// Usage: verify_mms_magnetostatics <output-directory>
//
// The program writes mms_magnetostatics_quad.csv /
// mms_magnetostatics_simplex.csv with the columns h, l2, h1, order_l2,
// order_h1 and exits nonzero when a built-in tolerance fails.

#include <fem/solvers/magnetostatics.h>
#include <fem/study/study.h>

#include "../common/mms.h"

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
/// Vacuum permeability mu_0 = 4 pi 1e-7 H/m.
constexpr double vacuum_permeability = 4.0e-7 * pi;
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

double exact_vector_potential(const mms::Point &p) {
  return std::sin(pi * p[0]) * std::sin(pi * p[1]) + p[0];
}

double exact_vector_potential_derivative(const unsigned int direction, const mms::Point &p) {
  if (direction == 0) {
    return pi * std::cos(pi * p[0]) * std::sin(pi * p[1]) + 1.0;
  }
  return pi * std::sin(pi * p[0]) * std::cos(pi * p[1]);
}

mms::ExactField exact_vector_potential_data() {
  mms::ExactField exact;
  exact.n_components = 1;
  exact.value = [](unsigned int, const mms::Point &p) { return exact_vector_potential(p); };
  exact.derivative = [](unsigned int, const unsigned int direction, const mms::Point &p) {
    return exact_vector_potential_derivative(direction, p);
  };
  return exact;
}

const char *vector_potential_expression = "sin(pi*x)*sin(pi*y)+x";

/// J_z = (2 pi^2 / mu_0) sin(pi x) sin(pi y), with mu_0 in double precision.
std::string source_expression() {
  return to_string(2.0 * pi * pi / vacuum_permeability) + "*sin(pi*x)*sin(pi*y)";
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
  study.module = fem::ModuleId::electromagnetics;
  study.mesh_path = mesh.string();
  study.materials["domain"] = "relative_permeability=1";
  for (const std::string &boundary : mms::unit_box_boundary_names<2>()) {
    study.boundary_conditions[boundary] = std::string("A_z=") + vector_potential_expression;
  }
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["source"] = source_expression();
  study.solver_parameters["tolerance"] = "1e-12";
  study.solver_parameters["output"] = vtu.string();

  fem::Magnetostatics<2> solver;
  solver.prepare(study);
  solver.run();
  check(solver.status() == "solved", stem + ": solver status after run is 'solved'");

  return mms::compute_errors<2>(mms::read_vtu(vtu, 2), "A_z", exact_vector_potential_data());
}

} // namespace

int main(int argc, char **argv) {
  if (argc != 2) {
    std::cerr << "usage: verify_mms_magnetostatics <output-directory>\n";
    return 2;
  }
  const std::filesystem::path output_dir = argv[1];
  std::filesystem::create_directories(output_dir);

  // P1 orders are asymptotic; the finest pair is the meaningful one. The
  // per-pair tolerance below is the one documented in README.md.
  constexpr double order_tolerance = 0.2;
  const std::vector<unsigned int> levels = {4, 8, 16, 32};

  for (const bool simplex : {false, true}) {
    const std::string name =
        simplex ? "mms_magnetostatics_simplex" : "mms_magnetostatics_quad";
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
  std::cout << "all magnetostatics MMS verification checks passed\n";
  return 0;
}
