// THM-MMS-01: method of manufactured solutions for the steady heat
// conduction solver HeatTransfer.
//
// Exact temperature on the unit cube:
//
//   T(x, y, z) = sin(pi x) sin(pi y) sin(pi z) + x
//
// The added x is harmonic, so with k = 1 the manufactured source is
//
//   f = -div(grad T) = 3 pi^2 sin(pi x) sin(pi y) sin(pi z).
//
// The solver is run with the volumetric source f (solver parameter
// `source`) and the exact temperature as Dirichlet data on all six faces
// (`temperature=<expression>`), on uniformly refined structured meshes, for
// both the hypercube (FE_Q) and simplex (FE_SimplexP) paths. The L2 and H1
// errors of the VTU solution are computed against the exact field and the P1
// orders (2 in L2, 1 in H1) are checked.
//
// Usage: verify_mms_heat <output-directory>
//
// The program writes mms_heat_quad.csv / mms_heat_simplex.csv with the
// columns h, l2, h1, order_l2, order_h1 and exits nonzero when a built-in
// tolerance fails.

#include <fem/solvers/heat_transfer.h>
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

double exact_temperature(const mms::Point &p) {
  return std::sin(pi * p[0]) * std::sin(pi * p[1]) * std::sin(pi * p[2]) + p[0];
}

double exact_temperature_derivative(const unsigned int direction, const mms::Point &p) {
  const double sx = std::sin(pi * p[0]);
  const double sy = std::sin(pi * p[1]);
  const double sz = std::sin(pi * p[2]);
  const double cx = std::cos(pi * p[0]);
  const double cy = std::cos(pi * p[1]);
  const double cz = std::cos(pi * p[2]);
  if (direction == 0) {
    return pi * cx * sy * sz + 1.0;
  }
  if (direction == 1) {
    return pi * sx * cy * sz;
  }
  return pi * sx * sy * cz;
}

mms::ExactField exact_temperature_field() {
  mms::ExactField exact;
  exact.n_components = 1;
  exact.value = [](unsigned int, const mms::Point &p) { return exact_temperature(p); };
  exact.derivative = [](unsigned int, const unsigned int direction, const mms::Point &p) {
    return exact_temperature_derivative(direction, p);
  };
  return exact;
}

const char *temperature_expression = "sin(pi*x)*sin(pi*y)*sin(pi*z)+x";
const char *source_expression = "3*pi^2*sin(pi*x)*sin(pi*y)*sin(pi*z)";

/// Solves one level and returns its L2/H1 errors.
mms::ErrorNorms run_level(const unsigned int n, const bool simplex,
                          const std::filesystem::path &output_dir,
                          const std::string &name) {
  const std::string stem = name + "_" + std::to_string(n);
  const std::filesystem::path mesh = output_dir / (stem + ".msh");
  const std::filesystem::path vtu = output_dir / (stem + ".vtu");
  mms::write_unit_box<3>(mesh, n, simplex);

  fem::Study study;
  study.module = fem::ModuleId::thermal;
  study.mesh_path = mesh.string();
  study.materials["domain"] = "thermal_conductivity=1";
  for (const std::string &boundary : mms::unit_box_boundary_names<3>()) {
    study.boundary_conditions[boundary] =
        std::string("temperature=") + temperature_expression;
  }
  study.solver_parameters["degree"] = "1";
  study.solver_parameters["tolerance"] = "1e-12";
  study.solver_parameters["source"] = source_expression;
  study.solver_parameters["output"] = vtu.string();

  fem::HeatTransfer<3> solver;
  solver.prepare(study);
  solver.run();
  check(solver.status() == "solved", stem + ": solver status after run is 'solved'");
  check(solver.iterations() > 0, stem + ": CG took at least one iteration");

  return mms::compute_errors<3>(mms::read_vtu(vtu, 3), "temperature",
                               exact_temperature_field());
}

} // namespace

int main(int argc, char **argv) {
  if (argc != 2) {
    std::cerr << "usage: verify_mms_heat <output-directory>\n";
    return 2;
  }
  const std::filesystem::path output_dir = argv[1];
  std::filesystem::create_directories(output_dir);

  // P1 orders are asymptotic; the finest pair is the meaningful one. The
  // per-pair tolerance below is the one documented in README.md.
  constexpr double order_tolerance = 0.2;
  const std::vector<unsigned int> levels = {4, 8, 16};

  for (const bool simplex : {false, true}) {
    const std::string name = simplex ? "mms_heat_simplex" : "mms_heat_quad";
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
  std::cout << "all heat MMS verification checks passed\n";
  return 0;
}
