#include <fem/optimization/shape_optimization.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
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

} // namespace

int main() {
  const std::filesystem::path output_path =
      std::filesystem::temp_directory_path() / "fem_test_shape_optimization.vtu";
  std::filesystem::remove(output_path);

  // Plate with a hole, pulled on the right edge: a few Fourier modes and
  // enough steps to show a compliance decrease while staying cheap.
  fem::ShapeOptimizationParameters parameters;
  parameters.mesh_refinements = 2;
  parameters.design_modes = 2;
  parameters.iterations = 6;
  parameters.initial_step = 0.05;
  parameters.output = output_path.string();

  const fem::ShapeOptimizationResult result = fem::run_shape_optimization(parameters);

  // Histories: the initial design plus the accepted steps.
  check(result.compliance_history.size() == result.volume_history.size(),
        "one volume entry per compliance entry");
  check(result.compliance_history.size() == result.min_jacobian_history.size(),
        "one jacobian entry per compliance entry");
  check(result.compliance_history.size() == result.design_history.size(),
        "one design per compliance entry");
  check(result.compliance_history.size() >= 2, "at least one optimization step was accepted");
  check(result.compliance_history.front() > 0.0, "initial compliance is positive");
  check(result.compliance_history.back() < result.compliance_history.front(),
        "compliance decreases from the first to the last design");
  for (unsigned int i = 1; i < result.compliance_history.size(); ++i) {
    check(result.compliance_history[i] <= result.compliance_history[i - 1] * (1.0 + 1e-12),
          "compliance never increases");
  }

  // Volume constraint: the solid area stays at its initial value.
  const double target_area = result.volume_history.front();
  for (const double area : result.volume_history) {
    check(std::abs(area - target_area) <= 1e-6 * target_area,
          "solid area stays within 1e-6 relative of the target");
  }

  // No inverted cells at any recorded design.
  for (const double jacobian : result.min_jacobian_history) {
    check(std::isfinite(jacobian) && jacobian > 0.0,
          "every recorded design has a positive mapping determinant");
  }

  // Design variables stay in their box and the final design is the last
  // recorded one.
  check(result.design == result.design_history.back(), "final design is the last history entry");
  for (const double value : result.design) {
    check(std::isfinite(value) && std::abs(value) <= parameters.max_design_change + 1e-12,
          "design variables stay within their bounds");
  }
  // One variable per Fourier mode and a design that moved away from the
  // initial circular hole.
  check(result.design.size() == 1 + 2 * parameters.design_modes, "one variable per Fourier mode");
  double design_norm = 0.0;
  for (const double value : result.design) {
    design_norm += value * value;
  }
  check(std::sqrt(design_norm) > 1e-3, "the final design differs from the initial hole");

  // VTU of the deformed shape with the displacement and the design update.
  check(std::filesystem::exists(output_path), "VTU file exists");
  check(std::filesystem::file_size(output_path) > 0, "VTU file is not empty");
  const std::string vtu = read_file(output_path);
  check(vtu.find("displacement") != std::string::npos, "VTU has the displacement field");
  check(vtu.find("design_update") != std::string::npos, "VTU has the design update field");

  // Determinism: the same parameters give exactly the same history.
  {
    fem::ShapeOptimizationParameters reproducible = parameters;
    reproducible.iterations = 2;
    reproducible.output =
        (std::filesystem::temp_directory_path() / "fem_test_shape_repro.vtu").string();
    const auto first = fem::run_shape_optimization(reproducible);
    const auto second = fem::run_shape_optimization(reproducible);
    check(first.compliance_history == second.compliance_history,
          "compliance history is reproducible");
    check(first.volume_history == second.volume_history, "volume history is reproducible");
    check(first.design == second.design, "final design is reproducible");
  }

  // Invalid parameters are rejected with the parameter name in the message.
  {
    fem::ShapeOptimizationParameters broken = parameters;
    broken.hole_radius = 20.0; // does not fit the plate
    expect_throw([&] { fem::run_shape_optimization(broken); }, "hole_radius",
                 "hole larger than the plate");
  }
  {
    fem::ShapeOptimizationParameters broken = parameters;
    broken.poisson_ratio = 0.5;
    expect_throw([&] { fem::run_shape_optimization(broken); }, "poisson_ratio",
                 "invalid Poisson ratio");
  }
  {
    fem::ShapeOptimizationParameters broken = parameters;
    broken.iterations = 0;
    expect_throw([&] { fem::run_shape_optimization(broken); }, "iterations", "zero iterations");
  }
  {
    fem::ShapeOptimizationParameters broken = parameters;
    broken.fd_step = 0.0;
    expect_throw([&] { fem::run_shape_optimization(broken); }, "fd_step",
                 "zero finite-difference step");
  }
  {
    fem::ShapeOptimizationParameters broken = parameters;
    broken.max_design_change = 1.0;
    expect_throw([&] { fem::run_shape_optimization(broken); }, "max_design_change",
                 "design bound outside (0, 1)");
  }

  return failures == 0 ? 0 : 1;
}
