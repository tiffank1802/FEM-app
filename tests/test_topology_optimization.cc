#include <fem/optimization/topology_optimization.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>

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
      std::filesystem::temp_directory_path() / "fem_test_topology_optimization.vtu";
  std::filesystem::remove(output_path);

  // Small cantilever, unit-sized cells so the filter radius is easy to read.
  // 24 x 8 cells and 12 updates keep the test fast.
  fem::TopologyOptimizationParameters parameters;
  parameters.cells_x = 24;
  parameters.cells_y = 8;
  parameters.length = 24.0;
  parameters.height = 8.0;
  parameters.volume_fraction = 0.5;
  parameters.penalty = 3.0;
  parameters.filter_radius = 1.5;
  parameters.iterations = 12;
  parameters.output = output_path.string();

  const fem::TopologyOptimizationResult result = fem::run_topology_optimization(parameters);

  check(result.compliance_history.size() == parameters.iterations + 1,
        "one compliance entry per evaluated design");
  check(result.volume_fraction_history.size() == result.compliance_history.size(),
        "one volume fraction entry per evaluated design");
  check(result.compliance_history.front() > 0.0, "baseline compliance is positive");
  check(result.compliance_history.back() < result.compliance_history.front(),
        "compliance decreases from the first to the last iteration");
  check(std::abs(result.volume_fraction_history.back() - parameters.volume_fraction) <= 1e-2,
        "final volume fraction is within 1% of the target");
  check(result.density.size() == parameters.cells_x * parameters.cells_y,
        "one density per active cell");
  for (const double density : result.density) {
    check(std::isfinite(density) && density >= 0.0 && density <= 1.0,
          "densities are finite and in [0, 1]");
  }

  check(std::filesystem::exists(output_path), "VTU file exists");
  check(std::filesystem::file_size(output_path) > 0, "VTU file is not empty");
  const std::string vtu = read_file(output_path);
  check(vtu.find("density") != std::string::npos, "VTU has the density field");
  check(vtu.find("displacement") != std::string::npos, "VTU has the displacement field");

  // Determinism: the same parameters give exactly the same history.
  {
    fem::TopologyOptimizationParameters reproducible = parameters;
    reproducible.iterations = 3;
    reproducible.output =
        (std::filesystem::temp_directory_path() / "fem_test_topology_repro.vtu").string();
    const auto first = fem::run_topology_optimization(reproducible);
    const auto second = fem::run_topology_optimization(reproducible);
    check(first.compliance_history == second.compliance_history,
          "compliance history is reproducible");
    check(first.density == second.density, "final density is reproducible");
  }

  // Invalid parameters are rejected with the parameter name in the message.
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.volume_fraction = 1.5;
    expect_throw([&] { fem::run_topology_optimization(broken); }, "volume_fraction",
                 "volume fraction outside (0, 1)");
  }
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.penalty = 0.5;
    expect_throw([&] { fem::run_topology_optimization(broken); }, "penalty", "penalty below 1");
  }
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.filter_radius = 0.0;
    expect_throw([&] { fem::run_topology_optimization(broken); }, "filter_radius",
                 "non-positive filter radius");
  }
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.iterations = 0;
    expect_throw([&] { fem::run_topology_optimization(broken); }, "iterations", "zero iterations");
  }
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.poisson_ratio = 0.5;
    expect_throw([&] { fem::run_topology_optimization(broken); }, "poisson_ratio",
                 "invalid Poisson ratio");
  }

  return failures == 0 ? 0 : 1;
}
