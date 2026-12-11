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
      std::filesystem::temp_directory_path() / "fem_test_topology_3d.vtu";
  std::filesystem::remove(output_path);

  // Small 3D cantilever, unit-sized cells so the filter radius is easy to
  // read. 12 x 4 x 4 = 192 hexes and 12 updates keep the test fast.
  fem::TopologyOptimizationParameters parameters;
  parameters.cells_x = 12;
  parameters.cells_y = 4;
  parameters.cells_z = 4;
  parameters.length = 12.0;
  parameters.height = 4.0;
  parameters.depth = 4.0;
  parameters.volume_fraction = 0.5;
  parameters.penalty = 3.0;
  parameters.filter_radius = 1.5;
  parameters.iterations = 12;
  parameters.output = output_path.string();

  const fem::TopologyOptimizationResult result = fem::run_topology_optimization_3d(parameters);

  check(result.compliance_history.size() == parameters.iterations + 1,
        "one compliance entry per evaluated design");
  check(result.volume_fraction_history.size() == result.compliance_history.size(),
        "one volume fraction entry per evaluated design");
  check(result.compliance_history.front() > 0.0, "baseline compliance is positive");
  check(result.compliance_history.back() < result.compliance_history.front(),
        "compliance decreases from the first to the last iteration");
  check(std::abs(result.volume_fraction_history.back() - parameters.volume_fraction) <= 1e-2,
        "final volume fraction is within 1% of the target");
  check(result.density.size() == parameters.cells_x * parameters.cells_y * parameters.cells_z,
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
  check(vtu.find("Name=\"displacement\" NumberOfComponents=\"3\"") != std::string::npos,
        "displacement is a 3-component vector field");
  // Hexahedral Q1 cells have eight vertices, so the point count distinguishes
  // the 3D mesh from a 2D quad mesh with four vertices per cell.
  const unsigned int cells = parameters.cells_x * parameters.cells_y * parameters.cells_z;
  check(vtu.find("NumberOfCells=\"" + std::to_string(cells) + "\"") != std::string::npos,
        "VTU has one cell per active hexahedron");
  check(vtu.find("NumberOfPoints=\"" + std::to_string(8 * cells) + "\"") != std::string::npos,
        "VTU hexahedral mesh has eight vertices per cell");

  // Determinism: the same parameters give exactly the same history.
  {
    fem::TopologyOptimizationParameters reproducible = parameters;
    reproducible.iterations = 3;
    reproducible.output =
        (std::filesystem::temp_directory_path() / "fem_test_topology_3d_repro.vtu").string();
    const auto first = fem::run_topology_optimization_3d(reproducible);
    const auto second = fem::run_topology_optimization_3d(reproducible);
    check(first.compliance_history == second.compliance_history,
          "compliance history is reproducible");
    check(first.density == second.density, "final density is reproducible");
  }

  // Invalid parameters are rejected with the parameter name in the message.
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.volume_fraction = 1.5;
    expect_throw([&] { fem::run_topology_optimization_3d(broken); }, "volume_fraction",
                 "volume fraction outside (0, 1)");
  }
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.penalty = 0.5;
    expect_throw([&] { fem::run_topology_optimization_3d(broken); }, "penalty", "penalty below 1");
  }
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.cells_z = 0;
    expect_throw([&] { fem::run_topology_optimization_3d(broken); }, "cells_z", "zero cells in z");
  }
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.depth = 0.0;
    expect_throw([&] { fem::run_topology_optimization_3d(broken); }, "depth", "non-positive depth");
  }
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.filter_radius = 0.0;
    expect_throw([&] { fem::run_topology_optimization_3d(broken); }, "filter_radius",
                 "non-positive filter radius");
  }
  {
    fem::TopologyOptimizationParameters broken = parameters;
    broken.poisson_ratio = 0.5;
    expect_throw([&] { fem::run_topology_optimization_3d(broken); }, "poisson_ratio",
                 "invalid Poisson ratio");
  }

  return failures == 0 ? 0 : 1;
}
