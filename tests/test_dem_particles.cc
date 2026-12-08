// Verification of the soft-sphere DEM prototype.
//
// Case: 12 spherical particles with random radii in [0.03, 0.05] m fall under
// gravity inside a [0, 0.3]^3 m box. The test checks the particle model
// (radii range, mass from density and volume, initial placement without
// overlap), the dynamics (mechanical energy decreases, overlaps stay bounded,
// particles stay inside the box), determinism for a fixed seed and the VTU
// output written through dealii::Particles::ParticleHandler.

#include <deal.II/base/numbers.h>
#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <fem/dem/dem_simulation.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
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

std::string to_string(const double value) {
  return std::to_string(value);
}

std::string read_file(const std::filesystem::path &path) {
  std::ifstream input(path);
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

fem::DemParameters test_parameters(const std::filesystem::path &output_prefix) {
  fem::DemParameters parameters;
  parameters.particle_count = 12;
  parameters.min_radius = 0.03;
  parameters.max_radius = 0.05;
  parameters.density = 100.0;
  parameters.gravity = 9.81;
  parameters.stiffness = 1.0e5;
  parameters.damping = 20.0;
  parameters.friction = 0.0;
  parameters.time_step = 0.0;
  parameters.end_time = 0.25;
  parameters.output_interval = 200;
  parameters.output_prefix = output_prefix.string();
  parameters.seed = 7;
  return parameters;
}

} // namespace

int main() {
  const double half_length = 0.3;

  dealii::Triangulation<3> triangulation;
  dealii::GridGenerator::subdivided_hyper_rectangle(
      triangulation, {3, 3, 3}, dealii::Point<3>(0.0, 0.0, 0.0),
      dealii::Point<3>(half_length, half_length, half_length));

  const std::filesystem::path temp = std::filesystem::temp_directory_path();
  const fem::DemParameters parameters =
      test_parameters(temp / "fem_test_dem_particles");

  fem::DemSimulation<3> simulation(triangulation, parameters);

  // --- Particle model ------------------------------------------------------
  check(simulation.particle_count() == parameters.particle_count, "particle count");
  check(simulation.status() == "idle", "initial status is idle");
  check(simulation.steps() == 0, "no steps before run()");
  check(simulation.stable_time_step() > 0.0, "stable time step estimate is positive");
  check(std::isfinite(simulation.stable_time_step()), "stable time step estimate is finite");

  const std::vector<double> radii = simulation.radii();
  const std::vector<double> masses = simulation.masses();
  for (std::size_t i = 0; i < radii.size(); ++i) {
    check(radii[i] >= parameters.min_radius && radii[i] <= parameters.max_radius,
          "radius " + to_string(radii[i]) + " is in the requested range");
    const double expected_mass = parameters.density * 4.0 / 3.0 * dealii::numbers::PI *
                                 radii[i] * radii[i] * radii[i];
    check(std::abs(masses[i] - expected_mass) <= 1e-12 * expected_mass,
          "mass follows from density and sphere volume");
  }

  for (const dealii::Point<3> &position : simulation.positions()) {
    for (unsigned int d = 0; d < 3; ++d) {
      check(position[d] >= 0.0 && position[d] <= half_length,
            "initial particle position is inside the box");
    }
  }
  check(simulation.max_overlap() == 0.0, "initial placement has no overlap");
  check(simulation.kinetic_energy() == 0.0, "particles start at rest");
  const double initial_energy = simulation.mechanical_energy();
  check(initial_energy > 0.0, "initial mechanical energy is the gravitational energy");
  check(std::abs(initial_energy - simulation.gravitational_energy()) <= 1e-14 * initial_energy,
        "initial energy equals the gravitational energy");

  // --- Dynamics ------------------------------------------------------------
  simulation.run();
  check(simulation.status() == "finished", "status after run");
  check(simulation.steps() > 0, "the simulation took steps");
  check(std::abs(simulation.simulated_time() - parameters.end_time) <=
            1e-9 * parameters.end_time,
        "simulated time reaches the end time");

  const std::vector<double> &history = simulation.energy_history();
  check(history.size() >= 2, "energy history has at least two samples");
  for (const double energy : history) {
    check(std::isfinite(energy) && energy >= 0.0, "energy stays finite and non-negative");
  }
  check(std::abs(history.front() - initial_energy) <= 1e-12 * initial_energy,
        "energy history starts at the initial energy");
  check(history.back() < history.front(),
        "total mechanical energy decreases over time: " + to_string(history.front()) + " -> " +
            to_string(history.back()));

  const double kinetic = simulation.kinetic_energy();
  const double gravitational = simulation.gravitational_energy();
  const double elastic = simulation.elastic_energy();
  const double total = kinetic + gravitational + elastic;
  check(std::abs(total - simulation.mechanical_energy()) <= 1e-12 * total,
        "mechanical energy is the sum of its parts");

  // The explicit spring-dashpot integration must keep penetrations small.
  const double overlap_tolerance = 0.1 * parameters.min_radius;
  check(simulation.max_overlap_seen() <= overlap_tolerance,
        "maximum overlap " + to_string(simulation.max_overlap_seen()) +
            " stays below " + to_string(overlap_tolerance));

  for (const dealii::Point<3> &position : simulation.positions()) {
    for (unsigned int d = 0; d < 3; ++d) {
      check(position[d] >= -1e-12 && position[d] <= half_length + 1e-12,
            "particle stays inside the box");
    }
  }
  for (const dealii::Tensor<1, 3> &velocity : simulation.velocities()) {
    check(std::isfinite(velocity.norm()), "velocity stays finite");
  }

  // --- VTU output ----------------------------------------------------------
  check(simulation.output_files().size() >= 2, "several VTU files were written");
  const std::filesystem::path first_output = simulation.output_files().front();
  check(std::filesystem::exists(first_output), "the first VTU file exists");
  const std::string vtu = read_file(first_output);
  check(vtu.find("velocity") != std::string::npos, "VTU contains the velocity field");
  check(vtu.find("radius") != std::string::npos, "VTU contains the radius field");
  check(vtu.find("mass") != std::string::npos, "VTU contains the mass field");

  // --- Determinism ---------------------------------------------------------
  fem::DemSimulation<3> repeated(triangulation, parameters);
  repeated.run();
  check(repeated.status() == "finished", "the repeated run finishes");
  const std::vector<dealii::Point<3>> first_positions = simulation.positions();
  const std::vector<dealii::Point<3>> repeated_positions = repeated.positions();
  check(first_positions.size() == repeated_positions.size(), "same particle count");
  bool identical = first_positions.size() == repeated_positions.size();
  for (std::size_t i = 0; identical && i < first_positions.size(); ++i) {
    identical = first_positions[i] == repeated_positions[i];
  }
  check(identical, "the result is deterministic for a fixed seed");

  std::cout << "dem: " << simulation.steps() << " steps of "
            << simulation.stable_time_step() << " s (estimate), energy " << history.front()
            << " -> " << history.back() << " J, max overlap "
            << simulation.max_overlap_seen() << " m, " << simulation.output_files().size()
            << " VTU files\n";

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all DEM checks passed\n";
  return 0;
}
