// Verification of the Yee-grid FDTD engine.
//
// The tests check the 1D physics against closed forms: the wave speed in a
// homogeneous medium against c = 1/sqrt(eps0 mu0), the normal-incidence
// reflection at a dielectric interface against the Fresnel coefficient, and
// the residual reflection of the absorbing layer. Stability is checked over
// many steps in 1D and 2D, and invalid inputs are rejected.

#include <fem/fdtd/fdtd.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int failures = 0;

void check(bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

template <typename Exception = std::exception>
void check_throws(const std::function<void()> &action, const std::string &what) {
  try {
    action();
  } catch (const Exception &) {
    return;
  }
  std::cerr << "FAIL: " << what << " (no exception was thrown)\n";
  ++failures;
}

std::string to_string(double value) { return std::to_string(value); }

/// One peak of a sampled signal, with its position refined by a parabola.
struct Peak {
  std::size_t index = 0;
  double time = 0.0;
  double amplitude = 0.0;
};

/// Largest magnitude in [begin, end) and its interpolated time.
Peak find_peak(const std::vector<double> &samples, double dt, std::size_t begin,
               std::size_t end) {
  end = std::min(end, samples.size());
  begin = std::min(begin, end);
  Peak peak;
  double best = -1.0;
  for (std::size_t i = begin; i < end; ++i) {
    const double magnitude = std::abs(samples[i]);
    if (magnitude > best) {
      best = magnitude;
      peak.index = i;
    }
  }
  peak.amplitude = std::max(best, 0.0);
  double offset = 0.0;
  if (peak.index > 0 && peak.index + 1 < samples.size()) {
    const double y0 = std::abs(samples[peak.index - 1]);
    const double y1 = std::abs(samples[peak.index]);
    const double y2 = std::abs(samples[peak.index + 1]);
    const double curvature = y0 - 2.0 * y1 + y2;
    if (curvature != 0.0) {
      offset = 0.5 * (y0 - y2) / curvature;
    }
  }
  peak.time = (static_cast<double>(peak.index) + offset) * dt;
  return peak;
}

bool all_finite(const std::vector<double> &values) {
  return std::all_of(values.begin(), values.end(),
                     [](double value) { return std::isfinite(value); });
}

double max_abs(const std::vector<double> &values) {
  double result = 0.0;
  for (const double value : values) {
    result = std::max(result, std::abs(value));
  }
  return result;
}

fem::FdtdParameters absorbing_parameters(double courant = 0.5) {
  fem::FdtdParameters parameters;
  parameters.courant = courant;
  parameters.boundary = fem::FdtdBoundary::pml;
  parameters.pml_layers = 16;
  parameters.pml_order = 3.0;
  parameters.pml_target_reflection = 1e-6;
  return parameters;
}

} // namespace

int main() {
  const double c0 =
      1.0 / std::sqrt(fem::vacuum_permittivity * fem::vacuum_permeability);

  // --- 1D wave speed in vacuum ---------------------------------------------
  {
    const std::size_t cells = 400;
    const double dx = 1.0;
    fem::Fdtd1D simulation(cells, dx, absorbing_parameters(0.5));
    const double dt = simulation.time_step();

    check(simulation.cells() == cells, "the 1D grid keeps its cell count");
    check(simulation.e_field().size() == cells + 1, "E has one value per node");
    check(simulation.h_field().size() == cells, "H has one value per cell");
    check(dt > 0.0 && std::isfinite(dt), "the time step is positive and finite");

    fem::GaussianPulse pulse;
    pulse.amplitude = 1.0;
    pulse.tau = 25.0 * dt;
    pulse.t0 = 5.0 * pulse.tau;
    simulation.add_gaussian_source(50, pulse);

    const std::size_t probe_a = 150;
    const std::size_t probe_b = 300;
    std::vector<double> samples_a;
    std::vector<double> samples_b;
    for (std::size_t step = 0; step < 700; ++step) {
      simulation.step();
      samples_a.push_back(simulation.e_field()[probe_a]);
      samples_b.push_back(simulation.e_field()[probe_b]);
    }

    const Peak a = find_peak(samples_a, dt, 0, samples_a.size());
    const Peak b = find_peak(samples_b, dt, 0, samples_b.size());
    check(b.time > a.time, "the pulse reaches the farther probe later");
    const double speed = static_cast<double>(probe_b - probe_a) * dx / (b.time - a.time);
    check(std::abs(speed - c0) / c0 < 0.01,
          "1D wave speed " + to_string(speed) + " m/s is within 1% of c = " +
              to_string(c0) + " m/s");
    std::cout << "1D wave speed: " << speed << " m/s (c = " << c0 << " m/s, error "
              << 100.0 * std::abs(speed - c0) / c0 << "%)\n";
  }

  // --- Fresnel reflection at a dielectric interface ------------------------
  {
    const std::size_t cells = 800;
    const double dx = 1.0;
    fem::Fdtd1D simulation(cells, dx, absorbing_parameters(0.4));

    std::vector<double> eps(cells, 1.0);
    for (std::size_t i = 400; i < cells; ++i) {
      eps[i] = 4.0; // n = 2 against vacuum
    }
    simulation.set_eps_r(eps);
    const double dt = simulation.time_step();

    fem::GaussianPulse pulse;
    pulse.amplitude = 1.0;
    pulse.tau = 50.0 * dt;
    pulse.t0 = 5.0 * pulse.tau;
    simulation.add_gaussian_source(100, pulse);

    const std::size_t probe = 250;
    std::vector<double> samples;
    for (std::size_t step = 0; step < 2800; ++step) {
      simulation.step();
      samples.push_back(simulation.e_field()[probe]);
    }

    // Vacuum speed is 0.2 cells per step (courant 0.4, n_max 2): the incident
    // pulse crosses 150 cells in ~750 steps, the interface reflection needs
    // another ~1500 steps for the 300-cell round trip.
    const Peak incident = find_peak(samples, dt, 400, 1100);
    const Peak reflected = find_peak(samples, dt, 1800, 2600);
    const double measured = reflected.amplitude / incident.amplitude;
    const double expected = std::abs((1.0 - 2.0) / (1.0 + 2.0)); // 1/3

    check(incident.amplitude > 0.1, "the incident pulse reaches the probe");
    check(std::abs(measured - expected) / expected <= 0.05,
          "Fresnel reflection " + to_string(measured) + " is within 5% of " +
              to_string(expected));
    std::cout << "Fresnel reflection: measured " << measured << ", expected "
              << expected << " (error " << 100.0 * std::abs(measured - expected) / expected
              << "%)\n";
  }

  // --- Absorbing boundary ---------------------------------------------------
  {
    const std::size_t cells = 400;
    const double dx = 1.0;
    fem::Fdtd1D simulation(cells, dx, absorbing_parameters(0.5));
    const double dt = simulation.time_step();

    fem::GaussianPulse pulse;
    pulse.amplitude = 1.0;
    pulse.tau = 25.0 * dt;
    pulse.t0 = 5.0 * pulse.tau;
    simulation.add_gaussian_source(200, pulse);

    const std::size_t probe = 260;
    std::vector<double> samples;
    for (std::size_t step = 0; step < 1400; ++step) {
      simulation.step();
      samples.push_back(simulation.e_field()[probe]);
    }

    // The incident pulse passes the probe after ~120 steps; the window after
    // 350 steps only contains what came back from the absorbing edges.
    const Peak incident = find_peak(samples, dt, 0, 300);
    const Peak reflected = find_peak(samples, dt, 350, 1400);
    const double ratio = reflected.amplitude / incident.amplitude;
    check(incident.amplitude > 0.1, "the incident pulse reaches the probe");
    check(ratio < 0.01,
          "absorbing boundary reflects " + to_string(100.0 * ratio) +
              "% of the incident amplitude, below 1%");
    std::cout << "Absorbing boundary reflection: " << 100.0 * ratio << "%\n";
  }

  // --- Stability -----------------------------------------------------------------
  {
    // Non-uniform materials and a long run: the fields must stay finite.
    const std::size_t cells = 200;
    fem::FdtdParameters parameters = absorbing_parameters(0.5);
    fem::Fdtd1D simulation(cells, 1.0, parameters);
    std::vector<double> eps(cells);
    std::vector<double> mu(cells);
    for (std::size_t i = 0; i < cells; ++i) {
      eps[i] = 1.0 + 0.5 * static_cast<double>(i % 5);
      mu[i] = 1.0 + 0.25 * static_cast<double>(i % 3);
    }
    simulation.set_materials(eps, mu);

    fem::GaussianPulse pulse;
    pulse.amplitude = 1.0;
    pulse.tau = 20.0 * simulation.time_step();
    pulse.t0 = 5.0 * pulse.tau;
    simulation.add_gaussian_source(100, pulse);
    simulation.run(5000);

    check(simulation.steps() == 5000, "the 1D run takes the requested steps");
    check(all_finite(simulation.e_field()) && all_finite(simulation.h_field()),
          "1D fields stay finite over 5000 steps");
    check(max_abs(simulation.e_field()) < 10.0,
          "1D fields stay bounded over 5000 steps");

    const std::string csv = simulation.field_csv();
    check(csv.find("x,E") != std::string::npos, "the 1D snapshot has an E table");
    check(csv.find("x,H") != std::string::npos, "the 1D snapshot has an H table");
  }

  // --- 2D stability --------------------------------------------------------
  {
    const std::size_t nx = 60;
    const std::size_t ny = 50;
    const double dx = 1.0;
    const double dy = 0.8;
    fem::Fdtd2D simulation(nx, ny, dx, dy, absorbing_parameters(0.5));
    check(simulation.cells_x() == nx && simulation.cells_y() == ny,
          "the 2D grid keeps its cell counts");
    check(simulation.e_z_field().size() == (nx + 1) * (ny + 1),
          "E_z has one value per node");
    check(simulation.h_x_field().size() == (nx + 1) * ny,
          "H_x has one value per horizontal edge");
    check(simulation.h_y_field().size() == nx * (ny + 1),
          "H_y has one value per vertical edge");

    fem::GaussianPulse pulse;
    pulse.amplitude = 1.0;
    pulse.tau = 20.0 * simulation.time_step();
    pulse.t0 = 5.0 * pulse.tau;
    simulation.add_gaussian_source(nx / 2, ny / 2, pulse);
    simulation.run(3000);

    check(all_finite(simulation.e_z_field()) && all_finite(simulation.h_x_field()) &&
              all_finite(simulation.h_y_field()),
          "2D fields stay finite over 3000 steps");
    check(max_abs(simulation.e_z_field()) < 10.0,
          "2D fields stay bounded over 3000 steps");
    check(max_abs(simulation.e_z_field()) > 0.0, "the 2D source radiates");

    const std::string csv = simulation.field_csv();
    check(csv.find("E_z") != std::string::npos, "the 2D snapshot has an E_z table");
    check(csv.find("H_x") != std::string::npos, "the 2D snapshot has an H_x table");
    check(csv.find("H_y") != std::string::npos, "the 2D snapshot has an H_y table");
  }

  // --- Error cases ---------------------------------------------------------
  {
    check_throws<std::invalid_argument>(
        [] { fem::Fdtd1D simulation(0, 1.0); }, "a 1D grid without cells is rejected");
    check_throws<std::invalid_argument>(
        [] { fem::Fdtd1D simulation(10, 0.0); }, "a zero cell size is rejected");

    for (const double courant : {0.0, -0.5, 1.5}) {
      fem::FdtdParameters parameters;
      parameters.courant = courant;
      check_throws<std::invalid_argument>(
          [parameters] { fem::Fdtd1D simulation(20, 1.0, parameters); },
          "an invalid Courant factor " + to_string(courant) + " is rejected");
    }

    fem::FdtdParameters bad_layers;
    bad_layers.pml_order = 0.0;
    check_throws<std::invalid_argument>(
        [bad_layers] { fem::Fdtd1D simulation(20, 1.0, bad_layers); },
        "a non-positive PML order is rejected");

    fem::FdtdParameters bad_reflection;
    bad_reflection.pml_target_reflection = 1.0;
    check_throws<std::invalid_argument>(
        [bad_reflection] { fem::Fdtd1D simulation(20, 1.0, bad_reflection); },
        "a PML target reflection of one is rejected");

    fem::Fdtd1D simulation(50, 1.0);

    std::vector<double> wrong_size(40, 1.0);
    check_throws<std::invalid_argument>(
        [&] { simulation.set_eps_r(wrong_size); },
        "a material array of the wrong size is rejected");

    std::vector<double> negative(50, 1.0);
    negative[10] = -1.0;
    check_throws<std::invalid_argument>(
        [&] { simulation.set_eps_r(negative); }, "negative permittivity is rejected");

    std::vector<double> zero_mu(50, 1.0);
    zero_mu[3] = 0.0;
    check_throws<std::invalid_argument>(
        [&] { simulation.set_mu_r(zero_mu); }, "zero permeability is rejected");

    fem::GaussianPulse pulse;
    pulse.tau = 0.0;
    check_throws<std::invalid_argument>(
        [&] { simulation.add_gaussian_source(10, pulse); },
        "a zero pulse width is rejected");

    fem::GaussianPulse good_pulse;
    good_pulse.tau = 1.0;
    check_throws<std::invalid_argument>(
        [&] { simulation.add_gaussian_source(51, good_pulse); },
        "a source node outside the grid is rejected");

    simulation.step();
    check_throws<std::logic_error>(
        [&] { simulation.set_eps_r(std::vector<double>(50, 2.0)); },
        "materials cannot change after stepping");

    check_throws<std::invalid_argument>(
        [] { fem::Fdtd2D simulation(0, 10, 1.0, 1.0); },
        "a 2D grid without cells is rejected");
    check_throws<std::invalid_argument>(
        [] { fem::Fdtd2D simulation(10, 10, 1.0, -1.0); },
        "a negative 2D cell size is rejected");

    fem::Fdtd2D simulation_2d(10, 10, 1.0, 1.0);
    std::vector<double> negative_2d(100, 1.0);
    negative_2d[0] = -2.0;
    check_throws<std::invalid_argument>(
        [&] { simulation_2d.set_eps_r(negative_2d); },
        "negative 2D permittivity is rejected");
    check_throws<std::invalid_argument>(
        [&] { simulation_2d.add_gaussian_source(11, 0, good_pulse); },
        "a 2D source node outside the grid is rejected");
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all FDTD checks passed\n";
  return 0;
}
