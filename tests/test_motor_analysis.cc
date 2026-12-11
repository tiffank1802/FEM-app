#include <fem/solvers/motor_analysis.h>

#include <deal.II/base/numbers.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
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

/// Checks @p value against @p expected with a relative tolerance.
void check_close(const double value, const double expected, const double tolerance,
                 const std::string &what) {
  const double scale = std::max(std::abs(expected), 1e-300);
  if (!(std::abs(value - expected) <= tolerance * scale)) {
    std::cerr << "FAIL: " << what << ": got " << value << ", expected " << expected
              << " (relative tolerance " << tolerance << ")\n";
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

/// Values of the VTU <DataArray> called @p name (A_z, B_magnitude, ...).
std::vector<double> parse_data_array(const std::string &vtu, const std::string &name) {
  const std::string needle = "Name=\"" + name + "\"";
  const auto name_position = vtu.find(needle);
  if (name_position == std::string::npos) {
    throw std::runtime_error("VTU has no data array named '" + name + "'");
  }
  const auto content_begin = vtu.find('>', name_position);
  const auto content_end = vtu.find("</DataArray>", content_begin);
  if (content_begin == std::string::npos || content_end == std::string::npos) {
    throw std::runtime_error("VTU data array '" + name + "' is truncated");
  }

  std::istringstream stream(vtu.substr(content_begin + 1, content_end - content_begin - 1));
  std::vector<double> values;
  double value = 0.0;
  while (stream >> value) {
    values.push_back(value);
  }
  return values;
}

/// Coordinates of the VTU <Points> array, three components per point.
std::vector<double> parse_points(const std::string &vtu) {
  const auto points_begin = vtu.find("<Points>");
  const auto array_begin =
      points_begin == std::string::npos ? points_begin : vtu.find("<DataArray", points_begin);
  if (array_begin == std::string::npos) {
    throw std::runtime_error("VTU has no <Points> data array");
  }
  const auto content_begin = vtu.find('>', array_begin);
  const auto content_end = vtu.find("</DataArray>", content_begin);
  if (content_begin == std::string::npos || content_end == std::string::npos) {
    throw std::runtime_error("VTU <Points> data array is truncated");
  }

  std::istringstream stream(vtu.substr(content_begin + 1, content_end - content_begin - 1));
  std::vector<double> values;
  double value = 0.0;
  while (stream >> value) {
    values.push_back(value);
  }
  return values;
}

/// The slotless machine of the test, in SI units.
///
/// Magnet of radius Rm and remanence Br inside a stator bore Rs, sinusoidal
/// current sheet K0 = N I / (2 Rs) on the bore. The analytical magnetostatic
/// field of this cross-section gives the Maxwell torque
///
///   T(alpha) = -T_peak cos(alpha),
///   T_peak = 2 pi K0 Br Rm^2 / D,  D = mu_r,m (1 - s) + 1 + s,
///   s = (Rm/Rs)^2,
///
/// for a magnet of relative permeability mu_r,m rotated by alpha. The thermal
/// resistance of the stator ring with uniform generation, an insulated bore and
/// a fixed outer temperature is
///
///   R_th = [(R_out^2 - Rs^2) - 2 Rs^2 ln(R_out/Rs)] / (4 k pi (R_out^2 - Rs^2)).
struct Machine {
  static constexpr double magnet_radius = 0.04;  // m
  static constexpr double bore_radius = 0.05;    // m
  static constexpr double outer_radius = 0.06;   // m
  static constexpr double remanence = 1.0;       // T
  static constexpr double current = 1000.0;      // A
  static constexpr unsigned int turns = 20;
  static constexpr double resistivity = 1.7e-8;  // ohm m
  static constexpr double winding_thickness = 1e-3;  // m
  static constexpr double conductivity = 2.0;    // W/m/K

  static double current_sheet() { return turns * current / (2.0 * bore_radius); }

  static double peak_torque(const double magnet_mu_r = 1.0) {
    const double s = (magnet_radius / bore_radius) * (magnet_radius / bore_radius);
    const double d = magnet_mu_r * (1.0 - s) + 1.0 + s;
    return 2.0 * dealii::numbers::PI * current_sheet() * remanence *
           magnet_radius * magnet_radius / d;
  }

  static double torque(const double alpha, const double magnet_mu_r = 1.0) {
    return -peak_torque(magnet_mu_r) * std::cos(alpha);
  }

  static double copper_loss() {
    return resistivity * current * current * turns * turns / winding_thickness;
  }

  static double thermal_resistance(const double k = conductivity) {
    const double inner = bore_radius;
    const double outer = outer_radius;
    const double bracket =
        (outer * outer - inner * inner) - 2.0 * inner * inner * std::log(outer / inner);
    return bracket / (4.0 * k * dealii::numbers::PI * (outer * outer - inner * inner));
  }
};

/// The study of the test case: SI parameters, P2 triangles and 128 sectors.
fem::Study base_study() {
  fem::Study study;
  study.module = fem::ModuleId::multiphysics;
  study.materials["magnet"] = "relative_permeability=1";
  study.materials["stator"] = "thermal_conductivity=2 W/m/K";
  study.solver_parameters["magnet_remanence"] = "1";
  study.solver_parameters["magnet_radius"] = "0.04";
  study.solver_parameters["air_gap_radius"] = "0.05";
  study.solver_parameters["outer_radius"] = "0.06";
  study.solver_parameters["stator_current"] = "1000";
  study.solver_parameters["turns"] = "20";
  study.solver_parameters["resistivity"] = "1.7e-8";
  study.solver_parameters["winding_thickness"] = "1e-3";
  study.solver_parameters["cooling_temperature"] = "300";
  study.solver_parameters["degree"] = "2";
  study.solver_parameters["mesh_sectors"] = "256";
  study.solver_parameters["tolerance"] = "1e-10";
  study.solver_parameters["torque_samples"] = "720";
  return study;
}

/// Summary of one motor run.
struct Outcome {
  double torque = 0.0;
  double copper_loss = 0.0;
  double thermal_resistance = 0.0;
  double max_temperature = 0.0;
};

/// Runs one motor study and returns its summary.
Outcome run_motor(const fem::Study &study) {
  fem::MotorAnalysis<2> backend;
  backend.prepare(study);
  backend.run();
  return {backend.torque(), backend.copper_loss(), backend.thermal_resistance(),
          backend.max_temperature()};
}

/// Checks the VTU written by a run: every field exists, A_z vanishes on the
/// outer boundary, the temperature peak matches the backend and the torque
/// density is only nonzero in the air gap.
void check_vtu(const std::filesystem::path &vtu_path,
               const fem::MotorAnalysis<2> &backend) {
  check(std::filesystem::exists(vtu_path), "VTU file exists");
  if (!std::filesystem::exists(vtu_path)) {
    return;
  }
  check(std::filesystem::file_size(vtu_path) > 0, "VTU file is not empty");

  const std::string vtu = read_file(vtu_path);
  const std::vector<double> points = parse_points(vtu);
  const std::vector<double> potential = parse_data_array(vtu, "A_z");
  const std::vector<double> flux_density = parse_data_array(vtu, "B_magnitude");
  const std::vector<double> torque_density = parse_data_array(vtu, "torque_density");
  const std::vector<double> temperature = parse_data_array(vtu, "temperature");
  check(!points.empty(), "VTU has points");
  check(points.size() == 3 * potential.size(), "one 3d point per A_z value");
  check(points.size() == 3 * flux_density.size(), "one 3d point per |B| value");
  check(points.size() == 3 * torque_density.size(), "one 3d point per torque density");
  check(points.size() == 3 * temperature.size(), "one 3d point per temperature");

  const auto radius = [&points](const std::size_t i) {
    return std::hypot(points[3 * i], points[3 * i + 1]);
  };

  // A_z = 0 on the outer boundary (the ideal yoke).
  double max_boundary_potential = 0.0;
  for (std::size_t i = 0; i < potential.size(); ++i) {
    if (radius(i) > Machine::outer_radius - 1e-9) {
      max_boundary_potential = std::max(max_boundary_potential, std::abs(potential[i]));
    }
  }
  check(max_boundary_potential < 1e-12, "A_z vanishes on the outer boundary");

  // The temperature peak of the VTU matches the backend (the patch points
  // sample the same finite element field, up to the outer boundary layer).
  double vtu_max_temperature = -1e300;
  for (std::size_t i = 0; i < temperature.size(); ++i) {
    if (radius(i) > Machine::bore_radius - 1e-9) {
      vtu_max_temperature = std::max(vtu_max_temperature, temperature[i]);
    }
  }
  check_close(vtu_max_temperature, backend.max_temperature(), 1e-4,
              "VTU peak temperature matches the backend");

  // The torque density is only defined in the air gap. Patch points on the
  // region boundaries are ambiguous (chord midpoints lie slightly inside the
  // neighbouring region), so a 0.1% band around Rm and Rs is skipped.
  const double band = 1e-3;
  std::size_t nonzero_gap_values = 0;
  bool zero_outside_gap = true;
  for (std::size_t i = 0; i < torque_density.size(); ++i) {
    const double r = radius(i);
    if (r > Machine::magnet_radius * (1.0 + band) &&
        r < Machine::bore_radius * (1.0 - band)) {
      if (torque_density[i] != 0.0) {
        ++nonzero_gap_values;
      }
    } else if (r < Machine::magnet_radius * (1.0 - band) ||
               r > Machine::bore_radius * (1.0 + band)) {
      zero_outside_gap = zero_outside_gap && torque_density[i] == 0.0;
    }
  }
  check(nonzero_gap_values > 0, "torque density is nonzero in the air gap");
  check(zero_outside_gap, "torque density vanishes outside the air gap");
}

} // namespace

int main() {
  const std::filesystem::path temp = std::filesystem::temp_directory_path();
  const std::filesystem::path vtu = temp / "fem_test_motor_analysis.vtu";

  fem::Study study = base_study();
  study.solver_parameters["output"] = vtu.string();

  // --- One full run: backend metadata, torque, copper loss and temperature.
  //
  // Tolerances: P2 triangles on 256 sectors give a torque within ~0.5% of the
  // analytical slotless model and a thermal resistance within ~1% of the
  // analytical annular solution, so the checks use 3% and 5% with margin for
  // other mesh resolutions.
  {
    fem::MotorAnalysis<2> backend;
    check(backend.info().id == "dealii-motor-analysis", "backend id");
    check(backend.info().engine == "dealii", "backend engine");
    check(backend.info().supports(fem::ModuleId::multiphysics),
          "backend supports multiphysics");
    check(backend.info().supports(fem::ModuleId::electromagnetics),
          "backend supports electromagnetics");
    check(backend.info().supports(fem::ModuleId::thermal), "backend supports thermal");
    check(backend.status() == "idle", "initial status is idle");

    backend.prepare(study);
    check(backend.status() == "prepared", "status after prepare");
    backend.run();
    check(backend.status() == "solved", "status after run");
    check(backend.iterations() > 0, "the magnetostatic CG took at least one iteration");
    check(backend.iterations() < 5000, "the magnetostatic CG converged");
    check(backend.thermal_iterations() > 0, "the thermal CG took at least one iteration");
    check(backend.output_path() == vtu.string(), "backend reports the VTU path");

    // Torque at rotor angle 0: -T_peak, constant over the probe circles.
    const double expected = Machine::torque(0.0);
    check(backend.probe_radii().size() == 5, "five probe circles");
    check(backend.torque_per_radius().size() == 5, "one torque per probe circle");
    double min_torque = backend.torque_per_radius().front();
    double max_torque = backend.torque_per_radius().front();
    for (const double torque : backend.torque_per_radius()) {
      min_torque = std::min(min_torque, torque);
      max_torque = std::max(max_torque, torque);
    }
    check((max_torque - min_torque) < 0.01 * std::abs(backend.torque()),
          "the Maxwell torque is the same on every probe circle: [" +
              std::to_string(min_torque) + ", " + std::to_string(max_torque) + "]");
    check_close(backend.torque(), expected, 0.03,
                "torque at rotor angle 0 against the analytical slotless model");

    // Copper loss and temperature rise.
    check_close(backend.copper_loss(), Machine::copper_loss(), 1e-12,
                "copper loss I^2 R");
    check_close(backend.cooling_temperature(), 300.0, 0.0, "cooling temperature");
    check(backend.max_temperature() > backend.cooling_temperature(),
          "the stator heats up");
    check_close(backend.thermal_resistance(), Machine::thermal_resistance(), 0.05,
                "thermal resistance against the analytical stator ring");

    check_vtu(vtu, backend);
  }

  // --- Rotor angle sweep: periodicity, sign change and mean torque.
  {
    constexpr unsigned int samples = 24;
    std::vector<double> torques(samples + 1);
    for (unsigned int k = 0; k <= samples; ++k) {
      fem::Study swept = base_study();
      swept.solver_parameters.erase("output");
      const double angle = 2.0 * dealii::numbers::PI * k / samples;
      swept.solver_parameters["rotor_angle"] = std::to_string(angle);
      torques[k] = run_motor(swept).torque;
    }

    check_close(torques[samples], torques[0], 1e-6,
                "torque is periodic with 2 pi");
    for (unsigned int k = 0; k < samples; ++k) {
      // Absolute tolerance scaled by the peak torque: the analytical torque
      // vanishes at a quarter turn, where a relative tolerance is meaningless.
      const double expected = Machine::torque(2.0 * dealii::numbers::PI * k / samples);
      if (std::abs(torques[k] - expected) > 0.03 * Machine::peak_torque()) {
        std::cerr << "FAIL: torque at sweep angle " << k << ": got " << torques[k]
                  << ", expected " << expected << '\n';
        ++failures;
      }
    }

    // T(alpha + pi) = -T(alpha): the magnet flips, the current sheet does not.
    for (unsigned int k = 0; k < samples / 2; ++k) {
      const double sum = torques[k] + torques[k + samples / 2];
      check(std::abs(sum) < 0.01 * Machine::peak_torque(),
            "torque changes sign after half a turn");
    }

    // Continuous sign change: adjacent samples differ by at most the slope of
    // the analytical curve, and the torque crosses zero.
    bool crosses_zero = false;
    double max_step = 0.0;
    for (unsigned int k = 0; k < samples; ++k) {
      max_step = std::max(max_step, std::abs(torques[k + 1] - torques[k]));
      crosses_zero = crosses_zero || (torques[k] > 0.0 && torques[k + 1] < 0.0) ||
                     (torques[k] < 0.0 && torques[k + 1] > 0.0);
    }
    check(crosses_zero, "the torque changes sign over one revolution");
    check(max_step < 0.35 * Machine::peak_torque(),
          "the torque is continuous over the sweep");

    // Mean of |T| over one revolution: (2/pi) T_peak for |T_peak cos|. The
    // signed mean is zero by the T(alpha + pi) = -T(alpha) symmetry, so the
    // absolute mean is the meaningful scalar of the torque curve.
    double mean_absolute = 0.0;
    for (unsigned int k = 0; k < samples; ++k) {
      mean_absolute += std::abs(torques[k]);
    }
    mean_absolute /= samples;
    check_close(mean_absolute, 2.0 / dealii::numbers::PI * Machine::peak_torque(), 0.03,
                "mean torque over one revolution against the analytical model");
  }

  // --- The thermal conductivity solver parameter overrides the material card.
  {
    fem::Study overridden = base_study();
    overridden.solver_parameters.erase("output");
    overridden.solver_parameters["thermal_conductivity"] = "1";
    const Outcome outcome = run_motor(overridden);
    check_close(outcome.thermal_resistance, Machine::thermal_resistance(1.0), 0.05,
                "thermal resistance with k = 1 W/m/K");
    check_close(outcome.thermal_resistance,
                2.0 * Machine::thermal_resistance(2.0), 0.05,
                "halving k doubles the thermal resistance");
  }

  // --- The magnet relative permeability is read from the material card.
  {
    fem::Study magnetic = base_study();
    magnetic.solver_parameters.erase("output");
    magnetic.materials["magnet"] = "relative_permeability=1.05";
    const Outcome outcome = run_motor(magnetic);
    check_close(outcome.torque, Machine::torque(0.0, 1.05), 0.03,
                "torque of a magnet with mu_r = 1.05");
  }

  // --- Input validation.
  {
    fem::Study broken = base_study();
    broken.solver_parameters.erase("magnet_remanence");
    expect_throw([&] { run_motor(broken); }, "magnet_remanence",
                 "missing magnet remanence");
  }
  {
    fem::Study broken = base_study();
    broken.solver_parameters["air_gap_radius"] = "0.03";
    expect_throw([&] { run_motor(broken); }, "air_gap_radius",
                 "the bore must be outside the magnet");
  }
  {
    fem::Study broken = base_study();
    broken.solver_parameters["mesh_sectors"] = "102";
    expect_throw([&] { run_motor(broken); }, "mesh_sectors",
                 "the sector count must be a multiple of 4");
  }
  {
    fem::Study broken = base_study();
    broken.module = fem::ModuleId::static_structural;
    expect_throw(
        [&] {
          fem::MotorAnalysis<2> backend;
          backend.prepare(broken);
        },
        "does not support", "unsupported module");
  }
  {
    // 3D is documented as the next step and rejected with a clear error.
    fem::Study three_d = base_study();
    three_d.solver_parameters.erase("output");
    expect_throw(
        [&] {
          fem::MotorAnalysis<3> backend;
          backend.prepare(three_d);
          backend.run();
        },
        "2D cross-section", "3D is rejected");
  }
  {
    fem::MotorAnalysis<2> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  return failures == 0 ? 0 : 1;
}
