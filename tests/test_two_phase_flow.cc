// Verification of the two-phase Darcy flow backend.
//
// Benchmark: one-dimensional Buckley-Leverett displacement in a rectangular
// domain [0, L] x [0, H]. Water (wetting phase, S = 1) is injected on the left
// boundary, the domain is initially filled with oil (S = 0), and the pressure
// is fixed (p = 1 on the left, p = 0 on the right) so that a Darcy velocity
// u_x(t) flows through the domain; the top and bottom boundaries are no-flow.
//
// With quadratic relative permeabilities (kr_w = S^2, kr_o = (1-S)^2) and unit
// viscosities the fractional flow is
//
//     F(S) = S^2 / (S^2 + (1-S)^2),
//
// and the analytical solution of S_t + u F(S)_x = 0 (porosity one) is the
// classical Buckley-Leverett profile: a shock from S = 0 up to the tangent
// saturation S_f (F'(S_f) = F(S_f)/S_f, S_f = 1/sqrt(2) here) followed by a
// rarefaction S in [S_f, 1] given by x = F'(S) V(t), where V = integral u dt is
// the injected length. The test compares:
// - the shock front position with F'(S_f) V,
// - the saturation profile with the analytical one in L1 (and its decrease
//   with refinement),
// - the integral of S with the injected volume (mass conservation),
// - the saturation range [0,1].
// It also checks the material curves, a uniform-flow case with a known
// pressure field, a capillary-pressure smoke case, the VTU output and the
// input validation.

#include <fem/io/mesh_reader.h>
#include <fem/solvers/two_phase_flow.h>

#include <deal.II/grid/tria.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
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

std::string to_string(const double value) {
  std::ostringstream stream;
  stream.precision(17);
  stream << value;
  return stream.str();
}

std::string read_file(const std::filesystem::path &path) {
  std::ifstream input(path);
  return std::string(std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>());
}

/// A rectangle mesh on disk plus the boundary ids the solver sees after
/// reading the file back, classified by geometry.
struct RectangleMesh {
  std::string path;
  std::map<std::string, unsigned int> boundary; // "left", "right", "bottom", "top"
};

/// Writes a [0, L] x [0, H] rectangle with nx x ny quadrilateral cells in Gmsh
/// MSH 2.2 with named boundaries (1 = left, 2 = right, 3 = bottom, 4 = top,
/// 5 = domain), then reads it back to learn the boundary ids.
RectangleMesh write_rectangle_mesh(const std::filesystem::path &path, const unsigned int nx,
                                   const unsigned int ny, const double length,
                                   const double height) {
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);
  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (nx + 1) + i + 1;
  };

  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n5\n"
         "1 1 \"left\"\n"
         "1 2 \"right\"\n"
         "1 3 \"bottom\"\n"
         "1 4 \"top\"\n"
         "2 5 \"domain\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << length * i / nx << ' ' << height * j / ny << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int n_cells = nx * ny;
  const unsigned int n_lines = 2 * nx + 2 * ny;
  out << "$Elements\n" << n_cells + n_lines << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, 0), node(i + 1, 0), 3); // bottom
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, ny), node(i + 1, ny), 4); // top
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(node(0, j), node(0, j + 1), 1); // left
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(node(nx, j), node(nx, j + 1), 2); // right
  }
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      out << element++ << " 3 2 5 0 " << node(i, j) << ' ' << node(i + 1, j) << ' '
          << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
    }
  }
  out << "$EndElements\n";
  out.close();
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }

  RectangleMesh mesh;
  mesh.path = path.string();
  dealii::Triangulation<2> read_back;
  fem::MeshReader<2> reader(read_back);
  reader.read(mesh.path);
  const double length_tolerance = 1e-12 * std::max(length, height);
  for (const auto &cell : read_back.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary()) {
        continue;
      }
      const dealii::Point<2> center = cell->face(face)->center();
      const unsigned int id = static_cast<unsigned int>(cell->face(face)->boundary_id());
      if (std::abs(center[0]) < length_tolerance) {
        mesh.boundary["left"] = id;
      } else if (std::abs(center[0] - length) < length_tolerance) {
        mesh.boundary["right"] = id;
      } else if (std::abs(center[1]) < length_tolerance) {
        mesh.boundary["bottom"] = id;
      } else if (std::abs(center[1] - height) < length_tolerance) {
        mesh.boundary["top"] = id;
      }
    }
  }
  std::set<unsigned int> distinct;
  for (const auto &[side, id] : mesh.boundary) {
    distinct.insert(id);
  }
  if (mesh.boundary.size() != 4 || distinct.size() != 4) {
    throw std::runtime_error("rectangle mesh does not have four distinct boundaries");
  }
  return mesh;
}

std::string boundary_name(const RectangleMesh &mesh, const std::string &side) {
  return "boundary_" + std::to_string(mesh.boundary.at(side));
}

/// Study of the Buckley-Leverett benchmark: water injected on the left
/// (pressure 1, saturation 1), oil at pressure 0 on the right, no-flow top and
/// bottom, quadratic relative permeabilities and unit viscosities.
fem::Study buckley_leverett_study(const RectangleMesh &mesh, const double end_time,
                                  const double capillary_entry_pressure,
                                  const std::filesystem::path &output) {
  fem::Study study;
  study.module = fem::ModuleId::cfd;
  study.mesh_path = mesh.path;
  study.materials["domain"] = "permeability=1; viscosity_wetting=1 Pa s; "
                              "viscosity_nonwetting=1 Pa s";
  if (capillary_entry_pressure > 0.0) {
    study.materials["domain"] +=
        "; capillary_entry_pressure=" + to_string(capillary_entry_pressure);
  }
  study.boundary_conditions[boundary_name(mesh, "left")] = "pressure=1; saturation=1";
  study.boundary_conditions[boundary_name(mesh, "right")] = "pressure=0";
  study.boundary_conditions[boundary_name(mesh, "bottom")] = "no_flow";
  study.boundary_conditions[boundary_name(mesh, "top")] = "no_flow";
  study.solver_parameters["end_time"] = to_string(end_time);
  study.solver_parameters["output"] = output.string();
  return study;
}

// --- Analytical Buckley-Leverett solution for the unit-viscosity, quadratic
// --- relative-permeability case -------------------------------------------

double analytical_fractional_flow(const double s) {
  const double wetting = s * s;
  const double nonwetting = (1.0 - s) * (1.0 - s);
  return wetting / (wetting + nonwetting);
}

double analytical_fractional_flow_derivative(const double s) {
  const double wetting = s * s;
  const double nonwetting = (1.0 - s) * (1.0 - s);
  const double denominator = wetting + nonwetting;
  const double derivative = 2.0 * s - 2.0 * (1.0 - s);
  return (2.0 * s * denominator - wetting * derivative) / (denominator * denominator);
}

/// Tangent (shock) saturation: the root of F(S) - S F'(S) in (0,1), which is
/// 1/sqrt(2) for this fractional flow.
double front_saturation() {
  double lower = 0.5;
  double upper = 0.9;
  for (int i = 0; i < 200; ++i) {
    const double middle = 0.5 * (lower + upper);
    if (analytical_fractional_flow(middle) -
            middle * analytical_fractional_flow_derivative(middle) <
        0.0) {
      lower = middle;
    } else {
      upper = middle;
    }
  }
  return 0.5 * (lower + upper);
}

/// Analytical saturation at position @p x after an injected length @p v: the
/// rarefaction x = F'(S) v behind the shock, zero ahead of it.
double analytical_saturation(const double x, const double v) {
  const double shock_saturation = front_saturation();
  const double front = analytical_fractional_flow_derivative(shock_saturation) * v;
  if (x >= front) {
    return 0.0;
  }
  const double target = x / v;
  double lower = shock_saturation;
  double upper = 1.0;
  for (int i = 0; i < 200; ++i) {
    const double middle = 0.5 * (lower + upper);
    if (analytical_fractional_flow_derivative(middle) > target) {
      lower = middle;
    } else {
      upper = middle;
    }
  }
  return 0.5 * (lower + upper);
}

/// Saturation profile sorted by x (one cell per column in the benchmark).
std::vector<std::pair<double, double>>
sorted_profile(const std::vector<fem::TwoPhaseFlow<2>::CellSample> &samples) {
  std::vector<std::pair<double, double>> profile;
  profile.reserve(samples.size());
  for (const auto &sample : samples) {
    profile.emplace_back(sample.center[0], sample.saturation);
  }
  std::sort(profile.begin(), profile.end());
  return profile;
}

double l1_profile_error(const std::vector<std::pair<double, double>> &profile,
                        const double injected_length, const double cell_width) {
  double error = 0.0;
  for (const auto &[x, saturation] : profile) {
    error += std::abs(saturation - analytical_saturation(x, injected_length)) * cell_width;
  }
  return error;
}

/// Position where the profile crosses @p threshold from above (linear
/// interpolation between cell centres); -1 when it never does.
double front_position(const std::vector<std::pair<double, double>> &profile,
                      const double threshold) {
  for (std::size_t i = 0; i + 1 < profile.size(); ++i) {
    if (profile[i].second >= threshold && profile[i + 1].second < threshold) {
      const double fraction = (profile[i].second - threshold) /
                              (profile[i].second - profile[i + 1].second);
      return profile[i].first + fraction * (profile[i + 1].first - profile[i].first);
    }
  }
  return -1.0;
}

/// Metrics of one Buckley-Leverett run.
struct RunResult {
  double l1_error = 0.0;
  double front = 0.0;
  double expected_front = 0.0;
  double mass_error = 0.0;
  /// Wetting fluid ahead of the expected shock position.
  double ahead_mass = 0.0;
  double saturation_integral = 0.0;
  double injected_volume = 0.0;
  double time = 0.0;
  unsigned int steps = 0;
  bool in_bounds = true;
};

RunResult run_buckley_leverett(const std::string &name, const RectangleMesh &mesh,
                               const unsigned int nx, const double end_time,
                               const double capillary_entry_pressure,
                               const std::filesystem::path &output) {
  const double length = 1.0;
  const double height = 1.0;
  const double cell_width = length / nx;

  fem::Study study =
      buckley_leverett_study(mesh, end_time, capillary_entry_pressure, output);
  fem::TwoPhaseFlow<2> solver;
  solver.prepare(study);
  solver.run();

  RunResult result;
  result.time = solver.time();
  result.steps = solver.time_steps();
  check(solver.status() == "solved", name + ": status after run");
  check(std::abs(result.time - end_time) < 1e-10, name + ": reached the end time");
  check(result.steps > 0, name + ": at least one time step");

  const auto profile = sorted_profile(solver.saturation_samples());
  check(profile.size() == nx, name + ": one saturation sample per column");
  for (const auto &[x, saturation] : profile) {
    if (saturation < -1e-12 || saturation > 1.0 + 1e-12) {
      result.in_bounds = false;
    }
  }
  check(result.in_bounds, name + ": saturation stays in [0,1]");

  // The height of the inlet is 1, so the injected volume equals the injected
  // length V of the 1D reduction.
  const double injected_length = solver.injected_volume() / height;
  check(injected_length > 0.0, name + ": positive injected volume");

  result.front = front_position(profile, 0.5 * front_saturation());
  result.expected_front =
      analytical_fractional_flow_derivative(front_saturation()) * injected_length;
  check(std::abs(result.front - result.expected_front) <= 3.0 * cell_width,
        name + ": shock front " + to_string(result.front) + " is within 3 cells of " +
            to_string(result.expected_front));

  result.saturation_integral = solver.saturation_integral();
  result.injected_volume = solver.injected_volume();
  if (capillary_entry_pressure == 0.0) {
    // Without capillary pressure the wetting fluid only enters by advection,
    // so the saturation integral must match the injected volume exactly.
    result.mass_error = std::abs(result.saturation_integral - result.injected_volume);
    check(result.mass_error <= 1e-6 * injected_length,
          name + ": saturation integral " + to_string(result.saturation_integral) +
              " matches the injected volume " + to_string(result.injected_volume));
  }

  result.l1_error = l1_profile_error(profile, injected_length, cell_width);
  check(result.l1_error <= 0.05,
        name + ": L1 profile error " + to_string(result.l1_error) + " <= 0.05");
  for (const auto &[x, saturation] : profile) {
    if (x > result.expected_front + 1.5 * cell_width) {
      result.ahead_mass += saturation * cell_width;
    }
  }

  check(std::filesystem::exists(output), name + ": VTU file exists");
  const std::string vtu = read_file(output);
  check(vtu.find("saturation") != std::string::npos, name + ": VTU has the saturation field");
  check(vtu.find("pressure") != std::string::npos, name + ": VTU has the pressure field");
  check(vtu.find("velocity") != std::string::npos, name + ": VTU has the velocity field");

  std::cout << name << ": steps " << result.steps << ", front " << result.front
            << " (expected " << result.expected_front << "), L1 " << result.l1_error
            << ", mass error " << result.mass_error << '\n';
  return result;
}

} // namespace

int main() {
  const std::filesystem::path temp = std::filesystem::temp_directory_path();
  const double end_time = 0.4;

  // --- Material curves -----------------------------------------------------
  {
    fem::TwoPhaseMaterial material;
    check(material.valid(), "material: defaults are valid");
    check(std::abs(material.relative_permeability_wetting(0.0)) < 1e-15,
          "material: kr_w(0) = 0");
    check(std::abs(material.relative_permeability_wetting(1.0) - 1.0) < 1e-15,
          "material: kr_w(1) = 1");
    check(std::abs(material.relative_permeability_nonwetting(0.0) - 1.0) < 1e-15,
          "material: kr_o(0) = 1");
    check(std::abs(material.relative_permeability_nonwetting(1.0)) < 1e-15,
          "material: kr_o(1) = 0");
    check(std::abs(material.fractional_flow(0.0)) < 1e-15, "material: F(0) = 0");
    check(std::abs(material.fractional_flow(1.0) - 1.0) < 1e-15, "material: F(1) = 1");
    bool monotone = true;
    double previous = -1.0;
    for (int i = 0; i <= 100; ++i) {
      const double saturation = i / 100.0;
      const double flow = material.fractional_flow(saturation);
      if (flow < previous - 1e-14) {
        monotone = false;
      }
      previous = flow;
      if (std::abs(flow - analytical_fractional_flow(saturation)) > 1e-14) {
        monotone = false;
      }
    }
    check(monotone, "material: F matches the analytical curve and is monotone");
    check(std::abs(front_saturation() - 1.0 / std::sqrt(2.0)) < 1e-10,
          "material: tangent saturation is 1/sqrt(2)");

    check(material.capillary_pressure(0.5) == 0.0, "material: pc is off by default");
    fem::TwoPhaseMaterial capillary;
    capillary.capillary_entry_pressure = 1.0;
    check(capillary.capillary_pressure(0.5) > capillary.capillary_pressure(0.9),
          "material: pc decreases with S");
    check(capillary.capillary_pressure_derivative(0.5) < 0.0,
          "material: pc derivative is negative");
    check(std::abs(capillary.capillary_pressure(1.0) - 1.0) < 1e-12,
          "material: pc(1) = p_d");

    fem::TwoPhaseMaterial with_residuals;
    with_residuals.residual_wetting = 0.2;
    with_residuals.residual_nonwetting = 0.1;
    check(std::abs(with_residuals.effective_saturation(0.2)) < 1e-15,
          "material: Se(S_wr) = 0");
    check(std::abs(with_residuals.effective_saturation(0.55) - 0.5) < 1e-15,
          "material: Se at mid-range is 0.5");
    check(std::abs(with_residuals.effective_saturation(0.9) - 1.0) < 1e-15,
          "material: Se(1 - S_or) = 1");

    fem::TwoPhaseMaterial invalid;
    invalid.viscosity_wetting = 0.0;
    std::string reason;
    check(!invalid.valid(&reason), "material: zero viscosity is invalid");
    check(!reason.empty(), "material: an invalid material reports a reason");
    fem::TwoPhaseMaterial overlapping;
    overlapping.residual_wetting = 0.7;
    overlapping.residual_nonwetting = 0.3;
    check(!overlapping.valid(), "material: residuals summing to 1 are invalid");
  }

  // --- Backend description -------------------------------------------------
  {
    fem::TwoPhaseFlow<2> solver;
    check(solver.info().id == "dealii-two-phase-flow", "backend: id");
    check(solver.info().engine == "dealii", "backend: engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend: execution model");
    check(solver.info().supports(fem::ModuleId::cfd), "backend: supports cfd");
    check(!solver.info().supports(fem::ModuleId::thermal), "backend: cfd only");
    check(solver.status() == "idle", "backend: initial status is idle");
  }

  const RectangleMesh coarse =
      write_rectangle_mesh(temp / "fem_test_two_phase_coarse.msh", 50, 1, 1.0, 1.0);
  const RectangleMesh fine =
      write_rectangle_mesh(temp / "fem_test_two_phase_fine.msh", 100, 1, 1.0, 1.0);

  // --- Buckley-Leverett benchmark -----------------------------------------
  const RunResult coarse_result =
      run_buckley_leverett("buckley-leverett coarse", coarse, 50, end_time, 0.0,
                           temp / "fem_test_two_phase_coarse.vtu");
  const RunResult fine_result =
      run_buckley_leverett("buckley-leverett fine", fine, 100, end_time, 0.0,
                           temp / "fem_test_two_phase_fine.vtu");
  check(fine_result.l1_error < coarse_result.l1_error,
        "buckley-leverett: the L1 error decreases with refinement (" +
            to_string(fine_result.l1_error) + " < " + to_string(coarse_result.l1_error) + ")");

  // --- Uniform flow: S = 1 everywhere gives u = 1 and p = 1 - x -----------
  {
    fem::Study study =
        buckley_leverett_study(fine, end_time, 0.0, temp / "fem_test_two_phase_uniform.vtu");
    study.solver_parameters["initial_saturation"] = "1";
    fem::TwoPhaseFlow<2> solver;
    solver.prepare(study);
    solver.run();
    check(std::abs(solver.velocity_l2_norm() - 1.0) < 1e-9,
          "uniform flow: |u| = 1 (got " + to_string(solver.velocity_l2_norm()) + ")");
    check(std::abs(solver.pressure_l2_norm() - 1.0 / std::sqrt(3.0)) < 0.01,
          "uniform flow: |p| = 1/sqrt(3) (got " + to_string(solver.pressure_l2_norm()) + ")");
    check(std::abs(solver.saturation_integral() - 1.0) < 1e-12,
          "uniform flow: the saturation stays 1");
  }

  // --- Capillary pressure smoke case ---------------------------------------
  {
    const RunResult capillary =
        run_buckley_leverett("capillary pressure", fine, 100, end_time, 0.05,
                              temp / "fem_test_two_phase_capillary.vtu");
    check(capillary.in_bounds, "capillary pressure: saturation stays in [0,1]");
    check(capillary.saturation_integral > capillary.injected_volume,
          "capillary pressure: diffusion also carries wetting fluid across the inlet (" +
              to_string(capillary.saturation_integral) + " > " +
              to_string(capillary.injected_volume) + ")");
    check(capillary.ahead_mass > fine_result.ahead_mass,
          "capillary pressure: wetting fluid spreads ahead of the shock (" +
              to_string(capillary.ahead_mass) + " > " + to_string(fine_result.ahead_mass) + ")");
  }

  // --- Rejected inputs -----------------------------------------------------
  {
    fem::Study broken =
        buckley_leverett_study(coarse, end_time, 0.0, temp / "fem_test_two_phase_broken.vtu");
    broken.solver_parameters.erase("end_time");
    expect_throw(
        [&] {
          fem::TwoPhaseFlow<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "end_time", "missing end time");
  }
  {
    fem::Study broken =
        buckley_leverett_study(coarse, end_time, 0.0, temp / "fem_test_two_phase_broken.vtu");
    broken.materials["domain"] = "permeability=1; viscosity=2";
    expect_throw(
        [&] {
          fem::TwoPhaseFlow<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown property", "unknown material property");
  }
  {
    fem::Study broken =
        buckley_leverett_study(coarse, end_time, 0.0, temp / "fem_test_two_phase_broken.vtu");
    broken.materials["domain"] = "permeability=-1";
    expect_throw(
        [&] {
          fem::TwoPhaseFlow<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "permeability", "negative permeability");
  }
  {
    fem::Study broken =
        buckley_leverett_study(coarse, end_time, 0.0, temp / "fem_test_two_phase_broken.vtu");
    broken.materials.erase("domain");
    broken.materials["steel"] = "permeability=1";
    expect_throw(
        [&] {
          fem::TwoPhaseFlow<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "domain", "missing domain material");
  }
  {
    fem::Study broken =
        buckley_leverett_study(coarse, end_time, 0.0, temp / "fem_test_two_phase_broken.vtu");
    broken.boundary_conditions[boundary_name(coarse, "top")] = "teleport";
    expect_throw(
        [&] {
          fem::TwoPhaseFlow<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unsupported condition", "unknown boundary condition");
  }
  {
    fem::Study broken =
        buckley_leverett_study(coarse, end_time, 0.0, temp / "fem_test_two_phase_broken.vtu");
    broken.boundary_conditions["boundary_99"] = "pressure=0";
    expect_throw(
        [&] {
          fem::TwoPhaseFlow<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "unknown boundary", "unknown boundary name");
  }
  {
    fem::Study broken =
        buckley_leverett_study(coarse, end_time, 0.0, temp / "fem_test_two_phase_broken.vtu");
    broken.boundary_conditions[boundary_name(coarse, "left")] = "no_flow";
    broken.boundary_conditions[boundary_name(coarse, "right")] = "no_flow";
    expect_throw(
        [&] {
          fem::TwoPhaseFlow<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "pressure boundary", "no pressure boundary");
  }
  {
    fem::Study broken =
        buckley_leverett_study(coarse, end_time, 0.0, temp / "fem_test_two_phase_broken.vtu");
    broken.boundary_conditions[boundary_name(coarse, "left")] = "pressure=1; no_flow";
    expect_throw(
        [&] {
          fem::TwoPhaseFlow<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "no-flow", "conflicting boundary conditions");
  }
  {
    fem::Study broken =
        buckley_leverett_study(coarse, end_time, 0.0, temp / "fem_test_two_phase_broken.vtu");
    broken.solver_parameters["degree"] = "1";
    expect_throw(
        [&] {
          fem::TwoPhaseFlow<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        "degree=0", "higher-order space");
  }
  {
    fem::Study broken =
        buckley_leverett_study(coarse, end_time, 0.0, temp / "fem_test_two_phase_broken.vtu");
    broken.module = fem::ModuleId::thermal;
    expect_throw(
        [&] {
          fem::TwoPhaseFlow<2> backend;
          backend.prepare(broken);
        },
        "does not support module", "module mismatch");
  }
  {
    fem::TwoPhaseFlow<2> backend;
    expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all two-phase flow checks passed\n";
  return 0;
}
