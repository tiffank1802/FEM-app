// Verification of the deal.II combustion backend.
//
// 1. 0D auto-ignition: a uniform reactive mixture in a closed, insulated box
//    (zero velocity, no boundary conditions) reduces the finite-element
//    problem to the two-variable ODE
//        dT/dt = Q A exp(-Ea/(R T)) Y,   dY/dt = -A exp(-Ea/(R T)) Y.
//    The temperature history of the backend (backward Euler, first order in
//    time) is compared with a fine explicit RK4 reference integrated inside
//    this test.
// 2. 1D advection of a hot ignition front: a hot kernel in a strip advected by
//    a uniform inflow. The front must travel downstream and the temperature
//    must stay below the adiabatic bound T + Q Y = const, set to 800 K by the
//    initial condition.
// 3. Input validation: missing parameters, a negative activation energy,
//    run() before prepare() and an unknown boundary name.
//
// The mesh of case 1 is the triangular fixture (simplex elements); case 2
// writes a structured quadrilateral strip (hypercube elements), so both
// element families are exercised.

#include <fem/solvers/combustion.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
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

/// Values of the VTU <DataArray> called @p name.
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

std::filesystem::path output_path(const std::string &name) {
  return std::filesystem::temp_directory_path() / name;
}

// ---- 0D ignition reference ------------------------------------------------

// One-step chemistry with A, Ea, R, Q and Y_o of the 0D study below.
constexpr double pre_exponential = 10.0;          // 1/s
constexpr double activation_energy = 5000.0;      // J/mol
constexpr double gas_constant = 8.31446261815324; // J/(mol K)
constexpr double heat_release = 500.0;            // K
constexpr double oxidizer = 1.0;
constexpr double ignition_temperature = 300.0; // K
constexpr double ignition_fuel = 1.0;

struct ChemistryState {
  double temperature = ignition_temperature;
  double fuel = ignition_fuel;
};

ChemistryState chemistry_derivative(const ChemistryState &state) {
  const double rate = pre_exponential *
                      std::exp(-activation_energy / (gas_constant * state.temperature)) *
                      std::max(state.fuel, 0.0) * oxidizer;
  return {heat_release * rate, -rate};
}

/// Temperature of the fine explicit RK4 reference at every time of @p times.
///
/// The reference step is 1e-5 s, two hundred times smaller than the 0.002 s
/// backend step and far below the chemistry time scale, so the reference is
/// converged to machine precision for the comparison below.
std::vector<double> reference_temperature_history(const std::vector<double> &times,
                                                  const double reference_step) {
  std::vector<double> reference;
  ChemistryState state;
  double time = 0.0;
  std::size_t next = 0;
  while (next < times.size()) {
    if (time >= times[next] - 1e-12) {
      reference.push_back(state.temperature);
      ++next;
      continue;
    }
    const double step = std::min(reference_step, times[next] - time);
    const ChemistryState k1 = chemistry_derivative(state);
    ChemistryState shifted{state.temperature + 0.5 * step * k1.temperature,
                           state.fuel + 0.5 * step * k1.fuel};
    const ChemistryState k2 = chemistry_derivative(shifted);
    shifted = {state.temperature + 0.5 * step * k2.temperature, state.fuel + 0.5 * step * k2.fuel};
    const ChemistryState k3 = chemistry_derivative(shifted);
    shifted = {state.temperature + step * k3.temperature, state.fuel + step * k3.fuel};
    const ChemistryState k4 = chemistry_derivative(shifted);
    state.temperature +=
        step / 6.0 *
        (k1.temperature + 2.0 * k2.temperature + 2.0 * k3.temperature + k4.temperature);
    state.fuel += step / 6.0 * (k1.fuel + 2.0 * k2.fuel + 2.0 * k3.fuel + k4.fuel);
    time += step;
  }
  return reference;
}

// ---- Structured strip mesh ------------------------------------------------

/// Writes [0, length] x [0, height] with nx x ny quadrilateral cells in Gmsh
/// MSH 2.2. Boundary ids: 1 left, 2 right, 3 bottom, 4 top; the surface has
/// physical id 1.
void write_strip_mesh(const std::filesystem::path &path, const unsigned int nx,
                      const unsigned int ny, const double length, const double height) {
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
         "2 1 \"gas\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << length * i / nx << ' ' << height * j / ny << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int lines = 2 * (nx + ny);
  out << "$Elements\n" << lines + nx * ny << '\n';
  unsigned int element = 1;
  const auto line = [&](const unsigned int physical, const unsigned int a, const unsigned int b) {
    out << element++ << " 1 2 " << physical << ' ' << physical << ' ' << a << ' ' << b << '\n';
  };
  for (unsigned int j = 0; j < ny; ++j) {
    line(1, node(0, j), node(0, j + 1));
  }
  for (unsigned int j = 0; j < ny; ++j) {
    line(2, node(nx, j), node(nx, j + 1));
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(3, node(i, 0), node(i + 1, 0));
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(4, node(i, ny), node(i + 1, ny));
  }
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      out << element++ << " 3 2 1 1 " << node(i, j) << ' ' << node(i + 1, j) << ' '
          << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
    }
  }
  out << "$EndElements\n";
}

} // namespace

int main() {
  const std::filesystem::path fixture_dir = FIXTURE_DIR;

  // ---- 1. 0D auto-ignition ------------------------------------------------
  {
    const auto vtu = output_path("fem_test_combustion_ignition.vtu");
    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = (fixture_dir / "2d/square.msh").string();
    study.materials["gas"] = "thermal_conductivity=0.01";
    study.solver_parameters["A"] = "10";
    study.solver_parameters["Ea"] = "5000";
    study.solver_parameters["Q"] = "500";
    study.solver_parameters["R"] = "8.31446261815324";
    study.solver_parameters["oxidizer"] = "1";
    study.solver_parameters["initial_temperature"] = "300";
    study.solver_parameters["initial_fuel"] = "1";
    study.solver_parameters["time_step"] = "0.002";
    study.solver_parameters["end_time"] = "1";
    study.solver_parameters["degree"] = "1";
    study.solver_parameters["output"] = vtu.string();

    fem::Combustion<2> solver;
    check(solver.info().id == "dealii-combustion", "backend id");
    check(solver.info().engine == "dealii", "backend engine");
    check(solver.info().execution == fem::ExecutionModel::mpi, "backend execution model");
    check(solver.info().supports(fem::ModuleId::multiphysics), "backend supports multiphysics");
    check(solver.status() == "idle", "initial status is idle");

    solver.prepare(study);
    check(solver.status() == "prepared", "status after prepare");
    check(solver.parameters().pre_exponential == 10.0, "A parsed");
    check(solver.parameters().activation_energy == 5000.0, "Ea parsed");
    check(solver.parameters().heat_release == 500.0, "Q parsed");
    check(solver.parameters().conductivity == 0.01, "conductivity from the material card");

    solver.run();
    check(solver.status() == "solved", "status after run");
    check(solver.time_steps() == 500, "500 steps of 0.002 s");
    check(solver.output_path() == vtu.string(), "backend reports the VTU path");

    // The backward-Euler history must follow the RK4 reference within 1% of
    // the adiabatic temperature rise Q = 500 K, i.e. 5 K. The observed
    // deviation is the first-order time error of backward Euler (< 0.3 K for
    // this case); the tolerance leaves room for the Picard and linear solver
    // tolerances.
    const std::vector<double> reference =
        reference_temperature_history(solver.time_history(), 1e-5);
    check(reference.size() == solver.temperature_history().size(),
          "reference history has one value per step");
    double max_deviation = 0.0;
    for (std::size_t i = 0; i < reference.size(); ++i) {
      max_deviation =
          std::max(max_deviation, std::abs(solver.temperature_history()[i] - reference[i]));
    }
    check(max_deviation < 5.0, "temperature history matches the RK4 reference (max deviation " +
                                   std::to_string(max_deviation) + " K < 5 K)");
    check(solver.temperature_history().back() > 750.0,
          "the mixture has burnt out (final temperature " +
              std::to_string(solver.temperature_history().back()) + " K)");
    check(solver.fuel_history().back() < 0.1, "the fuel is consumed");

    // The VTU carries the three fields.
    const std::string content = read_file(vtu);
    check(parse_data_array(content, "temperature").size() ==
              parse_data_array(content, "fuel").size(),
          "temperature and fuel have the same size");
    check(parse_data_array(content, "temperature").size() ==
              parse_data_array(content, "reaction_rate").size(),
          "temperature and reaction rate have the same size");
    double max_temperature = 0.0;
    for (const double value : parse_data_array(content, "temperature")) {
      max_temperature = std::max(max_temperature, value);
    }
    check(max_temperature > 750.0, "the written temperature field is the final state");
  }

  // ---- 2. 1D advection of a hot ignition front ----------------------------
  {
    const auto mesh = output_path("fem_test_combustion_strip.msh");
    const auto vtu = output_path("fem_test_combustion_front.vtu");
    write_strip_mesh(mesh, 20, 2, 1.0, 0.1);

    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = mesh.string();
    study.materials["gas"] = "thermal_conductivity=0.01";
    study.boundary_conditions["boundary_1"] = "inlet";
    study.boundary_conditions["boundary_2"] = "outlet";
    study.boundary_conditions["boundary_3"] = "wall";
    study.boundary_conditions["boundary_4"] = "wall";
    study.solver_parameters["A"] = "30";
    study.solver_parameters["Ea"] = "6000";
    study.solver_parameters["Q"] = "500";
    study.solver_parameters["velocity"] = "1;0";
    study.solver_parameters["inlet_temperature"] = "300";
    study.solver_parameters["inlet_fuel"] = "1";
    // Hot kernel at x = 0.3 with T + Q Y = 800 K everywhere: 400 K of
    // temperature replace 0.8 of fuel mass fraction.
    study.solver_parameters["initial_temperature"] =
        "300 + 400*exp(-((x-0.3)*(x-0.3))/(0.05*0.05))";
    study.solver_parameters["initial_fuel"] = "0.2 + 0.8*(1 - exp(-((x-0.3)*(x-0.3))/(0.05*0.05)))";
    study.solver_parameters["time_step"] = "0.002";
    study.solver_parameters["end_time"] = "0.4";
    study.solver_parameters["output"] = vtu.string();

    fem::Combustion<2> solver;
    solver.prepare(study);
    solver.run();
    check(solver.status() == "solved", "front: status after run");
    check(solver.time_steps() == 200, "front: 200 steps of 0.002 s");

    // Adiabatic bound: T + Q Y is constant (= 800 K) under advection and
    // diffusion, so no step may exceed it beyond a small numerical margin.
    double max_temperature = 0.0;
    for (const double value : solver.temperature_history()) {
      max_temperature = std::max(max_temperature, value);
    }
    check(max_temperature <= 805.0,
          "front: temperature stays bounded (" + std::to_string(max_temperature) + " K <= 805 K)");
    check(max_temperature > 650.0, "front: the kernel stays hot");

    const std::string content = read_file(vtu);
    const std::vector<double> points = parse_points(content);
    const std::vector<double> temperature = parse_data_array(content, "temperature");
    const std::vector<double> fuel = parse_data_array(content, "fuel");
    const std::vector<double> reaction_rate = parse_data_array(content, "reaction_rate");
    check(points.size() == 3 * temperature.size(), "front: one 3d point per value");
    check(fuel.size() == temperature.size(), "front: fuel field size");
    check(reaction_rate.size() == temperature.size(), "front: reaction rate field size");

    // The front has travelled: the hottest region started at x = 0.3 and the
    // flow alone moves it 0.4 downstream in 0.4 s.
    double front = 0.0;
    double min_temperature = 1e300;
    double min_fuel = 1e300;
    for (std::size_t i = 0; i < temperature.size(); ++i) {
      if (temperature[i] > 450.0) {
        front = std::max(front, points[3 * i]);
      }
      min_temperature = std::min(min_temperature, temperature[i]);
      min_fuel = std::min(min_fuel, fuel[i]);
    }
    check(front > 0.5,
          "front: the hot front propagated downstream (x = " + std::to_string(front) + ")");
    check(min_temperature > 0.0, "front: temperature stays positive");
    check(min_fuel < 0.5, "front: fuel is consumed behind the front");
    double max_fuel = 0.0;
    for (const double value : fuel) {
      max_fuel = std::max(max_fuel, value);
    }
    check(max_fuel > 0.9, "front: fresh mixture remains");
  }

  // ---- 3. Input validation ------------------------------------------------
  {
    const auto vtu = output_path("fem_test_combustion_invalid.vtu");
    fem::Study study;
    study.module = fem::ModuleId::multiphysics;
    study.mesh_path = (fixture_dir / "2d/square.msh").string();
    study.materials["gas"] = "thermal_conductivity=0.01";
    study.solver_parameters["A"] = "10";
    study.solver_parameters["Ea"] = "5000";
    study.solver_parameters["Q"] = "500";
    study.solver_parameters["time_step"] = "0.01";
    study.solver_parameters["end_time"] = "0.1";
    study.solver_parameters["output"] = vtu.string();

    for (const std::string name : {"A", "Ea", "Q", "time_step", "end_time"}) {
      fem::Study broken = study;
      broken.solver_parameters.erase(name);
      expect_throw(
          [&] {
            fem::Combustion<2> backend;
            backend.prepare(broken);
          },
          "missing solver parameter '" + name + "'", "missing parameter " + name);
    }

    {
      fem::Study broken = study;
      broken.solver_parameters["Ea"] = "-1";
      expect_throw(
          [&] {
            fem::Combustion<2> backend;
            backend.prepare(broken);
          },
          "non-negative", "negative activation energy");
    }
    {
      fem::Study broken = study;
      broken.solver_parameters["Q"] = "0";
      expect_throw(
          [&] {
            fem::Combustion<2> backend;
            backend.prepare(broken);
          },
          "Q", "non-positive heat release");
    }
    {
      fem::Study broken = study;
      broken.solver_parameters["time_step"] = "-0.1";
      expect_throw(
          [&] {
            fem::Combustion<2> backend;
            backend.prepare(broken);
          },
          "time_step", "negative time step");
    }

    // run() before prepare().
    expect_throw(
        [] {
          fem::Combustion<2> backend;
          backend.run();
        },
        "prepare", "run() before prepare()");

    // Boundary names are resolved against the mesh when running.
    {
      fem::Study broken = study;
      broken.boundary_conditions["does_not_exist"] = "inlet";
      expect_throw(
          [&] {
            fem::Combustion<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          "does_not_exist", "unknown boundary name");
    }

    // An unsupported module is rejected by prepare().
    {
      fem::Study broken = study;
      broken.module = fem::ModuleId::thermal;
      expect_throw(
          [&] {
            fem::Combustion<2> backend;
            backend.prepare(broken);
          },
          "does not support module", "unsupported module");
    }
  }

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all combustion checks passed\n";
  return 0;
}
