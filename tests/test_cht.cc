// Verification of the deal.II conjugate heat transfer backend.
//
// Case: 2D channel flow over a heated wall. A Stokes fluid channel
// [0, L] x [0, Hf] sits on a solid slab [0, L] x [-Hs, 0]; the interface is
// the shared line y = 0. The inlet has a parabolic velocity profile and a
// fixed temperature, the outlet is a zero-pressure outflow, the top wall is
// adiabatic and the bottom of the solid is held at a hot temperature.
//
// The test checks the coupled solution itself, not a manufactured one:
// - interface temperature continuity: the Dirichlet-Neumann fixed point
//   reports a small jump between the fluid interface temperature and the
//   imposed one,
// - normal heat-flux balance: the heat flow recovered from the fluid equals
//   the heat flow transferred from the solid,
// - energy conservation: the net heat flow through all outer boundaries
//   vanishes in steady state,
// - pinned regression values (mean interface temperature and interface heat
//   flow) for a fixed mesh and parameter set.
//
// It also runs a Neumann wall case and exercises the input validation.

#include <fem/solvers/conjugate_heat_transfer.h>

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

/// A channel-over-slab mesh on disk: fluid rows above y = 0, solid rows below.
struct ChtMesh {
  std::string path;
};

/// Writes [0, L] x [0, Hf] (material 1, fluid) over [0, L] x [-Hs, 0]
/// (material 2, solid) with nx x nyf fluid cells and nx x nys solid cells, in
/// Gmsh MSH 2.2 with named boundaries. GridOut's MSH 1.0 output loses boundary
/// ids, so the file is written by hand like in the Stokes test.
ChtMesh write_cht_mesh(const std::filesystem::path &path, const unsigned int nx,
                       const unsigned int nyf, const unsigned int nys, const double length,
                       const double fluid_height, const double solid_height) {
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);

  const unsigned int rows = nyf + nys;
  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (nx + 1) + i + 1;
  };
  const auto y = [&](const unsigned int j) {
    if (j <= nys) {
      return -solid_height + solid_height * j / nys;
    }
    return fluid_height * (j - nys) / nyf;
  };

  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n9\n"
         "1 10 \"wall_bottom\"\n"
         "1 11 \"solid_left\"\n"
         "1 12 \"solid_right\"\n"
         "1 13 \"inlet\"\n"
         "1 14 \"outlet\"\n"
         "1 15 \"top\"\n"
         "1 16 \"wall_left\"\n"
         "2 1 \"fluid\"\n"
         "2 2 \"solid\"\n"
         "$EndPhysicalNames\n";

  out << "$Nodes\n" << (nx + 1) * (rows + 1) << '\n';
  for (unsigned int j = 0; j <= rows; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << length * i / nx << ' ' << y(j) << " 0\n";
    }
  }
  out << "$EndNodes\n";

  const unsigned int n_lines = 2 * nx + 2 * nyf + 2 * nys;
  out << "$Elements\n" << nx * rows + n_lines << '\n';

  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, 0), node(i + 1, 0), 10); // bottom of the solid
  }
  for (unsigned int j = 0; j < nys; ++j) {
    line(node(0, j), node(0, j + 1), 11);   // solid left
    line(node(nx, j), node(nx, j + 1), 12); // solid right
  }
  // The inlet starts one fluid cell above the interface: the first segment is
  // an adiabatic wall so that the inlet temperature does not pin the
  // interface corner.
  line(node(0, nys), node(0, nys + 1), 16); // fluid left wall
  for (unsigned int j = nys + 1; j < rows; ++j) {
    line(node(0, j), node(0, j + 1), 13);   // fluid inlet
    line(node(nx, j), node(nx, j + 1), 14); // fluid outlet
  }
  line(node(nx, nys), node(nx, nys + 1), 14); // outlet at the interface corner
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, rows), node(i + 1, rows), 15); // top of the fluid
  }

  for (unsigned int j = 0; j < rows; ++j) {
    const unsigned int material = j < nys ? 2 : 1;
    for (unsigned int i = 0; i < nx; ++i) {
      out << element++ << " 3 2 " << material << " 0 " << node(i, j) << ' ' << node(i + 1, j) << ' '
          << node(i + 1, j + 1) << ' ' << node(i, j + 1) << '\n';
    }
  }
  out << "$EndElements\n";
  out.close();
  if (!out) {
    throw std::runtime_error("failed to write mesh file '" + path.string() + "'");
  }

  ChtMesh mesh;
  mesh.path = path.string();
  return mesh;
}

/// The coupled study shared by the regression and Neumann cases.
fem::Study cht_study(const ChtMesh &mesh, const std::filesystem::path &output) {
  fem::Study study;
  study.module = fem::ModuleId::multiphysics;
  study.mesh_path = mesh.path;
  study.materials["fluid"] = "dynamic_viscosity=0.1 Pa s; thermal_conductivity=1 W/m/K";
  study.materials["solid"] = "thermal_conductivity=2 W/m/K";
  // MeshReader names boundaries by their physical id: boundary_<id>.
  study.boundary_conditions["boundary_13"] = "inlet=1";
  study.boundary_conditions["boundary_14"] = "outlet";
  study.boundary_conditions["boundary_15"] = "wall";
  study.boundary_conditions["boundary_10"] = "temperature=400";
  study.solver_parameters["inlet_temperature"] = "300";
  study.solver_parameters["degree"] = "2";
  study.solver_parameters["max_coupling_iterations"] = "50";
  study.solver_parameters["tolerance"] = "1e-8";
  study.solver_parameters["output"] = output.string();
  return study;
}

/// Runs the main regression case and checks the coupled solution.
void check_regression(const ChtMesh &mesh, const std::filesystem::path &output) {
  const fem::Study study = cht_study(mesh, output);

  fem::ConjugateHeatTransfer<2> solver;
  check(solver.info().id == "dealii-cht", "regression: backend id");
  check(solver.info().engine == "dealii", "regression: backend engine");
  check(solver.info().execution == fem::ExecutionModel::mpi, "regression: execution model");
  check(solver.info().supports(fem::ModuleId::multiphysics), "regression: supports multiphysics");
  check(!solver.info().supports(fem::ModuleId::cfd), "regression: multiphysics only");
  check(solver.status() == "idle", "regression: initial status is idle");

  solver.prepare(study);
  check(solver.status() == "prepared", "regression: status after prepare");
  solver.run();
  check(solver.status() == "solved", "regression: status after run");

  // Coupling: converged, with a reported iteration count and residual.
  check(solver.coupling_iterations() >= 1, "regression: at least one coupling iteration");
  check(solver.coupling_iterations() <= 50, "regression: coupling iterations below the limit");
  check(solver.coupling_residual() <= 1e-8, "regression: coupling residual below the tolerance");

  // Interface temperature continuity.
  check(solver.interface_temperature_jump() <= 1e-4,
        "regression: interface temperature jump " + to_string(solver.interface_temperature_jump()) +
            " K");

  // Normal heat flux balance: the fluid recovers the transferred solid flux.
  check(solver.interface_heat_flow() > 0.0,
        "regression: heat flows from the hot solid into the fluid (" +
            to_string(solver.interface_heat_flow()) + " W)");
  check(solver.interface_flux_residual() <= 1e-2,
        "regression: interface flux residual " + to_string(solver.interface_flux_residual()));

  // Energy conservation on all outer boundaries.
  const double scale =
      std::max(std::abs(solver.inlet_heat_flow()), std::abs(solver.outlet_heat_flow()));
  check(std::abs(solver.energy_imbalance()) <= 2e-2 * scale,
        "regression: energy imbalance " + to_string(solver.energy_imbalance()) + " W against " +
            to_string(scale) + " W");
  check(solver.inlet_heat_flow() < 0.0, "regression: inlet carries energy in");
  check(solver.outlet_heat_flow() > 0.0, "regression: outlet carries energy out");

  // Pinned regression values.
  constexpr double mean_interface_temperature_reference = 378.30516907254048;
  constexpr double interface_heat_flow_reference = 173.55864741931731;
  check(std::abs(solver.mean_interface_temperature() - mean_interface_temperature_reference) <=
            1e-5 * mean_interface_temperature_reference,
        "regression: mean interface temperature " + to_string(solver.mean_interface_temperature()) +
            " matches the pinned " + to_string(mean_interface_temperature_reference));
  check(std::abs(solver.interface_heat_flow() - interface_heat_flow_reference) <=
            1e-5 * interface_heat_flow_reference,
        "regression: interface heat flow " + to_string(solver.interface_heat_flow()) +
            " matches the pinned " + to_string(interface_heat_flow_reference));

  // Output: one fluid VTU with velocity, pressure and temperature, one solid
  // VTU with the temperature.
  check(std::filesystem::exists(output), "regression: fluid VTU exists");
  const std::string fluid_vtu = read_file(output);
  check(fluid_vtu.find("velocity") != std::string::npos,
        "regression: fluid VTU has the velocity field");
  check(fluid_vtu.find("pressure") != std::string::npos,
        "regression: fluid VTU has the pressure field");
  check(fluid_vtu.find("temperature") != std::string::npos,
        "regression: fluid VTU has the temperature field");

  const std::filesystem::path solid_output =
      output.parent_path() / (output.stem().string() + "_solid" + output.extension().string());
  check(std::filesystem::exists(solid_output), "regression: solid VTU exists");
  check(read_file(solid_output).find("temperature") != std::string::npos,
        "regression: solid VTU has the temperature field");

  std::cout.precision(17);
  std::cout << "regression: iterations " << solver.coupling_iterations() << ", residual "
            << solver.coupling_residual() << ", jump " << solver.interface_temperature_jump()
            << ", mean interface temperature " << solver.mean_interface_temperature()
            << ", interface heat flow " << solver.interface_heat_flow()
            << ", fluid interface heat flow " << solver.fluid_interface_heat_flow()
            << ", flux residual " << solver.interface_flux_residual() << ", inlet "
            << solver.inlet_heat_flow() << ", outlet " << solver.outlet_heat_flow()
            << ", imbalance " << solver.energy_imbalance() << '\n';
}

/// A wall heat flux instead of a wall temperature must feed the same energy
/// balance.
void check_neumann_wall(const ChtMesh &mesh, const std::filesystem::path &output) {
  fem::Study study = cht_study(mesh, output);
  study.boundary_conditions["boundary_10"] = "flux=1000";

  fem::ConjugateHeatTransfer<2> solver;
  solver.prepare(study);
  solver.run();
  check(solver.status() == "solved", "neumann: status after run");
  check(solver.coupling_residual() <= 1e-8, "neumann: coupling residual below the tolerance");
  check(solver.interface_heat_flow() > 0.0, "neumann: heat reaches the fluid");
  check(solver.interface_temperature_jump() <= 1e-4,
        "neumann: interface temperature jump " + to_string(solver.interface_temperature_jump()));
  const double scale =
      std::max(std::abs(solver.inlet_heat_flow()), std::abs(solver.outlet_heat_flow()));
  check(std::abs(solver.energy_imbalance()) <= 2e-2 * scale,
        "neumann: energy imbalance " + to_string(solver.energy_imbalance()));
  std::cout.precision(17);
  std::cout << "neumann: iterations " << solver.coupling_iterations() << ", mean interface "
            << solver.mean_interface_temperature() << ", interface heat flow "
            << solver.interface_heat_flow() << ", imbalance " << solver.energy_imbalance() << '\n';
}

} // namespace

int main() {
  const std::filesystem::path temp = std::filesystem::temp_directory_path();
  const ChtMesh mesh = write_cht_mesh(temp / "fem_test_cht.msh", /*nx=*/32, /*nyf=*/16, /*nys=*/8,
                                      /*length=*/2.0, /*fluid_height=*/1.0, /*solid_height=*/0.5);

  check_regression(mesh, temp / "fem_test_cht.vtu");
  check_neumann_wall(mesh, temp / "fem_test_cht_neumann.vtu");

  // --- Rejected inputs -----------------------------------------------------
  const auto run_with = [&](const auto &modify, const std::string &needle,
                            const std::string &what) {
    fem::Study broken = cht_study(mesh, temp / "fem_test_cht_broken.vtu");
    modify(broken);
    expect_throw(
        [&] {
          fem::ConjugateHeatTransfer<2> backend;
          backend.prepare(broken);
          backend.run();
        },
        needle, what);
  };

  run_with([](fem::Study &study) { study.materials.erase("fluid"); }, "fluid",
           "missing fluid material");
  run_with([](fem::Study &study) { study.materials["fluid"] = "thermal_conductivity=1"; },
           "dynamic viscosity", "missing viscosity");
  run_with([](fem::Study &study) { study.materials["fluid"] = "dynamic_viscosity=0"; }, "positive",
           "non-positive viscosity");
  run_with([](fem::Study &study) { study.materials["fluid"] = "magic=1"; }, "unknown property",
           "unknown fluid property");
  run_with([](fem::Study &study) { study.materials["solid"] = "magic=1"; }, "unknown property",
           "unknown solid property");
  run_with([](fem::Study &study) { study.boundary_conditions["boundary_99"] = "wall"; },
           "unknown boundary", "unknown boundary name");
  run_with([](fem::Study &study) { study.boundary_conditions["boundary_15"] = "teleport"; },
           "unsupported condition", "unknown boundary condition");
  run_with([](fem::Study &study) { study.solver_parameters["degree"] = "1"; }, "at least 2",
           "degree below Taylor-Hood");
  run_with([](fem::Study &study) { study.solver_parameters["relaxation"] = "magic"; }, "relaxation",
           "unknown relaxation");
  run_with([](fem::Study &study) { study.solver_parameters["tolerance"] = "2"; }, "tolerance",
           "tolerance outside (0, 1)");
  run_with([](fem::Study &study) { study.module = fem::ModuleId::thermal; },
           "does not support module", "module mismatch");

  expect_throw(
      [] {
        fem::ConjugateHeatTransfer<2> backend;
        backend.run();
      },
      "prepare", "run() before prepare()");

  if (failures != 0) {
    std::cerr << failures << " check(s) failed\n";
    return 1;
  }
  std::cout << "all CHT checks passed\n";
  return 0;
}
