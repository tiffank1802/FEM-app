// Verification of the pseudo-2D (Newman) battery cell backend.
//
// The cell is a lithium-metal half cell: a separator and a porous
// intercalation electrode between the lithium counter electrode (x = 0, the
// zero of potential) and the current collector (x = L). The equilibrium
// potential of the electrode is the Nernst relation
//
//   U(theta) = U_ref - (R T / F) ln(theta / (1 - theta)),  theta = c_s / c_max,
//
// so at rest the cell voltage is U(theta) and the overpotential vanishes.
//
// Case 1 - equilibrium: rest at two initial concentrations. The voltages must
// match the Nernst relation, their difference must match
// -(R T / F) ln[(theta_1 (1 - theta_2)) / (theta_2 (1 - theta_1))], the
// overpotential must vanish, and the VTU must carry the electrode fields.
//
// Case 2 - potentiostatic drive: a voltage just below the open-circuit
// voltage discharges the cell (positive current), just above it charges it
// (negative current).
//
// Case 3 - galvanostatic discharge at two C-rates: at the same delivered
// capacity the voltage is lower and the overpotential larger at the higher
// rate, the lithium inserted into the particles equals the charge passed
// over F, the salt inventory of the electrolyte is conserved, the average
// stoichiometry follows the delivered capacity, and a voltage cutoff is
// reached at a lower capacity at the higher rate.
//
// Error cases cover missing and non-positive material data, wrong boundary
// conditions, an unsupported module and run() before prepare().

#include <fem/io/mesh_reader.h>
#include <fem/solvers/battery_cell.h>

#include <deal.II/grid/tria.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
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

void check_close(const double value, const double expected, const double tolerance,
                 const std::string &what) {
  const double scale = std::max(std::abs(expected), 1e-300);
  const double error = std::abs(value - expected) / scale;
  std::cout << "  " << what << ": value " << value << ", expected " << expected
            << ", relative error " << error << '\n';
  if (!(error <= tolerance)) {
    std::cerr << "FAIL: " << what << ": " << value << " vs " << expected << " (relative error "
              << error << " > " << tolerance << ")\n";
    ++failures;
  }
}

void check_absolute(const double value, const double expected, const double tolerance,
                    const std::string &what) {
  const double error = std::abs(value - expected);
  std::cout << "  " << what << ": value " << value << ", expected " << expected
            << ", absolute error " << error << '\n';
  if (!(error <= tolerance)) {
    std::cerr << "FAIL: " << what << ": " << value << " vs " << expected << " (absolute error "
              << error << " > " << tolerance << ")\n";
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

/// Full-precision number for study entries.
std::string number(const double value) {
  std::ostringstream stream;
  stream.precision(17);
  stream << value;
  return stream.str();
}

/// One named point-data array of a VTU file written by DataOut in ASCII mode.
struct VtuArray {
  std::vector<double> values;
};

/// Minimal ASCII VTU reader: collects the named DataArrays written by
/// DataOut (point or cell data).
class VtuFile {
public:
  explicit VtuFile(const std::filesystem::path &path) {
    const std::string text = read_file(path);
    std::size_t position = 0;
    while ((position = text.find("<DataArray", position)) != std::string::npos) {
      const std::size_t header_end = text.find('>', position);
      const std::size_t body_end = text.find("</DataArray>", header_end);
      if (header_end == std::string::npos || body_end == std::string::npos) {
        throw std::runtime_error("malformed VTU DataArray in '" + path.string() + "'");
      }
      const std::string header = text.substr(position, header_end - position);
      const std::string body = text.substr(header_end + 1, body_end - header_end - 1);
      VtuArray array;
      std::istringstream values(body);
      double value = 0.0;
      while (values >> value) {
        array.values.push_back(value);
      }
      std::string name;
      if (const std::size_t found = header.find("Name=\""); found != std::string::npos) {
        name = header.substr(found + 6, header.find('"', found + 6) - found - 6);
      }
      if (!name.empty()) {
        arrays_[name] = std::move(array);
      }
      position = body_end + 11;
    }
  }

  bool has(const std::string &name) const { return arrays_.count(name) != 0; }

  const VtuArray &array(const std::string &name) const {
    const auto found = arrays_.find(name);
    if (found == arrays_.end()) {
      throw std::runtime_error("VTU file has no array named '" + name + "'");
    }
    return found->second;
  }

private:
  std::map<std::string, VtuArray> arrays_;
};

/// A rectangle mesh on disk plus the boundary ids the solver sees after
/// reading it back.
struct RectangleMesh {
  std::string path;
  std::map<std::string, unsigned int> boundary; // left, right, bottom, top
};

/// Writes [0, length] x [0, height] meshed nx x ny quads in Gmsh MSH 2.2 with
/// one physical surface and physical lines per outer side.
RectangleMesh write_rectangle_mesh(const std::filesystem::path &path, const double length,
                                   const double height, const unsigned int nx,
                                   const unsigned int ny) {
  std::ofstream out(path);
  if (!out) {
    throw std::runtime_error("cannot open mesh file '" + path.string() + "'");
  }
  out.precision(17);
  out << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
  out << "$PhysicalNames\n5\n";
  out << "1 10 \"left\"\n1 11 \"right\"\n1 12 \"bottom\"\n1 13 \"top\"\n2 1 \"block\"\n";
  out << "$EndPhysicalNames\n";

  const auto node = [&](const unsigned int i, const unsigned int j) {
    return j * (nx + 1) + i + 1;
  };
  const auto x = [&](const unsigned int i) { return length * i / nx; };
  const auto y = [&](const unsigned int j) { return height * j / ny; };

  out << "$Nodes\n" << (nx + 1) * (ny + 1) << '\n';
  for (unsigned int j = 0; j <= ny; ++j) {
    for (unsigned int i = 0; i <= nx; ++i) {
      out << node(i, j) << ' ' << x(i) << ' ' << y(j) << " 0\n";
    }
  }
  out << "$EndNodes\n";

  out << "$Elements\n" << 2 * ny + 2 * nx + nx * ny << '\n';
  unsigned int element = 1;
  const auto line = [&](const unsigned int a, const unsigned int b, const unsigned int physical) {
    out << element++ << " 1 2 " << physical << " 0 " << a << ' ' << b << '\n';
  };
  for (unsigned int j = 0; j < ny; ++j) {
    line(node(0, j), node(0, j + 1), 10);
    line(node(nx, j), node(nx, j + 1), 11);
  }
  for (unsigned int i = 0; i < nx; ++i) {
    line(node(i, 0), node(i + 1, 0), 12);
    line(node(i, ny), node(i + 1, ny), 13);
  }
  for (unsigned int j = 0; j < ny; ++j) {
    for (unsigned int i = 0; i < nx; ++i) {
      out << element++ << " 3 2 1 0 " << node(i, j) << ' ' << node(i + 1, j) << ' '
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
  for (const auto &cell : read_back.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary()) {
        continue;
      }
      const dealii::Point<2> center = cell->face(face)->center();
      const unsigned int id = static_cast<unsigned int>(cell->face(face)->boundary_id());
      if (std::abs(center[0]) < 1e-12) {
        mesh.boundary["left"] = id;
      } else if (std::abs(center[0] - length) < 1e-12) {
        mesh.boundary["right"] = id;
      } else if (std::abs(center[1]) < 1e-12) {
        mesh.boundary["bottom"] = id;
      } else if (std::abs(center[1] - height) < 1e-12) {
        mesh.boundary["top"] = id;
      }
    }
  }
  if (mesh.boundary.size() != 4) {
    throw std::runtime_error("rectangle mesh classification failed");
  }
  return mesh;
}

std::string boundary_name(const RectangleMesh &mesh, const std::string &side) {
  return "boundary_" + std::to_string(mesh.boundary.at(side));
}

// ---- Cell parameters shared by the cases -----------------------------------
constexpr double solid_diffusivity = 1e-14;     // m^2/s
constexpr double electrolyte_diffusivity = 2.5e-10;
constexpr double ionic_conductivity = 1.0;      // S/m
constexpr double transference_number = 0.4;
constexpr double maximum_concentration = 4.8e4; // mol/m^3
constexpr double exchange_current = 2000.0;     // A/m^2
constexpr double electrode_thickness = 100e-6;  // m
constexpr double separator_thickness = 25e-6;   // m
constexpr double initial_concentration = 1.2e4;
constexpr double particle_radius = 1e-6;
constexpr double porosity = 0.4;
constexpr double electrolyte_concentration = 1000.0;
constexpr double temperature = 298.15;
constexpr double reference_potential = 3.9;
constexpr double cell_length = electrode_thickness + separator_thickness;

constexpr double gas_constant = 8.31446261815324;
constexpr double faraday = 96485.3321233;

/// Nernst equilibrium potential, written independently of the backend.
double nernst(const double theta) {
  return reference_potential -
         gas_constant * temperature / faraday * std::log(theta / (1.0 - theta));
}

/// The documented material string.
std::string material_text() {
  return "solid_diffusivity=" + number(solid_diffusivity) +
         ";electrolyte_diffusivity=" + number(electrolyte_diffusivity) +
         ";ionic_conductivity=" + number(ionic_conductivity) +
         ";transference_number=" + number(transference_number) +
         ";maximum_concentration=" + number(maximum_concentration) +
         ";exchange_current_density=" + number(exchange_current) +
         ";electrode_thickness=" + number(electrode_thickness) +
         ";initial_concentration=" + number(initial_concentration) +
         ";separator_thickness=" + number(separator_thickness) +
         ";particle_radius=" + number(particle_radius) + ";porosity=" + number(porosity) +
         ";electrolyte_concentration=" + number(electrolyte_concentration) +
         ";temperature=" + number(temperature) +
         ";reference_potential=" + number(reference_potential);
}

fem::Study make_study(const RectangleMesh &mesh, const std::string &condition,
                      const double end_time, const double time_step,
                      const std::string &output) {
  fem::Study study;
  study.module = fem::ModuleId::multiphysics;
  study.mesh_path = mesh.path;
  study.materials["domain"] = material_text();
  study.boundary_conditions[boundary_name(mesh, "left")] = condition;
  study.solver_parameters["end_time"] = number(end_time);
  study.solver_parameters["time_step"] = number(time_step);
  study.solver_parameters["output"] = output;
  study.solver_parameters["through_cell_cells"] = "30";
  study.solver_parameters["radial_cells"] = "6";
  return study;
}

/// Stoichiometric capacity of the electrode between two stoichiometries,
/// C/m^2.
double stoichiometric_capacity(const double from, const double to) {
  return faraday * (1.0 - porosity) * maximum_concentration * electrode_thickness *
         std::abs(to - from);
}

} // namespace

int main() {
  const std::filesystem::path temp = std::filesystem::temp_directory_path();
  const RectangleMesh mesh =
      write_rectangle_mesh(temp / "fem_test_battery_cell.msh", cell_length, 5e-5, 8, 1);
  const double initial_theta = initial_concentration / maximum_concentration;

  // ---- Case 1: equilibrium open-circuit voltage ----------------------------
  {
    std::cout << "equilibrium open-circuit voltage:\n";
    struct RunResult {
      double voltage = 0.0;
      double overpotential = 0.0;
      double stoichiometry = 0.0;
      double current = 0.0;
    };
    const auto run_at = [&](const double concentration) {
      fem::Study study = make_study(mesh, "rest", 10.0, 10.0,
                                    (temp / "fem_test_battery_ocv.vtu").string());
      study.materials["domain"] =
          material_text() + ";initial_concentration=" + number(concentration);
      fem::BatteryCell<2> solver;
      check(solver.info().id == "dealii-battery-cell", "backend id");
      check(solver.info().engine == "dealii", "backend engine");
      check(solver.info().supports(fem::ModuleId::multiphysics),
            "backend supports multiphysics");
      check(solver.status() == "idle", "initial status is idle");
      solver.prepare(study);
      check(solver.status() == "prepared", "status after prepare");
      solver.run();
      check(solver.status() == "solved", "status after run");
      return RunResult{solver.voltage(), solver.overpotential(), solver.average_stoichiometry(),
                       solver.current()};
    };

    const RunResult low = run_at(0.25 * maximum_concentration);
    check_close(low.voltage, nernst(0.25), 1e-6, "rest voltage at theta = 0.25");
    check_absolute(low.overpotential, 0.0, 1e-6, "rest overpotential at theta = 0.25");
    check_close(low.stoichiometry, 0.25, 1e-9, "rest stoichiometry at theta = 0.25");
    check_absolute(low.current, 0.0, 1e-12, "rest current");

    const RunResult high = run_at(0.75 * maximum_concentration);
    check_close(high.voltage, nernst(0.75), 1e-6, "rest voltage at theta = 0.75");
    const double expected_difference =
        -gas_constant * temperature / faraday *
        std::log((0.25 * (1.0 - 0.75)) / (0.75 * (1.0 - 0.25)));
    check_close(low.voltage - high.voltage, expected_difference, 1e-6,
                "Nernst voltage difference between theta = 0.25 and 0.75");

    // The VTU carries the through-cell fields.
    const VtuFile vtu(temp / "fem_test_battery_ocv.vtu");
    check(vtu.has("electrolyte_concentration"), "VTU has the electrolyte concentration");
    check(vtu.has("electrolyte_potential"), "VTU has the electrolyte potential");
    check(vtu.has("surface_concentration"), "VTU has the surface concentration");
    check(vtu.has("overpotential"), "VTU has the overpotential");
    check(vtu.has("region"), "VTU has the region marker");
    bool has_separator = false;
    bool has_electrode = false;
    for (const double value : vtu.array("region").values) {
      has_separator = has_separator || value == 0.0;
      has_electrode = has_electrode || value == 1.0;
    }
    check(has_separator && has_electrode, "VTU region marker covers separator and electrode");
    double max_concentration_error = 0.0;
    for (const double value : vtu.array("electrolyte_concentration").values) {
      max_concentration_error =
          std::max(max_concentration_error, std::abs(value - electrolyte_concentration));
    }
    check(max_concentration_error < 1e-9, "rest electrolyte concentration stays uniform");
  }

  // ---- Case 2: potentiostatic drive sets the current direction -------------
  {
    std::cout << "potentiostatic drive:\n";
    const double open_circuit = nernst(initial_theta);
    struct RunResult {
      double voltage = 0.0;
      double current = 0.0;
    };
    const auto run_at = [&](const double voltage, const std::string &name) {
      fem::Study study = make_study(mesh, "voltage=" + number(voltage), 5.0, 5.0,
                                    (temp / name).string());
      fem::BatteryCell<2> solver;
      solver.prepare(study);
      solver.run();
      return RunResult{solver.voltage(), solver.current()};
    };
    const RunResult discharge = run_at(open_circuit - 0.05, "fem_test_battery_ps_discharge.vtu");
    const RunResult charge = run_at(open_circuit + 0.05, "fem_test_battery_ps_charge.vtu");
    std::cout << "  discharge current " << discharge.current << ", charge current "
              << charge.current << '\n';
    check(discharge.current > 1.0, "voltage below open circuit discharges the cell");
    check(charge.current < -1.0, "voltage above open circuit charges the cell");
    check(discharge.voltage < charge.voltage, "discharge voltage below charge voltage");
  }

  // ---- Case 3: galvanostatic discharge -------------------------------------
  {
    std::cout << "galvanostatic discharge:\n";
    // 0.5C delivered over 720 s equals 1C delivered over 360 s.
    const double capacity_1c = stoichiometric_capacity(initial_theta, 1.0) / 3600.0;
    const double current_half = 0.5 * capacity_1c;
    const double current_one = 1.0 * capacity_1c;

    struct RunResult {
      double voltage = 0.0;
      double overpotential = 0.0;
      double capacity = 0.0;
      double solid_lithium = 0.0;
      double electrolyte_lithium = 0.0;
      double stoichiometry = 0.0;
      double time = 0.0;
      std::vector<fem::BatteryCell<2>::Sample> samples;
    };

    const auto run = [&](const double current, const double end_time, const double time_step,
                         const std::string &name, const bool cutoff) {
      fem::Study study =
          make_study(mesh, "current=" + number(current), end_time, time_step,
                     (temp / name).string());
      if (cutoff) {
        study.solver_parameters["cutoff_voltage"] = "3.72";
      }
      fem::BatteryCell<2> solver;
      solver.prepare(study);
      solver.run();
      return RunResult{solver.voltage(),
                       solver.overpotential(),
                       solver.capacity(),
                       solver.solid_lithium(),
                       solver.electrolyte_lithium(),
                       solver.average_stoichiometry(),
                       solver.samples().empty() ? 0.0 : solver.samples().back().time,
                       solver.samples()};
    };

    const RunResult half = run(current_half, 720.0, 20.0, "fem_test_battery_half.vtu", false);
    const RunResult one = run(current_one, 360.0, 20.0, "fem_test_battery_one.vtu", false);

    std::cout << "  voltage at 0.5C " << half.voltage << ", at 1C " << one.voltage << '\n';
    check(one.voltage < half.voltage, "voltage decreases with C-rate at equal capacity");
    std::cout << "  overpotential at 0.5C " << half.overpotential << ", at 1C "
              << one.overpotential << '\n';
    check(one.overpotential < half.overpotential,
          "overpotential grows (more negative) with C-rate");
    check(half.voltage < nernst(initial_theta), "discharge voltage is below open circuit");
    check_close(half.capacity, current_half * 720.0, 1e-12, "delivered capacity is I t");

    // Lithium inserted into the particles equals the charge passed over F.
    const double initial_solid = (1.0 - porosity) * electrode_thickness * initial_concentration;
    check_close(half.solid_lithium - initial_solid, half.capacity / faraday, 1e-6,
                "particle lithium gain equals charge over F");
    check_close(one.solid_lithium - initial_solid, one.capacity / faraday, 1e-6,
                "particle lithium gain equals charge over F at 1C");

    // The salt inventory of the electrolyte is conserved (the anion-blocking
    // flux at the lithium electrode balances the reaction).
    const double initial_salt = porosity * cell_length * electrolyte_concentration;
    check_close(half.electrolyte_lithium, initial_salt, 1e-6,
                "electrolyte salt inventory is conserved");
    check_close(one.electrolyte_lithium, initial_salt, 1e-6,
                "electrolyte salt inventory is conserved at 1C");

    // Average stoichiometry follows the delivered capacity.
    const double expected_theta =
        initial_theta + half.capacity /
                            (faraday * (1.0 - porosity) * electrode_thickness *
                             maximum_concentration);
    check_close(half.stoichiometry, expected_theta, 1e-6,
                "average stoichiometry follows the capacity");

    // Voltage decreases along the discharge.
    check(half.samples.size() == 36, "half-C run has 36 samples");
    bool monotone = true;
    for (std::size_t i = 1; i < half.samples.size(); ++i) {
      monotone = monotone && half.samples[i].voltage < half.samples[i - 1].voltage;
    }
    check(monotone, "voltage decreases during the discharge");

    // A voltage cutoff is reached earlier at the higher C-rate.
    const RunResult half_cutoff =
        run(current_half, 20000.0, 20.0, "fem_test_battery_half_cutoff.vtu", true);
    const RunResult one_cutoff =
        run(current_one, 20000.0, 20.0, "fem_test_battery_one_cutoff.vtu", true);
    std::cout << "  cutoff time at 0.5C " << half_cutoff.time << ", at 1C " << one_cutoff.time
              << '\n';
    std::cout << "  cutoff capacity at 0.5C " << half_cutoff.capacity << ", at 1C "
              << one_cutoff.capacity << '\n';
    check(one_cutoff.voltage <= 3.72, "1C run stops at the cutoff");
    check(one_cutoff.time < half_cutoff.time, "the cutoff is reached sooner at a higher C-rate");
    check(half_cutoff.capacity > one_cutoff.capacity,
          "the cutoff capacity decreases with C-rate");
  }

  // ---- Error cases --------------------------------------------------------
  {
    fem::Study study = make_study(mesh, "current=10", 10.0, 5.0,
                                  (temp / "fem_test_battery_errors.vtu").string());

    const auto expect_run_error = [&](fem::Study broken, const std::string &needle,
                                      const std::string &what) {
      expect_throw(
          [&] {
            fem::BatteryCell<2> backend;
            backend.prepare(broken);
            backend.run();
          },
          needle, what);
    };

    // Missing required material parameter.
    {
      fem::Study broken = study;
      broken.materials["domain"] = "electrode_thickness=100um";
      expect_run_error(broken, "solid_diffusivity", "missing material parameters");
    }
    // Negative diffusivity.
    {
      fem::Study broken = study;
      broken.materials["domain"] = material_text() + ";solid_diffusivity=-1e-14";
      expect_run_error(broken, "solid_diffusivity must be positive", "negative solid diffusivity");
    }
    // Negative electrolyte diffusivity.
    {
      fem::Study broken = study;
      broken.materials["domain"] = material_text() + ";electrolyte_diffusivity=-2.5e-10";
      expect_run_error(broken, "electrolyte_diffusivity must be positive",
                       "negative electrolyte diffusivity");
    }
    // Initial concentration above the maximum.
    {
      fem::Study broken = study;
      broken.materials["domain"] =
          material_text() + ";initial_concentration=" + number(2.0 * maximum_concentration);
      expect_run_error(broken, "initial_concentration", "initial concentration above maximum");
    }
    // Unknown material property.
    {
      fem::Study broken = study;
      broken.materials["domain"] = material_text() + ";mass_density=1";
      expect_run_error(broken, "unknown property", "unknown material property");
    }
    // Both current and voltage.
    {
      fem::Study broken = study;
      broken.boundary_conditions[boundary_name(mesh, "left")] = "current=1;voltage=4";
      expect_run_error(broken, "more than one cell condition", "current and voltage combined");
    }
    // Unsupported condition.
    {
      fem::Study broken = study;
      broken.boundary_conditions[boundary_name(mesh, "left")] = "clamped";
      expect_run_error(broken, "unsupported condition", "unsupported condition");
    }
    // Unknown boundary name.
    {
      fem::Study broken = study;
      broken.boundary_conditions.clear();
      broken.boundary_conditions["collector"] = "current=1";
      expect_run_error(broken, "collector", "unknown boundary name");
    }
    // No boundary condition.
    {
      fem::Study broken = study;
      broken.boundary_conditions.clear();
      expect_run_error(broken, "boundary condition", "missing boundary condition");
    }
    // Two boundary condition entries.
    {
      fem::Study broken = study;
      broken.boundary_conditions[boundary_name(mesh, "right")] = "rest";
      expect_run_error(broken, "exactly one boundary condition", "two boundary conditions");
    }
    // Missing end time.
    {
      fem::Study broken = study;
      broken.solver_parameters.erase("end_time");
      expect_run_error(broken, "end_time", "missing end time");
    }
    // Missing time step.
    {
      fem::Study broken = study;
      broken.solver_parameters.erase("time_step");
      expect_run_error(broken, "time_step", "missing time step");
    }
    // The mesh does not span the cell.
    {
      const RectangleMesh wide =
          write_rectangle_mesh(temp / "fem_test_battery_wide.msh", 2.0 * cell_length, 5e-5, 4, 1);
      fem::Study broken = study;
      broken.mesh_path = wide.path;
      broken.boundary_conditions.clear();
      broken.boundary_conditions[boundary_name(wide, "left")] = "current=1";
      expect_run_error(broken, "the mesh spans", "mesh extent mismatch");
    }
    // Wrong module for the backend.
    {
      fem::Study broken = study;
      broken.module = fem::ModuleId::thermal;
      expect_throw(
          [&] {
            fem::BatteryCell<2> backend;
            backend.prepare(broken);
          },
          "does not support module", "wrong module");
    }
    // A backend cannot run before prepare().
    {
      fem::BatteryCell<2> backend;
      expect_throw([&] { backend.run(); }, "prepare", "run() before prepare()");
    }
  }

  std::cout << (failures == 0 ? "all battery cell checks passed\n"
                             : std::to_string(failures) + " battery cell checks failed\n");
  return failures == 0 ? 0 : 1;
}
