#include <fem/solvers/battery_cell.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/types.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fem {
namespace {

/// Physical constants, SI (CODATA 2018).
constexpr double faraday_constant = 96485.3321233; // C/mol
constexpr double gas_constant = 8.31446261815324;   // J/(mol K)
constexpr double pi = 3.14159265358979323846;

constexpr const char *domain_material = "domain";

/// Symmetric Butler-Volmer transfer coefficient.
constexpr double charge_transfer_coefficient = 0.5;

std::string trim(std::string text) {
  const auto not_space = [](const unsigned char character) { return std::isspace(character) == 0; };
  text.erase(text.begin(), std::find_if(text.begin(), text.end(), not_space));
  text.erase(std::find_if(text.rbegin(), text.rend(), not_space).base(), text.end());
  return text;
}

double parse_double(const std::string &text, const std::string &what) {
  if (text.empty()) {
    throw std::runtime_error(what + " is empty");
  }
  std::size_t consumed = 0;
  double value = 0.0;
  try {
    value = std::stod(text, &consumed);
  } catch (const std::exception &) {
    throw std::runtime_error(what + " '" + text + "' is not a number");
  }
  if (consumed != text.size() || !std::isfinite(value)) {
    throw std::runtime_error(what + " '" + text + "' is not a finite number");
  }
  return value;
}

unsigned int parse_positive_integer(const std::string &text, const std::string &what) {
  const double value = parse_double(text, what);
  if (value < 1.0 || value != std::floor(value) || value > 1.0e6) {
    throw std::runtime_error(what + " '" + text + "' must be a positive integer");
  }
  return static_cast<unsigned int>(value);
}

/// A length in metres; a unit may be given ("100 um", "1 mm").
double parse_length(const std::string &text, const std::string &what) {
  try {
    const Quantity quantity = parse_quantity(text);
    if (quantity.unit.empty()) {
      return quantity.value;
    }
    return to_si(quantity, QuantityKind::length);
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

/// A conductivity in S/m; a unit may be given ("1 S/m").
double parse_conductivity(const std::string &text, const std::string &what) {
  try {
    const Quantity quantity = parse_quantity(text);
    if (quantity.unit.empty()) {
      return quantity.value;
    }
    return to_si(quantity, QuantityKind::electric_conductivity);
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

/// One `key=value` entry of a material or boundary string.
struct Entry {
  std::string key;
  std::string value;
};

/// Splits a `;`-separated `key=value` list.
std::vector<Entry> split_entries(const std::string &text, const std::string &what) {
  std::vector<Entry> entries;
  std::istringstream stream(text);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      entries.push_back({item, ""});
    } else {
      entries.push_back({trim(item.substr(0, equals)), trim(item.substr(equals + 1))});
    }
  }
  if (entries.empty()) {
    throw std::runtime_error(what + " is empty");
  }
  return entries;
}

BatteryMaterial parse_material(const Study &study) {
  const auto entry = study.materials.find(domain_material);
  if (entry == study.materials.end()) {
    throw std::runtime_error(
        "battery cell needs a 'domain' material, e.g. "
        "solid_diffusivity=1e-14; electrolyte_diffusivity=2.5e-10; "
        "ionic_conductivity=1; transference_number=0.4; maximum_concentration=4.8e4; "
        "exchange_current_density=100; electrode_thickness=100um; "
        "initial_concentration=1.2e4");
  }

  BatteryMaterial material;
  bool has_separator_thickness = false;
  bool has_separator_porosity = false;
  for (const auto &item : split_entries(entry->second, "material 'domain'")) {
    const std::string &key = item.key;
    const std::string &value = item.value;
    const std::string what = "material 'domain' " + key;
    if (key == "solid_diffusivity" || key == "D_s") {
      material.solid_diffusivity = parse_double(value, what);
    } else if (key == "electrolyte_diffusivity" || key == "D_e") {
      material.electrolyte_diffusivity = parse_double(value, what);
    } else if (key == "ionic_conductivity" || key == "kappa") {
      material.ionic_conductivity = parse_conductivity(value, what);
    } else if (key == "transference_number" || key == "t_plus") {
      material.transference_number = parse_double(value, what);
    } else if (key == "maximum_concentration" || key == "c_max") {
      material.maximum_concentration = parse_double(value, what);
    } else if (key == "exchange_current_density" || key == "i_0") {
      material.exchange_current_density = parse_double(value, what);
    } else if (key == "electrode_thickness" || key == "L_e") {
      material.electrode_thickness = parse_length(value, what);
    } else if (key == "initial_concentration" || key == "c_0") {
      material.initial_concentration = parse_double(value, what);
    } else if (key == "separator_thickness" || key == "L_s") {
      material.separator_thickness = parse_length(value, what);
      has_separator_thickness = true;
    } else if (key == "particle_radius" || key == "R_p") {
      material.particle_radius = parse_length(value, what);
    } else if (key == "porosity" || key == "epsilon") {
      material.porosity = parse_double(value, what);
    } else if (key == "separator_porosity") {
      material.separator_porosity = parse_double(value, what);
      has_separator_porosity = true;
    } else if (key == "electrolyte_concentration" || key == "c_e0") {
      material.electrolyte_concentration = parse_double(value, what);
    } else if (key == "temperature" || key == "T") {
      material.temperature = parse_double(value, what);
    } else if (key == "reference_potential" || key == "U_ref") {
      material.reference_potential = parse_double(value, what);
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key +
                               "' (supported: solid_diffusivity, electrolyte_diffusivity, "
                               "ionic_conductivity, transference_number, "
                               "maximum_concentration, exchange_current_density, "
                               "electrode_thickness, initial_concentration, "
                               "separator_thickness, particle_radius, porosity, "
                               "separator_porosity, electrolyte_concentration, "
                               "temperature, reference_potential)");
    }
  }
  if (!has_separator_thickness) {
    material.separator_thickness = material.electrode_thickness;
  }
  if (!has_separator_porosity) {
    material.separator_porosity = material.porosity;
  }

  std::string reason;
  if (!material.valid(&reason)) {
    throw std::runtime_error("material 'domain': " + reason);
  }
  return material;
}

/// Cell-level operating condition: the current density or the voltage is
/// held.
struct CellCondition {
  enum class Kind { current, voltage };
  Kind kind = Kind::current;
  /// Current density in A/m^2 (positive for discharge) or voltage in V.
  double value = 0.0;
};

CellCondition parse_condition(const Study &study, const MeshMeta &meta) {
  if (study.boundary_conditions.empty()) {
    throw std::runtime_error(
        "battery cell needs one boundary condition entry, e.g. 'current=1' or 'voltage=4'");
  }
  if (study.boundary_conditions.size() > 1) {
    throw std::runtime_error("battery cell takes exactly one boundary condition entry, got " +
                             std::to_string(study.boundary_conditions.size()));
  }

  const auto &[name, value] = *study.boundary_conditions.begin();
  std::set<std::string> known;
  for (const auto &boundary : meta.boundary_names) {
    known.insert(boundary.second);
  }
  if (known.count(name) == 0) {
    std::string available;
    for (const auto &boundary : known) {
      if (!available.empty()) {
        available += ", ";
      }
      available += boundary;
    }
    throw std::runtime_error("unknown boundary name '" + name + "' (known: " +
                             (available.empty() ? "none" : available) + ")");
  }

  CellCondition condition;
  bool has_current = false;
  bool has_voltage = false;
  for (const auto &item : split_entries(value, "boundary '" + name + "'")) {
    const std::string what = "boundary '" + name + "' " + item.key;
    if (item.key == "current" || item.key == "voltage" || item.key == "rest" ||
        item.key == "open_circuit") {
      if (has_current || has_voltage) {
        throw std::runtime_error("boundary '" + name +
                                 "' has more than one cell condition (current, voltage and "
                                 "rest cannot be combined)");
      }
      if (item.key == "current") {
        has_current = true;
        condition.kind = CellCondition::Kind::current;
        condition.value = parse_double(item.value, what);
      } else if (item.key == "voltage") {
        has_voltage = true;
        condition.kind = CellCondition::Kind::voltage;
        condition.value = parse_double(item.value, what);
      } else {
        has_current = true;
        condition.kind = CellCondition::Kind::current;
        condition.value = 0.0;
      }
    } else {
      throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + item.key +
                               "' (expected 'current=<value>', 'voltage=<value>' or 'rest')");
    }
  }
  return condition;
}

std::optional<std::string> find_parameter(const Study &study, const std::string &key) {
  const auto found = study.solver_parameters.find(key);
  if (found == study.solver_parameters.end()) {
    return std::nullopt;
  }
  return found->second;
}

double double_parameter(const Study &study, const std::string &key, const double fallback) {
  const auto text = find_parameter(study, key);
  if (!text) {
    return fallback;
  }
  return parse_double(trim(*text), "solver parameter '" + key + "'");
}

/// Through-cell finite-volume grid: one material per cell, uniform within the
/// separator and within the electrode, aligned at their interface.
struct ThroughCellGrid {
  /// Coordinates of the cell faces, size n + 1; face 0 is the lithium counter
  /// electrode, face n the current collector.
  std::vector<double> face;
  /// Cell centres and widths, size n.
  std::vector<double> center;
  std::vector<double> width;
  /// Region of every cell.
  std::vector<bool> electrode;
  std::vector<double> porosity;
  /// Effective salt diffusivity and ionic conductivity (Bruggeman).
  std::vector<double> diffusion;
  std::vector<double> conductivity;
  /// Specific particle surface a_s = 3 (1 - eps) / R_p, zero in the separator.
  std::vector<double> specific_area;
  /// Electrode index of every cell (-1 outside the electrode) and the
  /// electrolyte cell of every electrode cell.
  std::vector<int> electrode_cell;
  std::vector<int> cell_of_electrode;
  /// Face conductances, size n + 1 (faces 0 and n unused).
  std::vector<double> face_diffusion;
  std::vector<double> face_conductivity;
  unsigned int n_electrode = 0;
  double length = 0.0;
  double separator_length = 0.0;
};

ThroughCellGrid build_grid(const BatteryMaterial &material, const unsigned int total_cells) {
  const double length_electrode = material.electrode_thickness;
  const double length_separator = material.separator_thickness;
  const double length = length_separator + length_electrode;
  const unsigned int total = std::max(total_cells, 4u);

  unsigned int n_separator = 0;
  if (length_separator > 0.0) {
    n_separator = static_cast<unsigned int>(std::lround(total * length_separator / length));
    n_separator = std::clamp(n_separator, 1u, total - 1);
  }
  const unsigned int n_electrode = total - n_separator;

  ThroughCellGrid grid;
  for (unsigned int i = 0; i < n_separator; ++i) {
    grid.width.push_back(length_separator / n_separator);
    grid.electrode.push_back(false);
  }
  for (unsigned int i = 0; i < n_electrode; ++i) {
    grid.width.push_back(length_electrode / n_electrode);
    grid.electrode.push_back(true);
  }

  const unsigned int n = static_cast<unsigned int>(grid.width.size());
  grid.face.resize(n + 1);
  grid.face[0] = 0.0;
  for (unsigned int i = 0; i < n; ++i) {
    grid.face[i + 1] = grid.face[i] + grid.width[i];
    grid.center.push_back(0.5 * (grid.face[i] + grid.face[i + 1]));
  }

  grid.porosity.resize(n);
  grid.diffusion.resize(n);
  grid.conductivity.resize(n);
  grid.specific_area.assign(n, 0.0);
  grid.electrode_cell.assign(n, -1);
  for (unsigned int i = 0; i < n; ++i) {
    const double porosity = grid.electrode[i] ? material.porosity : material.separator_porosity;
    const double bruggeman = std::pow(porosity, 1.5);
    grid.porosity[i] = porosity;
    grid.diffusion[i] = material.electrolyte_diffusivity * bruggeman;
    grid.conductivity[i] = material.ionic_conductivity * bruggeman;
    if (grid.electrode[i]) {
      grid.electrode_cell[i] = static_cast<int>(grid.cell_of_electrode.size());
      grid.cell_of_electrode.push_back(static_cast<int>(i));
      grid.specific_area[i] = 3.0 * (1.0 - porosity) / material.particle_radius;
    }
  }
  grid.n_electrode = static_cast<unsigned int>(grid.cell_of_electrode.size());
  grid.length = length;
  grid.separator_length = length_separator;

  // Harmonic mean conductance at the faces between cells: the flux through a
  // face is (value_i - value_j) / (dx_i / (2 D_i) + dx_j / (2 D_j)).
  grid.face_diffusion.assign(n + 1, 0.0);
  grid.face_conductivity.assign(n + 1, 0.0);
  for (unsigned int f = 1; f < n; ++f) {
    grid.face_diffusion[f] = 1.0 / (0.5 * grid.width[f - 1] / grid.diffusion[f - 1] +
                                   0.5 * grid.width[f] / grid.diffusion[f]);
    grid.face_conductivity[f] = 1.0 / (0.5 * grid.width[f - 1] / grid.conductivity[f - 1] +
                                      0.5 * grid.width[f] / grid.conductivity[f]);
  }
  return grid;
}

/// Radial finite-volume grid of one spherical particle: cell i spans
/// [i dr, (i + 1) dr].
struct RadialGrid {
  double dr = 0.0;
  double radius = 0.0;
  std::vector<double> center; // r of the cell centres
  std::vector<double> volume; // 4/3 pi (r_{i+1}^3 - r_i^3)
  std::vector<double> area;   // 4 pi r_i^2 at the lower face of cell i
};

RadialGrid radial_grid(const double radius, const unsigned int cells) {
  RadialGrid grid;
  grid.radius = radius;
  grid.dr = radius / cells;
  for (unsigned int i = 0; i < cells; ++i) {
    const double lower = i * grid.dr;
    const double upper = (i + 1) * grid.dr;
    grid.center.push_back(0.5 * (lower + upper));
    grid.volume.push_back(4.0 / 3.0 * pi * (upper * upper * upper - lower * lower * lower));
    grid.area.push_back(4.0 * pi * lower * lower);
  }
  return grid;
}

/// Solves a tridiagonal system with the Thomas algorithm, in place: the
/// solution replaces @p rhs.
void solve_tridiagonal(const std::vector<double> &lower, std::vector<double> diagonal,
                       const std::vector<double> &upper, std::vector<double> &rhs) {
  const std::size_t n = rhs.size();
  for (std::size_t i = 1; i < n; ++i) {
    const double factor = lower[i] / diagonal[i - 1];
    diagonal[i] -= factor * upper[i - 1];
    rhs[i] -= factor * rhs[i - 1];
  }
  rhs[n - 1] /= diagonal[n - 1];
  for (std::size_t i = n - 1; i-- > 0;) {
    rhs[i] = (rhs[i] - upper[i] * rhs[i + 1]) / diagonal[i];
  }
}

/// Dense Gaussian elimination with partial pivoting: solves
/// @p matrix (n x n, row major) x = @p rhs, the solution replaces @p rhs.
/// Returns false when the matrix is numerically singular and, when @p reason
/// is not null, writes the failing column and pivot there.
bool solve_dense(const std::vector<double> &matrix, std::vector<double> &rhs,
                 const unsigned int n, std::string *reason = nullptr) {
  std::vector<double> a(matrix);
  double scale = 0.0;
  for (const double entry : a) {
    scale = std::max(scale, std::abs(entry));
  }
  if (!(scale > 0.0)) {
    if (reason != nullptr) {
      *reason = "the matrix is zero";
    }
    return false;
  }
  for (unsigned int column = 0; column < n; ++column) {
    unsigned int pivot = column;
    double pivot_value = std::abs(a[static_cast<std::size_t>(column) * n + column]);
    for (unsigned int row = column + 1; row < n; ++row) {
      if (const double value = std::abs(a[static_cast<std::size_t>(row) * n + column]);
          value > pivot_value) {
        pivot = row;
        pivot_value = value;
      }
    }
    if (!(pivot_value > 1e-14 * scale)) {
      if (reason != nullptr) {
        std::ostringstream message;
        message << "column " << column << ", pivot " << pivot_value << ", matrix scale "
                << scale;
        *reason = message.str();
      }
      return false;
    }
    if (pivot != column) {
      for (unsigned int k = 0; k < n; ++k) {
        std::swap(a[static_cast<std::size_t>(pivot) * n + k],
                  a[static_cast<std::size_t>(column) * n + k]);
      }
      std::swap(rhs[pivot], rhs[column]);
    }
    for (unsigned int row = column + 1; row < n; ++row) {
      const double factor =
          a[static_cast<std::size_t>(row) * n + column] /
          a[static_cast<std::size_t>(column) * n + column];
      if (factor == 0.0) {
        continue;
      }
      for (unsigned int k = column; k < n; ++k) {
        a[static_cast<std::size_t>(row) * n + k] -=
            factor * a[static_cast<std::size_t>(column) * n + k];
      }
      rhs[row] -= factor * rhs[column];
    }
  }
  for (unsigned int row = n; row-- > 0;) {
    double sum = rhs[row];
    for (unsigned int k = row + 1; k < n; ++k) {
      sum -= a[static_cast<std::size_t>(row) * n + k] * rhs[k];
    }
    rhs[row] = sum / a[static_cast<std::size_t>(row) * n + row];
  }
  return true;
}

/// Lithium state at one electrode cell: stoichiometry, equilibrium potential
/// and exchange current density.
struct ElectrodeState {
  double stoichiometry = 0.0;
  double potential = 0.0;        // U(theta), V
  double exchange_current = 0.0; // i_0, A/m^2
};

ElectrodeState electrode_state(const BatteryMaterial &material,
                               const double surface_concentration,
                               const double electrolyte_concentration) {
  ElectrodeState state;
  const double theta = surface_concentration / material.maximum_concentration;
  state.stoichiometry = theta;
  state.potential = material.equilibrium_potential(theta);
  const double clamped = std::clamp(theta, 0.0, 1.0);
  const double concentration_factor = std::max(4.0 * clamped * (1.0 - clamped), 0.0);
  state.exchange_current =
      material.exchange_current_density *
      std::sqrt(std::max(electrolyte_concentration, 0.0) / material.electrolyte_concentration) *
      std::sqrt(concentration_factor);
  return state;
}

/// Result of the charge-transfer solve.
struct ChargeResult {
  std::vector<double> phi_e; // electrolyte potential per cell, V
  double phi_s = 0.0;        // solid potential, V (= cell voltage)
  std::vector<double> j;     // interfacial current density, A/m^2 (anodic)
  double current = 0.0;      // cell current density, A/m^2 (positive discharge)
};

/// Solves the charge-transfer problem for `phi_e`, `phi_s` and `j` with the
/// concentrations frozen.
///
/// Butler-Volmer is substituted into the charge balance, so the unknowns are
/// the electrolyte potential per cell and, in the galvanostatic case, the
/// solid potential; the interfacial current follows from the overpotential.
/// The equations are the through-cell charge balance in every cell plus, when
/// the current is prescribed, the global current constraint. In the
/// potentiostatic case the solid potential is fixed and the current is an
/// output. Newton's method with an analytic Jacobian and a backtracking line
/// search.
ChargeResult solve_charge(const ThroughCellGrid &grid, const BatteryMaterial &material,
                          const std::vector<double> &c_e, const std::vector<double> &c_ss,
                          const bool galvanostatic, const double prescribed_current,
                          const double prescribed_voltage, std::vector<double> phi_e,
                          const double phi_s) {
  const unsigned int n = static_cast<unsigned int>(grid.center.size());
  const unsigned int ne = grid.n_electrode;
  const unsigned int total = galvanostatic ? n + 1 : n;

  const double thermal = gas_constant * material.temperature;
  const double rt_f = thermal / faraday_constant;
  const double alpha = charge_transfer_coefficient;

  phi_e.resize(n);

  std::vector<ElectrodeState> states(ne);
  for (unsigned int k = 0; k < ne; ++k) {
    states[k] = electrode_state(material, c_ss[k],
                                c_e[static_cast<unsigned int>(grid.cell_of_electrode[k])]);
  }

  // The electrolyte concentration enters the diffusion potential; it is
  // floored because the transport solve may undershoot near the reaction
  // front.
  std::vector<double> concentration(n);
  for (unsigned int i = 0; i < n; ++i) {
    concentration[i] = std::max(c_e[i], 1e-3 * material.electrolyte_concentration);
  }

  // Anodic interfacial current density j(eta), A/m^2, and d j / d eta. The
  // argument is clamped far outside the physical range so an intermediate
  // Newton iterate cannot overflow.
  const auto reaction = [&](const unsigned int k, const double overpotential) {
    const double argument =
        std::clamp(alpha * faraday_constant * overpotential / thermal, -300.0, 300.0);
    return 2.0 * states[k].exchange_current / faraday_constant * std::sinh(argument);
  };
  const auto reaction_slope = [&](const unsigned int k, const double overpotential) {
    const double argument =
        std::clamp(alpha * faraday_constant * overpotential / thermal, -300.0, 300.0);
    return 2.0 * alpha * states[k].exchange_current / thermal * std::cosh(argument);
  };

  std::vector<double> values(total);
  for (unsigned int i = 0; i < n; ++i) {
    values[i] = phi_e[i];
  }
  if (galvanostatic) {
    values[n] = phi_s;
  }

  std::vector<double> face(n + 1);
  std::vector<double> residual(total);
  std::vector<double> jacobian;

  const auto evaluate = [&](const std::vector<double> &x, std::vector<double> &out,
                            std::vector<double> *out_jacobian) {
    const double phi_s_value = galvanostatic ? x[n] : prescribed_voltage;

    face[0] = -grid.conductivity[0] * x[0] / (0.5 * grid.width[0]);
    for (unsigned int f = 1; f < n; ++f) {
      const double dx = 0.5 * (grid.width[f - 1] + grid.width[f]);
      const double average = 0.5 * (concentration[f - 1] + concentration[f]);
      face[f] = -grid.face_conductivity[f] * (x[f] - x[f - 1]) / dx +
                2.0 * rt_f * (1.0 - material.transference_number) *
                    (grid.face_conductivity[f] / average) *
                    (concentration[f] - concentration[f - 1]) / dx;
    }
    face[n] = 0.0;

    out.assign(total, 0.0);
    if (out_jacobian != nullptr) {
      out_jacobian->assign(static_cast<std::size_t>(total) * total, 0.0);
    }
    const auto set_jacobian = [&](const unsigned int row, const unsigned int column,
                                  const double value) {
      (*out_jacobian)[static_cast<std::size_t>(row) * total + column] += value;
    };

    for (unsigned int i = 0; i < n; ++i) {
      const int electrode = grid.electrode_cell[i];
      double volumetric = 0.0; // a_s j, A/m^3
      if (electrode >= 0) {
        const unsigned int k = static_cast<unsigned int>(electrode);
        volumetric = grid.specific_area[i] *
                     reaction(k, phi_s_value - x[i] - states[k].potential);
      }
      out[i] = face[i + 1] - face[i] - volumetric * grid.width[i];
    }

    if (out_jacobian != nullptr) {
      for (unsigned int i = 0; i < n; ++i) {
        // Lower face of the cell.
        if (i == 0) {
          set_jacobian(0, 0, grid.conductivity[0] / (0.5 * grid.width[0]));
        } else {
          const double dx = 0.5 * (grid.width[i - 1] + grid.width[i]);
          set_jacobian(i, i - 1, -grid.face_conductivity[i] / dx);
          set_jacobian(i, i, grid.face_conductivity[i] / dx);
        }
        // Upper face of the cell.
        if (i + 1 < n) {
          const double dx = 0.5 * (grid.width[i] + grid.width[i + 1]);
          set_jacobian(i, i, grid.face_conductivity[i + 1] / dx);
          set_jacobian(i, i + 1, -grid.face_conductivity[i + 1] / dx);
        }
        // Reaction: d/dphi_e (-a_s j dx) = +a_s dx dj/deta.
        const int electrode = grid.electrode_cell[i];
        if (electrode >= 0) {
          const unsigned int k = static_cast<unsigned int>(electrode);
          const double slope =
              grid.specific_area[i] * grid.width[i] *
              reaction_slope(k, phi_s_value - x[i] - states[k].potential);
          set_jacobian(i, i, slope);
          if (galvanostatic) {
            set_jacobian(i, n, -slope);
          }
        }
      }
    }

    if (galvanostatic) {
      out[n] = prescribed_current;
      for (unsigned int k = 0; k < ne; ++k) {
        const unsigned int cell = static_cast<unsigned int>(grid.cell_of_electrode[k]);
        const double overpotential = phi_s_value - x[cell] - states[k].potential;
        out[n] += grid.specific_area[cell] * reaction(k, overpotential) * grid.width[cell];
        if (out_jacobian != nullptr) {
          const double slope = grid.specific_area[cell] * grid.width[cell] *
                               reaction_slope(k, overpotential);
          set_jacobian(n, cell, -slope);
          set_jacobian(n, n, slope);
        }
      }
    }
  };

  const auto infinity_norm = [](const std::vector<double> &v) {
    double norm = 0.0;
    for (const double value : v) {
      norm = std::max(norm, std::abs(value));
    }
    return norm;
  };
  const auto euclidean_norm = [](const std::vector<double> &v) {
    double square = 0.0;
    for (const double value : v) {
      square += value * value;
    }
    return std::sqrt(square);
  };

  evaluate(values, residual, nullptr);
  const double scale = std::max(1.0, infinity_norm(residual));

  for (unsigned int iteration = 0; iteration < 30; ++iteration) {
    evaluate(values, residual, &jacobian);
    if (infinity_norm(residual) <= 1e-10 * scale) {
      break;
    }
    std::vector<double> update(total);
    for (unsigned int i = 0; i < total; ++i) {
      update[i] = -residual[i];
    }
    std::string reason;
    if (!solve_dense(jacobian, update, total, &reason)) {
      throw std::runtime_error("battery cell: the charge-transfer Jacobian is singular (" +
                               reason + ")");
    }

    // Backtracking line search on the Euclidean norm, for which the Newton
    // direction is a descent direction.
    const double square = euclidean_norm(residual);
    double step = 1.0;
    bool accepted = false;
    std::vector<double> candidate(total);
    std::vector<double> candidate_residual;
    for (unsigned int attempt = 0; attempt < 12; ++attempt) {
      for (unsigned int i = 0; i < total; ++i) {
        candidate[i] = values[i] + step * update[i];
      }
      evaluate(candidate, candidate_residual, nullptr);
      if (euclidean_norm(candidate_residual) <= (1.0 - 1e-4 * step) * square) {
        values = candidate;
        accepted = true;
        break;
      }
      step *= 0.5;
    }
    if (!accepted) {
      // Stagnation: the residual is at its round-off floor.
      break;
    }
  }

  evaluate(values, residual, nullptr);
  {
    const double norm = infinity_norm(residual);
    if (!(norm <= 1e-7 * scale)) {
      throw std::runtime_error(
          "battery cell: charge-transfer Newton iteration did not converge (residual " +
          std::to_string(norm) + ", initial residual " + std::to_string(scale) + ")");
    }
  }

  ChargeResult result;
  result.phi_e.assign(values.begin(), values.begin() + n);
  result.phi_s = galvanostatic ? values[n] : prescribed_voltage;
  result.j.resize(ne);
  for (unsigned int k = 0; k < ne; ++k) {
    const unsigned int cell = static_cast<unsigned int>(grid.cell_of_electrode[k]);
    result.j[k] = reaction(k, result.phi_s - result.phi_e[cell] - states[k].potential);
  }
  for (unsigned int k = 0; k < ne; ++k) {
    const unsigned int cell = static_cast<unsigned int>(grid.cell_of_electrode[k]);
    result.current -= grid.specific_area[cell] * result.j[k] * grid.width[cell];
  }
  return result;
}

/// Samples a through-cell profile at position @p x by linear interpolation
/// between cell centres (clamped at the ends).
double sample(const std::vector<double> &values, const std::vector<double> &center,
              const double x) {
  if (values.empty()) {
    return 0.0;
  }
  if (x <= center.front()) {
    return values.front();
  }
  if (x >= center.back()) {
    return values.back();
  }
  const auto upper = std::upper_bound(center.begin(), center.end(), x);
  const std::size_t i = static_cast<std::size_t>(upper - center.begin());
  const double weight = (x - center[i - 1]) / (center[i] - center[i - 1]);
  return values[i - 1] + weight * (values[i] - values[i - 1]);
}

} // namespace

bool BatteryMaterial::valid(std::string *reason) const {
  const auto fail = [reason](const std::string &why) {
    if (reason != nullptr) {
      *reason = why;
    }
    return false;
  };
  if (!(solid_diffusivity > 0.0) || !std::isfinite(solid_diffusivity)) {
    return fail("solid_diffusivity must be positive");
  }
  if (!(electrolyte_diffusivity > 0.0) || !std::isfinite(electrolyte_diffusivity)) {
    return fail("electrolyte_diffusivity must be positive");
  }
  if (!(ionic_conductivity > 0.0) || !std::isfinite(ionic_conductivity)) {
    return fail("ionic_conductivity must be positive");
  }
  if (!(transference_number >= 0.0 && transference_number < 1.0)) {
    return fail("transference_number must be in [0, 1)");
  }
  if (!(maximum_concentration > 0.0) || !std::isfinite(maximum_concentration)) {
    return fail("maximum_concentration must be positive");
  }
  if (!(exchange_current_density > 0.0) || !std::isfinite(exchange_current_density)) {
    return fail("exchange_current_density must be positive");
  }
  if (!(electrode_thickness > 0.0) || !std::isfinite(electrode_thickness)) {
    return fail("electrode_thickness must be positive");
  }
  if (separator_thickness < 0.0 || !std::isfinite(separator_thickness)) {
    return fail("separator_thickness must be non-negative");
  }
  if (!(initial_concentration > 0.0) || !(initial_concentration < maximum_concentration)) {
    return fail("initial_concentration must be in (0, maximum_concentration)");
  }
  if (!(particle_radius > 0.0)) {
    return fail("particle_radius must be positive");
  }
  if (!(porosity > 0.0 && porosity < 1.0)) {
    return fail("porosity must be in (0, 1)");
  }
  if (!(separator_porosity > 0.0 && separator_porosity < 1.0)) {
    return fail("separator_porosity must be in (0, 1)");
  }
  if (!(electrolyte_concentration > 0.0)) {
    return fail("electrolyte_concentration must be positive");
  }
  if (!(temperature > 0.0) || !std::isfinite(temperature)) {
    return fail("temperature must be positive");
  }
  if (!std::isfinite(reference_potential)) {
    return fail("reference_potential must be finite");
  }
  return true;
}

double BatteryMaterial::equilibrium_potential(const double stoichiometry) const {
  const double theta = std::clamp(stoichiometry, 1e-6, 1.0 - 1e-6);
  return reference_potential -
         gas_constant * temperature / faraday_constant * std::log(theta / (1.0 - theta));
}

template <int dim> const BackendInfo &BatteryCell<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-battery-cell";
    info.name = "deal.II battery cell (Newman pseudo-2D)";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::multiphysics};
    return info;
  }();
  return backend_info;
}

template <int dim> void BatteryCell<dim>::prepare(const Study &study) {
  std::ostringstream error;
  if (!study.validate(error)) {
    std::string reason = error.str();
    while (!reason.empty() && (reason.back() == '\n' || reason.back() == ' ')) {
      reason.pop_back();
    }
    throw std::invalid_argument("invalid study: " + reason);
  }
  if (!info().supports(study.module)) {
    throw std::invalid_argument("backend '" + info().id + "' does not support module '" +
                                to_string(study.module) + "'");
  }
  study_ = study;
  status_ = "prepared";
}

template <int dim> void BatteryCell<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("BatteryCell::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  output_path_.clear();
  material_ = BatteryMaterial{};
  samples_.clear();
  voltage_ = 0.0;
  current_ = 0.0;
  capacity_ = 0.0;
  solid_lithium_ = 0.0;
  electrolyte_lithium_ = 0.0;
  average_stoichiometry_ = 0.0;
  overpotential_ = 0.0;
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void BatteryCell<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string BatteryCell<dim>::status() const { return status_; }

template <int dim> void BatteryCell<dim>::solve() {
  dealii::Triangulation<dim> triangulation;
  MeshReader<dim> reader(triangulation);
  const MeshMeta meta = reader.read(study_.mesh_path);

  material_ = parse_material(study_);
  const CellCondition condition = parse_condition(study_, meta);

  const auto end_time_text = find_parameter(study_, "end_time");
  if (!end_time_text) {
    throw std::runtime_error("battery cell needs the solver parameter 'end_time'");
  }
  const double end_time = parse_double(trim(*end_time_text), "solver parameter 'end_time'");
  if (!(end_time > 0.0)) {
    throw std::runtime_error("solver parameter 'end_time' must be positive");
  }
  const double fixed_time_step = double_parameter(study_, "time_step", 0.0);
  if (!(fixed_time_step > 0.0)) {
    throw std::runtime_error("battery cell needs a positive solver parameter 'time_step'");
  }
  if (end_time / fixed_time_step > 1.0e6) {
    throw std::runtime_error("battery cell: too many time steps, increase 'time_step'");
  }
  unsigned int through_cells = 40;
  if (const auto found = find_parameter(study_, "through_cell_cells"); found) {
    through_cells = parse_positive_integer(trim(*found), "solver parameter 'through_cell_cells'");
  }
  unsigned int radial_cells = 8;
  if (const auto found = find_parameter(study_, "radial_cells"); found) {
    radial_cells = parse_positive_integer(trim(*found), "solver parameter 'radial_cells'");
  }
  unsigned int max_iterations = 50;
  if (const auto found = find_parameter(study_, "max_iterations"); found) {
    max_iterations = parse_positive_integer(trim(*found), "solver parameter 'max_iterations'");
  }
  const double tolerance = double_parameter(study_, "tolerance", 1e-8);
  if (!(tolerance > 0.0 && tolerance < 1.0)) {
    throw std::runtime_error("solver parameter 'tolerance' must be in (0, 1)");
  }
  const double relaxation = double_parameter(study_, "relaxation", 1.0);
  if (!(relaxation > 0.0 && relaxation <= 1.0)) {
    throw std::runtime_error("solver parameter 'relaxation' must be in (0, 1]");
  }
  const double cutoff_voltage = double_parameter(
      study_, "cutoff_voltage", std::numeric_limits<double>::quiet_NaN());

  std::filesystem::path output_file(study_.mesh_path);
  output_file.replace_extension(".vtu");
  if (const auto found = find_parameter(study_, "output"); found) {
    if (trim(*found).empty()) {
      throw std::runtime_error("solver parameter 'output' is empty");
    }
    output_file = trim(*found);
  }

  const ThroughCellGrid grid = build_grid(material_, through_cells);
  const RadialGrid particle = radial_grid(material_.particle_radius, radial_cells);

  // The mesh is the output geometry and spans the cell along x.
  {
    double xmin = std::numeric_limits<double>::max();
    double xmax = std::numeric_limits<double>::lowest();
    for (const auto &cell : triangulation.active_cell_iterators()) {
      for (const unsigned int vertex : cell->vertex_indices()) {
        xmin = std::min(xmin, cell->vertex(vertex)[0]);
        xmax = std::max(xmax, cell->vertex(vertex)[0]);
      }
    }
    if (!(xmax > xmin)) {
      throw std::runtime_error("battery cell: mesh '" + study_.mesh_path +
                               "' has no extent along x");
    }
    if (std::abs((xmax - xmin) - grid.length) > 1e-6 * grid.length) {
      throw std::runtime_error(
          "battery cell: the mesh spans " + std::to_string(xmax - xmin) +
          " along x but the cell is " + std::to_string(grid.length) +
          " thick (separator_thickness + electrode_thickness)");
    }
  }

  const unsigned int n = static_cast<unsigned int>(grid.center.size());
  const unsigned int ne = grid.n_electrode;
  const bool galvanostatic = condition.kind == CellCondition::Kind::current;

  // State: electrolyte concentration and potential per cell, particle
  // concentrations, interfacial current density and solid potential.
  std::vector<double> c_e(n, material_.electrolyte_concentration);
  std::vector<double> phi_e(n, 0.0);
  std::vector<double> c_s(static_cast<std::size_t>(ne) * radial_cells,
                         material_.initial_concentration);
  std::vector<double> c_ss(ne, material_.initial_concentration);
  std::vector<double> j(ne, 0.0);
  double phi_s = material_.equilibrium_potential(material_.initial_concentration /
                                                 material_.maximum_concentration);
  double current = galvanostatic ? condition.value : 0.0;

  // Volume-averaged concentration of one particle.
  const auto particle_average = [&](const unsigned int k) {
    double sum = 0.0;
    for (unsigned int i = 0; i < radial_cells; ++i) {
      sum += particle.volume[i] * c_s[static_cast<std::size_t>(k) * radial_cells + i];
    }
    return sum / (4.0 / 3.0 * pi * std::pow(material_.particle_radius, 3));
  };

  // Electrode-average stoichiometry and overpotential of the current state.
  const auto average_stoichiometry = [&] {
    double sum = 0.0;
    for (unsigned int k = 0; k < ne; ++k) {
      sum += grid.width[grid.cell_of_electrode[k]] * particle_average(k);
    }
    return sum / (material_.electrode_thickness * material_.maximum_concentration);
  };
  const auto average_overpotential = [&] {
    double sum = 0.0;
    for (unsigned int k = 0; k < ne; ++k) {
      const unsigned int cell = static_cast<unsigned int>(grid.cell_of_electrode[k]);
      const ElectrodeState state = electrode_state(material_, c_ss[k], c_e[cell]);
      sum += (phi_s - phi_e[cell] - state.potential) * grid.width[cell];
    }
    return sum / material_.electrode_thickness;
  };

  // Implicit radial diffusion of one particle with the surface flux j_n / F
  // (anodic positive). Writes the new concentration into @p next (offset by
  // particle) and returns the surface concentration.
  const auto solve_particle = [&](const unsigned int k, const double j_n, const double dt,
                                  const std::vector<double> &old,
                                  std::vector<double> &next) {
    std::vector<double> lower(radial_cells, 0.0);
    std::vector<double> diagonal(radial_cells, 0.0);
    std::vector<double> upper(radial_cells, 0.0);
    std::vector<double> rhs(radial_cells, 0.0);
    const std::size_t offset = static_cast<std::size_t>(k) * radial_cells;
    for (unsigned int i = 0; i < radial_cells; ++i) {
      const double lower_conductance =
          material_.solid_diffusivity * particle.area[i] / particle.dr;
      // The outer face of the last cell is the particle surface: it carries the
      // prescribed flux (right-hand side), not a conductance to another cell.
      const bool last = i + 1 == radial_cells;
      const double upper_face = (i + 1) * particle.dr;
      const double upper_conductance =
          last ? 0.0
               : material_.solid_diffusivity * 4.0 * pi * upper_face * upper_face / particle.dr;
      diagonal[i] = particle.volume[i] / dt + lower_conductance + upper_conductance;
      lower[i] = -lower_conductance;
      upper[i] = -upper_conductance;
      rhs[i] = particle.volume[i] * old[offset + i] / dt;
    }
    const double surface_area = 4.0 * pi * material_.particle_radius * material_.particle_radius;
    rhs[radial_cells - 1] -= surface_area * j_n / faraday_constant;
    solve_tridiagonal(lower, diagonal, upper, rhs);
    for (unsigned int i = 0; i < radial_cells; ++i) {
      next[offset + i] = rhs[i];
    }
    // c(R) extrapolated from the last cell centre: dc/dr = -j_n / (F D_s).
    return rhs[radial_cells - 1] -
           particle.dr * j_n / (2.0 * faraday_constant * material_.solid_diffusivity);
  };

  // Implicit electrolyte salt diffusion with the distributed reaction source
  // and the anion-blocking flux (1 - t_+) I / F at the lithium electrode.
  const auto solve_electrolyte = [&](const std::vector<double> &reaction,
                                     const double applied_current, const double dt,
                                     const std::vector<double> &old,
                                     std::vector<double> &next) {
    std::vector<double> lower(n, 0.0);
    std::vector<double> diagonal(n, 0.0);
    std::vector<double> upper(n, 0.0);
    std::vector<double> rhs(n, 0.0);
    for (unsigned int i = 0; i < n; ++i) {
      const double capacity = grid.porosity[i] * grid.width[i];
      const double lower_conductance =
          i > 0 ? grid.face_diffusion[i] / (0.5 * (grid.width[i - 1] + grid.width[i])) : 0.0;
      const double upper_conductance =
          i + 1 < n ? grid.face_diffusion[i + 1] / (0.5 * (grid.width[i] + grid.width[i + 1]))
                    : 0.0;
      diagonal[i] = capacity / dt + lower_conductance + upper_conductance;
      lower[i] = -lower_conductance;
      upper[i] = -upper_conductance;
      rhs[i] = capacity * old[i] / dt +
               (1.0 - material_.transference_number) * reaction[i] * grid.width[i] /
                   faraday_constant;
    }
    rhs[0] += (1.0 - material_.transference_number) * applied_current / faraday_constant;
    solve_tridiagonal(lower, diagonal, upper, rhs);
    next.swap(rhs);
  };

  samples_.reserve(static_cast<std::size_t>(
      std::min(end_time / fixed_time_step, 1.0e6) + 1.0));

  double time = 0.0;
  double delivered = 0.0;
  std::vector<double> c_s_next(c_s.size());
  std::vector<double> c_e_next(n);
  // Volumetric reaction a_s j per through-cell cell, A/m^3.
  std::vector<double> reaction(n, 0.0);
  const auto assemble_reaction = [&] {
    std::fill(reaction.begin(), reaction.end(), 0.0);
    for (unsigned int k = 0; k < ne; ++k) {
      reaction[grid.cell_of_electrode[k]] =
          grid.specific_area[grid.cell_of_electrode[k]] * j[k];
    }
  };

  while (time < end_time) {
    if (cancelled_.load()) {
      throw std::runtime_error("battery cell solve cancelled");
    }
    if (end_time - time <= 1e-12 * end_time) {
      break;
    }
    const double dt = std::min(fixed_time_step, end_time - time);

    const std::vector<double> c_s_base = c_s;
    const std::vector<double> c_e_base = c_e;
    bool converged = false;
    for (unsigned int iteration = 0; iteration < max_iterations; ++iteration) {
      if (cancelled_.load()) {
        throw std::runtime_error("battery cell solve cancelled");
      }
      for (unsigned int k = 0; k < ne; ++k) {
        c_ss[k] = solve_particle(k, j[k], dt, c_s_base, c_s_next);
      }
      assemble_reaction();
      solve_electrolyte(reaction, current, dt, c_e_base, c_e_next);

      const ChargeResult charge =
          solve_charge(grid, material_, c_e_next, c_ss, galvanostatic, condition.value,
                       condition.value, phi_e, phi_s);
      phi_e = charge.phi_e;
      phi_s = charge.phi_s;
      if (!galvanostatic) {
        current = charge.current;
      }
      double scale = 1e-9;
      double change = 0.0;
      for (unsigned int k = 0; k < ne; ++k) {
        scale = std::max({scale, std::abs(j[k]), std::abs(charge.j[k])});
        change = std::max(change, std::abs(charge.j[k] - j[k]));
      }
      for (unsigned int k = 0; k < ne; ++k) {
        j[k] += relaxation * (charge.j[k] - j[k]);
      }
      if (change / scale < tolerance) {
        converged = true;
        break;
      }
    }
    if (!converged) {
      throw std::runtime_error(
          "battery cell: the coupling iteration did not converge in " +
          std::to_string(max_iterations) + " iterations (t = " + std::to_string(time) + ")");
    }

    // One final particle and electrolyte solve with the converged reaction, so
    // the recorded state is consistent with the recorded current.
    for (unsigned int k = 0; k < ne; ++k) {
      c_ss[k] = solve_particle(k, j[k], dt, c_s_base, c_s_next);
    }
    assemble_reaction();
    solve_electrolyte(reaction, current, dt, c_e_base, c_e_next);
    c_s = c_s_next;
    c_e = c_e_next;

    time += dt;
    delivered += current * dt;
    samples_.push_back(
        {time, phi_s, current, delivered, average_overpotential(), average_stoichiometry()});

    // Voltage cutoff: stop once the terminal voltage leaves the window.
    if (std::isfinite(cutoff_voltage)) {
      if (current > 0.0 && phi_s <= cutoff_voltage) {
        break;
      }
      if (current < 0.0 && phi_s >= cutoff_voltage) {
        break;
      }
    }
  }

  // ---- Final quantities ---------------------------------------------------
  solid_lithium_ = 0.0;
  for (unsigned int k = 0; k < ne; ++k) {
    const unsigned int cell = static_cast<unsigned int>(grid.cell_of_electrode[k]);
    solid_lithium_ += (1.0 - grid.porosity[cell]) * grid.width[cell] * particle_average(k);
  }
  electrolyte_lithium_ = 0.0;
  for (unsigned int i = 0; i < n; ++i) {
    electrolyte_lithium_ += grid.porosity[i] * grid.width[i] * c_e[i];
  }
  average_stoichiometry_ = average_stoichiometry();
  overpotential_ = average_overpotential();
  voltage_ = phi_s;
  current_ = current;
  capacity_ = delivered;

  // ---- Output: sample the through-cell profiles on the mesh ---------------
  bool simplex = false;
  bool hypercube = false;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    if (cell->reference_cell().is_simplex()) {
      simplex = true;
    } else if (cell->reference_cell().is_hyper_cube()) {
      hypercube = true;
    } else {
      throw std::runtime_error("battery cell: unsupported cell type '" +
                               cell->reference_cell().to_string() + "' in mesh '" +
                               study_.mesh_path + "'");
    }
  }
  if (simplex && hypercube) {
    throw std::runtime_error("battery cell: mixed simplex/hypercube mesh '" + study_.mesh_path +
                             "' is not supported");
  }

  std::unique_ptr<dealii::FiniteElement<dim>> output_fe;
  if (simplex) {
    output_fe = std::make_unique<dealii::FE_SimplexDGP<dim>>(0);
  } else {
    output_fe = std::make_unique<dealii::FE_DGQ<dim>>(0);
  }
  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(*output_fe);

  std::vector<double> c_ss_profile(ne, 0.0);
  std::vector<double> eta_profile(ne, 0.0);
  std::vector<double> theta_profile(ne, 0.0);
  for (unsigned int k = 0; k < ne; ++k) {
    const unsigned int cell = static_cast<unsigned int>(grid.cell_of_electrode[k]);
    const ElectrodeState state = electrode_state(material_, c_ss[k], c_e[cell]);
    c_ss_profile[k] = c_ss[k];
    theta_profile[k] = state.stoichiometry;
    eta_profile[k] = phi_s - phi_e[cell] - state.potential;
  }
  const std::vector<double> phi_s_profile(n, phi_s);
  std::vector<double> region_profile(n, 0.0);
  for (unsigned int i = 0; i < n; ++i) {
    region_profile[i] = grid.electrode[i] ? 1.0 : 0.0;
  }

  struct Field {
    std::string name;
    std::vector<double> values;
    bool electrode_only = false;
  };
  const std::vector<Field> fields{{"electrolyte_concentration", c_e, false},
                                  {"electrolyte_potential", phi_e, false},
                                  {"solid_potential", phi_s_profile, false},
                                  {"surface_concentration", c_ss_profile, true},
                                  {"surface_stoichiometry", theta_profile, true},
                                  {"overpotential", eta_profile, true},
                                  {"region", region_profile, false}};

  std::vector<dealii::Vector<double>> output(fields.size(),
                                            dealii::Vector<double>(dof_handler.n_dofs()));
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    std::vector<dealii::types::global_dof_index> indices(output_fe->n_dofs_per_cell());
    cell->get_dof_indices(indices);
    const double x = cell->center()[0];
    for (std::size_t f = 0; f < fields.size(); ++f) {
      double value = 0.0;
      if (fields[f].electrode_only) {
        // Electrode-only fields: the value of the nearest electrode cell, zero
        // in the separator.
        if (x >= grid.separator_length) {
          unsigned int nearest = 0;
          double best = std::numeric_limits<double>::max();
          for (unsigned int k = 0; k < ne; ++k) {
            const double distance =
                std::abs(grid.center[grid.cell_of_electrode[k]] - x);
            if (distance < best) {
              best = distance;
              nearest = k;
            }
          }
          value = fields[f].values[nearest];
        }
      } else {
        value = sample(fields[f].values, grid.center, x);
      }
      output[f][indices[0]] = value;
    }
  }

  output_path_ = output_file.string();
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  for (std::size_t f = 0; f < fields.size(); ++f) {
    data_out.add_data_vector(output[f], fields[f].name);
  }
  data_out.build_patches();

  dealii::DataOutBase::VtkFlags vtk_flags;
  vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
  data_out.set_flags(vtk_flags);

  if (const std::filesystem::path parent = std::filesystem::path(output_path_).parent_path();
      !parent.empty()) {
    std::filesystem::create_directories(parent);
  }
  std::ofstream out{std::filesystem::path(output_path_)};
  if (!out) {
    throw std::runtime_error("cannot open output file '" + output_path_ + "'");
  }
  out.precision(17);
  data_out.write_vtu(out);
  if (!out) {
    throw std::runtime_error("failed to write output file '" + output_path_ + "'");
  }
}

template class BatteryCell<2>;
template class BatteryCell<3>;

} // namespace fem
