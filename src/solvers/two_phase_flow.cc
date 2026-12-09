#include <fem/solvers/two_phase_flow.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_renumbering.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/component_mask.h>
#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_raviart_thomas.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace fem {
namespace {

constexpr const char *domain_material = "domain";

/// Lower clamp of the effective saturation in the capillary curve, where the
/// Brooks-Corey expression is singular.
constexpr double effective_saturation_floor = 1e-3;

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

unsigned int parse_nonnegative_integer(const std::string &text, const std::string &what) {
  const double value = parse_double(text, what);
  if (value < 0.0 || value != std::floor(value) || value > 1.0e6) {
    throw std::runtime_error(what + " '" + text + "' must be a non-negative integer");
  }
  return static_cast<unsigned int>(value);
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

/// Viscosity in Pa s, parsed with MaterialCard so the backend shares the unit
/// vocabulary of the material system (a bare number is taken as Pa s).
double parse_viscosity_value(const std::string &text, const std::string &what) {
  try {
    const Quantity quantity = parse_quantity(text);
    std::string with_unit = text;
    if (quantity.unit.empty()) {
      with_unit += std::string(" ") + si_unit(QuantityKind::viscosity);
    }
    MaterialCard card("two_phase");
    card.set("dynamic_viscosity", with_unit);
    return *card.get("dynamic_viscosity");
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

TwoPhaseMaterial parse_material(const Study &study) {
  const auto entry = study.materials.find(domain_material);
  if (entry == study.materials.end()) {
    throw std::runtime_error("two-phase flow needs a 'domain' material, e.g. "
                             "permeability=1; viscosity_wetting=1; viscosity_nonwetting=1");
  }

  TwoPhaseMaterial material;
  for (const auto &item : split_entries(entry->second, "material 'domain'")) {
    const std::string &key = item.key;
    const std::string &value = item.value;
    const std::string what = "material 'domain' " + key;
    if (key == "permeability" || key == "K") {
      material.permeability = parse_double(value, what);
    } else if (key == "viscosity_wetting" || key == "mu_w") {
      material.viscosity_wetting = parse_viscosity_value(value, what);
    } else if (key == "viscosity_nonwetting" || key == "mu_o") {
      material.viscosity_nonwetting = parse_viscosity_value(value, what);
    } else if (key == "residual_wetting" || key == "S_wr") {
      material.residual_wetting = parse_double(value, what);
    } else if (key == "residual_nonwetting" || key == "S_or") {
      material.residual_nonwetting = parse_double(value, what);
    } else if (key == "wetting_exponent") {
      material.wetting_exponent = parse_double(value, what);
    } else if (key == "nonwetting_exponent") {
      material.nonwetting_exponent = parse_double(value, what);
    } else if (key == "capillary_entry_pressure" || key == "p_d") {
      material.capillary_entry_pressure = parse_double(value, what);
    } else if (key == "capillary_exponent" || key == "lambda_bc") {
      material.capillary_exponent = parse_double(value, what);
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key +
                               "' (supported: permeability, viscosity_wetting, "
                               "viscosity_nonwetting, residual_wetting, residual_nonwetting, "
                               "wetting_exponent, nonwetting_exponent, "
                               "capillary_entry_pressure, capillary_exponent)");
    }
  }

  std::string reason;
  if (!material.valid(&reason)) {
    throw std::runtime_error("material 'domain': " + reason);
  }
  return material;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Dirichlet global pressure per boundary.
  std::map<dealii::types::boundary_id, double> pressure;
  /// Saturation imposed on the inflow part of a boundary.
  std::map<dealii::types::boundary_id, double> inflow_saturation;
};

BoundaryConditions parse_boundary_conditions(const Study &study, const MeshMeta &meta) {
  std::map<std::string, dealii::types::boundary_id> id_by_name;
  for (const auto &[id, name] : meta.boundary_names) {
    id_by_name.emplace(name, static_cast<dealii::types::boundary_id>(id));
  }

  BoundaryConditions conditions;
  std::set<dealii::types::boundary_id> no_flow;
  for (const auto &[name, value] : study.boundary_conditions) {
    const auto found = id_by_name.find(name);
    if (found == id_by_name.end()) {
      std::string known;
      for (const auto &boundary : id_by_name) {
        if (!known.empty()) {
          known += ", ";
        }
        known += boundary.first;
      }
      throw std::runtime_error("unknown boundary name '" + name + "' (known: " +
                               (known.empty() ? "none" : known) + ")");
    }
    const dealii::types::boundary_id id = found->second;

    for (const auto &item : split_entries(value, "boundary '" + name + "'")) {
      const std::string what = "boundary '" + name + "' " + item.key;
      if (item.key == "no_flow" || item.key == "wall" || item.key == "fixed") {
        if (conditions.pressure.count(id) != 0) {
          throw std::runtime_error("boundary '" + name +
                                   "' cannot be both no-flow and a pressure boundary");
        }
        no_flow.insert(id);
      } else if (item.key == "pressure") {
        if (no_flow.count(id) != 0) {
          throw std::runtime_error("boundary '" + name +
                                   "' cannot be both no-flow and a pressure boundary");
        }
        if (conditions.pressure.count(id) != 0) {
          throw std::runtime_error("boundary '" + name + "' has more than one pressure value");
        }
        conditions.pressure[id] = parse_double(item.value, what);
      } else if (item.key == "saturation") {
        const double saturation = parse_double(item.value, what);
        if (saturation < 0.0 || saturation > 1.0) {
          throw std::runtime_error(what + " must be in [0,1], got " + item.value);
        }
        conditions.inflow_saturation[id] = saturation;
      } else {
        throw std::runtime_error("boundary '" + name + "' has unsupported condition '" +
                                 item.key +
                                 "' (expected 'no_flow', 'pressure=<value>' or "
                                 "'saturation=<value>')");
      }
    }
  }

  if (conditions.pressure.empty()) {
    throw std::runtime_error("two-phase flow needs at least one pressure boundary condition, "
                             "e.g. 'pressure=1'");
  }
  return conditions;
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

/// Capillary diffusion coefficient D(S) = K lambda_w lambda_o / lambda_t *
/// (-dpc/dS), non-negative.
double capillary_diffusivity(const TwoPhaseMaterial &material, const double saturation) {
  const double mobility = material.total_mobility(saturation);
  if (!(mobility > 0.0)) {
    return 0.0;
  }
  const double lambda_w = material.relative_permeability_wetting(saturation) /
                          material.viscosity_wetting;
  const double lambda_o = material.relative_permeability_nonwetting(saturation) /
                          material.viscosity_nonwetting;
  const double diffusion =
      material.permeability * lambda_w * lambda_o / mobility *
      std::max(0.0, -material.capillary_pressure_derivative(saturation));
  return std::isfinite(diffusion) ? diffusion : 0.0;
}

} // namespace

bool TwoPhaseMaterial::valid(std::string *reason) const {
  const auto fail = [reason](const std::string &why) {
    if (reason != nullptr) {
      *reason = why;
    }
    return false;
  };
  if (!(permeability > 0.0) || !std::isfinite(permeability)) {
    return fail("permeability must be positive");
  }
  if (!(viscosity_wetting > 0.0) || !std::isfinite(viscosity_wetting)) {
    return fail("viscosity_wetting must be positive");
  }
  if (!(viscosity_nonwetting > 0.0) || !std::isfinite(viscosity_nonwetting)) {
    return fail("viscosity_nonwetting must be positive");
  }
  if (residual_wetting < 0.0 || residual_nonwetting < 0.0) {
    return fail("residual saturations must be non-negative");
  }
  if (!(residual_wetting + residual_nonwetting < 1.0)) {
    return fail("residual_wetting + residual_nonwetting must be below 1");
  }
  if (!(wetting_exponent > 0.0) || !(nonwetting_exponent > 0.0)) {
    return fail("relative-permeability exponents must be positive");
  }
  if (capillary_entry_pressure < 0.0) {
    return fail("capillary_entry_pressure must be non-negative");
  }
  if (capillary_entry_pressure > 0.0 && !(capillary_exponent > 0.0)) {
    return fail("capillary_exponent must be positive");
  }
  return true;
}

double TwoPhaseMaterial::effective_saturation(const double S) const {
  const double span = 1.0 - residual_wetting - residual_nonwetting;
  return std::clamp((S - residual_wetting) / span, 0.0, 1.0);
}

double TwoPhaseMaterial::relative_permeability_wetting(const double S) const {
  return std::pow(effective_saturation(S), wetting_exponent);
}

double TwoPhaseMaterial::relative_permeability_nonwetting(const double S) const {
  return std::pow(1.0 - effective_saturation(S), nonwetting_exponent);
}

double TwoPhaseMaterial::total_mobility(const double S) const {
  return relative_permeability_wetting(S) / viscosity_wetting +
         relative_permeability_nonwetting(S) / viscosity_nonwetting;
}

double TwoPhaseMaterial::fractional_flow(const double S) const {
  const double mobility = total_mobility(S);
  if (!(mobility > 0.0)) {
    return 0.0;
  }
  return (relative_permeability_wetting(S) / viscosity_wetting) / mobility;
}

double TwoPhaseMaterial::capillary_pressure(const double S) const {
  if (!(capillary_entry_pressure > 0.0)) {
    return 0.0;
  }
  const double effective = std::max(effective_saturation(S), effective_saturation_floor);
  return capillary_entry_pressure * std::pow(effective, -1.0 / capillary_exponent);
}

double TwoPhaseMaterial::capillary_pressure_derivative(const double S) const {
  if (!(capillary_entry_pressure > 0.0)) {
    return 0.0;
  }
  const double effective = effective_saturation(S);
  if (effective <= effective_saturation_floor) {
    return 0.0;
  }
  const double span = 1.0 - residual_wetting - residual_nonwetting;
  return -capillary_entry_pressure / capillary_exponent *
         std::pow(effective, -1.0 / capillary_exponent - 1.0) / span;
}

template <int dim> const BackendInfo &TwoPhaseFlow<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-two-phase-flow";
    info.name = "deal.II two-phase Darcy flow";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::cfd};
    return info;
  }();
  return backend_info;
}

template <int dim> void TwoPhaseFlow<dim>::prepare(const Study &study) {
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

template <int dim> void TwoPhaseFlow<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("TwoPhaseFlow::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  output_path_.clear();
  material_ = TwoPhaseMaterial{};
  end_time_ = 0.0;
  time_ = 0.0;
  time_steps_ = 0;
  injected_volume_ = 0.0;
  velocity_l2_norm_ = 0.0;
  pressure_l2_norm_ = 0.0;
  saturation_l2_norm_ = 0.0;
  saturation_integral_ = 0.0;
  saturation_samples_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void TwoPhaseFlow<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string TwoPhaseFlow<dim>::status() const { return status_; }

template <int dim> void TwoPhaseFlow<dim>::solve() {
  dealii::Triangulation<dim> triangulation;
  MeshReader<dim> reader(triangulation);
  const MeshMeta meta = reader.read(study_.mesh_path);

  // FE_RaviartThomas exists on hypercube cells only.
  for (const auto &cell : triangulation.active_cell_iterators()) {
    if (!cell->reference_cell().is_hyper_cube()) {
      throw std::runtime_error("two-phase flow supports hypercube cells only (FE_RaviartThomas "
                               "is not available on simplex cells); mesh '" +
                               study_.mesh_path + "' has '" +
                               cell->reference_cell().to_string() + "' cells");
    }
  }

  material_ = parse_material(study_);
  const BoundaryConditions boundaries = parse_boundary_conditions(study_, meta);

  const auto end_time_text = find_parameter(study_, "end_time");
  if (!end_time_text) {
    throw std::runtime_error("two-phase flow needs the solver parameter 'end_time'");
  }
  end_time_ = parse_double(trim(*end_time_text), "solver parameter 'end_time'");
  if (!(end_time_ > 0.0)) {
    throw std::runtime_error("solver parameter 'end_time' must be positive");
  }

  const double fixed_time_step = double_parameter(study_, "time_step", 0.0);
  if (fixed_time_step < 0.0) {
    throw std::runtime_error("solver parameter 'time_step' must be non-negative");
  }
  const double cfl = double_parameter(study_, "cfl", 0.5);
  if (!(cfl > 0.0)) {
    throw std::runtime_error("solver parameter 'cfl' must be positive");
  }
  const double max_time_step = double_parameter(study_, "max_time_step", 0.0);
  if (max_time_step < 0.0) {
    throw std::runtime_error("solver parameter 'max_time_step' must be non-negative");
  }
  const double initial_saturation = double_parameter(study_, "initial_saturation", 0.0);
  if (initial_saturation < 0.0 || initial_saturation > 1.0) {
    throw std::runtime_error("solver parameter 'initial_saturation' must be in [0,1]");
  }

  unsigned int degree = 0;
  if (const auto found = find_parameter(study_, "degree"); found) {
    degree = parse_nonnegative_integer(trim(*found), "solver parameter 'degree'");
  }
  if (degree != 0) {
    throw std::runtime_error(
        "the two-phase flow prototype supports degree=0 only (RT0/DGQ0): the explicit "
        "upwind saturation transport is not monotone for higher-order DG spaces "
        "without a slope limiter");
  }

  std::filesystem::path output_file(study_.mesh_path);
  output_file.replace_extension(".vtu");
  if (const auto found = find_parameter(study_, "output"); found) {
    if (trim(*found).empty()) {
      throw std::runtime_error("solver parameter 'output' is empty");
    }
    output_file = trim(*found);
  }

  // Mixed finite element space: RT velocity, DG pressure, DG saturation.
  const dealii::FE_RaviartThomas<dim> fe_velocity(degree);
  const dealii::FE_DGQ<dim> fe_scalar(degree);
  const dealii::FESystem<dim> fe(fe_velocity, 1, fe_scalar, 1, fe_scalar, 1);

  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);
  // Component-wise numbering makes the velocity, pressure and saturation dofs
  // contiguous blocks, so the saddle point system can be assembled on the
  // [velocity, pressure] range alone.
  dealii::DoFRenumbering::component_wise(dof_handler);

  const std::vector<dealii::types::global_dof_index> dofs_per_component =
      dealii::DoFTools::count_dofs_per_fe_component(dof_handler);
  const dealii::types::global_dof_index n_velocity = dofs_per_component[0];
  const dealii::types::global_dof_index n_pressure = dofs_per_component[dim];
  const dealii::types::global_dof_index n_saturation = dofs_per_component[dim + 1];
  const dealii::types::global_dof_index n_up = n_velocity + n_pressure;
  const dealii::types::global_dof_index n_dofs = dof_handler.n_dofs();
  if (n_up + n_saturation != n_dofs) {
    throw std::runtime_error("two-phase flow: unexpected degree-of-freedom blocks");
  }

  const unsigned int dofs_per_cell = fe.n_dofs_per_cell();
  const dealii::QGauss<dim> quadrature(degree + 2);
  const dealii::QGauss<dim - 1> face_quadrature(degree + 2);
  const unsigned int n_q_points = quadrature.size();
  const unsigned int n_face_q_points = face_quadrature.size();

  // Smallest cell width (twice the centre-to-face distance), used by the CFL
  // condition. The minimal cell diameter would be dominated by the long side
  // of anisotropic cells.
  double h_min = std::numeric_limits<double>::max();
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      h_min = std::min(h_min, 2.0 * (cell->face(face)->center() - cell->center()).norm());
    }
  }

  // No-flow boundaries: zero normal velocity. Pressure boundaries stay free
  // and get their pressure through the boundary integral of the weak form.
  dealii::AffineConstraints<double> constraints;
  {
    const dealii::Functions::ZeroFunction<dim> zero_velocity(dim);
    const dealii::MappingQ<dim> mapping(1);
    for (const auto &[id, name] : meta.boundary_names) {
      const auto boundary_id = static_cast<dealii::types::boundary_id>(id);
      if (boundaries.pressure.count(boundary_id) != 0) {
        continue;
      }
      dealii::VectorTools::project_boundary_values_div_conforming(
          dof_handler, 0, zero_velocity, boundary_id, constraints, mapping);
    }
  }
  constraints.close();

  // Sparsity patterns. The saddle point matrix lives on the [velocity,
  // pressure] dofs; the saturation matrix on the saturation dofs plus the
  // capillary face couplings between neighbouring cells.
  dealii::DynamicSparsityPattern saddle_dsp(n_up, n_up);
  dealii::DynamicSparsityPattern saturation_dsp(n_saturation, n_saturation);
  {
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
    std::vector<dealii::types::global_dof_index> saddle_local;
    std::vector<dealii::types::global_dof_index> saturation_local;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      cell->get_dof_indices(local_dof_indices);
      saddle_local.clear();
      saturation_local.clear();
      for (const auto index : local_dof_indices) {
        if (index < n_up) {
          saddle_local.push_back(index);
        } else {
          saturation_local.push_back(index - n_up);
        }
      }
      for (const auto row : saddle_local) {
        for (const auto column : saddle_local) {
          saddle_dsp.add(row, column);
        }
      }
      for (const auto row : saturation_local) {
        for (const auto column : saturation_local) {
          saturation_dsp.add(row, column);
        }
      }
      if (material_.capillary_entry_pressure > 0.0) {
        for (const unsigned int face : cell->face_indices()) {
          if (cell->at_boundary(face)) {
            continue;
          }
          const auto neighbor = cell->neighbor(face);
          if (neighbor->index() < cell->index()) {
            continue;
          }
          std::vector<dealii::types::global_dof_index> neighbor_indices(dofs_per_cell);
          neighbor->get_dof_indices(neighbor_indices);
          for (const auto row : saturation_local) {
            for (const auto index : neighbor_indices) {
              if (index < n_up) {
                continue;
              }
              const auto column = index - n_up;
              saturation_dsp.add(row, column);
              saturation_dsp.add(column, row);
            }
          }
        }
      }
    }
  }
  dealii::SparsityPattern saddle_pattern;
  saddle_pattern.copy_from(saddle_dsp);
  dealii::SparseMatrix<double> saddle_matrix(saddle_pattern);
  dealii::SparsityPattern saturation_pattern;
  saturation_pattern.copy_from(saturation_dsp);
  dealii::SparseMatrix<double> saturation_matrix(saturation_pattern);

  dealii::Vector<double> saddle_rhs(n_up);
  dealii::Vector<double> saddle_solution(n_up);
  dealii::Vector<double> saturation_rhs(n_saturation);
  dealii::Vector<double> saturation_solution(n_saturation);
  dealii::Vector<double> solution(n_dofs);
  for (dealii::types::global_dof_index index = n_up; index < n_dofs; ++index) {
    solution[index] = initial_saturation;
  }

  const dealii::FEValuesExtractors::Vector velocities(0);
  const dealii::FEValuesExtractors::Scalar pressure(dim);
  const dealii::FEValuesExtractors::Scalar saturation(dim + 1);

  dealii::FEValues<dim> fe_values(fe, quadrature,
                                 dealii::update_values | dealii::update_gradients |
                                     dealii::update_JxW_values |
                                     dealii::update_quadrature_points);
  dealii::FEFaceValues<dim> fe_face_values(fe, face_quadrature,
                                          dealii::update_values |
                                              dealii::update_normal_vectors |
                                              dealii::update_JxW_values |
                                              dealii::update_quadrature_points);
  dealii::FEFaceValues<dim> fe_face_values_neighbor(fe, face_quadrature,
                                                    dealii::update_values |
                                                        dealii::update_quadrature_points);

  dealii::FullMatrix<double> local_matrix(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> local_mass(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> local_rhs(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

  std::vector<dealii::Vector<double>> present_values(n_q_points,
                                                    dealii::Vector<double>(dim + 2));
  std::vector<dealii::Vector<double>> face_values_neighbor(n_face_q_points,
                                                          dealii::Vector<double>(dim + 2));
  std::vector<dealii::Tensor<1, dim>> velocity_values(n_q_points);
  std::vector<dealii::Tensor<1, dim>> face_velocity_values(n_face_q_points);
  std::vector<double> pressure_values(n_q_points);
  std::vector<double> saturation_values(n_q_points);
  std::vector<double> own_face_saturation(n_face_q_points);
  std::vector<double> neighbor_saturation(n_face_q_points);

  std::vector<dealii::Tensor<1, dim>> phi_u(dofs_per_cell);
  std::vector<double> div_u(dofs_per_cell);
  std::vector<double> phi_p(dofs_per_cell);
  std::vector<double> phi_s(dofs_per_cell);
  std::vector<dealii::Tensor<1, dim>> grad_phi_s(dofs_per_cell);

  std::vector<double> boundary_pressure_values(n_face_q_points);

  double time = 0.0;
  unsigned int time_steps = 0;
  double injected_volume = 0.0;

  while (time < end_time_) {
    if (cancelled_.load()) {
      throw std::runtime_error("two-phase flow solve cancelled");
    }
    const double remaining = end_time_ - time;

    // --- Pressure / velocity step: mixed saddle point with S^n frozen ------
    saddle_matrix = 0;
    saddle_rhs = 0;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (cancelled_.load()) {
        throw std::runtime_error("two-phase flow solve cancelled");
      }
      fe_values.reinit(cell);
      fe_values.get_function_values(solution, present_values);
      local_matrix = 0;
      local_rhs = 0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        const double cell_saturation = present_values[q][dim + 1];
        const double mobility_inverse = 1.0 / material_.total_mobility(cell_saturation);
        const double k_inverse = 1.0 / material_.permeability;
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          phi_u[i] = fe_values[velocities].value(i, q);
          div_u[i] = fe_values[velocities].divergence(i, q);
          phi_p[i] = fe_values[pressure].value(i, q);
        }
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            local_matrix(i, j) +=
                (k_inverse * mobility_inverse * (phi_u[i] * phi_u[j]) -
                 div_u[i] * phi_p[j] - phi_p[i] * div_u[j]) *
                fe_values.JxW(q);
          }
        }
      }
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->at_boundary(face)) {
          continue;
        }
        const auto found = boundaries.pressure.find(cell->face(face)->boundary_id());
        if (found == boundaries.pressure.end()) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        const dealii::Functions::ConstantFunction<dim> boundary_pressure(found->second,
                                                                         dim + 2);
        boundary_pressure.value_list(fe_face_values.get_quadrature_points(),
                                     boundary_pressure_values);
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            local_rhs(i) -= (fe_face_values[velocities].value(i, q) *
                             fe_face_values.normal_vector(q) * boundary_pressure_values[q]) *
                            fe_face_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        const auto row = local_dof_indices[i];
        if (row >= n_up || constraints.is_constrained(row)) {
          continue;
        }
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          const auto column = local_dof_indices[j];
          if (column >= n_up || constraints.is_constrained(column)) {
            continue;
          }
          saddle_matrix.add(row, column, local_matrix(i, j));
        }
        saddle_rhs(row) += local_rhs(i);
      }
    }
    for (dealii::types::global_dof_index index = 0; index < n_up; ++index) {
      if (constraints.is_constrained(index)) {
        saddle_matrix.set(index, index, 1.0);
      }
    }

    {
      dealii::SparseDirectUMFPACK direct_solver;
      direct_solver.initialize(saddle_matrix);
      direct_solver.vmult(saddle_solution, saddle_rhs);
    }
    for (dealii::types::global_dof_index index = 0; index < n_up; ++index) {
      solution[index] = saddle_solution[index];
    }

    // --- Time step: CFL on the Darcy velocity -----------------------------
    double max_velocity = 0.0;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      fe_values[velocities].get_function_values(solution, velocity_values);
      for (unsigned int q = 0; q < n_q_points; ++q) {
        max_velocity = std::max(max_velocity, velocity_values[q].norm());
      }
    }
    double time_step = 0.0;
    if (fixed_time_step > 0.0) {
      time_step = fixed_time_step;
    } else if (max_velocity > 0.0) {
      time_step = cfl * h_min / max_velocity;
    } else {
      time_step = remaining;
    }
    if (max_time_step > 0.0) {
      time_step = std::min(time_step, max_time_step);
    }
    time_step = std::min(time_step, remaining);
    if (!(time_step > 0.0)) {
      break;
    }

    // --- Saturation step: explicit upwind transport, implicit capillary ---
    saturation_matrix = 0;
    saturation_rhs = 0;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (cancelled_.load()) {
        throw std::runtime_error("two-phase flow solve cancelled");
      }
      fe_values.reinit(cell);
      fe_values.get_function_values(solution, present_values);
      local_matrix = 0;
      local_mass = 0;
      local_rhs = 0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        const double old_saturation = present_values[q][dim + 1];
        dealii::Tensor<1, dim> velocity;
        for (unsigned int d = 0; d < dim; ++d) {
          velocity[d] = present_values[q][d];
        }
        const double fractional_flow = material_.fractional_flow(old_saturation);
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          phi_s[i] = fe_values[saturation].value(i, q);
          grad_phi_s[i] = fe_values[saturation].gradient(i, q);
          local_rhs(i) += (old_saturation * phi_s[i] +
                           time_step * fractional_flow * (velocity * grad_phi_s[i])) *
                          fe_values.JxW(q);
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            local_mass(i, j) += phi_s[i] * fe_values[saturation].value(j, q) * fe_values.JxW(q);
          }
        }
      }

      for (const unsigned int face : cell->face_indices()) {
        fe_face_values.reinit(cell, face);
        fe_face_values[velocities].get_function_values(solution, face_velocity_values);
        fe_face_values[saturation].get_function_values(solution, own_face_saturation);
        if (cell->at_boundary(face)) {
          const auto found = boundaries.inflow_saturation.find(
              cell->face(face)->boundary_id());
          const double value = found == boundaries.inflow_saturation.end() ? 0.0 : found->second;
          std::fill(neighbor_saturation.begin(), neighbor_saturation.end(), value);
        } else {
          const auto neighbor = cell->neighbor(face);
          const unsigned int neighbor_face = cell->neighbor_of_neighbor(face);
          fe_face_values_neighbor.reinit(neighbor, neighbor_face);
          fe_face_values_neighbor[saturation].get_function_values(solution,
                                                                  neighbor_saturation);
          // Faces can be traversed in opposite directions from the two sides;
          // match the quadrature points geometrically.
          const auto &points = fe_face_values.get_quadrature_points();
          const auto &neighbor_points = fe_face_values_neighbor.get_quadrature_points();
          std::vector<double> matched(n_face_q_points);
          for (unsigned int q = 0; q < n_face_q_points; ++q) {
            unsigned int best = 0;
            double best_distance = points[q].distance(neighbor_points[0]);
            for (unsigned int other = 1; other < n_face_q_points; ++other) {
              const double distance = points[q].distance(neighbor_points[other]);
              if (distance < best_distance) {
                best_distance = distance;
                best = other;
              }
            }
            matched[q] = neighbor_saturation[best];
          }
          neighbor_saturation = matched;
        }
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const double normal_flux =
              face_velocity_values[q] * fe_face_values.normal_vector(q);
          const double upwind_saturation =
              normal_flux >= 0.0 ? own_face_saturation[q] : neighbor_saturation[q];
          const double upwind_fractional_flow =
              material_.fractional_flow(upwind_saturation);
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            local_rhs(i) -= time_step * normal_flux * upwind_fractional_flow *
                            fe_face_values[saturation].value(i, q) * fe_face_values.JxW(q);
          }
        }
      }

      cell->get_dof_indices(local_dof_indices);
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        if (local_dof_indices[i] < n_up) {
          continue;
        }
        const auto row = local_dof_indices[i] - n_up;
        saturation_rhs(row) += local_rhs(i);
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          if (local_dof_indices[j] < n_up) {
            continue;
          }
          saturation_matrix.add(row, local_dof_indices[j] - n_up, local_mass(i, j));
        }
      }
    }

    if (material_.capillary_entry_pressure > 0.0) {
      // Implicit two-point flux of the capillary diffusion. degree == 0, so
      // every cell has exactly one saturation dof.
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        cell->get_dof_indices(local_dof_indices);
        dealii::types::global_dof_index own = dealii::numbers::invalid_dof_index;
        for (const auto index : local_dof_indices) {
          if (index >= n_up) {
            own = index - n_up;
            break;
          }
        }
        const double own_saturation = solution[n_up + own];
        for (const unsigned int face : cell->face_indices()) {
          fe_face_values.reinit(cell, face);
          fe_face_values[velocities].get_function_values(solution, face_velocity_values);
          const dealii::Tensor<1, dim> normal = fe_face_values.normal_vector(0);
          if (cell->at_boundary(face)) {
            const double face_flux = face_velocity_values[0] * normal;
            if (face_flux >= 0.0) {
              continue;
            }
            const auto found =
                boundaries.inflow_saturation.find(cell->face(face)->boundary_id());
            const double boundary_saturation =
                found == boundaries.inflow_saturation.end() ? 0.0 : found->second;
            const double distance = std::abs((cell->face(face)->center() - cell->center()) *
                                             fe_face_values.normal_vector(0));
            if (!(distance > 0.0)) {
              continue;
            }
            const double diffusivity =
                0.5 * (capillary_diffusivity(material_, own_saturation) +
                       capillary_diffusivity(material_, boundary_saturation));
            double conductance = 0.0;
            for (unsigned int q = 0; q < n_face_q_points; ++q) {
              conductance += time_step * diffusivity * fe_face_values.JxW(q) / distance;
            }
            saturation_matrix.add(own, own, conductance);
            saturation_rhs(own) += conductance * boundary_saturation;
          } else {
            const auto neighbor = cell->neighbor(face);
            if (neighbor->index() < cell->index()) {
              continue;
            }
            std::vector<dealii::types::global_dof_index> neighbor_indices(dofs_per_cell);
            neighbor->get_dof_indices(neighbor_indices);
            dealii::types::global_dof_index other = dealii::numbers::invalid_dof_index;
            for (const auto index : neighbor_indices) {
              if (index >= n_up) {
                other = index - n_up;
                break;
              }
            }
            const double other_saturation = solution[n_up + other];
            const double distance =
                (cell->center() - neighbor->center()) * fe_face_values.normal_vector(0);
            if (!(distance > 0.0)) {
              continue;
            }
            const double diffusivity =
                capillary_diffusivity(material_, 0.5 * (own_saturation + other_saturation));
            double conductance = 0.0;
            for (unsigned int q = 0; q < n_face_q_points; ++q) {
              conductance += time_step * diffusivity * fe_face_values.JxW(q) / distance;
            }
            saturation_matrix.add(own, own, conductance);
            saturation_matrix.add(other, other, conductance);
            saturation_matrix.add(own, other, -conductance);
            saturation_matrix.add(other, own, -conductance);
          }
        }
      }
    }

    {
      dealii::SparseDirectUMFPACK direct_solver;
      direct_solver.initialize(saturation_matrix);
      direct_solver.vmult(saturation_solution, saturation_rhs);
    }
    for (dealii::types::global_dof_index index = 0; index < n_saturation; ++index) {
      solution[n_up + index] = std::clamp(saturation_solution[index], 0.0, 1.0);
    }

    // --- Injected wetting volume over the inflow boundary ------------------
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->at_boundary(face)) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        fe_face_values[velocities].get_function_values(solution, face_velocity_values);
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const double flux = face_velocity_values[q] * fe_face_values.normal_vector(q);
          if (flux < 0.0) {
            injected_volume -= time_step * flux * fe_face_values.JxW(q);
          }
        }
      }
    }

    time += time_step;
    ++time_steps;
  }

  time_ = time;
  time_steps_ = time_steps;
  injected_volume_ = injected_volume;

  // --- Final fields: norms and per-cell saturation -------------------------
  double velocity_square = 0.0;
  double pressure_square = 0.0;
  double saturation_square = 0.0;
  double saturation_integral = 0.0;
  saturation_samples_.reserve(triangulation.n_active_cells());
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    fe_values.reinit(cell);
    fe_values[velocities].get_function_values(solution, velocity_values);
    fe_values[pressure].get_function_values(solution, pressure_values);
    fe_values[saturation].get_function_values(solution, saturation_values);
    double cell_saturation = 0.0;
    for (unsigned int q = 0; q < n_q_points; ++q) {
      velocity_square += velocity_values[q].norm_square() * fe_values.JxW(q);
      pressure_square += pressure_values[q] * pressure_values[q] * fe_values.JxW(q);
      saturation_square += saturation_values[q] * saturation_values[q] * fe_values.JxW(q);
      saturation_integral += saturation_values[q] * fe_values.JxW(q);
      cell_saturation += saturation_values[q] * fe_values.JxW(q);
    }
    saturation_samples_.push_back({cell->center(), cell_saturation / cell->measure()});
  }
  velocity_l2_norm_ = std::sqrt(velocity_square);
  pressure_l2_norm_ = std::sqrt(pressure_square);
  saturation_l2_norm_ = std::sqrt(saturation_square);
  saturation_integral_ = saturation_integral;

  // --- Output: velocity (vector), pressure and saturation ------------------
  output_path_ = output_file.string();
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  std::vector<std::string> solution_names(dim, "velocity");
  solution_names.emplace_back("pressure");
  solution_names.emplace_back("saturation");
  data_out.add_data_vector(solution, solution_names);
  data_out.build_patches();

  dealii::DataOutBase::VtkFlags vtk_flags;
  vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
  data_out.set_flags(vtk_flags);

  if (const std::filesystem::path parent = std::filesystem::path(output_path_).parent_path();
      !parent.empty()) {
    std::filesystem::create_directories(parent);
  }
  std::ofstream output{std::filesystem::path(output_path_)};
  if (!output) {
    throw std::runtime_error("cannot open output file '" + output_path_ + "'");
  }
  data_out.write_vtu(output);
  if (!output) {
    throw std::runtime_error("failed to write output file '" + output_path_ + "'");
  }
}

template class TwoPhaseFlow<2>;
template class TwoPhaseFlow<3>;

} // namespace fem
