#include <fem/solvers/heat_transfer.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>
#include <fem/solvers/radiation.h>

#include <deal.II/base/function_lib.h>
#include <deal.II/base/function_parser.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/reference_cell.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace fem {
namespace {

constexpr double default_thermal_conductivity = 1.0; // W/m/K
constexpr double default_emissivity = 1.0;            // black body
constexpr const char *domain_material = "domain";
constexpr std::string_view temperature_prefix = "temperature=";
constexpr std::string_view flux_prefix = "flux=";
constexpr std::string_view radiation_prefix = "radiation=";

std::string trim(std::string text) {
  const auto not_space = [](const unsigned char character) {
    return std::isspace(character) == 0;
  };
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

unsigned int parse_nonnegative_integer(const std::string &text,
                                       const std::string &what) {
  const double value = parse_double(text, what);
  if (value < 0.0 || value != std::floor(value) || value > 1.0e6) {
    throw std::runtime_error(what + " '" + text + "' must be a non-negative integer");
  }
  return static_cast<unsigned int>(value);
}

/// Position variable names understood by the expression parser, one per
/// coordinate of the mesh.
template <int dim> std::string coordinate_variables() {
  if constexpr (dim == 1) {
    return "x";
  } else if constexpr (dim == 2) {
    return "x,y";
  } else {
    return "x,y,z";
  }
}

/// Initializes @p function (already sized to its number of components) from
/// an expression string.
///
/// The syntax is the one of deal.II's FunctionParser (muparser): arithmetic,
/// `sin`/`cos`/`exp`/... , the position variables `x`, `y`, `z` and the
/// constant `pi`. Vector-valued expressions separate their components with
/// `;`.
template <int dim>
void initialize_expression(dealii::FunctionParser<dim> &function,
                           const std::string &expression, const std::string &what) {
  const std::map<std::string, double> constants{{"pi", dealii::numbers::PI}};
  try {
    function.initialize(coordinate_variables<dim>(), expression, constants);
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": invalid expression '" + expression +
                             "': " + error.what());
  }
}

/// Thermal conductivity in W/m/K.
///
/// The value is parsed by MaterialCard so the backend shares the unit
/// vocabulary of the material system: an explicit unit is converted to SI and
/// a bare number means the SI value, like a JSON number in
/// MaterialCard::from_json().
double parse_conductivity(const std::string &text, const std::string &what) {
  try {
    const Quantity quantity = parse_quantity(text);
    std::string with_unit = text;
    if (quantity.unit.empty()) {
      with_unit += std::string(" ") + si_unit(QuantityKind::thermal_conductivity);
    }

    MaterialCard card(domain_material);
    card.set("thermal_conductivity", with_unit);
    return *card.get("thermal_conductivity");
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

/// Emissivity, dimensionless in [0, 1].
double parse_emissivity(const std::string &text, const std::string &what) {
  try {
    const double value =
        to_si(parse_quantity(text), QuantityKind::dimensionless);
    if (!(value >= 0.0 && value <= 1.0)) {
      throw std::runtime_error("emissivity must be in [0, 1], got " + text);
    }
    return value;
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

/// Material properties read from materials["domain"].
struct MaterialProperties {
  double conductivity = default_thermal_conductivity; // W/m/K
  double emissivity = default_emissivity;              // -
};

MaterialProperties parse_material(const Study &study) {
  MaterialProperties material;
  const auto entry = study.materials.find(domain_material);
  if (entry == study.materials.end()) {
    // Documented default: no domain material means unit conductivity.
    return material;
  }

  std::istringstream stream(entry->second);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      throw std::runtime_error("material '" + std::string(domain_material) + "' entry '" +
                               item + "' is not of the form key=value");
    }
    const std::string key = trim(item.substr(0, equals));
    const std::string value = trim(item.substr(equals + 1));
    if (key == "thermal_conductivity" || key == "k") {
      material.conductivity = parse_conductivity(value, "material 'domain' " + key);
    } else if (key == "emissivity" || key == "epsilon") {
      material.emissivity = parse_emissivity(value, "material 'domain' " + key);
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key +
                               "' (supported: thermal_conductivity, k, "
                               "emissivity, epsilon)");
    }
  }

  if (!(material.conductivity > 0.0)) {
    throw std::runtime_error(
        "material 'domain' needs a positive thermal conductivity, got " +
        std::to_string(material.conductivity));
  }
  return material;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Dirichlet temperature in K, as an expression of the position.
  std::map<dealii::types::boundary_id, std::string> temperature;
  /// Uniform normal heat flux in W/m^2 added to the right-hand side.
  std::map<dealii::types::boundary_id, double> flux;
  /// Radiating surfaces; the value is the explicit emissivity, or
  /// std::nullopt to use the material emissivity.
  std::map<dealii::types::boundary_id, std::optional<double>> radiation;
  /// Openings to the environment: rays passing through them reach a black
  /// environment at the environment temperature.
  std::set<dealii::types::boundary_id> open;
};

template <int dim>
BoundaryConditions parse_boundary_conditions(const Study &study, const MeshMeta &meta) {
  std::map<std::string, dealii::types::boundary_id> id_by_name;
  for (const auto &[id, name] : meta.boundary_names) {
    const auto boundary_id = static_cast<dealii::types::boundary_id>(id);
    if (!id_by_name.emplace(name, boundary_id).second) {
      throw std::runtime_error("mesh metadata lists boundary name '" + name + "' twice");
    }
  }

  BoundaryConditions conditions;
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
    if (conditions.temperature.count(id) != 0 || conditions.flux.count(id) != 0 ||
        conditions.radiation.count(id) != 0 || conditions.open.count(id) != 0) {
      throw std::runtime_error("boundary '" + name + "' has more than one condition");
    }

    const std::string spec = trim(value);
    if (spec == "fixed") {
      conditions.temperature[id] = "0";
    } else if (spec.starts_with(temperature_prefix)) {
      const std::string expression = trim(spec.substr(temperature_prefix.size()));
      if (expression.empty()) {
        throw std::runtime_error("boundary '" + name + "' temperature is empty");
      }
      // Validate the expression now so the error names the boundary.
      dealii::FunctionParser<dim> validation(1);
      initialize_expression<dim>(validation, expression,
                                 "boundary '" + name + "' temperature");
      conditions.temperature[id] = expression;
    } else if (spec.starts_with(flux_prefix)) {
      conditions.flux[id] = parse_double(trim(spec.substr(flux_prefix.size())),
                                        "boundary '" + name + "' flux");
    } else if (spec == "radiation") {
      conditions.radiation[id] = std::nullopt;
    } else if (spec.starts_with(radiation_prefix)) {
      conditions.radiation[id] =
          parse_emissivity(trim(spec.substr(radiation_prefix.size())),
                           "boundary '" + name + "' radiation emissivity");
    } else if (spec == "open" || spec == "environment") {
      conditions.open.insert(id);
    } else {
      throw std::runtime_error(
          "boundary '" + name + "' has unsupported condition '" + value +
          "' (expected 'fixed', 'temperature=<expression>', 'flux=<value>', "
          "'radiation[=<emissivity>]' or 'open')");
    }
  }
  return conditions;
}

} // namespace

template <int dim> const BackendInfo &HeatTransfer<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-thermal";
    info.name = "deal.II Heat Transfer";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::thermal};
    return info;
  }();
  return backend_info;
}

template <int dim> void HeatTransfer<dim>::prepare(const Study &study) {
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

template <int dim> void HeatTransfer<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("HeatTransfer::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  iterations_ = 0;
  initial_residual_ = 0.0;
  final_residual_ = 0.0;
  output_path_.clear();
  radiation_ = SurfaceRadiation{};
  boundary_heat_flows_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void HeatTransfer<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string HeatTransfer<dim>::status() const { return status_; }

template <int dim> void HeatTransfer<dim>::solve() {
  dealii::Triangulation<dim> triangulation;
  MeshReader<dim> reader(triangulation);
  const MeshMeta meta = reader.read(study_.mesh_path);

  // The element family is chosen from the mesh, but the mesh has to be
  // uniform: FE_SimplexP and FE_Q cannot be mixed.
  bool has_simplex = false;
  bool has_hypercube = false;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    const dealii::ReferenceCell reference_cell = cell->reference_cell();
    if (reference_cell.is_simplex()) {
      has_simplex = true;
    } else if (reference_cell.is_hyper_cube()) {
      has_hypercube = true;
    } else {
      throw std::runtime_error("unsupported cell type '" + reference_cell.to_string() +
                               "' in mesh '" + study_.mesh_path +
                               "': only simplex and hypercube cells are supported");
    }
  }
  if (has_simplex && has_hypercube) {
    throw std::runtime_error("mixed simplex/hypercube mesh '" + study_.mesh_path +
                             "' is not supported; use a mesh with a single cell shape");
  }
  if (!has_simplex && !has_hypercube) {
    throw std::runtime_error("mesh '" + study_.mesh_path + "' has no active cells");
  }
  const bool simplex = has_simplex;

  const MaterialProperties material = parse_material(study_);
  const BoundaryConditions boundary = parse_boundary_conditions<dim>(study_, meta);
  if (boundary.temperature.empty()) {
    throw std::runtime_error(
        "heat transfer needs at least one Dirichlet boundary condition "
        "('fixed' or 'temperature=<expression>')");
  }

  unsigned int degree = 1;
  if (const auto found = study_.solver_parameters.find("degree");
      found != study_.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }
  unsigned int max_iterations = 1000;
  if (const auto found = study_.solver_parameters.find("max_iterations");
      found != study_.solver_parameters.end()) {
    max_iterations =
        parse_positive_integer(found->second, "solver parameter 'max_iterations'");
  }
  double tolerance = 1e-9;
  if (const auto found = study_.solver_parameters.find("tolerance");
      found != study_.solver_parameters.end()) {
    tolerance = parse_double(found->second, "solver parameter 'tolerance'");
    if (!(tolerance > 0.0 && tolerance < 1.0)) {
      throw std::runtime_error("solver parameter 'tolerance' must be in (0, 1), got " +
                               found->second);
    }
  }

  // Radiation parameters.
  unsigned int rays = 10000;
  if (const auto found = study_.solver_parameters.find("rays");
      found != study_.solver_parameters.end()) {
    rays = parse_positive_integer(found->second, "solver parameter 'rays'");
  }
  unsigned int seed = 42;
  if (const auto found = study_.solver_parameters.find("seed");
      found != study_.solver_parameters.end()) {
    seed = parse_nonnegative_integer(found->second, "solver parameter 'seed'");
  }
  double environment_temperature = 0.0;
  if (const auto found = study_.solver_parameters.find("environment_temperature");
      found != study_.solver_parameters.end()) {
    environment_temperature =
        parse_double(found->second, "solver parameter 'environment_temperature'");
    if (environment_temperature < 0.0) {
      throw std::runtime_error(
          "solver parameter 'environment_temperature' must be non-negative, got " +
          found->second);
    }
  }
  double radiation_tolerance = 1e-8;
  if (const auto found = study_.solver_parameters.find("radiation_tolerance");
      found != study_.solver_parameters.end()) {
    radiation_tolerance =
        parse_double(found->second, "solver parameter 'radiation_tolerance'");
    if (!(radiation_tolerance > 0.0 && radiation_tolerance < 1.0)) {
      throw std::runtime_error(
          "solver parameter 'radiation_tolerance' must be in (0, 1), got " +
          found->second);
    }
  }
  unsigned int radiation_max_iterations = 50;
  if (const auto found = study_.solver_parameters.find("radiation_max_iterations");
      found != study_.solver_parameters.end()) {
    radiation_max_iterations = parse_positive_integer(
        found->second, "solver parameter 'radiation_max_iterations'");
  }
  std::optional<double> fixed_relaxation;
  if (const auto found = study_.solver_parameters.find("relaxation");
      found != study_.solver_parameters.end()) {
    fixed_relaxation = parse_double(found->second, "solver parameter 'relaxation'");
    if (!(*fixed_relaxation > 0.0 && *fixed_relaxation <= 1.0)) {
      throw std::runtime_error(
          "solver parameter 'relaxation' must be in (0, 1], got " + found->second);
    }
  }

  // Optional volumetric heat source f in -div(k grad T) = f, in W/m^3.
  std::unique_ptr<dealii::FunctionParser<dim>> heat_source;
  if (const auto found = study_.solver_parameters.find("source");
      found != study_.solver_parameters.end()) {
    heat_source = std::make_unique<dealii::FunctionParser<dim>>(1);
    initialize_expression<dim>(*heat_source, found->second, "solver parameter 'source'");
  }

  std::filesystem::path output_file(study_.mesh_path);
  output_file.replace_extension(".vtu");
  if (const auto found = study_.solver_parameters.find("output");
      found != study_.solver_parameters.end()) {
    if (trim(found->second).empty()) {
      throw std::runtime_error("solver parameter 'output' is empty");
    }
    output_file = found->second;
  }
  output_path_ = output_file.string();

  std::unique_ptr<dealii::FiniteElement<dim>> fe;
  std::unique_ptr<dealii::Quadrature<dim>> quadrature;
  std::unique_ptr<dealii::Quadrature<dim - 1>> face_quadrature;
  std::unique_ptr<dealii::Mapping<dim>> mapping;
  if (simplex) {
    fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree);
    quadrature = std::make_unique<dealii::QGaussSimplex<dim>>(degree + 1);
    face_quadrature = std::make_unique<dealii::QGaussSimplex<dim - 1>>(degree + 1);
    mapping = std::make_unique<dealii::MappingFE<dim>>(dealii::FE_SimplexP<dim>(1));
  } else {
    fe = std::make_unique<dealii::FE_Q<dim>>(degree);
    quadrature = std::make_unique<dealii::QGauss<dim>>(degree + 1);
    face_quadrature = std::make_unique<dealii::QGauss<dim - 1>>(degree + 1);
    mapping = std::make_unique<dealii::MappingQ<dim>>(1);
  }

  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(*fe);

  dealii::AffineConstraints<double> constraints;
  for (const auto &[id, expression] : boundary.temperature) {
    dealii::FunctionParser<dim> prescribed(1);
    initialize_expression<dim>(prescribed, expression, "boundary temperature");
    dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, prescribed,
                                                    constraints);
  }
  constraints.close();

  dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                         /*keep_constrained_dofs=*/false);
  dealii::SparsityPattern sparsity_pattern;
  sparsity_pattern.copy_from(dsp);
  dealii::SparseMatrix<double> system_matrix(sparsity_pattern);
  dealii::Vector<double> solution(dof_handler.n_dofs());
  dealii::Vector<double> system_rhs(dof_handler.n_dofs());

  dealii::FEValues<dim> fe_values(*mapping, *fe, *quadrature,
                                 dealii::update_values | dealii::update_gradients |
                                     dealii::update_quadrature_points |
                                     dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

  // Steady conduction, step-26 style: k * grad(phi_i) . grad(phi_j).
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("heat transfer solve cancelled");
    }
    fe_values.reinit(cell);
    cell_matrix = 0.0;
    cell_rhs = 0.0;
    for (unsigned int q = 0; q < n_q_points; ++q) {
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          cell_matrix(i, j) += material.conductivity *
                               (fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q)) *
                               fe_values.JxW(q);
        }
      }
      if (heat_source) {
        const double source_value = heat_source->value(fe_values.quadrature_point(q));
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          cell_rhs(i) += source_value * fe_values.shape_value(i, q) * fe_values.JxW(q);
        }
      }
    }
    cell->get_dof_indices(local_dof_indices);
    constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices,
                                           system_matrix, system_rhs);
  }

  // Neumann flux, integrated on boundary faces. A positive value is added to
  // the right-hand side and heats the boundary.
  if (!boundary.flux.empty()) {
    dealii::FEFaceValues<dim> fe_face_values(*mapping, *fe, *face_quadrature,
                                            dealii::update_values |
                                                dealii::update_JxW_values);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary()) {
          continue;
        }
        const auto found = boundary.flux.find(cell->face(face)->boundary_id());
        if (found == boundary.flux.end()) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        cell_rhs = 0.0;
        for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            cell_rhs(i) +=
                found->second * fe_face_values.shape_value(i, q) * fe_face_values.JxW(q);
          }
        }
        cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(cell_rhs, local_dof_indices, system_rhs);
      }
    }
  }

  dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
  preconditioner.initialize(system_matrix, 1.2);
  auto solve_linear = [&](const dealii::Vector<double> &rhs) {
    initial_residual_ = rhs.l2_norm();
    dealii::SolverControl solver_control(
        max_iterations, tolerance * (initial_residual_ > 0.0 ? initial_residual_ : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
    solution = 0.0;
    solver.solve(system_matrix, solution, rhs, preconditioner);
    constraints.distribute(solution);
    iterations_ = solver_control.last_step();
    final_residual_ = solver_control.last_value();
  };

  dealii::Vector<double> radiative_cell_flux;
  if (boundary.radiation.empty()) {
    solve_linear(system_rhs);
  } else {
    // ---- Surface radiation coupled with conduction --------------------
    std::vector<dealii::types::boundary_id> absorbing_ids;
    for (const auto &[id, expression] : boundary.temperature) {
      absorbing_ids.push_back(id);
    }
    for (const auto &[id, emissivity] : boundary.radiation) {
      absorbing_ids.push_back(id);
    }
    const std::vector<dealii::types::boundary_id> open_ids(boundary.open.begin(),
                                                           boundary.open.end());

    ViewFactorOptions view_options;
    view_options.rays = rays;
    view_options.seed = seed;
    const ViewFactorResult view =
        compute_view_factors(triangulation, absorbing_ids, open_ids, view_options);
    const std::size_t n_surfaces = view.size();

    // Emissivity and role of every absorbing face.
    std::vector<double> emissivity(n_surfaces, 1.0);
    std::vector<bool> radiating(n_surfaces, false);
    for (std::size_t s = 0; s < n_surfaces; ++s) {
      const auto id = view.boundary_ids[s];
      if (const auto found = boundary.radiation.find(id);
          found != boundary.radiation.end()) {
        radiating[s] = true;
        emissivity[s] = found->second.value_or(material.emissivity);
      }
    }

    // Faces of the DoFHandler in the same order as the view-factor surfaces.
    struct AbsorbingFace {
      typename dealii::DoFHandler<dim>::active_cell_iterator cell;
      unsigned int face;
      unsigned int surface;
    };
    std::vector<AbsorbingFace> absorbing_faces;
    {
      std::size_t next = 0;
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary()) {
            continue;
          }
          const auto id = cell->face(face)->boundary_id();
          if (boundary.radiation.count(id) == 0 &&
              boundary.temperature.count(id) == 0) {
            continue;
          }
          if (next >= n_surfaces || view.boundary_ids[next] != id) {
            throw std::runtime_error(
                "internal: radiation surfaces changed between passes");
          }
          absorbing_faces.push_back({cell, face, static_cast<unsigned int>(next)});
          ++next;
        }
      }
      if (next != n_surfaces) {
        throw std::runtime_error(
            "internal: radiation surfaces changed between passes");
      }
    }

    dealii::FEFaceValues<dim> fe_face_values(
        *mapping, *fe, *face_quadrature,
        dealii::update_values | dealii::update_gradients |
            dealii::update_normal_vectors | dealii::update_JxW_values);

    auto surface_temperatures = [&]() {
      std::vector<double> temperatures(n_surfaces, 0.0);
      for (const AbsorbingFace &entry : absorbing_faces) {
        fe_face_values.reinit(entry.cell, entry.face);
        entry.cell->get_dof_indices(local_dof_indices);
        double integrated = 0.0;
        double area = 0.0;
        for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
          double value = 0.0;
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            value += fe_face_values.shape_value(i, q) * solution[local_dof_indices[i]];
          }
          integrated += value * fe_face_values.JxW(q);
          area += fe_face_values.JxW(q);
        }
        temperatures[entry.surface] = integrated / area;
      }
      return temperatures;
    };

    solve_linear(system_rhs);
    std::vector<double> applied = surface_temperatures();

    GrayEnclosure enclosure;
    enclosure.emissivity = emissivity;
    enclosure.view_factors = view.factors;
    enclosure.environment_view_factors = view.environment;
    enclosure.environment_temperature = environment_temperature;

    RadiositySolution radiosity;
    const auto update_radiosity = [&]() {
      enclosure.temperature = applied;
      radiosity = solve_gray_enclosure(enclosure);
    };

    std::vector<double> previous_difference;
    double relaxation_factor = 1.0;
    double radiation_residual = 1.0;
    unsigned int radiation_iterations = 0;
    bool converged = false;
    for (unsigned int iteration = 0; iteration < radiation_max_iterations;
         ++iteration) {
      if (cancelled_.load()) {
        throw std::runtime_error("heat transfer solve cancelled");
      }
      update_radiosity();

      dealii::Vector<double> rhs(system_rhs);
      for (const AbsorbingFace &entry : absorbing_faces) {
        if (!radiating[entry.surface]) {
          continue;
        }
        fe_face_values.reinit(entry.cell, entry.face);
        cell_rhs = 0.0;
        const double flux = radiosity.net_flux[entry.surface];
        for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            // -q_rad: a positive net flux leaves the surface and cools the
            // domain.
            cell_rhs(i) -= flux * fe_face_values.shape_value(i, q) *
                           fe_face_values.JxW(q);
          }
        }
        entry.cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(cell_rhs, local_dof_indices, rhs);
      }
      // The vector-only distribute adds into constrained (Dirichlet) rows:
      // restore their inhomogeneous values before the solve.
      constraints.distribute(rhs);

      solve_linear(rhs);
      const std::vector<double> solved = surface_temperatures();

      std::vector<double> difference(n_surfaces, 0.0);
      double difference_norm = 0.0;
      double solution_norm = 0.0;
      for (std::size_t s = 0; s < n_surfaces; ++s) {
        difference[s] = solved[s] - applied[s];
        difference_norm += difference[s] * difference[s];
        solution_norm += solved[s] * solved[s];
      }
      radiation_residual = std::sqrt(difference_norm) /
                           std::max(std::sqrt(solution_norm), 1e-30);
      radiation_iterations = iteration + 1;

      if (radiation_residual < radiation_tolerance) {
        applied = solved;
        converged = true;
        break;
      }

      if (fixed_relaxation) {
        relaxation_factor = *fixed_relaxation;
      } else if (!previous_difference.empty()) {
        // Aitken delta-squared: the optimal relaxation of a scalar secant.
        double dot = 0.0;
        double norm = 0.0;
        for (std::size_t s = 0; s < n_surfaces; ++s) {
          const double delta = difference[s] - previous_difference[s];
          dot += previous_difference[s] * delta;
          norm += delta * delta;
        }
        relaxation_factor =
            norm > 0.0 ? std::clamp(-relaxation_factor * dot / norm, 0.01, 2.0)
                       : 1.0;
      }
      for (std::size_t s = 0; s < n_surfaces; ++s) {
        applied[s] += relaxation_factor * difference[s];
      }
      previous_difference = difference;
    }
    if (!converged) {
      throw std::runtime_error(
          "radiation coupling did not converge in " +
          std::to_string(radiation_max_iterations) + " iterations (residual " +
          std::to_string(radiation_residual) + ", tolerance " +
          std::to_string(radiation_tolerance) + ")");
    }

    // Final fluxes consistent with the converged surface temperatures.
    update_radiosity();

    radiation_.boundary_ids.assign(view.boundary_ids.begin(),
                                   view.boundary_ids.end());
    radiation_.areas = view.areas;
    radiation_.emissivity = emissivity;
    radiation_.temperatures = applied;
    radiation_.net_fluxes = radiosity.net_flux;
    radiation_.view_factors = view.factors;
    radiation_.environment_view_factors = view.environment;
    radiation_.iterations = radiation_iterations;
    radiation_.residual = radiation_residual;

    // Cell field for the VTU: area-weighted radiative flux of the radiating
    // faces of every cell.
    radiative_cell_flux.reinit(triangulation.n_active_cells());
    dealii::Vector<double> cell_area(triangulation.n_active_cells());
    for (const AbsorbingFace &entry : absorbing_faces) {
      if (!radiating[entry.surface]) {
        continue;
      }
      fe_face_values.reinit(entry.cell, entry.face);
      double area = 0.0;
      for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
        area += fe_face_values.JxW(q);
      }
      const unsigned int index = entry.cell->active_cell_index();
      radiative_cell_flux[index] += radiosity.net_flux[entry.surface] * area;
      cell_area[index] += area;
    }
    for (unsigned int i = 0; i < radiative_cell_flux.size(); ++i) {
      if (cell_area[i] > 0.0) {
        radiative_cell_flux[i] /= cell_area[i];
      }
    }
  }

  // Conductive reaction on every boundary, for energy balances.
  {
    dealii::FEFaceValues<dim> reaction_values(
        *mapping, *fe, *face_quadrature,
        dealii::update_gradients | dealii::update_normal_vectors |
            dealii::update_JxW_values);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary()) {
          continue;
        }
        const auto id = cell->face(face)->boundary_id();
        if (!boundary_heat_flows_.contains(id)) {
          boundary_heat_flows_[id] = 0.0;
        }
        reaction_values.reinit(cell, face);
        cell->get_dof_indices(local_dof_indices);
        for (unsigned int q = 0; q < reaction_values.n_quadrature_points; ++q) {
          dealii::Tensor<1, dim> gradient;
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            gradient += reaction_values.shape_grad(i, q) * solution[local_dof_indices[i]];
          }
          boundary_heat_flows_[id] +=
              material.conductivity *
              (gradient * reaction_values.normal_vector(q)) * reaction_values.JxW(q);
        }
      }
    }
  }

  // Output: the scalar temperature field. Plain text keeps the VTU readable
  // and diffable by the verification harness.
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution, std::vector<std::string>{"temperature"});
  if (!radiative_cell_flux.empty()) {
    data_out.add_data_vector(radiative_cell_flux, "radiative_heat_flux");
  }
  data_out.build_patches(*mapping, degree);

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

template class HeatTransfer<2>;
template class HeatTransfer<3>;

} // namespace fem
