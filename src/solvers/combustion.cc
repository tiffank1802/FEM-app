#include <fem/solvers/combustion.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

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
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/solver_gmres.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>
#include <deal.II/numerics/vector_tools_interpolate.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace fem {
namespace {

constexpr const char *gas_material = "gas";

std::string trim(std::string text) {
  const auto not_space = [](const unsigned char character) { return std::isspace(character) == 0; };
  text.erase(text.begin(), std::find_if(text.begin(), text.end(), not_space));
  text.erase(std::find_if(text.rbegin(), text.rend(), not_space).base(), text.end());
  return text;
}

std::string format_double(const double value) {
  std::ostringstream stream;
  stream.precision(17);
  stream << value;
  return stream.str();
}

double parse_double(const std::string &text, const std::string &what) {
  if (text.empty()) {
    throw std::invalid_argument(what + " is empty");
  }
  std::size_t consumed = 0;
  double value = 0.0;
  try {
    value = std::stod(text, &consumed);
  } catch (const std::exception &) {
    throw std::invalid_argument(what + " '" + text + "' is not a number");
  }
  if (consumed != text.size() || !std::isfinite(value)) {
    throw std::invalid_argument(what + " '" + text + "' is not a finite number");
  }
  return value;
}

unsigned int parse_positive_integer(const std::string &text, const std::string &what) {
  const double value = parse_double(text, what);
  if (value < 1.0 || value != std::floor(value) || value > 1.0e6) {
    throw std::invalid_argument(what + " '" + text + "' must be a positive integer");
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
/// an expression string, with the deal.II FunctionParser syntax: arithmetic,
/// `sin`/`cos`/`exp`/... , the position variables `x`, `y`, `z` and the
/// constant `pi`. Vector-valued expressions separate components with `;`.
template <int dim>
void initialize_expression(dealii::FunctionParser<dim> &function, const std::string &expression,
                           const std::string &what) {
  const std::map<std::string, double> constants{{"pi", dealii::numbers::PI}};
  try {
    function.initialize(coordinate_variables<dim>(), expression, constants);
  } catch (const std::exception &error) {
    throw std::invalid_argument(what + ": invalid expression '" + expression +
                                "': " + error.what());
  }
}

std::optional<std::string> parameter(const Study &study, const std::string &name) {
  const auto found = study.solver_parameters.find(name);
  if (found == study.solver_parameters.end()) {
    return std::nullopt;
  }
  return found->second;
}

std::string required_parameter(const Study &study, const std::string &name) {
  const auto found = study.solver_parameters.find(name);
  if (found == study.solver_parameters.end()) {
    throw std::invalid_argument("missing solver parameter '" + name + "'");
  }
  if (trim(found->second).empty()) {
    throw std::invalid_argument("solver parameter '" + name + "' is empty");
  }
  return found->second;
}

/// Thermal diffusivity in m^2/s from the `materials["gas"]` card.
///
/// The value is parsed by MaterialCard so the backend shares the unit
/// vocabulary of the material system: an explicit unit is converted to SI and
/// a bare number is the SI value. Without a `gas` card the documented default
/// is 1.
double parse_conductivity(const Study &study) {
  const auto entry = study.materials.find(gas_material);
  if (entry == study.materials.end()) {
    return CombustionParameters{}.conductivity;
  }

  double conductivity = CombustionParameters{}.conductivity;
  bool found = false;
  std::istringstream stream(entry->second);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      throw std::invalid_argument("material '" + std::string(gas_material) + "' entry '" + item +
                                  "' is not of the form key=value");
    }
    const std::string key = trim(item.substr(0, equals));
    const std::string value = trim(item.substr(equals + 1));
    if (key != "thermal_conductivity" && key != "k") {
      throw std::invalid_argument("material '" + std::string(gas_material) +
                                  "' has unknown property '" + key +
                                  "' (supported: thermal_conductivity, k)");
    }
    try {
      std::string with_unit = value;
      if (parse_quantity(value).unit.empty()) {
        with_unit += std::string(" ") + si_unit(QuantityKind::thermal_conductivity);
      }
      MaterialCard card(gas_material);
      card.set("thermal_conductivity", with_unit);
      conductivity = *card.get("thermal_conductivity");
    } catch (const std::exception &error) {
      throw std::invalid_argument("material '" + std::string(gas_material) + "' " + key + ": " +
                                  error.what());
    }
    found = true;
  }

  if (!found) {
    throw std::invalid_argument("material '" + std::string(gas_material) +
                                "' has no thermal_conductivity");
  }
  if (!(conductivity > 0.0)) {
    throw std::invalid_argument("material 'gas' needs a positive thermal conductivity, got " +
                                format_double(conductivity));
  }
  return conductivity;
}

/// Arrhenius rate factor A exp(-Ea/(R T)), 1/s.
///
/// Non-positive temperatures give zero: the exponential vanishes as T -> 0
/// and this keeps intermediate Picard iterates from dividing by zero or
/// overflowing.
double arrhenius_factor(const double temperature, const CombustionParameters &parameters) {
  if (!(temperature > 0.0)) {
    return 0.0;
  }
  const double exponent = parameters.activation_energy / (parameters.gas_constant * temperature);
  if (exponent >= 700.0) {
    return 0.0; // exp(-700) underflows to zero.
  }
  return parameters.pre_exponential * std::exp(-exponent);
}

/// Volumetric reaction rate omega = A exp(-Ea/(R T)) Y_f Y_o, 1/s.
double reaction_rate(const double temperature, const double fuel,
                     const CombustionParameters &parameters) {
  return arrhenius_factor(temperature, parameters) * std::max(fuel, 0.0) * parameters.oxidizer;
}

/// Vector of the prescribed Dirichlet values g (zero at free DoFs).
///
/// Indexed by DoF rather than through get_lines(), whose return type changed
/// between deal.II releases (indices before 9.6, ConstraintLine objects after).
dealii::Vector<double> dirichlet_values(const dealii::AffineConstraints<double> &constraints,
                                        const unsigned int size) {
  dealii::Vector<double> values(size);
  for (unsigned int i = 0; i < size; ++i) {
    if (constraints.is_constrained(i)) {
      values[i] = constraints.get_inhomogeneity(i);
    }
  }
  return values;
}

double maximum(const dealii::Vector<double> &values) {
  if (values.size() == 0) {
    return 0.0;
  }
  return *std::max_element(values.begin(), values.end());
}

/// Dirichlet boundary data resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Dirichlet temperature expressions.
  std::map<dealii::types::boundary_id, std::string> temperature;
  /// Dirichlet fuel mass fractions.
  std::map<dealii::types::boundary_id, double> fuel;
};

template <int dim>
BoundaryConditions parse_boundary_conditions(const Study &study, const MeshMeta &meta,
                                             const CombustionParameters &parameters) {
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
      throw std::runtime_error("unknown boundary name '" + name +
                               "' (known: " + (known.empty() ? "none" : known) + ")");
    }
    const dealii::types::boundary_id id = found->second;

    std::istringstream stream(value);
    std::string item;
    while (std::getline(stream, item, ';')) {
      item = trim(item);
      if (item.empty()) {
        continue;
      }
      if (item == "inlet") {
        conditions.temperature[id] = format_double(parameters.inlet_temperature);
        conditions.fuel[id] = parameters.inlet_fuel;
      } else if (item == "outlet" || item == "open") {
        // Natural outflow: nothing to constrain.
      } else if (item == "wall" || item == "fixed") {
        // Insulated wall: nothing to constrain either.
      } else if (item.starts_with("temperature=")) {
        const std::string expression = trim(item.substr(std::string("temperature=").size()));
        if (expression.empty()) {
          throw std::runtime_error("boundary '" + name + "' temperature is empty");
        }
        dealii::FunctionParser<dim> validation(1);
        initialize_expression<dim>(validation, expression, "boundary '" + name + "' temperature");
        conditions.temperature[id] = expression;
      } else if (item.starts_with("fuel=")) {
        const double fuel = parse_double(trim(item.substr(std::string("fuel=").size())),
                                         "boundary '" + name + "' fuel");
        if (fuel < 0.0 || fuel > 1.0) {
          throw std::runtime_error("boundary '" + name +
                                   "' fuel mass fraction must be in [0, 1], got " +
                                   format_double(fuel));
        }
        conditions.fuel[id] = fuel;
      } else {
        throw std::runtime_error(
            "boundary '" + name + "' has unsupported condition '" + item +
            "' (expected 'inlet', 'outlet', 'wall', 'temperature=<expression>' "
            "or 'fuel=<value>')");
      }
    }
  }
  return conditions;
}

} // namespace

template <int dim> const BackendInfo &Combustion<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-combustion";
    info.name = "deal.II Combustion";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    // The study couples advective transport and chemistry. It could equally
    // be filed under cfd; see the class documentation.
    info.supported_modules = {ModuleId::multiphysics};
    return info;
  }();
  return backend_info;
}

template <int dim> void Combustion<dim>::prepare(const Study &study) {
  prepared_ = false;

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

  CombustionParameters parameters;
  parameters.pre_exponential = parse_double(required_parameter(study, "A"), "solver parameter 'A'");
  if (!(parameters.pre_exponential > 0.0)) {
    throw std::invalid_argument("solver parameter 'A' must be positive, got " +
                                format_double(parameters.pre_exponential));
  }

  parameters.activation_energy =
      parse_double(required_parameter(study, "Ea"), "solver parameter 'Ea'");
  if (parameters.activation_energy < 0.0) {
    throw std::invalid_argument("solver parameter 'Ea' must be non-negative, got " +
                                format_double(parameters.activation_energy));
  }

  parameters.heat_release = parse_double(required_parameter(study, "Q"), "solver parameter 'Q'");
  if (!(parameters.heat_release > 0.0)) {
    throw std::invalid_argument("solver parameter 'Q' must be positive, got " +
                                format_double(parameters.heat_release));
  }

  if (const auto value = parameter(study, "R")) {
    parameters.gas_constant = parse_double(*value, "solver parameter 'R'");
    if (!(parameters.gas_constant > 0.0)) {
      throw std::invalid_argument("solver parameter 'R' must be positive, got " + *value);
    }
  }

  if (const auto value = parameter(study, "oxidizer")) {
    parameters.oxidizer = parse_double(*value, "solver parameter 'oxidizer'");
    if (!(parameters.oxidizer >= 0.0 && parameters.oxidizer <= 1.0)) {
      throw std::invalid_argument("solver parameter 'oxidizer' must be in [0, 1], got " + *value);
    }
  }

  parameters.conductivity = parse_conductivity(study);
  parameters.diffusivity = parameters.conductivity;
  if (const auto value = parameter(study, "diffusivity")) {
    parameters.diffusivity = parse_double(*value, "solver parameter 'diffusivity'");
    if (!(parameters.diffusivity >= 0.0)) {
      throw std::invalid_argument("solver parameter 'diffusivity' must be non-negative, got " +
                                  *value);
    }
  }

  if (const auto value = parameter(study, "velocity")) {
    parameters.velocity = *value;
    dealii::FunctionParser<dim> validation(dim);
    initialize_expression<dim>(validation, parameters.velocity, "solver parameter 'velocity'");
  }
  if (const auto value = parameter(study, "inlet_velocity")) {
    parameters.inlet_velocity = parse_double(*value, "solver parameter 'inlet_velocity'");
  }

  if (const auto value = parameter(study, "inlet_temperature")) {
    parameters.inlet_temperature = parse_double(*value, "solver parameter 'inlet_temperature'");
    if (!(parameters.inlet_temperature > 0.0)) {
      throw std::invalid_argument("solver parameter 'inlet_temperature' must be positive, got " +
                                  *value);
    }
  }
  if (const auto value = parameter(study, "inlet_fuel")) {
    parameters.inlet_fuel = parse_double(*value, "solver parameter 'inlet_fuel'");
    if (parameters.inlet_fuel < 0.0 || parameters.inlet_fuel > 1.0) {
      throw std::invalid_argument("solver parameter 'inlet_fuel' must be in [0, 1], got " + *value);
    }
  }

  if (const auto value = parameter(study, "initial_temperature")) {
    parameters.initial_temperature = *value;
  } else {
    parameters.initial_temperature = format_double(parameters.inlet_temperature);
  }
  {
    dealii::FunctionParser<dim> validation(1);
    initialize_expression<dim>(validation, parameters.initial_temperature,
                               "solver parameter 'initial_temperature'");
  }

  if (const auto value = parameter(study, "initial_fuel")) {
    parameters.initial_fuel = *value;
  } else {
    parameters.initial_fuel = "0";
  }
  {
    dealii::FunctionParser<dim> validation(1);
    initialize_expression<dim>(validation, parameters.initial_fuel,
                               "solver parameter 'initial_fuel'");
  }

  parameters.time_step =
      parse_double(required_parameter(study, "time_step"), "solver parameter 'time_step'");
  if (!(parameters.time_step > 0.0)) {
    throw std::invalid_argument("solver parameter 'time_step' must be positive, got " +
                                format_double(parameters.time_step));
  }
  parameters.end_time =
      parse_double(required_parameter(study, "end_time"), "solver parameter 'end_time'");
  if (!(parameters.end_time > 0.0)) {
    throw std::invalid_argument("solver parameter 'end_time' must be positive, got " +
                                format_double(parameters.end_time));
  }

  if (const auto value = parameter(study, "degree")) {
    parameters.degree = parse_positive_integer(*value, "solver parameter 'degree'");
  }
  if (const auto value = parameter(study, "chemistry_max_iterations")) {
    parameters.chemistry_max_iterations =
        parse_positive_integer(*value, "solver parameter 'chemistry_max_iterations'");
  }
  if (const auto value = parameter(study, "chemistry_tolerance")) {
    parameters.chemistry_tolerance = parse_double(*value, "solver parameter 'chemistry_tolerance'");
    if (!(parameters.chemistry_tolerance > 0.0 && parameters.chemistry_tolerance < 1.0)) {
      throw std::invalid_argument("solver parameter 'chemistry_tolerance' must be in (0, 1), got " +
                                  *value);
    }
  }
  if (const auto value = parameter(study, "chemistry_relaxation")) {
    parameters.chemistry_relaxation =
        parse_double(*value, "solver parameter 'chemistry_relaxation'");
    if (!(parameters.chemistry_relaxation > 0.0 && parameters.chemistry_relaxation <= 1.0)) {
      throw std::invalid_argument(
          "solver parameter 'chemistry_relaxation' must be in (0, 1], got " + *value);
    }
  }
  if (const auto value = parameter(study, "max_linear_iterations")) {
    parameters.max_linear_iterations =
        parse_positive_integer(*value, "solver parameter 'max_linear_iterations'");
  }
  if (const auto value = parameter(study, "linear_tolerance")) {
    parameters.linear_tolerance = parse_double(*value, "solver parameter 'linear_tolerance'");
    if (!(parameters.linear_tolerance > 0.0 && parameters.linear_tolerance < 1.0)) {
      throw std::invalid_argument("solver parameter 'linear_tolerance' must be in (0, 1), got " +
                                  *value);
    }
  }

  if (const auto value = parameter(study, "output")) {
    if (trim(*value).empty()) {
      throw std::invalid_argument("solver parameter 'output' is empty");
    }
    parameters.output = *value;
  } else {
    std::filesystem::path output_file(study.mesh_path);
    output_file.replace_extension(".vtu");
    parameters.output = output_file.string();
  }

  parameters_ = parameters;
  study_ = study;
  prepared_ = true;
  status_ = "prepared";
}

template <int dim> void Combustion<dim>::run() {
  if (!prepared_) {
    throw std::runtime_error("Combustion::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  output_path_ = parameters_.output;
  time_history_.clear();
  temperature_history_.clear();
  fuel_history_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void Combustion<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string Combustion<dim>::status() const { return status_; }

template <int dim> void Combustion<dim>::solve() {
  const CombustionParameters &parameters = parameters_;

  // ---- Mesh and element family ------------------------------------------
  dealii::Triangulation<dim> triangulation;
  MeshReader<dim> reader(triangulation);
  const MeshMeta meta = reader.read(study_.mesh_path);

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

  const BoundaryConditions boundary = parse_boundary_conditions<dim>(study_, meta, parameters);

  std::unique_ptr<dealii::FiniteElement<dim>> fe;
  std::unique_ptr<dealii::Quadrature<dim>> quadrature;
  std::unique_ptr<dealii::Mapping<dim>> mapping;
  if (simplex) {
    fe = std::make_unique<dealii::FE_SimplexP<dim>>(parameters.degree);
    quadrature = std::make_unique<dealii::QGaussSimplex<dim>>(parameters.degree + 1);
    mapping = std::make_unique<dealii::MappingFE<dim>>(dealii::FE_SimplexP<dim>(1));
  } else {
    fe = std::make_unique<dealii::FE_Q<dim>>(parameters.degree);
    quadrature = std::make_unique<dealii::QGauss<dim>>(parameters.degree + 1);
    mapping = std::make_unique<dealii::MappingQ<dim>>(1);
  }

  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(*fe);
  const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

  // ---- Velocity, initial state and Dirichlet data ----------------------
  dealii::FunctionParser<dim> velocity_function(dim);
  {
    std::string expression = parameters.velocity;
    if (expression.empty()) {
      expression = format_double(parameters.inlet_velocity);
      for (unsigned int d = 1; d < dim; ++d) {
        expression += ";0";
      }
    }
    initialize_expression<dim>(velocity_function, expression, "velocity");
  }

  dealii::FunctionParser<dim> initial_temperature(1);
  initialize_expression<dim>(initial_temperature, parameters.initial_temperature,
                             "solver parameter 'initial_temperature'");
  dealii::FunctionParser<dim> initial_fuel(1);
  initialize_expression<dim>(initial_fuel, parameters.initial_fuel,
                             "solver parameter 'initial_fuel'");

  dealii::Vector<double> temperature(dof_handler.n_dofs());
  dealii::Vector<double> fuel(dof_handler.n_dofs());
  dealii::VectorTools::interpolate(*mapping, dof_handler, initial_temperature, temperature);
  dealii::VectorTools::interpolate(*mapping, dof_handler, initial_fuel, fuel);

  dealii::AffineConstraints<double> temperature_constraints;
  dealii::AffineConstraints<double> fuel_constraints;
  for (const auto &[id, expression] : boundary.temperature) {
    dealii::FunctionParser<dim> prescribed(1);
    initialize_expression<dim>(prescribed, expression, "boundary temperature");
    dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, prescribed,
                                                     temperature_constraints);
  }
  for (const auto &[id, value] : boundary.fuel) {
    const dealii::Functions::ConstantFunction<dim> prescribed(value);
    dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, prescribed,
                                                     fuel_constraints);
  }
  temperature_constraints.close();
  fuel_constraints.close();
  // The boundary data wins over the initial condition on constrained DoFs.
  temperature_constraints.distribute(temperature);
  fuel_constraints.distribute(fuel);

  // ---- Spatial operators: mass, advection-diffusion with SUPG -----------
  dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp);
  dealii::SparsityPattern sparsity;
  sparsity.copy_from(dsp);

  dealii::SparseMatrix<double> mass_matrix(sparsity);
  dealii::SparseMatrix<double> energy_matrix(sparsity);
  dealii::SparseMatrix<double> fuel_matrix(sparsity);

  dealii::FEValues<dim> fe_values(*mapping, *fe, *quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_quadrature_points | dealii::update_JxW_values);
  const unsigned int n_q_points = fe_values.n_quadrature_points;

  dealii::FullMatrix<double> cell_mass(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> cell_energy(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> cell_fuel(dofs_per_cell, dofs_per_cell);
  std::vector<double> shape_values(dofs_per_cell);
  std::vector<dealii::Tensor<1, dim>> shape_gradients(dofs_per_cell);
  std::vector<double> advection(dofs_per_cell);
  std::vector<dealii::Vector<double>> velocity_values(n_q_points, dealii::Vector<double>(dim));

  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("combustion solve cancelled");
    }
    fe_values.reinit(cell);
    velocity_function.vector_value_list(fe_values.get_quadrature_points(), velocity_values);
    cell_mass = 0.0;
    cell_energy = 0.0;
    cell_fuel = 0.0;
    const double h = cell->diameter();
    for (unsigned int q = 0; q < n_q_points; ++q) {
      dealii::Tensor<1, dim> velocity;
      for (unsigned int d = 0; d < dim; ++d) {
        velocity[d] = velocity_values[q][d];
      }
      const double speed = velocity.norm();

      // SUPG parameter of the CHT prototype, per transported field.
      double tau_temperature = 0.0;
      double tau_fuel = 0.0;
      if (speed > 0.0) {
        const auto tau = [&](const double diffusivity) {
          const double inv_tau_square =
              std::pow(2.0 * speed / h, 2) + std::pow(4.0 * diffusivity / (h * h), 2);
          return 1.0 / std::sqrt(inv_tau_square);
        };
        tau_temperature = tau(parameters.conductivity);
        tau_fuel = tau(parameters.diffusivity);
      }

      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        shape_values[i] = fe_values.shape_value(i, q);
        shape_gradients[i] = fe_values.shape_grad(i, q);
        advection[i] = velocity * shape_gradients[i];
      }
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          const double weight = fe_values.JxW(q);
          cell_mass(i, j) += shape_values[i] * shape_values[j] * weight;
          cell_energy(i, j) +=
              (parameters.conductivity * (shape_gradients[i] * shape_gradients[j]) +
               advection[j] * shape_values[i] + tau_temperature * advection[i] * advection[j]) *
              weight;
          cell_fuel(i, j) +=
              (parameters.diffusivity * (shape_gradients[i] * shape_gradients[j]) +
               advection[j] * shape_values[i] + tau_fuel * advection[i] * advection[j]) *
              weight;
        }
      }
    }
    cell->get_dof_indices(local_dof_indices);
    for (unsigned int i = 0; i < dofs_per_cell; ++i) {
      for (unsigned int j = 0; j < dofs_per_cell; ++j) {
        mass_matrix.add(local_dof_indices[i], local_dof_indices[j], cell_mass(i, j));
        energy_matrix.add(local_dof_indices[i], local_dof_indices[j], cell_energy(i, j));
        fuel_matrix.add(local_dof_indices[i], local_dof_indices[j], cell_fuel(i, j));
      }
    }
  }

  // ---- Time grid --------------------------------------------------------
  // An integer number of equal steps ending exactly at end_time.
  const auto n_steps =
      static_cast<unsigned int>(std::ceil(parameters.end_time / parameters.time_step - 1e-12));
  const double dt = parameters.end_time / n_steps;

  // Implicit operators M/dt + K and their Dirichlet-condensed versions.
  dealii::SparseMatrix<double> temperature_operator(sparsity);
  dealii::SparseMatrix<double> fuel_operator(sparsity);
  temperature_operator.add(1.0 / dt, mass_matrix);
  temperature_operator.add(1.0, energy_matrix);
  fuel_operator.add(1.0 / dt, mass_matrix);
  fuel_operator.add(1.0, fuel_matrix);

  // A * g for the Dirichlet vector g: the rhs correction of the eliminated
  // rows, b_u -= (A g)_u.
  dealii::Vector<double> temperature_correction(dof_handler.n_dofs());
  dealii::Vector<double> fuel_correction(dof_handler.n_dofs());
  temperature_operator.vmult(temperature_correction,
                             dirichlet_values(temperature_constraints, dof_handler.n_dofs()));
  fuel_operator.vmult(fuel_correction, dirichlet_values(fuel_constraints, dof_handler.n_dofs()));

  // SparseMatrix copies must go through copy_from() on a matrix that already
  // shares the sparsity pattern: the copy constructor only accepts an empty
  // source and copy_from() only copies values.
  dealii::SparseMatrix<double> temperature_system(sparsity);
  temperature_system.copy_from(temperature_operator);
  dealii::SparseMatrix<double> fuel_system(sparsity);
  fuel_system.copy_from(fuel_operator);
  // condense() segfaults on an empty constraint set in deal.II 9.7, and there
  // is nothing to eliminate without Dirichlet data anyway.
  if (!boundary.temperature.empty()) {
    temperature_constraints.condense(temperature_system);
  }
  if (!boundary.fuel.empty()) {
    fuel_constraints.condense(fuel_system);
  }

  dealii::PreconditionSSOR<dealii::SparseMatrix<double>> temperature_preconditioner;
  temperature_preconditioner.initialize(temperature_system, 1.2);
  dealii::PreconditionSSOR<dealii::SparseMatrix<double>> fuel_preconditioner;
  fuel_preconditioner.initialize(fuel_system, 1.2);

  const auto solve_linear =
      [&](const dealii::SparseMatrix<double> &matrix,
          const dealii::PreconditionSSOR<dealii::SparseMatrix<double>> &preconditioner,
          dealii::Vector<double> &solution, const dealii::Vector<double> &rhs) {
        const double rhs_norm = rhs.l2_norm();
        dealii::SolverControl solver_control(parameters.max_linear_iterations,
                                             parameters.linear_tolerance *
                                                 (rhs_norm > 0.0 ? rhs_norm : 1.0));
        dealii::SolverGMRES<dealii::Vector<double>> solver(solver_control);
        solution = 0.0;
        solver.solve(matrix, solution, rhs, preconditioner);
      };

  // ---- Time stepping: backward Euler + Picard chemistry ----------------
  dealii::Vector<double> old_temperature(temperature);
  dealii::Vector<double> old_fuel(fuel);
  dealii::Vector<double> iterate_temperature(temperature);
  dealii::Vector<double> iterate_fuel(fuel);
  dealii::Vector<double> new_temperature(dof_handler.n_dofs());
  dealii::Vector<double> new_fuel(dof_handler.n_dofs());
  dealii::Vector<double> temperature_rhs(dof_handler.n_dofs());
  dealii::Vector<double> fuel_rhs(dof_handler.n_dofs());
  std::vector<double> temperature_values(n_q_points);
  std::vector<double> fuel_values(n_q_points);
  dealii::Vector<double> cell_rhs_temperature(dofs_per_cell);
  dealii::Vector<double> cell_rhs_fuel(dofs_per_cell);

  for (unsigned int step = 0; step < n_steps; ++step) {
    if (cancelled_.load()) {
      throw std::runtime_error("combustion solve cancelled");
    }
    iterate_temperature = old_temperature;
    iterate_fuel = old_fuel;

    bool converged = false;
    for (unsigned int iteration = 0; iteration < parameters.chemistry_max_iterations; ++iteration) {
      // Backward-Euler mass terms of the previous time step.
      mass_matrix.vmult(temperature_rhs, old_temperature);
      temperature_rhs *= 1.0 / dt;
      mass_matrix.vmult(fuel_rhs, old_fuel);
      fuel_rhs *= 1.0 / dt;

      // Reaction source at the current iterate.
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        fe_values.reinit(cell);
        fe_values.get_function_values(iterate_temperature, temperature_values);
        fe_values.get_function_values(iterate_fuel, fuel_values);
        cell_rhs_temperature = 0.0;
        cell_rhs_fuel = 0.0;
        for (unsigned int q = 0; q < n_q_points; ++q) {
          const double omega = reaction_rate(temperature_values[q], fuel_values[q], parameters);
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            const double weight = fe_values.shape_value(i, q) * fe_values.JxW(q);
            cell_rhs_temperature(i) += parameters.heat_release * omega * weight;
            cell_rhs_fuel(i) -= omega * weight;
          }
        }
        cell->get_dof_indices(local_dof_indices);
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          temperature_rhs[local_dof_indices[i]] += cell_rhs_temperature(i);
          fuel_rhs[local_dof_indices[i]] += cell_rhs_fuel(i);
        }
      }

      // Eliminate the Dirichlet rows: b_u -= (A g)_u and b_c = 0; the
      // solution at the constrained DoFs is restored by distribute().
      temperature_rhs -= temperature_correction;
      fuel_rhs -= fuel_correction;
      temperature_constraints.set_zero(temperature_rhs);
      fuel_constraints.set_zero(fuel_rhs);

      solve_linear(temperature_system, temperature_preconditioner, new_temperature,
                   temperature_rhs);
      solve_linear(fuel_system, fuel_preconditioner, new_fuel, fuel_rhs);
      temperature_constraints.distribute(new_temperature);
      fuel_constraints.distribute(new_fuel);

      // Difference to the previous iterate, then the (relaxed) update.
      new_temperature -= iterate_temperature;
      new_fuel -= iterate_fuel;
      const double temperature_change = new_temperature.l2_norm();
      const double fuel_change = new_fuel.l2_norm();
      iterate_temperature.add(parameters.chemistry_relaxation, new_temperature);
      iterate_fuel.add(parameters.chemistry_relaxation, new_fuel);

      const double temperature_scale = std::max(iterate_temperature.l2_norm(), 1.0);
      const double fuel_scale = std::max(iterate_fuel.l2_norm(), 1.0);
      if (temperature_change <= parameters.chemistry_tolerance * temperature_scale &&
          fuel_change <= parameters.chemistry_tolerance * fuel_scale) {
        converged = true;
        break;
      }
    }
    if (!converged) {
      throw std::runtime_error("combustion chemistry (Picard) did not converge in " +
                               std::to_string(parameters.chemistry_max_iterations) +
                               " iterations at t = " + format_double((step + 1) * dt) + " s");
    }

    old_temperature = iterate_temperature;
    old_fuel = iterate_fuel;
    time_history_.push_back((step + 1) * dt);
    temperature_history_.push_back(maximum(old_temperature));
    fuel_history_.push_back(maximum(old_fuel));
  }
  temperature = old_temperature;
  fuel = old_fuel;

  // ---- Output: temperature, fuel and nodal reaction rate ----------------
  dealii::Vector<double> reaction_rates(dof_handler.n_dofs());
  for (unsigned int i = 0; i < dof_handler.n_dofs(); ++i) {
    reaction_rates[i] = reaction_rate(temperature[i], fuel[i], parameters);
  }

  // Plain text keeps the VTU readable and diffable by the verification
  // harness.
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, temperature, std::vector<std::string>{"temperature"});
  data_out.add_data_vector(dof_handler, fuel, std::vector<std::string>{"fuel"});
  data_out.add_data_vector(dof_handler, reaction_rates, std::vector<std::string>{"reaction_rate"});
  data_out.build_patches(*mapping, parameters.degree);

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

template class Combustion<2>;
template class Combustion<3>;

} // namespace fem
