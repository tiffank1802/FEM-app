#include <fem/solvers/parallel_combustion.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function_lib.h>
#include <deal.II/base/function_parser.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/distributed/fully_distributed_tria.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/reference_cell.h>
#include <deal.II/grid/tria_description.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/la_parallel_vector.h>
#include <deal.II/lac/petsc_precondition.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/solver_gmres.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {
namespace {

// The study parsing below mirrors the serial Combustion backend so that both
// accept exactly the same study vocabulary. Keep the two in sync.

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

/// Initializes @p function from an expression string, with the deal.II
/// FunctionParser syntax and the position variables of the mesh.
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

/// Thermal diffusivity in m^2/s from the `materials["gas"]` card, like the
/// serial backend: an explicit unit is converted to SI, a bare number is the
/// SI value, and a missing card defaults to 1.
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

/// Dirichlet boundary data resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Dirichlet temperature expressions.
  std::map<dealii::types::boundary_id, std::string> temperature;
  /// Dirichlet fuel mass fractions.
  std::map<dealii::types::boundary_id, double> fuel;
};

/// Parses the boundary condition vocabulary of the serial backend against the
/// boundary names known on the distributed mesh.
template <int dim>
BoundaryConditions
parse_boundary_conditions(const Study &study,
                          const std::map<std::string, dealii::types::boundary_id> &id_by_name,
                          const CombustionParameters &parameters) {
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

/// Broadcasts every field of @p study from rank 0.
Study broadcast_study(const Study &study, const MPI_Comm comm) {
  Study result;
  result.module = static_cast<ModuleId>(
      dealii::Utilities::MPI::broadcast(comm, static_cast<int>(study.module), 0));
  result.mesh_path = dealii::Utilities::MPI::broadcast(comm, study.mesh_path, 0);
  result.materials = dealii::Utilities::MPI::broadcast(comm, study.materials, 0);
  result.boundary_conditions =
      dealii::Utilities::MPI::broadcast(comm, study.boundary_conditions, 0);
  result.solver_parameters = dealii::Utilities::MPI::broadcast(comm, study.solver_parameters, 0);
  return result;
}

/// Distributed field vector: the locally owned DoFs plus the ghost layer
/// needed to evaluate shape functions of neighbouring cells.
using FieldVector = dealii::LinearAlgebra::distributed::Vector<double>;

/// Values of the prescribed Dirichlet data g at the locally owned DoFs
/// (zero elsewhere), as a distributed PETSc vector. Every constrained DoF is
/// owned by exactly one rank, so the assembled vector is globally correct.
dealii::PETScWrappers::MPI::Vector
dirichlet_values(const dealii::AffineConstraints<double> &constraints,
                 const dealii::IndexSet &locally_owned, const MPI_Comm comm) {
  dealii::PETScWrappers::MPI::Vector values(locally_owned, comm);
  values = 0.0;
  for (const auto index : locally_owned) {
    if (constraints.is_constrained(index)) {
      values[index] = constraints.get_inhomogeneity(index);
    }
  }
  values.compress(dealii::VectorOperation::insert);
  return values;
}

/// Copies the locally owned entries of @p from into the PETSc vector @p to.
void copy_to_petsc(const FieldVector &from, dealii::PETScWrappers::MPI::Vector &to) {
  Assert(from.locally_owned_elements() == to.locally_owned_elements(), dealii::ExcInternalError());
  for (const auto index : from.locally_owned_elements()) {
    to[index] = from[index];
  }
  to.compress(dealii::VectorOperation::insert);
}

/// Copies the locally owned entries of the PETSc vector @p from into @p to.
void copy_from_petsc(const dealii::PETScWrappers::MPI::Vector &from, FieldVector &to) {
  Assert(from.locally_owned_elements() == to.locally_owned_elements(), dealii::ExcInternalError());
  for (const auto index : to.locally_owned_elements()) {
    to[index] = from[index];
  }
}

/// Global maximum of a distributed field vector (MPI reduction).
double maximum(const FieldVector &values, const MPI_Comm comm) {
  double local = -std::numeric_limits<double>::max();
  for (const auto index : values.locally_owned_elements()) {
    local = std::max(local, values[index]);
  }
  return dealii::Utilities::MPI::max(local, comm);
}

} // namespace

template <int dim>
ParallelCombustion<dim>::ParallelCombustion(MPI_Comm communicator) : communicator_(communicator) {}

template <int dim> const BackendInfo &ParallelCombustion<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-parallel-combustion";
    info.name = "deal.II MPI Combustion";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    // The study couples advective transport and chemistry; see combustion.h.
    info.supported_modules = {ModuleId::multiphysics};
    return info;
  }();
  return backend_info;
}

template <int dim> void ParallelCombustion<dim>::prepare(const Study &study) {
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

template <int dim> void ParallelCombustion<dim>::run() {
  if (!prepared_) {
    throw std::runtime_error("ParallelCombustion::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  output_path_ = parameters_.output;
  time_history_.clear();
  temperature_history_.clear();
  fuel_history_.clear();
  temperature_l2_norm_ = 0.0;
  fuel_l2_norm_ = 0.0;
  reaction_rate_integral_ = 0.0;
  linear_iterations_ = 0;
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void ParallelCombustion<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ParallelCombustion<dim>::status() const { return status_; }

template <int dim> void ParallelCombustion<dim>::solve() {
  const MPI_Comm comm = communicator_;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);
  const CombustionParameters &parameters = parameters_;

  // All ranks work on the same study; broadcasting makes rank 0 authoritative
  // even when only the root process was given a complete study.
  const Study study = broadcast_study(study_, comm);

  // Read the MSH file once, on rank 0, partition it with METIS and hand every
  // rank only its share of the coarse grid. fullydistributed (not p4est) is
  // required because the fixtures are simplex meshes.
  dealii::parallel::fullydistributed::Triangulation<dim> triangulation(comm);
  const dealii::TriangulationDescription::Description<dim, dim> description =
      dealii::TriangulationDescription::Utilities::create_description_from_triangulation_in_groups<
          dim, dim>(
          [&study](dealii::Triangulation<dim> &serial) {
            MeshReader<dim> reader(serial);
            reader.read(study.mesh_path);
          },
          [](dealii::Triangulation<dim> &serial, const MPI_Comm group_comm,
             const unsigned int /*group_size*/) {
            dealii::GridTools::partition_triangulation(
                dealii::Utilities::MPI::n_mpi_processes(group_comm), serial);
          },
          comm, static_cast<int>(n_ranks));
  triangulation.create_triangulation(description);

  // fullydistributed::Triangulation stores owned *and* ghost cells, and its
  // iterator range covers both: every loop below must keep only owned cells.
  const dealii::types::subdomain_id my_subdomain = triangulation.locally_owned_subdomain();

  // The element family is chosen from the mesh, but the mesh has to be
  // uniform: FE_SimplexP and FE_Q cannot be mixed.
  unsigned int local_simplex = 0;
  unsigned int local_hypercube = 0;
  unsigned int local_other = 0;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    if (cell->subdomain_id() != my_subdomain) {
      continue;
    }
    const dealii::ReferenceCell reference_cell = cell->reference_cell();
    if (reference_cell.is_simplex()) {
      local_simplex = 1;
    } else if (reference_cell.is_hyper_cube()) {
      local_hypercube = 1;
    } else {
      local_other = 1;
    }
  }
  const unsigned int any_other = dealii::Utilities::MPI::max(local_other, comm);
  const unsigned int any_simplex = dealii::Utilities::MPI::max(local_simplex, comm);
  const unsigned int any_hypercube = dealii::Utilities::MPI::max(local_hypercube, comm);
  if (any_other != 0) {
    throw std::runtime_error("unsupported cell type in mesh '" + study.mesh_path +
                             "': only simplex and hypercube cells are supported");
  }
  if (any_simplex != 0 && any_hypercube != 0) {
    throw std::runtime_error("mixed simplex/hypercube mesh '" + study.mesh_path +
                             "' is not supported; use a mesh with a single cell shape");
  }
  if (any_simplex == 0 && any_hypercube == 0) {
    throw std::runtime_error("mesh '" + study.mesh_path + "' has no active cells");
  }
  const bool simplex = any_simplex != 0;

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

  // deal.II 9.7: DoFHandler detects the distributed triangulation itself
  // (parallel::distributed::DoFHandler was removed).
  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(*fe);

  const dealii::IndexSet locally_owned_dofs = dof_handler.locally_owned_dofs();
  const dealii::IndexSet locally_relevant_dofs =
      dealii::DoFTools::extract_locally_relevant_dofs(dof_handler);
  const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

  // MeshReader names boundaries "boundary_<id>"; reproduce that vocabulary
  // from the globally known boundary ids of the distributed mesh.
  std::vector<unsigned int> local_boundary_ids;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->subdomain_id() != my_subdomain) {
      continue;
    }
    for (const unsigned int face : cell->face_indices()) {
      if (cell->face(face)->at_boundary()) {
        local_boundary_ids.push_back(static_cast<unsigned int>(cell->face(face)->boundary_id()));
      }
    }
  }
  std::sort(local_boundary_ids.begin(), local_boundary_ids.end());
  local_boundary_ids.erase(std::unique(local_boundary_ids.begin(), local_boundary_ids.end()),
                           local_boundary_ids.end());

  std::set<unsigned int> boundary_ids;
  for (const auto &ids : dealii::Utilities::MPI::all_gather(comm, local_boundary_ids)) {
    boundary_ids.insert(ids.begin(), ids.end());
  }
  std::map<std::string, dealii::types::boundary_id> id_by_name;
  for (const unsigned int id : boundary_ids) {
    id_by_name["boundary_" + std::to_string(id)] = static_cast<dealii::types::boundary_id>(id);
  }

  const BoundaryConditions boundary = parse_boundary_conditions<dim>(study, id_by_name, parameters);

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

  // The initial state is interpolated at the support points of the locally
  // owned DoFs; the ghost layer is synchronized afterwards.
  FieldVector temperature(locally_owned_dofs, locally_relevant_dofs, comm);
  FieldVector fuel(locally_owned_dofs, locally_relevant_dofs, comm);
  temperature = 0.0;
  fuel = 0.0;
  {
    const std::map<dealii::types::global_dof_index, dealii::Point<dim>> support_points =
        dealii::DoFTools::map_dofs_to_support_points(*mapping, dof_handler);
    for (const auto &[index, point] : support_points) {
      if (!locally_owned_dofs.is_element(index)) {
        continue;
      }
      temperature[index] = initial_temperature.value(point);
      fuel[index] = initial_fuel.value(point);
    }
  }

  dealii::AffineConstraints<double> temperature_constraints;
  dealii::AffineConstraints<double> fuel_constraints;
  temperature_constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
  fuel_constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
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
  temperature.update_ghost_values();
  fuel.update_ghost_values();

  // ---- Spatial operators: mass, advection-diffusion with SUPG -----------
  // Full pattern including the Dirichlet rows: the uncondensed operators and
  // the mass matrix are assembled there, and the condensed systems only use a
  // subset of it.
  dealii::AffineConstraints<double> no_constraints;
  no_constraints.close();
  dealii::DynamicSparsityPattern dsp(locally_relevant_dofs);
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, no_constraints,
                                          /*keep_constrained_dofs=*/true);
  dealii::SparsityTools::distribute_sparsity_pattern(dsp, locally_owned_dofs, comm,
                                                     locally_relevant_dofs);

  dealii::PETScWrappers::MPI::SparseMatrix mass_matrix;
  dealii::PETScWrappers::MPI::SparseMatrix energy_matrix;
  dealii::PETScWrappers::MPI::SparseMatrix fuel_matrix;
  mass_matrix.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);
  energy_matrix.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);
  fuel_matrix.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);

  // ---- Time grid --------------------------------------------------------
  // An integer number of equal steps ending exactly at end_time.
  const auto n_steps =
      static_cast<unsigned int>(std::ceil(parameters.end_time / parameters.time_step - 1e-12));
  const double dt = parameters.end_time / n_steps;

  // Condensed implicit operators M/dt + K: Dirichlet rows are eliminated
  // during assembly, so no condense() pass is needed (PETSc matrices have no
  // AffineConstraints::condense overload).
  dealii::PETScWrappers::MPI::SparseMatrix temperature_system;
  dealii::PETScWrappers::MPI::SparseMatrix fuel_system;
  temperature_system.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);
  fuel_system.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);

  dealii::FEValues<dim> fe_values(*mapping, *fe, *quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_quadrature_points | dealii::update_JxW_values);
  const unsigned int n_q_points = fe_values.n_quadrature_points;

  dealii::FullMatrix<double> cell_mass(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> cell_energy(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> cell_fuel(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> cell_operator(dofs_per_cell, dofs_per_cell);
  std::vector<double> shape_values(dofs_per_cell);
  std::vector<dealii::Tensor<1, dim>> shape_gradients(dofs_per_cell);
  std::vector<double> advection(dofs_per_cell);
  std::vector<dealii::Vector<double>> velocity_values(n_q_points, dealii::Vector<double>(dim));

  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->subdomain_id() != my_subdomain) {
      continue;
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
    mass_matrix.add(local_dof_indices, local_dof_indices, cell_mass);
    energy_matrix.add(local_dof_indices, local_dof_indices, cell_energy);
    fuel_matrix.add(local_dof_indices, local_dof_indices, cell_fuel);

    // Condensed M/dt + K, with the Dirichlet rows replaced by the identity.
    for (unsigned int i = 0; i < dofs_per_cell; ++i) {
      for (unsigned int j = 0; j < dofs_per_cell; ++j) {
        cell_operator(i, j) = cell_mass(i, j) / dt + cell_energy(i, j);
      }
    }
    temperature_constraints.distribute_local_to_global(cell_operator, local_dof_indices,
                                                       temperature_system);
    for (unsigned int i = 0; i < dofs_per_cell; ++i) {
      for (unsigned int j = 0; j < dofs_per_cell; ++j) {
        cell_operator(i, j) = cell_mass(i, j) / dt + cell_fuel(i, j);
      }
    }
    fuel_constraints.distribute_local_to_global(cell_operator, local_dof_indices, fuel_system);
  }
  mass_matrix.compress(dealii::VectorOperation::add);
  energy_matrix.compress(dealii::VectorOperation::add);
  fuel_matrix.compress(dealii::VectorOperation::add);
  temperature_system.compress(dealii::VectorOperation::add);
  fuel_system.compress(dealii::VectorOperation::add);

  // Uncondensed operators, only used for the Dirichlet correction A * g.
  dealii::PETScWrappers::MPI::SparseMatrix temperature_operator;
  dealii::PETScWrappers::MPI::SparseMatrix fuel_operator;
  temperature_operator.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);
  fuel_operator.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);
  temperature_operator.add(1.0 / dt, mass_matrix);
  temperature_operator.add(1.0, energy_matrix);
  fuel_operator.add(1.0 / dt, mass_matrix);
  fuel_operator.add(1.0, fuel_matrix);

  // A * g for the Dirichlet vector g: the rhs correction of the eliminated
  // rows, b_u -= (A g)_u.
  dealii::PETScWrappers::MPI::Vector temperature_correction(locally_owned_dofs, comm);
  dealii::PETScWrappers::MPI::Vector fuel_correction(locally_owned_dofs, comm);
  temperature_operator.vmult(temperature_correction,
                             dirichlet_values(temperature_constraints, locally_owned_dofs, comm));
  fuel_operator.vmult(fuel_correction,
                      dirichlet_values(fuel_constraints, locally_owned_dofs, comm));

  FieldVector temperature_correction_field(locally_owned_dofs, comm);
  FieldVector fuel_correction_field(locally_owned_dofs, comm);
  copy_from_petsc(temperature_correction, temperature_correction_field);
  copy_from_petsc(fuel_correction, fuel_correction_field);

  // Preconditioners of the condensed systems. M/dt + K is dominated by the
  // mass term for the small time steps of the prototype, so AMG works well;
  // GMRES handles the advection-induced nonsymmetry.
#ifdef DEAL_II_PETSC_WITH_HYPRE
  using Preconditioner = dealii::PETScWrappers::PreconditionBoomerAMG;
#else
  using Preconditioner = dealii::PETScWrappers::PreconditionILU;
#endif
  Preconditioner temperature_preconditioner;
  temperature_preconditioner.initialize(temperature_system);
  Preconditioner fuel_preconditioner;
  fuel_preconditioner.initialize(fuel_system);

  const auto solve_linear = [&](const dealii::PETScWrappers::MPI::SparseMatrix &matrix,
                                const Preconditioner &preconditioner,
                                dealii::PETScWrappers::MPI::Vector &solution,
                                const dealii::PETScWrappers::MPI::Vector &rhs) {
    const double rhs_norm = rhs.l2_norm();
    dealii::SolverControl solver_control(parameters.max_linear_iterations,
                                         parameters.linear_tolerance *
                                             (rhs_norm > 0.0 ? rhs_norm : 1.0));
    dealii::SolverGMRES<dealii::PETScWrappers::MPI::Vector> solver(solver_control);
    solution = 0.0;
    solver.solve(matrix, solution, rhs, preconditioner);
    linear_iterations_ = std::max(linear_iterations_, solver_control.last_step());
  };

  const auto throw_if_cancelled = [&] {
    if (dealii::Utilities::MPI::max(cancelled_.load() ? 1u : 0u, comm) != 0) {
      throw std::runtime_error("combustion solve cancelled");
    }
  };
  throw_if_cancelled();

  // ---- Time stepping: backward Euler + Picard chemistry ----------------
  FieldVector old_temperature(temperature);
  FieldVector old_fuel(fuel);
  FieldVector iterate_temperature(temperature);
  FieldVector iterate_fuel(fuel);
  FieldVector new_temperature(locally_owned_dofs, comm);
  FieldVector new_fuel(locally_owned_dofs, comm);
  FieldVector delta_temperature(locally_owned_dofs, comm);
  FieldVector delta_fuel(locally_owned_dofs, comm);
  FieldVector rhs_temperature(locally_owned_dofs, comm);
  FieldVector rhs_fuel(locally_owned_dofs, comm);
  FieldVector reaction_temperature(locally_owned_dofs, locally_relevant_dofs, comm);
  FieldVector reaction_fuel(locally_owned_dofs, locally_relevant_dofs, comm);

  dealii::PETScWrappers::MPI::Vector old_temperature_petsc(locally_owned_dofs, comm);
  dealii::PETScWrappers::MPI::Vector old_fuel_petsc(locally_owned_dofs, comm);
  dealii::PETScWrappers::MPI::Vector rhs_temperature_petsc(locally_owned_dofs, comm);
  dealii::PETScWrappers::MPI::Vector rhs_fuel_petsc(locally_owned_dofs, comm);
  dealii::PETScWrappers::MPI::Vector solution_temperature_petsc(locally_owned_dofs, comm);
  dealii::PETScWrappers::MPI::Vector solution_fuel_petsc(locally_owned_dofs, comm);

  std::vector<double> temperature_values(n_q_points);
  std::vector<double> fuel_values(n_q_points);
  dealii::Vector<double> cell_rhs_temperature(dofs_per_cell);
  dealii::Vector<double> cell_rhs_fuel(dofs_per_cell);

  for (unsigned int step = 0; step < n_steps; ++step) {
    throw_if_cancelled();
    iterate_temperature = old_temperature;
    iterate_fuel = old_fuel;
    iterate_temperature.update_ghost_values();
    iterate_fuel.update_ghost_values();

    bool converged = false;
    for (unsigned int iteration = 0; iteration < parameters.chemistry_max_iterations; ++iteration) {
      // Backward-Euler mass terms of the previous time step.
      copy_to_petsc(old_temperature, old_temperature_petsc);
      mass_matrix.vmult(rhs_temperature_petsc, old_temperature_petsc);
      rhs_temperature_petsc *= 1.0 / dt;
      copy_to_petsc(old_fuel, old_fuel_petsc);
      mass_matrix.vmult(rhs_fuel_petsc, old_fuel_petsc);
      rhs_fuel_petsc *= 1.0 / dt;

      // Reaction source at the current iterate, assembled on the owned cells
      // and summed at the partition interfaces by compress().
      reaction_temperature = 0.0;
      reaction_fuel = 0.0;
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        if (cell->subdomain_id() != my_subdomain) {
          continue;
        }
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
          reaction_temperature[local_dof_indices[i]] += cell_rhs_temperature(i);
          reaction_fuel[local_dof_indices[i]] += cell_rhs_fuel(i);
        }
      }
      reaction_temperature.compress(dealii::VectorOperation::add);
      reaction_fuel.compress(dealii::VectorOperation::add);

      for (const auto index : locally_owned_dofs) {
        rhs_temperature[index] = rhs_temperature_petsc[index];
        rhs_fuel[index] = rhs_fuel_petsc[index];
      }
      rhs_temperature += reaction_temperature;
      rhs_fuel += reaction_fuel;

      // Eliminate the Dirichlet rows: b_u -= (A g)_u and b_c = 0; the
      // solution at the constrained DoFs is restored by distribute().
      rhs_temperature -= temperature_correction_field;
      rhs_fuel -= fuel_correction_field;
      temperature_constraints.set_zero(rhs_temperature);
      fuel_constraints.set_zero(rhs_fuel);

      copy_to_petsc(rhs_temperature, rhs_temperature_petsc);
      solve_linear(temperature_system, temperature_preconditioner, solution_temperature_petsc,
                   rhs_temperature_petsc);
      temperature_constraints.distribute(solution_temperature_petsc);
      copy_from_petsc(solution_temperature_petsc, new_temperature);

      copy_to_petsc(rhs_fuel, rhs_fuel_petsc);
      solve_linear(fuel_system, fuel_preconditioner, solution_fuel_petsc, rhs_fuel_petsc);
      fuel_constraints.distribute(solution_fuel_petsc);
      copy_from_petsc(solution_fuel_petsc, new_fuel);

      // Difference to the previous iterate, then the (relaxed) update.
      delta_temperature = new_temperature;
      delta_temperature -= iterate_temperature;
      delta_fuel = new_fuel;
      delta_fuel -= iterate_fuel;
      const double temperature_change = delta_temperature.l2_norm();
      const double fuel_change = delta_fuel.l2_norm();
      iterate_temperature.add(parameters.chemistry_relaxation, delta_temperature);
      iterate_fuel.add(parameters.chemistry_relaxation, delta_fuel);
      iterate_temperature.update_ghost_values();
      iterate_fuel.update_ghost_values();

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
    temperature_history_.push_back(maximum(old_temperature, comm));
    fuel_history_.push_back(maximum(old_fuel, comm));
  }
  temperature = old_temperature;
  fuel = old_fuel;
  temperature.update_ghost_values();
  fuel.update_ghost_values();
  temperature_l2_norm_ = temperature.l2_norm();
  fuel_l2_norm_ = fuel.l2_norm();

  // ---- Output: temperature, fuel and nodal reaction rate ----------------
  FieldVector reaction_rates(locally_owned_dofs, locally_relevant_dofs, comm);
  for (const auto index : locally_owned_dofs) {
    reaction_rates[index] = reaction_rate(temperature[index], fuel[index], parameters);
  }
  reaction_rates.update_ghost_values();

  // Reaction total: domain integral of omega, reduced over all ranks.
  double local_reaction_integral = 0.0;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->subdomain_id() != my_subdomain) {
      continue;
    }
    fe_values.reinit(cell);
    fe_values.get_function_values(temperature, temperature_values);
    fe_values.get_function_values(fuel, fuel_values);
    for (unsigned int q = 0; q < n_q_points; ++q) {
      local_reaction_integral +=
          reaction_rate(temperature_values[q], fuel_values[q], parameters) * fe_values.JxW(q);
    }
  }
  reaction_rate_integral_ = dealii::Utilities::MPI::sum(local_reaction_integral, comm);

  // Plain text keeps the per-rank pieces readable and diffable, like the
  // serial backend's VTU.
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, temperature, std::vector<std::string>{"temperature"});
  data_out.add_data_vector(dof_handler, fuel, std::vector<std::string>{"fuel"});
  data_out.add_data_vector(dof_handler, reaction_rates, std::vector<std::string>{"reaction_rate"});
  data_out.build_patches(*mapping, parameters.degree);

  dealii::DataOutBase::VtkFlags vtk_flags;
  vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
  data_out.set_flags(vtk_flags);

  // The parallel writer emits a PVTU master record.
  std::filesystem::path output_file(parameters.output);
  output_file.replace_extension(".pvtu");
  const std::filesystem::path directory = output_file.parent_path();
  if (!directory.empty()) {
    std::filesystem::create_directories(directory);
  }
  const std::string stem = output_file.stem().string();

  std::vector<std::string> piece_names;
  for (unsigned int process = 0; process < n_ranks; ++process) {
    piece_names.push_back(stem + "_rank" + std::to_string(process) + ".vtu");
  }
  {
    const std::filesystem::path piece_path = directory / piece_names[rank];
    std::ofstream piece(piece_path);
    if (!piece) {
      throw std::runtime_error("cannot open output file '" + piece_path.string() + "'");
    }
    data_out.write_vtu(piece);
    if (!piece) {
      throw std::runtime_error("failed to write output file '" + piece_path.string() + "'");
    }
  }
  if (rank == 0) {
    std::ofstream master(output_file);
    if (!master) {
      throw std::runtime_error("cannot open output file '" + output_file.string() + "'");
    }
    data_out.write_pvtu_record(master, piece_names);
    if (!master) {
      throw std::runtime_error("failed to write output file '" + output_file.string() + "'");
    }
  }
  output_path_ = output_file.string();
}

template class ParallelCombustion<2>;
template class ParallelCombustion<3>;

} // namespace fem
