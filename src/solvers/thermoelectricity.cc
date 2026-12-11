#include <fem/solvers/thermoelectricity.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function.h>
#include <deal.II/base/function_lib.h>
#include <deal.II/base/function_parser.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/component_mask.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_values_extractors.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/reference_cell.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/data_postprocessor.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace fem {
namespace {

constexpr double default_thermal_conductivity = 1.0; // W/m/K
constexpr const char *fallback_material = "domain";
constexpr std::string_view voltage_prefix = "voltage=";
constexpr std::string_view electrode_prefix = "electrode=";
constexpr std::string_view current_prefix = "current=";
constexpr std::string_view temperature_prefix = "temperature=";
constexpr std::string_view flux_prefix = "flux=";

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
/// an expression string, using deal.II's FunctionParser syntax.
template <int dim>
void initialize_expression(dealii::FunctionParser<dim> &function, const std::string &expression,
                           const std::string &what) {
  const std::map<std::string, double> constants{{"pi", dealii::numbers::PI}};
  try {
    function.initialize(coordinate_variables<dim>(), expression, constants);
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": invalid expression '" + expression + "': " + error.what());
  }
}

/// Parses one conductivity-like property through MaterialCard, so the study
/// shares the unit vocabulary of the material system: an explicit unit is
/// converted to SI and a bare number means the SI value.
double parse_conductivity(const std::string &text, const std::string_view property,
                          const QuantityKind kind, const std::string &what) {
  try {
    const Quantity quantity = parse_quantity(text);
    std::string with_unit = text;
    if (quantity.unit.empty()) {
      with_unit += std::string(" ") + si_unit(kind);
    }
    MaterialCard card("material");
    card.set(property, with_unit);
    return *card.get(property);
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

/// One subdomain material: electrical conductivity, thermal conductivity and
/// Seebeck coefficient.
///
/// Units are SI: S/m for sigma, W/m/K for k and V/K for S, like the
/// MaterialCard properties.
struct ThermoelectricMaterial {
  double sigma = 0.0;                // S/m
  double thermal_conductivity = default_thermal_conductivity; // W/m/K
  double seebeck = 0.0;              // V/K
};

ThermoelectricMaterial parse_material_entry(const std::string &text, const std::string &name) {
  ThermoelectricMaterial material;
  bool has_sigma = false;
  bool has_seebeck = false;

  std::istringstream stream(text);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      throw std::runtime_error("material '" + name + "' entry '" + item +
                               "' is not of the form key=value");
    }
    const std::string key = trim(item.substr(0, equals));
    const std::string value = trim(item.substr(equals + 1));
    if (key == "sigma" || key == "electrical_conductivity") {
      material.sigma =
          parse_conductivity(value, "electric_conductivity", QuantityKind::electric_conductivity,
                             "material '" + name + "' " + key);
      has_sigma = true;
    } else if (key == "k" || key == "thermal_conductivity") {
      material.thermal_conductivity =
          parse_conductivity(value, "thermal_conductivity", QuantityKind::thermal_conductivity,
                             "material '" + name + "' " + key);
    } else if (key == "S" || key == "seebeck") {
      material.seebeck = parse_double(value, "material '" + name + "' " + key);
      has_seebeck = true;
    } else {
      throw std::runtime_error("material '" + name + "' has unknown property '" + key +
                               "' (supported: sigma, electrical_conductivity, k, "
                               "thermal_conductivity, S, seebeck)");
    }
  }

  if (!has_sigma) {
    throw std::runtime_error("material '" + name +
                             "' needs an electrical conductivity sigma (e.g. 'sigma=1e5')");
  }
  if (!(material.sigma > 0.0)) {
    throw std::runtime_error("material '" + name +
                             "' needs a positive electrical conductivity sigma, got " +
                             std::to_string(material.sigma));
  }
  if (!(material.thermal_conductivity > 0.0)) {
    throw std::runtime_error("material '" + name +
                             "' needs a positive thermal conductivity k, got " +
                             std::to_string(material.thermal_conductivity));
  }
  if (!has_seebeck) {
    throw std::runtime_error("material '" + name +
                             "' needs a Seebeck coefficient S (e.g. 'S=2e-4', negative for "
                             "n-type)");
  }
  return material;
}

/// Resolves one material per mesh subdomain.
///
/// The subdomain name comes from the mesh metadata (`material_<id>` for meshes
/// read by MeshReader); a subdomain without its own entry falls back to
/// `"domain"`.
template <int dim>
std::map<dealii::types::material_id, ThermoelectricMaterial>
parse_materials(const Study &study, const MeshMeta &meta,
                const dealii::Triangulation<dim> &triangulation) {
  std::set<dealii::types::material_id> material_ids;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    material_ids.insert(cell->material_id());
  }

  std::map<dealii::types::material_id, ThermoelectricMaterial> materials;
  for (const dealii::types::material_id id : material_ids) {
    std::string name = "material_" + std::to_string(static_cast<unsigned int>(id));
    if (const auto found = meta.material_names.find(static_cast<unsigned int>(id));
        found != meta.material_names.end()) {
      name = found->second;
    }
    if (const auto entry = study.materials.find(name); entry != study.materials.end()) {
      materials.emplace(id, parse_material_entry(entry->second, name));
    } else if (const auto fallback = study.materials.find(fallback_material);
               fallback != study.materials.end()) {
      materials.emplace(id, parse_material_entry(fallback->second, fallback_material));
    } else {
      std::string available;
      for (const auto &material : study.materials) {
        if (!available.empty()) {
          available += ", ";
        }
        available += material.first;
      }
      throw std::runtime_error(
          "thermoelectricity requires a material named '" + name + "' (subdomain " +
          std::to_string(id) + ") or '" + fallback_material +
          "' in the study materials (available: " + (available.empty() ? "none" : available) + ")");
    }
  }
  return materials;
}

/// Temperature boundary data on the two-component FESystem (potential,
/// temperature).
///
/// `VectorTools::interpolate_boundary_values` queries the function with the
/// system component index even when a ComponentMask restricts the
/// interpolation, so the function must have one component per system
/// component. The expression lives in the temperature component (1); the
/// potential component (0) is never interpolated (the boundary mask selects
/// only component 1) and returns zero.
template <int dim> class TemperatureBoundaryFunction : public dealii::Function<dim> {
public:
  TemperatureBoundaryFunction(const std::string &expression, const std::string &what)
      : dealii::Function<dim>(2), parser_(1) {
    initialize_expression<dim>(parser_, expression, what);
  }

  double value(const dealii::Point<dim> &point, const unsigned int component) const override {
    return component == 1 ? parser_.value(point) : 0.0;
  }

private:
  dealii::FunctionParser<dim> parser_;
};

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Prescribed electric potential (grounded is zero) on these boundaries.
  std::map<dealii::types::boundary_id, double> voltage;
  /// Prescribed normal current density `J . n` (outward positive), A/m^2.
  std::map<dealii::types::boundary_id, double> current;
  /// Prescribed temperature as an expression of the position, K.
  std::map<dealii::types::boundary_id, std::string> temperature;
  /// Uniform normal heat flux into the domain, W/m^2.
  std::map<dealii::types::boundary_id, double> flux;
  /// User-facing boundary name of every electrical Dirichlet boundary.
  std::map<dealii::types::boundary_id, std::string> electrode_name;
};

/// Parses one condition per class (electrical and thermal) from values such
/// as `grounded|temperature=300`, `current=1e4` or `voltage=0.1|flux=10`.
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
    bool has_electrical = false;
    bool has_thermal = false;

    const auto claim_electrical = [&] {
      if (has_electrical) {
        throw std::runtime_error("boundary '" + name +
                                 "' has more than one electrical condition");
      }
      has_electrical = true;
    };
    const auto claim_thermal = [&] {
      if (has_thermal) {
        throw std::runtime_error("boundary '" + name + "' has more than one thermal condition");
      }
      has_thermal = true;
    };

    std::istringstream tokens(trim(value));
    std::string token;
    while (std::getline(tokens, token, '|')) {
      token = trim(token);
      if (token.empty()) {
        throw std::runtime_error("boundary '" + name + "' has an empty condition in '" + value +
                                 "'");
      }
      if (token == "grounded") {
        claim_electrical();
        conditions.voltage[id] = 0.0;
        conditions.electrode_name[id] = name;
      } else if (token.starts_with(voltage_prefix) || token.starts_with(electrode_prefix)) {
        claim_electrical();
        const std::string_view prefix =
            token.starts_with(voltage_prefix) ? voltage_prefix : electrode_prefix;
        conditions.voltage[id] =
            parse_double(trim(token.substr(prefix.size())), "boundary '" + name + "' voltage");
        conditions.electrode_name[id] = name;
      } else if (token.starts_with(current_prefix)) {
        claim_electrical();
        conditions.current[id] =
            parse_double(trim(token.substr(current_prefix.size())), "boundary '" + name +
                                                                       "' current");
      } else if (token == "fixed") {
        claim_thermal();
        conditions.temperature[id] = "0";
      } else if (token.starts_with(temperature_prefix)) {
        claim_thermal();
        const std::string expression = trim(token.substr(temperature_prefix.size()));
        if (expression.empty()) {
          throw std::runtime_error("boundary '" + name + "' temperature is empty");
        }
        // Validate the expression now so the error names the boundary.
        dealii::FunctionParser<dim> validation(1);
        initialize_expression<dim>(validation, expression,
                                   "boundary '" + name + "' temperature");
        conditions.temperature[id] = expression;
      } else if (token.starts_with(flux_prefix)) {
        claim_thermal();
        conditions.flux[id] = parse_double(trim(token.substr(flux_prefix.size())),
                                          "boundary '" + name + "' flux");
      } else {
        throw std::runtime_error(
            "boundary '" + name + "' has unsupported condition '" + token +
            "' (expected 'grounded', 'voltage=<value>', 'current=<value>', 'fixed', "
            "'temperature=<expression>' or 'flux=<value>'; combine an electrical and a "
            "thermal condition with '|')");
      }
    }
  }
  return conditions;
}

/// Current density, heat flux and Joule heating at every output point.
///
/// `J = -sigma (grad(V) + S grad(T))`,
/// `q = -k grad(T) + S T J`, `Q = J . J / sigma`.
/// The material of the cell owning the point supplies the constants, so a
/// multi-material mesh reports each subdomain with its own properties.
template <int dim> class ThermoelectricPostprocessor : public dealii::DataPostprocessor<dim> {
public:
  using MaterialMap = std::map<dealii::types::material_id, ThermoelectricMaterial>;

  explicit ThermoelectricPostprocessor(const MaterialMap &materials) : materials_(&materials) {}

  std::vector<std::string> get_names() const override {
    std::vector<std::string> names(dim, "current_density");
    names.insert(names.end(), dim, "heat_flux");
    names.push_back("joule_heating");
    return names;
  }

  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
  get_data_component_interpretation() const override {
    std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation> interpretation(
        dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
    interpretation.insert(interpretation.end(), dim,
                          dealii::DataComponentInterpretation::component_is_part_of_vector);
    interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);
    return interpretation;
  }

  dealii::UpdateFlags get_needed_update_flags() const override {
    return dealii::update_values | dealii::update_gradients;
  }

  void
  evaluate_vector_field(const dealii::DataPostprocessorInputs::Vector<dim> &input_data,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    const auto cell = input_data.template get_cell<dim>();
    const ThermoelectricMaterial &material = materials_->at(cell->material_id());
    for (unsigned int q = 0; q < input_data.solution_gradients.size(); ++q) {
      const dealii::Tensor<1, dim> grad_potential = input_data.solution_gradients[q][0];
      const dealii::Tensor<1, dim> grad_temperature = input_data.solution_gradients[q][1];
      const double temperature = input_data.solution_values[q][1];
      const dealii::Tensor<1, dim> driving =
          grad_potential + material.seebeck * grad_temperature;
      const dealii::Tensor<1, dim> current = -material.sigma * driving;
      const dealii::Tensor<1, dim> heat_flux = -material.thermal_conductivity * grad_temperature +
                                              material.seebeck * temperature * current;
      for (unsigned int d = 0; d < dim; ++d) {
        computed_quantities[q][d] = current[d];
        computed_quantities[q][dim + d] = heat_flux[d];
      }
      computed_quantities[q][2 * dim] = material.sigma * driving.norm_square();
    }
  }

private:
  const MaterialMap *materials_;
};

} // namespace

template <int dim> const BackendInfo &Thermoelectricity<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-thermoelectricity";
    info.name = "deal.II Thermoelectricity";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::multiphysics};
    return info;
  }();
  return backend_info;
}

template <int dim> void Thermoelectricity<dim>::prepare(const Study &study) {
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

template <int dim> void Thermoelectricity<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("Thermoelectricity::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  iterations_ = 0;
  initial_residual_ = 0.0;
  final_residual_ = 0.0;
  potential_range_ = {0.0, 0.0};
  temperature_range_ = {0.0, 0.0};
  electrode_current_.clear();
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void Thermoelectricity<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string Thermoelectricity<dim>::status() const { return status_; }

template <int dim> void Thermoelectricity<dim>::solve() {
  dealii::Triangulation<dim> triangulation;
  MeshReader<dim> reader(triangulation);
  const MeshMeta meta = reader.read(study_.mesh_path);

  // The element family is chosen from the mesh, but the mesh has to be
  // uniform: FESystem(FE_SimplexP) and FESystem(FE_Q) cannot be mixed.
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

  const auto materials = parse_materials(study_, meta, triangulation);
  const BoundaryConditions boundary = parse_boundary_conditions<dim>(study_, meta);
  if (boundary.voltage.empty()) {
    throw std::runtime_error(
        "thermoelectricity requires at least one electrical Dirichlet boundary condition "
        "(grounded or voltage=<value>): the potential is otherwise fixed only up to a "
        "constant");
  }
  if (boundary.temperature.empty()) {
    throw std::runtime_error(
        "thermoelectricity requires at least one temperature boundary condition "
        "('fixed' or 'temperature=<expression>'): the temperature is otherwise fixed only "
        "up to a constant");
  }

  unsigned int degree = 1;
  if (const auto found = study_.solver_parameters.find("degree");
      found != study_.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }
  unsigned int max_iterations = 50;
  if (const auto found = study_.solver_parameters.find("max_iterations");
      found != study_.solver_parameters.end()) {
    max_iterations = parse_positive_integer(found->second, "solver parameter 'max_iterations'");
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
  double relaxation = 1.0;
  if (const auto found = study_.solver_parameters.find("relaxation");
      found != study_.solver_parameters.end()) {
    relaxation = parse_double(found->second, "solver parameter 'relaxation'");
    if (!(relaxation > 0.0 && relaxation <= 1.0)) {
      throw std::runtime_error("solver parameter 'relaxation' must be in (0, 1], got " +
                               found->second);
    }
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

  // Equal-order electric potential (component 0) and temperature
  // (component 1).
  const dealii::FESystem<dim> fe_system(*fe, 1, *fe, 1);
  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe_system);

  const dealii::FEValuesExtractors::Scalar potential(0);
  const dealii::FEValuesExtractors::Scalar temperature(1);

  dealii::AffineConstraints<double> constraints;
  {
    dealii::ComponentMask potential_mask(fe_system.n_components(), false);
    potential_mask.set(0, true);
    for (const auto &[id, value] : boundary.voltage) {
      const dealii::Functions::ConstantFunction<dim> prescribed(value, fe_system.n_components());
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, prescribed,
                                                      constraints, potential_mask);
    }
    dealii::ComponentMask temperature_mask(fe_system.n_components(), false);
    temperature_mask.set(1, true);
    for (const auto &[id, expression] : boundary.temperature) {
      const TemperatureBoundaryFunction<dim> prescribed(expression, "boundary temperature");
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, prescribed,
                                                      constraints, temperature_mask);
    }
  }
  constraints.close();

  dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                         /*keep_constrained_dofs=*/false);
  dealii::SparsityPattern sparsity_pattern;
  sparsity_pattern.copy_from(dsp);

  dealii::Vector<double> solution(dof_handler.n_dofs());
  dealii::Vector<double> previous(dof_handler.n_dofs());

  dealii::FEValues<dim> fe_values(*mapping, fe_system, *quadrature,
                                 dealii::update_values | dealii::update_gradients |
                                     dealii::update_quadrature_points |
                                     dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe_system.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<dealii::Tensor<1, dim>> grad_potential(dofs_per_cell);
  std::vector<dealii::Tensor<1, dim>> grad_temperature(dofs_per_cell);
  std::vector<dealii::Tensor<1, dim>> solution_grad_potential(n_q_points);
  std::vector<dealii::Tensor<1, dim>> solution_grad_temperature(n_q_points);
  std::vector<double> solution_temperature(n_q_points);

  dealii::SparseMatrix<double> system_matrix(sparsity_pattern);
  dealii::Vector<double> system_rhs(dof_handler.n_dofs());

  // ---- Picard fixed-point iteration ---------------------------------------
  //
  // The electric block [A_VV A_VT] is the exact (linear) electric equation.
  // The thermal block uses the Joule heating, the current density and the
  // Peltier term of the previous iterate; the fixed point of the iteration
  // is the solution of the coupled nonlinear system.
  bool converged = false;
  double residual = 0.0;
  for (unsigned int iteration = 0; iteration < max_iterations; ++iteration) {
    if (cancelled_.load()) {
      throw std::runtime_error("thermoelectricity solve cancelled");
    }
    previous = solution;
    system_matrix = 0.0;
    system_rhs = 0.0;

    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      const ThermoelectricMaterial &material = materials.at(cell->material_id());
      fe_values[potential].get_function_gradients(solution, solution_grad_potential);
      fe_values[temperature].get_function_gradients(solution, solution_grad_temperature);
      fe_values[temperature].get_function_values(solution, solution_temperature);

      cell_matrix = 0.0;
      cell_rhs = 0.0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        // Current density and Joule heating of the previous iterate.
        const dealii::Tensor<1, dim> driving =
            solution_grad_potential[q] + material.seebeck * solution_grad_temperature[q];
        const dealii::Tensor<1, dim> current = -material.sigma * driving;
        const double joule = material.sigma * driving.norm_square();
        for (unsigned int k = 0; k < dofs_per_cell; ++k) {
          grad_potential[k] = fe_values[potential].gradient(k, q);
          grad_temperature[k] = fe_values[temperature].gradient(k, q);
        }
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            // A_VV, A_VT and A_TT. The extractors return zero for dofs that
            // do not belong to their component, so the blocks stay separate.
            double value =
                material.sigma * (grad_potential[i] * grad_potential[j]) +
                material.sigma * material.seebeck * (grad_potential[i] * grad_temperature[j]) +
                material.thermal_conductivity * (grad_temperature[i] * grad_temperature[j]);
            cell_matrix(i, j) += value * fe_values.JxW(q);
          }
          // Joule heating and Peltier term (heat carried by the current).
          cell_rhs(i) += joule * fe_values[temperature].value(i, q) * fe_values.JxW(q);
          cell_rhs(i) += material.seebeck * solution_temperature[q] *
                         (current * grad_temperature[i]) * fe_values.JxW(q);
        }
      }
      cell->get_dof_indices(local_dof_indices);
      constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices,
                                             system_matrix, system_rhs);
    }

    // Neumann boundary conditions: current density and heat flux.
    if (!boundary.current.empty() || !boundary.flux.empty()) {
      dealii::FEFaceValues<dim> fe_face_values(*mapping, fe_system, *face_quadrature,
                                              dealii::update_values | dealii::update_JxW_values);
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        for (const unsigned int face : cell->face_indices()) {
          if (!cell->face(face)->at_boundary()) {
            continue;
          }
          const dealii::types::boundary_id id = cell->face(face)->boundary_id();
          const auto current_entry = boundary.current.find(id);
          const auto flux_entry = boundary.flux.find(id);
          if (current_entry == boundary.current.end() &&
              flux_entry == boundary.flux.end()) {
            continue;
          }
          fe_face_values.reinit(cell, face);
          cell_rhs = 0.0;
          for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
            for (unsigned int i = 0; i < dofs_per_cell; ++i) {
              if (current_entry != boundary.current.end()) {
                // J . n = current on this boundary; positive leaves.
                cell_rhs(i) -= current_entry->second *
                               fe_face_values[potential].value(i, q) * fe_face_values.JxW(q);
              }
              if (flux_entry != boundary.flux.end()) {
                // Positive flux heats, like HeatTransfer.
                cell_rhs(i) += flux_entry->second *
                               fe_face_values[temperature].value(i, q) * fe_face_values.JxW(q);
              }
            }
          }
          cell->get_dof_indices(local_dof_indices);
          constraints.distribute_local_to_global(cell_rhs, local_dof_indices, system_rhs);
        }
      }
    }

    dealii::SparseDirectUMFPACK direct;
    direct.solve(system_matrix, system_rhs); // in place: the right-hand side becomes the solution
    solution = system_rhs;
    constraints.distribute(solution);

    if (relaxation < 1.0) {
      for (dealii::types::global_dof_index i = 0; i < solution.size(); ++i) {
        solution[i] = previous[i] + relaxation * (solution[i] - previous[i]);
      }
      constraints.distribute(solution);
    }

    dealii::Vector<double> difference(solution);
    difference -= previous;
    residual = difference.l2_norm() / std::max(solution.l2_norm(), 1e-300);
    if (iteration == 0) {
      initial_residual_ = residual;
    }
    final_residual_ = residual;
    iterations_ = iteration + 1;
    if (residual < tolerance) {
      converged = true;
      break;
    }
  }
  if (!converged) {
    throw std::runtime_error("thermoelectricity did not converge in " +
                             std::to_string(max_iterations) + " Picard iterations (residual " +
                             std::to_string(final_residual_) + ", tolerance " +
                             std::to_string(tolerance) + ")");
  }

  // ---- Result quantities --------------------------------------------------
  potential_range_ = {std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest()};
  temperature_range_ = potential_range_;
  {
    std::vector<dealii::types::global_dof_index> dof_indices(dofs_per_cell);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      cell->get_dof_indices(dof_indices);
      for (unsigned int local = 0; local < dofs_per_cell; ++local) {
        const unsigned int component = fe_system.system_to_component_index(local).first;
        const double value = solution[dof_indices[local]];
        if (component == 0) {
          potential_range_.first = std::min(potential_range_.first, value);
          potential_range_.second = std::max(potential_range_.second, value);
        } else {
          temperature_range_.first = std::min(temperature_range_.first, value);
          temperature_range_.second = std::max(temperature_range_.second, value);
        }
      }
    }
  }

  // Net current through every electrical Dirichlet boundary,
  // integral J . n with J = -sigma (grad(V) + S grad(T)).
  {
    dealii::FEFaceValues<dim> fe_face_values(
        *mapping, fe_system, *face_quadrature,
        dealii::update_gradients | dealii::update_normal_vectors | dealii::update_JxW_values);
    const unsigned int n_face_q_points = fe_face_values.n_quadrature_points;
    std::vector<dealii::Tensor<1, dim>> grad_potentials(n_face_q_points);
    std::vector<dealii::Tensor<1, dim>> grad_temperatures(n_face_q_points);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      const ThermoelectricMaterial &material = materials.at(cell->material_id());
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary()) {
          continue;
        }
        const dealii::types::boundary_id id = cell->face(face)->boundary_id();
        if (boundary.voltage.count(id) == 0) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        fe_face_values[potential].get_function_gradients(solution, grad_potentials);
        fe_face_values[temperature].get_function_gradients(solution, grad_temperatures);
        double flux = 0.0; // integral J . n
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const dealii::Tensor<1, dim> driving =
              grad_potentials[q] + material.seebeck * grad_temperatures[q];
          flux -= material.sigma * (driving * fe_face_values.normal_vector(q)) *
                  fe_face_values.JxW(q);
        }
        electrode_current_[boundary.electrode_name.at(id)] += flux;
      }
    }
  }

  // ---- Output -------------------------------------------------------------
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(
      dof_handler, solution, std::vector<std::string>{"potential", "temperature"},
      std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>{
          dealii::DataComponentInterpretation::component_is_scalar,
          dealii::DataComponentInterpretation::component_is_scalar});
  // The postprocessor must outlive write_vtu(): DataOut keeps a reference.
  ThermoelectricPostprocessor<dim> postprocessor(materials);
  data_out.add_data_vector(dof_handler, solution, postprocessor);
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
  output << std::setprecision(17);
  data_out.write_vtu(output);
  if (!output) {
    throw std::runtime_error("failed to write output file '" + output_path_ + "'");
  }
}

template class Thermoelectricity<2>;
template class Thermoelectricity<3>;

} // namespace fem
