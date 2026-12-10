#include <fem/solvers/additive_manufacturing.h>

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
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>
#include <deal.II/numerics/vector_tools_interpolate.h>

#include <algorithm>
#include <array>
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

constexpr const char *domain_material = "domain";

std::string trim(std::string text) {
  const auto not_space = [](const unsigned char character) {
    return std::isspace(character) == 0;
  };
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

/// Initializes @p function from an expression with the deal.II FunctionParser
/// syntax: arithmetic, `sin`/`cos`/`exp`/..., the position variables and `pi`.
template <int dim>
void initialize_expression(dealii::FunctionParser<dim> &function,
                           const std::string &expression, const std::string &what) {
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

/// Material properties of the substrate or powder bed.
struct MaterialProperties {
  double conductivity = 1.0;  // W/m/K
  double density = 1.0;       // kg/m3
  double specific_heat = 1.0; // J/kg/K
};

/// Physical dimension stored by a MaterialCard property.
QuantityKind quantity_kind(const std::string &property) {
  if (property == "thermal_conductivity") {
    return QuantityKind::thermal_conductivity;
  }
  if (property == "density") {
    return QuantityKind::density;
  }
  return QuantityKind::specific_heat;
}

/// Reads materials["domain"]: `thermal_conductivity`/`k`, `density`/`rho` and
/// `specific_heat`/`cp`, through MaterialCard so units are converted to SI. A
/// bare number is taken as the SI value. Missing properties default to 1.
MaterialProperties parse_material(const Study &study) {
  MaterialProperties material;
  const auto entry = study.materials.find(domain_material);
  if (entry == study.materials.end()) {
    // Documented defaults: unit properties.
    return material;
  }

  MaterialCard card(domain_material);
  std::istringstream stream(entry->second);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      throw std::invalid_argument("material '" + std::string(domain_material) + "' entry '" +
                                  item + "' is not of the form key=value");
    }
    std::string key = trim(item.substr(0, equals));
    const std::string value = trim(item.substr(equals + 1));
    if (key == "k") {
      key = "thermal_conductivity";
    } else if (key == "rho") {
      key = "density";
    } else if (key == "cp") {
      key = "specific_heat";
    }
    if (key != "thermal_conductivity" && key != "density" && key != "specific_heat") {
      throw std::invalid_argument("material '" + std::string(domain_material) +
                                  "' has unknown property '" + key +
                                  "' (supported: thermal_conductivity, k, density, rho, "
                                  "specific_heat, cp)");
    }
    std::string with_unit = value;
    if (parse_quantity(value).unit.empty()) {
      with_unit += std::string(" ") + si_unit(quantity_kind(key));
    }
    try {
      card.set(key, with_unit);
    } catch (const std::exception &error) {
      throw std::invalid_argument("material '" + std::string(domain_material) + "' " + key +
                                  ": " + error.what());
    }
  }

  material.conductivity = card.get("thermal_conductivity").value_or(1.0);
  material.density = card.get("density").value_or(1.0);
  material.specific_heat = card.get("specific_heat").value_or(1.0);
  if (!(material.conductivity > 0.0)) {
    throw std::invalid_argument("material 'domain' needs a positive thermal conductivity, got " +
                                format_double(material.conductivity));
  }
  if (!(material.density > 0.0)) {
    throw std::invalid_argument("material 'domain' needs a positive density, got " +
                                format_double(material.density));
  }
  if (!(material.specific_heat > 0.0)) {
    throw std::invalid_argument("material 'domain' needs a positive specific heat, got " +
                                format_double(material.specific_heat));
  }
  return material;
}

/// Polyline the laser follows: vertices and their cumulative arc length.
template <int dim> class PathLocator {
public:
  explicit PathLocator(const std::vector<std::array<double, 3>> &vertices)
      : vertices_(vertices.size()), cumulative_(vertices.size(), 0.0) {
    for (std::size_t i = 0; i < vertices.size(); ++i) {
      for (int d = 0; d < dim; ++d) {
        vertices_[i][d] = vertices[i][static_cast<std::size_t>(d)];
      }
    }
    for (std::size_t i = 1; i < vertices_.size(); ++i) {
      cumulative_[i] = cumulative_[i - 1] + vertices_[i].distance(vertices_[i - 1]);
    }
  }

  double length() const { return cumulative_.back(); }

  /// Beam centre after travelling @p arc_length along the path, clamped to
  /// the path.
  dealii::Point<dim> position(const double arc_length) const {
    const double s = std::clamp(arc_length, 0.0, length());
    std::size_t i = static_cast<std::size_t>(
        std::upper_bound(cumulative_.begin(), cumulative_.end(), s) -
        cumulative_.begin());
    if (i == 0) {
      i = 1;
    }
    if (i >= vertices_.size()) {
      i = vertices_.size() - 1;
    }
    const double segment = cumulative_[i] - cumulative_[i - 1];
    const double fraction = segment > 0.0 ? (s - cumulative_[i - 1]) / segment : 0.0;
    dealii::Point<dim> point = vertices_[i - 1];
    point += fraction * (vertices_[i] - vertices_[i - 1]);
    return point;
  }

private:
  std::vector<dealii::Point<dim>> vertices_;
  std::vector<double> cumulative_;
};

/// Parses the `path` parameter: vertices separated by `;`, components by `,`,
/// e.g. `0,0;0.01,0` in 2D. Missing components would be ambiguous, so every
/// vertex must give exactly `dim` components.
std::vector<std::array<double, 3>> parse_path(const std::string &text, const int dim) {
  std::vector<std::array<double, 3>> vertices;
  std::istringstream points(text);
  std::string point;
  while (std::getline(points, point, ';')) {
    point = trim(point);
    if (point.empty()) {
      continue;
    }
    std::array<double, 3> vertex{0.0, 0.0, 0.0};
    std::istringstream components(point);
    std::string component;
    int index = 0;
    while (std::getline(components, component, ',')) {
      if (index >= dim) {
        throw std::invalid_argument("path vertex '" + point + "' has more than " +
                                    std::to_string(dim) + " components");
      }
      vertex[static_cast<std::size_t>(index)] =
          parse_double(trim(component), "path component");
      ++index;
    }
    if (index != dim) {
      throw std::invalid_argument("path vertex '" + point + "' has " + std::to_string(index) +
                                  " components, expected " + std::to_string(dim));
    }
    vertices.push_back(vertex);
  }
  if (vertices.size() < 2) {
    throw std::invalid_argument("solver parameter 'path' needs at least two vertices");
  }
  return vertices;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Surface that absorbs the laser beam.
  std::set<dealii::types::boundary_id> laser;
  /// Dirichlet temperature expressions.
  std::map<dealii::types::boundary_id, std::string> temperature;
};

template <int dim>
BoundaryConditions parse_boundary_conditions(const Study &study, const MeshMeta &meta,
                                             const double initial_temperature) {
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
    if (conditions.laser.count(id) != 0 || conditions.temperature.count(id) != 0) {
      throw std::runtime_error("boundary '" + name + "' has more than one condition");
    }

    const std::string spec = trim(value);
    if (spec == "laser") {
      conditions.laser.insert(id);
    } else if (spec == "fixed") {
      // The substrate is held at the ambient (initial) temperature.
      conditions.temperature[id] = format_double(initial_temperature);
    } else if (spec.starts_with("temperature=")) {
      const std::string expression =
          trim(spec.substr(std::string("temperature=").size()));
      if (expression.empty()) {
        throw std::runtime_error("boundary '" + name + "' temperature is empty");
      }
      dealii::FunctionParser<dim> validation(1);
      initialize_expression<dim>(validation, expression,
                                 "boundary '" + name + "' temperature");
      conditions.temperature[id] = expression;
    } else if (spec == "insulated" || spec == "open" || spec == "wall" ||
               spec == "adiabatic") {
      // Zero flux: nothing to constrain, the default of unlisted boundaries.
    } else {
      throw std::runtime_error(
          "boundary '" + name + "' has unsupported condition '" + value +
          "' (expected 'laser', 'fixed', 'temperature=<expression>' or 'insulated')");
    }
  }
  return conditions;
}

/// Vector of the prescribed Dirichlet values g (zero at free DoFs).
///
/// Indexed by DoF rather than through get_lines(), whose return type changed
/// between deal.II releases.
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

/// Shape of the Gaussian beam, normalised to unit integral over the laser
/// surface (the power scaling is applied after assembly):
/// `exp(-r^2/r0^2)` divided by the length/area it spans in 2D/3D.
template <int dim> double gaussian_flux(const double distance, const double radius) {
  const double peak = dim == 2 ? 1.0 / (std::sqrt(dealii::numbers::PI) * radius)
                              : 1.0 / (dealii::numbers::PI * radius * radius);
  return peak * std::exp(-(distance * distance) / (radius * radius));
}

} // namespace

template <int dim> const BackendInfo &AdditiveManufacturing<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-additive";
    info.name = "deal.II Additive Manufacturing";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    // The process is modelled as heat conduction with a moving source.
    info.supported_modules = {ModuleId::thermal};
    return info;
  }();
  return backend_info;
}

template <int dim> void AdditiveManufacturing<dim>::prepare(const Study &study) {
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

  AdditiveManufacturingParameters parameters;

  const MaterialProperties material = parse_material(study);
  parameters.conductivity = material.conductivity;
  parameters.density = material.density;
  parameters.specific_heat = material.specific_heat;

  parameters.laser_power =
      parse_double(required_parameter(study, "laser_power"), "solver parameter 'laser_power'");
  if (!(parameters.laser_power > 0.0)) {
    throw std::invalid_argument("solver parameter 'laser_power' must be positive, got " +
                                format_double(parameters.laser_power));
  }
  parameters.scan_speed =
      parse_double(required_parameter(study, "scan_speed"), "solver parameter 'scan_speed'");
  if (!(parameters.scan_speed > 0.0)) {
    throw std::invalid_argument("solver parameter 'scan_speed' must be positive, got " +
                                format_double(parameters.scan_speed));
  }
  parameters.spot_radius =
      parse_double(required_parameter(study, "spot_radius"), "solver parameter 'spot_radius'");
  if (!(parameters.spot_radius > 0.0)) {
    throw std::invalid_argument("solver parameter 'spot_radius' must be positive, got " +
                                format_double(parameters.spot_radius));
  }
  if (const auto value = parameter(study, "absorptivity")) {
    parameters.absorptivity = parse_double(*value, "solver parameter 'absorptivity'");
    if (!(parameters.absorptivity > 0.0 && parameters.absorptivity <= 1.0)) {
      throw std::invalid_argument("solver parameter 'absorptivity' must be in (0, 1], got " +
                                  *value);
    }
  }

  parameters.path = parse_path(required_parameter(study, "path"), dim);
  if (!(parameters.path_length() > 0.0)) {
    throw std::invalid_argument("solver parameter 'path' has zero length");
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
  if (const auto value = parameter(study, "theta")) {
    parameters.theta = parse_double(*value, "solver parameter 'theta'");
    if (parameters.theta < 0.0 || parameters.theta > 1.0) {
      throw std::invalid_argument("solver parameter 'theta' must be in [0, 1], got " + *value);
    }
  }
  if (const auto value = parameter(study, "initial_temperature")) {
    parameters.initial_temperature =
        parse_double(*value, "solver parameter 'initial_temperature'");
    if (parameters.initial_temperature < 0.0) {
      throw std::invalid_argument("solver parameter 'initial_temperature' must be "
                                  "non-negative, got " + *value);
    }
  }
  if (const auto value = parameter(study, "melt_temperature")) {
    parameters.melt_temperature =
        parse_double(*value, "solver parameter 'melt_temperature'");
    if (!(parameters.melt_temperature > 0.0)) {
      throw std::invalid_argument("solver parameter 'melt_temperature' must be positive, got " +
                                  *value);
    }
  }
  if (const auto value = parameter(study, "degree")) {
    parameters.degree = parse_positive_integer(*value, "solver parameter 'degree'");
  }
  if (const auto value = parameter(study, "max_iterations")) {
    parameters.max_iterations =
        parse_positive_integer(*value, "solver parameter 'max_iterations'");
  }
  if (const auto value = parameter(study, "tolerance")) {
    parameters.tolerance = parse_double(*value, "solver parameter 'tolerance'");
    if (!(parameters.tolerance > 0.0 && parameters.tolerance < 1.0)) {
      throw std::invalid_argument("solver parameter 'tolerance' must be in (0, 1), got " +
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

template <int dim> void AdditiveManufacturing<dim>::run() {
  if (!prepared_) {
    throw std::runtime_error("AdditiveManufacturing::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  output_path_ = parameters_.output;
  time_history_.clear();
  peak_temperature_history_.clear();
  source_position_ = {{0.0, 0.0, 0.0}};
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void AdditiveManufacturing<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string AdditiveManufacturing<dim>::status() const { return status_; }

template <int dim> void AdditiveManufacturing<dim>::solve() {
  const AdditiveManufacturingParameters &parameters = parameters_;

  // ---- Mesh and element family ------------------------------------------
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

  const BoundaryConditions boundary =
      parse_boundary_conditions<dim>(study_, meta, parameters.initial_temperature);
  if (boundary.laser.empty()) {
    throw std::runtime_error(
        "additive manufacturing needs at least one boundary marked 'laser'");
  }

  std::unique_ptr<dealii::FiniteElement<dim>> fe;
  std::unique_ptr<dealii::Quadrature<dim>> quadrature;
  std::unique_ptr<dealii::Quadrature<dim - 1>> face_quadrature;
  std::unique_ptr<dealii::Mapping<dim>> mapping;
  if (simplex) {
    fe = std::make_unique<dealii::FE_SimplexP<dim>>(parameters.degree);
    quadrature = std::make_unique<dealii::QGaussSimplex<dim>>(parameters.degree + 1);
    face_quadrature = std::make_unique<dealii::QGaussSimplex<dim - 1>>(parameters.degree + 1);
    mapping = std::make_unique<dealii::MappingFE<dim>>(dealii::FE_SimplexP<dim>(1));
  } else {
    fe = std::make_unique<dealii::FE_Q<dim>>(parameters.degree);
    quadrature = std::make_unique<dealii::QGauss<dim>>(parameters.degree + 1);
    face_quadrature = std::make_unique<dealii::QGauss<dim - 1>>(parameters.degree + 1);
    mapping = std::make_unique<dealii::MappingQ<dim>>(1);
  }

  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(*fe);
  const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
  const unsigned int n_dofs = dof_handler.n_dofs();
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

  // ---- Dirichlet constraints -------------------------------------------
  dealii::AffineConstraints<double> constraints;
  for (const auto &[id, expression] : boundary.temperature) {
    dealii::FunctionParser<dim> prescribed(1);
    initialize_expression<dim>(prescribed, expression, "boundary temperature");
    dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, prescribed,
                                                    constraints);
  }
  constraints.close();

  // ---- Spatial operators: mass M and conductivity K ---------------------
  dealii::DynamicSparsityPattern dsp(n_dofs);
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp);
  dealii::SparsityPattern sparsity;
  sparsity.copy_from(dsp);

  dealii::SparseMatrix<double> mass_matrix(sparsity);
  dealii::SparseMatrix<double> stiffness_matrix(sparsity);

  dealii::FEValues<dim> fe_values(*mapping, *fe, *quadrature,
                                 dealii::update_values | dealii::update_gradients |
                                     dealii::update_JxW_values);
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  dealii::FullMatrix<double> cell_mass(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> cell_stiffness(dofs_per_cell, dofs_per_cell);

  const double volumetric_capacity = parameters.density * parameters.specific_heat;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("additive manufacturing solve cancelled");
    }
    fe_values.reinit(cell);
    cell_mass = 0.0;
    cell_stiffness = 0.0;
    for (unsigned int q = 0; q < n_q_points; ++q) {
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          cell_mass(i, j) += volumetric_capacity * fe_values.shape_value(i, q) *
                            fe_values.shape_value(j, q) * fe_values.JxW(q);
          cell_stiffness(i, j) += parameters.conductivity *
                                 (fe_values.shape_grad(i, q) *
                                  fe_values.shape_grad(j, q)) *
                                 fe_values.JxW(q);
        }
      }
    }
    cell->get_dof_indices(local_dof_indices);
    for (unsigned int i = 0; i < dofs_per_cell; ++i) {
      for (unsigned int j = 0; j < dofs_per_cell; ++j) {
        mass_matrix.add(local_dof_indices[i], local_dof_indices[j], cell_mass(i, j));
        stiffness_matrix.add(local_dof_indices[i], local_dof_indices[j],
                             cell_stiffness(i, j));
      }
    }
  }

  // ---- Initial temperature ---------------------------------------------
  dealii::Vector<double> solution(n_dofs);
  {
    const dealii::Functions::ConstantFunction<dim> initial_value(
        parameters.initial_temperature);
    dealii::VectorTools::interpolate(*mapping, dof_handler, initial_value, solution);
    constraints.distribute(solution);
  }

  // ---- Time grid --------------------------------------------------------
  // An integer number of equal steps ending exactly at end_time.
  const auto n_steps = static_cast<unsigned int>(
      std::ceil(parameters.end_time / parameters.time_step - 1e-12));
  const double dt = parameters.end_time / n_steps;

  // ---- Laser load: Gaussian surface flux on the laser faces ------------
  struct LaserFace {
    typename dealii::DoFHandler<dim>::active_cell_iterator cell;
    unsigned int face;
  };
  std::vector<LaserFace> laser_faces;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary()) {
        continue;
      }
      if (boundary.laser.count(cell->face(face)->boundary_id()) != 0) {
        laser_faces.push_back({cell, face});
      }
    }
  }
  if (laser_faces.empty()) {
    throw std::runtime_error("no faces found on the 'laser' boundary");
  }

  dealii::FEFaceValues<dim> fe_face_values(
      *mapping, *fe, *face_quadrature,
      dealii::update_values | dealii::update_quadrature_points | dealii::update_JxW_values);
  dealii::Vector<double> cell_flux(dofs_per_cell);

  // Flux vector of the beam centred at @p centre. The Gaussian is
  // renormalised on the discretised laser surface so the absorbed power is
  // exactly absorptivity * laser_power.
  const auto assemble_laser = [&](const dealii::Point<dim> &centre) {
    dealii::Vector<double> flux(n_dofs);
    for (const LaserFace &entry : laser_faces) {
      fe_face_values.reinit(entry.cell, entry.face);
      cell_flux = 0.0;
      for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
        const double distance =
            (fe_face_values.quadrature_point(q) - centre).norm();
        const double value = gaussian_flux<dim>(distance, parameters.spot_radius);
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          cell_flux(i) += value * fe_face_values.shape_value(i, q) * fe_face_values.JxW(q);
        }
      }
      entry.cell->get_dof_indices(local_dof_indices);
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        flux[local_dof_indices[i]] += cell_flux(i);
      }
    }
    double integral = 0.0;
    for (unsigned int i = 0; i < n_dofs; ++i) {
      integral += flux[i];
    }
    if (integral > 0.0) {
      flux *= parameters.absorptivity * parameters.laser_power / integral;
    }
    return flux;
  };

  // ---- Implicit operator (M/dt + theta K), condensed once --------------
  dealii::SparseMatrix<double> system_matrix(sparsity);
  system_matrix.add(1.0 / dt, mass_matrix);
  system_matrix.add(parameters.theta, stiffness_matrix);

  dealii::SparseMatrix<double> condensed(sparsity);
  condensed.copy_from(system_matrix);
  dealii::Vector<double> correction(n_dofs);
  const bool has_dirichlet = !boundary.temperature.empty();
  if (has_dirichlet) {
    constraints.condense(condensed);
    system_matrix.vmult(correction, dirichlet_values(constraints, n_dofs));
  }

  dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
  preconditioner.initialize(condensed, 1.2);

  const auto solve_linear = [&](const dealii::Vector<double> &rhs) {
    const double rhs_norm = rhs.l2_norm();
    dealii::SolverControl solver_control(
        parameters.max_iterations,
        parameters.tolerance * (rhs_norm > 0.0 ? rhs_norm : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
    solution = 0.0;
    solver.solve(condensed, solution, rhs, preconditioner);
  };

  // ---- Time stepping: theta method -------------------------------------
  const PathLocator<dim> path(parameters.path);
  dealii::Vector<double> old_solution(solution);
  dealii::Vector<double> rhs(n_dofs);
  dealii::Vector<double> operator_solution(n_dofs);
  dealii::Vector<double> flux_old = assemble_laser(path.position(0.0));

  for (unsigned int step = 0; step < n_steps; ++step) {
    if (cancelled_.load()) {
      throw std::runtime_error("additive manufacturing solve cancelled");
    }
    const double time = (step + 1) * dt;
    const dealii::Point<dim> centre = path.position(parameters.scan_speed * time);
    dealii::Vector<double> flux_new = assemble_laser(centre);

    // rhs = M/dt T^n - (1 - theta) K T^n + theta F^{n+1} + (1 - theta) F^n
    mass_matrix.vmult(rhs, old_solution);
    rhs *= 1.0 / dt;
    if (parameters.theta < 1.0) {
      stiffness_matrix.vmult(operator_solution, old_solution);
      rhs.add(-(1.0 - parameters.theta), operator_solution);
    }
    rhs.add(parameters.theta, flux_new);
    rhs.add(1.0 - parameters.theta, flux_old);

    if (has_dirichlet) {
      // Eliminate the Dirichlet rows: b_u -= (A g)_u and b_c = 0; the
      // solution at the constrained DoFs is restored by distribute().
      rhs -= correction;
      constraints.set_zero(rhs);
    }

    solve_linear(rhs);
    if (has_dirichlet) {
      constraints.distribute(solution);
    }

    old_solution = solution;
    flux_old.swap(flux_new);

    time_history_.push_back(time);
    peak_temperature_history_.push_back(
        *std::max_element(solution.begin(), solution.end()));
  }

  const dealii::Point<dim> final_centre =
      path.position(parameters.scan_speed * parameters.end_time);
  for (int d = 0; d < dim; ++d) {
    source_position_[static_cast<std::size_t>(d)] = final_centre[d];
  }

  // ---- Output: temperature and melt indicator -------------------------
  dealii::Vector<double> melt_indicator(n_dofs);
  for (unsigned int i = 0; i < n_dofs; ++i) {
    melt_indicator[i] = solution[i] >= parameters.melt_temperature ? 1.0 : 0.0;
  }

  // Plain text keeps the VTU readable and diffable by the verification
  // harness.
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution,
                           std::vector<std::string>{"temperature"});
  data_out.add_data_vector(dof_handler, melt_indicator,
                           std::vector<std::string>{"melt_indicator"});
  data_out.build_patches(*mapping, parameters.degree);

  dealii::DataOutBase::VtkFlags vtk_flags;
  vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
  data_out.set_flags(vtk_flags);

  if (const std::filesystem::path parent =
          std::filesystem::path(output_path_).parent_path();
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

template class AdditiveManufacturing<2>;
template class AdditiveManufacturing<3>;

} // namespace fem
