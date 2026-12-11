#include <fem/solvers/piezoelectricity.h>

#include <fem/io/mesh_reader.h>

#include <deal.II/base/function.h>
#include <deal.II/base/function_lib.h>
#include <deal.II/base/function_parser.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/symmetric_tensor.h>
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
#include <array>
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

constexpr double default_youngs_modulus = 210000.0; // MPa
constexpr double default_poisson_ratio = 0.3;
constexpr const char *fallback_material = "domain";
constexpr std::string_view traction_prefix = "traction=";
constexpr std::string_view displacement_prefix = "displacement=";
constexpr std::string_view voltage_prefix = "voltage=";
constexpr std::string_view electrode_prefix = "electrode=";
constexpr std::string_view fixed_prefix = "fixed";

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

/// One subdomain material: isotropic elasticity, one piezoelectric coupling
/// constant and an isotropic permittivity.
///
/// Units are the study's consistent unit system: stress for E, C/length^2 for
/// e31, C/(V length) for the permittivity.
struct PiezoelectricMaterial {
  double youngs_modulus = default_youngs_modulus;
  double poisson_ratio = default_poisson_ratio;
  double e31 = 0.0;
  double permittivity = 0.0;
  /// Coordinate index of the poling axis.
  unsigned int poling = 0;

  double lambda() const {
    return youngs_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
  }

  double mu() const { return youngs_modulus / (2.0 * (1.0 + poisson_ratio)); }
};

PiezoelectricMaterial parse_material_entry(const std::string &text, const std::string &name,
                                           const unsigned int dim) {
  PiezoelectricMaterial material;
  material.poling = dim - 1;
  bool has_e31 = false;
  bool has_permittivity = false;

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
    if (key == "E") {
      material.youngs_modulus = parse_double(value, "material '" + name + "' E");
    } else if (key == "nu") {
      material.poisson_ratio = parse_double(value, "material '" + name + "' nu");
    } else if (key == "e31") {
      material.e31 = parse_double(value, "material '" + name + "' e31");
      has_e31 = true;
    } else if (key == "permittivity" || key == "kappa") {
      material.permittivity = parse_double(value, "material '" + name + "' permittivity");
      has_permittivity = true;
    } else if (key == "poling") {
      if (value.size() != 1 || value[0] < 'x' || value[0] > 'z') {
        throw std::runtime_error("material '" + name + "' has unknown poling direction '" + value +
                                 "' (expected x, y or z)");
      }
      const unsigned int axis = static_cast<unsigned int>(value[0] - 'x');
      if (axis >= dim) {
        throw std::runtime_error("material '" + name + "' poling direction '" + value +
                                 "' does not exist on a " + std::to_string(dim) + "d mesh");
      }
      material.poling = axis;
    } else {
      throw std::runtime_error("material '" + name + "' has unknown property '" + key +
                               "' (supported: E, nu, e31, permittivity, poling)");
    }
  }

  if (!(material.youngs_modulus > 0.0)) {
    throw std::runtime_error("material '" + name + "' needs a positive Young's modulus E, got " +
                             std::to_string(material.youngs_modulus));
  }
  if (!(material.poisson_ratio > -1.0 && material.poisson_ratio < 0.5)) {
    throw std::runtime_error("material '" + name + "' needs a Poisson ratio in (-1, 0.5), got " +
                             std::to_string(material.poisson_ratio));
  }
  if (!has_e31) {
    throw std::runtime_error("material '" + name +
                             "' needs a piezoelectric coupling e31 (e.g. 'e31=-5')");
  }
  if (!has_permittivity) {
    throw std::runtime_error("material '" + name +
                             "' needs a dielectric permittivity (e.g. 'permittivity=1.5e-8')");
  }
  if (!(material.permittivity > 0.0)) {
    throw std::runtime_error("material '" + name + "' needs a positive permittivity, got " +
                             std::to_string(material.permittivity));
  }
  return material;
}

/// Resolves one material per mesh subdomain.
///
/// The subdomain name comes from the mesh metadata (`material_<id>` for meshes
/// read by MeshReader); a subdomain without its own entry falls back to
/// `"domain"`.
template <int dim>
std::map<dealii::types::material_id, PiezoelectricMaterial>
parse_materials(const Study &study, const MeshMeta &meta,
                const dealii::Triangulation<dim> &triangulation) {
  std::set<dealii::types::material_id> material_ids;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    material_ids.insert(cell->material_id());
  }

  std::map<dealii::types::material_id, PiezoelectricMaterial> materials;
  for (const dealii::types::material_id id : material_ids) {
    std::string name = "material_" + std::to_string(static_cast<unsigned int>(id));
    if (const auto found = meta.material_names.find(static_cast<unsigned int>(id));
        found != meta.material_names.end()) {
      name = found->second;
    }
    if (const auto entry = study.materials.find(name); entry != study.materials.end()) {
      materials.emplace(id, parse_material_entry(entry->second, name, dim));
    } else if (const auto fallback = study.materials.find(fallback_material);
               fallback != study.materials.end()) {
      materials.emplace(id, parse_material_entry(fallback->second, fallback_material, dim));
    } else {
      std::string available;
      for (const auto &material : study.materials) {
        if (!available.empty()) {
          available += ", ";
        }
        available += material.first;
      }
      throw std::runtime_error(
          "piezoelectricity requires a material named '" + name + "' (subdomain " +
          std::to_string(id) + ") or '" + fallback_material +
          "' in the study materials (available: " + (available.empty() ? "none" : available) + ")");
    }
  }
  return materials;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Zero displacement on these boundaries, restricted to the listed
  /// components; an empty component list fixes all of them.
  std::map<dealii::types::boundary_id, std::set<unsigned int>> fixed;
  /// Uniform traction along the outward normal on these boundaries.
  std::map<dealii::types::boundary_id, double> traction;
  /// Prescribed displacement as an expression of the position.
  std::map<dealii::types::boundary_id, std::string> displacement;
  /// Prescribed electric potential (grounded is zero) on these boundaries.
  std::map<dealii::types::boundary_id, double> voltage;
  /// User-facing boundary name of every electrode, for the charge report.
  std::map<dealii::types::boundary_id, std::string> electrode_name;
};

/// Parses one condition per class (mechanical and electrical) from values
/// such as `fixed|grounded`, `traction=-10` or `voltage=100`.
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
      throw std::runtime_error("unknown boundary name '" + name +
                               "' (known: " + (known.empty() ? "none" : known) + ")");
    }
    const dealii::types::boundary_id id = found->second;
    bool has_mechanical = false;
    bool has_electrical = false;

    const auto claim_mechanical = [&] {
      if (has_mechanical) {
        throw std::runtime_error("boundary '" + name + "' has more than one mechanical condition");
      }
      has_mechanical = true;
    };
    const auto claim_electrical = [&] {
      if (has_electrical) {
        throw std::runtime_error("boundary '" + name + "' has more than one electrical condition");
      }
      has_electrical = true;
    };

    std::istringstream tokens(trim(value));
    std::string token;
    while (std::getline(tokens, token, '|')) {
      token = trim(token);
      if (token.empty()) {
        throw std::runtime_error("boundary '" + name + "' has an empty condition in '" + value +
                                 "'");
      }
      if (token == "fixed") {
        claim_mechanical();
        conditions.fixed[id]; // empty component set: fix every component
      } else if (token.starts_with(fixed_prefix)) {
        // fixed-x / fixed-y / fixed-z: zero displacement in one component.
        if (token.size() != fixed_prefix.size() + 2 || token[fixed_prefix.size()] != '-') {
          throw std::runtime_error(
              "boundary '" + name + "' has unsupported condition '" + token +
              "' (expected 'fixed', 'fixed-x', 'fixed-y', 'fixed-z', 'traction=<value>', "
              "'displacement=<expression>', 'grounded' or 'voltage=<value>')");
        }
        claim_mechanical();
        const char component_name = token.back();
        if (component_name < 'x' || component_name > 'z') {
          throw std::runtime_error("boundary '" + name + "' has unknown component '" +
                                   std::string(1, component_name) + "' (expected x, y or z)");
        }
        const unsigned int component = static_cast<unsigned int>(component_name - 'x');
        if (component >= dim) {
          throw std::runtime_error("boundary '" + name + "' fixes component '" +
                                   std::string(1, component_name) + "' but the mesh is " +
                                   std::to_string(dim) + "d");
        }
        conditions.fixed[id].insert(component);
      } else if (token.starts_with(traction_prefix)) {
        claim_mechanical();
        const double magnitude = parse_double(trim(token.substr(traction_prefix.size())),
                                              "boundary '" + name + "' traction");
        if (magnitude == 0.0) {
          throw std::runtime_error("boundary '" + name + "' traction must be non-zero");
        }
        conditions.traction[id] = magnitude;
      } else if (token.starts_with(displacement_prefix)) {
        claim_mechanical();
        const std::string expression = trim(token.substr(displacement_prefix.size()));
        if (expression.empty()) {
          throw std::runtime_error("boundary '" + name + "' displacement is empty");
        }
        // Validate the expression now so the error names the boundary.
        dealii::FunctionParser<dim> validation(dim);
        initialize_expression<dim>(validation, expression, "boundary '" + name + "' displacement");
        conditions.displacement[id] = expression;
      } else if (token == "grounded") {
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
      } else {
        throw std::runtime_error(
            "boundary '" + name + "' has unsupported condition '" + token +
            "' (expected 'fixed', 'fixed-x', 'fixed-y', 'fixed-z', 'traction=<value>', "
            "'displacement=<expression>', 'grounded' or 'voltage=<value>'; combine a "
            "mechanical and an electrical condition with '|')");
      }
    }
  }
  return conditions;
}

/// Voigt index pairs of the stress components, per dimension
/// (xx, yy, [zz,] xy, [yz, xz]).
template <int dim>
constexpr std::array<std::pair<unsigned int, unsigned int>, dim *(dim + 1) / 2> voigt_pairs() {
  std::array<std::pair<unsigned int, unsigned int>, dim *(dim + 1) / 2> pairs{};
  unsigned int index = 0;
  for (unsigned int i = 0; i < dim; ++i) {
    pairs[index++] = {i, i};
  }
  for (unsigned int i = 0; i < dim; ++i) {
    for (unsigned int j = i + 1; j < dim; ++j) {
      pairs[index++] = {i, j};
    }
  }
  return pairs;
}

template <int dim> std::vector<std::string> stress_names() {
  static const std::array<std::string, 3> names_2d{{"stress_xx", "stress_yy", "stress_xy"}};
  static const std::array<std::string, 6> names_3d{
      {"stress_xx", "stress_yy", "stress_zz", "stress_xy", "stress_yz", "stress_xz"}};
  if constexpr (dim == 2) {
    return {names_2d.begin(), names_2d.end()};
  } else {
    return {names_3d.begin(), names_3d.end()};
  }
}

/// Stress tensor at each point, including the piezoelectric contribution.
///
/// `sigma = lambda tr(eps) I + 2 mu eps + e31 (grad(phi) . p) (I - p p)`, with
/// the components written in Voigt order (xx, yy, [zz,] xy, [yz, xz]). The
/// material of the cell owning the point supplies the constants, so a
/// multi-material mesh reports each subdomain with its own properties.
template <int dim> class StressPostprocessor : public dealii::DataPostprocessor<dim> {
public:
  using MaterialMap = std::map<dealii::types::material_id, PiezoelectricMaterial>;

  explicit StressPostprocessor(const MaterialMap &materials) : materials_(&materials) {}

  std::vector<std::string> get_names() const override { return stress_names<dim>(); }

  dealii::UpdateFlags get_needed_update_flags() const override { return dealii::update_gradients; }

  void
  evaluate_vector_field(const dealii::DataPostprocessorInputs::Vector<dim> &input_data,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    const auto cell = input_data.template get_cell<dim>();
    const PiezoelectricMaterial &material = materials_->at(cell->material_id());
    const double lambda = material.lambda();
    const double mu = material.mu();
    const unsigned int poling = material.poling;

    constexpr auto pairs = voigt_pairs<dim>();
    for (unsigned int q = 0; q < input_data.solution_gradients.size(); ++q) {
      dealii::Tensor<2, dim> displacement_gradient;
      for (unsigned int component = 0; component < dim; ++component) {
        for (unsigned int d = 0; d < dim; ++d) {
          displacement_gradient[component][d] = input_data.solution_gradients[q][component][d];
        }
      }
      const dealii::SymmetricTensor<2, dim> strain = dealii::symmetrize(displacement_gradient);
      const dealii::Tensor<1, dim> grad_phi = input_data.solution_gradients[q][dim];

      dealii::SymmetricTensor<2, dim> stress =
          lambda * dealii::trace(strain) * dealii::unit_symmetric_tensor<dim>() + 2.0 * mu * strain;
      const double coupling = material.e31 * grad_phi[poling];
      for (unsigned int i = 0; i < dim; ++i) {
        for (unsigned int j = 0; j < dim; ++j) {
          const double projector = (i == j ? 1.0 : 0.0) - (i == poling && j == poling ? 1.0 : 0.0);
          stress[i][j] += coupling * projector;
        }
      }

      for (unsigned int component = 0; component < pairs.size(); ++component) {
        computed_quantities[q][component] = stress[pairs[component].first][pairs[component].second];
      }
    }
  }

private:
  const MaterialMap *materials_;
};

/// Electric field `E = -grad(phi)` as a vector field.
template <int dim> class ElectricFieldPostprocessor : public dealii::DataPostprocessor<dim> {
public:
  std::vector<std::string> get_names() const override {
    return std::vector<std::string>(dim, "electric_field");
  }

  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
  get_data_component_interpretation() const override {
    return std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>(
        dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
  }

  dealii::UpdateFlags get_needed_update_flags() const override { return dealii::update_gradients; }

  void
  evaluate_vector_field(const dealii::DataPostprocessorInputs::Vector<dim> &input_data,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (unsigned int q = 0; q < input_data.solution_gradients.size(); ++q) {
      for (unsigned int d = 0; d < dim; ++d) {
        computed_quantities[q][d] = -input_data.solution_gradients[q][dim][d];
      }
    }
  }
};

} // namespace

template <int dim> const BackendInfo &Piezoelectricity<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-piezoelectricity";
    info.name = "deal.II Piezoelectricity";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::multiphysics};
    return info;
  }();
  return backend_info;
}

template <int dim> void Piezoelectricity<dim>::prepare(const Study &study) {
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

template <int dim> void Piezoelectricity<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("Piezoelectricity::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  iterations_ = 0;
  initial_residual_ = 0.0;
  final_residual_ = 0.0;
  electric_enthalpy_ = 0.0;
  electrode_charge_.clear();
  potential_range_ = {0.0, 0.0};
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void Piezoelectricity<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string Piezoelectricity<dim>::status() const { return status_; }

template <int dim> void Piezoelectricity<dim>::solve() {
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
        "piezoelectricity requires at least one electrical boundary condition "
        "(grounded or voltage=<value>): the potential is otherwise fixed only up to a "
        "constant");
  }

  unsigned int degree = 1;
  if (const auto found = study_.solver_parameters.find("degree");
      found != study_.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }

  // Optional body force b in -div(sigma) = b, one `;` separated component per
  // coordinate.
  std::unique_ptr<dealii::FunctionParser<dim>> body_source;
  if (const auto found = study_.solver_parameters.find("source");
      found != study_.solver_parameters.end()) {
    body_source = std::make_unique<dealii::FunctionParser<dim>>(dim);
    initialize_expression<dim>(*body_source, found->second, "solver parameter 'source'");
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

  // Equal-order displacement (dim components) and potential (1 component).
  const dealii::FESystem<dim> fe_system(*fe, dim, *fe, 1);
  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe_system);

  const dealii::FEValuesExtractors::Vector displacements(0);
  const dealii::FEValuesExtractors::Scalar potential(dim);

  dealii::AffineConstraints<double> constraints;
  {
    const dealii::Functions::ZeroFunction<dim> zero(fe_system.n_components());
    for (const auto &[id, components] : boundary.fixed) {
      // An empty component list selects every displacement component.
      dealii::ComponentMask mask(fe_system.n_components(), false);
      if (components.empty()) {
        for (unsigned int component = 0; component < dim; ++component) {
          mask.set(component, true);
        }
      } else {
        for (const unsigned int component : components) {
          mask.set(component, true);
        }
      }
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, zero, constraints,
                                                       mask);
    }
    for (const auto &[id, expression] : boundary.displacement) {
      dealii::FunctionParser<dim> prescribed(dim);
      initialize_expression<dim>(prescribed, expression, "boundary displacement");
      dealii::ComponentMask mask(fe_system.n_components(), false);
      for (unsigned int component = 0; component < dim; ++component) {
        mask.set(component, true);
      }
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, prescribed,
                                                       constraints, mask);
    }
    dealii::ComponentMask potential_mask(fe_system.n_components(), false);
    potential_mask.set(dim, true);
    for (const auto &[id, value] : boundary.voltage) {
      const dealii::Functions::ConstantFunction<dim> prescribed(value, fe_system.n_components());
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, prescribed,
                                                       constraints, potential_mask);
    }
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

  dealii::FEValues<dim> fe_values(*mapping, fe_system, *quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_quadrature_points | dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe_system.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  dealii::Vector<double> body_force(dim);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi_u(dofs_per_cell);
  std::vector<double> div_phi_u(dofs_per_cell);
  std::vector<dealii::Tensor<1, dim>> grad_phi_phi(dofs_per_cell);

  // Symmetric assembly: the (i,j) entry receives the elastic, coupling and
  // dielectric contributions
  //   eps(v_i):C:eps(u_j)
  //   + e31 (grad(psi_j).p)(tr eps(v_i) - p.eps(v_i).p)
  //   - kappa grad(psi_i).grad(psi_j),
  // so K_uphi and K_phiu come out as transposes of each other.
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("piezoelectricity solve cancelled");
    }
    fe_values.reinit(cell);
    const PiezoelectricMaterial &material = materials.at(cell->material_id());
    const double lambda = material.lambda();
    const double mu = material.mu();
    const unsigned int poling = material.poling;

    cell_matrix = 0.0;
    cell_rhs = 0.0;
    for (unsigned int q = 0; q < n_q_points; ++q) {
      for (unsigned int k = 0; k < dofs_per_cell; ++k) {
        symgrad_phi_u[k] = fe_values[displacements].symmetric_gradient(k, q);
        div_phi_u[k] = dealii::trace(symgrad_phi_u[k]);
        grad_phi_phi[k] = fe_values[potential].gradient(k, q);
      }
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        const double transverse_i = div_phi_u[i] - symgrad_phi_u[i][poling][poling];
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          // Isotropic elasticity.
          double value = lambda * div_phi_u[i] * div_phi_u[j] +
                         2.0 * mu * (symgrad_phi_u[i] * symgrad_phi_u[j]);
          // Piezoelectric coupling: symmetric in i <-> j by construction.
          const double transverse_j = div_phi_u[j] - symgrad_phi_u[j][poling][poling];
          value += material.e31 * (grad_phi_phi[j][poling] * transverse_i +
                                   grad_phi_phi[i][poling] * transverse_j);
          // Dielectric part: the potential block is -kappa grad(psi).grad(phi).
          value -= material.permittivity * (grad_phi_phi[i] * grad_phi_phi[j]);
          cell_matrix(i, j) += value * fe_values.JxW(q);
        }
      }
      if (body_source) {
        body_source->vector_value(fe_values.quadrature_point(q), body_force);
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          const dealii::Tensor<1, dim> shape_value = fe_values[displacements].value(i, q);
          double value = 0.0;
          for (unsigned int d = 0; d < dim; ++d) {
            value += shape_value[d] * body_force[d];
          }
          cell_rhs(i) += value * fe_values.JxW(q);
        }
      }
    }
    cell->get_dof_indices(local_dof_indices);
    constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices, system_matrix,
                                           system_rhs);
  }

  // Neumann traction along the outward normal, integrated on boundary faces.
  if (!boundary.traction.empty()) {
    dealii::FEFaceValues<dim> fe_face_values(*mapping, fe_system, *face_quadrature,
                                             dealii::update_values | dealii::update_normal_vectors |
                                                 dealii::update_JxW_values);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary()) {
          continue;
        }
        const auto found = boundary.traction.find(cell->face(face)->boundary_id());
        if (found == boundary.traction.end()) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        cell_rhs = 0.0;
        for (unsigned int q = 0; q < fe_face_values.n_quadrature_points; ++q) {
          const dealii::Tensor<1, dim> traction = found->second * fe_face_values.normal_vector(q);
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            cell_rhs(i) +=
                (fe_face_values[displacements].value(i, q) * traction) * fe_face_values.JxW(q);
          }
        }
        cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(cell_rhs, local_dof_indices, system_rhs);
      }
    }
  }

  const double rhs_norm = system_rhs.l2_norm();
  initial_residual_ = rhs_norm;

  // Row/column equilibration. The mechanical block is in stress units (MPa)
  // and the dielectric block in C/(V length): many orders of magnitude apart,
  // which makes the residual norm dominated by the mechanical part. The
  // symmetric scaling S A S with S = diag(1/sqrt(|a_ii|)) is unit-free and
  // leaves the solution recoverable as x = S y.
  const dealii::types::global_dof_index n_dofs = dof_handler.n_dofs();
  dealii::Vector<double> equilibration(n_dofs);
  for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
    const double diagonal = system_matrix(i, i);
    equilibration[i] = diagonal != 0.0 ? 1.0 / std::sqrt(std::abs(diagonal)) : 1.0;
  }
  for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
    system_rhs[i] *= equilibration[i];
    for (auto entry = system_matrix.begin(i); entry != system_matrix.end(i); ++entry) {
      entry->value() *= equilibration[i] * equilibration[entry->column()];
    }
  }

  // The monolithic piezoelectric matrix is symmetric but indefinite (the
  // dielectric block is negative definite) and badly scaled, so a sparse
  // direct solve is used instead of CG. A block-preconditioned iterative
  // solver is the next step.
  dealii::SparseDirectUMFPACK direct;
  const dealii::Vector<double> scaled_rhs = system_rhs;
  direct.solve(system_matrix, system_rhs); // in place: the right-hand side becomes the solution
  {
    dealii::Vector<double> residual = scaled_rhs;
    dealii::Vector<double> product(system_rhs.size());
    system_matrix.vmult(product, system_rhs);
    residual -= product;
    final_residual_ = residual.l2_norm();
  }
  solution = system_rhs;
  for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
    solution[i] *= equilibration[i];
  }
  constraints.distribute(solution);
  iterations_ = 1;

  // ---- Result quantities --------------------------------------------------
  potential_range_ = {std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest()};
  {
    std::vector<dealii::types::global_dof_index> dof_indices(dofs_per_cell);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      cell->get_dof_indices(dof_indices);
      for (unsigned int local = 0; local < dofs_per_cell; ++local) {
        if (fe_system.system_to_component_index(local).first != dim) {
          continue;
        }
        const double value = solution[dof_indices[local]];
        potential_range_.first = std::min(potential_range_.first, value);
        potential_range_.second = std::max(potential_range_.second, value);
      }
    }
  }

  // Electric enthalpy: integral 1/2 eps:C:eps + e31 (grad(phi).p)(tr eps -
  // p.eps.p) - 1/2 kappa |grad(phi)|^2.
  electric_enthalpy_ = 0.0;
  {
    std::vector<dealii::SymmetricTensor<2, dim>> strains(n_q_points);
    std::vector<dealii::Tensor<1, dim>> grad_phis(n_q_points);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      const PiezoelectricMaterial &material = materials.at(cell->material_id());
      const double lambda = material.lambda();
      const double mu = material.mu();
      fe_values[displacements].get_function_symmetric_gradients(solution, strains);
      fe_values[potential].get_function_gradients(solution, grad_phis);
      for (unsigned int q = 0; q < n_q_points; ++q) {
        const dealii::SymmetricTensor<2, dim> &strain = strains[q];
        const dealii::Tensor<1, dim> &grad_phi = grad_phis[q];
        const double elastic = 0.5 * (lambda * dealii::trace(strain) * dealii::trace(strain) +
                                      2.0 * mu * (strain * strain));
        const double coupling = material.e31 * grad_phi[material.poling] *
                                (dealii::trace(strain) - strain[material.poling][material.poling]);
        electric_enthalpy_ +=
            (elastic + coupling - 0.5 * material.permittivity * (grad_phi * grad_phi)) *
            fe_values.JxW(q);
      }
    }
  }

  // Electrode charge Q = -integral D.n over each electrical Dirichlet
  // boundary, D = e31 p (tr eps - p.eps.p) + kappa E.
  {
    dealii::FEFaceValues<dim> fe_face_values(
        *mapping, fe_system, *face_quadrature,
        dealii::update_gradients | dealii::update_normal_vectors | dealii::update_JxW_values);
    const unsigned int n_face_q_points = fe_face_values.n_quadrature_points;
    std::vector<dealii::SymmetricTensor<2, dim>> strains(n_face_q_points);
    std::vector<dealii::Tensor<1, dim>> grad_phis(n_face_q_points);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      const PiezoelectricMaterial &material = materials.at(cell->material_id());
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary()) {
          continue;
        }
        const dealii::types::boundary_id id = cell->face(face)->boundary_id();
        if (boundary.voltage.count(id) == 0) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        fe_face_values[displacements].get_function_symmetric_gradients(solution, strains);
        fe_face_values[potential].get_function_gradients(solution, grad_phis);
        const unsigned int poling = material.poling;
        double flux = 0.0; // integral D.n
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const dealii::SymmetricTensor<2, dim> &strain = strains[q];
          const dealii::Tensor<1, dim> &grad_phi = grad_phis[q];
          const dealii::Tensor<1, dim> normal = fe_face_values.normal_vector(q);
          const double displacement_normal =
              material.e31 * (normal[poling]) * (dealii::trace(strain) - strain[poling][poling]) -
              material.permittivity * (grad_phi * normal);
          flux += displacement_normal * fe_face_values.JxW(q);
        }
        electrode_charge_[boundary.electrode_name.at(id)] -= flux;
      }
    }
  }

  // ---- Output -------------------------------------------------------------
  std::vector<std::string> names(dim, "displacement");
  names.push_back("potential");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation> interpretation(
      dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
  interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);

  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution, names, interpretation);
  // The postprocessors must outlive write_vtu(): DataOut keeps references to them.
  StressPostprocessor<dim> stress(materials);
  ElectricFieldPostprocessor<dim> electric_field;
  data_out.add_data_vector(dof_handler, solution, stress);
  data_out.add_data_vector(dof_handler, solution, electric_field);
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

template class Piezoelectricity<2>;
template class Piezoelectricity<3>;

} // namespace fem
