#include <fem/solvers/linear_elasticity.h>

#include <fem/io/mesh_reader.h>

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
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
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
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace fem {
namespace {

constexpr double default_youngs_modulus = 210000.0; // MPa
constexpr double default_poisson_ratio = 0.3;
constexpr const char *domain_material = "domain";
constexpr std::string_view traction_prefix = "traction=";
constexpr std::string_view displacement_prefix = "displacement=";
constexpr std::string_view fixed_prefix = "fixed";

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

/// Isotropic linear-elastic material in MPa.
struct ElasticMaterial {
  double youngs_modulus = default_youngs_modulus;
  double poisson_ratio = default_poisson_ratio;

  double lambda() const {
    return youngs_modulus * poisson_ratio /
           ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
  }

  double mu() const { return youngs_modulus / (2.0 * (1.0 + poisson_ratio)); }
};

ElasticMaterial parse_material(const Study &study) {
  const auto entry = study.materials.find(domain_material);
  if (entry == study.materials.end()) {
    std::string available;
    for (const auto &material : study.materials) {
      if (!available.empty()) {
        available += ", ";
      }
      available += material.first;
    }
    throw std::runtime_error(
        std::string("linear elasticity requires a material named '") + domain_material +
        "' in the study materials (available: " + (available.empty() ? "none" : available) +
        ")");
  }

  ElasticMaterial material;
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
    if (key == "E") {
      material.youngs_modulus = parse_double(value, "material 'domain' E");
    } else if (key == "nu") {
      material.poisson_ratio = parse_double(value, "material 'domain' nu");
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key + "' (supported: E, nu)");
    }
  }

  if (!(material.youngs_modulus > 0.0)) {
    throw std::runtime_error("material 'domain' needs a positive Young's modulus E, got " +
                             std::to_string(material.youngs_modulus));
  }
  if (!(material.poisson_ratio > -1.0 && material.poisson_ratio < 0.5)) {
    throw std::runtime_error("material 'domain' needs a Poisson ratio in (-1, 0.5), got " +
                             std::to_string(material.poisson_ratio));
  }
  return material;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Zero displacement on these boundaries, restricted to the listed
  /// components; an empty component list fixes all of them.
  std::map<dealii::types::boundary_id, std::set<unsigned int>> fixed;
  /// Uniform traction in MPa along the outward normal on these boundaries.
  std::map<dealii::types::boundary_id, double> traction;
  /// Prescribed displacement as an expression of the position, one `;`
  /// separated component per coordinate (e.g. `sin(pi*x);cos(pi*y)`).
  std::map<dealii::types::boundary_id, std::string> displacement;
};

/// Parses `fixed`, `fixed-<component>`, `traction=<value>` and
/// `displacement=<expression>` specifications.
///
/// @p dim is the mesh dimension; it validates component names so that
/// `fixed-z` is rejected on a 2d mesh.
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
    const std::string spec = trim(value);

    if (spec == "fixed") {
      if (conditions.traction.count(id) != 0 || conditions.displacement.count(id) != 0) {
        throw std::runtime_error("boundary '" + name +
                                 "' has more than one condition");
      }
      conditions.fixed[id]; // empty component set: fix every component
    } else if (spec.starts_with(fixed_prefix)) {
      // fixed-x / fixed-y / fixed-z: zero displacement in one component, the
      // usual symmetry condition on a plane normal to that component.
      if (spec.size() != fixed_prefix.size() + 2 || spec[fixed_prefix.size()] != '-') {
        throw std::runtime_error("boundary '" + name + "' has unsupported condition '" +
                                 value +
                                 "' (expected 'fixed', 'fixed-x', 'fixed-y', 'fixed-z', "
                                 "'traction=<value>' or 'displacement=<expression>')");
      }
      const char component_name = spec.back();
      if (component_name < 'x' || component_name > 'z') {
        throw std::runtime_error("boundary '" + name + "' has unknown component '" +
                                 std::string(1, component_name) +
                                 "' (expected x, y or z)");
      }
      const unsigned int component = static_cast<unsigned int>(component_name - 'x');
      if (component >= dim) {
        throw std::runtime_error("boundary '" + name + "' fixes component '" +
                                 std::string(1, component_name) + "' but the mesh is " +
                                 std::to_string(dim) + "d");
      }
      if (conditions.traction.count(id) != 0 || conditions.displacement.count(id) != 0) {
        throw std::runtime_error("boundary '" + name +
                                 "' has more than one condition");
      }
      conditions.fixed[id].insert(component);
    } else if (spec.starts_with(traction_prefix)) {
      if (conditions.fixed.count(id) != 0 || conditions.displacement.count(id) != 0) {
        throw std::runtime_error("boundary '" + name +
                                 "' has more than one condition");
      }
      const double magnitude =
          parse_double(trim(spec.substr(traction_prefix.size())),
                       "boundary '" + name + "' traction");
      if (magnitude == 0.0) {
        throw std::runtime_error("boundary '" + name + "' traction must be non-zero");
      }
      conditions.traction[id] = magnitude;
    } else if (spec.starts_with(displacement_prefix)) {
      if (conditions.fixed.count(id) != 0 || conditions.traction.count(id) != 0) {
        throw std::runtime_error("boundary '" + name +
                                 "' has more than one condition");
      }
      const std::string expression = trim(spec.substr(displacement_prefix.size()));
      if (expression.empty()) {
        throw std::runtime_error("boundary '" + name + "' displacement is empty");
      }
      // Validate the expression now so the error names the boundary.
      dealii::FunctionParser<dim> validation(dim);
      initialize_expression<dim>(validation, expression,
                                 "boundary '" + name + "' displacement");
      conditions.displacement[id] = expression;
    } else {
      throw std::runtime_error("boundary '" + name + "' has unsupported condition '" +
                               value +
                               "' (expected 'fixed', 'fixed-x', 'fixed-y', 'fixed-z', "
                               "'traction=<value>' or 'displacement=<expression>')");
    }
  }
  return conditions;
}

/// Point-wise von Mises stress of the displacement solution.
///
/// In 2d the model is plane strain, so the out-of-plane stress component
/// `sigma_zz = lambda * (eps_xx + eps_yy)` is included in the equivalent stress.
template <int dim>
class VonMisesPostprocessor : public dealii::DataPostprocessorScalar<dim> {
public:
  VonMisesPostprocessor(const double lambda, const double mu)
      : dealii::DataPostprocessorScalar<dim>("von_mises", dealii::update_gradients),
        lambda_(lambda), mu_(mu) {}

  void evaluate_vector_field(
      const dealii::DataPostprocessorInputs::Vector<dim> &input_data,
      std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (unsigned int q = 0; q < input_data.solution_gradients.size(); ++q) {
      dealii::Tensor<2, dim> displacement_gradient;
      for (unsigned int component = 0; component < dim; ++component) {
        for (unsigned int d = 0; d < dim; ++d) {
          displacement_gradient[component][d] =
              input_data.solution_gradients[q][component][d];
        }
      }

      const dealii::SymmetricTensor<2, dim> strain = dealii::symmetrize(displacement_gradient);
      const dealii::SymmetricTensor<2, dim> stress =
          lambda_ * dealii::trace(strain) * dealii::unit_symmetric_tensor<dim>() +
          2.0 * mu_ * strain;

      // Embed the stress in 3d so that the equivalent stress is the usual one
      // also for the plane-strain 2d model.
      dealii::SymmetricTensor<2, 3> stress_3d;
      for (unsigned int i = 0; i < dim; ++i) {
        for (unsigned int j = 0; j < dim; ++j) {
          stress_3d[i][j] = stress[i][j];
        }
      }
      if constexpr (dim == 2) {
        stress_3d[2][2] = lambda_ * dealii::trace(strain);
      }

      const dealii::SymmetricTensor<2, 3> deviator =
          stress_3d - (dealii::trace(stress_3d) / 3.0) * dealii::unit_symmetric_tensor<3>();
      computed_quantities[q][0] = std::sqrt(1.5 * (deviator * deviator));
    }
  }

private:
  const double lambda_;
  const double mu_;
};

} // namespace

template <int dim> const BackendInfo &LinearElasticity<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-elasticity";
    info.name = "deal.II Linear Elasticity";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::static_structural};
    return info;
  }();
  return backend_info;
}

template <int dim> void LinearElasticity<dim>::prepare(const Study &study) {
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

template <int dim> void LinearElasticity<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("LinearElasticity::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  iterations_ = 0;
  initial_residual_ = 0.0;
  final_residual_ = 0.0;
  strain_energy_ = 0.0;
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void LinearElasticity<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string LinearElasticity<dim>::status() const { return status_; }

template <int dim> void LinearElasticity<dim>::solve() {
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

  const ElasticMaterial material = parse_material(study_);
  const BoundaryConditions boundary = parse_boundary_conditions<dim>(study_, meta);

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

  const dealii::FESystem<dim> fe_system(*fe, dim);
  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe_system);

  dealii::AffineConstraints<double> constraints;
  const dealii::Functions::ZeroFunction<dim> zero_displacement(dim);
  for (const auto &[id, components] : boundary.fixed) {
    // An empty component list selects every component (plain `fixed`).
    dealii::ComponentMask mask;
    if (!components.empty()) {
      mask = dealii::ComponentMask(dim, false);
      for (const unsigned int component : components) {
        mask.set(component, true);
      }
    }
    dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id,
                                                    zero_displacement, constraints,
                                                    mask);
  }
  for (const auto &[id, expression] : boundary.displacement) {
    dealii::FunctionParser<dim> prescribed(dim);
    initialize_expression<dim>(prescribed, expression, "boundary displacement");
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

  const dealii::FEValuesExtractors::Vector displacements(0);
  dealii::FEValues<dim> fe_values(*mapping, fe_system, *quadrature,
                                 dealii::update_values | dealii::update_gradients |
                                     dealii::update_quadrature_points |
                                     dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe_system.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  dealii::Vector<double> body_force(dim);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi(dofs_per_cell);

  const double lambda = material.lambda();
  const double mu = material.mu();

  // Stiffness matrix, step-8 style: eps(v) : C : eps(u) with
  // C : eps = lambda * trace(eps) * I + 2 * mu * eps.
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("linear elasticity solve cancelled");
    }
    fe_values.reinit(cell);
    cell_matrix = 0.0;
    cell_rhs = 0.0;
    for (unsigned int q = 0; q < n_q_points; ++q) {
      for (unsigned int k = 0; k < dofs_per_cell; ++k) {
        symgrad_phi[k] = fe_values[displacements].symmetric_gradient(k, q);
      }
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          cell_matrix(i, j) +=
              (lambda * dealii::trace(symgrad_phi[i]) * dealii::trace(symgrad_phi[j]) +
               2.0 * mu * (symgrad_phi[i] * symgrad_phi[j])) *
              fe_values.JxW(q);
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
    constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices,
                                           system_matrix, system_rhs);
  }

  // Neumann traction along the outward normal, integrated on boundary faces.
  if (!boundary.traction.empty()) {
    dealii::FEFaceValues<dim> fe_face_values(
        *mapping, fe_system, *face_quadrature,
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
          const dealii::Tensor<1, dim> traction =
              found->second * fe_face_values.normal_vector(q);
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            cell_rhs(i) += (fe_face_values[displacements].value(i, q) * traction) *
                           fe_face_values.JxW(q);
          }
        }
        cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(cell_rhs, local_dof_indices, system_rhs);
      }
    }
  }

  const double rhs_norm = system_rhs.l2_norm();
  initial_residual_ = rhs_norm;
  dealii::SolverControl solver_control(
      max_iterations, tolerance * (rhs_norm > 0.0 ? rhs_norm : 1.0));
  dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
  dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
  preconditioner.initialize(system_matrix, 1.2);
  solver.solve(system_matrix, solution, system_rhs, preconditioner);
  constraints.distribute(solution);
  iterations_ = solver_control.last_step();
  final_residual_ = solver_control.last_value();

  // Strain energy of the discrete solution: 1/2 u^T K u. The constrained
  // matrix has identity rows for the (homogeneous) Dirichlet dofs, so this is
  // the energy of the free dofs only.
  dealii::Vector<double> matrix_times_solution(dof_handler.n_dofs());
  system_matrix.vmult(matrix_times_solution, solution);
  strain_energy_ = 0.5 * (solution * matrix_times_solution);

  // Output: displacement as a vector field plus the von Mises stress.
  std::vector<std::string> displacement_names(dim, "displacement");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      displacement_interpretation(dim,
                                  dealii::DataComponentInterpretation::
                                      component_is_part_of_vector);
  VonMisesPostprocessor<dim> von_mises(lambda, mu);
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution, displacement_names,
                           displacement_interpretation);
  data_out.add_data_vector(dof_handler, solution, von_mises);
  data_out.build_patches(*mapping, degree);

  // Plain text keeps the VTU readable and diffable by the verification
  // harness, like the thermal solver's output.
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
  // Full precision keeps the ASCII coordinates and values bit-identical to
  // the doubles they were produced from (the default is six digits), so the
  // parallel/verification comparisons can match points exactly.
  output << std::setprecision(17);
  data_out.write_vtu(output);
  if (!output) {
    throw std::runtime_error("failed to write output file '" + output_path_ + "'");
  }
}

template class LinearElasticity<2>;
template class LinearElasticity<3>;

} // namespace fem
