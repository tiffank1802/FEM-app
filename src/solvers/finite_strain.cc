#include <fem/solvers/finite_strain.h>

#include <fem/io/mesh_reader.h>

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
#include <limits>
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
constexpr std::string_view fixed_prefix = "fixed";

/// Backtracking line search: at most this many step halvings per Newton step.
constexpr unsigned int max_line_search_halvings = 10;

/// Armijo constant of the sufficient decrease condition.
constexpr double line_search_sufficient_decrease = 1e-4;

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

/// Isotropic compressible Neo-Hookean material in MPa (mm/MPa units, like
/// LinearElasticity).
struct NeoHookeanMaterial {
  double youngs_modulus = default_youngs_modulus;
  double poisson_ratio = default_poisson_ratio;

  double lambda() const {
    return youngs_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
  }

  double mu() const { return youngs_modulus / (2.0 * (1.0 + poisson_ratio)); }
};

NeoHookeanMaterial parse_material(const Study &study) {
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
        std::string("finite-strain elasticity requires a material named '") + domain_material +
        "' in the study materials (available: " + (available.empty() ? "none" : available) + ")");
  }

  NeoHookeanMaterial material;
  std::istringstream stream(entry->second);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      throw std::runtime_error("material '" + std::string(domain_material) + "' entry '" + item +
                               "' is not of the form key=value");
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
  /// Uniform nominal traction in MPa along the outward normal of the
  /// reference configuration on these boundaries.
  std::map<dealii::types::boundary_id, double> traction;
};

/// Parses `fixed`, `fixed-<component>` and `traction=<value>` specifications.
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
      throw std::runtime_error("unknown boundary name '" + name +
                               "' (known: " + (known.empty() ? "none" : known) + ")");
    }
    const dealii::types::boundary_id id = found->second;
    const std::string spec = trim(value);

    if (spec == "fixed") {
      if (conditions.traction.count(id) != 0) {
        throw std::runtime_error("boundary '" + name + "' has both fixed and traction conditions");
      }
      conditions.fixed[id]; // empty component set: fix every component
    } else if (spec.starts_with(fixed_prefix)) {
      // fixed-x / fixed-y / fixed-z: zero displacement in one component, the
      // usual symmetry condition on a plane normal to that component.
      if (spec.size() != fixed_prefix.size() + 2 || spec[fixed_prefix.size()] != '-') {
        throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + value +
                                 "' (expected 'fixed', 'fixed-x', 'fixed-y', 'fixed-z' "
                                 "or 'traction=<value>')");
      }
      const char component_name = spec.back();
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
      if (conditions.traction.count(id) != 0) {
        throw std::runtime_error("boundary '" + name + "' has both fixed and traction conditions");
      }
      conditions.fixed[id].insert(component);
    } else if (spec.starts_with(traction_prefix)) {
      if (conditions.fixed.count(id) != 0) {
        throw std::runtime_error("boundary '" + name + "' has both fixed and traction conditions");
      }
      const double magnitude = parse_double(trim(spec.substr(traction_prefix.size())),
                                            "boundary '" + name + "' traction");
      if (magnitude == 0.0) {
        throw std::runtime_error("boundary '" + name + "' traction must be non-zero");
      }
      conditions.traction[id] = magnitude;
    } else {
      throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + value +
                               "' (expected 'fixed', 'fixed-x', 'fixed-y', 'fixed-z' or "
                               "'traction=<value>')");
    }
  }
  return conditions;
}

/// Identity of second order, `I`.
template <int dim> dealii::Tensor<2, dim> identity_tensor() {
  dealii::Tensor<2, dim> identity;
  for (unsigned int i = 0; i < dim; ++i) {
    identity[i][i] = 1.0;
  }
  return identity;
}

/// First Piola-Kirchhoff stress of the Neo-Hookean energy
/// `Psi = mu/2 (F:F - dim) - mu ln J + lambda/2 (ln J)^2`:
///
///     P = mu (F - F^-T) + lambda ln J F^-T.
template <int dim>
dealii::Tensor<2, dim> neo_hookean_stress(const dealii::Tensor<2, dim> &F,
                                          const dealii::Tensor<2, dim> &F_inv_T, const double det_F,
                                          const double lambda, const double mu) {
  return mu * (F - F_inv_T) + lambda * std::log(det_F) * F_inv_T;
}

/// Consistent tangent `A = dP/dF` of the Neo-Hookean energy:
///
///     A_iJkL = mu delta_ik delta_JL
///              + (mu - lambda ln J) F^-T_iL F^-T_kJ
///              + lambda F^-T_iJ F^-T_kL.
///
/// It keeps the major symmetry `A_iJkL = A_kLiJ`.
template <int dim>
dealii::Tensor<4, dim> neo_hookean_tangent(const dealii::Tensor<2, dim> &F_inv_T,
                                           const double det_F, const double lambda,
                                           const double mu) {
  dealii::Tensor<4, dim> tangent;
  const double log_J = std::log(det_F);
  for (unsigned int i = 0; i < dim; ++i) {
    for (unsigned int J = 0; J < dim; ++J) {
      for (unsigned int k = 0; k < dim; ++k) {
        for (unsigned int L = 0; L < dim; ++L) {
          tangent[i][J][k][L] = mu * (i == k ? 1.0 : 0.0) * (J == L ? 1.0 : 0.0) +
                                (mu - lambda * log_J) * F_inv_T[i][L] * F_inv_T[k][J] +
                                lambda * F_inv_T[i][J] * F_inv_T[k][L];
        }
      }
    }
  }
  return tangent;
}

/// Elastic strain energy density of the Neo-Hookean model.
template <int dim>
double neo_hookean_energy(const dealii::Tensor<2, dim> &F, const double det_F, const double lambda,
                          const double mu) {
  const double log_J = std::log(det_F);
  return 0.5 * mu * (dealii::scalar_product(F, F) - dim) - mu * log_J +
         0.5 * lambda * log_J * log_J;
}

/// `a : A : b` for a second-order `a`, `b` and a fourth-order `A`, with the
/// index order `A_iJkL`.
template <int dim>
double double_dot(const dealii::Tensor<2, dim> &a, const dealii::Tensor<4, dim> &A,
                  const dealii::Tensor<2, dim> &b) {
  double value = 0.0;
  for (unsigned int i = 0; i < dim; ++i) {
    for (unsigned int J = 0; J < dim; ++J) {
      for (unsigned int k = 0; k < dim; ++k) {
        for (unsigned int L = 0; L < dim; ++L) {
          value += a[i][J] * A[i][J][k][L] * b[k][L];
        }
      }
    }
  }
  return value;
}

/// Cauchy stress `sigma = J^-1 P F^T` and `det F`, evaluated at the output
/// points from the displacement solution.
template <int dim> class CauchyStressAndDetF : public dealii::DataPostprocessor<dim> {
public:
  CauchyStressAndDetF(const double lambda, const double mu) : lambda_(lambda), mu_(mu) {}

  std::vector<std::string> get_names() const override {
    static const char *const suffixes[3][3] = {
        {"xx", "xy", "xz"}, {"yx", "yy", "yz"}, {"zx", "zy", "zz"}};
    std::vector<std::string> names;
    for (unsigned int i = 0; i < dim; ++i) {
      for (unsigned int j = 0; j < dim; ++j) {
        names.push_back("cauchy_stress_" + std::string(suffixes[i][j]));
      }
    }
    names.push_back("det_F");
    return names;
  }

  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
  get_data_component_interpretation() const override {
    return std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>(
        dim * dim + 1, dealii::DataComponentInterpretation::component_is_scalar);
  }

  dealii::UpdateFlags get_needed_update_flags() const override { return dealii::update_gradients; }

  void
  evaluate_vector_field(const dealii::DataPostprocessorInputs::Vector<dim> &input_data,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (unsigned int q = 0; q < input_data.solution_gradients.size(); ++q) {
      dealii::Tensor<2, dim> F = identity_tensor<dim>();
      for (unsigned int i = 0; i < dim; ++i) {
        for (unsigned int j = 0; j < dim; ++j) {
          F[i][j] += input_data.solution_gradients[q][i][j]; // F = I + Grad u
        }
      }
      const double det_F = dealii::determinant(F);
      const dealii::Tensor<2, dim> F_inv_T = dealii::transpose(dealii::invert(F));
      const dealii::Tensor<2, dim> P = neo_hookean_stress(F, F_inv_T, det_F, lambda_, mu_);

      // sigma = J^-1 P F^T (written out: deal.II's Tensor operator* contracts
      // the last index of the first factor with the first index of the
      // second, so the matrix product needs explicit loops).
      unsigned int component = 0;
      for (unsigned int i = 0; i < dim; ++i) {
        for (unsigned int k = 0; k < dim; ++k) {
          double sigma = 0.0;
          for (unsigned int J = 0; J < dim; ++J) {
            sigma += P[i][J] * F[k][J];
          }
          computed_quantities[q][component++] = sigma / det_F;
        }
      }
      computed_quantities[q][component] = det_F;
    }
  }

private:
  const double lambda_;
  const double mu_;
};

} // namespace

template <int dim> const BackendInfo &FiniteStrainElasticity<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-finite-strain";
    info.name = "deal.II Finite-Strain Hyperelasticity";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::static_structural};
    return info;
  }();
  return backend_info;
}

template <int dim> void FiniteStrainElasticity<dim>::prepare(const Study &study) {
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

template <int dim> void FiniteStrainElasticity<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("FiniteStrainElasticity::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  newton_iterations_ = 0;
  min_det_F_ = 1.0;
  max_det_F_ = 1.0;
  elastic_energy_ = 0.0;
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void FiniteStrainElasticity<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string FiniteStrainElasticity<dim>::status() const { return status_; }

template <int dim> void FiniteStrainElasticity<dim>::solve() {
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

  const NeoHookeanMaterial material = parse_material(study_);
  const BoundaryConditions boundary = parse_boundary_conditions<dim>(study_, meta);

  unsigned int degree = 1;
  if (const auto found = study_.solver_parameters.find("degree");
      found != study_.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }
  unsigned int max_newton_iterations = 25;
  if (const auto found = study_.solver_parameters.find("max_iterations");
      found != study_.solver_parameters.end()) {
    max_newton_iterations =
        parse_positive_integer(found->second, "solver parameter 'max_iterations'");
  }
  unsigned int load_steps = 1;
  if (const auto found = study_.solver_parameters.find("load_steps");
      found != study_.solver_parameters.end()) {
    load_steps = parse_positive_integer(found->second, "solver parameter 'load_steps'");
  }
  double newton_tolerance = 1e-8;
  if (const auto found = study_.solver_parameters.find("tolerance");
      found != study_.solver_parameters.end()) {
    newton_tolerance = parse_double(found->second, "solver parameter 'tolerance'");
    if (!(newton_tolerance > 0.0 && newton_tolerance < 1.0)) {
      throw std::runtime_error("solver parameter 'tolerance' must be in (0, 1), got " +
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
    dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, zero_displacement,
                                                     constraints, mask);
  }
  constraints.close();

  dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                          /*keep_constrained_dofs=*/false);
  dealii::SparsityPattern sparsity_pattern;
  sparsity_pattern.copy_from(dsp);
  dealii::SparseMatrix<double> tangent_matrix(sparsity_pattern);

  dealii::Vector<double> solution(dof_handler.n_dofs());
  dealii::Vector<double> internal_force(dof_handler.n_dofs());
  dealii::Vector<double> external_force(dof_handler.n_dofs());
  dealii::Vector<double> residual(dof_handler.n_dofs());
  dealii::Vector<double> newton_update(dof_handler.n_dofs());
  dealii::Vector<double> trial_solution(dof_handler.n_dofs());
  dealii::Vector<double> trial_internal_force(dof_handler.n_dofs());
  dealii::Vector<double> trial_residual(dof_handler.n_dofs());

  const dealii::FEValuesExtractors::Vector displacements(0);
  dealii::FEValues<dim> fe_values(*mapping, fe_system, *quadrature,
                                  dealii::update_gradients | dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe_system.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;

  std::vector<dealii::Tensor<2, dim>> displacement_gradients(n_q_points);
  std::vector<dealii::Tensor<2, dim>> shape_gradients(dofs_per_cell);
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_internal_force(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

  const double lambda = material.lambda();
  const double mu = material.mu();

  // Assembles the internal force and, when @p tangent is not null, the
  // consistent tangent at @p state. Returns false when a quadrature point has
  // det F <= 0 (a trial state of the line search): the logarithmic energy is
  // not defined there, so the step is rejected instead of evaluated.
  const auto assemble = [&](const dealii::Vector<double> &state,
                            dealii::SparseMatrix<double> *tangent,
                            dealii::Vector<double> &internal) -> bool {
    if (tangent != nullptr) {
      *tangent = 0.0;
    }
    internal = 0.0;
    bool admissible = true;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (cancelled_.load()) {
        throw std::runtime_error("finite-strain elasticity solve cancelled");
      }
      fe_values.reinit(cell);
      fe_values[displacements].get_function_gradients(state, displacement_gradients);
      cell_matrix = 0.0;
      cell_internal_force = 0.0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        const dealii::Tensor<2, dim> F = identity_tensor<dim>() + displacement_gradients[q];
        const double det_F = dealii::determinant(F);
        if (!(det_F > 0.0)) {
          admissible = false;
          continue;
        }
        const dealii::Tensor<2, dim> F_inv_T = dealii::transpose(dealii::invert(F));
        const dealii::Tensor<2, dim> P = neo_hookean_stress(F, F_inv_T, det_F, lambda, mu);
        const dealii::Tensor<4, dim> A = neo_hookean_tangent(F_inv_T, det_F, lambda, mu);
        for (unsigned int k = 0; k < dofs_per_cell; ++k) {
          shape_gradients[k] = fe_values[displacements].gradient(k, q);
        }
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          cell_internal_force(i) +=
              dealii::scalar_product(P, shape_gradients[i]) * fe_values.JxW(q);
          if (tangent != nullptr) {
            for (unsigned int j = 0; j < dofs_per_cell; ++j) {
              cell_matrix(i, j) +=
                  double_dot(shape_gradients[i], A, shape_gradients[j]) * fe_values.JxW(q);
            }
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      if (tangent != nullptr) {
        constraints.distribute_local_to_global(cell_matrix, local_dof_indices, *tangent);
      }
      constraints.distribute_local_to_global(cell_internal_force, local_dof_indices, internal);
    }
    return admissible;
  };

  // Dead-load traction along the outward normal of the reference
  // configuration, integrated on boundary faces.
  const auto assemble_external_force = [&](const double scale) {
    external_force = 0.0;
    if (boundary.traction.empty()) {
      return;
    }
    dealii::FEFaceValues<dim> fe_face_values(*mapping, fe_system, *face_quadrature,
                                             dealii::update_values | dealii::update_normal_vectors |
                                                 dealii::update_JxW_values);
    dealii::Vector<double> cell_rhs(dofs_per_cell);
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
              (scale * found->second) * fe_face_values.normal_vector(q);
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            cell_rhs(i) +=
                (fe_face_values[displacements].value(i, q) * traction) * fe_face_values.JxW(q);
          }
        }
        cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(cell_rhs, local_dof_indices, external_force);
      }
    }
  };

  for (unsigned int step = 1; step <= load_steps; ++step) {
    assemble_external_force(static_cast<double>(step) / load_steps);

    double reference_norm = -1.0;
    bool converged = false;
    for (unsigned int iteration = 0; iteration < max_newton_iterations; ++iteration) {
      if (!assemble(solution, &tangent_matrix, internal_force)) {
        throw std::runtime_error("finite-strain elasticity: det F <= 0 at the Newton iterate");
      }
      residual = external_force;
      residual -= internal_force;
      const double residual_norm = residual.l2_norm();
      if (reference_norm < 0.0) {
        reference_norm = std::max(residual_norm, 1e-12);
      }
      if (residual_norm == 0.0 || residual_norm <= newton_tolerance * reference_norm) {
        converged = true;
        break;
      }

      dealii::SolverControl solver_control(
          std::max<unsigned int>(1000u, 10u * dof_handler.n_dofs()), 1e-10 * residual_norm);
      dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
      dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
      preconditioner.initialize(tangent_matrix, 1.2);
      newton_update = 0.0;
      solver.solve(tangent_matrix, newton_update, residual, preconditioner);
      constraints.distribute(newton_update);

      // Backtracking line search on the residual norm (Armijo-type sufficient
      // decrease), rejecting steps with det F <= 0.
      double alpha = 1.0;
      bool accepted = false;
      for (unsigned int halving = 0; halving <= max_line_search_halvings; ++halving, alpha *= 0.5) {
        trial_solution = solution;
        trial_solution.add(alpha, newton_update);
        constraints.distribute(trial_solution);
        const bool admissible = assemble(trial_solution, nullptr, trial_internal_force);
        trial_residual = external_force;
        trial_residual -= trial_internal_force;
        if (admissible && trial_residual.l2_norm() <=
                              (1.0 - line_search_sufficient_decrease * alpha) * residual_norm) {
          accepted = true;
          break;
        }
      }
      if (!accepted) {
        throw std::runtime_error(
            "finite-strain elasticity line search failed to find a decreasing step in "
            "load step " +
            std::to_string(step) + "/" + std::to_string(load_steps) +
            " after Newton "
            "iteration " +
            std::to_string(iteration + 1));
      }
      solution = trial_solution;
      ++newton_iterations_;
    }
    if (!converged) {
      throw std::runtime_error(
          "finite-strain elasticity Newton solve did not converge in load step " +
          std::to_string(step) + "/" + std::to_string(load_steps) + " after " +
          std::to_string(max_newton_iterations) + " iterations");
    }
  }
  constraints.distribute(solution);

  // Energy and det F range of the converged solution.
  min_det_F_ = std::numeric_limits<double>::max();
  max_det_F_ = std::numeric_limits<double>::lowest();
  elastic_energy_ = 0.0;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    fe_values.reinit(cell);
    fe_values[displacements].get_function_gradients(solution, displacement_gradients);
    for (unsigned int q = 0; q < n_q_points; ++q) {
      const dealii::Tensor<2, dim> F = identity_tensor<dim>() + displacement_gradients[q];
      const double det_F = dealii::determinant(F);
      min_det_F_ = std::min(min_det_F_, det_F);
      max_det_F_ = std::max(max_det_F_, det_F);
      elastic_energy_ += neo_hookean_energy(F, det_F, lambda, mu) * fe_values.JxW(q);
    }
  }

  // Output: displacement plus the Cauchy stress and det F evaluated at the
  // patch points.
  std::vector<std::string> displacement_names(dim, "displacement");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      displacement_interpretation(dim,
                                  dealii::DataComponentInterpretation::component_is_part_of_vector);
  CauchyStressAndDetF<dim> cauchy_stress_and_det_F(lambda, mu);
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution, displacement_names, displacement_interpretation);
  data_out.add_data_vector(dof_handler, solution, cauchy_stress_and_det_F);
  data_out.build_patches(*mapping, degree);

  // Plain text keeps the VTU readable and diffable by the verification
  // harness, like the other structural solvers' output.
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
  // the doubles they were produced from.
  output << std::setprecision(17);
  data_out.write_vtu(output);
  if (!output) {
    throw std::runtime_error("failed to write output file '" + output_path_ + "'");
  }
}

template class FiniteStrainElasticity<2>;
template class FiniteStrainElasticity<3>;

} // namespace fem
