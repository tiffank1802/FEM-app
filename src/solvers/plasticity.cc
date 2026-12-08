#include <fem/solvers/plasticity.h>

#include <fem/io/mesh_reader.h>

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
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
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
constexpr double default_yield_stress = 235.0; // MPa
constexpr double default_hardening = 0.0;      // MPa
constexpr const char *domain_material = "domain";
constexpr std::string_view traction_prefix = "traction=";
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

/// Isotropic elastoplastic material in MPa (mm/MPa units, like
/// LinearElasticity).
struct PlasticMaterial {
  double youngs_modulus = default_youngs_modulus;
  double poisson_ratio = default_poisson_ratio;
  double yield_stress = default_yield_stress;
  double hardening = default_hardening;

  double lambda() const {
    return youngs_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
  }

  double mu() const { return youngs_modulus / (2.0 * (1.0 + poisson_ratio)); }
};

PlasticMaterial parse_material(const Study &study) {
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
        std::string("plasticity requires a material named '") + domain_material +
        "' in the study materials (available: " + (available.empty() ? "none" : available) + ")");
  }

  PlasticMaterial material;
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
    } else if (key == "yield_stress") {
      material.yield_stress = parse_double(value, "material 'domain' yield_stress");
    } else if (key == "hardening") {
      material.hardening = parse_double(value, "material 'domain' hardening");
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key +
                               "' (supported: E, nu, yield_stress, hardening)");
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
  if (!(material.yield_stress > 0.0)) {
    throw std::runtime_error("material 'domain' needs a positive yield stress, got " +
                             std::to_string(material.yield_stress));
  }
  if (!(material.hardening >= 0.0)) {
    throw std::runtime_error("material 'domain' needs a non-negative hardening modulus, got " +
                             std::to_string(material.hardening));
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
};

/// Parses `fixed`, `fixed-<component>` and `traction=<value>` specifications.
///
/// @p dim is the mesh dimension; it validates component names so that
/// `fixed-z` is rejected on a 2d mesh.
BoundaryConditions parse_boundary_conditions(const Study &study, const MeshMeta &meta,
                                             const unsigned int dim) {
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

/// Per-quadrature-point history of the plastic model.
///
/// The plastic strain tensor is stored in 3d so that the 2d plane-strain model
/// keeps its out-of-plane plastic strain, which is generally non-zero even
/// though the total out-of-plane strain is zero.
struct QpState {
  dealii::SymmetricTensor<2, 3> plastic_strain;
  double equivalent_plastic_strain = 0.0;
};

/// Result of the return mapping at one quadrature point.
struct QpResponse {
  dealii::SymmetricTensor<2, 3> stress;
  dealii::SymmetricTensor<4, 3> tangent;
  QpState state;
};

/// Radial return mapping of small-strain J2 plasticity with linear isotropic
/// hardening, plus the algorithmic (consistent) tangent.
///
/// @p strain is the total strain, @p committed the converged history of the
/// previous load step. The history is never modified inside a Newton
/// iteration: every evaluation starts again from @p committed.
QpResponse return_mapping(const dealii::SymmetricTensor<2, 3> &strain, const QpState &committed,
                          const PlasticMaterial &material) {
  const double lambda = material.lambda();
  const double mu = material.mu();
  const dealii::SymmetricTensor<2, 3> identity = dealii::unit_symmetric_tensor<3>();

  const dealii::SymmetricTensor<2, 3> elastic_strain = strain - committed.plastic_strain;
  const dealii::SymmetricTensor<2, 3> trial_stress =
      lambda * dealii::trace(elastic_strain) * identity + 2.0 * mu * elastic_strain;
  const dealii::SymmetricTensor<2, 3> trial_deviator = dealii::deviator(trial_stress);
  const double trial_mises = std::sqrt(1.5 * (trial_deviator * trial_deviator));

  QpResponse response;
  response.state = committed;

  const double current_yield =
      material.yield_stress + material.hardening * committed.equivalent_plastic_strain;
  if (trial_mises <= current_yield) {
    // Elastic: the trial state is admissible.
    response.stress = trial_stress;
    response.tangent = lambda * outer_product(identity, identity) +
                       2.0 * mu * dealii::identity_tensor<3, double>();
    return response;
  }

  const double delta_gamma = (trial_mises - current_yield) / (3.0 * mu + material.hardening);
  const dealii::SymmetricTensor<2, 3> flow_direction =
      trial_deviator / std::sqrt(trial_deviator * trial_deviator);

  response.stress = trial_stress - 2.0 * mu * delta_gamma * std::sqrt(1.5) * flow_direction;
  response.state.plastic_strain =
      committed.plastic_strain + std::sqrt(1.5) * delta_gamma * flow_direction;
  response.state.equivalent_plastic_strain = committed.equivalent_plastic_strain + delta_gamma;

  // Consistent tangent of the return mapping:
  //   C_ep = lambda I(x)I + 2 mu I_sym - 6 mu^2 dgamma/q I_dev
  //          - 6 mu^2 (1/(3 mu + H) - dgamma/q) N(x)N
  // with N the unit deviator. It reduces to the elastic tangent when
  // dgamma -> 0. Note that the volumetric part of I_sym stays elastic, so
  // I_sym must not be folded into I_dev.
  response.tangent =
      lambda * outer_product(identity, identity) + 2.0 * mu * dealii::identity_tensor<3, double>() -
      6.0 * mu * mu * delta_gamma / trial_mises * dealii::deviator_tensor<3, double>() -
      6.0 * mu * mu * (1.0 / (3.0 * mu + material.hardening) - delta_gamma / trial_mises) *
          outer_product(flow_direction, flow_direction);
  return response;
}

/// Embeds an in-plane strain (or stress part) into 3d with a zero
/// out-of-plane component: the plane-strain kinematics of the 2d model.
template <int dim>
dealii::SymmetricTensor<2, 3> embed_plane_strain(const dealii::SymmetricTensor<2, dim> &tensor) {
  dealii::SymmetricTensor<2, 3> result;
  for (unsigned int i = 0; i < dim; ++i) {
    for (unsigned int j = 0; j < dim; ++j) {
      result[i][j] = tensor[i][j];
    }
  }
  return result;
}

/// In-plane part of a 3d stress-like tensor.
template <int dim>
dealii::SymmetricTensor<2, dim> in_plane(const dealii::SymmetricTensor<2, 3> &tensor) {
  dealii::SymmetricTensor<2, dim> result;
  for (unsigned int i = 0; i < dim; ++i) {
    for (unsigned int j = 0; j < dim; ++j) {
      result[i][j] = tensor[i][j];
    }
  }
  return result;
}

/// In-plane part of a 3d tangent: the rows and columns of the plane-strain
/// degrees of freedom. The out-of-plane strain is held fixed (zero), so this
/// is the correct linearisation for the 2d model.
template <int dim>
dealii::SymmetricTensor<4, dim> in_plane(const dealii::SymmetricTensor<4, 3> &tensor) {
  dealii::SymmetricTensor<4, dim> result;
  for (unsigned int i = 0; i < dim; ++i) {
    for (unsigned int j = 0; j < dim; ++j) {
      for (unsigned int k = 0; k < dim; ++k) {
        for (unsigned int l = 0; l < dim; ++l) {
          result[i][j][k][l] = tensor[i][j][k][l];
        }
      }
    }
  }
  return result;
}

double von_mises_stress(const dealii::SymmetricTensor<2, 3> &stress) {
  const dealii::SymmetricTensor<2, 3> deviator = dealii::deviator(stress);
  return std::sqrt(1.5 * (deviator * deviator));
}

} // namespace

template <int dim> const BackendInfo &Plasticity<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-plasticity";
    info.name = "deal.II J2 Plasticity";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::static_structural};
    return info;
  }();
  return backend_info;
}

template <int dim> void Plasticity<dim>::prepare(const Study &study) {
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

template <int dim> void Plasticity<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("Plasticity::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  newton_iterations_ = 0;
  max_equivalent_plastic_strain_ = 0.0;
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void Plasticity<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string Plasticity<dim>::status() const { return status_; }

template <int dim> void Plasticity<dim>::solve() {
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

  const PlasticMaterial material = parse_material(study_);
  const BoundaryConditions boundary = parse_boundary_conditions(study_, meta, dim);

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

  const dealii::FEValuesExtractors::Vector displacements(0);
  dealii::FEValues<dim> fe_values(*mapping, fe_system, *quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe_system.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  const unsigned int n_cells = triangulation.n_active_cells();

  // Plastic history, one entry per (cell, quadrature point).
  std::vector<QpState> committed(static_cast<std::size_t>(n_cells) * n_q_points);
  std::vector<dealii::SymmetricTensor<2, 3>> qp_stress(static_cast<std::size_t>(n_cells) *
                                                       n_q_points);

  std::vector<dealii::Tensor<2, dim>> displacement_gradients(n_q_points);
  std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi(dofs_per_cell);
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_residual(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

  // Assembles the tangent and the internal force at @p state. The return
  // mapping always starts from the committed history, so Newton iterations do
  // not alter the plastic state.
  const auto assemble_tangent_and_internal_force = [&](const dealii::Vector<double> &state) {
    tangent_matrix = 0.0;
    internal_force = 0.0;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (cancelled_.load()) {
        throw std::runtime_error("plasticity solve cancelled");
      }
      fe_values.reinit(cell);
      fe_values[displacements].get_function_gradients(state, displacement_gradients);
      cell_matrix = 0.0;
      cell_residual = 0.0;
      const unsigned int cell_index = cell->active_cell_index();
      for (unsigned int q = 0; q < n_q_points; ++q) {
        const dealii::SymmetricTensor<2, 3> strain_3d =
            embed_plane_strain<dim>(dealii::symmetrize(displacement_gradients[q]));
        const QpResponse response = return_mapping(
            strain_3d, committed[static_cast<std::size_t>(cell_index) * n_q_points + q], material);
        const dealii::SymmetricTensor<2, dim> stress = in_plane<dim>(response.stress);
        const dealii::SymmetricTensor<4, dim> tangent = in_plane<dim>(response.tangent);
        for (unsigned int k = 0; k < dofs_per_cell; ++k) {
          symgrad_phi[k] = fe_values[displacements].symmetric_gradient(k, q);
        }
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          cell_residual(i) += (symgrad_phi[i] * stress) * fe_values.JxW(q);
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            cell_matrix(i, j) += (symgrad_phi[i] * (tangent * symgrad_phi[j])) * fe_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      constraints.distribute_local_to_global(cell_matrix, local_dof_indices, tangent_matrix);
      constraints.distribute_local_to_global(cell_residual, local_dof_indices, internal_force);
    }
  };

  // Neumann traction along the outward normal, integrated on boundary faces.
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

  // Recomputes stress and history at the converged solution and commits it as
  // the starting point of the next load step.
  const auto commit_history = [&](const dealii::Vector<double> &state) {
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      fe_values[displacements].get_function_gradients(state, displacement_gradients);
      const unsigned int cell_index = cell->active_cell_index();
      for (unsigned int q = 0; q < n_q_points; ++q) {
        const std::size_t index = static_cast<std::size_t>(cell_index) * n_q_points + q;
        const QpResponse response =
            return_mapping(embed_plane_strain<dim>(dealii::symmetrize(displacement_gradients[q])),
                           committed[index], material);
        committed[index] = response.state;
        qp_stress[index] = response.stress;
      }
    }
  };

  for (unsigned int step = 1; step <= load_steps; ++step) {
    assemble_external_force(static_cast<double>(step) / load_steps);

    double first_residual_norm = -1.0;
    bool converged = false;
    for (unsigned int iteration = 0; iteration < max_newton_iterations; ++iteration) {
      assemble_tangent_and_internal_force(solution);
      residual = external_force;
      residual -= internal_force;
      const double residual_norm = residual.l2_norm();
      if (first_residual_norm < 0.0) {
        first_residual_norm = residual_norm;
      }
      const double reference = std::max(first_residual_norm, 1e-12);
      if (residual_norm == 0.0 || residual_norm <= newton_tolerance * reference) {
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
      solution += newton_update;
      ++newton_iterations_;
    }
    if (!converged) {
      throw std::runtime_error("plasticity Newton solve did not converge in load step " +
                               std::to_string(step) + "/" + std::to_string(load_steps) + " after " +
                               std::to_string(max_newton_iterations) + " iterations");
    }
    commit_history(solution);
  }
  constraints.distribute(solution);

  for (const QpState &state : committed) {
    max_equivalent_plastic_strain_ =
        std::max(max_equivalent_plastic_strain_, state.equivalent_plastic_strain);
  }

  // Output: displacement plus the quadrature-point stress and equivalent
  // plastic strain projected onto a scalar field of the same degree.
  std::unique_ptr<dealii::FiniteElement<dim>> scalar_fe;
  if (simplex) {
    scalar_fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree);
  } else {
    scalar_fe = std::make_unique<dealii::FE_Q<dim>>(degree);
  }
  dealii::DoFHandler<dim> scalar_dof_handler(triangulation);
  scalar_dof_handler.distribute_dofs(*scalar_fe);
  dealii::Vector<double> von_mises_values(scalar_dof_handler.n_dofs());
  dealii::Vector<double> alpha_values(scalar_dof_handler.n_dofs());
  {
    // Lumped L2 projection: value_i = sum_q N_i f JxW / sum_q N_i JxW.
    dealii::Vector<double> mass(scalar_dof_handler.n_dofs());
    dealii::FEValues<dim> scalar_fe_values(*mapping, *scalar_fe, *quadrature,
                                           dealii::update_values | dealii::update_JxW_values);
    const unsigned int scalar_dofs_per_cell = scalar_fe->n_dofs_per_cell();
    std::vector<dealii::types::global_dof_index> scalar_local_indices(scalar_dofs_per_cell);
    std::vector<double> local_mass(scalar_dofs_per_cell);
    std::vector<double> local_von_mises(scalar_dofs_per_cell);
    std::vector<double> local_alpha(scalar_dofs_per_cell);
    for (const auto &cell : scalar_dof_handler.active_cell_iterators()) {
      scalar_fe_values.reinit(cell);
      cell->get_dof_indices(scalar_local_indices);
      std::fill(local_mass.begin(), local_mass.end(), 0.0);
      std::fill(local_von_mises.begin(), local_von_mises.end(), 0.0);
      std::fill(local_alpha.begin(), local_alpha.end(), 0.0);
      const unsigned int cell_index = cell->active_cell_index();
      for (unsigned int q = 0; q < n_q_points; ++q) {
        const std::size_t index = static_cast<std::size_t>(cell_index) * n_q_points + q;
        const double von_mises = von_mises_stress(qp_stress[index]);
        const double alpha = committed[index].equivalent_plastic_strain;
        const double JxW = scalar_fe_values.JxW(q);
        for (unsigned int i = 0; i < scalar_dofs_per_cell; ++i) {
          const double shape = scalar_fe_values.shape_value(i, q);
          local_mass[i] += shape * JxW;
          local_von_mises[i] += shape * von_mises * JxW;
          local_alpha[i] += shape * alpha * JxW;
        }
      }
      for (unsigned int i = 0; i < scalar_dofs_per_cell; ++i) {
        mass(scalar_local_indices[i]) += local_mass[i];
        von_mises_values(scalar_local_indices[i]) += local_von_mises[i];
        alpha_values(scalar_local_indices[i]) += local_alpha[i];
      }
    }
    for (unsigned int i = 0; i < scalar_dof_handler.n_dofs(); ++i) {
      if (mass(i) > 0.0) {
        von_mises_values(i) /= mass(i);
        alpha_values(i) /= mass(i);
      }
    }
  }

  std::vector<std::string> displacement_names(dim, "displacement");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      displacement_interpretation(dim,
                                  dealii::DataComponentInterpretation::component_is_part_of_vector);
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution, displacement_names, displacement_interpretation);
  data_out.add_data_vector(scalar_dof_handler, von_mises_values, "von_mises");
  data_out.add_data_vector(scalar_dof_handler, alpha_values, "equivalent_plastic_strain");
  // Plain text VTU: the fields stay inspectable (and testable) without a
  // VTK/zlib toolchain.
  dealii::DataOutBase::VtkFlags flags;
  flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
  data_out.set_flags(flags);
  data_out.build_patches(*mapping, degree);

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

template class Plasticity<2>;
template class Plasticity<3>;

} // namespace fem
