#include <fem/solvers/contact.h>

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
constexpr double default_penalty_factor = 10.0;    // times E
constexpr double default_contact_tolerance = 1e-6; // mm
constexpr const char *domain_material = "domain";
constexpr std::string_view traction_prefix = "traction=";
constexpr std::string_view fixed_prefix = "fixed";
constexpr std::string_view contact_spec = "contact";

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

/// Isotropic linear-elastic material in MPa.
struct ElasticMaterial {
  double youngs_modulus = default_youngs_modulus;
  double poisson_ratio = default_poisson_ratio;

  double lambda() const {
    return youngs_modulus * poisson_ratio / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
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
        std::string("contact mechanics requires a material named '") + domain_material +
        "' in the study materials (available: " + (available.empty() ? "none" : available) + ")");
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
  /// Uniform traction in MPa along the outward normal on these boundaries.
  std::map<dealii::types::boundary_id, double> traction;
  /// Frictionless contact with the rigid plane on these boundaries.
  std::set<dealii::types::boundary_id> contact;
};

/// Parses `fixed`, `fixed-<component>`, `traction=<value>` and `contact`
/// specifications.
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
    const bool has_fixed = conditions.fixed.count(id) != 0;
    const bool has_traction = conditions.traction.count(id) != 0;
    const bool has_contact = conditions.contact.count(id) != 0;

    if (spec == "fixed") {
      if (has_traction || has_contact) {
        throw std::runtime_error("boundary '" + name + "' has conflicting boundary conditions");
      }
      conditions.fixed[id]; // empty component set: fix every component
    } else if (spec.starts_with(fixed_prefix)) {
      // fixed-x / fixed-y / fixed-z: zero displacement in one component, the
      // usual symmetry condition on a plane normal to that component.
      if (spec.size() != fixed_prefix.size() + 2 || spec[fixed_prefix.size()] != '-') {
        throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + value +
                                 "' (expected 'fixed', 'fixed-x', 'fixed-y', 'fixed-z', "
                                 "'traction=<value>' or 'contact')");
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
      if (has_traction || has_contact) {
        throw std::runtime_error("boundary '" + name + "' has conflicting boundary conditions");
      }
      conditions.fixed[id].insert(component);
    } else if (spec.starts_with(traction_prefix)) {
      if (has_fixed || has_contact) {
        throw std::runtime_error("boundary '" + name + "' has conflicting boundary conditions");
      }
      const double magnitude = parse_double(trim(spec.substr(traction_prefix.size())),
                                            "boundary '" + name + "' traction");
      if (magnitude == 0.0) {
        throw std::runtime_error("boundary '" + name + "' traction must be non-zero");
      }
      conditions.traction[id] = magnitude;
    } else if (spec == contact_spec) {
      if (has_fixed || has_traction) {
        throw std::runtime_error("boundary '" + name + "' has conflicting boundary conditions");
      }
      conditions.contact.insert(id);
    } else {
      throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + value +
                               "' (expected 'fixed', 'fixed-x', 'fixed-y', 'fixed-z', "
                               "'traction=<value>' or 'contact')");
    }
  }
  return conditions;
}

/// Point-wise von Mises stress of the displacement solution.
///
/// In 2d the model is plane strain, so the out-of-plane stress component
/// `sigma_zz = lambda * (eps_xx + eps_yy)` is included in the equivalent stress.
template <int dim> class VonMisesPostprocessor : public dealii::DataPostprocessorScalar<dim> {
public:
  VonMisesPostprocessor(const double lambda, const double mu)
      : dealii::DataPostprocessorScalar<dim>("von_mises", dealii::update_gradients),
        lambda_(lambda), mu_(mu) {}

  void
  evaluate_vector_field(const dealii::DataPostprocessorInputs::Vector<dim> &input_data,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (unsigned int q = 0; q < input_data.solution_gradients.size(); ++q) {
      dealii::Tensor<2, dim> displacement_gradient;
      for (unsigned int component = 0; component < dim; ++component) {
        for (unsigned int d = 0; d < dim; ++d) {
          displacement_gradient[component][d] = input_data.solution_gradients[q][component][d];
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

/// Rigid plane the contact boundary presses against.
template <int dim> struct ContactPlane {
  /// A point of the plane.
  dealii::Point<dim> origin;
  /// Unit outward normal of the contact boundary: from the body into the
  /// rigid plane. The body lies on the negative side,
  /// `(x - origin) . normal <= 0`.
  dealii::Tensor<1, dim> normal;
};

/// One support point of the displacement space on the contact boundary.
template <int dim> struct ContactNode {
  dealii::Point<dim> point;
  /// Global dofs of the node, one per displacement component.
  std::array<dealii::types::global_dof_index, dim> dofs{};
  /// Lumped boundary area, `integral of N_j` over the contact faces.
  double area = 0.0;
  /// Initial normal gap, `(origin - point) . normal`.
  double gap0 = 0.0;
};

} // namespace

template <int dim> const BackendInfo &ContactMechanics<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-contact";
    info.name = "deal.II Contact Mechanics";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::static_structural};
    return info;
  }();
  return backend_info;
}

template <int dim> void ContactMechanics<dim>::prepare(const Study &study) {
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

template <int dim> void ContactMechanics<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ContactMechanics::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  contact_iterations_ = 0;
  minimum_gap_ = 0.0;
  contact_force_ = 0.0;
  maximum_contact_pressure_ = 0.0;
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void ContactMechanics<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ContactMechanics<dim>::status() const { return status_; }

template <int dim> void ContactMechanics<dim>::solve() {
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
  const BoundaryConditions boundary = parse_boundary_conditions(study_, meta, dim);
  if (boundary.contact.empty()) {
    throw std::runtime_error(
        "contact mechanics requires at least one boundary with condition 'contact'");
  }

  unsigned int degree = 1;
  if (const auto found = study_.solver_parameters.find("degree");
      found != study_.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }
  unsigned int load_steps = 1;
  if (const auto found = study_.solver_parameters.find("load_steps");
      found != study_.solver_parameters.end()) {
    load_steps = parse_positive_integer(found->second, "solver parameter 'load_steps'");
  }
  unsigned int max_iterations = 50;
  if (const auto found = study_.solver_parameters.find("max_iterations");
      found != study_.solver_parameters.end()) {
    max_iterations = parse_positive_integer(found->second, "solver parameter 'max_iterations'");
  }
  double contact_tolerance = default_contact_tolerance;
  if (const auto found = study_.solver_parameters.find("contact_tolerance");
      found != study_.solver_parameters.end()) {
    contact_tolerance = parse_double(found->second, "solver parameter 'contact_tolerance'");
    if (!(contact_tolerance > 0.0)) {
      throw std::runtime_error("solver parameter 'contact_tolerance' must be positive, got " +
                               found->second);
    }
  }
  double penalty = default_penalty_factor * material.youngs_modulus;
  if (const auto found = study_.solver_parameters.find("penalty");
      found != study_.solver_parameters.end()) {
    penalty = parse_double(found->second, "solver parameter 'penalty'");
    if (!(penalty > 0.0)) {
      throw std::runtime_error("solver parameter 'penalty' must be positive, got " + found->second);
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

  dealii::SparseMatrix<double> stiffness_matrix(sparsity_pattern);
  dealii::Vector<double> external_force(dof_handler.n_dofs());
  dealii::Vector<double> solution(dof_handler.n_dofs());

  const dealii::FEValuesExtractors::Vector displacements(0);
  dealii::FEValues<dim> fe_values(*mapping, fe_system, *quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_JxW_values);
  dealii::FEFaceValues<dim> fe_face_values(
      *mapping, fe_system, *face_quadrature,
      dealii::update_values | dealii::update_quadrature_points | dealii::update_normal_vectors |
          dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe_system.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  const unsigned int n_face_q_points = face_quadrature->size();
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi(dofs_per_cell);

  const double lambda = material.lambda();
  const double mu = material.mu();

  // Elastic stiffness matrix, step-8 style: eps(v) : C : eps(u) with
  // C : eps = lambda * trace(eps) * I + 2 * mu * eps.
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("contact solve cancelled");
    }
    fe_values.reinit(cell);
    cell_matrix = 0.0;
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
    }
    cell->get_dof_indices(local_dof_indices);
    constraints.distribute_local_to_global(cell_matrix, local_dof_indices, stiffness_matrix);
  }

  const auto is_contact_face = [&boundary](const auto &cell, const unsigned int face) {
    return cell->face(face)->at_boundary() &&
           boundary.contact.count(cell->face(face)->boundary_id()) != 0;
  };

  // Support points of the displacement space on the contact boundary, keyed
  // by their component-0 dof (the map keeps a deterministic order), plus the
  // rigid plane.
  //
  // The plane normal is the area-weighted average outward normal of the
  // contact boundary and the plane passes through its outermost point in that
  // direction: for a planar contact boundary this is exactly the boundary
  // plane, for a curved one (e.g. a cylinder on a floor) the tangent plane at
  // the closest point.
  std::map<dealii::types::global_dof_index, ContactNode<dim>> node_map;
  dealii::Tensor<1, dim> normal_sum;
  std::vector<dealii::Point<dim>> contact_vertices;
  std::vector<dealii::Point<dim>> support_points = fe_system.get_unit_support_points();
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!is_contact_face(cell, face)) {
        continue;
      }
      fe_face_values.reinit(cell, face);
      cell->get_dof_indices(local_dof_indices);
      for (unsigned int q = 0; q < n_face_q_points; ++q) {
        const double JxW = fe_face_values.JxW(q);
        normal_sum += fe_face_values.normal_vector(q) * JxW;
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          const auto [component, base] = fe_system.system_to_component_index(i);
          const auto key = local_dof_indices[fe_system.component_to_system_index(0, base)];
          auto [entry, inserted] = node_map.try_emplace(key);
          ContactNode<dim> &node = entry->second;
          if (inserted) {
            node.point = mapping->transform_unit_to_real_cell(cell, support_points[i]);
          }
          node.dofs[component] = local_dof_indices[i];
          if (component == 0) {
            node.area += fe_face_values.shape_value(i, q) * JxW;
          }
        }
      }
      const auto boundary_face = cell->face(face);
      for (unsigned int vertex = 0; vertex < boundary_face->n_vertices(); ++vertex) {
        contact_vertices.push_back(boundary_face->vertex(vertex));
      }
    }
  }
  if (node_map.empty()) {
    throw std::runtime_error("contact boundary names have no boundary faces in mesh '" +
                             study_.mesh_path + "'");
  }
  if (normal_sum.norm() <= std::numeric_limits<double>::min()) {
    throw std::runtime_error(
        "cannot determine the rigid plane: the outward normals of the contact boundary cancel");
  }
  ContactPlane<dim> plane;
  plane.normal = normal_sum / normal_sum.norm();
  double extreme_projection = -std::numeric_limits<double>::infinity();
  for (const auto &vertex : contact_vertices) {
    const double projection = vertex * plane.normal;
    if (projection > extreme_projection) {
      extreme_projection = projection;
      plane.origin = vertex;
    }
  }

  std::vector<ContactNode<dim>> nodes;
  nodes.reserve(node_map.size());
  std::map<dealii::types::global_dof_index, std::size_t> node_index;
  for (const auto &[key, node] : node_map) {
    node_index.emplace(key, nodes.size());
    nodes.push_back(node);
  }
  for (ContactNode<dim> &node : nodes) {
    node.gap0 = (plane.origin - node.point) * plane.normal;
  }
  const std::size_t n_nodes = nodes.size();

  // Contact nodes with at least one unconstrained dof; a node that is fully
  // prescribed by Dirichlet conditions cannot carry contact.
  std::vector<char> node_free(n_nodes, 0);
  for (std::size_t node = 0; node < n_nodes; ++node) {
    for (unsigned int component = 0; component < dim; ++component) {
      if (!constraints.is_constrained(nodes[node].dofs[component])) {
        node_free[node] = 1;
        break;
      }
    }
  }

  // Mixed primal-dual active set: the contact forces are unknowns of the
  // saddle-point system
  //   [ K  B^T ] [u]   [f ]
  //   [ B   0  ] [t] = [g0]
  // with B the nodal normal gap operator of the active points, and the active
  // set follows the primal-dual criterion `t - penalty * gap > 0`.
  const std::size_t n_dofs = dof_handler.n_dofs();
  const std::size_t n_kkt = n_dofs + n_nodes;

  dealii::DynamicSparsityPattern kkt_dsp(n_kkt);
  for (unsigned int row = 0; row < n_dofs; ++row) {
    for (unsigned int entry = 0; entry < sparsity_pattern.row_length(row); ++entry) {
      kkt_dsp.add(row, sparsity_pattern.column_number(row, entry));
    }
  }
  for (std::size_t node = 0; node < n_nodes; ++node) {
    for (unsigned int component = 0; component < dim; ++component) {
      kkt_dsp.add(n_dofs + node, nodes[node].dofs[component]);
      kkt_dsp.add(nodes[node].dofs[component], n_dofs + node);
    }
    kkt_dsp.add(n_dofs + node, n_dofs + node);
  }
  dealii::SparsityPattern kkt_sparsity;
  kkt_sparsity.copy_from(kkt_dsp);
  dealii::SparseMatrix<double> kkt_matrix(kkt_sparsity);
  dealii::Vector<double> kkt_rhs(n_kkt);
  dealii::Vector<double> kkt_solution(n_kkt);

  std::vector<char> is_active(n_nodes, 0);
  std::vector<double> dual(n_nodes, 0.0);

  // Nodal normal gaps, g = gap0 - u . n.
  const auto evaluate_gaps = [&](std::vector<double> &gaps) {
    gaps.resize(n_nodes);
    for (std::size_t node = 0; node < n_nodes; ++node) {
      double normal_displacement = 0.0;
      for (unsigned int component = 0; component < dim; ++component) {
        normal_displacement += solution(nodes[node].dofs[component]) * plane.normal[component];
      }
      gaps[node] = nodes[node].gap0 - normal_displacement;
    }
  };

  // Smallest gap over the quadrature points of the contact faces (the contact
  // itself is enforced at the support points).
  const auto minimum_boundary_gap = [&]() {
    double minimum = std::numeric_limits<double>::infinity();
    std::vector<dealii::Tensor<1, dim>> face_displacements(n_face_q_points);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!is_contact_face(cell, face)) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        fe_face_values[displacements].get_function_values(solution, face_displacements);
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const double gap = (plane.origin - fe_face_values.quadrature_point(q)) * plane.normal -
                             face_displacements[q] * plane.normal;
          minimum = std::min(minimum, gap);
        }
      }
    }
    return minimum;
  };

  // Traction along the outward normal, integrated on boundary faces and
  // scaled by the load-step factor.
  const auto assemble_traction = [&](const double scale) {
    external_force = 0.0;
    if (boundary.traction.empty()) {
      return;
    }
    dealii::Vector<double> traction_cell_rhs(dofs_per_cell);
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
        traction_cell_rhs = 0.0;
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const dealii::Tensor<1, dim> traction =
              (scale * found->second) * fe_face_values.normal_vector(q);
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            traction_cell_rhs(i) +=
                (fe_face_values[displacements].value(i, q) * traction) * fe_face_values.JxW(q);
          }
        }
        cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(traction_cell_rhs, local_dof_indices,
                                               external_force);
      }
    }
  };

  // One saddle-point solve for the current active set.
  const auto solve_active_set = [&]() {
    kkt_matrix = 0.0;
    kkt_rhs = 0.0;
    for (unsigned int i = 0; i < n_dofs; ++i) {
      kkt_rhs(i) = external_force(i);
    }
    for (unsigned int row = 0; row < n_dofs; ++row) {
      for (unsigned int entry = 0; entry < sparsity_pattern.row_length(row); ++entry) {
        const unsigned int column = sparsity_pattern.column_number(row, entry);
        kkt_matrix.add(row, column, stiffness_matrix(row, column));
      }
    }
    for (std::size_t node = 0; node < n_nodes; ++node) {
      const std::size_t row = n_dofs + node;
      if (!is_active[node] || !node_free[node]) {
        // Inactive (or fully prescribed) point: the contact force is zero.
        kkt_matrix.set(row, row, 1.0);
        continue;
      }
      kkt_rhs(row) = nodes[node].gap0;
      for (unsigned int component = 0; component < dim; ++component) {
        const auto dof = nodes[node].dofs[component];
        if (constraints.is_constrained(dof)) {
          continue;
        }
        kkt_matrix.set(row, dof, plane.normal[component]);
        kkt_matrix.set(dof, row, plane.normal[component]);
      }
    }

    dealii::SparseDirectUMFPACK direct_solver;
    direct_solver.initialize(kkt_matrix);
    kkt_solution = kkt_rhs;
    direct_solver.solve(kkt_solution);

    for (unsigned int i = 0; i < n_dofs; ++i) {
      solution(i) = kkt_solution(i);
    }
    constraints.distribute(solution);
    for (std::size_t node = 0; node < n_nodes; ++node) {
      dual[node] = is_active[node] ? kkt_solution(n_dofs + node) : 0.0;
    }
  };

  // Initial active set: the nodes already touching the plane. Besides being a
  // good warm start, this keeps the first saddle-point system well posed
  // while the body rests on the plane.
  std::vector<double> gaps;
  evaluate_gaps(gaps);
  for (std::size_t node = 0; node < n_nodes; ++node) {
    is_active[node] = node_free[node] && gaps[node] <= contact_tolerance ? 1 : 0;
  }

  for (unsigned int step = 1; step <= load_steps; ++step) {
    assemble_traction(static_cast<double>(step) / load_steps);

    bool converged = false;
    for (unsigned int iteration = 0; iteration < max_iterations; ++iteration) {
      if (cancelled_.load()) {
        throw std::runtime_error("contact solve cancelled");
      }

      solve_active_set();
      ++contact_iterations_;
      evaluate_gaps(gaps);

      // Primal-dual criterion; gaps within the contact tolerance count as
      // zero so that points on the boundary do not flip on round-off.
      std::vector<char> new_active(n_nodes, 0);
      for (std::size_t node = 0; node < n_nodes; ++node) {
        double gap = gaps[node];
        if (std::abs(gap) <= contact_tolerance) {
          gap = 0.0;
        }
        new_active[node] = node_free[node] && (dual[node] - penalty * gap > 0.0) ? 1 : 0;
      }
      if (new_active == is_active) {
        converged = true;
        break;
      }
      is_active = new_active;
    }
    if (!converged) {
      throw std::runtime_error("contact active set did not converge in load step " +
                               std::to_string(step) + "/" + std::to_string(load_steps) + " after " +
                               std::to_string(max_iterations) + " iterations");
    }
  }

  // Final contact state: gap, reaction and peak pressure.
  evaluate_gaps(gaps);
  minimum_gap_ = minimum_boundary_gap();
  contact_force_ = 0.0;
  maximum_contact_pressure_ = 0.0;
  std::vector<double> nodal_pressure(n_nodes, 0.0);
  for (std::size_t node = 0; node < n_nodes; ++node) {
    contact_force_ += dual[node];
    if (nodes[node].area > 0.0) {
      nodal_pressure[node] = dual[node] / nodes[node].area;
    }
    maximum_contact_pressure_ = std::max(maximum_contact_pressure_, nodal_pressure[node]);
  }

  // Contact pressure as a scalar field: the nodal pressure at the contact
  // support points, zero elsewhere.
  std::unique_ptr<dealii::FiniteElement<dim>> scalar_fe;
  if (simplex) {
    scalar_fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree);
  } else {
    scalar_fe = std::make_unique<dealii::FE_Q<dim>>(degree);
  }
  dealii::DoFHandler<dim> scalar_dof_handler(triangulation);
  scalar_dof_handler.distribute_dofs(*scalar_fe);
  dealii::Vector<double> pressure_field(scalar_dof_handler.n_dofs());
  {
    std::vector<typename dealii::DoFHandler<dim>::active_cell_iterator> scalar_cells;
    for (const auto &cell : scalar_dof_handler.active_cell_iterators()) {
      scalar_cells.push_back(cell);
    }
    std::vector<dealii::types::global_dof_index> scalar_indices(scalar_fe->n_dofs_per_cell());
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!is_contact_face(cell, face)) {
          continue;
        }
        cell->get_dof_indices(local_dof_indices);
        const auto scalar_cell = scalar_cells[cell->active_cell_index()];
        scalar_cell->get_dof_indices(scalar_indices);
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          const auto [component, base] = fe_system.system_to_component_index(i);
          if (component != 0) {
            continue;
          }
          const auto key = local_dof_indices[fe_system.component_to_system_index(0, base)];
          pressure_field(scalar_indices[base]) = nodal_pressure[node_index.at(key)];
        }
      }
    }
  }

  // Output: displacement as a vector field, the von Mises stress and the
  // contact pressure.
  std::vector<std::string> displacement_names(dim, "displacement");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      displacement_interpretation(dim,
                                  dealii::DataComponentInterpretation::component_is_part_of_vector);
  VonMisesPostprocessor<dim> von_mises(lambda, mu);
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution, displacement_names, displacement_interpretation);
  data_out.add_data_vector(dof_handler, solution, von_mises);
  data_out.add_data_vector(scalar_dof_handler, pressure_field, "contact_pressure");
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

template class ContactMechanics<2>;
template class ContactMechanics<3>;

} // namespace fem
