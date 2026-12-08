#include <fem/solvers/parallel_elasticity.h>

#include <fem/io/mesh_reader.h>

#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/symmetric_tensor.h>
#include <deal.II/distributed/fully_distributed_tria.h>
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
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/reference_cell.h>
#include <deal.II/grid/tria_description.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/petsc_precondition.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/data_postprocessor.h>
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

// The study parsing below mirrors the serial LinearElasticity backend so that
// both accept exactly the same study vocabulary. Keep the two in sync.

constexpr double default_youngs_modulus = 210000.0; // MPa
constexpr double default_poisson_ratio = 0.3;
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
        std::string("linear elasticity requires a material named '") + domain_material +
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
};

/// Parses `fixed`, `fixed-<component>` and `traction=<value>` specifications.
///
/// @p id_by_name maps the boundary names of the mesh to boundary ids, and
/// @p dim validates component names so that `fixed-z` is rejected on a 2d mesh.
BoundaryConditions
parse_boundary_conditions(const Study &study,
                          const std::map<std::string, dealii::types::boundary_id> &id_by_name,
                          const unsigned int dim) {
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

} // namespace

template <int dim>
ParallelElasticity<dim>::ParallelElasticity(MPI_Comm communicator) : communicator_(communicator) {}

template <int dim> const BackendInfo &ParallelElasticity<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-parallel-elasticity";
    info.name = "deal.II MPI Linear Elasticity";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::static_structural};
    return info;
  }();
  return backend_info;
}

template <int dim> void ParallelElasticity<dim>::prepare(const Study &study) {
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

template <int dim> void ParallelElasticity<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ParallelElasticity::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  iterations_ = 0;
  initial_residual_ = 0.0;
  final_residual_ = 0.0;
  strain_energy_ = 0.0;
  displacement_l2_norm_ = 0.0;
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void ParallelElasticity<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ParallelElasticity<dim>::status() const { return status_; }

template <int dim> void ParallelElasticity<dim>::solve() {
  const MPI_Comm comm = communicator_;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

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
  // uniform: FESystem(FE_SimplexP) and FESystem(FE_Q) cannot be mixed.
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

  const ElasticMaterial material = parse_material(study);

  unsigned int degree = 1;
  if (const auto found = study.solver_parameters.find("degree");
      found != study.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }
  unsigned int max_iterations = 1000;
  if (const auto found = study.solver_parameters.find("max_iterations");
      found != study.solver_parameters.end()) {
    max_iterations = parse_positive_integer(found->second, "solver parameter 'max_iterations'");
  }
  double tolerance = 1e-9;
  if (const auto found = study.solver_parameters.find("tolerance");
      found != study.solver_parameters.end()) {
    tolerance = parse_double(found->second, "solver parameter 'tolerance'");
    if (!(tolerance > 0.0 && tolerance < 1.0)) {
      throw std::runtime_error("solver parameter 'tolerance' must be in (0, 1), got " +
                               found->second);
    }
  }

  std::filesystem::path output_file(study.mesh_path);
  output_file.replace_extension(".pvtu");
  if (const auto found = study.solver_parameters.find("output");
      found != study.solver_parameters.end()) {
    if (trim(found->second).empty()) {
      throw std::runtime_error("solver parameter 'output' is empty");
    }
    output_file = found->second;
    output_file.replace_extension(".pvtu");
  }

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
  // deal.II 9.7: DoFHandler detects the distributed triangulation itself
  // (parallel::distributed::DoFHandler was removed).
  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe_system);

  const dealii::IndexSet locally_owned_dofs = dof_handler.locally_owned_dofs();
  const dealii::IndexSet locally_relevant_dofs =
      dealii::DoFTools::extract_locally_relevant_dofs(dof_handler);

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

  const BoundaryConditions boundary = parse_boundary_conditions(study, id_by_name, dim);

  dealii::AffineConstraints<double> constraints;
  constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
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

  dealii::DynamicSparsityPattern dsp(locally_relevant_dofs);
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                          /*keep_constrained_dofs=*/false);
  dealii::SparsityTools::distribute_sparsity_pattern(dsp, locally_owned_dofs, comm,
                                                     locally_relevant_dofs);

  dealii::PETScWrappers::MPI::SparseMatrix system_matrix;
  system_matrix.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);
  dealii::PETScWrappers::MPI::Vector solution(locally_owned_dofs, comm);
  dealii::PETScWrappers::MPI::Vector system_rhs(locally_owned_dofs, comm);

  const dealii::FEValuesExtractors::Vector displacements(0);
  dealii::FEValues<dim> fe_values(*mapping, fe_system, *quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe_system.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi(dofs_per_cell);

  const double lambda = material.lambda();
  const double mu = material.mu();

  const auto throw_if_cancelled = [&] {
    if (dealii::Utilities::MPI::max(cancelled_.load() ? 1u : 0u, comm) != 0) {
      throw std::runtime_error("linear elasticity solve cancelled");
    }
  };
  throw_if_cancelled();

  // Stiffness matrix, step-8 style: eps(v) : C : eps(u) with
  // C : eps = lambda * trace(eps) * I + 2 * mu * eps.
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->subdomain_id() != my_subdomain) {
      continue;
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
      if (cell->subdomain_id() != my_subdomain) {
        continue;
      }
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

  system_matrix.compress(dealii::VectorOperation::add);
  system_rhs.compress(dealii::VectorOperation::add);

  throw_if_cancelled();
  const double rhs_norm = system_rhs.l2_norm();
  initial_residual_ = rhs_norm;
  dealii::SolverControl solver_control(max_iterations,
                                       tolerance * (rhs_norm > 0.0 ? rhs_norm : 1.0));
  dealii::SolverCG<dealii::PETScWrappers::MPI::Vector> solver(solver_control);
#ifdef DEAL_II_PETSC_WITH_HYPRE
  dealii::PETScWrappers::PreconditionBoomerAMG preconditioner;
#else
  dealii::PETScWrappers::PreconditionILU preconditioner;
#endif
  preconditioner.initialize(system_matrix);
  solver.solve(system_matrix, solution, system_rhs, preconditioner);
  constraints.distribute(solution);
  iterations_ = solver_control.last_step();
  final_residual_ = solver_control.last_value();

  // Strain energy of the discrete solution: 1/2 u^T K u. The constrained
  // matrix has identity rows for the (homogeneous) Dirichlet dofs, so this is
  // the energy of the free dofs only.
  dealii::PETScWrappers::MPI::Vector matrix_times_solution(locally_owned_dofs, comm);
  system_matrix.vmult(matrix_times_solution, solution);
  strain_energy_ = 0.5 * (solution * matrix_times_solution);
  displacement_l2_norm_ = solution.l2_norm();

  // Output: displacement as a vector field plus the von Mises stress, one VTU
  // piece per rank and a PVTU master record on rank 0. A ghosted vector is
  // needed because cells share DoFs with their neighbours.
  dealii::PETScWrappers::MPI::Vector solution_relevant(locally_owned_dofs, locally_relevant_dofs,
                                                       comm);
  solution_relevant = solution;

  std::vector<std::string> displacement_names(dim, "displacement");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      displacement_interpretation(dim,
                                  dealii::DataComponentInterpretation::component_is_part_of_vector);
  VonMisesPostprocessor<dim> von_mises(lambda, mu);
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  data_out.add_data_vector(dof_handler, solution_relevant, displacement_names,
                           displacement_interpretation);
  data_out.add_data_vector(dof_handler, solution_relevant, von_mises);
  data_out.build_patches(*mapping, degree);

  const std::filesystem::path pvtu_path(output_file);
  const std::filesystem::path directory = pvtu_path.parent_path();
  if (!directory.empty()) {
    std::filesystem::create_directories(directory);
  }
  const std::string stem = pvtu_path.stem().string();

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
    std::ofstream master(pvtu_path);
    if (!master) {
      throw std::runtime_error("cannot open output file '" + pvtu_path.string() + "'");
    }
    data_out.write_pvtu_record(master, piece_names);
    if (!master) {
      throw std::runtime_error("failed to write output file '" + pvtu_path.string() + "'");
    }
  }
  output_path_ = pvtu_path.string();
}

template class ParallelElasticity<2>;
template class ParallelElasticity<3>;

} // namespace fem
