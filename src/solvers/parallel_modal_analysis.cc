#include <fem/solvers/parallel_modal_analysis.h>

#include <fem/io/mesh_reader.h>

#include <deal.II/base/index_set.h>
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
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#ifdef DEAL_II_WITH_SLEPC
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/slepc_solver.h>
#include <deal.II/lac/slepc_spectral_transformation.h>
#endif

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace fem {
namespace {

// The study parsing below mirrors the serial ModalAnalysis backend so that
// both accept exactly the same study vocabulary. Keep the two in sync.

constexpr double default_youngs_modulus = 210000.0; // MPa
constexpr double default_poisson_ratio = 0.3;
constexpr double default_density = 7.85e-9; // t/mm^3, steel
constexpr unsigned int default_num_modes = 6;
// SLEPc sizes its Krylov-Schur basis from the requested number of
// eigenpairs (ncv ~ 2 nev + 1). Structures with clustered low modes, like
// the clamped plate fixture, then converge a higher Ritz value instead of
// the requested one; asking for a few extra pairs widens the basis and the
// extras are discarded after sorting.
constexpr unsigned int extra_modes = 12;
constexpr const char *domain_material = "domain";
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

/// Isotropic linear-elastic material in the mm/N/MPa unit system.
///
/// With lengths in mm, stresses in MPa (N/mm^2) and the density in t/mm^3
/// (1 t = 1000 kg), the eigenvalue lambda = omega^2 carries the unit 1/s^2.
struct ElasticMaterial {
  double youngs_modulus = default_youngs_modulus; // MPa
  double poisson_ratio = default_poisson_ratio;
  double density = default_density; // t/mm^3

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
        std::string("modal analysis requires a material named '") + domain_material +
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
    } else if (key == "rho") {
      material.density = parse_double(value, "material 'domain' rho");
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key + "' (supported: E, nu, rho)");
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
  if (!(material.density > 0.0)) {
    throw std::runtime_error("material 'domain' needs a positive density rho, got " +
                             std::to_string(material.density));
  }
  return material;
}

/// Fixed boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Zero displacement on these boundaries, restricted to the listed
  /// components; an empty component list fixes all of them.
  std::map<dealii::types::boundary_id, std::set<unsigned int>> fixed;
};

/// Parses `fixed` and `fixed-<component>` specifications.
///
/// @p id_by_name maps the boundary names of the mesh to boundary ids, and
/// @p dim validates component names so that `fixed-z` is rejected on a 2d
/// mesh. Loads have no meaning in a modal study, so `traction=<value>` is
/// rejected with an explanation.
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
      conditions.fixed[id]; // empty component set: fix every component
    } else if (spec.starts_with(fixed_prefix)) {
      // fixed-x / fixed-y / fixed-z: zero displacement in one component, the
      // usual symmetry condition on a plane normal to that component.
      if (spec.size() != fixed_prefix.size() + 2 || spec[fixed_prefix.size()] != '-') {
        throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + value +
                                 "' (expected 'fixed', 'fixed-x', 'fixed-y' or 'fixed-z'; "
                                 "a modal study has no load)");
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
      conditions.fixed[id].insert(component);
    } else {
      throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + value +
                               "' (expected 'fixed', 'fixed-x', 'fixed-y' or 'fixed-z'; "
                               "a modal study has no load)");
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

} // namespace

template <int dim>
ParallelModalAnalysis<dim>::ParallelModalAnalysis(MPI_Comm communicator)
    : communicator_(communicator) {}

template <int dim> const BackendInfo &ParallelModalAnalysis<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-parallel-modal";
    info.name = "deal.II MPI Modal Analysis";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::modal};
    return info;
  }();
  return backend_info;
}

template <int dim> void ParallelModalAnalysis<dim>::prepare(const Study &study) {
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

template <int dim> void ParallelModalAnalysis<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ParallelModalAnalysis::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  eigensolver_.clear();
  eigenvalues_.clear();
  frequencies_.clear();
  mode_output_paths_.clear();
  try {
    solve();
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void ParallelModalAnalysis<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ParallelModalAnalysis<dim>::status() const { return status_; }

template <int dim> void ParallelModalAnalysis<dim>::solve() {
#ifndef DEAL_II_WITH_SLEPC
  throw std::runtime_error(
      "modal analysis requires SLEPc, but this deal.II build was configured without "
      "DEAL_II_WITH_SLEPC; rebuild deal.II with SLEPc to solve eigenproblems");
#else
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
  unsigned int num_modes = default_num_modes;
  if (const auto found = study.solver_parameters.find("num_modes");
      found != study.solver_parameters.end()) {
    num_modes = parse_positive_integer(found->second, "solver parameter 'num_modes'");
  }
  double tolerance = 1e-8;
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
  std::unique_ptr<dealii::Mapping<dim>> mapping;
  if (simplex) {
    fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree);
    quadrature = std::make_unique<dealii::QGaussSimplex<dim>>(degree + 1);
    mapping = std::make_unique<dealii::MappingFE<dim>>(dealii::FE_SimplexP<dim>(1));
  } else {
    fe = std::make_unique<dealii::FE_Q<dim>>(degree);
    quadrature = std::make_unique<dealii::QGauss<dim>>(degree + 1);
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

  dealii::types::global_dof_index local_constrained = 0;
  for (const auto i : locally_owned_dofs) {
    if (constraints.is_constrained(i)) {
      ++local_constrained;
    }
  }
  const dealii::types::global_dof_index n_constrained =
      dealii::Utilities::MPI::sum(local_constrained, comm);
  const auto n_dofs = static_cast<dealii::types::global_dof_index>(dof_handler.n_dofs());
  if (n_constrained == 0) {
    throw std::runtime_error(
        "modal analysis needs at least one fixed boundary condition; free-free "
        "structures (rigid-body modes) are not supported yet");
  }
  if (num_modes > n_dofs - n_constrained) {
    throw std::runtime_error("solver parameter 'num_modes' (" + std::to_string(num_modes) +
                             ") exceeds the number of free degrees of freedom (" +
                             std::to_string(n_dofs - n_constrained) + ")");
  }

  dealii::DynamicSparsityPattern dsp(locally_relevant_dofs);
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                          /*keep_constrained_dofs=*/false);
  dealii::SparsityTools::distribute_sparsity_pattern(dsp, locally_owned_dofs, comm,
                                                     locally_relevant_dofs);

  // Full constrained matrices: fixed rows become identity rows (stiffness)
  // and their columns are eliminated from the free rows.
  dealii::PETScWrappers::MPI::SparseMatrix stiffness_matrix;
  dealii::PETScWrappers::MPI::SparseMatrix mass_matrix;
  stiffness_matrix.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);
  mass_matrix.reinit(locally_owned_dofs, locally_owned_dofs, dsp, comm);

  const dealii::FEValuesExtractors::Vector displacements(0);
  dealii::FEValues<dim> fe_values(*mapping, fe_system, *quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe_system.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  dealii::FullMatrix<double> cell_stiffness(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> cell_mass(dofs_per_cell, dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi(dofs_per_cell);

  const double lambda = material.lambda();
  const double mu = material.mu();

  const auto throw_if_cancelled = [&] {
    if (dealii::Utilities::MPI::max(cancelled_.load() ? 1u : 0u, comm) != 0) {
      throw std::runtime_error("modal analysis solve cancelled");
    }
  };
  throw_if_cancelled();

  // Stiffness K_ij = int eps(phi_i) : C : eps(phi_j), step-8 style, and the
  // consistent mass M_ij = int rho phi_i . phi_j.
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->subdomain_id() != my_subdomain) {
      continue;
    }
    fe_values.reinit(cell);
    cell_stiffness = 0.0;
    cell_mass = 0.0;
    for (unsigned int q = 0; q < n_q_points; ++q) {
      for (unsigned int k = 0; k < dofs_per_cell; ++k) {
        symgrad_phi[k] = fe_values[displacements].symmetric_gradient(k, q);
      }
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        const dealii::Tensor<1, dim> phi_i = fe_values[displacements].value(i, q);
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          cell_stiffness(i, j) +=
              (lambda * dealii::trace(symgrad_phi[i]) * dealii::trace(symgrad_phi[j]) +
               2.0 * mu * (symgrad_phi[i] * symgrad_phi[j])) *
              fe_values.JxW(q);
          cell_mass(i, j) +=
              material.density * (phi_i * fe_values[displacements].value(j, q)) * fe_values.JxW(q);
        }
      }
    }
    cell->get_dof_indices(local_dof_indices);
    constraints.distribute_local_to_global(cell_stiffness, local_dof_indices, stiffness_matrix);
    constraints.distribute_local_to_global(cell_mass, local_dof_indices, mass_matrix);
  }
  stiffness_matrix.compress(dealii::VectorOperation::add);
  mass_matrix.compress(dealii::VectorOperation::add);

  throw_if_cancelled();

  // The fixed dofs are eliminated from the pencil by extracting the free block
  // with PETSc: the constrained rows (identity in K) and columns would
  // otherwise contribute unit eigenvalues that shift-invert at zero would rank
  // ahead of the physical ones. The free dofs are numbered rank-major, in
  // ascending dof order within each rank.
  dealii::types::global_dof_index local_free = 0;
  for (const auto i : locally_owned_dofs) {
    if (!constraints.is_constrained(i)) {
      ++local_free;
    }
  }
  const std::vector<dealii::types::global_dof_index> free_per_rank =
      dealii::Utilities::MPI::all_gather(comm, local_free);
  dealii::types::global_dof_index n_free = 0;
  dealii::types::global_dof_index free_offset = 0;
  for (unsigned int process = 0; process < n_ranks; ++process) {
    if (process < rank) {
      free_offset += free_per_rank[process];
    }
    n_free += free_per_rank[process];
  }
  dealii::IndexSet free_owned(n_free);
  free_owned.add_range(free_offset, free_offset + local_free);
  free_owned.compress();

  std::vector<std::pair<dealii::types::global_dof_index, dealii::types::global_dof_index>>
      owned_free; // (full dof, free index)
  owned_free.reserve(local_free);
  {
    dealii::types::global_dof_index next_free = free_offset;
    for (const auto i : locally_owned_dofs) {
      if (!constraints.is_constrained(i)) {
        owned_free.emplace_back(i, next_free++);
      }
    }
  }

  std::vector<PetscInt> free_is_indices;
  free_is_indices.reserve(owned_free.size());
  for (const auto &[dof, free] : owned_free) {
    (void)free;
    free_is_indices.push_back(static_cast<PetscInt>(dof));
  }

  IS free_is = nullptr;
  PetscErrorCode ierr = ISCreateGeneral(comm, static_cast<PetscInt>(free_is_indices.size()),
                                        free_is_indices.data(), PETSC_COPY_VALUES, &free_is);
  AssertThrow(ierr == 0, dealii::ExcPETScError(ierr));

  Mat stiffness_free_mat = nullptr;
  Mat mass_free_mat = nullptr;
  ierr = MatCreateSubMatrix(stiffness_matrix, free_is, free_is, MAT_INITIAL_MATRIX,
                            &stiffness_free_mat);
  AssertThrow(ierr == 0, dealii::ExcPETScError(ierr));
  ierr = MatCreateSubMatrix(mass_matrix, free_is, free_is, MAT_INITIAL_MATRIX, &mass_free_mat);
  AssertThrow(ierr == 0, dealii::ExcPETScError(ierr));
  ierr = ISDestroy(&free_is);
  AssertThrow(ierr == 0, dealii::ExcPETScError(ierr));

  // The wrappers reference the PETSc objects (shared ownership), so the
  // handles returned by MatCreateSubMatrix can be released right away.
  dealii::PETScWrappers::MPI::SparseMatrix stiffness_free(stiffness_free_mat);
  dealii::PETScWrappers::MPI::SparseMatrix mass_free(mass_free_mat);
  ierr = MatDestroy(&stiffness_free_mat);
  AssertThrow(ierr == 0, dealii::ExcPETScError(ierr));
  ierr = MatDestroy(&mass_free_mat);
  AssertThrow(ierr == 0, dealii::ExcPETScError(ierr));

  // One eigenvector template: SLEPc resizes the vector to the converged
  // eigenpairs, using the front element as the layout template.
  std::vector<dealii::PETScWrappers::MPI::Vector> eigenfunctions;
  eigenfunctions.emplace_back(free_owned, comm);
  std::vector<PetscScalar> slepc_eigenvalues;

  // Solve for a padded spectrum (see extra_modes) and keep the lowest modes.
  const auto requested_modes = static_cast<unsigned int>(
      std::min<dealii::types::global_dof_index>(num_modes + extra_modes, n_free));

  dealii::SolverControl eigensolver_control(10000, tolerance);
  dealii::SLEPcWrappers::SolverKrylovSchur eigensolver(eigensolver_control, comm);
  eigensolver.set_problem_type(EPS_GHEP);
  // The shift-invert transformation is centred on zero, so the eigenvalues
  // closest to zero in magnitude are the lowest ones of the original problem.
  eigensolver.set_which_eigenpairs(EPS_TARGET_MAGNITUDE);

  // Shift-invert at zero: PETSc's default inner solver (preonly + direct LU
  // of the shifted matrix, MUMPS or SuperLU_DIST on several ranks) performs
  // the factorisation the transformation needs.
  dealii::SLEPcWrappers::TransformationShiftInvert transformation(comm);
  eigensolver.set_transformation(transformation);

  eigensolver.solve(stiffness_free, mass_free, slepc_eigenvalues, eigenfunctions, requested_modes);
  eigensolver_ = "slepc-krylov-schur-shift-invert";

  // Scatter each mode back to the full dof vector (fixed dofs stay zero),
  // normalize its sign and pair it with its eigenvalue. SLEPc orders by
  // distance to the shift, which for a symmetric problem matches ascending
  // order, but sort explicitly.
  std::vector<std::pair<double, dealii::PETScWrappers::MPI::Vector>> modes;
  modes.reserve(slepc_eigenvalues.size());
  for (std::size_t k = 0; k < slepc_eigenvalues.size(); ++k) {
    dealii::PETScWrappers::MPI::Vector mode(locally_owned_dofs, comm);
    for (const auto &[dof, free] : owned_free) {
      mode[dof] = eigenfunctions[k][free];
    }
    mode.compress(dealii::VectorOperation::insert);

    // The sign of an eigenvector is arbitrary: make the largest entry
    // positive (the maximum is reduced over all ranks).
    double local_max = 0.0;
    dealii::types::global_dof_index local_arg = 0;
    for (const auto &entry : owned_free) {
      const double magnitude = std::abs(mode[entry.first]);
      if (magnitude > local_max) {
        local_max = magnitude;
        local_arg = entry.first;
      }
    }
    const double global_max = dealii::Utilities::MPI::max(local_max, comm);
    // Signed value at the global maximum; a rank that does not hold it
    // contributes the smallest possible value so the reduction picks it.
    double local_signed = -std::numeric_limits<double>::max();
    if (local_max > 0.0 && local_max >= global_max) {
      local_signed = mode[local_arg];
    }
    if (dealii::Utilities::MPI::max(local_signed, comm) < 0.0) {
      mode *= -1.0;
    }
    modes.emplace_back(static_cast<double>(slepc_eigenvalues[k]), std::move(mode));
  }
  std::sort(modes.begin(), modes.end(),
            [](const auto &left, const auto &right) { return left.first < right.first; });
  if (modes.size() > num_modes) {
    modes.resize(num_modes);
  }

  eigenvalues_.clear();
  frequencies_.clear();
  for (const auto &mode : modes) {
    eigenvalues_.push_back(mode.first);
    // A slightly negative eigenvalue is numerical noise around a rigid mode.
    frequencies_.push_back(std::sqrt(std::max(mode.first, 0.0)) / (2.0 * std::numbers::pi));
  }

  // One PVTU per mode (master record plus one VTU piece per rank) with the
  // displacement and the mode frequency.
  std::vector<std::string> displacement_names(dim, "displacement");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      displacement_interpretation(dim,
                                  dealii::DataComponentInterpretation::component_is_part_of_vector);
  const std::filesystem::path directory = output_file.parent_path();
  if (!directory.empty()) {
    std::filesystem::create_directories(directory);
  }
  for (std::size_t k = 0; k < modes.size(); ++k) {
    std::filesystem::path master_path = output_file;
    master_path.replace_filename(output_file.stem().string() + ".mode_" + std::to_string(k + 1) +
                                 ".pvtu");

    dealii::PETScWrappers::MPI::Vector mode_relevant(locally_owned_dofs, locally_relevant_dofs,
                                                     comm);
    mode_relevant = modes[k].second;

    // The frequency is a constant field, written like the serial backend.
    dealii::PETScWrappers::MPI::Vector frequency_owned(locally_owned_dofs, comm);
    frequency_owned = frequencies_[k];
    dealii::PETScWrappers::MPI::Vector frequency_relevant(locally_owned_dofs, locally_relevant_dofs,
                                                          comm);
    frequency_relevant = frequency_owned;

    dealii::DataOut<dim> data_out;
    data_out.attach_dof_handler(dof_handler);
    data_out.add_data_vector(dof_handler, mode_relevant, displacement_names,
                             displacement_interpretation);
    data_out.add_data_vector(frequency_relevant, "frequency_Hz");
    data_out.build_patches(*mapping, degree);

    std::vector<std::string> piece_names;
    for (unsigned int process = 0; process < n_ranks; ++process) {
      piece_names.push_back(master_path.stem().string() + "_rank" + std::to_string(process) +
                            ".vtu");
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
      std::ofstream master(master_path);
      if (!master) {
        throw std::runtime_error("cannot open output file '" + master_path.string() + "'");
      }
      data_out.write_pvtu_record(master, piece_names);
      if (!master) {
        throw std::runtime_error("failed to write output file '" + master_path.string() + "'");
      }
    }
    mode_output_paths_.push_back(master_path.string());
  }

  std::ostringstream summary;
  summary << "solved: " << frequencies_.size() << " modes";
  if (!frequencies_.empty()) {
    summary << ", f1=" << frequencies_.front() << " Hz";
  }
  status_ = summary.str();
#endif
}

template class ParallelModalAnalysis<2>;
template class ParallelModalAnalysis<3>;

} // namespace fem
