#include <fem/solvers/parallel_maxwell.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function_lib.h>
#include <deal.II/base/index_set.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/numbers.h>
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
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace fem {
namespace {

// The study parsing below mirrors the serial Maxwell backend so that both
// accept exactly the same study vocabulary. Keep the two in sync.

constexpr unsigned int default_num_modes = 6;
// SLEPc sizes its Krylov-Schur basis from the requested number of eigenpairs
// (ncv ~ 2 nev + 1). Waveguide spectra can be degenerate (a square guide has
// repeated modes), so a basis sized exactly for num_modes can converge a
// higher Ritz value instead of the requested one; asking for a few extra pairs
// widens it and the extras are discarded after sorting.
constexpr unsigned int extra_modes = 12;
constexpr const char *domain_material = "domain";

/// Vacuum permittivity eps_0, in F/m.
constexpr double vacuum_permittivity = 8.8541878128e-12;

/// Vacuum permeability mu_0 = 4 pi 1e-7 H/m.
constexpr double vacuum_permeability = 4.0e-7 * dealii::numbers::PI;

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

/// Relative permittivity or permeability, dimensionless.
double parse_relative_value(const std::string &property, const std::string &text,
                            const std::string &what) {
  try {
    MaterialCard card(domain_material);
    card.set(property, text);
    return *card.get(property);
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

/// Relative permittivity and permeability of the medium, both defaulting to 1.
struct Medium {
  double relative_permittivity = 1.0;
  double relative_permeability = 1.0;
};

Medium parse_medium(const Study &study) {
  const auto entry = study.materials.find(domain_material);
  if (entry == study.materials.end()) {
    // Documented default: no domain material means vacuum.
    return {};
  }

  Medium medium;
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
    if (key == "relative_permittivity" || key == "eps_r") {
      medium.relative_permittivity =
          parse_relative_value("relative_permittivity", value, "material 'domain' " + key);
    } else if (key == "relative_permeability" || key == "mu_r") {
      medium.relative_permeability =
          parse_relative_value("relative_permeability", value, "material 'domain' " + key);
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key +
                               "' (supported: relative_permittivity, eps_r, "
                               "relative_permeability, mu_r)");
    }
  }

  if (!(medium.relative_permittivity > 0.0)) {
    throw std::runtime_error("material 'domain' needs a positive relative permittivity, got " +
                             std::to_string(medium.relative_permittivity));
  }
  if (!(medium.relative_permeability > 0.0)) {
    throw std::runtime_error("material 'domain' needs a positive relative permeability, got " +
                             std::to_string(medium.relative_permeability));
  }
  return medium;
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
ParallelMaxwell<dim>::ParallelMaxwell(MPI_Comm communicator) : communicator_(communicator) {}

template <int dim> const BackendInfo &ParallelMaxwell<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-parallel-maxwell";
    info.name = "deal.II MPI Maxwell";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::electromagnetics};
    return info;
  }();
  return backend_info;
}

template <int dim> void ParallelMaxwell<dim>::prepare(const Study &study) {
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

template <int dim> void ParallelMaxwell<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ParallelMaxwell::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  eigensolver_.clear();
  eigenvalues_.clear();
  cutoff_wavenumbers_.clear();
  cutoff_frequencies_.clear();
  mode_output_paths_.clear();
  relative_permittivity_ = 0.0;
  relative_permeability_ = 0.0;
  speed_of_light_ = 0.0;
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void ParallelMaxwell<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ParallelMaxwell<dim>::status() const { return status_; }

template <int dim> void ParallelMaxwell<dim>::solve() {
  if constexpr (dim != 2) {
    throw std::runtime_error(
        "maxwell: the 3D formulation is the next step; this prototype solves the 2D TM "
        "eigenmode problem -Delta E_z = k_c^2 E_z in a PEC waveguide. The planned 3D "
        "extension is the vector Maxwell curl-curl formulation with FE_Nedelec (step-81), "
        "followed by the driven time-harmonic problem with ports and PML");
  } else {
#ifndef DEAL_II_WITH_SLEPC
    throw std::runtime_error(
        "parallel maxwell requires SLEPc, but this deal.II build was configured without "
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
        dealii::TriangulationDescription::Utilities::
            create_description_from_triangulation_in_groups<dim, dim>(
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

    if (!study.boundary_conditions.empty()) {
      throw std::runtime_error(
          "maxwell: boundary conditions are not supported yet; every boundary is a perfect "
          "electric conductor (E_z = 0). Impedance walls, ports and the driven time-harmonic "
          "problem are the next step");
    }

    const Medium medium = parse_medium(study);
    const double speed_of_light =
        1.0 / std::sqrt(vacuum_permittivity * medium.relative_permittivity * vacuum_permeability *
                        medium.relative_permeability);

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
    if (const auto found = study.solver_parameters.find("eigensolver");
        found != study.solver_parameters.end()) {
      const std::string eigensolver = trim(found->second);
      if (eigensolver != "auto" && eigensolver != "slepc") {
        throw std::runtime_error(
            "solver parameter 'eigensolver' must be 'auto' or 'slepc' in the "
            "parallel backend (the dense 'lapack' fallback is serial only), got '" +
            eigensolver + "'");
      }
    }

    // The parallel writer emits a PVTU master record, so the default extension
    // differs from the serial backend's `.vtu`.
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

    // deal.II 9.7: DoFHandler detects the distributed triangulation itself
    // (parallel::distributed::DoFHandler was removed).
    dealii::DoFHandler<dim> dof_handler(triangulation);
    dof_handler.distribute_dofs(*fe);

    const dealii::IndexSet locally_owned_dofs = dof_handler.locally_owned_dofs();
    const dealii::IndexSet locally_relevant_dofs =
        dealii::DoFTools::extract_locally_relevant_dofs(dof_handler);

    // Every boundary is a PEC wall. Collect the globally known boundary ids of
    // the distributed mesh from the owned cells.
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
    if (boundary_ids.empty()) {
      throw std::runtime_error("mesh '" + study.mesh_path +
                               "' has no boundary faces to impose E_z = 0 on");
    }

    dealii::AffineConstraints<double> constraints;
    constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
    const dealii::Functions::ZeroFunction<dim> pec_wall;
    for (const unsigned int id : boundary_ids) {
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler,
                                                       static_cast<dealii::types::boundary_id>(id),
                                                       pec_wall, constraints);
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
          "maxwell: the mesh has boundary faces but no boundary degrees of freedom were "
          "constrained");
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

    dealii::FEValues<dim> fe_values(*mapping, *fe, *quadrature,
                                    dealii::update_values | dealii::update_gradients |
                                        dealii::update_JxW_values);
    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
    const unsigned int n_q_points = fe_values.n_quadrature_points;
    dealii::FullMatrix<double> cell_stiffness(dofs_per_cell, dofs_per_cell);
    dealii::FullMatrix<double> cell_mass(dofs_per_cell, dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

    const auto throw_if_cancelled = [&] {
      if (dealii::Utilities::MPI::max(cancelled_.load() ? 1u : 0u, comm) != 0) {
        throw std::runtime_error("maxwell solve cancelled");
      }
    };
    throw_if_cancelled();

    // Scalar Laplacian stiffness and mass matrices: the TM waveguide
    // eigenproblem K x = k_c^2 M x.
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (cell->subdomain_id() != my_subdomain) {
        continue;
      }
      fe_values.reinit(cell);
      cell_stiffness = 0.0;
      cell_mass = 0.0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            cell_stiffness(i, j) +=
                (fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q)) * fe_values.JxW(q);
            cell_mass(i, j) +=
                fe_values.shape_value(i, q) * fe_values.shape_value(j, q) * fe_values.JxW(q);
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

    // The wall dofs are eliminated from the pencil by extracting the free
    // block with PETSc: the constrained rows (identity in K) would otherwise
    // contribute spurious unit eigenvalues that shift-invert at zero would rank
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

    dealii::SolverControl eigensolver_control(10000, 1e-8);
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

    eigensolver.solve(stiffness_free, mass_free, slepc_eigenvalues, eigenfunctions,
                      requested_modes);
    eigensolver_ = "slepc-krylov-schur-shift-invert";

    // Scatter each mode back to the full dof vector (wall dofs stay zero),
    // normalize it to a maximum absolute value of one with a positive peak, and
    // pair it with its eigenvalue. SLEPc orders by distance to the shift, which
    // for a symmetric problem matches ascending order, but sort explicitly.
    std::vector<std::pair<double, dealii::PETScWrappers::MPI::Vector>> modes;
    modes.reserve(slepc_eigenvalues.size());
    for (std::size_t k = 0; k < slepc_eigenvalues.size(); ++k) {
      const double eigenvalue = std::real(slepc_eigenvalues[k]);
      // Roundoff around zero can make a Ritz value slightly negative; it is not
      // a physical mode.
      if (!(eigenvalue > 0.0)) {
        continue;
      }

      dealii::PETScWrappers::MPI::Vector mode(locally_owned_dofs, comm);
      for (const auto &[dof, free] : owned_free) {
        mode[dof] = eigenfunctions[k][free];
      }
      mode.compress(dealii::VectorOperation::insert);

      // The maximum is reduced over all ranks to normalize globally.
      double local_max = 0.0;
      dealii::types::global_dof_index local_arg = 0;
      for (const auto &[dof, free] : owned_free) {
        (void)free;
        const double magnitude = std::abs(mode[dof]);
        if (magnitude > local_max) {
          local_max = magnitude;
          local_arg = dof;
        }
      }
      const double global_max = dealii::Utilities::MPI::max(local_max, comm);
      if (global_max > 0.0) {
        // Signed value at the global maximum; a rank that does not hold it
        // contributes the smallest possible value so the reduction picks it.
        double local_signed = -std::numeric_limits<double>::max();
        if (local_max > 0.0 && local_max >= global_max) {
          local_signed = mode[local_arg];
        }
        const double sign = dealii::Utilities::MPI::max(local_signed, comm) < 0.0 ? -1.0 : 1.0;
        mode *= sign / global_max;
      }

      modes.emplace_back(eigenvalue, std::move(mode));
    }
    std::sort(modes.begin(), modes.end(),
              [](const auto &left, const auto &right) { return left.first < right.first; });
    if (modes.size() > num_modes) {
      modes.resize(num_modes);
    }
    if (modes.size() < num_modes) {
      throw std::runtime_error("maxwell: only " + std::to_string(modes.size()) + " of " +
                               std::to_string(num_modes) +
                               " requested modes are physical; refine the mesh or lower num_modes");
    }

    relative_permittivity_ = medium.relative_permittivity;
    relative_permeability_ = medium.relative_permeability;
    speed_of_light_ = speed_of_light;
    for (const auto &mode : modes) {
      const double cutoff_wavenumber = std::sqrt(mode.first);
      eigenvalues_.push_back(mode.first);
      cutoff_wavenumbers_.push_back(cutoff_wavenumber);
      cutoff_frequencies_.push_back(cutoff_wavenumber * speed_of_light /
                                    (2.0 * dealii::numbers::PI));
    }

    // One PVTU per mode (master record plus one VTU piece per rank) with the
    // electric field and the cutoff frequency.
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

      // The cutoff frequency is a constant field, written per mode.
      dealii::PETScWrappers::MPI::Vector frequency_owned(locally_owned_dofs, comm);
      frequency_owned = cutoff_frequencies_[k];
      dealii::PETScWrappers::MPI::Vector frequency_relevant(locally_owned_dofs,
                                                            locally_relevant_dofs, comm);
      frequency_relevant = frequency_owned;

      dealii::DataOut<dim> data_out;
      data_out.attach_dof_handler(dof_handler);
      data_out.add_data_vector(dof_handler, mode_relevant,
                               std::vector<std::string>{"E_z_mode_" + std::to_string(k + 1)});
      data_out.add_data_vector(frequency_relevant, "cutoff_frequency_Hz");
      data_out.build_patches(*mapping, degree);

      dealii::DataOutBase::VtkFlags vtk_flags;
      vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
      data_out.set_flags(vtk_flags);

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
    summary << "solved: " << modes.size() << " modes";
    if (!modes.empty()) {
      summary << ", kc1=" << cutoff_wavenumbers_.front() << " 1/length"
              << ", fc1=" << cutoff_frequencies_.front() << " Hz";
    }
    status_ = summary.str();
#endif
  }
}

template class ParallelMaxwell<2>;
template class ParallelMaxwell<3>;

} // namespace fem
