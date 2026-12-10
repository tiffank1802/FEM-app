#include <fem/solvers/parallel_magnetostatics.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function_lib.h>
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
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {
namespace {

// The study parsing below mirrors the serial Magnetostatics backend so that
// both accept exactly the same study vocabulary. Keep the two in sync.

constexpr const char *domain_material = "domain";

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

/// Relative permeability, dimensionless, parsed exactly like the serial
/// backend: MaterialCard knows the dimensionless unit spellings.
double parse_relative_permeability_value(const std::string &text, const std::string &what) {
  try {
    MaterialCard card(domain_material);
    card.set("relative_permeability", text);
    return *card.get("relative_permeability");
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

double parse_relative_permeability(const Study &study) {
  const auto entry = study.materials.find(domain_material);
  if (entry == study.materials.end()) {
    // Documented default: no domain material means vacuum.
    return 1.0;
  }

  double relative_permeability = 1.0;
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
    if (key == "relative_permeability" || key == "mu_r") {
      relative_permeability = parse_relative_permeability_value(value, "material 'domain' " + key);
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key +
                               "' (supported: relative_permeability, mu_r)");
    }
  }

  if (!(relative_permeability > 0.0)) {
    throw std::runtime_error("material 'domain' needs a positive relative permeability, got " +
                             std::to_string(relative_permeability));
  }
  return relative_permeability;
}

/// Nodal magnitude of the magnetic flux density, |B| = |curl A|.
///
/// For the 2D out-of-plane potential `A = A_z e_z` this is exactly
/// `|grad A_z|`. Keep in sync with the identical postprocessor in
/// magnetostatics.cc.
template <int dim>
class MagneticFluxDensityMagnitude : public dealii::DataPostprocessorScalar<dim> {
public:
  MagneticFluxDensityMagnitude()
      : dealii::DataPostprocessorScalar<dim>("B_magnitude", dealii::update_gradients) {}

  void
  evaluate_scalar_field(const dealii::DataPostprocessorInputs::Scalar<dim> &input_data,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (std::size_t q = 0; q < input_data.solution_gradients.size(); ++q) {
      computed_quantities[q](0) = input_data.solution_gradients[q].norm();
    }
  }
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
ParallelMagnetostatics<dim>::ParallelMagnetostatics(MPI_Comm communicator)
    : communicator_(communicator) {}

template <int dim> const BackendInfo &ParallelMagnetostatics<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-parallel-magnetostatics";
    info.name = "deal.II MPI Magnetostatics";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::electromagnetics};
    return info;
  }();
  return backend_info;
}

template <int dim> void ParallelMagnetostatics<dim>::prepare(const Study &study) {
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

template <int dim> void ParallelMagnetostatics<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ParallelMagnetostatics::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  iterations_ = 0;
  initial_residual_ = 0.0;
  final_residual_ = 0.0;
  potential_l2_norm_ = 0.0;
  relative_permeability_ = 0.0;
  current_density_ = 0.0;
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void ParallelMagnetostatics<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ParallelMagnetostatics<dim>::status() const { return status_; }

template <int dim> void ParallelMagnetostatics<dim>::solve() {
  if constexpr (dim != 2) {
    throw std::runtime_error(
        "magnetostatics: the 3D formulation is the next step; this prototype solves 2D "
        "magnetostatics with the out-of-plane vector potential A_z. The planned 3D extension "
        "is the vector-potential curl-curl formulation with FE_Nedelec (step-97/98 style) and "
        "a gauge condition");
  } else {
    const MPI_Comm comm = communicator_;
    const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
    const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

    // All ranks work on the same study; broadcasting makes rank 0 authoritative
    // even when only the root process was given a complete study.
    const Study study = broadcast_study(study_, comm);

    // Read the MSH file once, on rank 0, partition it with METIS and hand every
    // rank only its share of the coarse grid. fullydistributed (not p4est) is
    // required because the magnetostatics meshes may be simplex meshes.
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
          "magnetostatics: boundary conditions are not supported yet; the vector potential "
          "A_z = 0 is applied on every boundary. Inhomogeneous A_z values and the "
          "dA_z/dn = 0 magnetic-insulation condition are the next step");
    }

    const double relative_permeability = parse_relative_permeability(study);
    const double permeability = relative_permeability * vacuum_permeability;
    const double reluctivity = 1.0 / permeability;

    const auto current_entry = study.solver_parameters.find("current_density");
    if (current_entry == study.solver_parameters.end()) {
      throw std::runtime_error(
          "magnetostatics needs a uniform current density: set solver parameter "
          "'current_density' (J_z, A per squared mesh length unit)");
    }
    const double current_density =
        parse_double(trim(current_entry->second), "solver parameter 'current_density'");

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

    // A_z = 0 on every boundary (the magnetic analogue of a pressure-release
    // wall and the benchmark condition of the disk test). The boundary ids are
    // gathered from the owned faces of every rank.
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
                               "' has no boundary faces to impose A_z = 0 on");
    }

    dealii::AffineConstraints<double> constraints;
    constraints.reinit(locally_owned_dofs, locally_relevant_dofs);
    const dealii::Functions::ZeroFunction<dim> zero_potential;
    for (const unsigned int id : boundary_ids) {
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler,
                                                       static_cast<dealii::types::boundary_id>(id),
                                                       zero_potential, constraints);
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

    dealii::FEValues<dim> fe_values(*mapping, *fe, *quadrature,
                                    dealii::update_values | dealii::update_gradients |
                                        dealii::update_JxW_values);
    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
    const unsigned int n_q_points = fe_values.n_quadrature_points;
    dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    dealii::Vector<double> cell_rhs(dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

    const auto throw_if_cancelled = [&] {
      if (dealii::Utilities::MPI::max(cancelled_.load() ? 1u : 0u, comm) != 0) {
        throw std::runtime_error("magnetostatics solve cancelled");
      }
    };
    throw_if_cancelled();

    // Weak form: (1/mu) (grad A_z, grad v) = (J_z, v) for every test function
    // v, with A_z = 0 on the boundary.
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (cell->subdomain_id() != my_subdomain) {
        continue;
      }
      fe_values.reinit(cell);
      cell_matrix = 0.0;
      cell_rhs = 0.0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          cell_rhs(i) += current_density * fe_values.shape_value(i, q) * fe_values.JxW(q);
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            cell_matrix(i, j) += reluctivity *
                                 (fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q)) *
                                 fe_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices,
                                             system_matrix, system_rhs);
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
    potential_l2_norm_ = solution.l2_norm();

    relative_permeability_ = relative_permeability;
    current_density_ = current_density;

    // Output: the potential A_z and the flux-density magnitude |B|, one VTU
    // piece per rank and a PVTU master record on rank 0. A ghosted vector is
    // needed because cells share DoFs with their neighbours. Plain text keeps
    // the pieces readable and diffable, like the serial backend's VTU.
    dealii::PETScWrappers::MPI::Vector solution_relevant(locally_owned_dofs, locally_relevant_dofs,
                                                         comm);
    solution_relevant = solution;

    MagneticFluxDensityMagnitude<dim> b_magnitude;
    dealii::DataOut<dim> data_out;
    data_out.attach_dof_handler(dof_handler);
    data_out.add_data_vector(dof_handler, solution_relevant, std::vector<std::string>{"A_z"});
    data_out.add_data_vector(solution_relevant, b_magnitude);
    data_out.build_patches(*mapping, degree);

    dealii::DataOutBase::VtkFlags vtk_flags;
    vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
    data_out.set_flags(vtk_flags);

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
}

template class ParallelMagnetostatics<2>;
template class ParallelMagnetostatics<3>;

} // namespace fem
