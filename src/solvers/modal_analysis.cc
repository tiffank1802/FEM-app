#include <fem/solvers/modal_analysis.h>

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
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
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
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <numbers>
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
constexpr double default_density = 7.85e-9; // t/mm^3, steel
constexpr unsigned int default_num_modes = 6;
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
/// @p dim is the mesh dimension; it validates component names so that
/// `fixed-z` is rejected on a 2d mesh. Loads have no meaning in a modal
/// study, so `traction=<value>` is rejected with an explanation.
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

} // namespace

template <int dim> const BackendInfo &ModalAnalysis<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-modal";
    info.name = "deal.II Modal Analysis";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::modal};
    return info;
  }();
  return backend_info;
}

template <int dim> void ModalAnalysis<dim>::prepare(const Study &study) {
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

template <int dim> void ModalAnalysis<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ModalAnalysis::run() called before prepare()");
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

template <int dim> void ModalAnalysis<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ModalAnalysis<dim>::status() const { return status_; }

template <int dim> void ModalAnalysis<dim>::solve() {
#ifndef DEAL_II_WITH_SLEPC
  throw std::runtime_error(
      "modal analysis requires SLEPc, but this deal.II build was configured without "
      "DEAL_II_WITH_SLEPC; rebuild deal.II with SLEPc to solve eigenproblems");
#else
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

  unsigned int degree = 1;
  if (const auto found = study_.solver_parameters.find("degree");
      found != study_.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }
  unsigned int num_modes = default_num_modes;
  if (const auto found = study_.solver_parameters.find("num_modes");
      found != study_.solver_parameters.end()) {
    num_modes = parse_positive_integer(found->second, "solver parameter 'num_modes'");
  }
  double tolerance = 1e-8;
  if (const auto found = study_.solver_parameters.find("tolerance");
      found != study_.solver_parameters.end()) {
    tolerance = parse_double(found->second, "solver parameter 'tolerance'");
    if (!(tolerance > 0.0 && tolerance < 1.0)) {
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

  const auto n_dofs = dof_handler.n_dofs();
  const auto n_constrained = constraints.n_constraints();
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

  // Assembly happens in the full dof space with homogeneous Dirichlet
  // constraints (identity rows for the fixed dofs); only the free block is
  // handed to the eigensolver below.
  dealii::DynamicSparsityPattern dsp(n_dofs);
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                          /*keep_constrained_dofs=*/true);
  dealii::SparsityPattern sparsity_pattern;
  sparsity_pattern.copy_from(dsp);
  dealii::SparseMatrix<double> stiffness_full(sparsity_pattern);
  dealii::SparseMatrix<double> mass_full(sparsity_pattern);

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

  // Stiffness K_ij = int eps(phi_i) : C : eps(phi_j), step-8 style, and the
  // consistent mass M_ij = int rho phi_i . phi_j.
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("modal analysis solve cancelled");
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
    // Homogeneous Dirichlet constraints: fixed rows become identity rows and
    // their columns are eliminated from the free rows (the condensation of the
    // stiffness and mass matrices). Only the free block is used afterwards.
    constraints.distribute_local_to_global(cell_stiffness, local_dof_indices, stiffness_full);
    constraints.distribute_local_to_global(cell_mass, local_dof_indices, mass_full);
  }
  stiffness_full.compress(dealii::VectorOperation::add);
  mass_full.compress(dealii::VectorOperation::add);

  // Map the free dofs to a compact index space and solve the reduced pencil
  // K_ff x = lambda M_ff x. Both blocks are SPD (Dirichlet elimination), so the
  // shift-invert transformation at zero is well posed: the fixed dofs, which
  // would be infinite eigenvalues of the unreduced pencil, are simply absent.
  std::vector<int> reduced_index(n_dofs, -1);
  unsigned int n_free = 0;
  for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
    if (!constraints.is_constrained(i)) {
      reduced_index[i] = static_cast<int>(n_free++);
    }
  }

  dealii::DynamicSparsityPattern reduced_dsp(n_free);
  for (dealii::types::global_dof_index row = 0; row < n_dofs; ++row) {
    if (reduced_index[row] < 0) {
      continue;
    }
    for (auto entry = sparsity_pattern.begin(row); entry != sparsity_pattern.end(row); ++entry) {
      if (reduced_index[entry->column()] >= 0) {
        reduced_dsp.add(
            static_cast<dealii::types::global_dof_index>(reduced_index[row]),
            static_cast<dealii::types::global_dof_index>(reduced_index[entry->column()]));
      }
    }
  }
  dealii::SparsityPattern reduced_pattern;
  reduced_pattern.copy_from(reduced_dsp);

  // PETSc serial matrices of the free block: the solve is serial even though
  // the backend is declared for MPI execution.
  dealii::PETScWrappers::SparseMatrix stiffness_matrix;
  dealii::PETScWrappers::SparseMatrix mass_matrix;
  stiffness_matrix.reinit(reduced_pattern);
  mass_matrix.reinit(reduced_pattern);
  {
    std::vector<dealii::PETScWrappers::SparseMatrix::size_type> columns;
    std::vector<PetscScalar> stiffness_values;
    std::vector<PetscScalar> mass_values;
    for (dealii::types::global_dof_index row = 0; row < n_dofs; ++row) {
      if (reduced_index[row] < 0) {
        continue;
      }
      columns.clear();
      stiffness_values.clear();
      mass_values.clear();
      for (auto entry = sparsity_pattern.begin(row); entry != sparsity_pattern.end(row); ++entry) {
        if (reduced_index[entry->column()] < 0) {
          continue;
        }
        columns.push_back(static_cast<dealii::PETScWrappers::SparseMatrix::size_type>(
            reduced_index[entry->column()]));
        const auto column = static_cast<dealii::SparseMatrix<double>::size_type>(entry->column());
        stiffness_values.push_back(stiffness_full(row, column));
        mass_values.push_back(mass_full(row, column));
      }
      if (!columns.empty()) {
        const auto petsc_row =
            static_cast<dealii::PETScWrappers::SparseMatrix::size_type>(reduced_index[row]);
        stiffness_matrix.add(petsc_row, columns, stiffness_values);
        mass_matrix.add(petsc_row, columns, mass_values);
      }
    }
  }
  stiffness_matrix.compress(dealii::VectorOperation::add);
  mass_matrix.compress(dealii::VectorOperation::add);

  // One eigenvector per requested mode, in the reduced (free) index space.
  const dealii::IndexSet eigenvector_indices = dealii::complete_index_set(n_free);
  std::vector<dealii::PETScWrappers::MPI::Vector> eigenfunctions;
  eigenfunctions.reserve(num_modes);
  for (unsigned int mode = 0; mode < num_modes; ++mode) {
    eigenfunctions.emplace_back(eigenvector_indices, MPI_COMM_SELF);
  }
  std::vector<PetscScalar> slepc_eigenvalues;

  dealii::SolverControl eigensolver_control(10000, tolerance);
  dealii::SLEPcWrappers::SolverKrylovSchur eigensolver(eigensolver_control, MPI_COMM_SELF);
  eigensolver.set_problem_type(EPS_GHEP);
  // The shift-invert transformation is centred on zero, so the eigenvalues
  // closest to zero in magnitude are the lowest ones of the original problem.
  eigensolver.set_which_eigenpairs(EPS_TARGET_MAGNITUDE);

  // Shift-invert at zero: SLEPc's default inner solver (preonly + direct LU
  // of the shifted matrix) performs the factorisation the transformation
  // needs, so no custom KSP is attached.
  dealii::SLEPcWrappers::TransformationShiftInvert transformation(MPI_COMM_SELF);
  eigensolver.set_transformation(transformation);

  eigensolver.solve(stiffness_matrix, mass_matrix, slepc_eigenvalues, eigenfunctions,
                    eigenfunctions.size());
  eigensolver_ = "slepc-krylov-schur-shift-invert";

  // Scatter each mode back to the full dof vector (fixed dofs stay zero) and
  // pair it with its eigenvalue. SLEPc orders by distance to the shift, which
  // matches for a symmetric problem but is not guaranteed to be exactly
  // ascending, so sort explicitly.
  std::vector<std::pair<double, dealii::Vector<double>>> modes;
  modes.reserve(slepc_eigenvalues.size());
  for (std::size_t k = 0; k < slepc_eigenvalues.size(); ++k) {
    dealii::Vector<double> mode(dof_handler.n_dofs());
    for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
      if (reduced_index[i] >= 0) {
        mode[i] = eigenfunctions[k][static_cast<dealii::types::global_dof_index>(reduced_index[i])];
      }
    }
    // The sign of an eigenvector is arbitrary: make the largest entry positive.
    dealii::types::global_dof_index largest = 0;
    for (dealii::types::global_dof_index i = 1; i < mode.size(); ++i) {
      if (std::abs(mode[i]) > std::abs(mode[largest])) {
        largest = i;
      }
    }
    if (mode[largest] < 0.0) {
      mode *= -1.0;
    }
    modes.emplace_back(static_cast<double>(slepc_eigenvalues[k]), std::move(mode));
  }
  std::sort(modes.begin(), modes.end(),
            [](const auto &left, const auto &right) { return left.first < right.first; });

  eigenvalues_.clear();
  frequencies_.clear();
  for (const auto &mode : modes) {
    eigenvalues_.push_back(mode.first);
    // A slightly negative eigenvalue is numerical noise around a rigid mode.
    frequencies_.push_back(std::sqrt(std::max(mode.first, 0.0)) / (2.0 * std::numbers::pi));
  }

  // One VTU per mode with the displacement and the mode frequency.
  std::vector<std::string> displacement_names(dim, "displacement");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      displacement_interpretation(dim,
                                  dealii::DataComponentInterpretation::component_is_part_of_vector);
  const std::filesystem::path parent = output_file.parent_path();
  if (!parent.empty()) {
    std::filesystem::create_directories(parent);
  }
  for (std::size_t k = 0; k < modes.size(); ++k) {
    std::filesystem::path mode_path = output_file;
    mode_path.replace_filename(output_file.stem().string() + ".mode_" + std::to_string(k + 1) +
                               ".vtu");

    dealii::Vector<double> frequency_field(dof_handler.n_dofs());
    frequency_field = frequencies_[k];

    dealii::DataOut<dim> data_out;
    data_out.attach_dof_handler(dof_handler);
    data_out.add_data_vector(dof_handler, modes[k].second, displacement_names,
                             displacement_interpretation);
    data_out.add_data_vector(frequency_field, "frequency_Hz");
    data_out.build_patches(*mapping, degree);

    std::ofstream output(mode_path);
    if (!output) {
      throw std::runtime_error("cannot open output file '" + mode_path.string() + "'");
    }
    data_out.write_vtu(output);
    if (!output) {
      throw std::runtime_error("failed to write output file '" + mode_path.string() + "'");
    }
    mode_output_paths_.push_back(mode_path.string());
  }

  std::ostringstream summary;
  summary << "solved: " << frequencies_.size() << " modes";
  if (!frequencies_.empty()) {
    summary << ", f1=" << frequencies_.front() << " Hz";
  }
  status_ = summary.str();
#endif
}

template class ModalAnalysis<2>;
template class ModalAnalysis<3>;

} // namespace fem
