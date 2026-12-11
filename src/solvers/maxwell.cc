#include <fem/solvers/maxwell.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function_lib.h>
#include <deal.II/base/function_parser.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/reference_cell.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/lapack_full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>

// SLEPc needs PETSc with real scalars (deal.II's SLEPc wrappers are used with
// real eigenpairs here).
#if defined(DEAL_II_WITH_SLEPC) && defined(DEAL_II_WITH_PETSC) &&                                  \
    !defined(DEAL_II_PETSC_WITH_COMPLEX)
#define FEM_MAXWELL_WITH_SLEPC 1

#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/slepc_solver.h>
#endif

#include <algorithm>
#include <cctype>
#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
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

constexpr unsigned int default_num_modes = 6;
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
///
/// The value is parsed by MaterialCard so the backend shares the unit
/// vocabulary of the material system: a bare number means the dimensionless
/// value, an explicit unit must be a dimensionless spelling (`-`, `1`).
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
/// constant `pi`.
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

/// Dirichlet data `E_z = g(x)` per mesh boundary id, from
/// `boundary_conditions[name] = "E_z=<expression>"`.
///
/// Every boundary without an entry keeps the homogeneous PEC condition
/// `E_z = 0`. Other condition types (ports, impedance walls) are rejected.
template <int dim>
std::map<dealii::types::boundary_id, std::string>
parse_boundary_values(const Study &study, const MeshMeta &meta) {
  std::map<std::string, dealii::types::boundary_id> id_by_name;
  for (const auto &[id, name] : meta.boundary_names) {
    id_by_name.emplace(name, static_cast<dealii::types::boundary_id>(id));
  }

  std::map<dealii::types::boundary_id, std::string> values;
  for (const auto &[name, spec] : study.boundary_conditions) {
    const auto found = id_by_name.find(name);
    if (found == id_by_name.end()) {
      std::string known;
      for (const auto &boundary : id_by_name) {
        if (!known.empty()) {
          known += ", ";
        }
        known += boundary.first;
      }
      throw std::runtime_error("maxwell: unknown boundary name '" + name + "' (known: " +
                               (known.empty() ? "none" : known) + ")");
    }
    const std::string trimmed = trim(spec);
    static constexpr std::string_view electric_field_prefix = "E_z=";
    if (!trimmed.starts_with(electric_field_prefix)) {
      throw std::runtime_error(
          "maxwell: boundary '" + name + "' has unsupported condition '" + spec +
          "' (supported: 'E_z=<expression>'); ports, impedance walls and the "
          "time-harmonic problem are the next step");
    }
    const std::string expression = trim(trimmed.substr(electric_field_prefix.size()));
    if (expression.empty()) {
      throw std::runtime_error("maxwell: boundary '" + name + "' E_z is empty");
    }
    dealii::FunctionParser<dim> validation(1);
    initialize_expression<dim>(validation, expression, "boundary '" + name + "' E_z");
    values[found->second] = expression;
  }
  return values;
}

/// One eigenpair of the waveguide problem: k_c^2 and the E_z mode.
struct Eigenpair {
  double eigenvalue = 0.0;
  dealii::Vector<double> mode;
};

/// Normalizes @p mode to a maximum absolute value of one, with a positive
/// peak (eigenvectors are determined up to a sign).
void normalize_mode(dealii::Vector<double> &mode) {
  double max_abs = 0.0;
  dealii::types::global_dof_index peak = 0;
  for (dealii::types::global_dof_index i = 0; i < mode.size(); ++i) {
    if (std::abs(mode[i]) > max_abs) {
      max_abs = std::abs(mode[i]);
      peak = i;
    }
  }
  if (max_abs == 0.0) {
    return;
  }
  const double sign = mode[peak] < 0.0 ? -1.0 : 1.0;
  mode *= sign / max_abs;
}

/// Sorts the candidates by eigenvalue, drops spurious modes and keeps the
/// lowest @p n_modes physical ones.
///
/// Dirichlet constraints leave the constrained degrees of freedom decoupled
/// from the interior, with a non-zero diagonal in both matrices. They add one
/// spurious eigenvalue per constrained dof, whose eigenvector is supported on
/// the boundary only. Physical E_z modes vanish on the PEC walls.
std::vector<Eigenpair> select_modes(std::vector<Eigenpair> candidates,
                                   const dealii::AffineConstraints<double> &constraints,
                                   const unsigned int n_modes) {
  std::sort(candidates.begin(), candidates.end(),
            [](const Eigenpair &left, const Eigenpair &right) {
              return left.eigenvalue < right.eigenvalue;
            });

  std::vector<Eigenpair> modes;
  for (auto &candidate : candidates) {
    if (modes.size() == n_modes) {
      break;
    }
    double boundary_norm = 0.0;
    double total_norm = 0.0;
    for (dealii::types::global_dof_index i = 0; i < candidate.mode.size(); ++i) {
      const double value = candidate.mode[i];
      total_norm += value * value;
      if (constraints.is_constrained(i)) {
        boundary_norm += value * value;
      }
    }
    const bool boundary_mode = total_norm == 0.0 || std::sqrt(boundary_norm / total_norm) > 0.5;
    if (boundary_mode) {
      continue;
    }
    if (!(candidate.eigenvalue > 0.0)) {
      throw std::runtime_error("maxwell: eigensolver returned a non-positive eigenvalue " +
                               std::to_string(candidate.eigenvalue));
    }
    normalize_mode(candidate.mode);
    modes.push_back(std::move(candidate));
  }
  if (modes.size() < n_modes) {
    throw std::runtime_error("maxwell: only " + std::to_string(modes.size()) + " of " +
                             std::to_string(n_modes) +
                             " requested modes are physical; refine the mesh or lower num_modes");
  }
  return modes;
}

#ifdef FEM_MAXWELL_WITH_SLEPC
/// deal.II, PETSc and SLEPc must be initialized once per process. The static
/// object initializes them on first use and finalizes them at exit; a host
/// that already owns the MPI runtime is left alone.
void ensure_dealii_runtime() {
  if (dealii::Utilities::MPI::job_supports_mpi()) {
    PetscBool initialized = PETSC_FALSE;
    PetscInitialized(&initialized);
    if (initialized == PETSC_FALSE) {
      throw std::runtime_error(
          "maxwell: MPI is initialized but PETSc/SLEPc is not; initialize "
          "PETSc before running the SLEPc eigensolver, or use eigensolver=lapack");
    }
    return;
  }
  static int argc = 0;
  static char **argv = nullptr;
  static dealii::Utilities::MPI::MPI_InitFinalize initialization(
      argc, argv, dealii::numbers::invalid_unsigned_int);
  (void)initialization;
}

/// Lowest modes with SLEPc's Krylov-Schur solver, the approach of step-36:
/// the generalized Hermitian problem is solved directly for the smallest
/// real eigenvalues.
std::vector<Eigenpair> solve_with_slepc(const dealii::SparseMatrix<double> &stiffness,
                                       const dealii::SparseMatrix<double> &mass,
                                       const dealii::SparsityPattern &sparsity,
                                       const unsigned int n_modes) {
  ensure_dealii_runtime();

  const dealii::types::global_dof_index n_dofs = stiffness.m();

  // Serial PETSc objects on PETSC_COMM_SELF: run() is a serial solve.
  dealii::PETScWrappers::SparseMatrix petsc_stiffness;
  dealii::PETScWrappers::SparseMatrix petsc_mass;
  petsc_stiffness.reinit(sparsity);
  petsc_mass.reinit(sparsity);
  for (auto entry = stiffness.begin(); entry != stiffness.end(); ++entry) {
    petsc_stiffness.set(entry->row(), entry->column(), entry->value());
  }
  for (auto entry = mass.begin(); entry != mass.end(); ++entry) {
    petsc_mass.set(entry->row(), entry->column(), entry->value());
  }
  petsc_stiffness.compress(dealii::VectorOperation::insert);
  petsc_mass.compress(dealii::VectorOperation::insert);

  dealii::SolverControl solver_control(10000, 1e-10, /*log_history=*/false,
                                       /*log_result=*/false);
  dealii::SLEPcWrappers::SolverKrylovSchur eigensolver(solver_control, PETSC_COMM_SELF);

  eigensolver.set_which_eigenpairs(EPS_SMALLEST_REAL);
  eigensolver.set_problem_type(EPS_GHEP);

  // A couple of extra pairs give select_modes() room to drop spurious modes.
  const unsigned int n_solve = std::min<unsigned int>(n_modes + 2, n_dofs - 1);

  dealii::IndexSet locally_owned(n_dofs);
  locally_owned.add_range(0, n_dofs);
  std::vector<PetscScalar> eigenvalues;
  std::vector<dealii::PETScWrappers::MPI::Vector> eigenvectors(n_solve);
  for (auto &eigenvector : eigenvectors) {
    eigenvector.reinit(locally_owned, PETSC_COMM_SELF);
  }
  eigensolver.solve(petsc_stiffness, petsc_mass, eigenvalues, eigenvectors, n_solve);

  std::vector<Eigenpair> candidates;
  candidates.reserve(eigenvalues.size());
  for (std::size_t i = 0; i < eigenvalues.size(); ++i) {
    Eigenpair pair;
    pair.eigenvalue = std::real(eigenvalues[i]);
    pair.mode.reinit(n_dofs);
    for (dealii::types::global_dof_index dof = 0; dof < n_dofs; ++dof) {
      const PetscScalar value = eigenvectors[i][dof];
      pair.mode[dof] = std::real(value);
    }
    candidates.push_back(std::move(pair));
  }
  return candidates;
}
#endif

/// Lowest modes with a dense LAPACK generalized symmetric eigensolver.
/// Intended as the fallback for small problems only: assembling the dense
/// matrices costs O(n^2) memory and the solve O(n^3) time.
std::vector<Eigenpair> solve_with_lapack(const dealii::SparseMatrix<double> &stiffness,
                                        const dealii::SparseMatrix<double> &mass,
                                        const unsigned int n_modes) {
  const dealii::types::global_dof_index n_dofs = stiffness.m();
  dealii::LAPACKFullMatrix<double> dense_stiffness(n_dofs);
  dealii::LAPACKFullMatrix<double> dense_mass(n_dofs);
  for (dealii::types::global_dof_index row = 0; row < n_dofs; ++row) {
    for (auto entry = stiffness.begin(row); entry != stiffness.end(row); ++entry) {
      dense_stiffness(row, entry->column()) = entry->value();
    }
    for (auto entry = mass.begin(row); entry != mass.end(row); ++entry) {
      dense_mass(row, entry->column()) = entry->value();
    }
  }

  // A couple of extra pairs give select_modes() room to drop spurious modes.
  const unsigned int n_keep = std::min<unsigned int>(n_modes + 2, n_dofs);
  std::vector<dealii::Vector<double>> eigenvectors(n_keep);
  dense_stiffness.compute_generalized_eigenvalues_symmetric(dense_mass, eigenvectors, 1);

  std::vector<Eigenpair> candidates;
  candidates.reserve(n_keep);
  for (unsigned int i = 0; i < n_keep; ++i) {
    Eigenpair pair;
    pair.eigenvalue = std::real(dense_stiffness.eigenvalue(i));
    pair.mode = std::move(eigenvectors[i]);
    candidates.push_back(std::move(pair));
  }
  return candidates;
}

} // namespace

template <int dim> const BackendInfo &Maxwell<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-maxwell";
    info.name = "deal.II Maxwell";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::electromagnetics};
    return info;
  }();
  return backend_info;
}

template <int dim> void Maxwell<dim>::prepare(const Study &study) {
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

template <int dim> void Maxwell<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("Maxwell::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  eigenvalues_.clear();
  cutoff_wavenumbers_.clear();
  cutoff_frequencies_.clear();
  eigensolver_.clear();
  relative_permittivity_ = 0.0;
  relative_permeability_ = 0.0;
  speed_of_light_ = 0.0;
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void Maxwell<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string Maxwell<dim>::status() const { return status_; }

template <int dim> void Maxwell<dim>::solve() {
  if constexpr (dim != 2) {
    throw std::runtime_error(
        "maxwell: the 3D formulation is the next step; this prototype solves the 2D TM "
        "eigenmode problem -Delta E_z = k_c^2 E_z in a PEC waveguide. The planned 3D "
        "extension is the vector Maxwell curl-curl formulation with FE_Nedelec (step-81), "
        "followed by the driven time-harmonic problem with ports and PML");
  } else {
    dealii::Triangulation<dim> triangulation;
    MeshReader<dim> reader(triangulation);
    const MeshMeta meta = reader.read(study_.mesh_path);

    // Dirichlet data per boundary; boundaries without an entry are PEC walls.
    const std::map<dealii::types::boundary_id, std::string> dirichlet =
        parse_boundary_values<dim>(study_, meta);

    // The element family is chosen from the mesh, but the mesh has to be
    // uniform: FE_SimplexP and FE_Q cannot be mixed.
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

    const Medium medium = parse_medium(study_);
    const double speed_of_light =
        1.0 / std::sqrt(vacuum_permittivity * medium.relative_permittivity *
                        vacuum_permeability * medium.relative_permeability);

    unsigned int degree = 1;
    if (const auto found = study_.solver_parameters.find("degree");
        found != study_.solver_parameters.end()) {
      degree = parse_positive_integer(found->second, "solver parameter 'degree'");
    }
    // Driven Helmholtz problem -Delta E_z - k^2 E_z = f with Dirichlet data:
    // selected by `wavenumber`, `source` or boundary conditions. Without any
    // of them the TM eigenmode problem is solved.
    double wavenumber = 0.0;
    const bool wavenumber_given = study_.solver_parameters.count("wavenumber") != 0;
    if (const auto found = study_.solver_parameters.find("wavenumber");
        found != study_.solver_parameters.end()) {
      wavenumber = parse_double(found->second, "solver parameter 'wavenumber'");
    }
    std::unique_ptr<dealii::FunctionParser<dim>> maxwell_source;
    if (const auto found = study_.solver_parameters.find("source");
        found != study_.solver_parameters.end()) {
      maxwell_source = std::make_unique<dealii::FunctionParser<dim>>(1);
      initialize_expression<dim>(*maxwell_source, found->second, "solver parameter 'source'");
    }
    const bool driven = wavenumber_given || maxwell_source != nullptr || !dirichlet.empty();

    unsigned int requested_modes = default_num_modes;
    std::string eigensolver = "auto";
    unsigned int max_iterations = 1000;
    double tolerance = 1e-9;
    if (driven) {
      if (study_.solver_parameters.count("num_modes") != 0 ||
          study_.solver_parameters.count("eigensolver") != 0) {
        throw std::runtime_error(
            "maxwell: solver parameters 'num_modes' and 'eigensolver' only apply to the "
            "eigenmode problem, not to the driven problem");
      }
      if (const auto found = study_.solver_parameters.find("max_iterations");
          found != study_.solver_parameters.end()) {
        max_iterations =
            parse_positive_integer(found->second, "solver parameter 'max_iterations'");
      }
      if (const auto found = study_.solver_parameters.find("tolerance");
          found != study_.solver_parameters.end()) {
        tolerance = parse_double(found->second, "solver parameter 'tolerance'");
        if (!(tolerance > 0.0 && tolerance < 1.0)) {
          throw std::runtime_error("solver parameter 'tolerance' must be in (0, 1), got " +
                                   found->second);
        }
      }
    } else {
      if (const auto found = study_.solver_parameters.find("num_modes");
          found != study_.solver_parameters.end()) {
        requested_modes =
            parse_positive_integer(found->second, "solver parameter 'num_modes'");
      }
      if (const auto found = study_.solver_parameters.find("eigensolver");
          found != study_.solver_parameters.end()) {
        eigensolver = trim(found->second);
      }
      if (eigensolver != "auto" && eigensolver != "slepc" && eigensolver != "lapack") {
        throw std::runtime_error("solver parameter 'eigensolver' must be 'auto', 'slepc' or "
                                 "'lapack', got '" +
                                 eigensolver + "'");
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

    dealii::DoFHandler<dim> dof_handler(triangulation);
    dof_handler.distribute_dofs(*fe);

    const dealii::types::global_dof_index n_dofs = dof_handler.n_dofs();
    if (!driven && requested_modes >= n_dofs) {
      throw std::runtime_error("solver parameter 'num_modes' (" +
                               std::to_string(requested_modes) +
                               ") must be smaller than the number of degrees of freedom (" +
                               std::to_string(n_dofs) + ")");
    }

    // Dirichlet data: E_z = g(x) where given, E_z = 0 (perfect electric
    // conductor) on every other boundary.
    dealii::AffineConstraints<double> constraints;
    const dealii::Functions::ZeroFunction<dim> pec_wall;
    std::set<dealii::types::boundary_id> boundary_ids;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (cell->face(face)->at_boundary()) {
          boundary_ids.insert(cell->face(face)->boundary_id());
        }
      }
    }
    if (boundary_ids.empty()) {
      throw std::runtime_error("mesh '" + study_.mesh_path +
                               "' has no boundary faces to impose E_z on");
    }
    for (const dealii::types::boundary_id id : boundary_ids) {
      const auto found = dirichlet.find(id);
      if (found == dirichlet.end()) {
        dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, pec_wall,
                                                        constraints);
      } else {
        dealii::FunctionParser<dim> prescribed(1);
        initialize_expression<dim>(prescribed, found->second, "boundary E_z");
        dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, prescribed,
                                                        constraints);
      }
    }
    for (const auto &[id, expression] : dirichlet) {
      if (boundary_ids.count(id) == 0) {
        throw std::runtime_error("maxwell: boundary id " + std::to_string(id) +
                                 " has E_z data but no boundary faces in mesh '" +
                                 study_.mesh_path + "'");
      }
    }
    constraints.close();

    if (driven) {
      dealii::DynamicSparsityPattern driven_sparsity(n_dofs);
      dealii::DoFTools::make_sparsity_pattern(dof_handler, driven_sparsity, constraints,
                                             /*keep_constrained_dofs=*/false);
      dealii::SparsityPattern driven_pattern;
      driven_pattern.copy_from(driven_sparsity);
      dealii::SparseMatrix<double> system_matrix(driven_pattern);
      dealii::Vector<double> solution(n_dofs);
      dealii::Vector<double> system_rhs(n_dofs);

      dealii::FEValues<dim> driven_values(*mapping, *fe, *quadrature,
                                          dealii::update_values | dealii::update_gradients |
                                              dealii::update_quadrature_points |
                                              dealii::update_JxW_values);
      const unsigned int driven_dofs_per_cell = fe->n_dofs_per_cell();
      const unsigned int driven_q_points = driven_values.n_quadrature_points;
      dealii::FullMatrix<double> cell_matrix(driven_dofs_per_cell, driven_dofs_per_cell);
      dealii::Vector<double> cell_rhs(driven_dofs_per_cell);
      std::vector<dealii::types::global_dof_index> driven_dof_indices(driven_dofs_per_cell);

      // Weak form: (grad E_z, grad v) - k^2 (E_z, v) = (f, v). The
      // inhomogeneous Dirichlet data is moved to the right-hand side by the
      // constrained distribution.
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        if (cancelled_.load()) {
          throw std::runtime_error("maxwell solve cancelled");
        }
        driven_values.reinit(cell);
        cell_matrix = 0.0;
        cell_rhs = 0.0;
        for (unsigned int q = 0; q < driven_q_points; ++q) {
          if (maxwell_source) {
            const double source_value =
                maxwell_source->value(driven_values.quadrature_point(q));
            for (unsigned int i = 0; i < driven_dofs_per_cell; ++i) {
              cell_rhs(i) +=
                  source_value * driven_values.shape_value(i, q) * driven_values.JxW(q);
            }
          }
          for (unsigned int i = 0; i < driven_dofs_per_cell; ++i) {
            for (unsigned int j = 0; j < driven_dofs_per_cell; ++j) {
              cell_matrix(i, j) +=
                  (driven_values.shape_grad(i, q) * driven_values.shape_grad(j, q) -
                   wavenumber * wavenumber * driven_values.shape_value(i, q) *
                       driven_values.shape_value(j, q)) *
                  driven_values.JxW(q);
            }
          }
        }
        cell->get_dof_indices(driven_dof_indices);
        constraints.distribute_local_to_global(cell_matrix, cell_rhs, driven_dof_indices,
                                               system_matrix, system_rhs);
      }

      const double rhs_norm = system_rhs.l2_norm();
      dealii::SolverControl solver_control(
          max_iterations, tolerance * (rhs_norm > 0.0 ? rhs_norm : 1.0));
      dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
      dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
      preconditioner.initialize(system_matrix, 1.2);
      solver.solve(system_matrix, solution, system_rhs, preconditioner);
      constraints.distribute(solution);

      relative_permittivity_ = medium.relative_permittivity;
      relative_permeability_ = medium.relative_permeability;
      speed_of_light_ = speed_of_light;
      output_path_ = output_file.string();

      // Output: the driven electric field E_z. Plain text keeps the VTU
      // readable and diffable by the verification harness.
      dealii::DataOut<dim> data_out;
      data_out.attach_dof_handler(dof_handler);
      data_out.add_data_vector(dof_handler, solution, std::vector<std::string>{"E_z"});
      data_out.build_patches(*mapping, degree);

      dealii::DataOutBase::VtkFlags vtk_flags;
      vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
      data_out.set_flags(vtk_flags);

      if (const std::filesystem::path parent =
              std::filesystem::path(output_path_).parent_path();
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
      return;
    }

    dealii::DynamicSparsityPattern dsp(n_dofs);
    dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                           /*keep_constrained_dofs=*/false);
    dealii::SparsityPattern sparsity_pattern;
    sparsity_pattern.copy_from(dsp);
    dealii::SparseMatrix<double> stiffness_matrix(sparsity_pattern);
    dealii::SparseMatrix<double> mass_matrix(sparsity_pattern);

    dealii::FEValues<dim> fe_values(*mapping, *fe, *quadrature,
                                    dealii::update_values | dealii::update_gradients |
                                        dealii::update_JxW_values);
    const unsigned int dofs_per_cell = fe->n_dofs_per_cell();
    const unsigned int n_q_points = fe_values.n_quadrature_points;
    dealii::FullMatrix<double> cell_stiffness(dofs_per_cell, dofs_per_cell);
    dealii::FullMatrix<double> cell_mass(dofs_per_cell, dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

    // Scalar Laplacian stiffness and mass matrices: the TM waveguide
    // eigenproblem K x = k_c^2 M x.
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (cancelled_.load()) {
        throw std::runtime_error("maxwell solve cancelled");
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

    std::vector<Eigenpair> modes;
    bool solved = false;
#ifdef FEM_MAXWELL_WITH_SLEPC
    if (eigensolver == "auto" || eigensolver == "slepc") {
      eigensolver_ = "slepc-krylov-schur";
      modes = select_modes(
          solve_with_slepc(stiffness_matrix, mass_matrix, sparsity_pattern, requested_modes),
          constraints, requested_modes);
      solved = true;
    }
#endif
    if (!solved) {
      if (eigensolver == "slepc") {
        throw std::runtime_error(
            "maxwell: eigensolver 'slepc' requested, but this deal.II build has no "
            "usable SLEPc support; use eigensolver=lapack");
      }
      eigensolver_ = "lapack-dense";
      modes = select_modes(solve_with_lapack(stiffness_matrix, mass_matrix, requested_modes),
                           constraints, requested_modes);
    }

    relative_permittivity_ = medium.relative_permittivity;
    relative_permeability_ = medium.relative_permeability;
    speed_of_light_ = speed_of_light;
    for (const Eigenpair &pair : modes) {
      const double cutoff_wavenumber = std::sqrt(pair.eigenvalue);
      eigenvalues_.push_back(pair.eigenvalue);
      cutoff_wavenumbers_.push_back(cutoff_wavenumber);
      cutoff_frequencies_.push_back(cutoff_wavenumber * speed_of_light /
                                    (2.0 * dealii::numbers::PI));
    }
    output_path_ = output_file.string();

    // Output: one E_z field per mode. Plain text keeps the VTU readable and
    // diffable by the verification harness.
    dealii::DataOut<dim> data_out;
    data_out.attach_dof_handler(dof_handler);
    for (std::size_t i = 0; i < modes.size(); ++i) {
      data_out.add_data_vector(dof_handler, modes[i].mode,
                               std::vector<std::string>{"E_z_mode_" + std::to_string(i + 1)});
    }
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
    data_out.write_vtu(output);
    if (!output) {
      throw std::runtime_error("failed to write output file '" + output_path_ + "'");
    }
  }
}

template class Maxwell<2>;
template class Maxwell<3>;

} // namespace fem
