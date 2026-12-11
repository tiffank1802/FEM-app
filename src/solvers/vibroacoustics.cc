#include <fem/solvers/vibroacoustics.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/mpi.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/reference_cell.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/lapack_full_matrix.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>

// SLEPc needs PETSc with real scalars (deal.II's SLEPc wrappers are used with
// real eigenpairs here).
#if defined(DEAL_II_WITH_SLEPC) && defined(DEAL_II_WITH_PETSC) &&                                  \
    !defined(DEAL_II_PETSC_WITH_COMPLEX)
#define FEM_VIBROACOUSTICS_WITH_SLEPC 1

#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/slepc_solver.h>
#include <deal.II/lac/slepc_spectral_transformation.h>
#endif

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fem {
namespace {

constexpr const char *fluid_material = "fluid";
constexpr const char *solid_material = "solid";
constexpr unsigned int default_num_modes = 5;
constexpr double default_tolerance = 1e-10;
constexpr unsigned int default_max_iterations = 10000;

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

/// Splits "key=value;key=value" material text into trimmed pairs.
std::vector<std::pair<std::string, std::string>> material_entries(const std::string &text) {
  std::vector<std::pair<std::string, std::string>> entries;
  std::istringstream stream(text);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      throw std::runtime_error("material entry '" + item + "' is not of the form key=value");
    }
    entries.emplace_back(trim(item.substr(0, equals)), trim(item.substr(equals + 1)));
  }
  return entries;
}

/// A positive material value with an optional unit. With @p kind the unit is
/// converted to SI by the material unit system (density, pressure); without a
/// kind only a bare number or m/s is accepted (speed of sound).
double parse_positive_value(const std::string &text, const std::string &what,
                            const std::optional<QuantityKind> kind) {
  Quantity quantity;
  try {
    quantity = parse_quantity(text);
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
  if (!quantity.unit.empty()) {
    if (kind) {
      try {
        quantity.value = to_si(quantity, *kind);
      } catch (const std::exception &error) {
        throw std::runtime_error(what + ": " + error.what());
      }
    } else if (quantity.unit != "m/s") {
      throw std::runtime_error(what + ": unsupported unit '" + quantity.unit + "' (expected m/s)");
    }
  }
  if (!std::isfinite(quantity.value) || !(quantity.value > 0.0)) {
    throw std::runtime_error(what + " must be positive, got '" + text + "'");
  }
  return quantity.value;
}

/// Inviscid acoustic medium, SI units (kg/m3, m/s, Pa).
struct FluidMaterial {
  double density = 1.2;
  double speed_of_sound = 343.0;

  double bulk_modulus() const { return density * speed_of_sound * speed_of_sound; }
};

FluidMaterial parse_fluid_material(const Study &study) {
  const auto entry = study.materials.find(fluid_material);
  if (entry == study.materials.end()) {
    throw std::runtime_error(
        std::string("vibroacoustics needs a '") + fluid_material +
        "' material, e.g. density=1.2 kg/m3; speed_of_sound=343 m/s");
  }

  FluidMaterial material;
  std::optional<double> bulk_modulus;
  for (const auto &[key, value] : material_entries(entry->second)) {
    if (key == "density" || key == "rho") {
      material.density = parse_positive_value(value, std::string("material '") + fluid_material +
                                                          "' " + key,
                                              QuantityKind::density);
    } else if (key == "speed_of_sound" || key == "c") {
      material.speed_of_sound = parse_positive_value(
          value, std::string("material '") + fluid_material + "' " + key, std::nullopt);
    } else if (key == "bulk_modulus" || key == "K") {
      bulk_modulus = parse_positive_value(value,
                                          std::string("material '") + fluid_material + "' " + key,
                                          QuantityKind::pressure);
    } else {
      throw std::runtime_error(std::string("material '") + fluid_material +
                               "' has unknown property '" + key +
                               "' (supported: density, rho, speed_of_sound, c, bulk_modulus, K)");
    }
  }
  if (bulk_modulus) {
    material.speed_of_sound = std::sqrt(*bulk_modulus / material.density);
  }
  return material;
}

/// Isotropic linear-elastic solid, SI units (Pa, -, kg/m3).
struct SolidMaterial {
  double youngs_modulus = 2.1e11;
  double poisson_ratio = 0.3;
  double density = 7850.0;

  double lambda() const {
    return youngs_modulus * poisson_ratio /
           ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
  }

  double mu() const { return youngs_modulus / (2.0 * (1.0 + poisson_ratio)); }
};

SolidMaterial parse_solid_material(const Study &study) {
  const auto entry = study.materials.find(solid_material);
  if (entry == study.materials.end()) {
    throw std::runtime_error(std::string("vibroacoustics needs a '") + solid_material +
                             "' material, e.g. E=210 GPa;nu=0.3;rho=7850 kg/m3");
  }

  MaterialCard card(solid_material);
  for (const auto &[key, value] : material_entries(entry->second)) {
    std::string property;
    if (key == "E" || key == "young_modulus" || key == "youngs_modulus") {
      property = "young_modulus";
    } else if (key == "nu" || key == "poisson_ratio") {
      property = "poisson_ratio";
    } else if (key == "rho" || key == "density") {
      property = "density";
    } else {
      throw std::runtime_error(std::string("material '") + solid_material +
                               "' has unknown property '" + key + "' (supported: E, nu, rho)");
    }
    try {
      card.set(property, value);
    } catch (const std::exception &error) {
      throw std::runtime_error(std::string("material '") + solid_material + "' " + key + ": " +
                               error.what());
    }
  }

  SolidMaterial material;
  if (const auto value = card.get("young_modulus")) {
    material.youngs_modulus = *value;
  }
  if (const auto value = card.get("poisson_ratio")) {
    material.poisson_ratio = *value;
  }
  if (const auto value = card.get("density")) {
    material.density = *value;
  }

  std::ostringstream error;
  if (!card.validate(error)) {
    throw std::runtime_error(std::string("material '") + solid_material + "': " + error.str());
  }
  if (!(material.youngs_modulus > 0.0)) {
    throw std::runtime_error("material 'solid' needs a positive Young's modulus E, got " +
                             std::to_string(material.youngs_modulus));
  }
  if (!(material.poisson_ratio > -1.0 && material.poisson_ratio < 0.5)) {
    throw std::runtime_error("material 'solid' needs a Poisson ratio in (-1, 0.5), got " +
                             std::to_string(material.poisson_ratio));
  }
  return material;
}

/// Which subdomain each boundary id belongs to, from the full mesh.
struct BoundarySides {
  std::set<dealii::types::boundary_id> fluid;
  std::set<dealii::types::boundary_id> solid;
};

template <int dim>
BoundarySides boundary_sides(const dealii::Triangulation<dim> &triangulation,
                             const dealii::types::material_id fluid,
                             const dealii::types::material_id solid) {
  BoundarySides sides;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary()) {
        continue;
      }
      const dealii::types::boundary_id id = cell->face(face)->boundary_id();
      if (cell->material_id() == fluid) {
        sides.fluid.insert(id);
      } else if (cell->material_id() == solid) {
        sides.solid.insert(id);
      }
    }
  }
  return sides;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Zero displacement on these boundaries, restricted to the listed
  /// components; an empty component list fixes all of them.
  std::map<dealii::types::boundary_id, std::set<unsigned int>> fixed;
  /// Pressure-release (p = 0) fluid boundaries.
  std::set<dealii::types::boundary_id> pressure_release;
};

BoundaryConditions parse_boundary_conditions(const Study &study, const MeshMeta &meta,
                                             const BoundarySides &sides, const unsigned int dim) {
  std::map<std::string, dealii::types::boundary_id> id_by_name;
  for (const auto &[id, name] : meta.boundary_names) {
    id_by_name.emplace(name, static_cast<dealii::types::boundary_id>(id));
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

    const bool is_fluid = sides.fluid.count(id) != 0;
    const bool is_solid = sides.solid.count(id) != 0;
    if (is_fluid && is_solid) {
      throw std::runtime_error("boundary '" + name +
                               "' touches both the fluid and the solid subdomain; split the "
                               "physical group");
    }
    if (!is_fluid && !is_solid) {
      throw std::runtime_error("boundary '" + name + "' does not belong to a known subdomain");
    }

    const std::string spec = trim(value);
    if (is_solid) {
      if (spec == "fixed") {
        conditions.fixed[id] = {};
      } else if (spec == "fixed-x") {
        conditions.fixed[id] = {0};
      } else if (spec == "fixed-y") {
        if (dim < 2) {
          throw std::runtime_error("boundary '" + name + "': fixed-y needs 2d or 3d");
        }
        conditions.fixed[id] = {1};
      } else if (spec == "fixed-z") {
        if (dim < 3) {
          throw std::runtime_error("boundary '" + name + "': fixed-z needs 3d");
        }
        conditions.fixed[id] = {2};
      } else {
        throw std::runtime_error("solid boundary '" + name +
                                 "' accepts fixed, fixed-x, fixed-y, fixed-z, got '" + spec + "'");
      }
    } else {
      if (spec == "rigid" || spec == "wall") {
        // Natural boundary condition, nothing to constrain.
      } else if (spec == "pressure_release" || spec == "open" || spec == "pressure=0") {
        conditions.pressure_release.insert(id);
      } else if (spec.rfind("pressure=", 0) == 0) {
        throw std::runtime_error("fluid boundary '" + name +
                                 "': a driven pressure boundary is not supported by the coupled "
                                 "eigenvalue problem; use pressure=0 or pressure_release");
      } else {
        throw std::runtime_error("fluid boundary '" + name +
                                 "' accepts rigid, wall, pressure_release, open, pressure=0, got "
                                 "'" +
                                 spec + "'");
      }
    }
  }
  return conditions;
}

/// One eigenpair expanded to the full dof space.
struct Mode {
  double eigenvalue = 0.0;
  dealii::Vector<double> vector;
};

#ifdef FEM_VIBROACOUSTICS_WITH_SLEPC
/// deal.II, PETSc and SLEPc must be initialized once per process. The static
/// object initializes them on first use and finalizes them at exit; a host
/// that already owns the MPI runtime is left alone.
void ensure_dealii_runtime() {
  if (dealii::Utilities::MPI::job_supports_mpi()) {
    PetscBool initialized = PETSC_FALSE;
    PetscInitialized(&initialized);
    if (initialized == PETSC_FALSE) {
      throw std::runtime_error(
          "vibroacoustics: MPI is initialized but PETSc/SLEPc is not; initialize "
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

/// Modes of the reduced pencil closest to @p shift with SLEPc's Krylov-Schur
/// solver and shift-invert. The non-symmetric pencil also has non-positive
/// eigenvalues (indefinite mass block, rigid-body and uniform-pressure
/// modes), so the shift selects the positive resonance range.
std::vector<Mode> solve_with_slepc(const dealii::SparseMatrix<double> &stiffness_full,
                                   const dealii::SparseMatrix<double> &mass_full,
                                   const dealii::SparsityPattern &sparsity_pattern,
                                   const std::vector<int> &reduced_index,
                                   const unsigned int n_free, const unsigned int n_modes,
                                   const double tolerance, const unsigned int max_iterations,
                                   const double shift) {
  ensure_dealii_runtime();

  dealii::DynamicSparsityPattern reduced_dsp(n_free);
  for (dealii::types::global_dof_index row = 0; row < stiffness_full.m(); ++row) {
    if (reduced_index[row] < 0) {
      continue;
    }
    for (auto entry = sparsity_pattern.begin(row); entry != sparsity_pattern.end(row); ++entry) {
      if (reduced_index[entry->column()] >= 0) {
        reduced_dsp.add(static_cast<dealii::types::global_dof_index>(reduced_index[row]),
                        static_cast<dealii::types::global_dof_index>(reduced_index[entry->column()]));
      }
    }
  }
  dealii::SparsityPattern reduced_pattern;
  reduced_pattern.copy_from(reduced_dsp);

  dealii::PETScWrappers::SparseMatrix stiffness_matrix;
  dealii::PETScWrappers::SparseMatrix mass_matrix;
  stiffness_matrix.reinit(reduced_pattern);
  mass_matrix.reinit(reduced_pattern);
  {
    std::vector<dealii::PETScWrappers::SparseMatrix::size_type> columns;
    std::vector<PetscScalar> stiffness_values;
    std::vector<PetscScalar> mass_values;
    for (dealii::types::global_dof_index row = 0; row < stiffness_full.m(); ++row) {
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

  const dealii::IndexSet eigenvector_indices = dealii::complete_index_set(n_free);
  std::vector<dealii::PETScWrappers::MPI::Vector> eigenvectors;
  eigenvectors.reserve(n_modes);
  for (unsigned int mode = 0; mode < n_modes; ++mode) {
    eigenvectors.emplace_back(eigenvector_indices, MPI_COMM_SELF);
  }
  std::vector<PetscScalar> slepc_eigenvalues;

  dealii::SolverControl solver_control(max_iterations, tolerance, /*log_history=*/false,
                                      /*log_result=*/false);
  dealii::SLEPcWrappers::SolverKrylovSchur eigensolver(solver_control, MPI_COMM_SELF);
  // The coupled pencil is non-symmetric (generalized non-Hermitian).
  eigensolver.set_problem_type(EPS_GNHEP);
  eigensolver.set_which_eigenpairs(EPS_TARGET_MAGNITUDE);

  // Shift-invert around a slightly negative shift: the smallest positive
  // eigenvalues are the ones closest to the shift, and K - shift M is
  // positive definite when K is only positive semidefinite.
  dealii::SLEPcWrappers::TransformationShiftInvert transformation(
      MPI_COMM_SELF, dealii::SLEPcWrappers::TransformationShiftInvert::AdditionalData(shift));
  eigensolver.set_transformation(transformation);

  eigensolver.solve(stiffness_matrix, mass_matrix, slepc_eigenvalues, eigenvectors,
                    eigenvectors.size());

  std::vector<Mode> modes;
  modes.reserve(slepc_eigenvalues.size());
  for (std::size_t k = 0; k < slepc_eigenvalues.size(); ++k) {
    Mode mode;
    mode.eigenvalue = static_cast<double>(slepc_eigenvalues[k]);
    mode.vector.reinit(stiffness_full.m());
    for (dealii::types::global_dof_index i = 0; i < stiffness_full.m(); ++i) {
      if (reduced_index[i] >= 0) {
        mode.vector[i] =
            eigenvectors[k][static_cast<dealii::types::global_dof_index>(reduced_index[i])];
      }
    }
    modes.push_back(std::move(mode));
  }
  return modes;
}
#endif

/// Lowest modes of the reduced pencil with a dense LAPACK eigensolver.
///
/// The coupled pencil is non-symmetric (the pressure load on the structure
/// and the wall acceleration on the fluid sit in different blocks), so it is
/// reduced to the standard problem `M^{-1} K x = lambda x` and solved with
/// LAPACK's general eigensolver (xGEEV). Intended as the fallback for small
/// problems only: assembling the dense matrices costs O(n^2) memory and the
/// solve O(n^3) time.
std::vector<Mode> solve_with_lapack(const dealii::SparseMatrix<double> &stiffness_full,
                                    const dealii::SparseMatrix<double> &mass_full,
                                    const std::vector<int> &reduced_index,
                                    const unsigned int n_free, const unsigned int n_modes) {
  dealii::LAPACKFullMatrix<double> dense_stiffness(n_free);
  dealii::LAPACKFullMatrix<double> dense_mass(n_free);
  for (dealii::types::global_dof_index row = 0; row < stiffness_full.m(); ++row) {
    if (reduced_index[row] < 0) {
      continue;
    }
    for (auto entry = stiffness_full.begin(row); entry != stiffness_full.end(row); ++entry) {
      if (reduced_index[entry->column()] < 0) {
        continue;
      }
      const auto reduced_row = static_cast<dealii::types::global_dof_index>(reduced_index[row]);
      const auto reduced_column =
          static_cast<dealii::types::global_dof_index>(reduced_index[entry->column()]);
      dense_stiffness(reduced_row, reduced_column) = entry->value();
    }
    for (auto entry = mass_full.begin(row); entry != mass_full.end(row); ++entry) {
      if (reduced_index[entry->column()] < 0) {
        continue;
      }
      const auto reduced_row = static_cast<dealii::types::global_dof_index>(reduced_index[row]);
      const auto reduced_column =
          static_cast<dealii::types::global_dof_index>(reduced_index[entry->column()]);
      dense_mass(reduced_row, reduced_column) = entry->value();
    }
  }

  // The coupled mass matrix is nonsingular (block triangular with positive
  // definite diagonal blocks), so the pencil reduces to M^{-1} K.
  dense_mass.compute_lu_factorization();
  dense_mass.solve(dense_stiffness);
  dense_stiffness.compute_eigenvalues(/*right_eigenvectors=*/true);

  // The physical resonances are real and positive; keep them and sort them
  // ascending. Complex eigenvalues and non-positive ones are artifacts of the
  // non-symmetric pressure formulation (indefinite mass block, uniform
  // pressure and rigid-body modes).
  std::vector<std::pair<double, unsigned int>> candidates;
  candidates.reserve(n_free);
  for (unsigned int i = 0; i < n_free; ++i) {
    const std::complex<double> eigenvalue = dense_stiffness.eigenvalue(i);
    if (std::abs(eigenvalue.imag()) <= 1e-8 * (1.0 + std::abs(eigenvalue.real()))) {
      candidates.emplace_back(eigenvalue.real(), i);
    }
  }
  std::sort(candidates.begin(), candidates.end());
  double largest_eigenvalue = 0.0;
  for (const auto &candidate : candidates) {
    largest_eigenvalue = std::max(largest_eigenvalue, std::abs(candidate.first));
  }
  const double eigenvalue_floor = 1e-10 * largest_eigenvalue;
  candidates.erase(std::remove_if(candidates.begin(), candidates.end(),
                                  [eigenvalue_floor](const std::pair<double, unsigned int> &entry) {
                                    return entry.first <= eigenvalue_floor;
                                  }),
                   candidates.end());

  const unsigned int n_keep = std::min<unsigned int>(n_modes, candidates.size());
  const auto eigenvectors = dense_stiffness.get_right_eigenvectors();
  std::vector<Mode> modes;
  modes.reserve(n_keep);
  for (unsigned int k = 0; k < n_keep; ++k) {
    Mode mode;
    mode.eigenvalue = candidates[k].first;
    mode.vector.reinit(stiffness_full.m());
    for (dealii::types::global_dof_index i = 0; i < stiffness_full.m(); ++i) {
      if (reduced_index[i] >= 0) {
        mode.vector[i] = eigenvectors(reduced_index[i], candidates[k].second).real();
      }
    }
    modes.push_back(std::move(mode));
  }
  return modes;
}

} // namespace

template <int dim> const BackendInfo &VibroAcoustics<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-vibroacoustics";
    info.name = "deal.II Vibroacoustics";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::multiphysics};
    return info;
  }();
  return backend_info;
}

template <int dim> void VibroAcoustics<dim>::prepare(const Study &study) {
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

template <int dim> void VibroAcoustics<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("VibroAcoustics::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  eigenvalues_.clear();
  frequencies_.clear();
  interface_pressure_.clear();
  interface_normal_displacement_.clear();
  interface_faces_ = 0;
  interface_measure_ = 0.0;
  eigensolver_.clear();
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void VibroAcoustics<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string VibroAcoustics<dim>::status() const { return status_; }

template <int dim> void VibroAcoustics<dim>::solve() {
  dealii::Triangulation<dim> triangulation;
  MeshReader<dim> reader(triangulation);
  const MeshMeta meta = reader.read(study_.mesh_path);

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

  // ---- Subdomains ---------------------------------------------------------
  std::set<dealii::types::material_id> material_ids;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    material_ids.insert(cell->material_id());
  }
  if (material_ids.size() != 2) {
    throw std::runtime_error(
        "vibroacoustics: the mesh needs exactly two subdomains (fluid and solid), found " +
        std::to_string(material_ids.size()));
  }
  dealii::types::material_id fluid_id = *material_ids.begin();
  dealii::types::material_id solid_id = *material_ids.rbegin();
  if (const auto found = study_.solver_parameters.find("fluid_subdomain");
      found != study_.solver_parameters.end()) {
    fluid_id = static_cast<dealii::types::material_id>(
        parse_positive_integer(found->second, "solver parameter 'fluid_subdomain'"));
  }
  if (const auto found = study_.solver_parameters.find("solid_subdomain");
      found != study_.solver_parameters.end()) {
    solid_id = static_cast<dealii::types::material_id>(
        parse_positive_integer(found->second, "solver parameter 'solid_subdomain'"));
  }
  if (fluid_id == solid_id || material_ids.count(fluid_id) == 0 ||
      material_ids.count(solid_id) == 0) {
    throw std::runtime_error("vibroacoustics: fluid_subdomain and solid_subdomain must be the "
                             "two material ids of the mesh");
  }

  const FluidMaterial fluid = parse_fluid_material(study_);
  const SolidMaterial solid = parse_solid_material(study_);

  // ---- Parameters ---------------------------------------------------------
  unsigned int degree = 1;
  if (const auto found = study_.solver_parameters.find("degree");
      found != study_.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }
  unsigned int pressure_degree = degree;
  if (const auto found = study_.solver_parameters.find("pressure_degree");
      found != study_.solver_parameters.end()) {
    pressure_degree = parse_positive_integer(found->second, "solver parameter 'pressure_degree'");
  }
  unsigned int num_modes = default_num_modes;
  if (const auto found = study_.solver_parameters.find("num_modes");
      found != study_.solver_parameters.end()) {
    num_modes = parse_positive_integer(found->second, "solver parameter 'num_modes'");
  }
  double tolerance = default_tolerance;
  if (const auto found = study_.solver_parameters.find("tolerance");
      found != study_.solver_parameters.end()) {
    tolerance = parse_double(found->second, "solver parameter 'tolerance'");
    if (!(tolerance > 0.0 && tolerance < 1.0)) {
      throw std::runtime_error("solver parameter 'tolerance' must be in (0, 1), got " +
                               found->second);
    }
  }
  unsigned int max_iterations = default_max_iterations;
  if (const auto found = study_.solver_parameters.find("max_iterations");
      found != study_.solver_parameters.end()) {
    max_iterations = parse_positive_integer(found->second, "solver parameter 'max_iterations'");
  }
  std::string eigensolver = "auto";
  if (const auto found = study_.solver_parameters.find("eigensolver");
      found != study_.solver_parameters.end()) {
    eigensolver = trim(found->second);
  }
  if (eigensolver != "auto" && eigensolver != "slepc" && eigensolver != "lapack") {
    throw std::runtime_error(
        "solver parameter 'eigensolver' must be 'auto', 'slepc' or 'lapack', got '" + eigensolver +
        "'");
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

  const BoundarySides sides = boundary_sides(triangulation, fluid_id, solid_id);
  const BoundaryConditions boundary = parse_boundary_conditions(study_, meta, sides, dim);

  // ---- Finite element -----------------------------------------------------
  std::unique_ptr<dealii::FiniteElement<dim>> displacement_fe;
  std::unique_ptr<dealii::FiniteElement<dim>> pressure_fe;
  std::unique_ptr<dealii::Quadrature<dim>> quadrature;
  std::unique_ptr<dealii::Quadrature<dim - 1>> face_quadrature;
  std::unique_ptr<dealii::Mapping<dim>> mapping;
  if (simplex) {
    displacement_fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree);
    pressure_fe = std::make_unique<dealii::FE_SimplexP<dim>>(pressure_degree);
    quadrature = std::make_unique<dealii::QGaussSimplex<dim>>(std::max(degree, pressure_degree) + 1);
    face_quadrature =
        std::make_unique<dealii::QGaussSimplex<dim - 1>>(std::max(degree, pressure_degree) + 1);
    mapping = std::make_unique<dealii::MappingFE<dim>>(dealii::FE_SimplexP<dim>(1));
  } else {
    displacement_fe = std::make_unique<dealii::FE_Q<dim>>(degree);
    pressure_fe = std::make_unique<dealii::FE_Q<dim>>(pressure_degree);
    quadrature = std::make_unique<dealii::QGauss<dim>>(std::max(degree, pressure_degree) + 1);
    face_quadrature =
        std::make_unique<dealii::QGauss<dim - 1>>(std::max(degree, pressure_degree) + 1);
    mapping = std::make_unique<dealii::MappingQ<dim>>(1);
  }
  const dealii::FESystem<dim> fe_system(*displacement_fe, dim, *pressure_fe, 1);

  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe_system);
  const auto n_dofs = dof_handler.n_dofs();

  const dealii::FEValuesExtractors::Vector displacements(0);
  const dealii::FEValuesExtractors::Scalar pressure(dim);

  // ---- Interface ----------------------------------------------------------
  /// Solid-cell face on the fluid/solid interface.
  struct InterfaceFace {
    typename dealii::DoFHandler<dim>::active_cell_iterator cell;
    unsigned int face;
  };
  std::vector<InterfaceFace> interface_faces;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->material_id() != solid_id) {
      continue;
    }
    for (const unsigned int face : cell->face_indices()) {
      if (cell->face(face)->at_boundary()) {
        continue;
      }
      if (cell->neighbor(face)->material_id() != fluid_id) {
        continue;
      }
      if (cell->face(face)->has_children()) {
        throw std::runtime_error(
            "vibroacoustics: refined meshes are not supported, the interface faces must match "
            "node to node");
      }
      interface_faces.push_back({cell, face});
    }
  }
  if (interface_faces.empty()) {
    throw std::runtime_error(
        "vibroacoustics: the mesh has no interface between the fluid and the solid subdomain");
  }
  interface_faces_ = static_cast<unsigned int>(interface_faces.size());

  // ---- Constraints --------------------------------------------------------
  dealii::AffineConstraints<double> constraints;

  // Solid Dirichlet conditions and pressure-release fluid walls.
  {
    const dealii::Functions::ZeroFunction<dim> zero(fe_system.n_components());
    for (const auto &[id, components] : boundary.fixed) {
      dealii::ComponentMask mask(fe_system.n_components(), false);
      if (components.empty()) {
        for (unsigned int component = 0; component < dim; ++component) {
          mask.set(component, true);
        }
      } else {
        for (const unsigned int component : components) {
          mask.set(component, true);
        }
      }
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, zero,
                                                       constraints, mask);
    }
    for (const dealii::types::boundary_id id : boundary.pressure_release) {
      dealii::ComponentMask mask(fe_system.n_components(), false);
      mask.set(dim, true);
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, id, zero,
                                                       constraints, mask);
    }
  }

  // The displacement lives on the solid subdomain and the pressure on the
  // fluid one; the other field is constrained to zero. Interface dofs belong
  // to both subdomains and stay free.
  {
    std::vector<bool> on_solid(n_dofs, false);
    std::vector<bool> on_fluid(n_dofs, false);
    std::vector<unsigned int> component(n_dofs, dealii::numbers::invalid_unsigned_int);
    std::vector<dealii::types::global_dof_index> local_dof_indices(fe_system.n_dofs_per_cell());
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      cell->get_dof_indices(local_dof_indices);
      const bool is_solid = cell->material_id() == solid_id;
      const bool is_fluid = cell->material_id() == fluid_id;
      for (unsigned int local = 0; local < fe_system.n_dofs_per_cell(); ++local) {
        const auto global = local_dof_indices[local];
        component[global] = fe_system.system_to_component_index(local).first;
        if (is_solid) {
          on_solid[global] = true;
        }
        if (is_fluid) {
          on_fluid[global] = true;
        }
      }
    }
    for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
      const bool is_displacement = component[i] < dim;
      const bool inactive = is_displacement ? !on_solid[i] : !on_fluid[i];
      if (inactive && !constraints.is_constrained(i)) {
        constraints.add_line(i);
      }
    }
  }
  constraints.close();

  const unsigned int n_free = n_dofs - constraints.n_constraints();
  if (num_modes > n_free) {
    throw std::runtime_error("solver parameter 'num_modes' (" + std::to_string(num_modes) +
                             ") exceeds the number of free degrees of freedom (" +
                             std::to_string(n_free) + ")");
  }

  // ---- Assembly -----------------------------------------------------------
  dealii::DynamicSparsityPattern dsp(n_dofs);
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                          /*keep_constrained_dofs=*/false);
  dealii::SparsityPattern sparsity_pattern;
  sparsity_pattern.copy_from(dsp);
  dealii::SparseMatrix<double> stiffness_matrix(sparsity_pattern);
  dealii::SparseMatrix<double> mass_matrix(sparsity_pattern);

  dealii::FEValues<dim> fe_values(*mapping, fe_system, *quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_JxW_values);
  dealii::FEFaceValues<dim> face_fe_values(*mapping, fe_system, *face_quadrature,
                                           dealii::update_values |
                                               dealii::update_normal_vectors |
                                               dealii::update_JxW_values);
  const unsigned int dofs_per_cell = fe_system.n_dofs_per_cell();
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  const unsigned int n_face_q_points = face_fe_values.n_quadrature_points;

  dealii::FullMatrix<double> cell_stiffness(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> cell_mass(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> face_stiffness(dofs_per_cell, dofs_per_cell);
  dealii::FullMatrix<double> face_mass(dofs_per_cell, dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi(dofs_per_cell);

  const double lambda = solid.lambda();
  const double mu = solid.mu();
  const double fluid_density = fluid.density;
  const double inverse_speed_squared = 1.0 / (fluid.speed_of_sound * fluid.speed_of_sound);

  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("vibroacoustics solve cancelled");
    }
    fe_values.reinit(cell);
    cell_stiffness = 0.0;
    cell_mass = 0.0;
    if (cell->material_id() == solid_id) {
      // Linear elasticity K_ij = int eps(phi_i) : C : eps(phi_j) and the
      // consistent mass M_ij = int rho_s phi_i . phi_j.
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
            cell_mass(i, j) += solid.density *
                               (phi_i * fe_values[displacements].value(j, q)) *
                               fe_values.JxW(q);
          }
        }
      }
    } else {
      // Acoustic Helmholtz in pressure form: K_ij = int grad(q_i) . grad(q_j)
      // and M_ij = int q_i q_j / c^2.
      for (unsigned int q = 0; q < n_q_points; ++q) {
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          const dealii::Tensor<1, dim> grad_i = fe_values[pressure].gradient(i, q);
          const double value_i = fe_values[pressure].value(i, q);
          for (unsigned int j = 0; j < dofs_per_cell; ++j) {
            cell_stiffness(i, j) +=
                (grad_i * fe_values[pressure].gradient(j, q)) * fe_values.JxW(q);
            cell_mass(i, j) += value_i * fe_values[pressure].value(j, q) *
                               inverse_speed_squared * fe_values.JxW(q);
          }
        }
      }
    }
    cell->get_dof_indices(local_dof_indices);
    constraints.distribute_local_to_global(cell_stiffness, local_dof_indices, stiffness_matrix);
    constraints.distribute_local_to_global(cell_mass, local_dof_indices, mass_matrix);
  }

  // Interface coupling, assembled from the solid side with n_s the solid
  // outward normal (pointing into the fluid) and
  // G_ij = int_Gamma phi_u,i . n_s phi_p,j:
  //
  //   K(1,2) = G          (pressure load on the structure)
  //   M(2,1) = -rho_f G^T (wall acceleration drives the fluid)
  //
  // which is the linear pencil of
  //   K_s u + G p = omega^2 M_s u,
  //   K_f p - omega^2 M_f p = -rho_f omega^2 G^T u.
  for (const InterfaceFace &interface : interface_faces) {
    if (cancelled_.load()) {
      throw std::runtime_error("vibroacoustics solve cancelled");
    }
    face_fe_values.reinit(interface.cell, interface.face);
    face_stiffness = 0.0;
    face_mass = 0.0;
    for (unsigned int q = 0; q < n_face_q_points; ++q) {
      const dealii::Tensor<1, dim> normal = face_fe_values.normal_vector(q);
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        const dealii::Tensor<1, dim> phi_i = face_fe_values[displacements].value(i, q);
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          const double value_j = face_fe_values[pressure].value(j, q);
          const double coupling = (phi_i * normal) * value_j * face_fe_values.JxW(q);
          face_stiffness(i, j) += coupling;
          face_mass(j, i) -= fluid_density * coupling;
        }
      }
    }
    interface.cell->get_dof_indices(local_dof_indices);
    constraints.distribute_local_to_global(face_stiffness, local_dof_indices, stiffness_matrix);
    constraints.distribute_local_to_global(face_mass, local_dof_indices, mass_matrix);
  }
  stiffness_matrix.compress(dealii::VectorOperation::add);
  mass_matrix.compress(dealii::VectorOperation::add);

  // ---- Eigenvalue problem -------------------------------------------------
  // Map the free dofs to a compact index space and solve the reduced pencil.
  std::vector<int> reduced_index(n_dofs, -1);
  unsigned int n_reduced = 0;
  for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
    if (!constraints.is_constrained(i)) {
      reduced_index[i] = static_cast<int>(n_reduced++);
    }
  }

  // One extra mode is requested so that dropping the static uniform-pressure
  // mode still leaves num_modes coupled resonances.
  const unsigned int requested_modes = std::min<unsigned int>(num_modes + 1, n_free);

  std::vector<Mode> modes;
  bool solved = false;
#ifdef FEM_VIBROACOUSTICS_WITH_SLEPC
  if (eigensolver == "slepc") {
    // The pencil has a mass matrix with an indefinite coupling block, so its
    // spectrum also contains non-positive eigenvalues (uniform-pressure mode,
    // rigid-body modes, coupling artifacts). Target the positive resonance
    // range: the first cavity mode is of the order of pi c / (mesh diameter),
    // which is far enough above zero to keep the non-positive cluster out of
    // the requested modes.
    dealii::Point<dim> lower_corner = triangulation.get_vertices()[0];
    dealii::Point<dim> upper_corner = lower_corner;
    for (const auto &vertex : triangulation.get_vertices()) {
      for (unsigned int d = 0; d < dim; ++d) {
        lower_corner[d] = std::min(lower_corner[d], vertex[d]);
        upper_corner[d] = std::max(upper_corner[d], vertex[d]);
      }
    }
    const double diameter = (upper_corner - lower_corner).norm();
    const double acoustic_estimate =
        diameter > 0.0 ? dealii::numbers::PI * fluid.speed_of_sound / diameter : 0.0;
    const double shift = acoustic_estimate * acoustic_estimate;
    eigensolver_ = "slepc-krylov-schur-shift-invert";
    modes = solve_with_slepc(stiffness_matrix, mass_matrix, sparsity_pattern, reduced_index,
                             n_reduced, requested_modes, tolerance, max_iterations, shift);
    solved = true;
  }
#endif
  if (!solved) {
    if (eigensolver == "slepc") {
      throw std::runtime_error(
          "vibroacoustics: eigensolver 'slepc' requested, but this deal.II build has no "
          "usable SLEPc support; use eigensolver=lapack");
    }
    eigensolver_ = "lapack-dense";
    modes =
        solve_with_lapack(stiffness_matrix, mass_matrix, reduced_index, n_reduced, requested_modes);
  }

  std::sort(modes.begin(), modes.end(), [](const Mode &left, const Mode &right) {
    return left.eigenvalue < right.eigenvalue;
  });

  // Component of every dof: 0..dim-1 displacement, dim pressure.
  std::vector<unsigned int> dof_component(n_dofs, dim);
  {
    std::vector<dealii::types::global_dof_index> indices(dofs_per_cell);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      cell->get_dof_indices(indices);
      for (unsigned int local = 0; local < dofs_per_cell; ++local) {
        dof_component[indices[local]] = fe_system.system_to_component_index(local).first;
      }
    }
  }

  // The coupled pencil has a semidefinite stiffness and a mass matrix with a
  // negative block (the fluid/structure coupling in the pressure row), so its
  // spectrum also contains non-positive eigenvalues that have no resonance
  // meaning: the zero-frequency uniform-pressure mode of a sealed cavity and
  // the negative eigenvalues of the indefinite mass. The physical resonances
  // are the positive eigenvalues; keep those and drop the rest.
  double largest_eigenvalue = 0.0;
  for (const auto &mode : modes) {
    largest_eigenvalue = std::max(largest_eigenvalue, std::abs(mode.eigenvalue));
  }
  const double eigenvalue_floor = 1e-10 * largest_eigenvalue;
  modes.erase(std::remove_if(modes.begin(), modes.end(),
                             [&](const Mode &mode) {
                               if (mode.eigenvalue <= eigenvalue_floor) {
                                 return true;
                               }
                               // The static uniform-pressure mode has a
                               // pressure field that is constant over the
                               // fluid; structural modes (zero pressure) are
                               // kept.
                               double minimum = 0.0;
                               double maximum = 0.0;
                               bool first = true;
                               for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
                                 if (dof_component[i] != dim) {
                                   continue;
                                 }
                                 const double value = mode.vector[i];
                                 if (first) {
                                   minimum = maximum = value;
                                   first = false;
                                 } else {
                                   minimum = std::min(minimum, value);
                                   maximum = std::max(maximum, value);
                                 }
                               }
                               const double scale = std::max(std::abs(minimum), std::abs(maximum));
                               return scale > 0.0 && (maximum - minimum) <= 1e-8 * scale;
                             }),
               modes.end());
  // The uniform-pressure mode can also be computed as a small positive value
  // polluted by the indefinite mass block. A genuine resonance is separated
  // from it by orders of magnitude, so drop a leading eigenvalue that is
  // negligible against the next one.
  while (modes.size() >= 2 && modes[0].eigenvalue <= 1e-4 * modes[1].eigenvalue) {
    modes.erase(modes.begin());
  }
  if (modes.size() > num_modes) {
    modes.resize(num_modes);
  }

  // ---- Post-processing ----------------------------------------------------
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation> interpretation(
      dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
  interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);

  // Interface measure and per-mode interface means (pressure and normal
  // displacement u . n_s), evaluated on the solid side of the interface.
  dealii::FEFaceValues<dim> interface_values(*mapping, fe_system, *face_quadrature,
                                             dealii::update_values |
                                                 dealii::update_normal_vectors |
                                                 dealii::update_JxW_values);
  std::vector<dealii::types::global_dof_index> interface_indices(dofs_per_cell);
  interface_measure_ = 0.0;
  for (const InterfaceFace &interface : interface_faces) {
    interface_values.reinit(interface.cell, interface.face);
    for (unsigned int q = 0; q < interface_values.n_quadrature_points; ++q) {
      interface_measure_ += interface_values.JxW(q);
    }
  }

  const unsigned int n_active_cells = triangulation.n_active_cells();
  for (std::size_t k = 0; k < modes.size(); ++k) {
    const double omega_squared = std::max(modes[k].eigenvalue, 0.0);
    eigenvalues_.push_back(modes[k].eigenvalue);
    frequencies_.push_back(std::sqrt(omega_squared) / (2.0 * dealii::numbers::PI));

    // Physical fields of the mode: the eigenvector already holds the
    // displacement u and the pressure p. The constrained dofs are zero.
    dealii::Vector<double> field(n_dofs);
    for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
      field[i] = modes[k].vector[i];
    }

    // Normalise to a unit peak pressure with a positive peak (eigenvectors are
    // determined up to a sign); the displacement keeps its relative magnitude.
    double peak_value = 0.0;
    for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
      if (dof_component[i] == dim && std::abs(field[i]) > std::abs(peak_value)) {
        peak_value = field[i];
      }
    }
    if (peak_value == 0.0) {
      for (dealii::types::global_dof_index i = 0; i < n_dofs; ++i) {
        if (std::abs(field[i]) > std::abs(peak_value)) {
          peak_value = field[i];
        }
      }
    }
    if (peak_value != 0.0) {
      field *= (peak_value < 0.0 ? -1.0 : 1.0) / std::abs(peak_value);
    }

    // Interface means and cell fields of this mode.
    dealii::Vector<double> interface_pressure(n_active_cells);
    dealii::Vector<double> interface_normal(n_active_cells);
    double pressure_integral = 0.0;
    double normal_integral = 0.0;
    for (const InterfaceFace &interface : interface_faces) {
      interface_values.reinit(interface.cell, interface.face);
      interface.cell->get_dof_indices(interface_indices);
      double measure = 0.0;
      double face_pressure = 0.0;
      double face_normal = 0.0;
      for (unsigned int q = 0; q < interface_values.n_quadrature_points; ++q) {
        const dealii::Tensor<1, dim> normal = interface_values.normal_vector(q);
        const double jxw = interface_values.JxW(q);
        measure += jxw;
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          face_pressure += interface_values[pressure].value(i, q) * field[interface_indices[i]] *
                           jxw;
          face_normal += (interface_values[displacements].value(i, q) * normal) *
                         field[interface_indices[i]] * jxw;
        }
      }
      pressure_integral += face_pressure;
      normal_integral += face_normal;
      if (measure > 0.0) {
        interface_pressure[interface.cell->active_cell_index()] = face_pressure / measure;
        interface_normal[interface.cell->active_cell_index()] = face_normal / measure;
      }
    }
    interface_pressure_.push_back(pressure_integral / interface_measure_);
    interface_normal_displacement_.push_back(normal_integral / interface_measure_);

    const std::string suffix = "_mode_" + std::to_string(k + 1);
    std::vector<std::string> names(dim, "displacement" + suffix);
    names.emplace_back("pressure" + suffix);
    data_out.add_data_vector(field, names, dealii::DataOut<dim>::type_dof_data, interpretation);
    data_out.add_data_vector(interface_pressure, "interface_pressure" + suffix,
                             dealii::DataOut<dim>::type_cell_data);
    data_out.add_data_vector(interface_normal, "interface_normal_displacement" + suffix,
                             dealii::DataOut<dim>::type_cell_data);
  }

  output_path_ = output_file.string();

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

template class VibroAcoustics<2>;
template class VibroAcoustics<3>;

} // namespace fem
