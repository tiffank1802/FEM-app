#include <fem/solvers/parallel_two_phase_flow.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>
#include <deal.II/distributed/fully_distributed_tria.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_dgq.h>
#include <deal.II/fe/fe_raviart_thomas.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/grid/reference_cell.h>
#include <deal.II/grid/tria_description.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/petsc_solver.h>
#include <deal.II/lac/petsc_sparse_matrix.h>
#include <deal.II/lac/petsc_vector.h>
#include <deal.II/lac/sparsity_tools.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace fem {
namespace {

// The study parsing below mirrors the serial two-phase backend so that both
// accept exactly the same study vocabulary. Keep the two in sync.

constexpr const char *domain_material = "domain";

/// Lower clamp of the effective saturation in the capillary curve, where the
/// Brooks-Corey expression is singular.
constexpr double effective_saturation_floor = 1e-3;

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

unsigned int parse_nonnegative_integer(const std::string &text, const std::string &what) {
  const double value = parse_double(text, what);
  if (value < 0.0 || value != std::floor(value) || value > 1.0e6) {
    throw std::runtime_error(what + " '" + text + "' must be a non-negative integer");
  }
  return static_cast<unsigned int>(value);
}

/// One `key=value` entry of a material or boundary string.
struct Entry {
  std::string key;
  std::string value;
};

/// Splits a `;`-separated `key=value` list.
std::vector<Entry> split_entries(const std::string &text, const std::string &what) {
  std::vector<Entry> entries;
  std::istringstream stream(text);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      entries.push_back({item, ""});
    } else {
      entries.push_back({trim(item.substr(0, equals)), trim(item.substr(equals + 1))});
    }
  }
  if (entries.empty()) {
    throw std::runtime_error(what + " is empty");
  }
  return entries;
}

/// Viscosity in Pa s, parsed with MaterialCard so the backend shares the unit
/// vocabulary of the material system (a bare number is taken as Pa s).
double parse_viscosity_value(const std::string &text, const std::string &what) {
  try {
    const Quantity quantity = parse_quantity(text);
    std::string with_unit = text;
    if (quantity.unit.empty()) {
      with_unit += std::string(" ") + si_unit(QuantityKind::viscosity);
    }
    MaterialCard card("two_phase");
    card.set("dynamic_viscosity", with_unit);
    return *card.get("dynamic_viscosity");
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

TwoPhaseMaterial parse_material(const Study &study) {
  const auto entry = study.materials.find(domain_material);
  if (entry == study.materials.end()) {
    throw std::runtime_error("two-phase flow needs a 'domain' material, e.g. "
                             "permeability=1; viscosity_wetting=1; viscosity_nonwetting=1");
  }

  TwoPhaseMaterial material;
  for (const auto &item : split_entries(entry->second, "material 'domain'")) {
    const std::string &key = item.key;
    const std::string &value = item.value;
    const std::string what = "material 'domain' " + key;
    if (key == "permeability" || key == "K") {
      material.permeability = parse_double(value, what);
    } else if (key == "viscosity_wetting" || key == "mu_w") {
      material.viscosity_wetting = parse_viscosity_value(value, what);
    } else if (key == "viscosity_nonwetting" || key == "mu_o") {
      material.viscosity_nonwetting = parse_viscosity_value(value, what);
    } else if (key == "residual_wetting" || key == "S_wr") {
      material.residual_wetting = parse_double(value, what);
    } else if (key == "residual_nonwetting" || key == "S_or") {
      material.residual_nonwetting = parse_double(value, what);
    } else if (key == "wetting_exponent") {
      material.wetting_exponent = parse_double(value, what);
    } else if (key == "nonwetting_exponent") {
      material.nonwetting_exponent = parse_double(value, what);
    } else if (key == "capillary_entry_pressure" || key == "p_d") {
      material.capillary_entry_pressure = parse_double(value, what);
    } else if (key == "capillary_exponent" || key == "lambda_bc") {
      material.capillary_exponent = parse_double(value, what);
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key +
                               "' (supported: permeability, viscosity_wetting, "
                               "viscosity_nonwetting, residual_wetting, residual_nonwetting, "
                               "wetting_exponent, nonwetting_exponent, "
                               "capillary_entry_pressure, capillary_exponent)");
    }
  }

  std::string reason;
  if (!material.valid(&reason)) {
    throw std::runtime_error("material 'domain': " + reason);
  }
  return material;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Dirichlet global pressure per boundary.
  std::map<dealii::types::boundary_id, double> pressure;
  /// Saturation imposed on the inflow part of a boundary.
  std::map<dealii::types::boundary_id, double> inflow_saturation;
};

BoundaryConditions
parse_boundary_conditions(const Study &study,
                          const std::map<std::string, dealii::types::boundary_id> &id_by_name) {
  BoundaryConditions conditions;
  std::set<dealii::types::boundary_id> no_flow;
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

    for (const auto &item : split_entries(value, "boundary '" + name + "'")) {
      const std::string what = "boundary '" + name + "' " + item.key;
      if (item.key == "no_flow" || item.key == "wall" || item.key == "fixed") {
        if (conditions.pressure.count(id) != 0) {
          throw std::runtime_error("boundary '" + name +
                                   "' cannot be both no-flow and a pressure boundary");
        }
        no_flow.insert(id);
      } else if (item.key == "pressure") {
        if (no_flow.count(id) != 0) {
          throw std::runtime_error("boundary '" + name +
                                   "' cannot be both no-flow and a pressure boundary");
        }
        if (conditions.pressure.count(id) != 0) {
          throw std::runtime_error("boundary '" + name + "' has more than one pressure value");
        }
        conditions.pressure[id] = parse_double(item.value, what);
      } else if (item.key == "saturation") {
        const double saturation = parse_double(item.value, what);
        if (saturation < 0.0 || saturation > 1.0) {
          throw std::runtime_error(what + " must be in [0,1], got " + item.value);
        }
        conditions.inflow_saturation[id] = saturation;
      } else {
        throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + item.key +
                                 "' (expected 'no_flow', 'pressure=<value>' or "
                                 "'saturation=<value>')");
      }
    }
  }

  if (conditions.pressure.empty()) {
    throw std::runtime_error("two-phase flow needs at least one pressure boundary condition, "
                             "e.g. 'pressure=1'");
  }
  return conditions;
}

std::optional<std::string> find_parameter(const Study &study, const std::string &key) {
  const auto found = study.solver_parameters.find(key);
  if (found == study.solver_parameters.end()) {
    return std::nullopt;
  }
  return found->second;
}

double double_parameter(const Study &study, const std::string &key, const double fallback) {
  const auto text = find_parameter(study, key);
  if (!text) {
    return fallback;
  }
  return parse_double(trim(*text), "solver parameter '" + key + "'");
}

/// Capillary diffusion coefficient D(S) = K lambda_w lambda_o / lambda_t *
/// (-dpc/dS), non-negative.
double capillary_diffusivity(const TwoPhaseMaterial &material, const double saturation) {
  const double mobility = material.total_mobility(saturation);
  if (!(mobility > 0.0)) {
    return 0.0;
  }
  const double lambda_w =
      material.relative_permeability_wetting(saturation) / material.viscosity_wetting;
  const double lambda_o =
      material.relative_permeability_nonwetting(saturation) / material.viscosity_nonwetting;
  const double diffusion = material.permeability * lambda_w * lambda_o / mobility *
                           std::max(0.0, -material.capillary_pressure_derivative(saturation));
  return std::isfinite(diffusion) ? diffusion : 0.0;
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
ParallelTwoPhaseFlow<dim>::ParallelTwoPhaseFlow(MPI_Comm communicator)
    : communicator_(communicator) {}

template <int dim> const BackendInfo &ParallelTwoPhaseFlow<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-parallel-two-phase-flow";
    info.name = "deal.II MPI two-phase Darcy flow";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::cfd};
    return info;
  }();
  return backend_info;
}

template <int dim> void ParallelTwoPhaseFlow<dim>::prepare(const Study &study) {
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

template <int dim> void ParallelTwoPhaseFlow<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("ParallelTwoPhaseFlow::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  output_path_.clear();
  material_ = TwoPhaseMaterial{};
  end_time_ = 0.0;
  time_ = 0.0;
  time_steps_ = 0;
  injected_volume_ = 0.0;
  velocity_l2_norm_ = 0.0;
  pressure_l2_norm_ = 0.0;
  saturation_l2_norm_ = 0.0;
  saturation_integral_ = 0.0;
  saturation_samples_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void ParallelTwoPhaseFlow<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string ParallelTwoPhaseFlow<dim>::status() const { return status_; }

template <int dim> void ParallelTwoPhaseFlow<dim>::solve() {
  const MPI_Comm comm = communicator_;
  const unsigned int rank = dealii::Utilities::MPI::this_mpi_process(comm);
  const unsigned int n_ranks = dealii::Utilities::MPI::n_mpi_processes(comm);

  // All ranks work on the same study; broadcasting makes rank 0 authoritative
  // even when only the root process was given a complete study.
  const Study study = broadcast_study(study_, comm);

  const auto throw_if_cancelled = [&] {
    if (dealii::Utilities::MPI::max(cancelled_.load() ? 1u : 0u, comm) != 0) {
      throw std::runtime_error("two-phase flow solve cancelled");
    }
  };
  throw_if_cancelled();

  // Read the MSH file once, on rank 0, partition it with METIS and hand every
  // rank only its share of the mesh. fullydistributed (not p4est) is required
  // because the fixtures can be simplex meshes; FE_RaviartThomas is then
  // restricted to the hypercube ones below.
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

  const dealii::types::subdomain_id my_subdomain = triangulation.locally_owned_subdomain();

  // FE_RaviartThomas exists on hypercube cells only.
  unsigned int local_simplex = 0;
  unsigned int local_hypercube = 0;
  unsigned int local_other = 0;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    if (!cell->is_locally_owned()) {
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
  if (any_other != 0 || any_simplex != 0) {
    throw std::runtime_error("two-phase flow supports hypercube cells only (FE_RaviartThomas "
                             "is not available on simplex cells); mesh '" +
                             study.mesh_path + "'");
  }
  if (any_hypercube == 0) {
    throw std::runtime_error("mesh '" + study.mesh_path + "' has no active cells");
  }

  material_ = parse_material(study);

  // MeshReader names boundaries "boundary_<id>"; reproduce that vocabulary
  // from the globally known boundary ids of the distributed mesh.
  std::vector<unsigned int> local_boundary_ids;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    if (!cell->is_locally_owned()) {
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
  const BoundaryConditions boundaries = parse_boundary_conditions(study, id_by_name);

  const auto end_time_text = find_parameter(study, "end_time");
  if (!end_time_text) {
    throw std::runtime_error("two-phase flow needs the solver parameter 'end_time'");
  }
  end_time_ = parse_double(trim(*end_time_text), "solver parameter 'end_time'");
  if (!(end_time_ > 0.0)) {
    throw std::runtime_error("solver parameter 'end_time' must be positive");
  }
  const double fixed_time_step = double_parameter(study, "time_step", 0.0);
  if (fixed_time_step < 0.0) {
    throw std::runtime_error("solver parameter 'time_step' must be non-negative");
  }
  const double cfl = double_parameter(study, "cfl", 0.5);
  if (!(cfl > 0.0)) {
    throw std::runtime_error("solver parameter 'cfl' must be positive");
  }
  const double max_time_step = double_parameter(study, "max_time_step", 0.0);
  if (max_time_step < 0.0) {
    throw std::runtime_error("solver parameter 'max_time_step' must be non-negative");
  }
  const double initial_saturation = double_parameter(study, "initial_saturation", 0.0);
  if (initial_saturation < 0.0 || initial_saturation > 1.0) {
    throw std::runtime_error("solver parameter 'initial_saturation' must be in [0,1]");
  }
  if (const auto found = find_parameter(study, "degree"); found) {
    const unsigned int degree =
        parse_nonnegative_integer(trim(*found), "solver parameter 'degree'");
    if (degree != 0) {
      throw std::runtime_error(
          "the two-phase flow prototype supports degree=0 only (RT0/DGQ0): the explicit "
          "upwind saturation transport is not monotone for higher-order DG spaces "
          "without a slope limiter");
    }
  }

  // The parallel writer emits a PVTU master record, so the default extension
  // differs from the serial backend's `.vtu`.
  std::filesystem::path output_file(study.mesh_path);
  output_file.replace_extension(".pvtu");
  if (const auto found = find_parameter(study, "output"); found) {
    if (trim(*found).empty()) {
      throw std::runtime_error("solver parameter 'output' is empty");
    }
    output_file = trim(*found);
    output_file.replace_extension(".pvtu");
  }

  // Mixed velocity/pressure space (RT0 velocity, DGQ0 pressure) and the DGQ0
  // saturation live in two DoFHandlers on the same distributed triangulation:
  // each system then has its own IndexSet, constraints and sparsity pattern.
  const dealii::FE_RaviartThomas<dim> fe_velocity(0);
  const dealii::FE_DGQ<dim> fe_scalar(0);
  const dealii::FESystem<dim> fe_up(fe_velocity, 1, fe_scalar, 1);

  dealii::DoFHandler<dim> dof_handler_up(triangulation);
  dof_handler_up.distribute_dofs(fe_up);
  dealii::DoFHandler<dim> dof_handler_s(triangulation);
  dof_handler_s.distribute_dofs(fe_scalar);

  const dealii::IndexSet owned_up = dof_handler_up.locally_owned_dofs();
  const dealii::IndexSet relevant_up =
      dealii::DoFTools::extract_locally_relevant_dofs(dof_handler_up);
  const dealii::IndexSet owned_s = dof_handler_s.locally_owned_dofs();
  const dealii::IndexSet relevant_s =
      dealii::DoFTools::extract_locally_relevant_dofs(dof_handler_s);

  // DGQ0 has exactly one dof per cell; remember which one so the mixed
  // assembly and the transport can read the cell average from a ghosted
  // vector without a second FEValues.
  std::map<dealii::CellId, dealii::types::global_dof_index> saturation_dof;
  {
    std::vector<dealii::types::global_dof_index> indices(1);
    for (const auto &cell : dof_handler_s.active_cell_iterators()) {
      cell->get_dof_indices(indices);
      saturation_dof.emplace(cell->id(), indices[0]);
    }
  }

  const unsigned int dofs_per_cell_up = fe_up.n_dofs_per_cell();
  const dealii::QGauss<dim> quadrature(2);
  const dealii::QGauss<dim - 1> face_quadrature(2);
  const unsigned int n_q_points = quadrature.size();
  const unsigned int n_face_q_points = face_quadrature.size();
  const dealii::MappingQ<dim> mapping(1);

  // No-flow boundaries: zero normal velocity. Pressure boundaries stay free
  // and get their pressure through the boundary integral of the weak form.
  dealii::AffineConstraints<double> constraints_up;
  constraints_up.reinit(owned_up, relevant_up);
  {
    const dealii::Functions::ZeroFunction<dim> zero_velocity(dim);
    for (const auto &[name, boundary_id] : id_by_name) {
      (void)name;
      if (boundaries.pressure.count(boundary_id) != 0) {
        continue;
      }
      dealii::VectorTools::project_boundary_values_div_conforming(
          dof_handler_up, 0, zero_velocity, boundary_id, constraints_up, mapping);
    }
  }
  constraints_up.close();

  // Smallest cell width (twice the centre-to-face distance), used by the CFL
  // condition, reduced over ranks.
  double local_h_min = std::numeric_limits<double>::max();
  for (const auto &cell : triangulation.active_cell_iterators()) {
    if (!cell->is_locally_owned()) {
      continue;
    }
    for (const unsigned int face : cell->face_indices()) {
      local_h_min =
          std::min(local_h_min, 2.0 * (cell->face(face)->center() - cell->center()).norm());
    }
  }
  const double h_min = dealii::Utilities::MPI::min(local_h_min, comm);

  // Sparsity: the mixed system couples every dof of a cell (RT face dofs are
  // shared by neighbouring cells), the DG saturation couples a cell with its
  // face neighbours.
  dealii::DynamicSparsityPattern dsp_up(relevant_up);
  dealii::DoFTools::make_sparsity_pattern(dof_handler_up, dsp_up, constraints_up,
                                          /*keep_constrained_dofs=*/true);
  dealii::SparsityTools::distribute_sparsity_pattern(dsp_up, owned_up, comm, relevant_up);

  dealii::DynamicSparsityPattern dsp_s(relevant_s);
  {
    dealii::AffineConstraints<double> no_constraints;
    no_constraints.close();
    dealii::DoFTools::make_flux_sparsity_pattern(dof_handler_s, dsp_s, no_constraints,
                                                 /*keep_constrained_dofs=*/false, my_subdomain);
  }
  dealii::SparsityTools::distribute_sparsity_pattern(dsp_s, owned_s, comm, relevant_s);

  dealii::PETScWrappers::MPI::SparseMatrix up_matrix;
  up_matrix.reinit(owned_up, owned_up, dsp_up, comm);
  dealii::PETScWrappers::MPI::Vector up_rhs(owned_up, comm);
  dealii::PETScWrappers::MPI::Vector up_solution(owned_up, comm);
  dealii::PETScWrappers::MPI::Vector up_relevant(owned_up, relevant_up, comm);

  dealii::PETScWrappers::MPI::SparseMatrix saturation_matrix;
  saturation_matrix.reinit(owned_s, owned_s, dsp_s, comm);
  dealii::PETScWrappers::MPI::Vector saturation_rhs(owned_s, comm);
  dealii::PETScWrappers::MPI::Vector saturation_solution(owned_s, comm);
  dealii::PETScWrappers::MPI::Vector saturation_relevant(owned_s, relevant_s, comm);
  for (const auto index : owned_s) {
    saturation_solution[index] = initial_saturation;
  }
  saturation_solution.compress(dealii::VectorOperation::insert);
  saturation_relevant = saturation_solution;

  const dealii::FEValuesExtractors::Vector velocities(0);
  const dealii::FEValuesExtractors::Scalar pressure(dim);

  dealii::FEValues<dim> fe_values(fe_up, quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_JxW_values | dealii::update_quadrature_points);
  dealii::FEFaceValues<dim> fe_face_values(fe_up, face_quadrature,
                                           dealii::update_values | dealii::update_normal_vectors |
                                               dealii::update_JxW_values |
                                               dealii::update_quadrature_points);

  dealii::FullMatrix<double> local_matrix(dofs_per_cell_up, dofs_per_cell_up);
  dealii::Vector<double> local_rhs(dofs_per_cell_up);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell_up);

  std::vector<dealii::Tensor<1, dim>> velocity_values(n_q_points);
  std::vector<dealii::Tensor<1, dim>> face_velocity_values(n_face_q_points);
  std::vector<double> pressure_values(n_q_points);

  std::vector<dealii::Tensor<1, dim>> phi_u(dofs_per_cell_up);
  std::vector<double> div_u(dofs_per_cell_up);
  std::vector<double> phi_p(dofs_per_cell_up);

  std::vector<double> boundary_pressure_values(n_face_q_points);

  double time = 0.0;
  unsigned int time_steps = 0;
  double injected_volume = 0.0;

  while (time < end_time_) {
    throw_if_cancelled();
    const double remaining = end_time_ - time;

    // --- Pressure / velocity step: mixed saddle point with S^n frozen ------
    up_matrix = 0.0;
    up_rhs = 0.0;
    for (const auto &cell : dof_handler_up.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      fe_values.reinit(cell);
      const double cell_saturation = saturation_relevant[saturation_dof.at(cell->id())];
      local_matrix = 0.0;
      local_rhs = 0.0;
      for (unsigned int q = 0; q < n_q_points; ++q) {
        const double mobility_inverse = 1.0 / material_.total_mobility(cell_saturation);
        const double k_inverse = 1.0 / material_.permeability;
        for (unsigned int i = 0; i < dofs_per_cell_up; ++i) {
          phi_u[i] = fe_values[velocities].value(i, q);
          div_u[i] = fe_values[velocities].divergence(i, q);
          phi_p[i] = fe_values[pressure].value(i, q);
        }
        for (unsigned int i = 0; i < dofs_per_cell_up; ++i) {
          for (unsigned int j = 0; j < dofs_per_cell_up; ++j) {
            local_matrix(i, j) += (k_inverse * mobility_inverse * (phi_u[i] * phi_u[j]) -
                                   div_u[i] * phi_p[j] - phi_p[i] * div_u[j]) *
                                  fe_values.JxW(q);
          }
        }
      }
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->at_boundary(face)) {
          continue;
        }
        const auto found = boundaries.pressure.find(cell->face(face)->boundary_id());
        if (found == boundaries.pressure.end()) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        const dealii::Functions::ConstantFunction<dim> boundary_pressure(found->second, dim + 1);
        boundary_pressure.value_list(fe_face_values.get_quadrature_points(),
                                     boundary_pressure_values);
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          for (unsigned int i = 0; i < dofs_per_cell_up; ++i) {
            local_rhs(i) -= (fe_face_values[velocities].value(i, q) *
                             fe_face_values.normal_vector(q) * boundary_pressure_values[q]) *
                            fe_face_values.JxW(q);
          }
        }
      }
      cell->get_dof_indices(local_dof_indices);
      constraints_up.distribute_local_to_global(local_matrix, local_rhs, local_dof_indices,
                                                up_matrix, up_rhs);
    }
    up_matrix.compress(dealii::VectorOperation::add);
    up_rhs.compress(dealii::VectorOperation::add);

    throw_if_cancelled();
    {
      dealii::SolverControl solver_control(1, 0.0);
      dealii::PETScWrappers::SparseDirectMUMPS direct_solver(solver_control);
      direct_solver.set_symmetric_mode(false);
      direct_solver.solve(up_matrix, up_solution, up_rhs);
    }
    constraints_up.distribute(up_solution);
    up_relevant = up_solution;

    // --- Time step: CFL on the Darcy velocity, reduced over ranks ----------
    double local_max_velocity = 0.0;
    for (const auto &cell : dof_handler_up.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      fe_values.reinit(cell);
      fe_values[velocities].get_function_values(up_relevant, velocity_values);
      for (unsigned int q = 0; q < n_q_points; ++q) {
        local_max_velocity = std::max(local_max_velocity, velocity_values[q].norm());
      }
    }
    const double max_velocity = dealii::Utilities::MPI::max(local_max_velocity, comm);
    double time_step = 0.0;
    if (fixed_time_step > 0.0) {
      time_step = fixed_time_step;
    } else if (max_velocity > 0.0) {
      time_step = cfl * h_min / max_velocity;
    } else {
      time_step = remaining;
    }
    if (max_time_step > 0.0) {
      time_step = std::min(time_step, max_time_step);
    }
    time_step = std::min(time_step, remaining);
    if (!(time_step > 0.0)) {
      break;
    }

    // --- Saturation step: explicit upwind transport, implicit capillary ---
    saturation_matrix = 0.0;
    saturation_rhs = 0.0;
    for (const auto &cell : dof_handler_up.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      const dealii::types::global_dof_index own = saturation_dof.at(cell->id());
      const double old_saturation = saturation_relevant[own];
      const double mass = cell->measure();
      double cell_rhs = old_saturation * mass;

      for (const unsigned int face : cell->face_indices()) {
        fe_face_values.reinit(cell, face);
        fe_face_values[velocities].get_function_values(up_relevant, face_velocity_values);
        double neighbor_saturation = 0.0;
        if (cell->at_boundary(face)) {
          const auto found = boundaries.inflow_saturation.find(cell->face(face)->boundary_id());
          if (found != boundaries.inflow_saturation.end()) {
            neighbor_saturation = found->second;
          }
        } else {
          neighbor_saturation = saturation_relevant[saturation_dof.at(cell->neighbor(face)->id())];
        }
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const double normal_flux = face_velocity_values[q] * fe_face_values.normal_vector(q);
          const double upwind_saturation =
              normal_flux >= 0.0 ? old_saturation : neighbor_saturation;
          cell_rhs -= time_step * normal_flux * material_.fractional_flow(upwind_saturation) *
                      fe_face_values.JxW(q);
        }
      }

      saturation_rhs[own] += cell_rhs;
      saturation_matrix.add(own, own, mass);
    }

    if (material_.capillary_entry_pressure > 0.0) {
      // Implicit two-point flux of the capillary diffusion. Every rank
      // assembles the rows of its own cells; a shared face is therefore
      // visited twice, once per side, and each side writes only its own row
      // (the symmetric entries of the neighbour are written by the neighbour).
      for (const auto &cell : dof_handler_up.active_cell_iterators()) {
        if (!cell->is_locally_owned()) {
          continue;
        }
        const dealii::types::global_dof_index own = saturation_dof.at(cell->id());
        const double own_saturation = saturation_relevant[own];
        for (const unsigned int face : cell->face_indices()) {
          fe_face_values.reinit(cell, face);
          fe_face_values[velocities].get_function_values(up_relevant, face_velocity_values);
          const dealii::Tensor<1, dim> normal = fe_face_values.normal_vector(0);
          double face_measure = 0.0;
          for (unsigned int q = 0; q < n_face_q_points; ++q) {
            face_measure += fe_face_values.JxW(q);
          }
          if (cell->at_boundary(face)) {
            const double face_flux = face_velocity_values[0] * normal;
            if (face_flux >= 0.0) {
              continue;
            }
            const auto found = boundaries.inflow_saturation.find(cell->face(face)->boundary_id());
            const double boundary_saturation =
                found == boundaries.inflow_saturation.end() ? 0.0 : found->second;
            const double distance =
                std::abs((cell->face(face)->center() - cell->center()) * normal);
            if (!(distance > 0.0)) {
              continue;
            }
            const double diffusivity =
                0.5 * (capillary_diffusivity(material_, own_saturation) +
                       capillary_diffusivity(material_, boundary_saturation));
            const double conductance = time_step * diffusivity * face_measure / distance;
            saturation_matrix.add(own, own, conductance);
            saturation_rhs[own] += conductance * boundary_saturation;
          } else {
            const dealii::types::global_dof_index other =
                saturation_dof.at(cell->neighbor(face)->id());
            const double other_saturation = saturation_relevant[other];
            const double distance = (cell->center() - cell->neighbor(face)->center()) * normal;
            if (!(distance > 0.0)) {
              continue;
            }
            const double diffusivity =
                capillary_diffusivity(material_, 0.5 * (own_saturation + other_saturation));
            const double conductance = time_step * diffusivity * face_measure / distance;
            saturation_matrix.add(own, own, conductance);
            saturation_matrix.add(own, other, -conductance);
          }
        }
      }
    }

    saturation_matrix.compress(dealii::VectorOperation::add);
    saturation_rhs.compress(dealii::VectorOperation::add);

    throw_if_cancelled();
    {
      dealii::SolverControl solver_control(1, 0.0);
      dealii::PETScWrappers::SparseDirectMUMPS direct_solver(solver_control);
      direct_solver.set_symmetric_mode(false);
      direct_solver.solve(saturation_matrix, saturation_solution, saturation_rhs);
    }
    for (const auto index : owned_s) {
      const double value = saturation_solution[index];
      saturation_solution[index] = std::clamp(value, 0.0, 1.0);
    }
    saturation_solution.compress(dealii::VectorOperation::insert);
    saturation_relevant = saturation_solution;

    // --- Injected wetting volume over the inflow boundary ------------------
    for (const auto &cell : dof_handler_up.active_cell_iterators()) {
      if (!cell->is_locally_owned()) {
        continue;
      }
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->at_boundary(face)) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        fe_face_values[velocities].get_function_values(up_relevant, face_velocity_values);
        for (unsigned int q = 0; q < n_face_q_points; ++q) {
          const double flux = face_velocity_values[q] * fe_face_values.normal_vector(q);
          if (flux < 0.0) {
            injected_volume -= time_step * flux * fe_face_values.JxW(q);
          }
        }
      }
    }

    time += time_step;
    ++time_steps;
  }

  time_ = time;
  time_steps_ = time_steps;
  injected_volume_ = dealii::Utilities::MPI::sum(injected_volume, comm);

  // --- Final fields: norms, integral and per-cell saturation samples -------
  double velocity_square = 0.0;
  double pressure_square = 0.0;
  double saturation_square = 0.0;
  double saturation_integral = 0.0;
  std::vector<double> local_samples;
  local_samples.reserve(static_cast<std::size_t>(triangulation.n_locally_owned_active_cells()) *
                        (dim + 1));
  for (const auto &cell : dof_handler_up.active_cell_iterators()) {
    if (!cell->is_locally_owned()) {
      continue;
    }
    fe_values.reinit(cell);
    fe_values[velocities].get_function_values(up_relevant, velocity_values);
    fe_values[pressure].get_function_values(up_relevant, pressure_values);
    const double cell_saturation = saturation_relevant[saturation_dof.at(cell->id())];
    double cell_saturation_integral = 0.0;
    for (unsigned int q = 0; q < n_q_points; ++q) {
      velocity_square += velocity_values[q].norm_square() * fe_values.JxW(q);
      pressure_square += pressure_values[q] * pressure_values[q] * fe_values.JxW(q);
      saturation_square += cell_saturation * cell_saturation * fe_values.JxW(q);
      cell_saturation_integral += cell_saturation * fe_values.JxW(q);
    }
    saturation_integral += cell_saturation_integral;
    for (unsigned int d = 0; d < dim; ++d) {
      local_samples.push_back(cell->center()[d]);
    }
    local_samples.push_back(cell_saturation_integral / cell->measure());
  }
  velocity_l2_norm_ = std::sqrt(dealii::Utilities::MPI::sum(velocity_square, comm));
  pressure_l2_norm_ = std::sqrt(dealii::Utilities::MPI::sum(pressure_square, comm));
  saturation_l2_norm_ = std::sqrt(dealii::Utilities::MPI::sum(saturation_square, comm));
  saturation_integral_ = dealii::Utilities::MPI::sum(saturation_integral, comm);

  saturation_samples_.clear();
  for (const auto &samples : dealii::Utilities::MPI::all_gather(comm, local_samples)) {
    for (std::size_t offset = 0; offset + dim < samples.size(); offset += dim + 1) {
      CellSample sample;
      for (unsigned int d = 0; d < dim; ++d) {
        sample.center[d] = samples[offset + d];
      }
      sample.saturation = samples[offset + dim];
      saturation_samples_.push_back(sample);
    }
  }

  // --- Output: velocity (vector), pressure and saturation ------------------
  output_path_ = output_file.string();
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler_up);
  std::vector<std::string> solution_names(dim, "velocity");
  solution_names.emplace_back("pressure");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation> interpretation(
      dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
  interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);
  data_out.add_data_vector(dof_handler_up, up_relevant, solution_names, interpretation);
  data_out.add_data_vector(dof_handler_s, saturation_relevant,
                           std::vector<std::string>{"saturation"});
  data_out.build_patches(mapping);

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
}

template class ParallelTwoPhaseFlow<2>;
template class ParallelTwoPhaseFlow<3>;

} // namespace fem
