#include <fem/solvers/stokes.h>

#include <fem/io/mesh_reader.h>
#include <fem/materials/material_card.h>

#include <deal.II/base/function.h>
#include <deal.II/base/function_lib.h>
#include <deal.II/base/point.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/component_mask.h>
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
#include <deal.II/lac/sparse_direct.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/data_postprocessor.h>
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <cctype>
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

constexpr const char *domain_material = "domain";
constexpr unsigned int default_degree = 2;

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

/// Dynamic viscosity in Pa s.
///
/// The value is parsed by MaterialCard so the backend shares the unit
/// vocabulary of the material system: an explicit unit is converted to SI and
/// a bare number means the SI value, like a JSON number in
/// MaterialCard::from_json().
double parse_viscosity_value(const std::string &text, const std::string &what) {
  try {
    const Quantity quantity = parse_quantity(text);
    std::string with_unit = text;
    if (quantity.unit.empty()) {
      with_unit += std::string(" ") + si_unit(QuantityKind::viscosity);
    }

    MaterialCard card(domain_material);
    card.set("dynamic_viscosity", with_unit);
    return *card.get("dynamic_viscosity");
  } catch (const std::exception &error) {
    throw std::runtime_error(what + ": " + error.what());
  }
}

/// Dynamic viscosity of the fluid, required in `materials["domain"]`.
double parse_viscosity(const Study &study) {
  const auto entry = study.materials.find(domain_material);
  if (entry == study.materials.end()) {
    throw std::runtime_error("stokes needs a 'domain' material with a dynamic viscosity, e.g. "
                             "dynamic_viscosity=0.001 Pa s");
  }

  std::optional<double> viscosity;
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
    if (key == "dynamic_viscosity" || key == "mu") {
      viscosity = parse_viscosity_value(value, "material 'domain' " + key);
    } else {
      throw std::runtime_error("material '" + std::string(domain_material) +
                               "' has unknown property '" + key +
                               "' (supported: dynamic_viscosity, mu)");
    }
  }

  if (!viscosity) {
    throw std::runtime_error(
        "material 'domain' needs a dynamic viscosity, e.g. dynamic_viscosity=0.001 Pa s");
  }
  if (!(*viscosity > 0.0)) {
    throw std::runtime_error("material 'domain' needs a positive dynamic viscosity, got " +
                             std::to_string(*viscosity));
  }
  return *viscosity;
}

/// Volume force f of the momentum equation, one entry per component.
template <int dim> dealii::Tensor<1, dim> parse_body_force(const Study &study) {
  dealii::Tensor<1, dim> force;
  const auto found = study.solver_parameters.find("body_force");
  if (found == study.solver_parameters.end()) {
    return force;
  }

  std::string text = found->second;
  std::replace(text.begin(), text.end(), ';', ',');
  std::istringstream stream(text);
  std::string item;
  unsigned int component = 0;
  while (std::getline(stream, item, ',')) {
    item = trim(item);
    if (item.empty()) {
      throw std::runtime_error("solver parameter 'body_force' has an empty component");
    }
    if (component == dim) {
      throw std::runtime_error("solver parameter 'body_force' has more than " +
                               std::to_string(dim) + " components");
    }
    force[component++] = parse_double(item, "solver parameter 'body_force'");
  }
  return force;
}

/// Boundary conditions resolved from names to mesh boundary ids.
struct BoundaryConditions {
  /// Parabolic inflow peak velocity per boundary.
  std::map<dealii::types::boundary_id, double> inflow_peaks;
  /// Dirichlet pressure per boundary.
  std::map<dealii::types::boundary_id, double> pressure;
  /// Boundaries marked `outlet`, summed into the net outflow.
  std::set<dealii::types::boundary_id> outlets;
};

BoundaryConditions parse_boundary_conditions(const Study &study, const MeshMeta &meta) {
  std::map<std::string, dealii::types::boundary_id> id_by_name;
  for (const auto &[id, name] : meta.boundary_names) {
    id_by_name.emplace(name, static_cast<dealii::types::boundary_id>(id));
  }

  BoundaryConditions conditions;
  std::set<dealii::types::boundary_id> seen;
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
    if (!seen.insert(id).second) {
      throw std::runtime_error("boundary '" + name + "' has more than one condition");
    }

    const std::string spec = trim(value);
    if (spec == "wall" || spec == "no_slip" || spec == "fixed") {
      // The default for boundaries without a condition is no-slip too, so
      // there is nothing to record.
    } else if (spec == "outlet") {
      conditions.pressure[id] = 0.0;
      conditions.outlets.insert(id);
    } else if (spec.starts_with("pressure=")) {
      conditions.pressure[id] =
          parse_double(trim(spec.substr(std::string_view("pressure=").size())),
                       "boundary '" + name + "' pressure");
    } else if (spec == "inlet") {
      conditions.inflow_peaks[id] = 1.0;
    } else if (spec.starts_with("inlet=")) {
      const double peak = parse_double(trim(spec.substr(std::string_view("inlet=").size())),
                                       "boundary '" + name + "' inlet peak velocity");
      if (!(peak > 0.0)) {
        throw std::runtime_error("boundary '" + name +
                                 "' inlet peak velocity must be positive, got " +
                                 std::to_string(peak));
      }
      conditions.inflow_peaks[id] = peak;
    } else {
      throw std::runtime_error("boundary '" + name + "' has unsupported condition '" + value +
                               "' (expected 'wall', 'inlet[=<peak>]', 'outlet' or "
                               "'pressure=<value>')");
    }
  }
  return conditions;
}

/// Axis-aligned extent of one boundary of the mesh.
template <int dim> struct BoundaryBox {
  dealii::Point<dim> lower;
  dealii::Point<dim> upper;
};

/// Bounding box of the whole mesh, from the vertices of the active cells.
template <int dim>
BoundaryBox<dim> mesh_bounding_box(const dealii::Triangulation<dim> &triangulation) {
  BoundaryBox<dim> box;
  for (unsigned int d = 0; d < dim; ++d) {
    box.lower[d] = std::numeric_limits<double>::max();
    box.upper[d] = std::numeric_limits<double>::lowest();
  }
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
      const dealii::Point<dim> &vertex = cell->vertex(v);
      for (unsigned int d = 0; d < dim; ++d) {
        box.lower[d] = std::min(box.lower[d], vertex[d]);
        box.upper[d] = std::max(box.upper[d], vertex[d]);
      }
    }
  }
  return box;
}

template <int dim>
BoundaryBox<dim> boundary_box(const dealii::Triangulation<dim> &triangulation,
                              const dealii::types::boundary_id id) {
  BoundaryBox<dim> box;
  for (unsigned int d = 0; d < dim; ++d) {
    box.lower[d] = std::numeric_limits<double>::max();
    box.upper[d] = std::numeric_limits<double>::lowest();
  }
  bool found = false;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (const unsigned int face : cell->face_indices()) {
      if (!cell->face(face)->at_boundary() || cell->face(face)->boundary_id() != id) {
        continue;
      }
      for (unsigned int v = 0; v < cell->face(face)->n_vertices(); ++v) {
        const dealii::Point<dim> &vertex = cell->face(face)->vertex(v);
        for (unsigned int d = 0; d < dim; ++d) {
          box.lower[d] = std::min(box.lower[d], vertex[d]);
          box.upper[d] = std::max(box.upper[d], vertex[d]);
        }
      }
      found = true;
    }
  }
  if (!found) {
    throw std::runtime_error("boundary id " + std::to_string(static_cast<unsigned int>(id)) +
                             " has no faces in the mesh");
  }
  return box;
}

/// Parabolic inflow on one boundary: the velocity component normal to the
/// boundary follows `peak * prod 4 s (1 - s)` over the transverse directions,
/// `s` the normalized coordinate within the boundary extent. The profile is
/// zero on the edges of the boundary, like a fully developed channel flow.
template <int dim> class ParabolicInflow : public dealii::Function<dim> {
public:
  ParabolicInflow(const dealii::Point<dim> &lower, const dealii::Point<dim> &upper,
                  const unsigned int direction, const double sign, const double peak)
      : dealii::Function<dim>(dim + 1), lower_(lower), upper_(upper), direction_(direction),
        sign_(sign), peak_(peak) {}

  double value(const dealii::Point<dim> &point, const unsigned int component) const override {
    if (component != direction_) {
      return 0.0;
    }
    double profile = peak_;
    for (unsigned int d = 0; d < dim; ++d) {
      if (d == direction_) {
        continue;
      }
      const double extent = upper_[d] - lower_[d];
      if (!(extent > 0.0)) {
        continue;
      }
      const double s = (point[d] - lower_[d]) / extent;
      profile *= 4.0 * s * (1.0 - s);
    }
    return sign_ * profile;
  }

private:
  dealii::Point<dim> lower_;
  dealii::Point<dim> upper_;
  unsigned int direction_;
  double sign_;
  double peak_;
};

/// Velocity magnitude at the output points, for the VTU file.
template <int dim> class VelocityMagnitude : public dealii::DataPostprocessorScalar<dim> {
public:
  VelocityMagnitude()
      : dealii::DataPostprocessorScalar<dim>("velocity_magnitude", dealii::update_values) {}

  void
  evaluate_vector_field(const dealii::DataPostprocessorInputs::Vector<dim> &inputs,
                        std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (unsigned int q = 0; q < inputs.solution_values.size(); ++q) {
      double square = 0.0;
      for (unsigned int d = 0; d < dim; ++d) {
        square += inputs.solution_values[q][d] * inputs.solution_values[q][d];
      }
      computed_quantities[q][0] = std::sqrt(square);
    }
  }
};

} // namespace

template <int dim> const BackendInfo &Stokes<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-stokes";
    info.name = "deal.II Stokes";
    info.engine = "dealii";
    info.execution = ExecutionModel::mpi;
    info.supported_modules = {ModuleId::cfd};
    return info;
  }();
  return backend_info;
}

template <int dim> void Stokes<dim>::prepare(const Study &study) {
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

template <int dim> void Stokes<dim>::run() {
  if (study_.mesh_path.empty()) {
    throw std::runtime_error("Stokes::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  solution_.clear();
  n_dofs_ = 0;
  viscosity_ = 0.0;
  velocity_l2_norm_ = 0.0;
  pressure_l2_norm_ = 0.0;
  divergence_l2_norm_ = 0.0;
  outflow_ = 0.0;
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void Stokes<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string Stokes<dim>::status() const { return status_; }

template <int dim> void Stokes<dim>::solve() {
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

  const double viscosity = parse_viscosity(study_);
  const BoundaryConditions boundary = parse_boundary_conditions(study_, meta);
  const dealii::Tensor<1, dim> body_force = parse_body_force<dim>(study_);

  unsigned int degree = default_degree;
  if (const auto found = study_.solver_parameters.find("degree");
      found != study_.solver_parameters.end()) {
    degree = parse_positive_integer(found->second, "solver parameter 'degree'");
  }
  if (degree < 2) {
    throw std::runtime_error("solver parameter 'degree' must be at least 2: Taylor-Hood uses a "
                             "velocity degree of 2 or more with a pressure degree one less");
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

  std::unique_ptr<dealii::FiniteElement<dim>> velocity_fe;
  std::unique_ptr<dealii::FiniteElement<dim>> pressure_fe;
  std::unique_ptr<dealii::Quadrature<dim>> quadrature;
  std::unique_ptr<dealii::Quadrature<dim - 1>> face_quadrature;
  std::unique_ptr<dealii::Mapping<dim>> mapping;
  if (simplex) {
    velocity_fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree);
    pressure_fe = std::make_unique<dealii::FE_SimplexP<dim>>(degree - 1);
    quadrature = std::make_unique<dealii::QGaussSimplex<dim>>(degree + 1);
    face_quadrature = std::make_unique<dealii::QGaussSimplex<dim - 1>>(degree + 1);
    mapping = std::make_unique<dealii::MappingFE<dim>>(dealii::FE_SimplexP<dim>(1));
  } else {
    velocity_fe = std::make_unique<dealii::FE_Q<dim>>(degree);
    pressure_fe = std::make_unique<dealii::FE_Q<dim>>(degree - 1);
    quadrature = std::make_unique<dealii::QGauss<dim>>(degree + 1);
    face_quadrature = std::make_unique<dealii::QGauss<dim - 1>>(degree + 1);
    mapping = std::make_unique<dealii::MappingQ<dim>>(1);
  }
  const dealii::FESystem<dim> fe(*velocity_fe, dim, *pressure_fe, 1);

  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);
  const unsigned int dofs_per_cell = fe.n_dofs_per_cell();

  // Boundary conditions: velocity (no-slip walls, parabolic inlets) and
  // pressure (outlets and prescribed pressures). Unlisted boundaries are
  // no-slip walls.
  dealii::AffineConstraints<double> constraints;
  std::vector<bool> velocity_components(fe.n_components(), false);
  for (unsigned int d = 0; d < dim; ++d) {
    velocity_components[d] = true;
  }
  std::vector<bool> pressure_components(fe.n_components(), false);
  pressure_components[dim] = true;
  const dealii::ComponentMask velocity_mask(velocity_components);
  const dealii::ComponentMask pressure_mask(pressure_components);

  const dealii::Functions::ZeroFunction<dim> zero_velocity(dim + 1);
  const BoundaryBox<dim> domain = mesh_bounding_box(triangulation);
  dealii::Point<dim> domain_center;
  for (unsigned int d = 0; d < dim; ++d) {
    domain_center[d] = 0.5 * (domain.lower[d] + domain.upper[d]);
  }

  bool has_velocity_condition = false;
  for (const auto &entry : meta.boundary_names) {
    const auto boundary_id = static_cast<dealii::types::boundary_id>(entry.first);
    if (boundary.pressure.count(boundary_id) != 0) {
      const dealii::Functions::ConstantFunction<dim> prescribed(boundary.pressure.at(boundary_id),
                                                                dim + 1);
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, boundary_id,
                                                       prescribed, constraints, pressure_mask);
      continue;
    }
    has_velocity_condition = true;
    const auto inflow = boundary.inflow_peaks.find(boundary_id);
    if (inflow == boundary.inflow_peaks.end()) {
      dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, boundary_id,
                                                       zero_velocity, constraints, velocity_mask);
      continue;
    }

    // The inflow is parabolic across the boundary and points into the domain.
    const BoundaryBox<dim> box = boundary_box(triangulation, boundary_id);
    unsigned int direction = 0;
    for (unsigned int d = 1; d < dim; ++d) {
      if (box.upper[d] - box.lower[d] < box.upper[direction] - box.lower[direction]) {
        direction = d;
      }
    }
    const double sign =
        domain_center[direction] >= 0.5 * (box.lower[direction] + box.upper[direction]) ? 1.0
                                                                                        : -1.0;
    const ParabolicInflow<dim> inflow_profile(box.lower, box.upper, direction, sign,
                                              inflow->second);
    dealii::VectorTools::interpolate_boundary_values(*mapping, dof_handler, boundary_id,
                                                     inflow_profile, constraints, velocity_mask);
  }
  if (!has_velocity_condition) {
    throw std::runtime_error(
        "stokes needs at least one velocity boundary condition (a wall or an inlet)");
  }

  // Without a pressure boundary condition the pressure is defined up to a
  // constant: pin one pressure degree of freedom.
  if (boundary.pressure.empty()) {
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
    dealii::types::global_dof_index pin = dealii::numbers::invalid_dof_index;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      cell->get_dof_indices(local_dof_indices);
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        if (fe.system_to_component_index(i).first == dim) {
          pin = local_dof_indices[i];
          break;
        }
      }
      if (pin != dealii::numbers::invalid_dof_index) {
        break;
      }
    }
    if (pin == dealii::numbers::invalid_dof_index) {
      throw std::runtime_error("stokes: the mesh has no pressure degrees of freedom");
    }
    constraints.add_line(pin);
  }
  constraints.close();

  dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                          /*keep_constrained_dofs=*/false);
  dealii::SparsityPattern sparsity_pattern;
  sparsity_pattern.copy_from(dsp);
  dealii::SparseMatrix<double> system_matrix(sparsity_pattern);
  dealii::Vector<double> system_rhs(dof_handler.n_dofs());

  dealii::FEValues<dim> fe_values(*mapping, fe, *quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_JxW_values);
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);

  const dealii::FEValuesExtractors::Vector velocity(0);
  const dealii::FEValuesExtractors::Scalar pressure(dim);

  std::vector<dealii::Tensor<2, dim>> grad_phi_u(dofs_per_cell);
  std::vector<double> div_phi_u(dofs_per_cell);
  std::vector<dealii::Tensor<1, dim>> phi_u(dofs_per_cell);
  std::vector<double> phi_p(dofs_per_cell);

  // Saddle point system [A -B^T; -B 0]:
  //   mu (grad v, grad u) - (div v, p) - (q, div u) = (v, f).
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled_.load()) {
      throw std::runtime_error("stokes solve cancelled");
    }
    fe_values.reinit(cell);
    cell_matrix = 0.0;
    cell_rhs = 0.0;
    for (unsigned int q = 0; q < n_q_points; ++q) {
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        grad_phi_u[i] = fe_values[velocity].gradient(i, q);
        div_phi_u[i] = fe_values[velocity].divergence(i, q);
        phi_u[i] = fe_values[velocity].value(i, q);
        phi_p[i] = fe_values[pressure].value(i, q);
      }
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          cell_matrix(i, j) += (viscosity * scalar_product(grad_phi_u[i], grad_phi_u[j]) -
                                div_phi_u[i] * phi_p[j] - phi_p[i] * div_phi_u[j]) *
                               fe_values.JxW(q);
        }
        cell_rhs(i) += (phi_u[i] * body_force) * fe_values.JxW(q);
      }
    }
    cell->get_dof_indices(local_dof_indices);
    constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices, system_matrix,
                                           system_rhs);
  }

#ifdef DEAL_II_WITH_UMFPACK
  dealii::SparseDirectUMFPACK direct_solver;
  direct_solver.initialize(system_matrix);
  dealii::Vector<double> solution(system_rhs);
  direct_solver.vmult(solution, system_rhs);
#else
  throw std::runtime_error(
      "stokes: this deal.II build has no UMFPACK; the direct saddle point solve is unavailable");
#endif
  constraints.distribute(solution);

  // Post-processing: norms of the velocity, the pressure and the discrete
  // divergence, and the net outflow over the outlets.
  std::vector<dealii::Tensor<1, dim>> velocity_values(n_q_points);
  std::vector<double> pressure_values(n_q_points);
  std::vector<double> divergence_values(n_q_points);
  double velocity_square = 0.0;
  double pressure_square = 0.0;
  double divergence_square = 0.0;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    fe_values.reinit(cell);
    fe_values[velocity].get_function_values(solution, velocity_values);
    fe_values[pressure].get_function_values(solution, pressure_values);
    fe_values[velocity].get_function_divergences(solution, divergence_values);
    for (unsigned int q = 0; q < n_q_points; ++q) {
      velocity_square += velocity_values[q].norm_square() * fe_values.JxW(q);
      pressure_square += pressure_values[q] * pressure_values[q] * fe_values.JxW(q);
      divergence_square += divergence_values[q] * divergence_values[q] * fe_values.JxW(q);
    }
  }

  double outflow = 0.0;
  if (!boundary.outlets.empty()) {
    dealii::FEFaceValues<dim> fe_face_values(*mapping, fe, *face_quadrature,
                                             dealii::update_values | dealii::update_normal_vectors |
                                                 dealii::update_JxW_values);
    const unsigned int face_n_q_points = fe_face_values.n_quadrature_points;
    std::vector<dealii::Tensor<1, dim>> face_velocity_values(face_n_q_points);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (const unsigned int face : cell->face_indices()) {
        if (!cell->face(face)->at_boundary() ||
            boundary.outlets.count(cell->face(face)->boundary_id()) == 0) {
          continue;
        }
        fe_face_values.reinit(cell, face);
        fe_face_values[velocity].get_function_values(solution, face_velocity_values);
        for (unsigned int q = 0; q < face_n_q_points; ++q) {
          outflow +=
              (face_velocity_values[q] * fe_face_values.normal_vector(q)) * fe_face_values.JxW(q);
        }
      }
    }
  }

  viscosity_ = viscosity;
  n_dofs_ = dof_handler.n_dofs();
  velocity_l2_norm_ = std::sqrt(velocity_square);
  pressure_l2_norm_ = std::sqrt(pressure_square);
  divergence_l2_norm_ = std::sqrt(divergence_square);
  outflow_ = outflow;
  solution_.resize(solution.size());
  for (dealii::types::global_dof_index i = 0; i < solution.size(); ++i) {
    solution_[i] = solution[i];
  }
  output_path_ = output_file.string();

  // Output: velocity (vector), pressure and velocity magnitude. Plain text
  // keeps the VTU readable and diffable by the verification harness.
  // DataOut keeps an observer pointer to the postprocessor, so it must be
  // declared before data_out and outlive it.
  const VelocityMagnitude<dim> velocity_magnitude;
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  std::vector<std::string> solution_names(dim, "velocity");
  solution_names.emplace_back("pressure");
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation> interpretation(
      dim, dealii::DataComponentInterpretation::component_is_part_of_vector);
  interpretation.push_back(dealii::DataComponentInterpretation::component_is_scalar);
  data_out.add_data_vector(solution, solution_names, dealii::DataOut<dim>::type_dof_data,
                           interpretation);
  data_out.add_data_vector(solution, velocity_magnitude);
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

template class Stokes<2>;
template class Stokes<3>;

} // namespace fem
