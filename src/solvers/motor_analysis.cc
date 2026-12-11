#include <fem/solvers/motor_analysis.h>

#include <fem/materials/material_card.h>

#include <deal.II/base/function_lib.h>
#include <deal.II/base/numbers.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_simplex_p.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/mapping_fe.h>
#include <deal.II/grid/cell_data.h>
#include <deal.II/grid/tria.h>
#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/full_matrix.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/solver_control.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/sparsity_pattern.h>
#include <deal.II/lac/vector.h>
#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/data_postprocessor.h>
#include <deal.II/numerics/vector_tools_boundary.h>
#include <deal.II/numerics/vector_tools_point_gradient.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem {
namespace {

/// Vacuum permeability mu_0 = 4 pi 1e-7 H/m.
constexpr double vacuum_permeability = 4.0e-7 * dealii::numbers::PI;

/// Material ids of the generated cross-section mesh.
constexpr dealii::types::material_id magnet_region = 0;
constexpr dealii::types::material_id air_gap_region = 1;
constexpr dealii::types::material_id stator_region = 2;

std::string trim(std::string text) {
  const auto not_space = [](const unsigned char character) {
    return std::isspace(character) == 0;
  };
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

/// Parameters of one motor cross-section, in the mesh unit system.
struct MotorParameters {
  double magnet_remanence = 0.0;   // T
  double magnet_radius = 0.0;      // length
  double air_gap_radius = 0.0;     // length, stator bore
  double outer_radius = 0.0;       // length
  double stator_current = 0.0;     // A
  unsigned int turns = 0;          // -
  double resistivity = 0.0;        // ohm length
  double rotor_angle = 0.0;        // rad
  double thermal_conductivity = 1.0;             // W/length/K
  double magnet_relative_permeability = 1.0;     // -
  double stator_relative_permeability = 1000.0;  // -
  double winding_thickness = 0.0;                // length
  double cooling_temperature = 300.0;            // K
  unsigned int degree = 1;
  unsigned int mesh_sectors = 96;
  unsigned int magnet_rings = 2;
  unsigned int gap_rings = 2;
  unsigned int stator_rings = 3;
  unsigned int probe_circles = 5;
  unsigned int torque_samples = 180;
  unsigned int max_iterations = 5000;
  double tolerance = 1e-9;
  std::string output;
};

/// Reads @p property from the material card stored under @p material, if any.
///
/// The card entries are `key=value` pairs separated by `;`, like in the other
/// deal.II backends. MaterialCard validates the property names and units and
/// returns the SI value, so `materials["magnet"] = "relative_permeability=1.05"`
/// and `materials["stator"] = "thermal_conductivity=2 W/m/K"` are understood.
std::optional<double> material_property(const Study &study, const std::string &material,
                                       const std::string &property) {
  const auto entry = study.materials.find(material);
  if (entry == study.materials.end()) {
    return std::nullopt;
  }
  MaterialCard card(material);
  std::istringstream stream(entry->second);
  std::string item;
  while (std::getline(stream, item, ';')) {
    item = trim(item);
    if (item.empty()) {
      continue;
    }
    const auto equals = item.find('=');
    if (equals == std::string::npos) {
      throw std::runtime_error("material '" + material + "' entry '" + item +
                               "' is not of the form key=value");
    }
    card.set(trim(item.substr(0, equals)), trim(item.substr(equals + 1)));
  }
  return card.get(property);
}

MotorParameters parse_parameters(const Study &study) {
  MotorParameters parameters;

  const auto required = [&study](const char *name) {
    const auto found = study.solver_parameters.find(name);
    if (found == study.solver_parameters.end()) {
      throw std::runtime_error(std::string("motor analysis needs solver parameter '") +
                               name + "'");
    }
    return parse_double(trim(found->second),
                        std::string("solver parameter '") + name + "'");
  };
  const auto optional = [&study](const char *name) -> std::optional<double> {
    const auto found = study.solver_parameters.find(name);
    if (found == study.solver_parameters.end()) {
      return std::nullopt;
    }
    return parse_double(trim(found->second),
                        std::string("solver parameter '") + name + "'");
  };
  const auto optional_integer = [&study](const char *name) -> std::optional<unsigned int> {
    const auto found = study.solver_parameters.find(name);
    if (found == study.solver_parameters.end()) {
      return std::nullopt;
    }
    return parse_positive_integer(trim(found->second),
                                  std::string("solver parameter '") + name + "'");
  };

  parameters.magnet_remanence = required("magnet_remanence");
  parameters.magnet_radius = required("magnet_radius");
  parameters.air_gap_radius = required("air_gap_radius");
  parameters.stator_current = required("stator_current");
  parameters.resistivity = required("resistivity");
  if (const auto turns = optional_integer("turns")) {
    parameters.turns = *turns;
  } else {
    throw std::runtime_error("motor analysis needs solver parameter 'turns'");
  }

  parameters.outer_radius = optional("outer_radius").value_or(1.5 * parameters.air_gap_radius);
  parameters.rotor_angle = optional("rotor_angle").value_or(0.0);
  parameters.cooling_temperature = optional("cooling_temperature").value_or(300.0);
  parameters.winding_thickness =
      optional("winding_thickness").value_or(0.02 * parameters.air_gap_radius);
  parameters.stator_relative_permeability =
      optional("stator_relative_permeability").value_or(1000.0);
  parameters.max_iterations =
      optional_integer("max_iterations").value_or(parameters.max_iterations);
  parameters.tolerance = optional("tolerance").value_or(parameters.tolerance);
  parameters.degree = optional_integer("degree").value_or(parameters.degree);
  parameters.mesh_sectors = optional_integer("mesh_sectors").value_or(parameters.mesh_sectors);
  parameters.magnet_rings = optional_integer("magnet_rings").value_or(parameters.magnet_rings);
  parameters.gap_rings = optional_integer("gap_rings").value_or(parameters.gap_rings);
  parameters.stator_rings = optional_integer("stator_rings").value_or(parameters.stator_rings);
  parameters.probe_circles = optional_integer("probe_circles").value_or(parameters.probe_circles);
  parameters.torque_samples =
      optional_integer("torque_samples").value_or(parameters.torque_samples);

  // Material properties: the solver parameters take precedence over the cards.
  if (const auto value = optional("thermal_conductivity")) {
    parameters.thermal_conductivity = *value;
  } else if (const auto value =
                 material_property(study, "stator", "thermal_conductivity")) {
    parameters.thermal_conductivity = *value;
  }
  if (const auto value = optional("magnet_relative_permeability")) {
    parameters.magnet_relative_permeability = *value;
  } else if (const auto value =
                 material_property(study, "magnet", "relative_permeability")) {
    parameters.magnet_relative_permeability = *value;
  }

  if (const auto found = study.solver_parameters.find("output");
      found != study.solver_parameters.end()) {
    parameters.output = trim(found->second);
    if (parameters.output.empty()) {
      throw std::runtime_error("solver parameter 'output' is empty");
    }
  }

  // Validation.
  if (!(parameters.magnet_remanence > 0.0)) {
    throw std::runtime_error("solver parameter 'magnet_remanence' must be positive, got " +
                             std::to_string(parameters.magnet_remanence));
  }
  if (!(parameters.magnet_radius > 0.0)) {
    throw std::runtime_error("solver parameter 'magnet_radius' must be positive, got " +
                             std::to_string(parameters.magnet_radius));
  }
  if (!(parameters.air_gap_radius > parameters.magnet_radius)) {
    throw std::runtime_error(
        "solver parameter 'air_gap_radius' must be larger than 'magnet_radius', got " +
        std::to_string(parameters.air_gap_radius) + " <= " +
        std::to_string(parameters.magnet_radius));
  }
  if (!(parameters.outer_radius > parameters.air_gap_radius)) {
    throw std::runtime_error(
        "solver parameter 'outer_radius' must be larger than 'air_gap_radius', got " +
        std::to_string(parameters.outer_radius) + " <= " +
        std::to_string(parameters.air_gap_radius));
  }
  if (!(parameters.resistivity >= 0.0)) {
    throw std::runtime_error("solver parameter 'resistivity' must be non-negative, got " +
                             std::to_string(parameters.resistivity));
  }
  if (!(parameters.winding_thickness > 0.0)) {
    throw std::runtime_error(
        "solver parameter 'winding_thickness' must be positive, got " +
        std::to_string(parameters.winding_thickness));
  }
  if (!(parameters.thermal_conductivity > 0.0)) {
    throw std::runtime_error(
        "the stator thermal conductivity must be positive, got " +
        std::to_string(parameters.thermal_conductivity));
  }
  if (!(parameters.magnet_relative_permeability > 0.0)) {
    throw std::runtime_error(
        "the magnet relative permeability must be positive, got " +
        std::to_string(parameters.magnet_relative_permeability));
  }
  if (!(parameters.stator_relative_permeability > 0.0)) {
    throw std::runtime_error(
        "solver parameter 'stator_relative_permeability' must be positive, got " +
        std::to_string(parameters.stator_relative_permeability));
  }
  if (!std::isfinite(parameters.cooling_temperature)) {
    throw std::runtime_error("solver parameter 'cooling_temperature' must be finite");
  }
  if (!(parameters.tolerance > 0.0 && parameters.tolerance < 1.0)) {
    throw std::runtime_error("solver parameter 'tolerance' must be in (0, 1), got " +
                             std::to_string(parameters.tolerance));
  }
  if (parameters.mesh_sectors < 8 || parameters.mesh_sectors % 4 != 0) {
    throw std::runtime_error(
        "solver parameter 'mesh_sectors' must be a multiple of 4 and at least 8, got " +
        std::to_string(parameters.mesh_sectors));
  }
  if (parameters.probe_circles < 1 || parameters.torque_samples < 8) {
    throw std::runtime_error(
        "solver parameters 'probe_circles' and 'torque_samples' are too small");
  }
  return parameters;
}

/// Builds the concentric triangle mesh of the cross-section.
///
/// Rings are placed exactly on `magnet_radius`, `air_gap_radius` and
/// `outer_radius`, so every region boundary is a mesh face. Cells carry the
/// material id of their region (magnet, air gap, stator) and the outer circle
/// is boundary id 0.
void build_motor_mesh(dealii::Triangulation<2> &triangulation,
                      const MotorParameters &parameters) {
  std::vector<double> radii{0.0};
  for (unsigned int i = 1; i <= parameters.magnet_rings; ++i) {
    radii.push_back(parameters.magnet_radius * i / parameters.magnet_rings);
  }
  for (unsigned int i = 1; i <= parameters.gap_rings; ++i) {
    radii.push_back(parameters.magnet_radius +
                    (parameters.air_gap_radius - parameters.magnet_radius) * i /
                        parameters.gap_rings);
  }
  for (unsigned int i = 1; i <= parameters.stator_rings; ++i) {
    radii.push_back(parameters.air_gap_radius +
                    (parameters.outer_radius - parameters.air_gap_radius) * i /
                        parameters.stator_rings);
  }

  const unsigned int n_theta = parameters.mesh_sectors;
  const double two_pi = 2.0 * dealii::numbers::PI;

  std::vector<dealii::Point<2>> vertices;
  vertices.emplace_back(0.0, 0.0);
  for (unsigned int ring = 1; ring < radii.size(); ++ring) {
    for (unsigned int j = 0; j < n_theta; ++j) {
      const double angle = two_pi * j / n_theta;
      vertices.emplace_back(radii[ring] * std::cos(angle), radii[ring] * std::sin(angle));
    }
  }
  const auto vertex = [n_theta](const unsigned int ring, const unsigned int j) {
    return 1 + (ring - 1) * n_theta + j % n_theta;
  };

  std::vector<dealii::CellData<2>> cells;
  for (unsigned int ring = 1; ring < radii.size(); ++ring) {
    const dealii::types::material_id region =
        ring <= parameters.magnet_rings
            ? magnet_region
            : (ring <= parameters.magnet_rings + parameters.gap_rings ? air_gap_region
                                                                      : stator_region);
    for (unsigned int j = 0; j < n_theta; ++j) {
      if (ring == 1) {
        dealii::CellData<2> cell(3);
        cell.vertices = {0, vertex(1, j), vertex(1, j + 1)};
        cell.material_id = region;
        cells.push_back(cell);
      } else {
        dealii::CellData<2> first(3);
        first.vertices = {vertex(ring - 1, j), vertex(ring, j), vertex(ring, j + 1)};
        first.material_id = region;
        cells.push_back(first);
        dealii::CellData<2> second(3);
        second.vertices = {vertex(ring - 1, j), vertex(ring, j + 1),
                           vertex(ring - 1, j + 1)};
        second.material_id = region;
        cells.push_back(second);
      }
    }
  }

  triangulation.create_triangulation(vertices, cells, dealii::SubCellData());
}

/// Surface current amplitude K_0 = N I / (2 Rs) of the stator winding.
///
/// The sinusoidal sheet K_z(theta) = K_0 cos(theta) carries the total current
/// N I across a pole axis: integral_{-pi/2}^{pi/2} K_0 cos(theta) Rs dtheta =
/// 2 K_0 Rs.
double current_sheet_amplitude(const MotorParameters &parameters) {
  return parameters.turns * parameters.stator_current / (2.0 * parameters.air_gap_radius);
}

/// Nodal magnitude of the magnetic flux density, |B| = |curl A|.
///
/// For the 2D out-of-plane potential `A = A_z e_z` this is exactly
/// `|grad A_z|`, evaluated by DataOut at the patch points of the written VTU.
template <int dim>
class MagneticFluxDensityMagnitude : public dealii::DataPostprocessorScalar<dim> {
public:
  MagneticFluxDensityMagnitude()
      : dealii::DataPostprocessorScalar<dim>("B_magnitude", dealii::update_gradients) {}

  void evaluate_scalar_field(
      const dealii::DataPostprocessorInputs::Scalar<dim> &input_data,
      std::vector<dealii::Vector<double>> &computed_quantities) const override {
    for (std::size_t q = 0; q < input_data.solution_gradients.size(); ++q) {
      computed_quantities[q](0) = input_data.solution_gradients[q].norm();
    }
  }
};

/// Maxwell torque density `r^2 B_r B_theta / mu_0` in the air gap, 0 elsewhere.
///
/// In the current-free air gap the stress torque `T(r) = (r^2/mu_0) integral
/// B_r B_theta dtheta` is independent of the circle radius, so the area
/// integral of this density over the gap equals torque times gap width.
template <int dim>
class MaxwellTorqueDensity : public dealii::DataPostprocessorScalar<dim> {
public:
  MaxwellTorqueDensity()
      : dealii::DataPostprocessorScalar<dim>(
            "torque_density", dealii::update_gradients | dealii::update_quadrature_points) {}

  void evaluate_scalar_field(
      const dealii::DataPostprocessorInputs::Scalar<dim> &input_data,
      std::vector<dealii::Vector<double>> &computed_quantities) const override {
    const auto cell = input_data.template get_cell<dim>();
    const bool in_air_gap = cell->material_id() == air_gap_region;
    for (std::size_t q = 0; q < input_data.solution_gradients.size(); ++q) {
      const dealii::Tensor<1, dim> &gradient = input_data.solution_gradients[q];
      const dealii::Point<dim> &point = input_data.evaluation_points[q];
      const double radius = point.norm();
      double density = 0.0;
      if (in_air_gap && radius > 0.0) {
        const double cosine = point[0] / radius;
        const double sine = point[1] / radius;
        // B = curl(A_z e_z) = (dA_z/dy, -dA_z/dx).
        const double b_r = gradient[1] * cosine - gradient[0] * sine;
        const double b_theta = -gradient[1] * sine - gradient[0] * cosine;
        density = radius * radius * b_r * b_theta / vacuum_permeability;
      }
      computed_quantities[q](0) = density;
    }
  }
};

/// Results of one 2D motor run.
struct MotorResults {
  unsigned int iterations = 0;
  unsigned int thermal_iterations = 0;
  std::vector<double> probe_radii;
  std::vector<double> torque_per_radius;
  double torque = 0.0;
  double copper_loss = 0.0;
  double max_temperature = 0.0;
  double cooling_temperature = 0.0;
  std::string output_path;
};

MotorResults run_motor_analysis_2d(const Study &study, const std::atomic<bool> &cancelled) {
  const MotorParameters parameters = parse_parameters(study);
  MotorResults results;
  results.cooling_temperature = parameters.cooling_temperature;

  dealii::Triangulation<2> triangulation;
  build_motor_mesh(triangulation, parameters);

  const dealii::FE_SimplexP<2> fe(parameters.degree);
  const dealii::QGaussSimplex<2> quadrature(parameters.degree + 1);
  const dealii::MappingFE<2> mapping(dealii::FE_SimplexP<2>(1));
  dealii::DoFHandler<2> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);

  const unsigned int dofs_per_cell = fe.n_dofs_per_cell();
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  dealii::FEValues<2> fe_values(mapping, fe, quadrature,
                                dealii::update_values | dealii::update_gradients |
                                    dealii::update_JxW_values);
  const unsigned int n_q_points = fe_values.n_quadrature_points;

  // --- Magnetostatics: -div((1/mu) grad A_z) = div((1/mu) B_rem) + surface
  // current. A_z = 0 on the outer boundary.
  dealii::AffineConstraints<double> constraints;
  dealii::VectorTools::interpolate_boundary_values(
      mapping, dof_handler, 0, dealii::Functions::ZeroFunction<2>(), constraints);
  constraints.close();

  dealii::DynamicSparsityPattern dsp(dof_handler.n_dofs());
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                         /*keep_constrained_dofs=*/false);
  dealii::SparsityPattern sparsity_pattern;
  sparsity_pattern.copy_from(dsp);
  dealii::SparseMatrix<double> system_matrix(sparsity_pattern);
  dealii::Vector<double> solution(dof_handler.n_dofs());
  dealii::Vector<double> system_rhs(dof_handler.n_dofs());

  const double remanence_x =
      parameters.magnet_remanence * std::cos(parameters.rotor_angle);
  const double remanence_y =
      parameters.magnet_remanence * std::sin(parameters.rotor_angle);

  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cancelled.load()) {
      throw std::runtime_error("motor analysis solve cancelled");
    }
    fe_values.reinit(cell);
    cell_matrix = 0.0;
    cell_rhs = 0.0;
    const dealii::types::material_id region = cell->material_id();
    const double relative_permeability =
        region == magnet_region
            ? parameters.magnet_relative_permeability
            : (region == stator_region ? parameters.stator_relative_permeability : 1.0);
    const double reluctivity = 1.0 / (relative_permeability * vacuum_permeability);
    for (unsigned int q = 0; q < n_q_points; ++q) {
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        if (region == magnet_region) {
          // Weak form of the permanent magnet: (1/mu) B_rem . curl(v) with
          // curl(v ẑ) = (∂v/∂y, -∂v/∂x).
          cell_rhs(i) += reluctivity *
                         (remanence_x * fe_values.shape_grad(i, q)[1] -
                          remanence_y * fe_values.shape_grad(i, q)[0]) *
                         fe_values.JxW(q);
        }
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

  // Stator current sheet on the bore: the jump condition
  // H_theta(stator) - H_theta(gap) = K_z contributes +integral K_z v ds to the
  // gap-side right-hand side.
  {
    const dealii::QGaussSimplex<1> face_quadrature(parameters.degree + 1);
    dealii::FEFaceValues<2> face_values(
        mapping, fe, face_quadrature,
        dealii::update_values | dealii::update_quadrature_points |
            dealii::update_JxW_values);
    const double radius_tolerance = 1e-9 * parameters.outer_radius;
    const double amplitude = current_sheet_amplitude(parameters);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      if (cell->material_id() != air_gap_region) {
        continue;
      }
      for (const unsigned int face_index : cell->face_indices()) {
        const auto face = cell->face(face_index);
        if (face->at_boundary()) {
          continue;
        }
        // A face in 2D is a line: both vertices must lie on the bore.
        bool at_bore = true;
        for (unsigned int v = 0; v < 2; ++v) {
          if (std::abs(face->vertex(v).norm() - parameters.air_gap_radius) >
              radius_tolerance) {
            at_bore = false;
          }
        }
        if (!at_bore) {
          continue;
        }
        face_values.reinit(cell, face_index);
        cell_rhs = 0.0;
        for (unsigned int q = 0; q < face_values.n_quadrature_points; ++q) {
          const dealii::Point<2> &point = face_values.quadrature_point(q);
          const double current =
              amplitude * std::cos(std::atan2(point[1], point[0]));
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            cell_rhs(i) +=
                current * face_values.shape_value(i, q) * face_values.JxW(q);
          }
        }
        cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(cell_rhs, local_dof_indices, system_rhs);
      }
    }
  }

  {
    const double rhs_norm = system_rhs.l2_norm();
    dealii::SolverControl solver_control(
        parameters.max_iterations,
        parameters.tolerance * (rhs_norm > 0.0 ? rhs_norm : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
    dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
    preconditioner.initialize(system_matrix, 1.2);
    solver.solve(system_matrix, solution, system_rhs, preconditioner);
    constraints.distribute(solution);
    results.iterations = solver_control.last_step();
  }

  // --- Torque from the Maxwell stress tensor on circles in the air gap.
  results.probe_radii.resize(parameters.probe_circles);
  for (unsigned int k = 0; k < parameters.probe_circles; ++k) {
    results.probe_radii[k] =
        parameters.magnet_radius +
        (parameters.air_gap_radius - parameters.magnet_radius) * (k + 0.5) /
            parameters.probe_circles;
  }
  {
    const double dtheta = 2.0 * dealii::numbers::PI / parameters.torque_samples;
    std::vector<dealii::Tensor<1, 2>> gradient;
    double torque_sum = 0.0;
    for (const double radius : results.probe_radii) {
      double integral = 0.0;
      for (unsigned int k = 0; k < parameters.torque_samples; ++k) {
        const double theta = (k + 0.5) * dtheta;
        const dealii::Point<2> point(radius * std::cos(theta), radius * std::sin(theta));
        dealii::VectorTools::point_gradient(mapping, dof_handler, solution, point,
                                            gradient);
        const dealii::Tensor<1, 2> &grad = gradient.front();
        const double b_r = grad[1] * std::cos(theta) - grad[0] * std::sin(theta);
        const double b_theta = -grad[1] * std::sin(theta) - grad[0] * std::cos(theta);
        integral += b_r * b_theta;
      }
      integral *= dtheta;
      results.torque_per_radius.push_back(radius * radius / vacuum_permeability *
                                          integral);
      torque_sum += results.torque_per_radius.back();
    }
    results.torque = torque_sum / static_cast<double>(results.probe_radii.size());
  }

  // --- Copper loss and stator heat conduction.
  results.copper_loss = parameters.resistivity * parameters.stator_current *
                        parameters.stator_current * parameters.turns *
                        parameters.turns / parameters.winding_thickness;
  const double stator_area = dealii::numbers::PI *
                             (parameters.outer_radius * parameters.outer_radius -
                              parameters.air_gap_radius * parameters.air_gap_radius);
  const double volumetric_source = results.copper_loss / stator_area;

  dealii::AffineConstraints<double> thermal_constraints;
  const dealii::Functions::ConstantFunction<2> cooling(parameters.cooling_temperature);
  dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, 0, cooling,
                                                   thermal_constraints);
  std::vector<bool> in_stator(dof_handler.n_dofs(), false);
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->material_id() != stator_region) {
      continue;
    }
    cell->get_dof_indices(local_dof_indices);
    for (const auto index : local_dof_indices) {
      in_stator[index] = true;
    }
  }
  for (dealii::types::global_dof_index index = 0; index < dof_handler.n_dofs(); ++index) {
    if (in_stator[index] || thermal_constraints.is_constrained(index)) {
      continue;
    }
    thermal_constraints.add_line(index);
    thermal_constraints.set_inhomogeneity(index, parameters.cooling_temperature);
  }
  thermal_constraints.close();

  dealii::DynamicSparsityPattern thermal_dsp(dof_handler.n_dofs());
  // keep_constrained_dofs: the DoFs outside the stator are constrained but no
  // cell of the thermal problem touches them, so their diagonal has to exist.
  dealii::DoFTools::make_sparsity_pattern(dof_handler, thermal_dsp, thermal_constraints,
                                         /*keep_constrained_dofs=*/true);
  dealii::SparsityPattern thermal_sparsity;
  thermal_sparsity.copy_from(thermal_dsp);
  dealii::SparseMatrix<double> thermal_matrix(thermal_sparsity);
  dealii::Vector<double> temperature(dof_handler.n_dofs());
  dealii::Vector<double> thermal_rhs(dof_handler.n_dofs());

  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->material_id() != stator_region) {
      continue;
    }
    if (cancelled.load()) {
      throw std::runtime_error("motor analysis solve cancelled");
    }
    fe_values.reinit(cell);
    cell_matrix = 0.0;
    cell_rhs = 0.0;
    for (unsigned int q = 0; q < n_q_points; ++q) {
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        cell_rhs(i) += volumetric_source * fe_values.shape_value(i, q) * fe_values.JxW(q);
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          cell_matrix(i, j) += parameters.thermal_conductivity *
                               (fe_values.shape_grad(i, q) * fe_values.shape_grad(j, q)) *
                               fe_values.JxW(q);
        }
      }
    }
    cell->get_dof_indices(local_dof_indices);
    thermal_constraints.distribute_local_to_global(cell_matrix, cell_rhs,
                                                   local_dof_indices, thermal_matrix,
                                                   thermal_rhs);
  }

  {
    // Constrained DoFs that no stator cell touches have an empty row: give
    // them a unit diagonal so the system stays invertible (the solution is
    // overwritten by the inhomogeneity after the solve).
    for (dealii::types::global_dof_index index = 0; index < dof_handler.n_dofs(); ++index) {
      if (thermal_matrix(index, index) == 0.0) {
        thermal_matrix.set(index, index, 1.0);
        thermal_rhs(index) = parameters.cooling_temperature;
      }
    }

    const double rhs_norm = thermal_rhs.l2_norm();
    dealii::SolverControl solver_control(
        parameters.max_iterations,
        parameters.tolerance * (rhs_norm > 0.0 ? rhs_norm : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
    dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
    preconditioner.initialize(thermal_matrix, 1.2);
    solver.solve(thermal_matrix, temperature, thermal_rhs, preconditioner);
    thermal_constraints.distribute(temperature);
    results.thermal_iterations = solver_control.last_step();
  }

  results.max_temperature = parameters.cooling_temperature;
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    if (cell->material_id() != stator_region) {
      continue;
    }
    cell->get_dof_indices(local_dof_indices);
    for (const auto index : local_dof_indices) {
      results.max_temperature = std::max(results.max_temperature, temperature[index]);
    }
  }

  // --- VTU output.
  if (!parameters.output.empty()) {
    MagneticFluxDensityMagnitude<2> b_magnitude;
    MaxwellTorqueDensity<2> torque_density;
    dealii::DataOut<2> data_out;
    data_out.attach_dof_handler(dof_handler);
    data_out.add_data_vector(solution, "A_z");
    data_out.add_data_vector(solution, b_magnitude);
    data_out.add_data_vector(solution, torque_density);
    data_out.add_data_vector(temperature, "temperature");
    data_out.build_patches(mapping, parameters.degree);

    dealii::DataOutBase::VtkFlags vtk_flags;
    vtk_flags.compression_level = dealii::DataOutBase::CompressionLevel::plain_text;
    data_out.set_flags(vtk_flags);

    const std::filesystem::path output_file(parameters.output);
    if (const std::filesystem::path parent = output_file.parent_path(); !parent.empty()) {
      std::filesystem::create_directories(parent);
    }
    std::ofstream output{output_file};
    if (!output) {
      throw std::runtime_error("cannot open output file '" + parameters.output + "'");
    }
    data_out.write_vtu(output);
    if (!output) {
      throw std::runtime_error("failed to write output file '" + parameters.output + "'");
    }
    results.output_path = parameters.output;
  }

  return results;
}

} // namespace

template <int dim> const BackendInfo &MotorAnalysis<dim>::info() const {
  static const BackendInfo backend_info = [] {
    BackendInfo info;
    info.id = "dealii-motor-analysis";
    info.name = "deal.II Motor Analysis";
    info.engine = "dealii";
    info.execution = ExecutionModel::serial;
    info.supported_modules = {ModuleId::multiphysics, ModuleId::electromagnetics,
                              ModuleId::thermal};
    return info;
  }();
  return backend_info;
}

template <int dim> void MotorAnalysis<dim>::prepare(const Study &study) {
  if (!info().supports(study.module)) {
    throw std::invalid_argument("backend '" + info().id + "' does not support module '" +
                                to_string(study.module) + "'");
  }
  for (const auto &[name, value] : study.solver_parameters) {
    if (name.empty() || value.empty()) {
      throw std::invalid_argument("invalid study: solver parameter '" + name +
                                  "' has an empty name or value");
    }
  }
  study_ = study;
  prepared_ = true;
  status_ = "prepared";
}

template <int dim> void MotorAnalysis<dim>::run() {
  if (!prepared_) {
    throw std::runtime_error("MotorAnalysis::run() called before prepare()");
  }
  cancelled_ = false;
  status_ = "running";
  iterations_ = 0;
  thermal_iterations_ = 0;
  probe_radii_.clear();
  torque_per_radius_.clear();
  torque_ = 0.0;
  copper_loss_ = 0.0;
  max_temperature_ = 0.0;
  cooling_temperature_ = 0.0;
  output_path_.clear();
  try {
    solve();
    status_ = "solved";
  } catch (...) {
    status_ = "failed";
    throw;
  }
}

template <int dim> void MotorAnalysis<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string MotorAnalysis<dim>::status() const { return status_; }

template <int dim> void MotorAnalysis<dim>::solve() {
  if constexpr (dim != 2) {
    throw std::runtime_error(
        "motor analysis: only the 2D cross-section is implemented; the 3D machine "
        "model (end windings, skew, 3D flux paths) is the next step");
  } else {
    const MotorResults results = run_motor_analysis_2d(study_, cancelled_);
    iterations_ = results.iterations;
    thermal_iterations_ = results.thermal_iterations;
    probe_radii_ = results.probe_radii;
    torque_per_radius_ = results.torque_per_radius;
    torque_ = results.torque;
    copper_loss_ = results.copper_loss;
    max_temperature_ = results.max_temperature;
    cooling_temperature_ = results.cooling_temperature;
    output_path_ = results.output_path;
  }
}

template class MotorAnalysis<2>;
template class MotorAnalysis<3>;

} // namespace fem
