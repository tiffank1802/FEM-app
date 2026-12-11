#include <fem/optimization/shape_optimization.h>

#include <deal.II/base/function_lib.h>
#include <deal.II/base/point.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/symmetric_tensor.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>
#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_system.h>
#include <deal.II/fe/fe_values.h>
#include <deal.II/fe/fe_values_extractors.h>
#include <deal.II/fe/mapping_q.h>
#include <deal.II/grid/grid_generator.h>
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
#include <deal.II/numerics/vector_tools_boundary.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fem {
namespace {

// Boundary ids assigned by GridGenerator::plate_with_a_hole(colorize=true):
// 0 left, 1 right, 2 bottom, 3 top, 4 hole.
constexpr dealii::types::boundary_id clamped_boundary = 0;
constexpr dealii::types::boundary_id loaded_boundary = 1;
constexpr dealii::types::boundary_id hole_boundary = 4;

void validate(const ShapeOptimizationParameters &parameters) {
  const auto require = [](const bool condition, const std::string &message) {
    if (!condition) {
      throw std::invalid_argument("shape optimization: " + message);
    }
  };

  require(std::isfinite(parameters.young_modulus) && parameters.young_modulus > 0.0,
          "young_modulus must be positive and finite");
  require(std::isfinite(parameters.poisson_ratio) && parameters.poisson_ratio > -1.0 &&
              parameters.poisson_ratio < 0.5,
          "poisson_ratio must be in (-1, 0.5)");
  require(std::isfinite(parameters.length) && parameters.length > 0.0 &&
              std::isfinite(parameters.height) && parameters.height > 0.0,
          "length and height must be positive and finite");
  require(std::isfinite(parameters.hole_radius) && parameters.hole_radius > 0.0,
          "hole_radius must be positive and finite");
  // The polar transition circle has radius 1.5 * hole_radius and must stay
  // inside the plate so that all pads are positive.
  const double transition_radius = 1.5 * parameters.hole_radius;
  require(0.5 * parameters.length > transition_radius &&
              0.5 * parameters.height > transition_radius,
          "hole_radius is too large for the plate (need length and height > 3 * "
          "hole_radius)");
  require(parameters.mesh_refinements <= 6, "mesh_refinements must be at most 6");
  require(std::isfinite(parameters.traction) && parameters.traction != 0.0,
          "traction must be non-zero and finite");
  require(std::isfinite(parameters.max_design_change) && parameters.max_design_change > 0.0 &&
              parameters.max_design_change < 1.0,
          "max_design_change must be in (0, 1)");
  require(parameters.iterations >= 1, "iterations must be at least 1");
  require(std::isfinite(parameters.initial_step) && parameters.initial_step > 0.0,
          "initial_step must be positive and finite");
  require(std::isfinite(parameters.max_step) && parameters.max_step >= parameters.initial_step,
          "max_step must be at least initial_step");
  require(parameters.max_backtracks >= 1, "max_backtracks must be at least 1");
  require(std::isfinite(parameters.tolerance) && parameters.tolerance >= 0.0,
          "tolerance must be non-negative and finite");
  require(std::isfinite(parameters.fd_step) && parameters.fd_step > 0.0 &&
              parameters.fd_step < 1e-1,
          "fd_step must be in (0, 0.1)");
  require(parameters.volume_corrections >= 1, "volume_corrections must be at least 1");
  require(std::isfinite(parameters.solver_tolerance) && parameters.solver_tolerance > 0.0 &&
              parameters.solver_tolerance < 1.0,
          "solver_tolerance must be in (0, 1)");
  require(parameters.solver_max_iterations >= 1, "solver_max_iterations must be at least 1");
  require(!parameters.output.empty(), "output must not be empty");
}

double dot(const std::vector<double> &a, const std::vector<double> &b) {
  double result = 0.0;
  for (unsigned int i = 0; i < a.size(); ++i) {
    result += a[i] * b[i];
  }
  return result;
}

double norm(const std::vector<double> &a) { return std::sqrt(dot(a, a)); }

/// Mesh quantities used by the line search and the volume constraint.
struct MeshQuality {
  /// Solid area in mm^2.
  double area = 0.0;
  /// Smallest corner determinant of the cell mapping; positive means that no
  /// cell is inverted.
  double min_jacobian = std::numeric_limits<double>::max();
};

ShapeOptimizationResult run_impl(const ShapeOptimizationParameters &parameters) {
  validate(parameters);

  // Structured plate with a centred circular hole. The polar region around
  // the hole has radius 1.5 * hole_radius; the pads complete the plate.
  dealii::Triangulation<2> triangulation;
  const double transition_radius = 1.5 * parameters.hole_radius;
  dealii::GridGenerator::plate_with_a_hole(
      triangulation, parameters.hole_radius, transition_radius,
      /*pad_bottom=*/0.5 * parameters.height - transition_radius,
      /*pad_top=*/0.5 * parameters.height - transition_radius,
      /*pad_left=*/0.5 * parameters.length - transition_radius,
      /*pad_right=*/0.5 * parameters.length - transition_radius,
      /*center=*/dealii::Point<2>(), /*polar_manifold_id=*/0, /*tfi_manifold_id=*/1,
      /*L=*/1.0, /*n_slices=*/2, /*colorize=*/true);
  triangulation.refine_global(parameters.mesh_refinements);
  // The hole is moved by hand: no manifold may snap the vertices back.
  for (const auto &cell : triangulation.active_cell_iterators()) {
    cell->set_all_manifold_ids(dealii::numbers::flat_manifold_id);
  }

  // Reference configuration: positions of every vertex, and the hole
  // vertices with their polar angle.
  std::vector<dealii::Point<2>> reference_vertices(triangulation.n_vertices());
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
      reference_vertices[cell->vertex_index(v)] = cell->vertex(v);
    }
  }
  std::set<unsigned int> boundary_vertices;
  std::map<unsigned int, double> hole_angle;
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (unsigned int f = 0; f < cell->face_indices().size(); ++f) {
      const auto face = cell->face(f);
      if (!face->at_boundary()) {
        continue;
      }
      for (unsigned int v = 0; v < face->n_vertices(); ++v) {
        const unsigned int vertex = face->vertex_index(v);
        boundary_vertices.insert(vertex);
        if (face->boundary_id() == hole_boundary) {
          const dealii::Point<2> position = reference_vertices[vertex];
          hole_angle.emplace(vertex, std::atan2(position[1], position[0]));
        }
      }
    }
  }
  if (hole_angle.empty()) {
    throw std::runtime_error("shape optimization: the mesh has no hole boundary");
  }

  const unsigned int n_design = 1 + 2 * parameters.design_modes;
  const auto mode = [](const unsigned int k, const double theta) {
    if (k == 0) {
      return 1.0;
    }
    const unsigned int order = (k + 1) / 2;
    return (k % 2 == 1) ? std::cos(order * theta) : std::sin(order * theta);
  };
  const auto radial_offset = [&](const std::vector<double> &design, const double theta) {
    double sum = 0.0;
    for (unsigned int k = 0; k < n_design; ++k) {
      sum += design[k] * mode(k, theta);
    }
    return parameters.hole_radius * sum;
  };
  // Smallest radial factor 1 + sum_k design[k] phi_k over the hole vertices;
  // it has to stay positive for the hole boundary not to self-intersect.
  const auto radial_factor = [&](const std::vector<double> &design) {
    double minimum = std::numeric_limits<double>::max();
    for (const auto &[vertex, theta] : hole_angle) {
      double sum = 0.0;
      for (unsigned int k = 0; k < n_design; ++k) {
        sum += design[k] * mode(k, theta);
      }
      minimum = std::min(minimum, 1.0 + sum);
    }
    return minimum;
  };

  // Displacement and mesh-motion space: both are Q1 vector fields, so one
  // DoFHandler serves the elasticity and the Laplace solves.
  const dealii::FE_Q<2> fe_q(1);
  const dealii::FESystem<2> fe(fe_q, 2);
  dealii::DoFHandler<2> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);
  const unsigned int n_dofs = dof_handler.n_dofs();
  const unsigned int dofs_per_cell = fe.n_dofs_per_cell();
  const dealii::MappingQ<2> mapping(1);
  const dealii::QGauss<2> quadrature(2);
  const dealii::FEValuesExtractors::Vector displacements(0);

  // Unconstrained sparsity: the elasticity (clamped left edge) and the mesh
  // motion (fixed outer boundary, prescribed hole) constrain different dofs.
  dealii::DynamicSparsityPattern dsp(n_dofs);
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp);
  dealii::SparsityPattern sparsity;
  sparsity.copy_from(dsp);

  // Elasticity: clamped left edge and a uniform tension along +x on the
  // right edge, assembled once because the loaded edge does not move.
  dealii::AffineConstraints<double> displacement_constraints;
  dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, clamped_boundary,
                                                   dealii::Functions::ZeroFunction<2>(2),
                                                   displacement_constraints);
  displacement_constraints.close();

  dealii::Vector<double> rhs(n_dofs);
  {
    dealii::FEFaceValues<2> face_values(mapping, fe, dealii::QGauss<1>(2),
                                        dealii::update_values | dealii::update_JxW_values);
    dealii::Vector<double> cell_rhs(dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
    dealii::Tensor<1, 2> traction;
    traction[0] = parameters.traction;
    traction[1] = 0.0;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (unsigned int f = 0; f < cell->face_indices().size(); ++f) {
        const auto face = cell->face(f);
        if (!face->at_boundary() || face->boundary_id() != loaded_boundary) {
          continue;
        }
        face_values.reinit(cell, f);
        cell_rhs = 0.0;
        for (unsigned int q = 0; q < face_values.n_quadrature_points; ++q) {
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            cell_rhs(i) += (face_values[displacements].value(i, q) * traction) * face_values.JxW(q);
          }
        }
        cell->get_dof_indices(local_dof_indices);
        displacement_constraints.distribute_local_to_global(cell_rhs, local_dof_indices, rhs);
      }
    }
  }

  const double lambda = parameters.young_modulus * parameters.poisson_ratio /
                        ((1.0 + parameters.poisson_ratio) * (1.0 - 2.0 * parameters.poisson_ratio));
  const double mu = parameters.young_modulus / (2.0 * (1.0 + parameters.poisson_ratio));

  // Mesh motion: the last motion field, kept for the VTU output.
  dealii::Vector<double> design_update(n_dofs);

  const auto reset_vertices = [&]() {
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
        cell->vertex(v) = reference_vertices[cell->vertex_index(v)];
      }
    }
  };

  // Moves the mesh for a design: harmonic extension of the hole radial
  // offset, with every other boundary vertex fixed.
  const auto deform = [&](const std::vector<double> &design) {
    reset_vertices();

    dealii::AffineConstraints<double> constraints;
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
        const unsigned int vertex = cell->vertex_index(v);
        if (boundary_vertices.count(vertex) == 0) {
          continue;
        }
        const auto hole = hole_angle.find(vertex);
        if (hole == hole_angle.end()) {
          for (unsigned int component = 0; component < 2; ++component) {
            const auto dof = cell->vertex_dof_index(v, component);
            if (!constraints.is_constrained(dof)) {
              constraints.add_line(dof);
            }
          }
        } else {
          const double theta = hole->second;
          const double offset = radial_offset(design, theta);
          const double direction[2] = {std::cos(theta), std::sin(theta)};
          for (unsigned int component = 0; component < 2; ++component) {
            const auto dof = cell->vertex_dof_index(v, component);
            if (!constraints.is_constrained(dof)) {
              constraints.add_line(dof);
            }
            constraints.set_inhomogeneity(dof, offset * direction[component]);
          }
        }
      }
    }
    constraints.close();

    dealii::SparseMatrix<double> motion_matrix(sparsity);
    dealii::Vector<double> motion_rhs(n_dofs);
    dealii::Vector<double> motion(n_dofs);
    {
      dealii::FEValues<2> fe_values(mapping, fe, quadrature,
                                    dealii::update_gradients | dealii::update_JxW_values);
      dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
      dealii::Vector<double> cell_rhs(dofs_per_cell);
      std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
      std::vector<dealii::Tensor<2, 2>> grad_phi(dofs_per_cell);
      for (const auto &cell : dof_handler.active_cell_iterators()) {
        fe_values.reinit(cell);
        cell_matrix = 0.0;
        cell_rhs = 0.0;
        for (unsigned int q = 0; q < fe_values.n_quadrature_points; ++q) {
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            grad_phi[i] = fe_values[displacements].gradient(i, q);
          }
          for (unsigned int i = 0; i < dofs_per_cell; ++i) {
            for (unsigned int j = 0; j < dofs_per_cell; ++j) {
              cell_matrix(i, j) += scalar_product(grad_phi[i], grad_phi[j]) * fe_values.JxW(q);
            }
          }
        }
        cell->get_dof_indices(local_dof_indices);
        constraints.distribute_local_to_global(cell_matrix, cell_rhs, local_dof_indices,
                                               motion_matrix, motion_rhs);
      }
    }

    // The semi-analytical sensitivities differentiate through the mesh
    // motion, so it is solved more tightly than the forward problem.
    dealii::SolverControl control(parameters.solver_max_iterations,
                                  std::min(parameters.solver_tolerance, 1e-12) *
                                      (motion_rhs.l2_norm() > 0.0 ? motion_rhs.l2_norm() : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(control);
    dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
    preconditioner.initialize(motion_matrix, 1.2);
    solver.solve(motion_matrix, motion, motion_rhs, preconditioner);
    constraints.distribute(motion);

    for (const auto &cell : dof_handler.active_cell_iterators()) {
      for (unsigned int v = 0; v < cell->n_vertices(); ++v) {
        dealii::Tensor<1, 2> offset;
        for (unsigned int component = 0; component < 2; ++component) {
          offset[component] = motion[cell->vertex_dof_index(v, component)];
        }
        cell->vertex(v) = reference_vertices[cell->vertex_index(v)] + offset;
      }
    }
    design_update = motion;
  };

  // Solid area and smallest mapping determinant of the current mesh. The
  // determinant of the bilinear quad mapping is bilinear itself, so its
  // minimum over a cell is attained at a reference-cell vertex; a positive
  // corner determinant therefore means that no cell is inverted.
  const std::vector<dealii::Point<2>> corner_points = {
      dealii::Point<2>(0.0, 0.0), dealii::Point<2>(1.0, 0.0), dealii::Point<2>(0.0, 1.0),
      dealii::Point<2>(1.0, 1.0)};
  const dealii::Quadrature<2> corner_quadrature(corner_points);
  const auto measure = [&]() {
    MeshQuality quality;
    dealii::FEValues<2> fe_values(mapping, fe, quadrature, dealii::update_JxW_values);
    dealii::FEValues<2> corner_values(mapping, fe, corner_quadrature, dealii::update_jacobians);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      for (unsigned int q = 0; q < fe_values.n_quadrature_points; ++q) {
        quality.area += fe_values.JxW(q);
      }
      corner_values.reinit(cell);
      for (unsigned int q = 0; q < corner_values.n_quadrature_points; ++q) {
        quality.min_jacobian =
            std::min(quality.min_jacobian, corner_values.jacobian(q).determinant());
      }
    }
    return quality;
  };

  const auto assemble_stiffness = [&](dealii::SparseMatrix<double> &stiffness) {
    stiffness = 0.0;
    dealii::FEValues<2> fe_values(mapping, fe, quadrature,
                                  dealii::update_gradients | dealii::update_JxW_values);
    dealii::FullMatrix<double> cell_matrix(dofs_per_cell, dofs_per_cell);
    std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
    std::vector<dealii::SymmetricTensor<2, 2>> symgrad_phi(dofs_per_cell);
    for (const auto &cell : dof_handler.active_cell_iterators()) {
      fe_values.reinit(cell);
      cell_matrix = 0.0;
      for (unsigned int q = 0; q < fe_values.n_quadrature_points; ++q) {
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
      displacement_constraints.distribute_local_to_global(cell_matrix, local_dof_indices,
                                                          stiffness);
    }
  };

  const auto solve = [&](const dealii::SparseMatrix<double> &stiffness,
                         dealii::Vector<double> &solution) {
    solution = 0.0;
    const double rhs_norm = rhs.l2_norm();
    dealii::SolverControl control(parameters.solver_max_iterations,
                                  parameters.solver_tolerance * (rhs_norm > 0.0 ? rhs_norm : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(control);
    dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
    preconditioner.initialize(stiffness, 1.2);
    solver.solve(stiffness, solution, rhs, preconditioner);
    displacement_constraints.distribute(solution);
  };

  const auto compliance = [&](const dealii::SparseMatrix<double> &stiffness,
                              const dealii::Vector<double> &solution) {
    dealii::Vector<double> work(n_dofs);
    stiffness.vmult(work, solution);
    return solution * work;
  };

  struct Evaluation {
    double compliance = 0.0;
    MeshQuality quality;
  };

  const auto evaluate = [&](const std::vector<double> &design,
                            dealii::SparseMatrix<double> &stiffness,
                            dealii::Vector<double> &solution) {
    deform(design);
    const MeshQuality quality = measure();
    assemble_stiffness(stiffness);
    solve(stiffness, solution);
    return Evaluation{compliance(stiffness, solution), quality};
  };

  // Semi-analytical sensitivities at @p design: the adjoint of the
  // compliance is the displacement itself, so
  //   dc/dp_k = -u^T dK/dp_k u
  // with dK/dp_k a central difference of the assembled stiffness; the volume
  // gradient is the central difference of the mesh area.
  const auto sensitivities = [&](const std::vector<double> &design,
                                 const dealii::Vector<double> &solution,
                                 std::vector<double> &compliance_gradient,
                                 std::vector<double> &volume_gradient) {
    compliance_gradient.assign(n_design, 0.0);
    volume_gradient.assign(n_design, 0.0);
    dealii::SparseMatrix<double> plus(sparsity);
    dealii::SparseMatrix<double> minus(sparsity);
    dealii::Vector<double> work(n_dofs);
    for (unsigned int k = 0; k < n_design; ++k) {
      std::vector<double> perturbed = design;
      perturbed[k] += parameters.fd_step;
      deform(perturbed);
      const MeshQuality plus_quality = measure();
      assemble_stiffness(plus);
      perturbed[k] = design[k] - parameters.fd_step;
      deform(perturbed);
      const MeshQuality minus_quality = measure();
      assemble_stiffness(minus);

      plus.vmult(work, solution);
      const double energy_plus = solution * work;
      minus.vmult(work, solution);
      const double energy_minus = solution * work;
      compliance_gradient[k] = -(energy_plus - energy_minus) / (2.0 * parameters.fd_step);
      volume_gradient[k] = (plus_quality.area - minus_quality.area) / (2.0 * parameters.fd_step);
    }
    deform(design);
  };

  std::vector<double> design(n_design, 0.0);
  std::vector<double> compliance_history;
  std::vector<double> volume_history;
  std::vector<double> jacobian_history;
  std::vector<std::vector<double>> design_history;

  dealii::SparseMatrix<double> stiffness(sparsity);
  dealii::Vector<double> solution(n_dofs);
  Evaluation evaluation = evaluate(design, stiffness, solution);
  if (!(evaluation.quality.min_jacobian > 0.0)) {
    throw std::runtime_error("shape optimization: the initial mesh has an inverted cell");
  }
  const double target_area = evaluation.quality.area;
  compliance_history.push_back(evaluation.compliance);
  volume_history.push_back(evaluation.quality.area);
  jacobian_history.push_back(evaluation.quality.min_jacobian);
  design_history.push_back(design);

  const double bound = parameters.max_design_change;
  double step = parameters.initial_step;
  for (unsigned int iteration = 0; iteration < parameters.iterations; ++iteration) {
    std::vector<double> compliance_gradient;
    std::vector<double> volume_gradient;
    sensitivities(design, solution, compliance_gradient, volume_gradient);

    const double volume_norm_square = dot(volume_gradient, volume_gradient);
    if (!(volume_norm_square > 0.0)) {
      break;
    }
    // Projected gradient: remove the volume-constraint component so the
    // line search only has to restore the target area.
    std::vector<double> direction(n_design);
    const double projection = dot(compliance_gradient, volume_gradient) / volume_norm_square;
    for (unsigned int k = 0; k < n_design; ++k) {
      direction[k] = -compliance_gradient[k] + projection * volume_gradient[k];
    }
    const double direction_norm = norm(direction);
    if (!(direction_norm > 0.0) || !std::isfinite(direction_norm)) {
      break;
    }
    for (double &component : direction) {
      component /= direction_norm;
    }

    bool accepted = false;
    bool converged = false;
    for (unsigned int backtrack = 0; backtrack < parameters.max_backtracks; ++backtrack) {
      std::vector<double> trial(n_design);
      for (unsigned int k = 0; k < n_design; ++k) {
        trial[k] = std::clamp(design[k] + step * direction[k], -bound, bound);
      }
      // Keep the hole radius above 20% of its initial value so the design
      // boundary cannot self-intersect.
      if (!(radial_factor(trial) > 0.2)) {
        step *= 0.5;
        continue;
      }

      // Newton corrections of the volume constraint along the volume
      // gradient.
      bool valid = true;
      for (unsigned int correction = 0; correction < parameters.volume_corrections; ++correction) {
        deform(trial);
        const MeshQuality quality = measure();
        if (!(quality.min_jacobian > 0.0)) {
          valid = false;
          break;
        }
        const double delta = (target_area - quality.area) / volume_norm_square;
        for (unsigned int k = 0; k < n_design; ++k) {
          trial[k] = std::clamp(trial[k] + delta * volume_gradient[k], -bound, bound);
        }
      }
      if (!valid) {
        step *= 0.5;
        continue;
      }

      const Evaluation trial_evaluation = evaluate(trial, stiffness, solution);
      if (trial_evaluation.quality.min_jacobian > 0.0 &&
          trial_evaluation.compliance < evaluation.compliance * (1.0 - 1e-8)) {
        const double previous = evaluation.compliance;
        design = trial;
        evaluation = trial_evaluation;
        compliance_history.push_back(evaluation.compliance);
        volume_history.push_back(evaluation.quality.area);
        jacobian_history.push_back(evaluation.quality.min_jacobian);
        design_history.push_back(design);
        step = std::min(2.0 * step, parameters.max_step);
        accepted = true;
        converged = (previous - evaluation.compliance) <= parameters.tolerance * previous;
        break;
      }
      step *= 0.5;
      // Give up on this direction once the step is negligible.
      if (step < 1e-8) {
        break;
      }
    }
    if (!accepted || converged) {
      break;
    }
  }

  // Final evaluation of the accepted design: the failed line search may have
  // left the mesh at a rejected trial.
  deform(design);
  const MeshQuality final_quality = measure();
  if (!(final_quality.min_jacobian > 0.0)) {
    throw std::runtime_error("shape optimization: the final mesh has an inverted cell");
  }
  assemble_stiffness(stiffness);
  solve(stiffness, solution);

  // Output: displacement and design update (mesh motion) as nodal vector
  // fields on the deformed mesh.
  dealii::DataOut<2> data_out;
  data_out.attach_dof_handler(dof_handler);
  const std::vector<std::string> displacement_names(2, "displacement");
  const std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      vector_interpretation(2, dealii::DataComponentInterpretation::component_is_part_of_vector);
  data_out.add_data_vector(solution, displacement_names, dealii::DataOut<2>::type_dof_data,
                           vector_interpretation);
  data_out.add_data_vector(design_update,
                           std::vector<std::string>{"design_update", "design_update"},
                           dealii::DataOut<2>::type_dof_data, vector_interpretation);
  data_out.build_patches(mapping, 1);

  if (const std::filesystem::path parent = std::filesystem::path(parameters.output).parent_path();
      !parent.empty()) {
    std::filesystem::create_directories(parent);
  }
  std::ofstream output{std::filesystem::path(parameters.output)};
  if (!output) {
    throw std::runtime_error("cannot open output file '" + parameters.output + "'");
  }
  data_out.write_vtu(output);
  if (!output) {
    throw std::runtime_error("failed to write output file '" + parameters.output + "'");
  }

  ShapeOptimizationResult result;
  result.compliance_history = std::move(compliance_history);
  result.volume_history = std::move(volume_history);
  result.min_jacobian_history = std::move(jacobian_history);
  result.design_history = std::move(design_history);
  result.design = std::move(design);
  return result;
}

} // namespace

ShapeOptimizationResult run_shape_optimization(const ShapeOptimizationParameters &parameters) {
  return run_impl(parameters);
}

} // namespace fem
