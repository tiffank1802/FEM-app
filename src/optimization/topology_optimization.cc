#include <fem/optimization/topology_optimization.h>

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
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fem {
namespace {

constexpr dealii::types::boundary_id clamped_boundary = 0;
constexpr dealii::types::boundary_id loaded_boundary = 1;

template <int dim> void validate(const TopologyOptimizationParameters &parameters) {
  const auto require = [](const bool condition, const std::string &message) {
    if (!condition) {
      throw std::invalid_argument("topology optimization: " + message);
    }
  };

  require(std::isfinite(parameters.young_modulus) && parameters.young_modulus > 0.0,
          "young_modulus must be positive and finite");
  require(std::isfinite(parameters.poisson_ratio) && parameters.poisson_ratio > -1.0 &&
              parameters.poisson_ratio < 0.5,
          "poisson_ratio must be in (-1, 0.5)");
  require(std::isfinite(parameters.volume_fraction) && parameters.volume_fraction > 0.0 &&
              parameters.volume_fraction < 1.0,
          "volume_fraction must be in (0, 1)");
  require(std::isfinite(parameters.penalty) && parameters.penalty >= 1.0,
          "penalty must be at least 1");
  require(std::isfinite(parameters.filter_radius) && parameters.filter_radius > 0.0,
          "filter_radius must be positive");
  require(parameters.iterations >= 1, "iterations must be at least 1");
  require(!parameters.output.empty(), "output must not be empty");
  require(parameters.cells_x >= 1 && parameters.cells_y >= 1,
          "cells_x and cells_y must be at least 1");
  require(std::isfinite(parameters.length) && parameters.length > 0.0 &&
              std::isfinite(parameters.height) && parameters.height > 0.0,
          "length and height must be positive and finite");
  require(std::isfinite(parameters.traction) && parameters.traction != 0.0,
          "traction must be non-zero and finite");
  require(parameters.degree >= 1, "degree must be at least 1");
  require(std::isfinite(parameters.solver_tolerance) && parameters.solver_tolerance > 0.0 &&
              parameters.solver_tolerance < 1.0,
          "solver_tolerance must be in (0, 1)");
  require(parameters.solver_max_iterations >= 1, "solver_max_iterations must be at least 1");
  require(std::isfinite(parameters.move_limit) && parameters.move_limit > 0.0 &&
              parameters.move_limit <= 1.0,
          "move_limit must be in (0, 1]");
  require(std::isfinite(parameters.density_min) && parameters.density_min > 0.0 &&
              parameters.density_min < parameters.volume_fraction,
          "density_min must be in (0, volume_fraction)");

  if constexpr (dim == 3) {
    require(parameters.cells_z >= 1, "cells_z must be at least 1");
    require(std::isfinite(parameters.depth) && parameters.depth > 0.0,
            "depth must be positive and finite");
  }
}

template <int dim>
std::vector<unsigned int> cell_counts(const TopologyOptimizationParameters &parameters) {
  std::vector<unsigned int> counts(dim);
  counts[0] = parameters.cells_x;
  counts[1] = parameters.cells_y;
  if constexpr (dim == 3) {
    counts[2] = parameters.cells_z;
  }
  return counts;
}

template <int dim>
dealii::Point<dim> upper_corner(const TopologyOptimizationParameters &parameters) {
  dealii::Point<dim> corner;
  corner[0] = parameters.length;
  corner[1] = parameters.height;
  if constexpr (dim == 3) {
    corner[2] = parameters.depth;
  }
  return corner;
}

// Shared 2D/3D driver: everything from the mesh to the VTU is dimension
// generic, so the 2D and 3D entry points only differ in `dim`.
template <int dim>
TopologyOptimizationResult run_impl(const TopologyOptimizationParameters &parameters) {
  validate<dim>(parameters);

  // Structured cantilever: clamped left face (boundary 0), loaded right face
  // (boundary 1), free remaining faces (boundary 2).
  dealii::Triangulation<dim> triangulation;
  dealii::GridGenerator::subdivided_hyper_rectangle(triangulation, cell_counts<dim>(parameters),
                                                    dealii::Point<dim>(),
                                                    upper_corner<dim>(parameters));
  for (const auto &cell : triangulation.active_cell_iterators()) {
    for (const unsigned int face_index : cell->face_indices()) {
      auto face = cell->face(face_index);
      if (!face->at_boundary()) {
        continue;
      }
      const double x = face->center()[0];
      if (x <= 1e-12 * parameters.length) {
        face->set_boundary_id(clamped_boundary);
      } else if (x >= (1.0 - 1e-12) * parameters.length) {
        face->set_boundary_id(loaded_boundary);
      } else {
        face->set_boundary_id(2);
      }
    }
  }

  const dealii::FE_Q<dim> fe_q(parameters.degree);
  const dealii::FESystem<dim> fe(fe_q, dim);
  dealii::DoFHandler<dim> dof_handler(triangulation);
  dof_handler.distribute_dofs(fe);
  const unsigned int n_dofs = dof_handler.n_dofs();
  const unsigned int dofs_per_cell = fe.n_dofs_per_cell();

  const dealii::MappingQ<dim> mapping(1);
  dealii::AffineConstraints<double> constraints;
  dealii::VectorTools::interpolate_boundary_values(mapping, dof_handler, clamped_boundary,
                                                   dealii::Functions::ZeroFunction<dim>(dim),
                                                   constraints);
  constraints.close();

  dealii::DynamicSparsityPattern dsp(n_dofs);
  dealii::DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints,
                                          /*keep_constrained_dofs=*/false);
  dealii::SparsityPattern sparsity;
  sparsity.copy_from(dsp);

  const dealii::QGauss<dim> quadrature(parameters.degree + 1);
  dealii::FEValues<dim> fe_values(mapping, fe, quadrature,
                                  dealii::update_values | dealii::update_gradients |
                                      dealii::update_JxW_values);
  const unsigned int n_q_points = fe_values.n_quadrature_points;
  const dealii::FEValuesExtractors::Vector displacements(0);

  // Unit-Young's-modulus elasticity tensor: SIMP scales each element stiffness
  // by E(rho), so the element matrices are assembled once.
  const double lambda_unit = parameters.poisson_ratio / ((1.0 + parameters.poisson_ratio) *
                                                         (1.0 - 2.0 * parameters.poisson_ratio));
  const double mu_unit = 1.0 / (2.0 * (1.0 + parameters.poisson_ratio));

  struct ElementData {
    std::vector<dealii::types::global_dof_index> dofs;
    dealii::FullMatrix<double> stiffness;
  };
  const unsigned int n_cells = triangulation.n_active_cells();
  std::vector<ElementData> elements(n_cells);
  std::vector<dealii::Point<dim>> centers(n_cells);
  std::vector<dealii::SymmetricTensor<2, dim>> symgrad_phi(dofs_per_cell);

  for (const auto &cell : dof_handler.active_cell_iterators()) {
    fe_values.reinit(cell);
    ElementData &element = elements[cell->active_cell_index()];
    element.stiffness.reinit(dofs_per_cell, dofs_per_cell);
    for (unsigned int q = 0; q < n_q_points; ++q) {
      for (unsigned int k = 0; k < dofs_per_cell; ++k) {
        symgrad_phi[k] = fe_values[displacements].symmetric_gradient(k, q);
      }
      for (unsigned int i = 0; i < dofs_per_cell; ++i) {
        for (unsigned int j = 0; j < dofs_per_cell; ++j) {
          element.stiffness(i, j) +=
              (lambda_unit * dealii::trace(symgrad_phi[i]) * dealii::trace(symgrad_phi[j]) +
               2.0 * mu_unit * (symgrad_phi[i] * symgrad_phi[j])) *
              fe_values.JxW(q);
        }
      }
    }
    element.dofs.resize(dofs_per_cell);
    cell->get_dof_indices(element.dofs);
    centers[cell->active_cell_index()] = cell->center();
  }

  // Right-hand side: uniform downward traction on the right edge, assembled
  // once. Unlike the linear elasticity backend this is a transverse load, not
  // a pressure along the outward normal.
  dealii::Vector<double> rhs(n_dofs);
  dealii::FEFaceValues<dim> face_values(mapping, fe, dealii::QGauss<dim - 1>(parameters.degree + 1),
                                        dealii::update_values | dealii::update_JxW_values);
  dealii::Vector<double> cell_rhs(dofs_per_cell);
  std::vector<dealii::types::global_dof_index> local_dof_indices(dofs_per_cell);
  dealii::Tensor<1, dim> traction;
  traction[0] = 0.0;
  traction[1] = -parameters.traction;
  if constexpr (dim == 3) {
    traction[2] = 0.0;
  }
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    for (const unsigned int face_index : cell->face_indices()) {
      const auto face = cell->face(face_index);
      if (!face->at_boundary() || face->boundary_id() != loaded_boundary) {
        continue;
      }
      face_values.reinit(cell, face_index);
      cell_rhs = 0.0;
      for (unsigned int q = 0; q < face_values.n_quadrature_points; ++q) {
        for (unsigned int i = 0; i < dofs_per_cell; ++i) {
          cell_rhs(i) += (face_values[displacements].value(i, q) * traction) * face_values.JxW(q);
        }
      }
      cell->get_dof_indices(local_dof_indices);
      constraints.distribute_local_to_global(cell_rhs, local_dof_indices, rhs);
    }
  }
  const double rhs_norm = rhs.l2_norm();

  // Linear-cone density filter over the element centroids. The element size is
  // sqrt(area) in 2D and cbrt(volume) in 3D.
  double domain_measure = parameters.length * parameters.height;
  if constexpr (dim == 3) {
    domain_measure *= parameters.depth;
  }
  double element_size = 0.0;
  if constexpr (dim == 2) {
    element_size = std::sqrt(domain_measure / n_cells);
  } else {
    element_size = std::cbrt(domain_measure / n_cells);
  }
  const double filter_radius = parameters.filter_radius * element_size;
  std::vector<std::vector<std::pair<unsigned int, double>>> neighbours(n_cells);
  std::vector<double> weight_sum(n_cells, 0.0);
  for (unsigned int i = 0; i < n_cells; ++i) {
    for (unsigned int j = 0; j < n_cells; ++j) {
      const double distance = centers[i].distance(centers[j]);
      if (distance < filter_radius) {
        const double weight = filter_radius - distance;
        neighbours[i].emplace_back(j, weight);
        weight_sum[i] += weight;
      }
    }
  }

  const auto filter = [&](const std::vector<double> &values) {
    std::vector<double> filtered(values.size(), 0.0);
    for (unsigned int i = 0; i < values.size(); ++i) {
      for (const auto &[j, weight] : neighbours[i]) {
        filtered[i] += weight * values[j];
      }
      filtered[i] /= weight_sum[i];
    }
    return filtered;
  };

  // Chain rule through the filter for a functional F = sum_j gradient[j] * rho_j:
  // dF/drho_i = sum_j gradient[j] * w_ij / weight_sum_j (w is symmetric).
  const auto chain_rule = [&](const std::vector<double> &gradient) {
    std::vector<double> result(gradient.size(), 0.0);
    for (unsigned int j = 0; j < gradient.size(); ++j) {
      for (const auto &[i, weight] : neighbours[j]) {
        result[i] += gradient[j] * weight / weight_sum[j];
      }
    }
    return result;
  };

  std::vector<double> density(n_cells, parameters.volume_fraction);
  std::vector<double> physical_density = filter(density);
  dealii::Vector<double> solution(n_dofs);
  std::vector<double> compliance_history;
  std::vector<double> volume_history;

  const double stiffness_floor = 1e-9 * parameters.young_modulus;
  const double stiffness_span = parameters.young_modulus - stiffness_floor;

  // Assembles K(rho), solves K u = f and records the compliance and volume
  // fraction of the current design. Returns the element strain energies
  // u_e^T k_e u_e used by the adjoint sensitivity.
  const auto evaluate = [&]() {
    dealii::SparseMatrix<double> stiffness_matrix(sparsity);
    std::vector<double> element_modulus(n_cells);
    for (unsigned int e = 0; e < n_cells; ++e) {
      element_modulus[e] =
          stiffness_floor + std::pow(physical_density[e], parameters.penalty) * stiffness_span;
      dealii::FullMatrix<double> cell_matrix = elements[e].stiffness;
      cell_matrix *= element_modulus[e];
      constraints.distribute_local_to_global(cell_matrix, elements[e].dofs, stiffness_matrix);
    }

    solution = 0.0;
    dealii::SolverControl solver_control(parameters.solver_max_iterations,
                                         parameters.solver_tolerance *
                                             (rhs_norm > 0.0 ? rhs_norm : 1.0));
    dealii::SolverCG<dealii::Vector<double>> solver(solver_control);
    dealii::PreconditionSSOR<dealii::SparseMatrix<double>> preconditioner;
    preconditioner.initialize(stiffness_matrix, 1.2);
    solver.solve(stiffness_matrix, solution, rhs, preconditioner);
    constraints.distribute(solution);

    std::vector<double> strain_energy(n_cells, 0.0);
    dealii::Vector<double> local_solution(dofs_per_cell);
    dealii::Vector<double> local_force(dofs_per_cell);
    double compliance = 0.0;
    for (unsigned int e = 0; e < n_cells; ++e) {
      for (unsigned int k = 0; k < dofs_per_cell; ++k) {
        local_solution[k] = solution[elements[e].dofs[k]];
      }
      elements[e].stiffness.vmult(local_force, local_solution);
      strain_energy[e] = local_solution * local_force;
      compliance += element_modulus[e] * strain_energy[e];
    }
    compliance_history.push_back(compliance);

    double volume = 0.0;
    for (const double rho : physical_density) {
      volume += rho;
    }
    volume_history.push_back(volume / n_cells);
    return strain_energy;
  };

  // One optimality-criteria update: rho <- clamp(rho * sqrt(-dc/drho / (lambda dv/drho)))
  // with the multiplier lambda found by bisection on the volume constraint.
  const auto update = [&](const std::vector<double> &strain_energy) {
    std::vector<double> dc_physical(n_cells, 0.0);
    for (unsigned int e = 0; e < n_cells; ++e) {
      const double rho = std::max(physical_density[e], parameters.density_min);
      dc_physical[e] = -parameters.penalty * std::pow(rho, parameters.penalty - 1.0) *
                       stiffness_span * strain_energy[e];
    }
    const std::vector<double> dc_density = chain_rule(dc_physical);
    const std::vector<double> dv_density = chain_rule(std::vector<double>(n_cells, 1.0 / n_cells));

    std::vector<double> ratio(n_cells);
    std::vector<double> lower(n_cells);
    std::vector<double> upper(n_cells);
    double max_ratio = 0.0;
    for (unsigned int e = 0; e < n_cells; ++e) {
      ratio[e] = -dc_density[e] / dv_density[e];
      max_ratio = std::max(max_ratio, ratio[e]);
      lower[e] = std::max(parameters.density_min, density[e] - parameters.move_limit);
      upper[e] = std::min(1.0, density[e] + parameters.move_limit);
    }
    if (!(max_ratio > 0.0)) {
      throw std::runtime_error("topology optimization: empty sensitivity, no load path");
    }

    double lambda_low = max_ratio * 1e-9;
    double lambda_high = max_ratio;
    const double target_volume = parameters.volume_fraction * n_cells;
    std::vector<double> candidate(n_cells);
    for (unsigned int bisection = 0; bisection < 100; ++bisection) {
      const double lambda = std::sqrt(lambda_low * lambda_high);
      for (unsigned int e = 0; e < n_cells; ++e) {
        candidate[e] = std::clamp(density[e] * std::sqrt(ratio[e] / lambda), lower[e], upper[e]);
      }
      const std::vector<double> candidate_physical = filter(candidate);
      double volume = 0.0;
      for (const double rho : candidate_physical) {
        volume += rho;
      }
      if (volume > target_volume) {
        lambda_low = lambda;
      } else {
        lambda_high = lambda;
      }
    }
    density = candidate;
    physical_density = filter(density);
  };

  std::vector<double> strain_energy = evaluate();
  for (unsigned int iteration = 0; iteration < parameters.iterations; ++iteration) {
    update(strain_energy);
    strain_energy = evaluate();
  }

  // Output: displacement as a nodal vector field, density as cell data.
  dealii::DataOut<dim> data_out;
  data_out.attach_dof_handler(dof_handler);
  const std::vector<std::string> displacement_names(dim, "displacement");
  const std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation>
      displacement_interpretation(dim,
                                  dealii::DataComponentInterpretation::component_is_part_of_vector);
  data_out.add_data_vector(solution, displacement_names, dealii::DataOut<dim>::type_dof_data,
                           displacement_interpretation);
  dealii::Vector<double> density_field(n_cells);
  for (const auto &cell : dof_handler.active_cell_iterators()) {
    density_field[cell->active_cell_index()] = physical_density[cell->active_cell_index()];
  }
  data_out.add_data_vector(density_field, std::vector<std::string>{"density"},
                           dealii::DataOut<dim>::type_cell_data);
  data_out.build_patches(mapping, parameters.degree);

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

  TopologyOptimizationResult result;
  result.compliance_history = std::move(compliance_history);
  result.volume_fraction_history = std::move(volume_history);
  result.density = std::move(physical_density);
  return result;
}

} // namespace

TopologyOptimizationResult
run_topology_optimization(const TopologyOptimizationParameters &parameters) {
  return run_impl<2>(parameters);
}

TopologyOptimizationResult
run_topology_optimization_3d(const TopologyOptimizationParameters &parameters) {
  return run_impl<3>(parameters);
}

} // namespace fem
