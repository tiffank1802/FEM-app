#pragma once

#include <string>
#include <vector>

namespace fem {

/// Parameters of the 2D/3D SIMP topology-optimization prototype.
///
/// Lengths are millimetres and stresses MPa (N/mm^2), matching the linear
/// elasticity backend. The prototype generates its own structured cantilever
/// mesh: `cells_x` x `cells_y` (x `cells_z`) cells over `length` x `height`
/// (x `depth`), clamped on the left face and loaded by a uniform downward
/// traction on the right face.
struct TopologyOptimizationParameters {
  /// Young's modulus in MPa.
  double young_modulus = 210000.0;
  /// Poisson's ratio, in (-1, 0.5).
  double poisson_ratio = 0.3;

  /// Target volume fraction of the physical density, in (0, 1).
  double volume_fraction = 0.5;
  /// SIMP penalisation exponent, at least 1 (3 is the usual choice).
  double penalty = 3.0;
  /// Density-filter radius in multiples of the element size (sqrt(area) in
  /// 2D, cbrt(volume) in 3D).
  double filter_radius = 1.5;
  /// Number of optimality-criteria updates.
  unsigned int iterations = 50;
  /// VTU path for the final density and displacement fields.
  std::string output = "topology.vtu";

  /// Mesh resolution of the cantilever. `cells_z` is used by the 3D driver
  /// only.
  unsigned int cells_x = 60;
  unsigned int cells_y = 20;
  unsigned int cells_z = 10;
  /// Cantilever dimensions in mm. `depth` is the extrusion used by the 3D
  /// driver only.
  double length = 60.0;
  double height = 20.0;
  double depth = 10.0;
  /// Uniform traction in MPa along -y on the right edge.
  double traction = 1.0;

  /// Polynomial degree of the displacement element.
  unsigned int degree = 1;
  /// Relative CG tolerance of the forward solve.
  double solver_tolerance = 1e-10;
  /// Iteration cap of the forward CG solve.
  unsigned int solver_max_iterations = 1000;

  /// Maximum relative density change per optimality-criteria update.
  double move_limit = 0.2;
  /// Lower bound of a design density; the SIMP stiffness floor is 1e-9 E.
  double density_min = 1e-3;
};

/// Outcome of run_topology_optimization().
struct TopologyOptimizationResult {
  /// Compliance of every evaluated design: history[0] is the uniform initial
  /// design and history.back() the final one, so there are `iterations + 1`
  /// entries.
  std::vector<double> compliance_history;
  /// Volume fraction of the filtered density of every evaluated design.
  std::vector<double> volume_fraction_history;
  /// Filtered (physical) density per active cell of the final design, in the
  /// order of the active cell iterators.
  std::vector<double> density;
};

/// Runs a SIMP compliance-minimisation prototype for 2D linear elasticity.
///
/// Formulation:
/// - Q1 displacement element (`FESystem(FE_Q, 2)`), structured quadrilateral
///   mesh, plane strain isotropic elasticity.
/// - SIMP material interpolation
///   `E(rho) = E_min + rho^p (E - E_min)` with `E_min = 1e-9 E`.
/// - Linear-cone density filter of radius `filter_radius * sqrt(area)`;
///   the filtered density is the physical one used by SIMP.
/// - Objective: compliance `c = f^T u`, minimised under
///   `(1/N) sum rho <= volume_fraction` with the adjoint sensitivity
///   `dc/drho_e = -p rho_e^(p-1) (E - E_min) u_e^T k_e u_e`, chained through
///   the filter.
/// - Optimality-criteria update with move limits; the Lagrange multiplier of
///   the volume constraint is found by bisection.
///
/// The final design is written as a VTU with the density as cell data and the
/// displacement as a nodal vector field.
///
/// This deliberately does not implement SolverBackend: it is an optimization
/// driver that runs a sequence of forward solves and owns design variables and
/// a history, whereas SolverBackend describes a single solve of a Study. It
/// can be wrapped by a backend later.
///
/// @throws std::invalid_argument for invalid parameters.
/// @throws std::runtime_error when the forward solve fails or the VTU cannot
///         be written.
TopologyOptimizationResult
run_topology_optimization(const TopologyOptimizationParameters &parameters);

/// Runs the same SIMP compliance-minimisation prototype for 3D linear
/// elasticity.
///
/// Identical formulation, parameters and result as
/// run_topology_optimization(), with a `FESystem(FE_Q, 3)` displacement on a
/// structured hexahedral mesh of `cells_x` x `cells_y` x `cells_z` cells over
/// `length` x `height` x `depth`. The element size used by the filter is
/// `cbrt(volume per cell)`.
///
/// @throws std::invalid_argument for invalid parameters (including
///         `cells_z < 1` or a non-positive `depth`).
/// @throws std::runtime_error when the forward solve fails or the VTU cannot
///         be written.
TopologyOptimizationResult
run_topology_optimization_3d(const TopologyOptimizationParameters &parameters);

} // namespace fem
