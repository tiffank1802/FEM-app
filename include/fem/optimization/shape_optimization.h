#pragma once

#include <string>
#include <vector>

namespace fem {

/// Parameters of the 2D shape-optimization prototype.
///
/// Geometry: a rectangular plate of `length` x `height` (mm) with a centred
/// circular hole of radius `hole_radius` (mm). The hole boundary is the
/// design boundary, the left edge is clamped and the right edge carries a
/// uniform tension `traction` (MPa) along +x. Lengths are millimetres and
/// stresses MPa (N/mm^2), matching the linear elasticity backend.
///
/// Design: the radial offset of the hole boundary,
/// `delta(theta) = hole_radius * sum_k design[k] * phi_k(theta)`, is extended
/// harmonically into the domain (Laplace smoothing) and moves the mesh. The
/// basis is `phi_0 = 1`, `phi_{2k-1} = cos(k theta)` and `phi_{2k} = sin(k
/// theta)` for `k = 1..design_modes`, so there are `1 + 2 * design_modes`
/// design variables.
struct ShapeOptimizationParameters {
  /// Young's modulus in MPa.
  double young_modulus = 210000.0;
  /// Poisson's ratio, in (-1, 0.5).
  double poisson_ratio = 0.3;

  /// Plate dimensions in mm; the hole is centred at the origin.
  double length = 60.0;
  double height = 30.0;
  /// Initial radius of the circular hole in mm.
  double hole_radius = 6.0;
  /// Uniform global refinement of the generated plate mesh.
  unsigned int mesh_refinements = 2;

  /// Uniform tension in MPa along +x on the right edge.
  double traction = 1.0;

  /// Highest Fourier order of the radial hole perturbation (0 is allowed).
  unsigned int design_modes = 2;
  /// Bound on every design variable, as a fraction of `hole_radius`.
  double max_design_change = 0.2;

  /// Maximum number of accepted optimization steps.
  unsigned int iterations = 8;
  /// Initial trial step length in design space (the search direction has
  /// unit norm).
  double initial_step = 0.05;
  /// Step length cap; a successful step doubles the next trial step.
  double max_step = 0.2;
  /// Line-search halvings before a step is abandoned.
  unsigned int max_backtracks = 12;
  /// Stop once an accepted step decreases the compliance by less than this
  /// relative amount.
  double tolerance = 1e-6;
  /// Central-difference step of the semi-analytical sensitivities.
  double fd_step = 1e-4;
  /// Newton corrections of the volume constraint per trial step.
  unsigned int volume_corrections = 2;

  /// Relative CG tolerance of the forward solves.
  double solver_tolerance = 1e-10;
  /// Iteration cap of the forward CG solves.
  unsigned int solver_max_iterations = 1000;

  /// VTU path for the deformed shape, displacement and design update.
  std::string output = "shape.vtu";
};

/// Outcome of run_shape_optimization().
struct ShapeOptimizationResult {
  /// Compliance `u^T K u` of every design: the first entry is the initial
  /// circular hole, the following entries are the accepted steps.
  std::vector<double> compliance_history;
  /// Solid area (mm^2) of the same designs.
  std::vector<double> volume_history;
  /// Smallest corner determinant of the cell mapping of the same designs;
  /// positive means no inverted cell.
  std::vector<double> min_jacobian_history;
  /// Design variables of the same designs.
  std::vector<std::vector<double>> design_history;
  /// Final design variables.
  std::vector<double> design;
};

/// Minimises the compliance of a plate with a hole by moving the hole
/// boundary, under a constant solid volume.
///
/// Formulation:
/// - Q1 displacement element (`FESystem(FE_Q, 2)`), structured quad mesh
///   from `GridGenerator::plate_with_a_hole`, plane strain isotropic
///   elasticity.
/// - Objective: compliance `c = u^T K u` (the load is fixed on the right
///   edge), minimised under `A(p) = A(0)` where `A` is the solid area.
/// - Mesh deformation: the radial hole offset is extended harmonically with
///   a Laplace solve (all other boundary vertices fixed) and the vertices are
///   moved by the solution.
/// - Sensitivity: adjoint (semi-analytical) method. The adjoint of the
///   compliance is the displacement itself, `dc/dp = -u^T dK/dp u`, and
///   `dK/dp` is evaluated by central differences of the assembled stiffness
///   on the perturbed meshes; `dA/dp` is the central difference of the mesh
///   area. Both are documented in docs/verification.md.
/// - Optimization: projected gradient descent. The compliance gradient is
///   projected on the tangent of the volume constraint, the trial design is
///   corrected back to the target volume with Newton steps, and a
///   backtracking line search halves the step until the compliance strictly
///   decreases and every cell has a positive mapping determinant.
///
/// The final deformed shape is written as a VTU with the displacement and the
/// mesh motion (design update) as nodal vector fields.
///
/// @throws std::invalid_argument for invalid parameters.
/// @throws std::runtime_error when a forward solve fails or the VTU cannot be
///         written.
ShapeOptimizationResult run_shape_optimization(const ShapeOptimizationParameters &parameters);

} // namespace fem
