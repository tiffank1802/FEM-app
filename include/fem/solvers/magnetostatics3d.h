#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>

namespace fem {

/// Three-dimensional magnetostatics with the magnetic vector potential `A`.
///
/// Formulation (the low-frequency limit of Maxwell, `curl H = J`,
/// `B = curl A`, `H = (1/mu) B`):
///
///     curl((1/mu) curl A) = J    in the conductor,
///     curl((1/mu) curl A) = 0    elsewhere,
///
/// discretized with the lowest-order Nedelec edge element
/// (`FE_Nedelec<3>(0)`, one degree of freedom per mesh line) in the weak form
///
///     ((1/mu) curl A, curl v) = (J, v)
///
/// for every test function `v`. The current density is `J = J_z e_z` in the
/// conductor subdomain (mesh material id 1 by default) and zero elsewhere.
///
/// Gauge: the curl-curl operator is singular on gradients, so a tree-cotree
/// gauge is applied after the essential boundary conditions: a spanning tree of
/// the mesh vertex graph is built and `A` is set to zero on every tree edge.
/// Every non-zero gradient field has a non-zero circulation on some tree edge,
/// so the tree gauge leaves only the physically meaningful (curl-carrying)
/// modes. For a simply connected domain this makes the system positive
/// definite; on a multiply connected domain the remaining harmonic mode has
/// zero curl and does not affect `B`.
///
/// Boundary conditions: `A x n = 0` (the tangential component of `A` vanishes,
/// magnetic insulation, `B . n = 0`) on every boundary. No other boundary
/// condition is supported yet; a non-empty `boundary_conditions` map is
/// rejected.
///
/// Study vocabulary:
/// - `materials["domain"]`: optional `"relative_permeability=<value>"`, also
///   accepted as `"mu_r=<value>"`; several entries are separated by `;`.
///   Values are parsed with `MaterialCard` as dimensionless numbers (a bare
///   number, `-` or `1`). A missing domain material, or an entry without a
///   permeability, defaults to `1` (vacuum); unknown properties and
///   non-positive relative permeabilities are rejected. The permeability is
///   uniform over the mesh.
/// - `solver_parameters`: `current_density` (uniform `J_z`, A per squared mesh
///   length unit, required, applied in the conductor cells), optional
///   `conductor_material` (material id of the conductor subdomain, default
///   `1`), `output` (VTU path, defaults to the mesh path with a `.vtu`
///   extension), `max_iterations` (default 1000) and `tolerance` (relative CG
///   residual, default `1e-9`). `degree` is accepted only with the value `0`
///   (lowest-order edge element): the tree-cotree gauge is implemented for
///   that space.
///
/// Only hexahedral meshes are supported: `FE_Nedelec` is a hypercube element.
/// Mesh coordinates are used as read, like in the other deal.II backends: no
/// length conversion is applied. `J_z`, `mu` and the mesh length must form a
/// consistent unit system; with SI values (`J` in A/m^2, `mu` in H/m) the mesh
/// length unit is the metre, `A` is in Wb/m and `B` in T.
///
/// The solve uses CG with an SSOR preconditioner. The written VTU contains the
/// potential `A` (vector), the flux density `B = curl A` (vector) and its
/// magnitude `B_magnitude = |B|`.
template <int dim> class Magnetostatics3D : public SolverBackend {
public:
  Magnetostatics3D() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// CG iterations of the last run().
  unsigned int iterations() const noexcept { return iterations_; }

  /// Residual norm before the last CG solve (equal to the right-hand-side norm).
  double initial_residual() const noexcept { return initial_residual_; }

  /// Residual norm reached by the last CG solve.
  double final_residual() const noexcept { return final_residual_; }

  /// Relative permeability used by the last run().
  double relative_permeability() const noexcept { return relative_permeability_; }

  /// Uniform current density `J_z` used by the last run().
  double current_density() const noexcept { return current_density_; }

  /// Number of degrees of freedom fixed by the tree-cotree gauge.
  unsigned int gauge_dofs() const noexcept { return gauge_dofs_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int iterations_ = 0;
  unsigned int gauge_dofs_ = 0;
  double initial_residual_ = 0.0;
  double final_residual_ = 0.0;
  double relative_permeability_ = 0.0;
  double current_density_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
