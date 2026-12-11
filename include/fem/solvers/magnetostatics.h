#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>

namespace fem {

/// Magnetostatics solver built on deal.II.
///
/// First prototype: 2D magnetostatics with the out-of-plane vector potential
/// `A = A_z e_z`:
///
///     -div((1/mu) grad A_z) = J_z,    mu = mu_r * mu_0,
///
/// solved with the scalar element `FE_SimplexP<dim>` on simplex meshes
/// (triangles) and `FE_Q<dim>` on hypercube meshes (quadrilaterals). A mesh may
/// not mix both families. `J_z` is a uniform current density and
/// `mu_0 = 4 pi 1e-7 H/m` is the vacuum permeability.
///
/// The magnetic flux density is recovered as `B = curl A`; in 2D that is
/// `B = (dA_z/dy, -dA_z/dx)`, so `|B| = |grad A_z|`.
///
/// Study vocabulary:
/// - `materials["domain"]`: optional `"relative_permeability=<value>"`, also
///   accepted as `"mu_r=<value>"`; several entries are separated by `;`.
///   Values are parsed with `MaterialCard` as dimensionless numbers (a bare
///   number, `-` or `1`). A missing domain material, or an entry without a
///   permeability, defaults to `1` (vacuum); unknown properties and
///   non-positive relative permeabilities are rejected.
/// - `boundary_conditions[name]`: optional Dirichlet data
///   `"A_z=<expression>"` on the named boundary (`boundary_<id>`), with the
///   position variables `x`, `y`, `z` and the constant `pi`. Boundaries
///   without an entry keep `A_z = 0` (the magnetic analogue of a
///   pressure-release wall). The `dA_z/dn = 0` (magnetic-insulation)
///   condition is the next step.
/// - `solver_parameters`: exactly one of `current_density` (uniform `J_z`) or
///   `source` (`J_z` as an expression of the position, same syntax as the
///   boundary data); optional `degree` (default 1), `output` (VTU path,
///   defaults to the mesh path with a `.vtu` extension), `max_iterations`
///   (default 1000) and `tolerance` (relative CG residual, default `1e-9`).
///
/// Mesh coordinates are used as read, like in the other deal.II backends: no
/// length conversion is applied. `J_z`, `mu` and the mesh length must form a
/// consistent unit system; with SI values (`J` in A/m^2, `mu` in H/m) the mesh
/// length unit is the metre, and `A_z` is in Wb/m and `B` in T.
///
/// The solve uses CG with an SSOR preconditioner. The written VTU contains the
/// potential (`A_z`) and the magnitude of the flux density
/// (`B_magnitude` = `|B|`).
///
/// 3D is the next step: the vector-potential curl-curl formulation with
/// `FE_Nedelec` (step-97/98 style) needs a gauge condition and a different
/// post-processing path, so `Magnetostatics<3>::run()` throws a clear error.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class Magnetostatics : public SolverBackend {
public:
  Magnetostatics() = default;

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

  /// Uniform current density `J_z` used by the last run(); `0` when the
  /// source was given as an expression (`source`).
  double current_density() const noexcept { return current_density_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int iterations_ = 0;
  double initial_residual_ = 0.0;
  double final_residual_ = 0.0;
  double relative_permeability_ = 0.0;
  double current_density_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
