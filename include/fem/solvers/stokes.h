#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <cstddef>
#include <string>
#include <vector>

namespace fem {

/// Steady incompressible Stokes solver built on deal.II.
///
/// Solves the saddle-point problem
/// `-mu laplace(u) + grad(p) = f`, `div(u) = 0` with a Taylor-Hood pair:
/// `FESystem(FE_Q<dim>(degree)^dim, FE_Q<dim>(degree - 1))` on hypercube meshes
/// (quadrilaterals/hexahedra) and
/// `FESystem(FE_SimplexP<dim>(degree)^dim, FE_SimplexP<dim>(degree - 1))` on
/// simplex meshes (triangles/tetrahedra). A mesh may not mix both families.
/// The velocity degree defaults to 2 (Q2/Q1, the classical Taylor-Hood pair);
/// the pressure degree is one less.
///
/// Weak form, with `v` a velocity test function and `q` a pressure test
/// function:
/// @code
///   mu (grad v, grad u) - (div v, p) - (q, div u) = (v, f)
/// @endcode
/// The matrix is symmetric indefinite, `[A -B^T; -B 0]`, and is solved with
/// SparseDirectUMFPACK (a serial direct solve meant for the small meshes of
/// the prototype).
///
/// Study vocabulary:
/// - `materials["domain"]`: `"dynamic_viscosity=<value>"`, also accepted as
///   `"mu=<value>"`; several entries are separated by `;`. Values are parsed
///   with `MaterialCard`: a value with a unit is converted to SI (`Pa s`, e.g.
///   `"0.001 Pa s"`) and a bare number is taken as `Pa s`. The domain material
///   and its viscosity are required; unknown properties and non-positive
///   viscosities are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`). Values are `wall` (alias `no_slip`, `fixed`; zero
///   velocity), `inlet` or `inlet=<peak>` (parabolic inflow along the inward
///   normal, with the given peak velocity, default 1; the profile is zero at
///   the edges of the boundary), `outlet` (pressure 0, counted as outflow) or
///   `pressure=<value>` (Dirichlet pressure). Boundaries that are not listed
///   are no-slip walls. When no pressure condition is given, one pressure
///   degree of freedom is pinned to zero to fix the pressure gauge.
/// - `solver_parameters`: optional `degree` (velocity degree, default 2,
///   minimum 2), `body_force` (comma-separated components of the volume force
///   `f`, e.g. `"0,-9.81"`; default zero) and `output` (VTU path, defaults to
///   the mesh path with a `.vtu` extension).
///
/// Mesh coordinates and material values are used as read: no length
/// conversion is applied, so the solution is consistent only when the mesh
/// length unit matches the length unit implied by the viscosity (the metre
/// for `Pa s`).
///
/// The written VTU contains the velocity (vector), the pressure and the
/// velocity magnitude.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class Stokes : public SolverBackend {
public:
  Stokes() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Dynamic viscosity used by the last run(), in Pa s.
  double viscosity() const noexcept { return viscosity_; }

  /// Number of degrees of freedom (velocity + pressure) of the last run().
  std::size_t n_dofs() const noexcept { return n_dofs_; }

  /// L2 norm of the velocity field of the last run().
  double velocity_l2_norm() const noexcept { return velocity_l2_norm_; }

  /// L2 norm of the pressure field of the last run().
  double pressure_l2_norm() const noexcept { return pressure_l2_norm_; }

  /// L2 norm of the discrete divergence of the velocity field of the last
  /// run(). Taylor-Hood elements do not make the velocity pointwise
  /// divergence-free, but the norm vanishes for an exactly divergence-free
  /// solution.
  double divergence_l2_norm() const noexcept { return divergence_l2_norm_; }

  /// Net outflow `integral u . n` over the boundaries marked `outlet` of the
  /// last run() (volume flow rate for a mesh in consistent length units).
  double outflow() const noexcept { return outflow_; }

  /// Combined solution of the last run() in deal.II DoF ordering of the
  /// Taylor-Hood FESystem (`dim` velocity components, then pressure).
  /// Verification harnesses rebuild the same DoFHandler to post-process it.
  const std::vector<double> &solution() const noexcept { return solution_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  std::vector<double> solution_;
  std::size_t n_dofs_ = 0;
  double viscosity_ = 0.0;
  double velocity_l2_norm_ = 0.0;
  double pressure_l2_norm_ = 0.0;
  double divergence_l2_norm_ = 0.0;
  double outflow_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
