#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>

namespace fem {

/// Steady-state heat conduction solver built on deal.II.
///
/// Solves `-div(k grad T) = 0` with `FE_SimplexP<dim>` on simplex meshes
/// (triangles/tetrahedra) and `FE_Q<dim>` on hypercube meshes
/// (quadrilaterals/hexahedra). A mesh may not mix both families.
///
/// Study vocabulary:
/// - `materials["domain"]`: optional `"thermal_conductivity=<value>"`, also
///   accepted as `"k=<value>"`; several entries are separated by `;`. Values
///   are parsed with `MaterialCard`: a value with a unit is converted to SI
///   (`W/m/K`, e.g. `"2.5 W/m/K"`), a bare number is taken as `W/m/K`. A
///   missing domain material, or a card without a conductivity, defaults to
///   `1.0 W/m/K`; unknown properties and non-positive conductivities are
///   rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`), values are `fixed` (temperature 0),
///   `temperature=<expression>` (Dirichlet temperature in K) or
///   `flux=<value>` (uniform normal heat flux in W/m^2, Neumann). Unlisted
///   boundaries are insulated (zero flux). Expressions use the deal.II
///   FunctionParser syntax with the position variables `x`, `y`, `z` and the
///   constant `pi`, e.g. `temperature=sin(pi*x)*cos(pi*y)`.
/// - `solver_parameters`: optional `degree` (default 1), `output` (VTU path,
///   defaults to the mesh path with a `.vtu` extension), `max_iterations`
///   (default 1000), `tolerance` (relative CG residual, default `1e-9`) and
///   `source` (volumetric heat source f in `-div(k grad T) = f`, an expression
///   in the position; default none).
///
/// Mesh coordinates are used as read, like in `LinearElasticity`: no length
/// conversion is applied. With the millimetre fixtures and `k` in `W/m/K`, a
/// flux in `W/m^2` therefore produces a temperature gradient in `K/mm`.
///
/// The solve uses CG with an SSOR preconditioner. The written VTU contains the
/// temperature field.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class HeatTransfer : public SolverBackend {
public:
  HeatTransfer() = default;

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
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
