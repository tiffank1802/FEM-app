#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>

namespace fem {

/// Linear-elastic static structural solver built on deal.II.
///
/// The finite element is `FESystem<dim>(fe, dim)` with `fe` equal to
/// `FE_SimplexP<dim>` on simplex meshes (triangles/tetrahedra) and
/// `FE_Q<dim>` on hypercube meshes (quadrilaterals/hexahedra). A mesh may not
/// mix both families.
///
/// Study vocabulary:
/// - `materials["domain"]`: `"E=<value>;nu=<value>"`, Young's modulus in MPa
///   (N/mm^2) and Poisson's ratio. Both keys are optional and default to
///   steel (`E=210000`, `nu=0.3`); unknown keys and values outside
///   `E > 0`, `-1 < nu < 0.5` are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`), values are `fixed` (zero displacement), `fixed-x`,
///   `fixed-y` or `fixed-z` (zero displacement in one component, e.g. a
///   symmetry plane), `traction=<value>` (uniform traction in MPa along the
///   outward normal; a negative value is a pressure) or
///   `displacement=<expression>` (prescribed displacement, one `;` separated
///   component per coordinate, e.g. `sin(pi*x);cos(pi*y)`). Expressions use
///   the deal.II FunctionParser syntax with the position variables `x`, `y`,
///   `z` and the constant `pi`.
/// - `solver_parameters`: optional `degree` (default 1), `output` (VTU path,
///   defaults to the mesh path with a `.vtu` extension), `max_iterations`
///   (default 1000), `tolerance` (relative CG residual, default `1e-9`) and
///   `source` (body force b in `-div(sigma) = b`, one `;` separated component
///   per coordinate; default none).
///
/// Mesh coordinates are assumed to be in millimetres, matching the fixture
/// unit (`MeshMeta::unit == "mm"`). In 2d the model is plane strain.
///
/// The solve uses CG with an SSOR preconditioner. The written VTU contains the
/// displacement and the von Mises stress.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class LinearElasticity : public SolverBackend {
public:
  LinearElasticity() = default;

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

  /// Strain energy `1/2 u^T K u` of the last run() (N*mm for mm/MPa input).
  double strain_energy() const noexcept { return strain_energy_; }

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
  double strain_energy_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
