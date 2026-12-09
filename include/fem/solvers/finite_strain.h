#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>

namespace fem {

/// Finite-strain hyperelasticity solver (total-Lagrangian formulation) built
/// on deal.II.
///
/// Kinematics: the deformation gradient is `F = I + Grad u` with `u` the
/// displacement and `Grad` the gradient with respect to the reference (mesh)
/// configuration. The material is an isotropic compressible Neo-Hookean solid
/// with the strain energy
///
///     Psi(F) = mu/2 (F:F - dim) - mu ln(det F) + lambda/2 (ln(det F))^2,
///
/// which is zero in the reference state `F = I` and has the usual linear
/// elastic limit with the Lamé parameters `lambda`, `mu` derived from `E` and
/// `nu`. The first Piola-Kirchhoff stress and the consistent tangent are
/// analytic:
///
///     P = dPsi/dF = mu (F - F^-T) + lambda ln(J) F^-T,
///     A = dP/dF   = mu I(x)I
///                   + (mu - lambda ln J) F^-T (x) F^-T
///                   + lambda F^-T (x) F^-T,
///
/// with `J = det F` (`(x)` the outer product with the index order
/// `A_iJkL = dP_iJ/dF_kL`). `A` keeps the major symmetry
/// `A_iJkL = A_kLiJ`, so the tangent matrix is symmetric and the Newton
/// update is solved with CG.
///
/// The weak form is the stationarity of the potential energy with dead
/// loading,
///
///     R(u) = int_Omega0 P : Grad(delta u) dV - int_Gamma0 T . delta u dA = 0,
///
/// where `T` is the nominal traction (force per reference area) along the
/// outward normal of the reference boundary.
///
/// The nonlinear equations are solved with full Newton-Raphson: each load
/// step assembles the residual and the consistent tangent, solves
/// `K du = -R` with CG/SSOR and updates `u <- u + alpha du`. The step length
/// `alpha` starts at 1 and is halved (backtracking line search, at most 10
/// halvings) until the residual norm satisfies the Armijo-type sufficient
/// decrease `||R(u + alpha du)|| <= (1 - 1e-4 alpha) ||R(u)||` and every
/// quadrature point has `det F > 0`. The traction is applied in `load_steps`
/// equal increments.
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
///   symmetry plane) or `traction=<value>` (uniform nominal traction in MPa
///   along the outward normal of the reference configuration; a negative
///   value is a pressure).
/// - `solver_parameters`: optional `degree` (default 1), `output` (VTU path,
///   defaults to the mesh path with a `.vtu` extension), `load_steps`
///   (traction increments, default 1), `max_iterations` (Newton iterations
///   per load step, default 25) and `tolerance` (relative Newton residual,
///   default `1e-8`).
///
/// Mesh coordinates are assumed to be in millimetres, matching the fixture
/// unit (`MeshMeta::unit == "mm"`). The written VTU contains the displacement,
/// the Cauchy stress `sigma = J^-1 P F^T` and `det F`.
///
/// In 2d the model is plane strain in the finite-strain sense: `F` is the
/// 2x2 in-plane deformation gradient, the out-of-plane stretch is 1 and the
/// out-of-plane stress follows from the constitutive model.
///
/// This is a 3d prototype: the class is dimension-generic and instantiated
/// for 2d and 3d, and it is exercised mainly on 3d bars.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class FiniteStrainElasticity : public SolverBackend {
public:
  FiniteStrainElasticity() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Newton iterations accumulated over all load steps of the last run().
  unsigned int newton_iterations() const noexcept { return newton_iterations_; }

  /// Smallest `det F` at any quadrature point after the last run() (1 in the
  /// reference state; a step that would make it non-positive is rejected).
  double min_det_deformation_gradient() const noexcept { return min_det_F_; }

  /// Largest `det F` at any quadrature point after the last run().
  double max_det_deformation_gradient() const noexcept { return max_det_F_; }

  /// Elastic strain energy `int Psi dV` of the last run() (N*mm for mm/MPa
  /// input, zero in the reference state).
  double elastic_energy() const noexcept { return elastic_energy_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int newton_iterations_ = 0;
  double min_det_F_ = 1.0;
  double max_det_F_ = 1.0;
  double elastic_energy_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
