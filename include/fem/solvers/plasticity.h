#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>

namespace fem {

/// Small-strain J2 (von Mises) plasticity solver with isotropic hardening,
/// built on deal.II.
///
/// The constitutive model is classical rate-independent metal plasticity:
/// - yield function `f = q - (yield_stress + hardening * alpha)` with
///   `q = sqrt(3/2 s:s)` the von Mises equivalent stress of the deviator `s`
///   and `alpha` the equivalent plastic strain;
/// - associated flow rule `d eps_p = d gamma * (3/2) s/q`, `d alpha = d gamma`;
/// - linear isotropic hardening `sigma_y(alpha) = yield_stress + hardening * alpha`.
///
/// The nonlinear equilibrium equations are solved with a full Newton-Raphson
/// scheme using the algorithmic (consistent) tangent of the return mapping.
/// The plastic history (plastic strain and equivalent plastic strain) is kept
/// per quadrature point and committed after each load step converges. The
/// traction is applied in `load_steps` equal increments.
///
/// The finite element is `FESystem<dim>(fe, dim)` with `fe` equal to
/// `FE_SimplexP<dim>` on simplex meshes (triangles/tetrahedra) and
/// `FE_Q<dim>` on hypercube meshes (quadrilaterals/hexahedra). A mesh may not
/// mix both families.
///
/// Study vocabulary:
/// - `materials["domain"]`: `"E=<value>;nu=<value>;yield_stress=<value>;hardening=<value>"`.
///   Young's modulus `E` and the initial yield stress are in MPa (N/mm^2),
///   `hardening` is the isotropic hardening modulus in MPa (0 means perfectly
///   plastic), and `nu` is Poisson's ratio. Every key is optional:
///   `E=210000`, `nu=0.3`, `yield_stress=235`, `hardening=0`. Unknown keys and
///   values outside `E > 0`, `-1 < nu < 0.5`, `yield_stress > 0`,
///   `hardening >= 0` are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`), values are `fixed` (zero displacement), `fixed-x`,
///   `fixed-y` or `fixed-z` (zero displacement in one component, e.g. a
///   symmetry plane) or `traction=<value>` (uniform traction in MPa along the
///   outward normal; a negative value is a pressure).
/// - `solver_parameters`: optional `degree` (default 1), `output` (VTU path,
///   defaults to the mesh path with a `.vtu` extension), `load_steps`
///   (traction increments, default 1), `max_iterations` (Newton iterations per
///   load step, default 25) and `tolerance` (relative Newton residual, default
///   `1e-8`).
///
/// Mesh coordinates are assumed to be in millimetres, matching the fixture
/// unit (`MeshMeta::unit == "mm"`). In 2d the model is plane strain: the
/// out-of-plane strain is zero, so the 3d constitutive model is evaluated with
/// `eps_zz = 0` and `sigma_zz` follows from the plane-strain constraint.
///
/// The written VTU contains the displacement, the von Mises stress and the
/// equivalent plastic strain (both projected from the quadrature points onto a
/// scalar field of the same polynomial degree).
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class Plasticity : public SolverBackend {
public:
  Plasticity() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Newton iterations accumulated over all load steps of the last run().
  unsigned int newton_iterations() const noexcept { return newton_iterations_; }

  /// Largest equivalent plastic strain at any quadrature point after the last
  /// run() (zero while the whole model stayed below yield).
  double max_equivalent_plastic_strain() const noexcept { return max_equivalent_plastic_strain_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int newton_iterations_ = 0;
  double max_equivalent_plastic_strain_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
