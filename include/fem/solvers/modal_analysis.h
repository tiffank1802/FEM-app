#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>
#include <vector>

namespace fem {

/// Free-vibration (modal) analysis solver built on deal.II.
///
/// Solves the generalized eigenproblem `K x = lambda M x` for the lowest modes
/// of the linear-elastic structure described by the study, where `K` is the
/// elasticity stiffness matrix and `M` the consistent mass matrix. The finite
/// element is `FESystem<dim>(fe, dim)` with `fe` equal to `FE_SimplexP<dim>` on
/// simplex meshes (triangles/tetrahedra) and `FE_Q<dim>` on hypercube meshes
/// (quadrilaterals/hexahedra). A mesh may not mix both families.
///
/// Registered as backend id `dealii-modal`, engine `dealii`, module `modal`,
/// with the MPI execution model (run() currently performs a serial solve).
///
/// Study vocabulary:
/// - `materials["domain"]`: `"E=<value>;nu=<value>;rho=<value>"`. `E` is
///   Young's modulus in MPa (N/mm^2), `nu` Poisson's ratio and `rho` the mass
///   density in t/mm^3 (1 t/mm^3 = 1e12 kg/m^3; steel is 7.85e-9). All keys are
///   optional and default to steel (`E=210000`, `nu=0.3`, `rho=7.85e-9`);
///   unknown keys and values outside `E > 0`, `-1 < nu < 0.5`, `rho > 0` are
///   rejected. With mesh coordinates in mm and these units the eigenvalues are
///   `omega^2` in rad^2/s^2 and the frequencies `f = omega / (2 pi)` in Hz.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`), values are `fixed` (zero displacement), `fixed-x`,
///   `fixed-y` or `fixed-z` (zero displacement in one component, e.g. a
///   symmetry plane). A modal study has no load, so `traction=<value>` is
///   rejected. At least one fixed boundary is required, and the fixed
///   boundaries together must suppress every rigid-body mode.
/// - `solver_parameters`: optional `num_modes` (default 6), `degree` (default
///   1), `output` (VTU path, defaults to the mesh path with a `.vtu`
///   extension) and `tolerance` (relative eigenvalue tolerance, default
///   `1e-8`). Mode `k` (1-based) is written to `<output stem>.mode_<k>.vtu`
///   with the displacement field and the mode frequency in Hz.
///
/// The fixed degrees of freedom are eliminated before the eigenproblem is
/// handed to SLEPc, which solves it with Krylov-Schur around a shift-invert
/// transformation at zero (the step-36 pattern); the shift-invert inner solve
/// is SLEPc's default direct LU factorization. The build must provide SLEPc
/// (`DEAL_II_WITH_SLEPC`); run() reports a clear error otherwise. The caller
/// must have initialized MPI and PETSc, e.g. with deal.II's
/// `Utilities::MPI::MPI_InitFinalize`.
template <int dim> class ModalAnalysis : public SolverBackend {
public:
  ModalAnalysis() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Eigenvalues `lambda = omega^2` of the last run() in rad^2/s^2, ascending.
  const std::vector<double> &eigenvalues() const noexcept { return eigenvalues_; }

  /// Natural frequencies `f = sqrt(lambda) / (2 pi)` of the last run() in Hz,
  /// ascending.
  const std::vector<double> &frequencies() const noexcept { return frequencies_; }

  /// VTU files written by the last run(), one per mode.
  const std::vector<std::string> &mode_output_paths() const noexcept { return mode_output_paths_; }

  /// Name of the eigensolver used by the last run().
  const std::string &eigensolver() const noexcept { return eigensolver_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string eigensolver_;
  std::vector<double> eigenvalues_;
  std::vector<double> frequencies_;
  std::vector<std::string> mode_output_paths_;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
