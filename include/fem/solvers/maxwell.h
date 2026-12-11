#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>
#include <vector>

namespace fem {

/// Maxwell solver built on deal.II.
///
/// First prototype: 2D TM modes of a PEC waveguide. The out-of-plane electric
/// field `E_z` satisfies the scalar eigenvalue problem
///
///     -Delta E_z = k_c^2 E_z,    E_z = 0 on the PEC walls,
///
/// with the cutoff wavenumber `k_c` as the eigenvalue. It is assembled with
/// `FE_SimplexP<dim>` on simplex meshes (triangles) and `FE_Q<dim>` on hypercube
/// meshes (quadrilaterals); a mesh may not mix both families. The discrete
/// problem is the generalized eigenproblem `K x = k_c^2 M x` with the scalar
/// Laplacian stiffness matrix `K` and the mass matrix `M`.
///
/// Study vocabulary:
/// - `materials["domain"]`: optional `"relative_permittivity=<value>"` (alias
///   `"eps_r"`) and `"relative_permeability=<value>"` (alias `"mu_r"`), several
///   entries separated by `;`. Values are parsed with `MaterialCard` as
///   dimensionless numbers (a bare number, `-` or `1`). A missing domain
///   material, or an entry without a property, defaults to `1` (vacuum);
///   unknown properties and non-positive values are rejected.
/// - `boundary_conditions[name]`: optional Dirichlet data
///   `"E_z=<expression>"` on the named boundary (`boundary_<id>`), with the
///   position variables `x`, `y`, `z` and the constant `pi`. Boundaries
///   without an entry are perfect electric conductors (`E_z = 0`). Impedance
///   walls and ports are the next step.
/// - `solver_parameters`: optional `degree` (default 1) and `output` (VTU
///   path, defaults to the mesh path with a `.vtu` extension).
///
/// Two problems are solved:
/// - **Eigenmodes** (default): `-Delta E_z = k_c^2 E_z`, with `num_modes`
///   (number of requested eigenpairs, default 6) and `eigensolver` (`auto` by
///   default: `slepc` when deal.II is built with SLEPc, else `lapack`; the
///   dense `lapack` fallback is meant for small problems only).
/// - **Driven problem**: `-Delta E_z - k^2 E_z = f`, selected by any of
///   `wavenumber` (`k`, default 0), `source` (`f` as an expression, the same
///   syntax as the boundary data) or a non-empty `boundary_conditions` map.
///   It is solved with CG/SSOR, which requires the operator to be positive
///   definite, i.e. `k^2` below the smallest Dirichlet eigenvalue of the
///   domain; `max_iterations` (default 1000) and `tolerance` (relative
///   residual, default `1e-9`) tune the solve. The written VTU contains
///   `E_z`.
///
/// The two material properties enter only the frequency: for a homogeneously
/// filled guide the cutoff wavenumber is geometric, while the speed of light
/// is `c = 1 / sqrt(eps_0 eps_r mu_0 mu_r)` and the cutoff frequency is
/// `f_c = c k_c / (2 pi)`. `mu_0 = 4 pi 1e-7 H/m` and
/// `eps_0 = 8.8541878128e-12 F/m`.
///
/// Mesh coordinates are used as read, like in the other deal.II backends: no
/// length conversion is applied. `k_c` is therefore in inverse mesh length
/// units, and `f_c` is in Hz only when the mesh length unit is the metre.
///
/// The lowest eigenpairs are computed with SLEPc's Krylov-Schur solver when
/// deal.II is built with SLEPc, otherwise with a dense LAPACK eigensolver that
/// is only suitable for small problems.
///
/// The written VTU of the eigenmode problem contains one electric-field mode
/// per mode (`E_z_mode_1`, ...), each normalized to a maximum absolute value
/// of one; the driven problem writes the field `E_z`.
///
/// Next step: 3D vector Maxwell with Nedelec elements (`FE_Nedelec`, the
/// curl-curl formulation of step-81), then the driven time-harmonic problem
/// with ports and PML. `Maxwell<3>::run()` throws a clear error until then.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class Maxwell : public SolverBackend {
public:
  Maxwell() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Eigenvalues `k_c^2` of the last run(), ascending. `k_c` is in inverse
  /// mesh length units.
  const std::vector<double> &eigenvalues() const noexcept { return eigenvalues_; }

  /// Cutoff wavenumbers `k_c = sqrt(eigenvalue)` of the last run(), ascending.
  const std::vector<double> &cutoff_wavenumbers() const noexcept { return cutoff_wavenumbers_; }

  /// Cutoff frequencies `f_c = c k_c / (2 pi)` of the last run(), ascending.
  const std::vector<double> &cutoff_frequencies() const noexcept { return cutoff_frequencies_; }

  /// Relative permittivity used by the last run().
  double relative_permittivity() const noexcept { return relative_permittivity_; }

  /// Relative permeability used by the last run().
  double relative_permeability() const noexcept { return relative_permeability_; }

  /// Speed of light `c = 1 / sqrt(eps_0 eps_r mu_0 mu_r)` used by the last run(),
  /// in m/s.
  double speed_of_light() const noexcept { return speed_of_light_; }

  /// Eigensolver used by the last run(): "slepc-krylov-schur" or
  /// "lapack-dense".
  const std::string &eigensolver() const noexcept { return eigensolver_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  std::string eigensolver_;
  std::vector<double> eigenvalues_;
  std::vector<double> cutoff_wavenumbers_;
  std::vector<double> cutoff_frequencies_;
  double relative_permittivity_ = 0.0;
  double relative_permeability_ = 0.0;
  double speed_of_light_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
