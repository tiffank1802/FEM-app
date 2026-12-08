#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>
#include <vector>

namespace fem {

/// Acoustic Helmholtz cavity solver built on deal.II.
///
/// First prototype: the undamped cavity eigenvalue problem
/// `-Delta p = k^2 p` with pressure-release walls (`p = 0`, homogeneous
/// Dirichlet) on every boundary. The discrete problem is the generalized
/// eigenproblem `K x = k^2 M x` with the scalar Laplacian stiffness matrix `K`
/// and the mass matrix `M`, assembled with `FE_SimplexP<dim>` on simplex
/// meshes (triangles/tetrahedra) and `FE_Q<dim>` on hypercube meshes
/// (quadrilaterals/hexahedra). A mesh may not mix both families.
///
/// Study vocabulary:
/// - `materials["domain"]`: optional `"speed_of_sound=<value>"`, also accepted
///   as `"c=<value>"`; several entries are separated by `;`. The speed of
///   sound is given in m/s: a bare number or an explicit `m/s` unit. A missing
///   domain material, or an entry without a speed, defaults to `343 m/s` (air
///   at 20 degrees Celsius); unknown properties and non-positive speeds are
///   rejected.
/// - `boundary_conditions`: not used by the prototype. Every boundary is a
///   Dirichlet wall; a non-empty map is rejected. Rigid walls, impedance and
///   absorbing boundaries belong to the driven Helmholtz problem, the next
///   step (see below).
/// - `solver_parameters`: optional `degree` (default 1), `num_modes` (number
///   of requested eigenpairs, default 6), `output` (VTU path, defaults to the
///   mesh path with a `.vtu` extension) and `eigensolver` (`auto` by default:
///   `slepc` when deal.II is built with SLEPc, else `lapack`; the dense
///   `lapack` fallback is meant for small problems only).
///
/// Mesh coordinates are used as read, like in the other deal.II backends: no
/// length conversion is applied. The wavenumber `k = sqrt(eigenvalue)` is
/// therefore in inverse mesh length units, and the reported frequency
/// `f = k c / (2 pi)` is in Hz only when the mesh length unit is the metre
/// (`c` is always given in m/s). Eigenvalues `k^2` do not depend on `c`.
///
/// The lowest eigenpairs are computed with SLEPc's Krylov-Schur solver when
/// deal.II is built with SLEPc, otherwise with a dense LAPACK eigensolver that
/// is only suitable for small problems.
///
/// The written VTU contains one pressure field per mode
/// (`pressure_mode_1`, ...), each normalized to a maximum absolute value of
/// one.
///
/// Next step: driven Helmholtz with impedance/absorbing boundaries,
/// `-Delta p - k^2 p = f` with `dp/dn + i k Y p = g`, needs complex-valued
/// assembly, a radiating boundary condition and a linear solve per
/// frequency; the present prototype only solves the real, closed-cavity
/// eigenproblem.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class Acoustics : public SolverBackend {
public:
  Acoustics() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Eigenvalues `k^2` of the last run(), ascending. `k` is in inverse mesh
  /// length units.
  const std::vector<double> &eigenvalues() const noexcept { return eigenvalues_; }

  /// Wavenumbers `k = sqrt(eigenvalue)` of the last run(), ascending.
  const std::vector<double> &wavenumbers() const noexcept { return wavenumbers_; }

  /// Eigenfrequencies `f = k c / (2 pi)` of the last run(), ascending.
  const std::vector<double> &frequencies() const noexcept { return frequencies_; }

  /// Speed of sound used by the last run(), in m/s as given in the study.
  double speed_of_sound() const noexcept { return speed_of_sound_; }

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
  std::vector<double> wavenumbers_;
  std::vector<double> frequencies_;
  double speed_of_sound_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
