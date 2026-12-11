#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>
#include <vector>

namespace fem {

/// Coupled vibroacoustic cavity solver built on deal.II.
///
/// One study couples a linear-elastic wall and an inviscid acoustic cavity
/// across their shared interface. The mesh holds both subdomains (Gmsh
/// physical surfaces become material ids); the interface is the set of
/// interior faces between them and is detected automatically, so it needs no
/// boundary name.
///
/// Formulation (undamped, small displacement, closed cavity):
/// - Structure: linear elasticity, displacement `u`, plane strain in 2d,
///   `K_s u + G p = omega^2 M_s u` with the fluid pressure load on the
///   interface.
/// - Fluid: acoustic Helmholtz in pressure form, `-Delta p = k^2 p` with
///   `k = omega / c`, `c^2 = K / rho_f`, written `K_a p - omega^2 M_a p =
///   -rho_f omega^2 G^T u` with the wall normal acceleration as the boundary
///   term (`dp/dn_s = -rho_f omega^2 u.n_s`).
/// - Interface: the coupling matrix `G_ij = integral_Gamma phi_u,i . n_s
///   phi_p,j` enforces continuity of normal displacement (kinematics, on the
///   fluid side) and the pressure load on the structure (dynamics, on the
///   solid side) in one weak term; `n_s` is the solid outward normal.
///
/// Eigenproblem: the coupled modes are the solutions of the linear pencil
/// `K x = omega^2 M x` with the non-symmetric blocks
/// @code
///   K = [ K_s  G ]      M = [ M_s        0 ]
///       [ 0   K_a]          [ -rho_f G^T  M_c ]
/// @endcode
/// where `K_a = integral grad(q) . grad(p)` and `M_c = integral q p / c^2`.
/// A sealed cavity with rigid walls has a static uniform-pressure mode (the
/// constant nullspace of the acoustic operator, balanced by a wall
/// deformation); it is not a cavity resonance and is omitted from the
/// reported eigenvalues. The lowest eigenpairs are the coupled cavity modes.
/// A coupled eigenvalue problem was chosen over a harmonic response
/// because it needs no frequency sweep and gives the resonance frequencies
/// directly. Since the coupling is monolithic (both fields are solved
/// together), there is no coupling iteration or coupling tolerance:
/// `num_modes` and the eigensolver controls replace them.
///
/// Study vocabulary:
/// - `materials["fluid"]`: optional `"density=<value>"` / `"rho=<value>"` (SI
///   kg/m3, default 1.2) and `"speed_of_sound=<value>"` / `"c=<value>"` (m/s,
///   default 343), or `"bulk_modulus=<value>"` / `"K=<value>"` (Pa), which
///   sets `c = sqrt(K / rho)`. Unknown properties and non-positive values are
///   rejected.
/// - `materials["solid"]`: `"E=<value>;nu=<value>;rho=<value>"`, parsed by
///   `MaterialCard` (SI: Pa, -, kg/m3; a bare number is the SI value). `E`
///   and `nu` default to steel (2.1e11 Pa, 0.3), `rho` to 7850 kg/m3.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`). Solid boundaries accept `fixed`, `fixed-x`,
///   `fixed-y` and `fixed-z` (zero displacement in all or one component);
///   unlisted solid boundaries are traction-free. Fluid boundaries accept
///   `rigid` (alias `wall`; zero normal velocity, the natural condition) and
///   `pressure_release` (alias `open`, `pressure=0`; `p = 0`); unlisted fluid
///   boundaries are rigid.
/// - `solver_parameters`: optional `fluid_subdomain` and `solid_subdomain`
///   (mesh material ids; by default the lowest id is the fluid and the highest
///   the solid), `degree` (displacement and pressure degree, default 1),
///   `pressure_degree` (overrides the pressure degree), `num_modes` (default
///   5), `tolerance` (eigensolver tolerance, default 1e-10), `max_iterations`
///   (eigensolver iterations, default 10000), `eigensolver` (`auto` by
///   default: the dense `lapack` solver, which resolves the whole spectrum
///   of the non-symmetric coupled pencil; `slepc` uses SLEPc's Krylov-Schur
///   shift-invert solver when deal.II is built with SLEPc) and
///   `output` (VTU path, defaults to the mesh path with a `.vtu` extension).
///
/// The element is `FESystem(FE_Q(dim) (degree), FE_Q(1) (pressure_degree))` on
/// hypercube meshes and the `FE_SimplexP` equivalent on simplex meshes; a mesh
/// may not mix both families, and hanging nodes are not supported (the
/// interface faces must match node to node).
///
/// Mesh coordinates are used as read. Use a mesh in metres with SI material
/// values for a consistent physical problem.
///
/// The written VTU contains, per mode, the displacement vector, the pressure,
/// and the interface quantities restricted to the interface degrees of
/// freedom (the pressure and the normal displacement `u . n_s`, zero
/// elsewhere), each normalized so that the pressure mode has a maximum
/// absolute value of one.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class VibroAcoustics : public SolverBackend {
public:
  VibroAcoustics() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Coupled eigenvalues `omega^2` of the last run(), ascending; the static
  /// uniform-pressure mode of a sealed cavity is omitted.
  const std::vector<double> &eigenvalues() const noexcept { return eigenvalues_; }

  /// Coupled eigenfrequencies `f = sqrt(omega^2) / (2 pi)` of the last run(),
  /// ascending, in Hz when the mesh is in metres.
  const std::vector<double> &frequencies() const noexcept { return frequencies_; }

  /// Eigensolver used by the last run(): "slepc-krylov-schur-shift-invert" or
  /// "lapack-dense".
  const std::string &eigensolver() const noexcept { return eigensolver_; }

  /// Interior faces between the fluid and the solid subdomain.
  unsigned int interface_faces() const noexcept { return interface_faces_; }

  /// Interface length (2d) / area (3d) in mesh units.
  double interface_measure() const noexcept { return interface_measure_; }

  /// Length-weighted mean pressure on the interface per mode, in Pa.
  const std::vector<double> &interface_pressure() const noexcept { return interface_pressure_; }

  /// Length-weighted mean normal displacement `u . n_s` on the interface per
  /// mode, in mesh length units.
  const std::vector<double> &interface_normal_displacement() const noexcept {
    return interface_normal_displacement_;
  }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  std::string eigensolver_;
  std::vector<double> eigenvalues_;
  std::vector<double> frequencies_;
  std::vector<double> interface_pressure_;
  std::vector<double> interface_normal_displacement_;
  unsigned int interface_faces_ = 0;
  double interface_measure_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
