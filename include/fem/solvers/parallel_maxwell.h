#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/mpi.h>

#include <atomic>
#include <string>
#include <vector>

namespace fem {

/// MPI-parallel Maxwell waveguide eigensolver built on deal.II.
///
/// Solves the same 2D TM waveguide/cavity eigenproblem as the serial
/// `Maxwell` backend (see `maxwell.h`): the out-of-plane electric field `E_z`
/// of a perfect-electric-conductor (PEC) waveguide satisfies
///
///     -Delta E_z = k_c^2 E_z,    E_z = 0 on the PEC walls,
///
/// the generalized eigenproblem `K x = k_c^2 M x` with the scalar Laplacian
/// stiffness `K` and the mass matrix `M`. The element is `FE_SimplexP<dim>` on
/// simplex meshes (triangles) and `FE_Q<dim>` on hypercube meshes
/// (quadrilaterals); a mesh may not mix both families. The 3D vector Maxwell
/// formulation with Nedelec elements is the next step and is rejected like in
/// the serial backend.
///
/// The study vocabulary is identical to the serial `Maxwell` backend:
/// - `materials["domain"]`: optional `"relative_permittivity=<value>"` (alias
///   `"eps_r"`) and `"relative_permeability=<value>"` (alias `"mu_r"`), several
///   entries separated by `;`. Values are parsed with `MaterialCard` as
///   dimensionless numbers (a bare number, `-` or `1`). A missing domain
///   material, or an entry without a property, defaults to `1` (vacuum);
///   unknown properties and non-positive values are rejected.
/// - `boundary_conditions`: not used. Every boundary is a PEC wall
///   (`E_z = 0`, homogeneous Dirichlet); a non-empty map is rejected.
/// - `solver_parameters`: optional `degree` (default 1), `num_modes` (default
///   6), `output` (PVTU path, defaults to the mesh path with a `.pvtu`
///   extension) and `eigensolver` (`auto` or `slepc`; the dense `lapack`
///   fallback of the serial backend is not available in parallel).
///
/// Mesh coordinates are used as read: `k_c` is in inverse mesh length units,
/// and `f_c = c k_c / (2 pi)` is in Hz only when the mesh length unit is the
/// metre. The speed of light is
/// `c = 1 / sqrt(eps_0 eps_r mu_0 mu_r)`, with `eps_0 = 8.8541878128e-12 F/m`
/// and `mu_0 = 4 pi 1e-7 H/m`; `eps_r`/`mu_r` enter only the cutoff frequency,
/// not the cutoff wavenumber.
///
/// Parallelization:
/// - The MSH file is read serially on rank 0 and distributed with
///   `parallel::fullydistributed::Triangulation` after a METIS partition of
///   the active cells. `parallel::fullydistributed` is used instead of
///   `parallel::distributed` because simplex fixtures cannot be repartitioned
///   by the p4est-based distributed triangulation.
/// - Degrees of freedom use a distributed `DoFHandler`; the PEC wall degrees
///   of freedom are eliminated with `AffineConstraints` and the remaining free
///   block is extracted with PETSc's `MatCreateSubMatrix`, so SLEPc only sees
///   the SPD pencil `K_ff x = k_c^2 M_ff x`.
/// - `K_ff` and `M_ff` are `PETScWrappers::MPI::SparseMatrix` objects solved
///   with SLEPc's Krylov-Schur (`EPS_KRYLOVSCHUR`) around a shift-invert
///   transformation at zero; the inner solve is PETSc's default `preonly` +
///   LU factorization (MUMPS or SuperLU_DIST on several ranks). A few extra
///   eigenpairs are requested internally to widen the Krylov basis (SLEPc
///   sizes it from the requested count); the extras are discarded and only the
///   lowest `num_modes` are reported.
/// - Every mode is written as a `.pvtu` master record plus one `.vtu` piece
///   per MPI rank, containing the electric field (`E_z_mode_<k>`, normalized to
///   a maximum absolute value of one) and the cutoff frequency
///   (`cutoff_frequency_Hz`). The `output` solver parameter names the master
///   record of mode 1; a `.vtu` extension is replaced by `.pvtu`, and mode `k`
///   (1-based) is written to `<stem>.mode_<k>.pvtu` with pieces
///   `<stem>.mode_<k>_rank<r>.vtu`.
///
/// The `Study` is broadcast from rank 0, so it is sufficient for the root
/// process to hold a complete study. All ranks must call prepare() and run().
/// cancel() is observed at collective check points between assembly and solve,
/// not per cell.
template <int dim> class ParallelMaxwell : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelMaxwell(MPI_Comm communicator = MPI_COMM_WORLD);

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

  /// Speed of light `c = 1 / sqrt(eps_0 eps_r mu_0 mu_r)` used by the last
  /// run(), in m/s.
  double speed_of_light() const noexcept { return speed_of_light_; }

  /// Eigensolver used by the last run(): "slepc-krylov-schur-shift-invert".
  const std::string &eigensolver() const noexcept { return eigensolver_; }

  /// PVTU master records written by the last run(), one per mode.
  const std::vector<std::string> &mode_output_paths() const noexcept { return mode_output_paths_; }

private:
  void solve();

  MPI_Comm communicator_ = MPI_COMM_WORLD;
  Study study_;
  std::string status_ = "idle";
  std::string eigensolver_;
  std::vector<double> eigenvalues_;
  std::vector<double> cutoff_wavenumbers_;
  std::vector<double> cutoff_frequencies_;
  std::vector<std::string> mode_output_paths_;
  double relative_permittivity_ = 0.0;
  double relative_permeability_ = 0.0;
  double speed_of_light_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
