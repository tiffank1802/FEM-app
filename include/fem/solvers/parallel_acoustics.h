#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/mpi.h>

#include <atomic>
#include <string>
#include <vector>

namespace fem {

/// MPI-parallel acoustic Helmholtz cavity eigensolver built on deal.II.
///
/// Solves the undamped closed-cavity eigenproblem `-Delta p = k^2 p` with
/// pressure-release walls (`p = 0`, homogeneous Dirichlet) on every boundary,
/// as the generalized eigenproblem `K x = k^2 M x` with the scalar Laplacian
/// stiffness `K` and the mass matrix `M`. The element is `FE_SimplexP<dim>` on
/// simplex meshes (triangles/tetrahedra) and `FE_Q<dim>` on hypercube meshes
/// (quadrilaterals/hexahedra). A mesh may not mix both families.
///
/// The study vocabulary is identical to the serial `Acoustics` backend (see
/// `acoustics.h`):
/// - `materials["domain"]`: optional `"speed_of_sound=<value>"`, also accepted
///   as `"c=<value>"`; several entries are separated by `;`. The speed of
///   sound is given in m/s: a bare number or an explicit `m/s` unit. A missing
///   domain material, or an entry without a speed, defaults to `343 m/s` (air
///   at 20 degrees Celsius); unknown properties and non-positive speeds are
///   rejected.
/// - `boundary_conditions`: not used. Every boundary is a Dirichlet wall; a
///   non-empty map is rejected.
/// - `solver_parameters`: optional `degree` (default 1), `num_modes` (default
///   6), `output` (PVTU path, defaults to the mesh path with a `.pvtu`
///   extension) and `eigensolver` (`auto` or `slepc`; the dense `lapack`
///   fallback of the serial backend is not available in parallel).
///
/// Mesh coordinates are used as read: `k = sqrt(eigenvalue)` is in inverse
/// mesh length units and `f = k c / (2 pi)` is in Hz only when the mesh length
/// unit is the metre (`c` is always in m/s). Eigenvalues `k^2` do not depend on
/// `c`.
///
/// Parallelization:
/// - The MSH file is read serially on rank 0 and distributed with
///   `parallel::fullydistributed::Triangulation` after a METIS partition of
///   the active cells. `parallel::fullydistributed` is used instead of
///   `parallel::distributed` because simplex fixtures cannot be repartitioned
///   by the p4est-based distributed triangulation.
/// - Degrees of freedom use a distributed `DoFHandler`; the Dirichlet wall
///   degrees of freedom are eliminated with `AffineConstraints` and the
///   remaining free block is extracted with PETSc's `MatCreateSubMatrix`, so
///   SLEPc only sees the SPD pencil `K_ff x = k^2 M_ff x`.
/// - `K_ff` and `M_ff` are `PETScWrappers::MPI::SparseMatrix` objects solved
///   with SLEPc's Krylov-Schur (`EPS_KRYLOVSCHUR`) around a shift-invert
///   transformation at zero; the inner solve is PETSc's default `preonly` +
///   LU factorization (MUMPS or SuperLU_DIST on several ranks). A few extra
///   eigenpairs are requested internally to widen the Krylov basis (SLEPc
///   sizes it from the requested count); the extras are discarded and only the
///   lowest `num_modes` are reported.
/// - Every mode is written as a `.pvtu` master record plus one `.vtu` piece
///   per MPI rank, containing the pressure field (`pressure_mode_<k>`,
///   normalized to a maximum absolute value of one) and the mode frequency
///   (`frequency_Hz`). The `output` solver parameter names the master record
///   of mode 1; a `.vtu` extension is replaced by `.pvtu`, and mode `k`
///   (1-based) is written to `<stem>.mode_<k>.pvtu` with pieces
///   `<stem>.mode_<k>_rank<r>.vtu`.
///
/// The `Study` is broadcast from rank 0, so it is sufficient for the root
/// process to hold a complete study. All ranks must call prepare() and run().
/// cancel() is observed at collective check points between assembly and solve,
/// not per cell.
template <int dim> class ParallelAcoustics : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelAcoustics(MPI_Comm communicator = MPI_COMM_WORLD);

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

  /// Eigensolver used by the last run():
  /// "slepc-krylov-schur-shift-invert".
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
  std::vector<double> wavenumbers_;
  std::vector<double> frequencies_;
  std::vector<std::string> mode_output_paths_;
  double speed_of_sound_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
