#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/mpi.h>

#include <atomic>
#include <string>
#include <vector>

namespace fem {

/// MPI-parallel free-vibration (modal) analysis solver built on deal.II.
///
/// Solves the generalized eigenproblem `K x = lambda M x` for the lowest modes
/// of the linear-elastic structure described by the study. The element is
/// `FESystem<dim>(fe, dim)` with `fe` equal to `FE_SimplexP<dim>` on simplex
/// meshes (triangles/tetrahedra) and `FE_Q<dim>` on hypercube meshes
/// (quadrilaterals/hexahedra). A mesh may not mix both families.
///
/// The study vocabulary is identical to the serial `ModalAnalysis` backend
/// (see `modal_analysis.h`):
/// - `materials["domain"]`: `"E=<value>;nu=<value>;rho=<value>"`, `E` in MPa,
///   `rho` in t/mm^3 (all keys optional, steel defaults). Unknown keys and
///   out-of-range values are rejected.
/// - `boundary_conditions`: keys are boundary names, values are `fixed`,
///   `fixed-x`, `fixed-y` or `fixed-z`; a modal study has no load, so
///   `traction=<value>` is rejected. At least one fixed boundary is required.
/// - `solver_parameters`: optional `num_modes` (default 6), `degree` (default
///   1), `output` (PVTU path) and `tolerance` (default `1e-8`).
///
/// Because the distributed triangulation carries no `MeshMeta`, boundary
/// names are the numeric ones of the mesh reader, `boundary_<id>` (the same
/// convention as `ParallelElasticity`).
///
/// Parallelization:
/// - The MSH file is read serially on rank 0 and distributed with
///   `parallel::fullydistributed::Triangulation` after a METIS partition of
///   the active cells. `parallel::fullydistributed` is used instead of
///   `parallel::distributed` because the fixtures are simplex meshes and the
///   p4est-based distributed triangulation only repartitions hypercube cells.
/// - Degrees of freedom use a distributed `DoFHandler`; the fixed degrees of
///   freedom are eliminated with `AffineConstraints` and the remaining free
///   block is extracted with PETSc's `MatCreateSubMatrix`, so SLEPc only sees
///   the SPD pencil `K_ff x = lambda M_ff x`.
/// - `K_ff` and `M_ff` are `PETScWrappers::MPI::SparseMatrix` objects solved
///   with SLEPc's Krylov-Schur (`EPS_KRYLOVSCHUR`) around a shift-invert
///   transformation at zero; the shift-invert inner solve is PETSc's default
///   `preonly` + LU factorization (MUMPS or SuperLU_DIST on several ranks).
///   A few eigenpairs beyond `num_modes` are requested internally to widen the
///   Krylov basis (SLEPc sizes it from the requested count); the extra modes
///   are discarded and only the lowest `num_modes` are reported.
/// - Every mode is written as a `.pvtu` master record plus one `.vtu` piece
///   per MPI rank, containing the displacement field and the mode frequency.
///   The `output` solver parameter names the master record of mode 1; a
///   `.vtu` extension is replaced by `.pvtu`, and mode `k` (1-based) is
///   written to `<stem>.mode_<k>.pvtu` with pieces
///   `<stem>.mode_<k>_rank<r>.vtu`.
///
/// The `Study` is broadcast from rank 0, so it is sufficient for the root
/// process to hold a complete study. All ranks must call prepare() and run().
/// cancel() is observed at collective check points between assembly and solve,
/// not per cell (a per-cell check would need one reduction per cell).
template <int dim> class ParallelModalAnalysis : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelModalAnalysis(MPI_Comm communicator = MPI_COMM_WORLD);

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

  /// PVTU master records written by the last run(), one per mode.
  const std::vector<std::string> &mode_output_paths() const noexcept { return mode_output_paths_; }

  /// Name of the eigensolver used by the last run().
  const std::string &eigensolver() const noexcept { return eigensolver_; }

private:
  void solve();

  MPI_Comm communicator_ = MPI_COMM_WORLD;
  Study study_;
  std::string status_ = "idle";
  std::string eigensolver_;
  std::vector<double> eigenvalues_;
  std::vector<double> frequencies_;
  std::vector<std::string> mode_output_paths_;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
