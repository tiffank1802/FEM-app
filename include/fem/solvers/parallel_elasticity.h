#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/mpi.h>

#include <atomic>
#include <string>

namespace fem {

/// MPI-parallel linear-elastic static structural solver built on deal.II.
///
/// The study vocabulary is identical to the serial `LinearElasticity` backend
/// (see `linear_elasticity.h`): material `domain` as `E=<value>;nu=<value>`
/// (MPa), boundary conditions `fixed`, `fixed-x/y/z` or `traction=<value>` by
/// boundary name, and the solver parameters `degree`, `output`,
/// `max_iterations` and `tolerance`.
///
/// Parallelization:
/// - The MSH file is read serially on rank 0 and distributed with
///   `parallel::fullydistributed::Triangulation` after a METIS partition of
///   the active cells. `parallel::fullydistributed` is used instead of
///   `parallel::distributed` because the fixtures are simplex meshes and the
///   p4est-based distributed triangulation only repartitions hypercube cells.
/// - Degrees of freedom use `parallel::distributed::DoFHandler`; the linear
///   system is a `PETScWrappers::MPI::SparseMatrix` solved with CG and a
///   BoomerAMG preconditioner (ILU when PETSc was built without hypre).
/// - The solution is written as a `.pvtu` master record plus one `.vtu` piece
///   per MPI rank, containing the displacement and the von Mises stress. The
///   `output` solver parameter names the master record; a `.vtu` extension is
///   replaced by `.pvtu`, and rank `r` writes `<name>_rank<r>.vtu`.
///
/// The `Study` is broadcast from rank 0, so it is sufficient for the root
/// process to hold a complete study. All ranks must call prepare() and run().
/// cancel() is observed at collective check points between assembly and solve,
/// not per cell (a per-cell check would need one reduction per cell).
///
/// Mesh coordinates are assumed to be in millimetres (MPa input), and the 2d
/// model is plane strain, exactly as in the serial backend.
template <int dim> class ParallelElasticity : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelElasticity(MPI_Comm communicator = MPI_COMM_WORLD);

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

  /// Euclidean norm of the global displacement DoF vector of the last run().
  double displacement_l2_norm() const noexcept { return displacement_l2_norm_; }

  /// `.pvtu` master record written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  MPI_Comm communicator_ = MPI_COMM_WORLD;
  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int iterations_ = 0;
  double initial_residual_ = 0.0;
  double final_residual_ = 0.0;
  double strain_energy_ = 0.0;
  double displacement_l2_norm_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
