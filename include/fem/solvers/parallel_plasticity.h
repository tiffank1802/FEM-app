#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/mpi.h>

#include <atomic>
#include <string>

namespace fem {

/// MPI-parallel small-strain J2 (von Mises) plasticity solver with isotropic
/// hardening, built on deal.II.
///
/// The constitutive model and the study vocabulary are identical to the
/// serial `Plasticity` backend (see `plasticity.h`): material `domain` as
/// `E=<value>;nu=<value>;yield_stress=<value>;hardening=<value>` (MPa),
/// boundary conditions `fixed`, `fixed-x/y/z` or `traction=<value>` by
/// boundary name, and the solver parameters `degree`, `output`, `load_steps`,
/// `max_iterations` and `tolerance`.
///
/// Parallelization:
/// - The MSH file is read serially on rank 0 and distributed with
///   `parallel::fullydistributed::Triangulation` after a METIS partition of
///   the active cells. `parallel::fullydistributed` is used instead of
///   `parallel::distributed` because the fixtures are simplex meshes and the
///   p4est-based distributed triangulation only repartitions hypercube cells.
/// - Degrees of freedom are distributed (`DoFHandler` on the distributed
///   triangulation, `IndexSet` ownership, `AffineConstraints`); the residual
///   and the tangent are assembled as `PETScWrappers::MPI::SparseMatrix` /
///   `PETScWrappers::MPI::Vector`.
/// - Newton-Raphson runs in parallel: every rank assembles its locally owned
///   cells, the global residual norm is the convergence measure, and the
///   linearized system is solved with MUMPS LU (PETSc direct solver) using the
///   algorithmic (consistent) tangent of the return mapping. The tangent is
///   only guaranteed to be symmetric, not positive definite, so a direct
///   factorization is used instead of AMG/CG.
/// - The quadrature-point history (plastic strain and equivalent plastic
///   strain) is stored per locally owned cell and committed after each
///   converged load step, exactly like the serial backend.
/// - The solution is written as a `.pvtu` master record plus one `.vtu` piece
///   per MPI rank, containing the displacement, the von Mises stress and the
///   equivalent plastic strain. The `output` solver parameter names the master
///   record; a `.vtu` extension is replaced by `.pvtu`, and rank `r` writes
///   `<name>_rank<r>.vtu`.
///
/// The `Study` is broadcast from rank 0, so it is sufficient for the root
/// process to hold a complete study. All ranks must call prepare() and run().
/// cancel() is observed at collective check points between assembly and
/// solve, not per cell (a per-cell check would need one reduction per cell).
///
/// Mesh coordinates are assumed to be in millimetres (MPa input). The backend
/// targets 3d solid elements and is explicitly instantiated for `dim = 3`.
template <int dim> class ParallelPlasticity : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelPlasticity(MPI_Comm communicator = MPI_COMM_WORLD);

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Newton iterations accumulated over all load steps of the last run().
  /// Identical on every rank.
  unsigned int newton_iterations() const noexcept { return newton_iterations_; }

  /// Largest equivalent plastic strain at any quadrature point after the last
  /// run(), reduced over all ranks (zero while the whole model stayed below
  /// yield).
  double max_equivalent_plastic_strain() const noexcept { return max_equivalent_plastic_strain_; }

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
  unsigned int newton_iterations_ = 0;
  double max_equivalent_plastic_strain_ = 0.0;
  double displacement_l2_norm_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
