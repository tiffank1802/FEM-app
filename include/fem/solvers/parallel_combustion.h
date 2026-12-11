#pragma once

#include <fem/backends/solver_backend.h>
#include <fem/solvers/combustion.h>

#include <deal.II/base/mpi.h>

#include <atomic>
#include <cstddef>
#include <string>
#include <vector>

namespace fem {

/// MPI-parallel one-step Arrhenius combustion solver built on deal.II.
///
/// Solves the same coupled advection-diffusion-reaction system as the serial
/// `Combustion` backend for the temperature `T` and the fuel mass fraction
/// `Y_f`:
///
///     dT/dt + u . grad(T) - div(alpha grad(T)) = Q omega
///     dY_f/dt + u . grad(Y_f) - div(D grad(Y_f)) = -omega
///     omega = A exp(-Ea / (R T)) Y_f Y_o
///
/// with the same `CombustionParameters`, the same SUPG stabilization
/// (`tau = 1 / sqrt((2|u|/h)^2 + (4 alpha/h^2)^2)`), backward Euler time
/// stepping and a Picard iteration on the chemistry source. The study
/// vocabulary (materials, boundary conditions, solver parameters) is identical
/// to the serial backend; see `combustion.h`.
///
/// Parallelization:
/// - Rank 0 reads the MSH file, the active cells are METIS-partitioned and the
///   mesh is distributed with `parallel::fullydistributed::Triangulation`
///   (`fullydistributed` instead of the p4est-based `parallel::distributed`
///   because the fixtures include simplex meshes). The `Study` is broadcast
///   from rank 0.
/// - Degrees of freedom use a distributed `DoFHandler` and `IndexSet`s; the
///   Dirichlet data lives in distributed `AffineConstraints`.
/// - The transport matrices and the implicit operators are
///   `PETScWrappers::MPI::SparseMatrix` objects, the linear solves use GMRES
///   with a BoomerAMG preconditioner (ILU when PETSc was built without hypre).
///   The condensed system matrices are assembled directly with
///   `AffineConstraints::distribute_local_to_global`; the Dirichlet correction
///   `A g` is applied through the uncondensed operator.
/// - All global quantities (temperature and fuel maxima of the history, L2
///   norms, Picard increments, reaction-rate integral) are MPI reductions, so
///   every rank reaches the same Picard decisions.
/// - Boundary names are the numeric ones of the mesh reader, `boundary_<id>`,
///   like `ParallelHeatTransfer` (the distributed triangulation carries no
///   `MeshMeta`).
/// - The solution is written as a `.pvtu` master record plus one `.vtu` piece
///   per MPI rank, containing the temperature, the fuel mass fraction and the
///   nodal reaction rate. The `output` solver parameter names the master
///   record; a `.vtu` extension is replaced by `.pvtu`, and rank `r` writes
///   `<name>_rank<r>.vtu`.
///
/// All ranks must call prepare() and run(). cancel() is observed at collective
/// check points between time steps, not per cell (a per-cell check would need
/// one reduction per cell).
template <int dim> class ParallelCombustion : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelCombustion(MPI_Comm communicator = MPI_COMM_WORLD);

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Parameters parsed by the last prepare().
  const CombustionParameters &parameters() const noexcept { return parameters_; }

  /// Time of every recorded step of the last run(), s.
  const std::vector<double> &time_history() const noexcept { return time_history_; }

  /// Maximum nodal temperature after every time step of the last run(), K
  /// (global maximum over all ranks).
  const std::vector<double> &temperature_history() const noexcept { return temperature_history_; }

  /// Maximum nodal fuel mass fraction after every time step of the last run()
  /// (global maximum over all ranks).
  const std::vector<double> &fuel_history() const noexcept { return fuel_history_; }

  /// Number of time steps of the last run().
  std::size_t time_steps() const noexcept { return time_history_.size(); }

  /// Global L2 norm of the temperature DoF vector at the end of the last
  /// run().
  double temperature_l2_norm() const noexcept { return temperature_l2_norm_; }

  /// Global L2 norm of the fuel DoF vector at the end of the last run().
  double fuel_l2_norm() const noexcept { return fuel_l2_norm_; }

  /// Domain integral of the volumetric reaction rate at the end of the last
  /// run(), 1/s (global sum over all ranks).
  double reaction_rate_integral() const noexcept { return reaction_rate_integral_; }

  /// Largest number of GMRES iterations of any linear solve of the last
  /// run().
  unsigned int linear_iterations() const noexcept { return linear_iterations_; }

  /// `.pvtu` master record written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  MPI_Comm communicator_ = MPI_COMM_WORLD;
  CombustionParameters parameters_;
  Study study_;
  bool prepared_ = false;
  std::string status_ = "idle";
  std::string output_path_;
  std::vector<double> time_history_;
  std::vector<double> temperature_history_;
  std::vector<double> fuel_history_;
  double temperature_l2_norm_ = 0.0;
  double fuel_l2_norm_ = 0.0;
  double reaction_rate_integral_ = 0.0;
  unsigned int linear_iterations_ = 0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
