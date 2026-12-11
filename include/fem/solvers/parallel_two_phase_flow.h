#pragma once

#include <fem/backends/solver_backend.h>
#include <fem/solvers/two_phase_flow.h>

#include <deal.II/base/mpi.h>
#include <deal.II/base/point.h>

#include <atomic>
#include <cstddef>
#include <string>
#include <vector>

namespace fem {

/// MPI-parallel two-phase (wetting / non-wetting) Darcy flow in porous media,
/// the distributed counterpart of `TwoPhaseFlow`.
///
/// The formulation is the serial IMPES splitting of `TwoPhaseFlow` (see
/// `two_phase_flow.h` for the equations and the Brooks-Corey material model):
/// per time step the mixed Darcy pressure/velocity problem is solved with the
/// mobility frozen at `S^n`, then the DG saturation transport is advanced
/// explicitly with an upwind flux and the capillary diffusion is treated
/// implicitly with a two-point face flux. The element pair is
/// `FE_RaviartThomas<dim>(0)` for the velocity, `FE_DGQ<dim>(0)` for the
/// pressure and `FE_DGQ<dim>(0)` for the saturation, on hypercube cells only
/// (`FE_RaviartThomas` is not available on simplex cells).
///
/// The study vocabulary is identical to the serial backend (`materials`,
/// `boundary_conditions`, `solver_parameters`), but boundary names are the
/// numeric ones of the mesh reader, `boundary_<id>`, because the distributed
/// triangulation carries no `MeshMeta` (the same convention as
/// `ParallelStokes` and `ParallelElasticity`).
///
/// Parallelization:
/// - Rank 0 reads the MSH file, METIS partitions the active cells and every
///   rank receives only its share of the mesh through
///   `parallel::fullydistributed::Triangulation` (not p4est, which only
///   repartitions hypercube cells). The `Study` is broadcast from rank 0.
/// - Two distributed `DoFHandler`s share the triangulation: the mixed
///   velocity/pressure system and the DG saturation. Their `IndexSet`s and
///   `AffineConstraints` (zero normal velocity on no-flow boundaries) are
///   distributed.
/// - The saddle-point matrix and the saturation matrix are assembled as
///   `PETScWrappers::MPI::SparseMatrix` and solved with MUMPS through PETSc
///   (`PETScWrappers::SparseDirectMUMPS`, full LU pivoting: the saddle point
///   is indefinite and the saturation matrix is SPD). This is a
///   prototype-scale choice, as in `ParallelStokes`: memory grows
///   superlinearly, so the solver targets the verification meshes.
/// - The CFL time step, the injected volume and the mass/norm diagnostics use
///   MPI reductions (`max`, `min`, `sum`); the saturation transport reads
///   neighbouring cell averages from a ghosted vector.
/// - The output is a `.pvtu` master record plus one `.vtu` piece per rank with
///   the velocity (vector), the pressure and the saturation.
///
/// The per-cell saturation samples are gathered on every rank (in
/// DoFHandler cell order, which is the distributed cell order, not sorted by
/// position), so tests can compare profiles across rank counts.
template <int dim> class ParallelTwoPhaseFlow : public SolverBackend {
public:
  /// Average saturation of one active cell, for post-processing and tests.
  struct CellSample {
    dealii::Point<dim> center;
    double saturation = 0.0;
  };

  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelTwoPhaseFlow(MPI_Comm communicator = MPI_COMM_WORLD);

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Material model used by the last run().
  const TwoPhaseMaterial &material() const noexcept { return material_; }

  /// Requested end time of the last run().
  double end_time() const noexcept { return end_time_; }

  /// Simulated time reached by the last run().
  double time() const noexcept { return time_; }

  /// Number of time steps of the last run().
  unsigned int time_steps() const noexcept { return time_steps_; }

  /// Volume of wetting fluid injected through inflow boundaries, reduced
  /// over all ranks.
  double injected_volume() const noexcept { return injected_volume_; }

  /// L2 norm of the Darcy velocity at the final time, reduced over ranks.
  double velocity_l2_norm() const noexcept { return velocity_l2_norm_; }

  /// L2 norm of the global pressure at the final time, reduced over ranks.
  double pressure_l2_norm() const noexcept { return pressure_l2_norm_; }

  /// L2 norm of the saturation at the final time, reduced over ranks.
  double saturation_l2_norm() const noexcept { return saturation_l2_norm_; }

  /// Integral of the saturation over the domain at the final time, reduced
  /// over ranks.
  double saturation_integral() const noexcept { return saturation_integral_; }

  /// Per-cell saturation averages at the final time, gathered from every rank
  /// on every rank (distributed cell order).
  const std::vector<CellSample> &saturation_samples() const noexcept { return saturation_samples_; }

  /// `.pvtu` master record written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  MPI_Comm communicator_ = MPI_COMM_WORLD;
  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  TwoPhaseMaterial material_;
  double end_time_ = 0.0;
  double time_ = 0.0;
  unsigned int time_steps_ = 0;
  double injected_volume_ = 0.0;
  double velocity_l2_norm_ = 0.0;
  double pressure_l2_norm_ = 0.0;
  double saturation_l2_norm_ = 0.0;
  double saturation_integral_ = 0.0;
  std::vector<CellSample> saturation_samples_;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
