#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/mpi.h>

#include <atomic>
#include <string>

namespace fem {

/// MPI-parallel steady-state heat conduction solver built on deal.II.
///
/// Solves `-div(k grad T) = 0` with `FE_SimplexP<dim>` on simplex meshes
/// (triangles/tetrahedra) and `FE_Q<dim>` on hypercube meshes
/// (quadrilaterals/hexahedra). A mesh may not mix both families.
///
/// The study vocabulary is identical to the serial `HeatTransfer` backend
/// (see `heat_transfer.h`):
/// - `materials["domain"]`: optional `"thermal_conductivity=<value>"`, also
///   accepted as `"k=<value>"`; several entries are separated by `;`. Values
///   are parsed with `MaterialCard`: a value with a unit is converted to SI
///   (`W/m/K`, e.g. `"2.5 W/m/K"`), a bare number is taken as `W/m/K`. A
///   missing domain material, or a card without a conductivity, defaults to
///   `1.0 W/m/K`; unknown properties and non-positive conductivities are
///   rejected.
/// - `boundary_conditions`: keys are boundary names, values are `fixed`
///   (temperature 0), `temperature=<value>` (Dirichlet temperature in K) or
///   `flux=<value>` (uniform normal heat flux in W/m^2, Neumann). Unlisted
///   boundaries are insulated (zero flux). At least one Dirichlet boundary is
///   required, otherwise the steady problem has no unique solution.
/// - `solver_parameters`: optional `degree` (default 1), `output` (PVTU path,
///   defaults to the mesh path with a `.pvtu` extension), `max_iterations`
///   (default 1000) and `tolerance` (relative CG residual, default `1e-9`).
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
/// - Degrees of freedom use a distributed `DoFHandler`; the linear system is a
///   `PETScWrappers::MPI::SparseMatrix` solved with CG and a BoomerAMG
///   preconditioner (ILU when PETSc was built without hypre).
/// - The solution is written as a `.pvtu` master record plus one `.vtu` piece
///   per MPI rank, containing the temperature. The `output` solver parameter
///   names the master record; a `.vtu` extension is replaced by `.pvtu`, and
///   rank `r` writes `<name>_rank<r>.vtu`.
///
/// The `Study` is broadcast from rank 0, so it is sufficient for the root
/// process to hold a complete study. All ranks must call prepare() and run().
/// cancel() is observed at collective check points between assembly and solve,
/// not per cell (a per-cell check would need one reduction per cell).
///
/// Mesh coordinates are used as read, like in the serial backend: with the
/// millimetre fixtures and `k` in `W/m/K`, a flux in `W/m^2` produces a
/// temperature gradient in `K/mm`.
template <int dim> class ParallelHeatTransfer : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelHeatTransfer(MPI_Comm communicator = MPI_COMM_WORLD);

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

  /// Euclidean norm of the global temperature DoF vector of the last run().
  double temperature_l2_norm() const noexcept { return temperature_l2_norm_; }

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
  double temperature_l2_norm_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
