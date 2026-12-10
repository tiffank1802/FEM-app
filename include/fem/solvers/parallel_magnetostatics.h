#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/mpi.h>

#include <atomic>
#include <string>

namespace fem {

/// MPI-parallel 2D magnetostatics solver built on deal.II.
///
/// Solves the out-of-plane vector-potential formulation
///
///     -div((1/mu) grad A_z) = J_z,    mu = mu_r * mu_0,
///
/// with `A_z = 0` on every boundary, i.e. the same physical model as the serial
/// `Magnetostatics` prototype (see `magnetostatics.h`). The scalar element is
/// `FE_SimplexP<dim>` on simplex meshes and `FE_Q<dim>` on hypercube meshes; a
/// mesh may not mix both families. The magnetic flux density is recovered as
/// `B = curl A`, which in 2D is `B = (dA_z/dy, -dA_z/dx)`, so `|B| = |grad A_z|`.
///
/// The study vocabulary is identical to the serial backend:
/// - `materials["domain"]`: optional `"relative_permeability=<value>"`, also
///   accepted as `"mu_r=<value>"`; default `1` (vacuum). Unknown properties and
///   non-positive relative permeabilities are rejected.
/// - `boundary_conditions`: not used by the prototype. `A_z = 0` is imposed on
///   every boundary and a non-empty map is rejected.
/// - `solver_parameters`: `current_density` (uniform `J_z`, required), and
///   optional `degree` (default 1), `output` (PVTU path, defaults to the mesh
///   path with a `.pvtu` extension), `max_iterations` (default 1000) and
///   `tolerance` (relative CG residual, default `1e-9`).
///
/// Mesh coordinates are used as read: `J_z`, `mu` and the mesh length must form
/// a consistent unit system (SI with a metre mesh: `A_z` in Wb/m, `B` in T).
///
/// Parallelization:
/// - Rank 0 reads the MSH file, the active cells are METIS partitioned and the
///   resulting description is broadcast into a
///   `parallel::fullydistributed::Triangulation`.
///   `parallel::fullydistributed` is used instead of `parallel::distributed`
///   because the fixtures are simplex meshes and p4est cannot repartition
///   non-hypercube cells.
/// - Degrees of freedom use a distributed `DoFHandler`; the linear system is a
///   `PETScWrappers::MPI::SparseMatrix` solved with CG and a BoomerAMG
///   preconditioner (ILU when PETSc was built without hypre).
/// - The solution is written as a `.pvtu` master record plus one `.vtu` piece
///   per MPI rank, containing the potential `A_z` and `B_magnitude = |B|`.
///   The `output` solver parameter names the master record; rank `r` writes
///   `<name>_rank<r>.vtu`.
///
/// The `Study` is broadcast from rank 0, so it is sufficient for the root
/// process to hold a complete study. All ranks must call prepare() and run().
/// cancel() is observed at collective check points, not per cell.
///
/// 3D is the next step (Nedelec curl-curl formulation), like in the serial
/// backend, so `ParallelMagnetostatics<3>::run()` throws a clear error.
template <int dim> class ParallelMagnetostatics : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelMagnetostatics(MPI_Comm communicator = MPI_COMM_WORLD);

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

  /// Euclidean norm of the global A_z DoF vector of the last run().
  double potential_l2_norm() const noexcept { return potential_l2_norm_; }

  /// Relative permeability used by the last run().
  double relative_permeability() const noexcept { return relative_permeability_; }

  /// Uniform current density `J_z` used by the last run().
  double current_density() const noexcept { return current_density_; }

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
  double potential_l2_norm_ = 0.0;
  double relative_permeability_ = 0.0;
  double current_density_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
