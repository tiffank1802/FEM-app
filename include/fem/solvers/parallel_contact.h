#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/mpi.h>

#include <array>
#include <atomic>
#include <map>
#include <string>

namespace fem {

/// MPI-parallel frictionless contact mechanics solver for linear elasticity,
/// built on deal.II.
///
/// The contact formulation and the study vocabulary are identical to the
/// serial `ContactMechanics` backend (see `contact.h`): a mixed primal-dual
/// active set method in which every support point of the contact surface
/// carries a contact force unknown `t` and the saddle-point system
///   [ K  B^T ] [u]   [f ]
///   [ B   0  ] [t] = [g0]
/// is solved for the current active set, until the primal-dual criterion
/// `t - penalty * gap > 0` no longer changes the active set. The rigid plane
/// (one body) and node-to-surface two-body modes, the material vocabulary
/// (`domain` / `material_<id>` with `E` and `nu`), the boundary conditions
/// (`fixed`, `fixed-x/y/z`, `traction=<value>`, `contact`) and the solver
/// parameters (`degree`, `output`, `penalty`, `load_steps`,
/// `contact_tolerance`, `max_iterations`, `slave_material`) are the same.
/// Coulomb friction (`friction`) is only implemented by the serial backend
/// and is rejected here with an explanatory error.
///
/// Parallelization:
/// - The MSH file is read serially on rank 0 and distributed with
///   `parallel::fullydistributed::Triangulation` after a METIS partition of
///   the active cells. `parallel::fullydistributed` is used instead of
///   `parallel::distributed` because the fixtures are simplex meshes and the
///   p4est-based distributed triangulation only repartitions hypercube cells.
/// - Degrees of freedom are distributed (`DoFHandler` on the distributed
///   triangulation, `IndexSet` ownership, `AffineConstraints`); the
///   saddle-point system is a `PETScWrappers::MPI::SparseMatrix` with
///   `PETScWrappers::MPI::Vector`s.
/// - The contact support points are merged across ranks (areas and outward
///   normals are summed), so every rank holds the same global node and pair
///   list. The multiplier unknowns are owned by contiguous blocks of ranks,
///   the gap operator entries are exchanged through the PETSc matrix
///   assembly, and the gaps and multipliers are reduced over all ranks
///   before the active set is updated: every rank decides identically.
/// - The saddle-point system is factorized with MUMPS LU (PETSc direct
///   solver), like the parallel plasticity backend: the KKT matrix is
///   symmetric but indefinite, so a pivoting direct solver is used instead
///   of AMG/CG. The prototype-scale systems are small enough to factorize.
/// - The solution is written as a `.pvtu` master record plus one `.vtu`
///   piece per MPI rank, containing the displacement, the von Mises stress
///   and the contact pressure. The `output` solver parameter names the
///   master record; a `.vtu` extension is replaced by `.pvtu`, and rank `r`
///   writes `<name>_rank<r>.vtu`.
///
/// The `Study` is broadcast from rank 0, so it is sufficient for the root
/// process to hold a complete study. All ranks must call prepare() and run().
/// cancel() is observed at collective check points between assembly and
/// solve, not per cell (a per-cell check would need one reduction per cell).
///
/// Mesh coordinates are assumed to be in millimetres (MPa input), matching
/// the fixture unit. In 2d the model is plane strain.
template <int dim> class ParallelContact : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelContact(MPI_Comm communicator = MPI_COMM_WORLD);

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Active-set iterations accumulated over all load steps of the last
  /// run(). Identical on every rank.
  unsigned int contact_iterations() const noexcept { return contact_iterations_; }

  /// Smallest normal gap over the contact constraints after the last run()
  /// (mm); values below zero are penetrations. Identical on every rank.
  double minimum_gap() const noexcept { return minimum_gap_; }

  /// Total normal reaction transmitted through the contact after the last
  /// run(): force per unit thickness (N/mm) in 2d, force (N) in 3d.
  /// Identical on every rank.
  double contact_force() const noexcept { return contact_force_; }

  /// Largest contact pressure (MPa) after the last run().
  /// Identical on every rank.
  double maximum_contact_pressure() const noexcept { return maximum_contact_pressure_; }

  /// Net contact force on the body with material id @p material_id after the
  /// last run() (N/mm in 2d, N in 3d); zero when that body carries no contact.
  /// In two-body mode the resultants of the two bodies are equal and
  /// opposite.
  std::array<double, dim> contact_resultant(const unsigned int material_id) const {
    const auto found = contact_resultants_.find(material_id);
    return found == contact_resultants_.end() ? std::array<double, dim>{} : found->second;
  }

  /// Largest residual of the last solved saddle-point system (N or N/mm).
  double force_imbalance() const noexcept { return force_imbalance_; }

  /// Euclidean norm of the global displacement DoF vector of the last run().
  double displacement_l2_norm() const noexcept { return displacement_l2_norm_; }

  /// Material id of the slave contact surface (0 before run()).
  unsigned int slave_material() const noexcept { return slave_material_; }

  /// `.pvtu` master record written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  MPI_Comm communicator_ = MPI_COMM_WORLD;
  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int contact_iterations_ = 0;
  unsigned int slave_material_ = 0;
  double minimum_gap_ = 0.0;
  double contact_force_ = 0.0;
  double maximum_contact_pressure_ = 0.0;
  double force_imbalance_ = 0.0;
  double displacement_l2_norm_ = 0.0;
  std::map<unsigned int, std::array<double, dim>> contact_resultants_;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
