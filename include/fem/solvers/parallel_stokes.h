#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/function.h>
#include <deal.II/base/mpi.h>
#include <deal.II/base/quadrature.h>
#include <deal.II/distributed/fully_distributed_tria.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/fe/fe.h>
#include <deal.II/fe/mapping.h>
#include <deal.II/lac/petsc_vector.h>

#include <atomic>
#include <cstddef>
#include <memory>
#include <string>

namespace fem {

/// MPI-parallel steady incompressible Stokes solver built on deal.II.
///
/// Solves the saddle-point problem `-mu laplace(u) + grad(p) = f`,
/// `div(u) = 0` with the Taylor-Hood pair
/// `FESystem(FE_Q<dim>(degree)^dim, FE_Q<dim>(degree - 1))` on hypercube meshes
/// (quadrilaterals/hexahedra) and
/// `FESystem(FE_SimplexP<dim>(degree)^dim, FE_SimplexP<dim>(degree - 1))` on
/// simplex meshes (triangles/tetrahedra). A mesh may not mix both families.
/// The velocity degree defaults to 2 (Q2/Q1, the classical Taylor-Hood pair);
/// the pressure degree is one less.
///
/// The weak form and the study vocabulary are identical to the serial
/// `Stokes` backend (see `stokes.h`); keep the two parsers in sync:
/// - `materials["domain"]`: `dynamic_viscosity=<value>` (alias `mu`), parsed
///   with `MaterialCard` (a unit is converted to SI, a bare number is Pa s).
/// - `boundary_conditions`: `wall` (alias `no_slip`, `fixed`), `inlet[=<peak>]`
///   (parabolic inflow), `outlet` (pressure 0) or `pressure=<value>`.
///   Unlisted boundaries are no-slip walls. Without a pressure condition one
///   pressure degree of freedom is pinned to fix the gauge.
/// - `solver_parameters`: `degree` (default 2, minimum 2), `body_force`
///   (comma-separated components) and `output` (PVTU master record).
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
/// - Degrees of freedom use a distributed `DoFHandler`; Dirichlet conditions
///   (velocity walls/inlets, pressure outlets) and the pressure gauge are
///   imposed with `AffineConstraints`.
/// - The saddle-point system is assembled as a
///   `PETScWrappers::MPI::SparseMatrix` (symmetric indefinite,
///   `[A -B^T; -B 0]`) and solved with a direct parallel factorization,
///   `PETScWrappers::SparseDirectMUMPS` (MUMPS through PETSc, full LU
///   pivoting because the matrix is indefinite). This is a prototype-scale
///   choice: memory grows superlinearly, so the solver targets the small
///   meshes of the verification suite, not production runs.
/// - The solution is written as a `.pvtu` master record plus one `.vtu`
///   piece per MPI rank, containing the velocity (vector), the pressure and
///   the velocity magnitude. The `output` solver parameter names the master
///   record; a `.vtu` extension is replaced by `.pvtu`, and rank `r` writes
///   `<name>_rank<r>.vtu`.
///
/// The `Study` is broadcast from rank 0, so it is sufficient for the root
/// process to hold a complete study. All ranks must call prepare() and run().
/// cancel() is observed at collective check points between assembly and
/// solve, not per cell (a per-cell check would need one reduction per cell).
///
/// Mesh coordinates and material values are used as read: no length
/// conversion is applied, exactly as in the serial backend.
template <int dim> class ParallelStokes : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelStokes(MPI_Comm communicator = MPI_COMM_WORLD);

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Dynamic viscosity used by the last run(), in Pa s.
  double viscosity() const noexcept { return viscosity_; }

  /// Number of degrees of freedom (velocity + pressure), summed over ranks.
  std::size_t n_dofs() const noexcept { return n_dofs_; }

  /// L2 norm of the velocity field of the last run().
  double velocity_l2_norm() const noexcept { return velocity_l2_norm_; }

  /// L2 norm of the pressure field of the last run().
  double pressure_l2_norm() const noexcept { return pressure_l2_norm_; }

  /// L2 norm of the discrete divergence of the velocity field of the last
  /// run().
  double divergence_l2_norm() const noexcept { return divergence_l2_norm_; }

  /// Net outflow `integral u . n` over the boundaries marked `outlet` of the
  /// last run().
  double outflow() const noexcept { return outflow_; }

  /// `.pvtu` master record written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

  /// L2 error of the velocity of the last run() against @p exact_velocity,
  /// integrated on every rank over its locally owned cells and summed.
  ///
  /// Components `0..dim-1` of @p exact_velocity are compared with the
  /// velocity; any further component (the pressure slot of the Taylor-Hood
  /// system) is ignored. This is a verification aid for benchmarks whose
  /// exact solution is known: it mirrors the post-processing a serial
  /// harness does on `Stokes::solution()`, without exposing the distributed
  /// DoF numbering. Must be called collectively on the communicator of the
  /// backend after run() succeeded.
  double velocity_l2_error(const dealii::Function<dim> &exact_velocity) const;

private:
  void solve();

  MPI_Comm communicator_ = MPI_COMM_WORLD;
  Study study_;
  std::string status_ = "idle";
  std::string output_path_;

  // State of the last solve, kept alive for velocity_l2_error(). Declaration
  // order matters: the DoFHandler holds a pointer to the triangulation, so
  // the triangulation must be declared (and therefore destroyed) first.
  std::unique_ptr<dealii::parallel::fullydistributed::Triangulation<dim>> triangulation_;
  std::unique_ptr<dealii::Mapping<dim>> mapping_;
  std::unique_ptr<dealii::FiniteElement<dim>> fe_;
  std::unique_ptr<dealii::Quadrature<dim>> quadrature_;
  std::unique_ptr<dealii::DoFHandler<dim>> dof_handler_;
  dealii::PETScWrappers::MPI::Vector solution_;

  std::size_t n_dofs_ = 0;
  double viscosity_ = 0.0;
  double velocity_l2_norm_ = 0.0;
  double pressure_l2_norm_ = 0.0;
  double divergence_l2_norm_ = 0.0;
  double outflow_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
