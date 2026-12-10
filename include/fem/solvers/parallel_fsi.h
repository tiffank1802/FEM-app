#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/mpi.h>

#include <atomic>
#include <string>

namespace fem {

/// MPI-parallel partitioned fluid-structure interaction solver built on deal.II.
///
/// Solves the same coupled problem as the serial `FluidStructureInteraction`
/// backend (see `fsi.h`):
/// - Fluid: incompressible Stokes, Taylor-Hood
///   `FESystem(FE_Q<dim>(degree)^dim, FE_Q<dim>(degree - 1))`, no-slip on the
///   interface.
/// - Solid: linear elasticity, `FESystem(FE_Q<dim>(1)^dim)`, plane strain in 2d,
///   loaded by the fluid traction `sigma_f . n_s` on the interface.
/// - Coupling: the interface displacement feeds a Laplace-smoothed mesh motion
///   of the fluid domain, the fluid traction is transferred to the solid and
///   the solid interface displacement closes the loop. The fixed-point
///   iteration uses Aitken dynamic relaxation (or a fixed factor) and stops
///   when the relative interface increment is below the tolerance.
///
/// The study vocabulary is identical to the serial backend: `materials["fluid"]`
/// (`dynamic_viscosity`/`mu`), `materials["solid"]` (`E`, `nu`, `rho`), the
/// boundary conditions (`wall`, `inlet[=<peak>]`, `outlet`, `pressure=<value>`,
/// solid `fixed`/`fixed-x`/`fixed-y`) and the `solver_parameters`
/// (`fluid_subdomain`, `solid_subdomain`, `degree`, `inflow`,
/// `max_coupling_iterations`, `tolerance`, `relaxation`, `relaxation_factor`,
/// `output`). See `fsi.h` for the full description.
///
/// Because the distributed triangulations carry no `MeshMeta`, boundary names
/// are the numeric ones of the mesh reader, `boundary_<id>` (the same
/// convention as `ParallelStokes`).
///
/// Parallelization:
/// - Rank 0 reads the MSH file, extracts the fluid and the solid subdomain (the
///   interface becomes a fresh boundary id, as in the serial backend) and
///   partitions each submesh with METIS. Both submeshes are distributed with
///   `parallel::fullydistributed::Triangulation`; the `Study` is broadcast from
///   rank 0.
/// - Degrees of freedom use distributed `DoFHandler`s; the fluid Stokes
///   saddle-point system, the solid stiffness matrix and the mesh-motion
///   Laplace system are assembled as `PETScWrappers::MPI::SparseMatrix` objects
///   and solved with a direct parallel factorization,
///   `PETScWrappers::SparseDirectMUMPS` (MUMPS through PETSc, full LU pivoting
///   because the Stokes matrix is indefinite). This is a prototype-scale
///   choice: memory grows superlinearly, so the solver targets the small
///   meshes of the verification suite, not production runs.
/// - The interface fields (displacement per vertex, fluid traction per face
///   quadrature point) are exchanged between the fluid and the solid ranks
///   with MPI reductions: vertex values are summed and counted over ranks,
///   the tractions are gathered, and the coupling residual is a partitioned
///   global reduction. The interface is small (a curve in 2d), so the coupled
///   fields are replicated on every rank, exactly like the serial
///   implementation.
/// - The fluid mesh moves with the interface displacement: the Laplace
///   smoothing is solved in parallel, the vertices of the locally owned cells
///   are updated and `TriangulationBase::communicate_locally_moved_vertices()`
///   makes shared vertices consistent across ranks.
/// - The fluid solution is written as a `.pvtu` master record plus one `.vtu`
///   piece per MPI rank with the velocity (vector) and the pressure; the solid
///   displacement is written next to it with a `_solid` suffix. The `output`
///   solver parameter names the fluid master record; a `.vtu` extension is
///   replaced by `.pvtu`, and rank `r` writes `<name>_rank<r>.vtu`.
///
/// All ranks must call prepare() and run(). cancel() is observed at collective
/// check points between coupling iterations, not per cell. Run with
/// `mpiexec -n <ranks>`; no extra flag is required (see the test
/// `tests/test_mpi_fsi.cc`).
template <int dim> class ParallelFSI : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelFSI(MPI_Comm communicator = MPI_COMM_WORLD);

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Coupling sub-iterations of the last run().
  unsigned int coupling_iterations() const noexcept { return coupling_iterations_; }

  /// Relative interface residual `||d_solid - d_fluid|| / ||d_solid||` of the
  /// last coupling iteration of the last run().
  double coupling_residual() const noexcept { return coupling_residual_; }

  /// Largest interface displacement norm at convergence, in mesh units.
  double interface_displacement() const noexcept { return interface_displacement_; }

  /// L2 norm of the fluid velocity of the last fluid solve.
  double fluid_velocity_l2_norm() const noexcept { return velocity_l2_norm_; }

  /// L2 norm of the fluid pressure of the last fluid solve.
  double fluid_pressure_l2_norm() const noexcept { return pressure_l2_norm_; }

  /// Net outflow over the boundaries marked `outlet`, from the last fluid solve.
  double outflow() const noexcept { return outflow_; }

  /// Strain energy `1/2 d^T K d` of the solid at convergence.
  double solid_strain_energy() const noexcept { return strain_energy_; }

  /// Fluid `.pvtu` master record written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

  /// Solid `.pvtu` master record written by the last run().
  const std::string &solid_output_path() const noexcept { return solid_output_path_; }

private:
  void solve();

  MPI_Comm communicator_ = MPI_COMM_WORLD;
  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  std::string solid_output_path_;
  unsigned int coupling_iterations_ = 0;
  double coupling_residual_ = 0.0;
  double interface_displacement_ = 0.0;
  double velocity_l2_norm_ = 0.0;
  double pressure_l2_norm_ = 0.0;
  double outflow_ = 0.0;
  double strain_energy_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
