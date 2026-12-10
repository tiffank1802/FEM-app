#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/mpi.h>

#include <atomic>
#include <string>

namespace fem {

/// MPI-parallel conjugate heat transfer solver built on deal.II.
///
/// Solves the same partitioned Dirichlet-Neumann problem as the serial
/// `ConjugateHeatTransfer` backend (see `conjugate_heat_transfer.h`):
/// - Fluid flow: incompressible Stokes, Taylor-Hood
///   `FESystem(FE_Q<dim>(degree)^dim, FE_Q<dim>(degree - 1))`, solved once.
/// - Fluid energy: steady advection-diffusion with SUPG stabilization and
///   `FE_Q(1)` temperature.
/// - Solid energy: steady conduction `-div(k_s grad(T)) = 0`, `FE_Q(1)`.
/// - Coupling: the solid is solved with the interface temperature as Dirichlet
///   data, its normal heat flux is transferred to the fluid as a Neumann load,
///   and the fluid interface temperature is compared with the imposed one.
///   The update is relaxed (Aitken or a fixed factor) and the loop stops when
///   `||T_fluid - T_interface|| / ||T_fluid||` is below the tolerance.
///
/// The study vocabulary is identical to the serial backend:
/// `materials["fluid"]` (`dynamic_viscosity`/`mu`, optional
/// `thermal_conductivity`/`k`), `materials["solid"]` (optional
/// `thermal_conductivity`/`k`), the boundary conditions (`wall`, `inlet`,
/// `outlet`, `pressure`, `temperature`/`heated`, `flux`, solid `fixed`) and the
/// `solver_parameters` (`fluid_subdomain`, `solid_subdomain`, `degree`,
/// `inflow`, `inlet_temperature`, `max_coupling_iterations`, `tolerance`,
/// `relaxation`, `relaxation_factor`, `max_linear_iterations`, `output`).
/// See `conjugate_heat_transfer.h` for the full description.
///
/// Because the distributed triangulation carries no `MeshMeta`, boundary names
/// are the numeric ones of the mesh reader, `boundary_<id>` (the same
/// convention as `ParallelStokes`).
///
/// Parallelization:
/// - Rank 0 reads the MSH file, extracts the fluid and the solid subdomain
///   (the interface becomes a fresh boundary id, as in the serial backend) and
///   partitions each submesh with METIS. Both submeshes are distributed with
///   `parallel::fullydistributed::Triangulation`; the `Study` is broadcast
///   from rank 0.
/// - Degrees of freedom use distributed `DoFHandler`s; Dirichlet conditions,
///   the pressure gauge and the inactive blocks of the mixed FESystem are
///   imposed with `AffineConstraints`.
/// - The interface fields (temperature per vertex, heat flux per face
///   quadrature point) are exchanged between the fluid and the solid ranks
///   with global reductions: vertex values are summed and counted over ranks,
///   the face fluxes are gathered, and the interface heat flow is an MPI sum.
///   The interface is small (a curve in 2D), so the coupled fields are
///   replicated on every rank, exactly like the serial implementation. The
///   interface residual is a global reduction: every rank contributes only the
///   vertices it evaluated, weighted by the final vertex count.
/// - The Stokes saddle-point system is assembled as a
///   `PETScWrappers::MPI::SparseMatrix` and solved with a direct parallel
///   factorization, `PETScWrappers::SparseDirectMUMPS` (MUMPS through PETSc,
///   full LU pivoting because the matrix is indefinite). The energy and solid
///   conduction systems are also solved directly with MUMPS, so every
///   coupling iteration is a factorization: a prototype-scale choice for the
///   small verification meshes, where `max_linear_iterations` is accepted for
///   vocabulary compatibility but not used.
/// - The fluid solution is written as a `.pvtu` master record plus one `.vtu`
///   piece per MPI rank with the velocity (vector), the pressure and the
///   temperature; the solid temperature is written next to it with a `_solid`
///   suffix. The `output` solver parameter names the fluid master record; a
///   `.vtu` extension is replaced by `.pvtu`, and rank `r` writes
///   `<name>_rank<r>.vtu`.
///
/// All ranks must call prepare() and run(). cancel() is observed at collective
/// check points between coupling iterations, not per cell. Run with
/// `mpiexec -n <ranks>`; no extra flag is required (see the test
/// `tests/test_mpi_cht.cc`).
template <int dim> class ParallelConjugateHeatTransfer : public SolverBackend {
public:
  /// @p communicator must remain valid for the lifetime of the backend.
  explicit ParallelConjugateHeatTransfer(MPI_Comm communicator = MPI_COMM_WORLD);

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Interface (Gauss-Seidel) iterations of the last run().
  unsigned int coupling_iterations() const noexcept { return coupling_iterations_; }

  /// Relative interface residual `||T_fluid - T_interface|| / ||T_fluid||`
  /// of the last coupling iteration of the last run().
  double coupling_residual() const noexcept { return coupling_residual_; }

  /// Largest absolute interface temperature jump `max |T_fluid - T_interface|`
  /// after the last fluid solve, in K.
  double interface_temperature_jump() const noexcept { return interface_temperature_jump_; }

  /// Length-weighted mean interface temperature at convergence, in K,
  /// reduced over ranks.
  double mean_interface_temperature() const noexcept { return mean_interface_temperature_; }

  /// Heat flow from the solid into the fluid across the interface,
  /// `integral -k_s grad(T_s) . n_s`, in W per unit depth, reduced over ranks.
  double interface_heat_flow() const noexcept { return interface_heat_flow_; }

  /// The same heat flow recovered from the fluid side,
  /// `integral k_f grad(T_f) . n_f`, in W per unit depth, reduced over ranks.
  double fluid_interface_heat_flow() const noexcept { return fluid_interface_heat_flow_; }

  /// Relative mismatch of the two interface heat flows,
  /// `|fluid - solid| / max(|solid|, eps)`.
  double interface_flux_residual() const noexcept { return interface_flux_residual_; }

  /// Euclidean norm of the global fluid temperature DoF vector of the last
  /// run() (the inactive Stokes entries are zero), for cross-backend
  /// verification.
  double temperature_l2_norm() const noexcept { return temperature_l2_norm_; }

  /// L2 norm of the fluid velocity field of the last Stokes solve.
  double velocity_l2_norm() const noexcept { return velocity_l2_norm_; }

  /// L2 norm of the fluid pressure field of the last Stokes solve.
  double pressure_l2_norm() const noexcept { return pressure_l2_norm_; }

  /// Net outflow over the boundaries marked `outlet`, from the Stokes solve.
  double outflow() const noexcept { return outflow_; }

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
  double interface_temperature_jump_ = 0.0;
  double mean_interface_temperature_ = 0.0;
  double interface_heat_flow_ = 0.0;
  double fluid_interface_heat_flow_ = 0.0;
  double interface_flux_residual_ = 0.0;
  double temperature_l2_norm_ = 0.0;
  double velocity_l2_norm_ = 0.0;
  double pressure_l2_norm_ = 0.0;
  double outflow_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
