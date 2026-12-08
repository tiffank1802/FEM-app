#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <cstddef>
#include <string>

namespace fem {

/// Partitioned fluid-structure interaction prototype built on deal.II.
///
/// One 2D study couples a Stokes fluid and a linear-elastic solid across a
/// shared interface. The mesh holds both subdomains as separate material
/// regions (Gmsh physical surfaces); the interface is the set of interior
/// faces between them and is detected automatically, so it needs no boundary
/// name.
///
/// Formulation (steady, small displacement):
/// - Fluid: incompressible Stokes, Taylor-Hood `FESystem(FE_Q<dim>(degree)^dim,
///   FE_Q<dim>(degree - 1))`, no-slip on the interface.
/// - Solid: linear elasticity, `FESystem(FE_Q<dim>(1)^dim)`, plane strain in
///   2d, loaded by the fluid traction `sigma_f . n_s` on the interface.
/// - Coupling: the interface displacement `d` feeds a Laplace-smoothed mesh
///   motion of the fluid domain; the fluid traction is transferred to the
///   solid; the solid interface displacement closes the loop. The fixed-point
///   iteration uses Aitken dynamic relaxation (or a fixed relaxation factor)
///   and stops when the relative interface increment is below the tolerance.
///   The number of coupling iterations is reported by coupling_iterations().
///
/// Matching meshes: the interface faces of the two subdomains must coincide
/// node to node. This is the first-version choice of the step-46/step-70
/// family: the exchange is then a direct nodal (displacement) and quadrature
/// (traction) transfer with no projection or mortar step. Non-matching
/// interfaces are rejected with an error.
///
/// Study vocabulary:
/// - `materials["fluid"]`: `"dynamic_viscosity=<value>"`, also accepted as
///   `"mu=<value>"`, parsed by `MaterialCard` (SI: Pa s; a bare number is Pa s).
/// - `materials["solid"]`: `"E=<value>;nu=<value>;rho=<value>"`, parsed by
///   `MaterialCard` (SI: Pa, -, kg/m3; a bare number is the SI value). `E` and
///   `nu` default to steel (2.1e11 Pa, 0.3), `rho` to 7850 kg/m3. The density is
///   validated and reported but does not enter the static equilibrium.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`). Fluid boundaries accept `wall` (alias `no_slip`,
///   `fixed`), `inlet[=<peak>]` (parabolic inflow, peak defaults to the
///   `inflow` solver parameter), `outlet` (pressure 0) and `pressure=<value>`.
///   Solid boundaries accept `fixed`, `fixed-x` and `fixed-y` (zero
///   displacement in one component). Unlisted fluid boundaries are no-slip
///   walls; unlisted solid boundaries are traction-free (the interface is the
///   exception: it is never named).
/// - `solver_parameters`: optional `fluid_subdomain` and `solid_subdomain`
///   (mesh material ids; by default the lowest id is the fluid and the highest
///   the solid), `degree` (fluid velocity degree, default 2, minimum 2),
///   `inflow` (default inlet peak, default 1), `max_coupling_iterations`
///   (default 50), `tolerance` (relative interface residual, default 1e-6),
///   `relaxation` (`aitken` or `fixed`, default `aitken`), `relaxation_factor`
///   (fixed relaxation and Aitken start value, default 0.5 for `fixed`, 1.0
///   for `aitken`) and `output` (fluid VTU path, defaults to the mesh path
///   with a `.vtu` extension).
///
/// The fluid VTU contains the velocity (vector), the pressure and the velocity
/// magnitude; the solid displacement is written next to it with a `_solid`
/// suffix (`displacement` vector). All quantities are written in the units of
/// the mesh: use a mesh in metres with the SI material values for a consistent
/// physical problem.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class FluidStructureInteraction : public SolverBackend {
public:
  FluidStructureInteraction() = default;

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

  /// Fluid VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

  /// Solid VTU file written by the last run().
  const std::string &solid_output_path() const noexcept { return solid_output_path_; }

private:
  void solve();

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
