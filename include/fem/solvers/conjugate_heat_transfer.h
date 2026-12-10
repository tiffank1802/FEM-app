#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>

namespace fem {

/// Conjugate heat transfer prototype built on deal.II.
///
/// One 2D study couples a Stokes fluid channel and a solid wall across a
/// shared interface. The mesh holds both subdomains as separate material
/// regions (Gmsh physical surfaces); the interface is the set of interior
/// faces between them and is detected automatically, so it needs no boundary
/// name.
///
/// Formulation (steady, one-way flow coupling: no buoyancy):
/// - Fluid flow: incompressible Stokes, Taylor-Hood
///   `FESystem(FE_Q<dim>(degree)^dim, FE_Q<dim>(degree - 1))`, solved once.
/// - Fluid energy: steady advection-diffusion
///   `u . grad(T) - div(k_f grad(T)) = 0` with the Stokes velocity, `FE_Q(1)`
///   temperature, Streamline-Upwind Petrov-Galerkin (SUPG) stabilization.
///   The volumetric heat capacity is one, so `u` is a velocity in mesh units
///   and the advective term is `u . grad(T)`.
/// - Solid energy: steady conduction `-div(k_s grad(T)) = 0`, `FE_Q(1)`.
/// - Coupling: partitioned Dirichlet-Neumann fixed point. Each interface
///   iteration solves the solid with the interface temperature as Dirichlet
///   data, transfers the resulting normal heat flux to the fluid as a Neumann
///   load, solves the fluid energy equation, and compares the fluid interface
///   temperature with the imposed one. The update is relaxed (Aitken or a
///   fixed factor) and the loop stops when the relative interface residual
///   `||T_fluid - T_interface|| / ||T_fluid||` is below the tolerance.
///
/// Matching meshes: the interface faces of the two subdomains must coincide
/// node to node. Non-matching interfaces are rejected with an error.
///
/// Study vocabulary:
/// - `materials["fluid"]`: `"dynamic_viscosity=<value>"`, also accepted as
///   `"mu=<value>"` (required, parsed by `MaterialCard`, SI: Pa s), and
///   optional `"thermal_conductivity=<value>"` / `"k=<value>"` (SI: W/m/K,
///   default 1).
/// - `materials["solid"]`: optional `"thermal_conductivity=<value>"` /
///   `"k=<value>"` (SI: W/m/K, default 1). Unknown properties are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`). Fluid boundaries accept `wall` (alias `no_slip`,
///   `fixed`; zero velocity, adiabatic), `inlet[=<peak>]` (parabolic inflow
///   with the given peak, default from the `inflow` parameter, temperature
///   equal to `inlet_temperature`), `outlet` (pressure 0, outflow),
///   `pressure=<value>` (Dirichlet pressure), `temperature=<value>` /
///   `heated=<value>` (Dirichlet temperature, no-slip velocity) and
///   `flux=<value>` (Neumann heat flux into the fluid, no-slip velocity).
///   Solid boundaries accept `fixed` (temperature 0), `temperature=<value>`
///   (Dirichlet) and `flux=<value>` (Neumann heat flux into the solid, W/m2);
///   unlisted solid boundaries are insulated. Unlisted fluid boundaries are
///   no-slip walls (adiabatic).
/// - `solver_parameters`: optional `fluid_subdomain` and `solid_subdomain`
///   (mesh material ids; by default the lowest id is the fluid and the
///   highest the solid), `degree` (fluid velocity degree, default 2, minimum
///   2), `inflow` (default inlet peak, default 1), `inlet_temperature`
///   (default 0), `max_coupling_iterations` (default 50), `tolerance`
///   (relative interface residual, default 1e-8), `relaxation` (`aitken` or
///   `fixed`, default `aitken`), `relaxation_factor` (fixed relaxation and
///   Aitken start value, default 0.5 for `fixed`, 1.0 for `aitken`),
///   `max_linear_iterations` (CG iterations of the energy solves, default
///   1000) and `output` (fluid VTU path, defaults to the mesh path with a
///   `.vtu` extension).
///
/// The fluid VTU contains the velocity (vector), the pressure and the
/// temperature; the solid temperature is written next to it with a `_solid`
/// suffix. All quantities are written in the units of the mesh: use a mesh in
/// metres with the SI material values for a consistent physical problem.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class ConjugateHeatTransfer : public SolverBackend {
public:
  ConjugateHeatTransfer() = default;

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

  /// Length-weighted mean interface temperature at convergence, in K.
  double mean_interface_temperature() const noexcept { return mean_interface_temperature_; }

  /// Heat flow from the solid into the fluid across the interface,
  /// `integral -k_s grad(T_s) . n_s`, in W per unit depth.
  double interface_heat_flow() const noexcept { return interface_heat_flow_; }

  /// The same heat flow recovered from the fluid side,
  /// `integral k_f grad(T_f) . n_f`, in W per unit depth.
  double fluid_interface_heat_flow() const noexcept { return fluid_interface_heat_flow_; }

  /// Relative mismatch of the two interface heat flows,
  /// `|fluid - solid| / max(|solid|, eps)`.
  double interface_flux_residual() const noexcept { return interface_flux_residual_; }

  /// Heat flow through the inlet, `integral (u . n) T - k_f dT/dn`, in W per
  /// unit depth (negative: energy entering the domain).
  double inlet_heat_flow() const noexcept { return inlet_heat_flow_; }

  /// Heat flow through the outlet, `integral (u . n) T - k_f dT/dn`, in W per
  /// unit depth (positive: energy leaving the domain).
  double outlet_heat_flow() const noexcept { return outlet_heat_flow_; }

  /// Euclidean norm of the fluid temperature DoF vector at convergence (the
  /// inactive Stokes entries are zero), for cross-backend verification.
  double temperature_l2_norm() const noexcept { return temperature_l2_norm_; }

  /// Net heat flow through the outer boundary of the coupled problem
  /// (advective and conductive fluid terms, conductive solid terms), in W per
  /// unit depth. It vanishes in steady state up to the discretization error
  /// of the prototype mesh.
  double energy_imbalance() const noexcept { return energy_imbalance_; }

  /// L2 norm of the fluid velocity of the last Stokes solve.
  double velocity_l2_norm() const noexcept { return velocity_l2_norm_; }

  /// L2 norm of the fluid pressure of the last Stokes solve.
  double pressure_l2_norm() const noexcept { return pressure_l2_norm_; }

  /// Net outflow over the boundaries marked `outlet`, from the Stokes solve.
  double outflow() const noexcept { return outflow_; }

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
  double interface_temperature_jump_ = 0.0;
  double mean_interface_temperature_ = 0.0;
  double interface_heat_flow_ = 0.0;
  double fluid_interface_heat_flow_ = 0.0;
  double interface_flux_residual_ = 0.0;
  double inlet_heat_flow_ = 0.0;
  double outlet_heat_flow_ = 0.0;
  double temperature_l2_norm_ = 0.0;
  double energy_imbalance_ = 0.0;
  double velocity_l2_norm_ = 0.0;
  double pressure_l2_norm_ = 0.0;
  double outflow_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
