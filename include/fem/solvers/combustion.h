#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <cstddef>
#include <string>
#include <vector>

namespace fem {

/// Chemistry, transport and time-stepping parameters of a Combustion study.
///
/// Parsed and validated by Combustion::prepare() from the study solver
/// parameters, materials and boundary conditions. The member defaults below
/// are the documented defaults of the backend; parameters without a default
/// are required.
struct CombustionParameters {
  /// Pre-exponential factor `A` of the Arrhenius rate, 1/s. Required, > 0.
  double pre_exponential = 0.0;
  /// Activation energy `Ea`, J/mol. Required, >= 0.
  double activation_energy = 0.0;
  /// Heat release `Q`: temperature rise per unit fuel mass fraction consumed,
  /// K. Required, > 0.
  double heat_release = 0.0;
  /// Universal gas constant `R`, J/(mol K). Default 8.31446261815324.
  double gas_constant = 8.31446261815324;
  /// Fixed oxidizer mass fraction `Y_o`, dimensionless in [0, 1]. Default 1.
  double oxidizer = 1.0;
  /// Thermal diffusivity `alpha = k / (rho c_p)` of the mixture, m^2/s, taken
  /// from the `materials["gas"]` thermal conductivity (the volumetric heat
  /// capacity is one, like in the CHT prototype). Default 1.
  double conductivity = 1.0;
  /// Fuel mass-fraction diffusivity `D`, m^2/s. Default: `alpha` (unit Lewis
  /// number).
  double diffusivity = 1.0;
  /// Velocity expression with `dim` components separated by `;`, e.g.
  /// `1;0` in 2D. When empty, a uniform inflow along +x of `inlet_velocity`
  /// is used.
  std::string velocity;
  /// Uniform velocity along +x when `velocity` is absent, m/s. Default 0.
  double inlet_velocity = 0.0;
  /// Temperature prescribed on `inlet` boundaries, K. Default 300.
  double inlet_temperature = 300.0;
  /// Fuel mass fraction prescribed on `inlet` boundaries. Default 0.
  double inlet_fuel = 0.0;
  /// Initial temperature expression. Default: `inlet_temperature`.
  std::string initial_temperature;
  /// Initial fuel mass fraction expression. Default `0`.
  std::string initial_fuel;
  /// Time step, s. Required, > 0. The step is shortened so that the last step
  /// ends exactly at end_time.
  double time_step = 0.0;
  /// End time, s. Required, > 0.
  double end_time = 0.0;
  /// Polynomial degree of the temperature and fuel elements. Default 1.
  unsigned int degree = 1;
  /// Maximum Picard iterations per time step. Default 50.
  unsigned int chemistry_max_iterations = 50;
  /// Relative Picard tolerance per time step. Default 1e-9.
  double chemistry_tolerance = 1e-9;
  /// Under-relaxation of the Picard update, in (0, 1]. Default 1.
  double chemistry_relaxation = 1.0;
  /// GMRES iteration cap per linear solve. Default 1000.
  unsigned int max_linear_iterations = 1000;
  /// Relative GMRES tolerance. Default 1e-12.
  double linear_tolerance = 1e-12;
  /// VTU path. Default: the mesh path with a `.vtu` extension.
  std::string output;
};

/// Transient one-step Arrhenius combustion prototype built on deal.II.
///
/// Solves the coupled advection-diffusion-reaction system for the temperature
/// `T` and the fuel mass fraction `Y_f`:
///
///     dT/dt + u . grad(T) - div(alpha grad(T)) = Q omega
///     dY_f/dt + u . grad(Y_f) - div(D grad(Y_f)) = -omega
///     omega = A exp(-Ea / (R T)) Y_f Y_o
///
/// with a fixed oxidizer mass fraction `Y_o`. `Q` is the temperature rise per
/// unit fuel mass fraction, so `T + Q Y_f` is conserved by the reaction: the
/// adiabatic temperature is `T_0 + Q Y_f0`. The same `FE_Q` / `FE_SimplexP`
/// element family as HeatTransfer is used, and the advection-diffusion operator
/// carries Streamline-Upwind Petrov-Galerkin (SUPG) stabilization with the
/// CHT parameter `tau = 1 / sqrt((2|u|/h)^2 + (4 alpha/h^2)^2)`.
///
/// Time stepping is implicit backward Euler. Each time step is solved by a
/// Picard (fixed-point) iteration on the chemistry source: the reaction rate
/// of the previous iterate enters the right-hand side, the temperature and
/// fuel systems `M/dt + K` are solved with GMRES and an SSOR preconditioner,
/// and the iteration stops when the relative update of both fields falls
/// below `chemistry_tolerance`. A step that does not converge is an error.
///
/// Study vocabulary:
/// - `materials["gas"]`: optional `"thermal_conductivity=<value>"`, also
///   accepted as `"k=<value>"` (SI: W/m/K, default 1); it is the diffusivity
///   `alpha` because the volumetric heat capacity is one. Unknown properties
///   are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`). Each value is a `;`-separated list of:
///   `inlet` (Dirichlet temperature `inlet_temperature` and fuel
///   `inlet_fuel`), `outlet` / `open` (natural outflow), `wall` / `fixed`
///   (insulated), `temperature=<expression>` (Dirichlet temperature) and
///   `fuel=<value>` (Dirichlet fuel mass fraction). Unlisted boundaries are
///   insulated and let the flow leave freely.
/// - `solver_parameters`:
///   required `A` (1/s), `Ea` (J/mol), `Q` (K), `time_step` (s) and
///   `end_time` (s);
///   optional `R` (J/(mol K), default 8.31446261815324), `oxidizer` (default
///   1), `diffusivity` (default: the material conductivity), `velocity`
///   (dim-component expression, default uniform `inlet_velocity` along +x),
///   `inlet_velocity` (default 0), `inlet_temperature` (default 300),
///   `inlet_fuel` (default 0), `initial_temperature` (expression, default
///   `inlet_temperature`), `initial_fuel` (expression, default 0), `degree`
///   (default 1), `chemistry_max_iterations` (default 50),
///   `chemistry_tolerance` (default 1e-9), `chemistry_relaxation` (default
///   1), `max_linear_iterations` (default 1000), `linear_tolerance` (default
///   1e-12) and `output` (VTU path, default the mesh path with `.vtu`).
///
/// The mesh coordinates and the velocity are used as given: use a mesh in
/// metres and SI parameters for a physically consistent problem.
///
/// The module is `multiphysics`: the study couples transport and chemistry.
/// (It could equally be filed under `cfd`; the catalogue entry is documented
/// here so the choice is explicit.)
///
/// The written VTU contains the temperature, the fuel mass fraction and the
/// nodal reaction rate. The backend is declared for MPI execution (it is
/// built against MPI-enabled deal.II), but run() performs a serial solve.
template <int dim> class Combustion : public SolverBackend {
public:
  Combustion() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Parameters parsed by the last prepare().
  const CombustionParameters &parameters() const noexcept { return parameters_; }

  /// Time of every recorded step of the last run(), s.
  const std::vector<double> &time_history() const noexcept { return time_history_; }

  /// Maximum nodal temperature after every time step of the last run(), K.
  const std::vector<double> &temperature_history() const noexcept { return temperature_history_; }

  /// Maximum nodal fuel mass fraction after every time step of the last run().
  const std::vector<double> &fuel_history() const noexcept { return fuel_history_; }

  /// Number of time steps of the last run().
  std::size_t time_steps() const noexcept { return time_history_.size(); }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  CombustionParameters parameters_;
  Study study_;
  bool prepared_ = false;
  std::string status_ = "idle";
  std::string output_path_;
  std::vector<double> time_history_;
  std::vector<double> temperature_history_;
  std::vector<double> fuel_history_;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
