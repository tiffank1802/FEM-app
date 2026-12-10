#pragma once

#include <fem/backends/solver_backend.h>

#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace fem {

/// SI material and process parameters of an AdditiveManufacturing study.
///
/// Parsed and validated by AdditiveManufacturing::prepare() from the study
/// materials, boundary conditions and solver parameters. Every value is in SI
/// units, so a study is physically consistent only when the mesh is in metres.
struct AdditiveManufacturingParameters {
  // Material, from materials["domain"] (see MaterialCard for the units).
  /// Thermal conductivity `k`, W/m/K. Default 1.
  double conductivity = 1.0;
  /// Density `rho`, kg/m3. Default 1.
  double density = 1.0;
  /// Specific heat `cp`, J/kg/K. Default 1.
  double specific_heat = 1.0;

  // Laser, from solver_parameters.
  /// Nominal laser power, W in 3D and W per unit out-of-plane depth in 2D.
  double laser_power = 0.0;
  /// Scan speed of the beam along the path, m/s.
  double scan_speed = 0.0;
  /// 1/e^2 radius of the Gaussian beam, m.
  double spot_radius = 0.0;
  /// Fraction of the laser power absorbed by the surface, in (0, 1]. Default 1.
  double absorptivity = 1.0;
  /// Polyline the beam travels along; only the first `dim` components of every
  /// vertex are used (the others are zero). At least two distinct vertices.
  std::vector<std::array<double, 3>> path;

  // Time stepping, from solver_parameters.
  /// Time step, s. The last step is shortened so the run ends exactly at
  /// end_time.
  double time_step = 0.0;
  /// End time, s.
  double end_time = 0.0;
  /// Theta method parameter, in [0, 1]: 1 is backward Euler (default), 0.5
  /// Crank-Nicolson, 0 the explicit forward-Euler-like variant. Values below
  /// 0.5 are not unconditionally stable.
  double theta = 1.0;
  /// Uniform initial temperature, K. Default 300.
  double initial_temperature = 300.0;
  /// Temperature above which a point counts as molten, K. Default: infinity,
  /// so the melt indicator is zero everywhere.
  double melt_temperature = std::numeric_limits<double>::infinity();

  // Discretisation and linear solver, from solver_parameters.
  /// Polynomial degree of the temperature element. Default 1.
  unsigned int degree = 1;
  /// CG iteration cap per time step. Default 1000.
  unsigned int max_iterations = 1000;
  /// Relative CG tolerance. Default 1e-9.
  double tolerance = 1e-9;
  /// VTU path. Default: the mesh path with a `.vtu` extension.
  std::string output;

  /// Arc length of the scan path, m.
  double path_length() const {
    double length = 0.0;
    for (std::size_t i = 1; i < path.size(); ++i) {
      double squared = 0.0;
      for (int d = 0; d < 3; ++d) {
        const double delta = path[i][d] - path[i - 1][d];
        squared += delta * delta;
      }
      length += std::sqrt(squared);
    }
    return length;
  }
};

/// Transient heat-conduction solver with a moving laser heat source, for
/// additive-manufacturing process simulation.
///
/// Solves the transient heat equation with constant material properties
///
///     rho cp dT/dt - div(k grad T) = 0
///
/// with a Gaussian surface heat flux on the boundaries marked `laser`:
///
///     q(r) = A P / (pi r0^2) exp(-r^2 / r0^2)        (3D, W/m^2)
///     q(s) = A P / (sqrt(pi) r0) exp(-s^2 / r0^2)    (2D, W/m^2)
///
/// where `A` is the absorptivity, `P` the laser power, `r0` the spot radius,
/// `r` the distance to the beam centre on the laser surface and `s` the
/// distance along the surface line. The beam centre follows the polyline
/// `path` at `scan_speed`, starting at the first vertex at t = 0 and stopping
/// at the last vertex once the path is consumed. The flux is renormalised on
/// the discretised laser surface at every step, so the absorbed power is
/// exactly `A P` as long as the beam is over the laser boundary.
///
/// The same `FE_SimplexP` / `FE_Q` element family as HeatTransfer is used, and
/// the time integration is the theta method (backward Euler by default). The
/// linear system `(M/dt + theta K)` is assembled once, condensed with the
/// Dirichlet constraints once, and solved with CG and an SSOR preconditioner
/// at every step.
///
/// Study vocabulary:
/// - `materials["domain"]`: optional `thermal_conductivity` (or `k`),
///   `density` (or `rho`) and `specific_heat` (or `cp`), parsed by
///   `MaterialCard` (SI units; a bare number is the SI value). Missing values
///   default to 1. Unknown properties are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`). Values are `laser` (surface that absorbs the beam;
///   at least one face is required), `fixed` (Dirichlet at the initial
///   temperature), `temperature=<expression>` (Dirichlet temperature in K,
///   deal.II FunctionParser syntax with `x`, `y`, `z` and `pi`), or
///   `insulated` / `open` / `wall` (zero flux, the default of unlisted
///   boundaries).
/// - `solver_parameters`: required `laser_power` (W, or W/m in 2D),
///   `scan_speed` (m/s), `spot_radius` (m), `path` (vertices separated by `;`,
///   components by `,`, e.g. `0,0;0.01,0` in 2D), `time_step` (s) and
///   `end_time` (s); optional `absorptivity` (default 1), `theta` (default 1),
///   `initial_temperature` (K, default 300), `melt_temperature` (K, default
///   infinity), `degree` (default 1), `max_iterations` (default 1000),
///   `tolerance` (default 1e-9) and `output` (VTU path, default the mesh path
///   with `.vtu`).
///
/// Latent heat of melting is not modelled and the properties are
/// temperature-independent, like in the Rosenthal analytical solution the
/// verification test compares against. The module is `thermal`: the process is
/// modelled as heat conduction with a moving source. The written VTU contains
/// the final temperature and the nodal `melt_indicator` (1 above the melt
/// temperature, 0 elsewhere). The backend is declared for MPI execution (it is
/// built against MPI-enabled deal.II), but run() performs a serial solve.
template <int dim> class AdditiveManufacturing : public SolverBackend {
public:
  AdditiveManufacturing() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Parameters parsed by the last prepare().
  const AdditiveManufacturingParameters &parameters() const noexcept { return parameters_; }

  /// Time of every step of the last run(), s.
  const std::vector<double> &time_history() const noexcept { return time_history_; }

  /// Maximum nodal temperature after every step of the last run(), K.
  const std::vector<double> &peak_temperature_history() const noexcept {
    return peak_temperature_history_;
  }

  /// Number of time steps of the last run().
  std::size_t time_steps() const noexcept { return time_history_.size(); }

  /// Beam centre at the end of the last run(), m, three components (the
  /// unused ones are zero).
  const std::array<double, 3> &source_position() const noexcept { return source_position_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  AdditiveManufacturingParameters parameters_;
  Study study_;
  bool prepared_ = false;
  std::string status_ = "idle";
  std::string output_path_;
  std::vector<double> time_history_;
  std::vector<double> peak_temperature_history_;
  std::array<double, 3> source_position_{{0.0, 0.0, 0.0}};
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
