#pragma once

#include <fem/backends/solver_backend.h>

#include <deal.II/base/point.h>

#include <atomic>
#include <cstddef>
#include <string>
#include <vector>

namespace fem {

/// Relative-permeability and capillary-pressure curves of the two-phase
/// Darcy prototype (parametric Brooks-Corey model).
///
/// Saturations are wetting-phase (water) saturations `S` in `[0,1]`; the
/// non-wetting (oil) saturation is `1 - S`. With the residual saturations
/// `S_wr` (wetting) and `S_or` (non-wetting) the effective saturation is
///
///     Se = clamp((S - S_wr) / (1 - S_wr - S_or), 0, 1),
///
/// and the curves are power laws in `Se`:
///
///     kr_w = Se^a,   kr_o = (1 - Se)^b,
///     lambda_t = kr_w / mu_w + kr_o / mu_o,   F = (kr_w / mu_w) / lambda_t,
///     pc = p_d * max(Se, 1e-3)^(-1 / lambda_bc).
///
/// `pc` is the Brooks-Corey drainage curve, regularized at `Se -> 0` where it
/// is singular; it decreases with `S` (water-wet medium). `p_d = 0` disables
/// capillary pressure, which is the step-21 setting used by the
/// Buckley-Leverett benchmark.
struct TwoPhaseMaterial {
  /// Absolute permeability `K` (isotropic scalar), in mesh-length^2 units.
  double permeability = 1.0;
  /// Viscosity of the wetting phase, `mu_w`.
  double viscosity_wetting = 1.0;
  /// Viscosity of the non-wetting phase, `mu_o`.
  double viscosity_nonwetting = 1.0;
  /// Residual wetting saturation, `S_wr`.
  double residual_wetting = 0.0;
  /// Residual non-wetting saturation, `S_or`.
  double residual_nonwetting = 0.0;
  /// Exponent `a` of the wetting relative permeability.
  double wetting_exponent = 2.0;
  /// Exponent `b` of the non-wetting relative permeability.
  double nonwetting_exponent = 2.0;
  /// Capillary entry pressure `p_d`; `0` disables capillary pressure.
  double capillary_entry_pressure = 0.0;
  /// Brooks-Corey pore-size exponent `lambda_bc` of the capillary curve.
  double capillary_exponent = 2.0;

  /// Checks the parameter set. On failure writes a human-readable reason to
  /// @p reason (when not null) and returns false.
  bool valid(std::string *reason = nullptr) const;

  /// Effective saturation `Se(S)` in `[0,1]`.
  double effective_saturation(double S) const;

  /// Wetting relative permeability `kr_w(S)`.
  double relative_permeability_wetting(double S) const;

  /// Non-wetting relative permeability `kr_o(S)`.
  double relative_permeability_nonwetting(double S) const;

  /// Total mobility `lambda_t(S) = kr_w/mu_w + kr_o/mu_o`.
  double total_mobility(double S) const;

  /// Fractional flow of the wetting phase, `F(S)` in `[0,1]`.
  double fractional_flow(double S) const;

  /// Capillary pressure `pc(S)`, non-negative and decreasing in `S`.
  double capillary_pressure(double S) const;

  /// Derivative `d pc / dS` (non-positive; zero when `p_d = 0`).
  double capillary_pressure_derivative(double S) const;
};

/// Two-phase (wetting / non-wetting) Darcy flow in porous media, following
/// deal.II step-21.
///
/// Per time step the prototype solves the IMPES splitting of
///
///     u = -K lambda_t(S) grad p,    div u = q,
///     S_t + u . grad F(S) = div(D(S) grad S),
///
/// with the mixed finite element pair `FE_RaviartThomas<dim>(degree)` for the
/// Darcy velocity `u` and `FE_DGQ<dim>(degree)` for the global pressure `p`
/// and the saturation `S` (`RT_k / DGQ_k`, the step-21 space; hypercube cells
/// only). `q = 0` and the porosity is one (absorbed into `K` and the time
/// scale, as in step-21). `D(S) = K lambda_w lambda_o / lambda_t * (-dpc/dS)`
/// is the capillary diffusion coefficient; it vanishes when `p_d = 0`.
///
/// Algorithm per time step:
/// 1. assemble and solve the mixed pressure/velocity saddle point with the
///    mobility frozen at `S^n` (direct UMFPACK solve),
/// 2. choose `dt` from the CFL condition `dt = cfl * h_min / max|u|` (or a
///    fixed `time_step`), capped by the remaining time,
/// 3. solve the DG saturation transport with an upwind flux in `u`
///    (explicit in time), the capillary diffusion being treated implicitly
///    with a two-point face flux (a finite-volume discretisation exact for the
///    cell averages of `DGQ0`),
/// 4. clamp `S` back to `[0,1]`.
///
/// This is a documented research prototype for the multiphase topic (WR-01 in
/// `docs/implementation-plan.md`), not a promoted module. It is nevertheless
/// exposed as a `SolverBackend` for `ModuleId::cfd` because two-phase Darcy
/// flow is a single-physics flow problem, like the Stokes backend it sits next
/// to; the `multiphysics` module is reserved for coupled multi-field problems
/// (FSI, CHT). The backend does not change the module catalogue status.
///
/// Study vocabulary:
/// - `materials["domain"]`: `;`-separated `key=value` entries:
///   - `permeability` (alias `K`), positive, default 1;
///   - `viscosity_wetting` (alias `mu_w`) and `viscosity_nonwetting`
///     (alias `mu_o`), positive, default 1; values are parsed with
///     `MaterialCard`: a unit is converted to SI (`Pa s`) and a bare number is
///     taken as `Pa s`;
///   - `residual_wetting` (`S_wr`) and `residual_nonwetting` (`S_or`),
///     non-negative, default 0, with `S_wr + S_or < 1`;
///   - `wetting_exponent` and `nonwetting_exponent` (relative-permeability
///     exponents), positive, default 2;
///   - `capillary_entry_pressure` (`p_d`), non-negative, default 0 (no
///     capillary pressure);
///   - `capillary_exponent` (`lambda_bc`), positive, default 2.
///   Unknown keys are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`). A value is a `;`-separated list of:
///   - `no_flow` (aliases `wall`, `fixed`): zero normal velocity (the default
///     for unlisted boundaries);
///   - `pressure=<value>`: Dirichlet global pressure (at least one boundary
///     must have one);
///   - `saturation=<value>` in `[0,1]`: saturation imposed on the inflow part
///     of the boundary (default 0). Often combined with `pressure=`, e.g.
///     `"pressure=1; saturation=1"` for water injection.
/// - `solver_parameters`: `end_time` (required, positive), `time_step` (fixed
///   step, default CFL-controlled), `cfl` (default 0.5), `max_time_step`
///   (optional cap), `initial_saturation` (default 0), `degree` (must be 0:
///   the prototype is RT0/DGQ0; higher-order spaces are rejected because the
///   explicit upwind transport is not monotone without a slope limiter) and
///   `output` (VTU path, defaults to the mesh path with a `.vtu` extension).
///
/// Mesh coordinates and material values are used as read: no length
/// conversion is applied (SI if the mesh is in metres), and time is in the
/// time unit of the parameters.
///
/// The written VTU contains the Darcy velocity (vector), the global pressure
/// and the saturation. The backend is declared for MPI execution (it is built
/// against MPI-enabled deal.II), but run() performs a serial solve.
template <int dim> class TwoPhaseFlow : public SolverBackend {
public:
  /// Average saturation of one active cell, for post-processing and tests.
  struct CellSample {
    dealii::Point<dim> center;
    double saturation = 0.0;
  };

  TwoPhaseFlow() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Material model used by the last run().
  const TwoPhaseMaterial &material() const noexcept { return material_; }

  /// Requested end time of the last run().
  double end_time() const noexcept { return end_time_; }

  /// Simulated time reached by the last run().
  double time() const noexcept { return time_; }

  /// Number of time steps of the last run().
  unsigned int time_steps() const noexcept { return time_steps_; }

  /// Volume of wetting fluid injected through inflow boundaries,
  /// `integral over time of -integral_{u.n<0} u.n ds dt`.
  double injected_volume() const noexcept { return injected_volume_; }

  /// L2 norm of the Darcy velocity at the final time.
  double velocity_l2_norm() const noexcept { return velocity_l2_norm_; }

  /// L2 norm of the global pressure at the final time.
  double pressure_l2_norm() const noexcept { return pressure_l2_norm_; }

  /// L2 norm of the saturation at the final time.
  double saturation_l2_norm() const noexcept { return saturation_l2_norm_; }

  /// Integral of the saturation over the domain at the final time (the volume
  /// of wetting fluid in the domain when the porosity is one).
  double saturation_integral() const noexcept { return saturation_integral_; }

  /// Per-cell saturation averages at the final time, one entry per active
  /// cell in DoFHandler cell order.
  const std::vector<CellSample> &saturation_samples() const noexcept {
    return saturation_samples_;
  }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  TwoPhaseMaterial material_;
  double end_time_ = 0.0;
  double time_ = 0.0;
  unsigned int time_steps_ = 0;
  double injected_volume_ = 0.0;
  double velocity_l2_norm_ = 0.0;
  double pressure_l2_norm_ = 0.0;
  double saturation_l2_norm_ = 0.0;
  double saturation_integral_ = 0.0;
  std::vector<CellSample> saturation_samples_;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
