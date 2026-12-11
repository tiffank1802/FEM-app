#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>
#include <vector>

namespace fem {

/// 2D slotless permanent-magnet synchronous machine analysis built on deal.II.
///
/// The cross-section is a set of concentric regions around the origin:
/// a cylindrical permanent magnet (`r < magnet_radius`), the air gap
/// (`magnet_radius < r < air_gap_radius`, the stator bore) and the stator ring
/// (`air_gap_radius < r < outer_radius`). The mesh is generated from these
/// radii, so the magnet, bore and outer boundaries coincide with mesh faces;
/// `Study::mesh_path` is not used.
///
/// Magnetostatics: the out-of-plane vector potential `A_z` solves
///
///     -div((1/mu) grad A_z) = div((1/mu) B_rem)  in the magnet,
///     -div((1/mu) grad A_z) = 0                   elsewhere,
///
/// with `B_rem = magnet_remanence (cos(rotor_angle), sin(rotor_angle))` the
/// remanent flux density of the magnet, `mu = mu_r mu_0` (the magnet's
/// `magnet_relative_permeability`, `stator_relative_permeability` in the
/// stator, 1 elsewhere) and `mu_0 = 4 pi 1e-7 H/m`. The stator winding is a
/// sinusoidal surface current sheet `K_z(theta) = K_0 cos(theta)` on the
/// stator bore, `K_0 = turns * stator_current / (2 air_gap_radius)`, imposed
/// as the jump condition `H_theta(stator) - H_theta(gap) = K_z`. `A_z = 0` is
/// applied on the outer boundary, the equipotential of an ideal stator
/// yoke; a large `stator_relative_permeability` (default 1000) makes the bore
/// behave like the infinitely permeable stator of the analytical model.
///
/// Torque: the Maxwell stress tensor is integrated on `probe_circles` circles
/// in the air gap,
///
///     T(r) = (r^2 / mu_0) integral B_r B_theta dtheta,
///
/// in N m per metre of axial length (2D). `torque()` is the mean over the
/// circles; the analytical slotless model of a cylindrical magnet in a
/// current sheet gives `T_peak = 2 pi K_0 B_rem Rm^2 / D` with
/// `D = mu_r,m (1 - s) + 1 + s` and `s = (Rm/Rs)^2`, and
/// `T(rotor_angle) = -T_peak cos(rotor_angle)`.
///
/// Copper loss and thermal solve: the winding has `turns` conductors of
/// current `stator_current` in a shell of thickness `winding_thickness` at
/// the bore, so `R = resistivity * turns^2 / winding_thickness` and the copper
/// loss per metre of axial length is `P = stator_current^2 R`. The loss is
/// spread uniformly over the stator cross-section (`Q = P / (pi (R_out^2 -
/// Rs^2))` W/m^3) and a steady conduction solve `-div(k grad T) = Q` is run on
/// the stator ring with `T = cooling_temperature` on the outer boundary and
/// an insulated bore. The analytical resistance of that ring is
/// `R_th = [(R_out^2 - Rs^2) - 2 Rs^2 ln(R_out/Rs)] / (4 k pi (R_out^2 - Rs^2))`
/// in K m / W and `thermal_resistance()` is the computed maximum temperature
/// rise divided by the copper loss.
///
/// Study vocabulary:
/// - `solver_parameters` (all lengths in the mesh unit, SI for a physical
///   model): required `magnet_remanence` (T), `magnet_radius`, `air_gap_radius`,
///   `stator_current` (A), `turns` (positive integer) and `resistivity`
///   (ohm m). Optional `outer_radius` (default `1.5 air_gap_radius`),
///   `rotor_angle` (rad, default 0), `thermal_conductivity` (W/m/K, default
///   from the material card, else 1), `magnet_relative_permeability`
///   (default from the material card, else 1), `stator_relative_permeability`
///   (default 1000), `winding_thickness` (default `0.02 air_gap_radius`),
///   `cooling_temperature` (K, default 300), `degree` (default 1),
///   `mesh_sectors` (default 96), `magnet_rings`, `gap_rings` and
///   `stator_rings` (radial cells, defaults 2, 2 and 3), `probe_circles`
///   (default 5), `torque_samples` (default 180), `max_iterations` (default
///   5000), `tolerance` (relative CG residual, default 1e-9) and `output`
///   (VTU path; nothing is written when absent).
/// - `materials`: optional `materials["magnet"]` with
///   `relative_permeability=<value>` and `materials["stator"]` with
///   `thermal_conductivity=<value>`; the solver parameters above take
///   precedence. Values are parsed by `MaterialCard`.
///
/// The written VTU contains the vector potential (`A_z`), the flux density
/// magnitude (`B_magnitude`), the Maxwell torque density
/// (`torque_density` = `r^2 B_r B_theta / mu_0`, whose integral over the air
/// gap equals torque times gap width) and the temperature field (cooling
/// temperature outside the stator).
///
/// Both solves use CG with an SSOR preconditioner and run serially. Only the
/// 2D formulation is implemented; `MotorAnalysis<3>::run()` throws.
template <int dim> class MotorAnalysis : public SolverBackend {
public:
  MotorAnalysis() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// CG iterations of the magnetostatic solve of the last run().
  unsigned int iterations() const noexcept { return iterations_; }

  /// CG iterations of the thermal solve of the last run().
  unsigned int thermal_iterations() const noexcept { return thermal_iterations_; }

  /// Radii of the air-gap probe circles, in mesh length units.
  const std::vector<double> &probe_radii() const noexcept { return probe_radii_; }

  /// Maxwell-stress torque on every probe circle, N m per metre of axial length.
  const std::vector<double> &torque_per_radius() const noexcept {
    return torque_per_radius_;
  }

  /// Torque averaged over the probe circles, N m per metre of axial length.
  double torque() const noexcept { return torque_; }

  /// Copper loss of the stator winding, W per metre of axial length.
  double copper_loss() const noexcept { return copper_loss_; }

  /// Maximum stator temperature of the last run(), K.
  double max_temperature() const noexcept { return max_temperature_; }

  /// Cooling temperature imposed on the outer stator boundary, K.
  double cooling_temperature() const noexcept { return cooling_temperature_; }

  /// Maximum temperature rise above the cooling temperature, K.
  double temperature_rise() const noexcept {
    return max_temperature_ - cooling_temperature_;
  }

  /// Temperature rise per unit copper loss, K m / W (0 without copper loss).
  double thermal_resistance() const noexcept {
    return copper_loss_ > 0.0 ? temperature_rise() / copper_loss_ : 0.0;
  }

  /// VTU file written by the last run(); empty when no `output` was given.
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  bool prepared_ = false;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int iterations_ = 0;
  unsigned int thermal_iterations_ = 0;
  std::vector<double> probe_radii_;
  std::vector<double> torque_per_radius_;
  double torque_ = 0.0;
  double copper_loss_ = 0.0;
  double max_temperature_ = 0.0;
  double cooling_temperature_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

extern template class MotorAnalysis<2>;
extern template class MotorAnalysis<3>;

} // namespace fem
