#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <cstddef>
#include <string>
#include <vector>

namespace fem {

/// Material, geometry and operating parameters of a BatteryCell study.
///
/// All values are SI. Lengths and the ionic conductivity may be written with
/// a unit ("100 um", "1 S/m"); the other properties are bare numbers in the
/// SI unit documented below.
struct BatteryMaterial {
  /// Solid diffusivity `D_s` of lithium in the particle, m^2/s. Required, > 0.
  double solid_diffusivity = 0.0;
  /// Electrolyte salt diffusivity `D_e`, m^2/s. Required, > 0.
  double electrolyte_diffusivity = 0.0;
  /// Ionic conductivity `kappa` of the electrolyte, S/m. Required, > 0.
  double ionic_conductivity = 0.0;
  /// Cation transference number `t_+`, dimensionless in [0, 1). Required.
  double transference_number = 0.0;
  /// Maximum lithium concentration `c_max` in the particle, mol/m^3.
  /// Required, > 0.
  double maximum_concentration = 0.0;
  /// Exchange current density `i_0` at the reference state (electrolyte
  /// concentration `electrolyte_concentration`, stoichiometry 1/2), A/m^2.
  /// Required, > 0.
  double exchange_current_density = 0.0;
  /// Thickness `L_e` of the porous electrode, m. Required, > 0.
  double electrode_thickness = 0.0;
  /// Initial solid concentration `c_s0`, mol/m^3. Required, in
  /// (0, maximum_concentration).
  double initial_concentration = 0.0;
  /// Thickness `L_s` of the separator between the lithium counter electrode
  /// and the porous electrode, m. Default: `electrode_thickness`.
  double separator_thickness = 0.0;
  /// Radius `R_p` of the spherical particles, m. Default 1e-6.
  double particle_radius = 1e-6;
  /// Porosity `epsilon` of the porous electrode, dimensionless in (0, 1).
  /// Default 0.4.
  double porosity = 0.4;
  /// Porosity of the separator, dimensionless in (0, 1). Default: the
  /// electrode porosity.
  double separator_porosity = 0.4;
  /// Initial (and uniform) salt concentration `c_e0` of the electrolyte,
  /// mol/m^3. It is also the reference concentration of the exchange current
  /// density. Default 1000.
  double electrolyte_concentration = 1000.0;
  /// Temperature `T`, K. Default 298.15.
  double temperature = 298.15;
  /// Reference electrode potential `U_ref`, V, of the Nernst equilibrium
  /// potential at stoichiometry 1/2. Default 3.9.
  double reference_potential = 3.9;

  /// Checks the parameter set. On failure writes a human-readable reason to
  /// @p reason (when not null) and returns false.
  bool valid(std::string *reason = nullptr) const;

  /// Equilibrium potential `U(theta)` of the electrode against lithium, V:
  ///
  ///     U(theta) = U_ref - (R T / F) ln(theta / (1 - theta)),
  ///
  /// the ideal-solution Nernst relation with `theta = c_s / c_max` clamped to
  /// [1e-6, 1 - 1e-6] at the ends. It decreases with the lithiation.
  double equilibrium_potential(double stoichiometry) const;
};

/// Isothermal pseudo-2D (Newman) lithium-ion cell built on deal.II.
///
/// Half cell: a lithium metal counter electrode at `x = 0`, a separator and a
/// porous intercalation electrode of thickness `L_e` whose current collector
/// is at `x = L = L_s + L_e`. The through-cell fields are solved on a
/// finite-volume grid along `x` and the solid diffusion in a spherical
/// particle of radius `R_p` per electrode cell, on a radial finite-volume
/// grid.
///
/// Equations, with the electrolyte salt concentration `c_e`, the electrolyte
/// potential `phi_e`, the (uniform) solid potential `phi_s`, the surface
/// concentration `c_ss`, the stoichiometry `theta = c_ss / c_max` and the
/// interfacial current density `j_n` (A/m^2, positive anodic: lithium leaves
/// the particle):
///
///     d/dt c_s = (D_s / r^2) d/dr (r^2 d c_s / dr),   -D_s d c_s/dr|_R = -j_n / F,
///     eps d c_e/dt = d/dx (D_eff d c_e / dx) + (1 - t_+) a_s j_n / F,
///     i_e = -kappa_eff d phi_e/dx + (2 R T / F)(1 - t_+)(kappa_eff / c_e) d c_e/dx,
///     d i_e/dx = a_s j_n,     i_s + i_e = I,
///     j_n = i_0 [exp(alpha F eta / R T) - exp(-alpha F eta / R T)],
///     eta = phi_s - phi_e - U(theta),
///     i_0 = i_0_ref sqrt(c_e / c_e0) sqrt(4 theta (1 - theta)),   alpha = 1/2.
///
/// `D_eff = D epsilon^1.5` and `kappa_eff = kappa epsilon^1.5` (Bruggeman) use
/// the porosity of the region, `a_s = 3 (1 - epsilon) / R_p` is the specific
/// particle surface. The cell voltage is `V = phi_s` because the lithium
/// counter electrode is the zero of potential, and the electrolyte potential
/// at its surface is set to zero (ideal, non-polarizable counter electrode).
///
/// Simplifications of the prototype, each documented as such: the solid
/// potential is uniform in the electrode (the electronic conductivity of the
/// electrode matrix is assumed high, so the through-cell ohmic drop is the
/// electrolyte one), the particles are equal and spherical with a single
/// radius, there is no volume change, no side reaction, no thermal coupling
/// and no lithium plating, and the electrolyte is an ideal binary salt with
/// constant `D_e`, `t_+` and `kappa`.
///
/// Study vocabulary:
/// - `materials["domain"]`: `;`-separated `key=value` entries:
///   - `solid_diffusivity` (alias `D_s`), `electrolyte_diffusivity` (`D_e`),
///     `ionic_conductivity` (`kappa`), `transference_number` (`t_plus`),
///     `maximum_concentration` (`c_max`), `exchange_current_density` (`i_0`),
///     `electrode_thickness` (`L_e`) and `initial_concentration` (`c_0`),
///     all required;
///   - optional `separator_thickness` (`L_s`, default `L_e`),
///     `particle_radius` (`R_p`, default 1e-6 m), `porosity` (`epsilon`,
///     default 0.4), `separator_porosity` (default: the electrode porosity),
///     `electrolyte_concentration` (`c_e0`, default 1000 mol/m^3),
///     `temperature` (`T`, default 298.15 K) and `reference_potential`
///     (`U_ref`, default 3.9 V).
///   Unknown keys are rejected.
/// - `boundary_conditions`: exactly one entry, keyed by a boundary name
///   reported by `MeshMeta`. The condition is global to the cell (the through
///   -cell model has no boundary of its own to select); the name only ties
///   the study to its geometry. The value is one of:
///   - `current=<value>`: galvanostatic current density in A/m^2, positive
///     for discharge;
///   - `voltage=<value>`: potentiostatic cell voltage in V;
///   - `rest` (alias `open_circuit`): zero current.
///   A value may not combine `current` and `voltage`.
/// - `solver_parameters`: required `end_time` (s) and `time_step` (s);
///   optional `through_cell_cells` (finite-volume cells over the whole cell,
///   default 40), `radial_cells` (radial cells per particle, default 8),
///   `max_iterations` (coupling iterations per step, default 50),
///   `tolerance` (relative reaction change, default 1e-8), `relaxation`
///   (coupling under-relaxation in (0, 1], default 1), `cutoff_voltage` (V:
///   the run stops after the first step whose voltage is at or below it while
///   discharging, or at or above it while charging; unset by default) and
///   `output` (VTU path, defaults to the mesh path with a `.vtu` extension).
///
/// Geometry: the mesh must span the through-cell length `L = L_s + L_e` along
/// `x` (the first coordinate); its extent in the other coordinates is only
/// used for the output. The mesh is the output geometry: the through-cell
/// solution is sampled at the mesh cells for the VTU, which contains the
/// electrolyte concentration, the electrolyte potential, the solid surface
/// concentration, the surface stoichiometry, the overpotential, the solid
/// potential and a region marker (`0` separator, `1` electrode). The
/// electrode-only fields (surface concentration, stoichiometry,
/// overpotential) are zero in the separator.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() performs a serial solve.
template <int dim> class BatteryCell : public SolverBackend {
public:
  /// One recorded time step of a run.
  struct Sample {
    /// Simulated time, s.
    double time = 0.0;
    /// Cell voltage, V.
    double voltage = 0.0;
    /// Cell current density, A/m^2 (positive for discharge).
    double current = 0.0;
    /// Charge delivered since t = 0, C/m^2 (A s/m^2).
    double capacity = 0.0;
    /// Electrode-average overpotential `eta`, V.
    double overpotential = 0.0;
    /// Electrode-average stoichiometry of the particles, dimensionless.
    double stoichiometry = 0.0;
  };

  BatteryCell() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Material model parsed by the last run().
  const BatteryMaterial &material() const noexcept { return material_; }

  /// One sample per time step of the last run().
  const std::vector<Sample> &samples() const noexcept { return samples_; }

  /// Number of time steps of the last run().
  std::size_t time_steps() const noexcept { return samples_.size(); }

  /// Cell voltage at the end of the last run(), V.
  double voltage() const noexcept { return voltage_; }

  /// Cell current density at the end of the last run(), A/m^2 (positive for
  /// discharge).
  double current() const noexcept { return current_; }

  /// Charge delivered by the last run(), C/m^2.
  double capacity() const noexcept { return capacity_; }

  /// Lithium stored in the particles at the end of the last run(),
  /// mol/m^2 of electrode area.
  double solid_lithium() const noexcept { return solid_lithium_; }

  /// Lithium stored in the electrolyte salt at the end of the last run(),
  /// mol/m^2 of electrode area.
  double electrolyte_lithium() const noexcept { return electrolyte_lithium_; }

  /// Electrode-average stoichiometry at the end of the last run().
  double average_stoichiometry() const noexcept { return average_stoichiometry_; }

  /// Electrode-average overpotential at the end of the last run(), V.
  double overpotential() const noexcept { return overpotential_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  BatteryMaterial material_;
  std::vector<Sample> samples_;
  double voltage_ = 0.0;
  double current_ = 0.0;
  double capacity_ = 0.0;
  double solid_lithium_ = 0.0;
  double electrolyte_lithium_ = 0.0;
  double average_stoichiometry_ = 0.0;
  double overpotential_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
