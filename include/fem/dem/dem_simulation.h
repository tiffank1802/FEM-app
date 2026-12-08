#pragma once

#include <deal.II/base/point.h>
#include <deal.II/base/tensor.h>
#include <deal.II/grid/tria.h>

#include <cstddef>
#include <string>
#include <vector>

namespace fem {

/// Parameters of the soft-sphere DEM prototype. All quantities are in SI
/// units: lengths in m, density in kg/m3, gravity in m/s2, stiffness in N/m,
/// damping in N s/m, time in s.
struct DemParameters {
  /// Number of spherical particles placed in the background box.
  unsigned int particle_count = 100;

  /// Particle radii are drawn uniformly from [min_radius, max_radius], in m.
  double min_radius = 0.02;
  double max_radius = 0.03;

  /// Particle density in kg/m3; the mass follows from the radius and the
  /// volume of a dim-dimensional ball.
  double density = 1000.0;

  /// Gravity magnitude in m/s2, applied along -e_last (the last coordinate
  /// is vertical: -y in 2D, -z in 3D).
  double gravity = 9.81;

  /// Normal contact stiffness k (linear spring) in N/m.
  double stiffness = 1.0e5;

  /// Normal contact damping c (dashpot) in N s/m.
  double damping = 10.0;

  /// Coulomb friction coefficient. 0 disables friction; when positive a
  /// regularised (viscous up to the Coulomb cap) tangential force is added.
  double friction = 0.0;

  /// Fixed time step in s. 0 selects the automatic stable estimate
  /// (see DemSimulation::stable_time_step()).
  double time_step = 0.0;

  /// Simulated end time in s.
  double end_time = 1.0;

  /// Number of time steps between two VTU outputs.
  unsigned int output_interval = 100;

  /// Prefix of the written VTU files: `<prefix>-<step>.vtu`.
  std::string output_prefix = "dem_particles";

  /// Seed of the random particle placement (radii and positions).
  unsigned int seed = 42;

  /// Safety factor applied to the critical time step of the explicit scheme.
  double time_step_safety = 0.25;
};

/// Soft-sphere discrete element prototype built on deal.II.
///
/// Particles are spherical (disks in 2D) and live in the axis-aligned
/// bounding box of a background triangulation. Contacts are detected by brute
/// force (O(N^2), fine for small N) and resolved with a linear spring-dashpot
/// model in the normal direction:
///
///   F_n = max(0, k * overlap - c * v_n)
///
/// where overlap is the geometric penetration, v_n the relative normal
/// velocity (positive when separating) and k, c the stiffness and damping.
/// The force is compression-only: contacts never pull. Friction is optional
/// (DemParameters::friction) and uses a regularised Coulomb law without
/// tangential history. Wall contacts against the bounding box planes use the
/// same law with the wall at rest. Gravity acts along -e_last.
///
/// Time integration is explicit semi-implicit (symplectic) Euler. When no
/// fixed time step is given, the step is derived from the critical step of the
/// stiffest contact (smallest particle mass, reduced mass m/2 for a pair) and
/// the damping ratio, scaled by DemParameters::time_step_safety.
///
/// VTU output uses dealii::Particles::ParticleHandler and
/// dealii::Particles::DataOut on the background triangulation: particle
/// positions, velocity components, radius and mass.
template <int dim> class DemSimulation {
public:
  /// @param triangulation background mesh; its bounding box defines the box
  ///        walls. It must outlive the simulation. Only used read-only.
  /// @param parameters simulation parameters.
  DemSimulation(const dealii::Triangulation<dim> &triangulation,
                DemParameters parameters = {});

  /// Integrates from t = 0 to end_time, writing VTU files every
  /// output_interval steps and at the end. Blocking.
  void run();

  /// Requests cooperative cancellation at the next time step.
  void cancel();

  /// Human-readable state: "idle", "running", "finished" or "cancelled".
  std::string status() const;

  const DemParameters &parameters() const noexcept { return parameters_; }
  std::size_t particle_count() const noexcept { return particles_.size(); }

  std::vector<dealii::Point<dim>> positions() const;
  std::vector<dealii::Tensor<1, dim>> velocities() const;
  std::vector<double> radii() const;
  std::vector<double> masses() const;

  /// Sum of the kinetic, gravitational and elastic energies (J).
  double mechanical_energy() const;
  double kinetic_energy() const;
  /// Gravitational potential relative to the box floor (J).
  double gravitational_energy() const;
  /// Energy stored in the normal springs of all active contacts (J).
  double elastic_energy() const;

  /// Largest current penetration (particle-particle or wall) in m.
  double max_overlap() const;
  /// Largest penetration observed during the last run, in m.
  double max_overlap_seen() const noexcept { return max_overlap_seen_; }

  /// Mechanical energy at the start of the run and after every output.
  const std::vector<double> &energy_history() const noexcept { return energy_history_; }

  /// Stable time step estimate from the stiffest contact, in s.
  double stable_time_step() const;

  /// VTU files written by the last run.
  const std::vector<std::string> &output_files() const noexcept { return output_files_; }

  double simulated_time() const noexcept { return time_; }
  std::size_t steps() const noexcept { return steps_; }

private:
  struct Particle {
    dealii::Point<dim> position;
    dealii::Tensor<1, dim> velocity;
    double radius = 0.0;
    double mass = 0.0;
  };

  void validate_parameters() const;
  void compute_domain();
  void initialize_particles();
  void compute_forces(std::vector<dealii::Tensor<1, dim>> &forces) const;
  void take_step(double dt);
  void write_output(std::size_t step);
  void record_energy();

  const dealii::Triangulation<dim> &triangulation_;
  DemParameters parameters_;
  std::vector<Particle> particles_;
  dealii::Point<dim> lower_;
  dealii::Point<dim> upper_;
  std::vector<std::string> output_files_;
  std::vector<double> energy_history_;
  double time_ = 0.0;
  double time_step_ = 0.0;
  double max_overlap_seen_ = 0.0;
  std::size_t steps_ = 0;
  std::size_t last_output_step_ = 0;
  bool output_written_ = false;
  bool cancelled_ = false;
  std::string status_ = "idle";
};

} // namespace fem
