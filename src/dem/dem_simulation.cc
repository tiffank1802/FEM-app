#include <fem/dem/dem_simulation.h>

#include <deal.II/base/numbers.h>
#include <deal.II/fe/mapping_q1.h>
#include <deal.II/grid/grid_tools.h>
#include <deal.II/particles/data_out.h>
#include <deal.II/particles/particle_handler.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace fem {
namespace {

/// Volume of a ball of the given radius: 2r in 1D, pi r^2 in 2D, 4/3 pi r^3 in 3D.
double ball_volume(const double radius, const int dim) {
  switch (dim) {
  case 1:
    return 2.0 * radius;
  case 2:
    return dealii::numbers::PI * radius * radius;
  case 3:
    return 4.0 / 3.0 * dealii::numbers::PI * radius * radius * radius;
  default:
    throw std::logic_error("DEM: unsupported dimension " + std::to_string(dim));
  }
}

std::string format_step(const std::size_t step) {
  std::ostringstream stream;
  stream << std::setw(5) << std::setfill('0') << step;
  return stream.str();
}

} // namespace

template <int dim>
DemSimulation<dim>::DemSimulation(const dealii::Triangulation<dim> &triangulation,
                                  DemParameters parameters)
  : triangulation_(triangulation)
  , parameters_(std::move(parameters))
{
  validate_parameters();
  compute_domain();
  initialize_particles();
  record_energy();
}

template <int dim> void DemSimulation<dim>::validate_parameters() const {
  const DemParameters &p = parameters_;
  const auto require = [](const bool condition, const std::string &message) {
    if (!condition) {
      throw std::invalid_argument("DEM: " + message);
    }
  };

  require(p.particle_count > 0, "particle_count must be positive");
  require(p.min_radius > 0.0, "min_radius must be positive");
  require(p.max_radius >= p.min_radius, "max_radius must be at least min_radius");
  require(p.density > 0.0, "density must be positive");
  require(p.gravity >= 0.0, "gravity must be non-negative");
  require(p.stiffness > 0.0, "stiffness must be positive");
  require(p.damping >= 0.0, "damping must be non-negative");
  require(p.friction >= 0.0, "friction must be non-negative");
  require(p.time_step >= 0.0,
          "time_step must be non-negative (0 selects the automatic estimate)");
  require(p.end_time > 0.0, "end_time must be positive");
  require(p.output_interval >= 1, "output_interval must be at least one step");
  require(!p.output_prefix.empty(), "output_prefix must not be empty");
  require(p.time_step_safety > 0.0 && p.time_step_safety <= 1.0,
          "time_step_safety must be in (0, 1]");
}

template <int dim> void DemSimulation<dim>::compute_domain() {
  bool initialized = false;
  for (const auto &cell : triangulation_.active_cell_iterators()) {
    for (unsigned int vertex = 0; vertex < cell->n_vertices(); ++vertex) {
      const dealii::Point<dim> &point = cell->vertex(vertex);
      for (unsigned int d = 0; d < dim; ++d) {
        if (!initialized) {
          lower_[d] = point[d];
          upper_[d] = point[d];
        } else {
          lower_[d] = std::min(lower_[d], point[d]);
          upper_[d] = std::max(upper_[d], point[d]);
        }
      }
      initialized = true;
    }
  }
  if (!initialized) {
    throw std::invalid_argument("DEM: the background triangulation is empty");
  }
  for (unsigned int d = 0; d < dim; ++d) {
    if (upper_[d] - lower_[d] <= 2.0 * parameters_.max_radius) {
      throw std::invalid_argument(
          "DEM: the background box is too small for the maximum particle radius in direction " +
          std::to_string(d));
    }
  }
}

template <int dim> void DemSimulation<dim>::initialize_particles() {
  particles_.clear();
  particles_.reserve(parameters_.particle_count);

  std::mt19937_64 generator(parameters_.seed);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  std::uniform_real_distribution<double> radius_distribution(parameters_.min_radius,
                                                             parameters_.max_radius);

  constexpr unsigned int max_placement_attempts = 10000;
  for (unsigned int n = 0; n < parameters_.particle_count; ++n) {
    Particle particle;
    particle.radius = radius_distribution(generator);
    particle.mass = parameters_.density * ball_volume(particle.radius, dim);

    bool placed = false;
    for (unsigned int attempt = 0; attempt < max_placement_attempts && !placed; ++attempt) {
      for (unsigned int d = 0; d < dim; ++d) {
        const double span = upper_[d] - lower_[d] - 2.0 * particle.radius;
        particle.position[d] = lower_[d] + particle.radius + span * uniform(generator);
      }

      placed = true;
      for (const Particle &other : particles_) {
        // Keep a small initial gap so no contact is active at t = 0.
        const double separation = 1.05 * (particle.radius + other.radius);
        if (particle.position.distance(other.position) < separation) {
          placed = false;
          break;
        }
      }
    }
    if (!placed) {
      throw std::runtime_error(
          "DEM: could not place particle " + std::to_string(n) +
          " without overlap; reduce particle_count or enlarge the background box");
    }
    particles_.push_back(particle);
  }
}

template <int dim> double DemSimulation<dim>::stable_time_step() const {
  double min_mass = std::numeric_limits<double>::max();
  for (const Particle &particle : particles_) {
    min_mass = std::min(min_mass, particle.mass);
  }

  // The stiffest contact is a pair of the lightest particles: a spring k on
  // the reduced mass m/2. The critical step of the damped oscillator is
  // dt = 2/omega * (sqrt(1 + zeta^2) - zeta).
  const double reduced_mass = 0.5 * min_mass;
  const double omega = std::sqrt(parameters_.stiffness / reduced_mass);
  const double damping_ratio =
      parameters_.damping / (2.0 * std::sqrt(parameters_.stiffness * reduced_mass));
  const double critical =
      (2.0 / omega) * (std::sqrt(1.0 + damping_ratio * damping_ratio) - damping_ratio);
  return parameters_.time_step_safety * critical;
}

template <int dim>
void DemSimulation<dim>::compute_forces(std::vector<dealii::Tensor<1, dim>> &forces) const {
  const std::size_t n = particles_.size();
  forces.assign(n, dealii::Tensor<1, dim>());

  // Gravity points along -e_last: the last coordinate is vertical.
  for (std::size_t i = 0; i < n; ++i) {
    forces[i][dim - 1] -= particles_[i].mass * parameters_.gravity;
  }

  const double stiffness = parameters_.stiffness;
  const double damping = parameters_.damping;
  const double friction = parameters_.friction;

  // Contact force applied to the second body of a contact. @p normal points
  // from the first body to the second, @p relative_velocity is v_second -
  // v_first and @p overlap is the penetration.
  const auto contact_force = [&](const dealii::Tensor<1, dim> &relative_velocity,
                                 const dealii::Tensor<1, dim> &normal,
                                 const double overlap) {
    const double normal_velocity = relative_velocity * normal;
    // Linear spring-dashpot, compression only.
    const double normal_force = std::max(0.0, stiffness * overlap - damping * normal_velocity);
    dealii::Tensor<1, dim> force = normal_force * normal;

    if (friction > 0.0 && normal_force > 0.0) {
      const dealii::Tensor<1, dim> tangential_velocity =
          relative_velocity - normal_velocity * normal;
      const double speed = tangential_velocity.norm();
      if (speed > 0.0) {
        // Regularised Coulomb friction: viscous up to the Coulomb cap.
        const double tangential_force = std::min(friction * normal_force, damping * speed);
        force -= (tangential_force / speed) * tangential_velocity;
      }
    }
    return force;
  };

  // Particle-particle contacts, brute force: O(N^2), fine for small N.
  for (std::size_t i = 0; i < n; ++i) {
    for (std::size_t j = i + 1; j < n; ++j) {
      const dealii::Tensor<1, dim> difference = particles_[j].position - particles_[i].position;
      const double distance = difference.norm();
      const double overlap = particles_[i].radius + particles_[j].radius - distance;
      if (overlap <= 0.0 || distance <= 0.0) {
        continue;
      }
      const dealii::Tensor<1, dim> normal = difference / distance;
      const dealii::Tensor<1, dim> relative_velocity =
          particles_[j].velocity - particles_[i].velocity;
      const dealii::Tensor<1, dim> force = contact_force(relative_velocity, normal, overlap);
      forces[i] -= force;
      forces[j] += force;
    }
  }

  // Wall contacts against the bounding box planes of the background mesh.
  for (std::size_t i = 0; i < n; ++i) {
    for (unsigned int d = 0; d < dim; ++d) {
      const double lower_overlap =
          particles_[i].radius - (particles_[i].position[d] - lower_[d]);
      if (lower_overlap > 0.0) {
        dealii::Tensor<1, dim> normal;
        normal = 0.0;
        normal[d] = 1.0;
        forces[i] += contact_force(particles_[i].velocity, normal, lower_overlap);
      }

      const double upper_overlap =
          particles_[i].radius - (upper_[d] - particles_[i].position[d]);
      if (upper_overlap > 0.0) {
        dealii::Tensor<1, dim> normal;
        normal = 0.0;
        normal[d] = -1.0;
        forces[i] += contact_force(particles_[i].velocity, normal, upper_overlap);
      }
    }
  }
}

template <int dim> void DemSimulation<dim>::take_step(const double dt) {
  std::vector<dealii::Tensor<1, dim>> forces;
  compute_forces(forces);

  for (std::size_t i = 0; i < particles_.size(); ++i) {
    Particle &particle = particles_[i];
    // Semi-implicit (symplectic) Euler: velocity first, then position.
    particle.velocity += (dt / particle.mass) * forces[i];
    particle.position += dt * particle.velocity;

    // Safety net against tunnelling: the box walls are impenetrable. The
    // contact model normally prevents this; the clamp only removes energy.
    for (unsigned int d = 0; d < dim; ++d) {
      if (particle.position[d] < lower_[d]) {
        particle.position[d] = lower_[d];
        particle.velocity[d] = std::max(particle.velocity[d], 0.0);
      } else if (particle.position[d] > upper_[d]) {
        particle.position[d] = upper_[d];
        particle.velocity[d] = std::min(particle.velocity[d], 0.0);
      }
    }
  }

  max_overlap_seen_ = std::max(max_overlap_seen_, max_overlap());
}

template <int dim> double DemSimulation<dim>::max_overlap() const {
  double maximum = 0.0;
  for (std::size_t i = 0; i < particles_.size(); ++i) {
    for (std::size_t j = i + 1; j < particles_.size(); ++j) {
      const double distance = particles_[i].position.distance(particles_[j].position);
      maximum = std::max(maximum, particles_[i].radius + particles_[j].radius - distance);
    }
    for (unsigned int d = 0; d < dim; ++d) {
      maximum = std::max(maximum, particles_[i].radius - (particles_[i].position[d] - lower_[d]));
      maximum = std::max(maximum, particles_[i].radius - (upper_[d] - particles_[i].position[d]));
    }
  }
  return std::max(0.0, maximum);
}

template <int dim> double DemSimulation<dim>::kinetic_energy() const {
  double energy = 0.0;
  for (const Particle &particle : particles_) {
    energy += 0.5 * particle.mass * particle.velocity.norm_square();
  }
  return energy;
}

template <int dim> double DemSimulation<dim>::gravitational_energy() const {
  double energy = 0.0;
  for (const Particle &particle : particles_) {
    energy += particle.mass * parameters_.gravity * (particle.position[dim - 1] - lower_[dim - 1]);
  }
  return energy;
}

template <int dim> double DemSimulation<dim>::elastic_energy() const {
  double energy = 0.0;
  for (std::size_t i = 0; i < particles_.size(); ++i) {
    for (std::size_t j = i + 1; j < particles_.size(); ++j) {
      const double distance = particles_[i].position.distance(particles_[j].position);
      const double overlap = particles_[i].radius + particles_[j].radius - distance;
      if (overlap > 0.0) {
        energy += 0.5 * parameters_.stiffness * overlap * overlap;
      }
    }
    for (unsigned int d = 0; d < dim; ++d) {
      const double lower_overlap =
          particles_[i].radius - (particles_[i].position[d] - lower_[d]);
      if (lower_overlap > 0.0) {
        energy += 0.5 * parameters_.stiffness * lower_overlap * lower_overlap;
      }
      const double upper_overlap =
          particles_[i].radius - (upper_[d] - particles_[i].position[d]);
      if (upper_overlap > 0.0) {
        energy += 0.5 * parameters_.stiffness * upper_overlap * upper_overlap;
      }
    }
  }
  return energy;
}

template <int dim> double DemSimulation<dim>::mechanical_energy() const {
  return kinetic_energy() + gravitational_energy() + elastic_energy();
}

template <int dim> void DemSimulation<dim>::record_energy() {
  energy_history_.push_back(mechanical_energy());
}

template <int dim> void DemSimulation<dim>::write_output(const std::size_t step) {
  const dealii::MappingQ1<dim> mapping;
  const unsigned int n_properties = dim + 2;
  dealii::Particles::ParticleHandler<dim> particle_handler(triangulation_, mapping, n_properties);

  for (std::size_t i = 0; i < particles_.size(); ++i) {
    const Particle &particle = particles_[i];
    const auto [cell, reference_position] = dealii::GridTools::find_active_cell_around_point(
        mapping, triangulation_, particle.position);

    std::vector<double> properties(n_properties, 0.0);
    for (unsigned int d = 0; d < dim; ++d) {
      properties[d] = particle.velocity[d];
    }
    properties[dim] = particle.radius;
    properties[dim + 1] = particle.mass;

    particle_handler.insert_particle(particle.position, reference_position,
                                     static_cast<dealii::types::particle_index>(i), cell,
                                     properties);
  }
  particle_handler.update_cached_numbers();

  std::vector<std::string> names;
  std::vector<dealii::DataComponentInterpretation::DataComponentInterpretation> interpretations;
  for (unsigned int d = 0; d < dim; ++d) {
    names.emplace_back("velocity");
    interpretations.push_back(dealii::DataComponentInterpretation::component_is_part_of_vector);
  }
  names.emplace_back("radius");
  interpretations.push_back(dealii::DataComponentInterpretation::component_is_scalar);
  names.emplace_back("mass");
  interpretations.push_back(dealii::DataComponentInterpretation::component_is_scalar);

  dealii::Particles::DataOut<dim> data_out;
  data_out.build_patches(particle_handler, names, interpretations);

  const std::string file = parameters_.output_prefix + "-" + format_step(step) + ".vtu";
  std::ofstream output(file);
  if (!output) {
    throw std::runtime_error("DEM: cannot open output file '" + file + "'");
  }
  data_out.write_vtu(output);
  if (!output) {
    throw std::runtime_error("DEM: failed to write output file '" + file + "'");
  }
  output_files_.push_back(file);
  last_output_step_ = step;
  record_energy();
}

template <int dim> void DemSimulation<dim>::run() {
  cancelled_ = false;
  output_files_.clear();
  energy_history_.clear();
  time_ = 0.0;
  steps_ = 0;
  last_output_step_ = 0;
  max_overlap_seen_ = max_overlap();
  time_step_ = parameters_.time_step > 0.0 ? parameters_.time_step : stable_time_step();
  if (!(time_step_ > 0.0) || !std::isfinite(time_step_)) {
    throw std::runtime_error("DEM: the time step estimate is not finite and positive");
  }

  status_ = "running";
  write_output(0);

  const double end_time = parameters_.end_time;
  while (time_ + 1e-12 * end_time < end_time) {
    if (cancelled_) {
      status_ = "cancelled";
      return;
    }
    const double dt = std::min(time_step_, end_time - time_);
    take_step(dt);
    time_ += dt;
    ++steps_;
    if (steps_ % parameters_.output_interval == 0) {
      write_output(steps_);
    }
  }
  if (last_output_step_ != steps_) {
    write_output(steps_);
  }
  status_ = "finished";
}

template <int dim> void DemSimulation<dim>::cancel() { cancelled_ = true; }

template <int dim> std::string DemSimulation<dim>::status() const { return status_; }

template <int dim> std::vector<dealii::Point<dim>> DemSimulation<dim>::positions() const {
  std::vector<dealii::Point<dim>> result;
  result.reserve(particles_.size());
  for (const Particle &particle : particles_) {
    result.push_back(particle.position);
  }
  return result;
}

template <int dim> std::vector<dealii::Tensor<1, dim>> DemSimulation<dim>::velocities() const {
  std::vector<dealii::Tensor<1, dim>> result;
  result.reserve(particles_.size());
  for (const Particle &particle : particles_) {
    result.push_back(particle.velocity);
  }
  return result;
}

template <int dim> std::vector<double> DemSimulation<dim>::radii() const {
  std::vector<double> result;
  result.reserve(particles_.size());
  for (const Particle &particle : particles_) {
    result.push_back(particle.radius);
  }
  return result;
}

template <int dim> std::vector<double> DemSimulation<dim>::masses() const {
  std::vector<double> result;
  result.reserve(particles_.size());
  for (const Particle &particle : particles_) {
    result.push_back(particle.mass);
  }
  return result;
}

template class DemSimulation<2>;
template class DemSimulation<3>;

} // namespace fem
