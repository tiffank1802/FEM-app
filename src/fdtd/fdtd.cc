#include <fem/fdtd/fdtd.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace fem {
namespace {

void validate_parameters(const FdtdParameters &parameters) {
  if (!(parameters.courant > 0.0) || parameters.courant > 1.0) {
    throw std::invalid_argument("FDTD: the Courant factor must be in (0, 1]");
  }
  if (!(parameters.pml_order > 0.0) || !std::isfinite(parameters.pml_order)) {
    throw std::invalid_argument("FDTD: the PML grading order must be positive");
  }
  if (!(parameters.pml_target_reflection > 0.0) ||
      parameters.pml_target_reflection >= 1.0) {
    throw std::invalid_argument("FDTD: the PML target reflection must be in (0, 1)");
  }
}

void validate_materials(const std::vector<double> &values, std::size_t expected,
                        const char *name) {
  if (values.size() != expected) {
    throw std::invalid_argument(std::string("FDTD: ") + name + " needs " +
                                std::to_string(expected) + " values, got " +
                                std::to_string(values.size()));
  }
  for (const double value : values) {
    if (!(value > 0.0) || !std::isfinite(value)) {
      throw std::invalid_argument(std::string("FDTD: ") + name +
                                  " values must be positive and finite");
    }
  }
}

void validate_pulse(const GaussianPulse &pulse) {
  if (!(pulse.tau > 0.0) || !std::isfinite(pulse.tau)) {
    throw std::invalid_argument("FDTD: the Gaussian pulse width must be positive");
  }
  if (!std::isfinite(pulse.amplitude) || !std::isfinite(pulse.t0)) {
    throw std::invalid_argument("FDTD: the Gaussian pulse parameters must be finite");
  }
}

double largest_refractive_index(const std::vector<double> &eps_r,
                                const std::vector<double> &mu_r) {
  double n_max = 0.0;
  for (std::size_t i = 0; i < eps_r.size(); ++i) {
    n_max = std::max(n_max, std::sqrt(eps_r[i] * mu_r[i]));
  }
  return n_max;
}

double smallest_refractive_index(const std::vector<double> &eps_r,
                                 const std::vector<double> &mu_r) {
  double n_min = std::numeric_limits<double>::max();
  for (std::size_t i = 0; i < eps_r.size(); ++i) {
    n_min = std::min(n_min, std::sqrt(eps_r[i] * mu_r[i]));
  }
  return n_min;
}

/// Graded conductivity of the absorbing layer,
/// sigma(d) = sigma_max (d / thickness)^order, with sigma_max sized for the
/// requested round-trip reflection.
class ConductivityProfile {
public:
  ConductivityProfile(double thickness, double order, double target_reflection)
      : thickness_(thickness), order_(order) {
    if (!(thickness_ > 0.0)) {
      return;
    }
    const double impedance = std::sqrt(vacuum_permeability / vacuum_permittivity);
    sigma_max_ = -(order_ + 1.0) * std::log(target_reflection) /
                 (2.0 * impedance * thickness_);
  }

  double operator()(double depth) const {
    if (!(depth > 0.0) || sigma_max_ == 0.0) {
      return 0.0;
    }
    const double ratio = std::min(depth / thickness_, 1.0);
    return sigma_max_ * std::pow(ratio, order_);
  }

private:
  double thickness_;
  double order_;
  double sigma_max_ = 0.0;
};

} // namespace

double GaussianPulse::value(double t) const {
  const double z = (t - t0) / tau;
  return amplitude * std::exp(-z * z);
}

// ---------------------------------------------------------------------------
// Fdtd1D
// ---------------------------------------------------------------------------

Fdtd1D::Fdtd1D(std::size_t cells, double dx, FdtdParameters parameters)
    : cells_(cells), dx_(dx), parameters_(parameters) {
  if (cells_ < 2) {
    throw std::invalid_argument("Fdtd1D: at least two cells are required");
  }
  if (!(dx_ > 0.0) || !std::isfinite(dx_)) {
    throw std::invalid_argument("Fdtd1D: the cell size must be positive");
  }
  validate_parameters(parameters_);
  eps_r_.assign(cells_, 1.0);
  mu_r_.assign(cells_, 1.0);
  e_.assign(cells_ + 1, 0.0);
  h_.assign(cells_, 0.0);
  rebuild();
}

void Fdtd1D::set_eps_r(std::vector<double> eps_r) {
  if (steps_ > 0) {
    throw std::logic_error("Fdtd1D: materials cannot change after stepping");
  }
  validate_materials(eps_r, cells_, "eps_r");
  eps_r_ = std::move(eps_r);
  rebuild();
}

void Fdtd1D::set_mu_r(std::vector<double> mu_r) {
  if (steps_ > 0) {
    throw std::logic_error("Fdtd1D: materials cannot change after stepping");
  }
  validate_materials(mu_r, cells_, "mu_r");
  mu_r_ = std::move(mu_r);
  rebuild();
}

void Fdtd1D::set_materials(std::vector<double> eps_r, std::vector<double> mu_r) {
  if (steps_ > 0) {
    throw std::logic_error("Fdtd1D: materials cannot change after stepping");
  }
  validate_materials(eps_r, cells_, "eps_r");
  validate_materials(mu_r, cells_, "mu_r");
  eps_r_ = std::move(eps_r);
  mu_r_ = std::move(mu_r);
  rebuild();
}

void Fdtd1D::add_gaussian_source(std::size_t node, GaussianPulse pulse,
                                FdtdSourceKind kind) {
  if (node > cells_) {
    throw std::invalid_argument("Fdtd1D: source node out of range");
  }
  validate_pulse(pulse);
  sources_.push_back({node, pulse, kind});
}

void Fdtd1D::rebuild() {
  const double n_max = largest_refractive_index(eps_r_, mu_r_);
  const double n_min = smallest_refractive_index(eps_r_, mu_r_);
  if (parameters_.courant > n_max * n_min) {
    throw std::invalid_argument(
        "Fdtd1D: the Courant factor exceeds the stability limit of the materials");
  }
  time_step_ = parameters_.courant * dx_ / (vacuum_speed_of_light * n_max);

  const std::size_t nodes = cells_ + 1;
  ca_e_.assign(nodes, 1.0);
  cb_e_.assign(nodes, 0.0);
  ca_h_.assign(cells_, 1.0);
  cb_h_.assign(cells_, 0.0);

  // Relative permittivity at the E nodes: mean of the adjacent cells, with
  // the edge nodes taking the boundary cell.
  std::vector<double> eps_node(nodes);
  for (std::size_t i = 0; i < nodes; ++i) {
    if (i == 0) {
      eps_node[i] = eps_r_.front();
    } else if (i == cells_) {
      eps_node[i] = eps_r_.back();
    } else {
      eps_node[i] = 0.5 * (eps_r_[i - 1] + eps_r_[i]);
    }
  }

  // Conductivity of the absorbing layer at the E nodes and H centres.
  std::vector<double> sigma_e(nodes, 0.0);
  std::vector<double> sigma_m(cells_, 0.0);
  if (parameters_.boundary == FdtdBoundary::pml && parameters_.pml_layers > 0) {
    const double layers = static_cast<double>(parameters_.pml_layers);
    const double thickness = layers * dx_;
    const double length = static_cast<double>(cells_) * dx_;
    const ConductivityProfile profile(thickness, parameters_.pml_order,
                                      parameters_.pml_target_reflection);
    for (std::size_t i = 0; i < nodes; ++i) {
      const double x = static_cast<double>(i) * dx_;
      sigma_e[i] = std::max(profile(thickness - x), profile(x - (length - thickness)));
    }
    for (std::size_t i = 0; i < cells_; ++i) {
      const double x = (static_cast<double>(i) + 0.5) * dx_;
      const double sigma =
          std::max(profile(thickness - x), profile(x - (length - thickness)));
      // Impedance matching sigma_m / mu = sigma / eps keeps the layer
      // reflectionless for normal incidence.
      sigma_m[i] = sigma * (mu_r_[i] / eps_r_[i]) *
                   (vacuum_permeability / vacuum_permittivity);
    }
  }

  for (std::size_t i = 0; i < nodes; ++i) {
    const double eps = vacuum_permittivity * eps_node[i];
    const double loss = sigma_e[i] * time_step_ / (2.0 * eps);
    ca_e_[i] = (1.0 - loss) / (1.0 + loss);
    cb_e_[i] = (time_step_ / (eps * (1.0 + loss))) / dx_;
  }
  for (std::size_t i = 0; i < cells_; ++i) {
    const double mu = vacuum_permeability * mu_r_[i];
    const double loss = sigma_m[i] * time_step_ / (2.0 * mu);
    ca_h_[i] = (1.0 - loss) / (1.0 + loss);
    cb_h_[i] = (time_step_ / (mu * (1.0 + loss))) / dx_;
  }
}

void Fdtd1D::step() {
  for (std::size_t i = 0; i < cells_; ++i) {
    h_[i] = ca_h_[i] * h_[i] - cb_h_[i] * (e_[i + 1] - e_[i]);
  }

  const double e0_old = e_.front();
  const double e1_old = e_[1];
  const double en1_old = e_[cells_ - 1];
  const double en_old = e_.back();

  for (std::size_t i = 1; i < cells_; ++i) {
    e_[i] = ca_e_[i] * e_[i] - cb_e_[i] * (h_[i] - h_[i - 1]);
  }

  apply_boundaries(e0_old, e1_old, en1_old, en_old);

  const double t = time_ + time_step_;
  for (const Source &source : sources_) {
    const double value = source.pulse.value(t);
    if (source.kind == FdtdSourceKind::soft) {
      e_[source.node] += value;
    } else {
      e_[source.node] = value;
    }
  }
  time_ = t;
  ++steps_;
}

void Fdtd1D::run(std::size_t steps) {
  for (std::size_t i = 0; i < steps; ++i) {
    step();
  }
}

void Fdtd1D::apply_boundaries(double e0_old, double e1_old, double en1_old,
                              double en_old) {
  switch (parameters_.boundary) {
  case FdtdBoundary::pec:
    e_.front() = 0.0;
    e_.back() = 0.0;
    break;
  case FdtdBoundary::mur:
  case FdtdBoundary::pml: {
    const double s = vacuum_speed_of_light * time_step_ / dx_;
    const double k = (s - 1.0) / (s + 1.0);
    e_.front() = e1_old + k * (e_[1] - e0_old);
    e_.back() = en1_old + k * (e_[cells_ - 1] - en_old);
    break;
  }
  }
}

void Fdtd1D::write_field_csv(std::ostream &out) const {
  out << "# fem FDTD 1D snapshot\n";
  out << "# time=" << time_ << " step=" << steps_ << " dx=" << dx_
      << " dt=" << time_step_ << '\n';
  out << "x,E\n";
  for (std::size_t i = 0; i <= cells_; ++i) {
    out << static_cast<double>(i) * dx_ << ',' << e_[i] << '\n';
  }
  out << '\n';
  out << "# H at the cell centres\n";
  out << "x,H\n";
  for (std::size_t i = 0; i < cells_; ++i) {
    out << (static_cast<double>(i) + 0.5) * dx_ << ',' << h_[i] << '\n';
  }
}

std::string Fdtd1D::field_csv() const {
  std::ostringstream out;
  write_field_csv(out);
  return out.str();
}

// ---------------------------------------------------------------------------
// Fdtd2D
// ---------------------------------------------------------------------------

Fdtd2D::Fdtd2D(std::size_t nx, std::size_t ny, double dx, double dy,
               FdtdParameters parameters)
    : nx_(nx), ny_(ny), dx_(dx), dy_(dy), parameters_(parameters) {
  if (nx_ < 2 || ny_ < 2) {
    throw std::invalid_argument("Fdtd2D: at least two cells per direction are required");
  }
  if (!(dx_ > 0.0) || !std::isfinite(dx_) || !(dy_ > 0.0) || !std::isfinite(dy_)) {
    throw std::invalid_argument("Fdtd2D: the cell sizes must be positive");
  }
  validate_parameters(parameters_);
  eps_r_.assign(nx_ * ny_, 1.0);
  mu_r_.assign(nx_ * ny_, 1.0);
  e_.assign((nx_ + 1) * (ny_ + 1), 0.0);
  hx_.assign((nx_ + 1) * ny_, 0.0);
  hy_.assign(nx_ * (ny_ + 1), 0.0);
  e_old_.assign(e_.size(), 0.0);
  rebuild();
}

void Fdtd2D::set_eps_r(std::vector<double> eps_r) {
  if (steps_ > 0) {
    throw std::logic_error("Fdtd2D: materials cannot change after stepping");
  }
  validate_materials(eps_r, nx_ * ny_, "eps_r");
  eps_r_ = std::move(eps_r);
  rebuild();
}

void Fdtd2D::set_mu_r(std::vector<double> mu_r) {
  if (steps_ > 0) {
    throw std::logic_error("Fdtd2D: materials cannot change after stepping");
  }
  validate_materials(mu_r, nx_ * ny_, "mu_r");
  mu_r_ = std::move(mu_r);
  rebuild();
}

void Fdtd2D::set_materials(std::vector<double> eps_r, std::vector<double> mu_r) {
  if (steps_ > 0) {
    throw std::logic_error("Fdtd2D: materials cannot change after stepping");
  }
  validate_materials(eps_r, nx_ * ny_, "eps_r");
  validate_materials(mu_r, nx_ * ny_, "mu_r");
  eps_r_ = std::move(eps_r);
  mu_r_ = std::move(mu_r);
  rebuild();
}

void Fdtd2D::add_gaussian_source(std::size_t i, std::size_t j, GaussianPulse pulse,
                                FdtdSourceKind kind) {
  if (i > nx_ || j > ny_) {
    throw std::invalid_argument("Fdtd2D: source node out of range");
  }
  validate_pulse(pulse);
  sources_.push_back({i, j, pulse, kind});
}

void Fdtd2D::rebuild() {
  const double n_max = largest_refractive_index(eps_r_, mu_r_);
  const double n_min = smallest_refractive_index(eps_r_, mu_r_);
  if (parameters_.courant > n_max * n_min) {
    throw std::invalid_argument(
        "Fdtd2D: the Courant factor exceeds the stability limit of the materials");
  }
  const double inverse_spacing =
      std::sqrt(1.0 / (dx_ * dx_) + 1.0 / (dy_ * dy_));
  time_step_ = parameters_.courant /
               (vacuum_speed_of_light * n_max * inverse_spacing);

  ca_e_.assign(e_.size(), 1.0);
  cb_e_.assign(e_.size(), 0.0);
  ca_hx_.assign(hx_.size(), 1.0);
  cb_hx_.assign(hx_.size(), 0.0);
  ca_hy_.assign(hy_.size(), 1.0);
  cb_hy_.assign(hy_.size(), 0.0);

  const auto eps_at = [this](std::size_t a, std::size_t b) { return eps_r_[b * nx_ + a]; };
  const auto mu_at = [this](std::size_t a, std::size_t b) { return mu_r_[b * nx_ + a]; };
  const auto average = [](const auto &accessor, std::size_t a0, std::size_t a1,
                         std::size_t b0, std::size_t b1) {
    double sum = 0.0;
    std::size_t count = 0;
    for (std::size_t b = b0; b < b1; ++b) {
      for (std::size_t a = a0; a < a1; ++a) {
        sum += accessor(a, b);
        ++count;
      }
    }
    return sum / static_cast<double>(count);
  };

  // Conductivity of the absorbing layer, per direction and summed at a point.
  const double layers = static_cast<double>(parameters_.pml_layers);
  const double thickness_x = layers * dx_;
  const double thickness_y = layers * dy_;
  const bool has_layer =
      parameters_.boundary == FdtdBoundary::pml && parameters_.pml_layers > 0;
  const ConductivityProfile profile_x(thickness_x, parameters_.pml_order,
                                      parameters_.pml_target_reflection);
  const ConductivityProfile profile_y(thickness_y, parameters_.pml_order,
                                      parameters_.pml_target_reflection);
  const double length_x = static_cast<double>(nx_) * dx_;
  const double length_y = static_cast<double>(ny_) * dy_;
  const auto sigma_x = [&](double x) {
    if (!has_layer) {
      return 0.0;
    }
    return std::max(profile_x(thickness_x - x), profile_x(x - (length_x - thickness_x)));
  };
  const auto sigma_y = [&](double y) {
    if (!has_layer) {
      return 0.0;
    }
    return std::max(profile_y(thickness_y - y), profile_y(y - (length_y - thickness_y)));
  };
  // E_z nodes.
  for (std::size_t j = 0; j <= ny_; ++j) {
    for (std::size_t i = 0; i <= nx_; ++i) {
      const std::size_t k = e_index(i, j);
      const double eps =
          vacuum_permittivity *
          average(eps_at, i > 0 ? i - 1 : 0, i < nx_ ? i + 1 : nx_,
                  j > 0 ? j - 1 : 0, j < ny_ ? j + 1 : ny_);
      const double sigma =
          std::max(sigma_x(static_cast<double>(i) * dx_),
                   sigma_y(static_cast<double>(j) * dy_));
      const double loss = sigma * time_step_ / (2.0 * eps);
      ca_e_[k] = (1.0 - loss) / (1.0 + loss);
      cb_e_[k] = time_step_ / (eps * (1.0 + loss));
    }
  }

  // H_x edges.
  for (std::size_t j = 0; j < ny_; ++j) {
    for (std::size_t i = 0; i <= nx_; ++i) {
      const std::size_t k = hx_index(i, j);
      const double mu =
          vacuum_permeability *
          average(mu_at, i > 0 ? i - 1 : 0, i < nx_ ? i + 1 : nx_, j, j + 1);
      const double eps =
          vacuum_permittivity *
          average(eps_at, i > 0 ? i - 1 : 0, i < nx_ ? i + 1 : nx_, j, j + 1);
      const double sigma =
          std::max(sigma_x(static_cast<double>(i) * dx_),
                   sigma_y((static_cast<double>(j) + 0.5) * dy_));
      // Impedance matching sigma_m / mu = sigma / eps turns the magnetic loss
      // into sigma dt / (2 eps).
      const double loss = sigma * time_step_ / (2.0 * eps);
      const double denom = 1.0 + loss;
      ca_hx_[k] = (1.0 - loss) / denom;
      cb_hx_[k] = time_step_ / (mu * denom);
    }
  }

  // H_y edges.
  for (std::size_t j = 0; j <= ny_; ++j) {
    for (std::size_t i = 0; i < nx_; ++i) {
      const std::size_t k = hy_index(i, j);
      const double mu =
          vacuum_permeability * average(mu_at, i, i + 1, j > 0 ? j - 1 : 0, j < ny_ ? j + 1 : ny_);
      const double eps =
          vacuum_permittivity * average(eps_at, i, i + 1, j > 0 ? j - 1 : 0, j < ny_ ? j + 1 : ny_);
      const double sigma =
          std::max(sigma_x((static_cast<double>(i) + 0.5) * dx_),
                   sigma_y(static_cast<double>(j) * dy_));
      // Impedance matching sigma_m / mu = sigma / eps turns the magnetic loss
      // into sigma dt / (2 eps).
      const double loss = sigma * time_step_ / (2.0 * eps);
      const double denom = 1.0 + loss;
      ca_hy_[k] = (1.0 - loss) / denom;
      cb_hy_[k] = time_step_ / (mu * denom);
    }
  }
}

void Fdtd2D::step() {
  // H_x = H_x - dt / mu * dE_z/dy
  for (std::size_t j = 0; j < ny_; ++j) {
    for (std::size_t i = 0; i <= nx_; ++i) {
      const std::size_t k = hx_index(i, j);
      hx_[k] = ca_hx_[k] * hx_[k] -
               cb_hx_[k] * (e_[e_index(i, j + 1)] - e_[e_index(i, j)]) / dy_;
    }
  }
  // H_y = H_y + dt / mu * dE_z/dx
  for (std::size_t j = 0; j <= ny_; ++j) {
    for (std::size_t i = 0; i < nx_; ++i) {
      const std::size_t k = hy_index(i, j);
      hy_[k] = ca_hy_[k] * hy_[k] +
               cb_hy_[k] * (e_[e_index(i + 1, j)] - e_[e_index(i, j)]) / dx_;
    }
  }

  e_old_ = e_;
  // E_z = E_z + dt / eps * (dH_y/dx - dH_x/dy)
  for (std::size_t j = 1; j < ny_; ++j) {
    for (std::size_t i = 1; i < nx_; ++i) {
      const std::size_t k = e_index(i, j);
      e_[k] = ca_e_[k] * e_[k] +
              cb_e_[k] * ((hy_[hy_index(i, j)] - hy_[hy_index(i - 1, j)]) / dx_ -
                          (hx_[hx_index(i, j)] - hx_[hx_index(i, j - 1)]) / dy_);
    }
  }

  apply_boundaries(e_old_);

  const double t = time_ + time_step_;
  for (const Source &source : sources_) {
    const std::size_t k = e_index(source.i, source.j);
    const double value = source.pulse.value(t);
    if (source.kind == FdtdSourceKind::soft) {
      e_[k] += value;
    } else {
      e_[k] = value;
    }
  }
  time_ = t;
  ++steps_;
}

void Fdtd2D::run(std::size_t steps) {
  for (std::size_t i = 0; i < steps; ++i) {
    step();
  }
}

void Fdtd2D::apply_boundaries(const std::vector<double> &e_old) {
  if (parameters_.boundary == FdtdBoundary::pec) {
    for (std::size_t i = 0; i <= nx_; ++i) {
      e_[e_index(i, 0)] = 0.0;
      e_[e_index(i, ny_)] = 0.0;
    }
    for (std::size_t j = 0; j <= ny_; ++j) {
      e_[e_index(0, j)] = 0.0;
      e_[e_index(nx_, j)] = 0.0;
    }
    return;
  }

  const double sx = vacuum_speed_of_light * time_step_ / dx_;
  const double sy = vacuum_speed_of_light * time_step_ / dy_;
  const double kx = (sx - 1.0) / (sx + 1.0);
  const double ky = (sy - 1.0) / (sy + 1.0);

  for (std::size_t j = 1; j < ny_; ++j) {
    const std::size_t left = e_index(0, j);
    const std::size_t left_in = e_index(1, j);
    e_[left] = e_old[left_in] + kx * (e_[left_in] - e_old[left]);
    const std::size_t right = e_index(nx_, j);
    const std::size_t right_in = e_index(nx_ - 1, j);
    e_[right] = e_old[right_in] + kx * (e_[right_in] - e_old[right]);
  }
  for (std::size_t i = 1; i < nx_; ++i) {
    const std::size_t bottom = e_index(i, 0);
    const std::size_t bottom_in = e_index(i, 1);
    e_[bottom] = e_old[bottom_in] + ky * (e_[bottom_in] - e_old[bottom]);
    const std::size_t top = e_index(i, ny_);
    const std::size_t top_in = e_index(i, ny_ - 1);
    e_[top] = e_old[top_in] + ky * (e_[top_in] - e_old[top]);
  }

  e_[e_index(0, 0)] = 0.0;
  e_[e_index(nx_, 0)] = 0.0;
  e_[e_index(0, ny_)] = 0.0;
  e_[e_index(nx_, ny_)] = 0.0;
}

double Fdtd2D::e_z(std::size_t i, std::size_t j) const {
  if (i > nx_ || j > ny_) {
    throw std::out_of_range("Fdtd2D::e_z: node out of range");
  }
  return e_[e_index(i, j)];
}

double Fdtd2D::h_x(std::size_t i, std::size_t j) const {
  if (i > nx_ || j >= ny_) {
    throw std::out_of_range("Fdtd2D::h_x: edge out of range");
  }
  return hx_[hx_index(i, j)];
}

double Fdtd2D::h_y(std::size_t i, std::size_t j) const {
  if (i >= nx_ || j > ny_) {
    throw std::out_of_range("Fdtd2D::h_y: edge out of range");
  }
  return hy_[hy_index(i, j)];
}

void Fdtd2D::write_field_csv(std::ostream &out) const {
  out << "# fem FDTD 2D snapshot\n";
  out << "# time=" << time_ << " step=" << steps_ << " dx=" << dx_
      << " dy=" << dy_ << " dt=" << time_step_ << '\n';
  out << "x,y,E_z\n";
  for (std::size_t j = 0; j <= ny_; ++j) {
    for (std::size_t i = 0; i <= nx_; ++i) {
      out << static_cast<double>(i) * dx_ << ',' << static_cast<double>(j) * dy_
          << ',' << e_[e_index(i, j)] << '\n';
    }
  }
  out << '\n';
  out << "# H_x at (i dx, (j + 1/2) dy)\n";
  out << "x,y,H_x\n";
  for (std::size_t j = 0; j < ny_; ++j) {
    for (std::size_t i = 0; i <= nx_; ++i) {
      out << static_cast<double>(i) * dx_ << ','
          << (static_cast<double>(j) + 0.5) * dy_ << ',' << hx_[hx_index(i, j)]
          << '\n';
    }
  }
  out << '\n';
  out << "# H_y at ((i + 1/2) dx, j dy)\n";
  out << "x,y,H_y\n";
  for (std::size_t j = 0; j <= ny_; ++j) {
    for (std::size_t i = 0; i < nx_; ++i) {
      out << (static_cast<double>(i) + 0.5) * dx_ << ','
          << static_cast<double>(j) * dy_ << ',' << hy_[hy_index(i, j)] << '\n';
    }
  }
}

std::string Fdtd2D::field_csv() const {
  std::ostringstream out;
  write_field_csv(out);
  return out.str();
}

} // namespace fem
