#pragma once

#include <cstddef>
#include <iosfwd>
#include <string>
#include <vector>

namespace fem {

/// Absorbing boundary treatment at the edges of an FDTD domain.
enum class FdtdBoundary {
  /// Perfect electric conductor: reflecting walls, useful for closed cavities.
  pec,
  /// First-order Mur one-way wave condition on the outermost field nodes.
  mur,
  /// Graded, impedance-matched conductivity layer (PML-like sponge) backed by
  /// a Mur edge.
  pml,
};

/// How a source injects its waveform into the field.
enum class FdtdSourceKind {
  /// Adds the waveform to the field at the source point (linear superposition).
  soft,
  /// Overwrites the field at the source point with the waveform.
  hard,
};

/// Gaussian pulse g(t) = amplitude * exp(-((t - t0) / tau)^2).
struct GaussianPulse {
  /// Peak value of the waveform.
  double amplitude = 1.0;
  /// Delay in s: the pulse peaks at t = t0.
  double t0 = 0.0;
  /// Half-width in s; must be positive.
  double tau = 1.0;

  /// Waveform value at time t in s.
  double value(double t) const;
};

/// Vacuum permittivity in F/m.
inline constexpr double vacuum_permittivity = 8.8541878128e-12;
/// Vacuum permeability in H/m.
inline constexpr double vacuum_permeability = 1.25663706212e-6;
/// Speed of light in vacuum in m/s.
inline constexpr double vacuum_speed_of_light = 299792458.0;

/// Shared FDTD settings.
struct FdtdParameters {
  /// Courant factor S in (0, 1]. The time step follows from it, the cell sizes
  /// and the largest refractive index in the material arrays.
  double courant = 0.5;

  /// Boundary treatment at the domain edges.
  FdtdBoundary boundary = FdtdBoundary::pml;

  /// Thickness of the conductivity layer, in cells; 0 disables the layer.
  unsigned int pml_layers = 10;

  /// Polynomial order of the conductivity grading.
  double pml_order = 3.0;

  /// Target round-trip reflection of the layer, in (0, 1).
  double pml_target_reflection = 1e-6;
};

/// 1D Yee-grid FDTD solver for the (E_z, H_y) Maxwell system in a
/// non-dispersive medium.
///
/// E_z lives on the cell nodes (cells + 1 values) and H_y on the cell centres
/// (cells values). One relative permittivity and permeability is stored per
/// cell; values at the nodes are averaged from the adjacent cells. The time
/// step is dt = S dx / (c0 n_max), with S the Courant factor and n_max the
/// largest refractive index, so the explicit Yee scheme is stable for S <= 1.
///
/// A Gaussian pulse can be injected at any node as a soft source (added to the
/// field) or a hard source (overwrites it). The edges are closed with a perfect
/// conductor, a first-order Mur condition, or a graded, impedance-matched
/// conductivity layer (PML-like) backed by Mur.
class Fdtd1D {
public:
  /// @param cells number of Yee cells, at least 2.
  /// @param dx cell size in m, positive.
  /// @param parameters scheme settings.
  /// @throws std::invalid_argument for a non-positive cell count or size or an
  ///         out-of-range parameter.
  Fdtd1D(std::size_t cells, double dx, FdtdParameters parameters = {});

  /// Sets the relative permittivity per cell. Values must be positive and
  /// finite; the time step is recomputed from the new refractive index.
  ///
  /// @throws std::invalid_argument for a wrong size or a non-positive value.
  /// @throws std::logic_error when the simulation already stepped.
  void set_eps_r(std::vector<double> eps_r);

  /// Sets the relative permeability per cell, with the same rules as
  /// set_eps_r().
  void set_mu_r(std::vector<double> mu_r);

  /// Sets both material arrays at once.
  void set_materials(std::vector<double> eps_r, std::vector<double> mu_r);

  /// Adds a Gaussian pulse source at @p node (0 <= node <= cells()).
  ///
  /// @throws std::invalid_argument for an out-of-range node or a pulse width
  ///         that is not positive.
  void add_gaussian_source(std::size_t node, GaussianPulse pulse,
                           FdtdSourceKind kind = FdtdSourceKind::soft);

  /// Advances the fields by one time step.
  void step();

  /// Advances the fields by @p steps time steps.
  void run(std::size_t steps);

  std::size_t cells() const noexcept { return cells_; }
  double dx() const noexcept { return dx_; }
  /// Courant-stable time step in s.
  double time_step() const noexcept { return time_step_; }
  /// Simulated time in s.
  double time() const noexcept { return time_; }
  /// Number of time steps taken.
  std::size_t steps() const noexcept { return steps_; }

  /// E_z at the nodes (cells + 1 values).
  const std::vector<double> &e_field() const noexcept { return e_; }
  /// H_y at the cell centres (cells values).
  const std::vector<double> &h_field() const noexcept { return h_; }

  /// CSV snapshot: an E table at the nodes and an H table at the cell
  /// centres, each preceded by a comment line.
  std::string field_csv() const;
  /// Writes field_csv() to @p out.
  void write_field_csv(std::ostream &out) const;

private:
  struct Source {
    std::size_t node = 0;
    GaussianPulse pulse;
    FdtdSourceKind kind = FdtdSourceKind::soft;
  };

  void rebuild();
  void apply_boundaries(double e0_old, double e1_old, double en1_old, double en_old);

  std::size_t cells_;
  double dx_;
  FdtdParameters parameters_;
  std::vector<double> eps_r_;
  std::vector<double> mu_r_;
  std::vector<double> e_;
  std::vector<double> h_;
  std::vector<double> ca_e_;
  std::vector<double> cb_e_;
  std::vector<double> ca_h_;
  std::vector<double> cb_h_;
  std::vector<Source> sources_;
  double time_step_ = 0.0;
  double time_ = 0.0;
  std::size_t steps_ = 0;
};

/// 2D Yee-grid FDTD solver for the TM_z Maxwell system (E_z, H_x, H_y) in a
/// non-dispersive medium.
///
/// E_z lives on the (nx + 1) x (ny + 1) nodes, H_x on the horizontal edges
/// ((nx + 1) x ny) and H_y on the vertical edges (nx x (ny + 1)). One relative
/// permittivity and permeability is stored per cell and averaged at the field
/// locations. The time step is
/// dt = S / (c0 n_max sqrt(1/dx^2 + 1/dy^2)), stable for S <= 1.
///
/// Sources and boundaries work as in Fdtd1D; on the edges the Mur condition
/// runs along the normal direction and the corners are held at zero.
class Fdtd2D {
public:
  /// @param nx number of cells along x, at least 2.
  /// @param ny number of cells along y, at least 2.
  /// @param dx cell size along x in m, positive.
  /// @param dy cell size along y in m, positive.
  /// @param parameters scheme settings.
  /// @throws std::invalid_argument for a non-positive cell count or size or an
  ///         out-of-range parameter.
  Fdtd2D(std::size_t nx, std::size_t ny, double dx, double dy,
         FdtdParameters parameters = {});

  /// Sets the relative permittivity per cell (nx * ny values), with the same
  /// rules as Fdtd1D::set_eps_r().
  void set_eps_r(std::vector<double> eps_r);

  /// Sets the relative permeability per cell, with the same rules as
  /// Fdtd1D::set_eps_r().
  void set_mu_r(std::vector<double> mu_r);

  /// Sets both material arrays at once.
  void set_materials(std::vector<double> eps_r, std::vector<double> mu_r);

  /// Adds a Gaussian pulse source at the node (@p i, @p j) with
  /// 0 <= i <= nx and 0 <= j <= ny.
  ///
  /// @throws std::invalid_argument for an out-of-range node or a pulse width
  ///         that is not positive.
  void add_gaussian_source(std::size_t i, std::size_t j, GaussianPulse pulse,
                           FdtdSourceKind kind = FdtdSourceKind::soft);

  /// Advances the fields by one time step.
  void step();

  /// Advances the fields by @p steps time steps.
  void run(std::size_t steps);

  std::size_t cells_x() const noexcept { return nx_; }
  std::size_t cells_y() const noexcept { return ny_; }
  double dx() const noexcept { return dx_; }
  double dy() const noexcept { return dy_; }
  /// Courant-stable time step in s.
  double time_step() const noexcept { return time_step_; }
  /// Simulated time in s.
  double time() const noexcept { return time_; }
  /// Number of time steps taken.
  std::size_t steps() const noexcept { return steps_; }

  /// E_z at the ((nx + 1) x (ny + 1)) nodes, row-major with x fastest.
  const std::vector<double> &e_z_field() const noexcept { return e_; }
  /// H_x at the ((nx + 1) x ny) horizontal edges, row-major with x fastest.
  const std::vector<double> &h_x_field() const noexcept { return hx_; }
  /// H_y at the (nx x (ny + 1)) vertical edges, row-major with x fastest.
  const std::vector<double> &h_y_field() const noexcept { return hy_; }

  /// E_z at node (@p i, @p j).
  double e_z(std::size_t i, std::size_t j) const;
  /// H_x at edge (@p i, @p j), 0 <= i <= nx and 0 <= j < ny.
  double h_x(std::size_t i, std::size_t j) const;
  /// H_y at edge (@p i, @p j), 0 <= i < nx and 0 <= j <= ny.
  double h_y(std::size_t i, std::size_t j) const;

  /// CSV snapshot: tables for E_z, H_x and H_y, each preceded by a comment
  /// line with the field location.
  std::string field_csv() const;
  /// Writes field_csv() to @p out.
  void write_field_csv(std::ostream &out) const;

private:
  struct Source {
    std::size_t i = 0;
    std::size_t j = 0;
    GaussianPulse pulse;
    FdtdSourceKind kind = FdtdSourceKind::soft;
  };

  std::size_t e_index(std::size_t i, std::size_t j) const { return j * (nx_ + 1) + i; }
  std::size_t hx_index(std::size_t i, std::size_t j) const { return j * (nx_ + 1) + i; }
  std::size_t hy_index(std::size_t i, std::size_t j) const { return j * nx_ + i; }

  void rebuild();
  void apply_boundaries(const std::vector<double> &e_old);

  std::size_t nx_;
  std::size_t ny_;
  double dx_;
  double dy_;
  FdtdParameters parameters_;
  std::vector<double> eps_r_;
  std::vector<double> mu_r_;
  std::vector<double> e_;
  std::vector<double> hx_;
  std::vector<double> hy_;
  std::vector<double> e_old_;
  std::vector<double> ca_e_;
  std::vector<double> cb_e_;
  std::vector<double> ca_hx_;
  std::vector<double> cb_hx_;
  std::vector<double> ca_hy_;
  std::vector<double> cb_hy_;
  std::vector<Source> sources_;
  double time_step_ = 0.0;
  double time_ = 0.0;
  std::size_t steps_ = 0;
};

} // namespace fem
