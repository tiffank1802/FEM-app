#pragma once

#include <deal.II/base/point.h>
#include <deal.II/base/smartpointer.h>
#include <deal.II/base/tensor.h>
#include <deal.II/base/types.h>
#include <deal.II/dofs/dof_handler.h>
#include <deal.II/lac/vector.h>

#include <cstddef>
#include <functional>
#include <vector>

namespace fem {

/// Volume-of-fluid (VOF) interface capturing on a finite-volume cell field.
///
/// The volume fraction `alpha` (1 = first phase, 0 = second phase) lives on
/// `FE_DGQ<dim>(0)`: one degree of freedom per active cell, so the field is
/// cell-wise constant and the transport is a classical finite-volume update
///
///     d/dt (alpha_i V_i) = - sum_faces F_f,
///     F_f = phi_f alpha_upwind + A_f,
///
/// with `phi_f = integral_faces u . n dS` the flux of the prescribed velocity
/// field `u(x, t)` through face `f` and `A_f` an anti-diffusive interface
/// compression flux. The velocity field is only sampled, never solved for; it
/// is expected to be divergence-free (the update is conservative even when it
/// is not, because every interior face flux is applied with opposite signs to
/// its two cells).
///
/// Interface sharpening is algebraic VOF: the anti-diffusive flux
///
///     A_f = compression * 0.5 * |phi_f| * (alpha_acceptor - alpha_donor)
///
/// counteracts the numerical diffusion of the upwind flux and pushes mass
/// toward the higher volume fraction. `A_f` is limited with Zalesak's
/// flux-corrected transport (FCT): the low-order (upwind) update is bounded by
/// construction under the CFL condition, and the anti-diffusive correction is
/// scaled per face so that no cell leaves the local bounds of the previous
/// step (the cell and its face neighbours). The result therefore stays in
/// `[0,1]` whenever the initial field does, without clipping, and conserves
/// the volume to round-off. `compression = 0` recovers the plain upwind
/// scheme, `1` is the classical second-order FCT flux and values above `1`
/// sharpen the interface more aggressively (the default `2` is the usual
/// algebraic-VOF setting).
///
/// Time integration is explicit and subcycled with
/// `dt = cfl * min_i V_i / sum_faces |phi_f|`: forward Euler or the
/// second-order strong-stability-preserving Runge-Kutta scheme (SSP-RK2,
/// default), whose stages are convex combinations of bounded Euler updates.
///
/// Assumptions and limitations:
/// - `dim >= 2`, straight-sided cells, a conforming mesh without hanging
///   nodes (uniform refinement or a mesh that is not adaptively refined);
/// - no periodic boundaries: inflow faces carry `alpha = 0` (empty), outflow
///   faces use the upwind cell value;
/// - the face flux uses the mapped face quadrature of `FEFaceValues`, so a
///   curved boundary face is integrated correctly, while the velocity is
///   evaluated at quadrature points (exact for the polynomial velocities of
///   the tests, second order otherwise);
/// - the anti-diffusive flux is not applied on boundary faces.
///
/// Surface tension is not modelled here. The continuum-surface-force (CSF)
/// term `f_s = sigma kappa delta_s n`, with `kappa` the interface curvature,
/// `delta_s` approximated by `|grad alpha|` and `n = grad alpha / |grad alpha|`,
/// enters the momentum equation, so it needs the coupled Stokes/Navier-Stokes
/// solve with the interface force: that coupling (VOF advection of `alpha`,
/// density/viscosity from `alpha`, CSF force in the Stokes right-hand side) is
/// the documented next step. This class provides the interface-capturing half
/// and its diagnostics only.
///
/// Verification: `tests/test_vof.cc` advects Zalesak's slotted disk in a
/// prescribed rotating divergence-free field for one full revolution and
/// checks the volume error, the `[0,1]` bounds and the decrease of the L1
/// shape error with refinement, plus a dam-break smoke case in a
/// divergence-free vortex field.
template <int dim> class VofAdvection {
public:
  /// Prescribed velocity field `u(x, t)` in mesh length units per time unit.
  using VelocityField = std::function<dealii::Tensor<1, dim>(const dealii::Point<dim> &, double)>;

  /// Time integrator of the explicit subcycled update.
  enum class TimeScheme {
    explicit_euler,
    ssp_rk2,
  };

  struct Options {
    /// CFL number of the upwind update, in `(0,1]` (0.5 is safe for both
    /// time schemes).
    double cfl = 0.5;
    /// Anti-diffusive flux factor: 0 disables sharpening (plain upwind),
    /// 1 is the second-order FCT flux, > 1 compresses the interface.
    double compression = 2.0;
    /// Time integrator.
    TimeScheme time_scheme = TimeScheme::ssp_rk2;
    /// Optional cap of the subcycled time step (0 = no cap).
    double max_time_step = 0.0;
  };

  /// Boundedness and conservation diagnostics of the current field.
  struct Diagnostics {
    /// Smallest volume fraction over all cells.
    double min_alpha = 0.0;
    /// Largest volume fraction over all cells.
    double max_alpha = 0.0;
    /// `sum_i alpha_i V_i`, the volume of the first phase.
    double volume = 0.0;
    /// `volume` right after initialize().
    double initial_volume = 0.0;
    /// `|volume - initial_volume| / max(initial_volume, 1e-300)`.
    double volume_error = 0.0;
    /// Cells whose value left `[0,1]` by more than 1e-12.
    std::size_t out_of_bounds = 0;
    /// Cells clamped back into `[0,1]` (a failure of the flux limiter) during
    /// the last advance().
    std::size_t clipped = 0;
  };

  VofAdvection() = default;
  explicit VofAdvection(Options options);

  const Options &options() const noexcept { return options_; }
  Options &options() noexcept { return options_; }

  /// Loads the volume fraction from a `FE_DGQ<dim>(0)` field (one dof per
  /// cell) and records the initial volume; the clock is reset to zero. The
  /// DoFHandler must outlive this object. Throws `std::invalid_argument` for
  /// another finite element, a size mismatch or a mesh with hanging nodes.
  void initialize(const dealii::DoFHandler<dim> &dof_handler, const dealii::Vector<double> &alpha);

  /// Advances the field from the current time to @p end_time with explicit
  /// subcycled steps of the prescribed velocity field. Can be called
  /// repeatedly (for example with a time-dependent field); @p end_time must
  /// not be in the past. When the velocity vanishes at the current time the
  /// remaining interval is skipped (nothing can move): set `max_time_step`
  /// to subcycle a time-dependent field that starts at rest.
  void advance(double end_time, const VelocityField &velocity);

  /// Volume fraction in the DoF ordering of the DoFHandler passed to
  /// initialize().
  const dealii::Vector<double> &alpha() const noexcept { return alpha_; }

  /// Time reached by the last advance().
  double time() const noexcept { return time_; }

  /// Number of time steps taken by the last advance().
  unsigned int steps() const noexcept { return steps_; }

  /// Boundedness and conservation diagnostics of the current field.
  Diagnostics diagnostics() const;

private:
  /// One interior or boundary face of the flux sweep.
  struct Face {
    /// Cell on the side the normal points away from (lower cell index).
    dealii::types::global_dof_index left = 0;
    /// Cell on the other side; `numbers::invalid_dof_index` for a boundary.
    dealii::types::global_dof_index right = dealii::numbers::invalid_dof_index;
    /// Face flux `integral u . n dS` from left to right (outward for a
    /// boundary face).
    double flux = 0.0;
    /// Un-limited anti-diffusive flux, same sign convention as @ref flux.
    double antidiffusive = 0.0;
  };

  /// Fills faces_ for the velocity field at @p time.
  void compute_face_fluxes(double time, const VelocityField &velocity);

  /// One bounded explicit FCT update of the current field with faces_.
  void euler_update(double time_step);

  /// Largest stable time step of the current faces_ (CFL condition).
  double time_step_limit() const;

  void validate_options() const;

  Options options_;
  dealii::SmartPointer<const dealii::DoFHandler<dim>> dof_handler_;
  /// DoF of each active cell, indexed by active_cell_index().
  std::vector<dealii::types::global_dof_index> cell_dof_;
  /// Cell measure of each dof (one dof per cell).
  std::vector<double> dof_volume_;
  std::vector<Face> faces_;
  dealii::Vector<double> alpha_;
  double initial_volume_ = 0.0;
  double time_ = 0.0;
  unsigned int steps_ = 0;
  std::size_t clipped_ = 0;
};

} // namespace fem
