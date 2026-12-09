#pragma once

#include <deal.II/base/types.h>
#include <deal.II/grid/tria.h>

#include <cstddef>
#include <vector>

namespace fem {

/// Stefan-Boltzmann constant, W/m^2/K^4 (exact SI value since the 2019
/// redefinition of the base units).
inline constexpr double stefan_boltzmann = 5.670374419e-8;

/// Options of the Monte Carlo view-factor computation.
struct ViewFactorOptions {
  /// Rays launched from every absorbing boundary face. The default 10000
  /// gives a standard error of about `sqrt(F (1 - F) / rays)` on a view
  /// factor `F`, i.e. roughly 0.5 percent for `F = 0.2`.
  unsigned int rays = 10000;

  /// Seed of the deterministic `std::mt19937_64` stream. The same seed and
  /// the same mesh reproduce the same view factors bit for bit.
  unsigned int seed = 42;

  /// Maximum number of specular reflections of a ray. A ray that is still
  /// not absorbed after this many reflections is counted as escaping to the
  /// environment, which keeps every row of the view factors normalized. The
  /// default is large enough that the bias stays far below the Monte Carlo
  /// error (the escape probability of a cosine-sampled ray falls off like
  /// 1 / max_reflections^2 in a flat enclosure).
  unsigned int max_reflections = 1000;
};

/// Boundary faces of a radiation enclosure and the view factors between them.
///
/// Only absorbing faces appear: a face is absorbing when its boundary id is
/// listed in the `absorbing` argument of compute_view_factors(). Faces with a
/// listed `open` id let rays escape to the environment; every other face
/// reflects rays specularly.
struct ViewFactorResult {
  /// Boundary id of every absorbing face, in deal.II face order.
  std::vector<dealii::types::boundary_id> boundary_ids;

  /// Area of every absorbing face, in mesh length units squared.
  std::vector<double> areas;

  /// `N x N` row-major view factors: `factors[i * N + j]` is the fraction of
  /// the rays leaving face `i` whose first absorbing hit is face `j`.
  std::vector<double> factors;

  /// Fraction of the rays leaving face `i` that escape to the environment.
  /// Every row satisfies `sum_j factors[i * N + j] + environment[i] == 1` by
  /// construction.
  std::vector<double> environment;

  /// Number of absorbing faces.
  std::size_t size() const { return boundary_ids.size(); }

  /// View factor from face @p i to face @p j.
  double view_factor(const std::size_t i, const std::size_t j) const {
    return factors[i * size() + j];
  }
};

/// Computes the view factors between the boundary faces of @p triangulation
/// whose boundary id is listed in @p absorbing.
///
/// Ray tracing: points are sampled uniformly on each absorbing face and
/// directions from the cosine-weighted hemisphere of the outward face normal
/// (the normal points into the mesh). A ray is traced to the nearest boundary
/// face; absorbing faces terminate it, `open` faces let it escape to the
/// environment, and every other face reflects it specularly. The generator is
/// `std::mt19937_64` seeded with `options.seed` and mapped to [0, 1) with 53
/// bits, so the result does not depend on the standard library distribution
/// implementations.
///
/// The exactness of a row sum to one does not depend on the ray count; the
/// statistical error of an individual factor is about
/// `sqrt(F (1 - F) / rays)`.
ViewFactorResult compute_view_factors(const dealii::Triangulation<2> &triangulation,
                                      const std::vector<dealii::types::boundary_id> &absorbing,
                                      const std::vector<dealii::types::boundary_id> &open,
                                      const ViewFactorOptions &options = {});

/// 3D overload, with triangle and quadrilateral boundary faces.
ViewFactorResult compute_view_factors(const dealii::Triangulation<3> &triangulation,
                                      const std::vector<dealii::types::boundary_id> &absorbing,
                                      const std::vector<dealii::types::boundary_id> &open,
                                      const ViewFactorOptions &options = {});

/// A gray diffuse enclosure: `N` surfaces plus an optional black environment.
struct GrayEnclosure {
  /// Emissivity of every surface, in [0, 1].
  std::vector<double> emissivity;

  /// Temperature of every surface, in K.
  std::vector<double> temperature;

  /// `N x N` row-major view factors between the surfaces. Every row must sum
  /// to at most one together with the environment view factor.
  std::vector<double> view_factors;

  /// View factor of every surface to the environment, or empty for a closed
  /// enclosure. The environment is black at @ref environment_temperature.
  std::vector<double> environment_view_factors;

  /// Temperature of the environment, in K.
  double environment_temperature = 0.0;
};

/// Radiosity solution of a gray diffuse enclosure.
struct RadiositySolution {
  /// Radiosity `J`, W/m^2: the total radiation leaving each surface.
  std::vector<double> radiosity;

  /// Irradiation `G`, W/m^2: the radiation arriving at each surface.
  std::vector<double> irradiation;

  /// Net radiative flux `q = eps (sigma T^4 - G)`, W/m^2. Positive values
  /// leave the surface into the enclosure, negative values are absorbed.
  std::vector<double> net_flux;
};

/// Solves the radiosity system of a gray diffuse enclosure,
///
///     (I - (1 - eps) F) J = eps sigma T^4 + (1 - eps) F_env sigma T_env^4,
///
/// and returns the radiosity, the irradiation `G = F J + F_env J_env` and the
/// net flux `q = eps (sigma T^4 - G)`.
///
/// For a closed enclosure the area-weighted net fluxes sum to zero (up to the
/// linear-solve accuracy); with an environment their sum is the net exchange
/// with the environment.
///
/// @throws std::runtime_error when the sizes are inconsistent, an emissivity
///         is outside [0, 1], a temperature is negative, or a view-factor row
///         sums to more than one.
RadiositySolution solve_gray_enclosure(const GrayEnclosure &enclosure);

} // namespace fem
