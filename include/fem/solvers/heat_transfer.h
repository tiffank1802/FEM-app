#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

namespace fem {

/// Surface radiation data of the last HeatTransfer::run().
///
/// One entry per absorbing boundary face: the radiating faces (boundary
/// condition `radiation`) and the temperature-prescribed faces (Dirichlet),
/// which are black surfaces at their prescribed temperature. Empty when the
/// study has no radiation boundary condition.
struct SurfaceRadiation {
  /// Boundary id of every absorbing face, in deal.II face order.
  std::vector<unsigned int> boundary_ids;
  /// Area of every face, in mesh length units squared.
  std::vector<double> areas;
  /// Emissivity of every face (1 on temperature-prescribed faces).
  std::vector<double> emissivity;
  /// Face-average temperature, K.
  std::vector<double> temperatures;
  /// Net radiative flux leaving every face into the cavity, W/m^2. Positive
  /// values cool the face, negative values heat it.
  std::vector<double> net_fluxes;
  /// `N x N` row-major view factors between the faces.
  std::vector<double> view_factors;
  /// Fraction of the rays of every face that escape to the environment.
  std::vector<double> environment_view_factors;
  /// Fixed-point iterations of the radiation coupling in the last run().
  unsigned int iterations = 0;
  /// Relative surface-temperature change of the last radiation iteration.
  double residual = 0.0;

  /// Number of absorbing faces.
  std::size_t size() const { return boundary_ids.size(); }

  /// View factor from face @p i to face @p j.
  double view_factor(const std::size_t i, const std::size_t j) const {
    return view_factors[i * size() + j];
  }
};

/// Steady-state heat conduction solver built on deal.II.
///
/// Solves `-div(k grad T) = 0` with `FE_SimplexP<dim>` on simplex meshes
/// (triangles/tetrahedra) and `FE_Q<dim>` on hypercube meshes
/// (quadrilaterals/hexahedra). A mesh may not mix both families.
///
/// Study vocabulary:
/// - `materials["domain"]`: optional `"thermal_conductivity=<value>"`, also
///   accepted as `"k=<value>"`, and optional `"emissivity=<value>"`, also
///   accepted as `"epsilon=<value>"` (dimensionless, in [0, 1], default 1).
///   Several entries are separated by `;`. Values are parsed with
///   `MaterialCard`: a value with a unit is converted to SI (`W/m/K`, e.g.
///   `"2.5 W/m/K"`), a bare number is taken as `W/m/K`. A missing domain
///   material, or a card without a conductivity, defaults to `1.0 W/m/K`;
///   unknown properties and non-positive conductivities are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`), values are `fixed` (temperature 0),
///   `temperature=<expression>` (Dirichlet temperature in K), `flux=<value>`
///   (uniform normal heat flux in W/m^2, Neumann), `radiation` (gray diffuse
///   radiating surface with the material emissivity), `radiation=<value>`
///   (same with an explicit emissivity in [0, 1]) or `open` (opening to the
///   environment, see below). Unlisted boundaries are insulated (zero flux)
///   and reflect radiation specularly. Expressions use the deal.II
///   FunctionParser syntax with the position variables `x`, `y`, `z` and the
///   constant `pi`, e.g. `temperature=sin(pi*x)*cos(pi*y)`.
///
/// Radiation (enclosure of gray diffuse surfaces, radiosity formulation):
/// every boundary face marked `radiation` or carrying a temperature is an
/// absorbing surface; `radiation` faces have the material (or explicit)
/// emissivity, temperature-prescribed faces are black at their prescribed
/// temperature. Openings marked `open` let rays escape to a black
/// environment at `environment_temperature`. View factors are computed once
/// by Monte Carlo ray tracing (deterministic seed) on the boundary faces;
/// the radiosity system `(I - (1 - eps) F) J = eps sigma T^4` is then solved
/// inside a fixed-point loop that couples it with conduction, with Aitken
/// relaxation by default. The radiative term enters the weak form as the
/// boundary load `-q_rad` on the radiating faces, with
/// `q_rad = eps (sigma T^4 - G)` the net flux leaving a face. The written VTU
/// contains the temperature and, per cell, the area-weighted
/// `radiative_heat_flux` of its radiating faces (0 elsewhere).
///
/// - `solver_parameters`: optional `degree` (default 1), `output` (VTU path,
///   defaults to the mesh path with a `.vtu` extension), `max_iterations`
///   (CG iterations, default 1000), `tolerance` (relative CG residual,
///   default `1e-9`), `source` (volumetric heat source f in
///   `-div(k grad T) = f`, an expression in the position; default none),
///   `rays` (view-factor rays per face, default 10000), `seed` (ray-tracing
///   seed, default 42), `environment_temperature` (K, default 0),
///   `radiation_tolerance` (relative surface-temperature change of the
///   fixed point, default `1e-8`), `radiation_max_iterations` (default 50)
///   and `relaxation` (fixed relaxation factor in (0, 1]; Aitken relaxation
///   when absent).
///
/// Mesh coordinates are used as read, like in `LinearElasticity`: no length
/// conversion is applied. With the millimetre fixtures and `k` in `W/m/K`, a
/// flux in `W/m^2` therefore produces a temperature gradient in `K/mm`. The
/// Stefan-Boltzmann constant is in SI, so a radiation study is physically
/// consistent only when the mesh is in metres.
///
/// The solve uses CG with an SSOR preconditioner. The written VTU contains the
/// temperature field.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class HeatTransfer : public SolverBackend {
public:
  HeatTransfer() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// CG iterations of the last linear solve of the last run().
  unsigned int iterations() const noexcept { return iterations_; }

  /// Residual norm before the last CG solve (equal to the right-hand-side norm).
  double initial_residual() const noexcept { return initial_residual_; }

  /// Residual norm reached by the last CG solve.
  double final_residual() const noexcept { return final_residual_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

  /// Radiation data of the last run(); empty without radiation boundaries.
  const SurfaceRadiation &radiation() const noexcept { return radiation_; }

  /// Conductive reaction `integral k grad(T) . n` on every boundary of the
  /// last run(), per boundary id, in mesh units (W when the mesh is in
  /// metres). Positive values mean heat leaves the domain.
  const std::map<unsigned int, double> &boundary_heat_flows() const noexcept {
    return boundary_heat_flows_;
  }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int iterations_ = 0;
  double initial_residual_ = 0.0;
  double final_residual_ = 0.0;
  SurfaceRadiation radiation_;
  std::map<unsigned int, double> boundary_heat_flows_;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
