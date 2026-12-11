#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <map>
#include <string>
#include <utility>

namespace fem {

/// Linear piezoelectricity solver built on deal.II.
///
/// Coupled displacement `u` and electric potential `phi` on one mesh:
///
///     div(sigma) = -f,      div(D) = 0,
///     sigma = C : eps - e^T E,    D = e : eps + kappa E,    E = -grad(phi).
///
/// The finite element is `FESystem<dim>(fe, dim, fe, 1)` (displacement and
/// potential share one scalar element `fe`, equal order): `FE_SimplexP<dim>`
/// on simplex meshes (triangles/tetrahedra) and `FE_Q<dim>` on hypercube
/// meshes (quadrilaterals/hexahedra). A mesh may not mix both families.
///
/// The assembled system is the symmetric indefinite block system
///
///     [ K_uu   K_uphi ] [u]   [f]
///     [ K_uphi^T -K_phiphi ] [phi] = [q]
///
/// with `K_uu` the elastic stiffness, `K_phiphi = integral kappa grad(N) .
/// grad(N)` the dielectric part and `K_uphi` the piezoelectric coupling. The
/// matrix is symmetric but indefinite (the dielectric block is negative
/// definite) and its blocks differ by many orders of magnitude, so the system
/// is equilibrated (symmetric diagonal scaling) and solved with deal.II's
/// sparse direct solver (UMFPACK); a block-preconditioned iterative solver is
/// the next step. At least one electrical Dirichlet condition (grounded or
/// voltage) is required: otherwise the potential is only fixed up to a
/// constant.
///
/// Material model: isotropic elasticity (`E`, `nu`), one piezoelectric
/// coupling constant `e31` and an isotropic dielectric permittivity `kappa`,
/// with a poling axis `p` (a coordinate direction). The coupling is the
/// transverse "e31" mechanism of a poled ceramic:
///
///     sigma_piezo = -e31 (E . p) (I - p p),     D_piezo = e31 p (tr(eps) - p.eps.p)
///
/// so an electric field along `p` strains the plane perpendicular to `p`, and
/// an in-plane strain polarises along `p`. A negative `e31` is a layer poled in
/// the opposite direction (as in an oppositely poled bimorph). In 2d the model
/// is plane strain, like `LinearElasticity`, so the out-of-plane strain
/// vanishes and the out-of-plane stress is not part of the VTU stress output.
///
/// Study vocabulary:
/// - `materials`: one entry per subdomain. The key is the subdomain name
///   reported by `MeshMeta` (see `MeshReader`, usually `material_<id>`); a
///   subdomain without its own entry falls back to `"domain"`. Properties,
///   separated by `;`:
///   `E=<value>` (Young's modulus, default steel 210000), `nu=<value>`
///   (Poisson ratio, default 0.3), `e31=<value>` (coupling, required),
///   `permittivity=<value>` (also `kappa=<value>`, required and positive) and
///   `poling=<x|y|z>` (default: the last coordinate, i.e. `y` in 2d and `z` in
///   3d). Unknown properties are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`.
///   One mechanical and one electrical condition may be combined with `|`,
///   e.g. `"fixed|grounded"`. Mechanical: `fixed`, `fixed-x`, `fixed-y`,
///   `fixed-z`, `traction=<value>` (uniform traction in MPa along the outward
///   normal, negative for pressure) and `displacement=<expression>` (one `;`
///   separated component per coordinate). Electrical: `grounded` (phi = 0) and
///   `voltage=<value>` (alias `electrode=<value>`, phi = value). Unlisted
///   boundaries are traction-free and electrically insulating (`D . n = 0`).
/// - `solver_parameters`: optional `degree` (default 1), `output` (VTU path,
///   defaults to the mesh path with a `.vtu` extension) and `source` (body
///   force b in `-div(sigma) = b`, one `;` separated component per
///   coordinate).
///
/// Units: the solver is unit-agnostic; one consistent system must be used
/// throughout. Recommended, matching the structural solvers: length mm, force
/// N, stress MPa (N/mm^2), potential V, electric field V/mm, piezoelectric
/// coupling `e31` in C/mm^2 (= 1e6 C/m^2), permittivity `kappa` in C/(V mm)
/// (= 1e3 F/m), electric displacement C/mm^2, electrode charge C and energy
/// mJ (N mm). The SI system (m, Pa, V, C/m^2, F/m) works equally well. The
/// uniaxial relation to the strain coefficient is `e31 = d31 E` (free lateral
/// strain under a transverse field, plane stress / uniaxial stress).
///
/// The written VTU contains the displacement vector, the electric potential,
/// the stress components (Voigt: `stress_xx`, `stress_yy`, `stress_xy` in 2d;
/// plus `stress_zz`, `stress_yz`, `stress_xz` in 3d) and the electric field
/// vector.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class Piezoelectricity : public SolverBackend {
public:
  Piezoelectricity() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Number of linear solves of the last run(): always 1 for the direct solve.
  unsigned int iterations() const noexcept { return iterations_; }

  /// Norm of the right-hand side of the last run().
  double initial_residual() const noexcept { return initial_residual_; }

  /// Norm of the residual `b - A x` of the equilibrated system after the last
  /// run(), i.e. the backward error of the direct solve.
  double final_residual() const noexcept { return final_residual_; }

  /// Electric enthalpy of the last run(),
  /// `integral 1/2 eps:C:eps + e31 (grad(phi).p)(tr(eps) - p.eps.p)
  ///  - 1/2 kappa |grad(phi)|^2`,
  /// in energy units (N mm for mm/MPa input). For a voltage-driven solve with
  /// no mechanical load it equals `-1/2 sum_electrodes V_i Q_i`.
  double electric_enthalpy() const noexcept { return electric_enthalpy_; }

  /// Net charge collected by each electrode of the last run(),
  /// `Q = -integral D . n` over the electrode boundary (n outward), keyed by
  /// boundary name. Includes every boundary with an electrical Dirichlet
  /// condition (grounded or voltage).
  const std::map<std::string, double> &electrode_charge() const noexcept {
    return electrode_charge_;
  }

  /// Range (minimum, maximum) of the electric potential of the last run().
  std::pair<double, double> potential_range() const noexcept { return potential_range_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int iterations_ = 0;
  double initial_residual_ = 0.0;
  double final_residual_ = 0.0;
  double electric_enthalpy_ = 0.0;
  std::map<std::string, double> electrode_charge_;
  std::pair<double, double> potential_range_{0.0, 0.0};
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
