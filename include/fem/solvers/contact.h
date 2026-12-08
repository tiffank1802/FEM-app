#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <string>

namespace fem {

/// Frictionless contact mechanics solver for linear elasticity, built on
/// deal.II.
///
/// The formulation is a mixed primal-dual active set method (semi-smooth
/// Newton, the idea of step-41) for the Signorini problem against a rigid
/// plane. Every quadrature point of the contact boundary carries a contact
/// pressure unknown `p`; for the current active set the saddle-point system
///   [ K  B^T ] [u]   [f ]
///   [ B   0  ] [p] = [g0]
/// is solved, with `B` the normal gap operator (`gap = g0 - B u`) of the active
/// points and inactive pressures fixed to zero. The active set is then updated
/// from the primal-dual criterion `p - penalty * gap > 0`, until it no longer
/// changes; a converged state satisfies `gap = 0` on the active points,
/// `p = 0` elsewhere and `p >= 0`, independently of the penalty value. The
/// saddle-point system is solved with a sparse direct solver
/// (`SparseDirectUMFPACK`), a prototype-scale choice; an iterative
/// Schur-complement solver is the production path.
///
/// The finite element is `FESystem<dim>(fe, dim)` with `fe` equal to
/// `FE_SimplexP<dim>` on simplex meshes (triangles/tetrahedra) and
/// `FE_Q<dim>` on hypercube meshes (quadrilaterals/hexahedra). A mesh may not
/// mix both families.
///
/// Study vocabulary:
/// - `materials["domain"]`: `"E=<value>;nu=<value>"`, Young's modulus in MPa
///   (N/mm^2) and Poisson's ratio. Both keys are optional and default to
///   steel (`E=210000`, `nu=0.3`); unknown keys and values outside
///   `E > 0`, `-1 < nu < 0.5` are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`), values are `fixed` (zero displacement), `fixed-x`,
///   `fixed-y` or `fixed-z` (zero displacement in one component, e.g. a
///   symmetry plane), `traction=<value>` (uniform traction in MPa along the
///   outward normal; a negative value is a pressure) or `contact` (frictionless
///   contact with the rigid plane). Every `contact` boundary must describe the
///   same rigid plane: the plane normal is the area-weighted average outward
///   normal of the contact boundary, and the plane passes through its
///   outermost point in that direction. For a planar contact boundary this is
///   exactly the boundary plane; for a curved one (e.g. a cylinder pressed on a
///   floor) it is the tangent plane at the closest point.
/// - `solver_parameters`: optional `degree` (default 1), `output` (VTU path,
///   defaults to the mesh path with a `.vtu` extension), `penalty` (scale of
///   the primal-dual criterion in MPa/mm, default `10 * E`; it does not change
///   the converged solution), `load_steps` (traction increments, default 1),
///   `contact_tolerance` (gaps within this absolute tolerance in mm count as
///   zero in the active-set criterion, default `1e-6`) and `max_iterations`
///   (active-set iterations per load step, default 50).
///
/// Mesh coordinates are assumed to be in millimetres, matching the fixture
/// unit (`MeshMeta::unit == "mm"`). In 2d the model is plane strain.
///
/// Frictionless contact transmits no tangential stiffness, so the tangential
/// rigid-body modes of each free body must be constrained by the boundary
/// conditions (`fixed-x` / `fixed-y` / `fixed-z` planes).
///
/// The written VTU contains the displacement, the von Mises stress and the
/// contact pressure (a scalar field on the contact boundary, zero elsewhere).
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class ContactMechanics : public SolverBackend {
public:
  ContactMechanics() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Active-set iterations accumulated over all load steps of the last run().
  unsigned int contact_iterations() const noexcept { return contact_iterations_; }

  /// Smallest normal gap over the contact boundary after the last run()
  /// (mm); values below zero are penetrations.
  double minimum_gap() const noexcept { return minimum_gap_; }

  /// Total normal reaction transmitted through the rigid plane after the last
  /// run(): force per unit thickness (N/mm) in 2d, force (N) in 3d.
  double contact_force() const noexcept { return contact_force_; }

  /// Largest contact pressure (MPa) after the last run().
  double maximum_contact_pressure() const noexcept { return maximum_contact_pressure_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int contact_iterations_ = 0;
  double minimum_gap_ = 0.0;
  double contact_force_ = 0.0;
  double maximum_contact_pressure_ = 0.0;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
