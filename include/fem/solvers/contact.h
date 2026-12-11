#pragma once

#include <fem/backends/solver_backend.h>

#include <array>
#include <atomic>
#include <map>
#include <string>

namespace fem {

/// Frictionless contact mechanics solver for linear elasticity, built on
/// deal.II.
///
/// The formulation is a mixed primal-dual active set method (semi-smooth
/// Newton, the idea of step-41). Every support point of the contact surface
/// carries a contact force unknown `t`; for the current active set the
/// saddle-point system
///   [ K  B^T ] [u]   [f ]
///   [ B   0  ] [t] = [g0]
/// is solved, with `B` the normal gap operator (`gap = g0 - B u`) of the
/// active points and inactive forces fixed to zero. The active set is then
/// updated from the primal-dual criterion `t - penalty * gap > 0`, until it no
/// longer changes; a converged state satisfies `gap = 0` on the active points,
/// `t = 0` elsewhere and `t >= 0`, independently of the penalty value. The
/// saddle-point system is solved with a sparse direct solver
/// (`SparseDirectUMFPACK`), a prototype-scale choice; an iterative
/// Schur-complement solver is the production path.
///
/// Two contact modes are supported, selected by which bodies the `contact`
/// boundaries belong to:
/// - one body: frictionless contact against a rigid plane. Every `contact`
///   boundary must describe the same plane: the plane normal is the
///   area-weighted average outward normal of the contact boundary, and the
///   plane passes through its outermost point in that direction. For a planar
///   contact boundary this is exactly the boundary plane; for a curved one
///   (e.g. a cylinder pressed on a floor) it is the tangent plane at the
///   closest point.
/// - two bodies: contact between two deformable subdomains of one
///   triangulation, identified by two material ids. The bodies must be
///   disconnected (they may not share support points), typically separated by
///   a small initial gap. Every support point of the slave surface is paired
///   with the closest point of the master surface (node-to-surface) and the
///   same multiplier formulation transmits equal and opposite nodal forces to
///   both bodies. The slave surface is the one with more support points
///   (ties: the larger material id), overridable with `slave_material`.
///
/// The finite element is `FESystem<dim>(fe, dim)` with `fe` equal to
/// `FE_SimplexP<dim>` on simplex meshes (triangles/tetrahedra) and
/// `FE_Q<dim>` on hypercube meshes (quadrilaterals/hexahedra). A mesh may not
/// mix both families.
///
/// Study vocabulary:
/// - `materials["domain"]`: default subdomain material, `"E=<value>;nu=<value>"`,
///   Young's modulus in MPa (N/mm^2) and Poisson's ratio. Both keys are
///   optional and default to steel (`E=210000`, `nu=0.3`); unknown keys and
///   values outside `E > 0`, `-1 < nu < 0.5` are rejected. For two bodies,
///   `materials["material_<id>"]` overrides the material of subdomain `<id>`
///   (the id of the cell's material/boundary tag in the mesh).
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`
///   (see `MeshReader`), values are `fixed` (zero displacement), `fixed-x`,
///   `fixed-y` or `fixed-z` (zero displacement in one component, e.g. a
///   symmetry plane), `traction=<value>` (uniform traction in MPa along the
///   outward normal; a negative value is a pressure) or `contact`
///   (frictionless contact). In two-body mode both contact surfaces are
///   tagged `contact`, each with its own boundary id.
/// - `solver_parameters`: optional `degree` (default 1), `output` (VTU path,
///   defaults to the mesh path with a `.vtu` extension), `penalty` (scale of
///   the primal-dual criterion in MPa/mm, default `10 * E` with `E` the
///   largest subdomain modulus; it does not change the converged solution),
///   `load_steps` (traction increments, default 1), `contact_tolerance` (gaps
///   within this absolute tolerance in mm count as zero in the active-set
///   criterion, default `1e-6`), `max_iterations` (active-set iterations per
///   load step, default 50, or 500 when `friction` is active), `slave_material`
///   (two-body mode: material id of the slave surface), `friction` (Coulomb
///   friction coefficient mu, default 0 = frictionless) and `friction_penalty`
///   (tangential penalty stiffness in MPa/mm, default `penalty`).
///
/// Coulomb friction is a penalty regularisation of the tangential contact
/// law, consistent with the normal active set: the normal contact stays an
/// exact primal-dual active set, while every contacting support point carries
/// a tangential multiplier vector `lambda_t` (in the tangent plane of the
/// contact normal) that is updated by a radial return mapping,
///   `trial = k_t * (g_t - gamma)`,
///   `lambda_t = trial` while `|trial| <= mu * t` (stick),
///   `lambda_t = mu * t * trial / |trial|`, `gamma += (|trial| - mu t) / k_t
///   * trial / |trial|` otherwise (slip),
/// with `g_t` the tangential gap, `gamma` the accumulated plastic slip,
/// `k_t` the tangential penalty and `t` the normal contact force. The
/// tangential tangent of the saddle-point system is the elastic penalty for
/// sticking points and the consistent tangent of the return mapping for
/// slipping ones, so the iteration stays well posed. The slip is carried
/// across load steps: the stick/slip state is path dependent, and it is
/// exposed through sticking_pairs()/slipping_pairs().
///
/// Mesh coordinates are assumed to be in millimetres, matching the fixture
/// unit (`MeshMeta::unit == "mm"`). In 2d the model is plane strain.
///
/// Without friction, contact transmits no tangential stiffness, so the
/// tangential rigid-body modes of each free body must be constrained by the
/// boundary conditions (`fixed-x` / `fixed-y` / `fixed-z` planes). Coulomb
/// friction restrains those modes while the interface sticks; once it slips,
/// the same boundary conditions are needed again (or other sticking contact
/// points).
///
/// The written VTU contains the displacement, the von Mises stress and the
/// contact pressure (a scalar field at the contact support points, zero
/// elsewhere; in two-body mode it is the pressure on the slave surface).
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

  /// Smallest normal gap over the contact constraints after the last run()
  /// (mm); values below zero are penetrations.
  double minimum_gap() const noexcept { return minimum_gap_; }

  /// Total normal reaction transmitted through the contact after the last
  /// run(): force per unit thickness (N/mm) in 2d, force (N) in 3d.
  double contact_force() const noexcept { return contact_force_; }

  /// Largest contact pressure (MPa) after the last run().
  double maximum_contact_pressure() const noexcept { return maximum_contact_pressure_; }

  /// Net contact force on the body with material id @p material_id after the
  /// last run() (N/mm in 2d, N in 3d); zero when that body carries no contact.
  /// In two-body mode the resultants of the two bodies are equal and opposite.
  std::array<double, dim> contact_resultant(const unsigned int material_id) const {
    const auto found = contact_resultants_.find(material_id);
    return found == contact_resultants_.end() ? std::array<double, dim>{} : found->second;
  }

  /// Largest residual of the last solved saddle-point system (N or N/mm).
  double force_imbalance() const noexcept { return force_imbalance_; }

  /// Coulomb friction coefficient of the last run() (0 when frictionless).
  double friction_coefficient() const noexcept { return friction_coefficient_; }

  /// Magnitude of the total tangential (friction) force transmitted through
  /// the contact after the last run() (N/mm in 2d, N in 3d); 0 without
  /// friction.
  double friction_force() const noexcept { return friction_force_; }

  /// Number of contacting support points in the stick state after the last
  /// run().
  unsigned int sticking_pairs() const noexcept { return sticking_pairs_; }

  /// Number of contacting support points in the slip state after the last
  /// run().
  unsigned int slipping_pairs() const noexcept { return slipping_pairs_; }

  /// Largest tangential slip (mm) at any contact point after the last run();
  /// ~0 in stick, positive where the Coulomb cone is active.
  double maximum_slip() const noexcept { return maximum_slip_; }

  /// Material id of the slave contact surface (0 before run()).
  unsigned int slave_material() const noexcept { return slave_material_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int contact_iterations_ = 0;
  unsigned int slave_material_ = 0;
  double minimum_gap_ = 0.0;
  double contact_force_ = 0.0;
  double maximum_contact_pressure_ = 0.0;
  double force_imbalance_ = 0.0;
  double friction_coefficient_ = 0.0;
  double friction_force_ = 0.0;
  unsigned int sticking_pairs_ = 0;
  unsigned int slipping_pairs_ = 0;
  double maximum_slip_ = 0.0;
  std::map<unsigned int, std::array<double, dim>> contact_resultants_;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
