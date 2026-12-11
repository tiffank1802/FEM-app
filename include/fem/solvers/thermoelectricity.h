#pragma once

#include <fem/backends/solver_backend.h>

#include <atomic>
#include <map>
#include <string>
#include <utility>

namespace fem {

/// Steady thermoelectricity solver built on deal.II.
///
/// Coupled electric potential `V` and temperature `T` on one mesh:
///
///     J = -sigma grad(V) - sigma S grad(T),     q = -k grad(T) + S T J,
///     div(J) = 0,                              div(q) = J . J / sigma,
///
/// with the electrical conductivity `sigma` (S/m), the thermal conductivity
/// `k` (W/m/K) and the Seebeck coefficient `S` (V/K). The Joule term
/// `J . J / sigma` heats the conductor and the Peltier term `S T J` carries
/// heat with the current. A negative `S` models an n-type leg (the Seebeck
/// voltage changes sign).
///
/// The finite element is `FESystem<dim>(fe, 1, fe, 1)` (potential and
/// temperature share one scalar element `fe`, equal order):
/// `FE_SimplexP<dim>` on simplex meshes (triangles/tetrahedra) and
/// `FE_Q<dim>` on hypercube meshes (quadrilaterals/hexahedra). A mesh may not
/// mix both families.
///
/// Solution strategy: Picard (block Gauss-Seidel) fixed point. Every
/// iteration solves the linearized system
///
///     [ A_VV  A_VT ] [V]   [f_V]
///     [  0    A_TT ] [T] = [f_T(J_k, Q_k, T_k)]
///
/// where `A_VV = integral sigma grad(phi_i) . grad(phi_j)` and
/// `A_VT = integral sigma S grad(phi_i) . grad(theta_j)` are the exact
/// (linear) electric equations, `A_TT = integral k grad(theta_i) .
/// grad(theta_j)` is conduction, and the Joule heating `Q_k`, the current
/// density `J_k` and the Peltier term `S T_k J_k . grad(theta_i)` are frozen
/// from the previous iterate. The monolithic matrix is solved with deal.II's
/// sparse direct solver (UMFPACK). The fixed point is the solution of the
/// coupled system; the iteration converges linearly and the optional
/// under-relaxation stabilises strong Seebeck coupling. A full Newton
/// iteration with the nonsymmetric Jacobian would converge quadratically;
/// Picard was chosen because it reuses the exact electric block and keeps
/// the thermal block symmetric positive definite, which a Newton update does
/// not (the Peltier and Joule terms couple back into the thermal block).
///
/// Study vocabulary:
/// - `materials`: one entry per subdomain. The key is the subdomain name
///   reported by `MeshMeta` (see `MeshReader`, usually `material_<id>`); a
///   subdomain without its own entry falls back to `"domain"`. Properties,
///   separated by `;`: `sigma=<value>` (also `electrical_conductivity`,
///   required and positive, S/m), `k=<value>` (also `thermal_conductivity`,
///   W/m/K, default 1) and `S=<value>` (also `seebeck`, required, V/K,
///   negative for n-type). `sigma` and `k` are parsed by `MaterialCard`, so a
///   unit may be given (`"1e5 S/m"`, `"2 W/m/K"`); a bare number is the SI
///   value. The Seebeck coefficient is a bare number in V/K. Unknown
///   properties are rejected.
/// - `boundary_conditions`: keys are boundary names reported by `MeshMeta`.
///   One electrical and one thermal condition may be combined with `|`,
///   e.g. `"grounded|temperature=300"`. Electrical: `grounded` (V = 0),
///   `voltage=<value>` (alias `electrode=<value>`, V) and `current=<value>`
///   (normal current density `J . n` in A/m^2, positive when current leaves
///   the domain). Thermal: `fixed` (0 K), `temperature=<expression>` (K) and
///   `flux=<value>` (total normal heat flux into the domain, W/m^2, positive
///   heats). Expressions use the deal.II FunctionParser syntax with the
///   position variables `x`, `y`, `z` and the constant `pi`. Unlisted
///   boundaries are electrically insulating (`J . n = 0`) and thermally
///   insulated (`q . n = 0`). At least one electrical Dirichlet condition
///   (grounded or voltage) is required: otherwise the potential is only fixed
///   up to a constant. At least one temperature boundary condition is
///   required for the same reason.
/// - `solver_parameters`: optional `degree` (default 1), `output` (VTU path,
///   defaults to the mesh path with a `.vtu` extension), `max_iterations`
///   (Picard iterations, default 50), `tolerance` (relative field change,
///   default `1e-9`), `relaxation` (under-relaxation in (0, 1]; default 1, no
///   relaxation).
///
/// Units: the solver is unit-agnostic; one consistent system must be used
/// throughout. `sigma` and `k` are converted to SI by `MaterialCard`, so a
/// mesh in metres with SI material data, `S` in V/K, temperatures in K,
/// current densities in A/m^2 and heat fluxes in W/m^2 is physically
/// consistent. On a mesh in millimetres the gradients are per millimetre.
///
/// The written VTU contains the electric potential, the temperature, the
/// current density vector, the heat flux vector and the Joule heating
/// `J . J / sigma`.
///
/// The backend is declared for MPI execution (it is built against MPI-enabled
/// deal.II), but run() currently performs a serial solve.
template <int dim> class Thermoelectricity : public SolverBackend {
public:
  Thermoelectricity() = default;

  const BackendInfo &info() const override;
  void prepare(const Study &study) override;
  void run() override;
  void cancel() override;
  std::string status() const override;

  /// Picard iterations of the last run().
  unsigned int iterations() const noexcept { return iterations_; }

  /// Relative field change of the first Picard iteration of the last run().
  double initial_residual() const noexcept { return initial_residual_; }

  /// Relative field change of the last Picard iteration of the last run().
  double final_residual() const noexcept { return final_residual_; }

  /// VTU file written by the last run().
  const std::string &output_path() const noexcept { return output_path_; }

  /// Range (minimum, maximum) of the electric potential of the last run(), V.
  std::pair<double, double> potential_range() const noexcept { return potential_range_; }

  /// Range (minimum, maximum) of the temperature of the last run(), K.
  std::pair<double, double> temperature_range() const noexcept { return temperature_range_; }

  /// Net current through every electrical Dirichlet boundary of the last run,
  /// `integral J . n` (A, positive outward), keyed by boundary name. Together
  /// with the prescribed `current` boundaries the values sum to zero.
  const std::map<std::string, double> &electrode_current() const noexcept {
    return electrode_current_;
  }

private:
  void solve();

  Study study_;
  std::string status_ = "idle";
  std::string output_path_;
  unsigned int iterations_ = 0;
  double initial_residual_ = 0.0;
  double final_residual_ = 0.0;
  std::pair<double, double> potential_range_{0.0, 0.0};
  std::pair<double, double> temperature_range_{0.0, 0.0};
  std::map<std::string, double> electrode_current_;
  std::atomic<bool> cancelled_{false};
};

} // namespace fem
