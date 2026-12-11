# Verification Strategy

Status: draft, 2026-12-07. Companion to `docs/implementation-plan.md` and
`docs/adr/0007-verification-strategy.md`.

This document defines how a module earns the `prototype` label. It is
consistent with the module catalogue (`include/fem/modules/module_catalog.h`)
and the coverage map (`docs/ansys-coverage.md`).

## 1. Rules

1. A module is `planned` until its verification matrix passes (ADR 0007).
2. Every PDE module has at least one analytical or method-of-manufactured-
   solutions (MMS) case with a quantitative tolerance.
3. Every module has mesh/unit/boundary-id regression checks.
4. Cross-code comparisons (Code_Aster, CalculiX, FEniCS, OpenFOAM, Elmer,
   ANSYS student where licence allows) are recorded with source, version,
   mesh and model options. They are diagnostic unless the reference provenance
   is complete.
5. Evidence is stored as automated tests, convergence CSVs, reference VTU
   fields, or a documented manual command with captured output.

## 2. Evidence format

Each verification case records:

| Field | Meaning |
|---|---|
| `id` | Stable case id, e.g. `STR-ANA-01` |
| `type` | `analytical`, `mms`, `benchmark`, `cross-code`, `regression`, `performance` |
| `module` | Catalogue module / sub-capability |
| `fixture` | Mesh or geometry source (`fixtures/...`, STEP script, or generated) |
| `quantity` | What is compared (displacement, eigenfrequency, heat flux, etc.) |
| `tolerance` | Numeric pass/fail rule |
| `evidence` | CTest name, CSV path, VTU reference, or manual command |
| `owner` | Workstream/worktree responsible |

Reference artifacts live under `tests/reference/<module>/` (CSV/JSON/VTU
golden files) when they are small and deterministic. Large meshes and solver
outputs are generated, not committed.

## 3. Global regression checks (all modules)

These checks run before module-specific verification.

| ID | Check | Method | Tolerance / pass rule | Evidence |
|---|---|---|---|---|
| GLO-MESH-01 | MSH 2.2 import | Read committed `fixtures/2d/*.msh` and `fixtures/3d/*.msh` with `MeshReader<dim>` and `read_msh_meta` | Reads without exception; cell/face counts match fixture metadata | `tests/test_mesh_reader.cc`, `tests/test_msh_meta.cc` |
| GLO-MESH-02 | Boundary id stability | Compare parsed `boundary_names` / `material_names` against the matching fixture `.json` | Exact id-name match | `tests/test_mesh_meta_json.cc` |
| GLO-MESH-03 | No hard-coded ids | Solver/model setup resolves BCs by name/id from `MeshMeta`; no literal ids outside fixtures/tests | Code review + grep gate in CI (`rg` for forbidden patterns in module code) | CI lint step |
| GLO-UNIT-01 | Unit contract | `MeshMeta::validate` rejects empty source and unsupported unit; solvers document expected unit | Invalid metadata fails with clear error; unit recorded in study/result metadata | `tests/test_mesh_meta.cc` + module tests |
| GLO-UNIT-02 | Unit scaling | Run the same cantilever/thermal case expressed in `mm` and `m` with equivalent loads/properties | Compared dimensionless or SI-normalized result within 1e-10 relative | module regression test |
| GLO-IO-01 | VTU output | Every solver writes a VTU/VTU series readable by `vtk`/ParaView | File exists, contains expected point/cell fields, non-empty mesh | CTest smoke + Python `vtk` check |
| GLO-IO-02 | Study serialization | `Study` round-trips (geometry, module, mesh, materials, BCs, solver settings) | JSON/YAML round-trip equality on canonicalized fields | `tests/test_study_*.cc` |
| GLO-UI-01 | Service contract | `FemService` stub drives open/select/mesh/run/status without deal.II | `tests/test_stub_fem_service.cc` passes | CTest contracts preset |
| GLO-CAD-01 | STEP->MSH pipeline | `scripts/make_fixtures.sh` regenerates fixtures from STEP/Gmsh scripts | Script exits 0; regenerated MSH has same physical group ids | CI/manual script check |

## 4. Numerical verification conventions

- **MMS**: choose an analytic solution `u_exact`, compute source term/boundary
  data by substitution, solve on refined meshes, and check convergence order.
- **Convergence**: report `h`, error norm, and observed order. At least 3 mesh
  levels unless the analytic solution lies in the FE space.
- **Norms**: use `L2`, `H1` or energy norm as appropriate; report which norm.
- **Tolerance types**:
  - `rel` = relative error `|x-x_ref|/max(|x_ref|, eps)`.
  - `abs` = absolute error.
  - `order` = observed convergence order within tolerance of theoretical order.
- **Simplex/hex**: per ADR 0002, every new feature is validated on the simplex
  path before it is considered done. Hex is validated for structured/simple
  geometries.

## 5. Verification matrix by module

### 5.1 Static structural (`static_structural`)

deal.II building blocks: `step-8` (`FESystem`, elasticity), `step-17/18`
(parallel PETSc/MPI), `step-20` (mixed/Raviart-Thomas, for reference),
`VectorTools::interpolate_boundary_values`, `AffineConstraints`,
`FE_SimplexP`/`FE_Q`, `QGaussSimplex`/`QGauss`, `MappingFE`/`MappingQ`,
`DataOut`.

| ID | Type | Case | Quantity | Tolerance | Evidence |
|---|---|---|---|---|---|
| STR-ANA-01 | analytical | 2D/3D cantilever beam, tip load | tip displacement | rel <= 2% vs Euler-Bernoulli/Timoshenko reference (state which) | `tests/structural/test_cantilever.cc` + CSV |
| STR-ANA-02 | analytical | Thick cylinder (Lame) under internal pressure, quarter annulus with symmetry | strain energy vs closed-form Lame energy | observed order 2 within 0.15 (P1), quad and simplex | `tests/verification/structural/verify_linear_elasticity.cc` + `reference/lame_*.csv` |
| STR-PATCH-01 | analytical | Constant-strain tension patch test on `fixtures/2d/square.msh` | strain energy vs exact linear solution | rel <= 1e-10 (solver precision) | `tests/verification/structural/verify_linear_elasticity.cc` + `reference/tension_patch.csv` |
| STR-ANA-03 | analytical | Infinite plate with circular hole (Kirsch) | max hoop stress concentration | rel <= 3% on sufficiently large domain; mesh-convergence shown | `tests/structural/test_plate_hole.cc` |
| STR-ANA-04 | analytical | Coulomb friction: 2d block on a rigid plane, F < mu N sticks (friction = F) and F > mu N slips (friction <= mu N); two-body friction action-reaction | transmitted friction force, slip | stick: friction = F (rel <= 1%); slip: friction in [0.9, 1.0] mu N and slip > 10x the stick slip | `tests/test_contact_friction.cc` (CTest `solvers.contact_friction`) |
| STR-MMS-01 | mms | Manufactured displacement on unit square/cube | `L2` displacement, `H1` stress/displacement | observed order >= p for `L2`, >= p-1 for `H1` (p = FE degree), over 3 refinements | `tests/verification/structural/verify_mms_elasticity.cc` + `reference/mms_elasticity_*.csv` (CTest `structural.mms_elasticity_*`) |
| STR-BEN-01 | benchmark | NAFEMS LE1/LE10-style linear elastic benchmark (or equivalent published case) | displacement/stress at probe points | rel <= 5% or within published band | `tests/reference/structural/` + report |
| STR-XC-01 | cross-code | Same cantilever/plate-hole in CalculiX or Code_Aster | displacement/stress field | rel <= 5% with documented mesh/model | manual record in `docs/verification.md` appendix |
| STR-REG-01 | regression | Committed cantilever fixture (tet + hex) | max displacement, reaction sum | rel <= 1e-10 vs golden CSV | CTest |
| STR-REG-02 | regression | Boundary/material ids from mesh drive BC/material assignment | no "missing boundary id" / wrong-id assignment | exact | unit test |

Promotion gate: STR-ANA-01/02, STR-MMS-01, STR-REG-01/02 pass on simplex and
hex paths; STR-ANA-03 or STR-BEN-01 passes.

Implemented so far: STR-PATCH-01, STR-ANA-02 and STR-MMS-01 live in
`tests/verification/structural/` (CTest label `structural`). The analytical
derivations, provenance and golden-file conventions are documented in
`tests/verification/structural/README.md`. STR-ANA-02 exercises the
component-wise Dirichlet conditions (`fixed-x`/`fixed-y`) added to
`LinearElasticity` for symmetry planes. STR-MMS-01 drives the solver through
the manufactured body force (`source`) and expression-valued Dirichlet data
(`displacement=<expression>`) and checks the P1 orders `L2 ~ 2`, `H1 ~ 1`
on quad and simplex meshes. STR-ANA-04 covers Coulomb friction in the contact
backend (`friction` solver parameter): a block on a rigid plane sticks while
the tangential load stays below `mu N` (the transmitted friction force equals
the load) and slips at the Coulomb cone beyond it, and a two-body case checks
that the friction resultants on the two bodies are equal and opposite.

### 5.2 Modal (`modal`)

deal.II building blocks: `step-36` (eigensolver, SLEPc/PETSc), `ArpackSolver`,
`SLEPcWrappers`, `AffineConstraints` for supports, `FESystem`.

| ID | Type | Case | Quantity | Tolerance | Evidence |
|---|---|---|---|---|---|
| MOD-ANA-01 | analytical | 3D cantilever beam, free vibration | first 6 natural frequencies | rel <= 3% vs Euler-Bernoulli/Timoshenko analytical (mode-matched) | `tests/modal/test_cantilever_modes.cc` |
| MOD-ANA-02 | analytical | Rectangular membrane / simply supported plate (as applicable) | eigenfrequencies | rel <= 2% | `tests/modal/test_plate_modes.cc` |
| MOD-MMS-01 | mms | Manufactured eigenproblem or resolved analytical spectrum on unit domain | eigenvalue convergence | observed eigenvalue order >= 2p over 3 refinements | `tests/modal/test_eigen_convergence.cc` |
| MOD-REG-01 | regression | Rigid-body modes for unconstrained structure | first 6 frequencies ~ 0 | abs <= 1e-6 * first elastic frequency (or absolute 1e-3 Hz scaled) | CTest |
| MOD-REG-02 | regression | Supported structure has no spurious zero modes | count of near-zero modes | exact expected count | CTest |
| MOD-XC-01 | cross-code | Cantilever modes in Code_Aster/CalculiX | first 6 frequencies | rel <= 5% | manual record |

Promotion gate: MOD-ANA-01, MOD-REG-01/02 pass; MOD-MMS-01 or MOD-ANA-02
passes.

### 5.3 Thermal (`thermal`)

deal.II building blocks: `step-26` (heat equation, adaptive, transient),
`step-86` (PETSc SNES/TS time stepping), `VectorTools::interpolate_boundary_values`,
`FE_Q`/`FE_SimplexP`, `QGauss`.

| ID | Type | Case | Quantity | Tolerance | Evidence |
|---|---|---|---|---|---|
| THM-ANA-01 | analytical | 1D/2D steady conduction slab, Dirichlet/Neumann | temperature profile, heat flux | rel <= 1e-8 for linear solution with linear elements; otherwise order-consistent | `tests/thermal/test_steady_slab.cc` |
| THM-ANA-02 | analytical | Transient conduction in slab (Fourier series / erf solution) | temperature at probe over time | rel <= 1% (space/time refined) | `tests/thermal/test_transient_slab.cc` |
| THM-MMS-01 | mms | Manufactured scalar Poisson/heat source | `L2`/`H1` temperature error | observed order >= p / p-1 over 3 refinements | `tests/verification/thermal/verify_mms_heat.cc` + `reference/mms_heat_*.csv` (CTest `thermal.mms_heat_*`) |
| THM-ANA-03 | analytical | 2D steady conduction, unit square, `T = 0` on three sides, `T = 1` on one side | `L2` temperature error vs Fourier sine series | observed order 1.0 +/- 0.05 for P1 (corner-limited; see below), quad and simplex | `tests/verification/thermal/` + `reference/conduction_*.csv` |
| THM-REG-01 | regression | Uniform temperature field, insulated boundaries | max-min temperature | abs <= 1e-12 | CTest |
| THM-REG-02 | regression | Energy balance (steady) | integrated flux in = out | rel <= 1e-6 | CTest |
| THM-RAD-01 | analytical | Two parallel plates, `F = 1`, gray diffuse exchange | net flux vs `sigma (T1^4 - T2^4) / (1/eps1 + 1/eps2 - 1)`, radiosities | rel <= 1e-10 | `tests/test_radiation_heat_transfer.cc` (CTest `solvers.radiation_heat_transfer`) |
| THM-RAD-02 | regression | Square cavity view factors (Monte Carlo, 20000 rays) | row sums, reciprocity `A_i F_ij = A_j F_ji` | row sums <= 1e-12; reciprocity rel <= 5% | `tests/test_radiation_heat_transfer.cc` |
| THM-RAD-03 | analytical | 1D conduction-radiation slab with a source, Q2 | top temperature, net flux, reactions vs the exact quadratic | rel <= 1e-6 | `tests/test_radiation_heat_transfer.cc` |
| THM-XC-01 | cross-code | Same steady/transient case in Code_Aster/CalculiX | temperature field | rel <= 3% | manual record |

Promotion gate: THM-ANA-01, THM-MMS-01, THM-REG-01/02 pass.

Implemented so far: THM-ANA-03 and THM-MMS-01 live in
`tests/verification/thermal/` (CTest label `thermal`, together with
`solvers.heat_transfer` and `solvers.radiation_heat_transfer`). The benchmark THM-ANA-03 solves the unit-square
Laplace problem with `T = 0` on three sides and `T = 1` on the fourth on
uniformly refined quad and simplex meshes and compares the `L2` temperature
error with the analytical Fourier series. Because the Dirichlet data jumps at
the corners of the hot side, the exact solution is not in `H^1` and the P1
`L2` rate is 1, not the smooth-solution rate 2; the CTest convergence check
uses `--expect 1.0`. THM-MMS-01 is the smooth-solution counterpart: a
manufactured temperature on the unit cube with an exact volumetric source and
exact Dirichlet data, checking `L2 ~ 2` and `H1 ~ 1` for P1. The derivation,
provenance and golden-file conventions are documented in
`tests/verification/thermal/README.md`.

Surface-to-surface radiation (gray diffuse enclosure, radiosity, Monte Carlo
view factors) is covered by `solvers.radiation_heat_transfer`: THM-RAD-01 is
the analytical exchange of two plates with `F = 1`, THM-RAD-02 checks that the
cavity view-factor rows sum to one and that `A_i F_ij = A_j F_ji`, and
THM-RAD-03 is an exact 1D conduction-radiation balance with a source whose
quadratic solution Q2 represents exactly, so the temperature, the net flux and
the boundary reactions can be compared with the closed-form values.

### 5.4 Acoustics (`acoustics`)

deal.II building blocks: `step-7` (Helmholtz), `step-29` (complex-valued,
absorbing BC), `step-62` (elastic waves), `step-64` (matrix-free),
`step-89` (MUMPS), `VectorTools`.

| ID | Type | Case | Quantity | Tolerance | Evidence |
|---|---|---|---|---|---|
| ACU-ANA-01 | analytical | 1D/2D Helmholtz duct/plane wave | pressure amplitude/phase | rel <= 2% on resolved mesh (>= 10 elements per wavelength) | `tests/acoustics/test_helmholtz_duct.cc` |
| ACU-ANA-02 | analytical | Rigid-wall cavity eigenfrequencies (acoustic modal) | eigenfrequencies | rel <= 2% for first modes | `tests/acoustics/test_cavity_modes.cc` |
| ACU-MMS-01 | mms | Manufactured Helmholtz source | `L2` pressure error | observed order >= p over 3 refinements | `tests/acoustics/test_mms_helmholtz.cc` |
| ACU-REG-01 | regression | Uniform pressure with zero source/Neumann | constant field | abs <= 1e-10 | CTest |
| ACU-REG-02 | regression | Mesh resolution warning/metric | elements per wavelength computed | report >= 6 (warn) / >= 10 (pass) | solver report test |

Promotion gate: ACU-ANA-01, ACU-MMS-01, ACU-REG-01 pass.

### 5.5 Electromagnetics (`electromagnetics`)

deal.II building blocks: `step-81` (time-harmonic Maxwell), `step-97/98`
(magnetostatics, Nedelec, Raviart-Thomas), `FE_Nedelec`, `FE_RaviartThomas`,
`FE_NedelecSZ`.

| ID | Type | Case | Quantity | Tolerance | Evidence |
|---|---|---|---|---|---|
| EM-ANA-01 | analytical | Magnetostatic conductor / Biot-Savart-solvable geometry | B/H field at probe points | rel <= 5% (mesh refined) | `tests/em/test_magnetostatic_wire.cc` |
| EM-ANA-02 | analytical | Time-harmonic waveguide / manufactured Maxwell | field components | rel <= 3% or MMS order >= p | `tests/em/test_waveguide_or_mms.cc` |
| EM-MMS-01 | mms | Manufactured Maxwell/curl-curl source (Nedelec) | `L2`/H(curl) error | observed order consistent with element | `tests/em/test_mms_maxwell.cc` |
| EM-MMS-02 | mms | Manufactured 2D TM Maxwell (`-Delta E_z - k^2 E_z = f`, exact Dirichlet) | `L2`/`H1` `E_z` error | observed order 2 / 1 for P1, 4 levels, tol 0.2 | `tests/verification/electromagnetics/verify_mms_maxwell.cc` + `reference/mms_maxwell_*.csv` (CTest `electromagnetics.mms_maxwell_*`) |
| EM-MMS-03 | mms | Manufactured 2D magnetostatics (`-div((1/mu) grad A_z) = J_z`, exact Dirichlet) | `L2`/`H1` `A_z` error | observed order 2 / 1 for P1, 4 levels, tol 0.2 | `tests/verification/electromagnetics/verify_mms_magnetostatics.cc` + `reference/mms_magnetostatics_*.csv` (CTest `electromagnetics.mms_magnetostatics_*`) |
| EM-REG-01 | regression | Divergence constraint / gauge (as applicable) | div B or residual norm | abs <= 1e-10 (solver tolerance) | CTest |
| EM-XC-01 | cross-code | Magnetostatic benchmark in Elmer/GetDP | field values | rel <= 10% initial, tighten after mesh study | manual record |

Promotion gate: EM-ANA-01 or EM-MMS-01 passes; EM-REG-01 passes.

Implemented so far: EM-MMS-02 and EM-MMS-03 live in
`tests/verification/electromagnetics/` (CTest label `electromagnetics`). Both
drive the 2D deal.II backends through the same Study vocabulary as the other
MMS cases and check the P1 orders `L2 ~ 2`, `H1 ~ 1` on quad and simplex
meshes over four refinement levels:

- EM-MMS-02 (`verify_mms_maxwell.cc`) solves the driven TM problem
  `-Delta E_z - k^2 E_z = f` with `k = 1` and the exact
  `E_z = sin(pi x) sin(pi y) + x y`, so
  `f = (2 pi^2 - 1) sin(pi x) sin(pi y) - x y`, with exact Dirichlet data on
  all four sides.
- EM-MMS-03 (`verify_mms_magnetostatics.cc`) solves
  `-div((1/mu) grad A_z) = J_z` in vacuum with the exact
  `A_z = sin(pi x) sin(pi y) + x`, so
  `J_z = (2 pi^2 / mu_0) sin(pi x) sin(pi y)`.

The derivations, provenance and golden-file conventions are documented in
`tests/verification/electromagnetics/README.md`. The solver hooks added for
these cases are the volumetric source (`source`), the Maxwell wavenumber
(`wavenumber`) and expression-valued Dirichlet data
(`E_z=<expression>` / `A_z=<expression>`).

### 5.6 Fluid dynamics (`cfd`)

deal.II building blocks: `step-22` (Stokes), `step-35` (Navier-Stokes),
`step-55/56/57` (parallel/projection), `step-67/69` (compressible Euler, DG),
`FE_Q`/`FESystem`, block preconditioners.

| ID | Type | Case | Quantity | Tolerance | Evidence |
|---|---|---|---|---|---|
| CFD-ANA-01 | analytical | Poiseuille/channel flow (Stokes) | velocity profile, pressure gradient | rel <= 1% | `tests/cfd/test_poiseuille.cc` |
| CFD-BEN-01 | benchmark | Lid-driven cavity (Re=100, 400) | velocity profiles at centerlines | rel <= 5% vs Ghia et al. reference data | `tests/cfd/test_lid_cavity.cc` + CSV |
| CFD-MMS-01 | mms | Manufactured Stokes/NS source | `L2` velocity/pressure error | observed order consistent with element pair | `tests/cfd/test_mms_stokes.cc` |
| CFD-REG-01 | regression | No-flow / hydrostatic | velocity norm | abs <= 1e-10 | CTest |
| CFD-REG-02 | regression | Mass conservation | net boundary flux | rel <= 1e-8 | CTest |
| CFD-XC-01 | cross-code | Lid-driven cavity in OpenFOAM | centerline velocities | rel <= 5% | manual record |

Promotion gate: CFD-ANA-01, CFD-MMS-01, CFD-REG-01/02 pass; CFD-BEN-01 passes
for the declared Reynolds number.

### 5.7 Multiphysics (`multiphysics`)

deal.II building blocks: `step-31/32` (Boussinesq/CHT), `step-46` (FSI),
`step-60` (immersed FSI), `step-70` (co-simulation style coupling), `preCICE`
adapter (external).

| ID | Type | Case | Quantity | Tolerance | Evidence |
|---|---|---|---|---|---|
| MPH-ANA-01 | analytical | 1D thermal expansion / thermoelastic bar | displacement, stress | rel <= 2% | `tests/multiphysics/test_thermoelastic_bar.cc` |
| MPH-BEN-01 | benchmark | Heated channel / natural convection (Boussinesq) | Nusselt number, velocity/temperature profiles | rel <= 5% vs reference | `tests/multiphysics/test_heated_channel.cc` |
| MPH-MMS-01 | mms | Manufactured coupled scalar-vector problem | `L2` errors for both fields | observed order consistent with elements | `tests/multiphysics/test_mms_coupled.cc` |
| MPH-REG-01 | regression | Coupling energy/flux conservation | interface residual | rel <= 1e-6 | CTest |
| MPH-XC-01 | cross-code | Thermoelastic/CHT case in Code_Aster or OpenFOAM | field values | rel <= 5% | manual record |

Promotion gate: MPH-ANA-01, MPH-REG-01 pass; one benchmark/cross-code case
passes.

### 5.8 Optimization (`optimization`)

deal.II building blocks: `step-79` (topology optimization, SIMP/SAND),
`step-93` (adjoint/optimization), external optimizers (Dakota, PETSc TAO,
ROL).

| ID | Type | Case | Quantity | Tolerance | Evidence |
|---|---|---|---|---|---|
| OPT-ANA-01 | analytical | Minimum compliance cantilever/MBB beam (known qualitative optimum) | compliance decrease, volume constraint | compliance <= baseline; volume within 1% of target | `tests/optimization/test_mbb_compliance.cc` |
| OPT-ANA-02 | analytical | 2D plate with a centred hole under tension, hole shape optimized | compliance history, solid area | compliance decreases monotonically; area within 1e-6 relative of the target; positive mapping determinant | `tests/test_shape_optimization.cc` (CTest `optimization.shape`) |
| OPT-REG-01 | regression | No-design-change case (uniform density fixed) | objective value | rel <= 1e-10 vs direct solve | CTest |
| OPT-REG-02 | regression | Optimizer reproducibility | objective/history | exact for deterministic seed/settings | CTest |
| OPT-BEN-01 | benchmark | Published MBB/topology case | topology/compliance | compliance within 10% of published reference; symmetry/volume satisfied | reference report |

Promotion gate: OPT-ANA-01, OPT-REG-01/02 pass.

Implemented so far: the SIMP topology prototype lives in `include/fem/optimization/topology_optimization.h` and is covered by `optimization.topology` (2D) and `optimization.topology_3d` (CTest label `optimization`). The shape-optimization prototype (`include/fem/optimization/shape_optimization.h`) covers OPT-ANA-02 and the determinism half of OPT-REG-02: a plate with a centred hole is pulled on the right edge, the hole boundary is the design boundary, and the radial offset

```
delta(theta) = hole_radius * sum_k p_k phi_k(theta),
phi_0 = 1, phi_{2k-1} = cos(k theta), phi_{2k} = sin(k theta)
```

is extended harmonically into the domain (Laplace smoothing with every other boundary vertex fixed) and moves the mesh. The objective is the compliance `c = u^T K u` under a constant solid area `A(p) = A(0)`. The sensitivity is the adjoint method: the adjoint of the compliance is the displacement itself, so `dc/dp_k = -u^T (dK/dp_k) u`, where `dK/dp_k` is a central difference of the assembled stiffness on the perturbed meshes and `dA/dp_k` the central difference of the mesh area (semi-analytical: the adjoint is exact, the stiffness derivative is finite-differenced). The optimizer is a projected gradient descent: the compliance gradient is projected on the tangent of the area constraint, the trial design is corrected back to the target area with Newton steps, and a backtracking line search halves the step until the compliance strictly decreases and all mapping determinants are positive. The test also checks the VTU output (displacement and design update) and that invalid parameters are rejected.

## 6. MPI / HPC checks

These apply to modules that claim parallel support (`step-17/18/40/55/56`
style distributed deal.II).

| ID | Check | Method | Pass rule | Evidence |
|---|---|---|---|---|
| HPC-MPI-01 | MPI correctness | Run the same case with 1, 2, 4 ranks | solution diff rel <= 1e-10 (or solver tolerance) across rank counts | CTest with `mpiexec -n N` |
| HPC-MPI-02 | Partition independence | Compare distributed vs serial vector/field norms | rel <= 1e-10 | CTest |
| HPC-SCALE-01 | Strong scaling smoke | Fixed problem, 1/2/4 ranks on CI-sized case | no slowdown > 2x regression vs recorded baseline; wall-clock reported | CI performance log (non-blocking initially) |
| HPC-SCALE-02 | Weak scaling smoke | Scale DoFs with ranks | time/DoF within 2x of baseline | manual/HPC job record |
| HPC-MEM-01 | Memory sanity | Run representative case under ASan/UBSan (serial) and massif/peak-RSS report (MPI) | no leaks/errors; peak RSS recorded | CI sanitizers + report |
| HPC-IO-01 | Parallel output | MPI run writes VTU/PVTU readable in ParaView | parallel VTU opens; global field min/max matches serial | CTest |
| HPC-DET-01 | Deterministic setup | Mesh partition/orientation handled consistently (`GridTools`, `DoFRenumbering`) | identical result across repeated runs | CTest |

HPC checks are required before a module is described as "MPI-ready" in release
notes. They are not required for the first serial `prototype` label unless the
module's acceptance criteria include parallel execution.

Implemented so far: `solvers.mpi_elasticity` (label `mpi`, run with
`mpiexec -n 2`) covers HPC-MPI-01/02 and HPC-IO-01 for static structural on
`fixtures/3d/plate_from_step.msh`. The MPI-parallel `ParallelElasticity`
solver is compared with the serial `LinearElasticity` backend (strain energy
and nodal displacement field, rel <= 1e-5) and with itself on
`MPI_COMM_SELF` (1 vs N ranks, rel <= 1e-8); the PVTU record and its pieces
are checked for the displacement and von Mises fields.

`solvers.mpi_heat_transfer` (label `mpi`, `mpiexec -n 2`) covers HPC-MPI-01/02
and HPC-IO-01 for steady thermal conduction on the same plate fixture (bottom
fixed at 0 K, top flux 10 W/m^2, k = 1 W/m/K). `ParallelHeatTransfer` is
compared with the serial `HeatTransfer` backend (temperature L2 norm, rel <=
1e-5) and with itself on `MPI_COMM_SELF` (1 vs N ranks, rel <= 1e-8); the PVTU
record and its pieces are checked for the temperature field.

`solvers.mpi_modal` (label `mpi`, `mpiexec -n 2`) covers HPC-MPI-01/02 and
HPC-IO-01 for free-vibration analysis on the plate fixture with all six
boundaries clamped (degree 2). The test compares the first three natural
frequencies of `ParallelModalAnalysis` with the serial `ModalAnalysis` backend
(rel <= 1e-6) and with a 1-rank solve on `MPI_COMM_SELF` (1 vs N ranks,
rel <= 1e-5); the PVTU records and their pieces are checked for the
displacement and frequency fields. Fifteen modes are requested because the
clamped plate has a dense low spectrum and SLEPc sizes its Krylov basis from
the number of requested modes. Stiffness and mass are assembled as PETSc MPI
matrices, the fixed dofs are eliminated, and the free block is solved with
SLEPc Krylov-Schur around a shift-invert transformation at zero (inner
solves: PETSc's direct LU, MUMPS or SuperLU_DIST on several ranks).

`solvers.mpi_acoustics` (label `mpi`, `mpiexec -n 2`) covers HPC-MPI-01/02 and
HPC-IO-01 for the closed-cavity acoustic eigenproblem (`-Delta p = k^2 p`,
pressure-release walls) on a generated unit cube hex mesh at degree 1.
`ParallelAcoustics` is compared with the serial `Acoustics` backend (first
three eigenvalues `k^2`, rel <= 1e-6) and with itself on `MPI_COMM_SELF`
(1 vs N ranks, rel <= 1e-5); the PVTU records and their pieces are checked for
the pressure and frequency fields and for the global normalization
`max |p| = 1`. Stiffness and mass are assembled as PETSc MPI matrices, the
wall dofs are eliminated, and the free block is solved with SLEPc Krylov-Schur
around a shift-invert transformation at zero (inner solves: PETSc's direct
LU, MUMPS or SuperLU_DIST on several ranks).

`solvers.mpi_maxwell` (label `mpi;electromagnetics`, `mpiexec -n 2`) covers
HPC-MPI-01/02 and HPC-IO-01 for the 2D TM waveguide eigenproblem
(`-Delta E_z = k_c^2 E_z`, PEC walls) on a generated 40 x 20 quad mesh of the
rectangular guide `a x b = 1 x 0.5`. `ParallelMaxwell` is compared with the
serial `Maxwell` backend (first cutoff wavenumbers `k_c^2`, rel <= 1e-6), with
the analytical TM11 value `k_c^2 = pi^2 (1/a^2 + 1/b^2)` (rel <= 1%, the P1
discretization error of the serial test), and with itself on `MPI_COMM_SELF`
(1 vs N ranks, rel <= 1e-5); the PVTU records and their pieces are checked for
the `E_z_mode_<k>` and `cutoff_frequency_Hz` fields, the global normalization
`max |E_z| = 1` and `E_z = 0` on the PEC walls. Stiffness and mass are
assembled as PETSc MPI matrices, the wall dofs are eliminated, and the free
block is solved with SLEPc Krylov-Schur around a shift-invert transformation
at zero (inner solves: PETSc's direct LU, MUMPS or SuperLU_DIST on several
ranks). `eps_r`/`mu_r` enter only the cutoff frequency
`f_c = c k_c / (2 pi)` with `c = 1/sqrt(eps_0 eps_r mu_0 mu_r)`; the test also
checks that the wavenumbers are material-independent and the frequencies
scale by `1/sqrt(eps_r mu_r)`.

`solvers.mpi_stokes` (label `mpi`, `mpiexec -n 2`) covers HPC-MPI-01/02 and
HPC-IO-01 for incompressible flow on the Poiseuille channel benchmark of
`tests/test_stokes.cc` (body-force-driven channel, no-slip walls, parabolic
inlet, zero-pressure outlet). `ParallelStokes` solves the Taylor-Hood
saddle-point system with PETSc's MUMPS interface
(`PETScWrappers::SparseDirectMUMPS`, LU pivoting for the indefinite matrix).
The test recomputes the velocity L2 error of the distributed solution against
the exact parabolic profile (`<= 1e-9` of the exact norm), compares the
velocity, pressure, divergence and outflow of `ParallelStokes` with the serial
`Stokes` backend (rel <= 1e-6, abs <= 1e-8) and with a 1-rank solve on
`MPI_COMM_SELF` (rel <= 1e-8); the PVTU record and its pieces are checked for
the velocity, pressure and velocity magnitude fields. A no-flow case exercises
the parallel pressure gauge pin.

`solvers.mpi_two_phase` (label `mpi`, `mpiexec -n 2`) covers HPC-MPI-01/02 and
HPC-IO-01 for two-phase Darcy flow on the Buckley-Leverett benchmark of
`tests/test_two_phase_flow.cc` (water injected on the left at pressure 1 and
saturation 1, oil at pressure 0 on the right, no-flow top and bottom, quadratic
relative permeabilities, unit viscosities). `ParallelTwoPhaseFlow` reads the MSH
file on rank 0, METIS-partitions it and broadcasts the `Study`; it assembles the
RT0/DGQ0 mixed pressure-velocity saddle point and the DGQ0 saturation transport
as PETSc MPI matrices and solves both with MUMPS through PETSc. The CFL time
step and the mass diagnostics are MPI reductions, and the saturation transport
reads the neighbour cell averages from a ghosted vector. The test compares the
shock front position (abs <= 0.25 cell width), the L1 saturation profile
difference (<= 1e-6), the saturation integral and the injected volume
(rel <= 1e-8) with the serial `TwoPhaseFlow` backend and with a 1-rank solve on
`MPI_COMM_SELF`; the PVTU record and its pieces are checked for the velocity,
pressure and saturation fields.

`solvers.mpi_plasticity` (label `mpi`, `mpiexec -n 2`) covers HPC-MPI-01/02 and
HPC-IO-01 for small-strain J2 plasticity on the uniaxial bar of
`tests/test_plasticity.cc` (40 x 2 x 2 hexahedra of a quarter bar, symmetry
planes, 300 MPa axial traction in 6 load steps, E = 210 GPa, yield stress
200 MPa, hardening 2 GPa). `ParallelPlasticity` runs the same radial return
mapping and consistent tangent as the serial `Plasticity` backend inside a
parallel Newton-Raphson loop; the quadrature-point history is kept per locally
owned cell and committed after each converged load step, and the Newton
systems are solved with MUMPS LU (the consistent tangent is only guaranteed to
be symmetric, and the container's PETSc build has no ILU for `mpiaij` matrices
while BoomerAMG stagnates on this bar). The test compares the displacement
norm, the gauge stress-strain response (numerical strain from the gauge-plane
displacement, von Mises stress and equivalent plastic strain) and the maximum
equivalent plastic strain with the serial backend (rel <= 1e-5 for the
norm/strain/stress, 1e-4/1e-3 for the plastic quantities) and the 1-rank vs
N-rank nodal displacement field (rel <= 1e-8); the PVTU record and its pieces
are checked for the displacement, von Mises and equivalent plastic strain
fields.

`solvers.mpi_combustion` (label `mpi`, `mpiexec -n 2`) covers HPC-MPI-01/02 and
HPC-IO-01 for the one-step Arrhenius combustion prototype on the two cases of
`tests/test_combustion.cc`: 0D auto-ignition on the triangular square fixture
(simplex cells) and 1D advection of an ignition front on a 20 x 2 quadrilateral
strip (inlet/outlet/wall boundaries). `ParallelCombustion` reads the MSH file on
rank 0, METIS-partitions it and distributes it with
`parallel::fullydistributed::Triangulation`; the study is broadcast. Mass,
advection-diffusion (SUPG) and the implicit backward-Euler operators are PETSc
MPI matrices, the Dirichlet rows are eliminated during assembly, the systems
are solved with GMRES and BoomerAMG (ILU without hypre), and all history
maxima, norms and Picard increments are MPI reductions. The test compares the
maximum-temperature and maximum-fuel histories with the serial `Combustion`
backend (absolute 1e-3 K / 1e-6; observed ~1e-10 K for the ignition and ~2e-8 K
for the front), checks the adiabatic bounds of the front (<= 805 K, > 650 K)
and the burnout of the 0D mixture, and compares a 1-rank solve on
`MPI_COMM_SELF` with the 2-rank solve (relative 1e-8 on the final maxima). The
PVTU record and its pieces are checked for the temperature, fuel and reaction
rate fields.

`solvers.mpi_fsi` (label `mpi`, `mpiexec -n 2`) covers HPC-MPI-01/02 and
HPC-IO-01 for partitioned fluid-structure interaction on the regression case of
`tests/test_fsi.cc`: a Stokes channel over an elastic block, parabolic inlet,
zero-pressure outlet, solid bottom fixed and solid sides sliding
(`fixed-x`). `ParallelFSI` runs the same fixed-point coupling as the serial
`FluidStructureInteraction` backend. Rank 0 reads the MSH file, extracts the
fluid and solid subdomains and METIS-partitions each one; both are distributed
with `parallel::fullydistributed::Triangulation` and the `Study` is broadcast.
The Stokes saddle-point system, the solid stiffness and the Laplace mesh-motion
system are assembled as PETSc MPI matrices and solved with MUMPS through PETSc
(full LU; the mesh-motion matrix is symmetric positive definite). The interface
exchange uses MPI reductions: solid interface displacements are summed and
counted per vertex, fluid tractions are gathered per face quadrature point, and
the coupling residual and Aitken dot products are partitioned global sums. The
fluid mesh moves with the interface and the shared vertices are synchronized
with `TriangulationBase::communicate_locally_moved_vertices()`. The test
compares the interface displacement, the outflow and the fluid velocity norm
with the serial backend (rel <= 1e-4, the tolerance that pins the serial FSI
regression), requires the coupling iterations to differ by at most 2 and the
coupling residual to be <= 1e-9, and compares a 1-rank solve on `MPI_COMM_SELF`
with the 2-rank solve (rel <= 1e-6 on the interface displacement). The fluid
PVTU record and its pieces are checked for the velocity, pressure and velocity
magnitude fields, and the solid PVTU for the displacement.

No extra `mpiexec` flags are needed for 2 ranks in the deal.II container
(OpenMPI, 4 slots): the CTest command is plain `mpiexec -n 2`. Pass
`--oversubscribe` when asking for more ranks than slots (for example `-n 8` on
4 cores), and `--allow-run-as-root` only when the container runs as root.

## 7. CI gates

| Gate | When | Runs | Blocking |
|---|---|---|---|
| G0 Contracts | every PR / push | `cmake --preset contracts`, build, `ctest` (metadata, msh meta, module catalog, stub service) | yes |
| G1 Lint/format | every PR | clang-format check, CMake format (if configured), no-hard-coded-id grep for module code | yes |
| G2 deal.II build | PRs touching deal.II code; nightly | container build with `FEM_REQUIRE_DEALII=ON`, unit/integration tests | yes for deal.II PRs once container validated |
| G3 Module verification | PRs touching a module | module-specific CTest label (`ctest -L structural`) including analytical/MMS/regression | yes for that module |
| G4 MPI smoke | nightly / PRs touching parallel code | `mpiexec -n 2` selected tests | yes for MPI-labelled modules |
| G5 Benchmarks/manual | release candidate / milestone | cross-code comparisons, larger benchmarks, HPC scaling | no (release checklist) |

Promotion rule: a PR that changes `ModuleStatus` from `planned` to `prototype`
must pass G0-G3 for that module and include evidence links in the PR/commit
message.

## 8. Definition of done for module promotion

A module moves `planned -> prototype` only when all are true:

- [ ] End-to-end path works: geometry/mesh input -> model setup -> solve ->
      VTU output.
- [ ] `ModuleInfo` steps and status in `module_catalog.cc` match reality.
- [ ] All global checks GLO-MESH/UNIT/IO relevant to the module pass.
- [ ] Module verification matrix cases required by Section 5 pass at declared
      tolerances.
- [ ] Simplex path validated (ADR 0002); hex path validated or explicitly
      marked unsupported with a runtime error.
- [ ] Tests are automated in CTest with a module label.
- [ ] Reference numbers/provenance are committed (small) or documented
      (external).
- [ ] Known limitations are recorded in the module's doc/ADR.
- [ ] CI gate G3 is green.

## 9. Out-of-scope / non-FEM modules

Modules classified as D in `docs/ansys-coverage.md` (ray optics, Twin Builder,
Granta, Minerva/Cloud/AI, Scade/medini) are not verified as FEM solvers. If
integrated, they get interface contract tests (input/output schema, process
lifecycle, provenance) and are labelled by their own integration status, not
`prototype` FEM solver status.

## 10. Verification harness

The harness lives in the repository and runs under CTest:

| Piece | Purpose |
|---|---|
| `scripts/compare_csv.py` | Compare a golden CSV with a produced CSV using `|a-b| <= atol + rtol*|b|`; prints a per-row diff table and exits nonzero on mismatch |
| `scripts/convergence_table.py` | Compute the observed order `p = log(e_prev/e)/log(h_prev/h)` and optionally check it against an expected order |
| `tests/reference/` | Small golden CSV fixtures used by the harness self-tests |

CTest labels:

- `contracts`: pure C++/Python contract and harness tests.
- `ui`: Slint UI service tests.
- module labels (`structural`, `thermal`, ...) are added when the corresponding
  solver tests land.

Run only the contract layer:

```sh
ctest --test-dir build --output-on-failure -L contracts
```

The harness is self-tested: one CTest case must pass the comparison, one must
detect a deliberate mismatch (`WILL_FAIL`), and one must recover a known
convergence order.

