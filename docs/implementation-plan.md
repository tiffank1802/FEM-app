# Implementation Plan

Status: draft, 2026-12-07. Companion to `docs/ansys-coverage.md`,
`docs/verification.md`, and ADRs 0001-0007.

This plan turns the ANSYS-coverage study into an executable backlog. It assumes
the architecture in ADR 0006: a modular workbench with shared CAD/mesh/material
/post-processing services and one solver backend per module.

## 1. Principles

- **Verification first** (ADR 0007): a module becomes `prototype` only after
  its `docs/verification.md` matrix passes.
- **Small vertical slices**: every work package lands an end-to-end path that
  can be tested, not a layer with no runnable result.
- **Contracts before solvers**: shared interfaces (`MeshMeta`, `FemModel`,
  `FemService`, module catalogue, study schema) land before dependent module
  work.
- **One worktree per work package stream** (ADR 0005): 3-5 active worktrees,
  short-lived `feat/<area>` branches, daily rebase on `main`.
- **Separate processes for external engines** (Section 10 of
  `docs/ansys-coverage.md`): GPL or polyglot backends run as subprocesses
  behind `SolverBackend`; no in-process GPL linking.
- **Simplex first, hex kept** (ADR 0002): validate simplex before marking a
  feature done.

## 2. Current baseline (as of 2026-12-07)

Already present on `main`:

- Contracts: `MeshMeta`, `FemModel<dim>`, `FemService`, `ModuleCatalog`.
- Mesh I/O: `msh_meta` parser, `MeshReader<dim>` (MSH 2.2).
- UI shell: Slint skeleton + `StubFemService`.
- Fixtures/scripts: MSH fixtures, `scripts/make_fixtures.sh`,
  `scripts/worktree.sh`, `scripts/bootstrap-worktrees.sh`.
- Tests: mesh meta/json/reader, module catalog, stub service.

Not yet present: real STEP->Gmsh automation from SolidCraft, a deal.II solver
implementation, study serialization, result viewer, verification harness,
MPI/HPC pipeline.

## 3. Phased roadmap

| Phase | Scope | Exit criterion |
|---|---|---|
| P0 Foundation | Workbench shell, CAD->STEP->MSH pipeline, study schema, verification harness, one runnable structural smoke path | A CAD/fixture part opens, meshes, runs a structural smoke solve, writes VTU, and G0-G2 pass |
| P1 Core FEM | Static structural, modal, thermal, acoustics (deal.II-first) | Each module passes its Section 5 matrix in `docs/verification.md`; `ModuleStatus` promoted to `prototype` |
| P2 Electromagnetics | Magnetostatics and time-harmonic Maxwell (deal.II/NGSolve/Elmer evaluation) | EM matrix passes; backend choice recorded by ADR |
| P3 CFD / CHT | Stokes/Navier-Stokes, conjugate heat transfer (deal.II prototype, OpenFOAM/SU2 integration path) | CFD/CHT matrix passes for declared laminar cases; coupling contract defined |
| P4 Advanced mechanics / multiphysics | Plasticity, contact, FSI, topology optimization; external structural/DEM/explicit backends | Each delivered capability has a passing benchmark; external backends isolated behind process contract |
| Research | Explicit impact, multiphase, DEM, combustion, ray optics, system simulation | Separate ADR + engine decision per topic; no `prototype` label without matrix |

## 4. Work packages

### P0 — Foundation

| ID | Work package | Depends on | Worktree / branch | Backend / owner | Key deliverables | Acceptance criteria / DoD |
|---|---|---|---|---|---|---|
| WP-00 | Verification harness | none | `infra` / `feat/infra` | CMake/CTest/Python | `tests/reference/` layout, CTest labels (`contracts`, `structural`, `mpi`, etc.), CSV/VTU diff helper, convergence-table script | `ctest -L contracts` passes; helper can compare a golden CSV with tolerance; documented in `docs/verification.md` |
| WP-01 | CAD->mesh pipeline | none | `cad-mesh` / `feat/cad-mesh` | SolidCraft CLI + Gmsh | scripted STEP AP242 export, Gmsh `.geo`/CLI meshing, physical-group naming convention, regenerated fixtures | `scripts/make_fixtures.sh` exits 0; 2D+3D fixtures have stable ids; `GLO-MESH-*`/`GLO-CAD-01` pass |
| WP-02 | Study schema & serialization | none | `dealii-io` / `feat/dealii-io` | C++ contracts (no deal.II) | `Study` struct (geometry, module, mesh, materials, BCs, solver settings, results), JSON read/write, validation | round-trip test passes (`GLO-IO-02`); invalid study rejected with clear error |
| WP-03 | Solver backend contract | WP-02 | `dealii-io` / `feat/dealii-io` | C++ interface | `SolverBackend` interface (prepare/solve/cancel/progress/result metadata), process-backed backend adapter, error model | contract compiles without deal.II; fake backend test passes |
| WP-04 | deal.II structural smoke backend | WP-01, WP-02, WP-03 | `dealii-io` / `feat/dealii-io` | deal.II | `LinearElasticityModel<dim>` implementing `FemModel` (or `SolverBackend`), reads mesh+BCs, assembles, solves, writes VTU | `STR-REG-01` smoke on cantilever fixture passes; `fem_app` runs end-to-end |
| WP-05 | UI workflow wiring | WP-02, WP-03 | `ui-slint` / `feat/ui-slint` | Slint C++ | wire `FemService` to open/select/mesh/run/status; async worker for local solve; progress/status updates | `GLO-UI-01` passes; UI remains responsive during solve (manual) |
| WP-06 | Post-processing baseline | WP-04 | `dealii-io` / `feat/dealii-io` | deal.II + VTK/ParaView | VTU fields (displacement, stress), result metadata, ParaView open instructions | `GLO-IO-01` passes; VTU contains expected fields |
| WP-07 | CI/container hardening | WP-00 | `infra` / `feat/infra` | Docker/GitHub Actions | validated dev container, deal.II CI job, CTest labels wired to G0-G2 | G0 green on PR; G2 green in container; `FEM_DEALII_CI` decision documented |

### P1 — Core FEM (deal.II first)

| ID | Work package | Depends on | Worktree / branch | Backend / owner | Key deliverables | Acceptance criteria / DoD |
|---|---|---|---|---|---|---|
| WP-10 | Static structural module | WP-04, WP-00 | `dealii-io` / `feat/structural` | deal.II | linear elasticity (`step-8` pattern), material/BC mapping by id, stress recovery, simplex+hex | STR-ANA-01/02, STR-MMS-01, STR-REG-01/02 pass; G3 structural green |
| WP-11 | Modal module | WP-10 | `dealii-io` / `feat/modal` | deal.II + SLEPc/ARPACK | eigenproblem (`step-36`), mode extraction, rigid-body mode check | MOD-ANA-01, MOD-REG-01/02 pass; mode shapes written to VTU |
| WP-12 | Thermal steady/transient | WP-03, WP-00 | `dealii-io` / `feat/thermal` | deal.II | scalar heat (`step-26`), transient (`step-86` optional), temperature/flux BCs | THM-ANA-01, THM-MMS-01, THM-REG-01/02 pass |
| WP-13 | Acoustics Helmholtz | WP-03, WP-00 | `dealii-io` / `feat/acoustics` | deal.II | Helmholtz (`step-7/29`), complex pressure, impedance/radiation BC | ACU-ANA-01, ACU-MMS-01, ACU-REG-01 pass |
| WP-14 | Materials & units system | WP-02 | `infra` / `feat/materials` | contracts + UI | material card schema, unit-aware property conversion, shared material store | `GLO-UNIT-01/02` pass; materials referenced by name in study |
| WP-15 | Result comparison/report | WP-10 | `infra` / `feat/verification-report` | Python/CTest | convergence plots/tables, pass/fail report, artifact upload | report generated for at least structural+thermal; CI stores artifacts |

### P2 — Electromagnetics

| ID | Work package | Depends on | Worktree / branch | Backend / owner | Key deliverables | Acceptance criteria / DoD |
|---|---|---|---|---|---|---|
| WP-20 | EM backend evaluation ADR | WP-03 | `infra` / `feat/em-eval` | research/doc | evaluate `step-81/97/98` vs NGSolve vs Elmer for target cases | ADR accepted with benchmark evidence and licence notes |
| WP-21 | Magnetostatics | WP-20, WP-00 | `dealii-io` / `feat/em-mag` | deal.II (`FE_Nedelec`, `step-97/98`) or chosen backend | vector potential solve, B/H post-processing | EM-ANA-01 or EM-MMS-01, EM-REG-01 pass |
| WP-22 | Time-harmonic Maxwell | WP-21 | `dealii-io` / `feat/em-maxwell` | deal.II (`step-81`) or NGSolve | frequency-domain solve, ports/PML scope defined | EM-ANA-02 passes or documented limitation + MMS pass |

### P3 — CFD / CHT

| ID | Work package | Depends on | Worktree / branch | Backend / owner | Key deliverables | Acceptance criteria / DoD |
|---|---|---|---|---|---|---|
| WP-30 | Stokes/NS prototype | WP-03, WP-00 | `dealii-io` / `feat/cfd` | deal.II (`step-22/35/57`) | laminar incompressible solver, block preconditioner, BCs | CFD-ANA-01, CFD-MMS-01, CFD-REG-01/02 pass |
| WP-31 | Lid-driven cavity benchmark | WP-30 | `dealii-io` / `feat/cfd` | deal.II | Re=100/400 case, centerline extraction | CFD-BEN-01 passes |
| WP-32 | OpenFOAM backend adapter | WP-03 | `infra` / `feat/openfoam-adapter` | process adapter | case generation, run, result import (VTU) | same Poiseuille/cavity case runs; outputs mapped to study results |
| WP-33 | Conjugate heat transfer | WP-12, WP-30 | `dealii-io` / `feat/cht` | deal.II (`step-31/32`) or OpenFOAM | coupled thermal-fluid case | MPH-BEN-01 or equivalent CHT benchmark passes |

### P4 — Advanced mechanics / multiphysics

| ID | Work package | Depends on | Worktree / branch | Backend / owner | Key deliverables | Acceptance criteria / DoD |
|---|---|---|---|---|---|---|
| WP-40 | Nonlinear elasticity/plasticity | WP-10 | `dealii-io` / `feat/nonlinear` | deal.II (`step-44/42`) | hyperelastic/plastic constitutive model, Newton convergence | MMS/benchmark per capability; convergence table |
| WP-41 | Contact mechanics | WP-40 | `dealii-io` / `feat/contact` | deal.II / Code_Aster eval | contact constraints, frictionless first | contact patch test + benchmark passes |
| WP-42 | FSI coupling | WP-10, WP-30 | `dealii-io` / `feat/fsi` | deal.II (`step-46/70`) / preCICE | partitioned coupling, interface exchange | MPH-REG-01 conservation + benchmark passes |
| WP-43 | Topology optimization | WP-10 | `dealii-io` / `feat/optimization` | deal.II (`step-79/93`) | SIMP/compliance objective, volume constraint | OPT-ANA-01, OPT-REG-01/02 pass |
| WP-44 | External structural backend | WP-03 | `infra` / `feat/codeaster-adapter` | Code_Aster process | input/export/run/import adapter | same cantilever benchmark matches within 5% |
| WP-45 | Explicit/DEM evaluation | WP-03 | `infra` / `feat/explicit-eval` | OpenRadioss/Kratos eval | ADR + prototype scope decision | ADR accepted; no FEM prototype claim |

### Research (ADR-gated, no prototype label by default)

| ID | Topic | Worktree / branch | Backend candidate | Exit criterion |
|---|---|---|---|---|
| WR-01 | Multiphase / VOF | `research/multiphase` | OpenFOAM | ADR with benchmark and licence |
| WR-02 | DEM / particles | `research/dem` | Kratos DEM / YADE / LIGGGHTS | ADR + coupling contract |
| WR-03 | Combustion / chemistry | `research/combustion` | OpenFOAM + Cantera | ADR + safety/scope limits |
| WR-04 | Ray optics | `research/optics-ray` | Embree/OptiX | separate non-FEM integration ADR |
| WR-05 | FDTD photonics | `research/fdtd` | Meep/openEMS | ADR |
| WR-06 | System simulation / digital twin | `research/system-sim` | OpenModelica/preCICE | ADR |
| WR-07 | MBSE/safety/AI cloud | `research/platform` | n/a | explicit "not FEM backend" decision |

## 5. Worktree / backend mapping

| Worktree (branch) | Purpose | Backend(s) | Active in |
|---|---|---|---|
| `cad-mesh` (`feat/cad-mesh`) | STEP export, Gmsh meshing, fixtures, id convention | SolidCraft, Gmsh | P0 |
| `dealii-io` (`feat/dealii-io`) | Shared deal.II I/O/model base, mesh reader, VTU, solver base classes | deal.II | P0 onward |
| `infra` (`feat/infra`) | CMake, CI, container, scripts, docs, verification harness | CTest, Docker, Python | P0 onward |
| `ui-slint` (`feat/ui-slint`) | Desktop/web UI workflow | Slint C++ | P0 onward |
| `feat/structural` | Static structural solver | deal.II (`step-8/17/18`) | P1 |
| `feat/modal` | Modal solver | deal.II (`step-36`, SLEPc) | P1 |
| `feat/thermal` | Thermal solver | deal.II (`step-26/86`) | P1 |
| `feat/acoustics` | Acoustics solver | deal.II (`step-7/29/62`) | P1 |
| `feat/materials` | Material/unit schema | contracts | P1 |
| `feat/verification-report` | Verification reports/artifacts | Python/CTest | P1 |
| `feat/em-*` | EM solvers | deal.II / NGSolve / Elmer | P2 |
| `feat/cfd` | CFD prototype | deal.II (`step-22/35/57`) | P3 |
| `feat/openfoam-adapter` | OpenFOAM process backend | OpenFOAM | P3 |
| `feat/cht` | CHT coupling | deal.II/OpenFOAM | P3 |
| `feat/nonlinear`, `feat/contact`, `feat/fsi`, `feat/optimization` | Advanced mechanics | deal.II / Code_Aster / preCICE | P4 |
| `feat/codeaster-adapter` | External structural backend | Code_Aster | P4 |
| `research/*` | Engine evaluations | varies | Research |

Rule: no more than 3-5 active worktrees. A module worktree is created only when
its dependencies have merged to `main`.

## 6. Parallelization waves

Waves are the maximum safe concurrency. A wave starts only after its
dependencies merge and the relevant CI gate is green.

| Wave | Can run in parallel | Must be sequential before next wave | Gate |
|---|---|---|---|
| W0 | WP-00 (infra/harness), WP-01 (cad-mesh), WP-02 (study schema) | none | G0 |
| W1 | WP-03 (solver contract, after WP-02), WP-07 (CI/container, after WP-00), WP-14 (materials schema, after WP-02) | WP-02 merged | G0, G1 |
| W2 | WP-04 (structural smoke, after WP-01/02/03), WP-05 (UI wiring, after WP-02/03) | WP-01, WP-03 merged | G0-G2 |
| W3 | WP-06 (post-processing, after WP-04), WP-10 (structural verification, after WP-04/WP-00), WP-12 (thermal, after WP-03/WP-00), WP-13 (acoustics, after WP-03/WP-00) | WP-04 merged | G2, G3 per module |
| W4 | WP-11 (modal, after WP-10), WP-15 (verification report), WP-20 (EM evaluation) | WP-10 merged for modal; WP-00 for reports | G3 |
| W5 | WP-21 (magnetostatics), WP-30 (Stokes/NS prototype), WP-32 (OpenFOAM adapter) | WP-20 for EM choice; WP-03/WP-00 for CFD/adapter | G3 |
| W6 | WP-22 (Maxwell), WP-31 (cavity benchmark), WP-33 (CHT), WP-43 (topology optimization) | WP-21/30/12 as applicable | G3, selective G4 |
| W7 | WP-40/41/42/44/45 (advanced/external) | P3 stable; ADRs accepted | G3-G5 |

Parallel-safe combinations:
- `cad-mesh` + `infra` + `ui-slint` (different file ownership).
- `thermal` + `acoustics` after WP-03/WP-00 (separate module backends, same
  contract).
- `openfoam-adapter` + `dealii-io` CFD work (process boundary).

Not parallel-safe:
- Two worktrees editing `FemService`, `MeshMeta`, `Study`, or module catalog
  contract at the same time.
- Promoting module status before verification evidence lands.
- Changing fixture ids without updating all dependent tests in the same PR.

## 7. Definition of done

### 7.1 Work-package DoD

A work package is done when:

- Scope is limited to owned files; shared-contract changes merged first.
- Code builds in the declared preset (`contracts` and/or deal.II container).
- Tests covering the change pass locally and in CI.
- Docs updated (ADR/plan/verification) when behaviour or workflow changes.
- No hard-coded mesh boundary/material ids in solver code.
- For solver work: simplex path validated (ADR 0002) or an explicit runtime
  error states the limitation.
- PR is small, rebased on `main`, reviewed, and the worktree removed after
  merge.

### 7.2 Module promotion DoD (planned -> prototype)

All items in `docs/verification.md` Section 8, plus:

- `module_catalog.cc` status updated in the same PR as the evidence.
- Release note / changelog entry states what is verified and what is not.
- Known limitations listed (units, BC types, element orders, MPI support).

## 8. Risks and stop conditions

| Risk | Impact | Mitigation | Stop condition (escalate / re-plan) |
|---|---|---|---|
| Scope explosion across ANSYS portfolio | never finishes | keep P0-P1 narrow; ADR-gate research topics | if a PR adds a new module without a verification matrix entry, stop and add the matrix first |
| deal.II simplex limitations (ADR 0002) | feature blocked or wrong result | test simplex+hex; isolate element selection; runtime error for unsupported path | if a required feature is unavailable on simplex and no hex fallback is feasible for the target geometry, record limitation and defer module promotion |
| Gmsh GPL contamination | licence risk | keep Gmsh as external process only (ADR 0003) | if code links Gmsh libraries into a distributed binary, stop and revert to process boundary |
| Slint licence mismatch | distribution/legal risk | confirm licence before release (ADR 0004) | if distribution model conflicts with GPL/commercial terms, stop release and choose licence |
| Web solver split complexity | stalled web target | desktop first; remote `FemService` only after local service stable | if web target blocks P0/P1, defer web and keep desktop vertical slice green |
| Missing/unstable reference data | false confidence | prefer analytical/MMS; record provenance for cross-code refs | if no authoritative reference exists, keep case as diagnostic and do not use it as sole promotion gate |
| Long solve/benchmark runtimes | slow CI | label tests; run heavy benchmarks nightly/manual (G5) | if G3 exceeds agreed CI budget, split into smoke (blocking) and benchmark (nightly) |
| MPI nondeterminism | unreliable results | GLO/HPC determinism checks, pinned toolchain/container | if MPI and serial results differ beyond tolerance, block MPI-ready claim |
| External engine/version drift | irreproducible results | containerize adapters; pin versions; capture command/output | if adapter cannot reproduce reference result on pinned version, mark backend experimental |
| Shared-contract churn | merge conflicts | contracts first, daily rebase, 3-5 worktrees max | if >2 active PRs touch same contract, freeze contract and serialize merges |

## 9. Concrete deal.II building blocks (by package)

| Package | deal.II tutorials / classes |
|---|---|
| Mesh/model base | `GridIn::read_msh`, `Triangulation`, `DoFHandler`, `AffineConstraints`, `VectorTools`, `DataOut` |
| Static structural | `step-8` (`FESystem`, elasticity), `FE_SimplexP`/`FE_Q`, `QGaussSimplex`/`QGauss`, `MappingFE` |
| Modal | `step-36`, `SLEPcWrappers`/`ArpackSolver`, `SolverControl` |
| Thermal | `step-26`, `step-86` (PETSc TS), `TimeStepping` |
| Acoustics | `step-7`, `step-29`, `step-62` |
| EM | `step-81`, `step-97`, `step-98`, `FE_Nedelec`, `FE_RaviartThomas` |
| CFD | `step-22`, `step-35`, `step-55`, `step-57`, block preconditioners |
| CHT/FSI | `step-31/32`, `step-46`, `step-70` |
| Nonlinear/contact | `step-41`, `step-42`, `step-44` |
| Optimization | `step-79`, `step-93` |
| MPI/HPC | `step-17`, `step-18`, `step-40`, `step-50`, `Utilities::MPI` |

## 10. Immediate next actions

1. Merge this planning set (`docs/implementation-plan.md`,
   `docs/verification.md`, ADR 0007).
2. Start W0 in parallel: WP-00 (`infra`), WP-01 (`cad-mesh`), WP-02
   (`dealii-io`).
3. Land WP-03 contract before any solver worktree starts.
4. Implement WP-04 as the first end-to-end verified slice; do not promote
   `static_structural` until WP-10 verification cases pass.
5. After every module promotion PR, update `docs/ansys-coverage.md` status
   notes if the coverage claim changes.
