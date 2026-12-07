# ANSYS module coverage study

Status: research note, 2026-12-07.

This note maps the ANSYS product portfolio to an open-source workbench built on
deal.II. It is a scoping study, not a claim of numerical parity with ANSYS.

## 1. Summary

- ANSYS is a portfolio of dozens of products, not a single solver.
- deal.II is a strong foundation for the PDE-based core: elasticity, heat,
  modal analysis, acoustics, electromagnetics, incompressible flow and
  multiphysics coupling.
- Several ANSYS products are not finite-element solvers at all: ray optics
  (Speos, Zemax), system simulation (Twin Builder), PDM/cloud/AI (Minerva),
  embedded software (Scade) and functional safety (medini).
- A realistic target is a modular workbench that covers a verified subset,
  shares CAD/mesh/material/post-processing, and plugs one solver backend per
  module.
- CAD is a front-end concern: SolidCraft exports STEP AP242, Gmsh meshes it,
  deal.II reads MSH 2.2.

## 2. Sources

- ANSYS product portfolio: <https://www.ansys.com/products>
- deal.II tutorial index (the tutorial numbers cited below):
  <https://dealii.org/current/doxygen/deal.II/Tutorial.html>
- Gmsh reference manual: <https://gmsh.info/doc/texinfo/gmsh.html>
- SolidCraft: <https://github.com/tangency-labs/solidcraft>

## 3. The ANSYS landscape

The official product page groups the portfolio into collections:

| Collection | Representative products |
|---|---|
| 3D Design | Discovery |
| Structures | Mechanical, LS-DYNA, Sherlock |
| Fluids | Fluent, CFX, Rocky |
| Electronics | HFSS, Motor-CAD, Icepak |
| Optics | Speos, Zemax OpticStudio, Lumerical FDTD |
| Acoustics | Acoustics Analysis |
| Additive Manufacturing | Additive |
| AI / Cloud / Connect | SimAI, Cloud, Connect |
| Digital Twins / Systems | Twin Builder, System Coupling |
| Materials | Granta |
| Safety Analysis | medini |
| Embedded Software | Scade |

Other well-known products (Mechanical APDL, Maxwell, SIwave, Q3D Extractor,
Autodyn, Motion, Rigid Body Dynamics, Polyflow, Forte, Chemkin, optiSLang,
SpaceClaim, EnSight) belong to the same ecosystem without appearing in the
top navigation.

## 4. deal.II building blocks

The deal.II tutorial already demonstrates most of the mathematical ingredients:

| Topic | deal.II basis |
|---|---|
| Linear elasticity | step-8 (`FESystem`), step-17/18 (parallel), step-44 (finite strain) |
| Plasticity and contact | step-41 (obstacle), step-42 (elasto-plastic contact) |
| Modal analysis | step-36 (eigenvalue problem with SLEPc) |
| Heat conduction | step-26 (adaptive transient), step-86 (PETSc time stepping) |
| Conjugate heat transfer | step-31/32 (Stokes + temperature) |
| Stokes / Navier-Stokes | step-22 (Stokes), step-35/57 (Navier-Stokes), step-55/56/104 (parallel/GPU) |
| Compressible flow | step-33/67/69 (Euler), step-12/39/59/74 (DG) |
| Porous media / two-phase | step-21, step-43 |
| Particles / DEM foundation | step-19, step-68 |
| Helmholtz / acoustics | step-7, step-29, step-62, step-64, step-89 |
| Time-harmonic Maxwell | step-81 |
| Magnetic vector potential | step-97, step-98 (Nedelec, Raviart-Thomas) |
| Wave equation | step-23/24/25, step-48 |
| Fluid-structure interaction | step-46, step-60, step-70 |
| Topology optimization | step-79, step-93 |
| CAD boundaries | step-54 (OpenCASCADE), `GridIn`, `GridGenerator` |
| Parallel / matrix-free | step-37, step-40, step-50, step-75 |

## 5. Module-by-module coverage

Feasibility legend:

- **A** - deal.II already has a direct foundation; product work is integration.
- **B** - buildable with substantial deal.II engineering (models, couplings,
  solvers, validation).
- **C** - research or needs a specialised non-FEM engine.
- **D** - not a FEM backend; integrate an external tool or leave out.

| ANSYS area | Physics | deal.II basis | Feasibility | Main gap |
|---|---|---|---|---|
| Mechanical: linear static | Elasticity | step-8, step-17/18 | A | Material models, loads, verification |
| Mechanical: modal | Eigenmodes | step-36 | A | Prestressed modal, cyclic symmetry |
| Mechanical: buckling | Linear buckling | Eigenvalue on geometric stiffness | B | Geometric stiffness, imperfection |
| Mechanical: nonlinear | Hyperelasticity, plasticity | step-44, step-42 | B | Constitutive library, convergence |
| Mechanical: contact | Contact, friction | step-41/42, `AffineConstraints` | B | Robust contact search, friction |
| LS-DYNA / Autodyn | Explicit dynamics, impact | Explicit DG/FE time stepping | C | Contact, hourglass, material models, validation |
| Motion / RBD | Multibody dynamics | Not a deal.II domain | C | Use a multibody library |
| Sherlock | Reliability, fatigue | Post-processing + material data | C | Fatigue models, mission profiles |
| Thermal: conduction | Steady/transient heat | step-26, step-86 | A | Radiation, temperature-dependent materials |
| Thermal: convection | Conjugate heat transfer | step-31/32 | B | Turbulence, coupling |
| Icepak | Electronics cooling | CHT + radiation | B | Compact models, radiation, fans |
| Fluent / CFX: laminar | Incompressible NS | step-22, 35, 55, 57 | B | Robust preconditioners, turbulence |
| Fluent / CFX: turbulence | RANS/LES | No built-in models | B/C | Turbulence models, wall functions |
| Fluent: compressible | Euler / Navier-Stokes | step-33/67/69 | B | Shock capturing, real gas, turbulence |
| Multiphase | VOF, mixtures | step-21 (porous) | C | Interface tracking, surface tension |
| Rocky | DEM / particles | step-19/68 particles | C | Contact laws, coupling to CFD |
| Polyflow | Viscoelastic flow | Navier-Stokes + constitutive law | C | Viscoelastic models, stability |
| Forte / Chemkin | Combustion, chemistry | Transport + chemistry | C | Chemistry solvers, stiff ODEs |
| Maxwell / Q3D | Low-frequency EM | step-97/98, Nedelec | B | Eddy currents, circuit coupling |
| HFSS / SIwave | Time-harmonic EM | step-81 | B | Ports, S-parameters, PML, packaging |
| Motor-CAD | Electric machines | EM + thermal + mechanical | C | Multiphysics motor models |
| Acoustics | Helmholtz, vibroacoustics | step-7/29/62/64/89 | A/B | Radiation, poroelastic materials |
| Speos / Zemax | Ray optics | Not FEM | D | Ray tracing engine |
| Lumerical FDTD | FDTD photonics | Different discretisation | C | FDTD engine, dispersive materials |
| optiSLang | Optimization, UQ | step-79/93 + external optimiser | A/B | Optimiser integration, DOE, UQ |
| System Coupling | Co-simulation | step-70 style coupling | B | Co-simulation protocol |
| Twin Builder | System simulation | Not FEM | D | Use Modelica |
| Granta | Material database | Data service | D | Integrate a material database |
| Minerva / Cloud / AI | SPDM, cloud, AI | Not physics | D | Application infrastructure |
| Scade / medini | Embedded, safety | Not physics | D | Different engineering domains |

## 6. Workbench architecture

```
Slint UI (desktop / web)
  |
  +-- Study manager
  |     +-- Module catalogue (structural, modal, thermal, CFD, EM, acoustics, ...)
  |     +-- Study: geometry, mesh, materials, BCs, solver settings, results
  |
  +-- CAD adapter      SolidCraft -> STEP AP242
  +-- Meshing adapter  Gmsh -> MSH 2.2 (+ physical groups)
  +-- Material store   property cards
  +-- Solver backends  deal.II + specialised engines (one process per backend)
  +-- Post-processing  VTK / ParaView
  +-- Job manager      local worker thread, MPI, or remote HTTP
```

Key interfaces:

- `ModuleCatalog`: product-level module metadata and workflow steps.
- `FemService`: UI-to-backend contract (`open_step`, `select_module`,
  `generate_mesh`, `run_solver`, `status`).
- `SolverBackend`: per-module implementation in the deal.II layer.
- `Study`: serialisable project state.

The web build runs the Slint UI in WebAssembly and talks to a remote solver;
deal.II is not embedded in the browser.

## 7. Roadmap

| Phase | Scope | Exit criterion |
|---|---|---|
| P0 | Workbench shell, CAD -> STEP -> MSH, metadata, module catalogue | One CAD part opens, meshes and displays its groups |
| P1 | Static structural, modal, thermal | Verified against analytical and benchmark cases |
| P2 | Acoustics, magnetostatics, time-harmonic Maxwell | Canonical EM/acoustic benchmarks |
| P3 | Stokes/Navier-Stokes, conjugate heat transfer | Lid-driven cavity, heated channel |
| P4 | Plasticity, contact, FSI, topology optimisation | Published benchmark reproductions |
| Research | Explicit impact, multiphase, DEM, combustion, ray optics, system simulation | Separate engine or integration decisions |

## 8. Verification and benchmarks

- Method of manufactured solutions for every PDE module.
- Analytical cases: cantilever, thick cylinder, plate with hole, cavity flow,
  waveguide modes, Helmholtz resonator.
- Cross-check with open codes (Code_Aster, CalculiX, FEniCS) and with ANSYS
  student results where licences allow.
- Regression suite: mesh fixtures, reference VTU fields, convergence tables.
- Performance: strong/weak MPI scaling on the HPC target.

## 9. Risks

- **Scope explosion**: dozens of ANSYS products; keep a verified subset and a
  clear "not covered" list.
- **deal.II simplex support** is still work in progress; keep the hexahedron
  path and test both.
- **Gmsh is GPL**: keep it an external tool if the application is proprietary.
- **Slint licensing**: royalty-free, GPLv3 or commercial; check the
  distribution model.
- **Web solver split**: the browser cannot run the deal.II solver; a server is
  required.
- **Validation**: reproducing industrial ANSYS results needs material data,
  solver defaults and benchmark discipline.

## 10. Backend alternatives

No single engine covers the ANSYS portfolio. The workbench should keep each
solver behind the `SolverBackend` contract and run it as a separate process, so
engines written in different languages with different licences can coexist.

### 10.1 Candidate engines

| Engine | Language | Licence (check current) | Strengths | Parallel model |
|---|---|---|---|---|
| deal.II | C++ | LGPL-2.1+ / Apache-2.0 | hp-FEM, multiphysics, matrix-free, CAD manifolds | MPI, threads, GPU via Kokkos |
| Kratos Multiphysics | C++ / Python | BSD | Structural, CFD, DEM, multiphysics, optimization | MPI, OpenMP |
| MOOSE | C++ | LGPL-2.1 | Multiphysics framework, solid mechanics, heat, Navier-Stokes, EM | MPI |
| Code_Aster | C++/Fortran/Python | GPL | Structural, thermal, contact, fatigue, acoustics | MPI |
| CalculiX | C/Fortran | GPL | Abaqus-like structural, thermal, contact | MPI (partial) |
| OpenFOAM | C++ | GPL-3.0 | CFD, turbulence, multiphase, combustion, CHT | MPI |
| SU2 | C++ | LGPL-2.1 | Compressible CFD, adjoint optimization | MPI, GPU |
| NGSolve | C++ / Python | LGPL-2.1 | High-order FEM, Maxwell, CFD | MPI, GPU |
| MFEM | C++ | BSD-3 | High-order FEM, EM, scalable solvers | MPI, GPU |
| Elmer | Fortran/C++ | GPL | Multiphysics: EM, thermal, structural, flow | MPI |
| GetDP | C++ | GPL | EM, thermal, coupled problems with Gmsh | MPI (partial) |
| preCICE | C++ | LGPL-2.1 | Co-simulation coupling between solvers | MPI |
| OpenRadioss | Fortran/C | Open source | Explicit impact / crash | MPI |
| Kratos DEM / YADE / LIGGGHTS | C++ | BSD / GPL / GPL | DEM and particle contact | MPI, OpenMP |
| Project Chrono | C++ | BSD-3 | Multibody dynamics | MPI (partial) |
| Cantera | C++ / Python | BSD-3 | Chemistry and thermodynamics | Shared memory |
| Meep / openEMS | C++ / Python | GPL | FDTD optics / EM | MPI, OpenMP |
| OpenModelica | Modelica | OSMC-PL | System simulation | Single process |
| Dakota / PETSc TAO / ROL | C++ | LGPL / BSD | Optimization, UQ | MPI |
| ParaView / Catalyst | C++ | BSD-3 | Post-processing and in-situ | MPI |
| Gmsh / SALOME / Cubit | C++ | GPL / LGPL / commercial | Meshing | Shared memory / MPI |

Licences must be re-checked before distribution. GPL engines should stay
separate processes.

### 10.2 Recommended engine per ANSYS family

| ANSYS family | Keep deal.II? | Recommended alternative | Reason |
|---|---|---|---|
| Mechanical static/modal/thermal | Yes | deal.II first | Strong core, already prototyped |
| Mechanical nonlinear/contact/plasticity | Later | Code_Aster, Kratos or MOOSE | Mature structural models |
| LS-DYNA / Autodyn | No | OpenRadioss or Kratos explicit | Explicit impact and contact |
| Motion / RBD | No | Project Chrono | Multibody dynamics |
| Sherlock | No | Custom fatigue + material data | Reliability workflow, not core FEM |
| Fluent / CFX | Limited | OpenFOAM (primary), SU2 (compressible) | Mature CFD, turbulence, multiphase |
| Rocky | No | Kratos DEM, YADE, LIGGGHTS | DEM and coupling |
| Polyflow | No | OpenFOAM viscoelastic or Kratos | Viscoelastic constitutive laws |
| Forte / Chemkin | No | OpenFOAM + Cantera | Combustion and chemistry |
| Icepak | Partial | OpenFOAM CHT or Elmer | Conjugate heat transfer |
| HFSS / SIwave | Partial | NGSolve or MFEM | High-frequency EM, ports |
| Maxwell / Q3D | Partial | Elmer, GetDP or NGSolve | Low-frequency EM |
| Motor-CAD | No | Elmer/NGSolve + preCICE + thermal | Coupled motor design |
| Acoustics | Yes | deal.II | Helmholtz, PML, elastic waves |
| Speos / Zemax | No | Embree / OptiX ray tracer | Not FEM |
| Lumerical FDTD | No | Meep or openEMS | FDTD |
| Twin Builder | No | OpenModelica | System simulation |
| System Coupling | Partial | preCICE | Co-simulation |
| optiSLang | Partial | Dakota, PETSc TAO, ROL | Optimization and UQ |
| Granta | No | Material database service | Data |

### 10.3 Recommended starting stack

For a first open-source ANSYS-like workbench:

- Geometry: SolidCraft + Gmsh (already in place).
- Core FEM: deal.II (structural, modal, thermal, acoustics).
- Multiphysics / DEM: Kratos Multiphysics.
- CFD: OpenFOAM, with SU2 for compressible and adjoint work.
- EM: NGSolve, with Elmer for EM-thermal.
- Advanced structural: Code_Aster as a validation and fallback backend.
- Coupling: preCICE.
- Optimization/UQ: Dakota + PETSc TAO.
- Post-processing: ParaView/Catalyst.

This is a polyglot stack. Containers per backend are mandatory.

### 10.4 Parallel implementation

Computational parallelism:

- Every backend runs as its own MPI job; the UI never blocks.
- Inside a backend, use MPI from the start, with a serial smoke mode for tests.
- Use PETSc/Trilinos/hypre for linear algebra where the engine allows it.
- GPU backends (MFEM, NGSolve, SU2, deal.II/Kokkos) are opt-in.

Development parallelism:

- One worktree per backend adapter, with disjoint files.
- Shared contracts: `SolverBackend`, `Study`, mesh metadata, result schema.
- One container per backend to pin dependencies.
- CI matrix: serial smoke plus 2/4-rank MPI for each adapter.
- Integration branch for adapters; `main` stays green.

Job orchestration:

```
Slint UI -> Study manager -> Job manager -> MPI launcher -> backend process
                                              |
                                              +-> result files (VTK/Exodus/HDF5)
                                              +-> progress/status
```

preCICE handles tightly coupled runs; file exchange handles loose coupling.
