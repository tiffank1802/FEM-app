# Project status

Date: 2026-12-10. This is a checkpoint, not a claim of ANSYS parity.

## Summary

An open-source, ANSYS-like FEM workbench built on deal.II, with SolidCraft as
the CAD front-end and Slint as the UI. The repository contains the CAD/mesh
pipeline, the solver backends, the workbench shell, the SolidCraft plugin and
the verification harness.

## Architecture

```
SolidCraft (CAD, plugin: FEM ribbon + Simulation panel)
   -> STEP AP242 + study.json
fem_sidecar (watch folder or HTTP)
   -> BackendRegistry -> StudyRunner -> solver backend
   -> result.json + VTU

Slint UI (desktop / web)  <->  Project / Study model  <->  CommandRegistry
deal.II (core) + external engines behind the backend contract
```

- CAD: SolidCraft, Gmsh.
- Core FEM: deal.II 9.7 in the `dealii/dealii` container.
- UI: Slint 1.19, desktop and WebAssembly.
- Parallelism: MPI, PETSc, hypre; 9 MPI solver families.
- Orchestration: `Project`, `Study`, `CommandRegistry`, `BackendRegistry`,
  `StudyRunner`, `fem_sidecar` (folder watch and HTTP).

## Physics delivered

| Area | Backend(s) |
|---|---|
| Structural | linear elasticity, finite-strain Neo-Hookean, J2 plasticity, contact (rigid plane, two bodies, MPI) |
| Thermal | steady conduction, surface radiation, conjugate heat transfer |
| Modal / acoustics | elasticity eigenmodes, Helmholtz cavity modes |
| Electromagnetics | 2D magnetostatics, 3D Nedelec magnetostatics, 2D TM Maxwell, MPI variants |
| Fluids | Taylor-Hood Stokes, FSI coupling |
| Multiphysics | CHT, FSI, two-phase porous flow, combustion |
| Other | soft-sphere DEM, SIMP topology optimization |

## Verification

- Native (no deal.II): **18/18** tests.
- deal.II container: **71/71** tests.
- Analytical / manufactured cases include: Lame cylinder, tension patch test,
  heat and elasticity MMS, Helmholtz eigenvalues, Maxwell cutoff, Poiseuille,
  Buckley-Leverett, Hertz-like contact, Neo-Hookean uniaxial tension, J2
  stress-strain, radiation view factors, combustion ignition vs RK4.
- MPI: 9 families checked on 1/2/4 ranks where applicable, with serial
  agreement.

## UI and CAD

- SolidCraft plugin `fem-modules`: `plugin check` clean, `plugin test` 34/34,
  host-drawn Simulation panel and workspace (its Solver tab starts and stops
  the native FEM sidecar), STEP export and study files.
- Workbench shell: project tree, module toolbox, schematic, contextual details,
  message log, result summary.
- Web: `fem_ui.js` + `fem_ui.wasm`; headless Chrome smoke test and screenshot.
- Combined Slint + deal.II: `fem_ui_local` builds in the `fem-ui-local` image.

## Known limitations

- Module status: only static structural is a `prototype`; the others stay
  `planned` until their full verification matrices pass.
- MPI backends are prototypes (direct solvers or AMG); no large-scale scaling
  study yet.
- Several physics are 2D prototypes (EM, CFD, FSI, CHT, contact); 3D where
  implemented and tested.
- The web solver is a remote stub: the browser-to-sidecar flow is wired but not
  fully exercised end to end.
- No ANSYS parity claim, no commercial solver code. Gmsh is GPL and used as an
  external process; Slint licensing must be checked for distribution.

## Reproduce

```sh
# native (no deal.II)
cmake -S . -B build -DFEM_WITH_DEALII=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure

# deal.II (Docker/Colima)
scripts/dealii-container.sh
```

## Roadmap

- `docs/ansys-coverage.md`: ANSYS portfolio mapping and backend alternatives.
- `docs/implementation-plan.md`: work packages and parallelization waves.
- `docs/ux-api-roadmap.md`: user features mapped to APIs.
- `docs/verification.md`: verification matrix and promotion rules.
