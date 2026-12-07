# ADR 0006: Modular workbench and ANSYS coverage

- Status: Accepted
- Date: 2026-12-07

## Context

The target application should feel like the ANSYS workbench: one environment
for CAD, meshing, materials, boundary conditions, solving and results, with
many physics modules. The numerical backend is deal.II. CAD starts from
SolidCraft, which exports STEP AP242.

ANSYS is a portfolio of dozens of products covering FEM, FDTD, ray optics,
multibody dynamics, DEM, system simulation, PDM and embedded software. Full
parity is not a realistic engineering goal for this project.

## Decision

1. Treat ANSYS as a **reference portfolio**, not a parity target. The coverage
   study is `docs/ansys-coverage.md`.
2. Build a **modular workbench**:
   - a `ModuleCatalog` describes product-level modules and workflow steps;
   - a `Study` holds the serialisable project state;
   - a `SolverBackend` interface is implemented per module in the deal.II
     layer;
   - CAD, meshing, materials and post-processing are shared services.
3. Start with the modules that deal.II covers directly: static structural,
   modal, thermal, acoustics, electromagnetics, multiphysics and optimization.
4. Keep CFD and nonlinear mechanics as later phases; keep explicit impact,
   multiphase, DEM, combustion, ray optics and system simulation as research or
   external-engine decisions.
5. CAD is a front-end: SolidCraft -> STEP AP242 -> Gmsh -> MSH 2.2.
6. The web build runs the Slint UI in WebAssembly and uses a remote solver
   service; the deal.II solver is not embedded in the browser.
7. A module is labelled `prototype` only when it has a working end-to-end
   path, and `planned` otherwise. Marketing-style "available" labels are not
   used before verification.

## Consequences

- The product scope is explicit and can be reviewed module by module.
- The UI, CAD and mesh infrastructure are shared, so new modules do not
  duplicate them.
- Each module needs its own verification suite before it can leave
  `planned`.
- Some ANSYS features will never be reproduced with deal.II; the coverage
  document says which ones and why.
