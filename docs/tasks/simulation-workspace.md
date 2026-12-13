# Work brief: ANSYS-like Simulation workspace in SolidCraft

Status: draft, 2026-12-13. Supersedes the plugin-only Simulation panel.

## Why

The plugin-based Simulation panel cannot do the job:

- meshing is impossible from the interface: the plugin only exports STEP, and
  the sidecar refuses a study whose mesh does not exist
  (`apps/fem_sidecar/main.cc`: "STEP meshing is not part of this sidecar");
- the parameter form repeats itself: every module entry and the Study tab carry
  the same free-text fields (material, boundary conditions, solver parameters)
  instead of one model edited in one place;
- a Wasm plugin has no viewport overlay, no face picking, no process.

ADR 0008 already moved the UI target to SolidCraft (Rust + egui). This brief
turns the FEM plugin into a **first-party Simulation workspace** of the
SolidCraft fork at `~/dev/fem-tools/solidcraft-fork` (branch `fem-studio`),
modelled on ANSYS Mechanical.

## Target UX (ANSYS Mechanical arrangement)

```
+-------------------------------------------------------------------------------+
| Ribbon: Home | Model | Mesh | Environment | Solution | Results                 |
+-------------------+-------------------------------------------+---------------+
| OUTLINE           | GRAPHICS (SolidCraft viewport)            | DETAILS       |
|  Project          |   bodies, mesh overlay, contours, legend  |  of selected  |
|   Model           |                                           |  outline item |
|    Geometry       |                                           |  (property    |
|     Body 1        |                                           |   grid, units,|
|    Materials      |                                           |   dropdowns,  |
|    Named selections                                           |   scoping)    |
|    Mesh           |                                           |               |
|     Face sizing 1 |                                           |               |
|   Static Structural                                           |               |
|    Analysis settings                                          |               |
|    Fixed support 1|                                           |               |
|    Pressure 1     |                                           |               |
|    Solution       |                                           |               |
|     Total deformation                                         |               |
|     Equivalent stress                                         |               |
+-------------------+-------------------------------------------+---------------+
| MESSAGES / PROGRESS (mesh and solve jobs, warnings, errors)                    |
+-------------------------------------------------------------------------------+
```

Rules that fix today's complaints:

1. **One model, one Details pane.** Every outline item has a Details view;
   nothing is edited anywhere else. Adding a second load or a second analysis
   adds an outline item, not a new form.
2. **Mesh is a first-class step.** `Mesh` has global settings (element size,
   order, method) and local controls (body/face sizing). "Generate mesh" runs
   Gmsh from the app and shows the mesh in the viewport with statistics.
3. **Scoping by picking.** Loads, supports and local mesh controls are scoped
   to faces/bodies picked in the viewport or to named selections.
4. **Solve and post-process in place.** "Solve" compiles the model to a
   `study.json`, submits it to the sidecar, follows the job and shows contour
   results in the viewport.

## Architecture

```
SolidCraft fork (Rust / egui)
  crates/sim-model          pure data model + outline/details projections + compilers
  crates/engine cmd/fem.rs  fem.* commands: model edit (undoable), mesh, solve, results
  crates/ui-egui sim_*      Simulation workspace: ribbon, outline, details, overlays
        |                         |
        | gmsh (local binary)     | HTTP (sidecar: POST /api/studies, GET /api/studies/<id>)
        v                         v
  <study>.msh + .mesh.json     fem_sidecar (deal.II) -> result.json + VTU
```

- **Meshing is owned by the app** (`fem.mesh_generate`): the engine exports
  STEP, writes a Gmsh `.geo` that imports it, matches SolidCraft faces/bodies
  to Gmsh entities by centroid + area (tolerance), declares `Physical
  Surface("<name>")` / `Physical Volume("<name>")` for every named selection,
  scoped load and material assignment, and runs `gmsh -3 -format msh22`.
  The MSH 2.2 file is parsed back for display and statistics; its metadata
  (`.mesh.json`, `fem::MeshMeta` schema) names the physical ids.
- **Solving stays in the sidecar** (HTTP mode). The study document is the
  unchanged `fem::Study` schema; boundary condition names are the physical
  group names, so the existing solvers resolve them.
- **Results** come back as the result document plus VTU files; the app reads
  the VTU (`vtkio`) into nodal fields for contour display.

## Work packages

| WP | Name | Where | Depends on |
|---|---|---|---|
| A | `sim-model` crate: model, outline/details projections, study + geo compilers | fork | - |
| B | `fem.mesh_generate`: geo generation, gmsh run, MSH 2.2 parser, stats, job | fork engine | - (own input types; A adapts) |
| C | `fem.solve` / `fem.job_status` / `fem.result_load`: sidecar client, VTU reader | fork engine | - |
| D | Simulation workspace UI: ribbon, outline, details, viewport overlays, messages | fork ui-egui | A, B, C |
| E | Sidecar: accept absolute/granted mesh paths in HTTP mode, write result fields | FEM app | - |

Wave 1 runs A, B, C, E in parallel in separate worktrees; wave 2 runs D.

## Acceptance (vertical slice)

Static structural on `fixtures/cad/plate.step`:

1. Open the design, switch to Simulation, add Static Structural.
2. Assign Structural steel to the body in Details.
3. Mesh: element size 5 mm, Generate mesh; the mesh appears in the viewport
   with node/element counts.
4. Pick one end face, Fixed support; pick the other, Pressure 10 MPa.
5. Solve; status goes queued -> running -> done in Messages.
6. Total deformation and equivalent stress contours with a legend.
7. Save, reopen: the whole simulation model is restored from the design.

Then thermal (steady conduction) and modal reuse the same tree with their own
loads and results.
