# FEM Studio (Rust desktop skeleton)

A runnable egui desktop skeleton for the four-workspace FEM Studio, in pure Rust.
It follows SolidCraft's architecture: an eframe/egui app on top of a small
workspace of focused crates, with one shared document as the source of truth.

```
3D  ·  Sheet  ·  Render  ·  Simulation
```

The 3D viewport, the drawing sheet, the render preview and the simulation editor
all read and write the same `Document`, so a geometry edit or a face selection
made in 3D is visible everywhere else immediately.

## Crate graph

```
rust/fem-studio                  Cargo workspace
├── fem-studio-core              document, geometry, studies, event bus (no UI deps)
│   ├── serde / serde_json       study JSON contract
│   └── crossbeam-channel       typed broadcast event bus
├── fem-studio-viewport          software viewport (maths + egui painting)
│   ├── fem-studio-core         geometry and Vec3
│   └── egui 0.37               Painter, Pos2, Rect, Color32
└── fem-studio-app               eframe binary `fem-studio`
    ├── fem-studio-core
    ├── fem-studio-viewport
    ├── eframe 0.37 (glow)       window and event loop
    ├── egui 0.37
    └── ureq 3                  POST to the solver sidecar
```

## Architecture

### `fem-studio-core` — the model

- `Document`: project name, the parametric `Model`, the `Geometry` rebuilt from
  it, the undo `History`, the studies, the active study, the selected face and
  feature and the last sidecar result.
- `SharedDocument = Arc<RwLock<Document>>`: the one handle the workspaces share.
- `EventBus`: a typed broadcast channel (`crossbeam-channel`) with
  `GeometryChanged`, `SelectionChanged`, `StudyChanged` and `ResultReceived`.
  Every subscriber gets every event; dropped subscribers are pruned on publish.
- `Model` / `Feature` / `Parameters`: the parametric feature tree. A feature has
  an id, a name, a kind (`SketchRectangle`, `SketchCircle`, `Extrude`, `Hole`,
  `BooleanCut`, `Transform`), its parameters and a suppressed flag.
  `Model::rebuild` evaluates the list into a `Geometry` and reports the first
  problem as a `ModelError` naming the feature.
- `History`: snapshot undo/redo of the model, with coalescing so one drag on one
  parameter is one undo step.
- `Geometry` / `FaceTag` / `Mesh`: the rebuilt display mesh, one tag per face
  (which feature and which role produced it), bounds, face lookup by feature and
  the signed volume invariant.
- `csg`: the BSP boolean kernel behind the rebuild, in `f64`, preserving face
  tags through every split.
- `Study`: `module`, `mesh_path`, `materials`, `boundary_conditions`,
  `solver_parameters`; serialises to the exact JSON the C++ sidecar accepts.
- `StudyResult`: the sidecar's answer (`backend`, `status`, optional
  `iterations`, `outputs`, optional `error`).
- `ModuleId`: the eight product modules, mirroring
  `include/fem/modules/module_catalog.h` (names, categories, statuses, steps).

### The feature tree

The 3D workspace is a direct modelling environment: the document holds a
`Model` (an ordered list of features) and the `Geometry` rebuilt from it.

| Feature | Effect on the rebuild |
|---|---|
| `SketchRectangle(width, height)` | sets the current 2D profile |
| `SketchCircle(radius)` | sets the current 2D profile |
| `Extrude(distance)` | turns the profile into a solid and pushes it |
| `Hole(diameter, x, y)` | subtracts a cylinder from the last solid |
| `BooleanCut` | subtracts the last solid from the one before it |
| `Transform(translate, rotate)` | moves and rotates the last solid |

Solids left at the end are unioned. Suppressed features are skipped. Invalid
parameters (for example a zero width) stop the rebuild with a `ModelError` that
names the feature; the document keeps the last good geometry and shows the
error until the parameter is fixed. The default model reproduces the plate with
a hole: rectangle sketch, extrude, hole.

Every edit goes through `Document::edit_model`, which snapshots the model in
the `History` (add, edit, delete, suppress, reorder) and rebuilds the geometry.
The boolean operations run in `f64` and the resulting polygons keep the
`FaceTag` that created them, so clicking a face in the viewport selects its
feature in the tree.

### `fem-studio-viewport` — the software renderer

- `OrbitCamera`: yaw/pitch/distance/target, perspective and orthographic
  projection, pan, zoom, dolly, fit and standard views. Z is up because the
  geometry lies in the XY plane.
- `pick`: nearest projected vertex, nearest face under the pointer (even-odd
  polygon test) and far-to-near face sorting for the painter's algorithm.
- `draw`: grid, axes, wireframe, vertices and shaded faces on an
  `egui::Painter`; no wgpu, shaders or GPU buffers.

### `fem-studio-app` — the four workspaces

| Workspace | What it does |
|---|---|
| 3D | Interactive viewport (drag orbit, shift-drag pan, scroll zoom, double-click fit), grid, axes, and the direct-modelling panel: toolbar (box, cylinder, extrude, hole, cut, transform, delete, undo, redo), feature tree with suppression and reordering, editable parameters of the selected feature, click-to-select a face (which selects its feature), study list and results. |
| Sheet | Front/top/side orthographic views generated from the same mesh, overall dimensions, hole diameter, selection marker from 3D and an export stub. |
| Render | Shaded preview using the same camera as 3D, with material colour, light azimuth/elevation and ambient controls. |
| Simulation | The eight-module selector, study editor (mesh path, materials, boundary conditions, solver parameters) and a Run button that POSTs the study JSON to the sidecar with ureq. |

The HTTP request runs on a worker thread and reports through an mpsc channel,
so the UI never blocks on the solver. While a run is in flight the workspace
shows a spinner; the answer, or the failure, is displayed when it arrives.

## Run

```sh
cd rust/fem-studio
cargo run                 # opens the FEM Studio window (binary: fem-studio)
cargo build
cargo test                # 72 unit tests
cargo clippy --all-targets
```

`cargo run -p fem-studio-app` and `cargo run --bin fem-studio` are equivalent.
The window needs a graphical session; the tests do not.

### Solver sidecar

The Simulation workspace posts to `http://127.0.0.1:8080/api/studies`, the same
contract as the C++ workbench:

```sh
# from the repository root, with a deal.II build of the sidecar
./build-dealii/apps/fem_sidecar --http 8080
```

Request body: `{"module": "...", "mesh_path": "...", "materials": {...},
"boundary_conditions": {...}, "solver_parameters": {...}}`.
Response: `{"backend": "...", "status": "done|failed", "iterations": n,
"outputs": [...], "error": "..."}`.

If nothing is listening, the workspace says **Sidecar unreachable**, shows the
URL, the command that starts it and the transport error, instead of hanging or
panicking.

## SolidCraft mapping

| FEM Studio | SolidCraft | Why |
|---|---|---|
| workspace of focused crates | `Cargo.toml` workspace (`crates/*`, `apps/*`) | one crate per concern, dependencies point one way |
| `fem-studio-core` | `solidcraft-engine` + `solidcraft-doc` + `solidcraft-math`/`solidcraft-geom` | document and session state, geometry values, shared by every front end |
| `fem-studio-viewport` | `solidcraft-viewport` + `solidcraft-viewport-egui` | camera/picking/scene maths in a UI-free crate, painted into egui separately |
| `fem-studio-app` | `apps/solidcraft` + `solidcraft-ui-egui` | the eframe entry point and the egui panels/workspaces |
| `EventBus` | the engine's change notifications to its views | views react to document changes instead of polling each other |
| shared `Document` | SolidCraft's design document behind the engine session | one source of truth for all views |
| four workspaces | SolidCraft's workbench views/modules | 3D modelling, drawing, rendering and simulation as separate work areas |
| parametric feature tree + BSP CSG | kernel-backed bodies | same role (displayable geometry built from a feature history), here generated by plain Rust maths instead of a B-rep kernel |

The skeleton deliberately does not use `egui_dock`: four fixed workspace tabs
are clearer than a dockable layout at this stage, and the panel placement can
be swapped for a dock later without touching the model or the viewport crates.

## Status

- Software rendering only (`egui::Painter`); no wgpu, no shaders.
- The feature tree covers sketches, extrudes, holes, boolean cuts and
  transforms; fillets, chamfers and lofts are not implemented.
- The Sheet export is a stub; the study JSON and the sidecar contract are real.
