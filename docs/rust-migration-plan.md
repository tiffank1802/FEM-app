# Migration to a Rust/egui studio

Status: draft, 2026-12-10. Companion to ADR 0008.

## 1. Confirmed base: SolidCraft

Source: <https://github.com/tangency-labs/solidcraft>, cloned at
`~/dev/fem-tools/solidcraft-src`, HEAD `fc7452ef` (shallow).

SolidCraft is a Rust workspace (`resolver = "3"`) with:

| Area | Path | What it provides |
|---|---|---|
| Desktop app | `apps/solidcraft` | eframe/egui shell, ribbon, panels, viewport host |
| Web app | `apps/solidcraft-web` | browser build |
| CLI / MCP | `apps/solidcraft-cli` | headless commands, MCP server |
| UI front end | `crates/ui-egui` | egui + egui-wgpu workspace, panels, tools |
| UI kit | `crates/ui-kit`, `ui-intent`, `ui-registry`, `ui-text`, `theme`, `look` | widgets, intents, theming |
| Panels | `crates/panel-layout` | dockable panel placement |
| Viewport | `crates/viewport-egui`, `viewport-gpu`, `viewport`, `gpu`, `render` | wgpu viewport and renderer |
| Kernel / model | `crates/kernel`, `kernel-api`, `kernel-solidcore`, `geom`, `sketch`, `doc`, `engine`, `engine-app` | CAD kernel, document, engine |
| Features | `crates/feature-*` | sheet metal, drawing, plastic, holes, frames, weld, CAM, ... |
| Kernel implementation | `solidcore/` | SolidCore kernel (separate, excluded from the workspace) |
| Vendored | `vendor/` | egui 0.37 and other third-party code |

Dependencies of note: `egui`/`eframe`/`egui-wgpu` 0.37 (egui is vendored),
`wgpu` 30, `resolver = "3"`. Licence MIT OR Apache-2.0.

## 2. Target architecture

```
fem-studio (Rust workspace)
  crates/
    fem-studio-core        Document, Project/Study, shared state, event bus
    fem-studio-viewport    3D camera, projection, picking, egui painter helpers
    fem-studio-sheet       2D drawing views, dimensions, technical export
    fem-studio-render      materials, lighting, shaded preview
    fem-studio-simulation  module catalogue, study editor, sidecar client, results
    fem-studio-app         eframe/egui shell: 3D | Sheet | Render | Simulation
  apps/
    fem-studio             desktop binary
    fem-studio-web         later, through the SolidCraft web path
```

The four workspaces are views over one `Document`:

```
             Arc<RwLock<Document>>
  3D ── Sheet ── Render ── Simulation
             EventBus (typed events)
```

- `Document`: project, studies, geometry, materials, selection, results.
- `EventBus`: `crossbeam-channel` (or `mpsc`) with typed events
  (`GeometryChanged`, `SelectionChanged`, `StudyChanged`, `ResultReceived`).
  Every workspace publishes and subscribes, so a change in 3D reaches Sheet,
  Render and Simulation without a manual refresh.
- Long work (a solve) runs on a worker thread and publishes `ResultReceived`.

## 3. Solver boundary

The numerical engine stays C++/deal.II behind the existing `fem_sidecar`
HTTP JSON API:

```
Rust UI  --HTTP/JSON-->  fem_sidecar (C++/deal.II, MPI)
         <--result----
```

Reason: the engine has 14+ verified solver families and 10 MPI test families.
Rewriting deal.II in Rust would discard that verified work. The UI, document
model, event bus and CAD front end are pure Rust; the compute engine is a
process boundary, which also keeps MPI and the GPL/optional external engines
out of the UI process.

## 4. Mapping of the existing assets

| Current asset | New home |
|---|---|
| Slint UI (`ui/`) | legacy; replaced by `fem-studio-app` |
| `Project` / `Study` model | `fem-studio-core` |
| `ModuleCatalog` | `fem-studio-core` + Simulation panel |
| `ResultSummary` | `fem-studio-simulation` |
| `CommandRegistry`, `StudyRunner`, `BackendRegistry` | `fem_sidecar` (C++) |
| Mesh import / `MeshMeta` | `fem_sidecar` (C++) |
| deal.II solvers | unchanged, behind the sidecar |
| 3D viewport | `fem-studio-viewport` (software first, SolidCraft wgpu later) |
| Sheet | new `fem-studio-sheet` (later: SolidCraft `feature-drawing`) |
| Render | new `fem-studio-render` (later: SolidCraft `render`) |
| SolidCraft plugin | stays as the CAD front end; can call the sidecar |

## 5. Phases

| Phase | Scope | Exit criterion |
|---|---|---|
| M0 (now) | Standalone egui skeleton: 4 workspaces, software 3D viewport, shared state, sidecar simulation | `cargo build` and `cargo test` pass; the app opens |
| M1 | Adopt SolidCraft `viewport-egui`, `ui-kit`, `panel-layout` | The 3D viewport uses SolidCraft's wgpu renderer |
| M2 | Adopt SolidCraft `kernel`/`geom`/`sketch`/`doc` for real modelling | A SolidCraft design opens and edits in the 3D workspace |
| M3 | Sheet from `feature-drawing`, Render from `render`, Simulation from the sidecar + result viewer | The four poles are connected to one document |
| M4 | Retire the Slint UI, package macOS/Windows/Linux, web build | Release candidate |

## 6. Risks and decisions

- **Size**: SolidCraft is 18 689 files. Start with a standalone egui app and
  adopt crates incrementally; do not fork the whole app on day one.
- **Toolchain**: SolidCraft pins its Rust toolchain and uses `pixi` for system
  dependencies. Our skeleton uses the installed stable toolchain first.
- **egui version**: pin 0.37 while copying SolidCraft patterns; the vendored
  egui is the reference.
- **Kernel**: never rewrite the CAD kernel. Reuse SolidCraft's.
- **Web**: the browser cannot embed deal.II; the web build uses the remote
  sidecar, as already designed.
- **Licensing**: keep SolidCraft's MIT/Apache attribution; Gmsh stays external.

## 7. What is built first

`rust/fem-studio/` in this repository:

- `fem-studio-core`: document, shared state, event bus, study JSON.
- `fem-studio-viewport`: orbit camera, projection, picking, painter helpers.
- `fem-studio-app`: eframe shell with the four workspaces and a parametric
  plate-with-hole viewport.

The Slint UI stays in the tree as legacy until M4.
