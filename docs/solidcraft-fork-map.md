# SolidCraft fork: technical map for the Simulation workspace

Repository: `~/dev/fem-tools/solidcraft-fork`, branch `fem-studio` (`$R` below).
Surveyed 2026-12-13 at commit `d1644209`. Line numbers are approximate.

## 1. Workspaces

A workspace is the ribbon tab set in `app.ui.tab` plus a few dispatch branches;
there is no registry.

| Workspace | `active()` | Tabs | Entry |
|---|---|---|---|
| Design | default | `TABS` `crates/ui-egui/src/workspace.rs:37` | - |
| Render | `render_workspace::active` `render_workspace.rs:821` | `RENDER_TABS` | `render_workspace::enter(app, bool)` :1206 |
| Drawing | `drawing_workspace::active` `drawing_workspace.rs:84` | `DRAWING_TABS` `workspace.rs:50` | `drawing_workspace::enter` :89 |
| Plugin | `plugin_workspaces::active_id` `plugin_workspaces.rs:76` | `"PLUGIN"` | `plugin_workspaces::enter` :181 / `leave` :258 |

- Central switch `workspace::enter(app, "design"|"render"|"drawing"|"plugin:…")`
  `workspace.rs:68`; plugin workspaces bypass the view system (return early at
  :69). `focus_workspace` :306 maps to `solidcraft_views::ViewKind`
  (`crates/views/src/view_set.rs:24`); `enter_legacy` :86; `apply_focused_view`
  :140; `visible_tabs(app)` :1546; `home_tab` :1574; `sync_context(app)` :1593
  (a new workspace must return early here).
- Ribbon data: `SECTIONS` `workspace.rs:701` (`Section { tab, panel, promoted,
  ids }` :681); `TAB_ACCENTS` :384 (every tab needs a `tab_style(name,
  AccentRamp, icon_accent)`; `AccentRamp` in `crates/theme/src/lib.rs:524`);
  `tab_label` :57; `RIBBON_LABELS` :1175; `destination` :1343; `PLACEMENTS` :1309.
- Rendering: `toolbar::toolbar` `toolbar.rs:1640` -> `ribbon_contents` :2174
  (workspace switcher :2208-2245 name/icon per workspace; plugin ribbon :2248;
  render stage bar :2251).
- Switcher menu: `context_menu.rs` `Target::Workspace` :838-868, dispatch
  :3088-3095, `workspace_style` :4050-4062; `control::current_workspace`
  `control.rs:1632`.
- Command start hooks: `SolveApp::start_at` `lib.rs:3269` calls
  `drawing_workspace::start` :3402 and `render_workspace::start_interactive`
  :3591.

### Dock panels (`panel_runtime` over `crates/panel-layout`)

- Model: `crates/panel-layout/src/model.rs` (`WorkspaceId` :104, `Zone` :116,
  `PanelSpec` :222, `PanelRegistry::register` :277, `Layout` :692); forms in
  `form.rs`. Engine contracts `crates/engine/src/schema/panels.rs`
  (`WorkspaceSource` :316), commands `cmd/panels.rs`.
- App binding `crates/ui-egui/src/panel_runtime/production.rs`: `WORKSPACES`
  :15 (panel-layout presets), `enum Product` :24 (every first-party dock
  panel) with `visible` :79, `id` :117, `kind` :134, `title_key` :151, `icon`
  :167, `available(app)` :181 (the workspace gate), `default_zone` :205,
  `header_actions` :227, `presentation` :275; `registry()` :1368;
  `default_layout` :1456; content dispatch `ProductionFrame::render` :1901
  (match at :1966-1985).
- Frame flow: `SolveApp::ui` -> `universal_workspace_ui` `lib.rs:6344` ->
  `panel_runtime/app.rs show_production_host` :1888 -> `show_workspace` :6418
  (central area: `render_workspace::show` :6439, else `viewport::show` :6441).
- Docs: `docs/panel-foundation.md`, `docs/drawing-workspace-ui.md`.

### Minimal touch points for a Simulation workspace

1. `workspace.rs`: `SIMULATION_TABS`, `Section`s in `SECTIONS`, `TAB_ACCENTS`
   rows, `tab_label` arms, `enter()` arm `"simulation"` before the
   `workspace_follows_view` branch, `visible_tabs`, `sync_context` early
   return, `apply_focused_view`.
2. New `crates/ui-egui/src/simulation_workspace.rs` (+ submodules via
   `#[path]` like `render_workspace.rs:30-99`): `State`, `active`, `enter`
   (camera save/restore like `render_workspace::enter` :1206-1299), `start`,
   `show`, `tick`, `reset_document`. Register `pub mod` in `lib.rs` (sorted),
   `SolveApp` field (near :1022) and init (:1734).
3. `lib.rs`: `show_workspace` :6418, `start_at` :3402, `logic` :5692 tick.
4. `toolbar.rs:2208-2227`: switcher name/icon (original SVG + ATTRIBUTION row).
5. `context_menu.rs` :844, :3088, :4058; `control.rs:1632`.
6. `panel_runtime/production.rs`: `Product::SimulationOutline` /
   `SimulationDetails` (`available()` = simulation active), `render` arms.
7. `browser.rs:2046 rows_scrolling` if the Browser panel hosts the outline.
8. Locale `assets/locales/pending/simulation-workspace.json`; test
   `every_toolbar_tab_and_panel_is_in_the_english_catalog` `i18n.rs:1477`.
9. `command_help.rs:15 DOCUMENTED` for every ribbon command id.
10. Engine commands: `crates/engine/src/cmd/mod.rs:845 gather_command_specs`
    (FEM at :879, `#[cfg(not(target_arch = "wasm32"))]`), `FAMILY_KEYS` :803,
    or a sibling crate installed via `crates/engine-app/src/lib.rs:15`.

## 2. Browser (outline tree)

- Model `browser_model.rs` (`Model` :33, `Model::new(&Session)` :89), cached in
  `app.tree` (`TreeState` `browser.rs:372`), `prepare_model` :1962.
- Rows: `ui_kit::browser` (`crates/ui-kit/src/browser.rs`), `ui_kit::tree::Row`
  `crates/ui-kit/src/tree.rs:55`; `browser::node_row(rows, Spec, Row) -> Hit`
  :1251 (`Hit`: clicked, double, secondary, fold, eye, actions);
  `browser::present` :1315.
- A workspace supplies its own tree in `rows_scrolling` :2046 (Drawing:
  `drawing_workspace/browser.rs:28`; Render: `render_ui/scene.rs:176,401,298`,
  pattern `section()` :68 with `browser::is_open` :1495 / `toggle` :1528).
- Selection: `click_select` :1361 -> `select.set`; `Sel` enum
  `crates/engine/src/lib.rs:327` (`Body{name}`, `Face{body,index,point}`, …);
  `app.session.selection`.
- Context menu: `context_menu::open_for(app, at, Target)` :3668; `Target` :33;
  `items` :725 (`cmd` :234, `act` :273); browser actions
  `context_menu_browser.rs:10`.

## 3. Property / details editing (`crates/ui-kit`, `docs/ui-kit.md`)

1. Data-driven forms `crates/panel-layout/src/form.rs`: `Field` :12, `Element`
   :33 (Expression with `Quantity`, Choice, Toggle, Numeric, Section, …),
   `Numeric` :240, `Content` :518, `Control` :635 (Plot, Results, …);
   rendered by `tool_form::render(ui, fields)` `tool_form.rs:33`.
2. Details grid `crates/ui-kit/src/details.rs`: `Details { caption, settings:
   Vec<DetailSetting>, key, findings, readout, actions }` :108;
   `DetailSetting { id, label, value: DetailValue, enabled, stacked }` :79;
   `DetailValue` :49 (Number{value,min,max,suffix}, Length, Angle, Slider,
   Axis, Check, Choice{selected,options}); `details(ui, id, &Details,
   max_height, focus) -> Vec<DetailEvent>` :262 (`Change(id, value) |
   Target(id) | Action(id)` :120). Used by `viewport_details.rs`. This is the
   ANSYS "Details" pane equivalent.
3. Primitives: `ui_kit::row`, `expr_row`, `choice_row`, `number_field`,
   `length_field`, `slider`, `dropdown_menu`, `segmented`, `settings_form`,
   `table_custom`. Sliders only via `ui_kit::slider`; no raw egui windows.
- Dialogs `dialogs.rs` (`Dialog` :921, `Kind` :250 via `dialog_descriptors!`),
  `SelInput` `selection.rs:140` (`Accept` FACES|EDGES|BODIES, `items: Vec<Sel>`)
  is the geometry pick slot.

## 4. Viewport

Crates `crates/viewport` (camera, CPU scene), `crates/viewport-gpu` (wgpu,
`GpuScene`, `Frame`), `crates/viewport-egui`; app glue `ui-egui/src/viewport.rs`
and `gpu.rs`.

### Mesh overlay with scalar contours

- `GpuScene` `crates/viewport-gpu/src/view.rs:914`; push API `tri` :1435,
  `tri_value(p, n, c, value: f32)` :1443, `open_tri_value` :1447, `trans_tri`
  :1474, `line(a, b, c, width, on_top)` :1550, `hidden_line` :1479;
  `Palette::intern(rgba) -> PaletteIndex` :298.
- Scalar contours: push vertices with `tri_value` and set `Frame.analysis =
  analysis_uniform(Some(AnalysisMode::Values{low, high}), None)` :1858 (mode 6
  in `shaders/viewport.wgsl`); ramp via `gpu::analysis_colors` `gpu.rs:527`.
  Precedent: thickness analysis (`ThicknessMap` `engine/src/lib.rs:1899`,
  `build_scene` `engine/src/view.rs:1494`, legend
  `viewport::analysis_legend_data` `viewport.rs:8055`, `thickness_job.rs`).
- Injection point: `viewport::show_view` :11130; `Frame` assembled
  :11486-11544 (model slot, `sketch_slot`, `hl_slot`, `pv_slot` preview
  `preview.rs`, `analysis`, `clip`). Options: replace the model slot content
  when Simulation is active, push into the preview slot, or add a slot to
  `ViewScenes` :93 + `Frame` `view.rs:1644`.
- Display meshes: `ModelBody::mesh() -> Arc<Mesh>` `crates/doc/src/eval.rs:681`;
  `Mesh { positions, normals, triangles, tri_face, edges }`
  `solidcore/crates/cad-mesh/src/lib.rs:44`.

### Picking

- `viewport::projection(app, rect)` :1031; `pick` :6364; `pick_cached` :6248;
  `pick_hover` :6253 (Render uses it at `render_workspace.rs:3833`); `Hit` :665
  (`Face{body,index,point}`, `Edge`, `Vertex`, …); `hit_sel` :8141;
  `dialog_pick` :8487; `hover_highlight` :14285. Camera input only through
  `navigation::handle(app, ui, rect, &response, NavCaps)`.
- Stable identity: persistent face **names** (`crates/doc/src/naming.rs`:
  `face_names` :466, `face_name_at_body(body, point)` :1614,
  `named_face_point(st, body, name)` :1755, `point_on_face` :1770); commands
  take `FaceRef` (`schema/types.rs:1448`, point or name), resolved by
  `cmd::face::face_ref` `cmd/face.rs:128`. `model.faces` (`cmd/inspect.rs:153`)
  lists `ModelFace { index, name, exact, area, centroid, plane_normal, point,
  surface_type, … }` (`schema/inspect.rs:423`). Store scopes as
  `{body, face_name, point}` (cf. `named_selection.rs`).

### Legend / 2D overlay

- `viewport_details::legacy_legends(app, ui, viewport)` :448 draws `Details`
  key cards; add a Simulation case to `analysis_legend_data` :8055 or push a
  `("fem:legend", Details)`. Other overlays: `viewport::overlays` :14669.
  Publish rects for tests with `scenario::publish_rect/publish_target`.

## 5. Commands and engine

- `CommandSpec` `crates/engine/src/cmd/mod.rs:500` (`.at(tab,panel)`, `.icon`,
  `.contract`, `.output`, `.read_only`, `.noundo`); handlers wrapped by
  `crate::checked!("id", fn)` (`schema/mod.rs:266`) with `TypedContract<P>`
  (serde + schemars) and `output_schema_for::<R>`. Per-module
  `pub static COMMANDS: &[CommandSpec]`, listed in `gather_command_specs` :845.
  Command groups for gating: `plugin::COMMAND_GROUPS` `plugin.rs:396` (`"fem"`
  exists).
- Existing FEM: `cmd/fem.rs` (`fem.sidecar_start|stop|status`, pid file in
  `state_dir()`, `FEM_SIDECAR_PORT`), schema `schema/fem.rs`, tests
  `schema/fem_tests.rs`, locale `assets/locales/pending/fem-sidecar.json`.
- Execution & undo: `Session::execute` `engine/src/lib.rs:4965`; a `Snapshot`
  of the document is taken before every undoable command, so any new
  `Document` field is undoable for free.
- UI -> command: `SolveApp::run(id, params)` `ui-egui/src/lib.rs:2252`,
  `start` :3115 / `start_at` :3269, `run_heavy`, `app.session.execute`.
- Background work (window thread never blocks, `.agents/skills/solidcraft-performance`):
  job with progress `ThicknessJob` (`cmd/surface_analysis.rs:753`,
  `thickness_job::tick` :29 from `SolveApp::logic` :5736,
  `ctx.request_repaint_after`); threads via `crate::worker::spawn`
  `worker.rs:6` + `mpsc` polled in a tick (`plugin_workspaces::poll_hook` :314);
  long jobs with status/cancel/result: `engine/src/render_jobs.rs` (`status`
  :396, `Session::render_job_handle` :745) + `render_workspace::tick` :1069 /
  `job_controls` :2040 - the analogue for a solve job. Progress rows / cancel:
  `operations.rs` (`Row` :58, `Cancel` :92, `current(app)` :209).
- Docs: `docs/book/src/dev/commands.md`, `schemas.md`;
  `schema/unconverted.txt` only shrinks.

## 6. Document storage

- `Document` `crates/doc/src/document.rs:6737`: typed per-design fields with
  `#[serde(default, skip_serializing_if = …)]` (`saved_sections` :6912,
  `named_selections` :7098, `render: Arc<RenderSettings>` :6751, `materials:
  BTreeMap<String,String>` body->material :6855, `user_materials` :6877 with
  `physical_card: Option<ValidatedCard>` (`physical_material.rs:12,115`:
  `Elasticity::Isotropic{young_modulus_pa, poisson_ratio}`); commands
  `material.*` `cmd/materials.rs`).
- Plugin storage `plugin_data` :6955 is opaque and not undoable. Blobs:
  `crates/doc/src/blob.rs`, `markup_images` :6966.
- Recommendation: `pub simulation: Option<Arc<SimulationModel>>` on `Document`
  (+ `Default` near :7343) with result arrays kept out of the document; one
  note file `crates/doc/src/format/pending/<slug>.rs` (rules
  `.agents/skills/solidcraft-file-formats/SKILL.md`, checked by
  `scripts/test-format-pending.sh`). Commands mutate `session.doc_mut()`
  (`engine/src/lib.rs:2985`) and are undoable by default.

## 7. Geometry access and STEP export

- `app.session.model.state() -> Arc<ModelState>` (`engine/src/lib.rs:551`),
  `session.world_state()` :3279; `ModelBody { name, body, feature, … }`
  `doc/src/eval.rs:80`.
- `solidcraft_kernel::Body` (`crates/kernel-solidcore/src/body.rs`):
  `faces(tol) -> Vec<FaceInfo{index, area, centroid, plane_normal}>` :4011,
  `face_area` :4182, `face_centroid` :4159, `face_normal_at` :4230,
  `face_at_point` :2362, `exact_bounds` :3177, `volume_at` :3211,
  `mesh(&MeshTolerance)` :3287, `export_mesh(&MeshSpec)` :3448.
- STEP export: `session.execute("file.export_step", json!({"path", "bodies"?,
  "face_names"?: {body: {persistent_face_name: export_name}}, "stamp"?}))`
  (`cmd/file.rs:250`, handler :5058). `3mf-tagged` export keeps the B-rep face
  index per triangle (`docs/formats/3mf-face-tags.md`).

## 8. Localisation

- New strings only in `assets/locales/pending/<slug>.json`
  (`{"en": {...}, "de": {...}}`); ids `cmd.<id>`, `help.<id>` for ribbon
  commands (+ `command_help.rs DOCUMENTED`), tab/panel labels, `ui.*`. Lint:
  `cargo xtask lists --fix`, `cargo xtask i18n`. API `tr!("id")`,
  `tr!(app, "id")` (`crates/ui-text`).

## 9. Build and test

- Toolchain `rust-toolchain.toml`; `rustfmt.toml` (max_width 150);
  `clippy.toml`; `deny.toml`.
- Build: `cargo build --release -p solidcraft`; wasm must keep building
  (`cargo xtask wasm`; gate process code with `#[cfg(not(target_arch =
  "wasm32"))]`).
- Tests: `cargo xtask test` (`-- <filter>`), `cargo xtask fast` before commit,
  `cargo xtask ci` before pushing; package-targeted `cargo test --profile ci -p
  <crate> <name>`.
- UI tests: no egui_kittest/snapshots; headless `scenario::Harness`
  (`ui-egui/src/scenario.rs:165`) and JSON scenarios
  `crates/ui-egui/tests/scenarios/*.json`; unit tests in `*_tests.rs` next to
  the code; regressions in existing area files.
- Hard rules (`AGENTS.md`): no unwrap/expect/panic/unsafe outside tests;
  everything is a command; one outer `ui_kit::Container`; colours from theme
  tokens; cameras via `navigation::handle`; original icons with ATTRIBUTION
  rows; sorted `mod` lines and catalogs; no GPL code (Gmsh is only ever run as
  an external process); commits in English; pushes are human-only.
