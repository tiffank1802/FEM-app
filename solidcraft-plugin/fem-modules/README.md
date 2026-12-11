# FEM modules for SolidCraft

A SolidCraft command plugin that turns the open design into a FEM study. Each
entry is one simulation module; running it exports the design as STEP and writes
a study document into a folder the user has granted. A report entry reads the
saved study and the sidecar's result document and writes a Markdown study
report beside them. The solve happens in
the native FEM sidecar, never in the plugin (see
[../../docs/solidcraft-integration.md](../../docs/solidcraft-integration.md)).

It also declares a host-drawn **Simulation** panel (`ui@0.1`) and a **Simulation**
workspace that sits beside SolidCraft's Design, Render and Sheet workspaces.
The workspace places six plugin panels - Modules and Materials (left), Study,
Solver and Results (right) and Messages (bottom) - keeps the host's Browser and
History, and adds its own ribbon. The plugin ships no UI code; it only
describes the UI as data, and enter/exit hooks fill the panels through
`ui.set-data`.

The Materials panel is backed by an embedded material library: ten
engineering materials compiled into the plugin, searchable by name or
category, whose properties fill the Study form with one click
([Material library](#material-library)).

With `storage@0.1` the workspace also remembers itself: the selected module, the
study fields and the last queued study are saved in the design's own plugin data
and restored when the design is reopened ([Workspace state in the
design](#workspace-state-in-the-design)).

## What an entry does

1. Calls the app command `file.export_step` with
   `grant:fem-studies/<study>.step`.
2. Writes `<study>.study.json` through `files.write-file`, in the schema of the
   workbench's `fem::Study` (`include/fem/study/study.h`):

   ```json
   {
     "module": "static_structural",
     "mesh_path": "static-structural.msh",
     "materials": {"steel": "E=210 GPa; nu=0.3; rho=7850 kg/m3"},
     "boundary_conditions": {"fixed": "all"},
     "solver_parameters": {"backend": "dealii-elasticity", "linear_solver": "direct", "tolerance": "1e-8"}
   }
   ```

   The `backend` solver parameter selects a solver backend by id (for
   example `dealii-elasticity`, `dealii-parallel-elasticity`,
   `dealii-thermal`); without it the sidecar runs the default backend of the
   module. See the backend table in
   [../../docs/solidcraft-integration.md](../../docs/solidcraft-integration.md#solver-backends).

3. Returns the file names and `status: "queued-for-fem-sidecar"`.
4. Saves the workspace state (module, study fields, last result) in the design's
   plugin storage, as `storage@0.1` allows. The reply's `state` says what
   happened: `written` (a new document), `patched` (an existing one updated) or
   `kept-newer` (the design holds data from a newer plugin version, left
   unchanged). A storage failure never fails the study: the file is already
   written, and the Messages panel says what was not saved.

The entries are `static-structural`, `modal`, `thermal`, `cfd`,
`electromagnetics`, `acoustics`, `multiphysics` and `optimization`, plus
`create-study`, the panel's single action: it takes a `module` (an entry id or
the workbench name, such as `Thermal` or `Fluid dynamics`) and runs that
module's entry with the same inputs. Inputs, all optional, are the study name,
material and its properties, boundary conditions and solver parameters
(`name=value; name=value` text), and a mesh path. An empty field means "use the
default", so a cleared dialog field never fails. The plugin's defaults apply
when a field is absent, so a programmatic call may pass `{}`.

`create-report` writes `<study>.report.md` beside the study: the study setup
from the workspace state, the sidecar's result summary and a short
interpretation ([The study report](#the-study-report)). It takes an optional
`study_name` (default: the saved study) and an optional `result_path` (default
`<study>.result.json`). The Study and Results panels and the workspace's
Results ribbon group run it.

Two entries serve the material library:

- `materials` filters the embedded library into the Materials panel. It takes
  an optional `search` (the panel's Search field runs it on change); an empty
  search lists every material. The search text is kept in the workspace state,
  so a row click later maps its index back to the list the user saw.
- `use-material` fills the Study form's `material` and `material_properties`
  from the library and saves them in the workspace state. It takes an optional
  `material` (library name, or a Materials row click) and an optional `module`
  (the study module whose property card is written, default: the selected one).

Three entries run the FEM sidecar process through SolidCraft's native commands
(the Solver tab; SolidCraft must be the FEM build, which registers them):

- `sidecar-start` runs `fem.sidecar_start`: it takes an optional `command`
  (shell command line) or `script` (executable path), an optional `cwd` and an
  optional `port`, starts the process and keeps its handle. A second start
  while one runs answers `already-running`. Its reply fills the Solver panel.
- `sidecar-stop` runs `fem.sidecar_stop`: it asks the process to exit (SIGTERM,
  then SIGKILL after 3 s), whether this SolidCraft started it or a pid file
  from an earlier one names it.
- `sidecar-status` runs `fem.sidecar_status`: it reports `running`, `exited`
  or `stopped` with the pid, command, working directory, port and log file.

The plugin's sandbox still links no process API: it asks the host command,
which the user's install approved under the `fem` command group.

Three read-only entries serve the workspace:

- `workspace-enter` fills the workspace panels (module list, study form,
  solver view, results view, messages) from the state saved in the design,
  when there is one. The Results panel points at the last queued study's
  result file when the state names one. The host runs it on entering the
  workspace with `{"workspace": "simulation"}`; a ribbon or panel button may
  run it too. It is a read entry: it reads the plugin's data with
  `storage.get` and never writes it.
- `workspace-exit` notes the exit and resets the results progress. The host
  runs it on leaving.
- `refresh-results` reads `<study>.result.json` from the granted folder and
  fills the Results panel: backend, status, iterations, output files and error.
  It takes an optional `study_name` (default `static-structural`) and an
  optional `result_path` that overrides the file name. Read access to
  `fem-studies` is enough: the entry never writes.

The hooks are read entries, as the host requires: they may update only this
plugin's own panels, never the design, the files or the camera.

### Ribbon

The entries are grouped on the Model tab by the workbench's own categories,
taken from `fem::module_catalog`: **Structures** (`static-structural`, `modal`),
**Thermal**, **Fluids** (`cfd`), **Electromagnetics**, **Acoustics**,
**Multiphysics** and **Optimization**. `create-study` is not in a group: it
keeps its own button.

The Simulation workspace has its own ribbon, four tabs:

| Tab | Groups |
|---|---|
| Simulation | Structures, Thermal, Fluids |
| More physics | Electromagnetics, Acoustics, Multiphysics, Optimization |
| Study | Study (`create-study`), Results (`refresh-results`, `create-report`), Workspace (`workspace-enter`, `workspace-exit`) |
| Materials | Library (`materials`, `use-material`) |
| Solver | Process (`sidecar-start`, `sidecar-stop`, `sidecar-status`) |

A ribbon name refers to a declared command entry, never to a new command.

### Terminology

The panel and the command titles use the workbench's words
(`include/fem/modules/module_catalog.h`): the module names (Static structural,
Modal, Thermal, Fluid dynamics, Electromagnetics, Acoustics, Multiphysics,
Optimization), the seven category names, and the statuses `prototype` and
`planned` exactly as `fem::to_string(ModuleStatus)` prints them. Only static
structural is a prototype today; the others are planned.

## Simulation panel

The manifest declares the panels and the workspace in `runtime.ui` and the
component exports `ui-provider.describe`, which returns the same declarations
in the canonical ABI. The host compares the two on every run: a panel or
workspace the manifest does not list, or one that differs from it, is refused.

| | |
|---|---|
| Id, title | `fem-simulation`, "Simulation" |
| Zone | right dock |
| UI version | 1 (the classic widget set; no `controls` tree) |
| Content | heading and purpose line; tabs for the seven categories, Study and Results; a status line |

Each category tab holds a one-line description, one button per module and a
status badge (`Static structural: prototype - Modal: planned`). The **Study**
tab holds a form bound to `/study` - a module choice and the study name, mesh
file, material and its properties, boundary conditions and solver parameters -
a **Create study** button, the file convention and an empty state; the form
fields and the button all run `create-study`. The **Results** tab names the
result document, keeps an empty state and points at the Results panel, which
reads it.

The buttons run their entry with the entry's inputs; a form change runs the
entry the field declares (`create-study`). The panel is static in the sense
that it reads no design data and keeps no state in the plugin: it declares
widgets, and the host runs the entries. A plugin entry is a one-shot call, so
the panel cannot watch a solve: the status line names the file convention
(`fem-studies/<study>.study.json`), not live job state.

The manifest schema of a given SolidCraft release can be newer than the `ui`
interface its runtime executes. SolidCraft CLI 0.57.0 accepts
`initially_visible` and a `controls` widget in `plugin.json`, but the runtime
`panel-spec` it converts `describe` into has four fields and its widget set has
`progress` instead of `controls`; declaring the newer fields makes every call
fail with `expected record of 4 fields, found 5 fields`. This package follows
the runtime interface, which is the one that runs.

## Simulation workspace

The manifest also declares one workspace in `runtime.ui.workspaces`, and
`describe` returns the same `workspace-spec`:

| | |
|---|---|
| Id, name | `simulation`, "Simulation" (shown as `plugin:fem-modules/simulation`) |
| Icon | `iso_analysis`, from the app's icon registry |
| Applies to | `part` |
| Panels | left: Modules (`fem-modules`), Materials (`fem-materials`); right: Study (`fem-study`), Solver (`fem-solver`), Results (`fem-results`); bottom: Messages (`fem-messages`) |
| Host panels kept | `browser`, `history` (the 3D viewport is host-owned and not a dock panel) |
| Hooks | `on_enter`: `workspace-enter`; `on_exit`: `workspace-exit` |

On entering, `workspace-enter` fills the panels: the eight modules in
catalogue order with their status, the Study form's module, study name, mesh
file, material, boundary conditions and solver parameters, the Materials panel's
search and filtered library, the Results panel's default view (pointed at the
last queued study's result file when the saved state names one) and the handoff
messages. The panels bind to that data:

- **Modules**: an `item-list` on `/modules`; clicking a row runs
  `create-study` for that module.
- **Materials**: a `form` on `/materials` (the search field, whose change runs
  `materials`), an `item-list` on `/materials/library` whose row click runs
  `use-material`, and **Use material** / **Reload library** actions. Rows are
  grouped by category (Metals, Non-metals, Fluids) and show the category and
  the material's properties.
- **Study**: a `form` on `/study` (module choice, study name, mesh file,
  material and properties, boundary conditions, solver parameters) whose
  changes run `create-study`, a **Create study** button, **Refresh results** and
  **Create report** actions, the file convention and an empty state.
- **Results**: a form on `/results` (the result file, editable, plus read-only
  backend, status, iterations and error), a `progress` on `/solve/progress`, an
  `item-list` on `/results/outputs`, **Refresh results** and **Create report**
  actions and an empty state.
- **Solver**: a read-only form on `/solver` (status, pid, command, port), the
  **Stop** and **Status** actions, an `item-list` on `/solver/messages` and an
  empty state. The entries fill it from the native sidecar command's reply.
- **Messages**: an `item-list` on `/messages`, a reload action and an empty
  state.

The workspace uses only the reviewed `ui@0.1` widget vocabulary (tabs, group,
toolbar, button, form fields, item-list, text, progress, empty-state); it has
no `controls` tree, which needs `ui_version` 2.

Switching workspaces is host UI: `layout.workspace.select` (the command behind
the switcher) with `{"workspace": "plugin:fem-modules/simulation"}`. The
workspace is inert data until then; installing the plugin runs no code.

### Material library

The library is compile-time data in [`src/materials.rs`](src/materials.rs):
ten materials, grouped as the Materials panel lists them, with typical
room-temperature values. Nothing is read from disk or the network at run time.

| Material | Category | E (MPa) | nu | rho (kg/m3) | k (W/(m K)) | cp (J/(kg K)) | mu (Pa s) |
|---|---|---:|---:|---:|---:|---:|---:|
| steel | Metals | 210000 | 0.3 | 7850 | 45 | 470 | - |
| stainless steel | Metals | 193000 | 0.29 | 8000 | 16 | 500 | - |
| aluminium | Metals | 69000 | 0.33 | 2700 | 237 | 897 | - |
| copper | Metals | 110000 | 0.34 | 8960 | 401 | 385 | - |
| titanium | Metals | 105000 | 0.34 | 4506 | 21.9 | 520 | - |
| cast iron | Metals | 100000 | 0.26 | 7200 | 52 | 460 | - |
| concrete | Non-metals | 30000 | 0.2 | 2400 | 1.7 | 880 | - |
| air | Fluids | - | - | 1.204 | 0.026 | 1005 | 1.81e-5 |
| water | Fluids | - | - | 1000 | 0.6 | 4182 | 1.002e-3 |
| oil | Fluids | - | - | 870 | 0.145 | 1900 | 0.03 |

Fluids have no Young's modulus or Poisson ratio: those fields are absent, not
zero. `aluminum` and `stainless` are accepted as aliases. A name is matched
ignoring case and surrounding spaces; a search matches a substring of the name
or the category, so `steel` lists steel and stainless steel, and `fluid` lists
the three fluids.

`use-material` writes the property card the selected module's solver reads, as
`name=value; name=value` text:

| Module | Card |
|---|---|
| `thermal` | `k=<k> W/(m K); rho=<rho> kg/m3; cp=<cp> J/(kg K)` |
| `cfd` | `rho=<rho> kg/m3; mu=<mu> Pa s` (`mu` left out for a solid) |
| `multiphysics` | the structural card, plus `k=<k> W/(m K)` |
| every other module | `E=<E> MPa; nu=<nu>; rho=<rho> kg/m3` for a solid, `rho=<rho> kg/m3; mu=<mu> Pa s` for a fluid |

For example, steel in a structural study becomes
`E=210000 MPa; nu=0.3; rho=7850 kg/m3`. `E` is in MPa, as the solver reads it
(`E=210000` is steel).

### The result document

The sidecar writes `<study>.result.json` beside each study
(`apps/fem_sidecar/main.cc`), and the workbench reads it with
`fem::result_summary_from_json` (`src/results/result_summary.cc`). The plugin
reads the same document with its own JSON reader and fills the Results panel
through `ui.set-data`:

| Data path | Content |
|---|---|
| `/results/result_path` | The file that was read |
| `/results/backend` | The solver backend, such as `dealii-elasticity` |
| `/results/status` | `done` or `failed` |
| `/results/iterations` | The iteration count, `-` when the backend reports none |
| `/results/outputs/<n>/label` | One row per output file |
| `/results/error` | The failure message, or the read problem |
| `/solve/progress` | 1 after a document was read, 0 otherwise |

`backend` and `status` are required strings, `outputs` is required and must be
a list of strings, and `iterations` and `error` are optional. Malformed JSON, a
non-object, a missing field or a field of the wrong type is shown in the panel
with its reason, and the entry still returns successfully so the panel can show
it. A file that does not exist is the panel's empty state, not an error. The
reply repeats the outcome as JSON, for example
`{"status":"done","result":"plate.result.json","backend":"dealii-elasticity","iterations":18,"outputs":1}`.

### The study report

`create-report` reads the state saved in the design and the result document,
then writes `<study>.report.md` through `files.write-file`. The study fields
come from the saved state, falling back to the module defaults when it is
empty; the `study_name` and `result_path` inputs override the saved name and
the result file. The report is plain Markdown with one fixed layout:

| Section | Content |
|---|---|
| Title | `# FEM study report: <study>` and a static label; no timestamp, since the plugin has no clock permission |
| Study | Study, Module, Mesh, Material, Material properties, Boundary conditions, Solver parameters |
| Result | Result file, Backend, Status, Iterations, Output files, Error |
| Interpretation | One sentence: converged (`status: "done"`), failed (another status, an error, or an unreadable document) or missing result (no result file) |

The report is written even when the result is missing or unreadable, so the
study setup is always recorded. The reply repeats the outcome as JSON,
including the written Markdown as `content`, for example
`{"status":"written","report":"plate.report.md","study":"plate","result":"plate.result.json","interpretation":"converged","backend":"dealii-elasticity","solver_status":"done","iterations":18,"outputs":1,"content":"# FEM study report: plate\n..."}`.

## Workspace state in the design

The Simulation workspace keeps its state in the open design's plugin data
(capability `storage@0.1`, `runtime.data_format` 1), under the plugin's own
namespace: `plugins/fem-modules/data.json` in the `.sc` container, with
`meta.json` recording the plugin and its data format. No other plugin can read
or write it, and the data is saved back byte for byte even when this plugin is
not installed.

The main document is one JSON object:

```json
{
  "version": 1,
  "module": "thermal",
  "study_name": "saved-study",
  "mesh_path": "saved-study.msh",
  "material": "copper",
  "material_properties": "k=401 W/(m K); rho=8960 kg/m3",
  "boundary_conditions": "temperature=80 degC",
  "solver_parameters": "backend=dealii; analysis=steady",
  "last_result": "saved-study.study.json",
  "material_search": "copper"
}
```

| Field | Meaning |
|---|---|
| `version` | The document's schema version (this build writes 1), separate from the host's data format |
| `module` | The selected module, by entry id |
| `study_name` | The study name in the form |
| `mesh_path` | The mesh file of the last study |
| `material`, `material_properties` | The material and its `name=value` properties |
| `boundary_conditions`, `solver_parameters` | The solver input, as `name=value` text |
| `last_result` | The study document of the last queued study; the sidecar's results sit beside it, and the Results panel points at its `<study>.result.json` |
| `material_search` | The Materials panel's search text, kept so a row click maps to the filtered list the user saw |

Writes go through `storage.get` and then `storage.set` (a new document, an
older format or a malformed one) or `storage.patch`, an RFC 7396 merge (a
current document, updated in place). A study run is one undo step, so its state
write is undone with it. `workspace-enter` only reads.

Reading is defensive, and never touches the design:

| Stored data | What the workspace does |
|---|---|
| none | Starts from the module defaults; `state: "empty"` |
| `version` 1 | Restores every field; `state: "restored"` |
| no `version` (older) | Restores the fields it has, defaults the rest; `state: "older"` |
| newer data format or `version` | Keeps it unchanged, starts empty; `state: "unsupported"` |
| not a JSON object or no numeric `version` | Keeps it unchanged, starts empty; `state: "malformed"` |
| `storage.get` refused | Starts empty and says so; `state: "unavailable"` |

A module the state names but this build does not have is treated as
unsupported, so a newer plugin's data is never half-applied. A malformed or
unknown document is never overwritten from the workspace; the next study run
repairs a malformed one with `storage.set`, and leaves a newer one alone.

## Permissions

The manifest asks for the minimum this needs:

- capabilities `commands@0.2` (the WIT command world), `ui@0.1` (the panels and
  the workspace) and `storage@0.1` (the workspace state kept in the design);
- command groups `file`, for `file.export_step`, and `fem`, for the sidecar
  process commands;
- the commands it calls: `file.export_step`, the design storage's
  `storage.get`, `storage.set` and `storage.patch` (they need no command group:
  they act on the open design alone), and `fem.sidecar_start`,
  `fem.sidecar_stop` and `fem.sidecar_status`;
- one folder grant, `fem-studies`, read and write.

The user approves the folder and the groups at install. The sandbox links no
WASI, sockets, HTTP or process API: the plugin cannot start the solver, read
other folders or reach the network. The solver process is the host's: the
plugin asks SolidCraft's native `fem.sidecar_*` commands and the user approved
that in the `fem` group.

## Build

```sh
scripts/build.sh
```

The script builds with **nightly** Rust (the guest is `no_std` + `alloc` and uses
the unstable `alloc_error_handler` attribute) and needs `wasm-component-ld`
(`lib/rustlib/<host>/bin`, Rust 1.82 or newer) plus the vendored
[`craft:plugin@0.2.0` WIT](wit/plugin.wit), copied verbatim from the SolidCraft
repository (`crates/craft-plugin/wit/plugin.wit`). The WIT file declares many
worlds, while `wasm-component-ld` takes exactly one: `scripts/single-world.py`
writes the `panel-plugin` world (with its `include command-plugin` expanded) to
the target folder before linking. If the
`wasm32-unknown-unknown` standard library is installed, it uses it; otherwise it
builds `core`, `alloc` and `panic_abort` from the `rust-src` component with
nightly `-Zbuild-std`, using stub crates for the sysroot's unused registry
dependencies (`scripts/make_vendor.py`). Output goes to `../target` so the
package folder stays installable, and the component is copied to
`fem-modules.wasm`.

The bindings in `src/host.rs` are written by hand against the canonical ABI:
this machine has no `wit-bindgen` generator available offline, and the
`wasm32-unknown-unknown` standard library is not installed either. The comments
there document the ABI mapping, and the host validates the result:
`solidcraft-cli plugin check` reads the component's WIT world and version.

## Validate and test

```sh
solidcraft-cli plugin check fem-modules
solidcraft-cli plugin test fem-modules
```

SolidCraft CLI of the FEM build (0.60.2), on this package:

```text
$ solidcraft-cli plugin check fem-modules
fem-modules 0.1.0 (command plugin): no problems
entry   fem-modules.static-structural (command; fields: boundary_conditions, material, material_properties, mesh_path, solver_parameters, study_name)
... (one line per entry, including create-study with module and the study
     fields, materials with search, use-material with material and module,
     workspace-enter / workspace-exit with workspace, refresh-results with
     result_path and study_name, create-report with study_name and
     result_path, and sidecar-start with command, cwd, port and script)
$ solidcraft-cli plugin test fem-modules
pass  acoustics, 57 ms
pass  cfd, 43 ms
pass  create-report-failed (create-report), 42 ms
pass  create-report, 42 ms
pass  create-study-from-material (create-study), 41 ms
pass  create-study-from-state (create-study), 40 ms
pass  create-study-stored (create-study), 41 ms
pass  create-study, 40 ms
pass  electromagnetics, 40 ms
pass  materials, 36 ms
pass  modal, 40 ms
pass  multiphysics, 39 ms
pass  optimization, 40 ms
pass  refresh-results, 36 ms
pass  result-invalid (refresh-results), 37 ms
pass  result-refresh (refresh-results), 37 ms
pass  sidecar-start, 51 ms
pass  sidecar-status, 51 ms
pass  sidecar-stop, 106 ms
pass  static-structural, 41 ms
pass  thermal, 42 ms
pass  use-material-fluid (use-material), 36 ms
pass  use-material-row (use-material), 37 ms
pass  use-material-thermal (use-material), 36 ms
pass  use-material-unknown (use-material), 36 ms
pass  use-material, 37 ms
pass  workspace-enter-malformed (workspace-enter), 36 ms
pass  workspace-enter-material (workspace-enter), 37 ms
pass  workspace-enter-newer (workspace-enter), 37 ms
pass  workspace-enter-older (workspace-enter), 37 ms
pass  workspace-enter-roundtrip (workspace-enter), 36 ms
pass  workspace-enter-stored (workspace-enter), 37 ms
pass  workspace-enter, 38 ms
pass  workspace-exit, 37 ms
fem-modules 0.1.0: 34 passed, 0 failed, 0 skipped
```

`plugin check` validates the manifest, permissions and the component's WIT
world. `plugin test` installs the package in a scratch folder and runs the
cases in [`tests/`](tests/) on the real host: each case exports the box design
and checks the written study file, the workspace cases check the hook replies,
the material cases select from the library (`box-material.sc` is a design a
selection saved its state into), the result cases seed the granted folder
from [`tests/result-grant`](tests/result-grant) and
[`tests/result-invalid-grant`](tests/result-invalid-grant) to read a real
document and a broken one, and the report cases seed it from
[`tests/report-grant`](tests/report-grant) with a successful and a failed
result document, then check the reply (including the written Markdown) and
the report file. Every run converts the panel and workspace
declarations from `describe` and compares them with the manifest. Both commands
need the SolidCraft CLI of the FEM build: it registers the `fem.sidecar_*`
commands and the `fem` command group this package declares.

## Install

Zip the package folder and install it from **Preferences > Plugins**, or:

```sh
solidcraft-cli --keep-plugin-approvals exec plugin.install \
  '{"path":"fem-modules.zip","approve":{"command_groups":["file","fem"],"folders":[{"name":"fem-studies","path":"/path/to/studies","read":true,"write":true}]}}'
```

Then run an entry from one of the category groups on the Model tab (for
example **Structures > Static structural**), open the **Simulation** panel,
switch to the **Simulation** workspace from the workspace switcher, or call
`plugin.run`.

## Known limits

- The workspace state is saved per design by a study run or a material
  selection: the enter and exit hooks are `read` entries, so merely opening the
  workspace writes nothing, and a design that never ran either keeps no data.
  The state is the last committed one, not a draft of the form: a field edited
  but not committed is not saved (the Materials search is the exception: it is
  kept as it changes so row clicks stay aligned with the filtered list).
- A plugin entry is one-shot: the plugin cannot watch a solve or display live
  solver state. The Results panel reads the result document when the user
  refreshes it; it shows the file's last state, not a running solve.
- The plugin has no directory listing, so it cannot discover the sidecar's
  files: it reads the one result file the user names (by default
  `<study>.result.json`).
- The report carries no timestamp: the plugin has no clock permission, so its
  header is a static label. A missing or unreadable result is written into the
  report as such; the report still records the study setup.
- This host draws `item-tree` and `chart` as "needs a newer SolidCraft"
  placeholders, so the workspace uses `item-list` instead. The `controls`
  widget belongs to `ui_version` 2 and is not used.
- The workspace needs design kind `part`; the switcher disables it for other
  kinds.
- The Solver tab needs a SolidCraft build that registers the `fem.sidecar_*`
  commands (the FEM fork); upstream SolidCraft refuses the plugin's manifest
  because it has neither the commands nor the `fem` command group. The tab
  tracks the process it starts by pid: a command that forks and exits (such as
  `scripts/sidecar-daemon.sh start`, which leaves a container running) is
  reported as exited once its shell exits. It does not probe the port; the
  sidecar's own log file and its HTTP health endpoint say whether it answers.
  Starting and stopping are native side effects, outside the design's undo:
  undo does not stop a sidecar a run started.
