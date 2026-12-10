# FEM modules for SolidCraft

A SolidCraft command plugin that turns the open design into a FEM study. Each
entry is one simulation module; running it exports the design as STEP and writes
a study document into a folder the user has granted. The solve happens in the
native FEM sidecar, never in the plugin (see
[../../docs/solidcraft-integration.md](../../docs/solidcraft-integration.md)).

It also declares a host-drawn **Simulation** panel (`ui@0.1`) and a **Simulation**
workspace that sits beside SolidCraft's Design, Render and Sheet workspaces.
The workspace places four plugin panels - Modules (left), Study and Results
(right) and Messages (bottom) - keeps the host's Browser and History, and adds
its own ribbon. The plugin ships no UI code; it only describes the UI as data,
and enter/exit hooks fill the panels through `ui.set-data`.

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
     "solver_parameters": {"backend": "dealii", "linear_solver": "direct", "tolerance": "1e-8"}
   }
   ```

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

Three read-only entries serve the workspace:

- `workspace-enter` fills the workspace panels (module list, study form,
  results view, messages) from the state saved in the design, when there is
  one. The host runs it on entering the workspace with `{"workspace":
  "simulation"}`; a ribbon or panel button may run it too. It is a read entry:
  it reads the plugin's data with `storage.get` and never writes it.
- `workspace-exit` notes the exit and resets the results progress. The host
  runs it on leaving.
- `refresh-results` reloads the Results and Messages views.

The hooks are read entries, as the host requires: they may update only this
plugin's own panels, never the design, the files or the camera.

### Ribbon

The entries are grouped on the Model tab by the workbench's own categories,
taken from `fem::module_catalog`: **Structures** (`static-structural`, `modal`),
**Thermal**, **Fluids** (`cfd`), **Electromagnetics**, **Acoustics**,
**Multiphysics** and **Optimization**. `create-study` is not in a group: it
keeps its own button.

The Simulation workspace has its own ribbon, three tabs:

| Tab | Groups |
|---|---|
| Simulation | Structures, Thermal, Fluids |
| More physics | Electromagnetics, Acoustics, Multiphysics, Optimization |
| Study | Study (`create-study`), Results (`refresh-results`), Workspace (`workspace-enter`, `workspace-exit`) |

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
fields and the button all run `create-study`. The **Results** tab holds the
sidecar note, an empty state and a `planned` badge.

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
| Panels | left: Modules (`fem-modules`); right: Study (`fem-study`), Results (`fem-results`); bottom: Messages (`fem-messages`) |
| Host panels kept | `browser`, `history` (the 3D viewport is host-owned and not a dock panel) |
| Hooks | `on_enter`: `workspace-enter`; `on_exit`: `workspace-exit` |

On entering, `workspace-enter` fills the panels: the eight modules in
catalogue order with their status, the Study form's module and name, the
results progress and the handoff messages. The panels bind to that data:

- **Modules**: an `item-list` on `/modules`; clicking a row runs
  `create-study` for that module.
- **Study**: a `form` on `/study` (module choice, study name, mesh file,
  material and properties, boundary conditions, solver parameters) whose
  changes run `create-study`, a **Create study** button, a **Refresh results**
  action, the file convention and an empty state.
- **Results**: a `progress` on `/solve/progress`, an `item-list` on `/results`,
  a **Refresh results** action and an empty state.
- **Messages**: an `item-list` on `/messages`, a reload action and an empty
  state.

The workspace uses only the reviewed `ui@0.1` widget vocabulary (tabs, group,
toolbar, button, form fields, item-list, text, progress, empty-state); it has
no `controls` tree, which needs `ui_version` 2.

Switching workspaces is host UI: `layout.workspace.select` (the command behind
the switcher) with `{"workspace": "plugin:fem-modules/simulation"}`. The
workspace is inert data until then; installing the plugin runs no code.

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
  "last_result": "saved-study.study.json"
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
| `last_result` | The study document of the last queued study; the sidecar's results sit beside it |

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
- command group `file`, for `file.export_step`;
- the commands it calls: `file.export_step` and the design storage's
  `storage.get`, `storage.set` and `storage.patch` (they need no command group:
  they act on the open design alone);
- one folder grant, `fem-studies`, read and write.

The user approves the folder and the group at install. The sandbox links no
WASI, sockets, HTTP or process API: the plugin cannot start the solver, read
other folders or reach the network.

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

`plugin check` validates the manifest, permissions and the component's WIT
world. `plugin test` installs the package in a scratch folder and runs the
cases in [`tests/`](tests/) on the real host: each study case exports the box
design, checks the written study file and the storage state it saved, and the
workspace cases check the hook replies - against a design with no saved state
(`box.sc`), one with a hand-written state (`box-stored.sc`), one the plugin
itself wrote (`box-roundtrip.sc`), an older document (`box-older.sc`), a newer
data format (`box-newer.sc`) and a malformed document (`box-malformed.sc`).
Every run also converts the panel and workspace declarations from `describe`
and compares them with the manifest. Both commands need the SolidCraft CLI.

SolidCraft CLI 0.57.0, on this package:

```text
$ solidcraft-cli plugin check fem-modules
fem-modules 0.1.0 (command plugin): no problems
entry   fem-modules.static-structural (command; fields: boundary_conditions, material, material_properties, mesh_path, solver_parameters, study_name)
... (one line per entry, including create-study with module and the study
     fields, and workspace-enter / workspace-exit with workspace)
$ solidcraft-cli plugin test fem-modules
pass  acoustics, 185 ms
pass  cfd, 65 ms
pass  create-study-from-state (create-study), 91 ms
pass  create-study-stored (create-study), 92 ms
pass  create-study, 92 ms
...
pass  workspace-enter-malformed (workspace-enter), 80 ms
pass  workspace-enter-newer (workspace-enter), 82 ms
pass  workspace-enter-older (workspace-enter), 83 ms
pass  workspace-enter-roundtrip (workspace-enter), 84 ms
pass  workspace-enter-stored (workspace-enter), 84 ms
pass  workspace-enter, 94 ms
pass  workspace-exit, 103 ms
fem-modules 0.1.0: 19 passed, 0 failed, 0 skipped
```

## Install

Zip the package folder and install it from **Preferences > Plugins**, or:

```sh
solidcraft-cli --keep-plugin-approvals exec plugin.install \
  '{"path":"fem-modules.zip","approve":{"command_groups":["file"],"folders":[{"name":"fem-studies","path":"/path/to/studies","read":true,"write":true}]}}'
```

Then run an entry from one of the category groups on the Model tab (for
example **Structures > Static structural**), open the **Simulation** panel,
switch to the **Simulation** workspace from the workspace switcher, or call
`plugin.run`.

## Known limits

- The workspace state is saved per design and only by a study run: the enter
  and exit hooks are `read` entries, so merely opening the workspace writes
  nothing, and a design that never ran a study keeps no data. The state is the
  last study's, not a draft of the form: a field edited but not committed to a
  study is not saved.
- A plugin entry is one-shot: the plugin cannot watch a solve or display live
  solver state. The Results panel shows the handoff, and `refresh-results`
  restates it; the sidecar's files stay in the granted folder.
- The plugin has no directory listing, so it cannot discover the output files
  the sidecar writes; it knows only the study it just queued.
- This host draws `item-tree` and `chart` as "needs a newer SolidCraft"
  placeholders, so the workspace uses `item-list` instead. The `controls`
  widget belongs to `ui_version` 2 and is not used.
- The workspace needs design kind `part`; the switcher disables it for other
  kinds.
