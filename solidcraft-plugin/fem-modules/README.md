# FEM modules for SolidCraft

A SolidCraft command plugin that turns the open design into a FEM study. Each
entry is one simulation module; running it exports the design as STEP and writes
a study document into a folder the user has granted. The solve happens in the
native FEM sidecar, never in the plugin (see
[../../docs/solidcraft-integration.md](../../docs/solidcraft-integration.md)).

It also declares a host-drawn **Simulation** panel (`ui@0.1`): SolidCraft draws
a tab per module category, the one-line descriptions and status badges, the
Study form and the Results empty state in the right dock. The plugin ships no
UI code; it only describes the panel as data.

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

The entries are `static-structural`, `modal`, `thermal`, `cfd`,
`electromagnetics`, `acoustics`, `multiphysics` and `optimization`, plus
`create-study`, the panel's single action: it takes a `module` (an entry id or
the workbench name, such as `Thermal` or `Fluid dynamics`) and runs that
module's entry with the same inputs. Inputs, all optional, are the study name,
material and its properties, boundary conditions and solver parameters
(`name=value; name=value` text), and a mesh path. An empty field means "use the
default", so a cleared dialog field never fails. The plugin's defaults apply
when a field is absent, so a programmatic call may pass `{}`.

### Ribbon

The entries are grouped on the Model tab by the workbench's own categories,
taken from `fem::module_catalog`: **Structures** (`static-structural`, `modal`),
**Thermal**, **Fluids** (`cfd`), **Electromagnetics**, **Acoustics**,
**Multiphysics** and **Optimization**. `create-study` is not in a group: it
keeps its own button.

### Terminology

The panel and the command titles use the workbench's words
(`include/fem/modules/module_catalog.h`): the module names (Static structural,
Modal, Thermal, Fluid dynamics, Electromagnetics, Acoustics, Multiphysics,
Optimization), the seven category names, and the statuses `prototype` and
`planned` exactly as `fem::to_string(ModuleStatus)` prints them. Only static
structural is a prototype today; the others are planned.

## Simulation panel

The manifest declares one panel in `runtime.ui` and the component exports
`ui-provider.describe`, which returns the same declarations in the canonical
ABI. The host compares the two at install: a panel the manifest does not list,
or one that differs from it, is refused.

| | |
|---|---|
| Id, title | `fem-simulation`, "Simulation" |
| Zone | right dock |
| UI version | 1 (the classic widget set; no `controls` tree) |
| Content | heading and purpose line; tabs for the seven categories, Study and Results; a status line |

Each category tab holds a one-line description, one button per module and a
status badge (`Static structural: prototype - Modal: planned`). The **Study**
tab holds a form bound to `/study` with a module choice and a study name, a
**Create study** button, the file convention and an empty state; the form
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

## Permissions

The manifest asks for the minimum this needs:

- capabilities `commands@0.2` (the WIT command world) and `ui@0.1` (the panel);
- command group `file`, for `file.export_step`;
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
cases in [`tests/`](tests/) on the real host: each case exports the box design
and checks the written study file, and the install converts the panel's
`describe` result and compares it with the manifest. Both commands need the
SolidCraft CLI.

SolidCraft CLI 0.57.0, on this package:

```text
$ solidcraft-cli plugin check fem-modules
fem-modules 0.1.0 (command plugin): no problems
entry   fem-modules.static-structural (command; fields: boundary_conditions, material, material_properties, mesh_path, solver_parameters, study_name)
... (one line per entry, including create-study with module)
$ solidcraft-cli plugin test fem-modules
pass  acoustics, 318 ms
pass  cfd, 78 ms
pass  create-study, 71 ms
pass  electromagnetics, 74 ms
pass  modal, 88 ms
pass  multiphysics, 68 ms
pass  optimization, 82 ms
pass  static-structural, 81 ms
pass  thermal, 72 ms
fem-modules 0.1.0: 9 passed, 0 failed, 0 skipped
```

## Install

Zip the package folder and install it from **Preferences > Plugins**, or:

```sh
solidcraft-cli --keep-plugin-approvals exec plugin.install \
  '{"path":"fem-modules.zip","approve":{"command_groups":["file"],"folders":[{"name":"fem-studies","path":"/path/to/studies","read":true,"write":true}]}}'
```

Then run an entry from one of the category groups on the Model tab (for
example **Structures > Static structural**), open the **Simulation** panel, or
call `plugin.run`.
