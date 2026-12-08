# FEM modules for SolidCraft

A SolidCraft command plugin that turns the open design into a FEM study. Each
entry is one simulation module; running it exports the design as STEP and writes
a study document into a folder the user has granted. The solve happens in the
native FEM sidecar, never in the plugin (see
[../../docs/solidcraft-integration.md](../../docs/solidcraft-integration.md)).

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

The entries are `static-structural`, `modal`, `thermal`, `acoustics`,
`electromagnetics`, `cfd`, `multiphysics` and `optimization`. Inputs, all
optional, are the study name, material and its properties, boundary conditions
and solver parameters (`name=value; name=value` text), and a mesh path. The
plugin's defaults apply when a field is absent, so a programmatic call may pass
`{}`.

## Permissions

The manifest asks for the minimum this needs:

- capability `commands@0.2` (the WIT command world);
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
repository (`crates/craft-plugin/wit/plugin.wit`). If the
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
and checks the written study file. Both commands need the SolidCraft CLI.

## Install

Zip the package folder and install it from **Preferences > Plugins**, or:

```sh
solidcraft-cli --keep-plugin-approvals exec plugin.install \
  '{"path":"fem-modules.zip","approve":{"command_groups":["file"],"folders":[{"name":"fem-studies","path":"/path/to/studies","read":true,"write":true}]}}'
```

Then run an entry from the **FEM** ribbon group on the Model tab, or through
`plugin.run`.
