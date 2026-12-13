# SolidCraft integration

How the FEM workbench plugs into SolidCraft, where the boundary is, and what the
study-file handoff does and does not allow.

## The pipeline

```
SolidCraft (CAD)            fem-modules plugin (Wasm)          FEM sidecar (native)
┌──────────────────┐       ┌──────────────────────────┐       ┌─────────────────────────┐
│ open design      │──1───▶│ file.export_step         │──2───▶│ watch granted folder    │
│ Model tab, FEM   │       │ files.write-file         │       │ Gmsh: STEP → MSH 2.2    │
│ ribbon group     │◀──3───│ study.json + STEP        │       │ deal.II: solve (MPI)    │
└──────────────────┘       └──────────────────────────┘       │ results → folder        │
                                                              └─────────────────────────┘
```

1. The user runs an entry such as **FEM › Static structural** on the Model tab.
2. The plugin calls the app command `file.export_step` and writes the study
   document, both into the folder granted as `fem-studies`.
3. The sidecar picks the study up, meshes and solves it, and writes its results
   beside it. The plugin returns immediately; it never waits for a solve.

## The plugin / SolidCraft boundary

SolidCraft's plugin runtime executes **WebAssembly components** against
`craft:plugin@0.2.0`. A package is a folder named after its id holding
`plugin.json` and the component. The runtime is deliberately narrow:

- The component world is `commands@0.2`: the app's command surface, log,
  progress/cancel, file grants, clock and the exported `entry.execute`. A
  plugin that also declares `ui@0.1` is in the `panel-plugin` world: the same
  command world plus the host-drawn `ui` interface and the exported
  `ui-provider` (`describe`, `on-event`, `on-enter`, `on-exit`).
- A plugin may call **exact command ids** listed in its manifest. There are no
  wildcards. Commands that reach past the open design belong to groups
  (`file`, `doc`, `app`, `plugin`, `fem`); each group is refused unless the
  manifest requests it *and* the user grants it.
- File access is only through approved folder grants. `files.read-file` and
  `files.write-file` take a grant name and a path inside it; command paths may
  use `grant:<name>/<path>`, which the host resolves to the approved folder.
- **No WASI, sockets, HTTP or process API is linked.** A plugin cannot start a
  program, open a socket or read the clock without a permission; it can only
  ask a host command, one its manifest lists and the user's groups allow.
- One successful call is one undo step; a refused host call, trap or exhausted
  budget discards the whole transaction, including files staged for writing.

The `fem-modules` package ([`solidcraft-plugin/fem-modules`](../solidcraft-plugin/fem-modules))
declares the capabilities `commands@0.2`, `ui@0.1` and `storage@0.1`, the
command groups `file` and `fem`, one folder grant `fem-studies` (read and
write), and the app commands `file.export_step`, the design storage's
`storage.get`, `storage.set` and `storage.patch` (they act on the open design
and need no command group), and `fem.sidecar_start`, `fem.sidecar_stop` and
`fem.sidecar_status` (the native sidecar process commands of this FEM build).
Its entries are placed on the Model tab in the workbench's
own category groups - **Structures**, **Thermal**, **Fluids**,
**Electromagnetics**, **Acoustics**, **Multiphysics**, **Optimization** - plus
`create-study`, the panel's single action, which takes a `module` and runs it.
SolidCraft draws the buttons, the input dialog and the plugin badge, and ships
no plugin UI code.

It also declares one host-drawn **Simulation** panel in the right dock
(`fem-simulation`, UI version 1): a tab per category with a one-line
description, the module buttons and a status badge; a **Study** tab with a form
(module, study name, mesh file, material and its properties, boundary
conditions, solver parameters), a **Create study** button, the file convention
and an empty state; a **Results** tab naming the result document, with an empty
state that points at the Results panel; and a status line.
It declares the **Simulation** workspace (`simulation`) too: Modules, Study,
Results and Messages panels around the host's Browser and History, its own
ribbon, and `workspace-enter` / `workspace-exit` hooks that fill the panels
through `ui.set-data`. The manifest's `runtime.ui` declarations are what the
approval screen shows; `ui-provider.describe` returns the same data and the
host refuses a mismatch.

The workspace keeps its state in the open design's plugin data
(`storage@0.1`, data format 1): the module, the study fields and the last
queued study are saved after a study run and restored when the workspace
opens. The Results panel reads the sidecar's result document
(`<study>.result.json`) from the granted folder: backend, status, iterations,
output files and error, with a missing file as the empty state and a malformed
one shown with its reason.

The panel speaks the workbench's language, not a new one: the module and
category names and the `prototype` / `planned` statuses come from
`fem::module_catalog` (`include/fem/modules/module_catalog.h`), and the Study
form's fields are the same `module` and `study_name` inputs the entries take.

A plugin entry's effect is `edit` (the default) because writing files is an
external change; a `read` entry may not call `files.write-file` at all.

## The study-file handoff

Running an entry writes two files into the granted folder:

| File | Written by | Content |
|---|---|---|
| `<study>.step` | `file.export_step` | The design as STEP AP242, all bodies |
| `<study>.study.json` | `files.write-file` | The study document |

The study document is the workbench's `fem::Study` schema
(`include/fem/study/study.h`, serialised by `src/study/study_json.cc`):

```json
{
  "module": "static_structural",
  "mesh_path": "static-structural.msh",
  "materials": {"steel": "E=210 GPa; nu=0.3; rho=7850 kg/m3"},
  "boundary_conditions": {"fixed": "all"},
  "solver_parameters": {"backend": "dealii-elasticity", "linear_solver": "direct", "tolerance": "1e-8"}
}
```

- `module` is one of the workbench module ids: `static_structural`, `modal`,
  `thermal`, `cfd`, `electromagnetics`, `acoustics`, `multiphysics`,
  `optimization`.
- `mesh_path` is the mesh the sidecar should use or produce. The plugin writes a
  relative name (`<study>.msh`) so the document stays portable; the sidecar
  resolves it beside the study file.
- `materials`, `boundary_conditions` and `solver_parameters` are opaque string
  maps keyed by user-facing names, so the same document can be handed to
  backends with different vocabularies. The plugin fills them from its dialog
  fields (`name=value; name=value`) and per-module defaults.
- `solver_parameters["backend"]` selects a solver backend by id (see
  [Solver backends](#solver-backends)); without it the module default runs.

The C++ reader is the authority: a study written by the plugin must pass
`fem::study_from_json` unchanged, including its rejection of unknown fields and
of empty names or values. The plugin's output has been checked with the real
reader (see [Validation](#validation)).

The sidecar's convention is `<study>.step` next to `<study>.study.json`: when
the mesh path does not exist, it meshes the STEP with Gmsh (MSH 2.2, physical
groups) to that path, then solves. Keeping geometry out of the study document
means the document stays exactly the workbench schema.

## The FEM sidecar

The solver is a native program, not a plugin:

- It runs **outside** the SolidCraft sandbox, as the user's own process, with
  the user's file access. Nothing in the SolidCraft plugin runtime can launch it.
- It watches the granted folder for `*.study.json` files (a file watcher or a
  polling loop), reads the STEP beside them, meshes with Gmsh, and runs the
  deal.II backend selected by `solver_parameters["backend"]` or, by default,
  by `module`.
- The build is parallel: deal.II is MPI-enabled, so the sidecar starts the
  workbench solver under MPI (`mpirun -np <ranks> fem_app <dim> <mesh> <out>`
  for today's `fem_app` entry point), and the ranks distribute mesh and linear
  algebra. The plugin's WebAssembly guest is single-threaded and has no part in
  this.
- Results are written beside the study (VTU and the workbench's own result
  files); the study document is left unchanged, so the sidecar's own state
  decides what has been solved.

Because the sidecar is a separate program, it can be started however the user
prefers: by hand, by a job scheduler (Slurm, PBS), or by a per-user service
(launchd on macOS, systemd on Linux, Task Scheduler on Windows) - and, in this
FEM build of SolidCraft, from the app itself.

### Starting the sidecar from SolidCraft

This FEM fork registers three native engine commands, in the `fem` command
group; they are in the MCP catalog and in `solidcraft-cli commands` as
`fem.sidecar_*`:

| Command | Parameters | Effect |
|---|---|---|
| `fem.sidecar_start` | `command` (shell command line) or `script` (executable path), exactly one; `cwd?`; `port?` | spawns the process, keeps its handle, answers `already-running` to a second start, returns `{status, running, started, pid, command, cwd, port, log, started_ms}` |
| `fem.sidecar_stop` | none | SIGTERM, then SIGKILL after 3 s; the child this process started, or the pid in the state file; returns `{status, running, stopped, pid, exit_code?, signal?, forced?}` |
| `fem.sidecar_status` | none | `running`, `exited` or `stopped` with pid, command, working directory, port, log file and start time |

The child's output goes to `sidecar.log` in the state folder
(`FEM_SIDECAR_STATE_DIR`, default a `solidcraft-fem-sidecar` folder in the
user's temporary directory); the pid file `sidecar.json` beside it lets a
later SolidCraft process see and stop the sidecar it did not spawn. The port,
when given, is exported as `FEM_SIDECAR_PORT`. The plugin's Solver tab runs
them; a plugin alone cannot, since its sandbox links no process API.

They supervise one process, not a container: `scripts/sidecar-daemon.sh start`
ensures a container and exits, so the command reports it as exited once the
shell is done. Use a foreground command (`scripts/sidecar-daemon.sh supervise`,
or the sidecar binary itself) to track it, or use the daemon script and check
the container with `scripts/sidecar-daemon.sh status`.

### Solver backends

The sidecar registers every `SolverBackend` implementation in
`src/solvers/` and prints the list at startup (`solver backends: ...`).
`BackendRegistry::backend_for(module)` returns the *first registered* backend
that supports the module, so the registration order in
`apps/fem_sidecar/main.cc` defines the module defaults:

| Module | Default backend |
|---|---|
| `static_structural` | `dealii-elasticity` |
| `modal` | `dealii-modal` |
| `thermal` | `dealii-thermal` |
| `cfd` | `dealii-stokes` |
| `electromagnetics` | `dealii-magnetostatics` |
| `acoustics` | `dealii-acoustics` |
| `multiphysics` | `dealii-cht` |

A study overrides the default with the solver parameter `backend=<id>`:

```json
"solver_parameters": {"backend": "dealii-parallel-elasticity", "degree": "2"}
```

`BackendRegistry::backend_for(const Study &)` (in `fem_backends`) implements
the lookup: an unknown id is a `std::invalid_argument` that lists the
registered ids, a backend that does not advertise the study's module is also
rejected, and a study without the parameter falls back to the module default.
The sidecar uses this helper for the result document and through
`StudyRunner`, so the reported backend is the one that ran.

The full registry, in registration order (`<dim>` is the instantiation the
sidecar registers; the class may implement more dimensions):

| Backend id | Class | Module | Registered |
|---|---|---|---|
| `dealii-elasticity` | `LinearElasticity<3>` | static_structural | 3D |
| `dealii-thermal` | `HeatTransfer<3>` | thermal | 3D |
| `dealii-modal` | `ModalAnalysis<3>` | modal | 3D |
| `dealii-acoustics` | `Acoustics<3>` | acoustics | 3D |
| `dealii-magnetostatics` | `Magnetostatics<2>` | electromagnetics | 2D (3D run throws) |
| `dealii-maxwell` | `Maxwell<2>` | electromagnetics | 2D (3D run throws) |
| `dealii-stokes` | `Stokes<3>` | cfd | 3D |
| `dealii-fsi` | `FluidStructureInteraction<2>` | multiphysics | 2D (3D run throws) |
| `dealii-plasticity` | `Plasticity<3>` | static_structural | 3D |
| `dealii-contact` | `ContactMechanics<3>` | static_structural | 3D |
| `dealii-cht` | `ConjugateHeatTransfer<2>` | multiphysics | 2D (3D run throws) |
| `dealii-finite-strain` | `FiniteStrainElasticity<3>` | static_structural | 3D |
| `dealii-magnetostatics-3d` | `Magnetostatics3D<3>` | electromagnetics | 3D Nedelec, hexahedra only |
| `dealii-combustion` | `Combustion<3>` | multiphysics | 3D |
| `dealii-two-phase-flow` | `TwoPhaseFlow<3>` | cfd | 3D |
| `dealii-parallel-elasticity` | `ParallelElasticity<3>` | static_structural | 3D |
| `dealii-parallel-thermal` | `ParallelHeatTransfer<3>` | thermal | 3D |
| `dealii-parallel-modal` | `ParallelModalAnalysis<3>` | modal | 3D |
| `dealii-parallel-acoustics` | `ParallelAcoustics<3>` | acoustics | 3D |
| `dealii-parallel-magnetostatics` | `ParallelMagnetostatics<2>` | electromagnetics | 2D (3D run throws) |
| `dealii-parallel-maxwell` | `ParallelMaxwell<2>` | electromagnetics | 2D (3D run throws) |
| `dealii-parallel-stokes` | `ParallelStokes<3>` | cfd | 3D |
| `dealii-parallel-contact` | `ParallelContact<3>` | static_structural | 3D |
| `dealii-parallel-plasticity` | `ParallelPlasticity<3>` | static_structural | 3D only |
| `dealii-parallel-cht` | `ParallelConjugateHeatTransfer<2>` | multiphysics | 2D (3D run throws) |

The `parallel` backends are the MPI-distributed implementations; they run on
the ranks the sidecar was started with (a single rank is a valid MPI
communicator) and are selected by id like any other backend.

Two engines are **not** `SolverBackend` implementations and stay separate
tools: the DEM particle simulation (`fem_dem`, `src/dem/`) and topology
optimization (`fem_optimization`, `src/optimization/`) are drivers with their
own APIs and tests, not studies the sidecar dispatches. The `optimization`
module therefore has no registered backend.

### The sidecar HTTP API

`fem_sidecar --http PORT` (or `--serve PORT`, an alias) serves the same study
pipeline over HTTP instead of watching a folder; the two modes are mutually
exclusive. The server binds `127.0.0.1` and sends permissive CORS headers so the
web UI, served from another local port, can call it. With port `0` the OS picks
a port and the sidecar prints `listening on http://127.0.0.1:<port>`.

| Method and path | Body | Response |
|---|---|---|
| `GET /api/health` | - | `200` `{"status":"ok"}` |
| `GET /api/backends` | - | `200` `{"backends":[{"id":"dealii-elasticity","name":...,"engine":"dealii","execution":"mpi","modules":["static_structural"],"description":"..."}, ...]}`, the registered backends in registration order (the first one supporting a module is its default) |
| `POST /api/studies` | a study document | `202` `{"id":"1","status":"queued"}`: the study is queued, poll `GET /api/studies/<id>`; `400` when the body is not a valid study; `503` while shutting down |
| `POST /api/studies?wait=1` | a study document | `200` the result document with an `id`, once the solve finished (the blocking form the Slint/web client uses); `400`/`503` as above |
| `GET /api/studies` | - | `200` `{"studies":[{"id":"1","status":"done"}, ...]}` in submission order |
| `GET /api/studies/<id>` | - | `200` `{"id":"1","status":"queued"}` or `{"id":"1","status":"running"}` while the job waits or runs, then the stored result document (`status` `done` or `failed`); `404` for an unknown id |
| `GET /api/studies/<id>/outputs/<index>` | - | `200` the `index`-th file of the result's `outputs` array as `application/octet-stream` (the VTU for contour display); `404` for an unknown id or index, or a file that disappeared; `409` while the study is queued or running |

A job goes through `queued -> running -> done | failed`; each transition
replaces the stored document, so a client polling `GET /api/studies/<id>` sees
the short job document until the result document appears. Only files listed in
`outputs` are served: the index selects one of them, no client-supplied path
reaches the file system.

The result document is the same shape the watcher writes, with `id` instead of
`study`:

```json
{
  "id": "1",
  "backend": "dealii-elasticity",
  "status": "done",
  "iterations": 8,
  "outputs": ["/tmp/fem-results/1.vtu"]
}
```

- A study that parses but fails to run (missing mesh, solver error) is not an
  HTTP error: the result document has `"status": "failed"` and an `error`
  field, like the watcher's `.study.failed.json` (`200` with `?wait=1`, and
  the polled document otherwise).
- Relative `mesh_path`s resolve against the sidecar's working directory, and
  `--output DIR` (default: the working directory) receives the solver output.
- Stored jobs and results live in memory for the life of the process.
- Solves are serialised and executed on the sidecar's main thread in
  submission order, because MPI may only be used from the thread that
  initialised it; the other endpoints stay responsive while a solve runs.

The SolidCraft Simulation workspace (`docs/tasks/simulation-workspace.md`)
uses the asynchronous form: it lists `/api/backends` for its solver dropdown,
submits with `POST /api/studies`, follows the job and downloads the VTU
outputs for contour display. The web build of the Slint UI uses the blocking
form: `RemoteFemService` posts the study with `?wait=1` and receives the
result document back through its submission callback (see
`ui/web/README.md`). The HTTP server, the native client of the UI service and
its test come from the vendored cpp-httplib (`third_party/httplib`).

## The plugin is not the solver

The plugin's whole job is to make the handoff: a reproducible STEP export and a
valid study document in a folder both programs can see. It is deliberately
small, because the sandbox gives it no way to do more:

- It cannot execute the solver (no process API).
- It cannot wait for a solve or show live solver state (one-shot invocation, no
  background execution; the panel/listener capabilities are for UI updates,
  not for starting jobs). The Simulation panel is static for the same reason:
  it lists the modules with their status and file convention, and the Results
  panel reads the result document the sidecar already wrote, but a call cannot
  observe a running solve.
- It cannot read the results back into the design without another command
  surface (importing a mesh or field would be a separate plugin with `file`
  grants, and SolidCraft's plugin surface has no viewport overlay for fields).

## What would require forking SolidCraft

Running the solver **directly from the SolidCraft UI** is not a plugin. It would
need one of:

1. **A native host command for process execution.** A fork could add, in
   `crates/engine`, a command that starts the sidecar and streams its status,
   plus a plugin permission and approval UI for it. That contradicts the current
   sandbox contract, which links no process API on purpose; a fork would own
   that security decision, its review screen and its cross-platform process
   handling.
2. **A built-in simulation integration.** The fork could ship the sidecar
   launcher as first-party UI (a Simulation workspace calling a configured
   solver path). That is not a plugin at all; it is an application feature and
   would live in SolidCraft's own crates.
3. **An external orchestrator instead of a fork.** Keep SolidCraft unmodified:
   drive it through its MCP server or control channel (`solidcraft-cli mcp`),
   export the design, run the solver, and push results back with ordinary
   commands. This is what the current design makes possible, at the cost of an
   external controller rather than buttons inside the app.

What does *not* need a fork: a host-drawn **Simulation panel** (`ui@0.1`) that
lists modules and their status, and the menu/ribbon entries this package
already provides. Those are plugin capabilities; starting the solver is not.
This package declares that panel (`fem-simulation`): the host draws it, its
module buttons run the same entries as the ribbon, and its Study form runs
`create-study`.

## Validation

The package was checked and tested with the SolidCraft CLI 0.57.0:

```text
$ solidcraft-cli plugin check fem-modules
fem-modules 0.1.0 (command plugin): no problems
entry   fem-modules.static-structural (command; fields: boundary_conditions, material, material_properties, mesh_path, solver_parameters, study_name)
... (one line per entry, including create-study with module and the study
     fields, workspace-enter / workspace-exit with workspace and
     refresh-results with result_path and study_name)

$ solidcraft-cli plugin test fem-modules
pass  acoustics, 397 ms
pass  cfd, 212 ms
pass  create-study-from-state (create-study), 236 ms
pass  create-study-stored (create-study), 148 ms
pass  create-study, 188 ms
pass  electromagnetics, 182 ms
pass  modal, 210 ms
pass  multiphysics, 161 ms
pass  optimization, 160 ms
pass  refresh-results, 154 ms
pass  result-invalid (refresh-results), 140 ms
pass  result-refresh (refresh-results), 186 ms
pass  static-structural, 187 ms
pass  thermal, 301 ms
pass  workspace-enter-malformed (workspace-enter), 128 ms
pass  workspace-enter-newer (workspace-enter), 167 ms
pass  workspace-enter-older (workspace-enter), 115 ms
pass  workspace-enter-roundtrip (workspace-enter), 163 ms
pass  workspace-enter-stored (workspace-enter), 139 ms
pass  workspace-enter, 148 ms
pass  workspace-exit, 181 ms
fem-modules 0.1.0: 21 passed, 0 failed, 0 skipped
```

`plugin check` validates the manifest, permissions, limits and the component's
WIT world and version. `plugin test` installs the package in a scratch folder -
which converts the panel's `describe` result and compares it with the manifest's
declarations - and executes every entry on the real host with its real limits:
each study case exports a box design to STEP, checks the written study file and
the storage state it saved, and the workspace cases run the enter hook against a
design with no saved state, one with a hand-written state, one the plugin itself
wrote, an older document, a newer data format and a malformed document. The
result cases seed the granted folder with a real result document and a broken
one, so `refresh-results` reads both. The study JSON was also read back with the
workbench's C++ `fem::study_from_json`, which accepted it and re-serialised the
same document.

Known limits of this integration:

- The plugin exports STEP only; the sidecar does the meshing. A study that
  needs a hand-made mesh can pass its relative path in `mesh_path`.
- The plugin's fields are free-text parameter maps, not a typed per-module
  form; the Study form carries the module, the study name and each map as text.
- The panel is static: the runtime gives a plugin no solver process to watch,
  so it shows the file convention and a ready status, not live job state. The
  Results panel reads the result document only when the user refreshes it, and
  the plugin has no directory listing: it reads the one file the user names.
- The panel's form fields run `create-study` through the host's panel action.
  The workspace state is saved in the design by a study run only: opening or
  leaving the workspace writes nothing, and a field edited but not committed to
  a study is not saved.
- The manifest schema of SolidCraft 0.57.0 accepts `initially_visible` and a
  `controls` widget, but the runtime `ui` interface it executes is the older
  four-field `panel-spec` with a `progress` widget. Declaring the newer shape
  makes every plugin call fail (`expected record of 4 fields, found 5 fields`),
  so the package follows the runtime interface.
- The sidecar is not in this repository; only the handoff and its contract are.
