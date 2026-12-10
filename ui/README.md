# Slint UI

The desktop shell is written with [Slint](https://slint.dev) through its C++ API.
The same `.slint` code targets macOS, Windows and the web.

## Layout

```
ui/
  fem_ui.slint              main window: toolbar, tree, schematic, details, log
  theme.slint               colours and spacing
  components/
    module_toolbox.slint    module list grouped by category, with status badges
    project_tree.slint      flattened Project -> studies -> workflow steps tree
    schematic.slint         step cards of the active study
    viewport.slint          generic viewport placeholder (grid + axis triad)
    details_panel.slint     details of the selected node, plus result widgets
    log_panel.slint         message log
    status_bar.slint        status and active module
    tool_button.slint       flat toolbar button
  fem_service.h             backend interface, no deal.II dependency
  fem_service_factory.h     make_fem_service() seam between main.cc and a backend
  fem_service_factory_stub.cc   stub factory compiled into fem_ui on desktop
  fem_service_factory_web.cc    web factory compiled into fem_ui under Emscripten
  fem_service_factory_local.cc  deal.II factory compiled into fem_ui_local
  stub_fem_service.h/.cc    status-only backend used until the solver lands
  remote_fem_service.h/.cc  web backend: forwards studies to fem_sidecar over HTTP
  local_fem_service.h/.cc   deal.II-backed backend (mesh metadata + linear elasticity)
  job_runner.h/.cc          worker thread + UI-thread completion posting
  main.cc                   C++ entry point: project model -> window, callbacks -> FemService
  test_stub_fem_service.cc  contract test for the stub
  test_remote_fem_service.cc  document and HTTP transport test for the remote service
  web/                      Emscripten page and build notes
```

The result summary reader (`<fem/results/result_summary.h>`) lives in
`src/results` so the workbench API and the UI share one parser;
`ui/test_result_summary.cc` still covers it (label `ui`).

The layout and the project model are described in `docs/ansys-ui.md`.

## Build

Slint is installed with Homebrew on macOS:

```sh
brew install slint-cpp slint-compiler
```

Then:

```sh
cmake -S . -B build -DFEM_WITH_DEALII=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build --target fem_ui --parallel
./build/ui/fem_ui
```

`fem_ui` is the stub build: Slint only, no deal.II. The `fem_ui_local`
executable (real solver) is only generated when both Slint and deal.II are
found; see "Combined Slint + deal.II build" below.

Tests (contracts plus the stub service):

```sh
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

If Slint is not found, CMake falls back to `FetchContent`, which clones the
Slint repository and builds the C++ API. This needs Rust and takes much longer.

The Slint source is compiled for language edition 1.19
(`slint_target_sources(fem_ui fem_ui.slint EDITION 1.19)`), so behaviour changes
up to 1.19 apply and the compiler stops asking which edition to use.

## Backend

`main.cc` talks to the abstract `FemService` (`ui/fem_service.h`):
`open_step()`, `select_module()`, `generate_mesh()`, `run_solver()` and
`status()`. The interface has no deal.II dependency, which keeps the UI
buildable without the solver.

The concrete backend is chosen by `make_fem_service()`
(`ui/fem_service_factory.h`), not hard-coded in `main.cc`. Each executable
compiles exactly one factory source next to `main.cc`, so the same UI code runs
on every backend:

- `fem_ui` compiles `fem_service_factory_stub.cc` and gets `StubFemService`,
  which only updates the status bar; the Open STEP, Mesh and Solve buttons
  therefore report what they would do.
- `fem_ui_local` compiles `fem_service_factory_local.cc` and gets
  `LocalFemService` (`ui/local_fem_service.h`), the deal.II-backed
  implementation: it checks the mesh file, reports its Gmsh metadata through
  `fem::read_msh_meta`, and solves the plate with `fem::LinearElasticity<3>`
  (fixed bottom, 100 MPa traction on top). STEP tessellation and the real Gmsh
  invocation are documented follow-ups; until then the service reads an
  existing `.msh` file and says so in the status message.
- The web build of `fem_ui` (Emscripten) compiles
  `fem_service_factory_web.cc` and gets `RemoteFemService`
  (`ui/remote_fem_service.h`), which forwards the study to a `fem_sidecar`
  running the solver over HTTP. In the WASM build the request is an
  asynchronous `fetch`; on native builds the same class uses the vendored
  cpp-httplib client, so the contract test drives it against a fake sidecar
  without a browser.

Calls are synchronous, so the service must return quickly; the solver runs on
a `JobRunner` worker thread and reports progress, as described in
`docs/adr/0004-slint-ui.md`.

`ui/CMakeLists.txt` compiles the Slint sources once into the `fem_ui_views`
library, which both executables link. `LocalFemService` itself is built as
`fem_ui_local_service` by the deal.II block of the root `CMakeLists.txt`, with
`tests/test_local_fem_service.cc` (label `ui`); the container path
(`scripts/dealii-container.sh`) still tests it without Slint.

### Combined Slint + deal.II build

`fem_ui_local` needs both toolchains in one environment. No stock environment
has them: the deal.II Docker image does not contain Slint, and on macOS Slint
is installed natively (Homebrew) while deal.II is only available in Docker.
`ui/CMakeLists.txt` therefore adds the `fem_ui_local` target only when the
`fem_ui_local_service` target from the deal.II block exists and Slint has been
found or fetched.

`docker/Dockerfile.ui-local` is a draft image for that environment: it starts
from `dealii/dealii` and adds a Rust toolchain, so the existing `FetchContent`
fallback in `ui/CMakeLists.txt` can build Slint from source. **The combined
build is untested**: the image has never been built end to end and the
`fem_ui_local` link has not been run with real deal.II, because both take very
long. The native stub build and its tests are the tested path; treat the draft
as a starting point and expect package or version tweaks on the first run.

## Background jobs

`JobRunner` (`ui/job_runner.h`) owns one worker thread and runs one job at a
time. Mesh and solver actions are submitted to it from `main.cc`:

- the window's `busy` property is set before `submit()` and cleared in the
  completion callback, so the UI shows a running job and ignores new actions
  while one is in flight;
- `on_finished` is posted back through an injected
  `std::function<void(std::function<void()>)>`; the default uses
  `slint::invoke_from_event_loop`, so status and busy updates always touch the
  window from the UI thread;
- `submit()` returns `false` instead of queueing a second job while one runs;
- the destructor stops the worker and joins it. No thread is detached, and a
  running job is allowed to finish before shutdown.

The default Emscripten build has no pthreads and `std::thread` cannot start
there, so under Emscripten without `__EMSCRIPTEN_PTHREADS__` the runner skips
the worker and runs jobs inline on the caller, still posting `on_finished`
through the same `Post` function. The busy-flag contract above is unchanged.

Open STEP stays synchronous on the UI thread because it is cheap, and it is
ignored while a job is in flight so the worker never races with the UI for the
service. `tests/test_job_runner.cc` injects its own post function (a queue
drained on the test's main thread) so it covers the runner without a Slint
event loop.

## Modules

`ModuleToolbox` (`ui/components/module_toolbox.slint`) is the module selector. It
renders the whole of `fem::module_catalog()`
(`include/fem/modules/module_catalog.h`) as a compact vertical list: static
structural, modal, thermal, CFD, electromagnetics, acoustics, multiphysics and
optimization. Entries are grouped by category with a header per category, and
each row carries a status badge — only static structural is a prototype, the
rest are planned. The active module is highlighted.

The toolbox receives a `[ModuleEntry]` model built in `main.cc` from the
catalogue (`name`, `category`, `status`) and emits `module-selected(name)`.
Selecting a module updates the toolbar label, tells the `FemService` which
module is active and picks the module used by the next **New study**. Grouping
relies on catalogue order: a category must stay in one contiguous run, which
`tests/test_module_catalog.cc` enforces.

## Project model

`fem::Project` (`include/fem/project/project.h`, `src/project/project.cc`) is the
pure C++ document behind the window; it does not depend on Slint.

- `StudyEntry` holds a generated id (`study-1`, ...), a unique user-facing name,
  the `ModuleId` and the serialisable `fem::Study` payload.
- `Project` owns the study list and the active study id. `add_study()` rejects
  empty or duplicate names, `remove_study()` moves the active id to the first
  remaining study, `find_study()` looks up by id and `set_active_study()`
  validates the id.
- `to_json()` / `from_json()` use the workbench JSON reader (`fem/io/json.h`).
  Reading validates unique ids and names, non-empty names, known module ids and
  an active id that matches a study.

`main.cc` rebuilds the Slint models from the project after every mutation, so
the project is the single source of truth for the window: toolbar name, project
tree, schematic cards, details fields and log lines all come from it.
`tests/test_project.cc` covers the API, validation and JSON round-trips (label
`contracts`). The document format and the UI mapping are in `docs/ansys-ui.md`.

## Details panel editors

The right-hand panel edits the active study as well as showing it:

- **Geometry / Mesh** step: mesh file `LineEdit` and **Set mesh file**; the
  path is persisted on the study (`study.mesh_path`).
- **Materials** step: material group and properties `LineEdit`s with
  **Apply material** and **Remove material**.
- **Boundary conditions** step: boundary name and condition `LineEdit`s with
  **Apply boundary** and **Remove boundary**. No boundary name is hard-coded:
  the editor is prefilled from the study's own map.
- **Solver** step: degree and tolerance `LineEdit`s with
  **Apply solver parameters**.

The callbacks mutate the active study through `fem/project/study_edit.h`
(`src/project/study_edit.cc`, library `fem_study_edit`) and then rebuild the
tree and the details fields from the project, so every edit is visible
immediately. `set_material()` validates the `domain` solver material through
`MaterialCard`: values with a unit are converted, bare numbers are only
range-checked (the solver vocabulary fixes the unit) and physical constraints
such as a positive Young's modulus or a Poisson ratio in (-1, 0.5) are
enforced. Every helper rejects an unknown study id and an empty name or value.
`tests/test_study_edit.cc` covers the helpers (label `contracts`).

## Toolbar actions

- **New study** adds a study for the module selected in the toolbox and selects
  it.
- **Open STEP** asks the `FemService` to load a STEP file. There is no file
  picker yet: the file is the optional first command-line argument
  (`./build/ui/fem_ui model.step`), and the action reports when none was given.
- **Mesh** and **Solve** run `generate_mesh()` / `run_solver()` on the
  `JobRunner` worker thread.

The tree and the schematic are navigable: selecting a study makes it active,
and selecting a workflow step opens the matching details section.

## Results panel

The Results step of the details panel shows the outcome of a solved study. The
`fem_sidecar` writes `<study>.result.json` (`apps/fem_sidecar/main.cc`) with the
study path, backend id, status (`done`/`failed`), an optional iteration count,
the output files and, on failure, an error message.

`fem/results/result_summary.h` reads that document with the workbench JSON
reader (`fem/io/json.h`): `fem::result_summary_from_json(std::istream&)` and
`fem::result_summary_from_file(path)`. Malformed JSON, a missing required field
(`study`, `backend`, `status`, `outputs`) and wrong field types are rejected
with a `std::runtime_error`; `iterations` and `error` are optional.

The panel has a path `LineEdit`, a **Load results** button and read-only fields
for backend, status, iterations, the output file list and the error. The
`load-results` callback in `main.cc` reads the file on the UI thread (it is
small) and pushes the values into the window's `result-*` properties; a parse
error is shown in the panel, the log and the status bar.
`tests/data/result.json` (done) and `tests/data/result_failed.json` (failed) are
the fixtures; `ui/test_result_summary.cc` covers both plus malformed JSON,
missing fields and wrong types (label `ui`).

The Results step also carries the sidecar submission flow: a mesh-file
`LineEdit` (written into the active study), a **Submit study** button that POSTs
the active project study through `FemService::submit_study`, and the same
`result-*` fields showing the response (`pending` -> `running` -> `done` or
`failed`). The transport callback is never allowed to touch the window: it is
posted with `slint::invoke_from_event_loop`. The async contract and the browser
caveats are in `ui/web/README.md`.

## Platform strategy

- **macOS / Windows**: Slint UI and the deal.II solver in the same process. The
  solver is a local `FemService`.
- **Web**: the Slint UI compiles to WebAssembly. The deal.II solver does not run
  in the browser; the web build talks to a remote `FemService` over HTTP.

## Web build

`FEM_BUILD_WEB` is `OFF` by default. Configuring it with a native compiler stops
with an explicit error rather than failing later at link time.

```sh
emcmake cmake -S . -B build-web -GNinja \
  -DCMAKE_BUILD_TYPE=Release -DFEM_WITH_DEALII=OFF -DFEM_BUILD_WEB=ON
cmake --build build-web --target fem_ui
```

The build emits `fem_ui.js`, `fem_ui.wasm` and a copy of `web/index.html` into
`build-web/ui/`. See `ui/web/README.md` for prerequisites (Emscripten SDK, the
Rust `wasm32-unknown-emscripten` target), the exact serving command and the
known caveats.
