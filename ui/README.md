# Slint UI

The desktop shell is written with [Slint](https://slint.dev) through its C++ API.
The same `.slint` code targets macOS, Windows and the web.

## Layout

```
ui/
  fem_ui.slint              main window
  theme.slint               colours and spacing
  components/
    module_toolbox.slint    module list grouped by category, with status badges
    cad_panel.slint         Geometry-step CAD source and actions
    sidebar.slint           workflow navigation
    viewport.slint          stylised 3D viewport placeholder
    properties_panel.slint  per-step settings
    status_bar.slint        status and backend
    tool_button.slint       flat toolbar button
  fem_service.h             backend interface, no deal.II dependency
  stub_fem_service.h/.cc    status-only backend used until the solver lands
  local_fem_service.h/.cc   deal.II-backed backend (mesh metadata + linear elasticity)
  job_runner.h/.cc          worker thread + UI-thread completion posting
  main.cc                   C++ entry point, wires callbacks to a FemService
  test_stub_fem_service.cc  contract test for the stub
  web/                      Emscripten page and build notes
```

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

Today it is backed by `StubFemService`, which only updates the status bar; the
Open STEP, Mesh and Run buttons therefore report what they would do. Calls are
synchronous, so the service must return quickly; the real solver moves to a
worker thread and reports progress, as described in
`docs/adr/0004-slint-ui.md`.

`LocalFemService` (`ui/local_fem_service.h`) is the deal.II-backed
implementation: it checks the mesh file, reports its Gmsh metadata through
`fem::read_msh_meta`, and solves the plate with `fem::LinearElasticity<3>`
(fixed bottom, 100 MPa traction on top). STEP tessellation and the real Gmsh
invocation are documented follow-ups; until then the service reads an existing
`.msh` file and says so in the status message. It is built as the
`fem_ui_local_service` library from the deal.II block of the root
`CMakeLists.txt`, with `tests/test_local_fem_service.cc` (label `ui`).

Linking it into the Slint executable is the remaining step: the final
`fem_ui_local` executable needs an environment that has both Slint and deal.II,
which is not available yet. Until then `fem_ui` keeps using the stub, and the
service is built and tested through the deal.II container
(`scripts/dealii-container.sh`).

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
Selecting a module replaces the workflow steps in the sidebar, resets the step
to Geometry, updates the module name and status in the toolbar and properties
panel, and tells the `FemService` which module is active. Grouping relies on
catalogue order: a category must stay in one contiguous run, which
`tests/test_module_catalog.cc` enforces.

The left column of the window is the navigator: modules on top (the list
scrolls when the catalogue grows past the fixed column height), workflow steps
below. The window has no module ComboBox any more, so the toolbox is the single
source of module selection.

## CAD panel

`CadPanel` (`ui/components/cad_panel.slint`) is shown above the viewport while
the Geometry step is active. It names the CAD source
(`fixtures/cad/plate.step`, 100 × 60 × 10 mm, one body), the exchange format
(SolidCraft → STEP AP242) and offers two actions:

- **Open STEP** calls the existing `open-step` callback, which asks the
  `FemService` to load the file and reports the outcome in the status bar.
- **Edit in SolidCraft** is a stub: it sets a note in the panel and reports in
  the status bar that the CAD integration is not wired yet. Launching a CAD
  editor is a desktop integration rather than a solver call, so it is not part
  of `FemService`.

The coverage study is `docs/ansys-coverage.md`; the scope decision is
`docs/adr/0006-modular-workbench.md`.

## Platform strategy

- **macOS / Windows**: Slint UI and the deal.II solver in the same process. The
  solver is a local `FemService`.
- **Web**: the Slint UI compiles to WebAssembly. The deal.II solver does not run
  in the browser; the web build talks to a remote `FemService` over HTTP.

## Web build

`FEM_BUILD_WEB` is `OFF` by default. It is a placeholder: Emscripten is not
installed yet, so the target has never been built. Configuring with
`-DFEM_BUILD_WEB=ON` and a native compiler stops with an explicit error rather
than failing later at link time.

```sh
emcmake cmake -S . -B build-web -GNinja \
  -DCMAKE_BUILD_TYPE=Release -DFEM_WITH_DEALII=OFF -DFEM_BUILD_WEB=ON
cmake --build build-web --target fem_ui
```

The build emits `fem_ui.js`, `fem_ui.wasm` and a copy of `web/index.html` into
`build-web/ui/`. See `ui/web/README.md` for prerequisites (Emscripten SDK, the
Rust `wasm32-unknown-emscripten` target) and for serving the page locally. The
desktop target is the current deliverable; the remote service is the next step.
