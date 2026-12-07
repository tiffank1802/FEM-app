# Slint UI

The desktop shell is written with [Slint](https://slint.dev) through its C++ API.
The same `.slint` code targets macOS, Windows and the web.

## Layout

```
ui/
  fem_ui.slint              main window
  theme.slint               colours and spacing
  components/
    sidebar.slint           workflow navigation
    viewport.slint          stylised 3D viewport placeholder
    properties_panel.slint  per-step settings
    status_bar.slint        status and backend
    tool_button.slint       flat toolbar button
  fem_service.h             backend interface, no deal.II dependency
  stub_fem_service.h/.cc    status-only backend used until the solver lands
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
Open STEP, Mesh and Run buttons therefore report what they would do. A
deal.II-backed `LocalFemService` replaces the stub once the solver worktree
lands. Calls are synchronous, so the service must return quickly; the real
solver moves to a worker thread and reports progress, as described in
`docs/adr/0004-slint-ui.md`.

## Modules

The module selector is populated from `fem::module_catalog()`
(`include/fem/modules/module_catalog.h`): static structural, modal, thermal,
CFD, electromagnetics, acoustics, multiphysics and optimization. Selecting a
module replaces the workflow steps in the sidebar and updates the module
status in the properties panel. Only static structural is a prototype; the
others are planned.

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
