# Web build

The Slint UI can be cross-compiled to WebAssembly with Emscripten and served as
a static page. The `.slint` files and `main.cc` are shared with the desktop
build; only the toolchain and the service implementation differ.

Verified with Emscripten 7.0.2 (Homebrew), Rust 1.97.1, CMake 4.5 and Slint
1.19.1 built from source: `fem_ui.js` and `fem_ui.wasm` are produced and served.
The page has since been opened in headless Chromium (Playwright, WebGL 2 via
SwiftShader): the Slint window boots, renders at a non-zero size and logs no
console or page errors. `scripts/test_web_ui.mjs` automates that check and, when
the build exports its test hooks, also drives a study submission against a fake
sidecar (or a real one, see [Real sidecar mode](#real-sidecar-mode)) and reads
the result back from the UI (see
[Headless browser test](#headless-browser-test)).

## Prerequisites

- [Emscripten SDK](https://emscripten.org/docs/getting_started/downloads.html)
  (`emcmake` and `emcc` on `PATH`).
- Rust with the Emscripten target:

  ```sh
  rustup target add wasm32-unknown-emscripten
  ```

  Slint is built from source for Wasm; a prebuilt native Slint is not usable.
- CMake 3.21 or newer. Ninja is optional: use any generator you have.

Homebrew's `slint-cpp` package ships native libraries only. When the toolchain
is Emscripten, `ui/CMakeLists.txt` skips `find_package(Slint)` and uses the
`FetchContent` fallback, which compiles Slint for `wasm32-unknown-emscripten`.
The native `slint-compiler` (Homebrew, same 1.19.1 release) is reused to compile
the `.slint` files, so the fetched tree does not also cross-build a compiler.

## Build

From the repository root:

```sh
emcmake cmake -S . -B build-web -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DFEM_WITH_DEALII=OFF \
  -DFEM_BUILD_WEB=ON
cmake --build build-web --target fem_ui
```

Without Ninja, drop `-G Ninja` (the default Makefiles generator works too).

For the browser test that drives a study submission, also pass
`-DFEM_BUILD_WEB_TEST_HOOKS=ON`: it exports the small JS hooks described below.
The hooks are off by default and only exist in the web build.

The first build takes several minutes: Cargo compiles Slint and its
dependencies for `wasm32-unknown-emscripten` (about 6 minutes on an M-series
Mac). Later builds are incremental.

With `-DFEM_BUILD_WEB=ON` but a native compiler, configuration stops with an
error instead of producing a broken binary. Do not pass `-fexceptions` or
`-fwasm-exceptions` yourself: Slint adds `-fwasm-exceptions` to the link, and
`ui/CMakeLists.txt` adds it at compile time to the one target that needs it
(`fem_ui_service`, whose response parser catches JSON errors). `main.cc`
deliberately keeps no unwind tables: `run()` hands control to the browser
through a JavaScript exception, and if that exception could unwind `main()`,
the UI state (window, project, service) would be destroyed while the page keeps
running.

## Run

The build writes `fem_ui.js`, `fem_ui.wasm` and a copy of `index.html` to
`build-web/ui/`. Browsers refuse `file://` pages, so serve the directory:

```sh
python3 -m http.server -d build-web/ui 8000
```

Then open <http://localhost:8000/>. `index.html` provides the
`<canvas id="canvas">` that Slint renders into and loads `fem_ui.js`.

A quick check without a browser:

```sh
curl -sI http://localhost:8000/fem_ui.wasm   # 200, application/wasm
```

Override the renderer (default: FemtoVG on WebGL 2) with the software renderer
by adding `ENV.SLINT_BACKEND = "emscripten-software"` to the module's `preRun`
hook, or drop FemtoVG from the build with
`-DSLINT_FEATURE_RENDERER_FEMTOVG=OFF`.

## Headless browser test

`scripts/test_web_ui.mjs` serves `build-web/ui/` on an ephemeral local port,
starts a fake sidecar (`scripts/fake_sidecar.py`), opens `index.html` in
headless Chromium, waits for the WASM app to boot, asserts there are no console
errors or page errors, asserts the Slint canvas matches the CSS box, and writes
screenshots to `build-web/web-test-artifacts/`.

```sh
npm install --prefix tooling/web-test
npx --prefix tooling/web-test playwright install chromium
node scripts/test_web_ui.mjs
```

With a system Chrome instead of the Playwright download, skip the second
command and run `PLAYWRIGHT_CHANNEL=chrome node scripts/test_web_ui.mjs`.

Environment overrides: `FEM_WEB_BUILD_DIR` (default `build-web/ui`),
`FEM_WEB_ARTIFACT_DIR` (default `build-web/web-test-artifacts`),
`FEM_WEB_BOOT_TIMEOUT_MS` (default `120000`), `FEM_WEB_SUBMIT_TIMEOUT_MS`
(default `30000`, or `300000` in real-sidecar mode), `FEM_WEB_REAL_SIDECAR`
(see [Real sidecar mode](#real-sidecar-mode)), `CHROME_PATH`,
`PLAYWRIGHT_CHANNEL`, `CDP_ENDPOINT` and `PYTHON` (the interpreter running the
fake sidecar, default `python3`).

`CDP_ENDPOINT` connects to an already running Chrome instead of launching one,
for sandboxes that forbid starting a browser process. In the Carter agent
sandbox, Chromium aborts at startup (SIGABRT, exit 134) before it creates its
profile directory when it is spawned by the agent shell, while a Chrome started
from the user session works:

```sh
open -na "/Applications/Google Chrome.app" --args --headless \
  --remote-debugging-port=9222 --user-data-dir="$TMPDIR/fem-chrome" about:blank
CDP_ENDPOINT=http://127.0.0.1:9222 node scripts/test_web_ui.mjs
```

That setup passes: canvas 1360x860 px backed by
`WebGL 2.0 (OpenGL ES 3.0 Chromium)`, no console errors and no page errors.
`Module.calledRun` stays `false` by design: Slint's `run()` hands control back
to the browser by throwing, so Emscripten never reaches its post-`main`
bookkeeping.

### Study submission scenario

When the build exports the web test hooks
(`-DFEM_BUILD_WEB_TEST_HOOKS=ON`), the test also proves the asynchronous
sidecar result reaches the UI:

1. The fake sidecar implements the three routes the web UI uses from
   `fem_sidecar --http` (`GET /api/health`, `POST /api/studies?wait=1`,
   `GET /api/studies/<id>`) with the same CORS headers and preflight answer,
   and returns a fixed result document
   (`backend: fake-elasticity`, `status: done`, `iterations: 7`, one output).
   The page gets its origin through `window.femApiBaseUrl`, injected before the
   module starts.
2. The test selects the Results step, sets the mesh file, seeds the material,
   boundary conditions and solver parameters a loaded project would carry (the
   browser test cannot type into the details panel editors) and submits.
3. It waits until the `fetch` promise, `fem_remote_deliver()`,
   `slint::invoke_from_event_loop` and the posted UI update have run, then
   asserts the Results panel shows backend, status, iterations and outputs from
   the fake sidecar, that `busy` is cleared, and that the POST body carried the
   study document.
4. It then aborts the sidecar requests at the network layer and submits again:
   the fetch rejection must surface as `failed` with the transport error in the
   panel, and clear `busy`.

The assertions read the window properties through a `Module.femTestResult()`
hook and drive the Slint callbacks through `Module._fem_test_*()` hooks. Slint
draws into a canvas and the web build exposes neither a DOM nor an accessibility
tree, so a widget cannot be clicked or its text read back from the page; the
hooks call exactly the callbacks the widgets emit (`node-selected`,
`mesh-path-set`, `submit-study`) and read the same `result-*` properties the
panel renders. Only canvas hit-testing is bypassed.

### Real sidecar mode

Set `FEM_WEB_REAL_SIDECAR` to the base URL of a running `fem_sidecar` (with
deal.II, for example the Docker image, with the repository mounted as `/work`)
and the same submission scenario runs against the real solver instead of the
fake one:

```sh
FEM_WEB_REAL_SIDECAR=http://127.0.0.1:8080 \
  CDP_ENDPOINT=http://127.0.0.1:9222 node scripts/test_web_ui.mjs
```

The script first checks `GET <url>/api/health`; when the sidecar is not
reachable or not healthy it prints a clear message and exits 0 (a skip), so it
can run in CI without a solver. Otherwise it points the page at that origin,
submits the seeded static-structural study with mesh
`fixtures/3d/plate_from_step.msh` (resolved by the sidecar, so the file must
exist in its working directory), and waits for the real result. It asserts the
Results panel shows backend `dealii-elasticity`, status `done`, a positive CG
iteration count, no error and no busy flag, and that the page logged no console
or page errors. The real solve is slower than the fake answer, so the submit
timeout defaults to five minutes in this mode. Screenshots are written to
`fem-ui-real.png` and `fem-ui-real-submit-failed.png`.

What remains untested in the browser:

- Canvas hit-testing itself: no mouse or keyboard event reaches the widgets,
  and the painted pixels are not compared with a reference.
- Real `fem_sidecar`/deal.II solves unless `FEM_WEB_REAL_SIDECAR` is set: the
  default run uses the fake sidecar and its fixed result.
- HTTP error responses (400 for a rejected study, 404 for an unknown id) in the
  browser: the native `ui.remote_fem_service` test covers them, and the
  browser test covers the network-rejection path.
- The `GET /api/studies/<id>` route from the UI: the web service does not poll
  stored results; the browser test only checks the fake's route directly.
- Line edit input, file dialogs and anything that needs a real user gesture.

## Backend

The web build compiles `fem_service_factory_web.cc`, which returns
`RemoteFemService` (`ui/remote_fem_service.h`). The browser cannot run the
deal.II solver, so the service forwards the study to a `fem_sidecar` running
the solver (on the same machine or any reachable host):

- `open_step(path)` records the mesh path and `select_module(id)` the module;
  `run_solver()` POSTs that selection to `/api/studies`.
- The **Submit study** button in the Results details panel POSTs the active
  project study (mesh, materials, boundary conditions, solver parameters)
  through `FemService::submit_study`, so the sidecar receives exactly the
  document the project holds.
- `generate_mesh()` does not call the server: the sidecar does not mesh STEP,
  so open an existing `.msh` file.

### The async contract

`submit_study()` reports progress through a `StudySubmissionCallback` whose
`state` walks `pending` (the UI queued the request) -> `running` (the request
was handed to the transport) -> `done` or `failed`:

- The POST is an asynchronous `fetch` issued through `EM_JS` (the HTTP bridge
  exists only in the WASM build). `submit_study()` returns immediately; in the
  web build `std::thread` is not available, so the request is not offloaded to
  a worker either.
- When the promise settles, the JS callback stores the response body on
  `Module.femRemoteResponse` and calls the exported `fem_remote_deliver()`.
  That C++ function parses the response (HTTP status, `id`, `backend`,
  `status`, `iterations`, `outputs`, `error`) and invokes the submission
  callback.
- The fetch callback runs outside Slint's event loop. It must never touch the
  window: `ui/main.cc` only posts the update with
  `slint::invoke_from_event_loop`, which then updates the status bar and the
  `result-*` properties of the Results panel on the UI thread.
- A response that arrives after the selection was reset is dropped; the
  service tracks the request in flight.
- Native builds (the test) use the vendored cpp-httplib client instead of
  `fetch`. The callback then runs synchronously on the calling thread, but the
  UI still posts it, so the contract is the same.

Start the solver before the page, for example:

```sh
./build-dealii/apps/fem_sidecar --http 8080 --output /tmp/fem-results
```

The base URL defaults to `http://127.0.0.1:8080`. Override it before the module
starts, in `index.html`:

```html
<script>window.femApiBaseUrl = "http://192.168.1.10:8080";</script>
```

or set the `FEM_API_BASE_URL` environment variable. The sidecar binds
127.0.0.1 and answers CORS preflights, so a page served from another local port
can call it. The API contract is documented in `docs/solidcraft-integration.md`
and in `fem_sidecar --help`; the sidecar uses the vendored cpp-httplib
(`third_party/httplib`).

### Browser runtime caveats

- **Rendering is verified headlessly only.** The browser test checks boot, the
  canvas size and the absence of console/page errors; it does not compare the
  painted pixels to a reference, and desktop-only interactions (file dialogs,
  line edit input) are not exercised. Sidecar requests are exercised against
  the fake sidecar unless `FEM_WEB_REAL_SIDECAR` points the test at a real one.
- **Serve over HTTP.** Browsers refuse `file://` pages, and `fetch` from one
  needs the page on an origin: use the `python3 -m http.server` command above.
- **The sidecar must be running.** There is no retry: a failed fetch is
  reported as `failed` with the transport error in the Results panel and the
  log.
- **No live solver progress.** The service posts with `?wait=1`, so
  `POST /api/studies` answers only after the solve finished: the panel shows
  `running` for the whole solve and then `done`/`failed`; it cannot stream
  iterations. (The sidecar also offers an asynchronous job API, `202` plus
  polling, which this client does not use; see
  `docs/solidcraft-integration.md`.)
- **Output paths are sidecar paths.** The `outputs` list is what the native
  solver wrote, so it is not necessarily reachable from the browser.
- **One window, no interpreter, no copy/paste or IME** (Slint-on-the-web
  limits), described at the end of this file.

The default Emscripten build has no pthreads, so `std::thread` cannot start.
`JobRunner` detects that at compile time and runs submitted jobs inline on the
caller, still posting the completion through `slint::invoke_from_event_loop`.
Mesh and solver buttons therefore stay responsive, but a long job would block
the UI thread; a threaded build (`-pthread`) additionally needs
`SharedArrayBuffer`, i.e. a server that sends the
`Cross-Origin-Opener-Policy: same-origin` and
`Cross-Origin-Embedder-Policy: require-corp` headers, which
`python3 -m http.server` does not.

Known Slint-on-the-web limits: one window, no interpreter, no copy/paste or IME
support, and no accessibility tree.
