# Web build

The Slint UI can be cross-compiled to WebAssembly with Emscripten and served as
a static page. The `.slint` files and `main.cc` are shared with the desktop
build; only the toolchain and the service implementation differ.

Verified with Emscripten 7.0.2 (Homebrew), Rust 1.97.1, CMake 4.5 and Slint
1.19.1 built from source: `fem_ui.js` and `fem_ui.wasm` are produced and served.
The page has since been opened in headless Chromium (Playwright, WebGL 2 via
SwiftShader): the Slint window boots, renders at a non-zero size and logs no
console or page errors. `scripts/test_web_ui.mjs` automates that check.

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

The first build takes several minutes: Cargo compiles Slint and its
dependencies for `wasm32-unknown-emscripten` (about 6 minutes on an M-series
Mac). Later builds are incremental.

With `-DFEM_BUILD_WEB=ON` but a native compiler, configuration stops with an
error instead of producing a broken binary. Do not pass `-fexceptions` or
`-fwasm-exceptions` yourself: Slint adds `-fwasm-exceptions`, and `run()` hands
control to the browser through a JavaScript exception, so C++ destructors must
not tear the window down on the way out.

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
opens `index.html` in headless Chromium, waits for the WASM app to boot,
asserts there are no console errors or page errors, asserts the Slint canvas
exists with a non-zero size, and writes a screenshot to
`build-web/web-test-artifacts/fem-ui.png`.

```sh
npm install --prefix tooling/web-test
npx --prefix tooling/web-test playwright install chromium
node scripts/test_web_ui.mjs
```

With a system Chrome instead of the Playwright download, skip the second
command and run `PLAYWRIGHT_CHANNEL=chrome node scripts/test_web_ui.mjs`.

Environment overrides: `FEM_WEB_BUILD_DIR` (default `build-web/ui`),
`FEM_WEB_ARTIFACT_DIR` (default `build-web/web-test-artifacts`),
`FEM_WEB_BOOT_TIMEOUT_MS` (default `120000`), `CHROME_PATH`,
`PLAYWRIGHT_CHANNEL` and `CDP_ENDPOINT`.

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
  sidecar requests) are not exercised.
- **Serve over HTTP.** Browsers refuse `file://` pages, and `fetch` from one
  needs the page on an origin: use the `python3 -m http.server` command above.
- **The sidecar must be running.** There is no retry: a failed fetch is
  reported as `failed` with the transport error in the Results panel and the
  log.
- **No live solver progress.** `POST /api/studies` answers only after the
  solve finished, so the panel shows `running` for the whole solve and then
  `done`/`failed`; it cannot stream iterations.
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
