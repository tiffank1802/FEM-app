# Web build

The Slint UI can be cross-compiled to WebAssembly with Emscripten and served as
a static page. The `.slint` files and `main.cc` are shared with the desktop
build; only the toolchain and the service implementation differ.

Verified with Emscripten 7.0.2 (Homebrew), Rust 1.97.1, CMake 4.5 and Slint
1.19.1 built from source: `fem_ui.js` and `fem_ui.wasm` are produced and served.
The page has not been opened in a browser from this environment (no browser was
available), so rendering is untested; the build and the asset serving are.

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

## Backend

The web build compiles `fem_service_factory_web.cc`, which returns
`RemoteFemService` (`ui/remote_fem_service.h`). The browser cannot run the
deal.II solver, so the service forwards the study to a `fem_sidecar` running
the solver (on the same machine or any reachable host):

- `open_step(path)` records the mesh path and `select_module(id)` the module;
  `run_solver()` POSTs the study document to `/api/studies` and reads the
  result document back. `generate_mesh()` does not call the server: the
  sidecar does not mesh STEP, so open an existing `.msh` file.
- The POST is an asynchronous `fetch` issued through `EM_ASM` (the HTTP bridge
  exists only in the WASM build). `run_solver()` returns immediately; the
  status bar shows the request status and, on the next status read, the
  response summary. The UI gets no event when the response arrives (the job has
  already completed), and the Results panel still reads result files, not API
  responses: feeding the response back into the UI is a follow-up.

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
