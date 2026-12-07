# Web build

The Slint UI can be cross-compiled to WebAssembly with Emscripten and served as
a static page. The `.slint` files and `main.cc` are shared with the desktop
build; only the toolchain and the service implementation differ.

This target is **not validated yet**: Emscripten is not installed on the
development machines, so `FEM_BUILD_WEB` defaults to `OFF` and the desktop
build is unaffected. The steps below follow the Slint 1.19 documentation for
C++ on the web.

## Prerequisites

- [Emscripten SDK](https://emscripten.org/docs/getting_started/downloads.html)
  (`emcmake` and `emcc` on `PATH`).
- Rust with the Emscripten target: `rustup target add wasm32-unknown-emscripten`.
  Slint is built from source for Wasm; a prebuilt native Slint is not usable.
- CMake 3.21 or newer, optionally Ninja.

Homebrew's `slint-cpp` package ships native libraries only. When the toolchain
is Emscripten, `ui/CMakeLists.txt` skips `find_package(Slint)` and uses the
`FetchContent` fallback, which compiles Slint for `wasm32-unknown-emscripten`.

## Build

```sh
emcmake cmake -S . -B build-web -GNinja \
  -DCMAKE_BUILD_TYPE=Release \
  -DFEM_WITH_DEALII=OFF \
  -DFEM_BUILD_WEB=ON
cmake --build build-web --target fem_ui
```

With `-DFEM_BUILD_WEB=ON` but a native compiler, configuration stops with an
error instead of producing a broken binary. Do not pass `-fexceptions` or
`-fwasm-exceptions`: Slint's `run()` hands control to the browser through a
JavaScript exception, and C++ destructors would then tear the window down on
the way out.

## Run

The build writes `fem_ui.js`, `fem_ui.wasm` and a copy of `index.html` to
`build-web/ui/`. Browsers refuse `file://` pages, so serve the directory:

```sh
python3 -m http.server -d build-web/ui 8000
# open http://localhost:8000/
```

`index.html` provides the `<canvas id="canvas">` that Slint renders into and
loads `fem_ui.js`. Override the renderer (default: FemtoVG on WebGL 2) with the
software renderer by adding `ENV.SLINT_BACKEND = "emscripten-software"` to the
module's `preRun` hook, or drop FemtoVG from the build with
`-DSLINT_FEATURE_RENDERER_FEMTOVG=OFF`.

## Backend

`main.cc` calls `run()`, which never returns in the browser, so the current
`StubFemService` keeps working unchanged. The deal.II solver cannot run in a
browser: a `RemoteFemService` that talks HTTP to a deal.II server replaces it
(see `docs/adr/0004-slint-ui.md`). Until then the web build only demonstrates
the shell.

Known Slint-on-the-web limits: one window, no interpreter, no copy/paste or IME
support, and no accessibility tree.
