# ADR 0004: Slint for the desktop and web UI

- Status: Accepted
- Date: 2026-12-07

## Context

The application needs one UI codebase for macOS, Windows and the web. The
numerical core is C++ with deal.II. The UI must stay responsive while a solve
runs, and the web build cannot embed the full deal.II solver.

Slint is a declarative UI toolkit with C++, Rust, JavaScript and Python APIs.
Its C++ API integrates with CMake through `slint_target_sources`, and Slint
supports desktop and WebAssembly targets.

## Decision

- Use **Slint with the C++ API** for the desktop shell.
- Keep one `.slint` codebase for macOS, Windows and web.
- Split the backend behind a `FemService` interface:
  - `LocalFemService` on desktop, backed by deal.II;
  - `RemoteFemService` on web, talking to a deal.II server over HTTP.
- Build the desktop target first. The web target is enabled when Emscripten is
  available and the remote service exists.

## Consequences

- The UI can be developed and previewed independently of deal.II.
- The web build stays feasible: only the Slint UI is compiled to WASM.
- Slint must be installed (Homebrew `slint-cpp` on macOS, FetchContent
  fallback). The fallback needs Rust.
- Slint licensing must be checked for the distribution model: the toolkit is
  offered under a royalty-free licence, GPLv3, or a commercial licence.
- The solver must be asynchronous from the UI's point of view. The local
  service runs the solve on a worker thread and reports progress through a
  callback; the remote service uses HTTP.
