# cpp-httplib

Vendored copy of [cpp-httplib](https://github.com/yhirose/cpp-httplib), a
single-header C++ HTTP server and client library.

- File: `httplib.h`, unmodified, version `0.70.0` (`CPPHTTPLIB_VERSION`).
- Source: `https://raw.githubusercontent.com/yhirose/cpp-httplib/master/httplib.h`
  (fetched 2026-12-09; pin a release tag when updating).
- License: MIT, Copyright (c) 2017 yhirose. See `LICENSE` in this directory.

The header is compiled into `fem_sidecar` (HTTP server) and into the native
sidecar HTTP test (client). It needs a C++11 compiler and the platform thread
library; the `fem_httplib` CMake target provides the include path and
`Threads::Threads`.
