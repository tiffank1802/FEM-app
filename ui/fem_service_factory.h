#pragma once

#include "fem_service.h"

#include <memory>

/// Creates the FemService backend for this executable.
///
/// The Slint shell (main.cc) only talks to FemService, so the same UI code
/// drives every backend. Each UI executable compiles exactly one factory
/// implementation next to main.cc:
///
/// - `fem_ui` (stub, works without deal.II): fem_service_factory_stub.cc
/// - `fem_ui` under Emscripten (web shell): fem_service_factory_web.cc
/// - `fem_ui_local` (deal.II solver): fem_service_factory_local.cc
///
/// Keeping the choice in the executable's sources instead of a library avoids
/// two `make_fem_service()` definitions when one executable links both the
/// stub and the local service libraries.
std::unique_ptr<FemService> make_fem_service();
