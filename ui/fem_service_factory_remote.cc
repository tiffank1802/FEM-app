#include "fem_service_factory.h"

#include "remote_fem_service.h"

#include <memory>

/// Desktop shell backed by the fem_sidecar HTTP API.
///
/// The base URL comes from RemoteFemService's resolution order:
/// FEM_API_BASE_URL, then http://127.0.0.1:8080.
std::unique_ptr<FemService> make_fem_service() {
  return std::make_unique<RemoteFemService>();
}
