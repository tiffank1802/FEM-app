#include "fem_service_factory.h"

#include "remote_fem_service.h"

std::unique_ptr<FemService> make_fem_service() {
  return std::make_unique<RemoteFemService>();
}
