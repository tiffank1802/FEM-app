#pragma once

#include "fem_service.h"

#include <string>

/// Placeholder service that only updates a status message.
///
/// It keeps the UI usable before the deal.II service exists: every call
/// succeeds and records what the UI asked for.
class StubFemService final : public FemService {
public:
  void open_step(const std::string &path) override;
  void select_module(const std::string &module_id) override;
  void generate_mesh() override;
  void run_solver() override;
  std::string status() const override;

private:
  std::string status_ = "Ready";
  std::string module_ = "static_structural";
};
