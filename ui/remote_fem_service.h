#pragma once

#include "fem_service.h"

#include <string>

/// Web backend placeholder: the browser cannot run the deal.II solver.
///
/// A real implementation would talk HTTP to a server that runs the solver
/// (see `docs/adr/0004-slint-ui.md`). Until that server exists, every solver
/// call reports that the remote solver is not configured, while the UI shell
/// stays fully usable.
class RemoteFemService final : public FemService {
public:
  void open_step(const std::string &path) override;
  void select_module(const std::string &module_id) override;
  void generate_mesh() override;
  void run_solver() override;
  std::string status() const override;

private:
  std::string status_ = "Remote solver not configured";
  std::string module_ = "static_structural";
};
