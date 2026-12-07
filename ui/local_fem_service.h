#pragma once

#include "fem_service.h"

#include <fem/modules/module_catalog.h>

#include <string>

/// deal.II-backed FemService for the desktop UI.
///
/// It owns no UI state: every call updates a status message that the Slint
/// window reads back after the call (or from the JobRunner completion
/// callback), as described in docs/adr/0004-slint-ui.md.
///
/// The mesh path handed to open_step() is the mesh source for now: STEP
/// tessellation and Gmsh invocation are follow-ups, so the metadata and solver
/// steps read the file that is already on disk. Errors are reported through
/// status(), never thrown: JobRunner jobs must not throw.
class LocalFemService final : public FemService {
public:
  void open_step(const std::string &path) override;
  void select_module(const std::string &module_id) override;
  void generate_mesh() override;
  void run_solver() override;
  std::string status() const override;

  /// CG iterations of the last run_solver() (0 before the first solve).
  unsigned int iterations() const noexcept { return iterations_; }

  /// VTU file written by the last run_solver() (empty before the first solve).
  const std::string &output_path() const noexcept { return output_path_; }

private:
  std::string status_ = "Ready";
  std::string mesh_path_;
  fem::ModuleId module_ = fem::ModuleId::static_structural;
  unsigned int iterations_ = 0;
  std::string output_path_;
};
