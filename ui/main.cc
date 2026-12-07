#include "fem_ui.h"
#include "stub_fem_service.h"

#include <slint.h>

#include <iostream>
#include <string>

int main() {
  auto window = MainWindow::create();

  // The UI only depends on FemService; swap the stub for a deal.II-backed
  // implementation once the solver worktree lands (docs/adr/0004-slint-ui.md).
  StubFemService stub;
  FemService *const fem = &stub;
  const std::string step_path = "fixtures/cad/plate.step";

  window->on_open_step([window, fem, step_path]() {
    fem->open_step(step_path);
    window->set_status(slint::SharedString(fem->status()));
    std::cout << "open-step: " << fem->status() << '\n';
  });

  window->on_export_mesh([window, fem]() {
    fem->generate_mesh();
    window->set_status(slint::SharedString(fem->status()));
    std::cout << "export-mesh: " << fem->status() << '\n';
  });

  window->on_run_solver([window, fem]() {
    window->set_busy(true);
    window->set_status("Solver running...");
    fem->run_solver();
    window->set_busy(false);
    window->set_status(slint::SharedString(fem->status()));
    std::cout << "run-solver: " << fem->status() << '\n';
  });

  window->run();
  return 0;
}
