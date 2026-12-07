#include "fem_ui.h"
#include "stub_fem_service.h"

#include <fem/modules/module_catalog.h>

#include <slint.h>

#include <iostream>
#include <string>
#include <vector>

namespace {

std::shared_ptr<slint::VectorModel<slint::SharedString>>
module_names_model(const std::vector<fem::ModuleInfo> &modules) {
  std::vector<slint::SharedString> names;
  names.reserve(modules.size());
  for (const auto &module : modules) {
    names.emplace_back(module.name);
  }
  return std::make_shared<slint::VectorModel<slint::SharedString>>(names);
}

std::shared_ptr<slint::VectorModel<WorkflowStep>> steps_model(const fem::ModuleInfo &module) {
  std::vector<WorkflowStep> steps;
  steps.reserve(module.steps.size());
  for (const auto &step : module.steps) {
    steps.push_back({slint::SharedString(step.title), slint::SharedString(step.subtitle)});
  }
  return std::make_shared<slint::VectorModel<WorkflowStep>>(steps);
}

} // namespace

int main() {
  auto window = MainWindow::create();

  // The UI only depends on FemService; swap the stub for a deal.II-backed
  // implementation once the solver worktree lands (docs/adr/0004-slint-ui.md).
  StubFemService stub;
  FemService *const fem = &stub;
  const std::string step_path = "fixtures/cad/plate.step";
  const auto &modules = fem::module_catalog();

  window->set_module_names(module_names_model(modules));

  const auto activate_module = [&](std::size_t index) {
    const auto &module = modules.at(index);
    window->set_steps(steps_model(module));
    window->set_current_step(0);
    window->set_module_status(slint::SharedString(fem::to_string(module.status)));
    fem->select_module(fem::to_string(module.id));
    window->set_status(slint::SharedString(fem->status()));
  };

  activate_module(0);

  window->on_module_selected([&](const slint::SharedString &name) {
    const std::string selected(name);
    for (std::size_t i = 0; i < modules.size(); ++i) {
      if (modules[i].name == selected) {
        activate_module(i);
        return;
      }
    }
  });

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
