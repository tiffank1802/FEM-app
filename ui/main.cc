#include "fem_service_factory.h"
#include "fem_ui.h"
#include "job_runner.h"
#include "result_summary.h"

#include <fem/modules/module_catalog.h>

#include <slint.h>

#include <exception>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace {

std::shared_ptr<slint::VectorModel<ModuleEntry>>
module_entries_model(const std::vector<fem::ModuleInfo> &modules) {
  std::vector<ModuleEntry> entries;
  entries.reserve(modules.size());
  for (const auto &module : modules) {
    entries.push_back({slint::SharedString(module.name),
                       slint::SharedString(module.category),
                       slint::SharedString(fem::to_string(module.status))});
  }
  return std::make_shared<slint::VectorModel<ModuleEntry>>(entries);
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
  // The UI only depends on FemService; the factory compiled next to this file
  // picks the backend: the stub in fem_ui, LocalFemService in fem_ui_local.
  // Declared before the window so the service outlives the callbacks that
  // capture its raw pointer.
  const std::unique_ptr<FemService> service = make_fem_service();
  FemService *const fem = service.get();

  auto window = MainWindow::create();
  const std::string step_path = "fixtures/cad/plate.step";
  const auto &modules = fem::module_catalog();

  // Solver and mesh work runs here, off the UI thread. Completions are posted
  // back with slint::invoke_from_event_loop, so they may touch the window.
  JobRunner runner;

  window->set_module_entries(module_entries_model(modules));

  const auto activate_module = [&](std::size_t index) {
    const auto &module = modules.at(index);
    window->set_steps(steps_model(module));
    window->set_current_step(0);
    window->set_active_module(slint::SharedString(module.name));
    window->set_module_status(slint::SharedString(fem::to_string(module.status)));
    fem->select_module(fem::to_string(module.id));
    window->set_status(slint::SharedString(fem->status()));
  };

  activate_module(0);

  window->on_module_selected([&](const slint::SharedString &name) {
    // The worker owns the service while a job runs: do not call it from here.
    // `busy` stays set until the posted completion callback clears it, which
    // also covers the gap between the job ending and the callback running.
    if (window->get_busy()) {
      return;
    }
    const std::string selected(name);
    for (std::size_t i = 0; i < modules.size(); ++i) {
      if (modules[i].name == selected) {
        activate_module(i);
        return;
      }
    }
  });

  window->on_open_step([window, fem, step_path]() {
    if (window->get_busy()) {
      window->set_status("Wait for the running job to finish");
      return;
    }
    fem->open_step(step_path);
    window->set_status(slint::SharedString(fem->status()));
    std::cout << "open-step: " << fem->status() << '\n';
  });

  // Launching the CAD editor is a desktop integration, not a solver call, so
  // it stays a stub instead of widening FemService.
  window->on_edit_in_solidcraft([window]() {
    const std::string message = "Stub: SolidCraft integration is not wired yet";
    window->set_status(slint::SharedString(message));
    std::cout << "edit-in-solidcraft: " << message << '\n';
  });

  window->on_export_mesh([window, fem, &runner]() {
    if (window->get_busy()) {
      return;
    }
    window->set_busy(true);
    window->set_status("Meshing...");
    const bool accepted = runner.submit(
        [fem]() { fem->generate_mesh(); },
        [window, fem]() {
          window->set_busy(false);
          window->set_status(slint::SharedString(fem->status()));
          std::cout << "export-mesh: " << fem->status() << '\n';
        });
    if (!accepted) {
      window->set_busy(false);
      window->set_status("The mesh job could not be started");
    }
  });

  window->on_run_solver([window, fem, &runner]() {
    if (window->get_busy()) {
      return;
    }
    window->set_busy(true);
    window->set_status("Solver running...");
    const bool accepted = runner.submit(
        [fem]() { fem->run_solver(); },
        [window, fem]() {
          window->set_busy(false);
          window->set_status(slint::SharedString(fem->status()));
          std::cout << "run-solver: " << fem->status() << '\n';
        });
    if (!accepted) {
      window->set_busy(false);
      window->set_status("The solver job could not be started");
    }
  });

  // The result file is a small local document, so it is read on the UI thread
  // instead of going through the JobRunner. A parse failure resets the display
  // and reports the error in the Results step and the status bar.
  window->on_load_results([window]() {
    const std::string path(window->get_result_path());
    try {
      const ResultSummary summary = result_summary_from_file(path);
      window->set_result_backend(slint::SharedString(summary.backend));
      window->set_result_status(slint::SharedString(summary.status));
      window->set_result_iterations(slint::SharedString(
          summary.iterations ? std::to_string(*summary.iterations) : "n/a"));
      std::vector<slint::SharedString> outputs;
      outputs.reserve(summary.outputs.size());
      for (const std::string &output : summary.outputs) {
        outputs.emplace_back(output);
      }
      window->set_result_outputs(
          std::make_shared<slint::VectorModel<slint::SharedString>>(outputs));
      window->set_result_error(slint::SharedString(summary.error));
      window->set_status(slint::SharedString("Results: " + path));
    } catch (const std::exception &error) {
      window->set_result_backend("-");
      window->set_result_status("no results");
      window->set_result_iterations("-");
      window->set_result_outputs(
          std::make_shared<slint::VectorModel<slint::SharedString>>());
      window->set_result_error(slint::SharedString(error.what()));
      window->set_status("Cannot load results");
    }
  });

  window->run();
  return 0;
}
