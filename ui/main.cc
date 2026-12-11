#include "fem_service_factory.h"
#include "fem_ui.h"
#include "job_runner.h"

#include <fem/io/msh_meta.h>
#include <fem/modules/module_catalog.h>
#include <fem/project/project.h>
#include <fem/project/study_edit.h>
#include <fem/results/result_summary.h>

#include <slint.h>

#include <algorithm>
#include <exception>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#if defined(__EMSCRIPTEN__) && defined(FEM_UI_WEB_TEST_HOOKS)
#include <emscripten.h>

#include <functional>
#include <sstream>
#endif

namespace {

constexpr std::string_view kProjectNode = "project";

std::string study_node_id(const std::string &study_id) { return "study:" + study_id; }

std::string step_node_id(const std::string &study_id, std::size_t index) {
  return "step:" + study_id + ":" + std::to_string(index);
}

/// Parsed form of a tree node id ("project", "study:<id>", "step:<id>:<index>").
struct NodeRef {
  enum class Kind { project, study, step };
  Kind kind = Kind::project;
  std::string study_id;
  std::size_t step = 0;
};

NodeRef parse_node(const std::string &node) {
  NodeRef reference;
  if (node.rfind("study:", 0) == 0) {
    reference.kind = NodeRef::Kind::study;
    reference.study_id = node.substr(std::string("study:").size());
  } else if (node.rfind("step:", 0) == 0) {
    const std::string rest = node.substr(std::string("step:").size());
    const std::size_t separator = rest.rfind(':');
    if (separator != std::string::npos) {
      reference.kind = NodeRef::Kind::step;
      reference.study_id = rest.substr(0, separator);
      reference.step = static_cast<std::size_t>(std::stoul(rest.substr(separator + 1)));
    }
  }
  return reference;
}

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

/// Flatten Project -> studies -> workflow steps into the rows the tree shows.
std::shared_ptr<slint::VectorModel<TreeNode>> tree_model(const fem::Project &project) {
  std::vector<TreeNode> nodes;
  nodes.push_back({slint::SharedString(kProjectNode),
                   slint::SharedString(project.name()), slint::SharedString("project"),
                   0});
  for (const fem::StudyEntry &entry : project.studies()) {
    nodes.push_back({slint::SharedString(study_node_id(entry.id)),
                     slint::SharedString(entry.name), slint::SharedString("study"), 1});
    const fem::ModuleInfo &module = fem::module_info(entry.module);
    for (std::size_t i = 0; i < module.steps.size(); ++i) {
      nodes.push_back({slint::SharedString(step_node_id(entry.id, i)),
                       slint::SharedString(module.steps[i].title),
                       slint::SharedString("step"), 2});
    }
  }
  return std::make_shared<slint::VectorModel<TreeNode>>(nodes);
}

/// Step cards of the active study, in workflow order.
std::shared_ptr<slint::VectorModel<StepCard>> step_cards_model(const fem::Project &project) {
  std::vector<StepCard> cards;
  const fem::StudyEntry *active = project.find_study(project.active_study());
  if (active != nullptr) {
    const fem::ModuleInfo &module = fem::module_info(active->module);
    cards.reserve(module.steps.size());
    for (std::size_t i = 0; i < module.steps.size(); ++i) {
      cards.push_back({slint::SharedString(step_node_id(active->id, i)),
                       slint::SharedString(std::to_string(i + 1)),
                       slint::SharedString(module.steps[i].title),
                       slint::SharedString(module.steps[i].subtitle)});
    }
  }
  return std::make_shared<slint::VectorModel<StepCard>>(cards);
}

DetailField field(std::string label, std::string value) {
  return {slint::SharedString(label), slint::SharedString(value)};
}

void append_map(std::vector<DetailField> &fields,
                const std::map<std::string, std::string> &values, const char *empty_label) {
  if (values.empty()) {
    fields.push_back(field(empty_label, "none"));
    return;
  }
  for (const auto &[key, value] : values) {
    fields.push_back(field(key, value));
  }
}

/// Which details section a workflow step maps to. The last step of every
/// module is Results; the first two are always Geometry and Mesh.
std::string step_kind(const fem::ModuleInfo &module, std::size_t index) {
  if (index == 0) {
    return "geometry";
  }
  if (index == 1) {
    return "mesh";
  }
  if (index + 1 == module.steps.size()) {
    return "results";
  }
  switch (index) {
  case 2:
    return "materials";
  case 3:
    return "boundary_conditions";
  case 4:
    return "solver";
  default:
    return "step";
  }
}

struct Details {
  std::string title;
  std::string subtitle;
  std::string kind = "project";
  std::string study_id;
  std::string mesh_path;
  // Editable fields of the details panel, prefilled from the study payload.
  std::string material_group;
  std::string material_properties;
  std::string boundary_name;
  std::string boundary_condition;
  std::string solver_degree;
  std::string solver_tolerance;
  std::vector<DetailField> fields;
};

/// Prefills an editor with the first entry of a study map, so Apply/Remove
/// work on an existing entry without retyping it.
void prefill_first(std::string &key, std::string &value,
                   const std::map<std::string, std::string> &entries) {
  if (entries.empty()) {
    return;
  }
  key = entries.begin()->first;
  value = entries.begin()->second;
}

std::string map_value(const std::map<std::string, std::string> &entries,
                      const char *key) {
  const auto it = entries.find(key);
  return it == entries.end() ? std::string{} : it->second;
}

Details details_for(const fem::Project &project, const std::string &node) {
  Details details;
  const NodeRef reference = parse_node(node);

  if (reference.kind == NodeRef::Kind::project) {
    details.title = project.name();
    details.subtitle = "Project overview";
    details.kind = "project";
    details.fields.push_back(field("Studies", std::to_string(project.studies().size())));
    const fem::StudyEntry *active = project.find_study(project.active_study());
    details.fields.push_back(field("Active study", active != nullptr ? active->name : "none"));
    return details;
  }

  const fem::StudyEntry *entry = project.find_study(reference.study_id);
  if (entry == nullptr) {
    details.title = "Selection lost";
    details.subtitle = node;
    details.fields.push_back(field("Node", node));
    return details;
  }

  const fem::ModuleInfo &module = fem::module_info(entry->module);
  details.study_id = entry->id;
  details.mesh_path = entry->study.mesh_path;

  if (reference.kind == NodeRef::Kind::study) {
    details.title = entry->name;
    details.subtitle = module.name + " · " + fem::to_string(module.status);
    details.kind = "study";
    details.fields.push_back(field("Study id", entry->id));
    details.fields.push_back(field("Module", module.name));
    details.fields.push_back(field("Module status", fem::to_string(module.status)));
    details.fields.push_back(field(
        "Mesh file", entry->study.mesh_path.empty() ? "not set" : entry->study.mesh_path));
    details.fields.push_back(
        field("Materials", std::to_string(entry->study.materials.size())));
    details.fields.push_back(
        field("Boundary conditions", std::to_string(entry->study.boundary_conditions.size())));
    details.fields.push_back(
        field("Solver parameters", std::to_string(entry->study.solver_parameters.size())));
    return details;
  }

  const std::size_t index = std::min(reference.step, module.steps.size() - 1);
  const fem::ModuleStep &step = module.steps[index];
  details.title = step.title;
  details.subtitle =
      module.name + " · step " + std::to_string(index + 1) + " · " + step.subtitle;
  details.kind = step_kind(module, index);

  const std::string mesh_file =
      entry->study.mesh_path.empty() ? "not set" : entry->study.mesh_path;
  if (details.kind == "geometry") {
    details.fields.push_back(field("Module", module.name));
    details.fields.push_back(field("Mesh file", mesh_file));
  } else if (details.kind == "mesh") {
    details.fields.push_back(field("Mesh file", mesh_file));
  } else if (details.kind == "materials") {
    append_map(details.fields, entry->study.materials, "Materials");
    prefill_first(details.material_group, details.material_properties,
                  entry->study.materials);
  } else if (details.kind == "boundary_conditions") {
    append_map(details.fields, entry->study.boundary_conditions, "Boundary conditions");
    prefill_first(details.boundary_name, details.boundary_condition,
                  entry->study.boundary_conditions);
  } else if (details.kind == "solver") {
    append_map(details.fields, entry->study.solver_parameters, "Solver parameters");
    details.solver_degree = map_value(entry->study.solver_parameters, "degree");
    details.solver_tolerance = map_value(entry->study.solver_parameters, "tolerance");
  } else if (details.kind == "results") {
    details.fields.push_back(field("Mesh file", mesh_file));
  } else {
    details.fields.push_back(field("Module", module.name));
  }
  return details;
}

void refresh_tree(MainWindow &window, const fem::Project &project) {
  window.set_tree_nodes(tree_model(project));
}

void refresh_schematic(MainWindow &window, const fem::Project &project) {
  const fem::StudyEntry *active = project.find_study(project.active_study());
  window.set_active_study(
      active != nullptr ? slint::SharedString(active->name) : slint::SharedString());
  window.set_active_study_module(
      active != nullptr ? slint::SharedString(fem::module_info(active->module).name)
                        : slint::SharedString());
  window.set_step_cards(step_cards_model(project));
}

void refresh_details(MainWindow &window, const fem::Project &project,
                     const std::string &node) {
  const Details details = details_for(project, node);
  window.set_details_title(slint::SharedString(details.title));
  window.set_details_subtitle(slint::SharedString(details.subtitle));
  window.set_details_kind(slint::SharedString(details.kind));
  window.set_details_study_id(slint::SharedString(details.study_id));
  window.set_details_mesh_path(slint::SharedString(details.mesh_path));
  window.set_details_material_group(slint::SharedString(details.material_group));
  window.set_details_material_properties(
      slint::SharedString(details.material_properties));
  window.set_details_boundary_name(slint::SharedString(details.boundary_name));
  window.set_details_boundary_condition(
      slint::SharedString(details.boundary_condition));
  window.set_details_solver_degree(slint::SharedString(details.solver_degree));
  window.set_details_solver_tolerance(slint::SharedString(details.solver_tolerance));
  window.set_details_fields(
      std::make_shared<slint::VectorModel<DetailField>>(details.fields));
}

void refresh_project(MainWindow &window, const fem::Project &project) {
  window.set_project_name(slint::SharedString(project.name()));
  refresh_tree(window, project);
  refresh_schematic(window, project);
}

void append_log(std::vector<LogLine> &lines, std::string level, std::string message) {
  lines.insert(lines.begin(),
               LogLine{slint::SharedString(level), slint::SharedString(message)});
  if (lines.size() > 200) {
    lines.resize(200);
  }
}

void refresh_log(MainWindow &window, const std::vector<LogLine> &lines) {
  window.set_log_entries(std::make_shared<slint::VectorModel<LogLine>>(lines));
}

} // namespace

#if defined(__EMSCRIPTEN__) && defined(FEM_UI_WEB_TEST_HOOKS)
namespace {

/// Test-only JS entry points used by scripts/test_web_ui.mjs.
///
/// The Slint UI draws into a canvas and the web build exposes neither a DOM
/// nor an accessibility tree, so the test cannot click a widget or read its
/// text back. These hooks call the same Slint callbacks a click invokes
/// (node-selected, mesh-path-set, submit-study) and read the result-*
/// properties the event loop wrote; only canvas hit-testing is bypassed.
struct WebTestHooks {
  std::function<void()> select_results;
  std::function<void(const std::string &)> set_mesh_path;
  std::function<void()> seed_study;
  std::function<void()> submit_study;
  std::function<std::string()> result_json;
};

WebTestHooks *g_web_test_hooks = nullptr;

std::string json_escape(const std::string &value) {
  std::string escaped;
  escaped.reserve(value.size());
  for (const char c : value) {
    switch (c) {
    case '"':
      escaped += "\\\"";
      break;
    case '\\':
      escaped += "\\\\";
      break;
    case '\n':
      escaped += "\\n";
      break;
    case '\r':
      escaped += "\\r";
      break;
    case '\t':
      escaped += "\\t";
      break;
    default:
      escaped += c;
      break;
    }
  }
  return escaped;
}

} // namespace

extern "C" {

/// Selects the Results step of the active study, like clicking its card.
EMSCRIPTEN_KEEPALIVE void fem_test_select_results() {
  if (g_web_test_hooks != nullptr) {
    g_web_test_hooks->select_results();
  }
}

/// Sets the mesh file of the active study, like the Set mesh file button.
/// The path is read from Module.femTestMeshPath: a JS string cannot be passed
/// to an exported wasm function as a char* without manual marshalling.
EMSCRIPTEN_KEEPALIVE void fem_test_set_mesh_path() {
  if (g_web_test_hooks == nullptr) {
    return;
  }
  const char *path = emscripten_run_script_string("Module.femTestMeshPath || ''");
  g_web_test_hooks->set_mesh_path(path != nullptr ? path : "");
}

/// Submits the active study, like the Submit study button.
EMSCRIPTEN_KEEPALIVE void fem_test_submit_study() {
  if (g_web_test_hooks != nullptr) {
    g_web_test_hooks->submit_study();
  }
}

/// Gives the active study the material, boundary conditions and solver
/// parameters a study loaded from a project file would have. The browser test
/// cannot type into the details panel editors, so it seeds them directly
/// instead of through a widget callback.
EMSCRIPTEN_KEEPALIVE void fem_test_seed_study() {
  if (g_web_test_hooks != nullptr) {
    g_web_test_hooks->seed_study();
  }
}

/// Publishes the current Results panel state as Module.femTestResult (JSON).
EMSCRIPTEN_KEEPALIVE void fem_test_result() {
  if (g_web_test_hooks == nullptr) {
    return;
  }
  const std::string json = g_web_test_hooks->result_json();
  EM_ASM({ Module.femTestResult = JSON.parse(UTF8ToString($0)); }, json.c_str());
}

} // extern "C"
#endif

int main(int argc, char **argv) {
  // The UI only depends on FemService; the factory compiled next to this file
  // picks the backend: the stub in fem_ui, LocalFemService in fem_ui_local.
  // Declared before the window so the service outlives the callbacks that
  // capture its raw pointer.
  const std::unique_ptr<FemService> service = make_fem_service();
  FemService *const fem = service.get();

  auto window = MainWindow::create();

  const auto &modules = fem::module_catalog();

  // The project is the single source of truth for everything the window
  // shows. The UI models below are rebuilt from it after every mutation.
  fem::Project project("FEM Workbench");
  fem::ModuleId pending_module = modules.front().id;
  std::string selected_node = std::string(kProjectNode);
  std::vector<LogLine> log_lines;

  // Open STEP has no file picker yet: the STEP file is the optional first
  // command-line argument, so the UI carries no fixture path of its own.
  const std::string step_path = argc > 1 ? argv[1] : std::string{};

  // Solver and mesh work runs here, off the UI thread. Completions are posted
  // back with slint::invoke_from_event_loop, so they may touch the window.
  JobRunner runner;

  window->set_module_entries(module_entries_model(modules));
  window->set_active_module(slint::SharedString(modules.front().name));
  window->set_result_path(slint::SharedString("tests/data/result.json"));
  fem->select_module(fem::to_string(pending_module));

  // Seed one study so the workbench opens on a populated layout; it is
  // created through the same model API as the New study action.
  {
    const fem::ModuleInfo &module = modules.front();
    const std::string id = project.add_study(module.name + " 1", module.id).id;
    project.set_active_study(id);
    selected_node = study_node_id(id);
    append_log(log_lines, "info", "Project opened with one study");
  }

  refresh_project(*window, project);
  refresh_details(*window, project, selected_node);
  refresh_log(*window, log_lines);
  window->set_selected_node(slint::SharedString(selected_node));
  window->set_status(slint::SharedString("Ready"));

  const auto select_node = [&](const std::string &node) {
    // A submitted study owns the service until it reports a terminal state:
    // changing the selection would reset the pending response.
    if (window->get_busy()) {
      return;
    }
    selected_node = node;
    window->set_selected_node(slint::SharedString(node));
    const NodeRef reference = parse_node(node);
    if (const fem::StudyEntry *entry = project.find_study(reference.study_id)) {
      project.set_active_study(entry->id);
      // Follow the study's analysis type so the toolbox and the service agree
      // with what the schematic and details show.
      pending_module = entry->module;
      const fem::ModuleInfo &module = fem::module_info(entry->module);
      window->set_active_module(slint::SharedString(module.name));
      fem->select_module(fem::to_string(module.id));
    }
    refresh_schematic(*window, project);
    refresh_details(*window, project, selected_node);
  };

  window->on_node_selected(
      [&](const slint::SharedString &node) { select_node(std::string(node)); });
  window->on_step_selected(
      [&](const slint::SharedString &node) { select_node(std::string(node)); });

  window->on_module_selected([&](const slint::SharedString &name) {
    // The worker owns the service while a job runs: do not call it from here.
    if (window->get_busy()) {
      return;
    }
    const std::string selected_name(name);
    for (const fem::ModuleInfo &module : modules) {
      if (module.name != selected_name) {
        continue;
      }
      pending_module = module.id;
      window->set_active_module(slint::SharedString(module.name));
      fem->select_module(fem::to_string(module.id));
      append_log(log_lines, "info", "Module selected: " + module.name);
      refresh_log(*window, log_lines);
      window->set_status(slint::SharedString(fem->status()));
      return;
    }
  });

  window->on_new_study([&]() {
    if (window->get_busy()) {
      return;
    }
    const fem::ModuleInfo &module = fem::module_info(pending_module);
    std::string name;
    for (std::size_t suffix = 1;; ++suffix) {
      name = module.name + " " + std::to_string(suffix);
      const bool used =
          std::any_of(project.studies().begin(), project.studies().end(),
                      [&](const fem::StudyEntry &entry) { return entry.name == name; });
      if (!used) {
        break;
      }
    }

    const std::string id = project.add_study(name, module.id).id;
    project.set_active_study(id);
    selected_node = study_node_id(id);
    window->set_selected_node(slint::SharedString(selected_node));
    append_log(log_lines, "action", "New study: " + name + " (" + module.name + ")");

    refresh_project(*window, project);
    refresh_details(*window, project, selected_node);
    refresh_log(*window, log_lines);
    window->set_status(slint::SharedString("Study created"));
  });

  window->on_remove_study([&](const slint::SharedString &id) {
    if (window->get_busy()) {
      return;
    }
    const fem::StudyEntry *entry = project.find_study(std::string(id));
    if (entry == nullptr) {
      return;
    }
    // remove_study invalidates the entry: copy what is needed first.
    const std::string name = entry->name;
    project.remove_study(std::string(id));
    selected_node = project.active_study().empty()
                        ? std::string(kProjectNode)
                        : study_node_id(project.active_study());
    window->set_selected_node(slint::SharedString(selected_node));
    append_log(log_lines, "warn", "Removed study: " + name);

    refresh_project(*window, project);
    refresh_details(*window, project, selected_node);
    refresh_log(*window, log_lines);
  });

  window->on_mesh_path_set([&](const slint::SharedString &path) {
    try {
      const fem::StudyEntry &entry =
          fem::set_mesh_path(project, project.active_study(), std::string(path));
      append_log(log_lines, "action", "Mesh file set: " + entry.study.mesh_path);
      window->set_status(slint::SharedString("Mesh file set"));
    } catch (const std::exception &error) {
      append_log(log_lines, "error",
                 std::string("Cannot set mesh file: ") + error.what());
      window->set_status(slint::SharedString("Cannot set mesh file"));
    }
    refresh_details(*window, project, selected_node);
    refresh_log(*window, log_lines);
  });

  // Study payload editors: every callback mutates the active study through
  // the helpers in fem/project/study_edit.h, then rebuilds the details panel
  // (and the tree, which carries the study counts) from the project model.
  window->on_apply_material([&](const slint::SharedString &group,
                                const slint::SharedString &properties) {
    if (window->get_busy()) {
      return;
    }
    const std::string group_text(group);
    const std::string properties_text(properties);
    try {
      const fem::StudyEntry &entry = fem::set_material(
          project, project.active_study(), group_text, properties_text);
      append_log(log_lines, "action",
                 "Material '" + group_text + "' set on " + entry.name);
      window->set_status(slint::SharedString("Material set"));
    } catch (const std::exception &error) {
      append_log(log_lines, "error",
                 std::string("Cannot set material: ") + error.what());
      window->set_status(slint::SharedString("Cannot set material"));
    }
    refresh_project(*window, project);
    refresh_details(*window, project, selected_node);
    // Keep what the user typed in the editor, even after a rejected value.
    window->set_details_material_group(slint::SharedString(group_text));
    window->set_details_material_properties(slint::SharedString(properties_text));
    refresh_log(*window, log_lines);
  });

  window->on_remove_material([&](const slint::SharedString &group) {
    if (window->get_busy()) {
      return;
    }
    const std::string group_text(group);
    try {
      if (fem::remove_material(project, project.active_study(), group_text)) {
        append_log(log_lines, "action", "Material '" + group_text + "' removed");
        window->set_status(slint::SharedString("Material removed"));
      } else {
        append_log(log_lines, "warn", "No material group '" + group_text + "'");
        window->set_status(slint::SharedString("No such material group"));
      }
    } catch (const std::exception &error) {
      append_log(log_lines, "error",
                 std::string("Cannot remove material: ") + error.what());
      window->set_status(slint::SharedString("Cannot remove material"));
    }
    refresh_project(*window, project);
    refresh_details(*window, project, selected_node);
    refresh_log(*window, log_lines);
  });

  window->on_apply_boundary_condition(
      [&](const slint::SharedString &name, const slint::SharedString &condition) {
        if (window->get_busy()) {
          return;
        }
        const std::string name_text(name);
        const std::string condition_text(condition);
        try {
          const fem::StudyEntry &entry = fem::set_boundary_condition(
              project, project.active_study(), name_text, condition_text);
          append_log(log_lines, "action",
                     "Boundary condition '" + name_text + "' set on " + entry.name);
          window->set_status(slint::SharedString("Boundary condition set"));
        } catch (const std::exception &error) {
          append_log(log_lines, "error",
                     std::string("Cannot set boundary condition: ") + error.what());
          window->set_status(slint::SharedString("Cannot set boundary condition"));
        }
        refresh_project(*window, project);
        refresh_details(*window, project, selected_node);
        window->set_details_boundary_name(slint::SharedString(name_text));
        window->set_details_boundary_condition(slint::SharedString(condition_text));
        refresh_log(*window, log_lines);
      });

  window->on_remove_boundary_condition([&](const slint::SharedString &name) {
    if (window->get_busy()) {
      return;
    }
    const std::string name_text(name);
    try {
      if (fem::remove_boundary_condition(project, project.active_study(), name_text)) {
        append_log(log_lines, "action",
                   "Boundary condition '" + name_text + "' removed");
        window->set_status(slint::SharedString("Boundary condition removed"));
      } else {
        append_log(log_lines, "warn",
                   "No boundary condition '" + name_text + "'");
        window->set_status(slint::SharedString("No such boundary condition"));
      }
    } catch (const std::exception &error) {
      append_log(log_lines, "error",
                 std::string("Cannot remove boundary condition: ") + error.what());
      window->set_status(slint::SharedString("Cannot remove boundary condition"));
    }
    refresh_project(*window, project);
    refresh_details(*window, project, selected_node);
    refresh_log(*window, log_lines);
  });

  window->on_apply_solver_parameters(
      [&](const slint::SharedString &degree, const slint::SharedString &tolerance) {
        if (window->get_busy()) {
          return;
        }
        const std::string degree_text(degree);
        const std::string tolerance_text(tolerance);
        try {
          int applied = 0;
          if (!degree_text.empty()) {
            fem::set_solver_parameter(project, project.active_study(), "degree",
                                      degree_text);
            ++applied;
          }
          if (!tolerance_text.empty()) {
            fem::set_solver_parameter(project, project.active_study(), "tolerance",
                                      tolerance_text);
            ++applied;
          }
          if (applied == 0) {
            append_log(log_lines, "warn", "Solver parameters: nothing to apply");
            window->set_status(slint::SharedString("Nothing to apply"));
          } else {
            append_log(log_lines, "action", "Solver parameters set");
            window->set_status(slint::SharedString("Solver parameters set"));
          }
        } catch (const std::exception &error) {
          append_log(log_lines, "error",
                     std::string("Cannot set solver parameters: ") + error.what());
          window->set_status(slint::SharedString("Cannot set solver parameters"));
        }
        refresh_project(*window, project);
        refresh_details(*window, project, selected_node);
        refresh_log(*window, log_lines);
      });

  // Submit study posts the active study to the sidecar and mirrors its
  // progress into the Results panel.
  window->on_submit_study([&]() {
    if (window->get_busy()) {
      return;
    }
    fem::StudyEntry *entry = project.find_study(project.active_study());
    if (entry == nullptr) {
      window->set_status("Select a study first");
      return;
    }
    if (entry->study.mesh_path.empty()) {
      const std::string message = "Set a mesh file for the study first";
      window->set_status(slint::SharedString(message));
      append_log(log_lines, "warn", message);
      refresh_log(*window, log_lines);
      return;
    }

    // Seed defaults for values the study still lacks, so a study that was
    // never edited can still be submitted. Values set from the details panel
    // are never overwritten.
    if (entry->study.materials.empty()) {
      entry->study.materials["domain"] =
          entry->module == fem::ModuleId::thermal ? "thermal_conductivity=1"
                                                 : "E=210000;nu=0.3";
      append_log(log_lines, "info", "Default material added to " + entry->name);
    }
    if (entry->study.boundary_conditions.empty()) {
      try {
        const auto meta = fem::read_msh_meta(entry->study.mesh_path);
        if (!meta.boundary_names.empty()) {
          const auto first = meta.boundary_names.begin()->first;
          const auto last = meta.boundary_names.rbegin()->first;
          if (entry->module == fem::ModuleId::thermal) {
            entry->study.boundary_conditions["boundary_" + std::to_string(first)] =
                "temperature=0";
            entry->study.boundary_conditions["boundary_" + std::to_string(last)] = "flux=10";
          } else {
            entry->study.boundary_conditions["boundary_" + std::to_string(first)] = "fixed";
            entry->study.boundary_conditions["boundary_" + std::to_string(last)] =
                "traction=100";
          }
          append_log(log_lines, "info",
                     "Default boundary conditions added to " + entry->name);
        }
      } catch (const std::exception &error) {
        append_log(log_lines, "warn",
                   std::string("Cannot read mesh metadata: ") + error.what());
      }
    }
    if (entry->study.solver_parameters.count("degree") == 0) {
      entry->study.solver_parameters["degree"] = "1";
    }
    if (entry->study.solver_parameters.count("tolerance") == 0) {
      entry->study.solver_parameters["tolerance"] = "1e-10";
    }
    refresh_details(*window, project, selected_node);

    fem::Study study = entry->study;
    study.module = entry->module;

    window->set_busy(true);
    window->set_result_backend("-");
    window->set_result_status("pending");
    window->set_result_iterations("-");
    window->set_result_outputs(std::make_shared<slint::VectorModel<slint::SharedString>>());
    window->set_result_error("");
    window->set_status("Submitting study...");
    append_log(log_lines, "action", "Submit study: " + entry->name);
    refresh_log(*window, log_lines);

    const std::string study_name = entry->name;
    fem->submit_study(study, [&, study_name](const StudySubmission &update) {
      // The transport may call this from the fetch callback (web) or from
      // this thread (native). Never touch the window here: post the update
      // to the Slint event loop instead.
      slint::invoke_from_event_loop([&, update, study_name]() {
        window->set_result_status(slint::SharedString(update.state));
        window->set_result_backend(
            slint::SharedString(update.backend.empty() ? "-" : update.backend));
        window->set_result_iterations(slint::SharedString(
            update.has_iterations ? std::to_string(update.iterations) : "-"));
        std::vector<slint::SharedString> outputs;
        outputs.reserve(update.outputs.size());
        for (const std::string &output : update.outputs) {
          outputs.emplace_back(output);
        }
        window->set_result_outputs(
            std::make_shared<slint::VectorModel<slint::SharedString>>(outputs));
        window->set_result_error(slint::SharedString(update.error));

        std::string message = "Study " + study_name + ": " + update.state;
        if (!update.error.empty()) {
          message += " - " + update.error;
        }
        window->set_status(slint::SharedString(message));
        append_log(log_lines, update.state == "failed" ? "error" : "info", message);
        refresh_log(*window, log_lines);
        if (update.state == "done" || update.state == "failed") {
          window->set_busy(false);
        }
      });
    });
  });

  window->on_open_step([&]() {
    if (window->get_busy()) {
      window->set_status("Wait for the running job to finish");
      return;
    }
    if (step_path.empty()) {
      const std::string message = "No STEP file: pass one on the command line";
      window->set_status(slint::SharedString(message));
      append_log(log_lines, "warn", message);
      refresh_log(*window, log_lines);
      return;
    }
    fem->open_step(step_path);
    window->set_status(slint::SharedString(fem->status()));
    append_log(log_lines, "action", fem->status());
    refresh_log(*window, log_lines);
    std::cout << "open-step: " << fem->status() << '\n';
  });

  window->on_export_mesh([&]() {
    if (window->get_busy()) {
      return;
    }
    window->set_busy(true);
    window->set_status("Meshing...");
    append_log(log_lines, "action", "Mesh requested");
    refresh_log(*window, log_lines);
    const bool accepted = runner.submit(
        [fem]() { fem->generate_mesh(); },
        [&]() {
          window->set_busy(false);
          window->set_status(slint::SharedString(fem->status()));
          append_log(log_lines, "info", fem->status());
          refresh_log(*window, log_lines);
          std::cout << "export-mesh: " << fem->status() << '\n';
        });
    if (!accepted) {
      window->set_busy(false);
      window->set_status("The mesh job could not be started");
    }
  });

  window->on_run_solver([&]() {
    if (window->get_busy()) {
      return;
    }
    window->set_busy(true);
    window->set_status("Solver running...");
    append_log(log_lines, "action", "Solve requested");
    refresh_log(*window, log_lines);
    const bool accepted = runner.submit(
        [fem]() { fem->run_solver(); },
        [&]() {
          window->set_busy(false);
          window->set_status(slint::SharedString(fem->status()));
          append_log(log_lines, "info", fem->status());
          refresh_log(*window, log_lines);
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
  window->on_load_results([&]() {
    const std::string path(window->get_result_path());
    try {
      const fem::ResultSummary summary = fem::result_summary_from_file(path);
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
      append_log(log_lines, "info", "Loaded results from " + path);
    } catch (const std::exception &error) {
      window->set_result_backend("-");
      window->set_result_status("no results");
      window->set_result_iterations("-");
      window->set_result_outputs(
          std::make_shared<slint::VectorModel<slint::SharedString>>());
      window->set_result_error(slint::SharedString(error.what()));
      window->set_status("Cannot load results");
      append_log(log_lines, "error", std::string("Cannot load results: ") + error.what());
    }
    refresh_log(*window, log_lines);
  });

#if defined(__EMSCRIPTEN__) && defined(FEM_UI_WEB_TEST_HOOKS)
  // Browser-test hooks (scripts/test_web_ui.mjs): drive the same callbacks the
  // widgets emit and read back the properties the event loop wrote.
  WebTestHooks web_test_hooks;
  web_test_hooks.select_results = [&] {
    const fem::StudyEntry *entry = project.find_study(project.active_study());
    if (entry == nullptr) {
      return;
    }
    const fem::ModuleInfo &module = fem::module_info(entry->module);
    select_node(step_node_id(entry->id, module.steps.size() - 1));
  };
  web_test_hooks.set_mesh_path = [&](const std::string &path) {
    window->invoke_mesh_path_set(slint::SharedString(path));
  };
  web_test_hooks.seed_study = [&] {
    fem::StudyEntry *entry = project.find_study(project.active_study());
    if (entry == nullptr) {
      return;
    }
    entry->study.materials["domain"] = "E=210000;nu=0.3";
    entry->study.solver_parameters["degree"] = "1";
    entry->study.solver_parameters["tolerance"] = "1e-10";
    // A real solve needs constraints and a load. The window cannot edit
    // boundary conditions yet, so seed the pair tests/test_fem_sidecar_http.cc
    // submits: the bottom face fixed, a traction on the top face.
    if (entry->study.boundary_conditions.empty()) {
      entry->study.boundary_conditions["boundary_1"] = "fixed";
      entry->study.boundary_conditions["boundary_2"] = "traction=100";
    }
    refresh_details(*window, project, selected_node);
  };
  web_test_hooks.submit_study = [&] { window->invoke_submit_study(); };
  web_test_hooks.result_json = [&] {
    std::ostringstream out;
    out << "{\"details_kind\":\"" << json_escape(std::string(window->get_details_kind()))
        << "\",\"selected_node\":\"" << json_escape(std::string(window->get_selected_node()))
        << "\",\"details_mesh_path\":\""
        << json_escape(std::string(window->get_details_mesh_path()))
        << "\",\"result_backend\":\"" << json_escape(std::string(window->get_result_backend()))
        << "\",\"result_status\":\"" << json_escape(std::string(window->get_result_status()))
        << "\",\"result_iterations\":\""
        << json_escape(std::string(window->get_result_iterations()))
        << "\",\"result_error\":\"" << json_escape(std::string(window->get_result_error()))
        << "\",\"busy\":" << (window->get_busy() ? "true" : "false") << ",\"status\":\""
        << json_escape(std::string(window->get_status())) << "\",\"result_outputs\":[";
    const auto outputs = window->get_result_outputs();
    if (outputs != nullptr) {
      for (int row = 0; row < outputs->row_count(); ++row) {
        if (row != 0) {
          out << ',';
        }
        const auto value = outputs->row_data(row);
        out << '"' << json_escape(value.has_value() ? std::string(*value) : std::string())
            << '"';
      }
    }
    out << "]}";
    return out.str();
  };
  g_web_test_hooks = &web_test_hooks;
#endif

  window->run();
  return 0;
}
