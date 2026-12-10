#pragma once

#include <fem/commands/command_registry.h>
#include <fem/project/project.h>

#include <string>

namespace fem {

/// Headless workbench: the open project plus the command surface.
///
/// The service owns one Project and one CommandRegistry and registers the
/// project, study, result, mesh, material, boundary, solver and verification
/// commands of the UX/API roadmap. Every command takes a JSON document and
/// returns a JSON document (parsed with fem/io/json.h); user errors are
/// reported as CommandResult errors instead of escaping the registry, so the
/// same commands can be driven from the desktop UI, the web UI, the sidecar or
/// an MCP client.
///
/// The project document itself is serialised by Project::to_json() and
/// Project::from_json(), so the command output stays identical to the file
/// format.
class WorkbenchService {
public:
  WorkbenchService();

  WorkbenchService(const WorkbenchService &) = delete;
  WorkbenchService &operator=(const WorkbenchService &) = delete;

  const Project &project() const { return project_; }
  /// Save location of the open project; empty until create/open/save sets it.
  const std::string &path() const { return path_; }

  const CommandRegistry &commands() const { return commands_; }

  /// Runs a command. Unknown ids and handler errors are returned, never thrown.
  CommandResult run(const std::string &id, const std::string &input_json = "{}") const;

private:
  void register_commands();

  CommandResult project_create(const std::string &input);
  CommandResult project_open(const std::string &input);
  CommandResult project_save(const std::string &input);
  CommandResult project_rename(const std::string &input);
  CommandResult project_info(const std::string &input);
  CommandResult study_create(const std::string &input);
  CommandResult study_clone(const std::string &input);
  CommandResult study_rename(const std::string &input);
  CommandResult study_delete(const std::string &input);
  CommandResult study_activate(const std::string &input);
  CommandResult study_list(const std::string &input);
  CommandResult result_summary(const std::string &input);
  CommandResult mesh_inspect(const std::string &input);
  CommandResult material_assign(const std::string &input);
  CommandResult bc_edit(const std::string &input);
  CommandResult solver_schema(const std::string &input);
  CommandResult verification_status(const std::string &input);

  Project project_;
  std::string path_;
  CommandRegistry commands_;
};

} // namespace fem
