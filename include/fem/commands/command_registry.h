#pragma once

#include <cstddef>
#include <functional>
#include <map>
#include <string>
#include <vector>

namespace fem {

/// Metadata for one command exposed by the workbench.
///
/// The same command is reachable from the desktop UI, the web UI, the sidecar
/// and an MCP client. `input_schema` and `output_schema` are JSON schema
/// documents (kept as text so the registry has no JSON dependency).
struct CommandInfo {
  std::string id;
  std::string summary;
  std::string category;
  bool read_only = false;
  std::string input_schema = "{}";
  std::string output_schema = "{}";
};

/// Outcome of a command call.
///
/// `ok == false` is a normal application result: the command is expected to
/// report user errors this way instead of throwing across the UI boundary.
struct CommandResult {
  bool ok = false;
  std::string output;
  std::string error;
};

using CommandHandler = std::function<CommandResult(const std::string &input_json)>;

/// Registry of the workbench command surface.
///
/// Commands are addressed by a stable dotted id (for example
/// "project.create"). Handlers receive a JSON document and return a
/// JSON document or an error; exceptions are caught and converted to an error
/// result so a faulty command cannot crash the caller.
class CommandRegistry {
public:
  /// Adds a command. Throws std::invalid_argument for an empty or malformed
  /// id, a null handler, or a duplicate id.
  void register_command(CommandInfo info, CommandHandler handler);

  bool has(const std::string &id) const;

  /// Metadata of @p id. Throws std::out_of_range when it is absent.
  const CommandInfo &describe(const std::string &id) const;

  /// Runs @p id with @p input_json. Unknown ids and handler exceptions come
  /// back as an error result, never as an exception.
  CommandResult run(const std::string &id, const std::string &input_json = "{}") const;

  /// All commands, sorted by id.
  std::vector<CommandInfo> list() const;

  /// Commands whose id, summary or category contains @p query
  /// (case-insensitive). An empty query returns everything.
  std::vector<CommandInfo> search(const std::string &query) const;

  std::size_t size() const noexcept { return commands_.size(); }

private:
  struct Entry {
    CommandInfo info;
    CommandHandler handler;
  };

  std::map<std::string, Entry> commands_;
};

} // namespace fem
