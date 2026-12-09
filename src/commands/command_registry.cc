#include <fem/commands/command_registry.h>

#include <algorithm>
#include <cctype>
#include <stdexcept>
#include <string>
#include <utility>

namespace fem {

namespace {

bool is_valid_id(const std::string &id) {
  if (id.empty() || id.front() == '.' || id.back() == '.') {
    return false;
  }
  return std::all_of(id.begin(), id.end(), [](const unsigned char character) {
    return std::islower(character) != 0 || std::isdigit(character) != 0 ||
           character == '.' || character == '_' || character == '-';
  });
}

std::string lowercase(std::string text) {
  std::transform(text.begin(), text.end(), text.begin(), [](const unsigned char character) {
    return static_cast<char>(std::tolower(character));
  });
  return text;
}

bool contains(const std::string &haystack, const std::string &needle) {
  return haystack.find(needle) != std::string::npos;
}

} // namespace

void CommandRegistry::register_command(CommandInfo info, CommandHandler handler) {
  if (!is_valid_id(info.id)) {
    throw std::invalid_argument(
        "command id '" + info.id +
        "' is invalid: use lowercase letters, digits, '.', '_' or '-'");
  }
  if (!handler) {
    throw std::invalid_argument("command '" + info.id + "' has no handler");
  }
  if (commands_.count(info.id) != 0) {
    throw std::invalid_argument("command '" + info.id + "' is already registered");
  }
  const std::string id = info.id;
  commands_.emplace(id, Entry{std::move(info), std::move(handler)});
}

bool CommandRegistry::has(const std::string &id) const { return commands_.count(id) != 0; }

const CommandInfo &CommandRegistry::describe(const std::string &id) const {
  return commands_.at(id).info;
}

CommandResult CommandRegistry::run(const std::string &id, const std::string &input_json) const {
  const auto found = commands_.find(id);
  if (found == commands_.end()) {
    return {false, "", "unknown command '" + id + "'"};
  }

  try {
    return found->second.handler(input_json);
  } catch (const std::exception &exception) {
    return {false, "", "command '" + id + "' failed: " + exception.what()};
  } catch (...) {
    return {false, "", "command '" + id + "' failed with an unknown error"};
  }
}

std::vector<CommandInfo> CommandRegistry::list() const {
  std::vector<CommandInfo> commands;
  commands.reserve(commands_.size());
  for (const auto &[id, entry] : commands_) {
    (void)id;
    commands.push_back(entry.info);
  }
  return commands;
}

std::vector<CommandInfo> CommandRegistry::search(const std::string &query) const {
  const std::string needle = lowercase(query);
  std::vector<CommandInfo> matches;
  for (const auto &[id, entry] : commands_) {
    (void)id;
    if (needle.empty() || contains(lowercase(entry.info.id), needle) ||
        contains(lowercase(entry.info.summary), needle) ||
        contains(lowercase(entry.info.category), needle)) {
      matches.push_back(entry.info);
    }
  }
  return matches;
}

} // namespace fem
