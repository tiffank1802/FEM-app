#include <fem/commands/command_registry.h>

#include <iostream>
#include <stdexcept>
#include <string>

namespace {

int failures = 0;

void check(bool condition, const char *what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

template <typename Function>
void check_throws(Function &&function, const char *what) {
  try {
    function();
  } catch (const std::exception &) {
    return;
  }
  std::cerr << "FAIL: " << what << " (no exception)\n";
  ++failures;
}

fem::CommandInfo info(std::string id, std::string summary, std::string category,
                      const bool read_only = false) {
  fem::CommandInfo result;
  result.id = std::move(id);
  result.summary = std::move(summary);
  result.category = std::move(category);
  result.read_only = read_only;
  return result;
}

} // namespace

int main() {
  fem::CommandRegistry registry;

  check(registry.size() == 0, "registry starts empty");
  check(registry.list().empty(), "empty registry lists nothing");

  registry.register_command(
      info("project.echo", "Echo the input document", "project", true),
      [](const std::string &input) { return fem::CommandResult{true, input, ""}; });

  registry.register_command(info("study.fail", "Always fails", "study"),
                            [](const std::string &) -> fem::CommandResult {
                              throw std::runtime_error("boom");
                            });

  check(registry.size() == 2, "two commands are registered");
  check(registry.has("project.echo"), "has() finds a registered id");
  check(!registry.has("project.missing"), "has() rejects an unknown id");

  {
    const auto result = registry.run("project.echo", R"({"a":1})");
    check(result.ok, "known command succeeds");
    check(result.output == R"({"a":1})", "handler receives and returns the document");
    check(result.error.empty(), "successful command has no error");
  }

  {
    const auto result = registry.run("project.missing");
    check(!result.ok, "unknown command fails");
    check(result.error.find("project.missing") != std::string::npos,
          "unknown command names the id");
  }

  {
    const auto result = registry.run("study.fail");
    check(!result.ok, "throwing handler is converted to an error result");
    check(result.error.find("boom") != std::string::npos, "error keeps the handler message");
  }

  {
    const auto listed = registry.list();
    check(listed.size() == 2, "list returns both commands");
    check(listed[0].id == "project.echo", "list is sorted by id (first)");
    check(listed[1].id == "study.fail", "list is sorted by id (second)");
    check(listed[0].read_only, "metadata is preserved");
  }

  {
    const auto described = registry.describe("project.echo");
    check(described.summary == "Echo the input document", "describe returns the metadata");
    check_throws([&] { registry.describe("project.missing"); },
                 "describe throws for an unknown id");
  }

  {
    check(registry.search("echo").size() == 1, "search matches the id/summary");
    check(registry.search("PROJECT").size() == 1, "search is case-insensitive");
    check(registry.search("study").size() == 1, "search matches the category");
    check(registry.search("zzz").empty(), "search rejects a non-match");
    check(registry.search("").size() == 2, "empty search returns everything");
  }

  check_throws(
      [&] {
        registry.register_command(info("project.echo", "duplicate", "project"),
                                  [](const std::string &) { return fem::CommandResult{true, "", ""}; });
      },
      "duplicate id is rejected");

  check_throws(
      [&] {
        registry.register_command(info("Bad Id", "invalid", "project"),
                                  [](const std::string &) { return fem::CommandResult{true, "", ""}; });
      },
      "malformed id is rejected");

  check_throws(
      [&] { registry.register_command(info("project.null", "null", "project"), {}); },
      "null handler is rejected");

  return failures == 0 ? 0 : 1;
}
