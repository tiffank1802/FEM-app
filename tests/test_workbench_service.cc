#include <fem/api/workbench_service.h>
#include <fem/io/json.h>

#include <chrono>
#include <filesystem>
#include <iostream>
#include <string>

namespace {

int failures = 0;

void check(const bool condition, const std::string &what) {
  if (!condition) {
    std::cerr << "FAIL: " << what << '\n';
    ++failures;
  }
}

void check_ok(const fem::CommandResult &result, const std::string &what) {
  check(result.ok, what + " succeeds");
  check(result.error.empty(), what + " has no error");
  if (!result.ok) {
    std::cerr << "      error: " << result.error << '\n';
  }
}

void check_error(const fem::CommandResult &result, const std::string &needle,
                 const std::string &what) {
  check(!result.ok, what + " fails");
  check(result.output.empty(), what + " returns no output");
  check(result.error.find(needle) != std::string::npos,
        what + " reports '" + needle + "' (got: " + result.error + ")");
}

using JsonValue = fem::detail::JsonValue;

JsonValue parse(const std::string &json) {
  return fem::detail::JsonParser(json).parse_document();
}

const JsonValue *member(const JsonValue &object, const char *key) {
  return fem::detail::find_member(object, key);
}

std::string string_member(const JsonValue &object, const char *key) {
  const JsonValue *value = member(object, key);
  if (value == nullptr || value->type != JsonValue::Type::String) {
    return {};
  }
  return value->string_value;
}

bool bool_member(const JsonValue &object, const char *key) {
  const JsonValue *value = member(object, key);
  return value != nullptr && value->type == JsonValue::Type::Bool && value->bool_value;
}

double number_member(const JsonValue &object, const char *key) {
  const JsonValue *value = member(object, key);
  return value != nullptr && value->type == JsonValue::Type::Number ? value->number_value : -1.0;
}

/// Quotes a string for a JSON document. Test values are plain names and
/// filesystem paths without quotes or backslashes.
std::string quote(const std::string &value) { return '"' + value + '"'; }

std::string field(const std::string &key, const std::string &value) {
  return quote(key) + ": " + quote(value);
}

} // namespace

int main() {
  namespace fs = std::filesystem;

  const fs::path directory =
      fs::temp_directory_path() /
      ("fem_workbench_service_" +
       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  fs::create_directories(directory);
  const std::string project_path = (directory / "demo.femproj").string();
  const std::string saved_path = (directory / "saved.femproj").string();

  const char *const command_ids[] = {
      "project.create", "project.open",   "project.save",    "project.rename",
      "project.info",   "study.create",   "study.clone",     "study.rename",
      "study.delete",   "study.activate", "study.list",      "result.summary",
      "mesh.inspect",   "material.assign", "bc.edit",        "solver.schema",
      "verification.status",
  };

  // Happy path: create, add studies, save, reopen, clone, rename, activate,
  // list, delete, save as.
  {
    fem::WorkbenchService service;

    check(service.commands().size() == 17, "seventeen commands are registered");
    for (const char *id : command_ids) {
      check(service.commands().has(id), std::string("command registered: ") + id);
    }

    {
      const auto result =
          service.run("project.create",
                      "{" + field("name", "Demo") + ", " + field("path", project_path) + "}");
      check_ok(result, "project.create");
      check(string_member(parse(result.output), "name") == "Demo",
            "project.create returns the project document");
      check(service.project().name() == "Demo", "project.create updates the open project");
      check(service.path() == project_path, "project.create remembers the path");
    }

    {
      const auto result = service.run("project.info");
      check_ok(result, "project.info");
      const JsonValue document = parse(result.output);
      check(string_member(document, "name") == "Demo", "project.info reports the name");
      check(string_member(document, "path") == project_path, "project.info reports the path");
      check(number_member(document, "study_count") == 0, "project.info reports zero studies");
      const JsonValue *studies = member(document, "studies");
      check(studies != nullptr && studies->type == JsonValue::Type::Array &&
                studies->array.empty(),
            "project.info lists no studies");
    }

    {
      const auto first = service.run(
          "study.create", "{" + field("name", "Structural") + ", " + field("module", "static_structural") + "}");
      check_ok(first, "study.create (structural)");
      const JsonValue document = parse(first.output);
      check(string_member(document, "id") == "study-1", "first study gets a generated id");
      check(bool_member(document, "active"), "first study becomes active");

      const auto second = service.run(
          "study.create", "{" + field("name", "Thermal") + ", " + field("module", "thermal") + "}");
      check_ok(second, "study.create (thermal)");
      const JsonValue second_document = parse(second.output);
      check(string_member(second_document, "id") == "study-2", "second study gets the next id");
      check(!bool_member(second_document, "active"), "second study is not active");
    }

    {
      const auto saved = service.run("project.save");
      check_ok(saved, "project.save without a path");
      check(fs::exists(project_path), "project.save writes the project file");
      check(string_member(parse(saved.output), "path") == project_path,
            "project.save reports the path");

      const auto opened =
          service.run("project.open", "{" + field("path", project_path) + "}");
      check_ok(opened, "project.open");
      check(service.project().studies().size() == 2, "project.open restores the studies");
      check(service.project().active_study() == "study-1",
            "project.open restores the active study");
      check(service.project().name() == "Demo", "project.open restores the name");
    }

    {
      const auto result = service.run("study.clone", "{" + field("id", "study-1") + "}");
      check_ok(result, "study.clone");
      const JsonValue document = parse(result.output);
      check(string_member(document, "id") == "study-3", "clone gets a new id");
      check(string_member(document, "name") == "Structural copy", "clone gets a derived name");
      check(string_member(document, "module") == "static_structural",
            "clone keeps the module");

      const auto second = service.run("study.clone", "{" + field("id", "study-1") + "}");
      check_ok(second, "study.clone twice");
      check(string_member(parse(second.output), "name") == "Structural copy 2",
            "clone disambiguates the name");
    }

    {
      const auto result = service.run(
          "study.rename", "{" + field("id", "study-3") + ", " + field("name", "Structural variant") + "}");
      check_ok(result, "study.rename");
      check(string_member(parse(result.output), "name") == "Structural variant",
            "study.rename returns the new name");
      check(service.project().find_study("study-3")->name == "Structural variant",
            "study.rename updates the project");
    }

    {
      const auto result = service.run("study.activate", "{" + field("id", "study-3") + "}");
      check_ok(result, "study.activate");
      check(string_member(parse(result.output), "active_study") == "study-3",
            "study.activate selects the study");
    }

    {
      const auto result = service.run("study.list");
      check_ok(result, "study.list");
      const JsonValue document = parse(result.output);
      check(string_member(document, "active_study") == "study-3",
            "study.list reports the active study");
      const JsonValue *studies = member(document, "studies");
      check(studies != nullptr && studies->array.size() == 4,
            "study.list returns every study");
      int active = 0;
      if (studies != nullptr) {
        for (const JsonValue &entry : studies->array) {
          if (bool_member(entry, "active")) {
            ++active;
          }
        }
      }
      check(active == 1, "exactly one study is active");
    }

    {
      const auto result = service.run("study.delete", "{" + field("id", "study-3") + "}");
      check_ok(result, "study.delete");
      check(string_member(parse(result.output), "active_study") == "study-1",
            "deleting the active study falls back to the first remaining one");
      check(service.project().find_study("study-3") == nullptr, "deleted study is gone");
    }

    {
      const auto saved = service.run("project.save", "{" + field("path", saved_path) + "}");
      check_ok(saved, "project.save to an explicit path");
      check(service.path() == saved_path, "project.save updates the current path");

      const auto opened = service.run("project.open", "{" + field("path", saved_path) + "}");
      check_ok(opened, "project.open after save as");
      check(service.project().studies().size() == 3, "saved project keeps three studies");
    }
  }

  // Error cases: every failure is a CommandResult error, never an exception.
  {
    fem::WorkbenchService service;

    {
      const auto info = service.run("project.info");
      check_ok(info, "project.info on a fresh service");
      const JsonValue document = parse(info.output);
      check(string_member(document, "name") == "Untitled project",
            "fresh service starts on the default project");
      check(string_member(document, "path").empty(), "fresh service has no path");
    }

    check_ok(service.run("project.create", "{" + field("name", "Errors") + "}"),
             "project.create (errors)");
    check_ok(service.run("study.create",
                         "{" + field("name", "Base") + ", " + field("module", "modal") + "}"),
             "study.create (errors)");

    check_error(service.run("study.create",
                            "{" + field("name", "Base") + ", " + field("module", "thermal") + "}"),
                "duplicate study name", "duplicate study name");
    check_error(service.run("study.create",
                            "{" + field("name", "Warp") + ", " + field("module", "warp") + "}"),
                "unknown module id", "invalid module");
    check_error(service.run("study.create", "{" + field("name", "No module") + "}"),
                "missing field 'module'", "missing module field");
    check_error(service.run("study.create",
                            "{" + field("name", "") + ", " + field("module", "modal") + "}"),
                "must not be empty", "empty study name");
    check_error(service.run("study.rename",
                            "{" + field("id", "nope") + ", " + field("name", "X") + "}"),
                "unknown study id", "rename unknown id");
    check_error(service.run("study.clone", "{" + field("id", "nope") + "}"),
                "unknown study id", "clone unknown id");
    check_error(service.run("study.activate", "{" + field("id", "nope") + "}"),
                "unknown study id", "activate unknown id");
    check_error(service.run("study.delete", "{" + field("id", "nope") + "}"),
                "unknown study id", "delete unknown id");
    check_ok(service.run("study.create",
                         "{" + field("name", "Other") + ", " + field("module", "thermal") + "}"),
             "study.create (second)");
    check_error(service.run("study.rename",
                            "{" + field("id", "study-2") + ", " + field("name", "Base") + "}"),
                "duplicate study name", "rename to a duplicate name");
    check_error(service.run("project.rename", "{" + field("name", "") + "}"),
                "must not be empty", "empty project name");
    check_error(service.run("project.open",
                            "{" + field("path", (directory / "missing.femproj").string()) + "}"),
                "cannot open", "missing project file");
    check_error(service.run("project.save",
                            "{" + field("path", (directory / "no-such-dir" / "x.femproj").string()) + "}"),
                "cannot write", "unwritable project path");
    check_error(service.run("project.frobnicate"), "unknown command", "unknown command");
    check_error(service.run("study.list", "{oops"), "malformed JSON", "malformed input");
    check_error(service.run("study.list", "[]"), "must be a JSON object",
                "non-object input");
  }

  {
    fem::WorkbenchService service;
    check_error(service.run("project.save"), "no project path", "save without a path");
  }

  fs::remove_all(directory);
  return failures == 0 ? 0 : 1;
}
