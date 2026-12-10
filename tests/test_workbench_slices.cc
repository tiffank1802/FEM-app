// Contract tests for the API slices added on top of the project/study
// commands: result.summary, mesh.inspect, material.assign, bc.edit,
// solver.schema and verification.status.
//
// Every case goes through CommandRegistry::run (via WorkbenchService::run), so
// it exercises the same dispatch path the desktop UI, the web UI, the sidecar
// and MCP clients use, including the error-to-CommandResult conversion.

#include <fem/api/workbench_service.h>
#include <fem/io/json.h>
#include <fem/materials/material_card.h>
#include <fem/results/result_summary.h>

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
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

double number_member(const JsonValue &object, const char *key) {
  const JsonValue *value = member(object, key);
  return value != nullptr && value->type == JsonValue::Type::Number ? value->number_value : -1.0;
}

bool has_member(const JsonValue &object, const char *key) { return member(object, key) != nullptr; }

const JsonValue *array_member(const JsonValue &object, const char *key) {
  const JsonValue *value = member(object, key);
  return value != nullptr && value->type == JsonValue::Type::Array ? value : nullptr;
}

bool array_contains(const JsonValue &array, const std::string &needle) {
  for (const JsonValue &entry : array.array) {
    if (entry.type == JsonValue::Type::String && entry.string_value == needle) {
      return true;
    }
  }
  return false;
}

/// Quotes a string for a JSON document. Test values are plain names and
/// filesystem paths without quotes or backslashes.
std::string quote(const std::string &value) { return '"' + value + '"'; }

std::string field(const std::string &key, const std::string &value) {
  return quote(key) + ": " + quote(value);
}

std::string fixture(const char *name) { return std::string(FIXTURE_DIR) + "/" + name; }
std::string data(const char *name) { return std::string(DATA_DIR) + "/" + name; }

} // namespace

int main() {
  namespace fs = std::filesystem;

  const fs::path directory =
      fs::temp_directory_path() /
      ("fem_workbench_slices_" +
       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  fs::create_directories(directory);
  const std::string no_such_file = (directory / "missing.json").string();
  const std::string malformed_result = (directory / "result.json").string();
  {
    std::ofstream output(malformed_result);
    output << "{oops";
  }

  fem::WorkbenchService service;

  const char *const slice_ids[] = {
      "result.summary", "mesh.inspect", "material.assign",
      "bc.edit",        "solver.schema", "verification.status",
  };
  for (const char *id : slice_ids) {
    check(service.commands().has(id), std::string("command registered: ") + id);
  }
  check(service.commands().size() == 17, "seventeen commands are registered");
  check(service.commands().describe("result.summary").read_only,
        "result.summary is read-only");
  check(service.commands().describe("mesh.inspect").read_only, "mesh.inspect is read-only");
  check(!service.commands().describe("material.assign").read_only,
        "material.assign writes to the project");
  check(!service.commands().describe("bc.edit").read_only, "bc.edit writes to the project");

  check_ok(service.run("project.create", "{" + field("name", "Slices") + "}"),
           "project.create");
  check_ok(service.run("study.create",
                       "{" + field("name", "Structural") + ", " +
                           field("module", "static_structural") + "}"),
           "study.create");

  // result.summary: reads back the sidecar document.
  {
    const auto done = service.run("result.summary", "{" + field("path", data("result.json")) + "}");
    check_ok(done, "result.summary (done)");
    const JsonValue document = parse(done.output);
    check(string_member(document, "study") == "fixtures/cad/plate.study.json",
          "result.summary reports the study file");
    check(string_member(document, "backend") == "dealii-elasticity",
          "result.summary reports the backend");
    check(string_member(document, "status") == "done", "result.summary reports the status");
    check(number_member(document, "iterations") == 18, "result.summary reports the iterations");
    check(string_member(document, "error").empty(), "a done result has an empty error");
    const JsonValue *outputs = array_member(document, "outputs");
    check(outputs != nullptr && outputs->array.size() == 1 &&
              outputs->array.front().string_value == "plate.vtu",
          "result.summary reports the outputs");
  }

  {
    const auto failed =
        service.run("result.summary", "{" + field("path", data("result_failed.json")) + "}");
    check_ok(failed, "result.summary (failed)");
    const JsonValue document = parse(failed.output);
    check(string_member(document, "status") == "failed", "failed status is reported");
    check(!has_member(document, "iterations"), "a failed result has no iterations");
    check(string_member(document, "error").find("mesh not found") != std::string::npos,
          "the failure message is reported");
  }

  check_error(service.run("result.summary", "{" + field("path", no_such_file) + "}"),
              "cannot open", "result.summary on a missing file");
  check_error(service.run("result.summary", "{" + field("path", malformed_result) + "}"),
              "malformed JSON", "result.summary on malformed JSON");
  check_error(service.run("result.summary"), "missing field 'path'",
              "result.summary without a path");

  // mesh.inspect: physical groups and counts of the 2d square fixture
  // (4 boundary lines, 4 triangles, 1 material group).
  {
    const auto result =
        service.run("mesh.inspect", "{" + field("path", fixture("2d/square.msh")) + "}");
    check_ok(result, "mesh.inspect");
    const JsonValue document = parse(result.output);
    check(string_member(document, "unit") == "mm", "mesh.inspect reports the unit");
    check(number_member(document, "element_count") == 8, "mesh.inspect counts the elements");
    check(number_member(document, "material_count") == 1,
          "mesh.inspect counts the material groups");
    check(number_member(document, "boundary_count") == 4,
          "mesh.inspect counts the boundary groups");
    const JsonValue *materials = member(document, "materials");
    check(materials != nullptr && string_member(*materials, "1") == "domain",
          "mesh.inspect names the material group");
    const JsonValue *boundaries = member(document, "boundaries");
    check(boundaries != nullptr && string_member(*boundaries, "1") == "bottom",
          "mesh.inspect names the boundary groups");
  }

  check_error(service.run("mesh.inspect", "{" + field("path", no_such_file) + "}"),
              "cannot open mesh file", "mesh.inspect on a missing file");
  check_error(service.run("mesh.inspect"), "missing field 'path'",
              "mesh.inspect without a path");

  // material.assign: properties are validated by MaterialCard and stored as
  // the card JSON under the group name.
  {
    const auto result = service.run(
        "material.assign",
        "{" + field("study", "study-1") + ", " + field("group", "domain") + ", " +
            field("material", "Steel") +
            R"(, "properties": {"young_modulus": "210 GPa", "poisson_ratio": 0.3, "density": "7.85 g/cm3"}})");
    check_ok(result, "material.assign");
    const JsonValue document = parse(result.output);
    check(string_member(document, "material") == "Steel", "material.assign reports the name");
    check(string_member(document, "group") == "domain", "material.assign reports the group");

    const fem::StudyEntry *entry = service.project().find_study("study-1");
    check(entry != nullptr && entry->study.materials.count("domain") == 1,
          "material.assign updates the study materials map");
    if (entry != nullptr) {
      const fem::MaterialCard card =
          fem::MaterialCard::from_json(entry->study.materials.at("domain"));
      check(card.name() == "Steel", "the stored card keeps the material name");
      check(card.has("young_modulus") && std::abs(*card.get("young_modulus") - 2.1e11) < 1e3,
            "210 GPa is stored in Pa");
      check(card.has("density") && std::abs(*card.get("density") - 7850.0) < 1e-6,
            "7.85 g/cm3 is stored in kg/m3");
    }

    const auto numeric = service.run(
        "material.assign",
        "{" + field("study", "study-1") + ", " + field("group", "domain") + ", " +
            field("material", "Aluminium") + R"(, "properties": {"young_modulus": 70000000000}})");
    check_ok(numeric, "material.assign with SI numbers");
    check(service.project().find_study("study-1")->study.materials.at("domain").find(
              "Aluminium") != std::string::npos,
          "a numeric property updates the card");
    check(service.project().find_study("study-1")->study.materials.size() == 1,
          "assigning the same group replaces the previous card");
  }

  check_error(
      service.run("material.assign",
                  "{" + field("study", "study-1") + ", " + field("group", "domain") + ", " +
                      field("material", "Steel") + R"(, "properties": {"bogus": 1}})"),
      "unknown material property", "unknown material property");
  check_error(
      service.run("material.assign",
                  "{" + field("study", "study-1") + ", " + field("group", "domain") + ", " +
                      field("material", "Steel") +
                      R"(, "properties": {"young_modulus": "210 furlongs"}})"),
      "unknown unit", "unknown material unit");
  check_error(
      service.run("material.assign",
                  "{" + field("study", "study-1") + ", " + field("group", "domain") + ", " +
                      field("material", "Steel") + R"(, "properties": {"density": -1}})"),
      "must be positive", "negative density");
  check_error(
      service.run("material.assign",
                  "{" + field("study", "study-1") + ", " + field("group", "domain") + ", " +
                      field("material", "Steel") + R"(, "properties": {"poisson_ratio": 0.7}})"),
      "outside (-1, 0.5)", "Poisson ratio out of range");
  check_error(
      service.run("material.assign",
                  "{" + field("study", "nope") + ", " + field("group", "domain") + ", " +
                      field("material", "Steel") + R"(, "properties": {}})"),
      "unknown study id", "material.assign on an unknown study");
  check_error(
      service.run("material.assign",
                  "{" + field("study", "study-1") + ", " + field("group", "domain") + ", " +
                      field("material", "Steel") + R"(, "properties": {"density": true}})"),
      "must be a number or a string", "non-numeric material property");
  check_error(
      service.run("material.assign",
                  "{" + field("study", "study-1") + ", " + field("group", "") + ", " +
                      field("material", "Steel") + R"(, "properties": {}})"),
      "must not be empty", "empty material group");
  check_error(
      service.run("material.assign",
                  "{" + field("study", "study-1") + ", " + field("group", "domain") + ", " +
                      field("material", "Steel") + R"(, "properties": 3})"),
      "must be an object", "properties of the wrong type");
  check_error(service.run("material.assign",
                          "{" + field("study", "study-1") + ", " + field("group", "domain") +
                              "}"),
              "missing field 'material'", "material.assign without a material");

  // bc.edit: create, update and delete one boundary condition.
  {
    const auto created =
        service.run("bc.edit", "{" + field("study", "study-1") + ", " +
                                   field("boundary", "left") + ", " + field("condition", "fixed") +
                                   "}");
    check_ok(created, "bc.edit create");
    check(string_member(parse(created.output), "action") == "created",
          "bc.edit reports a creation");
    check(service.project().find_study("study-1")->study.boundary_conditions.at("left") ==
              "fixed",
          "bc.edit stores the condition");

    const auto updated = service.run(
        "bc.edit",
        "{" + field("study", "study-1") + ", " + field("boundary", "left") + ", " +
            field("condition", "traction=100") + "}");
    check_ok(updated, "bc.edit update");
    check(string_member(parse(updated.output), "action") == "updated",
          "bc.edit reports an update");
    check(service.project().find_study("study-1")->study.boundary_conditions.at("left") ==
              "traction=100",
          "bc.edit replaces the condition");

    check_ok(service.run("bc.edit", "{" + field("study", "study-1") + ", " +
                                        field("boundary", "top") + ", " +
                                        field("condition", "fixed") + "}"),
             "bc.edit second boundary");

    const auto deleted = service.run("bc.edit", "{" + field("study", "study-1") + ", " +
                                                     field("boundary", "left") +
                                                     R"(, "condition": null})");
    check_ok(deleted, "bc.edit delete");
    check(string_member(parse(deleted.output), "action") == "deleted",
          "bc.edit reports a deletion");
    check(service.project().find_study("study-1")->study.boundary_conditions.count("left") ==
              0,
          "bc.edit removes the condition");
  }

  check_error(service.run("bc.edit", "{" + field("study", "study-1") + ", " +
                                         field("boundary", "nope") +
                                         R"(, "condition": null})"),
              "unknown boundary condition", "delete of an unknown boundary");
  check_error(service.run("bc.edit", "{" + field("study", "nope") + ", " +
                                         field("boundary", "left") + ", " +
                                         field("condition", "fixed") + "}"),
              "unknown study id", "bc.edit on an unknown study");
  check_error(service.run("bc.edit", "{" + field("study", "study-1") + ", " +
                                         field("boundary", "left") +
                                         R"(, "condition": 3})"),
              "must be a string or null", "non-string boundary condition");
  check_error(service.run("bc.edit", "{" + field("study", "study-1") + ", " +
                                         field("boundary", "left") + ", " +
                                         field("condition", "") + "}"),
              "must not be empty", "empty boundary condition");
  check_error(service.run("bc.edit", "{" + field("study", "study-1") + ", " +
                                         field("boundary", "") + ", " +
                                         field("condition", "fixed") + "}"),
              "must not be empty", "empty boundary name");
  check_error(service.run("bc.edit", "{" + field("study", "study-1") + ", " +
                                         field("boundary", "left") + "}"),
              "missing field 'condition'", "bc.edit without a condition");

  // solver.schema: workflow steps and parameter vocabulary per module.
  {
    const auto result =
        service.run("solver.schema", "{" + field("module", "static_structural") + "}");
    check_ok(result, "solver.schema (static_structural)");
    const JsonValue document = parse(result.output);
    check(string_member(document, "name") == "Static structural",
          "solver.schema reports the module name");
    check(string_member(document, "status") == "prototype",
          "solver.schema reports the catalogue status");
    const JsonValue *steps = array_member(document, "steps");
    check(steps != nullptr && steps->array.size() == 6, "solver.schema returns the steps");
    const JsonValue *parameters = member(document, "parameters");
    const JsonValue *common =
        parameters != nullptr ? member(*parameters, "common") : nullptr;
    const JsonValue *specific =
        parameters != nullptr ? member(*parameters, "module") : nullptr;
    check(common != nullptr && array_contains(*common, "degree"),
          "common parameters include degree");
    check(common != nullptr && array_contains(*common, "tolerance"),
          "common parameters include tolerance");
    check(specific != nullptr && array_contains(*specific, "load_steps"),
          "structural parameters include load_steps");
  }

  {
    const auto result = service.run("solver.schema", "{" + field("module", "thermal") + "}");
    check_ok(result, "solver.schema (thermal)");
    const JsonValue document = parse(result.output);
    check(string_member(document, "status") == "planned",
          "planned modules report their status");
    const JsonValue *parameters = member(document, "parameters");
    const JsonValue *specific =
        parameters != nullptr ? member(*parameters, "module") : nullptr;
    check(specific != nullptr && array_contains(*specific, "relaxation"),
          "thermal parameters include relaxation");
  }

  check_error(service.run("solver.schema", "{" + field("module", "warp") + "}"),
              "unknown module id", "solver.schema on an unknown module");
  check_error(service.run("solver.schema"), "missing field 'module'",
              "solver.schema without a module");

  // verification.status: catalogue status plus the documented verification
  // matrix.
  {
    const auto result = service.run("verification.status",
                                    "{" + field("module", "static_structural") + "}");
    check_ok(result, "verification.status (static_structural)");
    const JsonValue document = parse(result.output);
    check(string_member(document, "status") == "prototype",
          "verification.status reports the catalogue status");
    const JsonValue *verification = member(document, "verification");
    const JsonValue *labels =
        verification != nullptr ? member(*verification, "labels") : nullptr;
    const JsonValue *cases =
        verification != nullptr ? member(*verification, "cases") : nullptr;
    check(labels != nullptr && array_contains(*labels, "structural"),
          "structural verification labels are listed");
    check(cases != nullptr && array_contains(*cases, "tension_patch"),
          "structural verification cases are listed");
  }

  {
    const auto result =
        service.run("verification.status", "{" + field("module", "thermal") + "}");
    check_ok(result, "verification.status (thermal)");
    const JsonValue document = parse(result.output);
    const JsonValue *verification = member(document, "verification");
    const JsonValue *cases =
        verification != nullptr ? member(*verification, "cases") : nullptr;
    check(cases != nullptr && array_contains(*cases, "mms_heat_quad"),
          "thermal verification cases are listed");
  }

  {
    const auto result = service.run("verification.status", "{" + field("module", "cfd") + "}");
    check_ok(result, "verification.status (cfd)");
    const JsonValue document = parse(result.output);
    check(string_member(document, "status") == "planned", "cfd is planned");
    const JsonValue *verification = member(document, "verification");
    const JsonValue *cases =
        verification != nullptr ? member(*verification, "cases") : nullptr;
    check(cases != nullptr && cases->array.empty(), "planned modules have no cases yet");
  }

  check_error(service.run("verification.status", "{" + field("module", "warp") + "}"),
              "unknown module id", "verification.status on an unknown module");
  check_error(service.run("verification.status"), "missing field 'module'",
              "verification.status without a module");

  fs::remove_all(directory);
  return failures == 0 ? 0 : 1;
}
