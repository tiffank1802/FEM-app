#include <fem/project/project.h>

#include <iostream>
#include <sstream>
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
void check_throws(Function &&function, const char *what, const std::string &needle) {
  try {
    function();
  } catch (const std::exception &exception) {
    const std::string message = exception.what();
    if (message.find(needle) == std::string::npos) {
      std::cerr << "FAIL: " << what << " (message: " << message << ")\n";
      ++failures;
    }
    return;
  }
  std::cerr << "FAIL: " << what << " (no exception)\n";
  ++failures;
}

fem::Project parse(const std::string &json) {
  std::istringstream input(json);
  return fem::Project::from_json(input);
}

} // namespace

int main() {
  // Defaults.
  {
    const fem::Project project;
    check(project.name() == "Untitled project", "default project name");
    check(project.studies().empty(), "a new project has no studies");
    check(project.active_study().empty(), "a new project has no active study");
  }

  // Adding, finding, activating and removing studies.
  {
    fem::Project project("Demo");
    const std::string first_id =
        project.add_study("Static structural 1", fem::ModuleId::static_structural).id;
    check(first_id == "study-1", "first generated id");
    check(project.active_study() == first_id, "first study becomes active");

    const std::string second_id =
        project.add_study("Modal 1", fem::ModuleId::modal).id;
    check(second_id == "study-2", "second generated id");
    check(project.active_study() == first_id, "adding does not steal the active study");

    const fem::StudyEntry *second = project.find_study(second_id);
    check(second != nullptr, "find_study finds an existing study");
    check(second->module == fem::ModuleId::modal, "entry keeps its module");
    check(second->study.module == fem::ModuleId::modal,
          "study module mirrors the entry module");
    check(project.find_study("nope") == nullptr, "find_study misses an unknown id");

    project.set_active_study(second_id);
    check(project.active_study() == second_id, "set_active_study selects a study");
    check_throws([&] { project.set_active_study("nope"); },
                 "unknown active study is rejected", "unknown study id");

    project.set_active_study("");
    check(project.active_study().empty(), "an empty id clears the active study");
    project.set_active_study(second_id);

    check(project.remove_study(second_id), "remove_study removes");
    check(project.find_study(second_id) == nullptr, "removed study is gone");
    check(project.active_study() == first_id, "active study falls back after removal");
    check(!project.remove_study(second_id), "removing twice reports false");

    check(project.remove_study(first_id), "removing the last study succeeds");
    check(project.active_study().empty(), "no active study when the project is empty");
  }

  // Name validation.
  {
    fem::Project project("Demo");
    check_throws([&] { project.add_study("", fem::ModuleId::thermal); },
                 "empty study name is rejected", "must not be empty");
    project.add_study("Thermal 1", fem::ModuleId::thermal);
    check_throws([&] { project.add_study("Thermal 1", fem::ModuleId::modal); },
                 "duplicate study name is rejected", "duplicate study name");
    check_throws([&] { project.set_name(""); }, "empty project name is rejected",
                 "must not be empty");
  }

  // JSON round-trip.
  {
    fem::Project original("Plate study");
    const std::string structural_id =
        original.add_study("Structural", fem::ModuleId::static_structural).id;
    {
      fem::StudyEntry *structural = original.find_study(structural_id);
      structural->study.mesh_path = "fixtures/3d/plate_from_step.msh";
      structural->study.materials["steel"] = "E=210000;nu=0.3";
      structural->study.boundary_conditions["bottom"] = "fixed";
      structural->study.boundary_conditions["top"] = "traction=100";
      structural->study.solver_parameters["tolerance"] = "1e-10";
    }
    // add_study can reallocate the study vector: copy the expected payload
    // before adding the second study.
    const fem::Study expected = original.find_study(structural_id)->study;

    original.add_study("Thermal", fem::ModuleId::thermal);
    original.set_active_study(structural_id);

    const std::string json = original.to_json();
    const fem::Project parsed = parse(json);
    check(parsed.name() == original.name(), "project name round-trips");
    check(parsed.active_study() == structural_id, "active study round-trips");
    check(parsed.studies().size() == 2, "study count round-trips");

    const fem::StudyEntry *entry = parsed.find_study(structural_id);
    check(entry != nullptr, "study id round-trips");
    check(entry->name == "Structural", "study name round-trips");
    check(entry->module == fem::ModuleId::static_structural, "study module round-trips");
    check(entry->study.module == fem::ModuleId::static_structural,
          "embedded study module is restored");
    check(entry->study.mesh_path == "fixtures/3d/plate_from_step.msh",
          "mesh path round-trips");
    check(entry->study.materials == expected.materials, "materials round-trip");
    check(entry->study.boundary_conditions == expected.boundary_conditions,
          "boundary conditions round-trip");
    check(entry->study.solver_parameters == expected.solver_parameters,
          "solver parameters round-trip");

    check(parse(original.to_json()).studies().size() == parsed.studies().size(),
          "a second round-trip is stable");
  }

  // Escaped strings.
  {
    fem::Project project("Quote \" project");
    fem::StudyEntry &entry = project.add_study("line\nname\\x", fem::ModuleId::acoustics);
    entry.study.materials["key\""] = "value\nwith\ttabs";
    const fem::Project parsed = parse(project.to_json());
    check(parsed.name() == project.name(), "escaped project name round-trips");
    check(parsed.studies().front().name == entry.name, "escaped study name round-trips");
    check(parsed.studies().front().study.materials == entry.study.materials,
          "escaped map entries round-trip");
  }

  // Documents without optional data.
  {
    const fem::Project parsed = parse(
        R"({"name":"Minimal","studies":[{"id":"a","name":"A","module":"thermal","study":{}}]})");
    check(parsed.name() == "Minimal", "minimal project name");
    check(parsed.active_study().empty(), "active study is optional");
    check(parsed.studies().front().study.mesh_path.empty(), "mesh path is optional");
    check(parsed.studies().front().study.materials.empty(), "materials are optional");
  }

  // Rejected documents.
  check_throws([] { parse("{oops"); }, "malformed JSON is rejected", "malformed JSON");
  check_throws([] { parse("[]"); }, "non-object document is rejected", "must be an object");
  check_throws([] { parse(R"({"name":"P"})"); }, "missing studies is rejected", "studies");
  check_throws([] { parse(R"({"name":"","studies":[]})"); },
               "empty project name is rejected", "must not be empty");
  check_throws([] { parse(R"({"name":"P","studies":{}})"); },
               "non-array studies is rejected", "must be an array");
  check_throws(
      [] {
        parse(R"({"name":"P","surprise":1,"studies":[]})");
      },
      "unknown top-level field is rejected", "unknown field");
  check_throws(
      [] {
        parse(R"({"name":"P","studies":[{"id":"a","name":"A","module":"thermal","study":{"surprise":1}}]})");
      },
      "unknown study field is rejected", "unknown field");
  check_throws(
      [] {
        parse(R"({"name":"P","studies":[{"id":"a","name":"A","module":"nope","study":{}}]})");
      },
      "unknown module is rejected", "unknown module id");
  check_throws(
      [] {
        parse(R"({"name":"P","studies":[{"id":"a","name":"","module":"thermal","study":{}}]})");
      },
      "empty study name is rejected", "must not be empty");
  check_throws(
      [] {
        parse(R"({"name":"P","studies":[{"id":"","name":"A","module":"thermal","study":{}}]})");
      },
      "empty study id is rejected", "must not be empty");
  check_throws(
      [] {
        parse(R"({"name":"P","studies":[
          {"id":"a","name":"A","module":"thermal","study":{}},
          {"id":"a","name":"B","module":"thermal","study":{}}]})");
      },
      "duplicate ids are rejected", "duplicate study id");
  check_throws(
      [] {
        parse(R"({"name":"P","studies":[
          {"id":"a","name":"A","module":"thermal","study":{}},
          {"id":"b","name":"A","module":"thermal","study":{}}]})");
      },
      "duplicate names are rejected", "duplicate study name");
  check_throws(
      [] {
        parse(R"({"name":"P","active_study":"nope","studies":[]})");
      },
      "unknown active study is rejected", "does not match a study");
  check_throws(
      [] {
        parse(R"({"name":"P","studies":[{"id":"a","name":"A","module":"thermal","study":{"materials":{"a":1}}}]})");
      },
      "non-string material value is rejected", "materials.a");
  check_throws(
      [] {
        parse(R"({"name":"P","studies":[{"id":1,"name":"A","module":"thermal","study":{}}]})");
      },
      "non-string study id is rejected", "must be a string");

  return failures == 0 ? 0 : 1;
}
