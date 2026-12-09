#pragma once

#include <fem/modules/module_catalog.h>
#include <fem/study/study.h>

#include <istream>
#include <string>
#include <string_view>
#include <vector>

namespace fem {

/// One study in a project.
///
/// The entry pairs a stable machine id and a user-facing name with the
/// analysis module and the serialisable study payload. `module` mirrors
/// `study.module` and is kept in sync by Project; it is stored once in the
/// project document.
struct StudyEntry {
  std::string id;
  std::string name;
  ModuleId module = ModuleId::static_structural;
  Study study;
};

/// In-memory project document: the model behind the workbench UI.
///
/// A project owns an ordered list of studies and remembers which one is
/// active. It has no Slint dependency, so it is testable on its own and can be
/// reused by a CLI or a future web backend. Study ids are generated
/// ("study-1", "study-2", ...) and names are unique inside one project.
///
/// The JSON form is documented in docs/ansys-ui.md and is read with the
/// header-only parser in fem/io/json.h.
class Project {
public:
  Project() = default;
  explicit Project(std::string name);

  const std::string &name() const { return name_; }
  /// Throws std::invalid_argument when the name is empty.
  void set_name(std::string name);

  const std::vector<StudyEntry> &studies() const { return studies_; }

  const StudyEntry *find_study(std::string_view id) const;
  StudyEntry *find_study(std::string_view id);

  /// Adds a study with a generated id and returns it.
  ///
  /// The first study added to an empty project becomes active. Throws
  /// std::invalid_argument when the name is empty or already used. The
  /// returned reference is invalidated by later insertions or removals.
  StudyEntry &add_study(std::string name, ModuleId module);

  /// Removes a study by id. When the active study is removed, the first
  /// remaining study becomes active (or the active id is cleared). Returns
  /// false when the id is unknown.
  bool remove_study(std::string_view id);

  const std::string &active_study() const { return active_study_; }
  /// Selects a study. An empty id clears the selection; an unknown id throws
  /// std::out_of_range.
  void set_active_study(std::string_view id);

  /// Serialises the project to a stable JSON document.
  std::string to_json() const;

  /// Reads a project from JSON.
  ///
  /// Throws std::runtime_error on malformed JSON, unknown fields, wrong field
  /// types, an unknown module id, duplicate or empty ids/names, or an
  /// active_study that does not match a study.
  static Project from_json(std::istream &input);
  /// Reads a project from a JSON file. The file path is included in errors.
  static Project from_json(const std::string &path);

private:
  std::string next_study_id() const;

  std::string name_ = "Untitled project";
  std::vector<StudyEntry> studies_;
  std::string active_study_;
};

} // namespace fem
