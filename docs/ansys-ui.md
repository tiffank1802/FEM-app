# ANSYS-like workbench UI

Status: implemented shell, 2026-12-09. See `docs/ansys-coverage.md` for the
product scope and `docs/adr/0006-modular-workbench.md` for the decision.

The Slint shell follows the ANSYS Workbench arrangement: a toolbar, a project
navigator on the left, a schematic and viewport in the centre, a context panel
on the right and a message log at the bottom. Everything it shows is pushed
from the C++ project model; the `.slint` files contain layout and static
labels, not design data.

## Layout

```
+--------------------------------------------------------------------------+
| FEM Studio | <project name> | <active module>   [New study] [Open STEP]   |
|                                                [Mesh] [Solve]            |
+---------------------+------------------------------------+---------------+
| TOOLBOX             | SCHEMATIC         | VIEWPORT        | DETAILS       |
|  Structures         |  <active study>   |                 | <selected     |
|   Static structural |  (1) Geometry     |   grid + axes   |  node fields> |
|   Modal             |  (2) Mesh         |                 |               |
|  Thermal            |  (3) Materials    |                 | result widgets|
|  ...                |  ...              |                 | when Results  |
+---------------------+-------------------+-----------------+---------------+
| PROJECT             |                                                  |
|  Project            |                                                  |
|   Study 1           |                                                  |
|    Geometry         |                                                  |
|    Mesh             |                                                  |
|    ...              |                                                  |
+--------------------------------------------------------------------------+
| MESSAGE LOG  (newest first)                                              |
+--------------------------------------------------------------------------+
| status bar: state dot | message | active module                          |
+--------------------------------------------------------------------------+
```

| Area | Slint component | Driven by |
|---|---|---|
| Toolbar | `MainWindow` | `project-name`, `active-module` |
| Toolbox | `components/module_toolbox.slint` | `fem::module_catalog()` |
| Project tree | `components/project_tree.slint` | flattened `Project -> studies -> steps` |
| Schematic | `components/schematic.slint` | workflow steps of the active study |
| Viewport | `components/viewport.slint` | active study name, busy state |
| Details | `components/details_panel.slint` | selected node + study payload |
| Message log | `components/log_panel.slint` | C++ log lines |
| Status bar | `components/status_bar.slint` | status, active module, busy flag |

The components are dumb: they render `[TreeNode]`, `[StepCard]`,
`[DetailField]` and `[LogLine]` models and emit callbacks
(`node-selected`, `step-selected`, `module-selected`, `new-study`,
`open-step`, `export-mesh`, `run-solver`, `load-results`, `remove-study`).
`ui/main.cc` owns the state and answers every callback.

## Project model

`include/fem/project/project.h` (implementation in `src/project/project.cc`) is
pure C++ with no Slint dependency, so it can be reused by a CLI or a web
backend and tested without a UI toolkit.

```cpp
namespace fem {

struct StudyEntry {
  std::string id;          // generated: "study-1", "study-2", ...
  std::string name;        // unique, non-empty
  ModuleId module;         // mirrors study.module
  Study study;             // mesh, materials, BCs, solver parameters
};

class Project {
public:
  Project();
  explicit Project(std::string name);

  const std::string &name() const;
  void set_name(std::string name);            // rejects empty

  const std::vector<StudyEntry> &studies() const;
  const StudyEntry *find_study(std::string_view id) const;
  StudyEntry *find_study(std::string_view id);

  StudyEntry &add_study(std::string name, ModuleId module); // rejects empty/duplicate names
  bool remove_study(std::string_view id);                   // false when unknown

  const std::string &active_study() const;
  void set_active_study(std::string_view id); // empty clears, unknown throws

  std::string to_json() const;
  static Project from_json(std::istream &input);
  static Project from_json(const std::string &path);
};

}
```

Validation rules:

- study names are non-empty and unique inside a project;
- ids are generated and unique;
- `active_study` is either empty or an existing study id;
- `from_json` additionally rejects unknown fields, wrong JSON types, unknown
  module ids and duplicate ids/names.

`add_study` can reallocate the study vector, so a `StudyEntry&` returned by it
(or by `find_study`) is invalidated by later insertions and removals. Callers
that keep data across mutations should copy it, as the UI does with the
selected study name.

## Project document

`to_json()` writes one stable document. The `study` object does not repeat the
module: the entry-level `module` is authoritative and is copied into
`study.module` when reading.

```json
{
  "name": "FEM Workbench",
  "active_study": "study-1",
  "studies": [
    {
      "id": "study-1",
      "name": "Static structural 1",
      "module": "static_structural",
      "study": {
        "mesh_path": "fixtures/3d/plate_from_step.msh",
        "materials": { "steel": "E=210000;nu=0.3" },
        "boundary_conditions": { "bottom": "fixed", "top": "traction=100" },
        "solver_parameters": { "tolerance": "1e-10" }
      }
    }
  ]
}
```

`mesh_path`, the three maps and `active_study` are optional when reading. The
project name and the `studies` array (entries with `id`, `name`, `module` and
`study` objects) are required.

## Selection and details

Node ids are stable strings:

- `project` - the root;
- `study:<study id>` - a study;
- `step:<study id>:<index>` - one workflow step of that study.

Selecting a study or a step makes its study active. The details panel then
shows:

| Selection | Details content |
|---|---|
| Project | project name, study count, active study |
| Study | id, module and status, mesh file, counts of materials/BCs/solver parameters |
| Geometry step | module, mesh file |
| Mesh step | mesh file |
| Materials step | one field per material entry |
| Boundary conditions step | one field per boundary condition |
| Solver step | one field per solver parameter |
| Results step | mesh file plus the result summary widgets |

The step mapping is positional: the first two steps are always Geometry and
Mesh, the last one is always Results, and the middle steps map to
materials/boundary conditions/solver. The catalogue defines six steps for most
modules and five for some, so a five-step module has no separate solver
section; its parameters are still visible on the study node.

## Building and testing

```sh
cmake -S . -B build -DFEM_WITH_DEALII=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

`project.model` (`tests/test_project.cc`, label `contracts`) covers the model
API, validation and JSON round-trips. The Slint shell builds without deal.II as
`fem_ui`; `fem_ui_local` is only added when both Slint and deal.II are found.

## Limitations

- The viewport is a placeholder: a grid and an axis triad, no geometry yet.
- Open STEP has no file picker: the STEP file is the optional first
  command-line argument, and the action reports when none was given.
- Mesh and Solve still go through `FemService`; the desktop `fem_ui` build uses
  `StubFemService`, so the actions only report what they would do.
- Project load/save through a file dialog is not wired yet; the JSON form is
  available in the model and covered by tests.
