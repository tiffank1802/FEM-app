//! The host-drawn Simulation panel and workspace.
//!
//! A SolidCraft UI plugin ships no UI code: it declares panels as data and the
//! host draws them (`ui@0.1`, `ui-provider.describe`). The declarations travel
//! through the canonical ABI as a nested record of strings, lists and a widget
//! variant, so this module writes that record by hand, the same way `host.rs`
//! writes the `entry.execute` result.
//!
//! Layout of the types used here, in the ABI (all little-endian):
//!
//! - `declarations` = `ui-version: u32`, `panels: list<panel-spec>`,
//!   `workspaces: list<workspace-spec>` (20 bytes);
//! - `panel-spec` = two strings, `zones: list<dock-zone>` (one byte each) and
//!   `layout` (36 bytes);
//! - `layout` = `root: u32`, `nodes: list<node>` (12 bytes);
//! - `node` = the `widget` variant: a one-byte case index, padding to four,
//!   then the payload; its size is the largest payload (`table`, 52 bytes)
//!   plus the four-byte header, 56 bytes;
//! - `workspace-spec` = id, name and icon strings, `applies-to`,
//!   `ribbon-tabs`, `panels`, `builtin-panels` lists and two
//!   `option<string>` hooks (80 bytes);
//! - `list<T>` is a pointer and a length, both `u32`; the elements live in
//!   their own allocation with `T`'s size as the stride.
//!
//! The panel mirrors the workbench's own Simulation window: modules under
//! their catalogue category, each with the catalogue status, a Study tab that
//! names a study and creates it, and a Results tab. The workspace,
//! `simulation`, places five panels beside the host's: Modules and Materials
//! (left), Study and Results (right) and Messages (bottom). Its enter and exit
//! hooks fill them through `ui.set-data`. Every string is ASCII and every
//! widget is drawn by SolidCraft.

use alloc::format;
use alloc::string::String;
use alloc::vec;
use alloc::vec::Vec;
use crate::host::{self, PluginError};
use crate::json;
use crate::materials;
use crate::report;
use crate::result::ResultSummary;
use crate::state::{self, WorkspaceState};
use crate::GRANT;
use crate::{SIDECAR_START, SIDECAR_STATUS, SIDECAR_STOP};

const UI_VERSION: u32 = 1;
const PANEL_ID: &str = "fem-simulation";
const PANEL_TITLE: &str = "Simulation";
/// The workspace's panels, in declaration order.
const MODULES_PANEL: &str = "fem-modules";
const MATERIALS_PANEL: &str = "fem-materials";
const STUDY_PANEL: &str = "fem-study";
const RESULTS_PANEL: &str = "fem-results";
const MESSAGES_PANEL: &str = "fem-messages";
const SOLVER_PANEL: &str = "fem-solver";
/// The workspace id; the host shows it as `plugin:fem-modules/<id>`.
pub const WORKSPACE_ID: &str = "simulation";
const WORKSPACE_NAME: &str = "Simulation";
/// A workspace mark from the app's icon registry (`iso_analysis`).
const WORKSPACE_ICON: &str = "iso_analysis";
/// `design-kind` case index for `part`.
const DESIGN_PART: u8 = 0;

/// `dock-zone` case indexes: left, right, bottom.
const DOCK_LEFT: u8 = 0;
const DOCK_RIGHT: u8 = 1;
const DOCK_BOTTOM: u8 = 2;

/// `widget` case indexes, in the interface's declaration order.
const WIDGET_GROUP: u8 = 0;
const WIDGET_TABS: u8 = 1;
const WIDGET_TOOLBAR: u8 = 3;
const WIDGET_BUTTON: u8 = 4;
const WIDGET_FORM: u8 = 5;
const WIDGET_ITEM_LIST: u8 = 6;
const WIDGET_TEXT: u8 = 10;
const WIDGET_PROGRESS: u8 = 11;
const WIDGET_EMPTY_STATE: u8 = 12;

/// `field-kind` case indexes, in the interface's declaration order.
const FIELD_TEXT: u8 = 3;
const FIELD_CHOICE: u8 = 5;

/// Size of the `node` record: the `widget` variant with its largest payload.
const NODE_BYTES: usize = 56;
/// Size of `button-spec`: label string, `option<string>` icon, entry string.
const BUTTON_BYTES: usize = 28;
/// Size of `option<string>`: one byte of case, padding, an eight-byte string.
const OPTION_STRING_BYTES: usize = 12;
/// Size of `tab`: label string, child index.
const TAB_BYTES: usize = 12;
/// Size of `field`: key and label strings, kind, choices list, option<string>.
const FIELD_BYTES: usize = 40;
/// Size of `workspace-spec`: three strings, four lists, two `option<string>`.
const WORKSPACE_BYTES: usize = 80;
/// Size of `ribbon-tab` and `ribbon-group`: a string and a list.
const RIBBON_RECORD_BYTES: usize = 16;
/// Size of the `panels` tuple: the dock zone, padding, a list of panel ids.
const PLACEMENT_BYTES: usize = 12;

/// The entry the Study tab's fields and button run.
const CREATE_STUDY: &str = "create-study";
/// The entries the workspace and its panels run.
const WORKSPACE_ENTER: &str = "workspace-enter";
const WORKSPACE_EXIT: &str = "workspace-exit";
const REFRESH_RESULTS: &str = "refresh-results";
const CREATE_REPORT: &str = "create-report";
/// The material library entries.
const LIST_MATERIALS: &str = "materials";
const USE_MATERIAL: &str = "use-material";

/// One module button: the label the host draws, the manifest entry it runs
/// with that entry's defaults, and the status the workbench catalogue gives it
/// (`fem::module_catalog`: only static structural is a prototype).
struct ModuleButton {
    label: &'static str,
    entry: &'static str,
    status: &'static str,
}

/// One Simulation tab: a catalogue category, its one-line description and its
/// modules in catalogue order.
struct Category {
    label: &'static str,
    description: &'static str,
    modules: &'static [ModuleButton],
}

const STRUCTURES: &[ModuleButton] = &[
    ModuleButton { label: "Static structural", entry: "static-structural", status: "prototype" },
    ModuleButton { label: "Modal", entry: "modal", status: "planned" },
];
const THERMAL: &[ModuleButton] = &[
    ModuleButton { label: "Thermal", entry: "thermal", status: "planned" },
];
const FLUIDS: &[ModuleButton] = &[
    ModuleButton { label: "Fluid dynamics", entry: "cfd", status: "planned" },
];
const ELECTROMAGNETICS: &[ModuleButton] = &[
    ModuleButton { label: "Electromagnetics", entry: "electromagnetics", status: "planned" },
];
const ACOUSTICS: &[ModuleButton] = &[
    ModuleButton { label: "Acoustics", entry: "acoustics", status: "planned" },
];
const MULTIPHYSICS: &[ModuleButton] = &[
    ModuleButton { label: "Multiphysics", entry: "multiphysics", status: "planned" },
];
const OPTIMIZATION: &[ModuleButton] = &[
    ModuleButton { label: "Optimization", entry: "optimization", status: "planned" },
];

/// The categories, in the catalogue's display order.
const CATEGORIES: &[Category] = &[
    Category {
        label: "Structures",
        description: "Stress and displacement under supports and loads.",
        modules: STRUCTURES,
    },
    Category {
        label: "Thermal",
        description: "Steady or transient temperature field.",
        modules: THERMAL,
    },
    Category {
        label: "Fluids",
        description: "Velocity and pressure of a flow.",
        modules: FLUIDS,
    },
    Category {
        label: "Electromagnetics",
        description: "Magnetic field from currents and materials.",
        modules: ELECTROMAGNETICS,
    },
    Category {
        label: "Acoustics",
        description: "Sound pressure and radiation in a medium.",
        modules: ACOUSTICS,
    },
    Category {
        label: "Multiphysics",
        description: "Coupled physics, such as thermal-structural.",
        modules: MULTIPHYSICS,
    },
    Category {
        label: "Optimization",
        description: "Shape or topology from an objective.",
        modules: OPTIMIZATION,
    },
];

/// The module choices of the Study form, matching the workbench names.
const MODULE_CHOICES: &[&str] = &[
    "Static structural",
    "Modal",
    "Thermal",
    "Fluid dynamics",
    "Electromagnetics",
    "Acoustics",
    "Multiphysics",
    "Optimization",
];

/// One form field: the data key, the label the host draws, the kind, the
/// choices of a choice field and the entry a change runs.
struct FieldSpec {
    key: &'static str,
    label: &'static str,
    kind: u8,
    choices: &'static [&'static str],
    on_change: Option<&'static str>,
}

const STUDY_FIELDS: &[FieldSpec] = &[
    FieldSpec {
        key: "module",
        label: "Module",
        kind: FIELD_CHOICE,
        choices: MODULE_CHOICES,
        on_change: Some(CREATE_STUDY),
    },
    FieldSpec {
        key: "study_name",
        label: "Study name",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: Some(CREATE_STUDY),
    },
    FieldSpec {
        key: "mesh_path",
        label: "Mesh file",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: Some(CREATE_STUDY),
    },
    FieldSpec {
        key: "material",
        label: "Material",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: Some(CREATE_STUDY),
    },
    FieldSpec {
        key: "material_properties",
        label: "Material properties",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: Some(CREATE_STUDY),
    },
    FieldSpec {
        key: "boundary_conditions",
        label: "Boundary conditions",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: Some(CREATE_STUDY),
    },
    FieldSpec {
        key: "solver_parameters",
        label: "Solver parameters",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: Some(CREATE_STUDY),
    },
];

/// The Results form: the result file to read (its change refreshes), then the
/// fields the sidecar's result document fills. A field without `on_change` is
/// read-only: the plugin sets it through `ui.set-data`.
const RESULTS_FIELDS: &[FieldSpec] = &[
    FieldSpec {
        key: "result_path",
        label: "Result file",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: Some(REFRESH_RESULTS),
    },
    FieldSpec {
        key: "backend",
        label: "Backend",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: None,
    },
    FieldSpec {
        key: "status",
        label: "Status",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: None,
    },
    FieldSpec {
        key: "iterations",
        label: "Iterations",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: None,
    },
    FieldSpec {
        key: "error",
        label: "Error",
        kind: FIELD_TEXT,
        choices: &[],
        on_change: None,
    },
];

/// The Materials form: the search text. Its change runs `materials`, which
/// filters the list and keeps the search in the workspace state, so a row
/// click can map its index back to the same filtered list.
const MATERIALS_FIELDS: &[FieldSpec] = &[FieldSpec {
    key: "search",
    label: "Search",
    kind: FIELD_TEXT,
    choices: &[],
    on_change: Some(LIST_MATERIALS),
}];

/// The Solver panel's read-only view of the sidecar process: the native
/// commands' reply, filled by `show_sidecar_reply`.
const SOLVER_FIELDS: &[FieldSpec] = &[
    FieldSpec { key: "status", label: "Status", kind: FIELD_TEXT, choices: &[], on_change: None },
    FieldSpec { key: "pid", label: "PID", kind: FIELD_TEXT, choices: &[], on_change: None },
    FieldSpec { key: "command", label: "Command", kind: FIELD_TEXT, choices: &[], on_change: None },
    FieldSpec { key: "port", label: "Port", kind: FIELD_TEXT, choices: &[], on_change: None },
];

/// The default result file: the sidecar writes `<study>.result.json` beside
/// the study, and the Study form starts from `static-structural`.
const DEFAULT_RESULT_PATH: &str = "static-structural.result.json";

/// A growable buffer of canonical-ABI bytes.
struct Area {
    bytes: Vec<u8>,
}

impl Area {
    fn new() -> Self {
        Self { bytes: Vec::new() }
    }

    fn raw(&mut self, bytes: &[u8]) {
        self.bytes.extend_from_slice(bytes);
    }

    fn u8(&mut self, value: u8) {
        self.bytes.push(value);
    }

    fn u32(&mut self, value: u32) {
        self.raw(&value.to_le_bytes());
    }

    /// Pad with zeroes to the next multiple of `align`.
    fn align(&mut self, align: usize) {
        while self.bytes.len() % align != 0 {
            self.u8(0);
        }
    }

    fn pad_to(&mut self, len: usize) {
        while self.bytes.len() < len {
            self.u8(0);
        }
    }

    /// Write a `string`: a pointer to a leaked copy and its length.
    fn string(&mut self, text: &str) {
        let (pointer, length) = host::leak_string(String::from(text));
        self.u32(pointer);
        self.u32(length);
    }

    /// Write an empty `option<string>`.
    fn no_string(&mut self) {
        let start = self.bytes.len();
        self.u8(0);
        self.align(4);
        self.pad_to(start + OPTION_STRING_BYTES);
    }

    /// Write a present `option<string>`.
    fn some_string(&mut self, text: &str) {
        let start = self.bytes.len();
        self.u8(1);
        self.align(4);
        self.string(text);
        self.pad_to(start + OPTION_STRING_BYTES);
    }

    /// Write a `list` whose elements are already laid out in `elements`.
    fn list(&mut self, elements: &[u8], align: usize, count: u32) {
        let pointer = host::allocate_bytes(elements, align);
        self.u32(pointer);
        self.u32(count);
    }
}

/// One `node`, filled to the variant's full size so list elements keep their
/// stride: the case index, padding, the payload, then zero padding.
fn node(case: u8, write_payload: impl FnOnce(&mut Area)) -> Vec<u8> {
    let mut area = Area::new();
    area.u8(case);
    area.align(4);
    write_payload(&mut area);
    area.pad_to(NODE_BYTES);
    area.bytes
}

fn group_node(children: &[u32]) -> Vec<u8> {
    node(WIDGET_GROUP, |area| {
        let mut elements = Area::new();
        for child in children {
            elements.u32(*child);
        }
        area.list(&elements.bytes, 4, children.len() as u32);
    })
}

fn text_node(text: &str) -> Vec<u8> {
    node(WIDGET_TEXT, |area| area.string(text))
}

fn empty_state_node(text: &str) -> Vec<u8> {
    node(WIDGET_EMPTY_STATE, |area| area.string(text))
}

fn toolbar_node(buttons: &[ModuleButton]) -> Vec<u8> {
    node(WIDGET_TOOLBAR, |area| {
        let mut elements = Area::new();
        for button in buttons {
            elements.string(button.label);
            elements.no_string();
            elements.string(button.entry);
        }
        debug_assert_eq!(elements.bytes.len(), buttons.len() * BUTTON_BYTES);
        area.list(&elements.bytes, 4, buttons.len() as u32);
    })
}

/// One action button: a label, no icon, and the entry it runs.
fn action_toolbar_node(label: &str, entry: &str) -> Vec<u8> {
    node(WIDGET_TOOLBAR, |area| {
        let mut elements = Area::new();
        elements.string(label);
        elements.no_string();
        elements.string(entry);
        debug_assert_eq!(elements.bytes.len(), BUTTON_BYTES);
        area.list(&elements.bytes, 4, 1);
    })
}

/// A toolbar of actions: each pair is the label the host draws and the entry.
fn actions_node(actions: &[(&str, &str)]) -> Vec<u8> {
    node(WIDGET_TOOLBAR, |area| {
        let mut elements = Area::new();
        for (label, entry) in actions {
            elements.string(label);
            elements.no_string();
            elements.string(entry);
        }
        debug_assert_eq!(elements.bytes.len(), actions.len() * BUTTON_BYTES);
        area.list(&elements.bytes, 4, actions.len() as u32);
    })
}

/// One standalone button: the same `button-spec` as a toolbar element.
fn button_node(label: &str, entry: &str) -> Vec<u8> {
    node(WIDGET_BUTTON, |area| {
        area.string(label);
        area.no_string();
        area.string(entry);
    })
}

/// A list bound to a data path; a click on a row runs `on_select`.
fn item_list_node(bind: &str, on_select: Option<&str>) -> Vec<u8> {
    node(WIDGET_ITEM_LIST, |area| {
        area.string(bind);
        match on_select {
            Some(entry) => area.some_string(entry),
            None => area.no_string(),
        }
    })
}

/// A progress bar bound to a number in the panel's data.
fn progress_node(path: &str) -> Vec<u8> {
    node(WIDGET_PROGRESS, |area| area.string(path))
}

/// One `tab` element: its label and the index of its content node.
fn push_tab(elements: &mut Area, label: &str, child: u32) {
    elements.string(label);
    elements.u32(child);
    debug_assert_eq!(elements.bytes.len() % TAB_BYTES, 0);
}

fn tabs_node(tabs: &[(&str, u32)]) -> Vec<u8> {
    node(WIDGET_TABS, |area| {
        let mut elements = Area::new();
        for (label, child) in tabs {
            push_tab(&mut elements, label, *child);
        }
        debug_assert_eq!(elements.bytes.len(), tabs.len() * TAB_BYTES);
        area.list(&elements.bytes, 4, tabs.len() as u32);
    })
}

fn form_node(bind: &str, fields: &[FieldSpec]) -> Vec<u8> {
    node(WIDGET_FORM, |area| {
        area.string(bind);
        let mut elements = Area::new();
        for field in fields {
            elements.string(field.key);
            elements.string(field.label);
            elements.u8(field.kind);
            elements.align(4);
            let mut choices = Area::new();
            for choice in field.choices {
                choices.string(choice);
            }
            elements.list(&choices.bytes, 4, field.choices.len() as u32);
            match field.on_change {
                Some(entry) => {
                    elements.u8(1);
                    elements.align(4);
                    elements.string(entry);
                }
                None => elements.no_string(),
            }
        }
        debug_assert_eq!(elements.bytes.len(), fields.len() * FIELD_BYTES);
        area.list(&elements.bytes, 4, fields.len() as u32);
    })
}

/// The badge line of one category: each module and its catalogue status.
fn status_line(category: &Category) -> String {
    let mut line = String::new();
    for (index, module) in category.modules.iter().enumerate() {
        if index > 0 {
            line.push_str(" - ");
        }
        line.push_str(module.label);
        line.push_str(": ");
        line.push_str(module.status);
    }
    line
}

/// The panel's node tree, in index order. Node 0 is the root:
///
/// - 1, 2: the heading and what the panel does;
/// - 3: one tab per category, then Study and Results;
/// - 4: the status line;
/// - 5..32: each category tab's description, module buttons and status;
/// - 33..38: the Study tab (name form, Create study, file convention, empty state);
/// - 39..42: the Results tab.
fn layout() -> Area {
    let mut nodes = Area::new();

    // 0: the root group.
    nodes.raw(&group_node(&[1, 2, 3, 4]));
    // 1: heading.
    nodes.raw(&text_node("FEM Simulation"));
    // 2: what the panel does.
    nodes.raw(&text_node(
        "Prepare a study from the open design. The FEM sidecar solves it in the granted folder.",
    ));
    // 3: the category tabs, the Study tab and the Results tab. Each category
    // owns four nodes from index 5 (description, buttons, status, group), so
    // its group is at 8 + 4 * i; Study and Results follow the categories.
    let mut tab_entries: Vec<(&str, u32)> = Vec::new();
    for (index, category) in CATEGORIES.iter().enumerate() {
        tab_entries.push((category.label, 8 + 4 * index as u32));
    }
    tab_entries.push(("Study", 38));
    tab_entries.push(("Results", 42));
    nodes.raw(&tabs_node(&tab_entries));
    // 4: the status line.
    nodes.raw(&text_node(
        "Status: ready - studies go to fem-studies/<study>.study.json",
    ));

    // 5..32: one four-node block per category.
    for (index, category) in CATEGORIES.iter().enumerate() {
        let first = 5 + 4 * index as u32;
        nodes.raw(&text_node(category.description));
        nodes.raw(&toolbar_node(category.modules));
        nodes.raw(&text_node(&status_line(category)));
        nodes.raw(&group_node(&[first, first + 1, first + 2]));
    }
    debug_assert_eq!(nodes.bytes.len() / NODE_BYTES, 33);

    // 33..38: Study: the name form, the action, the file convention and the
    // empty state.
    nodes.raw(&text_node("Name the study, choose a module, then create it."));
    nodes.raw(&form_node("/study", STUDY_FIELDS));
    nodes.raw(&action_toolbar_node("Create study", CREATE_STUDY));
    nodes.raw(&text_node(
        "Writes <study>.step and <study>.study.json to the granted folder.",
    ));
    nodes.raw(&empty_state_node(
        "No study yet: fill in the fields and press Create study.",
    ));
    nodes.raw(&group_node(&[33, 34, 35, 36, 37]));

    // 39..42: Results.
    nodes.raw(&text_node(
        "The FEM sidecar writes <study>.result.json beside each study.",
    ));
    nodes.raw(&empty_state_node(
        "No results yet: solve a study and its output files appear in the granted folder.",
    ));
    nodes.raw(&text_node(
        "The Results panel reads it: set the result file and press Refresh results.",
    ));
    nodes.raw(&group_node(&[39, 40, 41]));

    debug_assert_eq!(nodes.bytes.len() / NODE_BYTES, 43);
    let mut area = Area::new();
    area.u32(0);
    area.list(&nodes.bytes, 4, 43);
    area
}

/// Builds a panel layout from widget nodes: each helper returns the index of
/// the node it appended, so a group names its children without arithmetic.
struct Nodes {
    nodes: Vec<Vec<u8>>,
}

impl Nodes {
    fn new() -> Self {
        Self { nodes: Vec::new() }
    }

    fn push(&mut self, node: Vec<u8>) -> u32 {
        debug_assert_eq!(node.len(), NODE_BYTES);
        self.nodes.push(node);
        (self.nodes.len() - 1) as u32
    }

    fn text(&mut self, text: &str) -> u32 {
        self.push(text_node(text))
    }

    fn empty_state(&mut self, text: &str) -> u32 {
        self.push(empty_state_node(text))
    }

    fn actions(&mut self, actions: &[(&str, &str)]) -> u32 {
        self.push(actions_node(actions))
    }

    fn button(&mut self, label: &str, entry: &str) -> u32 {
        self.push(button_node(label, entry))
    }

    fn item_list(&mut self, bind: &str, on_select: Option<&str>) -> u32 {
        self.push(item_list_node(bind, on_select))
    }

    fn progress(&mut self, path: &str) -> u32 {
        self.push(progress_node(path))
    }

    fn form(&mut self, bind: &str, fields: &[FieldSpec]) -> u32 {
        self.push(form_node(bind, fields))
    }

    /// The `layout` record: the root index and every node, in index order.
    fn finish(self, root: u32) -> Vec<u8> {
        let mut nodes = Area::new();
        for node in &self.nodes {
            nodes.raw(node);
        }
        let mut area = Area::new();
        area.u32(root);
        area.list(&nodes.bytes, 4, self.nodes.len() as u32);
        area.bytes
    }

    /// A layout whose root is node 0, as the manifest writes it: reserve the
    /// root slot, let `build` append the children, then fill the root group.
    fn root(self, build: impl FnOnce(&mut Nodes) -> Vec<u32>) -> Vec<u8> {
        let mut nodes = self;
        nodes.nodes.push(Vec::new());
        let children = build(&mut nodes);
        nodes.nodes[0] = group_node(&children);
        nodes.finish(0)
    }
}

/// Modules (left): the catalogue as a list; a row loads that module.
fn modules_layout() -> Vec<u8> {
    Nodes::new().root(|nodes| {
        let heading = nodes.text("Simulation modules");
        let purpose = nodes.text("Pick a module to load it into the study, then create the study.");
        let list = nodes.item_list("/modules", Some(CREATE_STUDY));
        let note = nodes.text("The list is filled when the Simulation workspace opens.");
        let reload = nodes.actions(&[("Reload modules", WORKSPACE_ENTER)]);
        vec![heading, purpose, list, note, reload]
    })
}

/// Study (right): the study form, its actions and the file convention.
fn study_layout() -> Vec<u8> {
    Nodes::new().root(|nodes| {
        let heading = nodes.text("Study setup");
        let purpose = nodes.text(
            "Choose a module and name the study. Changing a field creates the study with that value.",
        );
        let form = nodes.form("/study", STUDY_FIELDS);
        let create = nodes.button("Create study", CREATE_STUDY);
        let refresh = nodes.actions(&[
            ("Refresh results", REFRESH_RESULTS),
            ("Create report", CREATE_REPORT),
        ]);
        let convention = nodes.text("Writes <study>.step and <study>.study.json to the granted folder.");
        let empty = nodes.empty_state("No study created in this session yet.");
        vec![heading, purpose, form, create, refresh, convention, empty]
    })
}

/// Results (right or bottom): the sidecar's result document, read from the
/// granted folder, with the output files and how far the read has gone.
fn results_layout() -> Vec<u8> {
    Nodes::new().root(|nodes| {
        let heading = nodes.text("Solver output");
        let purpose = nodes.text(
            "Reads <study>.result.json from the granted folder; the FEM sidecar writes it beside each study.",
        );
        let form = nodes.form("/results", RESULTS_FIELDS);
        let progress = nodes.progress("/solve/progress");
        let list = nodes.item_list("/results/outputs", None);
        let actions = nodes.actions(&[
            ("Refresh results", REFRESH_RESULTS),
            ("Create report", CREATE_REPORT),
        ]);
        let empty = nodes.empty_state("No results read yet: solve a study, then refresh.");
        vec![heading, purpose, form, progress, list, actions, empty]
    })
}

/// Solver (right): the sidecar process, its status and the actions on it.
fn solver_layout() -> Vec<u8> {
    Nodes::new().root(|nodes| {
        let heading = nodes.text("FEM sidecar");
        let purpose = nodes.text(
            "Start the sidecar from its dialog, then stop it or check it here. Start takes a command line or a script, a working directory and a port.",
        );
        let form = nodes.form("/solver", SOLVER_FIELDS);
        let actions = nodes.actions(&[("Stop", SIDECAR_STOP), ("Status", SIDECAR_STATUS)]);
        let list = nodes.item_list("/solver/messages", None);
        let empty = nodes.empty_state("No sidecar started in this session: press Start.");
        vec![heading, purpose, form, actions, list, empty]
    })
}

/// Messages (bottom): what the plugin and the workspace hooks report.
fn messages_layout() -> Vec<u8> {
    Nodes::new().root(|nodes| {
        let heading = nodes.text("Messages");
        let list = nodes.item_list("/messages", None);
        let actions = nodes.actions(&[("Reload messages", WORKSPACE_ENTER)]);
        let empty = nodes.empty_state("No messages.");
        vec![heading, list, actions, empty]
    })
}

/// Materials (left): the embedded library, filtered by the search field.
/// Clicking a row fills the Study form; the search is kept in the state so
/// the row index always means the row the user saw.
fn materials_layout() -> Vec<u8> {
    Nodes::new().root(|nodes| {
        let heading = nodes.text("Material library");
        let purpose = nodes.text(
            "Search by name or category; click a row to fill the Study form with it.",
        );
        let form = nodes.form("/materials", MATERIALS_FIELDS);
        let list = nodes.item_list("/materials/library", Some(USE_MATERIAL));
        let actions = nodes.actions(&[
            ("Use material", USE_MATERIAL),
            ("Reload library", LIST_MATERIALS),
        ]);
        let note = nodes.text(
            "Solids fill E, nu and rho; fluids fill rho and mu; thermal fills k, rho and cp.",
        );
        let empty = nodes.empty_state("No material matches the search.");
        vec![heading, purpose, form, list, actions, note, empty]
    })
}

/// One panel beyond the original `fem-simulation`: its manifest identity, the
/// dock zones it may use and its layout.
struct ExtraPanel {
    id: &'static str,
    title: &'static str,
    zones: &'static [u8],
    layout: fn() -> Vec<u8>,
}

const EXTRA_PANELS: &[ExtraPanel] = &[
    ExtraPanel { id: MODULES_PANEL, title: "Modules", zones: &[DOCK_LEFT], layout: modules_layout },
    ExtraPanel {
        id: MATERIALS_PANEL,
        title: "Materials",
        zones: &[DOCK_LEFT],
        layout: materials_layout,
    },
    ExtraPanel { id: STUDY_PANEL, title: "Study", zones: &[DOCK_RIGHT], layout: study_layout },
    ExtraPanel {
        id: RESULTS_PANEL,
        title: "Results",
        zones: &[DOCK_RIGHT, DOCK_BOTTOM],
        layout: results_layout,
    },
    ExtraPanel { id: SOLVER_PANEL, title: "Solver", zones: &[DOCK_RIGHT], layout: solver_layout },
    ExtraPanel {
        id: MESSAGES_PANEL,
        title: "Messages",
        zones: &[DOCK_BOTTOM],
        layout: messages_layout,
    },
];

// ---------------------------------------------------------------------------
// The Simulation workspace
// ---------------------------------------------------------------------------

struct RibbonGroup {
    name: &'static str,
    entries: &'static [&'static str],
}

struct RibbonTab {
    name: &'static str,
    groups: &'static [RibbonGroup],
}

/// One dock zone and the panels placed in it. The order is the manifest's.
struct Placement {
    zone: u8,
    panels: &'static [&'static str],
}

const RIBBON: &[RibbonTab] = &[
    RibbonTab {
        name: "Simulation",
        groups: &[
            RibbonGroup { name: "Structures", entries: &["static-structural", "modal"] },
            RibbonGroup { name: "Thermal", entries: &["thermal"] },
            RibbonGroup { name: "Fluids", entries: &["cfd"] },
        ],
    },
    RibbonTab {
        name: "More physics",
        groups: &[
            RibbonGroup { name: "Electromagnetics", entries: &["electromagnetics"] },
            RibbonGroup { name: "Acoustics", entries: &["acoustics"] },
            RibbonGroup { name: "Multiphysics", entries: &["multiphysics"] },
            RibbonGroup { name: "Optimization", entries: &["optimization"] },
        ],
    },
    RibbonTab {
        name: "Study",
        groups: &[
            RibbonGroup { name: "Study", entries: &["create-study"] },
            RibbonGroup { name: "Results", entries: &["refresh-results", "create-report"] },
            RibbonGroup { name: "Workspace", entries: &["workspace-enter", "workspace-exit"] },
        ],
    },
    RibbonTab {
        name: "Solver",
        groups: &[RibbonGroup { name: "Process", entries: &[SIDECAR_START, SIDECAR_STOP, SIDECAR_STATUS] }],
    },
    RibbonTab {
        name: "Materials",
        groups: &[RibbonGroup {
            name: "Library",
            entries: &[LIST_MATERIALS, USE_MATERIAL],
        }],
    },
];

const PLACEMENTS: &[Placement] = &[
    Placement { zone: DOCK_LEFT, panels: &[MODULES_PANEL, MATERIALS_PANEL] },
    Placement { zone: DOCK_RIGHT, panels: &[STUDY_PANEL, SOLVER_PANEL, RESULTS_PANEL] },
    Placement { zone: DOCK_BOTTOM, panels: &[MESSAGES_PANEL] },
];

/// Host panels kept while the workspace is shown: the model browser and the
/// history timeline. The 3D viewport is host-owned and not a dock panel.
const BUILTIN_PANELS: &[&str] = &["browser", "history"];

/// One `workspace-spec`: three strings, four lists and two hooks, 80 bytes.
fn simulation_workspace() -> Vec<u8> {
    let mut area = Area::new();
    area.string(WORKSPACE_ID);
    area.string(WORKSPACE_NAME);
    area.string(WORKSPACE_ICON);

    let applies_to = [DESIGN_PART];
    area.list(&applies_to, 1, 1);

    let mut tabs = Area::new();
    for tab in RIBBON {
        tabs.string(tab.name);
        let mut groups = Area::new();
        for group in tab.groups {
            groups.string(group.name);
            let mut entries = Area::new();
            for entry in group.entries {
                entries.string(entry);
            }
            groups.list(&entries.bytes, 4, group.entries.len() as u32);
        }
        debug_assert_eq!(groups.bytes.len() % RIBBON_RECORD_BYTES, 0);
        tabs.list(&groups.bytes, 4, tab.groups.len() as u32);
    }
    debug_assert_eq!(tabs.bytes.len() % RIBBON_RECORD_BYTES, 0);
    area.list(&tabs.bytes, 4, RIBBON.len() as u32);

    let mut placements = Area::new();
    for placement in PLACEMENTS {
        placements.u8(placement.zone);
        placements.align(4);
        let mut ids = Area::new();
        for id in placement.panels {
            ids.string(id);
        }
        placements.list(&ids.bytes, 4, placement.panels.len() as u32);
    }
    debug_assert_eq!(placements.bytes.len() % PLACEMENT_BYTES, 0);
    area.list(&placements.bytes, 4, PLACEMENTS.len() as u32);

    let mut builtin = Area::new();
    for id in BUILTIN_PANELS {
        builtin.string(id);
    }
    area.list(&builtin.bytes, 4, BUILTIN_PANELS.len() as u32);

    area.some_string(WORKSPACE_ENTER);
    area.some_string(WORKSPACE_EXIT);

    debug_assert_eq!(area.bytes.len(), WORKSPACE_BYTES);
    area.bytes
}

// ---------------------------------------------------------------------------
// Panel data
// ---------------------------------------------------------------------------

/// The module label for an entry id, as the Study form's choice field shows it.
fn module_label(entry: &str) -> Option<&'static str> {
    CATEGORIES
        .iter()
        .flat_map(|category| category.modules.iter())
        .find(|module| module.entry == entry)
        .map(|module| module.label)
}

/// Fill every workspace panel when the workspace opens. The host calls it as
/// a read-only entry with `{"workspace": "simulation"}`; it updates only this
/// plugin's own panels.
///
/// It reads the state saved in the design (capability `storage@0.1`) and fills
/// the Study form and Results list with it. A new design, an older document, a
/// malformed one or one from a newer plugin each get a message, and the last
/// two are left untouched in the design.
pub fn workspace_enter(workspace: &str) -> Result<String, PluginError> {
    let mut modules = Vec::new();
    let mut index = 0usize;
    for category in CATEGORIES {
        for module in category.modules {
            modules.push(host::Datum::text(format!("/modules/{index}/label"), module.label));
            modules.push(host::Datum::text(format!("/modules/{index}/status"), module.status));
            index += 1;
        }
    }
    host::ui_set_data(MODULES_PANEL, &modules)?;

    let (restored, status, note) = match state::load() {
        Ok(state::Loaded::Current(saved)) if module_label(&saved.module).is_some() => {
            (Some(saved), "restored", String::from("Restored the Simulation state saved in this design."))
        }
        Ok(state::Loaded::Current(_)) => (
            None,
            "unsupported",
            String::from(
                "The saved Simulation state names a module this version does not have: it is kept unchanged and the workspace starts empty.",
            ),
        ),
        Ok(state::Loaded::Older(saved)) if module_label(&saved.module).is_some() => (
            Some(saved),
            "older",
            String::from("The saved Simulation state is in an older format: its known fields were restored."),
        ),
        Ok(state::Loaded::Older(_)) => (
            None,
            "older",
            String::from("The saved Simulation state is in an older format: its module is unknown, so the workspace starts empty."),
        ),
        Ok(state::Loaded::Empty) => (
            None,
            "empty",
            String::from("No saved Simulation state in this design: the fields start from the module defaults."),
        ),
        Ok(state::Loaded::Unsupported) => (
            None,
            "unsupported",
            String::from(
                "The Simulation state was saved by a newer version of the plugin: it is kept unchanged and the workspace starts empty.",
            ),
        ),
        Ok(state::Loaded::Malformed) => (
            None,
            "malformed",
            String::from("The saved Simulation state is malformed: it is kept unchanged and the workspace starts empty."),
        ),
        Err(error) => (
            None,
            "unavailable",
            format!("The saved Simulation state could not be read: {error}"),
        ),
    };

    let default_module = MODULE_CHOICES[0];
    let empty = WorkspaceState::default();
    let saved = restored.as_ref().unwrap_or(&empty);
    let module = module_label(&saved.module).unwrap_or(default_module);
    let study_name = if saved.study_name.is_empty() {
        String::from("static-structural")
    } else {
        saved.study_name.clone()
    };
    host::ui_set_data(
        STUDY_PANEL,
        &[
            host::Datum::text("/study/module", module),
            host::Datum::text("/study/study_name", &study_name),
            host::Datum::text("/study/mesh_path", &saved.mesh_path),
            host::Datum::text("/study/material", &saved.material),
            host::Datum::text("/study/material_properties", &saved.material_properties),
            host::Datum::text("/study/boundary_conditions", &saved.boundary_conditions),
            host::Datum::text("/study/solver_parameters", &saved.solver_parameters),
        ],
    )?;
    // Point the Results panel at the last queued study's result file, when the
    // saved state names one; the sidecar writes it beside the study document.
    let result_path = match saved.last_result.strip_suffix(".study.json") {
        Some(stem) if !stem.is_empty() => format!("{stem}.result.json"),
        _ => String::from(DEFAULT_RESULT_PATH),
    };
    show_results(&ResultsView {
        result_path: &result_path,
        status: "No results read yet",
        backend: "",
        iterations: "",
        error: if saved.last_result.is_empty() {
            "Solve a study, then press Refresh results."
        } else {
            "The last study was queued: press Refresh results to read its result file."
        },
        outputs: &[],
        progress: 0.0,
    })?;
    // The Materials panel: the search kept in the state, and the list it
    // filters, so a row click later maps to the same row.
    show_materials(&saved.material_search, &materials::matching(&saved.material_search))?;
    // The Solver panel starts empty: the sidecar commands fill it when run.
    host::ui_clear_data(SOLVER_PANEL)?;
    host::ui_set_data(
        SOLVER_PANEL,
        &[
            host::Datum::text("/solver/status", "not checked"),
            host::Datum::text("/solver/pid", ""),
            host::Datum::text("/solver/command", ""),
            host::Datum::text("/solver/port", ""),
            host::Datum::text("/solver/messages/0/label", "Press Status to check the FEM sidecar, or Start to run it."),
        ],
    )?;
    host::ui_set_data(
        MESSAGES_PANEL,
        &[
            host::Datum::text(
                "/messages/0/label",
                format!("Entered the Simulation workspace ({workspace})."),
            ),
            host::Datum::text("/messages/1/label", note),
            host::Datum::text(
                "/messages/2/label",
                "Studies go to fem-studies/<study>.study.json in the granted folder.",
            ),
            host::Datum::text(
                "/messages/3/label",
                "The FEM sidecar solves them; the Solver tab starts and stops it through SolidCraft's native fem commands.",
            ),
        ],
    )?;
    Ok(format!(
        "{{\"workspace\":{},\"entered\":true,\"modules\":{index},\"state\":{},\"module\":{},\"study_name\":{},\"material\":{},\"material_properties\":{}}}",
        json::quoted(workspace),
        json::quoted(status),
        json::quoted(module),
        json::quoted(&study_name),
        json::quoted(&saved.material),
        json::quoted(&saved.material_properties),
    ))
}

/// Note the exit and reset the progress when the workspace closes.
pub fn workspace_exit(workspace: &str) -> Result<String, PluginError> {
    host::ui_set_data(
        MESSAGES_PANEL,
        &[host::Datum::text(
            "/messages/0/label",
            format!("Left the Simulation workspace ({workspace})."),
        )],
    )?;
    host::ui_clear_data(RESULTS_PANEL)?;
    host::ui_set_data(RESULTS_PANEL, &[host::Datum::number("/solve/progress", 0.0)])?;
    host::ui_clear_data(SOLVER_PANEL)?;
    Ok(format!("{{\"workspace\":{},\"exited\":true}}", json::quoted(workspace)))
}

/// Start the sidecar through the native `fem.sidecar_start` command. The
/// dialog supplies the command line or script, the working directory and the
/// port; the reply fills the Solver panel.
pub fn sidecar_start(params: &json::Json) -> Result<String, PluginError> {
    let command = crate::string_param(params, "command")?.unwrap_or_default();
    let script = crate::string_param(params, "script")?.unwrap_or_default();
    let cwd = crate::string_param(params, "cwd")?.unwrap_or_default();
    let port = crate::number_param(params, "port")?;
    let mut args = String::from("{");
    let mut separator = "";
    push_member(&mut args, &mut separator, "command", &command);
    push_member(&mut args, &mut separator, "script", &script);
    push_member(&mut args, &mut separator, "cwd", &cwd);
    if let Some(port) = port.filter(|port| *port >= 1.0) {
        args.push_str(separator);
        args.push_str("\"port\":");
        args.push_str(&format!("{}", port as i64));
    }
    args.push('}');
    let reply = host::commands_run("fem.sidecar_start", &args)?;
    show_sidecar_reply(&reply)
}

/// Stop the sidecar through the native `fem.sidecar_stop` command.
pub fn sidecar_stop() -> Result<String, PluginError> {
    let reply = host::commands_run("fem.sidecar_stop", "{}")?;
    show_sidecar_reply(&reply)
}

/// Check the sidecar through the native `fem.sidecar_status` command.
pub fn sidecar_status() -> Result<String, PluginError> {
    let reply = host::commands_run("fem.sidecar_status", "{}")?;
    show_sidecar_reply(&reply)
}

/// Append `"key": "value"` to a JSON object being built, unless the value is empty.
fn push_member(out: &mut String, separator: &mut &str, key: &str, value: &str) {
    if value.is_empty() {
        return;
    }
    out.push_str(separator);
    out.push_str(&json::quoted(key));
    out.push(':');
    out.push_str(&json::quoted(value));
    *separator = ",";
}

/// One scalar of a native command's JSON reply, as text.
fn scalar_text(value: Option<&json::Json>) -> String {
    match value {
        Some(json::Json::String(text)) => text.clone(),
        Some(json::Json::Number(number)) => format!("{}", *number as i64),
        Some(json::Json::Bool(flag)) => format!("{flag}"),
        _ => String::new(),
    }
}

/// Fill the Solver and Messages panels from a native sidecar command's reply,
/// and return the reply unchanged to the caller.
fn show_sidecar_reply(reply: &str) -> Result<String, PluginError> {
    let parsed = json::parse(reply)
        .map_err(|reason| PluginError::invalid_input("reply", format!("the FEM sidecar command answered invalid JSON: {reason}")))?;
    let status = scalar_text(parsed.get("status"));
    let pid = scalar_text(parsed.get("pid"));
    let command = scalar_text(parsed.get("command"));
    let port = scalar_text(parsed.get("port"));
    let mut messages: Vec<String> = Vec::new();
    messages.push(format!("Status: {status}."));
    if !pid.is_empty() {
        messages.push(format!("PID: {pid}."));
    }
    if !command.is_empty() {
        messages.push(format!("Command: {command}."));
    }
    let exit = scalar_text(parsed.get("exit_code"));
    if !exit.is_empty() {
        messages.push(format!("Exit code: {exit}."));
    }
    let log = scalar_text(parsed.get("log"));
    if !log.is_empty() {
        messages.push(format!("Log file: {log}."));
    }
    if matches!(status.as_str(), "running" | "already-running") {
        messages.push(String::from("The sidecar's output goes to its log file, never to SolidCraft."));
    }

    host::ui_clear_data(SOLVER_PANEL)?;
    let mut data = vec![
        host::Datum::text("/solver/status", &status),
        host::Datum::text("/solver/pid", &pid),
        host::Datum::text("/solver/command", &command),
        host::Datum::text("/solver/port", &port),
    ];
    for (index, message) in messages.iter().enumerate() {
        data.push(host::Datum::text(format!("/solver/messages/{index}/label"), message));
    }
    host::ui_set_data(SOLVER_PANEL, &data)?;
    host::ui_set_data(MESSAGES_PANEL, &[host::Datum::text("/messages/0/label", format!("FEM sidecar: {status}."))])?;
    Ok(String::from(reply))
}

/// Read the sidecar's result document and fill the Results panel.
///
/// `result_path` is relative to the granted `fem-studies` folder. A file that
/// is not there is the panel's empty state; malformed JSON or a missing field
/// is shown as an error, with the reply still successful so the panel keeps
/// what it displays. The document is small: the whole file is read in one
/// `files.read-file` call.
pub fn refresh_results(result_path: &str) -> Result<String, PluginError> {
    let summary = match host::files_read_file(GRANT, result_path) {
        Ok(bytes) => match parse_summary(&bytes) {
            Ok(summary) => summary,
            Err(reason) => return report_problem(result_path, "invalid", &reason),
        },
        // files.read-file answers a missing file as invalid-input on "path".
        Err(PluginError::InvalidInput { field, reason })
            if field == "path" && reason == "no such file" =>
        {
            return report_problem(
                result_path,
                "missing",
                &format!(
                    "No result file {result_path} in the granted folder yet: solve the study, then refresh."
                ),
            )
        }
        Err(error) => return Err(error),
    };

    let iterations = match summary.iterations {
        Some(number) => format!("{number}"),
        None => String::from("-"),
    };
    let error = summary.error.clone().unwrap_or_default();
    show_results(&ResultsView {
        result_path,
        status: &summary.status,
        backend: &summary.backend,
        iterations: &iterations,
        error: &error,
        outputs: &summary.outputs,
        progress: 1.0,
    })?;
    note_results(&format!(
        "Result file {result_path} read: {}, {} output(s).",
        summary.status,
        summary.outputs.len()
    ))?;
    Ok(reply(
        &summary.status,
        result_path,
        Some(&summary.backend),
        summary.iterations,
        &summary.outputs,
        summary.error.as_deref(),
    ))
}

/// Show a read that did not produce a result document, and report it.
fn report_problem(result_path: &str, status: &str, reason: &str) -> Result<String, PluginError> {
    show_results(&ResultsView {
        result_path,
        status,
        backend: "",
        iterations: "",
        error: reason,
        outputs: &[],
        progress: 0.0,
    })?;
    note_results(&format!("Result file {result_path}: {reason}"))?;
    Ok(reply(status, result_path, None, None, &[], Some(reason)))
}

/// `create-report`: write `<study>.report.md` from the saved study state and
/// the sidecar's result document.
///
/// The study fields come from the state saved in the design; the `study_name`
/// input overrides the name. The result comes from the granted folder; the
/// `result_path` input overrides the file. A missing result is written as
/// "missing result" and an unreadable one as "failed": the report is written
/// either way. It carries no timestamp, since the plugin has no clock.
pub fn create_report(params: &json::Json) -> Result<String, PluginError> {
    let saved = saved_state().unwrap_or_default();
    let spec = crate::module_named(&saved.module)
        .or_else(|| crate::module_named("static-structural"));
    let module = if saved.module.is_empty() {
        String::from("static-structural")
    } else {
        saved.module.clone()
    };
    let study_name = crate::string_param(params, "study_name")?
        .or_else(|| (!saved.study_name.is_empty()).then(|| saved.study_name.clone()))
        .unwrap_or_else(|| String::from("static-structural"));
    let study = crate::sanitise(&study_name)?;
    let result_path = match crate::string_param(params, "result_path")? {
        Some(path) => crate::relative_path(&path)?,
        None => format!("{study}.result.json"),
    };
    let fill = |value: &str, default: &str| -> String {
        if value.is_empty() {
            String::from(default)
        } else {
            String::from(value)
        }
    };
    let mesh_path = if saved.mesh_path.is_empty() {
        format!("{study}.msh")
    } else {
        saved.mesh_path.clone()
    };
    let material = fill(&saved.material, spec.map(|spec| spec.material).unwrap_or(""));
    let material_properties = fill(
        &saved.material_properties,
        spec.map(|spec| spec.material_properties).unwrap_or(""),
    );
    let boundary_conditions = fill(
        &saved.boundary_conditions,
        spec.map(|spec| spec.boundary_conditions).unwrap_or(""),
    );
    let solver_parameters = fill(
        &saved.solver_parameters,
        spec.map(|spec| spec.solver_parameters).unwrap_or(""),
    );

    // A missing file is the report's "missing result"; an unreadable one is
    // "failed" with the reason. Any other read error is the caller's.
    let (summary, problem) = match host::files_read_file(GRANT, &result_path) {
        Ok(bytes) => match parse_summary(&bytes) {
            Ok(summary) => (Some(summary), None),
            Err(reason) => (None, Some(reason)),
        },
        Err(PluginError::InvalidInput { field, reason })
            if field == "path" && reason == "no such file" =>
        {
            (None, None)
        }
        Err(error) => return Err(error),
    };
    let outcome = match (&summary, &problem) {
        (Some(summary), _) if summary.status == "done" => report::Outcome::Converged,
        (Some(_), _) | (None, Some(_)) => report::Outcome::Failed,
        (None, None) => report::Outcome::Missing,
    };
    let view = report::Report {
        study: &study,
        module: &module,
        mesh_path: &mesh_path,
        material: &material,
        material_properties: &material_properties,
        boundary_conditions: &boundary_conditions,
        solver_parameters: &solver_parameters,
        result_path: &result_path,
        result: summary.as_ref(),
        result_problem: problem.as_deref(),
        outcome,
    };
    let content = view.render();
    let report_file = format!("{study}.report.md");
    host::files_write_file(GRANT, &report_file, content.as_bytes())?;
    note_results(&format!(
        "Report {report_file} written ({}).",
        outcome.label()
    ))?;

    let mut out = String::from("{");
    member(&mut out, "status", &json::quoted("written"));
    member(&mut out, "report", &json::quoted(&report_file));
    member(&mut out, "study", &json::quoted(&study));
    member(&mut out, "result", &json::quoted(&result_path));
    member(&mut out, "interpretation", &json::quoted(outcome.label()));
    if let Some(summary) = &summary {
        member(&mut out, "backend", &json::quoted(&summary.backend));
        member(&mut out, "solver_status", &json::quoted(&summary.status));
        if let Some(iterations) = summary.iterations {
            member(&mut out, "iterations", &format!("{iterations}"));
        }
        member(&mut out, "outputs", &format!("{}", summary.outputs.len()));
        if let Some(error) = &summary.error {
            member(&mut out, "error", &json::quoted(error));
        }
    }
    if let Some(problem) = &problem {
        member(&mut out, "error", &json::quoted(problem));
    }
    member(&mut out, "content", &json::quoted(&content));
    out.push('}');
    Ok(out)
}

/// What the Results panel shows after one read.
struct ResultsView<'a> {
    result_path: &'a str,
    status: &'a str,
    backend: &'a str,
    iterations: &'a str,
    error: &'a str,
    outputs: &'a [String],
    progress: f64,
}

/// Replace the Results panel's data with one view. Clearing first drops rows
/// of an earlier read that the new one does not set.
fn show_results(view: &ResultsView) -> Result<(), PluginError> {
    host::ui_clear_data(RESULTS_PANEL)?;
    let mut data = vec![
        host::Datum::number("/solve/progress", view.progress),
        host::Datum::text("/results/result_path", view.result_path),
        host::Datum::text("/results/status", view.status),
        host::Datum::text("/results/backend", view.backend),
        host::Datum::text("/results/iterations", view.iterations),
        host::Datum::text("/results/error", view.error),
    ];
    for (index, output) in view.outputs.iter().enumerate() {
        data.push(host::Datum::text(
            format!("/results/outputs/{index}/label"),
            output,
        ));
    }
    host::ui_set_data(RESULTS_PANEL, &data)
}

/// Show one line in the Messages panel.
fn note_results(message: &str) -> Result<(), PluginError> {
    host::ui_set_data(
        MESSAGES_PANEL,
        &[host::Datum::text("/messages/0/label", message)],
    )
}

/// Read the bytes as the sidecar's result document.
fn parse_summary(document: &[u8]) -> Result<ResultSummary, String> {
    let text = core::str::from_utf8(document)
        .map_err(|_| String::from("the result file is not UTF-8 text"))?;
    let parsed = json::parse(text).map_err(|reason| format!("not valid JSON: {reason}"))?;
    ResultSummary::from_json(&parsed)
}

/// The entry's JSON reply: the read outcome and what it found. Numbers are
/// written as JSON numbers; the text fields are escaped.
fn reply(
    status: &str,
    result_path: &str,
    backend: Option<&str>,
    iterations: Option<f64>,
    outputs: &[String],
    error: Option<&str>,
) -> String {
    let mut out = String::from("{");
    member(&mut out, "status", &json::quoted(status));
    member(&mut out, "result", &json::quoted(result_path));
    if let Some(backend) = backend {
        member(&mut out, "backend", &json::quoted(backend));
    }
    if let Some(iterations) = iterations {
        member(&mut out, "iterations", &format!("{iterations}"));
    }
    member(&mut out, "outputs", &format!("{}", outputs.len()));
    if let Some(error) = error {
        member(&mut out, "error", &json::quoted(error));
    }
    out.push('}');
    out
}

fn member(out: &mut String, key: &str, value: &str) {
    if out.len() > 1 {
        out.push(',');
    }
    out.push_str(&json::quoted(key));
    out.push(':');
    out.push_str(value);
}

/// Show the latest study in the Messages panel. Best effort: a missing panel
/// must never fail the study that was just written.
pub fn note_study(study: &str, module: &str) {
    let _ = host::ui_set_data(
        MESSAGES_PANEL,
        &[host::Datum::text(
            "/messages/0/label",
            format!("Queued {study} for module {module}."),
        )],
    );
}

/// The state saved in the design, for filling fields a caller left out. Best
/// effort: an absent or unreadable document is none, never an error.
pub fn saved_state() -> Option<WorkspaceState> {
    match state::load() {
        Ok(state::Loaded::Current(saved)) | Ok(state::Loaded::Older(saved)) => Some(saved),
        _ => None,
    }
}

/// Keep the state of the last study in the design's plugin storage. Best
/// effort: the study file is already written, so a storage refusal is only
/// reported in the Messages panel, never as a failed study. Returns what
/// happened to the saved document, for the entry's reply.
pub fn remember_study(saved: &WorkspaceState) -> &'static str {
    remember(saved)
}

/// Save the workspace state and report the outcome in the Messages panel.
fn remember(saved: &WorkspaceState) -> &'static str {
    let (message, status) = match state::save(saved) {
        Ok(state::Saved::Written) => (String::from("Saved the Simulation state in the design."), "written"),
        Ok(state::Saved::Patched) => (String::from("Updated the Simulation state in the design."), "patched"),
        Ok(state::Saved::KeptNewer) => (
            String::from("The design keeps Simulation data from a newer plugin version: it was left unchanged."),
            "kept-newer",
        ),
        Err(error) => (format!("The Simulation state was not saved: {error}"), "failed"),
    };
    let _ = host::ui_set_data(
        MESSAGES_PANEL,
        &[host::Datum::text("/messages/1/label", message)],
    );
    status
}

/// `materials`: filter the embedded library into the Materials panel.
///
/// The search text (the `search` input or the form field's change event) is
/// kept in the workspace state so a later row click maps its index back to the
/// same filtered list. An empty or absent search lists every material.
pub fn list_materials(params: &json::Json) -> Result<String, PluginError> {
    let saved = saved_state();
    let requested = crate::string_param(params, "search")?.or_else(|| {
        crate::panel_event(params)
            .and_then(|event| crate::event_value_for(event, "/materials/search"))
    });
    let search = requested
        .clone()
        .or_else(|| saved.as_ref().map(|saved| saved.material_search.clone()))
        .unwrap_or_default();
    let matches = materials::matching(&search);
    show_materials(&search, &matches)?;
    // Only a changed search needs a write; reloading the list leaves the
    // design alone.
    let status = match (&requested, &saved) {
        (None, _) => "unchanged",
        (Some(_), None) => {
            let mut record = WorkspaceState::default();
            record.material_search = search.clone();
            remember(&record)
        }
        (Some(_), Some(saved)) if saved.material_search == search => "unchanged",
        (Some(_), Some(saved)) => {
            let mut record = saved.clone();
            record.material_search = search.clone();
            remember(&record)
        }
    };
    let names: Vec<String> = matches.iter().map(|material| json::quoted(material.name)).collect();
    Ok(format!(
        "{{\"search\":{},\"matches\":{},\"total\":{},\"materials\":[{}],\"state\":{}}}",
        json::quoted(&search),
        matches.len(),
        materials::MATERIALS.len(),
        names.join(","),
        json::quoted(status),
    ))
}

/// `use-material`: fill the Study form's `material` and `material_properties`
/// from the embedded library and keep them in the workspace state.
///
/// The material comes from the `material` input, a Materials row click, the
/// saved state or `steel`; the module whose property card is written comes
/// from the `module` input, the Study form's module field, the saved state or
/// `static-structural`.
pub fn use_material(params: &json::Json) -> Result<String, PluginError> {
    let saved = saved_state().unwrap_or_default();
    let event = crate::panel_event(params);
    let row = event.and_then(|event| row_material(event, &saved.material_search));
    let material_name = match crate::string_param(params, "material")? {
        Some(name) => name,
        None => match row {
            Some(material) => String::from(material.name),
            None if !saved.material.is_empty() => saved.material.clone(),
            None => String::from("steel"),
        },
    };
    let material = materials::find(&material_name).ok_or_else(|| {
        PluginError::invalid_input(
            "material",
            format!("'{material_name}' is not in the material library: choose {}", materials::names()),
        )
    })?;
    let module_name = crate::string_param(params, "module")?
        .or_else(|| event.and_then(|event| crate::event_value_for(event, "/study/module")))
        .or_else(|| (!saved.module.is_empty()).then(|| saved.module.clone()))
        .unwrap_or_else(|| String::from("static-structural"));
    let spec = crate::module_named(&module_name).ok_or_else(|| {
        PluginError::invalid_input(
            "module",
            format!("'{module_name}' is not a simulation module"),
        )
    })?;
    let properties = material.properties(spec.entry);
    let record = WorkspaceState {
        module: if saved.module.is_empty() {
            String::from(spec.entry)
        } else {
            saved.module.clone()
        },
        study_name: saved.study_name.clone(),
        mesh_path: saved.mesh_path.clone(),
        material: String::from(material.name),
        material_properties: properties.clone(),
        boundary_conditions: saved.boundary_conditions.clone(),
        solver_parameters: saved.solver_parameters.clone(),
        last_result: saved.last_result.clone(),
        material_search: saved.material_search.clone(),
    };
    let status = remember(&record);
    host::ui_set_data(
        STUDY_PANEL,
        &[
            host::Datum::text("/study/material", material.name),
            host::Datum::text("/study/material_properties", &properties),
        ],
    )?;
    Ok(format!(
        "{{\"material\":{},\"category\":{},\"module\":{},\"material_properties\":{},\"state\":{}}}",
        json::quoted(material.name),
        json::quoted(material.category),
        json::quoted(spec.entry),
        json::quoted(&properties),
        json::quoted(status),
    ))
}

/// The Materials panel's data: the search field and one row per match,
/// labelled with the material and described by its category and properties.
fn show_materials(search: &str, matches: &[&materials::Material]) -> Result<(), PluginError> {
    host::ui_clear_data(MATERIALS_PANEL)?;
    let mut data = vec![host::Datum::text("/materials/search", search)];
    for (index, material) in matches.iter().enumerate() {
        data.push(host::Datum::text(
            format!("/materials/library/{index}/label"),
            material.name,
        ));
        data.push(host::Datum::text(
            format!("/materials/library/{index}/status"),
            material.summary(),
        ));
    }
    host::ui_set_data(MATERIALS_PANEL, &data)
}

/// The material a Materials row click names: rows are the filtered library,
/// in library order.
fn row_material(event: &json::Json, search: &str) -> Option<&'static materials::Material> {
    if event.get("path")?.as_str()? != "/materials/library" {
        return None;
    }
    let index = event.get("row")?.as_str()?.parse::<usize>().ok()?;
    materials::matching(search).get(index).copied()
}

fn panel(area: &mut Area, id: &str, title: &str, zones: &[u8], layout: &[u8]) {
    area.string(id);
    area.string(title);
    area.list(zones, 1, zones.len() as u32);
    area.raw(layout);
}

/// The `declarations` record: UI version 1, six panels, one workspace.
pub fn declarations() -> *mut u8 {
    let mut panels = Area::new();
    panel(&mut panels, PANEL_ID, PANEL_TITLE, &[DOCK_RIGHT], &layout().bytes);
    for spec in EXTRA_PANELS {
        panel(&mut panels, spec.id, spec.title, spec.zones, &(spec.layout)());
    }

    let mut workspaces = Area::new();
    workspaces.raw(&simulation_workspace());

    let mut area = Area::new();
    area.u32(UI_VERSION);
    area.list(&panels.bytes, 4, 1 + EXTRA_PANELS.len() as u32);
    area.list(&workspaces.bytes, 4, 1);
    debug_assert_eq!(area.bytes.len(), DECLARATIONS_BYTES);
    host::allocate_bytes(&area.bytes, 4) as *mut u8
}

/// The size of `declarations`, so the caller can be sure the layout above adds
/// up: `ui-version` plus two list headers.
pub const DECLARATIONS_BYTES: usize = 20;
