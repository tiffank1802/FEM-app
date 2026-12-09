//! The host-drawn Simulation panel.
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
//! - `list<T>` is a pointer and a length, both `u32`; the elements live in
//!   their own allocation with `T`'s size as the stride.
//!
//! The panel mirrors the workbench's own Simulation window: modules under
//! their catalogue category, each with the catalogue status, a Study tab that
//! names a study and creates it, and a Results tab. Every string is ASCII and
//! every widget is drawn by SolidCraft.

use alloc::string::String;
use alloc::vec::Vec;
use crate::host;

const UI_VERSION: u32 = 1;
const PANEL_ID: &str = "fem-simulation";
const PANEL_TITLE: &str = "Simulation";
/// `dock-zone` case index: left, right, bottom.
const DOCK_RIGHT: u8 = 1;

/// `widget` case indexes, in the interface's declaration order.
const WIDGET_GROUP: u8 = 0;
const WIDGET_TABS: u8 = 1;
const WIDGET_TOOLBAR: u8 = 3;
const WIDGET_FORM: u8 = 5;
const WIDGET_TEXT: u8 = 10;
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

/// The entry the Study tab's fields and button run.
const CREATE_STUDY: &str = "create-study";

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
];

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
    nodes.raw(&text_node("The FEM sidecar writes results beside each study."));
    nodes.raw(&empty_state_node(
        "No results yet: solve a study and its output files appear in the granted folder.",
    ));
    nodes.raw(&text_node("Results view: planned"));
    nodes.raw(&group_node(&[39, 40, 41]));

    debug_assert_eq!(nodes.bytes.len() / NODE_BYTES, 43);
    let mut area = Area::new();
    area.u32(0);
    area.list(&nodes.bytes, 4, 43);
    area
}

fn panel(area: &mut Area) {
    area.string(PANEL_ID);
    area.string(PANEL_TITLE);
    area.list(&[DOCK_RIGHT], 1, 1);
    area.raw(&layout().bytes);
}

/// The `declarations` record: UI version 1, one panel, no workspaces.
pub fn declarations() -> *mut u8 {
    let mut panels = Area::new();
    panel(&mut panels);

    let mut area = Area::new();
    area.u32(UI_VERSION);
    area.list(&panels.bytes, 4, 1);
    area.list(&[], 4, 0);
    debug_assert_eq!(area.bytes.len(), DECLARATIONS_BYTES);
    host::allocate_bytes(&area.bytes, 4) as *mut u8
}

/// The size of `declarations`, so the caller can be sure the layout above adds
/// up: `ui-version` plus two list headers.
pub const DECLARATIONS_BYTES: usize = 20;
