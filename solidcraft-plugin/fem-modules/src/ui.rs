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
const WIDGET_TOOLBAR: u8 = 3;
const WIDGET_TEXT: u8 = 10;

/// Size of the `node` record: the `widget` variant with its largest payload.
const NODE_BYTES: usize = 56;
/// Size of `button-spec`: label string, `option<string>` icon, entry string.
const BUTTON_BYTES: usize = 28;
/// Size of `option<string>`: one byte of case, padding, an eight-byte string.
const OPTION_STRING_BYTES: usize = 12;

/// One ribbon command offered as a panel button: the label the host draws and
/// the manifest entry it runs with that entry's defaults.
struct ModuleButton {
    label: &'static str,
    entry: &'static str,
}

const MODULES: &[ModuleButton] = &[
    ModuleButton { label: "Static structural", entry: "static-structural" },
    ModuleButton { label: "Modal", entry: "modal" },
    ModuleButton { label: "Thermal", entry: "thermal" },
    ModuleButton { label: "Acoustics", entry: "acoustics" },
    ModuleButton { label: "Electromagnetics", entry: "electromagnetics" },
    ModuleButton { label: "CFD", entry: "cfd" },
    ModuleButton { label: "Multiphysics", entry: "multiphysics" },
    ModuleButton { label: "Optimization", entry: "optimization" },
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

/// The panel's node tree: a group holding the module buttons and the status
/// lines. Node 0 is the root.
fn layout() -> Area {
    let mut nodes = Area::new();
    nodes.raw(&group_node(&[1, 2, 3, 4]));
    nodes.raw(&text_node("FEM modules: 8 study types"));
    nodes.raw(&toolbar_node(MODULES));
    nodes.raw(&text_node(
        "Study files: fem-studies/<study>.step and fem-studies/<study>.study.json",
    ));
    nodes.raw(&text_node(
        "Status: ready. The FEM sidecar solves studies in the granted folder.",
    ));

    let mut area = Area::new();
    area.u32(0);
    area.list(&nodes.bytes, 4, 5);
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
