//! The Simulation workspace state kept in the design's plugin storage.
//!
//! The state is the plugin's own data in the open design (capability `storage@0.1`), read and
//! written through the app commands `storage.get`, `storage.set` and `storage.patch`:
//!
//! ```json
//! {
//!   "version": 1,
//!   "module": "static-structural",
//!   "study_name": "static-structural",
//!   "mesh_path": "static-structural.msh",
//!   "material": "steel",
//!   "material_properties": "E=210 GPa; nu=0.3",
//!   "boundary_conditions": "fixed=all",
//!   "solver_parameters": "backend=dealii; tolerance=1e-8",
//!   "last_result": "static-structural.study.json",
//!   "material_search": "steel"
//! }
//! ```
//!
//! `version` is the document's own schema version, separate from the data format the host
//! stamps (`runtime.data_format`). A document this build does not know is never overwritten:
//! the workspace shows a note and starts empty, and the design keeps its data byte for byte.
//! Reading is lenient with the fields: a missing or non-text field is empty there, and the
//! caller fills it with the module's default.

use crate::host::{self, PluginError};
use crate::json::{self, Json};
use alloc::format;
use alloc::string::String;

/// The schema version of the state document this build writes. A higher number was written by
/// a newer plugin: it is kept, never overwritten.
pub const STATE_VERSION: u32 = 1;

/// What the Simulation workspace keeps across closing and reopening a design.
#[derive(Clone, Default, PartialEq)]
pub struct WorkspaceState {
    /// The module entry id, such as `static-structural`.
    pub module: String,
    pub study_name: String,
    pub mesh_path: String,
    pub material: String,
    pub material_properties: String,
    pub boundary_conditions: String,
    pub solver_parameters: String,
    /// The study document of the last queued study: the files the sidecar's results sit by.
    pub last_result: String,
    /// The Materials panel's search text. It is kept so a row click maps to
    /// the row of the list the user saw, even after the list was filtered.
    pub material_search: String,
}

/// How reading the stored state went.
pub enum Loaded {
    /// The design holds no state yet: a new design, or one saved before this feature.
    Empty,
    /// A document of this schema version.
    Current(WorkspaceState),
    /// A document of an older schema version; the fields it lacks are empty.
    Older(WorkspaceState),
    /// A document from a newer version of the plugin, or data saved in a newer data format:
    /// it is kept as it is.
    Unsupported,
    /// The stored document is not the state this plugin writes.
    Malformed,
}

/// How saving the state went.
pub enum Saved {
    /// Written with `storage.set`: no data yet, an older format, or a malformed document.
    Written,
    /// Merged into the current document with `storage.patch`.
    Patched,
    /// The design holds data from a newer version: nothing was written.
    KeptNewer,
}

impl WorkspaceState {
    /// The document as JSON: every field is text, escaped by the writer.
    pub fn to_json(&self) -> String {
        let mut out = String::new();
        out.push('{');
        out.push_str("\"version\": ");
        out.push_str(&format!("{STATE_VERSION}"));
        push_text(&mut out, "module", &self.module);
        push_text(&mut out, "study_name", &self.study_name);
        push_text(&mut out, "mesh_path", &self.mesh_path);
        push_text(&mut out, "material", &self.material);
        push_text(&mut out, "material_properties", &self.material_properties);
        push_text(&mut out, "boundary_conditions", &self.boundary_conditions);
        push_text(&mut out, "solver_parameters", &self.solver_parameters);
        push_text(&mut out, "last_result", &self.last_result);
        push_text(&mut out, "material_search", &self.material_search);
        out.push('}');
        out
    }
}

fn push_text(out: &mut String, key: &str, value: &str) {
    out.push_str(", ");
    out.push_str(&json::quoted(key));
    out.push_str(": ");
    out.push_str(&json::quoted(value));
}

/// One text member; a missing or non-text one is none.
fn text(document: &Json, key: &str) -> Option<String> {
    document.get(key).and_then(Json::as_str).map(String::from)
}

/// The document's schema version; a missing one is 0 (older), a non-number none (malformed).
fn version_of(document: &Json) -> Option<u32> {
    match document.get("version") {
        None => Some(0),
        Some(Json::Number(number)) if *number >= 0.0 && *number <= u32::MAX as f64 => {
            Some(*number as u32)
        }
        Some(_) => None,
    }
}

fn state_from(document: &Json) -> WorkspaceState {
    WorkspaceState {
        module: text(document, "module").unwrap_or_default(),
        study_name: text(document, "study_name").unwrap_or_default(),
        mesh_path: text(document, "mesh_path").unwrap_or_default(),
        material: text(document, "material").unwrap_or_default(),
        material_properties: text(document, "material_properties").unwrap_or_default(),
        boundary_conditions: text(document, "boundary_conditions").unwrap_or_default(),
        solver_parameters: text(document, "solver_parameters").unwrap_or_default(),
        last_result: text(document, "last_result").unwrap_or_default(),
        material_search: text(document, "material_search").unwrap_or_default(),
    }
}

/// `storage.get {}`: the running plugin's own data, as the command prints it.
fn read() -> Result<Json, PluginError> {
    let reply = host::commands_run("storage.get", "{}")?;
    json::parse(&reply)
        .map_err(|reason| PluginError::Trap(format!("storage.get returned invalid JSON: {reason}")))
}

fn format_of(reply: &Json, key: &str) -> Option<u32> {
    match reply.get(key) {
        Some(Json::Number(number)) => Some(*number as u32),
        _ => None,
    }
}

/// Read the state saved in the design. A storage refusal is the caller's to show: the
/// workspace still opens without it.
pub fn load() -> Result<Loaded, PluginError> {
    let reply = read()?;
    let document = reply.get("document").cloned().unwrap_or(Json::Null);
    if matches!(document, Json::Null) {
        return Ok(Loaded::Empty);
    }
    let read_only = matches!(reply.get("read_only"), Some(Json::Bool(true)));
    if document.as_object().is_none() {
        return Ok(Loaded::Malformed);
    }
    let Some(version) = version_of(&document) else {
        return Ok(Loaded::Malformed);
    };
    if read_only || version > STATE_VERSION {
        return Ok(Loaded::Unsupported);
    }
    let state = state_from(&document);
    if version < STATE_VERSION {
        Ok(Loaded::Older(state))
    } else {
        Ok(Loaded::Current(state))
    }
}

/// Save the state after a change. `storage.set` creates the document or replaces an older or
/// malformed one; `storage.patch` (an RFC 7396 merge) updates a current one in place. Nothing
/// is written over data a newer version of the plugin saved.
pub fn save(state: &WorkspaceState) -> Result<Saved, PluginError> {
    let reply = read()?;
    let document = reply.get("document").cloned().unwrap_or(Json::Null);
    if matches!(reply.get("read_only"), Some(Json::Bool(true))) {
        return Ok(Saved::KeptNewer);
    }
    let saved_format = format_of(&reply, "format").unwrap_or(0);
    let plugin_format = format_of(&reply, "plugin_format").unwrap_or(saved_format);
    match version_of(&document) {
        // An object this build cannot version is not ours to overwrite.
        None if document.as_object().is_some() => return Ok(Saved::KeptNewer),
        Some(version) if version > STATE_VERSION => return Ok(Saved::KeptNewer),
        _ => {}
    }
    let text = state.to_json();
    if matches!(document, Json::Null)
        || saved_format < plugin_format
        || version_of(&document) != Some(STATE_VERSION)
    {
        host::commands_run("storage.set", &format!("{{\"document\":{text}}}"))?;
        Ok(Saved::Written)
    } else {
        host::commands_run("storage.patch", &format!("{{\"patch\":{text}}}"))?;
        Ok(Saved::Patched)
    }
}
