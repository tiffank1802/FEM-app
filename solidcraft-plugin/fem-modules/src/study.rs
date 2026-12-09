//! The study document, matching the workbench's `fem::Study` schema
//! (`include/fem/study/study.h` and `src/study/study_json.cc`).
//!
//! The same fields and the same stable layout are written here so the FEM
//! sidecar can read the file with the C++ `fem::study_from_json` unchanged:
//! `module`, `mesh_path`, `materials`, `boundary_conditions` and
//! `solver_parameters`, with map values kept as opaque strings.

use crate::json;
use alloc::collections::BTreeMap;
use alloc::string::String;

pub struct Study {
    pub module: &'static str,
    pub mesh_path: String,
    pub materials: BTreeMap<String, String>,
    pub boundary_conditions: BTreeMap<String, String>,
    pub solver_parameters: BTreeMap<String, String>,
}

impl Study {
    pub fn to_json(&self) -> String {
        let mut out = String::new();
        out.push_str("{\n  \"module\": ");
        out.push_str(&json::quoted(self.module));
        out.push_str(",\n  \"mesh_path\": ");
        out.push_str(&json::quoted(&self.mesh_path));
        out.push_str(",\n  \"materials\": ");
        push_map(&mut out, &self.materials);
        out.push_str(",\n  \"boundary_conditions\": ");
        push_map(&mut out, &self.boundary_conditions);
        out.push_str(",\n  \"solver_parameters\": ");
        push_map(&mut out, &self.solver_parameters);
        out.push_str("\n}\n");
        out
    }

    /// The same checks as `Study::validate`: a mesh path, materials, and no
    /// empty name or value in any map.
    pub fn validate(&self) -> Result<(), String> {
        if self.mesh_path.is_empty() {
            return Err(String::from("the mesh path is empty"));
        }
        if self.materials.is_empty() {
            return Err(String::from("it has no materials"));
        }
        for (what, entries) in [
            ("material", &self.materials),
            ("boundary condition", &self.boundary_conditions),
            ("solver parameter", &self.solver_parameters),
        ] {
            for (name, value) in entries {
                if name.is_empty() {
                    return Err(alloc::format!("a {what} has an empty name"));
                }
                if value.is_empty() {
                    return Err(alloc::format!("the {what} '{name}' has an empty value"));
                }
            }
        }
        Ok(())
    }
}

fn push_map(out: &mut String, entries: &BTreeMap<String, String>) {
    out.push('{');
    let mut first = true;
    for (name, value) in entries {
        if !first {
            out.push_str(", ");
        }
        first = false;
        out.push_str(&json::quoted(name));
        out.push_str(": ");
        out.push_str(&json::quoted(value));
    }
    out.push('}');
}
