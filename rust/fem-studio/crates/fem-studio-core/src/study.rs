//! Studies and their JSON contract with the solver sidecar.
//!
//! A study is the hand-over point between the studio and a solver backend: it
//! names the module, the mesh, the materials, the boundary conditions and the
//! backend-specific solver parameters. The document below matches the C++
//! workbench (`include/fem/study/study.h`) and the sidecar's
//! `POST /api/studies` contract byte for byte in its field names.

use crate::modules::ModuleId;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// A minimal, serialisable description of one simulation study.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Study {
    pub module: ModuleId,
    pub mesh_path: String,
    #[serde(default)]
    pub materials: BTreeMap<String, String>,
    #[serde(default)]
    pub boundary_conditions: BTreeMap<String, String>,
    #[serde(default)]
    pub solver_parameters: BTreeMap<String, String>,
}

impl Default for Study {
    fn default() -> Self {
        Self {
            module: ModuleId::StaticStructural,
            mesh_path: "fixtures/plate.msh".to_owned(),
            materials: BTreeMap::from([("steel".to_owned(), "linear elastic".to_owned())]),
            boundary_conditions: BTreeMap::from([
                ("fixed".to_owned(), "left edge".to_owned()),
                ("load".to_owned(), "right edge 1 kN".to_owned()),
            ]),
            solver_parameters: BTreeMap::from([
                ("degree".to_owned(), "2".to_owned()),
                ("linear_solver".to_owned(), "direct".to_owned()),
            ]),
        }
    }
}

impl Study {
    pub fn new(module: ModuleId) -> Self {
        Self {
            module,
            ..Self::default()
        }
    }

    /// Returns an error message when the study cannot be handed to a backend.
    pub fn validate(&self) -> Result<(), String> {
        if self.mesh_path.trim().is_empty() {
            return Err("study mesh path is empty".to_owned());
        }
        if self.materials.is_empty() {
            return Err("study has no materials".to_owned());
        }
        let entries = [
            (&self.materials, "material"),
            (&self.boundary_conditions, "boundary condition"),
            (&self.solver_parameters, "solver parameter"),
        ];
        for (map, what) in entries {
            for (name, value) in map {
                if name.trim().is_empty() {
                    return Err(format!("{what} has an empty name"));
                }
                if value.trim().is_empty() {
                    return Err(format!("{what} '{name}' has an empty value"));
                }
            }
        }
        Ok(())
    }

    /// The stable study document posted to the sidecar.
    pub fn to_json(&self) -> Result<String, String> {
        serde_json::to_string_pretty(self).map_err(|error| error.to_string())
    }

    /// Parses a study document, rejecting unknown fields and invalid studies.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let study: Study = serde_json::from_str(text).map_err(|error| error.to_string())?;
        study.validate()?;
        Ok(study)
    }

    pub fn to_json_value(&self) -> Result<serde_json::Value, String> {
        serde_json::to_value(self).map_err(|error| error.to_string())
    }
}

/// The result document the sidecar returns for a study.
///
/// Mirrors `include/fem/results/result_summary.h` and the writer in
/// `apps/fem_sidecar/main.cc`: `id`/`study` identify the run, `backend` names
/// the solver, `status` is `done` or `failed`, `iterations` is optional, and
/// `outputs`/`error` describe what was written or what went wrong.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct StudyResult {
    #[serde(default)]
    pub id: Option<String>,
    #[serde(default)]
    pub study: Option<String>,
    #[serde(default)]
    pub backend: String,
    #[serde(default)]
    pub status: String,
    #[serde(default)]
    pub iterations: Option<u64>,
    #[serde(default)]
    pub outputs: Vec<String>,
    #[serde(default)]
    pub error: Option<String>,
}

impl StudyResult {
    pub fn from_json(text: &str) -> Result<Self, String> {
        serde_json::from_str(text).map_err(|error| error.to_string())
    }

    pub fn succeeded(&self) -> bool {
        self.status == "done"
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;

    #[test]
    fn study_json_round_trips() {
        let study = Study::default();
        let json = study.to_json().unwrap();
        let parsed = Study::from_json(&json).unwrap();
        assert_eq!(parsed, study);
    }

    #[test]
    fn study_json_uses_the_sidecar_field_names() {
        let study = Study::new(ModuleId::Thermal);
        let value: Value = serde_json::from_str(&study.to_json().unwrap()).unwrap();
        let object = value.as_object().unwrap();
        let mut keys: Vec<&str> = object.keys().map(String::as_str).collect();
        keys.sort_unstable();
        assert_eq!(
            keys,
            [
                "boundary_conditions",
                "materials",
                "mesh_path",
                "module",
                "solver_parameters",
            ]
        );
        assert_eq!(object["module"], "thermal");
    }

    #[test]
    fn study_json_is_deterministic() {
        let study = Study::default();
        assert_eq!(study.to_json().unwrap(), study.to_json().unwrap());
        // BTreeMap ordering: fixed before load, independent of insertion order.
        assert!(
            study.to_json().unwrap().find("\"fixed\"").unwrap()
                < study.to_json().unwrap().find("\"load\"").unwrap()
        );
    }

    #[test]
    fn study_validation_rejects_empty_parts() {
        let mut study = Study::default();
        study.mesh_path.clear();
        assert!(study.validate().is_err());

        let mut study = Study::default();
        study.materials.clear();
        assert!(study.validate().is_err());

        let mut study = Study::default();
        study
            .solver_parameters
            .insert("degree".to_owned(), String::new());
        let error = study.validate().unwrap_err();
        assert!(error.contains("degree"));
    }

    #[test]
    fn study_json_rejects_unknown_fields_and_bad_modules() {
        let unknown = r#"{"module":"modal","mesh_path":"a.msh","materials":{"s":"e"},"unknown":1}"#;
        assert!(Study::from_json(unknown).is_err());

        let bad_module = r#"{"module":"nope","mesh_path":"a.msh","materials":{"s":"e"}}"#;
        assert!(Study::from_json(bad_module).is_err());

        let missing_material = r#"{"module":"modal","mesh_path":"a.msh"}"#;
        assert!(Study::from_json(missing_material).is_err());
    }

    #[test]
    fn result_document_parses_the_sidecar_response() {
        let json = r#"{
            "id": "study-1",
            "backend": "LinearElasticity<3>",
            "status": "done",
            "iterations": 7,
            "outputs": ["/tmp/out.vtu"]
        }"#;
        let result = StudyResult::from_json(json).unwrap();
        assert_eq!(result.backend, "LinearElasticity<3>");
        assert!(result.succeeded());
        assert_eq!(result.iterations, Some(7));
        assert_eq!(result.outputs, ["/tmp/out.vtu"]);
        assert_eq!(result.error, None);

        let failed = StudyResult::from_json(
            r#"{"backend":"x","status":"failed","outputs":[],"error":"mesh not found"}"#,
        )
        .unwrap();
        assert!(!failed.succeeded());
        assert_eq!(failed.error.as_deref(), Some("mesh not found"));
    }
}
