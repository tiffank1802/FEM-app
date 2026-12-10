//! The sidecar's `<study>.result.json` document, as the Results panel shows it.
//!
//! The writer is `apps/fem_sidecar/main.cc`; the workbench reads it with
//! `fem::result_summary_from_json` (`src/results/result_summary.cc`), which
//! requires `study`, `backend`, `status` and `outputs` and accepts optional
//! `iterations` and `error`. The plugin shows the same fields except `study`
//! (the file's own name already says it) and validates them the same way, so a
//! document the workbench accepts also fills the panel.

use crate::json;
use alloc::collections::BTreeMap;
use alloc::format;
use alloc::string::String;
use alloc::vec::Vec;

/// One outcome of a study, as the sidecar records it.
pub struct ResultSummary {
    pub backend: String,
    pub status: String,
    pub iterations: Option<f64>,
    pub outputs: Vec<String>,
    pub error: Option<String>,
}

impl ResultSummary {
    /// Read the document, refusing a non-object, a missing required field or a
    /// field of the wrong type, with a message naming the field.
    pub fn from_json(document: &json::Json) -> Result<Self, String> {
        let members = document
            .as_object()
            .ok_or_else(|| String::from("the result document is not a JSON object"))?;
        let backend = required_string(members, "backend")?;
        let status = required_string(members, "status")?;
        let outputs = members
            .get("outputs")
            .ok_or_else(|| String::from("the result document has no 'outputs' field"))?
            .as_array()
            .ok_or_else(|| String::from("the 'outputs' field is not a list"))?
            .iter()
            .map(|item| {
                item.as_str().map(String::from).ok_or_else(|| {
                    String::from("the 'outputs' field holds a value that is not a string")
                })
            })
            .collect::<Result<Vec<String>, String>>()?;
        let iterations = match members.get("iterations") {
            None => None,
            Some(value) => Some(
                value
                    .as_number()
                    .ok_or_else(|| String::from("the 'iterations' field is not a number"))?,
            ),
        };
        let error = match members.get("error") {
            None => None,
            Some(value) => Some(
                value
                    .as_str()
                    .map(String::from)
                    .ok_or_else(|| String::from("the 'error' field is not a string"))?,
            ),
        };
        Ok(Self {
            backend,
            status,
            iterations,
            outputs,
            error,
        })
    }
}

fn required_string(members: &BTreeMap<String, json::Json>, key: &str) -> Result<String, String> {
    let value = members
        .get(key)
        .ok_or_else(|| format!("the result document has no '{key}' field"))?;
    let text = value
        .as_str()
        .ok_or_else(|| format!("the '{key}' field is not a string"))?;
    if text.is_empty() {
        return Err(format!("the '{key}' field is empty"));
    }
    Ok(String::from(text))
}
