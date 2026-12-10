//! The document every workspace edits, and the shared handle to it.

use crate::geometry::{PlateParams, PlateWithHole};
use crate::modules::ModuleId;
use crate::study::{Study, StudyResult};
use std::sync::{Arc, RwLock, RwLockReadGuard, RwLockWriteGuard};

/// The studio's open project: geometry, studies, selection and last result.
#[derive(Clone, Debug)]
pub struct Document {
    pub project_name: String,
    pub geometry: PlateWithHole,
    pub studies: Vec<Study>,
    pub active_study: usize,
    /// Index of the selected face of [`Self::geometry`].
    pub selected_face: Option<usize>,
    pub last_result: Option<StudyResult>,
}

impl Default for Document {
    fn default() -> Self {
        Self {
            project_name: "Plate with hole".to_owned(),
            geometry: PlateWithHole::default(),
            studies: vec![Study::default()],
            active_study: 0,
            selected_face: None,
            last_result: None,
        }
    }
}

impl Document {
    pub fn new(project_name: impl Into<String>) -> Self {
        Self {
            project_name: project_name.into(),
            ..Self::default()
        }
    }

    pub fn active_study(&self) -> Option<&Study> {
        self.studies.get(self.active_study)
    }

    pub fn active_study_mut(&mut self) -> Option<&mut Study> {
        self.studies.get_mut(self.active_study)
    }

    /// Selects a face (or clears the selection) and returns it.
    pub fn select_face(&mut self, face: Option<usize>) -> Option<usize> {
        let face = face.filter(|&index| index < self.geometry.mesh.faces.len());
        self.selected_face = face;
        face
    }

    /// Rebuilds the geometry from new parameters.
    pub fn set_plate_params(&mut self, params: PlateParams) {
        self.geometry.set_params(params);
        // Face indices changed with the topology.
        self.selected_face = None;
    }

    /// Appends a study for `module`, makes it active and returns its index.
    pub fn add_study(&mut self, module: ModuleId) -> usize {
        self.studies.push(Study::new(module));
        self.active_study = self.studies.len() - 1;
        self.active_study
    }

    /// Removes a study, keeping the active index in range. The last study
    /// cannot be removed.
    pub fn remove_study(&mut self, index: usize) -> bool {
        if self.studies.len() <= 1 || index >= self.studies.len() {
            return false;
        }
        self.studies.remove(index);
        if self.active_study >= self.studies.len() {
            self.active_study = self.studies.len() - 1;
        } else if self.active_study > index {
            self.active_study -= 1;
        }
        true
    }

    /// The JSON document of the active study.
    pub fn active_study_json(&self) -> Result<String, String> {
        self.active_study()
            .ok_or_else(|| "no active study".to_owned())?
            .to_json()
    }
}

/// The document shared by the workspaces and the UI.
pub type SharedDocument = Arc<RwLock<Document>>;

pub fn shared_document(document: Document) -> SharedDocument {
    Arc::new(RwLock::new(document))
}

pub fn read_document(document: &SharedDocument) -> RwLockReadGuard<'_, Document> {
    document
        .read()
        .expect("FEM Studio document lock poisoned by a panicking writer")
}

pub fn write_document(document: &SharedDocument) -> RwLockWriteGuard<'_, Document> {
    document
        .write()
        .expect("FEM Studio document lock poisoned by a panicking writer")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_document_has_geometry_and_one_study() {
        let document = Document::default();
        assert!(!document.project_name.is_empty());
        assert!(!document.geometry.mesh.is_empty());
        assert_eq!(document.studies.len(), 1);
        assert_eq!(document.active_study, 0);
        assert!(document.active_study().is_some());
        assert!(document.active_study_json().is_ok());
    }

    #[test]
    fn shared_document_is_readable_and_writable() {
        let shared = shared_document(Document::new("Bracket"));
        assert_eq!(read_document(&shared).project_name, "Bracket");
        {
            let mut document = write_document(&shared);
            document.project_name = "Bracket v2".to_owned();
            document.add_study(ModuleId::Thermal);
        }
        let document = read_document(&shared);
        assert_eq!(document.project_name, "Bracket v2");
        assert_eq!(document.studies.len(), 2);
        assert_eq!(document.active_study, 1);
        assert_eq!(document.studies[1].module, ModuleId::Thermal);
    }

    #[test]
    fn geometry_changes_clear_the_selection() {
        let mut document = Document::default();
        document.select_face(Some(0));
        assert_eq!(document.selected_face, Some(0));
        document.set_plate_params(PlateParams {
            width: 150.0,
            ..document.geometry.params.clone()
        });
        assert_eq!(document.geometry.params.width, 150.0);
        assert_eq!(document.selected_face, None);
    }

    #[test]
    fn selecting_an_out_of_range_face_clears_it() {
        let mut document = Document::default();
        assert_eq!(document.select_face(Some(3)), Some(3));
        assert_eq!(document.select_face(Some(usize::MAX)), None);
        assert_eq!(document.selected_face, None);
    }

    #[test]
    fn studies_can_be_added_and_removed() {
        let mut document = Document::default();
        let index = document.add_study(ModuleId::Modal);
        assert_eq!(index, 1);
        assert_eq!(document.active_study, 1);
        assert!(document.remove_study(1));
        assert_eq!(document.studies.len(), 1);
        assert_eq!(document.active_study, 0);
        assert!(!document.remove_study(0), "the last study stays");
    }
}
