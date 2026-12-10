//! The document every workspace edits, and the shared handle to it.

use crate::geometry::Geometry;
use crate::model::{FeatureId, History, Model, ModelError};
use crate::modules::ModuleId;
use crate::study::{Study, StudyResult};
use std::sync::{Arc, RwLock, RwLockReadGuard, RwLockWriteGuard};

/// The studio's open project: feature tree, rebuilt geometry, studies,
/// selection and last result.
///
/// The [`Model`] is the source of truth: every edit goes through
/// [`Self::edit_model`] (or undo/redo), which records the change in the
/// [`History`] and rebuilds [`Self::geometry`]. When the tree is invalid the
/// last good geometry is kept and [`Self::model_error`] explains why.
#[derive(Clone, Debug)]
pub struct Document {
    pub project_name: String,
    pub model: Model,
    pub geometry: Geometry,
    pub history: History,
    /// Why the last rebuild failed, `None` when the model is valid.
    pub model_error: Option<ModelError>,
    pub studies: Vec<Study>,
    pub active_study: usize,
    /// Index of the selected face of [`Self::geometry`].
    pub selected_face: Option<usize>,
    /// The feature selected in the tree, kept in sync with the face.
    pub selected_feature: Option<FeatureId>,
    pub last_result: Option<StudyResult>,
}

impl Default for Document {
    fn default() -> Self {
        let model = Model::default();
        let geometry = model.rebuild().expect("the default model is valid");
        Self {
            project_name: "Plate with hole".to_owned(),
            model,
            geometry,
            history: History::default(),
            model_error: None,
            studies: vec![Study::default()],
            active_study: 0,
            selected_face: None,
            selected_feature: None,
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

    /// Selects a face (or clears the selection) and returns it. Selecting a
    /// face also selects the feature that produced it.
    pub fn select_face(&mut self, face: Option<usize>) -> Option<usize> {
        let face = face.filter(|&index| index < self.geometry.mesh.faces.len());
        self.selected_face = face;
        if let Some(tag) = face.and_then(|index| self.geometry.face_tag(index)) {
            self.selected_feature = Some(tag.feature);
        }
        face
    }

    /// Selects a feature (or clears the selection) and returns it. The first
    /// face of the feature becomes the selected face so the viewport shows it.
    pub fn select_feature(&mut self, feature: Option<FeatureId>) -> Option<FeatureId> {
        let feature = feature.filter(|&id| self.model.feature(id).is_some());
        self.selected_feature = feature;
        if let Some(id) = feature {
            self.selected_face = self.geometry.faces_of(id).next();
        }
        feature
    }

    /// Applies an edit to the feature tree, records it for undo and rebuilds
    /// the geometry.
    pub fn edit_model<R>(&mut self, edit: impl FnOnce(&mut Model) -> R) -> R {
        self.edit_model_with_key(None, edit)
    }

    /// Like [`Self::edit_model`], but consecutive edits sharing `key` (one
    /// drag on one parameter) collapse into a single undo step. Call
    /// [`Self::break_undo_coalescing`] when the drag ends.
    pub fn edit_model_coalesced<R>(&mut self, key: &str, edit: impl FnOnce(&mut Model) -> R) -> R {
        self.edit_model_with_key(Some(key), edit)
    }

    fn edit_model_with_key<R>(
        &mut self,
        key: Option<&str>,
        edit: impl FnOnce(&mut Model) -> R,
    ) -> R {
        self.history.record(self.model.clone(), key);
        let result = edit(&mut self.model);
        let _ = self.rebuild_geometry();
        result
    }

    pub fn break_undo_coalescing(&mut self) {
        self.history.break_coalescing();
    }

    pub fn undo(&mut self) -> bool {
        match self.history.undo(&self.model) {
            Some(model) => {
                self.model = model;
                let _ = self.rebuild_geometry();
                true
            }
            None => false,
        }
    }

    pub fn redo(&mut self) -> bool {
        match self.history.redo(&self.model) {
            Some(model) => {
                self.model = model;
                let _ = self.rebuild_geometry();
                true
            }
            None => false,
        }
    }

    /// Rebuilds the geometry from the feature tree. On error the previous
    /// geometry is kept, the error is stored and the face selection is left
    /// alone (indices are still the old ones).
    pub fn rebuild_geometry(&mut self) -> Result<(), ModelError> {
        match self.model.rebuild() {
            Ok(geometry) => {
                self.geometry = geometry;
                self.model_error = None;
                self.selected_face = None;
                if self
                    .selected_feature
                    .is_some_and(|id| self.model.feature(id).is_none())
                {
                    self.selected_feature = None;
                }
                Ok(())
            }
            Err(error) => {
                self.model_error = Some(error.clone());
                Err(error)
            }
        }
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
    use crate::model::Parameters;

    fn set_rectangle(document: &mut Document, width: f32, height: f32) {
        let sketch = document.model.features()[0].id;
        document.edit_model(|model| {
            if let Some(feature) = model.feature_mut(sketch) {
                feature.set_parameters(Parameters::rectangle(width, height));
            }
        });
    }

    #[test]
    fn default_document_has_geometry_and_one_study() {
        let document = Document::default();
        assert!(!document.project_name.is_empty());
        assert!(!document.geometry.mesh.is_empty());
        assert!(document.model_error.is_none());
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
    fn geometry_changes_clear_the_face_selection() {
        let mut document = Document::default();
        document.select_face(Some(0));
        assert_eq!(document.selected_face, Some(0));
        set_rectangle(&mut document, 150.0, 100.0);
        assert!((document.geometry.dimensions().0 - 150.0).abs() < 1e-3);
        assert_eq!(document.selected_face, None);
    }

    #[test]
    fn selecting_a_face_selects_its_feature() {
        let mut document = Document::default();
        let tag = *document.geometry.face_tag(3).expect("face 3 exists");
        assert_eq!(document.select_face(Some(3)), Some(3));
        assert_eq!(document.selected_feature, Some(tag.feature));

        assert_eq!(document.select_face(Some(usize::MAX)), None);
        assert_eq!(document.selected_face, None);
        assert_eq!(
            document.selected_feature,
            Some(tag.feature),
            "clearing the face keeps the tree selection"
        );
    }

    #[test]
    fn selecting_a_feature_highlights_one_of_its_faces() {
        let mut document = Document::default();
        let hole = document.model.features()[2].id;
        assert_eq!(document.select_feature(Some(hole)), Some(hole));
        let face = document.selected_face.expect("the hole has faces");
        assert_eq!(document.geometry.face_tag(face).unwrap().feature, hole);

        assert_eq!(document.select_feature(Some(u64::MAX)), None);
        assert_eq!(document.selected_feature, None);
    }

    #[test]
    fn deleting_the_selected_feature_clears_the_selection() {
        let mut document = Document::default();
        let hole = document.model.features()[2].id;
        document.select_feature(Some(hole));
        document.edit_model(|model| model.remove(hole));
        assert_eq!(document.selected_feature, None);
    }

    #[test]
    fn undo_and_redo_restore_the_model_and_geometry() {
        let mut document = Document::default();
        let original = document.geometry.dimensions().0;
        set_rectangle(&mut document, 120.0, 80.0);
        assert!((document.geometry.dimensions().0 - 120.0).abs() < 1e-3);

        assert!(document.undo());
        assert!((document.geometry.dimensions().0 - original).abs() < 1e-3);
        assert!(document.redo());
        assert!((document.geometry.dimensions().0 - 120.0).abs() < 1e-3);
        assert!(!document.redo());
    }

    #[test]
    fn an_invalid_edit_keeps_the_last_good_geometry_and_reports_the_error() {
        let mut document = Document::default();
        let faces = document.geometry.mesh.faces.len();
        set_rectangle(&mut document, -1.0, 100.0);
        assert!(document.model_error.is_some());
        assert_eq!(document.geometry.mesh.faces.len(), faces);

        set_rectangle(&mut document, 150.0, 100.0);
        assert!(document.model_error.is_none());
        assert!((document.geometry.dimensions().0 - 150.0).abs() < 1e-3);
    }

    #[test]
    fn undo_covers_add_edit_delete_suppress_and_reorder() {
        let mut document = Document::default();
        let hole = document.model.features()[2].id;
        let len = document.model.len();

        document.edit_model(|model| model.set_suppressed(hole, true));
        assert!(document.model.feature(hole).unwrap().suppressed);
        assert!(document.undo());
        assert!(!document.model.feature(hole).unwrap().suppressed);

        document.edit_model(|model| model.move_by(hole, -1));
        assert_eq!(document.model.features()[1].id, hole);
        assert!(document.undo());
        assert_eq!(document.model.features()[2].id, hole);

        document.edit_model(|model| model.remove(hole));
        assert_eq!(document.model.len(), len - 1);
        assert!(document.undo());
        assert_eq!(document.model.len(), len);
        assert!(document.model.feature(hole).is_some());

        document.edit_model(|model| model.add(crate::FeatureKind::Transform));
        assert_eq!(document.model.len(), len + 1);
        assert!(document.undo());
        assert_eq!(document.model.len(), len);

        set_rectangle(&mut document, 150.0, 100.0);
        assert!(document.undo());
        assert!(document.redo());
        assert!((document.geometry.dimensions().0 - 150.0).abs() < 1e-3);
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
