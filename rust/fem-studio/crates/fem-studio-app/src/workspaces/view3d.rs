//! The 3D workspace: interactive viewport plus the direct-modelling feature
//! tree, its toolbar and the parameter editor.

use crate::app::{StudioApp, VIEWPORT_BG, select_face};
use eframe::egui;
use egui::{Color32, CornerRadius, RichText, Sense};
use fem_studio_core::{
    Event, FeatureId, FeatureKind, Model, ModuleId, Parameters, Vec3, read_document, write_document,
};
use fem_studio_viewport::draw::{draw_axes, draw_edges, draw_grid, draw_shaded_faces};
use fem_studio_viewport::pick::pick_face;

const MODEL_COLOR: Color32 = Color32::from_rgb(150, 162, 178);
const EDGE_COLOR: Color32 = Color32::from_rgb(40, 46, 56);
const SELECTION_COLOR: Color32 = Color32::from_rgb(240, 160, 60);
const ERROR_COLOR: Color32 = Color32::from_rgb(230, 120, 110);

/// An action collected while drawing the feature list, applied afterwards so
/// the list can be drawn from a snapshot of the document.
enum FeatureAction {
    Select(FeatureId),
    Suppress(FeatureId, bool),
    Move(FeatureId, isize),
}

impl StudioApp {
    pub(crate) fn ui_model3d(&mut self, ui: &mut egui::Ui) {
        egui::Panel::left("feature_tree")
            .resizable(true)
            .default_size(310.0)
            .size_range(260.0..=480.0)
            .show(ui, |ui| self.feature_panel(ui));
        egui::CentralPanel::default().show(ui, |ui| self.model3d_viewport(ui));
    }

    /// Applies an edit to the feature tree, keeping the geometry, the events
    /// and the selection in sync.
    fn edit_model(&mut self, edit: impl FnOnce(&mut Model)) {
        write_document(&self.document).edit_model(edit);
        self.publish_geometry_changed();
    }

    /// One drag on one widget: consecutive calls with the same key are a
    /// single undo step until the drag is released.
    fn edit_model_coalesced(&mut self, key: &str, edit: impl FnOnce(&mut Model)) {
        write_document(&self.document).edit_model_coalesced(key, edit);
        self.publish_geometry_changed();
    }

    fn publish_geometry_changed(&mut self) {
        let face = read_document(&self.document).selected_face;
        self.notify(Event::GeometryChanged);
        self.notify(Event::SelectionChanged { face });
    }

    fn add_feature(&mut self, edit: impl FnOnce(&mut Model) -> FeatureId) {
        let id = write_document(&self.document).edit_model(edit);
        write_document(&self.document).select_feature(Some(id));
        self.publish_geometry_changed();
    }

    fn delete_selected_feature(&mut self) {
        let Some(id) = read_document(&self.document).selected_feature else {
            return;
        };
        self.edit_model(|model| {
            model.remove(id);
        });
    }

    fn undo_edit(&mut self) {
        if write_document(&self.document).undo() {
            self.publish_geometry_changed();
            self.status.push("Undo");
        }
    }

    fn redo_edit(&mut self) {
        if write_document(&self.document).redo() {
            self.publish_geometry_changed();
            self.status.push("Redo");
        }
    }

    fn feature_panel(&mut self, ui: &mut egui::Ui) {
        ui.add_space(4.0);
        ui.heading("Feature tree");
        ui.separator();
        self.feature_toolbar(ui);
        ui.add_space(2.0);
        self.feature_error(ui);
        ui.separator();

        egui::ScrollArea::vertical()
            .auto_shrink([false, false])
            .show(ui, |ui| {
                self.feature_list(ui);
                ui.add_space(6.0);
                ui.separator();
                self.properties_panel(ui);
                ui.add_space(6.0);
                ui.separator();
                self.studies_panel(ui);
                self.results_panel(ui);
                self.selection_panel(ui);
            });
    }

    fn feature_toolbar(&mut self, ui: &mut egui::Ui) {
        ui.horizontal_wrapped(|ui| {
            if ui
                .button("+ Box")
                .on_hover_text("Rectangle sketch, then extrude it")
                .clicked()
            {
                self.add_feature(|model| {
                    model.add(FeatureKind::SketchRectangle);
                    model.add(FeatureKind::Extrude)
                });
            }
            if ui
                .button("+ Cylinder")
                .on_hover_text("Circle sketch, then extrude it")
                .clicked()
            {
                self.add_feature(|model| {
                    model.add(FeatureKind::SketchCircle);
                    model.add(FeatureKind::Extrude)
                });
            }
            if ui
                .button("Extrude")
                .on_hover_text("Extrude the current sketch")
                .clicked()
            {
                self.add_feature(|model| model.add(FeatureKind::Extrude));
            }
            if ui.button("Hole").clicked() {
                self.add_feature(|model| model.add(FeatureKind::Hole));
            }
            if ui
                .button("Cut")
                .on_hover_text("Subtract the last solid from the one before it")
                .clicked()
            {
                self.add_feature(|model| model.add(FeatureKind::BooleanCut));
            }
            if ui
                .button("Transform")
                .on_hover_text("Translate or rotate the current solid")
                .clicked()
            {
                self.add_feature(|model| model.add(FeatureKind::Transform));
            }
        });
        ui.horizontal_wrapped(|ui| {
            let (has_selection, can_undo, can_redo) = {
                let document = read_document(&self.document);
                (
                    document.selected_feature.is_some(),
                    document.history.can_undo(),
                    document.history.can_redo(),
                )
            };
            if ui
                .add_enabled(has_selection, egui::Button::new("Delete"))
                .clicked()
            {
                self.delete_selected_feature();
            }
            if ui
                .add_enabled(can_undo, egui::Button::new("Undo"))
                .clicked()
            {
                self.undo_edit();
            }
            if ui
                .add_enabled(can_redo, egui::Button::new("Redo"))
                .clicked()
            {
                self.redo_edit();
            }
            let (undo, redo) = {
                let document = read_document(&self.document);
                (document.history.undo_depth(), document.history.redo_depth())
            };
            ui.label(
                RichText::new(format!("{undo} undo · {redo} redo"))
                    .weak()
                    .size(10.0),
            );
        });
    }

    fn feature_error(&mut self, ui: &mut egui::Ui) {
        let error = read_document(&self.document).model_error.clone();
        if let Some(error) = error {
            ui.colored_label(ERROR_COLOR, format!("⚠ {error}"));
        }
    }

    fn feature_list(&mut self, ui: &mut egui::Ui) {
        let (features, selected) = {
            let document = read_document(&self.document);
            (
                document.model.features().to_vec(),
                document.selected_feature,
            )
        };
        if features.is_empty() {
            ui.label(RichText::new("No features yet: add a box or a cylinder").weak());
            return;
        }
        let face_counts: Vec<usize> = {
            let document = read_document(&self.document);
            features
                .iter()
                .map(|feature| document.geometry.face_count_of(feature.id))
                .collect()
        };

        let mut action = None;
        for (feature, faces) in features.iter().zip(face_counts) {
            ui.horizontal(|ui| {
                let mut suppressed = feature.suppressed;
                if ui
                    .checkbox(&mut suppressed, "")
                    .on_hover_text("Suppress")
                    .changed()
                {
                    action = Some(FeatureAction::Suppress(feature.id, suppressed));
                }
                let label = format!("{}  {}", feature.kind.icon(), feature.name);
                if ui
                    .selectable_label(selected == Some(feature.id), label)
                    .on_hover_text(format!("{} · {faces} faces", feature.kind.label()))
                    .clicked()
                {
                    action = Some(FeatureAction::Select(feature.id));
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.small_button("▼").on_hover_text("Move down").clicked() {
                        action = Some(FeatureAction::Move(feature.id, 1));
                    }
                    if ui.small_button("▲").on_hover_text("Move up").clicked() {
                        action = Some(FeatureAction::Move(feature.id, -1));
                    }
                });
            });
        }

        match action {
            Some(FeatureAction::Select(id)) => {
                let face = {
                    let mut document = write_document(&self.document);
                    document.select_feature(Some(id));
                    document.selected_face
                };
                self.notify(Event::SelectionChanged { face });
            }
            Some(FeatureAction::Suppress(id, suppressed)) => {
                self.edit_model(|model| {
                    model.set_suppressed(id, suppressed);
                });
            }
            Some(FeatureAction::Move(id, delta)) => {
                self.edit_model(|model| {
                    model.move_by(id, delta);
                });
            }
            None => {}
        }
    }

    fn properties_panel(&mut self, ui: &mut egui::Ui) {
        let feature = {
            let document = read_document(&self.document);
            document
                .selected_feature
                .and_then(|id| document.model.feature(id).cloned())
        };
        let Some(feature) = feature else {
            ui.label(RichText::new("Select a feature to edit its parameters").weak());
            return;
        };
        let feature_id = feature.id;

        ui.horizontal(|ui| {
            ui.label(RichText::new("Properties").strong());
            ui.label(
                RichText::new(format!("#{feature_id} · {}", feature.kind.label()))
                    .weak()
                    .size(10.0),
            );
        });

        let mut name = feature.name.clone();
        let name_response = ui.add(
            egui::TextEdit::singleline(&mut name)
                .hint_text("feature name")
                .desired_width(f32::INFINITY),
        );
        if name_response.changed() {
            self.edit_model_coalesced(&format!("name-{feature_id}"), |model| {
                if let Some(feature) = model.feature_mut(feature_id) {
                    feature.name = name.clone();
                }
            });
        }
        if name_response.lost_focus() {
            write_document(&self.document).break_undo_coalescing();
        }

        let mut parameters = feature.parameters.clone();
        let mut released = false;
        let changed = parameter_editors(ui, &mut parameters, &mut released);
        if changed {
            self.edit_model_coalesced(&format!("parameters-{feature_id}"), |model| {
                if let Some(feature) = model.feature_mut(feature_id) {
                    feature.set_parameters(parameters.clone());
                }
            });
        }
        if released {
            write_document(&self.document).break_undo_coalescing();
        }

        let document = read_document(&self.document);
        ui.label(
            RichText::new(format!(
                "{} faces · mesh {} vertices",
                document.geometry.face_count_of(feature_id),
                document.geometry.mesh.vertices.len()
            ))
            .monospace()
            .weak()
            .size(10.0),
        );
    }

    fn studies_panel(&mut self, ui: &mut egui::Ui) {
        let studies: Vec<(usize, String)> = {
            let document = read_document(&self.document);
            document
                .studies
                .iter()
                .enumerate()
                .map(|(index, study)| {
                    (
                        index,
                        format!("{} · {}", study.module.display_name(), study.mesh_path),
                    )
                })
                .collect()
        };
        let active = read_document(&self.document).active_study;
        egui::CollapsingHeader::new(format!("Studies ({})", studies.len()))
            .default_open(true)
            .show(ui, |ui| {
                for (index, label) in &studies {
                    if ui
                        .selectable_label(*index == active, label.as_str())
                        .clicked()
                    {
                        write_document(&self.document).active_study = *index;
                        self.notify(Event::StudyChanged { index: *index });
                    }
                }
                if ui.button("+ Add study").clicked() {
                    let index =
                        write_document(&self.document).add_study(ModuleId::StaticStructural);
                    self.notify(Event::StudyChanged { index });
                }
            });
    }

    fn results_panel(&mut self, ui: &mut egui::Ui) {
        let last_result = read_document(&self.document).last_result.clone();
        egui::CollapsingHeader::new("Results")
            .default_open(false)
            .show(ui, |ui| match &last_result {
                Some(result) => {
                    ui.label(format!("{} · {}", result.status, result.backend));
                    if let Some(iterations) = result.iterations {
                        ui.label(format!("{iterations} iterations"));
                    }
                    for output in &result.outputs {
                        ui.monospace(output);
                    }
                    if let Some(error) = &result.error {
                        ui.colored_label(ERROR_COLOR, error);
                    }
                }
                None => {
                    ui.label(RichText::new("No result yet").weak());
                }
            });
    }

    fn selection_panel(&mut self, ui: &mut egui::Ui) {
        let (selected_face, face_count, face_center, feature_name) = {
            let document = read_document(&self.document);
            (
                document.selected_face,
                document.geometry.mesh.faces.len(),
                document
                    .selected_face
                    .and_then(|face| document.geometry.mesh.face_center(face)),
                document
                    .selected_face
                    .and_then(|face| document.geometry.face_tag(face))
                    .and_then(|tag| document.model.feature(tag.feature))
                    .map(|feature| format!("{} {}", feature.kind.icon(), feature.name)),
            )
        };
        ui.add_space(8.0);
        ui.separator();
        ui.label(RichText::new("Selection").strong());
        match selected_face {
            Some(face) => {
                ui.label(format!("Face #{face} of {face_count}"));
                if let Some(name) = feature_name {
                    ui.label(name);
                }
                if let Some(center) = face_center {
                    ui.monospace(format!(
                        "({:.1}, {:.1}, {:.1}) mm",
                        center.x, center.y, center.z
                    ));
                }
                if ui.button("Clear selection").clicked() {
                    select_face(self, None);
                }
            }
            None => {
                ui.label(RichText::new("Click a face in the viewport").weak());
            }
        }
    }

    fn model3d_viewport(&mut self, ui: &mut egui::Ui) {
        ui.horizontal(|ui| {
            if ui.button("Fit").clicked() {
                self.fit_camera_to_geometry();
            }
            if ui
                .button(format!("{} view", self.camera.projection.label()))
                .clicked()
            {
                self.camera.projection = self.camera.projection.toggled();
            }
            ui.separator();
            for (label, yaw, pitch) in [
                ("Front", 0.0, 0.0),
                ("Top", 0.0, std::f32::consts::FRAC_PI_2),
                ("Side", std::f32::consts::FRAC_PI_2, 0.0),
                ("Iso", std::f32::consts::FRAC_PI_4, 0.45),
            ] {
                if ui.button(label).clicked() {
                    self.camera.look_from(yaw, pitch);
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.label(
                    RichText::new("drag orbit · shift-drag pan · scroll zoom · double-click fit")
                        .size(11.0)
                        .weak(),
                );
            });
        });

        let (response, painter) = ui.allocate_painter(ui.available_size(), Sense::click_and_drag());
        let rect = response.rect;
        painter.rect_filled(rect, CornerRadius::ZERO, VIEWPORT_BG);

        self.interact_camera(ui, &response, rect);

        if response.clicked()
            && let Some(pointer) = response.interact_pointer_pos()
        {
            let picked = {
                let document = read_document(&self.document);
                pick_face(&self.camera, rect, &document.geometry.mesh, pointer)
            };
            select_face(self, picked);
        }

        {
            let document = read_document(&self.document);
            let mesh = &document.geometry.mesh;
            draw_grid(&painter, &self.camera, rect, 10.0, 150.0);
            draw_axes(&painter, &self.camera, rect, 45.0);
            draw_shaded_faces(
                &painter,
                &self.camera,
                rect,
                mesh,
                MODEL_COLOR,
                Vec3::new(-0.4, -0.6, 0.8),
                0.35,
                document.selected_face,
                SELECTION_COLOR,
            );
            draw_edges(&painter, &self.camera, rect, mesh, EDGE_COLOR, 0.8);
        }

        let (features, faces) = {
            let document = read_document(&self.document);
            (document.model.len(), document.geometry.mesh.faces.len())
        };
        painter.text(
            rect.left_top() + egui::vec2(10.0, 8.0),
            egui::Align2::LEFT_TOP,
            format!(
                "3D · {} · {features} features · {faces} faces · yaw {:.0}° pitch {:.0}°",
                self.camera.projection.label(),
                self.camera.yaw.to_degrees(),
                self.camera.pitch.to_degrees()
            ),
            egui::FontId::monospace(11.0),
            Color32::from_gray(170),
        );
    }
}

/// Draws the parameter widgets of one feature and reports whether anything
/// changed and whether a drag was released (which ends one undo step).
fn parameter_editors(ui: &mut egui::Ui, parameters: &mut Parameters, released: &mut bool) -> bool {
    let mut changed = false;
    egui::Grid::new("feature_parameters")
        .num_columns(2)
        .spacing([12.0, 6.0])
        .show(ui, |ui| match parameters {
            Parameters::SketchRectangle(parameters) => {
                changed |= drag_row(
                    ui,
                    "Width",
                    &mut parameters.width,
                    1.0,
                    0.0..=10_000.0,
                    " mm",
                    released,
                );
                changed |= drag_row(
                    ui,
                    "Height",
                    &mut parameters.height,
                    1.0,
                    0.0..=10_000.0,
                    " mm",
                    released,
                );
            }
            Parameters::SketchCircle(parameters) => {
                changed |= drag_row(
                    ui,
                    "Radius",
                    &mut parameters.radius,
                    1.0,
                    0.0..=5_000.0,
                    " mm",
                    released,
                );
            }
            Parameters::Extrude(parameters) => {
                changed |= drag_row(
                    ui,
                    "Distance",
                    &mut parameters.distance,
                    0.5,
                    0.0..=5_000.0,
                    " mm",
                    released,
                );
            }
            Parameters::Hole(parameters) => {
                changed |= drag_row(
                    ui,
                    "Diameter",
                    &mut parameters.diameter,
                    0.5,
                    0.0..=5_000.0,
                    " mm",
                    released,
                );
                changed |= drag_row(
                    ui,
                    "X",
                    &mut parameters.x,
                    0.5,
                    -5_000.0..=5_000.0,
                    " mm",
                    released,
                );
                changed |= drag_row(
                    ui,
                    "Y",
                    &mut parameters.y,
                    0.5,
                    -5_000.0..=5_000.0,
                    " mm",
                    released,
                );
            }
            Parameters::BooleanCut => {
                ui.label("Subtracts the last solid from the one before it.");
                ui.end_row();
            }
            Parameters::Transform(parameters) => {
                changed |= drag_row(
                    ui,
                    "Translate X",
                    &mut parameters.translate.x,
                    0.5,
                    -5_000.0..=5_000.0,
                    " mm",
                    released,
                );
                changed |= drag_row(
                    ui,
                    "Translate Y",
                    &mut parameters.translate.y,
                    0.5,
                    -5_000.0..=5_000.0,
                    " mm",
                    released,
                );
                changed |= drag_row(
                    ui,
                    "Translate Z",
                    &mut parameters.translate.z,
                    0.5,
                    -5_000.0..=5_000.0,
                    " mm",
                    released,
                );
                changed |= drag_row(
                    ui,
                    "Rotate X",
                    &mut parameters.rotate_degrees.x,
                    1.0,
                    -360.0..=360.0,
                    "°",
                    released,
                );
                changed |= drag_row(
                    ui,
                    "Rotate Y",
                    &mut parameters.rotate_degrees.y,
                    1.0,
                    -360.0..=360.0,
                    "°",
                    released,
                );
                changed |= drag_row(
                    ui,
                    "Rotate Z",
                    &mut parameters.rotate_degrees.z,
                    1.0,
                    -360.0..=360.0,
                    "°",
                    released,
                );
            }
        });
    changed
}

#[allow(clippy::too_many_arguments)]
fn drag_row(
    ui: &mut egui::Ui,
    label: &str,
    value: &mut f32,
    speed: f32,
    range: std::ops::RangeInclusive<f32>,
    suffix: &str,
    released: &mut bool,
) -> bool {
    ui.label(label);
    let response = ui.add(
        egui::DragValue::new(value)
            .speed(speed)
            .range(range)
            .suffix(suffix),
    );
    *released |= response.drag_stopped() || response.lost_focus();
    ui.end_row();
    response.changed()
}
