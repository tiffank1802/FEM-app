//! The 3D workspace: interactive viewport plus the construction tree.

use crate::app::{StudioApp, VIEWPORT_BG, select_face};
use eframe::egui;
use egui::{Color32, CornerRadius, RichText, Sense};
use fem_studio_core::{Event, ModuleId, Vec3, read_document, write_document};
use fem_studio_viewport::draw::{draw_axes, draw_edges, draw_grid, draw_shaded_faces};
use fem_studio_viewport::pick::pick_face;

const PLATE_COLOR: Color32 = Color32::from_rgb(150, 162, 178);
const EDGE_COLOR: Color32 = Color32::from_rgb(40, 46, 56);
const SELECTION_COLOR: Color32 = Color32::from_rgb(240, 160, 60);

impl StudioApp {
    pub(crate) fn ui_model3d(&mut self, ui: &mut egui::Ui) {
        egui::Panel::left("construction_tree")
            .resizable(true)
            .default_size(270.0)
            .size_range(220.0..=420.0)
            .show(ui, |ui| self.construction_tree(ui));
        egui::CentralPanel::default().show(ui, |ui| self.model3d_viewport(ui));
    }

    fn construction_tree(&mut self, ui: &mut egui::Ui) {
        ui.add_space(4.0);
        ui.heading("Construction tree");
        ui.separator();

        let mut params = read_document(&self.document).geometry.params.clone();
        let (vertices, faces) = {
            let document = read_document(&self.document);
            (
                document.geometry.mesh.vertices.len(),
                document.geometry.mesh.faces.len(),
            )
        };
        let mut changed = false;
        egui::CollapsingHeader::new("Plate with hole")
            .default_open(true)
            .show(ui, |ui| {
                egui::Grid::new("plate_parameters")
                    .num_columns(2)
                    .spacing([12.0, 6.0])
                    .show(ui, |ui| {
                        ui.label("Width");
                        changed |= ui
                            .add(
                                egui::DragValue::new(&mut params.width)
                                    .speed(1.0)
                                    .range(20.0..=1000.0)
                                    .suffix(" mm"),
                            )
                            .changed();
                        ui.end_row();

                        ui.label("Height");
                        changed |= ui
                            .add(
                                egui::DragValue::new(&mut params.height)
                                    .speed(1.0)
                                    .range(20.0..=1000.0)
                                    .suffix(" mm"),
                            )
                            .changed();
                        ui.end_row();

                        ui.label("Thickness");
                        changed |= ui
                            .add(
                                egui::DragValue::new(&mut params.thickness)
                                    .speed(0.1)
                                    .range(0.2..=100.0)
                                    .suffix(" mm"),
                            )
                            .changed();
                        ui.end_row();

                        ui.label("Hole radius");
                        changed |= ui
                            .add(
                                egui::DragValue::new(&mut params.hole_radius)
                                    .speed(0.5)
                                    .range(1.0..=200.0)
                                    .suffix(" mm"),
                            )
                            .changed();
                        ui.end_row();

                        ui.label("Segments");
                        changed |= ui
                            .add(
                                egui::DragValue::new(&mut params.radial_segments)
                                    .speed(1)
                                    .range(3..=128),
                            )
                            .changed();
                        ui.end_row();

                        ui.label("Rings");
                        changed |= ui
                            .add(
                                egui::DragValue::new(&mut params.ring_segments)
                                    .speed(1)
                                    .range(1..=16),
                            )
                            .changed();
                        ui.end_row();
                    });
                ui.add_space(2.0);
                ui.label(
                    RichText::new(format!("{vertices} vertices · {faces} faces"))
                        .monospace()
                        .weak(),
                );
            });

        if changed {
            write_document(&self.document).set_plate_params(params);
            self.notify(Event::GeometryChanged);
            // Rebuilding the mesh invalidates face indices.
            self.notify(Event::SelectionChanged { face: None });
        }

        ui.add_space(8.0);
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

        ui.add_space(8.0);
        let (last_result, selected_face, face_center, face_count) = {
            let document = read_document(&self.document);
            (
                document.last_result.clone(),
                document.selected_face,
                document
                    .selected_face
                    .and_then(|face| document.geometry.mesh.face_center(face)),
                document.geometry.mesh.faces.len(),
            )
        };
        egui::CollapsingHeader::new("Results")
            .default_open(true)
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
                        ui.colored_label(Color32::from_rgb(230, 120, 110), error);
                    }
                }
                None => {
                    ui.label(RichText::new("No result yet").weak());
                }
            });

        ui.add_space(8.0);
        ui.separator();
        ui.label(RichText::new("Selection").strong());
        match selected_face {
            Some(face) => {
                ui.label(format!("Face #{face} of {face_count}"));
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
                PLATE_COLOR,
                Vec3::new(-0.4, -0.6, 0.8),
                0.35,
                document.selected_face,
                SELECTION_COLOR,
            );
            draw_edges(&painter, &self.camera, rect, mesh, EDGE_COLOR, 0.8);
        }

        painter.text(
            rect.left_top() + egui::vec2(10.0, 8.0),
            egui::Align2::LEFT_TOP,
            format!(
                "3D · {} · yaw {:.0}° pitch {:.0}°",
                self.camera.projection.label(),
                self.camera.yaw.to_degrees(),
                self.camera.pitch.to_degrees()
            ),
            egui::FontId::monospace(11.0),
            Color32::from_gray(170),
        );
    }
}
