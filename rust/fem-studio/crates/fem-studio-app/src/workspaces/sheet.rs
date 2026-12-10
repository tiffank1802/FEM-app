//! The Sheet workspace: orthographic front, top and side views with simple
//! dimensions, driven by the same geometry as the 3D workspace.

use crate::app::StudioApp;
use eframe::egui;
use egui::{Align2, Color32, CornerRadius, FontId, Pos2, RichText, Sense, Stroke, pos2};
use fem_studio_core::{Mesh, SharedDocument, read_document};
use fem_studio_viewport::OrbitCamera;
use fem_studio_viewport::camera::Projection;
use fem_studio_viewport::draw::draw_edges;

/// Paper colour of the drawing views.
const PAPER: Color32 = Color32::from_rgb(243, 241, 235);
const INK: Color32 = Color32::from_rgb(38, 42, 50);
const DIMENSION: Color32 = Color32::from_rgb(40, 82, 160);
const SELECTION: Color32 = Color32::from_rgb(220, 120, 30);

#[derive(Default)]
pub struct SheetState {
    pub export_notice: Option<String>,
}

impl StudioApp {
    pub(crate) fn ui_sheet(&mut self, ui: &mut egui::Ui) {
        egui::CentralPanel::default().show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.heading("Sheet");
                if ui.button("Export drawing (stub)").clicked() {
                    self.sheet.export_notice = Some(
                        "Export is a stub in this skeleton: the three views stay on screen."
                            .to_owned(),
                    );
                }
                let selected = read_document(&self.document).selected_face;
                if let Some(face) = selected {
                    ui.separator();
                    ui.label(
                        RichText::new(format!("Selection from 3D: face #{face}")).color(SELECTION),
                    );
                }
            });
            if let Some(notice) = &self.sheet.export_notice {
                ui.label(RichText::new(notice).italics().weak());
            }
            ui.separator();

            let document = self.document.clone();
            let (width, depth, thickness) = {
                let document = read_document(&self.document);
                let (width, height, thickness) = document.geometry.dimensions();
                (width, height, thickness)
            };
            ui.columns(3, |columns| {
                let views = [
                    (
                        "Front",
                        0.0,
                        0.0,
                        format!("{width:.0} mm"),
                        format!("{thickness:.0} mm"),
                    ),
                    (
                        "Top",
                        0.0,
                        std::f32::consts::FRAC_PI_2,
                        format!("{width:.0} mm"),
                        format!("{depth:.0} mm"),
                    ),
                    (
                        "Side",
                        std::f32::consts::FRAC_PI_2,
                        0.0,
                        format!("{depth:.0} mm"),
                        format!("{thickness:.0} mm"),
                    ),
                ];
                for (column, (name, yaw, pitch, width_label, height_label)) in
                    columns.iter_mut().zip(views)
                {
                    let show_hole = name == "Top";
                    draw_orthographic_view(
                        column,
                        &document,
                        name,
                        yaw,
                        pitch,
                        &width_label,
                        &height_label,
                        show_hole,
                    );
                }
            });
        });
    }
}

#[allow(clippy::too_many_arguments)]
fn draw_orthographic_view(
    ui: &mut egui::Ui,
    document: &SharedDocument,
    name: &str,
    yaw: f32,
    pitch: f32,
    width_label: &str,
    height_label: &str,
    show_hole: bool,
) {
    let (mesh, hole_diameter, selected_face, face_center) = {
        let document = read_document(document);
        (
            document.geometry.mesh.clone(),
            document.geometry.hole_diameter(),
            document.selected_face,
            document
                .selected_face
                .and_then(|face| document.geometry.mesh.face_center(face)),
        )
    };

    ui.label(RichText::new(format!("{name} view")).strong());
    let height = (ui.available_height() - 22.0).max(140.0);
    let (response, painter) =
        ui.allocate_painter(egui::vec2(ui.available_width(), height), Sense::hover());
    let rect = response.rect;
    painter.rect_filled(rect, CornerRadius::ZERO, PAPER);

    let mut camera = OrbitCamera {
        projection: Projection::Orthographic,
        ..OrbitCamera::default()
    };
    camera.look_from(yaw, pitch);
    if let Some((min, max)) = mesh.bounds() {
        camera.fit_in_rect(min, max, rect);
    }

    draw_edges(&painter, &camera, rect, &mesh, INK, 1.2);
    draw_vertices(&painter, &camera, rect, &mesh);

    if let Some(bounds) = projected_bounds(&camera, rect, &mesh) {
        let margin = 24.0;
        let y = (bounds.bottom() + margin).min(rect.bottom() - 10.0);
        let x = (bounds.right() + margin).min(rect.right() - 10.0);
        draw_extension_line(
            &painter,
            pos2(bounds.left(), bounds.bottom()),
            pos2(bounds.left(), y),
        );
        draw_extension_line(
            &painter,
            pos2(bounds.right(), bounds.bottom()),
            pos2(bounds.right(), y),
        );
        draw_horizontal_dimension(&painter, bounds.left(), bounds.right(), y, width_label);

        draw_extension_line(
            &painter,
            pos2(bounds.right(), bounds.top()),
            pos2(x, bounds.top()),
        );
        draw_extension_line(
            &painter,
            pos2(bounds.right(), bounds.bottom()),
            pos2(x, bounds.bottom()),
        );
        draw_vertical_dimension(&painter, bounds.top(), bounds.bottom(), x, height_label);

        if show_hole {
            let radius = hole_diameter * 0.5;
            let left = camera.project(fem_studio_core::Vec3::new(-radius, 0.0, 0.0), rect);
            let right = camera.project(fem_studio_core::Vec3::new(radius, 0.0, 0.0), rect);
            if let (Some(left), Some(right)) = (left, right) {
                let y = bounds.center().y;
                let stroke = Stroke::new(1.0, DIMENSION);
                painter.line_segment([pos2(left.pos.x, y), pos2(right.pos.x, y)], stroke);
                painter.text(
                    pos2((left.pos.x + right.pos.x) * 0.5, y - 2.0),
                    Align2::CENTER_BOTTOM,
                    format!("Ø {hole_diameter:.0} mm"),
                    FontId::monospace(10.0),
                    DIMENSION,
                );
            }
        }
    }

    if let (Some(face), Some(center)) = (selected_face, face_center)
        && let Some(projected) = camera.project(center, rect)
    {
        painter.circle_stroke(projected.pos, 5.0, Stroke::new(1.5, SELECTION));
        painter.text(
            projected.pos + egui::vec2(8.0, -8.0),
            Align2::LEFT_BOTTOM,
            format!("face #{face}"),
            FontId::monospace(10.0),
            SELECTION,
        );
    }

    painter.text(
        rect.left_bottom() + egui::vec2(6.0, -4.0),
        Align2::LEFT_BOTTOM,
        format!("{name} · orthographic"),
        FontId::monospace(9.0),
        Color32::from_gray(120),
    );
}

fn projected_bounds(camera: &OrbitCamera, rect: egui::Rect, mesh: &Mesh) -> Option<egui::Rect> {
    let mut bounds: Option<egui::Rect> = None;
    for vertex in &mesh.vertices {
        let Some(projected) = camera.project(*vertex, rect) else {
            continue;
        };
        bounds = Some(match bounds {
            Some(mut bounds) => {
                bounds.extend_with(projected.pos);
                bounds
            }
            None => egui::Rect::from_min_max(projected.pos, projected.pos),
        });
    }
    bounds.filter(|bounds| bounds.width() > 0.5 && bounds.height() > 0.5)
}

fn draw_extension_line(painter: &egui::Painter, from: Pos2, to: Pos2) {
    painter.line_segment(
        [from, to],
        Stroke::new(0.7, Color32::from_rgba_unmultiplied(40, 82, 160, 120)),
    );
}

fn draw_horizontal_dimension(painter: &egui::Painter, from: f32, to: f32, y: f32, label: &str) {
    let stroke = Stroke::new(1.0, DIMENSION);
    painter.line_segment([pos2(from, y), pos2(to, y)], stroke);
    for x in [from, to] {
        painter.line_segment([pos2(x, y - 4.0), pos2(x, y + 4.0)], stroke);
    }
    painter.text(
        pos2((from + to) * 0.5, y - 3.0),
        Align2::CENTER_BOTTOM,
        label,
        FontId::monospace(10.0),
        DIMENSION,
    );
}

fn draw_vertical_dimension(painter: &egui::Painter, from: f32, to: f32, x: f32, label: &str) {
    let stroke = Stroke::new(1.0, DIMENSION);
    painter.line_segment([pos2(x, from), pos2(x, to)], stroke);
    for y in [from, to] {
        painter.line_segment([pos2(x - 4.0, y), pos2(x + 4.0, y)], stroke);
    }
    painter.text(
        pos2(x + 4.0, (from + to) * 0.5),
        Align2::LEFT_CENTER,
        label,
        FontId::monospace(10.0),
        DIMENSION,
    );
}

fn draw_vertices(painter: &egui::Painter, camera: &OrbitCamera, rect: egui::Rect, mesh: &Mesh) {
    for vertex in &mesh.vertices {
        if let Some(projected) = camera.project(*vertex, rect) {
            painter.circle_filled(projected.pos, 1.2, INK);
        }
    }
}
